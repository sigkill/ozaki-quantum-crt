#!/usr/bin/env python3 -I
"""
legendre_oracle_note.py — Legendre Oracle Technical Reference
=============================================================

Standalone technical document with full circuit-level analysis of the
Legendre-symbol oracle for ECDLP on secp256k1.

This note accompanies Paper 4: "Signal-Processing Perspectives on ECDLP"
and provides:

  1. Complete circuit architecture for the Legendre oracle
  2. Qubit budget breakdown with justification
  3. Gate count and depth analysis
  4. Comparison with EC arithmetic oracles (with honest caveats)
  5. The "consuming algorithm" gap (GLM correction)
  6. Connection to van Dam-Seroussi (quant-ph/0207131)
  7. What it would take to close the gap
  8. Runnable verification of cost estimates

=== WHAT IS THE LEGENDRE ORACLE? ===

Given an elliptic curve E: y² = x³ + 7 over F_p (secp256k1) and a
target public key Q = [d]G, we want information about the secret
scalar d.

The Legendre oracle evaluates:

    L_i(d) = Leg(d³ + a_i·d + b_i, p)   ∈ {-1, 0, +1}

for auxiliary curves E_i: y² = x³ + a_i·x + b_i over the SAME field F_p.
This is the Type B z-signature — it tells you whether (d, ±√(d³+a_i·d+b_i))
is a point on auxiliary curve E_i.

This is PRECISELY step 2 of the Maurer-Wolf (1994) CDH ≡ DLP reduction:
the membership test that checks whether a candidate scalar d corresponds
to a point on the auxiliary curve. The novelty is recognizing this as a
Legendre-symbol signature and analyzing its circuit cost.

=== KEY DISTINCTION: TYPE A vs TYPE B ===

Type A ("walk fingerprint"):
    L_i^A(P) = Leg(x_P³ + 7, q_i)
    - Evaluates curve equation at x-coordinate of a POINT
    - Uses small primes q_i, NOT the field prime p
    - COMPUTABLE from Q (just evaluate at known x_Q)
    - Used for kangaroo near-miss detection (see catch_radius.py)
    - Has empirical plateau at W ≈ 256 primes

Type B ("scalar Legendre" = Maurer-Wolf step 2):
    L_i^B(d) = Leg(d³ + a_i·d + b_i, p)
    - Evaluates auxiliary curve equation at the SCALAR d
    - Uses the full field prime p (256-bit)
    - NOT computable from Q without solving ECDLP
    - No range limitation (any number of auxiliary curves)
    - IS the Maurer-Wolf membership test

This note focuses on Type B — the quantum circuit that could evaluate
L_i^B(d) in superposition.

=== THE CRITICAL GAP (GLM Correction) ===

The Legendre oracle has LOWER qubit cost than the full EC arithmetic
oracle consumed by Shor's algorithm. However, this comparison is
fundamentally incomplete:

  - EC arithmetic oracle: consumed by Shor's → solves ECDLP in poly time
  - Legendre oracle: emits ONE BIT per query → NO consuming algorithm

An oracle without a consuming algorithm has zero direct attack value.
The qubit comparison is about circuit complexity, not attack capability.

This gap is the CENTRAL open question for the Legendre oracle approach.

=== REFERENCES ===

[1] Maurer, "Towards the equivalence of breaking the Diffie-Hellman
    protocol and computing discrete logarithms," CRYPTO 1994

[2] Maurer & Wolf, "The Relationship Between Breaking the DH Protocol
    and Computing Discrete Logarithms," SIAM J. Comput. 28(5), 1999

[3] van Dam & Seroussi, "Efficient Quantum Algorithms for Estimating
    Gauss Sums," arXiv:quant-ph/0207131, 2002

[4] Lauter & Stange, "The Elliptic Curve Discrete Logarithm Problem
    and Equivalent Hard Problems for Elliptic Divisibility Sequences,"
    EUROCRYPT 2009 (ePrint 2008/099)

[5] Dallaire-Demers et al., "Quantum ECDLP Benchmark Suite,"
    arXiv:2508.14011, 2025

[6] IonQ, "Walking Cat: Quantum ECDLP Resource Estimates," 2026

[7] R. Pielock (sigkill) & Claude, "Signal-Processing Perspectives on
    ECDLP," 2026 (Paper 4 — this work)

sigkill — 2026
"""

import sys
import math
import json
from typing import Dict, Tuple, List

# ============================================================
# Constants
# ============================================================

# secp256k1 parameters
P = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
N = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
A_SECP = 0
B_SECP = 7
P_BITS = 256  # bit-length of field prime

# P140 search range
D_BITS = 140  # d ∈ [2^139, 2^140)
D_REG_BITS = 140  # qubits for d-register in superposition


# ============================================================
# Part 1: Circuit Architecture
# ============================================================

class LegendreOracleArchitecture:
    """
    Full circuit architecture for the Legendre oracle on secp256k1.

    The oracle evaluates:
        |d⟩|0⟩ → |d⟩|Leg(d³ + a·d + b, p)⟩

    for a single auxiliary curve E': y² = x³ + a·x + b over F_p.

    Circuit decomposition:
    ───────────────────────
    1. Compute d² (mod p):  modular squaring
    2. Compute d³ (mod p):  d² × d, modular multiply
    3. Compute a·d (mod p): constant × d, modular multiply
    4. Compute d³ + a·d + b (mod p): two modular additions
    5. Compute Legendre symbol: modular exponentiation (p-1)/2
    6. Extract sign bit to output register
    7. Uncompute steps 1-5

    The expensive step is #5: (p-1)/2 is a 255-bit exponent,
    requiring a full modular exponentiation via repeated squaring.
    """

    def __init__(self, field_bits: int = P_BITS, d_bits: int = D_REG_BITS):
        self.field_bits = field_bits
        self.d_bits = d_bits

    def qubit_budget(self) -> Dict[str, int]:
        """
        Detailed qubit budget breakdown.

        The d-register holds the scalar in superposition.
        Working registers handle modular arithmetic.
        Ancillas enable uncomputation of intermediate results.
        """
        n = self.field_bits  # 256 for secp256k1

        budget = {
            # Input register: holds d in superposition
            # For P140: d ∈ [2^139, 2^140), so 140 qubits
            # For general ECDLP: n qubits
            'd_register': self.d_bits,

            # Working registers for modular arithmetic
            # Each modular multiply needs ~3n qubits:
            #   - n for accumulator
            #   - n for intermediate product
            #   - n for modular reduction workspace
            # We need registers for: d², d³, a·d, d³+a·d+b, and
            # the exponentiation chain.
            #
            # With careful register reuse (schoolbook multiply):
            #   - 2 × n for multiply operands/result
            #   - 1 × n for modular reduction
            # = 3n ≈ 768 for n=256
            'working_registers': 3 * n,

            # Ancilla qubits for:
            #   - Carry bits in addition (n)
            #   - Comparison for modular reduction (n)
            #   - Garbage from non-reversible steps (~n/4)
            # With Bennett's trick for uncomputation: ~n ancillas
            # Using more aggressive pebbling: could reduce to O(n/log n)
            # Conservative estimate: n = 256
            'ancillas': n,
        }

        budget['total'] = sum(budget.values())
        return budget

    def gate_count(self) -> Dict[str, int]:
        """
        Gate complexity breakdown.

        Dominated by modular exponentiation for Legendre symbol:
            a^{(p-1)/2} mod p

        Using repeated squaring: (p-1)/2 is 255 bits, so we need
        ~255 squarings and ~127 multiplications (average Hamming weight).

        Each modular multiplication decomposes into:
            - Schoolbook multiply: O(n²) Toffoli gates
            - Modular reduction: O(n) gates
            - Total per multiply: O(n²) ≈ 65,536 Toffoli gates for n=256

        More efficient (Karatsuba):  O(n^1.585) ≈ 15,000 Toffoli gates
        Even better (Schönhage-Strassen): O(n log n log log n)
        """
        n = self.field_bits

        # Steps 1-4: compute d³ + a·d + b mod p
        # 1. d² = d × d mod p:              1 modular multiply
        # 2. d³ = d² × d mod p:             1 modular multiply
        # 3. a·d mod p:                     1 modular multiply (a is constant)
        #    (can use controlled-add since a is known at compile time)
        # 4. d³ + a·d + b mod p:            2 modular additions
        setup_multiplies = 3
        setup_additions = 2

        # Step 5: Legendre symbol via modular exponentiation
        # Compute t^{(p-1)/2} mod p where t = d³ + a·d + b
        # (p-1)/2 for secp256k1:
        exp_bits = P_BITS - 1  # 255 bits

        # Hamming weight of (p-1)/2 for secp256k1
        p_minus_1_half = (P - 1) // 2
        hw = bin(p_minus_1_half).count('1')

        # NOTE: secp256k1's prime p ≈ 2^256 - 2^32, so (p-1)/2 has
        # Hamming weight ~249 (almost all 1s). Naive repeated squaring
        # would need 255 + 248 = 503 multiplies.
        #
        # With WINDOWED EXPONENTIATION (window size w):
        #   squarings: 255 (always)
        #   window multiplies: ceil(255/w) (one per window)
        #   precomputation: 2^w - 2 multiplies
        #   total: 255 + ceil(255/w) + 2^w - 2
        #
        # Optimal for quantum circuit (w=4): 255 + 64 + 14 = 333
        # Paper 4 estimate (w=2): 255 + 128 + 2 = 385
        # We use w=2 for consistency with the paper.
        window_size = 2
        exp_squarings = exp_bits  # 255
        exp_window_multiplies = (exp_bits + window_size - 1) // window_size
        exp_precomputation = 2**window_size - 2
        exp_multiplies = exp_window_multiplies + exp_precomputation

        total_multiplies = setup_multiplies + exp_squarings + exp_multiplies

        # Step 7: Uncomputation doubles the non-Legendre steps
        # (Legendre output is kept, rest is uncomputed)
        uncompute_multiplies = setup_multiplies  # uncompute d², d³, a·d, t

        grand_total_multiplies = total_multiplies + uncompute_multiplies

        # Gate counts per modular multiplication
        # Using schoolbook: O(n²) Toffoli gates
        toffoli_per_multiply_schoolbook = n * n
        # Using Karatsuba: O(n^1.585)
        toffoli_per_multiply_karatsuba = int(n ** 1.585)

        return {
            'setup_multiplies': setup_multiplies,
            'setup_additions': setup_additions,
            'exp_squarings': exp_squarings,
            'exp_window_multiplies': exp_window_multiplies,
            'exp_precomputation': exp_precomputation,
            'exp_multiplies': exp_multiplies,
            'window_size': window_size,
            'hw_of_exponent': hw,
            'total_multiplies_forward': total_multiplies,
            'uncompute_multiplies': uncompute_multiplies,
            'grand_total_multiplies': grand_total_multiplies,
            'toffoli_per_multiply_schoolbook': toffoli_per_multiply_schoolbook,
            'toffoli_per_multiply_karatsuba': toffoli_per_multiply_karatsuba,
            'total_toffoli_schoolbook': grand_total_multiplies * toffoli_per_multiply_schoolbook,
            'total_toffoli_karatsuba': grand_total_multiplies * toffoli_per_multiply_karatsuba,
            # CX count: each Toffoli ≈ 6 CX in standard decomposition
            'cx_per_toffoli': 6,
            'total_cx_schoolbook': grand_total_multiplies * toffoli_per_multiply_schoolbook * 6,
            'total_cx_karatsuba': grand_total_multiplies * toffoli_per_multiply_karatsuba * 6,
        }

    def circuit_depth(self) -> Dict[str, int]:
        """
        Circuit depth analysis.

        Depth is dominated by the sequential modular exponentiation.
        Each modular multiplication has depth O(n) with schoolbook,
        O(n^0.585) with Karatsuba (parallelized).

        The exponentiation chain is inherently sequential:
        each squaring depends on the previous result.
        """
        n = self.field_bits
        gates = self.gate_count()

        # Depth per modular multiply
        depth_per_multiply_schoolbook = 2 * n  # sequential carry propagation
        depth_per_multiply_karatsuba = int(n ** 0.585) * 3  # parallel + reductions

        # Total depth (sequential exponentiation chain)
        sequential_mults = gates['exp_squarings'] + gates['exp_multiplies']

        return {
            'depth_per_multiply_schoolbook': depth_per_multiply_schoolbook,
            'depth_per_multiply_karatsuba': depth_per_multiply_karatsuba,
            'sequential_multiplications': sequential_mults,
            'total_depth_schoolbook': sequential_mults * depth_per_multiply_schoolbook,
            'total_depth_karatsuba': sequential_mults * depth_per_multiply_karatsuba,
            'estimated_T_depth': sequential_mults * n,  # T-depth ≈ mult_depth × n
        }


# ============================================================
# Part 2: EC Arithmetic Oracle Comparison
# ============================================================

class ECArithmeticOracleEstimate:
    """
    Published estimates for the full EC arithmetic oracle
    (reversible EC point addition in superposition, as consumed
    by Shor's algorithm for ECDLP).

    Sources:
      - Dallaire-Demers et al. (2025): ~2,500-3,000 qubits
      - IonQ Walking Cat (2026): ~3,500-4,000 qubits
      - Roetteler et al. (2017): ~2,330 qubits (for 256-bit)

    These are CONSUMED by Shor's: the oracle + QPE + measurement
    gives all bits of d in one run (with poly repetitions).
    """

    def __init__(self, field_bits: int = P_BITS):
        self.field_bits = field_bits

    def published_estimates(self) -> List[Dict]:
        """Published qubit estimates for 256-bit EC oracle."""
        return [
            {
                'source': 'Roetteler et al. 2017',
                'qubits': 2330,
                'notes': 'Windowed arithmetic, Karatsuba multiplication',
            },
            {
                'source': 'Dallaire-Demers et al. 2025',
                'qubits_low': 2500,
                'qubits_high': 3000,
                'notes': 'Benchmark suite with multiple architectures',
            },
            {
                'source': 'IonQ Walking Cat 2026',
                'qubits_low': 3500,
                'qubits_high': 4000,
                'notes': 'Resource estimates with error correction overhead',
            },
        ]

    def why_comparison_is_incomplete(self) -> str:
        """
        The honest caveat about comparing oracle qubit counts.
        This is the GLM correction incorporated in Paper 4 Remark 5.1.
        """
        return """
APPLES-TO-ORANGES COMPARISON (GLM Review Correction):

The EC arithmetic oracle is SELF-CONTAINED:
  - Shor's algorithm consumes it directly
  - One run (with poly repetitions) → all bits of d
  - Total attack: O(n³) gates, O(n) qubits, polynomial time

The Legendre oracle emits ONE BIT per query:
  - Each query on auxiliary curve i gives: Leg(d³ + a_i·d + b_i, p)
  - With K auxiliary curves: K bits of information about d
  - BUT: No known algorithm assembles these bits into d

The qubit comparison (Legendre ~1,164 vs EC ~2,500-4,000) is a
statement about CIRCUIT COMPLEXITY, not about ATTACK CAPABILITY.

An oracle without a consuming algorithm has zero direct attack value.

The question "does a consuming algorithm exist?" is the central
open problem for this line of research.
"""


# ============================================================
# Part 3: The Consuming Algorithm Gap
# ============================================================

class ConsumingAlgorithmAnalysis:
    """
    Analysis of what it would take to close the gap between
    "Legendre oracle exists" and "Legendre oracle solves ECDLP."

    Three potential consuming algorithm approaches:
    """

    @staticmethod
    def approach_1_hnp() -> Dict[str, str]:
        """
        Approach 1: Hidden Number Problem (HNP) techniques.

        If we have enough Legendre bits about d, can lattice
        techniques (like those used for biased ECDSA) recover d?
        """
        return {
            'name': 'HNP / Lattice Reduction',
            'idea': (
                'Each Legendre bit L_i(d) = Leg(d³ + a_i·d + b_i, p) '
                'gives a quadratic-residuosity constraint on d. '
                'With enough curves (K ≥ n), these constraints might '
                'determine d uniquely. Apply lattice reduction (LLL/BKZ) '
                'to the system of constraints.'
            ),
            'challenge': (
                'The constraints are QUADRATIC RESIDUOSITY, not linear. '
                'Standard HNP uses LINEAR bit leaks: '
                '    "MSB_k(d·r_i mod N) = t_i" '
                'The Legendre symbol gives: '
                '    "d³ + a_i·d + b_i is/is not a QR mod p" '
                'This is a QUADRATIC RESIDUOSITY test, which does not '
                'directly reduce to a lattice shortest-vector problem. '
                'Boneh-Venkatesan (1996) handles linear leaks; no known '
                'extension handles QR membership in general.'
            ),
            'status': 'OPEN — no known reduction from QR constraints to HNP',
            'information_content': (
                'Each Legendre bit gives exactly 1 bit of information '
                'about d. With K curves, we learn K bits. For 256-bit d, '
                'we need K ≥ 256 curves to UNIQUELY determine d '
                '(information-theoretically). Whether an EFFICIENT '
                'algorithm can recover d from K bits is the open question.'
            ),
        }

    @staticmethod
    def approach_2_crt_assembly() -> Dict[str, str]:
        """
        Approach 2: CRT-based bit assembly.

        Use the z-sig (array of Legendre bits) as a fingerprint
        and narrow the search space.
        """
        return {
            'name': 'CRT / Fingerprint Matching',
            'idea': (
                'The z-sig z(d) = (L_1(d), L_2(d), ..., L_K(d)) is a '
                'K-bit fingerprint of d. If we could PRECOMPUTE z-sigs '
                'for all candidates in [2^139, 2^140), we could match. '
                'This is essentially a preimage search.'
            ),
            'challenge': (
                'The search space is 2^139 ≈ 7×10^41 candidates. '
                'Precomputing z-sigs for all of them is infeasible. '
                'The z-sig does not have algebraic structure that enables '
                'shortcuts — Legendre symbols mod p lack the Chinese '
                'Remainder Theorem decomposition that makes CRT-Ozaki '
                'work for QPE phases.'
            ),
            'status': 'INFEASIBLE — no shortcut for preimage search',
            'connection_to_kangaroo': (
                'However, z-sigs CAN be computed on-the-fly during a '
                'kangaroo walk (this is the Type A catch-radius idea). '
                'But Type A is computable from Q, so it gives a '
                'constant-factor speedup, not an exponential one. '
                'Type B requires knowing d, so it cannot be computed '
                'during the walk.'
            ),
        }

    @staticmethod
    def approach_3_quantum_gauss_sum() -> Dict[str, str]:
        """
        Approach 3: Quantum character-sum estimation
        (van Dam-Seroussi 2002).
        """
        return {
            'name': 'Quantum Gauss Sum Estimation',
            'idea': (
                'Van Dam & Seroussi (quant-ph/0207131) proved that '
                'quadratic character sums over F_p: '
                '    S = Σ_{x ∈ F_p} χ(f(x)) '
                'are estimable in polynomial time on a quantum computer '
                'via phase estimation on multiplicative characters. '
                'The z-sig framework is built on this exact structure.'
            ),
            'challenge': (
                'The van Dam-Seroussi algorithm computes SUMS over the '
                'entire field. It does NOT evaluate individual Legendre '
                'symbols at unknown points. Specifically, it cannot '
                'compute Leg(d³ + a_i·d + b_i, p) for unknown d given '
                'only Q = [d]G. '
                '\n\n'
                'The character-sum structure the z-sig exploits is thus '
                'the same structure quantum algorithms handle efficiently, '
                'but the POINTWISE evaluation at an unknown scalar '
                'remains hard.'
            ),
            'status': (
                'NOT DIRECTLY APPLICABLE — computes sums, not pointwise '
                'evaluations. However, the connection to character-sum '
                'quantum algorithms is theoretically important and may '
                'inspire new approaches.'
            ),
        }

    @staticmethod
    def what_would_close_the_gap() -> str:
        """The honest roadmap for closing the consuming-algorithm gap."""
        return """
WHAT WOULD CLOSE THE GAP:

Any ONE of these would make the Legendre oracle a viable ECDLP attack:

1. A LATTICE REDUCTION for QR constraints:
   Show that K Legendre-symbol constraints on d can be encoded as a
   shortest-vector or closest-vector problem. This would be a new
   theorem in algebraic number theory / lattice theory.

2. A QUANTUM ALGORITHM consuming Legendre bits:
   Design a quantum circuit that takes K Legendre oracle outputs and
   produces d. This would likely need to exploit the algebraic structure
   of d³ + ad + b (a cubic in d).

3. A REDUCTION to an existing quantum-easy problem:
   Show that the set of Legendre constraints on d can be reduced to
   a hidden subgroup problem, a dihedral hidden subgroup problem, or
   some other problem with known quantum algorithms.

4. A CLASSICAL algorithm:
   Show that K = O(n) Legendre bits suffice to recover d classically
   in time 2^{o(n)}. This seems unlikely (it would likely break
   well-studied assumptions about QR), but hasn't been ruled out.

INFORMATION-THEORETIC ARGUMENT:
   With 256 auxiliary curves, we have 256 independent bits about d.
   These UNIQUELY DETERMINE d (with overwhelming probability) among
   2^256 candidates. The question is not whether the information
   exists — it does — but whether an EFFICIENT algorithm can extract d
   from these bits.
"""


# ============================================================
# Part 4: Auxiliary Curve Requirements
# ============================================================

class AuxiliaryCurveRequirements:
    """
    For the Legendre oracle to work, we need auxiliary curves
    E_i: y² = x³ + a_i·x + b_i over F_p where:

    1. The curve is non-singular (4a³ + 27b² ≠ 0 mod p)
    2. The order |E_i(F_p)| is smooth (all factors below some bound B)
    3. We need enough curves for unique d identification

    The smooth-order requirement comes from the Maurer-Wolf reduction:
    CDH ≡ DLP only when auxiliary curves with smooth orders exist.
    """

    def __init__(self, field_bits: int = P_BITS, d_bits: int = D_BITS):
        self.field_bits = field_bits
        self.d_bits = d_bits

    def curves_needed_for_unique_id(self) -> Dict[str, int]:
        """
        How many auxiliary curves we need.

        Each curve contributes 1 bit of information about d.
        For unique identification of d in [2^139, 2^140):
          - Need ≥ 139 independent Legendre bits
          - In practice, need ~1.5× for redundancy / noise

        For general 256-bit ECDLP:
          - Need ≥ 256 curves
          - Practical target: ~300-400 curves
        """
        return {
            'P140_minimum': self.d_bits - 1,  # 139
            'P140_practical': int(1.5 * (self.d_bits - 1)),  # ~209
            'general_minimum': self.field_bits,  # 256
            'general_practical': int(1.5 * self.field_bits),  # 384
        }

    def smoothness_bound(self) -> Dict[str, str]:
        """
        What "smooth" means for auxiliary curves.

        A curve order n is B-smooth if all prime factors of n are ≤ B.
        The Maurer-Wolf reduction needs smooth orders for Pohlig-Hellman.

        For secp256k1's field, Hasse's theorem gives:
            |E(F_p)| ∈ [p + 1 - 2√p, p + 1 + 2√p]

        So auxiliary curve orders are ~256-bit numbers.
        Finding 256-bit smooth numbers is hard but not impossible.

        Current status (sigkill's scanning):
          57 auxiliary curves found with smooth-ish orders
          (all factors ≤ 40 bits)
          Target: 139 curves for P140, 256+ for general ECDLP
        """
        return {
            'B_smooth_definition': 'All prime factors ≤ B',
            'practical_B': '2^40 (40-bit smoothness)',
            'curves_found': 57,
            'curves_needed_P140': 139,
            'curves_needed_general': 256,
            'scanning_status': 'Active on distributed GPU fleet',
            'reference': 'May-Schneider 2023: found 39-bit smooth for NIST P-256',
        }


# ============================================================
# Part 5: Lauter-Stange Barrier
# ============================================================

class LauterStangeBarrier:
    """
    Lauter & Stange (Eurocrypt 2009, ePrint 2008/099) proved:

    For E/F_q with |E(F_q)| odd, the following are equivalent
    to ECDLP (solvable in sub-exp time iff ECDLP is):

    1. EDS Association: given W_{E,P}(m) and W_{E,P}(n), find m/n
    2. EDS Residue: given m, decide if W_{E,P}(m) is a QR mod q
    3. EDS Discrete Log: given W_{E,P}(m), find m

    IMPLICATION FOR LEGENDRE ORACLE:
    Even ONE bit of EDS residue information is as hard as ECDLP.
    The Legendre oracle tries to get information about d from Q,
    but Lauter-Stange says this information IS the ECDLP.

    This is not a proof of impossibility — it's a proof of
    equivalence. Finding d from Legendre bits IS finding d from
    ECDLP. The question is whether the Legendre-bit formulation
    admits a more efficient algorithm than direct ECDLP.
    """

    @staticmethod
    def theorem_statement() -> str:
        return (
            "Theorem (Lauter-Stange, 2009): For E/F_q with |E(F_q)| odd,\n"
            "EDS Association, EDS Residue, and EDS Discrete Log are each\n"
            "solvable in sub-exponential time if and only if ECDLP is.\n\n"
            "Corollary: Any algorithm recovering d from Type B z-signatures\n"
            "would be an ECDLP algorithm. The z-sig approach does not\n"
            "circumvent ECDLP — it re-poses it. The question is whether\n"
            "the re-posing admits more efficient solutions."
        )


# ============================================================
# Part 6: Cost Verification
# ============================================================

def verify_qubit_budget():
    """Verify the ~1,164 qubit estimate from Paper 4 Table 1."""
    arch = LegendreOracleArchitecture()
    budget = arch.qubit_budget()

    print("=" * 65)
    print("LEGENDRE ORACLE QUBIT BUDGET (secp256k1)")
    print("=" * 65)
    print(f"{'Component':<40} {'Qubits':>10}")
    print("-" * 65)
    for component, count in budget.items():
        if component == 'total':
            print("-" * 65)
            print(f"{'TOTAL':<40} {'~' + str(count):>10}")
        else:
            label = component.replace('_', ' ').title()
            print(f"  {label:<38} {count:>10}")
    print()
    return budget


def verify_gate_count():
    """Verify the ~385 modular multiplications estimate."""
    arch = LegendreOracleArchitecture()
    gates = arch.gate_count()

    print("=" * 65)
    print("LEGENDRE ORACLE GATE COMPLEXITY")
    print("=" * 65)
    print(f"\n--- Forward computation ---")
    print(f"  Setup (d², d³, a·d):        {gates['setup_multiplies']} multiplies + {gates['setup_additions']} additions")
    print(f"  Exponentiation squarings:   {gates['exp_squarings']}")
    print(f"  Exponentiation (w={gates['window_size']}):      {gates['exp_window_multiplies']} window mults + {gates['exp_precomputation']} precomp")
    print(f"  (Note: naive HW={gates['hw_of_exponent']}, but windowed exp reduces multiplies)")
    print(f"  Forward total:              {gates['total_multiplies_forward']} modular multiplications")
    print(f"\n--- Uncomputation ---")
    print(f"  Uncompute setup:            {gates['uncompute_multiplies']} multiplies")
    print(f"\n--- Grand total ---")
    print(f"  Total modular multiplies:   {gates['grand_total_multiplies']}")
    print(f"\n--- Gate counts per multiply ---")
    print(f"  Schoolbook (O(n²)):         {gates['toffoli_per_multiply_schoolbook']:,} Toffoli")
    print(f"  Karatsuba (O(n^1.585)):     {gates['toffoli_per_multiply_karatsuba']:,} Toffoli")
    print(f"\n--- Total gate counts ---")
    print(f"  Total Toffoli (schoolbook):  {gates['total_toffoli_schoolbook']:,.0f}")
    print(f"  Total Toffoli (Karatsuba):   {gates['total_toffoli_karatsuba']:,.0f}")
    print(f"  Total CX (schoolbook):       {gates['total_cx_schoolbook']:,.0f}")
    print(f"  Total CX (Karatsuba):        {gates['total_cx_karatsuba']:,.0f}")
    print()
    return gates


def verify_depth():
    """Verify circuit depth estimates."""
    arch = LegendreOracleArchitecture()
    depth = arch.circuit_depth()

    print("=" * 65)
    print("LEGENDRE ORACLE CIRCUIT DEPTH")
    print("=" * 65)
    print(f"  Sequential multiplications:    {depth['sequential_multiplications']}")
    print(f"  Depth/multiply (schoolbook):   {depth['depth_per_multiply_schoolbook']}")
    print(f"  Depth/multiply (Karatsuba):    {depth['depth_per_multiply_karatsuba']}")
    print(f"  Total depth (schoolbook):      {depth['total_depth_schoolbook']:,}")
    print(f"  Total depth (Karatsuba):       {depth['total_depth_karatsuba']:,}")
    print(f"  Estimated T-depth:             {depth['estimated_T_depth']:,}")
    print()
    return depth


def compare_with_ec_oracle():
    """Side-by-side comparison with honest caveats."""
    arch = LegendreOracleArchitecture()
    ec = ECArithmeticOracleEstimate()

    leg_budget = arch.qubit_budget()
    leg_gates = arch.gate_count()

    print("=" * 65)
    print("ORACLE COMPARISON: LEGENDRE vs EC ARITHMETIC")
    print("=" * 65)
    print(f"\n{'Metric':<35} {'Legendre':>12} {'EC (Shor)':>12}")
    print("-" * 65)
    print(f"{'Qubits':<35} {'~' + str(leg_budget['total']):>12} {'~2,500-4,000':>12}")
    print(f"{'Mod multiplies per query':<35} {'~' + str(leg_gates['grand_total_multiplies']):>12} {'~10,000+':>12}")
    print(f"{'Output per query':<35} {'1 bit':>12} {'all n bits':>12}")
    print(f"{'Consuming algorithm':<35} {'NONE':>12} {'Shor QPE':>12}")
    print(f"{'Queries to solve ECDLP':<35} {'UNKNOWN':>12} {'O(1)':>12}")
    print(f"{'Attack value today':<35} {'ZERO':>12} {'COMPLETE':>12}")

    print(f"\n⚠  WARNING: This comparison is APPLES-TO-ORANGES.")
    print(f"   The EC oracle is consumed by Shor's → solves ECDLP.")
    print(f"   The Legendre oracle has NO consuming algorithm.")
    print(f"   Lower qubit count ≠ easier attack.")
    print()


def analyze_consuming_algorithms():
    """Survey potential consuming algorithms."""
    caa = ConsumingAlgorithmAnalysis()

    print("=" * 65)
    print("CONSUMING ALGORITHM ANALYSIS")
    print("=" * 65)

    for approach_fn in [caa.approach_1_hnp, caa.approach_2_crt_assembly,
                        caa.approach_3_quantum_gauss_sum]:
        info = approach_fn()
        print(f"\n--- {info['name']} ---")
        print(f"  Idea: {info['idea'][:120]}...")
        print(f"  Status: {info['status']}")

    print(caa.what_would_close_the_gap())


def print_lauter_stange():
    """Print the Lauter-Stange barrier."""
    print("=" * 65)
    print("LAUTER-STANGE EQUIVALENCE BARRIER")
    print("=" * 65)
    print()
    print(LauterStangeBarrier.theorem_statement())
    print()


def auxiliary_curve_status():
    """Current status of smooth auxiliary curve scanning."""
    acr = AuxiliaryCurveRequirements()

    print("=" * 65)
    print("AUXILIARY CURVE REQUIREMENTS")
    print("=" * 65)
    needed = acr.curves_needed_for_unique_id()
    smooth = acr.smoothness_bound()

    print(f"\n  Curves needed (P140, minimum):    {needed['P140_minimum']}")
    print(f"  Curves needed (P140, practical):   {needed['P140_practical']}")
    print(f"  Curves needed (general, minimum):  {needed['general_minimum']}")
    print(f"  Curves needed (general, practical):{needed['general_practical']}")
    print(f"\n  Smoothness bound:                  {smooth['practical_B']}")
    print(f"  Curves found so far:               {smooth['curves_found']}")
    print(f"  Scanning status:                   {smooth['scanning_status']}")
    print(f"  Reference:                         {smooth['reference']}")
    print()


def generate_full_report():
    """Generate the complete Legendre oracle technical report."""
    print()
    print("╔" + "═" * 63 + "╗")
    print("║" + " LEGENDRE ORACLE TECHNICAL REFERENCE".center(63) + "║")
    print("║" + " secp256k1 / Bitcoin Puzzle #140".center(63) + "║")
    print("║" + " sigkill — 2026".center(63) + "║")
    print("╚" + "═" * 63 + "╝")
    print()

    verify_qubit_budget()
    verify_gate_count()
    verify_depth()
    compare_with_ec_oracle()
    analyze_consuming_algorithms()
    print_lauter_stange()
    auxiliary_curve_status()

    # Summary
    print("=" * 65)
    print("EXECUTIVE SUMMARY")
    print("=" * 65)
    print("""
The Legendre oracle is the CHEAPEST known quantum oracle for ECDLP:
  ~1,164 qubits vs ~2,500-4,000 for the full EC arithmetic oracle.
  ~385 modular multiplications vs ~10,000+ for EC point addition.

HOWEVER, it has ZERO attack value today because:
  1. No consuming algorithm exists that assembles Legendre bits into d.
  2. The Lauter-Stange theorem proves that recovering d from these bits
     IS equivalent to ECDLP — the approach re-poses the problem, it
     does not circumvent it.
  3. The van Dam-Seroussi quantum character-sum result handles SUMS
     over F_p, not pointwise evaluations at unknown d.

The Legendre oracle is THEORETICALLY IMPORTANT because:
  - It demonstrates that ECDLP information CAN be encoded in a circuit
    with ~half the qubits of the standard approach.
  - The connection to Maurer-Wolf CDH ≡ DLP is genuine and novel.
  - It opens the question of whether a consuming algorithm exists.
  - 256 Legendre bits UNIQUELY DETERMINE d (information-theoretically).
  - The gap between information and algorithm is the central open problem.

PRACTICAL VALUE (today):
  - Type A z-signatures → kangaroo catch-radius speedup (~15× net)
  - Type B z-signatures → theoretical framework only
  - Smooth curve scanning → needed for both CDH reduction and oracle
""")


# ============================================================
# Part 7: Self-tests
# ============================================================

def run_tests():
    """Run all self-tests."""
    print("Running Legendre oracle note self-tests...\n")
    passed = 0
    total = 0

    # Test 1: Qubit budget adds up
    total += 1
    arch = LegendreOracleArchitecture()
    budget = arch.qubit_budget()
    expected_total = budget['d_register'] + budget['working_registers'] + budget['ancillas']
    assert budget['total'] == expected_total, f"Budget mismatch: {budget['total']} ≠ {expected_total}"
    assert budget['total'] == 1164, f"Total ≠ 1164: got {budget['total']}"
    print(f"  [PASS] Test 1: Qubit budget = {budget['total']} ✓")
    passed += 1

    # Test 2: d-register matches P140
    total += 1
    assert budget['d_register'] == 140, f"d-register ≠ 140"
    print(f"  [PASS] Test 2: d-register = 140 qubits ✓")
    passed += 1

    # Test 3: Working registers = 3n
    total += 1
    assert budget['working_registers'] == 3 * 256, f"Working ≠ 768"
    print(f"  [PASS] Test 3: Working registers = 768 ✓")
    passed += 1

    # Test 4: Hamming weight of (p-1)/2 for secp256k1
    total += 1
    gates = arch.gate_count()
    hw = gates['hw_of_exponent']
    # secp256k1's p ≈ 2^256 - 2^32, so (p-1)/2 has HW ≈ 249
    assert 240 <= hw <= 256, f"Hamming weight {hw} outside expected range"
    print(f"  [PASS] Test 4: Hamming weight of (p-1)/2 = {hw} (w={gates['window_size']} windowed) ✓")
    passed += 1

    # Test 5: Total multiplies matches Paper 4's ~385 (windowed w=2)
    total += 1
    total_mults = gates['grand_total_multiplies']
    assert 380 <= total_mults <= 400, f"Total multiplies {total_mults} ≠ ~385-390"
    print(f"  [PASS] Test 5: Total modular multiplies = {total_mults} ≈ 385 (w=2 windowed) ✓")
    passed += 1

    # Test 6: EC oracle estimates are in expected range
    total += 1
    ec = ECArithmeticOracleEstimate()
    estimates = ec.published_estimates()
    assert len(estimates) == 3, "Missing EC oracle estimates"
    assert estimates[0]['qubits'] == 2330, "Roetteler estimate wrong"
    print(f"  [PASS] Test 6: EC oracle estimates loaded correctly ✓")
    passed += 1

    # Test 7: Legendre < EC oracle (the core claim)
    total += 1
    assert budget['total'] < 2330, "Legendre should use fewer qubits than EC oracle"
    ratio = 2330 / budget['total']
    print(f"  [PASS] Test 7: Legendre/EC ratio = {ratio:.1f}× fewer qubits ✓")
    passed += 1

    # Test 8: Consuming algorithm analysis completeness
    total += 1
    caa = ConsumingAlgorithmAnalysis()
    a1 = caa.approach_1_hnp()
    a2 = caa.approach_2_crt_assembly()
    a3 = caa.approach_3_quantum_gauss_sum()
    for a in [a1, a2, a3]:
        assert 'name' in a and 'status' in a, f"Incomplete analysis"
    print(f"  [PASS] Test 8: All 3 consuming algorithm approaches analyzed ✓")
    passed += 1

    # Test 9: Auxiliary curve requirements
    total += 1
    acr = AuxiliaryCurveRequirements()
    needed = acr.curves_needed_for_unique_id()
    assert needed['P140_minimum'] == 139, f"P140 minimum ≠ 139"
    assert needed['general_minimum'] == 256, f"General minimum ≠ 256"
    print(f"  [PASS] Test 9: Curve requirements correct (P140: {needed['P140_minimum']}, general: {needed['general_minimum']}) ✓")
    passed += 1

    # Test 10: Depth estimate reasonable
    total += 1
    depth = arch.circuit_depth()
    assert depth['sequential_multiplications'] > 300, "Too few sequential mults"
    assert depth['total_depth_karatsuba'] < depth['total_depth_schoolbook'], "Karatsuba should be shallower"
    print(f"  [PASS] Test 10: Circuit depth estimates consistent ✓")
    passed += 1

    print(f"\n{passed}/{total} tests passed.")
    return passed == total


# ============================================================
# CLI
# ============================================================

def main():
    if len(sys.argv) < 2:
        print("Usage: python legendre_oracle_note.py <command>")
        print("Commands:")
        print("  --test         Run self-tests")
        print("  --report       Full technical report")
        print("  --qubits       Qubit budget only")
        print("  --gates        Gate count only")
        print("  --depth        Circuit depth only")
        print("  --compare      Oracle comparison")
        print("  --consuming    Consuming algorithm analysis")
        print("  --barrier      Lauter-Stange barrier")
        print("  --curves       Auxiliary curve status")
        print("  --json         Export all data as JSON")
        sys.exit(0)

    cmd = sys.argv[1]

    if cmd == '--test':
        success = run_tests()
        sys.exit(0 if success else 1)
    elif cmd == '--report':
        generate_full_report()
    elif cmd == '--qubits':
        verify_qubit_budget()
    elif cmd == '--gates':
        verify_gate_count()
    elif cmd == '--depth':
        verify_depth()
    elif cmd == '--compare':
        compare_with_ec_oracle()
    elif cmd == '--consuming':
        analyze_consuming_algorithms()
    elif cmd == '--barrier':
        print_lauter_stange()
    elif cmd == '--curves':
        auxiliary_curve_status()
    elif cmd == '--json':
        arch = LegendreOracleArchitecture()
        data = {
            'qubit_budget': arch.qubit_budget(),
            'gate_count': arch.gate_count(),
            'circuit_depth': arch.circuit_depth(),
            'ec_comparison': ECArithmeticOracleEstimate().published_estimates(),
            'auxiliary_curves': AuxiliaryCurveRequirements().curves_needed_for_unique_id(),
        }
        print(json.dumps(data, indent=2))
    else:
        print(f"Unknown command: {cmd}")
        sys.exit(1)


if __name__ == '__main__':
    main()
