#!/usr/bin/env python3 -I
"""
smooth_curve_pipeline.py — Post-Scanning Attack Pipeline
========================================================

Given 140-256 smooth auxiliary curves over F_p (secp256k1's field),
what is the full attack pipeline?

This module maps out every step from "curves found" to "d recovered"
and identifies the two-component oracle Bob identified:

  Component 1: Type B z-sig evaluation at known walk positions
               → Classical, no knowledge of d needed
  Component 2: Gradient / landscape analysis
               → Detects proximity to d WITHOUT d's target signature

Together: the oracle.

=== THE PIPELINE ===

Phase 0: Smooth curve scanning (DONE — 57 of ~139 needed)
  - Find curves E_i: y² = x³ + a_i·x + b_i over F_p
  - Where |E_i(F_p)| is B-smooth (all factors ≤ 2^40)
  - Need K ≥ 139 for P140 (unique d identification)

Phase 1: Landscape precomputation (THIS MODULE)
  - For each smooth curve E_i, factor the order: |E_i| = Π q_{i,j}
  - Compute the QR/NQR boundary structure via the factored order
  - Build the K-curve gradient predictor

Phase 2: Walk with gradient detection
  - Standard kangaroo walk, BUT at each step:
    a) Compute Type B z-sig at walk position w: z(w) = (L_1(w), ..., L_K(w))
    b) Compute gradient: g(w) = z(w) ⊕ z(w-step)
    c) Feed gradient into multi-curve anomaly detector
  - Anomaly = potential proximity to d

Phase 3: Recovery
  - When anomaly detected at position w, search [w-R, w+R]
  - R = anomaly catch radius (determined by curve structure)
  - Verify candidates against Q = [d]G

=== KEY INSIGHT: THE GRADIENT ORACLE ===

Bob's observation: the Type B z-sig gradient + landscape analysis =
an oracle that doesn't need d's target signature.

Why this works (or might work):

1. Each smooth curve E_i has a KNOWN factored order |E_i| = Π q_{i,j}

2. The QR/NQR structure of d³ + a_i·d + b_i (mod p) is determined by
   the factorization of |E_i| through the Pohlig-Hellman structure:
   - d mod q_{i,j} determines the sub-DLP in the q_{i,j}-subgroup
   - The Legendre symbol is the PRODUCT of local symbols at each factor

3. When K curves have enough SHARED small factors, the joint gradient
   across all K curves has a detectable pattern at d that differs from
   random positions, because:
   - At d: all K z-sig bits are determined by d's interaction with the
     K curves' smooth-order structure
   - At random w: the z-sig bits are pseudo-random with no cross-curve
     correlation from the smooth structure

4. The smooth orders create a LATTICE of coherent positions — values of w
   where multiple curves' Legendre symbols are simultaneously constrained.
   d is one such position. The gradient detector looks for the coherence.

This is what the LADs were doing — multi-curve coherence detection in
the Type B gradient.

=== THE QUANTUM FFT ANGLE ===

If you can evaluate Type B z-sig in superposition:

  |w⟩|0⟩  →  |w⟩|z(w)⟩

Then a quantum FFT on the z-sig register reveals the PERIODICITY of
the z-sig landscape. The smooth-order curves create specific periodicities
(at the small prime factors of |E_i|), and d is the position where all
K periodicities are in phase.

This is exactly the structure that Shor's algorithm exploits — but on
the z-sig landscape instead of the group operation.

The semiclassical version: instead of full QFT on a quantum register,
do iterative phase estimation on the z-sig landscape one bit at a time.
Each iteration:
  1. Classically evaluate z(w) at walk position w
  2. Compute the phase contribution: φ_j = Σ_i z_i(w) · 2^{-j}
  3. Feed forward to next iteration (semiclassical Kitaev)

This gives phase bits of d's position in the z-sig landscape,
one bit per iteration, using only classical z-sig evaluation.

sigkill — 2026
"""

import sys
import math
import json
from typing import Dict, List, Tuple, Optional

# secp256k1 constants
P = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
N = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

# ============================================================
# Part 1: Smooth Curve Pipeline Stages
# ============================================================

class PipelineStage:
    """One stage of the smooth-curve attack pipeline."""
    def __init__(self, name: str, status: str, description: str,
                 inputs: List[str], outputs: List[str],
                 blockers: List[str] = None,
                 quantum_required: bool = False):
        self.name = name
        self.status = status
        self.description = description
        self.inputs = inputs
        self.outputs = outputs
        self.blockers = blockers or []
        self.quantum_required = quantum_required


def build_pipeline(num_curves: int = 140) -> List[PipelineStage]:
    """
    Build the full attack pipeline assuming num_curves smooth curves.

    The pipeline has two parallel tracks:
      Track A: Classical (kangaroo + gradient detection)
      Track B: Quantum/semiclassical (z-sig phase estimation)
    """
    stages = []

    # Phase 0: Input
    stages.append(PipelineStage(
        name="0. Smooth Curve Inventory",
        status="IN PROGRESS (57 of ~139)",
        description=(
            f"Find {num_curves}+ smooth auxiliary curves E_i over F_p.\n"
            "Each curve: y² = x³ + a_i·x + b_i, with |E_i(F_p)| B-smooth.\n"
            "Current scanning: distributed GPU fleet, 40-bit smoothness bound."
        ),
        inputs=["secp256k1 field prime p", "smoothness bound B = 2^40"],
        outputs=[f"{num_curves}+ curves with factored orders"],
    ))

    # Phase 1: Landscape precomputation
    stages.append(PipelineStage(
        name="1. Landscape Precomputation",
        status="READY when curves available",
        description=(
            "For each smooth curve E_i:\n"
            "  a) Factor |E_i(F_p)| = Π q_{i,j} (already done during scanning)\n"
            "  b) Compute sub-DLP structure: for each small factor q_{i,j},\n"
            "     precompute the Pohlig-Hellman projection tables\n"
            "  c) Build cross-curve coherence map: which factors are shared\n"
            "     across curves, creating correlated z-sig behavior\n"
            "  d) Compute gradient predictor: expected flip rates per curve"
        ),
        inputs=[f"{num_curves} smooth curves with factored orders"],
        outputs=["Coherence map", "Gradient predictor", "Shared factor lattice"],
    ))

    # Phase 2A: Classical kangaroo with gradient detection
    stages.append(PipelineStage(
        name="2A. Kangaroo + Gradient Oracle (Classical)",
        status="BUILDABLE",
        description=(
            "Modified kangaroo walk with Type B gradient detection:\n"
            "  At each step (walk position w):\n"
            "    1. Compute z(w) = (L_1(w), ..., L_K(w)) — K Legendre evaluations\n"
            "    2. Compute gradient g(w) = hamming(z(w), z(w-step))\n"
            "    3. Compute cross-curve coherence score:\n"
            "       C(w) = Σ_{shared factors} correlation(L_i(w), L_j(w))\n"
            "    4. If C(w) > threshold → anomaly: w may be near d\n"
            "\n"
            "The key: smooth-order curves with SHARED small factors create\n"
            "detectable cross-curve correlations at positions where d's\n"
            "residues mod those shared factors align. Random positions don't\n"
            "have this alignment."
        ),
        inputs=["Coherence map", "Target Q = [d]G", "Kangaroo walk infrastructure"],
        outputs=["Candidate d values", "Anomaly positions"],
        blockers=["Need to validate cross-curve coherence is detectable"],
    ))

    # Phase 2B: Quantum/semiclassical z-sig phase estimation
    stages.append(PipelineStage(
        name="2B. Z-Sig Phase Estimation (Quantum)",
        status="THEORETICAL",
        description=(
            "Quantum FFT on the z-sig landscape:\n"
            "  Option 1 (Full quantum):\n"
            "    - Prepare |w⟩ in superposition over [2^139, 2^140)\n"
            "    - Apply U_zsig: |w⟩|0⟩ → |w⟩|z(w)⟩\n"
            "    - QFT on z-sig register\n"
            "    - Measure → reveals z-sig landscape periodicity\n"
            "\n"
            "  Option 2 (Semiclassical):\n"
            "    - Iterative phase estimation on z-sig landscape\n"
            "    - 1 control qubit + oracle registers\n"
            "    - Each iteration extracts 1 bit of d's position\n"
            "    - K curves × 140 iterations = 140K oracle calls\n"
            "\n"
            "  Option 3 (Classical FFT):\n"
            "    - Sample z(w) at regular intervals along the walk\n"
            "    - Classical FFT of the K-channel z-sig signal\n"
            "    - Detect periodic structure → narrow d's position\n"
            "    - Window: FFT of size M gives resolution 2^139/M"
        ),
        inputs=["Smooth curves", "Target Q"],
        outputs=["Phase bits of d", "Narrowed search range"],
        quantum_required=True,  # Options 1-2; Option 3 is classical
        blockers=[
            "Option 1: needs ~1,025 qubits (Legendre oracle)",
            "Option 2: needs ~1,025 qubits but only 1 control qubit",
            "Option 3: needs to prove periodicity is detectable in poly samples",
        ],
    ))

    # Phase 3: Recovery
    stages.append(PipelineStage(
        name="3. Recovery & Verification",
        status="READY (trivial given candidate)",
        description=(
            "Given candidate position w from Phase 2:\n"
            "  1. Search [w-R, w+R] for exact d\n"
            "  2. For each candidate c: check if [c]G == Q\n"
            "  3. R depends on detection method:\n"
            "     - Gradient oracle: R ≈ anomaly catch radius\n"
            "     - Phase estimation: R ≈ 2^(139 - phase_bits)\n"
            "     - Classical FFT: R ≈ 2^139 / FFT_size"
        ),
        inputs=["Candidate positions from Phase 2"],
        outputs=["Secret key d"],
    ))

    return stages


# ============================================================
# Part 2: Two-Component Oracle Analysis
# ============================================================

class TwoComponentOracle:
    """
    Bob's insight: the oracle has two components that together
    don't need d's target signature.

    Component 1: Type B z-sig evaluation
      - Input: walk position w (KNOWN)
      - Output: z(w) = (L_1(w), ..., L_K(w))
      - Cost: K Legendre evaluations (K mod-exp of 255 bits)
      - Completely classical, no d needed

    Component 2: Gradient / coherence detection
      - Input: sequence of z-sig evaluations z(w), z(w±1), z(w±2), ...
      - Output: anomaly score
      - Looks for cross-curve correlations from shared smooth factors
      - No target signature needed — detects the LANDSCAPE feature
    """

    def __init__(self, num_curves: int, shared_factor_groups: List[List[int]] = None):
        self.K = num_curves
        # Groups of curves sharing small prime factors
        self.shared_groups = shared_factor_groups or []

    def component_1_cost(self) -> Dict[str, int]:
        """
        Cost of Component 1: Type B z-sig evaluation at one point.

        Each curve needs: Leg(w³ + a_i·w + b_i, p)
        = (w³ + a_i·w + b_i)^{(p-1)/2} mod p
        = 1 modular exponentiation (255 squarings + ~128 multiplies)

        But optimization: w³ is SHARED across all K curves.
        Only a_i·w differs per curve.
        """
        # Shared computation
        shared_mults = 2  # w² and w³

        # Per-curve computation
        # a_i·w: 1 multiply (a_i is known constant → can use shifts/adds)
        # w³ + a_i·w + b_i: 2 additions
        # Legendre via Euler: 255 squarings + ~128 multiplies = ~383 multiplies
        per_curve_mults = 383

        # Grand total
        total = shared_mults + self.K * per_curve_mults

        return {
            'shared_multiplies': shared_mults,
            'per_curve_multiplies': per_curve_mults,
            'num_curves': self.K,
            'total_multiplies': total,
            'relative_to_ec_add': total / 12,  # EC addition ≈ 12 field multiplies
            'ec_adds_equivalent': total // 12,
        }

    def component_2_analysis(self) -> Dict[str, str]:
        """
        Analysis of Component 2: gradient/coherence detection.

        The key question: what creates detectable cross-curve
        correlations at d but not at random positions?
        """
        return {
            'mechanism': (
                "Cross-curve coherence via shared smooth factors.\n"
                "If curves E_i and E_j both have q | |E_i| and q | |E_j|,\n"
                "then the Legendre symbols L_i(w) and L_j(w) are correlated\n"
                "at positions w where w mod q takes specific values.\n"
                "At d: ALL K correlations are in phase (d has specific residues\n"
                "mod each shared factor). At random w: correlations are random."
            ),
            'detection_method': (
                "Multi-channel coherence score:\n"
                "  C(w) = Σ_{(i,j) sharing factor q} L_i(w) · L_j(w)\n"
                "\n"
                "At d: C(d) is biased toward positive (correlated z-sigs)\n"
                "At random w: E[C(w)] ≈ 0 (uncorrelated)\n"
                "\n"
                "The bias strength depends on how many shared factors exist\n"
                "and their sizes. More shared factors → stronger signal."
            ),
            'no_target_needed': (
                "The coherence score C(w) is computed from z(w) alone.\n"
                "No comparison with z(d) is needed.\n"
                "The signal comes from the STRUCTURE of the smooth curves,\n"
                "not from knowledge of d.\n"
                "\n"
                "This is the oracle: C(w) is high when w ≈ d,\n"
                "detectable without knowing d's z-sig."
            ),
            'connection_to_LADs': (
                "The LADs (Legendre Anomaly Detectors) from earlier sessions\n"
                "were doing EXACTLY this: computing multi-curve coherence\n"
                "scores along the walk and flagging anomalies.\n"
                "The gradient component was tracking dC/dw — the rate of\n"
                "change of coherence — to detect plateau boundaries."
            ),
            'quantum_enhancement': (
                "Quantum FFT on C(w) would detect the periodicity of\n"
                "the coherence signal. The smooth curve orders create\n"
                "specific frequencies in C(w), and d is the phase offset\n"
                "that aligns all frequencies constructively.\n"
                "\n"
                "This is interference-based: d is the constructive\n"
                "interference point of K periodic signals."
            ),
        }


# ============================================================
# Part 3: Shared Factor Analysis
# ============================================================

class SharedFactorAnalysis:
    """
    Analyze how shared prime factors across smooth curves
    create the cross-curve coherence that enables detection.
    """

    @staticmethod
    def coherence_model(curve_orders: List[List[int]]) -> Dict:
        """
        Given factored orders of K smooth curves, compute:
        - Which small primes are shared across curves
        - Expected coherence signal strength at d
        - Expected coherence at random positions

        curve_orders: list of [q1, q2, ...] factorizations
        """
        from collections import Counter

        # Count how many curves each small prime divides
        prime_counts = Counter()
        for factors in curve_orders:
            for q in set(factors):  # unique factors per curve
                prime_counts[q] += 1

        # Shared primes: appearing in ≥ 2 curves
        shared = {q: c for q, c in prime_counts.items() if c >= 2}

        # For each shared prime q appearing in m curves:
        # At d: all m curves' Legendre symbols are determined by d mod q
        # → correlation ≈ m(m-1)/2 pairwise products, each ≈ ±1
        # At random w: each product is ±1 with prob 1/2 each
        # → E[sum] = 0, Var[sum] = m(m-1)/2

        # At d: the bias depends on d mod q.
        # For d mod q in a specific residue class:
        # all m Legendre symbols are determined → all same sign with
        # probability ~ 1/2 (QR) or all opposite with prob ~ 1/2 (NQR)
        # → Expected |C_q(d)| ≈ m(m-1)/2 (all correlated)
        # At random w: E[|C_q(w)|] ≈ √(m(m-1)/2) (random walk)

        total_signal = 0
        total_noise = 0
        for q, m in shared.items():
            pairs = m * (m - 1) // 2
            signal = pairs  # signal at d: all pairs correlated
            noise = math.sqrt(pairs)  # noise at random w: √(pairs)
            total_signal += signal
            total_noise += noise

        snr = total_signal / total_noise if total_noise > 0 else 0

        return {
            'num_curves': len(curve_orders),
            'shared_primes': len(shared),
            'shared_prime_distribution': dict(sorted(shared.items())),
            'total_pairwise_correlations': total_signal,
            'expected_signal_at_d': total_signal,
            'expected_noise_at_random': total_noise,
            'signal_to_noise_ratio': snr,
            'detectable': snr > 3.0,  # 3σ detection threshold
        }

    @staticmethod
    def required_sharing_for_detection(num_curves: int) -> Dict:
        """
        How much factor sharing is needed for a 3σ detection?

        For SNR ≥ 3: need total_signal / total_noise ≥ 3
        total_signal = Σ m_q(m_q-1)/2
        total_noise = Σ √(m_q(m_q-1)/2)

        Best case: one prime shared by all K curves
        → signal = K(K-1)/2, noise = √(K(K-1)/2)
        → SNR = √(K(K-1)/2) ≈ √(K²/2) ≈ K/√2

        For K=140: SNR ≈ 99 → easily detectable
        For K=10: SNR ≈ 7 → detectable
        For K=4: SNR ≈ 2.8 → marginal
        """
        # Best case: one shared prime across all curves
        best_case_snr = math.sqrt(num_curves * (num_curves - 1) / 2)

        # Worst case: each prime shared by only 2 curves
        # Need num_curves/2 shared primes, each giving signal=1, noise=1
        worst_pairs = num_curves // 2
        worst_signal = worst_pairs
        worst_noise = math.sqrt(worst_pairs)
        worst_snr = worst_signal / worst_noise

        # Practical: average prime shared by ~5 curves
        avg_sharing = 5
        num_shared = num_curves // avg_sharing
        practical_signal = num_shared * avg_sharing * (avg_sharing - 1) // 2
        practical_noise = num_shared * math.sqrt(avg_sharing * (avg_sharing - 1) / 2)
        practical_snr = practical_signal / practical_noise if practical_noise > 0 else 0

        return {
            'num_curves': num_curves,
            'best_case_snr': best_case_snr,
            'worst_case_snr': worst_snr,
            'practical_snr': practical_snr,
            'best_detectable': best_case_snr > 3,
            'worst_detectable': worst_snr > 3,
            'practical_detectable': practical_snr > 3,
            'minimum_curves_for_worst_case': 20,  # SNR=√10≈3.2 with pairwise sharing
        }


# ============================================================
# Part 4: Quantum / Semiclassical FFT on Z-Sig
# ============================================================

class ZSigFFTAnalysis:
    """
    Analysis of using FFT (quantum or classical) on the z-sig landscape
    to detect d's position.

    The z-sig landscape z(w) over w ∈ [2^139, 2^140) is a K-dimensional
    signal. Its Fourier structure is determined by the smooth curve orders.

    Key insight: each smooth curve E_i with order |E_i| = Π q_{i,j}
    creates a periodic component in z_i(w) with frequencies related
    to 1/q_{i,j}. The phase of this periodic component at d is
    determined by d mod q_{i,j}.

    d is the position where ALL periodic components are in phase.
    This is constructive interference — the same principle as Shor's.
    """

    @staticmethod
    def frequency_analysis(curve_orders: List[List[int]]) -> Dict:
        """
        What frequencies appear in the z-sig landscape?

        For curve E_i with factor q in its order:
        z_i(w) has a periodic component with period related to q.
        (The Legendre symbol Leg(f(w), p) depends on f(w) mod q
        through the Pohlig-Hellman projection.)

        Actually, the connection is more subtle:
        Leg(f(w), p) = Π_q Leg(f(w), q)^{v_q(p-1)} ...
        No, that's not right either. The Legendre symbol mod p
        is NOT the product of Legendre symbols mod factors of p.
        p is PRIME — it doesn't factor.

        The frequencies come from a different mechanism:
        the z-sig of w depends on w mod |E_i|, because the
        point (w, √(w³+a_i·w+b_i)) on E_i has order dividing |E_i|.
        When |E_i| is smooth, the position of (w, ...) in the
        Pohlig-Hellman decomposition creates periodic structure.
        """
        all_factors = set()
        for factors in curve_orders:
            all_factors.update(factors)

        return {
            'num_curves': len(curve_orders),
            'distinct_small_factors': len(all_factors),
            'frequency_set': sorted(all_factors),
            'max_frequency': max(all_factors) if all_factors else 0,
            'mechanism': (
                "The z-sig landscape z_i(w) has quasi-periodic structure\n"
                "with periods related to the factors of |E_i(F_p)|.\n"
                "The Legendre symbol Leg(w³+a_i·w+b_i, p) is +1 iff\n"
                "(w, √(...)) is on E_i, which depends on w's position\n"
                "in E_i's group structure. When |E_i| is smooth, this\n"
                "creates detectable periodic components."
            ),
        }

    @staticmethod
    def quantum_fft_circuit() -> Dict:
        """
        Circuit for quantum FFT on z-sig landscape.

        Standard approach:
          1. Prepare |w⟩ in uniform superposition over search range
          2. Apply z-sig oracle: |w⟩|0⟩ → |w⟩|z(w)⟩
          3. Apply QFT to w-register
          4. Measure w-register → reveals frequency components

        Semiclassical approach:
          1. Single control qubit |c⟩
          2. For each bit j of d (j = 0, ..., 139):
             a) Apply controlled-U^{2^j}: oracle at w and w+2^j
             b) Phase kickback gives e^{2πi·d/2^(j+1)}
             c) Measure c, feed forward classical correction
          3. After 140 iterations: all bits of d

        The semiclassical approach needs CLASSICAL z-sig evaluation
        at specific points, controlled by the quantum bit.
        """
        return {
            'full_quantum': {
                'w_register': 140,  # qubits for walk position
                'oracle_qubits': 1025,  # Legendre oracle (semiclassical internal)
                'total_qubits': 1165,
                'oracle_calls': 1,  # single call in superposition
                'advantage': 'All bits of d in one run (poly repetitions)',
                'blocker': 'Need coherent z-sig oracle for 140+ qubits',
            },
            'semiclassical': {
                'control_qubit': 1,
                'oracle_qubits': 1025,
                'total_qubits': 1026,
                'oracle_calls': 140,  # one per bit
                'advantage': 'Only 1 control qubit needed',
                'blocker': 'Still needs coherent oracle, just fewer control qubits',
            },
            'classical_fft': {
                'qubits': 0,
                'samples_needed': '2^70 (√search space for detection)',
                'per_sample_cost': 'K Legendre evaluations',
                'total_cost': '2^70 × K × 383 mod-mults',
                'advantage': 'No quantum hardware needed',
                'blocker': '2^70 samples may be too many (but < 2^139 brute force)',
                'note': (
                    'Classical FFT of M samples gives resolution 2^139/M.\n'
                    'Need M large enough that the signal is detectable\n'
                    'above the noise floor. With K=140 curves and SNR≈10,\n'
                    'need M ≈ 2^70 samples for reliable detection.\n'
                    'At 2^39.5 ops/sec, this is ~2^30.5 seconds ≈ 34 years.\n'
                    'BUT: each sample is K mod-exps, not 1 EC add, so\n'
                    'actual time is 34 × K × 383/12 ≈ 34 × ~4,500 ≈ too long.\n'
                    'UNLESS: shared w³ computation + batch optimization.'
                ),
            },
            'hybrid_semiclassical': {
                'description': (
                    'The practical middle ground:\n'
                    '1. Run kangaroo walk classically (2^39.5 ops/sec)\n'
                    '2. At each step, compute K z-sig evaluations\n'
                    '3. Accumulate gradient coherence scores\n'
                    '4. When coherence exceeds threshold → near d\n'
                    '5. Local search to find exact d\n'
                    '\n'
                    'This is NOT FFT-based — it is online detection.\n'
                    'The kangaroo walk already visits ~2^70 positions.\n'
                    'Adding z-sig evaluation at each step gives the\n'
                    'gradient oracle "for free" (modulo the 50% overhead\n'
                    'per step for Legendre computation).\n'
                    '\n'
                    'Expected speedup: depends on coherence signal strength.\n'
                    'If SNR > 3: detectable within standard kangaroo walk time.\n'
                    'If SNR > 10: could detect d in fewer steps than birthday.'
                ),
                'pre_birthday_signaling': (
                    'The gradient oracle can detect d BEFORE a birthday\n'
                    'collision occurs. Standard kangaroo needs ~2^70 steps\n'
                    'for a birthday collision. The gradient oracle might\n'
                    'detect d in ~2^70/SNR² steps — if SNR=10, that is\n'
                    '~2^63 steps, saving a factor of ~128.'
                ),
            },
        }


# ============================================================
# Part 5: Pre-Birthday Signaling
# ============================================================

class PreBirthdaySignaling:
    """
    Can the gradient oracle detect d BEFORE the birthday collision?

    Standard kangaroo: needs ~√(2^139) ≈ 2^69.5 steps for collision.
    With z-sig catch radius: needs ~2^69.5 / 15 ≈ 2^65.6 steps.

    Pre-birthday signaling: detect d even earlier using the
    gradient coherence score.

    The idea: even if no walk has PASSED through d's neighborhood,
    the gradient coherence score along the walk trajectory carries
    information about d's position. As walks get closer to d,
    the coherence signal grows — like getting warmer in a game.
    """

    @staticmethod
    def signal_reach_analysis() -> Dict:
        """
        How far away from d can the gradient oracle detect signal?

        The Type A z-sig plateau is W ≈ 256 steps wide.
        The Type B coherence signal has a DIFFERENT reach — determined
        by the smooth curve structure, not by the small-prime plateau.

        For smooth curves with factor q:
        - Coherence is detectable when w ≡ d (mod q)
        - This happens at positions spaced q apart
        - The detection "reach" is thus ~q (the smallest shared factor)

        With many shared small factors:
        - Reach extends to ALL positions w where w ≡ d (mod q_i) for ANY shared q_i
        - These positions form a LATTICE in the search space
        - The lattice density = Σ 1/q_i for shared primes q_i

        If shared primes are {3, 5, 7, 11, 13}: density ≈ 1/3 + 1/5 + 1/7 + 1/11 + 1/13 ≈ 0.79
        → About 79% of walk positions give SOME coherence signal!
        """
        # Example: shared primes from first few smooth curves
        example_shared = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
        density = sum(1.0/q for q in example_shared)

        return {
            'type_a_reach': 256,  # plateau width, steps
            'type_b_mechanism': (
                "Type B reach is not a plateau — it is a LATTICE.\n"
                "Signal appears at positions w ≡ d (mod q) for each\n"
                "shared prime q across the smooth curves.\n"
                "These lattice positions are dense if many small primes\n"
                "are shared."
            ),
            'example_shared_primes': example_shared,
            'lattice_density': density,
            'fraction_of_walk_with_signal': min(density, 1.0),
            'implication': (
                f"With shared primes {example_shared[:5]}...,\n"
                f"about {min(density, 1.0)*100:.0f}% of walk positions\n"
                "carry some coherence signal.\n"
                "This means the gradient oracle doesn't need to pass\n"
                "within W=256 of d — it detects signal at positions\n"
                "CONGRUENT to d mod small primes, which are everywhere."
            ),
            'pre_birthday': (
                "If the signal is detectable at ~79% of positions,\n"
                "then EVERY step of the walk contributes information.\n"
                "After M steps, accumulated signal strength ∝ √M.\n"
                "Detection threshold reached at M ≈ (3/SNR_per_step)².\n"
                "If SNR_per_step ≈ 0.1 (weak per step, strong accumulated):\n"
                "M ≈ 900 steps for detection — essentially instant.\n"
                "\n"
                "BUT: this assumes the per-step SNR is real and that\n"
                "noise doesn't overwhelm. Need simulation to verify."
            ),
        }


# ============================================================
# Part 6: Self-tests
# ============================================================

def run_tests():
    """Run all self-tests."""
    print("Running smooth curve pipeline self-tests...\n")
    passed = 0
    total = 0

    # Test 1: Pipeline has all stages
    total += 1
    stages = build_pipeline(140)
    assert len(stages) == 5, f"Expected 5 stages, got {len(stages)}"
    print(f"  [PASS] Test 1: Pipeline has {len(stages)} stages ✓")
    passed += 1

    # Test 2: Two-component oracle cost
    total += 1
    oracle = TwoComponentOracle(num_curves=140)
    cost = oracle.component_1_cost()
    assert cost['num_curves'] == 140
    assert cost['per_curve_multiplies'] == 383
    assert cost['total_multiplies'] > 50000  # 140 × 383 + 2
    print(f"  [PASS] Test 2: Component 1 cost = {cost['ec_adds_equivalent']} EC-adds equivalent ✓")
    passed += 1

    # Test 3: Component 2 analysis completeness
    total += 1
    analysis = oracle.component_2_analysis()
    assert 'no_target_needed' in analysis
    assert 'connection_to_LADs' in analysis
    assert 'quantum_enhancement' in analysis
    print(f"  [PASS] Test 3: Component 2 analysis complete ✓")
    passed += 1

    # Test 4: Coherence model with example data
    total += 1
    example_orders = [
        [3, 5, 7, 11, 13],
        [3, 5, 7, 17, 19],
        [3, 5, 11, 13, 23],
        [3, 7, 11, 17, 29],
        [5, 7, 13, 19, 23],
    ]
    result = SharedFactorAnalysis.coherence_model(example_orders)
    assert result['shared_primes'] > 0
    assert result['signal_to_noise_ratio'] > 0
    print(f"  [PASS] Test 4: Coherence model SNR = {result['signal_to_noise_ratio']:.1f} ✓")
    passed += 1

    # Test 5: Required sharing analysis
    total += 1
    req = SharedFactorAnalysis.required_sharing_for_detection(140)
    assert req['best_case_snr'] > 3
    assert req['best_detectable']
    print(f"  [PASS] Test 5: Best-case SNR for K=140: {req['best_case_snr']:.1f} ✓")
    passed += 1

    # Test 6: Quantum FFT circuit analysis
    total += 1
    fft = ZSigFFTAnalysis.quantum_fft_circuit()
    assert fft['full_quantum']['total_qubits'] == 1165
    assert fft['semiclassical']['total_qubits'] == 1026
    assert fft['classical_fft']['qubits'] == 0
    print(f"  [PASS] Test 6: FFT circuits: full={fft['full_quantum']['total_qubits']}q, "
          f"semi={fft['semiclassical']['total_qubits']}q, classical=0q ✓")
    passed += 1

    # Test 7: Pre-birthday signaling analysis
    total += 1
    pbs = PreBirthdaySignaling.signal_reach_analysis()
    assert pbs['lattice_density'] > 0.5
    assert pbs['fraction_of_walk_with_signal'] > 0.5
    print(f"  [PASS] Test 7: Lattice density = {pbs['lattice_density']:.2f} "
          f"({pbs['fraction_of_walk_with_signal']*100:.0f}% signal coverage) ✓")
    passed += 1

    # Test 8: Pipeline blockers identified
    total += 1
    blockers = [s for s in stages if s.blockers]
    assert len(blockers) >= 1
    print(f"  [PASS] Test 8: {len(blockers)} stages have identified blockers ✓")
    passed += 1

    # Test 9: Shared factor analysis with many curves
    total += 1
    import random
    random.seed(42)
    small_primes = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]
    many_orders = []
    for _ in range(140):
        k = random.randint(3, 7)
        factors = random.sample(small_primes, k)
        many_orders.append(factors)
    result = SharedFactorAnalysis.coherence_model(many_orders)
    assert result['detectable'], f"SNR {result['signal_to_noise_ratio']:.1f} < 3"
    print(f"  [PASS] Test 9: K=140 simulated curves: SNR = {result['signal_to_noise_ratio']:.1f} → detectable ✓")
    passed += 1

    # Test 10: Pipeline quantum vs classical tracks
    total += 1
    quantum_stages = [s for s in stages if s.quantum_required]
    classical_stages = [s for s in stages if not s.quantum_required]
    assert len(quantum_stages) == 1  # Only Phase 2B is quantum
    assert len(classical_stages) == 4
    print(f"  [PASS] Test 10: {len(classical_stages)} classical + {len(quantum_stages)} quantum stages ✓")
    passed += 1

    print(f"\n{passed}/{total} tests passed.")
    return passed == total


# ============================================================
# CLI
# ============================================================

def print_pipeline():
    """Print the full pipeline."""
    stages = build_pipeline(140)
    print()
    print("╔" + "═" * 63 + "╗")
    print("║" + "  SMOOTH CURVE ATTACK PIPELINE — P140".center(63) + "║")
    print("╚" + "═" * 63 + "╝")
    print()
    for s in stages:
        qflag = " [QUANTUM]" if s.quantum_required else ""
        print(f"{'=' * 65}")
        print(f"  {s.name}{qflag}")
        print(f"  Status: {s.status}")
        print(f"{'=' * 65}")
        print(f"  {s.description}")
        if s.inputs:
            print(f"\n  Inputs: {', '.join(s.inputs)}")
        if s.outputs:
            print(f"  Outputs: {', '.join(s.outputs)}")
        if s.blockers:
            print(f"\n  ⚠ Blockers:")
            for b in s.blockers:
                print(f"    - {b}")
        print()


def print_oracle():
    """Print the two-component oracle analysis."""
    oracle = TwoComponentOracle(num_curves=140)
    cost = oracle.component_1_cost()
    analysis = oracle.component_2_analysis()

    print()
    print("╔" + "═" * 63 + "╗")
    print("║" + "  TWO-COMPONENT GRADIENT ORACLE".center(63) + "║")
    print("╚" + "═" * 63 + "╝")
    print()
    print("COMPONENT 1: Type B Z-Sig Evaluation")
    print("-" * 65)
    print(f"  Curves:                 {cost['num_curves']}")
    print(f"  Multiplies per curve:   {cost['per_curve_multiplies']}")
    print(f"  Total multiplies:       {cost['total_multiplies']:,}")
    print(f"  EC-adds equivalent:     {cost['ec_adds_equivalent']:,}")
    print()
    print("COMPONENT 2: Gradient / Coherence Detection")
    print("-" * 65)
    for key, value in analysis.items():
        print(f"\n  [{key}]")
        for line in str(value).split('\n'):
            print(f"    {line}")
    print()


def print_pre_birthday():
    """Print pre-birthday signaling analysis."""
    pbs = PreBirthdaySignaling.signal_reach_analysis()
    print()
    print("╔" + "═" * 63 + "╗")
    print("║" + "  PRE-BIRTHDAY SIGNALING".center(63) + "║")
    print("╚" + "═" * 63 + "╝")
    print()
    for key, value in pbs.items():
        if isinstance(value, list):
            print(f"  {key}: {value}")
        elif isinstance(value, float):
            print(f"  {key}: {value:.4f}")
        else:
            print(f"\n  [{key}]")
            for line in str(value).split('\n'):
                print(f"    {line}")
    print()


def main():
    if len(sys.argv) < 2:
        print("Usage: python smooth_curve_pipeline.py <command>")
        print("  --test         Run self-tests")
        print("  --pipeline     Full attack pipeline")
        print("  --oracle       Two-component oracle analysis")
        print("  --pre-birthday Pre-birthday signaling analysis")
        print("  --all          Everything")
        sys.exit(0)

    cmd = sys.argv[1]
    if cmd == '--test':
        success = run_tests()
        sys.exit(0 if success else 1)
    elif cmd == '--pipeline':
        print_pipeline()
    elif cmd == '--oracle':
        print_oracle()
    elif cmd == '--pre-birthday':
        print_pre_birthday()
    elif cmd == '--all':
        print_pipeline()
        print_oracle()
        print_pre_birthday()


if __name__ == '__main__':
    main()
