#!/usr/bin/env python3
"""
quantum_auxiliary_oracle.py — Quantum Oracles via Auxiliary Curves

The x-lifting cycling experiments (quantum_xlift_cycling.py) confirmed:
  - Classical x-lifting gives NO information about d
  - Cross z-sigs are functions of x_Q only

BUT: What if we use quantum SUPERPOSITION on the auxiliary curves
themselves? The key insight: smooth auxiliary curves have CHEAP
quantum oracles (Pohlig-Hellman is O(√max_factor) per subgroup).

This module explores three quantum approaches:
  A) Grover search on auxiliary curve DLPs with cross-consistency check
  B) Phase estimation on smooth-order groups (much cheaper than secp256k1)
  C) Quantum walk on the CM endomorphism ring of j=0 curves

For each: estimate qubit cost, circuit depth, and whether it
actually helps solve DLP on secp256k1.

Author: sigkill
"""

import math
import random
from collections import defaultdict


# ── Helper functions (shared with quantum_xlift_cycling.py) ──

def mod_inv(a, m):
    if a == 0: return 0
    g, x, _ = _egcd(a % m, m)
    return x % m if g == 1 else None

def _egcd(a, b):
    if a == 0: return b, 0, 1
    g, x, y = _egcd(b % a, a)
    return g, y - (b // a) * x, x

def legendre(a, p):
    if a % p == 0: return 0
    ls = pow(a, (p - 1) // 2, p)
    return -1 if ls == p - 1 else ls

def sqrt_mod(a, p):
    if a % p == 0: return 0
    if legendre(a, p) != 1: return None
    if p % 4 == 3: return pow(a, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while legendre(z, p) != -1: z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, tmp = 1, (t * t) % p
        while tmp != 1: tmp = (tmp * tmp) % p; i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, (b * b) % p, (t * b * b) % p, (r * b) % p
    return r

def factor_trial(n, bound=10000):
    """Trial division factorization."""
    factors = {}
    for p in range(2, min(bound, int(n**0.5) + 1)):
        while n % p == 0:
            factors[p] = factors.get(p, 0) + 1
            n //= p
    if n > 1:
        factors[n] = 1
    return factors

def is_smooth(n, B):
    """Check if n is B-smooth."""
    f = factor_trial(n, B + 1)
    return all(p <= B for p in f)


# ══════════════════════════════════════════════════════════════
# APPROACH A: Grover on auxiliary curves with cross-check
# ══════════════════════════════════════════════════════════════

def analyze_grover_auxiliary():
    """
    Idea: Use Grover search on auxiliary curve E_i to find d_i
    such that x([d_i]G_i) = x_Q. Then somehow relate d_i to d.

    Analysis: This is equivalent to solving DLP on E_i, which
    Pohlig-Hellman already does CLASSICALLY if E_i is smooth.
    Grover gives quadratic speedup but Pohlig-Hellman is better.

    The bottleneck is NOT finding d_i — it's relating d_i to d.
    """
    print("=" * 60)
    print("APPROACH A: Grover on auxiliary curves")
    print("=" * 60)

    print("""
    CIRCUIT STRUCTURE:
    |d_i⟩ → compute [d_i]G_i → check x == x_Q → Grover iterate

    QUBIT COST per auxiliary curve E_i:
    - d_i register: log2(|E_i|) qubits
    - EC point computation on E_i: same as E_i's field size = 256 bits
    - Ancillas for EC arithmetic: ~2× field size

    TOTAL: ~768 qubits per auxiliary curve (same field GF(p))!

    The auxiliary curve shares the same BASE FIELD as secp256k1.
    EC arithmetic on E_i costs the same 256-bit operations.
    The smooth GROUP ORDER helps Pohlig-Hellman classically,
    but the quantum CIRCUIT COST is dominated by field size.

    VERDICT: No qubit savings. The 256-bit field is the floor
    regardless of group structure.
    """)

    # Concrete cost comparison
    p_bits = 256  # secp256k1 field

    print(f"  Quantum oracle on secp256k1: ~{3 * p_bits} qubits (data + ancilla)")
    print(f"  Quantum oracle on smooth E_i over GF(p): ~{3 * p_bits} qubits (SAME)")
    print(f"  Classical Pohlig-Hellman on smooth E_i: 0 qubits, polynomial time")
    print(f"")
    print(f"  → Grover on auxiliary curve: MORE expensive than classical PH")
    print(f"  → AND doesn't give d, only d_i (which we can get classically)\n")
    return True


# ══════════════════════════════════════════════════════════════
# APPROACH B: Phase estimation on smooth-order subgroups
# ══════════════════════════════════════════════════════════════

def analyze_phase_estimation_smooth():
    """
    Idea: Shor-style phase estimation, but on the SMOOTH auxiliary
    curve instead of secp256k1. The smooth order means the QFT
    decomposes into small-prime-order QFTs.

    Key question: does this give d or just d_i?
    """
    print("=" * 60)
    print("APPROACH B: Phase estimation on smooth-order groups")
    print("=" * 60)

    # Example smooth curve from Bob's fleet
    # Using a toy example: |E_i| = 2^4 × 3^2 × 5 × 7 = 5040-ish
    example_order = 2**4 * 3**2 * 5 * 7  # 5040
    factors = factor_trial(example_order)

    print(f"  Example smooth order: {example_order} = ", end="")
    print(" × ".join(f"{p}^{e}" for p, e in sorted(factors.items())))

    print(f"""
    SHOR ON SMOOTH CURVE:
    For each prime power q^e dividing |E_i|:
      - Phase register: e × log2(q) qubits (small!)
      - Controlled group operation: EC point mul on E_i
      - This gives d_i mod q^e

    Total phase qubits: Σ e_j × log2(q_j) = log2(|E_i|) ≈ {math.log2(example_order):.0f}

    BUT: The controlled group operation [2^k]P on E_i uses
    EC arithmetic over GF(p), which needs 256-bit registers.

    The phase register is small. The DATA register is big.

    SEMICLASSICAL VARIANT:
    One phase qubit, measured repeatedly (Kitaev).
    Removes the phase register but NOT the data register.
    Data register = point on E_i = 2 × 256 = 512 bits.
    With ancillas: ~768 qubits minimum.

    GIVES US: d_i (which we already get from Pohlig-Hellman!)
    """)

    # Compare costs
    print(f"  Phase estimation on E_i:")
    print(f"    Phase qubits: ~{int(math.log2(example_order))} (or 1 semiclassical)")
    print(f"    Data qubits: 2 × 256 = 512 (EC point on GF(p))")
    print(f"    Ancilla qubits: ~256")
    print(f"    TOTAL: ~770 qubits (semiclassical)")
    print(f"    OUTPUT: d_i mod q^e for each factor")
    print(f"")
    print(f"  Phase estimation on secp256k1:")
    print(f"    Phase qubits: ~140 (or 1 semiclassical)")
    print(f"    Data qubits: 2 × 256 = 512")
    print(f"    Ancilla qubits: ~256")
    print(f"    TOTAL: ~770 qubits (semiclassical)")
    print(f"    OUTPUT: d mod n (THE ANSWER)")
    print(f"")
    print(f"  VERDICT: Same qubit cost, but secp256k1 gives d directly!")
    print(f"  Phase estimation on auxiliary curve is STRICTLY WORSE.\n")
    return True


# ══════════════════════════════════════════════════════════════
# APPROACH C: Quantum walk on CM endomorphism ring
# ══════════════════════════════════════════════════════════════

def analyze_cm_quantum_walk():
    """
    Idea: j=0 curves have CM by Z[ω] (ω = cube root of unity).
    The endomorphism ring acts on the set of curves via isogenies.
    A quantum walk on this isogeny graph might find a path from
    a smooth curve to secp256k1.

    But: Tate's theorem says isogenies preserve order (up to
    dividing the codomain order). Curves with different orders
    have no isogenies between them.
    """
    print("=" * 60)
    print("APPROACH C: Quantum walk on CM endomorphism ring")
    print("=" * 60)

    # secp256k1 order
    n_secp = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
    p_secp = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F

    print(f"  secp256k1 order n = {n_secp}")
    print(f"  secp256k1 field  p = {p_secp}")
    print(f"  n is prime: factors of n would need to be checked")
    print(f"")

    # For j=0, all curves y² = x³ + b over GF(p) fall into 6 isomorphism classes
    # (twists). The orders are: p+1-t and p+1+t (quadratic twist),
    # plus 4 more from sextic twists.
    # For secp256k1: t = p + 1 - n
    t = p_secp + 1 - n_secp
    twist_order = p_secp + 1 + t

    print(f"  Trace of Frobenius t = {t}")
    print(f"  t has {t.bit_length()} bits")
    print(f"  Quadratic twist order = {twist_order}")
    print(f"  Twist order factors...")

    # Check if twist is smooth
    twist_small_factors = {}
    rem = twist_order
    for pp in range(2, 100000):
        while rem % pp == 0:
            twist_small_factors[pp] = twist_small_factors.get(pp, 0) + 1
            rem //= pp
    if twist_small_factors:
        print(f"    Small factors: {twist_small_factors}")
        print(f"    Remaining cofactor: {rem.bit_length()} bits")
    else:
        print(f"    No small factors up to 100000")
        print(f"    Twist order is NOT smooth — useless for Pohlig-Hellman")

    print(f"""
    ISOGENY GRAPH STRUCTURE:
    - Vertices: elliptic curves over GF(p) with j=0
    - Edges: l-isogenies (for small primes l)
    - All j=0 curves over GF(p) are isomorphic (same j-invariant)
      → they're all TWISTS of each other, not isogenous to
        curves of different orders

    For curves over GF(p) with DIFFERENT orders:
    - No isogeny exists between them (Tate's theorem)
    - The isogeny graph connects curves of the SAME order
    - There's no path from a smooth-order curve to secp256k1

    ISOGENY-BASED DLP (like Castryck-Decru SIDH attack):
    - Works for ISOGENY problems, not ECDLP
    - Completely different mathematical structure
    - Doesn't apply here

    VERDICT: No quantum walk on the isogeny graph connects
    smooth curves to secp256k1. The orders are different,
    so no isogeny path exists.
    """)
    return True


# ══════════════════════════════════════════════════════════════
# APPROACH D: Hybrid — quantum bits from Type B on small field
#             + classical kangaroo narrowing
# ══════════════════════════════════════════════════════════════

def analyze_hybrid_small_field():
    """
    This is what we PROVED WORKS on IBM hardware:
    - Type B z-sig Grover on p=31: genuine amplification
    - IPE bit extraction on p=31: 5/5 bits correct
    - Hybrid limb extraction: 8/8 correct (256:1 odds)

    Question: How many qubits to get USEFUL bits for P140?
    """
    print("=" * 60)
    print("APPROACH D: Hybrid small-field quantum + classical kangaroo")
    print("=" * 60)

    # What we proved on IBM
    print(f"  PROVEN ON HARDWARE:")
    print(f"    p=31 (5-bit): Grover, IPE, hybrid all work")
    print(f"    p=61 (6-bit): 6/9 correct (noise floor)")
    print(f"    p=251 (8-bit): pure noise (too many CZ gates)")
    print(f"")

    # Scaling analysis
    # For Type B z-sig on prime q: need ~log2(q) qubits for d register
    # Oracle: compute d³ + a·d + b mod p → Legendre symbol
    # This requires 256-bit modular arithmetic!

    print(f"  THE SCALING WALL:")
    print(f"    Type B z-sig oracle computes Leg(d³ + ad + b, p)")
    print(f"    where p is secp256k1's 256-bit field prime")
    print(f"")
    print(f"    Even for d in [0, 30]: the oracle computes d³ mod p")
    print(f"    d is small but p is 256 bits → intermediate products")
    print(f"    d³ fits in 15 bits, but a·d needs 256 × 5 = 261 bits")
    print(f"    The Legendre test needs modular exponentiation: d^((p-1)/2) mod p")
    print(f"    → 256-bit modular exponentiation in quantum circuit")
    print(f"")
    print(f"    WAIT — for SMALL d (like p=31), d³ + a·d + b is a")
    print(f"    SMALL number. No mod p needed if result < p!")
    print(f"    d=30: d³ = 27000, a·d ≈ 30 × 2^256 → STILL BIG")
    print(f"")
    print(f"    Unless a and b are SMALL too (auxiliary curves over small fields)")
    print(f"    Our IBM experiments used auxiliary curves over GF(31), GF(61)")
    print(f"    There, d³ + a·d + b is computed mod the SMALL prime")
    print(f"    NOT mod secp256k1's p")
    print(f"")
    print(f"  CRITICAL DISTINCTION:")
    print(f"    Type B z-sig of d mod small_q (what IBM proved): gives d mod q")
    print(f"    Type B z-sig of d mod secp_p (what we need):     gives bit of d")
    print(f"    These are DIFFERENT computations!")
    print(f"")
    print(f"    Our IBM experiments found d mod 31 = 17 on small curve over GF(31)")
    print(f"    To get d mod 31 on secp256k1 would need d → d³+ad+b mod p")
    print(f"    which needs 256-bit quantum arithmetic → 500+ qubits")
    print(f"")

    # Bits from IBM vs bits needed for P140
    print(f"  VALUE OF SMALL-FIELD BITS:")
    print(f"    d mod 31 = 1 constraint (5 bits of info)")
    print(f"    d mod 61 = 1 constraint (6 bits)")
    print(f"    If we could get d mod q for many small q:")
    print(f"      Primes up to 100: ~25 primes, ~160 bits total")
    print(f"      CRT reconstruction would give d mod (product of primes)")
    print(f"      Product of primes to 100 ≈ 4.7 × 10^36 ≈ 2^122")
    print(f"      Need 2^140 → primes up to ~400")
    print(f"")
    print(f"    BUT each d-mod-q experiment needs:")
    print(f"    - Quantum circuit for Leg(d³+ad+b, p) where p = 2^256")
    print(f"    - This is a 256-bit computation regardless of q")
    print(f"    - 500+ qubits per oracle call")
    print(f"")
    print(f"    ALTERNATIVELY: Use curves over GF(q) instead of GF(p)")
    print(f"    - Circuit only needs log2(q) qubits for field arithmetic")
    print(f"    - p=31 needs ~15 qubits total (proven on IBM)")
    print(f"    - BUT: gives d_i on DIFFERENT curve, not d on secp256k1")
    print(f"    - d_i has NO relationship to d (Experiment 1 proved this)")
    print(f"")
    print(f"  VERDICT: Small-field Type B works but gives d_i, not d.")
    print(f"  Getting d mod q on secp256k1 needs 256-bit quantum arithmetic.\n")
    return True


# ══════════════════════════════════════════════════════════════
# APPROACH E: The "escaped" quantum approach — what COULD work
# ══════════════════════════════════════════════════════════════

def analyze_escaped_approaches():
    """
    After eliminating the dead ends, what quantum approaches
    COULD theoretically help, even if they need future hardware?
    """
    print("=" * 60)
    print("APPROACH E: What quantum approaches COULD work")
    print("=" * 60)

    print("""
    APPROACH E1: Semiclassical Shor on secp256k1 (Ekerå-Håstad)
    ─────────────────────────────────────────────────────────────
    One phase qubit, measured 140 times (one per bit of d).
    Each measurement needs one controlled-[2^k]G operation.
    Controlled EC point mul: ~500 qubits (256 data + ancillas).
    Total: ~500 qubits, 140 sequential runs.

    TIMELINE: Needs ~500 logical qubits = ~500,000 physical qubits
    with current error rates. IBM Flamingo (2029?) targets 100K.
    So ~2030-2032 at the earliest.

    STATUS: This IS the standard attack. Everything else tries
    to avoid it.

    APPROACH E2: Regev-style sublinear quantum (2023)
    ─────────────────────────────────────────────────
    Uses quantum Fourier sampling with MULTIPLE short registers.
    For n-bit modulus: ~√n qubits per register, O(√n) registers.
    Total depth: O(n^(1/2)) multiplications (vs n for Shor).
    For 256-bit: ~16 registers × ~16 qubits = ~256 qubits.
    But: requires a classical lattice reduction step (LLL/BKZ).
    Not yet adapted to ECDLP (only factoring and Z/NZ DLP).

    RESEARCH FRONTIER: Adapting Regev to ECDLP would be a
    breakthrough. The group operation is different (EC vs modular).
    Key open question: does the lattice structure survive?

    QUBIT ESTIMATE IF ADAPTED: ~256-500 qubits (speculative).
    This is the most promising "alien math" direction.

    APPROACH E3: Quantum random walk (Childs-van Dam)
    ─────────────────────────────────────────────────
    Exponential speedup for certain graph problems.
    ECDLP can be framed as a cycle-finding problem.
    But the quantum walk still needs the group oracle.
    No known way to avoid the 256-bit EC arithmetic.

    STATUS: Theoretical only. No clear path to fewer qubits.

    APPROACH E4: Variational quantum eigensolver (VQE) hybrid
    ─────────────────────────────────────────────────────────
    Encode DLP as a Hamiltonian, use VQE to find ground state.
    Bits of d become the optimization variables.
    Each evaluation needs... EC arithmetic in the quantum circuit.

    STATUS: Doesn't avoid the oracle cost.

    APPROACH E5: Our proven Type B + CRT (needs CDH oracle)
    ──────────────────────────────────────────────────────
    WORKS on small curves (IBM proved it).
    Scale-up needs CDH oracle = 256-bit quantum EC arithmetic.
    Minimum: ~500 qubits.
    But: once you HAVE the CDH oracle, the smooth-curve pipeline
    gives d via Pohlig-Hellman + CRT. This is Maurer-Wolf.

    STATUS: Waiting for hardware. All the software is built.
    """)

    # Concrete qubit estimates
    print(f"  QUBIT REQUIREMENT SUMMARY:")
    print(f"  ┌────────────────────────────────┬──────────┬───────────┐")
    print(f"  │ Approach                        │ Qubits   │ Timeline  │")
    print(f"  ├────────────────────────────────┼──────────┼───────────┤")
    print(f"  │ Semiclassical Shor (E-H)       │ ~500     │ 2030-32   │")
    print(f"  │ Regev sublinear (IF adapted)   │ ~256-500 │ unknown   │")
    print(f"  │ Type B + CRT (Maurer-Wolf)     │ ~500     │ 2030-32   │")
    print(f"  │ Quantum walk                   │ ~500+    │ unknown   │")
    print(f"  │ Current IBM (ibm_fez)          │ 156      │ NOW       │")
    print(f"  │ IBM Flamingo target             │ ~1000    │ 2029?     │")
    print(f"  └────────────────────────────────┴──────────┴───────────┘")
    print(f"")
    print(f"  THE GAP: We need ~500 logical qubits.")
    print(f"  IBM's 156 physical qubits ≈ 1-5 logical qubits (with QEC).")
    print(f"  Factor of ~100-500× in physical qubits needed.")
    print(f"")
    print(f"  THE BRIGHT SPOT: Regev's approach, if adapted to ECDLP,")
    print(f"  could potentially bring the requirement closer to 256 qubits")
    print(f"  with classical post-processing (lattice reduction).")
    print(f"  This is where the tensor core GEMM acceleration could")
    print(f"  actually matter — not for the quantum part, but for the")
    print(f"  lattice reduction step.\n")
    return True


# ══════════════════════════════════════════════════════════════
# MASTER RUNNER
# ══════════════════════════════════════════════════════════════

def run_all():
    results = []
    tests = [
        ("Grover on auxiliary curves", analyze_grover_auxiliary),
        ("Phase estimation on smooth groups", analyze_phase_estimation_smooth),
        ("CM endomorphism quantum walk", analyze_cm_quantum_walk),
        ("Hybrid small-field + classical", analyze_hybrid_small_field),
        ("Escaped approaches survey", analyze_escaped_approaches),
    ]
    for name, fn in tests:
        try:
            passed = fn()
            results.append((name, "ANALYZED" if passed else "ISSUE"))
        except Exception as e:
            results.append((name, f"ERROR: {e}"))
            import traceback; traceback.print_exc()

    print("\n" + "=" * 60)
    print("ANALYSIS SUMMARY")
    print("=" * 60)
    for name, status in results:
        print(f"  [{status}] {name}")

    print(f"""
  ══════════════════════════════════════════════════════════
  BOTTOM LINE
  ══════════════════════════════════════════════════════════

  Every quantum approach to secp256k1 ECDLP hits the same wall:
  EC arithmetic over GF(p) requires a 256-bit data register.

  The smooth auxiliary curves don't help because:
  1. They share the same field GF(p) → same circuit width
  2. DLPs don't transfer across curves (no scalar preservation)
  3. The smooth ORDER helps classically but not quantumly

  The 256-qubit floor is real and appears fundamental:
  - Holevo bound: 256 bits of info → 256 qubits minimum
  - Field arithmetic: 256-bit modular operations
  - No known shortcut (lattice, isogeny, CM) avoids it

  WHAT MIGHT BREAK THIS:
  → Regev's sublinear approach adapted to ECDLP
  → Some yet-unknown algebraic structure in j=0 curves
  → A completely new quantum algorithm paradigm

  WHAT WE CAN DO NOW:
  → Classical kangaroo search (Bob's GPU fleet)
  → Smooth curve scanning (auxiliary infrastructure)
  → Keep the full Maurer-Wolf pipeline READY for 500q hardware
  → Investigate Regev adaptation (research frontier)
  → QEMM for lattice reduction acceleration
""")

if __name__ == "__main__":
    run_all()
