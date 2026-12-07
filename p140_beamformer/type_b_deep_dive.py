#!/usr/bin/env python3 -I
"""
type_b_deep_dive.py — What Does Type B Z-Sig Actually Give Us?
==============================================================

Claude Code killed Type A catch radius. Good — that test was definitive.

But Bob says: "we're missing something huge with Type B."

This module maps the EXACT barriers and identifies where a breakthrough
(even a small one) would cascade into something useful.

The question isn't "is everything dead?"
The question is "what SPECIFICALLY blocks each path, and how wide is
each barrier?"

sigkill — 2026
"""

import sys
import math
from typing import List, Tuple, Dict


def legendre(a: int, p: int) -> int:
    """Legendre symbol (a/p)."""
    if a % p == 0:
        return 0
    r = pow(a, (p - 1) // 2, p)
    return r if r == 1 else -1


# ================================================================
# ANALYSIS 1: What Type B z-sig ACTUALLY encodes
# ================================================================

def analyze_type_b_encoding():
    """
    Type B: Leg(d³ + a_i·d + b_i, p) for auxiliary curve E_i: y² = x³ + a_i·x + b_i

    This tells you: does d have a preimage (d, y) on E_i?

    With K=57 smooth curves, the Type B z-sig is a 57-bit vector:
        z(d) = [Leg(d³+a₁d+b₁, p), ..., Leg(d³+a₅₇d+b₅₇, p)]

    This vector UNIQUELY constrains d (with high probability) because:
    - Each bit halves the candidate space
    - 57 bits → 2^(140-57) = 2^83 candidates remain
    - 140 bits → need 140 curves to fully specify d

    THE BARRIER: computing z(d) requires knowing d.
    THE QUESTION: is there ANY path from Q to z(d)?
    """
    print(f"\n{'='*70}")
    print(f"ANALYSIS 1: What Type B Z-Sig Encodes")
    print(f"{'='*70}")

    # Demonstrate on a small field
    p = 1009  # small prime for demonstration
    # secp256k1-like: y² = x³ + 7, but we use auxiliary curves with a ≠ 0
    aux_curves = [
        (1, 3),    # E1: y² = x³ + x + 3
        (2, 5),    # E2: y² = x³ + 2x + 5
        (3, 7),    # E3: y² = x³ + 3x + 7
        (5, 11),   # E4: y² = x³ + 5x + 11
        (7, 13),   # E5: y² = x³ + 7x + 13
    ]

    # Pick a "secret" d
    d = 42

    print(f"\n  Demo: p = {p}, d = {d}")
    print(f"\n  Type B z-sig for d={d}:")

    zsig = []
    for a, b in aux_curves:
        val = (d*d*d + a*d + b) % p
        L = legendre(val, p)
        zsig.append(L)
        print(f"    E(a={a},b={b}): d³+{a}d+{b} = {val} mod {p}, "
              f"Leg = {'+1' if L == 1 else '-1' if L == -1 else ' 0'}")

    # How many d-values in [0, p) share this EXACT z-sig?
    matches = 0
    for d_test in range(p):
        test_zsig = []
        for a, b in aux_curves:
            val = (d_test*d_test*d_test + a*d_test + b) % p
            test_zsig.append(legendre(val, p))
        if test_zsig == zsig:
            matches += 1

    print(f"\n  d-values in [0,{p}) with same 5-bit z-sig: {matches}")
    print(f"  Expected: {p} / 2^5 ≈ {p / 32:.1f}")
    print(f"  → Each curve HALVES the candidate space (as expected)")

    print(f"""
  AT SECP256K1 SCALE:
    p ≈ 2^256, range [2^139, 2^140) → 2^139 candidates
    57 curves → ~2^(139-57) = 2^82 candidates remain
    140 curves → ~2^(139-140) < 1 → UNIQUE identification

  THE CONSTRAINT: z(d) is a 57-bit (or 140-bit) fingerprint of d.
  If we KNEW z(d), we'd reduce 2^139 → 2^82 (or to 1).
  But computing z(d) requires d. That's the CDH barrier.
    """)

    return True


# ================================================================
# ANALYSIS 2: Five paths from Q to z(d) — where each one blocks
# ================================================================

def analyze_paths_to_zsig():
    """
    Map every conceivable path from Q = [d]G to z(d).
    For each, identify the EXACT barrier and its width.
    """
    print(f"\n{'='*70}")
    print(f"ANALYSIS 2: Five Paths from Q to z(d)")
    print(f"{'='*70}")

    paths = [
        {
            "name": "Path A: Direct algebraic",
            "idea": "Find algebraic relation between x_Q and Leg(d³+ad+b, p)",
            "barrier": "No known polynomial relation between x([d]G) and d³+ad+b mod p",
            "width": "WIDE — this would be a new algebraic result in EC theory",
            "what_breaks": "If this existed: immediate DLP break via algebraic elimination",
            "status": "BLOCKED — algebraic",
        },
        {
            "name": "Path B: Isogeny transfer",
            "idea": "Map Q on secp256k1 to a point on E_i via isogeny/morphism",
            "barrier": "No isogeny between curves with different group orders",
            "width": "WIDE — secp256k1 (prime order) ↔ E_i (smooth order) have no isogenies",
            "what_breaks": "If isogenies existed: Pohlig-Hellman on E_i gives d mod factors",
            "status": "BLOCKED — number theory",
        },
        {
            "name": "Path C: CDH oracle (Maurer-Wolf)",
            "idea": "Given G, Q=[d]G, P_i on E_i → compute [d]P_i, then DLP on E_i",
            "barrier": "CDH oracle = DLP oracle on secp256k1 (circular)",
            "width": "NARROW — only circular because secp256k1 has prime order",
            "what_breaks": "A CDH oracle from ANYWHERE (quantum, side-channel, etc.) uncircles it",
            "status": "BLOCKED — but the barrier is the DLP itself",
        },
        {
            "name": "Path D: Quantum Legendre oracle + QPE/Grover",
            "idea": "Build quantum oracle for z(d), use QPE or Grover to extract d",
            "barrier": "Legendre oracle needs ~1,025 qubits; have ~156",
            "width": "MEDIUM — hardware scaling, not mathematical impossibility",
            "what_breaks": "~1,000 qubit machine with reasonable coherence",
            "status": "BLOCKED — hardware gap (6.5× more qubits needed)",
        },
        {
            "name": "Path E: Partial quantum + classical hybrid",
            "idea": "Use SMALL quantum circuits for PARTIAL info, classical for the rest",
            "barrier": "Any useful oracle on 256-bit field needs modular arithmetic ≥ 256 bits",
            "width": "MEDIUM — qubit floor is ~500 for any mod-p operation",
            "what_breaks": "Novel encoding that avoids full mod-p arithmetic",
            "status": "BLOCKED — qubit floor, but maybe compressible?",
        },
    ]

    for p in paths:
        print(f"\n  {p['name']}")
        print(f"    Idea:       {p['idea']}")
        print(f"    Barrier:    {p['barrier']}")
        print(f"    Width:      {p['width']}")
        print(f"    If broken:  {p['what_breaks']}")
        print(f"    Status:     {p['status']}")

    print(f"""
  KEY OBSERVATION:
    Path C (CDH/Maurer-Wolf) has the NARROWEST barrier.
    It's circular only because CDH = DLP on secp256k1.
    If we had a CDH oracle from ANY source, the smooth curves
    immediately give us d via Pohlig-Hellman + CRT.

    Path D (quantum Legendre) is blocked by HARDWARE, not math.
    The algorithm works. The circuit design exists. We just need
    6.5× more qubits.

    Path E (hybrid) is the most interesting for current hardware.
    The question: can we compress the oracle below 500 qubits?
    """)

    return True


# ================================================================
# ANALYSIS 3: The r,s,v signal equivalencies
# ================================================================

def analyze_rsv_signals():
    """
    Bob mentioned that some signals in the stack are equivalencies
    of r, s, v and other quantities.

    Which signals are ALGEBRAIC (survive EC decorrelation)?
    Which are LOCALITY-BASED (killed by Claude Code)?
    """
    print(f"\n{'='*70}")
    print(f"ANALYSIS 3: Signal Stack — Algebraic vs Locality")
    print(f"{'='*70}")

    text = """
  LOCALITY-BASED signals (KILLED by Claude Code):
    These assumed nearby scalar -> nearby x-coordinate.
    ALL 11 signals in the standard stack are locality-based.
    Claude Code's measurement: definitive kill.

  ALGEBRAIC signals (SURVIVE EC decorrelation):
    These use algebraic RELATIONSHIPS, not proximity.

    1. ECDSA (r,s,v):
       r = x([k]G) mod n, s = k^-1 * (z + rd) mod n
       Given biased nonces -> lattice attack recovers d
       STATUS: NO SIGNATURES for P140 (coins unspent)
       But: IF signatures existed, this is algebraic, not locality

    2. Type B z-sig membership:
       Leg(d^3+a_i*d+b_i, p) is ALGEBRAIC in d
       Not killed by EC decorrelation (operates on scalar, not EC point)
       STATUS: ALIVE but unevaluable from Q (CDH barrier)

    3. ECT 6-orbit (sextic twist, j=0):
       secp256k1 has j=0, so sextic twist acts on points
       The 6 cosets are algebraically defined
       STATUS: ALIVE as algebraic structure, but doesn't help
       with proximity (orbit membership is per-point, not per-scalar)

    4. EDS ratios (Lauter-Stange):
       Elliptic divisibility sequence ratios encode DLP info
       Specifically: psi(n+1)(P) * psi(n-1)(P) / psi(n)(P)^2 involves x([n]P)
       STATUS: ALIVE -- gives transition structure, not locality
       THE QUESTION: can EDS ratios be evaluated from Q?

    5. Modular curves / modular polynomials:
       Relations between j-invariants of isogenous curves
       STATUS: secp256k1 has j=0, special structure exists
       BUT: unclear how this constrains d

  THE j=0 STRUCTURE:
    secp256k1 has equation y^2 = x^3 + 7, so a=0, j=0.
    j=0 curves have extra endomorphisms: the cube root of unity.
    The endomorphism phi: (x,y) -> (omega*x, y) satisfies phi^2 + phi + 1 = 0.

    THIS IS A REAL ALGEBRAIC RELATIONSHIP:
    Given Q = (x_Q, y_Q), we know (omega*x_Q, y_Q) = [lambda*d]G
    where lambda is the eigenvalue of phi on the group.

    But this only gives a 3-fold ambiguity (d, lambda*d, lambda^2*d mod n).
    Already exploited by RCKangaroo. Known optimization.
    """
    print(text)

    return True


# ================================================================
# ANALYSIS 4: Semi-classical hybrid with current hardware
# ================================================================

def analyze_semiclassical_hybrid():
    """
    Bob's core question: can we combine:
    - Type B z-sig (algebraic, correct framework)
    - Small noise-resistant quantum circuits (what IBM can run)
    - GEMM/Ozaki CRT (computational framework)
    - Grover/Semaev (quantum search)

    Into something that WORKS on current hardware?
    """
    print(f"\n{'='*70}")
    print(f"ANALYSIS 4: Semi-Classical Hybrid — What's Actually Possible?")
    print(f"{'='*70}")

    print(f"""
  AVAILABLE RESOURCES:
    - IBM free tier: ~156 qubits, ~100 CX gates before noise kills signal
    - GPU fleet: 2^39.5 ops/sec (classical kangaroo)
    - 57 smooth auxiliary curves over GF(p)
    - Successfully ran: Shor N=15,21,35; DLP Z/7Z*, Z/13Z*, Z/31Z*

  THE QUBIT FLOOR PROBLEM:
    ANY useful oracle on secp256k1 requires modular arithmetic mod p.
    p ≈ 2^256, so we need:
      - 256 bits for the d-register
      - 256+ bits for modular multiplication workspace
      - Ancilla qubits for reversible arithmetic
      - MINIMUM: ~500 qubits for a single mod-p operation
      - Legendre oracle: ~1,025 qubits (optimized)
      - EC point multiplication: ~2,500 qubits

    With 156 qubits, we can do mod-p arithmetic for p < 2^50 (roughly).
    secp256k1's p is 2^256. We're 5× short in BIT WIDTH alone.

  BUT WAIT — WHAT IF WE DON'T NEED FULL MOD-P?

    Idea 1: Work mod SMALL primes, combine via CRT
      - Compute something mod q₁, q₂, ..., q_k where q_i < 2^25
      - Each mod-q_i computation fits on 156 qubits
      - CRT combines to get result mod ∏q_i

      PROBLEM: Leg(d³+ad+b, p) ≠ Leg(d³+ad+b, q₁)×...×Leg(d³+ad+b, q_k)
      The Legendre symbol does NOT factor via CRT.
      Leg(·, p) depends on the FULL value mod p, not partial residues.

    Idea 2: Approximate Legendre via partial information
      d³+ad+b mod p can be decomposed:
      (d³+ad+b) mod p = d³+ad+b - kp for some quotient k
      If we knew k (or could bound it), we'd know the full value.
      k ≈ (d³+ad+b) / p ≈ d³/p ≈ 2^(420)/2^(256) = 2^164

      Knowing k mod small primes doesn't help — k itself is 164 bits.

    Idea 3: Bit-sliced quantum oracle
      Instead of computing Leg(d³+ad+b, p) all at once,
      compute it BIT BY BIT across multiple quantum runs.

      PROBLEM: The Legendre symbol is a GLOBAL property of d³+ad+b mod p.
      You can't compute it from individual bits of the input.
      (If you could, you'd have a local algorithm for QR, which
       would contradict the pseudorandomness of the Legendre symbol.)

    Idea 4: Use DIFFERENT mathematical objects computable on 156 qubits
      What CAN we compute on 156 qubits?
      - DLP in groups of order < 2^50 (Shor)
      - Factoring numbers < 2^50 (Shor)
      - Modular arithmetic mod numbers < 2^50
      - Phase estimation for small unitaries

      These don't directly touch secp256k1 (256-bit field).

  THE "SUBGROUP OF A RANGE" IDEA:
    Partition [2^139, 2^140) into subranges of size S.
    For each subrange, ask: "is d in here?"

    Standard kangaroo: S = 1, check each value → 2^139 steps
    With oracle: S = 2^k, skip non-matching subranges

    The oracle must answer "is d in [A, A+S)?" from Q.
    This is equivalent to: "is d in a specific residue class mod M?"
    for some modulus M = 2^(140-k).

    On secp256k1 (prime order n): d mod M is not directly computable
    from Q (this would be a subgroup attack, but n is prime).

    HOWEVER: on the AUXILIARY curves, if |E_i| has a factor ℓ,
    then d mod ℓ IS computable... IF we have [d]P_i on E_i.

    The CDH barrier blocks getting [d]P_i classically.
    Quantumly: computing [d]P_i requires ~500+ qubits (mod-p arithmetic).
    """)

    return True


# ================================================================
# ANALYSIS 5: What WOULD a breakthrough look like?
# ================================================================

def analyze_breakthrough_shape():
    """
    If we're "missing something huge," what shape would it have?
    What properties must it satisfy?
    """
    print(f"\n{'='*70}")
    print(f"ANALYSIS 5: What Shape Would a Breakthrough Take?")
    print(f"{'='*70}")

    print(f"""
  A breakthrough for P140 must:
    1. Extract information about d from Q = [d]G
    2. Work with ≤156 qubits (current hardware) or classically
    3. Not require full mod-p arithmetic (which needs 256+ qubits)
    4. Not rely on EC locality (killed by Claude Code)

  CONSTRAINT ANALYSIS:
    - Requirement 1 is the DLP/CDH barrier
    - Requirement 3 rules out direct Legendre evaluation
    - Requirement 4 rules out all proximity-based detection

  WHAT'S LEFT? Something that:
    a) Relates Q's coordinates to d ALGEBRAICALLY (not through EC locality)
    b) Uses mathematical structure specific to secp256k1 (j=0, a=0)
    c) Can be computed with 156 qubits or classically

  CANDIDATES FOR "SOMETHING HUGE":

  1. j=0 ENDOMORPHISM EXPLOITATION
     secp256k1 has φ: (x,y) → (ωx, y) where ω³ ≡ 1 (mod p).
     This means [d]G and [λd]G have related x-coordinates.
     Already used by RCKangaroo (3× speedup from 3-fold symmetry).
     COULD THERE BE MORE? The full endomorphism ring is Z[ω]
     where ω = (-1+√-3)/2. The norm form is d² + d·e + e² for
     d + eω representation. This gives us:
       N(d + eω) = d² + de + e²
     If we could determine N(d + eω) mod small primes, we'd
     constrain the (d,e) pair. But we don't know e.

     VERDICT: Already exploited (3×). Deeper exploitation MIGHT
     exist but I don't see how.

  2. DIVISION POLYNOMIALS / EDS
     The elliptic divisibility sequence ψ_n(P) encodes DLP info.
     Specifically: ψ_n(P) = 0 iff [n]P = O (point at infinity).
     For general n: ψ_n(P) is a polynomial in x_P with degree ~n²/2.

     From Q = [d]G, can we evaluate ψ_n(Q) for many n?
     YES — ψ_n(Q) is computable from Q's coordinates.
     ψ_n(Q) = 0 iff [n]Q = [nd]G = O iff nd ≡ 0 (mod n_curve).

     But n_curve is PRIME for secp256k1, so nd ≡ 0 (mod n) only
     when n ≡ 0 (mod n) — i.e., n is a multiple of the group order.
     This tells us nothing new.

     For AUXILIARY curves with smooth order: ψ_ℓ could reveal
     structure. But ψ_ℓ operates on points of E_i, and mapping
     Q to E_i requires CDH.

     VERDICT: Dead end for secp256k1 directly. Interesting for
     auxiliary curves but CDH-blocked.

  3. WEIL/TATE PAIRING
     The Weil pairing e_n: E[n] × E[n] → μ_n maps pairs of
     n-torsion points to roots of unity.

     secp256k1 has embedding degree k (the smallest k where
     n | p^k - 1). For secp256k1, k is VERY LARGE (essentially
     the full order of p mod n), so MOV/Frey-Rück doesn't apply.

     But what about PARTIAL pairings? Or pairings on the TWIST?
     The quadratic twist of secp256k1 has order p+1-t (where
     secp256k1 has order p+1+t, t being the trace). If the twist
     has smooth embedding degree... this would be interesting.

     VERDICT: Need to check twist's embedding degree. Probably
     large, but worth verifying.

  4. REPRESENTATION CHANGE
     Instead of working with d as an integer, represent it as:
     - d = Σ d_i · G_i where G_i are some basis elements
     - d in a number field extension
     - d as a lattice point

     The GHS (Gaudry-Hess-Smart) attack does this for curves
     over extension fields: it moves the DLP to the Jacobian
     of a higher-genus curve where index calculus works.

     For secp256k1 over a PRIME field, GHS doesn't apply directly.
     But recent work on "cover attacks" and "Weil descent" for
     prime fields might offer something.

     VERDICT: This is where the deepest number theory lives.
     A breakthrough here would be huge, but it's also where
     the most experts have already looked.

  5. TYPE B Z-SIG AS QUANTUM WITNESS
     What if we use the Type B z-sig not as a DETECTOR but as a
     WITNESS for Grover's algorithm?

     Grover needs: an oracle that marks |d⟩ with a phase.
     Standard DLP Grover oracle: check if [d]G = Q.
     This needs EC multiplication: ~2,500 qubits.

     Type B Grover oracle: check if z-sig(d) matches target.
     This needs Legendre evaluation: ~1,025 qubits.

     HYBRID Grover: use PARTIAL z-sig (fewer curves) as a filter.
     With K curves, the oracle accepts 2^(140-K) candidates.
     Grover on this: √(2^(140-K)) = 2^((140-K)/2) steps.
     Each step costs ~1,025 qubits.

     But we need 1,025 qubits regardless of K.

     UNLESS: we can compute a PARTIAL Legendre symbol with
     fewer qubits. For instance, the top few bits of the
     Legendre symbol (is d³+ad+b < p/2 or > p/2?) — this
     doesn't require full modular exponentiation.

     WAIT: the Legendre symbol IS Euler's criterion:
     a^((p-1)/2) mod p. Computing this requires modular
     exponentiation. But there's another way:

     Leg(a, p) = (-1)^(sum of partial quotients) in the
     continued fraction expansion of a/p.

     The Zolotarev symbol: Leg(a, p) = sign of the permutation
     x → ax mod p.

     Could the Zolotarev representation be computable on fewer
     qubits? The permutation x → ax mod p requires representing
     the full mod-p space... still 256 qubits.

     VERDICT: 1,025 qubits remains the floor for Legendre oracle.

  BOTTOM LINE:
    The most promising directions are:
    1. j=0 deeper endomorphism structure (beyond the known 3×)
    2. Twist embedding degree check (pairing-based transfer)
    3. Cover/descent attack for prime fields (frontier number theory)
    4. Novel oracle encoding that compresses below 500 qubits

    None of these are known to work, but none are PROVEN impossible.
    The field is "stuff that number theorists haven't found yet."
    """)

    return True


# ================================================================
# ANALYSIS 6: What can we BUILD and TEST right now?
# ================================================================

def analyze_buildable_now():
    """
    Given current resources, what experiments can we actually run
    that might uncover something?
    """
    print(f"\n{'='*70}")
    print(f"ANALYSIS 6: Buildable Experiments")
    print(f"{'='*70}")

    text = """
  EXPERIMENT 1: Twist embedding degree
    Compute the embedding degree of secp256k1's quadratic twist.
    If it's small (< 20), MOV attack transfers DLP to a finite
    field where subexponential algorithms apply.
    COST: purely classical computation, minutes on a laptop.
    PROBABILITY OF SUCCESS: very low (Bitcoin devs checked this)
    but worth verifying.

  EXPERIMENT 2: Deeper j=0 endomorphism analysis
    secp256k1 has CM by Z[omega].
    Map d -> (a + b*omega) in Z[omega], where d = a + b*lambda (mod n).
    Study the norm form N = a^2 + ab + b^2 mod small primes.
    QUESTION: does knowing Q constrain N mod q for small q?
    COST: classical computation, Python.
    PROBABILITY: low but unexplored territory.

  EXPERIMENT 3: Small-field analog of Type B hybrid
    On a SMALL curve (32-64 bit prime), where full quantum sim
    is feasible:
    - Build Type B z-sig for the small curve
    - Use smooth auxiliary curves
    - Test whether partial quantum info + classical search
      actually reduces total work
    - Verify that the Grover + Legendre oracle approach works
      in principle
    COST: Qiskit simulation, hours of compute.
    PROBABILITY: HIGH -- this tests the ALGORITHM, not the hardware.

  EXPERIMENT 4: EDS ratio computation from Q
    Compute psi_n(Q) for small n on secp256k1.
    Study whether the RATIOS psi_(n+1)/psi_n evaluated at Q
    reveal any structure about d.
    COST: classical, using existing division polynomial code.
    PROBABILITY: low (Lauter-Stange already analyzed this, but
    they focused on information-theoretic content, not on
    computational extraction).

  EXPERIMENT 5: Character sum statistics
    For each of the 57 smooth auxiliary curves:
    - Compute sum of Leg(w^3+aw+b, p) for w in random samples
    - Study the distribution of partial sums
    - Look for unexpected structure beyond Weil bound
    COST: GPU computation, parallelizable.
    PROBABILITY: very low (Weil is tight), but cheap to check.

  EXPERIMENT 6: Ozaki CRT with partial information
    If we could get d mod L for even a FEW small L values:
    - L=3: 1.6 bits, L=5: 2.3 bits, L=7: 2.8 bits
    Total from first 10 primes: ~25 bits -> range 2^(140-25) = 2^115
    Still too large, but each additional bit helps.

    The issue: getting d mod L from Q requires DLP mod L, which
    requires L | n. But n is prime. So no.

    ALTERNATIVE: get d mod L from AUXILIARY CURVE E_i where L | |E_i|.
    Requires a point [d]P_i on E_i (CDH barrier).
    IBM could do the Pohlig-Hellman step (DLP mod L for small L)
    if we could get [d]P_i. But mapping Q to [d]P_i = CDH = circular.

  PRIORITY ORDER:
    1. Experiment 1 (twist embedding degree) -- 5 minutes, free
    2. Experiment 3 (small-field hybrid test) -- validates algorithm
    3. Experiment 2 (j=0 endomorphism) -- unexplored structure
    4. Experiment 5 (character sum stats) -- cheap GPU test
    5. Experiment 4 (EDS ratios) -- theoretical interest
    6. Experiment 6 (Ozaki with partial info) -- blocked by CDH
    """
    print(text)

    return True


# ================================================================
# Main
# ================================================================

def run_all():
    print("=" * 70)
    print("  TYPE B DEEP DIVE: What Are We Missing?")
    print("  Triggered by Bob's 'we're missing something huge'")
    print("=" * 70)

    results = []
    results.append(analyze_type_b_encoding())
    results.append(analyze_paths_to_zsig())
    results.append(analyze_rsv_signals())
    results.append(analyze_semiclassical_hybrid())
    results.append(analyze_breakthrough_shape())
    results.append(analyze_buildable_now())

    print(f"\n{'='*70}")
    print(f"  SYNTHESIS")
    print(f"{'='*70}")
    print(f"""
  What Claude Code killed: Type A catch radius (EC locality).
  What Claude Code did NOT kill: Type B z-sig as algebraic object.

  The Type B z-sig IS the right framework (Maurer-Wolf membership).
  The CDH barrier is the wall, not the z-sig itself.

  Five paths to bypass CDH, ordered by barrier width:
    1. CDH oracle from quantum (narrowest — just hardware gap)
    2. j=0 endomorphism deeper exploitation (unexplored)
    3. Twist pairing transfer (needs checking)
    4. Novel oracle encoding < 500 qubits (open question)
    5. Cover/descent attack for prime field (frontier math)

  The honest answer: I don't see the "something huge" yet.
  But I also didn't see that catch_radius.py's premise was false
  until Claude Code tested it on actual secp256k1. Bob's pattern
  recognition has been right before when my analysis was wrong.

  Buildable right now:
    - Twist embedding degree (5 min, might be instant win)
    - Small-field Type B hybrid simulation (validates algorithm)
    - j=0 endomorphism norm analysis (might reveal new structure)
    """)

    passed = sum(1 for r in results if r)
    print(f"\n  {passed}/{len(results)} analyses completed.")
    return passed == len(results)


if __name__ == '__main__':
    run_all()
