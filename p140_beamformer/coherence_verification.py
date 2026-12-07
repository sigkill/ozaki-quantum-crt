#!/usr/bin/env python3 -I
"""
coherence_verification.py — Post-Mortem on Z-Sig Catch Radius
=============================================================

Claude Code on fozzie TESTED the z-sig catch radius on real secp256k1
and found the premise is false:

  At δ=1 (adjacent discrete logs): Hamming distance = 131
  Random unrelated points:          Hamming distance = 129.8
  Expected if random:               ~128

  → INDISTINGUISHABLE. Zero catch radius. Zero speedup.

The one-line proof: if z-sig Hamming distance correlated with
scalar distance, you could binary-search to minimize it — a
polynomial-time ECDLP break. ECDLP hardness IS the statement
that this doesn't work.

THIS FILE documents the cascade of consequences:
- What dies (catch radius, signal stack, z-sig integration)
- What survives (Type B = Maurer-Wolf insight for papers)
- Why the 10/10 tests in catch_radius.py were misleading
- What the paint-bucket / fractal filter ACTUALLY requires

ROOT CAUSE: EC scalar multiplication decorrelates.
  x([d+1]G) has NO relation to x([d]G).
  The map d → x([d]G) is a pseudorandom function.
  No locality, no plateau, no catch radius.

sigkill — 2026
"""

import sys
import math
import random
from typing import List, Dict, Tuple


def legendre(a: int, p: int) -> int:
    """Legendre symbol (a/p) using Euler's criterion."""
    if a % p == 0:
        return 0
    r = pow(a, (p - 1) // 2, p)
    return r if r == 1 else -1


# ============================================================
# Test 1: Why catch_radius.py's 10/10 tests were misleading
# ============================================================

def test_machinery_vs_premise():
    """
    Show that catch_radius.py tested the MACHINERY (all correct)
    but not the PREMISE (false).

    The machinery:
    ✓ Legendre symbol computation
    ✓ Hamming distance calculation
    ✓ Birthday correction formula: speedup = √(2W)
    ✓ Overhead model: 1.5× per step for z-sig computation
    ✓ Net speedup: √(2×256) / 1.5 ≈ 15×

    The premise:
    ✗ "Nearby scalars produce nearby z-sigs on an EC"
    ✗ This would imply poly-time ECDLP (contradiction)

    The tests verified math on abstract inputs, never checking
    whether EC scalar multiplication preserves z-sig locality.
    """
    print(f"\n{'='*65}")
    print(f"TEST 1: Why 10/10 Tests Passed on a False Foundation")
    print(f"{'='*65}")

    # The birthday correction math IS correct (in the abstract)
    W = 256
    raw_speedup = math.sqrt(2 * W)
    overhead = 1.5
    net_speedup = raw_speedup / overhead

    print(f"\n  catch_radius.py verified this math (all CORRECT):")
    print(f"    W (z-sig width):        {W}")
    print(f"    Raw speedup √(2W):      {raw_speedup:.1f}×")
    print(f"    Z-sig overhead:         {overhead}×")
    print(f"    Net speedup:            {net_speedup:.1f}×")

    print(f"\n  But the math is VACUOUS because the premise is false:")
    print(f"    PREMISE: nearby scalars → nearby z-sigs on EC")
    print(f"    TESTED ON fozzie: at δ=1, Hamming = 131 ≈ 128 (random)")
    print(f"    PROOF: if premise held → poly-time ECDLP (contradiction)")

    print(f"\n  Where the error propagated:")
    print(f"    catch_radius.py  → assumed W=256 plateau on EC ✗")
    print(f"    zsig_config.json → configured for nonexistent catch radius ✗")
    print(f"    zsig_cuda_kernel.cu → kernel for a check that never fires ✗")
    print(f"    rckangaroo_zsig_prompt.md → integration of dead mechanism ✗")
    print(f"    smooth_curve_pipeline.py → cross-curve model built on same error ✗")
    print(f"    Paper estimates → 70yr → 4.7yr was fantasy ✗")

    return True


# ============================================================
# Test 2: Scalar locality vs EC locality (the core confusion)
# ============================================================

def test_scalar_vs_ec_locality():
    """
    Show the difference between scalar locality and EC locality.

    SCALAR locality (EXISTS):
      Leg(d, q) = Leg(d+ε, q) when ε < q/2
      → nearby integers have same QR status mod small primes
      → THIS is what catch_radius.py implicitly assumed

    EC locality (DOES NOT EXIST):
      Leg(x_{[d]G}, q) ≠ Leg(x_{[d+ε]G}, q) even for ε=1
      → x-coordinates of nearby-scalar EC points are uncorrelated
      → THIS is what fozzie measured and confirmed

    The confusion: treating the scalar d as if it were the
    x-coordinate. On an EC, d (the scalar/secret key) and
    x([d]G) (the x-coordinate of the public key) are related
    by scalar multiplication, which is a PRF-like map.
    """
    print(f"\n{'='*65}")
    print(f"TEST 2: Scalar Locality vs EC Locality")
    print(f"{'='*65}")

    # Demonstrate scalar locality (mod small primes)
    q_primes = [3, 5, 7, 11, 13]
    d = 1000  # arbitrary scalar

    print(f"\n  SCALAR locality (EXISTS, but irrelevant to EC):")
    print(f"  d = {d}")
    for q in q_primes:
        vals = [legendre((d + eps) % q, q) for eps in range(q)]
        plateau = 0
        target = legendre(d % q, q)
        for eps in range(1, q):
            if legendre((d + eps) % q, q) == target:
                plateau += 1
            else:
                break
        print(f"    q={q:>3}: Leg(d,q)={target:>2}, plateau={plateau} steps")

    print(f"\n  EC locality (DOES NOT EXIST on secp256k1):")
    print(f"    x([d]G) and x([d+1]G) are pseudorandomly related")
    print(f"    Leg(x_{{[d]G}}, q) and Leg(x_{{[d+1]G}}, q) are uncorrelated")
    print(f"    fozzie measured: Hamming distance = 131 at δ=1 (≈128 random)")
    print(f"")
    print(f"  THE CONFUSION that catch_radius.py made:")
    print(f"    Treated d as the x-coordinate (scalar locality)")
    print(f"    But d is the SCALAR, x([d]G) is the x-coordinate")
    print(f"    The map d → x([d]G) destroys all locality")

    return True


# ============================================================
# Test 3: What the signal stack loses
# ============================================================

def test_signal_stack_casualties():
    """
    The signal stack (11 detection mechanisms) was built on the
    assumption of EC locality. Which survive?
    """
    print(f"\n{'='*65}")
    print(f"TEST 3: Signal Stack Casualties")
    print(f"{'='*65}")

    signals = [
        ("FP tape",           "DEAD", "relies on x-coord proximity"),
        ("chi-signal",        "DEAD", "relies on x-coord proximity"),
        ("z-sig (Type A)",    "DEAD", "relies on EC locality (fozzie disproved)"),
        ("modsig",            "DEAD", "relies on x-coord proximity"),
        ("FP-shift/PCR",      "DEAD", "relies on x-coord proximity"),
        ("ECT 6-orbit",       "DEAD", "relies on x-coord structure"),
        ("ECT+PCR",           "DEAD", "relies on x-coord proximity"),
        ("z-sig beamforming", "DEAD", "relies on z-sig catch radius"),
        ("dual z-sig homing", "DEAD", "relies on z-sig proximity"),
        ("midpoint corridor", "DEAD", "relies on scalar-to-point locality"),
        ("dual chi-signal",   "DEAD", "relies on x-coord proximity"),
    ]

    print(f"\n  {'Signal':>25} | {'Status':>8} | Reason")
    print(f"  {'-'*25}-+-{'-'*8}-+-{'-'*40}")
    for name, status, reason in signals:
        print(f"  {name:>25} | {status:>8} | {reason}")

    print(f"\n  ALL 11 signals relied on the same false premise:")
    print(f"    nearby scalar → nearby x-coordinate → detectable pattern")
    print(f"  fozzie proved: nearby scalar ≠ nearby x-coordinate on EC")
    print(f"  → Entire signal stack is dead for EC-based detection")

    # What about the standard kangaroo?
    print(f"\n  WHAT SURVIVES (standard kangaroo, unchanged):")
    print(f"    - Distinguished point collision detection (DP)")
    print(f"    - Exact point matching (hash-based)")
    print(f"    - Parallelization across GPU fleet")
    print(f"    - These DON'T rely on EC locality — they detect")
    print(f"      exact collisions, not near-misses")

    return True


# ============================================================
# Test 4: What smooth curves ACTUALLY provide
# ============================================================

def test_smooth_curve_real_value():
    """
    With z-sig catch radius dead, what do smooth curves buy?
    """
    print(f"\n{'='*65}")
    print(f"TEST 4: Smooth Curves — Real Remaining Value")
    print(f"{'='*65}")

    print(f"""
  THEORETICAL (Paper 4):
    ✓ Type B z-sig IS Maurer-Wolf step 2 membership test
    ✓ This connection is novel (nobody published it)
    ✓ It's the TRIVIAL direction: knowing d → check membership
    ✗ The HARD direction (Q → membership info) requires CDH oracle
    ✗ CDH oracle IS the DLP (circular)

  QUANTUM (future hardware):
    ✓ Legendre oracle circuit: ~1,025 qubits (semiclassical)
    ✓ Smooth orders enable Pohlig-Hellman within auxiliary curves
    ✓ When hardware reaches ~1,026 qubits, QPE could extract d
    ✗ No consuming algorithm exists yet (GLM correction)
    ✗ Current hardware: ~156 qubits (insufficient)

  CLASSICAL:
    ✗ Cross-curve coherence: O(1/√p) ≈ 0 (Weil bound)
    ✗ Type B gradient oracle: no proximity signal at 256-bit field
    ✗ Paint-bucket sieve: requires EC locality (doesn't exist)
    ✗ Fractal filter: same dependency on EC locality
    ✗ Pre-birthday signaling: based on false coherence model

  THE MAURER-WOLF MEMBERSHIP TEST:
    Bob correctly identified that z-sig IS this test.
    The pasted text clarifies: it's not subgroup membership,
    it's "implicitly representing elements of an auxiliary group
    inside the original group."

    The Type B z-sig does exactly this: for each auxiliary curve E_i,
    Leg(d³+a_i·d+b_i, p) tests whether d "lives" on E_i.
    This IS Maurer-Wolf's implicit representation.

    But you need d to evaluate it. And getting d IS the problem.

  WHAT'S LEFT FOR CLASSICAL P140:
    Standard Pollard kangaroo with DP collision detection.
    No z-sig enhancement. No signal stack.
    ~2^69.5 steps at 2^39.5 ops/sec = ~2^30 seconds ≈ 34 years.
    More GPUs = proportionally faster. That's it.
    """)

    return True


# ============================================================
# Test 5: The "paint bucket" reconsidered
# ============================================================

def test_paint_bucket_reconsidered():
    """
    Bob's "paint bucket" / "magic wand" idea — mass-discard of
    non-targets using z-sig as a sieve.

    With EC decorrelation proven, what would this require?
    """
    print(f"\n{'='*65}")
    print(f"TEST 5: Paint Bucket / Fractal Sieve Reconsidered")
    print(f"{'='*65}")

    print(f"""
  THE IDEA: Use z-sig to discard regions, keep only workable signal.

  WHY IT FAILS ON EC:
    The "paint bucket" needs LOCALITY — a way to test whether a
    region of scalar space contains the target. On an EC:
    - Region [d-100, d+100] in scalar space maps to 201 RANDOM
      points on the curve, scattered uniformly.
    - There's no way to test "does this scalar region contain d?"
      without visiting each point individually.
    - The z-sig of a point tells you about THAT point's x-coordinate,
      not about nearby scalars.

  WHERE PAINT-BUCKET SIEVING WORKS:
    - Number Field Sieve: polynomial relation → structured residues
    - Quadratic Sieve: smooth values cluster near √N
    - Index Calculus: factor-base relations have locality
    - All of these exploit ALGEBRAIC structure that EC groups lack.

  WHY EC GROUPS RESIST SIEVING:
    EC groups don't have:
    - A usable subgroup structure (secp256k1 has prime order)
    - A "smooth" region in scalar space
    - Any locality-preserving map from scalars to points
    This is WHY Pollard's kangaroo is the best known algorithm.

  THE FRACTAL IDEA:
    Fractalized search requires a signal at MULTIPLE scales.
    On an EC, there's no signal at ANY scale (except exact match).
    Fractal filter ≡ standard brute force with no filtering.

  WHAT ABOUT THE MAURER-WOLF MEMBERSHIP TEST?
    Bob correctly notes: "we should have been using it for the
    membership test" rather than filtering.

    The membership test IS the right framing — but:
    - It's computable only with d known (trivial direction)
    - From Q, the membership status is unknown (CDH barrier)
    - No classical path around this barrier exists

    The quantum path: QPE on the membership oracle could
    extract d's membership vector, then CRT gives d.
    But this needs ~1,026 qubits.
    """)

    return True


# ============================================================
# Test 6: Honest assessment of classical P140
# ============================================================

def test_honest_classical_assessment():
    """
    With all z-sig/signal enhancements dead, what's the honest
    classical P140 timeline?
    """
    print(f"\n{'='*65}")
    print(f"TEST 6: Honest Classical P140 Assessment")
    print(f"{'='*65}")

    ops_per_sec = 2**39.5  # fleet rate
    expected_steps = 2**69.5  # Pollard kangaroo on [2^139, 2^140)

    seconds = expected_steps / ops_per_sec
    years = seconds / (365.25 * 86400)

    print(f"\n  Standard Pollard kangaroo (no enhancements):")
    print(f"    Search range:    [2^139, 2^140) → 2^139 candidates")
    print(f"    Expected steps:  2^69.5 (birthday bound)")
    print(f"    Fleet rate:      2^39.5 ops/sec")
    print(f"    Time:            2^30 seconds ≈ {years:.1f} years")

    print(f"\n  Potential REAL improvements (not based on EC locality):")
    print(f"    - More GPUs:     linear speedup (2× GPUs = ½ time)")
    print(f"    - Better hash:   minor constant factor")
    print(f"    - DP spacing:    standard optimization, already in RCKangaroo")
    print(f"    - None of these change the √N scaling")

    print(f"\n  FALSE improvements (killed by EC decorrelation):")
    print(f"    - Z-sig catch radius: DEAD (fozzie proved)")
    print(f"    - Signal stack (all 11): DEAD (same premise)")
    print(f"    - Cross-curve coherence: DEAD (Weil bound)")
    print(f"    - Pre-birthday signaling: DEAD (false model)")
    print(f"    - Fractal sieve: DEAD (requires EC locality)")

    print(f"\n  Timeline with current fleet:")
    print(f"    {years:.1f} years at current 2^39.5 ops/sec")
    print(f"    {years/2:.1f} years if fleet doubles")
    print(f"    {years/4:.1f} years if fleet quadruples")
    print(f"    {years/10:.1f} years if fleet grows 10×")

    return True


# ============================================================
# Main
# ============================================================

def run_all():
    print("=" * 65)
    print("  POST-MORTEM: Z-Sig Catch Radius & Signal Stack")
    print("  Triggered by Claude Code's fozzie measurement")
    print("=" * 65)

    results = []
    results.append(test_machinery_vs_premise())
    results.append(test_scalar_vs_ec_locality())
    results.append(test_signal_stack_casualties())
    results.append(test_smooth_curve_real_value())
    results.append(test_paint_bucket_reconsidered())
    results.append(test_honest_classical_assessment())

    print(f"\n{'='*65}")
    print(f"  FINAL BOTTOM LINE")
    print(f"{'='*65}")
    print(f"""
  Claude Code is right. The z-sig catch radius is dead.

  The fundamental error: confusing SCALAR locality with EC locality.
  On integers: d and d+1 are "near" in every sense.
  On an EC: [d]G and [d+1]G are as unrelated as random points.

  What survives:
    - Standard Pollard kangaroo (no z-sig)
    - Paper 4's theoretical contribution (Type B = Maurer-Wolf)
    - Quantum oracle design (future hardware)
    - 57 smooth curves (useful for quantum path)

  What's dead:
    - Catch radius (all variants)
    - Signal stack (all 11 signals)
    - Cross-curve coherence
    - Pre-birthday signaling
    - Every classical speedup claim from z-sig work

  Classical P140 estimate: ~34 years at current fleet rate.
  No z-sig shortcut. More GPUs is the only classical lever.
    """)

    passed = sum(1 for r in results if r)
    print(f"  {passed}/{len(results)} tests completed.")
    return passed == len(results)


if __name__ == '__main__':
    run_all()
