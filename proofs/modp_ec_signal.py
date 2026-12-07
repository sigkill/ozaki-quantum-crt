#!/usr/bin/env python3
"""
modp_ec_signal.py — Test whether EC arithmetic mod small primes leaks d mod q.

Bob's idea: replace full secp256k1 EC multiplication with cheap
EC group law mod small auxiliary primes p_i. This would be trivially
implementable in a quantum circuit (small modular arithmetic).

Key question: does k·G computed on E(F_p_i) (the AUXILIARY curve)
correlate with d or d mod q on secp256k1?

Two distinct things to test:
  A) k·G on E(F_p_i): group law mod p_i (different curve!)
  B) x(k·G on secp256k1) mod p_i: the REAL x-coord reduced mod p_i
     (requires full secp256k1 EC mul first, then reduce)

If (A) correlates with d mod q, we have a cheap quantum oracle.
If only (B) correlates, we still need full EC mul (expensive).

Also test: Legendre-chain signals — iterated Legendre evaluations
that might encode distance information without any EC.
"""

import math
import random

# secp256k1
FIELD = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
N_ORD = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
GX = 0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798
GY = 0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8
G = (GX, GY)

def modinv(a, m):
    return pow(a, m - 2, m)

def ec_add_mod(p1, p2, field):
    """EC addition on y²=x³+7 mod field."""
    if p1 is None: return p2
    if p2 is None: return p1
    x1, y1 = p1[0] % field, p1[1] % field
    x2, y2 = p2[0] % field, p2[1] % field
    if x1 == x2:
        if y1 != y2 or y1 == 0: return None
        lam = (3 * x1 * x1) * modinv(2 * y1, field) % field
    else:
        lam = (y2 - y1) * modinv(x2 - x1, field) % field
    x3 = (lam * lam - x1 - x2) % field
    y3 = (lam * (x1 - x3) - y1) % field
    return (x3, y3)

def ec_mul_mod(k, point, field):
    """EC scalar multiplication on y²=x³+7 mod field."""
    k = k % field  # Note: should be mod group_order, but we don't know it for aux curves
    result = None
    addend = (point[0] % field, point[1] % field)
    while k:
        if k & 1:
            result = ec_add_mod(result, addend, field)
        addend = ec_add_mod(addend, addend, field)
        k >>= 1
    return result

def ec_add_secp(p1, p2):
    """EC addition on secp256k1."""
    return ec_add_mod(p1, p2, FIELD)

def ec_mul_secp(k, point):
    """EC scalar multiplication on secp256k1."""
    k = k % N_ORD
    result = None
    addend = point
    while k:
        if k & 1:
            result = ec_add_secp(result, addend)
        addend = ec_add_secp(addend, addend)
        k >>= 1
    return result

def legendre(a, p):
    if a % p == 0: return 0
    ls = pow(a, (p - 1) // 2, p)
    return -1 if ls == p - 1 else ls

# Solved puzzles
PUZZLES = {
    40: 1003651412950, 45: 19996463086597,
    50: 611140496167764, 55: 30045390491869460,
    60: 1135041350219496382, 65: 30568377312064202855,
    70: 541398728558958355251, 75: 26867813590624199498218,
    80: 1033559480530516676914879,
}

# Auxiliary primes (must have E(F_p) well-defined, i.e., p > 3)
AUX_PRIMES = [p for p in range(5, 300)
              if all(p % i != 0 for i in range(2, int(p**0.5)+1))]

TEST_QS = [7, 11, 13, 17, 19, 23, 29, 31, 37, 41]


def test_A_ec_mod_small_p():
    """
    Test A: Compute k·G on E(F_p_i) for auxiliary prime p_i.
    Does this correlate with d mod q?
    """
    print("=" * 70)
    print("TEST A: EC group law mod small primes")
    print("  Compute k·G on E(F_p_i) for each candidate k = 0..q-1")
    print("  Compare against d·G on E(F_p_i) [= ec_mul_mod(d, G, p_i)]")
    print("  Does the matching k correspond to d mod q?")
    print("=" * 70)

    # For each puzzle, check a few auxiliary primes
    for pnum, d in sorted(PUZZLES.items())[:5]:
        print(f"\n  Puzzle {pnum} (d ≈ 2^{d.bit_length()}):")

        for q in TEST_QS[:6]:
            d_mod_q = d % q
            correct_count = 0
            total_primes = 0

            for p_i in AUX_PRIMES[:30]:
                # G reduced to E(F_p_i)
                G_pi = (GX % p_i, GY % p_i)
                # Check if G_pi is on the curve mod p_i
                lhs = (G_pi[1] * G_pi[1]) % p_i
                rhs = (G_pi[0]**3 + 7) % p_i
                if lhs != rhs:
                    continue  # G doesn't reduce to a valid point on E(F_p_i)

                # Compute d·G on E(F_p_i)
                try:
                    dG_pi = ec_mul_mod(d, G_pi, p_i)
                except:
                    continue
                if dG_pi is None:
                    continue

                # For each candidate r, compute r·G on E(F_p_i)
                # Find which r matches dG_pi
                matching_r = []
                for r in range(q):
                    try:
                        rG_pi = ec_mul_mod(r, G_pi, p_i) if r > 0 else None
                    except:
                        continue

                    if rG_pi is None and dG_pi is None:
                        matching_r.append(r)
                    elif rG_pi is not None and dG_pi is not None:
                        if rG_pi[0] == dG_pi[0] and rG_pi[1] == dG_pi[1]:
                            matching_r.append(r)

                total_primes += 1
                if d_mod_q in matching_r:
                    correct_count += 1

            if total_primes > 0:
                pct = correct_count / total_primes * 100
                print(f"    q={q:2d}: d%q={d_mod_q:2d}  "
                      f"aux primes matching: {correct_count}/{total_primes} ({pct:.0f}%)")


def test_B_real_xcoord_mod_p():
    """
    Test B: Compute actual x(k·G on secp256k1) mod p_i.
    Does this correlate with d mod q?
    """
    print()
    print("=" * 70)
    print("TEST B: Real secp256k1 x-coordinate mod small primes")
    print("  For each q, r: does x(r·G on secp256k1) mod p_i == x_P mod p_i?")
    print("  If so, r might be d mod something.")
    print("=" * 70)

    for pnum, d in sorted(PUZZLES.items())[:4]:
        P = ec_mul_secp(d, G)
        xP = P[0]
        print(f"\n  Puzzle {pnum} (d ≈ 2^{d.bit_length()}):")

        for q in TEST_QS[:6]:
            d_mod_q = d % q

            # For each r, compute x(r·G) on secp256k1 and compare mod aux primes
            scores = {}
            for r in range(q):
                rG = ec_mul_secp(r, G) if r > 0 else None
                if rG is None:
                    scores[r] = 0
                    continue
                xR = rG[0]
                # Count how many aux primes agree
                match = sum(1 for p_i in AUX_PRIMES[:50]
                            if xR % p_i == xP % p_i)
                scores[r] = match

            ranked = sorted(scores.items(), key=lambda x: -x[1])
            best_r = ranked[0][0]
            correct = "✓" if best_r == d_mod_q else "✗"
            rank = next(i for i, (r, _) in enumerate(ranked) if r == d_mod_q) + 1
            print(f"    q={q:2d}: best_r={best_r:2d} d%q={d_mod_q:2d} {correct} "
                  f"(rank #{rank}/{q})")


def test_C_legendre_chain():
    """
    Test C: Legendre chain oracle — iterated Legendre evaluations.

    Idea: compute a "Legendre walk" from a starting value,
    using the chain: v_{n+1} = Legendre(v_n² + 7, p_i)
    (mimicking the curve equation y² = x³ + 7).

    Does the chain starting from d have a detectable signature
    that the chain from d mod q partially matches?
    """
    print()
    print("=" * 70)
    print("TEST C: Legendre chain (pseudo-EC walk via iterated Legendre)")
    print("  Chain: v_{n+1} = Legendre(v_n³ + 7, p_i)")
    print("  Does chain(d) partially match chain(d mod q)?")
    print("=" * 70)

    chain_len = 20

    for pnum, d in sorted(PUZZLES.items())[:4]:
        print(f"\n  Puzzle {pnum} (d ≈ 2^{d.bit_length()}):")

        for q in [7, 11, 13, 17]:
            d_mod_q = d % q

            # For each aux prime, build chain from d and from each r
            best_counts = {}
            n_primes = 0

            for p_i in AUX_PRIMES[:40]:
                # Chain from d
                chain_d = []
                v = d % p_i
                for _ in range(chain_len):
                    v = (v * v * v + 7) % p_i
                    chain_d.append(legendre(v, p_i) if v != 0 else 0)

                # Chain from each r
                for r in range(q):
                    chain_r = []
                    v = r % p_i
                    for _ in range(chain_len):
                        v = (v * v * v + 7) % p_i
                        chain_r.append(legendre(v, p_i) if v != 0 else 0)

                    # Match count
                    match = sum(1 for a, b in zip(chain_d, chain_r) if a == b)
                    best_counts[r] = best_counts.get(r, 0) + match

                n_primes += 1

            ranked = sorted(best_counts.items(), key=lambda x: -x[1])
            best_r = ranked[0][0]
            correct = "✓" if best_r == d_mod_q else "✗"
            rank = next(i for i, (r, _) in enumerate(ranked) if r == d_mod_q) + 1
            # Also show score gap
            top_score = ranked[0][1]
            correct_score = best_counts[d_mod_q]
            print(f"    q={q:2d}: best_r={best_r:2d} d%q={d_mod_q:2d} {correct} "
                  f"(rank #{rank}/{q}, gap={top_score-correct_score})")


def test_D_subgroup_chi():
    """
    Test D: Bob's specific idea — chi signal FROM the subgroup.

    For aux prime p_i where #E(F_p_i) has factor q:
    1. Find the subgroup of order q on E(F_p_i)
    2. Compute chi tape of the subgroup
    3. See if d's position in this chi tape is detectable from x_P
    """
    print()
    print("=" * 70)
    print("TEST D: Subgroup chi signal")
    print("  For E(F_p_i) with q | #E(F_p_i):")
    print("  Compute the q-element subgroup, its chi tape,")
    print("  and check if d mod q is identifiable from public key info.")
    print("=" * 70)

    for pnum, d in sorted(PUZZLES.items())[:4]:
        P = ec_mul_secp(d, G)
        xP = P[0]
        print(f"\n  Puzzle {pnum} (d ≈ 2^{d.bit_length()}):")

        for q in [7, 11, 13]:
            d_mod_q = d % q

            # Find aux primes where q divides #E(F_p_i)
            # For y²=x³+7 over F_p_i, count points
            found_primes = []
            for p_i in AUX_PRIMES[:60]:
                if p_i < 5: continue
                # Count #E(F_p_i) by brute force (small p_i)
                count = 1  # point at infinity
                for x in range(p_i):
                    rhs = (x*x*x + 7) % p_i
                    ls = legendre(rhs, p_i)
                    if ls == 1:
                        count += 2  # two points (x, ±y)
                    elif ls == 0:
                        count += 1  # one point (x, 0)

                if count % q == 0:
                    found_primes.append((p_i, count))

            if not found_primes:
                print(f"    q={q:2d}: no aux primes with q | #E(F_p_i) found")
                continue

            # For each such prime, find the subgroup generator
            correct_identified = 0
            total_tested = 0

            for p_i, order in found_primes[:5]:
                G_pi = None
                # Find a generator of E(F_p_i)
                for x in range(p_i):
                    rhs = (x*x*x + 7) % p_i
                    if legendre(rhs, p_i) != 1:
                        continue
                    y = pow(rhs, (p_i + 1) // 4, p_i)
                    if (y * y) % p_i != rhs:
                        # p_i ≢ 3 mod 4, skip for now
                        continue
                    candidate = (x, y)
                    # Check it has full order (or at least order divisible by q)
                    sub_gen = ec_mul_mod(order // q, candidate, p_i)
                    if sub_gen is not None:
                        G_pi = sub_gen
                        break

                if G_pi is None:
                    continue

                # Build subgroup chi tape: Legendre(x_{j·sub_gen}, p_check)
                # for j = 0, ..., q-1, across a few check primes
                check_primes = [cp for cp in AUX_PRIMES if cp != p_i][:15]
                subgroup_sigs = {}
                for j in range(q):
                    jP = ec_mul_mod(j, G_pi, p_i) if j > 0 else None
                    sig = []
                    for cp in check_primes:
                        if jP is not None:
                            sig.append(legendre(jP[0], cp))
                        else:
                            sig.append(0)
                    subgroup_sigs[j] = tuple(sig)

                # Now compute a "d-signature" from the public key
                # Using x_P mod p_i and related values
                d_sig = []
                for cp in check_primes:
                    d_sig.append(legendre(xP, cp))
                d_sig = tuple(d_sig)

                # Match d_sig against subgroup signatures
                scores = {}
                for j, s_sig in subgroup_sigs.items():
                    match = sum(1 for a, b in zip(d_sig, s_sig) if a == b)
                    scores[j] = match

                ranked = sorted(scores.items(), key=lambda x: -x[1])
                best_j = ranked[0][0]
                if best_j == d_mod_q:
                    correct_identified += 1
                total_tested += 1

            if total_tested > 0:
                pct = correct_identified / total_tested * 100
                print(f"    q={q:2d}: {correct_identified}/{total_tested} aux curves "
                      f"identified correct d%q ({pct:.0f}%)  "
                      f"[random: {1/q*100:.0f}%]  "
                      f"(tested {len(found_primes)} curves with q|order)")
            else:
                print(f"    q={q:2d}: no testable curves found")


def test_E_distance_encoded_legendre():
    """
    Test E: Distance-encoded Legendre oracle.

    Bob's core idea: set up chi-like signals at the START and END
    of the subgroup, creating a distance-encoded phase.

    Implementation: for each candidate r, compute a "distance score"
    using Legendre evaluations of (d-r) modular structure.
    Since we don't know d, use P-based proxies.

    D_r = P - r·G. For correct r: D_r = m·(q·G) = multiple of q-step.
    For wrong r: D_r is NOT a clean multiple of q·G.

    Can Legendre(x_{D_r}, p_i) distinguish multiples of H=q·G
    from non-multiples? This is a COSET membership test.
    """
    print()
    print("=" * 70)
    print("TEST E: Distance-encoded coset membership via Legendre")
    print("  D_r = P - r·G. For correct r, D_r ∈ <q·G>.")
    print("  Test: Legendre patterns of multiples of H = q·G")
    print("  vs non-multiples. Any distinguishing signal?")
    print("=" * 70)

    for pnum, d in sorted(PUZZLES.items())[:3]:
        P = ec_mul_secp(d, G)
        print(f"\n  Puzzle {pnum} (d ≈ 2^{d.bit_length()}):")

        for q in [7, 11, 13]:
            H = ec_mul_secp(q, G)  # q·G
            d_mod_q = d % q

            # Sample Legendre patterns of m·H for random m (multiples)
            multi_sigs = []
            for _ in range(50):
                m = random.randint(1, 10**15)
                mH = ec_mul_secp(m, H)
                sig = tuple(legendre(mH[0], p_i) for p_i in AUX_PRIMES[:20])
                multi_sigs.append(sig)

            # Sample Legendre patterns of random points (non-multiples)
            # Actually ALL points are multiples of H (since group is cyclic prime order)
            # So this test is fundamentally impossible!
            # Every point is a multiple of every non-identity point.

            print(f"    q={q:2d}: STRUCTURAL NOTE — secp256k1 has PRIME order,")
            print(f"           so EVERY point is a multiple of H=q·G.")
            print(f"           Coset membership test is trivially true for all r.")
            print(f"           Cannot distinguish correct r this way.")
            break  # same for all q
        break  # same for all puzzles

    print()
    print("  INSIGHT: Prime-order group has NO proper subgroups.")
    print("  Every non-identity element generates the whole group.")
    print("  <q·G> = <G> = E(F_p) for all q coprime to n.")
    print("  There are no cosets to distinguish.")
    print()
    print("  For AUXILIARY curves with composite order: subgroups exist,")
    print("  but the DLP on the auxiliary curve is unrelated to secp256k1's DLP.")


if __name__ == "__main__":
    print("MOD-P EC SIGNAL HUNT")
    print("=" * 70)
    print("Testing whether cheap EC arithmetic mod small primes")
    print("leaks information about d or d mod q.")
    print("=" * 70)

    random.seed(42)

    test_A_ec_mod_small_p()
    test_B_real_xcoord_mod_p()
    test_C_legendre_chain()
    test_D_subgroup_chi()
    test_E_distance_encoded_legendre()
