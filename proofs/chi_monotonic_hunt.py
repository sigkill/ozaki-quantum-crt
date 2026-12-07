#!/usr/bin/env python3
"""
chi_monotonic_hunt.py — Search for monotonic chi/Legendre signals near d.

The key idea: as a candidate k approaches the true d, does some
Legendre/chi-based signal INCREASE monotonically? If so, it's a
classical gradient that hill-climbing can follow.

Tests:
1. Chi signal: sum of Legendre(x_{k·G}, p_i) across auxiliary primes
   — does it peak or show gradient near k=d?
2. Z-sig match: QR/QNR fingerprint similarity between k·G and P
3. Legendre-analog of quantum oracle: replace Grover marking with
   Legendre-based scoring
4. Detection grid / LADS: layered Legendre accumulator
5. EDS-chained chi: division polynomial ratios mod small primes
"""

import math
import random
from collections import Counter

# secp256k1
FIELD_P = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
N_ORDER = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
GX = 0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798
GY = 0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8
G = (GX, GY)

def modinv(a, m=FIELD_P):
    return pow(a, m - 2, m)

def ec_add(p1, p2):
    if p1 is None: return p2
    if p2 is None: return p1
    x1, y1 = p1; x2, y2 = p2
    if x1 == x2:
        if y1 != y2: return None
        lam = (3 * x1 * x1) * modinv(2 * y1) % FIELD_P
    else:
        lam = (y2 - y1) * modinv(x2 - x1) % FIELD_P
    x3 = (lam * lam - x1 - x2) % FIELD_P
    y3 = (lam * (x1 - x3) - y1) % FIELD_P
    return (x3, y3)

def ec_mul(k, point):
    k = k % N_ORDER
    result = None; addend = point
    while k:
        if k & 1: result = ec_add(result, addend)
        addend = ec_add(addend, addend)
        k >>= 1
    return result

def ec_neg(pt):
    if pt is None: return None
    return (pt[0], (FIELD_P - pt[1]) % FIELD_P)

def legendre(a, p):
    if a % p == 0: return 0
    ls = pow(a, (p - 1) // 2, p)
    return -1 if ls == p - 1 else ls


# Auxiliary primes for Legendre/chi signals
AUX_PRIMES = [p for p in range(3, 500)
              if all(p % i != 0 for i in range(2, int(p**0.5)+1))]

# A few solved puzzles at different scales
TEST_CASES = {
    40: 1003651412950,
    50: 611140496167764,
    60: 1135041350219496382,
    65: 30568377312064202855,
    70: 541398728558958355251,
    75: 26867813590624199498218,
    80: 1033559480530516676914879,
}


def chi_signal(point, aux_primes):
    """Chi signal: vector of Legendre(x_P, p_i) for auxiliary primes."""
    if point is None:
        return [0] * len(aux_primes)
    x = point[0]
    return [legendre(x, p) for p in aux_primes]


def zsig_match(sig1, sig2):
    """Count matching Legendre symbols between two signatures."""
    return sum(1 for a, b in zip(sig1, sig2) if a == b)


def run_monotonic_test():
    """Test whether chi/zsig signal increases as k → d."""

    print("=" * 70)
    print("TEST 1: CHI SIGNAL MONOTONICITY")
    print("  Scan k near d. Does zsig_match(k·G, P) increase as |k-d| → 0?")
    print("=" * 70)

    n_aux = 50  # use first 50 auxiliary primes
    aux = AUX_PRIMES[:n_aux]

    for puzzle, d in sorted(TEST_CASES.items()):
        P = ec_mul(d, G)
        P_sig = chi_signal(P, aux)

        # Sample at various distances from d
        distances = [0, 1, 2, 3, 5, 10, 50, 100, 1000, 10000,
                     100000, 1000000, 10**9, 10**12]

        print(f"\n  Puzzle {puzzle} (d ≈ 2^{d.bit_length()}):")
        print(f"  {'distance':>15s}  {'zsig_match':>10s}  {'frac':>6s}  {'bar'}")

        for dist in distances:
            # Test k = d + dist and k = d - dist
            scores = []
            for k in [d + dist, d - dist]:
                if k <= 0 or k >= N_ORDER:
                    continue
                kG = ec_mul(k, G)
                k_sig = chi_signal(kG, aux)
                score = zsig_match(P_sig, k_sig)
                scores.append(score)

            avg_score = sum(scores) / len(scores) if scores else 0
            frac = avg_score / n_aux
            bar = '#' * int(frac * 40)
            dist_str = f"{dist}" if dist < 10**6 else f"~10^{len(str(dist))-1}"

            # At dist=0 should be perfect (50/50)
            print(f"  {dist_str:>15s}  {avg_score:>10.1f}/{n_aux}  {frac:>5.1%}  {bar}")

        # Also sample random k far from d
        rand_scores = []
        for _ in range(20):
            k = random.randint(2**(d.bit_length()-1), 2**d.bit_length())
            kG = ec_mul(k, G)
            k_sig = chi_signal(kG, aux)
            rand_scores.append(zsig_match(P_sig, k_sig))
        avg_rand = sum(rand_scores) / len(rand_scores)
        print(f"  {'random':>15s}  {avg_rand:>10.1f}/{n_aux}  {avg_rand/n_aux:>5.1%}  "
              f"{'#' * int(avg_rand/n_aux*40)}")


def run_legendre_oracle_test():
    """
    Replace Q with Legendre: for each candidate r mod q, score it by
    how well the Legendre pattern of r·G matches P across many aux primes.
    """
    print()
    print("=" * 70)
    print("TEST 2: LEGENDRE-ANALOG ORACLE (replace Q with classical Legendre)")
    print("  For r ∈ {0..q-1}: score(r) = zsig_match(r·G, P)")
    print("  Does the correct r = d%q get the highest score?")
    print("=" * 70)

    n_aux_list = [20, 50, 100, 200]
    test_qs = [7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43]

    for puzzle, d in [(50, TEST_CASES[50]), (60, TEST_CASES[60]),
                       (70, TEST_CASES[70]), (80, TEST_CASES[80])]:
        P = ec_mul(d, G)
        print(f"\n  Puzzle {puzzle} (d ≈ 2^{d.bit_length()}):")

        for n_aux in n_aux_list:
            aux = AUX_PRIMES[:n_aux]
            P_sig = chi_signal(P, aux)

            correct_top1 = 0
            correct_top3 = 0
            total = 0

            for q in test_qs:
                d_mod_q = d % q
                scores = {}
                for r in range(q):
                    rG = ec_mul(r, G) if r > 0 else None
                    r_sig = chi_signal(rG, aux) if rG else [0]*n_aux
                    scores[r] = zsig_match(P_sig, r_sig)

                ranked = sorted(scores.items(), key=lambda x: -x[1])
                if ranked[0][0] == d_mod_q:
                    correct_top1 += 1
                if d_mod_q in [x[0] for x in ranked[:3]]:
                    correct_top3 += 1
                total += 1

            print(f"    {n_aux:3d} aux primes: top1={correct_top1}/{total} "
                  f"({correct_top1/total*100:.0f}%) "
                  f"top3={correct_top3}/{total} ({correct_top3/total*100:.0f}%)")


def run_detection_grid():
    """
    Detection grid / LADS: Layered Accumulator Detection Stack.
    For each candidate r mod q:
    - Compute D_r = P - r·G
    - Score D_r using multiple Legendre layers at different scales
    - Accumulate scores across layers
    """
    print()
    print("=" * 70)
    print("TEST 3: DETECTION GRID / LADS")
    print("  Score D_r = P - r·G using layered Legendre accumulation")
    print("  Layer 1: Legendre(x_{D_r}, p_i) across aux primes")
    print("  Layer 2: Legendre(x_{D_r}², p_i)")
    print("  Layer 3: Legendre(x_{D_r}³+7, p_i)  [= Legendre(y_{D_r}², p_i)]")
    print("  Layer 4: Legendre(x_{D_r}+x_P, p_i)")
    print("  Layer 5: Legendre product across layers")
    print("=" * 70)

    aux = AUX_PRIMES[:30]

    for puzzle, d in [(60, TEST_CASES[60]), (70, TEST_CASES[70])]:
        P = ec_mul(d, G)
        xP = P[0]
        print(f"\n  Puzzle {puzzle} (d ≈ 2^{d.bit_length()}):")

        for q in [7, 11, 13, 17, 23, 29, 37]:
            d_mod_q = d % q
            scores = {}

            for r in range(q):
                rG = ec_mul(r, G) if r > 0 else None
                D_r = ec_add(P, ec_neg(rG)) if rG else P

                if D_r is None:
                    scores[r] = 0
                    continue

                xD = D_r[0]
                yD = D_r[1]
                xD2 = (xD * xD) % FIELD_P
                xD3_7 = (xD * xD2 + 7) % FIELD_P  # = yD²
                xD_plus_xP = (xD + xP) % FIELD_P

                # Multi-layer Legendre scoring
                L1 = sum(legendre(xD, p) for p in aux)
                L2 = sum(legendre(xD2, p) for p in aux)
                L3 = sum(legendre(xD3_7, p) for p in aux)
                L4 = sum(legendre(xD_plus_xP, p) for p in aux)
                # Cross-layer: product of signs
                L5 = sum(legendre(xD, p) * legendre(xD3_7, p) for p in aux)
                # y-based
                L6 = sum(legendre(yD, p) for p in aux)

                # Combined score (try different weightings)
                scores[r] = L1 + L3 + L5  # symmetric combo

            ranked = sorted(scores.items(), key=lambda x: -x[1])
            best = ranked[0][0]
            correct = "✓" if best == d_mod_q else "✗"
            # Where does correct answer rank?
            rank_of_correct = next(i for i, (r, _) in enumerate(ranked)
                                   if r == d_mod_q) + 1
            spread = ranked[0][1] - ranked[-1][1]

            print(f"    q={q:2d}: best_r={best:2d} d%q={d_mod_q:2d} {correct} "
                  f"(correct ranks #{rank_of_correct}/{q}, spread={spread})")


def run_chi_gradient_near_d():
    """
    The core test: walk around d in small steps and measure if
    ANY signal shows a gradient. This is the "analog" test —
    does the landscape have a slope we could follow?
    """
    print()
    print("=" * 70)
    print("TEST 4: CHI GRADIENT LANDSCAPE NEAR d")
    print("  Walk k from d-50 to d+50 in steps of 1")
    print("  Compute chi/Legendre features at each k")
    print("  Look for ANY signal that peaks or shows gradient at k=d")
    print("=" * 70)

    aux = AUX_PRIMES[:100]

    for puzzle, d in [(50, TEST_CASES[50]), (65, TEST_CASES[65])]:
        P = ec_mul(d, G)
        P_sig = chi_signal(P, aux)
        xP = P[0]

        print(f"\n  Puzzle {puzzle} (d ≈ 2^{d.bit_length()}):")

        # Walk k from d-30 to d+30
        offsets = list(range(-30, 31))

        # Signals to track
        zsig_scores = []
        legendre_x_match = []  # x_k mod small q matches x_P mod small q
        y_parity_match = []

        for offset in offsets:
            k = d + offset
            kG = ec_mul(k, G)

            # Signal A: zsig match count
            k_sig = chi_signal(kG, aux)
            zsig_scores.append(zsig_match(P_sig, k_sig))

            # Signal B: x-coordinate closeness (mod small primes)
            xK = kG[0]
            x_matches = sum(1 for p in AUX_PRIMES[:20]
                           if xK % p == xP % p)
            legendre_x_match.append(x_matches)

            # Signal C: y-parity match
            y_parity_match.append(1 if kG[1] % 2 == P[1] % 2 else 0)

        # Print the zsig landscape
        print(f"\n    Zsig match landscape (100 aux primes, expected ~50):")
        # Show every 5th offset plus the peak region
        for i, offset in enumerate(offsets):
            if abs(offset) <= 5 or offset % 10 == 0:
                score = zsig_scores[i]
                bar = '#' * (score - 40) if score > 40 else ''
                marker = " ← d" if offset == 0 else ""
                print(f"    k=d{offset:+3d}: zsig={score:3d}/100 {bar}{marker}")

        # Is there a peak at offset=0?
        peak_val = zsig_scores[30]  # offset=0
        mean_others = sum(s for i, s in enumerate(zsig_scores) if i != 30) / 60
        print(f"\n    Score at d:    {peak_val}")
        print(f"    Mean at d±30: {mean_others:.1f}")
        print(f"    Difference:   {peak_val - mean_others:+.1f}")

        if peak_val == 100:
            print("    (Perfect match at d is trivial — k=d means k·G = P)")

        # Check nearest neighbors
        print(f"\n    Nearest neighbor scores:")
        for off in [-3, -2, -1, 0, 1, 2, 3]:
            idx = off + 30
            print(f"      d{off:+d}: zsig={zsig_scores[idx]}, "
                  f"x_mod_match={legendre_x_match[idx]}/20, "
                  f"y_par={'same' if y_parity_match[idx] else 'diff'}")


def run_coset_legendre():
    """
    Test: for a subgroup of order q, the coset d belongs to
    has index d mod q. Can Legendre symbols distinguish cosets?

    Key idea: H = q·G generates a subgroup. The cosets are
    r·G + <H> for r = 0, ..., q-1. Point P is in coset (d mod q).
    Can we tell WHICH coset from Legendre(x_P, p_i)?
    """
    print()
    print("=" * 70)
    print("TEST 5: COSET LEGENDRE DISCRIMINATION")
    print("  H = q·G. Coset r = {r·G + m·H : m ∈ Z}.")
    print("  P is in coset d%q. Sample points from each coset,")
    print("  build Legendre profile. Does P's profile match its coset?")
    print("=" * 70)

    aux = AUX_PRIMES[:30]

    for puzzle, d in [(50, TEST_CASES[50]), (70, TEST_CASES[70])]:
        P = ec_mul(d, G)
        P_sig = chi_signal(P, aux)

        print(f"\n  Puzzle {puzzle} (d ≈ 2^{d.bit_length()}):")

        for q in [7, 11, 13, 17]:
            H = ec_mul(q, G)  # subgroup generator
            d_mod_q = d % q

            # For each coset r, sample N_SAMPLES points and build
            # average Legendre profile
            N_SAMPLES = 20
            coset_profiles = {}

            for r in range(q):
                rG = ec_mul(r, G) if r > 0 else None

                samples = []
                for s in range(N_SAMPLES):
                    # Random point in coset r: r·G + m·H for random m
                    m = random.randint(1, 10**15)
                    mH = ec_mul(m, H)
                    point = ec_add(rG, mH) if rG else mH

                    sig = chi_signal(point, aux)
                    samples.append(sig)

                # Average Legendre value per aux prime
                avg_profile = [sum(s[i] for s in samples) / N_SAMPLES
                              for i in range(len(aux))]
                coset_profiles[r] = avg_profile

            # Match P against each coset profile
            scores = {}
            for r, profile in coset_profiles.items():
                # Dot product of P_sig with coset average
                score = sum(P_sig[i] * profile[i] for i in range(len(aux)))
                scores[r] = score

            ranked = sorted(scores.items(), key=lambda x: -x[1])
            best = ranked[0][0]
            correct = "✓" if best == d_mod_q else "✗"
            rank_of_correct = next(i for i, (r, _) in enumerate(ranked)
                                   if r == d_mod_q) + 1

            print(f"    q={q:2d}: predicted={best:2d} actual={d_mod_q:2d} {correct} "
                  f"(rank #{rank_of_correct}/{q})")


if __name__ == "__main__":
    print("CHI / LEGENDRE MONOTONIC SIGNAL HUNT")
    print("=" * 70)
    print("Searching for classical gradient signals near d using")
    print("Legendre symbols, chi signals, and detection grids.")
    print("=" * 70)

    random.seed(42)  # reproducible

    run_monotonic_test()
    run_legendre_oracle_test()
    run_detection_grid()
    run_chi_gradient_near_d()
    run_coset_legendre()
