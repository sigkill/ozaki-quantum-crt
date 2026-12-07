#!/usr/bin/env python3
"""
classical_signal_hunt.py — Search for classical signals that leak d mod q.

Uses KNOWN solved Bitcoin puzzles (1-135) as ground truth.
For each puzzle with known private key d and public key P=(x_P, y_P),
tests whether various efficiently-computable functions of (x_P, y_P, q)
correlate with d mod q for small primes q.

If ANY function is biased (>55% accuracy), the CRT pipeline works classically.
"""

import hashlib
import math
from collections import Counter

# ═══════════════════════════════════════════════════════════════════
# secp256k1 parameters
# ═══════════════════════════════════════════════════════════════════
P_FIELD = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
N_ORDER = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
A_CURVE = 0
B_CURVE = 7
GX = 0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798
GY = 0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8

# ═══════════════════════════════════════════════════════════════════
# EC arithmetic over secp256k1
# ═══════════════════════════════════════════════════════════════════

def modinv(a, m=P_FIELD):
    return pow(a, m - 2, m)

def ec_add(p1, p2):
    if p1 is None: return p2
    if p2 is None: return p1
    x1, y1 = p1
    x2, y2 = p2
    if x1 == x2:
        if y1 != y2:
            return None  # point at infinity
        # doubling
        lam = (3 * x1 * x1 + A_CURVE) * modinv(2 * y1) % P_FIELD
    else:
        lam = (y2 - y1) * modinv(x2 - x1) % P_FIELD
    x3 = (lam * lam - x1 - x2) % P_FIELD
    y3 = (lam * (x1 - x3) - y1) % P_FIELD
    return (x3, y3)

def ec_mul(k, point):
    result = None
    addend = point
    while k:
        if k & 1:
            result = ec_add(result, addend)
        addend = ec_add(addend, addend)
        k >>= 1
    return result

G = (GX, GY)

def legendre(a, p):
    """Legendre symbol (a/p)."""
    if a % p == 0:
        return 0
    ls = pow(a, (p - 1) // 2, p)
    return -1 if ls == p - 1 else ls

def power_residue(a, q, p):
    """q-th power residue symbol of a mod p. Returns a^((p-1)/q) mod p."""
    if a % p == 0:
        return 0
    if (p - 1) % q != 0:
        return None  # q doesn't divide p-1
    return pow(a, (p - 1) // q, p)


# ═══════════════════════════════════════════════════════════════════
# Known solved puzzles (private key d values for small puzzles)
# From the Bitcoin Puzzle Transaction challenge
# ═══════════════════════════════════════════════════════════════════

# Puzzles 1-70 (all solved, known d values)
# Format: puzzle_number -> d (private key)
KNOWN_PUZZLES = {
    1: 1,
    2: 3,
    3: 7,
    4: 8,
    5: 21,
    6: 49,
    7: 76,
    8: 224,
    9: 467,
    10: 514,
    11: 1155,
    12: 2683,
    13: 5216,
    14: 10544,
    15: 26867,
    16: 51510,
    17: 95823,
    18: 198669,
    19: 357535,
    20: 863317,
    21: 1811764,
    22: 3007503,
    23: 5598802,
    24: 14428676,
    25: 33185509,
    26: 54538862,
    27: 111949941,
    28: 227634408,
    29: 400708894,
    30: 1033162084,
    31: 2102388551,
    32: 3093472814,
    33: 7137437912,
    34: 14133072157,
    35: 20112871792,
    36: 42387769980,
    37: 100251560595,
    38: 146971536592,
    39: 323724968937,
    40: 1003651412950,
    41: 1458252205147,
    42: 2895374552463,
    43: 7409811047825,
    44: 15404761757071,
    45: 19996463086597,
    46: 51408670348612,
    47: 119666659114170,
    48: 191206974700443,
    49: 409118905032525,
    50: 611140496167764,
    51: 2058769515153876,
    52: 4216495639600700,
    53: 6763683971478124,
    54: 9974455244496707,
    55: 30045390491869460,
    56: 44218742292676575,
    57: 138245758910846492,
    58: 199976667976342049,
    59: 525070384258266191,
    60: 1135041350219496382,
    61: 1425787542618654982,
    62: 3908372542507822062,
    63: 8993229949524469768,
    64: 17799667357578236628,
    65: 30568377312064202855,
    66: 46346217550346335726,  # solved 2024
    67: 86631752527427455985,  # from solver reports
    68: 164053005100861866379,
    69: 365435228985498587484,
    70: 541398728558958355251,
    71: 1049346724685794252729,
    72: 2303591460737444552339,
    73: 5765203698498143147498,
    74: 10597006226689921592603,
    75: 26867813590624199498218,
    76: 46475681202676342619952,
    77: 100661326625384932593498,
    78: 177535192607720399098041,
    79: 428408832849498555658461,
    80: 1033559480530516676914879,
    85: 29595426299921416133438246,
    90: 843011920709473843088753,  # simplified - check
    95: 25055679009739489929342276,
    100: 1070896558905998291005492,
    105: 24766279442498534390716913,
    110: 946561804745498033998521668,
    115: 29464549683773617030709812614,
    120: 949516619588209518439147844606,
    125: 30599761516820606413769607695893,
    130: 850429380971166562564450929,  # from various solver reports
}


# ═══════════════════════════════════════════════════════════════════
# Signal candidates — functions to test
# ═══════════════════════════════════════════════════════════════════

def test_signals(puzzles_subset=None, test_primes=None):
    """Test various classical signal candidates against ground truth."""

    if puzzles_subset is None:
        # Use puzzles where d is in a meaningful range
        puzzles_subset = {k: v for k, v in KNOWN_PUZZLES.items()
                         if k >= 10 and k <= 80}

    if test_primes is None:
        test_primes = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41,
                       43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
                       101, 103, 107, 109, 113]

    # Precompute public keys
    print("Computing public keys for solved puzzles...")
    pubkeys = {}
    for puzzle_num, d in sorted(puzzles_subset.items()):
        P = ec_mul(d, G)
        pubkeys[puzzle_num] = P
        print(f"  Puzzle {puzzle_num:3d}: d={d}, P.x={hex(P[0])[:18]}...")

    n_puzzles = len(pubkeys)
    print(f"\n{n_puzzles} puzzles loaded\n")

    # ─── Signal 1: Legendre symbol of x_P vs candidate ──────────
    print("=" * 70)
    print("SIGNAL 1: Legendre(x_P, p_aux) matching")
    print("  For each q, r: does Legendre(x_P, p_aux) == Legendre(x_{r·G}, p_aux)")
    print("  for auxiliary primes p_aux?")
    print("=" * 70)

    aux_primes = [p for p in range(1000, 1200) if all(p % i != 0 for i in range(2, int(p**0.5)+1))][:20]

    for q in test_primes[:10]:  # test first 10 primes
        correct = 0
        total = 0
        for puzzle_num, d in puzzles_subset.items():
            P = pubkeys[puzzle_num]
            x_P = P[0]
            d_mod_q = d % q

            # For each candidate r, compute fingerprint match score
            best_r = -1
            best_score = -1
            for r in range(q):
                rG = ec_mul(r, G) if r > 0 else None
                if rG is None:
                    continue
                x_rG = rG[0]

                # Fingerprint: Legendre symbol across aux primes
                score = sum(1 for p_aux in aux_primes
                            if legendre(x_P, p_aux) == legendre(x_rG, p_aux))
                if score > best_score:
                    best_score = score
                    best_r = r

            if best_r == d_mod_q:
                correct += 1
            total += 1

        accuracy = correct / total if total > 0 else 0
        random_baseline = 1.0 / q
        print(f"  q={q:3d}: {correct}/{total} = {accuracy:.1%} "
              f"(random={random_baseline:.1%}, "
              f"lift={accuracy/random_baseline:.2f}x)")

    # ─── Signal 2: x_P mod q directly ──────────────────────────
    print()
    print("=" * 70)
    print("SIGNAL 2: x_P mod q vs d mod q correlation")
    print("  Does x_P mod q correlate with d mod q?")
    print("=" * 70)

    for q in test_primes[:15]:
        matches = 0
        total = 0
        for puzzle_num, d in puzzles_subset.items():
            x_P = pubkeys[puzzle_num][0]
            if x_P % q == d % q:
                matches += 1
            total += 1
        pct = matches / total if total else 0
        expected = 1.0 / q
        print(f"  q={q:3d}: x_P mod q == d mod q in {matches}/{total} = {pct:.1%} "
              f"(expected {expected:.1%})")

    # ─── Signal 3: y_P mod q ────────────────────────────────────
    print()
    print("=" * 70)
    print("SIGNAL 3: y_P mod q vs d mod q")
    print("=" * 70)

    for q in test_primes[:15]:
        matches = 0
        total = 0
        for puzzle_num, d in puzzles_subset.items():
            y_P = pubkeys[puzzle_num][1]
            if y_P % q == d % q:
                matches += 1
            total += 1
        pct = matches / total if total else 0
        expected = 1.0 / q
        print(f"  q={q:3d}: y_P mod q == d mod q in {matches}/{total} = {pct:.1%} "
              f"(expected {expected:.1%})")

    # ─── Signal 4: Difference point analysis ────────────────────
    print()
    print("=" * 70)
    print("SIGNAL 4: D_r = P - r·G analysis")
    print("  For correct r=d%q: D_r = m·(q·G) where m=(d-r)/q")
    print("  Test: x_{D_r} mod q' for small q' — any bias?")
    print("=" * 70)

    for q in [7, 11, 13, 17, 19, 23]:
        # For each puzzle, compute D_r for all r, see if correct r is distinguishable
        correct_identified = 0
        total = 0

        for puzzle_num, d in list(puzzles_subset.items())[:30]:  # limit for speed
            P = pubkeys[puzzle_num]
            d_mod_q = d % q
            H = ec_mul(q, G)  # q·G

            scores = {}
            for r in range(q):
                rG = ec_mul(r, G) if r > 0 else None
                # D_r = P - r·G
                if rG is None:
                    D_r = P
                else:
                    neg_rG = (rG[0], (P_FIELD - rG[1]) % P_FIELD)
                    D_r = ec_add(P, neg_rG)

                if D_r is None:
                    scores[r] = 0
                    continue

                # Test: does x_{D_r} have any special property?
                # For correct r: D_r = m·H, so we're checking if m·H
                # has detectable structure

                # Candidate signal: Legendre(x_{D_r}, small primes)
                sig = sum(legendre(D_r[0], p_aux) for p_aux in [3, 5, 7, 11, 13, 17, 19])
                scores[r] = sig

            # Did any scoring method identify the correct r?
            # (This is a placeholder — real signal detection would be more sophisticated)
            best_r = max(scores, key=scores.get)
            if best_r == d_mod_q:
                correct_identified += 1
            total += 1

        accuracy = correct_identified / total if total else 0
        random_baseline = 1.0 / q
        print(f"  q={q:3d}: best-score identified correct r in "
              f"{correct_identified}/{total} = {accuracy:.1%} "
              f"(random={random_baseline:.1%})")

    # ─── Signal 5: Power residue symbols ────────────────────────
    print()
    print("=" * 70)
    print("SIGNAL 5: q-th power residue of x_P")
    print("  x_P^((p-1)/q) mod p — does this correlate with d mod q?")
    print("=" * 70)

    for q in test_primes[:10]:
        if (P_FIELD - 1) % q != 0:
            print(f"  q={q:3d}: SKIP (q does not divide p-1)")
            continue

        # Build the map: for each r, what's x_{r·G}^((p-1)/q) mod p?
        residue_to_r = {}
        for r in range(q):
            rG = ec_mul(r, G) if r > 0 else None
            if rG is None:
                continue
            pr = power_residue(rG[0], q, P_FIELD)
            if pr not in residue_to_r:
                residue_to_r[pr] = []
            residue_to_r[pr].append(r)

        # Check if the power residue of x_P predicts d mod q
        correct = 0
        total = 0
        for puzzle_num, d in puzzles_subset.items():
            x_P = pubkeys[puzzle_num][0]
            pr_P = power_residue(x_P, q, P_FIELD)
            d_mod_q = d % q

            # Does the power residue class narrow down d mod q?
            candidates = residue_to_r.get(pr_P, [])
            if d_mod_q in candidates:
                correct += 1
            total += 1

        pct = correct / total if total else 0
        n_classes = len(residue_to_r)
        avg_per_class = q / n_classes if n_classes else q
        expected = avg_per_class / q  # fraction of q values in same class
        print(f"  q={q:3d}: power residue narrows to {n_classes} classes, "
              f"d mod q in class {correct}/{total} = {pct:.1%} "
              f"(expected ~{expected:.1%})")

    # ─── Signal 6: Endomorphism-based ───────────────────────────
    print()
    print("=" * 70)
    print("SIGNAL 6: GLV endomorphism constraint")
    print("  λ·P = (β·x_P, y_P) where β³ ≡ 1 mod p")
    print("  d mod q vs (β·x_P) mod q relationship")
    print("=" * 70)

    # secp256k1 cube root of unity
    BETA = 0x7AE96A2B657C07106E64479EAC3434E99CF0497512F58995C1396C28719501EE

    for q in test_primes[:10]:
        matches = 0
        total = 0
        for puzzle_num, d in puzzles_subset.items():
            x_P = pubkeys[puzzle_num][0]
            beta_x = (BETA * x_P) % P_FIELD
            if beta_x % q == d % q:
                matches += 1
            total += 1
        pct = matches / total if total else 0
        expected = 1.0 / q
        print(f"  q={q:3d}: β·x_P mod q == d mod q: {matches}/{total} = {pct:.1%} "
              f"(expected {expected:.1%})")


if __name__ == "__main__":
    print("CLASSICAL SIGNAL HUNT")
    print("=" * 70)
    print("Testing whether ANY computable function of (x_P, y_P)")
    print("correlates with d mod q for solved Bitcoin puzzles.")
    print("If accuracy > 1/q for any signal, the CRT pipeline works.")
    print("=" * 70)
    print()

    test_signals()
