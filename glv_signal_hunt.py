#!/usr/bin/env python3
"""
glv_signal_hunt.py — Deep search for GLV/lambda-based classical signals.

The secp256k1 endomorphism φ: (x,y) → (β·x, y) creates algebraic
structure that simple coordinate tests miss. This script exhaustively
tests λ-derived predicates for correlation with d mod q.

Key insight from Bob: signals were originally found "fucking with
GLV, lambdas, n//2." Test everything in that space.
"""

import math
from collections import Counter

# ═══════════════════════════════════════════════════════════════════
# secp256k1 constants
# ═══════════════════════════════════════════════════════════════════
P = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
N = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
GX = 0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798
GY = 0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8
BETA = 0x7AE96A2B657C07106E64479EAC3434E99CF0497512F58995C1396C28719501EE
LAMBDA = 0x5363AD4CC05C30E0A5261C028812645A122E22EA20816678DF02967C1B23BD72
BETA2 = (BETA * BETA) % P  # β² = other cube root
LAMBDA2 = (LAMBDA * LAMBDA) % N  # λ²
N_HALF = N // 2

# Verify: λ² + λ + 1 ≡ 0 (mod N)
assert (LAMBDA * LAMBDA + LAMBDA + 1) % N == 0, "λ identity failed"
# Verify: β³ ≡ 1 (mod P)
assert pow(BETA, 3, P) == 1, "β³ ≠ 1"

G = (GX, GY)

def modinv(a, m=P):
    return pow(a, m - 2, m)

def ec_add(p1, p2):
    if p1 is None: return p2
    if p2 is None: return p1
    x1, y1 = p1
    x2, y2 = p2
    if x1 == x2:
        if y1 != y2: return None
        lam = (3 * x1 * x1) * modinv(2 * y1) % P
    else:
        lam = (y2 - y1) * modinv(x2 - x1) % P
    x3 = (lam * lam - x1 - x2) % P
    y3 = (lam * (x1 - x3) - y1) % P
    return (x3, y3)

def ec_neg(pt):
    if pt is None: return None
    return (pt[0], (P - pt[1]) % P)

def ec_mul(k, point):
    k = k % N
    result = None
    addend = point
    while k:
        if k & 1:
            result = ec_add(result, addend)
        addend = ec_add(addend, addend)
        k >>= 1
    return result

def phi(pt):
    """Endomorphism φ: (x,y) → (β·x, y)"""
    if pt is None: return None
    return ((BETA * pt[0]) % P, pt[1])

def phi2(pt):
    """φ²: (x,y) → (β²·x, y)"""
    if pt is None: return None
    return ((BETA2 * pt[0]) % P, pt[1])

def legendre(a, p):
    if a % p == 0: return 0
    ls = pow(a, (p - 1) // 2, p)
    return -1 if ls == p - 1 else ls

# GLV decomposition
def glv_decompose(d):
    """Split d into d1 + λ·d2 with |d1|, |d2| ≈ √n."""
    # Using the standard GLV basis vectors for secp256k1
    # a1, b1, a2, b2 from the lattice
    a1 = 0x3086D221A7D46BCDE86C90E49284EB15
    b1 = -0xE4437ED6010E88286F547FA90ABFE4C3
    a2 = 0x114CA50F7A8E2F3F657C1108D9D44CFD8
    b2 = a1

    c1 = (b2 * d) // N  # Round to nearest
    c2 = (-b1 * d) // N

    d1 = d - c1 * a1 - c2 * a2
    d2 = -c1 * b1 - c2 * b2

    # Verify
    assert (d1 + LAMBDA * d2) % N == d % N, "GLV decomposition failed"
    return d1, d2


# Known solved puzzles (same as before, condensed)
KNOWN = {
    10: 514, 11: 1155, 12: 2683, 13: 5216, 14: 10544,
    15: 26867, 16: 51510, 17: 95823, 18: 198669, 19: 357535,
    20: 863317, 21: 1811764, 22: 3007503, 23: 5598802,
    24: 14428676, 25: 33185509, 26: 54538862, 27: 111949941,
    28: 227634408, 29: 400708894, 30: 1033162084, 31: 2102388551,
    32: 3093472814, 33: 7137437912, 34: 14133072157,
    35: 20112871792, 36: 42387769980, 37: 100251560595,
    38: 146971536592, 39: 323724968937, 40: 1003651412950,
    41: 1458252205147, 42: 2895374552463, 43: 7409811047825,
    44: 15404761757071, 45: 19996463086597, 46: 51408670348612,
    47: 119666659114170, 48: 191206974700443, 49: 409118905032525,
    50: 611140496167764, 51: 2058769515153876,
    52: 4216495639600700, 53: 6763683971478124,
    54: 9974455244496707, 55: 30045390491869460,
    56: 44218742292676575, 57: 138245758910846492,
    58: 199976667976342049, 59: 525070384258266191,
    60: 1135041350219496382, 61: 1425787542618654982,
    62: 3908372542507822062, 63: 8993229949524469768,
    64: 17799667357578236628, 65: 30568377312064202855,
    66: 46346217550346335726, 67: 86631752527427455985,
    68: 164053005100861866379, 69: 365435228985498587484,
    70: 541398728558958355251, 71: 1049346724685794252729,
    72: 2303591460737444552339, 73: 5765203698498143147498,
    74: 10597006226689921592603, 75: 26867813590624199498218,
    76: 46475681202676342619952, 77: 100661326625384932593498,
    78: 177535192607720399098041, 79: 428408832849498555658461,
    80: 1033559480530516676914879,
}

QPRIMES = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
           53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113]


def run_tests():
    # Precompute public keys and GLV decompositions
    print("Precomputing public keys and GLV splits...")
    data = {}
    for pnum, d in sorted(KNOWN.items()):
        pub = ec_mul(d, G)
        phi_pub = phi(pub)
        phi2_pub = phi2(pub)
        # P + φ(P) = -φ²(P), verify
        sum_p_phi = ec_add(pub, phi_pub)

        d1, d2 = glv_decompose(d)

        data[pnum] = {
            'd': d, 'P': pub, 'phiP': phi_pub, 'phi2P': phi2_pub,
            'd1': d1, 'd2': d2,
            'sum_p_phi': sum_p_phi,
            'd_neg': (N - d) % N,  # negation
        }

    n_puzzles = len(data)
    print(f"  {n_puzzles} puzzles ready\n")

    # Precompute λ mod q, λ² mod q, (1+λ) mod q, etc.
    print("Lambda values mod small primes:")
    for q in QPRIMES[:15]:
        lq = LAMBDA % q
        lq2 = (LAMBDA * LAMBDA) % q
        inv_lq = pow(LAMBDA, q - 2, q) if q > 2 else 0
        one_plus = (1 + LAMBDA) % q
        print(f"  q={q:3d}: λ≡{lq}, λ²≡{lq2}, 1+λ≡{one_plus % q}, "
              f"λ⁻¹≡{inv_lq}")
    print()

    # ═══════════════════════════════════════════════════════════════
    # TEST A: d mod q vs d1 mod q vs d2 mod q relationships
    # ═══════════════════════════════════════════════════════════════
    print("=" * 70)
    print("TEST A: GLV components d1, d2 — do x_P-derived values predict them?")
    print("=" * 70)

    for q in QPRIMES[:15]:
        lq = LAMBDA % q

        # For each puzzle: does x_P mod q predict d1 mod q or d2 mod q?
        match_d = 0
        match_d1 = 0
        match_d2 = 0
        match_lam_d = 0
        match_sum_x = 0  # (x_P + β·x_P) mod q vs d mod q

        for pnum, info in data.items():
            xP = info['P'][0]
            yP = info['P'][1]
            d = info['d']
            d1 = info['d1']
            d2 = info['d2']

            xP_q = xP % q
            beta_xP_q = (BETA * xP) % P % q
            sum_x_q = (xP + (BETA * xP) % P) % q
            prod_x_q = (xP * ((BETA * xP) % P)) % q

            d_q = d % q
            d1_q = d1 % q
            d2_q = d2 % q
            lam_d_q = (lq * d_q) % q

            if xP_q == d1_q: match_d1 += 1
            if xP_q == d2_q: match_d2 += 1
            if xP_q == d_q: match_d += 1
            if beta_xP_q == lam_d_q: match_lam_d += 1
            if sum_x_q == d_q: match_sum_x += 1

        exp = 1.0 / q * 100
        print(f"  q={q:3d}: x%q==d%q {match_d:2d}/{n_puzzles} ({match_d/n_puzzles*100:4.1f}%) | "
              f"x%q==d1%q {match_d1:2d} | x%q==d2%q {match_d2:2d} | "
              f"βx%q==λd%q {match_lam_d:2d} | (x+βx)%q==d%q {match_sum_x:2d}  "
              f"[random: {exp:.1f}%]")

    # ═══════════════════════════════════════════════════════════════
    # TEST B: Exhaustive r·G matching using φ-conjugate features
    # ═══════════════════════════════════════════════════════════════
    print()
    print("=" * 70)
    print("TEST B: φ-conjugate feature matching")
    print("  For each r in {0..q-1}, compute r·G and φ(r·G).")
    print("  Build feature vector from (x_r, β·x_r, x_r³+7) mod q.")
    print("  Match against same features of P. Best match = predicted r.")
    print("=" * 70)

    for q in QPRIMES[:12]:
        # Precompute candidate features
        cand_features = {}
        for r in range(q):
            if r == 0:
                cand_features[r] = (0, 0, 0, 0, 0)
                continue
            rG = ec_mul(r, G)
            x_r = rG[0]
            y_r = rG[1]
            beta_x_r = (BETA * x_r) % P

            # Feature vector mod q
            f1 = x_r % q
            f2 = beta_x_r % q
            f3 = (x_r * x_r) % P % q  # x²
            f4 = (x_r * x_r * x_r + 7) % P % q  # x³+7 = y²
            f5 = y_r % q

            cand_features[r] = (f1, f2, f3, f4, f5)

        # Score each puzzle
        correct = 0
        correct_top3 = 0
        total = 0

        for pnum, info in list(data.items())[:40]:  # limit for speed
            d = info['d']
            xP = info['P'][0]
            yP = info['P'][1]
            d_mod_q = d % q

            # Public key features
            pf1 = xP % q
            pf2 = (BETA * xP) % P % q
            pf3 = (xP * xP) % P % q
            pf4 = (xP * xP * xP + 7) % P % q  # = yP² mod P mod q
            pf5 = yP % q
            pub_feat = (pf1, pf2, pf3, pf4, pf5)

            # Score each candidate by feature distance
            scores = {}
            for r in range(q):
                cf = cand_features[r]
                # Hamming match on mod-q features
                match = sum(1 for a, b in zip(pub_feat, cf) if a == b)
                scores[r] = match

            # Best match
            ranked = sorted(scores.items(), key=lambda x: -x[1])
            best_r = ranked[0][0]
            top3_r = [x[0] for x in ranked[:3]]

            if best_r == d_mod_q:
                correct += 1
            if d_mod_q in top3_r:
                correct_top3 += 1
            total += 1

        exp = 1.0 / q * 100
        exp3 = 3.0 / q * 100
        print(f"  q={q:3d}: top1={correct}/{total} ({correct/total*100:.1f}%) "
              f"top3={correct_top3}/{total} ({correct_top3/total*100:.1f}%) "
              f"[random: {exp:.1f}% / {exp3:.1f}%]")

    # ═══════════════════════════════════════════════════════════════
    # TEST C: n//2 and negation symmetry
    # ═══════════════════════════════════════════════════════════════
    print()
    print("=" * 70)
    print("TEST C: n//2 symmetry and negation")
    print("  d vs (N-d): y-parity distinguishes them")
    print("  d mod (N//2) vs various features")
    print("=" * 70)

    # y-parity test
    y_odd_means_d_gt_nhalf = 0
    y_odd_means_d_lt_nhalf = 0
    for pnum, info in data.items():
        d = info['d']
        yP = info['P'][1]
        y_odd = yP % 2 == 1
        d_gt = d > N_HALF
        if y_odd and d_gt: y_odd_means_d_gt_nhalf += 1
        elif y_odd and not d_gt: y_odd_means_d_lt_nhalf += 1
    print(f"  y_P odd AND d > N//2: {y_odd_means_d_gt_nhalf}")
    print(f"  y_P odd AND d < N//2: {y_odd_means_d_lt_nhalf}")
    print(f"  (For puzzle 140: d < N//2 always since d < 2^140 << N//2)")
    print()

    # d mod (N//2) tests
    for q in QPRIMES[:10]:
        # N//2 mod q
        nhalf_q = N_HALF % q

        match_xP = 0
        match_nhalf = 0
        match_d_nhalf = 0  # d mod q == (N//2) mod q?
        total = 0

        for pnum, info in data.items():
            d = info['d']
            xP = info['P'][0]
            d_q = d % q
            nhalf_q_val = N_HALF % q

            # Does (d + N//2) mod q correlate with x_P mod q?
            d_plus_nhalf = (d + N_HALF) % q
            if xP % q == d_plus_nhalf:
                match_nhalf += 1
            if d_q == nhalf_q_val:
                match_d_nhalf += 1
            total += 1

        exp = 1.0 / q * 100
        print(f"  q={q:3d}: x%q==(d+N/2)%q: {match_nhalf}/{total} "
              f"({match_nhalf/total*100:.1f}%) [random {exp:.1f}%]  "
              f"| N//2 mod q = {N_HALF % q}")

    # ═══════════════════════════════════════════════════════════════
    # TEST D: Lambda-scaled difference points
    # ═══════════════════════════════════════════════════════════════
    print()
    print("=" * 70)
    print("TEST D: λ-scaled difference points")
    print("  D_r = P - r·G, D_r^λ = φ(P) - (λr mod n)·G")
    print("  Cross-compare features of D_r and D_r^λ for bias")
    print("=" * 70)

    for q in [3, 5, 7, 11, 13, 17, 19]:
        correct = 0
        total = 0
        lq = LAMBDA % q

        for pnum, info in list(data.items())[:30]:
            d = info['d']
            Pub = info['P']
            phiPub = info['phiP']
            d_q = d % q

            best_r = -1
            best_score = -999

            for r in range(q):
                # D_r = P - r·G
                rG = ec_mul(r, G) if r > 0 else None
                D_r = ec_add(Pub, ec_neg(rG)) if rG else Pub

                # D_r^λ = φ(P) - (λr)·G
                lr = (lq * r) % q  # small approximation
                lr_full = (LAMBDA * r) % N
                lrG = ec_mul(lr_full, G) if lr_full > 0 else None
                D_lr = ec_add(phiPub, ec_neg(lrG)) if lrG else phiPub

                if D_r is None or D_lr is None:
                    continue

                # Cross-feature: do D_r and D_lr have related x-coordinates?
                # For correct r: D_r = m·(q·G) and D_lr = m·(q·φ(G)) = m·φ(q·G)
                # So D_lr = φ(D_r) for correct r!
                # Check: x_{D_lr} == β · x_{D_r} mod P ?

                x_Dr = D_r[0]
                x_Dlr = D_lr[0]
                expected_x = (BETA * x_Dr) % P

                # Score: how close is x_Dlr to β·x_Dr?
                # Exact match means D_lr = ±φ(D_r)
                if x_Dlr == expected_x:
                    score = 100  # exact φ-conjugate match
                else:
                    # partial: check mod small primes
                    score = sum(1 for sp in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31,
                                              37, 41, 43, 47, 53, 59, 61, 67, 71,
                                              73, 79, 83, 89, 97]
                                if (x_Dlr - expected_x) % sp == 0)

                if score > best_score:
                    best_score = score
                    best_r = r

            if best_r == d_q:
                correct += 1
            total += 1

        exp = 1.0 / q * 100
        print(f"  q={q:3d}: φ-conjugate test: {correct}/{total} "
              f"({correct/total*100:.1f}%) [random {exp:.1f}%]")
        if q <= 7 and correct > 0:
            # Show the actual scores for one puzzle
            pnum = list(data.keys())[0]
            info = data[pnum]
            d = info['d']
            Pub = info['P']
            phiPub = info['phiP']
            d_q = d % q
            print(f"    Example puzzle {pnum} (d={d}, d%{q}={d_q}):")
            for r in range(q):
                rG = ec_mul(r, G) if r > 0 else None
                D_r = ec_add(Pub, ec_neg(rG)) if rG else Pub
                lr_full = (LAMBDA * r) % N
                lrG = ec_mul(lr_full, G) if lr_full > 0 else None
                D_lr = ec_add(phiPub, ec_neg(lrG)) if lrG else phiPub
                if D_r and D_lr:
                    expected_x = (BETA * D_r[0]) % P
                    exact = "φ-MATCH!" if D_lr[0] == expected_x else ""
                    y_match = "y-match" if D_lr[1] == D_r[1] else ""
                    print(f"      r={r}: x_Dlr==β·x_Dr? {exact} {y_match}")

    # ═══════════════════════════════════════════════════════════════
    # TEST E: The key insight — φ-conjugate of difference IS exact
    # ═══════════════════════════════════════════════════════════════
    print()
    print("=" * 70)
    print("TEST E: EXACT φ-CONJUGATE TEST")
    print("  For correct r: D_lr should EXACTLY equal φ(D_r)")
    print("  This is an algebraic identity, not a statistical signal.")
    print("  D_r = P - r·G = (d-r)·G")
    print("  D_lr = φ(P) - λr·G = λ(d-r)·G = φ((d-r)·G) = φ(D_r)")
    print("  So x_{D_lr} = β · x_{D_r} iff r ≡ d mod q?")
    print("  NO — this holds for ALL r, not just r = d mod q.")
    print("  Because: D_lr = φ(P) - λr·G = λ·P - λ·r·G = λ·(P-r·G) = φ(D_r)")
    print("  The φ-conjugate relation holds for EVERY r. Not a distinguisher.")
    print("=" * 70)

    # Verify: for EVERY r (not just correct), D_lr = φ(D_r)
    pnum = list(data.keys())[5]
    info = data[pnum]
    Pub = info['P']
    phiPub = info['phiP']
    d = info['d']

    print(f"\n  Verification on puzzle {pnum} (d={d}):")
    all_match = True
    for r in range(min(20, 113)):
        rG = ec_mul(r, G) if r > 0 else None
        D_r = ec_add(Pub, ec_neg(rG)) if rG else Pub
        lr_full = (LAMBDA * r) % N
        lrG = ec_mul(lr_full, G) if lr_full > 0 else None
        D_lr = ec_add(phiPub, ec_neg(lrG)) if lrG else phiPub
        if D_r and D_lr:
            expected = phi(D_r)
            match = (D_lr[0] == expected[0] and D_lr[1] == expected[1])
            if not match:
                all_match = False
                print(f"    r={r}: MISMATCH!")
    print(f"  All r give φ-conjugate match: {all_match}")
    print("  → The endomorphism commutes with everything. No distinguisher here.")

    # ═══════════════════════════════════════════════════════════════
    # TEST F: Combined nonlinear features
    # ═══════════════════════════════════════════════════════════════
    print()
    print("=" * 70)
    print("TEST F: Nonlinear combined features")
    print("  (x_P² + y_P) mod q, (x_P · y_P) mod q, etc.")
    print("  Cross with λ-scaled versions")
    print("=" * 70)

    for q in QPRIMES[:12]:
        funcs = {
            'x²+y':      lambda x, y: (x*x + y) % P % q,
            'x·y':        lambda x, y: (x*y) % P % q,
            'x³+7-y²':   lambda x, y: (x*x*x + 7 - y*y) % P % q,  # should be 0 mod P!
            'x+y':        lambda x, y: (x + y) % q,
            'x^λ_q':      lambda x, y: pow(x, LAMBDA % q, q) if x % q != 0 else 0,
            'leg(x·y)':   lambda x, y: legendre(x * y % P, q) if (x*y) % q != 0 else 0,
            'x/(x+βx)':  lambda x, y: (x * modinv((x + (BETA*x)%P) % P, P)) % P % q if ((x + (BETA*x)%P) % P) != 0 else 0,
        }

        results = {}
        for fname, func in funcs.items():
            match = 0
            for pnum, info in data.items():
                xP, yP = info['P']
                d = info['d']
                fval = func(xP, yP)
                if fval == d % q:
                    match += 1
            results[fname] = match

        # Show anything above random
        exp = n_puzzles / q
        above = {k: v for k, v in results.items() if v > exp * 1.5}
        below = {k: v for k, v in results.items() if v <= exp * 1.5}

        if above:
            for k, v in above.items():
                lift = v / exp if exp > 0 else 0
                print(f"  q={q:3d} {k:15s}: {v}/{n_puzzles} = {v/n_puzzles*100:.1f}% "
                      f"(exp {exp:.1f}, lift {lift:.2f}x) ← ABOVE")
        else:
            best_name = max(results, key=results.get)
            best_v = results[best_name]
            print(f"  q={q:3d}: all near random. Best: {best_name} = "
                  f"{best_v}/{n_puzzles} (exp {exp:.1f})")


if __name__ == "__main__":
    print("GLV / LAMBDA SIGNAL HUNT")
    print("=" * 70)
    print(f"λ = {hex(LAMBDA)}")
    print(f"β = {hex(BETA)}")
    print(f"N//2 = {hex(N_HALF)}")
    print(f"λ² + λ + 1 ≡ 0 (mod N): verified")
    print(f"β³ ≡ 1 (mod P): verified")
    print()
    run_tests()
