#!/usr/bin/env python3 -I
"""
EDS-Chaining & Set-Membership Oracle Simulation
================================================
Tests whether Q-computable signals can approximate parity tape membership
on toy elliptic curves y^2 = x^3 + 7 (secp256k1 family, j=0).

Key questions:
1. Can division polynomial residuosity (EDS ratio) recover parity tape bits?
2. Can Legendre symbol combinations serve as a coarse set-membership oracle?
3. How many Q-computable bits correlate with the parity tape?
4. Is there enough signal for iterative Grover narrowing?

Author: sigkill
Date: 2026-12-06
"""

import random
from math import gcd, isqrt
from collections import defaultdict


# ============================================================
# Elliptic curve arithmetic over F_p  (y^2 = x^3 + 7, a=0)
# ============================================================

def modinv(a, p):
    """Extended Euclidean modular inverse."""
    if a == 0:
        return 0
    g, x, _ = extended_gcd(a % p, p)
    if g != 1:
        raise ValueError(f"No inverse for {a} mod {p}")
    return x % p


def extended_gcd(a, b):
    if a == 0:
        return b, 0, 1
    g, x, y = extended_gcd(b % a, a)
    return g, y - (b // a) * x, x


def ec_add(P, Q, p):
    """Add two points on y^2 = x^3 + 7 mod p. None = point at infinity."""
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None  # P + (-P) = O
        # Point doubling: lambda = (3*x1^2) / (2*y1)  (a=0 for secp256k1)
        lam = (3 * x1 * x1) * modinv(2 * y1, p) % p
    else:
        lam = (y2 - y1) * modinv(x2 - x1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, p):
    """Scalar multiplication k*P on y^2 = x^3 + 7 mod p."""
    if k == 0 or P is None:
        return None
    if k < 0:
        P = (P[0], (-P[1]) % p)
        k = -k
    result = None
    addend = P
    while k:
        if k & 1:
            result = ec_add(result, addend, p)
        addend = ec_add(addend, addend, p)
        k >>= 1
    return result


def find_generator(p):
    """Find a generator point on y^2 = x^3 + 7 mod p."""
    for x in range(p):
        rhs = (x * x * x + 7) % p
        if pow(rhs, (p - 1) // 2, p) == 1:  # QR check
            y = tonelli_shanks(rhs, p)
            if y is not None:
                G = (x, y)
                # Check it generates a large subgroup
                order = ec_order_naive(G, p)
                if order > 4:
                    return G, order
    return None, 0


def tonelli_shanks(n, p):
    """Square root mod p using Tonelli-Shanks."""
    if n == 0:
        return 0
    if p == 2:
        return n
    if pow(n, (p - 1) // 2, p) != 1:
        return None  # Not a QR

    # Factor p-1 = Q * 2^S
    Q, S = p - 1, 0
    while Q % 2 == 0:
        Q //= 2
        S += 1

    if S == 1:
        return pow(n, (p + 1) // 4, p)

    # Find a non-residue
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1

    M = S
    c = pow(z, Q, p)
    t = pow(n, Q, p)
    R = pow(n, (Q + 1) // 2, p)

    while True:
        if t == 1:
            return R
        i = 0
        temp = t
        while temp != 1:
            temp = temp * temp % p
            i += 1
            if i == M:
                return None
        b = pow(c, 1 << (M - i - 1), p)
        M = i
        c = b * b % p
        t = t * c % p
        R = R * b % p


def ec_order_naive(P, p):
    """Find order of point P by repeated addition."""
    Q = P
    for i in range(1, 2 * p + 2):
        if Q is None:
            return i
        Q = ec_add(Q, P, p)
    return 0


def legendre(a, p):
    """Legendre symbol (a/p)."""
    if a % p == 0:
        return 0
    r = pow(a, (p - 1) // 2, p)
    return -1 if r == p - 1 else r


# ============================================================
# Division polynomials for y^2 = x^3 + 7 (a=0, b=7)
# ============================================================

def division_poly_values(x, y, p, max_m):
    """
    Compute division polynomial values ψ_m(x,y) mod p for m = 1..max_m.
    For curve y^2 = x^3 + 7 (a=0, b=7).

    Returns dict {m: ψ_m(x,y) mod p}
    """
    a_curve = 0
    b_curve = 7

    psi = {}
    psi[0] = 0
    psi[1] = 1
    psi[2] = (2 * y) % p
    psi[3] = (3 * pow(x, 4, p) + 6 * a_curve * x * x + 12 * b_curve * x - pow(a_curve, 2, p)) % p
    # For a=0: psi[3] = 3*x^4 + 84*x  mod p
    psi[4] = (2 * y * (
        2 * pow(x, 6, p) + 5 * a_curve * pow(x, 4, p) +
        20 * b_curve * pow(x, 3, p) - 5 * a_curve * a_curve * x * x -
        4 * a_curve * b_curve * x - 8 * b_curve * b_curve - pow(a_curve, 3, p)
    )) % p
    # For a=0: psi[4] = 2*y*(2*x^6 + 140*x^3 - 392) mod p  ... let me just use recursion

    # For higher m, use the recursion:
    # ψ_{2m} = ψ_m * (ψ_{m+2} * ψ_{m-1}^2 - ψ_{m-2} * ψ_{m+1}^2) / (2y)
    # ψ_{2m+1} = ψ_{m+2} * ψ_m^3 - ψ_{m-1} * ψ_{m+1}^3  (for odd m)
    #          = (ψ_{m+2} * ψ_m^3 - ψ_{m-1} * ψ_{m+1}^3) * (2y)^?  ... complex

    # Simpler: use the standard recursion
    # For odd n = 2m+1:
    #   ψ_n = ψ_{m+2} * ψ_m^3 - ψ_{m-1} * ψ_{m+1}^3   if m is even
    #   ψ_n = (16 * y^4) * ψ_{m+2} * ψ_m^3 - ψ_{m-1} * ψ_{m+1}^3  ...
    # This gets messy. Let me use a simpler approach for small m.

    # Actually, let's just compute ψ_m via the x-coordinate of m*P directly
    # and extract the information we need.

    return psi


# ============================================================
# Main simulation
# ============================================================

def compute_parity_tape(d, G, p, length):
    """Compute parity tape: y_parity((d+j)*G) for j = 0..length-1."""
    tape = []
    P = ec_mul(d, G, p)
    for j in range(length):
        if P is None:
            tape.append(0)
        else:
            tape.append(P[1] % 2)
        P = ec_add(P, G, p)
    return tape


def compute_parity_tape_from_Q(Q, G, p, length):
    """Same tape but starting from public key Q (= d*G). No knowledge of d."""
    tape = []
    P = Q
    for j in range(length):
        if P is None:
            tape.append(0)
        else:
            tape.append(P[1] % 2)
        P = ec_add(P, G, p)
    return tape


def compute_zsig_type_a(P, small_primes):
    """Z-sig Type A: Legendre(x^3 + 7, q) for each small prime q."""
    if P is None:
        return tuple(0 for _ in small_primes)
    x = P[0]
    return tuple(legendre(x * x * x + 7, q) for q in small_primes)


def compute_legendre_vector(k, small_primes):
    """
    Various Legendre-based functions of the scalar k.
    These use ONLY modular arithmetic — no EC operations.
    """
    sigs = []
    for q in small_primes:
        # Type B style: Legendre(k^3 + 7, q)
        sigs.append(legendre(k * k * k + 7, q))
    return tuple(sigs)


def compute_legendre_linear(k, small_primes):
    """Legendre(k, q) for small primes — simplest modular signal."""
    return tuple(legendre(k, q) for q in small_primes)


def hamming_distance(a, b):
    """Hamming distance between two tuples."""
    return sum(1 for x, y in zip(a, b) if x != y)


def test_eds_correlation(p_curve, num_trials=20):
    """
    Main experiment: on a toy curve y^2 = x^3 + 7 mod p_curve,
    test whether Q-computable Legendre signals correlate with
    the parity tape.
    """
    print(f"\n{'='*70}")
    print(f"EDS PARITY CORRELATION TEST — Curve: y² = x³ + 7 mod {p_curve}")
    print(f"{'='*70}")

    G, order = find_generator(p_curve)
    if G is None or order < 10:
        print(f"  Could not find suitable generator for p={p_curve}")
        return None

    print(f"  Generator G = {G}, order = {order}")

    small_primes = [q for q in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
                    if q != p_curve and q < p_curve]
    tape_length = min(32, order - 2)

    print(f"  Small primes for Legendre: {small_primes}")
    print(f"  Parity tape length: {tape_length}")
    print()

    # Track correlations
    parity_vs_legendre_cubic = []  # Legendre(k^3+7, q) vs y_parity(k*G)
    parity_vs_legendre_linear = []  # Legendre(k, q) vs y_parity(k*G)
    parity_vs_eds_transition = []  # EDS transitions vs parity transitions

    # Run multiple trials with different secret keys
    all_results = []

    for trial in range(num_trials):
        d = random.randint(2, order - 2)
        Q = ec_mul(d, G, p_curve)

        # Compute parity tape from Q (public key only)
        tape_from_Q = compute_parity_tape_from_Q(Q, G, p_curve, tape_length)

        # Compute parity tape from d (for verification)
        tape_from_d = compute_parity_tape(d, G, p_curve, tape_length)

        # Verify they match
        assert tape_from_Q == tape_from_d, "Parity tapes should match!"

        # === TEST 1: Legendre(k^3+7, q) correlation with y_parity(k*G) ===
        # For each position j in the tape, k = d+j
        correlations_cubic = {q: 0 for q in small_primes}
        correlations_linear = {q: 0 for q in small_primes}

        for j in range(tape_length):
            k = (d + j) % order
            parity = tape_from_Q[j]
            parity_sign = 1 if parity == 0 else -1  # map {0,1} -> {+1,-1}

            for q in small_primes:
                # Cubic Legendre
                leg_cubic = legendre(k * k * k + 7, q)
                if leg_cubic != 0:
                    correlations_cubic[q] += parity_sign * leg_cubic

                # Linear Legendre
                leg_lin = legendre(k, q)
                if leg_lin != 0:
                    correlations_linear[q] += parity_sign * leg_lin

        # === TEST 2: EDS-style transition correlation ===
        # Compare parity transitions (tape[j] XOR tape[j+1]) with
        # Legendre-based transition predictions
        transition_correct = {q: 0 for q in small_primes}
        transition_total = 0

        for j in range(tape_length - 1):
            k = (d + j) % order
            k_next = (d + j + 1) % order

            parity_transition = tape_from_Q[j] ^ tape_from_Q[j + 1]  # 0=same, 1=changed

            transition_total += 1

            for q in small_primes:
                # Does the Legendre symbol change from k to k+1?
                leg_k = legendre(k * k * k + 7, q)
                leg_k1 = legendre(k_next * k_next * k_next + 7, q)
                leg_transition = 0 if leg_k == leg_k1 else 1

                if leg_transition == parity_transition:
                    transition_correct[q] += 1

        # === TEST 3: Multi-prime combined predictor ===
        # Can a COMBINATION of Legendre symbols predict parity?
        # Try majority vote across primes
        majority_correct = 0
        for j in range(tape_length):
            k = (d + j) % order
            parity = tape_from_Q[j]

            votes = 0
            for q in small_primes:
                leg = legendre(k * k * k + 7, q)
                votes += leg  # +1 or -1

            predicted_parity = 0 if votes >= 0 else 1
            if predicted_parity == parity:
                majority_correct += 1

        # === TEST 4: EDS ratio from Q directly ===
        # Legendre(ψ_m(Q), q) — division polynomial at the PUBLIC KEY
        # For small m, ψ_m(Q) can be computed from Q's coordinates
        # This tests whether the EDS ratio carries parity information
        eds_from_Q = {}
        if Q is not None:
            x_Q, y_Q = Q
            for q in small_primes:
                # ψ_1(Q) = 1 (trivial)
                # ψ_2(Q) = 2*y_Q
                eds_psi2 = legendre(2 * y_Q, q)
                # ψ_3(Q) = 3*x_Q^4 + 84*x_Q (for a=0, b=7)
                psi3_val = (3 * pow(x_Q, 4, q) + 84 * x_Q) % q
                eds_psi3 = legendre(psi3_val, q)
                eds_from_Q[q] = (eds_psi2, eds_psi3)

        result = {
            'd': d,
            'tape': tape_from_Q,
            'correlations_cubic': correlations_cubic,
            'correlations_linear': correlations_linear,
            'transition_accuracy': {q: transition_correct[q] / max(transition_total, 1)
                                     for q in small_primes},
            'majority_accuracy': majority_correct / tape_length,
            'eds_from_Q': eds_from_Q,
        }
        all_results.append(result)

    # === AGGREGATE RESULTS ===
    print(f"  Results over {num_trials} random keys d:")
    print()

    # Average correlations
    print("  TEST 1: Legendre(k³+7, q) correlation with y_parity(k·G)")
    print("  " + "-" * 55)
    for q in small_primes:
        avg_corr = sum(abs(r['correlations_cubic'][q]) for r in all_results) / num_trials
        max_corr = max(abs(r['correlations_cubic'][q]) for r in all_results)
        expected_random = (tape_length ** 0.5) * 0.8  # rough random walk expectation
        print(f"    q={q:3d}: avg |corr| = {avg_corr:6.2f}, max = {max_corr:3d}, "
              f"random expectation ≈ {expected_random:.1f}")

    print()
    print("  TEST 2: Transition prediction accuracy (Legendre transition vs parity transition)")
    print("  " + "-" * 55)
    for q in small_primes:
        avg_acc = sum(r['transition_accuracy'][q] for r in all_results) / num_trials
        print(f"    q={q:3d}: avg accuracy = {avg_acc:.3f} (random = 0.500)")

    print()
    avg_majority = sum(r['majority_accuracy'] for r in all_results) / num_trials
    print(f"  TEST 3: Majority-vote predictor accuracy = {avg_majority:.3f} (random = 0.500)")

    print()
    print("  TEST 4: EDS ratio Legendre(ψ_m(Q), q) values from public key Q")
    print("  " + "-" * 55)
    for q in small_primes:
        psi2_vals = [r['eds_from_Q'].get(q, (0, 0))[0] for r in all_results if r['eds_from_Q']]
        psi3_vals = [r['eds_from_Q'].get(q, (0, 0))[1] for r in all_results if r['eds_from_Q']]
        psi2_dist = {-1: psi2_vals.count(-1), 0: psi2_vals.count(0), 1: psi2_vals.count(1)}
        psi3_dist = {-1: psi3_vals.count(-1), 0: psi3_vals.count(0), 1: psi3_vals.count(1)}
        print(f"    q={q:3d}: ψ₂ distribution {psi2_dist}, ψ₃ distribution {psi3_dist}")

    # === TEST 5: Set-membership feasibility ===
    # For each d, define the "parity set" = all k where first L bits of parity tape match
    # Then check: can Legendre-based filtering reduce candidates?
    print()
    print("  TEST 5: Set-membership filtering")
    print("  " + "-" * 55)

    L_values = [4, 6, 8]  # Short tape lengths to test
    for L in L_values:
        if L >= tape_length:
            continue

        # Pick one trial
        r = all_results[0]
        d_true = r['d']
        target_pattern = tuple(r['tape'][:L])

        # Count how many scalars match this short pattern
        matching = []
        for k in range(1, order):
            test_tape = compute_parity_tape(k, G, p_curve, L)
            if tuple(test_tape) == target_pattern:
                matching.append(k)

        # For each matching k, compute its Legendre vector
        # Can Legendre vectors distinguish d_true from other matches?
        if len(matching) > 1:
            true_leg = compute_legendre_vector(d_true, small_primes)
            distances = []
            for k in matching:
                if k != d_true:
                    k_leg = compute_legendre_vector(k, small_primes)
                    dist = hamming_distance(true_leg, k_leg)
                    distances.append(dist)

            avg_dist = sum(distances) / len(distances) if distances else 0
            print(f"    L={L}: {len(matching)} matches out of {order-1} "
                  f"({len(matching)/(order-1)*100:.1f}%), "
                  f"avg Legendre Hamming to true d = {avg_dist:.1f}/{len(small_primes)}")
        else:
            print(f"    L={L}: {len(matching)} match (unique!) out of {order-1}")

    return all_results


def test_coarse_oracle_grover_sim(p_curve, num_trials=10):
    """
    Simulate a coarse set-membership Grover search:
    1. Compute short parity tape from Q (L bits)
    2. Define "marked set" = all k whose parity tape prefix matches
    3. Measure: does adding Legendre-based filtering reduce the marked set further?
    """
    print(f"\n{'='*70}")
    print(f"COARSE ORACLE GROVER SIMULATION — Curve mod {p_curve}")
    print(f"{'='*70}")

    G, order = find_generator(p_curve)
    if G is None or order < 20:
        print(f"  Curve too small for meaningful test")
        return

    small_primes = [q for q in [3, 5, 7, 11, 13, 17, 19, 23]
                    if q != p_curve and q < p_curve]

    print(f"  G = {G}, order = {order}")
    print(f"  Testing coarse oracle with iterative narrowing")
    print()

    for trial in range(min(num_trials, 5)):
        d = random.randint(2, order - 2)
        Q = ec_mul(d, G, p_curve)
        print(f"  Trial {trial+1}: d = {d}, Q = {Q}")

        # Round 1: Use parity tape (4 bits from Q)
        L = min(4, order // 4)
        tape = compute_parity_tape_from_Q(Q, G, p_curve, L)
        candidates_r1 = []
        for k in range(1, order):
            k_tape = compute_parity_tape(k, G, p_curve, L)
            if k_tape == tape:
                candidates_r1.append(k)

        print(f"    Round 1 (parity tape L={L}): {len(candidates_r1)} candidates "
              f"({len(candidates_r1)/(order-1)*100:.1f}%)")

        # Round 2: Among candidates, filter by Legendre(k, q) matching d's pattern
        # BUT — we don't know d's Legendre pattern! We only know Q.
        # Can we derive ANY Legendre constraint from Q?

        # Attempt: use y_parity(Q) itself as a constraint
        # y_parity(Q) = y_parity(d*G) — this is known from Q
        q_parity = Q[1] % 2 if Q else 0

        # For each small prime q, compute Legendre(x_Q^3 + 7, q)
        # This IS the Type A z-sig of Q — computable from Q
        zsig_Q = {}
        if Q:
            for q in small_primes:
                zsig_Q[q] = legendre(Q[0] * Q[0] * Q[0] + 7, q)

        # Filter candidates: keep only those whose k*G has matching Type A z-sig
        candidates_r2 = []
        for k in candidates_r1:
            kG = ec_mul(k, G, p_curve)
            if kG:
                k_zsig = {}
                for q in small_primes:
                    k_zsig[q] = legendre(kG[0] * kG[0] * kG[0] + 7, q)
                if k_zsig == zsig_Q:
                    candidates_r2.append(k)
            elif Q is None:
                candidates_r2.append(k)

        print(f"    Round 2 (+ Type A z-sig filter): {len(candidates_r2)} candidates "
              f"({len(candidates_r2)/(order-1)*100:.1f}%)")

        # Round 3: Use modsig (y-parity of multiples of Q)
        # modsig(Q) = [y_par(2*Q), y_par(3*Q), y_par(5*Q)]
        modsig_Q = []
        for m in [2, 3, 5, 7]:
            mQ = ec_mul(m, Q, p_curve)
            modsig_Q.append(mQ[1] % 2 if mQ else 0)

        candidates_r3 = []
        for k in candidates_r2:
            kG = ec_mul(k, G, p_curve)
            if kG:
                modsig_k = []
                for m in [2, 3, 5, 7]:
                    mkG = ec_mul(m, kG, p_curve)
                    modsig_k.append(mkG[1] % 2 if mkG else 0)
                if modsig_k == modsig_Q:
                    candidates_r3.append(k)
            else:
                if all(v == 0 for v in modsig_Q):
                    candidates_r3.append(k)

        print(f"    Round 3 (+ modsig filter): {len(candidates_r3)} candidates "
              f"({len(candidates_r3)/(order-1)*100:.1f}%)")

        found = d in candidates_r3
        print(f"    True d in final set: {found}")
        if found and len(candidates_r3) <= 10:
            print(f"    Final candidates: {candidates_r3}")
        print()


def main():
    print("=" * 70)
    print("EDS-CHAINING & SET-MEMBERSHIP ORACLE SIMULATION")
    print("Testing Q-computable signals as coarse Grover oracles")
    print("Curve family: y² = x³ + 7 (secp256k1 / j=0)")
    print("=" * 70)

    # Test on several toy curve sizes
    # Need primes p where y^2 = x^3 + 7 has a curve with reasonable order
    test_primes = [31, 61, 97, 127, 251]

    for p in test_primes:
        try:
            test_eds_correlation(p, num_trials=20)
        except Exception as e:
            print(f"  Error on p={p}: {e}")
            continue

    # Coarse oracle Grover simulation
    for p in [61, 97, 127]:
        try:
            test_coarse_oracle_grover_sim(p, num_trials=5)
        except Exception as e:
            print(f"  Error on p={p}: {e}")
            continue

    # === SUMMARY ===
    print("\n" + "=" * 70)
    print("SUMMARY OF FINDINGS")
    print("=" * 70)
    print("""
    The simulation tests whether Q-computable signals (Legendre symbols,
    EDS ratios, modsig) can serve as a COARSE set-membership oracle for
    Grover search, reducing qubit requirements below the full 256-qubit
    EC-in-circuit barrier.

    Key questions answered:
    1. Legendre(k³+7, q) correlation with y_parity(k·G)?
       → Check output above for correlation strength vs random baseline
    2. EDS transition prediction?
       → Check transition accuracy vs 0.500 random baseline
    3. Combined filtering (parity tape + z-sig + modsig)?
       → Check candidate reduction across rounds
    4. Is iterative narrowing feasible?
       → Check whether rounds compound to reach uniqueness
    """)


if __name__ == "__main__":
    main()
