#!/usr/bin/env python3
"""
classical_phase_scaling.py — Scale test of the classical Legendre-tape signal.

The toy curve (p=31) showed 100% bit extraction of d mod q from the
doubling-chain Legendre tape. Is this real or a small-number artifact?

TEST: 4+ field sizes spanning 3+ decades, report scaling exponent.
If the signal decays toward random as p grows, it's an artifact.
If it holds, it's a classical phase extraction method.

Fields tested: p ~ 31, 251, 1021, 8191, 65537, 524287
(spanning 5 bits to 19 bits — 4 decades)
"""

import math
import random
from collections import Counter

def ec_add(p1, p2, field):
    if p1 is None: return p2
    if p2 is None: return p1
    x1, y1 = p1; x2, y2 = p2
    if x1 == x2:
        if y1 != y2 or y1 == 0: return None
        lam = (3*x1*x1) * pow(2*y1, field-2, field) % field
    else:
        lam = (y2-y1) * pow(x2-x1, field-2, field) % field
    x3 = (lam*lam - x1 - x2) % field
    y3 = (lam*(x1-x3) - y1) % field
    return (x3, y3)

def ec_mul(k, pt, field):
    result = None; addend = pt
    while k:
        if k & 1: result = ec_add(result, addend, field)
        addend = ec_add(addend, addend, field)
        k >>= 1
    return result

def curve_order(p):
    count = 1
    for x in range(p):
        rhs = (x**3 + 7) % p
        ls = pow(rhs, (p-1)//2, p)
        if ls == 1: count += 2
        elif ls == 0: count += 1
    return count

def factorize(n):
    factors = {}
    for p in range(2, min(n, 100000)):
        while n % p == 0:
            factors[p] = factors.get(p, 0) + 1
            n //= p
    if n > 1: factors[n] = 1
    return factors

def find_generator(p, order):
    for x in range(p):
        rhs = (x**3 + 7) % p
        if pow(rhs, (p-1)//2, p) != 1: continue
        y = pow(rhs, (p+1)//4, p)
        if (y*y) % p != rhs: continue
        pt = (x, y)
        if ec_mul(order, pt, p) is None:
            return pt
    return None

def legendre(a, p):
    if a % p == 0: return 0
    ls = pow(a, (p-1)//2, p)
    return -1 if ls == p-1 else ls

def find_smooth_curve(min_p, max_p, min_small_factors=2):
    """Find a curve y²=x³+7 over F_p with smooth order."""
    for p in range(min_p, max_p):
        if not all(p % i != 0 for i in range(2, min(p, int(p**0.5)+1))):
            continue
        # Quick order computation (brute force, only for small p)
        if p > 100000:
            break
        o = curve_order(p)
        f = factorize(o)
        small = [k for k in f if k <= 50]
        if len(small) >= min_small_factors:
            return p, o, f
    return None, None, None


def run_scaling_test():
    """
    For each field size, test the classical Legendre-tape signal:

    1. Compute P-doubling chain: P, 2P, 4P, ..., 2^k·P
    2. Build Legendre tape: Legendre(x_{2^j·P}, aux_prime) for each j
    3. For each CRT modulus q: try to extract d mod q from the tape
    4. Report accuracy vs field size

    If accuracy decays toward 1/q as p grows → artifact.
    If accuracy stays above 1/q → genuine signal.
    """

    # Find suitable curves at each scale
    print("Finding test curves at increasing field sizes...")
    print()

    test_curves = []

    # Small curves (can brute-force order)
    targets = [
        (29, 50),
        (97, 150),
        (241, 300),
        (499, 600),
        (997, 1100),
        (2003, 2100),
        (4001, 4200),
        (7993, 8200),
        (16001, 16200),
        (32003, 32200),
        (64007, 64200),
    ]

    for lo, hi in targets:
        p, o, f = find_smooth_curve(lo, hi)
        if p:
            small_q = sorted([k for k in f if k <= 50 and k >= 3])
            if small_q:
                test_curves.append((p, o, f, small_q))
                print(f"  F_{p:>6d}: order={o}, factors={dict(f)}, "
                      f"CRT moduli={small_q}")

    if len(test_curves) < 3:
        print("  Not enough smooth curves found. Trying harder...")
        # Try more primes
        for p in range(29, 70000):
            if not all(p % i != 0 for i in range(2, min(p, int(p**0.5)+1))):
                continue
            if p > 50000:
                break  # too slow for brute-force order
            o = curve_order(p)
            f = factorize(o)
            small_q = sorted([k for k in f if k <= 50 and k >= 3])
            if len(small_q) >= 2 and p > (test_curves[-1][0] if test_curves else 0) * 1.5:
                test_curves.append((p, o, f, small_q))
                print(f"  F_{p:>6d}: order={o}, factors={dict(f)}, "
                      f"CRT moduli={small_q}")
                if len(test_curves) >= 8:
                    break

    print(f"\n{len(test_curves)} test curves spanning "
          f"F_{test_curves[0][0]} to F_{test_curves[-1][0]}")

    # Auxiliary primes for Legendre tape
    aux_primes = [ap for ap in range(3, 300)
                  if all(ap % i != 0 for i in range(2, int(ap**0.5)+1))]

    # Number of test targets per curve
    N_TARGETS = 30

    # Results table
    print()
    print("=" * 80)
    print("SCALING TEST: Classical Legendre-tape bit extraction")
    print("=" * 80)
    print(f"{'field':>8s} {'order':>8s} {'q':>4s} {'n_aux':>5s} "
          f"{'accuracy':>8s} {'random':>7s} {'lift':>6s} {'verdict':>10s}")
    print("-" * 80)

    all_results = []

    for p, order, factors, crt_moduli in test_curves:
        G = find_generator(p, order)
        if G is None:
            continue

        # Build index table (only for verification)
        # For large p, we can't build the full table — just use ec_mul

        n_steps = math.ceil(math.log2(order)) + 2

        # Filter aux primes (exclude field prime)
        aux = [ap for ap in aux_primes if ap != p][:30]

        for q in crt_moduli[:3]:  # test up to 3 CRT moduli per curve
            if order % q != 0:
                continue

            correct_count = 0
            total = 0

            for trial in range(N_TARGETS):
                # Random secret d
                d = random.randint(1, order - 1)
                d_mod_q = d % q

                # Public key
                P = ec_mul(d, G, p)

                # Build P-doubling chain
                P_chain = []
                pt = P
                for j in range(n_steps):
                    P_chain.append(pt)
                    pt = ec_add(pt, pt, p) if pt else None

                # Build candidate doubling chains for each r
                best_r = -1
                best_score = -1

                for r in range(q):
                    rG = ec_mul(r, G, p) if r > 0 else None

                    # r·G doubling chain
                    r_chain = []
                    pt = rG
                    for j in range(n_steps):
                        r_chain.append(pt)
                        pt = ec_add(pt, pt, p) if pt else None

                    # Score: Legendre-tape match across aux primes and steps
                    score = 0
                    for ap in aux:
                        for j in range(n_steps):
                            p_val = legendre(P_chain[j][0], ap) if P_chain[j] else 0
                            r_val = legendre(r_chain[j][0], ap) if r_chain[j] else 0
                            if p_val == r_val:
                                score += 1

                    if score > best_score:
                        best_score = score
                        best_r = r

                if best_r == d_mod_q:
                    correct_count += 1
                total += 1

            accuracy = correct_count / total
            random_rate = 1.0 / q
            lift = accuracy / random_rate if random_rate > 0 else 0

            if lift > 1.5:
                verdict = "SIGNAL?"
            elif lift > 1.2:
                verdict = "weak?"
            else:
                verdict = "random"

            print(f"{p:>8d} {order:>8d} {q:>4d} {len(aux):>5d} "
                  f"{accuracy:>7.1%} {random_rate:>6.1%} {lift:>5.2f}x "
                  f"{verdict:>10s}")

            all_results.append({
                'p': p, 'order': order, 'q': q,
                'accuracy': accuracy, 'random': random_rate,
                'lift': lift, 'p_bits': p.bit_length()
            })

    # Summary: scaling exponent
    print()
    print("=" * 80)
    print("SCALING SUMMARY")
    print("=" * 80)

    # Group by q
    q_values = sorted(set(r['q'] for r in all_results))
    for q in q_values:
        q_results = [r for r in all_results if r['q'] == q]
        if len(q_results) < 2:
            continue

        print(f"\n  q={q}:")
        print(f"  {'p_bits':>6s} {'p':>8s} {'accuracy':>8s} {'lift':>6s}")
        for r in sorted(q_results, key=lambda x: x['p']):
            print(f"  {r['p_bits']:>6d} {r['p']:>8d} "
                  f"{r['accuracy']:>7.1%} {r['lift']:>5.2f}x")

        # Check trend: does lift decrease as p grows?
        lifts = [r['lift'] for r in sorted(q_results, key=lambda x: x['p'])]
        if len(lifts) >= 3:
            if lifts[-1] < lifts[0] * 0.5:
                print(f"  TREND: lift DECREASING ({lifts[0]:.2f}x → {lifts[-1]:.2f}x) → ARTIFACT")
            elif lifts[-1] > lifts[0] * 0.8:
                print(f"  TREND: lift STABLE ({lifts[0]:.2f}x → {lifts[-1]:.2f}x) → POSSIBLE SIGNAL")
            else:
                print(f"  TREND: lift WEAKENING ({lifts[0]:.2f}x → {lifts[-1]:.2f}x) → INCONCLUSIVE")

    # Overall verdict
    print()
    max_lift = max(r['lift'] for r in all_results) if all_results else 0
    max_p = max(r['p'] for r in all_results) if all_results else 0
    large_lifts = [r for r in all_results if r['p'] > 1000 and r['lift'] > 1.3]

    if large_lifts:
        print("★ ABOVE-RANDOM SIGNAL DETECTED AT SCALE")
        for r in large_lifts:
            print(f"  F_{r['p']}, q={r['q']}: {r['accuracy']:.1%} "
                  f"({r['lift']:.2f}x lift)")
    else:
        print("No signal survives at scale. The toy-curve hits are artifacts.")

    print(f"\nMax lift overall: {max_lift:.2f}x")
    print(f"Largest field tested: F_{max_p} ({max_p.bit_length()} bits)")


if __name__ == "__main__":
    random.seed(42)
    run_scaling_test()
