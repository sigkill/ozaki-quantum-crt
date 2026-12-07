#!/usr/bin/env python3
"""
combined_crt_signal_scaling.py — The kitchen sink test.

Combine EVERYTHING:
  - CRT decomposition across multiple smooth curves
  - Type B z-sig membership scoring
  - Doubling-chain Legendre tapes
  - Multi-curve evidence accumulation

If the COMBINED signal from independent CRT channels survives
scaling, we have a classical oracle. If it doesn't, the Q is
genuinely required.

4+ field sizes, 3+ decades, scaling exponent.
"""

import math
import random
from collections import Counter, defaultdict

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

def legendre(a, p):
    if a % p == 0: return 0
    ls = pow(a, (p-1)//2, p)
    return -1 if ls == p-1 else ls

def curve_order_bf(p):
    count = 1
    for x in range(p):
        rhs = (x**3 + 7) % p
        ls = pow(rhs, (p-1)//2, p)
        if ls == 1: count += 2
        elif ls == 0: count += 1
    return count

def factorize(n):
    factors = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            factors[d] = factors.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1: factors[n] = 1
    return factors

def find_gen(p, order):
    for x in range(p):
        rhs = (x**3 + 7) % p
        if pow(rhs, (p-1)//2, p) != 1: continue
        y = pow(rhs, (p+1)//4, p)
        if (y*y) % p != rhs: continue
        pt = (x, y)
        if ec_mul(order, pt, p) is None:
            return pt
    return None


# ═══════════════════════════════════════════════════════════════════
# Find smooth auxiliary curves for each test field
# ═══════════════════════════════════════════════════════════════════

def find_aux_curves_for_q(q, max_p=500, min_count=3):
    """Find small primes p where q | #E(F_p) for y²=x³+7."""
    results = []
    for p in range(5, max_p):
        if not all(p % i != 0 for i in range(2, min(p, int(p**0.5)+1))):
            continue
        o = curve_order_bf(p)
        if o % q == 0:
            results.append((p, o))
            if len(results) >= min_count:
                break
    return results


def build_subgroup(gen_full, p_field, order_full, q):
    """Build the q-subgroup and its elements."""
    # Subgroup generator: (order/q) * gen_full
    cofactor = order_full // q
    sub_gen = ec_mul(cofactor, gen_full, p_field)
    if sub_gen is None:
        return None, None

    elements = {0: None}
    pt = sub_gen
    for j in range(1, q):
        elements[j] = pt
        pt = ec_add(pt, sub_gen, p_field)

    return sub_gen, elements


def zsig_vector(point, aux_primes, field):
    """Type B z-sig: Legendre symbols of x-coord across aux primes."""
    if point is None:
        return tuple([0] * len(aux_primes))
    return tuple(legendre(point[0], ap) for ap in aux_primes)


def doubling_chain_zsig(point, n_steps, aux_primes, field):
    """Z-sig of the doubling chain: [zsig(P), zsig(2P), zsig(4P), ...]"""
    chain = []
    pt = point
    for _ in range(n_steps):
        chain.append(zsig_vector(pt, aux_primes, field))
        pt = ec_add(pt, pt, field) if pt else None
    return chain


# ═══════════════════════════════════════════════════════════════════
# Combined CRT + Type B + Doubling Chain scoring
# ═══════════════════════════════════════════════════════════════════

def combined_score(d_candidate_r, q, target_P, G, curve_p, order,
                   aux_smooth_curves, aux_primes, n_double_steps):
    """
    Score candidate r for d mod q using ALL available signals:

    1. Doubling-chain z-sig match (P-chain vs r·G-chain)
    2. Type B z-sig membership across smooth curves with q|order
    3. Subgroup element matching on smooth curves

    Returns combined score (higher = more likely correct).
    """
    r = d_candidate_r
    rG = ec_mul(r, G, curve_p) if r > 0 else None

    score = 0.0

    # ── Layer 1: Doubling-chain z-sig match ──
    P_chain = doubling_chain_zsig(target_P, n_double_steps, aux_primes, curve_p)
    r_chain = doubling_chain_zsig(rG, n_double_steps, aux_primes, curve_p)

    for step in range(n_double_steps):
        for k in range(len(aux_primes)):
            if P_chain[step][k] == r_chain[step][k]:
                score += 1.0

    # ── Layer 2: Smooth curve subgroup matching ──
    for p_aux, o_aux in aux_smooth_curves:
        G_aux = find_gen(p_aux, o_aux)
        if G_aux is None:
            continue

        sub_gen, sub_elements = build_subgroup(G_aux, p_aux, o_aux, q)
        if sub_gen is None:
            continue

        # Z-sig of target P and each subgroup element
        P_zsig = zsig_vector(target_P, [p_aux], curve_p)

        # For the correct r: d mod q = r, so d is in coset r of the
        # q-subgroup. The subgroup element at index r should have
        # a z-sig relationship with P.

        # Score: match P's z-sig properties against subgroup element r
        r_elem = sub_elements.get(r)
        if r_elem is not None:
            r_zsig = zsig_vector(r_elem, aux_primes[:5], p_aux)
            p_zsig_full = zsig_vector(target_P, aux_primes[:5], curve_p)

            # Legendre match between P (on main curve) and subgroup element
            match = sum(1 for a, b in zip(p_zsig_full, r_zsig) if a == b)
            score += match * 2.0  # weight smooth-curve evidence higher

        # ── Layer 3: Doubling chain on smooth curve ──
        # Compare P's doubling chain Legendre (mod p_aux) against
        # subgroup element's doubling chain
        for step in range(min(n_double_steps, 4)):
            P_doubled = ec_mul(2**step, target_P, curve_p) if target_P else None
            if P_doubled is None:
                continue
            P_at_step = legendre(P_doubled[0], p_aux) if P_doubled else 0

            if r_elem is not None:
                r_doubled = ec_mul(2**step, r_elem, p_aux) if r_elem else None
                r_at_step = legendre(r_doubled[0], p_aux) if r_doubled else 0

                if P_at_step == r_at_step:
                    score += 3.0  # weight Type B cross-chain match heavily

    return score


def run_combined_test():
    """Run the combined CRT + Type B + doubling chain test at scale."""

    random.seed(42)

    # Test CRT moduli
    test_qs = [3, 5, 7, 11, 13]

    # Find smooth auxiliary curves for each q
    print("Finding smooth auxiliary curves...")
    aux_curves = {}
    for q in test_qs:
        curves = find_aux_curves_for_q(q, max_p=300, min_count=5)
        aux_curves[q] = curves
        if curves:
            print(f"  q={q}: {len(curves)} aux curves: "
                  f"{[(p,o) for p,o in curves[:3]]}...")

    aux_primes = [ap for ap in range(3, 200)
                  if all(ap % i != 0 for i in range(2, int(ap**0.5)+1))][:20]

    # Test curves at increasing size
    test_fields = []
    for p in range(29, 50000):
        if not all(p % i != 0 for i in range(2, min(p, int(p**0.5)+1))):
            continue
        o = curve_order_bf(p)
        f = factorize(o)
        small_q = sorted([k for k in f if k in test_qs and o % k == 0])
        if len(small_q) >= 2:
            test_fields.append((p, o, small_q))
            if len(test_fields) >= 8:
                break

    # Also force in some larger ones
    for p in [16001, 32003, 64007]:
        o = curve_order_bf(p)
        f = factorize(o)
        small_q = sorted([k for k in f if k in test_qs and o % k == 0])
        if small_q:
            test_fields.append((p, o, small_q))

    print(f"\nTest fields: {len(test_fields)}")
    for p, o, qs in test_fields:
        print(f"  F_{p}: order={o}, CRT moduli={qs}")

    N_TARGETS = 20
    n_double = 5  # doubling chain steps

    print()
    print("=" * 85)
    print("COMBINED CRT + TYPE B + DOUBLING CHAIN SIGNAL TEST")
    print("=" * 85)
    print(f"{'field':>7s} {'q':>3s} {'n_aux':>5s} {'correct':>7s} "
          f"{'accuracy':>8s} {'random':>7s} {'lift':>6s} "
          f"{'avg_gap':>8s} {'verdict':>10s}")
    print("-" * 85)

    results = []

    for p_field, order, crt_qs in test_fields:
        G = find_gen(p_field, order)
        if G is None:
            continue

        for q in crt_qs:
            if q not in aux_curves or not aux_curves[q]:
                continue

            smooth = aux_curves[q]
            # Filter out curves whose field prime equals our test field
            smooth = [(pa, oa) for pa, oa in smooth if pa != p_field]
            if not smooth:
                continue

            correct = 0
            total = 0
            score_gaps = []  # gap between best and correct scores

            for trial in range(N_TARGETS):
                d = random.randint(1, order - 1)
                d_mod_q = d % q
                P = ec_mul(d, G, p_field)

                # Score each candidate
                scores = {}
                for r in range(q):
                    scores[r] = combined_score(
                        r, q, P, G, p_field, order,
                        smooth[:3],  # use up to 3 smooth curves
                        aux_primes[:10],  # 10 aux primes for z-sig
                        min(n_double, math.ceil(math.log2(order)))
                    )

                ranked = sorted(scores.items(), key=lambda x: -x[1])
                best_r = ranked[0][0]

                if best_r == d_mod_q:
                    correct += 1
                    score_gaps.append(0)
                else:
                    # How far from top is the correct answer?
                    correct_rank = next(i for i, (r,_) in enumerate(ranked)
                                       if r == d_mod_q)
                    score_gaps.append(ranked[0][1] - scores[d_mod_q])

                total += 1

            accuracy = correct / total
            random_rate = 1.0 / q
            lift = accuracy / random_rate if random_rate > 0 else 0
            avg_gap = sum(score_gaps) / len(score_gaps) if score_gaps else 0

            verdict = "SIGNAL!" if lift > 1.5 else ("weak?" if lift > 1.2 else "random")

            print(f"{p_field:>7d} {q:>3d} {len(smooth):>5d} "
                  f"{correct:>3d}/{total:<3d} "
                  f"{accuracy:>7.1%} {random_rate:>6.1%} {lift:>5.2f}x "
                  f"{avg_gap:>7.1f} {verdict:>10s}")

            results.append({
                'p': p_field, 'q': q, 'accuracy': accuracy,
                'random': random_rate, 'lift': lift,
                'p_bits': p_field.bit_length()
            })

    # Scaling summary
    print()
    print("=" * 85)
    print("SCALING SUMMARY (Combined CRT + Type B + Doubling Chain)")
    print("=" * 85)

    q_groups = defaultdict(list)
    for r in results:
        q_groups[r['q']].append(r)

    for q in sorted(q_groups.keys()):
        qr = sorted(q_groups[q], key=lambda x: x['p'])
        if len(qr) < 2:
            continue
        print(f"\n  q={q}:")
        print(f"  {'bits':>5s} {'p':>7s} {'accuracy':>8s} {'lift':>6s}")
        for r in qr:
            print(f"  {r['p_bits']:>5d} {r['p']:>7d} "
                  f"{r['accuracy']:>7.1%} {r['lift']:>5.2f}x")

        # Trend
        if len(qr) >= 3:
            lifts = [r['lift'] for r in qr]
            first_third = sum(lifts[:len(lifts)//3]) / max(1, len(lifts)//3)
            last_third = sum(lifts[-len(lifts)//3:]) / max(1, len(lifts)//3)
            if last_third < first_third * 0.5:
                print(f"  → DECAYING ({first_third:.2f}x → {last_third:.2f}x)")
            elif last_third > first_third * 0.8:
                print(f"  → STABLE ({first_third:.2f}x → {last_third:.2f}x) ← CHECK THIS")
            else:
                print(f"  → WEAKENING ({first_third:.2f}x → {last_third:.2f}x)")

    # Final verdict
    print()
    large_signals = [r for r in results
                     if r['p'] > 1000 and r['lift'] > 1.5]
    if large_signals:
        print("★ COMBINED SIGNAL DETECTED AT SCALE:")
        for r in large_signals:
            print(f"  F_{r['p']}, q={r['q']}: "
                  f"{r['accuracy']:.1%} ({r['lift']:.2f}x)")
        print("\n  THIS NEEDS IMMEDIATE FOLLOW-UP AT 3+ MORE DECADES.")
    else:
        print("Combined CRT + Type B + doubling chain: no signal at scale.")
        print("The quantum phase estimation is doing something that the")
        print("classical analog genuinely cannot replicate.")


if __name__ == "__main__":
    print("COMBINED CRT + TYPE B + DOUBLING CHAIN SCALING TEST")
    print("The kitchen sink: everything we have, all at once.")
    print()
    run_combined_test()
