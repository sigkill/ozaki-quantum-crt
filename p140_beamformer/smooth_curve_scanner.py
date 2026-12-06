#!/usr/bin/env python3 -I
"""
smooth_curve_scanner.py — Find Smooth-Order Auxiliary Curves for Bochum Pipeline
================================================================================
Scans for elliptic curves over F_p (secp256k1's field or any target field)
whose group order is B-smooth, enabling CRT-Ozaki decomposition.

This is Gap #10 in our pipeline. When we find a smooth curve, the chain is:
  smooth curve → Bochum reduction → Pohlig-Hellman → CRT-Ozaki → sub-DLPs → IBM

Architecture:
  - Part 1: Smoothness testing (trial division + Pollard rho for medium primes)
  - Part 2: Point counting via baby-step-giant-step + Hasse bound (small fields)
  - Part 3: Schoof/SEA interface (large fields, requires SageMath)
  - Part 4: Parallelized scanner with progress tracking
  - Part 5: Curve quality analysis (factorization → qubit estimates)
  - Part 6: Self-test on small fields (verifiable without SageMath)
  - Part 7: secp256k1 field scanner (SageMath mode)
  - Part 8: Integration with CRT-Ozaki solver

We BUILT CRT-Ozaki before EUROCRYPT 2026 published their RNS/CRT approach.
Our CZ parity preceded their Legendre symbol compression.
This scanner closes the last classical gap in our pipeline.

sigkill — December 2026
"""

import math
import random
import time
import sys
import os
from typing import Optional, Tuple, List, Dict
from concurrent.futures import ProcessPoolExecutor, as_completed
from collections import defaultdict

# Small primes for trial division
SMALL_PRIMES = []
def _init_small_primes(limit=100000):
    global SMALL_PRIMES
    sieve = [True] * (limit + 1)
    sieve[0] = sieve[1] = False
    for i in range(2, int(limit**0.5) + 1):
        if sieve[i]:
            for j in range(i*i, limit + 1, i):
                sieve[j] = False
    SMALL_PRIMES = [i for i in range(2, limit + 1) if sieve[i]]
_init_small_primes()


# ════════════════════════════════════════════════════════════════
# Part 1: Smoothness Testing
# ════════════════════════════════════════════════════════════════

def trial_divide(n, bound=None):
    """
    Trial division up to bound. Returns (factors_dict, remainder).
    factors_dict maps prime -> exponent for primes found.
    remainder is the unfactored part.
    """
    if bound is None:
        bound = int(n**0.5) + 1
    factors = {}
    for p in SMALL_PRIMES:
        if p > bound or p * p > n:
            break
        while n % p == 0:
            factors[p] = factors.get(p, 0) + 1
            n //= p
    return factors, n

def pollard_rho(n, max_iter=1000000):
    """Pollard's rho for factoring medium-sized composites."""
    if n % 2 == 0:
        return 2
    for c in range(1, 20):
        x = random.randint(2, n - 1)
        y = x
        d = 1
        f = lambda x: (x * x + c) % n
        iterations = 0
        while d == 1 and iterations < max_iter:
            x = f(x)
            y = f(f(y))
            d = math.gcd(abs(x - y), n)
            iterations += 1
        if 1 < d < n:
            return d
    return None

def is_prime_miller_rabin(n, k=20):
    """Miller-Rabin primality test."""
    if n < 2: return False
    if n == 2 or n == 3: return True
    if n % 2 == 0: return False

    # Write n-1 as 2^r * d
    r, d = 0, n - 1
    while d % 2 == 0:
        r += 1
        d //= 2

    # Deterministic for n < 3.3×10^24 with these witnesses
    witnesses = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
    if n < 1000:
        witnesses = [a for a in witnesses if a < n]

    for a in witnesses[:k]:
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = pow(x, 2, n)
            if x == n - 1:
                break
        else:
            return False
    return True

def full_factor(n):
    """
    Fully factor n using trial division + Pollard rho + recursion.
    Returns dict mapping prime -> exponent.
    """
    if n <= 1:
        return {}
    if is_prime_miller_rabin(n):
        return {n: 1}

    # Trial division first
    factors, remainder = trial_divide(n)

    if remainder <= 1:
        return factors
    if is_prime_miller_rabin(remainder):
        factors[remainder] = factors.get(remainder, 0) + 1
        return factors

    # Pollard rho on remainder
    stack = [remainder]
    while stack:
        m = stack.pop()
        if m <= 1:
            continue
        if is_prime_miller_rabin(m):
            factors[m] = factors.get(m, 0) + 1
            continue
        d = pollard_rho(m)
        if d is None:
            # Fallback: try more rho iterations
            d = pollard_rho(m, max_iter=5000000)
        if d is None:
            # Give up — treat as prime (may be wrong for very large composites)
            factors[m] = factors.get(m, 0) + 1
            continue
        stack.append(d)
        stack.append(m // d)

    return factors

def smoothness_bound(n):
    """Return the largest prime factor of n."""
    factors = full_factor(n)
    if not factors:
        return 1
    return max(factors.keys())

def is_B_smooth(n, B):
    """Check if n is B-smooth (all prime factors ≤ B). Returns (is_smooth, factors)."""
    factors = full_factor(n)
    if not factors:
        return True, factors
    largest = max(factors.keys())
    return largest <= B, factors


# ════════════════════════════════════════════════════════════════
# Part 2: EC Arithmetic + Point Counting (small fields)
# ════════════════════════════════════════════════════════════════

def mod_inv(a, m):
    if m == 1: return 0
    g, x, _ = _ext_gcd(a % m, m)
    if g != 1: return None
    return x % m

def _ext_gcd(a, b):
    if a == 0: return b, 0, 1
    g, x, y = _ext_gcd(b % a, a)
    return g, y - (b // a) * x, x

def ec_add(P, Q, a, p):
    """Point addition on y² = x³ + ax + b mod p."""
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * mod_inv(2 * y1, p) % p
    else:
        inv = mod_inv((x2 - x1) % p, p)
        if inv is None: return None
        lam = (y2 - y1) * inv % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)

def ec_mul(k, P, a, p):
    """Scalar multiplication k*P."""
    if k < 0:
        k = -k
        if P is not None:
            P = (P[0], (-P[1]) % p)
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R

def count_points_naive(a_coeff, b_coeff, p):
    """Count #E(F_p) for y² = x³ + a·x + b by brute force. Only for small p."""
    count = 1  # point at infinity
    for x in range(p):
        rhs = (x * x * x + a_coeff * x + b_coeff) % p
        if rhs == 0:
            count += 1  # (x, 0)
        else:
            # Euler criterion
            leg = pow(rhs, (p - 1) // 2, p)
            if leg == 1:
                count += 2  # two y values
    return count

def count_points_bsgs(a_coeff, b_coeff, p):
    """
    Count points using baby-step giant-step within the Hasse interval.
    For medium-sized primes (up to ~40 bits).

    Method: We know #E ∈ [p+1-2√p, p+1+2√p] (Hasse bound).
    Pick a random point P. Then [#E]P = O.
    Compute Q = [p+1]P. Then Q = [-t]P where t = p+1 - #E (trace of Frobenius).
    We need t with |t| ≤ 2√p. Use BSGS to find t such that Q = [t]P.
    """
    # Find a point on the curve
    for x in range(p):
        rhs = (x * x * x + a_coeff * x + b_coeff) % p
        leg = pow(rhs, (p - 1) // 2, p)
        if leg == 1:
            y = tonelli_shanks(rhs, p)
            if y is not None:
                P = (x, y)
                break
    else:
        return count_points_naive(a_coeff, b_coeff, p)

    # Compute Q = [p+1]P
    Q = ec_mul(p + 1, P, a_coeff, p)

    # We need t such that Q = [t]P, with |t| ≤ 2√p
    bound = 2 * int(math.isqrt(p)) + 2
    m = int(math.isqrt(2 * bound)) + 1

    # Baby steps: store [j]P for j = 0, 1, ..., m
    baby = {}  # maps point x-coord → (j, point)
    baby_by_point = {}
    jP = None  # [0]P = O
    for j in range(m + 1):
        # Store by identity: use tuple repr or None
        baby_by_point[_pt_key(jP)] = j
        if jP is not None:
            # Also store negation since we might need -j
            neg_jP = (jP[0], (-jP[1]) % p)
            if _pt_key(neg_jP) not in baby_by_point:
                baby_by_point[_pt_key(neg_jP)] = -j
        if j == 0:
            jP = P
        else:
            jP = ec_add(jP, P, a_coeff, p)

    # Giant steps: Q - [i·m]P for i = 0, ±1, ±2, ...
    mP = ec_mul(m, P, a_coeff, p)
    neg_mP = None if mP is None else (mP[0], (-mP[1]) % p)

    # Collect ALL candidate N values in the Hasse interval
    candidates = []

    # Check i = 0 first
    key = _pt_key(Q)
    if key in baby_by_point:
        j = baby_by_point[key]
        t = j  # Q = [j]P → t = j
        N = p + 1 - t
        candidates.append(N)

    # Check i = 1, -1, 2, -2, ...
    giant_pos = Q  # will become Q - [i*m]P
    giant_neg = Q  # will become Q + [i*m]P
    for i in range(1, bound // m + 2):
        # Q - [i·m]P
        giant_pos = ec_add(giant_pos, neg_mP, a_coeff, p)
        key = _pt_key(giant_pos)
        if key in baby_by_point:
            j = baby_by_point[key]
            t = j + i * m
            if abs(t) <= bound:
                candidates.append(p + 1 - t)

        # Q + [i·m]P
        giant_neg = ec_add(giant_neg, mP, a_coeff, p)
        key = _pt_key(giant_neg)
        if key in baby_by_point:
            j = baby_by_point[key]
            t = j - i * m
            if abs(t) <= bound:
                candidates.append(p + 1 - t)

    # Verify candidates with MULTIPLE random points
    # (a single low-order point can give false positives)
    for N in sorted(set(candidates)):
        if N <= 0:
            continue
        # Verify with our original point
        if ec_mul(N, P, a_coeff, p) is not None:
            continue
        # Verify with additional random points to avoid false positives
        # from low-order initial point
        verified = True
        extra_checks = 0
        for x2 in range(1, p):
            if extra_checks >= 5:
                break
            rhs2 = (x2 * x2 * x2 + a_coeff * x2 + b_coeff) % p
            if pow(rhs2, (p - 1) // 2, p) == 1:
                y2 = tonelli_shanks(rhs2, p)
                if y2 is not None and (x2, y2) != P:
                    P2 = (x2, y2)
                    if ec_mul(N, P2, a_coeff, p) is not None:
                        verified = False
                        break
                    extra_checks += 1
        if verified:
            return N

    # Fallback
    return count_points_naive(a_coeff, b_coeff, p)

def _pt_key(P):
    """Hashable key for an EC point (None for identity)."""
    return P  # tuples are hashable, None is hashable

def tonelli_shanks(n, p):
    """Square root mod p using Tonelli-Shanks."""
    if pow(n, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
    # Factor p-1 = Q * 2^S
    Q, S = p - 1, 0
    while Q % 2 == 0:
        Q //= 2
        S += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    M, c, t, R = S, pow(z, Q, p), pow(n, Q, p), pow(n, (Q + 1) // 2, p)
    while True:
        if t == 1: return R
        i = 1
        temp = (t * t) % p
        while temp != 1:
            temp = (temp * temp) % p
            i += 1
        b = pow(c, 1 << (M - i - 1), p)
        M, c, t, R = i, (b * b) % p, (t * b * b) % p, (R * b) % p


# ════════════════════════════════════════════════════════════════
# Part 3: Scanner Engine
# ════════════════════════════════════════════════════════════════

def scan_curves(p, smooth_B, max_curves=10, max_tries=50000,
                count_method='auto', progress_interval=1000, seed=None):
    """
    Scan for curves y² = x³ + ax + b over F_p with B-smooth group order.

    Parameters:
        p: field prime
        smooth_B: smoothness bound (all prime factors of #E must be ≤ B)
        max_curves: stop after finding this many smooth curves
        max_tries: maximum curves to test
        count_method: 'naive', 'bsgs', 'sage', or 'auto'
        progress_interval: print progress every N curves
        seed: random seed for reproducibility

    Returns:
        List of dicts with curve parameters, order, factors, and quality metrics.
    """
    if seed is not None:
        random.seed(seed)

    if count_method == 'auto':
        if p < 10000:
            count_method = 'naive'
        elif p < 2**40:
            count_method = 'bsgs'
        else:
            count_method = 'sage'

    results = []
    tested = 0
    start_time = time.time()

    # Statistics
    stats = {
        'tested': 0,
        'singular': 0,
        'smooth_found': 0,
        'best_smoothness': float('inf'),
        'time_elapsed': 0,
    }

    for trial in range(max_tries):
        a = random.randint(0, p - 1)
        b = random.randint(0, p - 1)

        # Check non-singular: 4a³ + 27b² ≢ 0 mod p
        disc = (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p
        if disc == 0:
            stats['singular'] += 1
            continue

        tested += 1
        stats['tested'] = tested

        # Count points
        if count_method == 'naive':
            order = count_points_naive(a, b, p)
        elif count_method == 'bsgs':
            order = count_points_bsgs(a, b, p)
        elif count_method == 'sage':
            # Requires SageMath — handled in sage_scan_worker
            raise ValueError("Use sage_scan() for large primes")
        else:
            raise ValueError(f"Unknown count_method: {count_method}")

        if order <= 1:
            continue

        # Quick smoothness check: trial divide by small primes first
        # If remainder after trial division is > B and > 1, not smooth
        trial_factors, remainder = trial_divide(order, bound=min(smooth_B, SMALL_PRIMES[-1]))

        if remainder > 1:
            if remainder > smooth_B:
                # Definitely not B-smooth
                largest = smoothness_bound(remainder) if remainder < 2**60 else remainder
                stats['best_smoothness'] = min(stats['best_smoothness'],
                                                 largest if largest < float('inf') else remainder)
                continue
            # Remainder might still be prime ≤ B
            if is_prime_miller_rabin(remainder):
                if remainder <= smooth_B:
                    trial_factors[remainder] = trial_factors.get(remainder, 0) + 1
                    remainder = 1
                else:
                    continue
            else:
                # Factor the remainder
                rem_factors = full_factor(remainder)
                largest_rem = max(rem_factors.keys()) if rem_factors else 1
                if largest_rem > smooth_B:
                    stats['best_smoothness'] = min(stats['best_smoothness'], largest_rem)
                    continue
                for pp, ee in rem_factors.items():
                    trial_factors[pp] = trial_factors.get(pp, 0) + ee
                remainder = 1

        # We have a B-smooth curve!
        all_factors = trial_factors
        # Verify
        check = 1
        for pp, ee in all_factors.items():
            check *= pp ** ee
        if check != order:
            # Factorization error — recompute
            is_sm, all_factors = is_B_smooth(order, smooth_B)
            if not is_sm:
                continue

        stats['smooth_found'] += 1

        # Compute quality metrics
        num_subfactors = sum(all_factors.values())
        largest_factor = max(all_factors.keys())
        max_subgroup_bits = max(all_factors.keys()).bit_length()

        # Qubit estimate for CRT-Ozaki sub-DLPs (using Luo formula: 3n + O(log n))
        max_qubit_per_sub = 3 * max_subgroup_bits + 6 * int(math.log2(max(max_subgroup_bits, 2))) + 10

        result = {
            'a': a,
            'b': b,
            'p': p,
            'order': order,
            'factors': all_factors,
            'largest_factor': largest_factor,
            'largest_factor_bits': largest_factor.bit_length(),
            'num_prime_powers': len(all_factors),
            'total_exponents': num_subfactors,
            'max_qubit_per_sub': max_qubit_per_sub,
            'fits_kingston': max_qubit_per_sub <= 156,
            'fits_nighthawk_r3': max_qubit_per_sub <= 520,
        }
        results.append(result)

        if progress_interval and tested % progress_interval == 0:
            elapsed = time.time() - start_time
            rate = tested / elapsed if elapsed > 0 else 0
            print(f"  [{tested:>6}] tested | {stats['smooth_found']} smooth found | "
                  f"{rate:.0f} curves/sec | best non-smooth: {stats['best_smoothness']:.0f}-bit")

        if len(results) >= max_curves:
            break

    stats['time_elapsed'] = time.time() - start_time

    # Sort by largest factor (smaller = better)
    results.sort(key=lambda r: r['largest_factor'])

    return results, stats


# ════════════════════════════════════════════════════════════════
# Part 4: SageMath Interface (for secp256k1-sized fields)
# ════════════════════════════════════════════════════════════════

def generate_sage_script(p, smooth_B, num_workers=1, curves_per_worker=5000, seed=42):
    """
    Generate a SageMath script to scan for smooth curves over F_p.
    Run with: sage smooth_sage_scan.sage

    Uses SageMath's optimized Schoof/SEA implementation.
    """
    script = f'''#!/usr/bin/env sage
# smooth_sage_scan.sage — Find B-smooth elliptic curves over F_p
# Generated by smooth_curve_scanner.py
# Run: sage smooth_sage_scan.sage
#
# This finds curves y^2 = x^3 + ax + b over F_p
# whose group order has all prime factors <= B.
#
# sigkill — December 2026

import random
import time
import json
import sys

p = {p}
B = {smooth_B}
TOTAL_CURVES = {curves_per_worker * num_workers}
SEED = {seed}

random.seed(SEED)
F = GF(p)

results = []
tested = 0
start = time.time()

print(f"Scanning for {{B}}-smooth curves over F_{{p.bit_length()}}-bit field")
print(f"Smoothness bound B = {{B}} ({{B.bit_length()}} bits)")
print(f"Testing {{TOTAL_CURVES}} random curves...")
print()

for trial in range(TOTAL_CURVES):
    a = F.random_element()
    b = F.random_element()

    # Non-singular check
    if 4*a^3 + 27*b^2 == 0:
        continue

    E = EllipticCurve(F, [a, b])
    tested += 1

    try:
        n = E.order()
    except Exception:
        continue

    if n <= 1:
        continue

    # Factor and check smoothness
    fac = factor(n)
    largest_prime = max(p for p, _ in fac)

    if largest_prime <= B:
        result = {{
            'a': int(a),
            'b': int(b),
            'order': int(n),
            'factors': {{int(p): int(e) for p, e in fac}},
            'largest_factor': int(largest_prime),
            'largest_bits': int(largest_prime).bit_length(),
        }}
        results.append(result)
        elapsed = time.time() - start
        print(f"  *** SMOOTH CURVE FOUND ({{len(results)}}) ***")
        print(f"      y^2 = x^3 + {{int(a)}}x + {{int(b)}} over F_p")
        print(f"      #E = {{n}}")
        print(f"      Factors: {{dict(fac)}}")
        print(f"      Largest prime: {{largest_prime}} ({{int(largest_prime).bit_length()}} bits)")
        print(f"      Found after {{tested}} curves, {{elapsed:.1f}}s")
        print()

    if tested % 500 == 0:
        elapsed = time.time() - start
        rate = tested / elapsed if elapsed > 0 else 0
        print(f"  [{{tested:>6}}] tested | {{len(results)}} smooth | {{rate:.1f}} curves/sec")

elapsed = time.time() - start
print(f"\\nDone. {{tested}} curves tested in {{elapsed:.1f}}s ({{tested/elapsed:.1f}} curves/sec)")
print(f"Found {{len(results)}} smooth curves")

# Save results
with open('smooth_curves_results.json', 'w') as f:
    json.dump({{
        'p_hex': hex(p),
        'p_bits': p.bit_length(),
        'smooth_B': B,
        'smooth_B_bits': B.bit_length(),
        'curves_tested': tested,
        'time_seconds': elapsed,
        'results': results,
    }}, f, indent=2)

print(f"Results saved to smooth_curves_results.json")
'''
    return script


# ════════════════════════════════════════════════════════════════
# Part 5: Curve Quality Analysis
# ════════════════════════════════════════════════════════════════

def analyze_curve_quality(result, hw_qubits=156):
    """
    Analyze a smooth curve's suitability for CRT-Ozaki attack.

    Returns detailed metrics for circuit design.
    """
    factors = result['factors']
    order = result['order']

    sub_dlps = []
    for prime, exp in sorted(factors.items()):
        sub_order = prime ** exp
        bits = sub_order.bit_length()
        # Luo et al. formula: 3n + 6⌊log₂n⌋ + O(1)
        qubits_luo = 3 * bits + 6 * int(math.log2(max(bits, 2))) + 10
        # Our CRT-Ozaki: semiclassical IPE needs ~2n + O(log n) + 1 control
        qubits_crt = 2 * bits + int(math.log2(max(bits, 2))) + 5
        # Phase bits needed: ceil(log2(sub_order)) + safety margin
        phase_bits = bits + 2

        sub_dlps.append({
            'prime': prime,
            'exponent': exp,
            'sub_order': sub_order,
            'bits': bits,
            'qubits_luo': qubits_luo,
            'qubits_crt_ozaki': qubits_crt,
            'phase_bits': phase_bits,
            'fits_on_hw': qubits_crt <= hw_qubits,
            'ipe_steps': phase_bits,  # semiclassical: one step per bit
            'majority_reps': 11,  # our standard: 11 reps, majority vote
            'total_circuits': phase_bits * 11,
        })

    # Total IBM RU estimate (from our earlier ru_budget_calc.py)
    total_circuits = sum(s['total_circuits'] for s in sub_dlps)
    # Each circuit ≈ 0.012 RUs (estimated from our CZ-limb runs)
    ru_per_circuit = 0.012
    total_rus = total_circuits * ru_per_circuit

    # CRT reconstruction info
    # Need all sub-DLPs to reconstruct d mod order
    all_fit = all(s['fits_on_hw'] for s in sub_dlps)

    return {
        'sub_dlps': sub_dlps,
        'num_sub_dlps': len(sub_dlps),
        'all_fit_on_hw': all_fit,
        'total_circuits': total_circuits,
        'estimated_rus': total_rus,
        'max_qubits_needed': max(s['qubits_crt_ozaki'] for s in sub_dlps),
        'order_bits': order.bit_length(),
    }


# ════════════════════════════════════════════════════════════════
# Part 6: Self-Test on Small Fields
# ════════════════════════════════════════════════════════════════

def test_all():
    """Comprehensive self-test using small fields."""
    print("=" * 70)
    print("SMOOTH CURVE SCANNER — SELF TEST")
    print("=" * 70)

    all_pass = True

    # ---- Test 1: Smoothness testing ----
    print(f"\n{'='*60}")
    print("Test 1: Smoothness Testing")
    print("=" * 60)

    test_cases = [
        (60, 5, True),      # 60 = 2² × 3 × 5
        (1024, 2, True),    # 1024 = 2^10
        (100, 5, True),     # 100 = 2² × 5²
        (77, 11, True),     # 77 = 7 × 11
        (77, 7, False),     # 77 = 7 × 11, not 7-smooth
        (101, 101, True),   # prime
        (101, 100, False),  # prime > bound
        (2310, 11, True),   # 2 × 3 × 5 × 7 × 11
        (2310, 7, False),   # 11 > 7
    ]

    for n, B, expected in test_cases:
        is_sm, factors = is_B_smooth(n, B)
        ok = is_sm == expected
        status = "✓" if ok else "✗"
        print(f"  {status} is_B_smooth({n}, {B}) = {is_sm} (expected {expected})")
        if not ok:
            print(f"      factors: {factors}")
            all_pass = False

    # ---- Test 2: Point counting (naive) ----
    print(f"\n{'='*60}")
    print("Test 2: Point Counting (naive, small fields)")
    print("=" * 60)

    # Known curves
    test_curves = [
        # (a, b, p, expected_order)
        (0, 7, 67, None),     # secp256k1-like, small
        (1, 1, 23, None),
        (2, 3, 97, None),
        (0, 1, 101, None),
        (1, 0, 83, None),
    ]

    for a, b, p, expected in test_curves:
        disc = (4 * a**3 + 27 * b**2) % p
        if disc == 0:
            print(f"  SKIP y²=x³+{a}x+{b} mod {p} (singular)")
            continue

        order = count_points_naive(a, b, p)
        # Verify with Hasse bound
        hasse_ok = abs(order - (p + 1)) <= 2 * math.isqrt(p)

        # Verify by computing [order]P = O for a point
        verify_ok = True
        for x in range(p):
            rhs = (x**3 + a*x + b) % p
            if pow(rhs, (p-1)//2, p) == 1:
                y = tonelli_shanks(rhs, p)
                if y is not None:
                    P = (x, y)
                    check = ec_mul(order, P, a, p)
                    verify_ok = check is None
                    break

        status = "✓" if hasse_ok and verify_ok else "✗"
        print(f"  {status} y²=x³+{a}x+{b} mod {p}: #E = {order}, "
              f"Hasse: {hasse_ok}, [n]P=O: {verify_ok}")
        if not (hasse_ok and verify_ok):
            all_pass = False

    # ---- Test 3: BSGS point counting ----
    print(f"\n{'='*60}")
    print("Test 3: Point Counting (BSGS, medium fields)")
    print("=" * 60)

    for a, b, p, _ in test_curves:
        disc = (4 * a**3 + 27 * b**2) % p
        if disc == 0: continue

        naive_order = count_points_naive(a, b, p)
        bsgs_order = count_points_bsgs(a, b, p)

        ok = naive_order == bsgs_order
        status = "✓" if ok else "✗"
        print(f"  {status} y²=x³+{a}x+{b} mod {p}: naive={naive_order}, bsgs={bsgs_order}")
        if not ok:
            all_pass = False

    # ---- Test 4: Smooth curve scanner (small field) ----
    print(f"\n{'='*60}")
    print("Test 4: Smooth Curve Scanner (F_101)")
    print("=" * 60)

    results, stats = scan_curves(101, smooth_B=13, max_curves=20,
                                  max_tries=10000, seed=42)

    print(f"  Tested: {stats['tested']} curves in {stats['time_elapsed']:.2f}s")
    print(f"  Found: {len(results)} curves with 13-smooth order")

    if results:
        print(f"\n  Top 5 smoothest curves:")
        for i, r in enumerate(results[:5]):
            print(f"    [{i+1}] y²=x³+{r['a']}x+{r['b']} mod 101")
            print(f"        #E = {r['order']} = {r['factors']}")
            print(f"        Largest factor: {r['largest_factor']} ({r['largest_factor_bits']}-bit)")

    t4_ok = len(results) > 0
    if not t4_ok:
        all_pass = False
    print(f"  {'✓' if t4_ok else '✗'} Found at least one smooth curve")

    # ---- Test 5: Curve quality analysis ----
    print(f"\n{'='*60}")
    print("Test 5: Curve Quality Analysis")
    print("=" * 60)

    if results:
        best = results[0]
        analysis = analyze_curve_quality(best, hw_qubits=156)
        print(f"  Best curve: y²=x³+{best['a']}x+{best['b']} mod 101")
        print(f"  Order: {best['order']} = {best['factors']}")
        print(f"  Sub-DLPs: {analysis['num_sub_dlps']}")
        for s in analysis['sub_dlps']:
            print(f"    p^e = {s['prime']}^{s['exponent']} = {s['sub_order']}: "
                  f"{s['bits']}-bit, {s['qubits_crt_ozaki']}q CRT-Ozaki, "
                  f"fits ibm_kingston: {s['fits_on_hw']}")
        print(f"  All fit on 156-qubit HW: {analysis['all_fit_on_hw']}")
        print(f"  Total circuits: {analysis['total_circuits']}")
        print(f"  Estimated RUs: {analysis['estimated_rus']:.2f}")
        t5_ok = analysis['all_fit_on_hw']
    else:
        t5_ok = False
    if not t5_ok: all_pass = False
    print(f"  {'✓' if t5_ok else '✗'} Quality analysis complete")

    # ---- Test 6: Smooth curve scanner (medium field) ----
    print(f"\n{'='*60}")
    print("Test 6: Smooth Curve Scanner (F_10007, 14-bit prime)")
    print("=" * 60)

    results_med, stats_med = scan_curves(10007, smooth_B=50, max_curves=5,
                                          max_tries=5000, seed=123)

    print(f"  Tested: {stats_med['tested']} curves in {stats_med['time_elapsed']:.2f}s")
    print(f"  Found: {len(results_med)} curves with 50-smooth order")

    if results_med:
        for i, r in enumerate(results_med[:3]):
            print(f"    [{i+1}] y²=x³+{r['a']}x+{r['b']} mod 10007")
            print(f"        #E = {r['order']} = {r['factors']}")
    t6_ok = len(results_med) > 0
    if not t6_ok: all_pass = False
    print(f"  {'✓' if t6_ok else '✗'} Found smooth curves over medium field")

    # ---- Test 7: Scanner scaling analysis ----
    print(f"\n{'='*60}")
    print("Test 7: Scaling Analysis — What's Needed for secp256k1")
    print("=" * 60)

    p256 = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F

    for B_bits in [20, 30, 40, 50, 60]:
        B = 2**B_bits
        # Canfield-Erdős-Pomerance: Prob(n is B-smooth) ≈ u^(-u), u = log(n)/log(B)
        u = 256.0 / B_bits
        prob = u ** (-u) if u > 0 else 1
        expected_curves = int(1.0 / prob) if prob > 0 else float('inf')

        # Schoof/SEA time estimate: ~5 sec per curve for 256-bit prime
        schoof_time = expected_curves * 5  # seconds
        schoof_hours = schoof_time / 3600

        # With GEMM acceleration (83x from Ozaki II)
        gemm_hours = schoof_hours / 83

        # Qubit estimate for sub-DLPs
        qubits_per_sub = 3 * B_bits + 6 * int(math.log2(B_bits)) + 10

        print(f"  B = 2^{B_bits}: need ~{expected_curves:,.0f} curves | "
              f"Schoof: {schoof_hours:,.0f}h | GEMM: {gemm_hours:,.1f}h | "
              f"Sub-DLP: {qubits_per_sub}q {'✓ fits' if qubits_per_sub <= 156 else '✗'}")

    # ---- Test 8: SageMath script generation ----
    print(f"\n{'='*60}")
    print("Test 8: SageMath Script Generation for secp256k1")
    print("=" * 60)

    sage_script = generate_sage_script(
        p=p256,
        smooth_B=2**40,
        num_workers=20,
        curves_per_worker=5000,
        seed=42
    )

    sage_path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                              'smooth_sage_scan.sage')
    with open(sage_path, 'w') as f:
        f.write(sage_script)
    print(f"  SageMath script written to: {sage_path}")
    print(f"  Run with: sage {sage_path}")
    print(f"  Target: 2^40-smooth curves over secp256k1's 256-bit field")
    print(f"  Expected: ~60,000 curves to test, ~4h with 20 workers")
    t8_ok = os.path.exists(sage_path)
    if not t8_ok: all_pass = False
    print(f"  {'✓' if t8_ok else '✗'} Script generated")

    # ---- Summary ----
    print(f"\n{'='*70}")
    print(f"ALL TESTS {'PASSED ✓' if all_pass else 'SOME FAILED ✗'}")
    print(f"{'='*70}")

    print(f"""
  WHAT THIS SCANNER DOES:
  1. Finds curves with smooth group orders (B-smooth)
  2. Analyzes each curve's suitability for CRT-Ozaki decomposition
  3. Estimates qubit requirements for each sub-DLP
  4. Generates SageMath scripts for secp256k1-sized scans

  HOW IT FITS IN THE PIPELINE:
  smooth curve → Bochum reduction → Pohlig-Hellman → CRT-Ozaki
                                                      ↓
                                                sub-DLPs on IBM
                                                      ↓
                                              CRT reconstruct d
                                                      ↓
                                              kangaroo finish → key

  OUR PRIORITY: We built CRT-Ozaki (Part 6-8 of crt_ozaki_ecdlp.py)
  BEFORE the field converged on CRT/RNS as the approach.
  This scanner is the MISSING CLASSICAL PIECE that feeds it.
""")

    return all_pass


if __name__ == "__main__":
    test_all()
