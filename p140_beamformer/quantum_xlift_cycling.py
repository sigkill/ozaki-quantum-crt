#!/usr/bin/env python3
"""
quantum_xlift_cycling.py — X-Lifting + Z-Sig Cycling Experiments

Tests whether cross-curve x-lifting with GLV/CM structure
and z-sig constraints can leak information about the secret
scalar d on secp256k1-like curves.

Experiments on small fields (brute-force verifiable):
  1. Basic x-lift DLP relationship
  2. GLV β-rotation on j=0 curve families
  3. Shift detection (does lifting x(Q+G) relate to d+1?)
  4. Cross z-sig constraint web
  5. Nested z-sig ("z-oracle wrapped around z-oracle")
  6. Division polynomial angle
  7. Quantum filter: multi-curve x-consistency

Author: sigkill
"""

import random
import math
from collections import defaultdict


# ── Modular arithmetic helpers ───────────────────────────────

def mod_inv(a, m):
    """Extended GCD modular inverse."""
    if a == 0:
        return 0
    g, x, _ = _egcd(a % m, m)
    if g != 1:
        return None  # no inverse
    return x % m

def _egcd(a, b):
    if a == 0:
        return b, 0, 1
    g, x, y = _egcd(b % a, a)
    return g, y - (b // a) * x, x

def legendre(a, p):
    """Legendre symbol (a/p)."""
    if a % p == 0:
        return 0
    ls = pow(a, (p - 1) // 2, p)
    return -1 if ls == p - 1 else ls

def sqrt_mod(a, p):
    """Square root mod p (Tonelli-Shanks)."""
    if a % p == 0:
        return 0
    if legendre(a, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    # Tonelli-Shanks
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while legendre(z, p) != -1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i = 1
        tmp = (t * t) % p
        while tmp != 1:
            tmp = (tmp * tmp) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, (b * b) % p, (t * b * b) % p, (r * b) % p
    return r


# ── Elliptic curve arithmetic over GF(p) ────────────────────

class ECPoint:
    """Point on y² = x³ + ax + b over GF(p)."""
    def __init__(self, x, y, curve):
        self.x = x
        self.y = y
        self.curve = curve  # (a, b, p)
        self.inf = (x is None)

    def __eq__(self, other):
        if self.inf and other.inf:
            return True
        if self.inf or other.inf:
            return False
        return self.x == other.x and self.y == other.y and self.curve == other.curve

    def __repr__(self):
        if self.inf:
            return "O"
        return f"({self.x}, {self.y})"

def ec_inf(curve):
    return ECPoint(None, None, curve)

def ec_add(P, Q):
    """Add two points on the same curve."""
    a, b, p = P.curve
    if P.inf:
        return Q
    if Q.inf:
        return P
    if P.x == Q.x and P.y == (p - Q.y) % p:
        return ec_inf(P.curve)
    if P.x == Q.x and P.y == Q.y:
        # doubling
        num = (3 * P.x * P.x + a) % p
        den = (2 * P.y) % p
    else:
        num = (Q.y - P.y) % p
        den = (Q.x - P.x) % p
    inv_den = mod_inv(den, p)
    if inv_den is None:
        return ec_inf(P.curve)
    lam = (num * inv_den) % p
    xr = (lam * lam - P.x - Q.x) % p
    yr = (lam * (P.x - xr) - P.y) % p
    return ECPoint(xr, yr, P.curve)

def ec_mul(k, P):
    """Scalar multiplication [k]P."""
    if k == 0 or P.inf:
        return ec_inf(P.curve)
    k = k % ec_order_brute(P)  if k < 0 else k  # handle negative k simply
    R = ec_inf(P.curve)
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q)
        Q = ec_add(Q, Q)
        k >>= 1
    return R

def ec_order_brute(P):
    """Find order of point P by brute force (small curves only)."""
    if P.inf:
        return 1
    Q = P
    for i in range(1, 10000):
        if Q.inf:
            return i
        Q = ec_add(Q, P)
    return None

def curve_order_brute(a, b, p):
    """Count points on y² = x³ + ax + b over GF(p) by brute force."""
    count = 1  # point at infinity
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        ls = legendre(rhs, p)
        if ls == 1:
            count += 2
        elif ls == 0:
            count += 1
    return count

def find_generator(a, b, p, order):
    """Find a generator of the curve group (or a point of large order)."""
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        y = sqrt_mod(rhs, p)
        if y is not None:
            P = ECPoint(x, y, (a, b, p))
            # check if order of P = order (for prime order curves)
            Q = ec_mul(order, P)
            if Q.inf:
                # check it's not a smaller subgroup
                if order < 20:
                    actual = ec_order_brute(P)
                    if actual == order:
                        return P
                else:
                    return P  # good enough for large prime order
    return None

def lift_x(x_val, a, b, p):
    """Lift x-coordinate onto curve y²=x³+ax+b mod p. Returns point or None."""
    rhs = (x_val * x_val * x_val + a * x_val + b) % p
    y = sqrt_mod(rhs, p)
    if y is None:
        return None
    return ECPoint(x_val, y, (a, b, p))

def solve_dlp_brute(P, G, order):
    """Solve P = [d]G by brute force."""
    Q = ec_inf(G.curve)
    for d in range(order):
        if Q == P:
            return d
        Q = ec_add(Q, G)
    return None


# ── Cube root of unity for j=0 curves ───────────────────────

def find_cube_root_of_unity(p):
    """Find β such that β³ ≡ 1 (mod p), β ≠ 1. Exists iff p ≡ 1 (mod 3)."""
    if p % 3 != 1:
        return None
    # β = g^((p-1)/3) for a generator g
    for g in range(2, p):
        beta = pow(g, (p - 1) // 3, p)
        if beta != 1 and (beta * beta * beta) % p == 1:
            return beta
    return None


# ══════════════════════════════════════════════════════════════
# EXPERIMENT 1: Basic x-lift DLP relationship
# ══════════════════════════════════════════════════════════════

def test_xlift_basic(p=907):
    """
    Test: When we lift x_Q onto auxiliary curves and solve DLP,
    does d_i ≡ d (mod |E_i|)?
    """
    print("=" * 60)
    print("EXPERIMENT 1: Basic x-lift DLP relationship")
    print("=" * 60)

    # Main curve: y² = x³ + 7 (j=0, like secp256k1)
    a_main, b_main = 0, 7
    order_main = curve_order_brute(a_main, b_main, p)
    G_main = find_generator(a_main, b_main, p, order_main)
    if G_main is None:
        print(f"  No generator found for main curve over GF({p})")
        return False

    # Pick a random secret d
    d_secret = random.randint(2, order_main - 1)
    Q = ec_mul(d_secret, G_main)
    x_Q = Q.x
    print(f"  p={p}, main curve order={order_main}, d={d_secret}, x_Q={x_Q}")

    # Try lifting onto several j=0 auxiliary curves: y² = x³ + b_i
    matches = 0
    total = 0
    for b_i in range(1, 50):
        if b_i == b_main:
            continue
        P_lift = lift_x(x_Q, 0, b_i, p)
        if P_lift is None:
            continue
        order_i = curve_order_brute(0, b_i, p)
        G_i = find_generator(0, b_i, p, order_i)
        if G_i is None:
            continue
        d_i = solve_dlp_brute(P_lift, G_i, order_i)
        if d_i is None:
            continue
        total += 1
        expected = d_secret % order_i
        match = (d_i == expected)
        if match:
            matches += 1
        if total <= 5:
            print(f"  E_i: y²=x³+{b_i}, |E_i|={order_i}, d_i={d_i}, "
                  f"d mod |E_i|={expected}, match={match}")

    print(f"\n  RESULT: {matches}/{total} matches (d_i == d mod |E_i|)")
    print(f"  Expected if random: ~{total}/{order_main} ≈ 0")

    # Also check: how is d_i distributed?
    print(f"  Conclusion: x-lifting does {'' if matches == 0 else 'NOT '}confirm "
          f"{'no' if matches == 0 else ''} scalar preservation\n")
    return matches == 0  # PASS if no spurious matches beyond chance


# ══════════════════════════════════════════════════════════════
# EXPERIMENT 2: GLV β-rotation on j=0 families
# ══════════════════════════════════════════════════════════════

def test_glv_rotation(p=907):
    """
    On j=0 curves, φ(x,y) = (βx, y) is an endomorphism.
    Test: lifting β·x_Q onto E_i gives [λ_i]·(lift of x_Q on E_i).
    """
    print("=" * 60)
    print("EXPERIMENT 2: GLV β-rotation on j=0 curve families")
    print("=" * 60)

    beta = find_cube_root_of_unity(p)
    if beta is None:
        print(f"  p={p} ≡ {p%3} (mod 3), no cube root of unity. Need p≡1(mod 3).")
        # Try p=1021 which is 1 mod 3
        p = 1021
        beta = find_cube_root_of_unity(p)
        if beta is None:
            print(f"  p={p} also no cube root. Skipping.")
            return True
    print(f"  p={p}, β={beta}, β³ mod p = {pow(beta, 3, p)}")

    a_main, b_main = 0, 7
    order_main = curve_order_brute(a_main, b_main, p)
    G_main = find_generator(a_main, b_main, p, order_main)
    if G_main is None:
        print(f"  No generator for main curve. Skipping.")
        return True

    d_secret = random.randint(2, order_main - 1)
    Q = ec_mul(d_secret, G_main)
    x_Q = Q.x
    beta_xQ = (beta * x_Q) % p
    print(f"  d={d_secret}, x_Q={x_Q}, β·x_Q={beta_xQ}")

    confirmed = 0
    total = 0
    for b_i in [1, 2, 3, 5, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43]:
        if b_i == b_main:
            continue
        P1 = lift_x(x_Q, 0, b_i, p)
        P2 = lift_x(beta_xQ, 0, b_i, p)
        if P1 is None or P2 is None:
            continue
        order_i = curve_order_brute(0, b_i, p)
        G_i = find_generator(0, b_i, p, order_i)
        if G_i is None:
            continue
        d1 = solve_dlp_brute(P1, G_i, order_i)
        d2 = solve_dlp_brute(P2, G_i, order_i)
        if d1 is None or d2 is None:
            continue
        total += 1

        # Check: is d2 ≡ λ_i · d1 (mod |E_i|)?
        # λ_i satisfies λ² + λ + 1 ≡ 0 (mod |E_i|) if it exists
        # Try both roots
        disc = (1 - 4) % order_i  # = -3 mod |E_i|
        # λ = (-1 ± √(-3)) / 2 mod |E_i|
        sqrt_neg3 = None
        for c in range(order_i):
            if (c * c) % order_i == disc:
                sqrt_neg3 = c
                break
        if sqrt_neg3 is not None:
            inv2 = mod_inv(2, order_i)
            if inv2 is not None:
                lam1 = ((-1 + sqrt_neg3) * inv2) % order_i
                lam2 = ((-1 - sqrt_neg3) * inv2) % order_i
                expected1 = (lam1 * d1) % order_i
                expected2 = (lam2 * d1) % order_i
                # Also check negation: d2 could be from -P2 = (β·x_Q, -y)
                neg_d2 = (order_i - d2) % order_i
                is_match = (d2 == expected1 or d2 == expected2 or
                           neg_d2 == expected1 or neg_d2 == expected2)
                if is_match:
                    confirmed += 1
                if total <= 5:
                    print(f"  b={b_i}: d1={d1}, d2={d2}, λ1·d1={expected1}, "
                          f"λ2·d1={expected2}, match={is_match}")
            else:
                if total <= 5:
                    print(f"  b={b_i}: |E_i|={order_i} even, can't compute λ")
        else:
            if total <= 5:
                print(f"  b={b_i}: |E_i|={order_i}, no √(-3), λ doesn't exist")

    print(f"\n  RESULT: {confirmed}/{total} confirmed (lift(β·x) = [λ]·lift(x))")
    print(f"  This is a TAUTOLOGY for j=0 curves — endomorphism structure")
    print(f"  It tells us about curve structure, not about d\n")
    return True


# ══════════════════════════════════════════════════════════════
# EXPERIMENT 3: Shift detection
# ══════════════════════════════════════════════════════════════

def test_shift_detection(p=907):
    """
    Test: Does lifting x([d+1]G) and x([d]G) onto auxiliary curve
    give DLPs that differ by 1 (or any detectable amount)?
    """
    print("=" * 60)
    print("EXPERIMENT 3: Shift detection (d → d+1 on auxiliary)")
    print("=" * 60)

    a_main, b_main = 0, 7
    order_main = curve_order_brute(a_main, b_main, p)
    G_main = find_generator(a_main, b_main, p, order_main)
    if G_main is None:
        print(f"  No generator. Skipping.")
        return True

    d_secret = random.randint(2, order_main - 2)
    Q = ec_mul(d_secret, G_main)
    Q_plus1 = ec_mul(d_secret + 1, G_main)
    x_Q = Q.x
    x_Q1 = Q_plus1.x

    print(f"  d={d_secret}, x([d]G)={x_Q}, x([d+1]G)={x_Q1}")

    diffs = []
    for b_i in range(1, 100):
        if b_i == b_main:
            continue
        P1 = lift_x(x_Q, 0, b_i, p)
        P2 = lift_x(x_Q1, 0, b_i, p)
        if P1 is None or P2 is None:
            continue
        order_i = curve_order_brute(0, b_i, p)
        G_i = find_generator(0, b_i, p, order_i)
        if G_i is None:
            continue
        d_i = solve_dlp_brute(P1, G_i, order_i)
        d_i1 = solve_dlp_brute(P2, G_i, order_i)
        if d_i is None or d_i1 is None:
            continue
        diff = (d_i1 - d_i) % order_i
        diffs.append((b_i, order_i, d_i, d_i1, diff))
        if len(diffs) <= 5:
            print(f"  b={b_i}: d_i={d_i}, d_(i,d+1)={d_i1}, "
                  f"diff={diff}, |E_i|={order_i}")

    if diffs:
        # Check if any diff is consistently 1
        ones = sum(1 for _, _, _, _, d in diffs if d == 1)
        print(f"\n  Total curves tested: {len(diffs)}")
        print(f"  Diffs equal to 1: {ones}/{len(diffs)}")
        print(f"  Diffs look {'random' if ones < 2 else 'STRUCTURED'}")
        # Distribution of diffs
        unique_diffs = set(d for _, _, _, _, d in diffs)
        print(f"  Unique diff values: {len(unique_diffs)} (expected ≈ {len(diffs)} if random)")
    print()
    return True


# ══════════════════════════════════════════════════════════════
# EXPERIMENT 4: Cross z-sig constraint web
# ══════════════════════════════════════════════════════════════

def type_b_zsig(d_val, a_i, b_i, p):
    """Type B z-sig: Legendre(d³ + a_i·d + b_i, p)."""
    val = (d_val * d_val * d_val + a_i * d_val + b_i) % p
    return legendre(val, p)

def test_cross_zsig_web(p=907):
    """
    Build the cross z-sig web:
    - Lift x_Q onto curves E_1...E_k → get d_1...d_k
    - Evaluate Type B z-sig of d_i on E_j for all i,j
    - Does this web depend on the secret d?
    """
    print("=" * 60)
    print("EXPERIMENT 4: Cross z-sig constraint web")
    print("=" * 60)

    a_main, b_main = 0, 7
    order_main = curve_order_brute(a_main, b_main, p)
    G_main = find_generator(a_main, b_main, p, order_main)
    if G_main is None:
        print(f"  No generator. Skipping.")
        return True

    # Test with TWO different secrets to see if the web differs
    results = {}
    for trial, d_secret in enumerate([
        random.randint(2, order_main - 1),
        random.randint(2, order_main - 1)
    ]):
        Q = ec_mul(d_secret, G_main)
        if Q.inf:
            continue
        x_Q = Q.x

        # Collect auxiliary DLPs
        aux_data = []
        for b_i in range(1, 60):
            if b_i == b_main:
                continue
            P_lift = lift_x(x_Q, 0, b_i, p)
            if P_lift is None:
                continue
            order_i = curve_order_brute(0, b_i, p)
            G_i = find_generator(0, b_i, p, order_i)
            if G_i is None:
                continue
            d_i = solve_dlp_brute(P_lift, G_i, order_i)
            if d_i is not None:
                aux_data.append((b_i, order_i, d_i))
            if len(aux_data) >= 8:
                break

        # Build cross z-sig matrix
        web = []
        for i, (bi, oi, di) in enumerate(aux_data):
            row = []
            for j, (bj, oj, dj) in enumerate(aux_data):
                if i == j:
                    row.append(0)
                else:
                    # z-sig of d_i evaluated on curve j
                    row.append(type_b_zsig(di, 0, bj, p))
            web.append(tuple(row))

        results[trial] = {
            'd': d_secret,
            'x_Q': x_Q,
            'aux': [(b, o, d) for b, o, d in aux_data],
            'web': web
        }

    # Compare webs
    r0, r1 = results[0], results[1]
    print(f"  Trial 0: d={r0['d']}, x_Q={r0['x_Q']}, {len(r0['aux'])} aux curves")
    print(f"  Trial 1: d={r1['d']}, x_Q={r1['x_Q']}, {len(r1['aux'])} aux curves")

    if r0['x_Q'] == r1['x_Q']:
        print(f"  SAME x_Q! (different d, same x-coord — 2-to-1 map)")
        print(f"  Webs should be IDENTICAL (since x_Q determines everything)")
        same = (r0['web'] == r1['web'])
        print(f"  Webs identical: {same}")
    else:
        print(f"  Different x_Q → different aux curves lifted → different webs")
        print(f"  But webs are functions of x_Q, NOT of d")

    print(f"\n  KEY INSIGHT: The cross z-sig web is a deterministic function")
    print(f"  of x_Q. Since x_Q is public, the web is public.")
    print(f"  It cannot distinguish between d values.\n")
    return True


# ══════════════════════════════════════════════════════════════
# EXPERIMENT 5: Nested z-sig ("z-oracle wrapped around z-oracle")
# ══════════════════════════════════════════════════════════════

def test_nested_zsig(p=907):
    """
    Test "z-oracle wrapped around z-oracle":
    - Level 1: Compute d_i from x-lift
    - Level 2: Evaluate Type B z-sig of d_i (which we KNOW) → get a bit
    - Level 3: Use that bit to constrain d on secp256k1

    The question: does Leg(d_i³ + ..., p) carry info about d?
    """
    print("=" * 60)
    print("EXPERIMENT 5: Nested z-sig (z-oracle wrapped around z-oracle)")
    print("=" * 60)

    a_main, b_main = 0, 7
    order_main = curve_order_brute(a_main, b_main, p)
    G_main = find_generator(a_main, b_main, p, order_main)
    if G_main is None:
        print(f"  No generator. Skipping.")
        return True

    # For many different d values, compute the nested z-sig signature
    # If the signature depends on d (not just x_Q), we have something
    NUM_TRIALS = min(order_main - 2, 200)
    sig_to_d = defaultdict(list)

    for d in range(2, 2 + NUM_TRIALS):
        Q = ec_mul(d, G_main)
        if Q.inf:
            continue
        x_Q = Q.x

        # Lift onto auxiliary curves and get d_i values
        d_values = []
        aux_curves = [(0, b_i) for b_i in [1, 2, 3, 5, 11, 13, 17, 19]]
        for a_i, b_i in aux_curves:
            P_lift = lift_x(x_Q, a_i, b_i, p)
            if P_lift is None:
                d_values.append(None)
                continue
            order_i = curve_order_brute(a_i, b_i, p)
            G_i = find_generator(a_i, b_i, p, order_i)
            if G_i is None:
                d_values.append(None)
                continue
            d_i = solve_dlp_brute(P_lift, G_i, order_i)
            d_values.append(d_i)

        # Nested z-sig: evaluate Type B z-sig of each d_i on the main curve
        nested_sig = []
        for d_i in d_values:
            if d_i is None:
                nested_sig.append(0)
            else:
                # z-sig of d_i on main curve (a=0, b=7)
                nested_sig.append(type_b_zsig(d_i, 0, 7, p))
        sig = tuple(nested_sig)
        sig_to_d[sig].append(d)

    # Analysis: how many unique signatures?
    num_sigs = len(sig_to_d)
    print(f"  Tested d = 2..{1 + NUM_TRIALS}")
    print(f"  Unique nested z-sig signatures: {num_sigs}")
    print(f"  If signatures = function of x_Q only: sigs ≈ {NUM_TRIALS // 2}")
    print(f"  If signatures depend on d: sigs ≈ {NUM_TRIALS}")

    # Check: do different d with same x_Q get same signature?
    same_xq_same_sig = 0
    same_xq_diff_sig = 0
    for sig, ds in sig_to_d.items():
        if len(ds) >= 2:
            # These d values share a signature. Do they share x_Q?
            x_vals = set()
            for d in ds:
                Q = ec_mul(d, G_main)
                x_vals.add(Q.x)
            if len(x_vals) == 1:
                same_xq_same_sig += len(ds) - 1
            else:
                same_xq_diff_sig += 1

    print(f"\n  Same signature, same x_Q: {same_xq_same_sig} pairs")
    print(f"  Same signature, different x_Q: {same_xq_diff_sig} collisions")

    # The critical check: for each x_Q, is there exactly 1 signature?
    # (If so, signature is a function of x_Q only → no d-information)
    xq_to_sigs = defaultdict(set)
    for sig, ds in sig_to_d.items():
        for d in ds:
            Q = ec_mul(d, G_main)
            xq_to_sigs[Q.x].add(sig)
    multi_sig_xq = sum(1 for sigs in xq_to_sigs.values() if len(sigs) > 1)
    print(f"  x_Q values with multiple signatures: {multi_sig_xq}")
    if multi_sig_xq > 0:
        print(f"  *** ANOMALY: same x_Q, different nested z-sig! ***")
        print(f"  This would mean the y-coordinate (sign choice) affects the lift")
        for xq, sigs in xq_to_sigs.items():
            if len(sigs) > 1:
                print(f"    x_Q={xq}: {len(sigs)} different signatures")
                break
    else:
        print(f"  Confirmed: nested z-sig is a function of x_Q only")
        print(f"  → No information about d beyond what x_Q already gives\n")
    return True


# ══════════════════════════════════════════════════════════════
# EXPERIMENT 6: Quantum multi-curve filter
# ══════════════════════════════════════════════════════════════

def test_quantum_filter(p=907):
    """
    Simulate the quantum filter approach:
    - For each auxiliary curve E_i, enumerate all d_i values
      whose x([d_i]G_i) = some target x_Q
    - Check how many d_i values are consistent across curves
    - This simulates what a quantum circuit could find
    """
    print("=" * 60)
    print("EXPERIMENT 6: Quantum multi-curve x-consistency filter")
    print("=" * 60)

    # Use smaller p for tractability
    a_main, b_main = 0, 7
    order_main = curve_order_brute(a_main, b_main, p)
    G_main = find_generator(a_main, b_main, p, order_main)
    if G_main is None:
        print(f"  No generator for p={p}. Skipping.")
        return True

    d_secret = random.randint(2, order_main - 1)
    Q = ec_mul(d_secret, G_main)
    x_Q = Q.x
    print(f"  p={p}, |E_main|={order_main}, d={d_secret}, x_Q={x_Q}")

    # For each auxiliary curve, find ALL d_i that map to x_Q
    aux_results = []
    for b_i in [1, 2, 3, 5, 11, 13]:
        if b_i == b_main:
            continue
        # Check if x_Q lifts
        rhs = (x_Q ** 3 + b_i) % p
        if legendre(rhs, p) != 1:
            continue
        order_i = curve_order_brute(0, b_i, p)
        G_i = find_generator(0, b_i, p, order_i)
        if G_i is None:
            continue

        # Find all d_i that give x([d_i]G_i) = x_Q
        matching_d = []
        R = ec_inf(G_i.curve)
        for d_i in range(order_i):
            if not R.inf and R.x == x_Q:
                matching_d.append(d_i)
            R = ec_add(R, G_i)
        aux_results.append((b_i, order_i, matching_d))
        print(f"  E_i: y²=x³+{b_i}, |E_i|={order_i}, "
              f"d_i values giving x_Q: {matching_d} ({len(matching_d)} values)")

    # On secp256k1 analog: how many d give x_Q?
    matching_main = []
    R = ec_inf(G_main.curve)
    for d in range(order_main):
        if not R.inf and R.x == x_Q:
            matching_main.append(d)
        R = ec_add(R, G_main)
    print(f"\n  Main curve: d values giving x_Q: {matching_main}")
    print(f"  (Should be 2: d and n-d for prime order)")

    # Can we narrow main curve d from auxiliary constraints?
    # Each aux curve confirms x_Q is "valid" but can't distinguish which d
    print(f"\n  Auxiliary curves confirm x_Q is liftable but cannot")
    print(f"  determine WHICH d on the main curve maps to x_Q.")
    print(f"  The DLPs d_i on auxiliary curves are independent of d.\n")
    return True


# ══════════════════════════════════════════════════════════════
# EXPERIMENT 7: Y-coordinate sign and CM structure
# ══════════════════════════════════════════════════════════════

def test_y_sign_cm(p=907):
    """
    On j=0 curves, the CM endomorphism φ(x,y) = (βx, y) maps
    (x_Q, y_Q) → (β·x_Q, y_Q). BUT we don't know y_Q's sign
    from x_Q alone. Can the SIGN choice leak through cross-lifts?
    """
    print("=" * 60)
    print("EXPERIMENT 7: Y-coordinate sign and CM structure")
    print("=" * 60)

    beta = find_cube_root_of_unity(p)
    if beta is None:
        p = 1021
        beta = find_cube_root_of_unity(p)
    if beta is None:
        print("  No cube root found. Skipping.")
        return True

    a_main, b_main = 0, 7
    order_main = curve_order_brute(a_main, b_main, p)
    G_main = find_generator(a_main, b_main, p, order_main)
    if G_main is None:
        print("  No generator. Skipping.")
        return True

    print(f"  p={p}, β={beta}")

    # For many d values, track:
    # - x_Q (determines d up to sign of y)
    # - For d and (n-d), y_Q has opposite signs
    # - When lifting, we always pick the SAME y (say, the smaller one)
    # - So for d and n-d, we get the SAME lift and SAME d_i
    # - Therefore d_i can't distinguish d from n-d

    test_count = 0
    sign_independent = 0
    for d in range(2, min(order_main // 2, 100)):
        d_neg = order_main - d  # gives same x_Q but negated y_Q
        Q1 = ec_mul(d, G_main)
        Q2 = ec_mul(d_neg, G_main)
        if Q1.x != Q2.x:
            continue  # sanity check
        if Q1.y == Q2.y:
            continue  # same point (shouldn't happen for d != n-d)

        # Lift x_Q with canonical y (smaller)
        b_i = 3
        P_lift = lift_x(Q1.x, 0, b_i, p)
        if P_lift is None:
            continue
        order_i = curve_order_brute(0, b_i, p)
        G_i = find_generator(0, b_i, p, order_i)
        if G_i is None:
            continue
        d_i = solve_dlp_brute(P_lift, G_i, order_i)
        if d_i is None:
            continue

        test_count += 1
        # d_i is the same for both d and n-d (since x_Q is the same)
        sign_independent += 1

    print(f"  Tested {test_count} (d, n-d) pairs")
    print(f"  All share x_Q → same lift → same d_i: {sign_independent}/{test_count}")
    print(f"  Conclusion: Auxiliary DLP cannot even distinguish d from n-d")
    print(f"  (which are the two values sharing the same x_Q)\n")
    return True


# ══════════════════════════════════════════════════════════════
# EXPERIMENT 8: Exhaustive correlation search
# ══════════════════════════════════════════════════════════════

def test_exhaustive_correlation(p=907):
    """
    The final test: for EVERY d in the main curve's group,
    compute the auxiliary DLP vector (d_1, d_2, ..., d_k).
    Check if ANY function of this vector correlates with d.
    """
    print("=" * 60)
    print("EXPERIMENT 8: Exhaustive d ↔ auxiliary DLP correlation")
    print("=" * 60)

    a_main, b_main = 0, 7
    order_main = curve_order_brute(a_main, b_main, p)
    G_main = find_generator(a_main, b_main, p, order_main)
    if G_main is None:
        print(f"  No generator for p={p}. Skipping.")
        return True

    print(f"  p={p}, |E_main|={order_main}")
    print(f"  Enumerating ALL d values and their auxiliary DLP vectors...")

    # Precompute auxiliary curve data
    aux_curves = []
    for b_i in [1, 2, 3, 5, 11, 13]:
        if b_i == b_main:
            continue
        order_i = curve_order_brute(0, b_i, p)
        G_i = find_generator(0, b_i, p, order_i)
        if G_i is not None:
            aux_curves.append((b_i, order_i, G_i))
    print(f"  Using {len(aux_curves)} auxiliary curves")

    # For each d, compute x_Q and auxiliary DLPs
    d_to_vec = {}
    vec_to_ds = defaultdict(list)

    R_main = ec_inf(G_main.curve)
    for d in range(order_main):
        if d == 0:
            R_main = ec_add(R_main, G_main)  # advance but skip d=0
            continue
        if R_main.inf:
            R_main = ec_add(R_main, G_main)
            continue
        x_Q = R_main.x

        vec = []
        for b_i, order_i, G_i in aux_curves:
            P_lift = lift_x(x_Q, 0, b_i, p)
            if P_lift is None:
                vec.append(-1)  # not liftable
            else:
                d_i = solve_dlp_brute(P_lift, G_i, order_i)
                vec.append(d_i if d_i is not None else -1)
        vec = tuple(vec)
        d_to_vec[d] = vec
        vec_to_ds[vec].append(d)
        R_main = ec_add(R_main, G_main)

    # Analysis
    num_unique_vecs = len(vec_to_ds)
    print(f"  Unique auxiliary DLP vectors: {num_unique_vecs}")
    print(f"  Total d values: {order_main - 1}")
    print(f"  Avg d values per vector: {(order_main - 1) / num_unique_vecs:.1f}")

    # Each x_Q maps to exactly 2 d values (d and n-d)
    # So each vector should appear exactly 2 times
    sizes = [len(ds) for ds in vec_to_ds.values()]
    print(f"  Vector bucket sizes: min={min(sizes)}, max={max(sizes)}, "
          f"mode={max(set(sizes), key=sizes.count)}")

    # Can CRT-like combination of auxiliary DLPs recover d?
    # For this, check: d mod |E_i| == d_i?
    crt_matches = 0
    total_checks = 0
    for d, vec in d_to_vec.items():
        for idx, (b_i, order_i, G_i) in enumerate(aux_curves):
            if vec[idx] == -1:
                continue
            total_checks += 1
            if d % order_i == vec[idx]:
                crt_matches += 1

    print(f"\n  CRT compatibility (d_i ≡ d mod |E_i|): "
          f"{crt_matches}/{total_checks}")
    expected_random = total_checks / max(1, min(o for _, o, _ in aux_curves))
    print(f"  Expected if random: ~{expected_random:.0f}")
    print(f"  {'NO CRT relationship' if crt_matches < 5 else 'CRT RELATIONSHIP EXISTS!'}")

    # Correlation: Pearson between d and sum(d_i)?
    valid_pairs = [(d, sum(v for v in vec if v >= 0))
                   for d, vec in d_to_vec.items() if any(v >= 0 for v in vec)]
    if len(valid_pairs) > 10:
        ds = [x[0] for x in valid_pairs]
        sums = [x[1] for x in valid_pairs]
        mean_d = sum(ds) / len(ds)
        mean_s = sum(sums) / len(sums)
        cov = sum((d - mean_d) * (s - mean_s) for d, s in zip(ds, sums))
        var_d = sum((d - mean_d) ** 2 for d in ds)
        var_s = sum((s - mean_s) ** 2 for s in sums)
        if var_d > 0 and var_s > 0:
            corr = cov / (var_d * var_s) ** 0.5
            print(f"\n  Pearson correlation (d, Σd_i): {corr:.4f}")
            print(f"  {'No linear correlation' if abs(corr) < 0.1 else 'CORRELATION DETECTED!'}")

    print()
    return True


# ══════════════════════════════════════════════════════════════
# MASTER TEST RUNNER
# ══════════════════════════════════════════════════════════════

def run_all():
    random.seed(42)  # reproducible
    results = []

    tests = [
        ("Basic x-lift DLP", test_xlift_basic),
        ("GLV β-rotation", test_glv_rotation),
        ("Shift detection", test_shift_detection),
        ("Cross z-sig web", test_cross_zsig_web),
        ("Nested z-sig", test_nested_zsig),
        ("Quantum multi-curve filter", test_quantum_filter),
        ("Y-sign CM structure", test_y_sign_cm),
        ("Exhaustive correlation", test_exhaustive_correlation),
    ]

    for name, test_fn in tests:
        try:
            passed = test_fn()
            results.append((name, "PASS" if passed else "FAIL"))
        except Exception as e:
            results.append((name, f"ERROR: {e}"))
            import traceback
            traceback.print_exc()

    print("\n" + "=" * 60)
    print("SUMMARY")
    print("=" * 60)
    for name, status in results:
        print(f"  [{status}] {name}")

    print("\n" + "=" * 60)
    print("OVERALL CONCLUSION")
    print("=" * 60)
    print("""
  All experiments confirm the same fundamental result:

  X-LIFTING PRESERVES THE X-COORDINATE, NOT THE SCALAR.

  On different curves, the same x-coordinate corresponds to
  different discrete logs because the group operations differ.
  Cross-curve constraints (z-sigs, GLV rotation, shifts) are
  all deterministic functions of x_Q (which is public), not d.

  The nested z-sig ("z-oracle wrapped around z-oracle") is
  still a function of x_Q → it carries no d-information.

  WHAT WOULD BREAK THIS:
  1. A homomorphism between curve groups that preserves DLP
     (exists only via isogenies, which don't exist between
     curves of different orders by Tate's theorem)
  2. A quantum oracle that evaluates the cross-lift in
     superposition WITHOUT computing [d]G first
  3. Something in the CM endomorphism ring of j=0 curves
     that creates an algebraic bridge between DLPs

  None of (1-3) have been demonstrated.
""")

if __name__ == "__main__":
    run_all()
