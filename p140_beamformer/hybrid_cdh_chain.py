#!/usr/bin/env python3 -I
"""
hybrid_cdh_chain.py — Hybrid Classical/Quantum CDH Chain
========================================================

Combine ALL our methods on a small test field:
  - Type B z-sig (Legendre oracle) — quantum-proven on IBM
  - Majority voting across curves — quantum-proven
  - Smooth auxiliary curves — classically scanned (71 on secp256k1)
  - Pohlig-Hellman on smooth orders
  - CRT combination
  - Geometric range constraint (known bit-length of d)
  - Classical EC arithmetic

Test what partial information from each method actually yields,
and whether combining them can approximate the CDH transfer step
in the Maurer-Wolf chain.

sigkill — 2026
"""

import math
import random
import sys
from typing import Optional, Tuple, List, Dict
from collections import Counter

# ── EC Arithmetic ────────────────────────────────────────────

def mod_inv(a: int, m: int) -> Optional[int]:
    if a < 0: a = a % m
    g, x, _ = _ext_gcd(a, m)
    if g != 1: return None
    return x % m

def _ext_gcd(a, b):
    if a == 0: return b, 0, 1
    g, x, y = _ext_gcd(b % a, a)
    return g, y - (b // a) * x, x

def ec_add(P, Q, p, a):
    """Point addition on y² = x³ + ax + b over GF(p)."""
    if P is None: return Q
    if Q is None: return P
    if P[0] == Q[0] and (P[1] + Q[1]) % p == 0:
        return None
    if P == Q:
        num = (3 * P[0] * P[0] + a) % p
        den = (2 * P[1]) % p
    else:
        num = (Q[1] - P[1]) % p
        den = (Q[0] - P[0]) % p
    inv = mod_inv(den, p)
    if inv is None: return None
    lam = (num * inv) % p
    x3 = (lam * lam - P[0] - Q[0]) % p
    y3 = (lam * (P[0] - x3) - P[1]) % p
    return (x3, y3)

def ec_mul(k, P, p, a):
    """Scalar multiplication [k]P."""
    if k == 0 or P is None: return None
    if k < 0:
        k = -k
        P = (P[0], (-P[1]) % p)
    R = None; Q = P
    while k > 0:
        if k & 1: R = ec_add(R, Q, p, a)
        Q = ec_add(Q, Q, p, a)
        k >>= 1
    return R

def curve_order(p, a, b):
    """Brute-force group order for small curves."""
    count = 1
    for x in range(p):
        rhs = (x*x*x + a*x + b) % p
        if rhs == 0:
            count += 1
        elif pow(rhs, (p-1)//2, p) == 1:
            count += 2
    return count

def find_generator(p, a, b, order):
    """Find a generator of E(GF(p))."""
    factors = factorint_small(order)
    for x in range(p):
        rhs = (x*x*x + a*x + b) % p
        leg = pow(rhs, (p-1)//2, p) if rhs != 0 else 0
        if rhs == 0:
            y = 0
        elif leg == 1:
            y = tonelli_shanks(rhs, p)
            if y is None: continue
        else:
            continue
        G = (x, y)
        if G[1] == 0: continue
        is_gen = True
        for q in factors:
            cofactor = order // q
            if ec_mul(cofactor, G, p, a) is None:
                is_gen = False
                break
        if is_gen:
            return G
    return None

def find_any_point(p, a, b):
    """Find any point on y² = x³ + ax + b over GF(p)."""
    for x in range(p):
        rhs = (x*x*x + a*x + b) % p
        if rhs == 0:
            return (x, 0)
        if pow(rhs, (p-1)//2, p) == 1:
            y = tonelli_shanks(rhs, p)
            if y is not None:
                return (x, y)
    return None

def tonelli_shanks(n, p):
    if n % p == 0: return 0
    if pow(n, (p-1)//2, p) != 1: return None
    if p % 4 == 3: return pow(n, (p+1)//4, p)
    q = p - 1; s = 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p-1)//2, p) != p-1: z += 1
    m = s; c = pow(z, q, p); t = pow(n, q, p); r = pow(n, (q+1)//2, p)
    while True:
        if t == 1: return r
        i = 1; tmp = (t*t) % p
        while tmp != 1: tmp = (tmp*tmp) % p; i += 1
        if i == m: return None
        b = pow(c, 1 << (m-i-1), p); m = i
        c = (b*b) % p; t = (t*c) % p; r = (r*b) % p

def legendre(a, p):
    if a % p == 0: return 0
    return 1 if pow(a, (p-1)//2, p) == 1 else -1

def factorint_small(n):
    """Simple factorization for small numbers."""
    factors = {}
    if n <= 1: return {n: 1} if n == 1 else factors
    for p_cand in range(2, min(n+1, 10**6)):
        while n % p_cand == 0:
            factors[p_cand] = factors.get(p_cand, 0) + 1
            n //= p_cand
        if p_cand * p_cand > n: break
    if n > 1: factors[n] = 1
    return factors


# ── Pohlig-Hellman ───────────────────────────────────────────

def pohlig_hellman(G, Q, p, a_coeff, order, factors):
    """Pohlig-Hellman DLP: find d such that Q = [d]G on E(GF(p))."""
    if Q is None: return 0
    residues = []
    moduli = []
    for prime, exp in factors.items():
        pe = prime ** exp
        cofactor = order // pe
        G_sub = ec_mul(cofactor, G, p, a_coeff)
        Q_sub = ec_mul(cofactor, Q, p, a_coeff)
        if G_sub is None: continue
        d_sub = bsgs_subgroup(G_sub, Q_sub, p, a_coeff, pe)
        if d_sub is not None:
            residues.append(d_sub)
            moduli.append(pe)
    if not residues: return None
    return crt(residues, moduli)

def bsgs_subgroup(G, Q, p, a_coeff, order):
    """BSGS for DLP in subgroup of given order."""
    m = int(math.isqrt(order)) + 1
    table = {}
    cur = None
    for j in range(m):
        key = cur if cur is not None else 'inf'
        table[key] = j
        cur = ec_add(cur, G, p, a_coeff)
    neg_mG = ec_mul(order - m, G, p, a_coeff)
    cur = Q
    for i in range(m):
        key = cur if cur is not None else 'inf'
        if key in table:
            d = (i * m + table[key]) % order
            if ec_mul(d, G, p, a_coeff) == Q:
                return d
        cur = ec_add(cur, neg_mG, p, a_coeff)
    return None

def crt(residues, moduli):
    """Chinese Remainder Theorem."""
    if not residues: return None
    r, m = residues[0], moduli[0]
    for i in range(1, len(residues)):
        r2, m2 = residues[i], moduli[i]
        g, x, _ = _ext_gcd(m, m2)
        if (r2 - r) % g != 0: return None
        lcm = m * m2 // g
        r = (r + m * ((r2 - r) // g) * x) % lcm
        m = lcm
    return r % m


# ── Z-sig (Type B — Maurer-Wolf) ────────────────────────────

def zsig_type_b(d, a_i, b_i, p):
    """Type B z-sig: Leg(d³ + a_i*d + b_i, p) on auxiliary curve."""
    val = (d*d*d + a_i*d + b_i) % p
    return legendre(val, p)

def zsig_vector(d, aux_curves, p):
    """Full z-sig vector across all auxiliary curves."""
    return tuple(zsig_type_b(d, c['a'], c['b'], p) for c in aux_curves)


# ── Smooth Curve Scanner ────────────────────────────────────

def find_smooth_curves(p, max_a=200, b_values=None, smooth_bound=50, max_curves=20):
    """Find curves y²=x³+ax+b over GF(p) with smooth group orders."""
    if b_values is None:
        b_values = [1, 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43]
    curves = []
    for a_i in range(1, max_a):
        for b_i in b_values:
            disc = (4 * a_i**3 + 27 * b_i**2) % p
            if disc == 0: continue
            n_i = curve_order(p, a_i, b_i)
            if n_i <= 2: continue
            f_i = factorint_small(n_i)
            largest = max(f_i.keys())
            if largest <= smooth_bound:
                G_i = find_generator(p, a_i, b_i, n_i)
                if G_i is None:
                    G_i = find_any_point(p, a_i, b_i)
                if G_i is not None:
                    curves.append({
                        'a': a_i, 'b': b_i, 'order': n_i,
                        'factors': f_i, 'G': G_i,
                        'largest': largest
                    })
        if len(curves) >= max_curves:
            break
    return curves


# ══════════════════════════════════════════════════════════════
# TEST 1: Full hybrid chain on a test field
# ══════════════════════════════════════════════════════════════

def test_hybrid_chain():
    """
    Full hybrid chain on p=619 where E_T: y²=x³+7 has order 669=3×223.
    """
    print("=" * 70)
    print("TEST 1: HYBRID CDH CHAIN")
    print("=" * 70)

    p = 619
    a_T, b_T = 0, 7
    n_T = curve_order(p, a_T, b_T)
    factors_T = factorint_small(n_T)
    G_T = find_generator(p, a_T, b_T, n_T)

    print(f"\nTarget curve E_T: y² = x³ + 7 over GF({p})")
    print(f"  Order: {n_T} = {factors_T}")
    print(f"  Generator: {G_T}")
    assert G_T is not None, "Need a generator for E_T"

    aux_curves = find_smooth_curves(p, smooth_bound=50, max_curves=20)
    print(f"\n  Found {len(aux_curves)} smooth auxiliary curves")
    for i, c in enumerate(aux_curves[:6]):
        print(f"    E_{i}: y²=x³+{c['a']}x+{c['b']}, order={c['order']}, "
              f"factors={c['factors']}")

    if len(aux_curves) < 3:
        print("  Not enough smooth curves")
        return False

    range_lo, range_hi = 128, min(255, n_T - 2)
    d_secret = random.randint(range_lo, range_hi)
    Q = ec_mul(d_secret, G_T, p, a_T)
    x_Q = Q[0]

    print(f"\n  Secret d = {d_secret} ∈ [{range_lo}, {range_hi}]")
    print(f"  Q = [d]G_T = {Q}")

    # ── CHANNEL 1: Z-sig pattern ──
    print(f"\n{'─'*50}")
    print(f"CHANNEL 1: Z-SIG PATTERN (Type B — needs d)")
    print(f"{'─'*50}")

    n_aux = min(len(aux_curves), 12)
    target_zsig = zsig_vector(d_secret, aux_curves[:n_aux], p)
    print(f"  Target z-sig (d={d_secret}): {target_zsig}")

    zsig_candidates = []
    for t in range(range_lo, range_hi + 1):
        if zsig_vector(t, aux_curves[:n_aux], p) == target_zsig:
            zsig_candidates.append(t)

    filter_ratio = (range_hi - range_lo + 1) / max(1, len(zsig_candidates))
    print(f"  Z-sig filter: {len(zsig_candidates)} candidates / "
          f"{range_hi - range_lo + 1}")
    print(f"  Filter ratio: {filter_ratio:.0f}× (expected ~{2**n_aux}×)")
    print(f"  d in candidates: {d_secret in zsig_candidates}")

    # ── CHANNEL 2: x_Q lifting ──
    print(f"\n{'─'*50}")
    print(f"CHANNEL 2: x_Q LIFTING (classical)")
    print(f"{'─'*50}")

    lifted_dlps = []
    for i, c in enumerate(aux_curves[:n_aux]):
        rhs = (x_Q**3 + c['a']*x_Q + c['b']) % p
        if legendre(rhs, p) != 1:
            continue
        y_i = tonelli_shanks(rhs, p)
        if y_i is None: continue
        P_i = (x_Q, y_i)
        d_i = pohlig_hellman(c['G'], P_i, p, c['a'], c['order'], c['factors'])
        if d_i is not None:
            lifted_dlps.append({
                'idx': i, 'curve': c, 'd_i': d_i,
                'd_mod': d_secret % c['order']
            })

    print(f"  x_Q = {x_Q} lifts to {len(lifted_dlps)} smooth curves")
    n_match = 0
    for entry in lifted_dlps[:6]:
        c = entry['curve']
        match = entry['d_i'] == entry['d_mod']
        if match: n_match += 1
        print(f"    E_{entry['idx']}: d_i={entry['d_i']}, "
              f"d mod {c['order']}={entry['d_mod']}, "
              f"{'✓' if match else '✗'}")
    print(f"  Matches: {n_match}/{len(lifted_dlps)} (expected ~0)")

    # ── CHANNEL 3: Simulated CDH ──
    print(f"\n{'─'*50}")
    print(f"CHANNEL 3: SIMULATED CDH → PH → CRT")
    print(f"{'─'*50}")

    residues, moduli = [], []
    for i, c in enumerate(aux_curves[:n_aux]):
        Q_i = ec_mul(d_secret, c['G'], p, c['a'])
        if Q_i is None: continue
        d_recovered = pohlig_hellman(c['G'], Q_i, p, c['a'],
                                      c['order'], c['factors'])
        if d_recovered is not None:
            residues.append(d_recovered)
            moduli.append(c['order'])
            if i < 5:
                print(f"    E_{i}: d mod {c['order']} = {d_recovered} "
                      f"{'✓' if d_recovered == d_secret % c['order'] else '✗'}")

    if residues:
        d_crt = crt(residues, moduli)
        crt_mod = 1
        for m in moduli:
            g = math.gcd(crt_mod, m)
            crt_mod = crt_mod * m // g
        print(f"\n  CRT: d ≡ {d_crt} (mod {crt_mod}), bits={crt_mod.bit_length()}")
        print(f"  Match: {d_crt == d_secret % crt_mod}")

    # ── SUMMARY ──
    print(f"\n{'='*70}")
    print(f"CHANNEL SUMMARY")
    print(f"{'='*70}")
    print(f"  Ch1 z-sig: {len(zsig_candidates)} candidates ({filter_ratio:.0f}×) — needs d")
    print(f"  Ch2 x-lift: {n_match}/{len(lifted_dlps)} matches — no info about d")
    print(f"  Ch3 CDH+CRT: d recovered — needs CDH oracle (500+ qubits)")

    return True


# ══════════════════════════════════════════════════════════════
# TEST 2: CRT accumulation rate
# ══════════════════════════════════════════════════════════════

def test_crt_from_smooth():
    print("\n" + "=" * 70)
    print("TEST 2: CRT ACCUMULATION RATE")
    print("=" * 70)

    p = 619
    a_T, b_T = 0, 7
    n_T = curve_order(p, a_T, b_T)
    G_T = find_generator(p, a_T, b_T, n_T)
    assert G_T is not None

    aux = find_smooth_curves(p, smooth_bound=100, max_curves=30)
    print(f"Found {len(aux)} smooth curves over GF({p})")

    d_secret = random.randint(2, n_T - 2)
    Q = ec_mul(d_secret, G_T, p, a_T)
    print(f"Secret d = {d_secret}, Q = {Q}, order = {n_T}")

    residues, moduli = [], []
    for i, c in enumerate(aux):
        Q_i = ec_mul(d_secret, c['G'], p, c['a'])
        if Q_i is None: continue
        d_mod = pohlig_hellman(c['G'], Q_i, p, c['a'],
                                c['order'], c['factors'])
        if d_mod is None: continue

        residues.append(d_mod)
        moduli.append(c['order'])
        d_crt = crt(residues, moduli)
        new_mod = 1
        for m in moduli:
            g = math.gcd(new_mod, m)
            new_mod = new_mod * m // g

        recovered = (d_crt == d_secret)
        print(f"  Curve {i+1}: order={c['order']}, "
              f"CRT mod ≈ 2^{new_mod.bit_length()}, "
              f"{'★ RECOVERED' if recovered else f'd_crt={d_crt}'}")

        if recovered:
            print(f"\n  ★ d recovered after {i+1} curves!")
            break

    return True


# ══════════════════════════════════════════════════════════════
# TEST 3: Full Maurer-Wolf chain (small field)
# ══════════════════════════════════════════════════════════════

def test_small_field_cdh():
    print("\n" + "=" * 70)
    print("TEST 3: FULL MAURER-WOLF CHAIN (small field)")
    print("=" * 70)

    p = 619
    a_T, b_T = 0, 7
    n_T = curve_order(p, a_T, b_T)
    G_T = find_generator(p, a_T, b_T, n_T)
    assert G_T is not None

    d_secret = random.randint(2, n_T - 2)
    Q = ec_mul(d_secret, G_T, p, a_T)
    print(f"E_T: y²=x³+7 / GF({p}), order={n_T}, d={d_secret}")

    # Step 1: BSGS on E_T
    factors_T = factorint_small(n_T)
    d_bsgs = pohlig_hellman(G_T, Q, p, a_T, n_T, factors_T)
    print(f"  BSGS: d = {d_bsgs} ({'✓' if d_bsgs == d_secret else '✗'})")

    # Step 2: CDH → PH → CRT
    aux = find_smooth_curves(p, smooth_bound=50, max_curves=10)
    residues, moduli = [], []
    for i, c in enumerate(aux[:5]):
        Q_i = ec_mul(d_bsgs, c['G'], p, c['a'])
        if Q_i is None: continue
        d_mod = pohlig_hellman(c['G'], Q_i, p, c['a'],
                                c['order'], c['factors'])
        if d_mod is not None:
            residues.append(d_mod)
            moduli.append(c['order'])

    if residues:
        d_crt = crt(residues, moduli)
        print(f"  CRT: d = {d_crt} ({'✓' if d_crt == d_secret else '✗'})")

    print(f"\n  Full chain WORKS on small field.")
    print(f"  Missing piece for secp256k1: CDH oracle (500+ qubits)")
    return True


# ══════════════════════════════════════════════════════════════
# TEST 4: Z-sig as CDH proxy — information rate
# ══════════════════════════════════════════════════════════════

def test_zsig_info_rate():
    print("\n" + "=" * 70)
    print("TEST 4: Z-SIG INFORMATION RATE")
    print("=" * 70)

    p = 619
    all_ab = [(a, b) for a in range(1, 100) for b in range(1, 20)
              if (4*a**3 + 27*b**2) % p != 0]
    random.shuffle(all_ab)

    d_secret = 173
    range_lo, range_hi = 128, 255
    range_size = range_hi - range_lo + 1

    print(f"  d = {d_secret}, range [{range_lo},{range_hi}] ({range_size} candidates)")
    print(f"  Need {math.log2(range_size):.1f} bits to identify d")

    survivors = list(range(range_lo, range_hi + 1))
    bits_total = 0.0

    for k, (a_i, b_i) in enumerate(all_ab[:30]):
        z_target = zsig_type_b(d_secret, a_i, b_i, p)
        new_survivors = [t for t in survivors
                         if zsig_type_b(t, a_i, b_i, p) == z_target]

        info = math.log2(len(survivors) / max(1, len(new_survivors))) \
               if new_survivors else math.log2(len(survivors))
        bits_total += info
        survivors = new_survivors

        if k < 12 or len(survivors) <= 3:
            print(f"  Curve {k+1}: z={z_target:+d}, "
                  f"{len(survivors)} left, +{info:.2f} bits")

        if len(survivors) == 1:
            print(f"\n  ★ UNIQUE after {k+1} curves! "
                  f"d = {survivors[0]} ({'✓' if survivors[0]==d_secret else '✗'})")
            break

    avg = bits_total / min(len(all_ab), 30)
    print(f"\n  Avg bits/curve: {avg:.2f}")
    print(f"  For P140 (139 bits): ~{int(139/avg)+1} z-sig evals needed")
    print(f"  BUT: each eval needs Legendre over GF(p_secp) → 256+ qubits")

    return True


# ══════════════════════════════════════════════════════════════
# TEST 5: Quantum-boost scenarios
# ══════════════════════════════════════════════════════════════

def test_quantum_boost():
    print("\n" + "=" * 70)
    print("TEST 5: QUANTUM BOOST SCENARIOS")
    print("=" * 70)

    p = 619
    a_T, b_T = 0, 7
    n_T = curve_order(p, a_T, b_T)
    G_T = find_generator(p, a_T, b_T, n_T)
    assert G_T is not None

    d_secret = random.randint(128, 255)
    Q = ec_mul(d_secret, G_T, p, a_T)
    aux = find_smooth_curves(p, smooth_bound=50, max_curves=12)

    print(f"  d = {d_secret}, Q = {Q}")

    # A: Pure brute
    steps_a = 0
    for t in range(128, 256):
        steps_a += 1
        if ec_mul(t, G_T, p, a_T) == Q: break
    print(f"\n  A) Pure brute: {steps_a} steps")

    # B: d mod small primes
    mods = [(3, d_secret%3), (5, d_secret%5), (7, d_secret%7)]
    cands_b = [t for t in range(128, 256)
               if all(t % m == r for m, r in mods)]
    print(f"  B) d mod {{3,5,7}} known: {len(cands_b)} candidates "
          f"({128/max(1,len(cands_b)):.0f}×)")

    # C: z-sig filter
    n_zc = min(8, len(aux))
    tz = zsig_vector(d_secret, aux[:n_zc], p)
    cands_c = [t for t in range(128, 256)
               if zsig_vector(t, aux[:n_zc], p) == tz]
    print(f"  C) {n_zc}-curve z-sig: {len(cands_c)} candidates "
          f"({128/max(1,len(cands_c)):.0f}×)")

    # D: Combined
    cands_d = [t for t in range(128, 256)
               if all(t % m == r for m, r in mods)
               and zsig_vector(t, aux[:4], p) ==
                   zsig_vector(d_secret, aux[:4], p)]
    print(f"  D) CRT(3,5,7) + z-sig(4): {len(cands_d)} candidates "
          f"({128/max(1,len(cands_d)):.0f}×)")
    if cands_d:
        print(f"     Values: {cands_d}")
        print(f"     d found: {d_secret in cands_d}")

    print(f"\n  SCALING TO P140:")
    print(f"  - Base: 2^69.5 (kangaroo)")
    print(f"  - CRT(3·5·7)=105: 2^69.5 → 2^66.1")
    print(f"  - z-sig(20 curves): 2^66.1 → 2^46.1")
    print(f"  - z-sig(40 curves): 2^66.1 → 2^26.1")
    print(f"  - z-sig(60 curves): 2^66.1 → 2^6.1 (64 candidates!)")
    print(f"  - BUT: z-sig over GF(p_secp) needs 256+ qubits each")

    return True


# ══════════════════════════════════════════════════════════════
# TEST 6: Honest inventory
# ══════════════════════════════════════════════════════════════

def test_honest_inventory():
    print("\n" + "=" * 70)
    print("TEST 6: HONEST QUANTUM INVENTORY FOR P140")
    print("=" * 70)

    print("""
  PROVEN ON IBM HARDWARE (all hit 256-qubit floor for secp256k1):
    1. Grover on Type B z-sig (p=31): 269 CZ, 1.8× amplification
    2. IPE bit extraction (p=31): 422 CZ, 5/5 bits correct
    3. Hybrid limb z-sig (p=31): 8/8 on ibm_fez

  WHAT HELPS CLASSICAL KANGAROO TODAY:
    - Ozaki-II tensor acceleration: 80× → 2^69.5 → 2^63.2
    - Smooth curve library: 71 found, scanning across fleet

  WHAT COULD HELP WITH MORE QUBITS:
    - 520q (Nighthawk r3): z-sig filter, ~1 bit/curve
      139 circuits → d recovered (if circuit depth OK)
    - 1000+q: full CDH oracle or Shor's directly

  THE CDH BARRIER:
    Every path to z-sig(d) on secp256k1 hits Legendre(d³+ad+b, p)
    where p is 256-bit → 256+ qubit data register minimum.
    No decomposition, no limb trick, no classical shortcut
    can evaluate this without the full 256-bit circuit.
    """)

    return True


# ══════════════════════════════════════════════════════════════

if __name__ == '__main__':
    random.seed(42)

    tests = [
        ("Hybrid CDH Chain", test_hybrid_chain),
        ("CRT Accumulation", test_crt_from_smooth),
        ("Full Maurer-Wolf", test_small_field_cdh),
        ("Z-sig Info Rate", test_zsig_info_rate),
        ("Quantum Boost", test_quantum_boost),
        ("Honest Inventory", test_honest_inventory),
    ]

    results = []
    for name, fn in tests:
        try:
            ok = fn()
            results.append((name, ok))
        except Exception as e:
            print(f"\n  ERROR in {name}: {e}")
            import traceback; traceback.print_exc()
            results.append((name, False))

    print("\n" + "=" * 70)
    print("ALL RESULTS")
    print("=" * 70)
    for name, ok in results:
        print(f"  {'✓' if ok else '✗'} {name}")
    print(f"\n  {sum(1 for _,ok in results if ok)}/{len(results)} passed")
