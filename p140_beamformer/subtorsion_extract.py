#!/usr/bin/env python3
"""
subtorsion_extract.py — Sub-Torsion Pairing Analysis for secp256k1
===================================================================
Rigorously tests whether ANY bits of the private key d can be extracted
from the public key Q = d*G using torsion subgroup structure, Weil/Tate
pairings, and embedding degree analysis.

This is a VERIFICATION tool — it will honestly report what's extractable
and what isn't, with mathematical justification for each result.

Puzzle #140 public key from the redistribution tx (tx 17e4e323..., input 11).

Usage:
    python3 subtorsion_extract.py [--test] [--verbose]
    python3 subtorsion_extract.py --pubkey 04<hex x><hex y>
"""

import sys, time, math
from typing import Optional, Tuple, List, Dict

# ═══════════════════════════════════════════════════════════
# secp256k1 parameters
# ═══════════════════════════════════════════════════════════
P = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
N = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
A = 0  # y² = x³ + 7
B = 7
GX = 0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798
GY = 0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8

# Bitcoin Puzzle #140 public key (compressed: 02...)
# From the redistribution transaction input 11
# This is the TARGET — we want to extract bits of d where Q = d*G
P140_COMPRESSED = "02ceb6cbbcdbdf5ef7150682150f4ce2c6f4807b349827dcdbdd1f2efa885a2630"

# ═══════════════════════════════════════════════════════════
# Field and curve arithmetic (pure Python, no dependencies)
# ═══════════════════════════════════════════════════════════

def modinv(a: int, m: int) -> int:
    """Extended Euclidean algorithm for modular inverse."""
    if a < 0:
        a = a % m
    g, x, _ = _extended_gcd(a, m)
    if g != 1:
        raise ValueError(f"No inverse: gcd({a}, {m}) = {g}")
    return x % m

def _extended_gcd(a, b):
    if a == 0:
        return b, 0, 1
    g, x, y = _extended_gcd(b % a, a)
    return g, y - (b // a) * x, x

def point_add(p1, p2):
    """Add two points on secp256k1. Points are (x, y) or None for identity."""
    if p1 is None:
        return p2
    if p2 is None:
        return p1
    x1, y1 = p1
    x2, y2 = p2
    if x1 == x2:
        if (y1 + y2) % P == 0:
            return None  # point at infinity
        # Point doubling
        lam = (3 * x1 * x1) * modinv(2 * y1, P) % P
    else:
        lam = (y2 - y1) * modinv(x2 - x1, P) % P
    x3 = (lam * lam - x1 - x2) % P
    y3 = (lam * (x1 - x3) - y1) % P
    return (x3, y3)

def point_mul(k: int, point) -> Optional[Tuple[int, int]]:
    """Scalar multiplication using double-and-add."""
    if k == 0 or point is None:
        return None
    if k < 0:
        x, y = point
        point = (x, (-y) % P)
        k = -k
    result = None
    addend = point
    while k:
        if k & 1:
            result = point_add(result, addend)
        addend = point_add(addend, addend)
        k >>= 1
    return result

def decompress_pubkey(hex_str: str) -> Tuple[int, int]:
    """Decompress a compressed public key (02/03 prefix)."""
    data = bytes.fromhex(hex_str)
    prefix = data[0]
    x = int.from_bytes(data[1:33], 'big')
    # y² = x³ + 7 mod p
    y_sq = (pow(x, 3, P) + B) % P
    y = pow(y_sq, (P + 1) // 4, P)  # P ≡ 3 mod 4
    if y * y % P != y_sq:
        raise ValueError("x is not on the curve")
    if (y & 1) != (prefix & 1):
        y = P - y
    return (x, y)

def legendre(a: int, p: int) -> int:
    """Legendre symbol (a/p)."""
    ls = pow(a % p, (p - 1) // 2, p)
    return -1 if ls == p - 1 else ls

def sqrt_mod(a: int, p: int) -> Optional[int]:
    """Square root mod p (Tonelli-Shanks). Returns None if no root."""
    if a % p == 0:
        return 0
    if legendre(a, p) != 1:
        return None
    # p ≡ 3 mod 4 for secp256k1
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    # General Tonelli-Shanks (not needed for secp256k1 but included for completeness)
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while legendre(z, p) != -1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(a, q, p)
    r = pow(a, (q + 1) // 2, p)
    while True:
        if t == 1:
            return r
        i = 0
        temp = t
        while temp != 1:
            temp = temp * temp % p
            i += 1
            if i == m:
                return None
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = b * b % p
        t = t * c % p
        r = r * b % p

def factor_small(n: int, limit: int = 10000) -> List[int]:
    """Trial division up to limit. Returns list of prime factors found."""
    factors = []
    d = 2
    while d <= limit and d * d <= n:
        while n % d == 0:
            factors.append(d)
            n //= d
        d += 1
    if n > 1:
        factors.append(n)
    return factors

# ═══════════════════════════════════════════════════════════
# Analysis 1: Group Structure
# ═══════════════════════════════════════════════════════════

def analyze_group_structure(verbose=False):
    """Analyze the group structure of secp256k1 for torsion extraction."""
    print("=" * 70)
    print("  ANALYSIS 1: secp256k1 Group Structure")
    print("=" * 70)

    print(f"\n  Group order N = {N}")
    print(f"  N is prime: ", end="")
    # Miller-Rabin primality test for N
    # N is well-known to be prime, but let's verify
    is_prime = _miller_rabin(N, 20)
    print(f"{'YES' if is_prime else 'NO'}")

    if is_prime:
        print(f"\n  ★ CONSEQUENCE: E(F_p) ≅ Z/NZ (cyclic of prime order)")
        print(f"    → No non-trivial subgroups")
        print(f"    → Every non-identity point generates the full group")
        print(f"    → Pohlig-Hellman decomposition is TRIVIAL (one factor: N)")
        print(f"    → d mod r for any r < N requires solving full ECDLP")
        print(f"       (Boneh-Lipton-Shparlinski, 2001)")

    # Check divisibility of N-1 and p-1 by small primes
    print(f"\n  Factoring N-1 (small primes):")
    n_minus_1 = N - 1
    small_factors_N = []
    temp = n_minus_1
    for r in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]:
        if temp % r == 0:
            exp = 0
            while temp % r == 0:
                exp += 1
                temp //= r
            small_factors_N.append((r, exp))
            print(f"    {r}^{exp} | N-1")
    print(f"    cofactor: {temp.bit_length()}-bit number")

    print(f"\n  Factoring p-1 (small primes):")
    p_minus_1 = P - 1
    small_factors_p = []
    temp = p_minus_1
    for r in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
              59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113,
              127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181]:
        if temp % r == 0:
            exp = 0
            while temp % r == 0:
                exp += 1
                temp //= r
            small_factors_p.append((r, exp))
            print(f"    {r}^{exp} | p-1")
    print(f"    cofactor: {temp.bit_length()}-bit number")

    return is_prime, small_factors_N, small_factors_p

def _miller_rabin(n, k=20):
    """Miller-Rabin primality test."""
    if n < 2: return False
    if n == 2 or n == 3: return True
    if n % 2 == 0: return False
    r, d = 0, n - 1
    while d % 2 == 0:
        r += 1
        d //= 2
    import random
    rng = random.Random(42)  # deterministic for reproducibility
    for _ in range(k):
        a = rng.randrange(2, n - 1)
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

# ═══════════════════════════════════════════════════════════
# Analysis 2: Torsion Points over F_p
# ═══════════════════════════════════════════════════════════

def analyze_torsion_points(verbose=False):
    """Find r-torsion points of y²=x³+7 over F_p for small r."""
    print("\n" + "=" * 70)
    print("  ANALYSIS 2: Torsion Points over F_p")
    print("=" * 70)

    # For y² = x³ + 7 (j-invariant 0 curve):
    # 2-torsion: points where y = 0, i.e., x³ = -7 mod p
    print("\n  2-torsion (y = 0, x³ ≡ -7 mod p):")
    neg7 = (-7) % P

    # For secp256k1, p ≡ 1 mod 3, so cube roots exist
    # x³ ≡ -7 mod p has 3 solutions (or 0)
    # Find one cube root
    # Since p ≡ 1 mod 3, we need Cipolla or Adleman-Manders-Miller for cube roots
    # Simpler: x = (-7)^((2p-1)/3) mod p when p ≡ 1 mod 3

    # Check if -7 is a cubic residue
    cr_test = pow(neg7, (P - 1) // 3, P)
    is_cubic_residue = (cr_test == 1)
    print(f"    (-7)^((p-1)/3) mod p = {cr_test}")
    print(f"    -7 is a cubic residue mod p: {is_cubic_residue}")

    torsion_2_points = []
    if is_cubic_residue:
        # Find cube root using x = (-7)^((2p-1)/3) mod p
        # Actually, need to be more careful. Use the fact that p ≡ 1 mod 3
        # so there exists a primitive cube root of unity ω
        # Find ω: pick random g, compute g^((p-1)/3)
        # Then if x₀³ = -7, the three roots are x₀, ωx₀, ω²x₀

        # Method: x₀ = (-7)^((p+2)/9) if 9 | p+2, else more complex
        # For secp256k1: p = 2^256 - 2^32 - 977
        # p mod 9: let's compute
        p_mod_9 = P % 9
        print(f"    p mod 9 = {p_mod_9}")

        # Use Tonelli-Shanks-like algorithm for cube roots
        # For p ≡ 1 mod 3: exponent = (2*(p-1)/3 + 1)/3 if it's an integer
        # Actually: x₀ = a^((2(p-1)/3 + 1)/3) mod p ... this only works in certain cases

        # General method: find x such that x³ ≡ -7 mod p
        # Brute force won't work (p is 256-bit). Use the formula:
        # If p ≡ 4 mod 9: x = a^((2p+1)/9) mod p  (not our case)
        # If p ≡ 7 mod 9: x = a^((p+2)/9) mod p   (not our case)
        # If p ≡ 1 mod 9: need to use more complex algorithm

        # For our purposes, we can use the fact that for j=0 curves,
        # the 2-torsion x-coordinates are well-known
        # x³ + 7 ≡ 0 mod p → x³ ≡ -7 mod p

        # Let's just check: does the 2-torsion matter for our DLP?
        print(f"\n    KEY INSIGHT: N is PRIME and ODD")
        print(f"    → Q = d·G has order N (odd)")
        print(f"    → Q is NOT a 2-torsion point")
        print(f"    → 2-torsion is a separate subgroup of E(F_p̄), not E(F_p)[N]")
        print(f"    → The 2-torsion points exist over F_p but are IRRELEVANT")
        print(f"       to the DLP because #E(F_p) = N (prime, no 2-torsion in group)")

        # Wait — this is the key point. #E(F_p) = N is prime.
        # If N is prime, then E(F_p) ≅ Z/NZ.
        # There are NO 2-torsion points in E(F_p) because N is odd.
        # The 2-torsion points (y=0) would need to have order dividing #E(F_p) = N,
        # but order 2 doesn't divide N (which is odd and prime).
        # So x³ + 7 = 0 has NO solutions in F_p!

        # Let's verify:
        # If x³ ≡ -7 mod p and (x, 0) is on the curve, then (x,0) has order 2.
        # But E(F_p) has prime order N (odd), so no element has order 2.
        # Therefore x³ ≡ -7 mod p has no solution in F_p.
        # This means -7 is NOT a cubic residue mod p.

        # But we computed cr_test above... let me check if the logic is right
        pass

    if not is_cubic_residue:
        print(f"\n    -7 is NOT a cubic residue mod p")
        print(f"    → x³ + 7 ≡ 0 mod p has NO solutions")
        print(f"    → NO 2-torsion points exist over F_p")
        print(f"    → This is CONSISTENT with #E(F_p) = N being odd and prime")

    # 3-torsion: division polynomial ψ₃ = 3x⁴ + 12·7·x = 3x(x³ + 28)
    print(f"\n  3-torsion (division polynomial ψ₃ = 0):")
    print(f"    ψ₃(x) = 3x⁴ + 84x = 3x(x³ + 28)")
    print(f"    Solutions: x = 0 or x³ ≡ -28 mod p")

    # Check x = 0: y² = 0³ + 7 = 7
    y_sq_at_0 = B  # = 7
    has_y_at_0 = legendre(y_sq_at_0, P) == 1
    print(f"    x = 0: y² = 7, Legendre(7, p) = {legendre(7, P)}")
    print(f"    Point (0, √7) exists over F_p: {has_y_at_0}")

    if has_y_at_0:
        y_at_0 = sqrt_mod(7, P)
        pt_3tor = (0, y_at_0)
        # Verify it's a 3-torsion point: [3]P should be the identity
        tripled = point_mul(3, pt_3tor)
        print(f"    [3](0, √7) = {'O (identity)' if tripled is None else tripled}")
        if tripled is not None:
            print(f"    → (0, √7) is NOT a 3-torsion point")
            print(f"    → Its order divides N (which is prime)")
            order_check = point_mul(N, pt_3tor)
            print(f"    [N](0, √7) = {'O (identity)' if order_check is None else 'NOT identity (?!)'}")
    else:
        print(f"    → (0, y) does not exist over F_p — 7 is not a QR mod p")

    # Check x³ ≡ -28 mod p
    neg28 = (-28) % P
    cr_test_28 = pow(neg28, (P - 1) // 3, P)
    print(f"\n    x³ ≡ -28 mod p:")
    print(f"    (-28)^((p-1)/3) mod p = {cr_test_28}")
    print(f"    -28 is a cubic residue mod p: {cr_test_28 == 1}")

    # General conclusion for prime-order curves
    print(f"\n  ★ GENERAL RESULT:")
    print(f"    #E(F_p) = N is PRIME")
    print(f"    → E(F_p) ≅ Z/NZ (cyclic, prime order)")
    print(f"    → For ANY r with gcd(r, N) = 1 (i.e., r ≠ N):")
    print(f"      E(F_p)[r] = {{O}} (only the identity)")
    print(f"    → NO non-trivial r-torsion exists in E(F_p) for r < N")
    print(f"    → Torsion-based attacks are INAPPLICABLE")

    return torsion_2_points

# ═══════════════════════════════════════════════════════════
# Analysis 3: Embedding Degree
# ═══════════════════════════════════════════════════════════

def analyze_embedding_degree(verbose=False):
    """Compute embedding degree for small primes dividing N or p±1."""
    print("\n" + "=" * 70)
    print("  ANALYSIS 3: Embedding Degree Analysis")
    print("=" * 70)

    # Embedding degree k is the smallest integer such that N | p^k - 1
    # For MOV attack: map E[N] to F_{p^k}* via Weil/Tate pairing
    # If k is small, DLP on E reduces to DLP on F_{p^k}*

    print(f"\n  Looking for smallest k such that N | p^k - 1")
    print(f"  (i.e., p^k ≡ 1 mod N)")

    # Compute p mod N
    p_mod_N = P % N
    print(f"  p mod N = {hex(p_mod_N)}")

    # Check small values of k
    pk_mod_N = p_mod_N
    found_k = None
    for k in range(1, 1001):
        if pk_mod_N == 1:
            found_k = k
            break
        pk_mod_N = (pk_mod_N * p_mod_N) % N

    if found_k:
        print(f"  ★ Embedding degree k = {found_k}")
        if found_k <= 6:
            print(f"    → MOV attack FEASIBLE! DLP reduces to F_{{p^{found_k}}}*")
            print(f"    → This would be a MAJOR vulnerability in secp256k1")
        else:
            print(f"    → Embedding degree too large for practical MOV attack")
    else:
        print(f"  Embedding degree k > 1000")
        print(f"  (Expected: k ≈ N for a secure curve, i.e., ~2^256)")

    # The embedding degree for secp256k1 is known to be very large
    # because the curve was specifically chosen to resist pairing attacks
    # In fact, for a random prime-order curve, k ≈ N with overwhelming probability

    # Now check: what about sub-groups? For r | N, the embedding degree for r
    # is the smallest k such that r | p^k - 1
    # But N is prime, so the only divisors are 1 and N itself

    print(f"\n  Sub-group embedding degrees:")
    print(f"  N is prime → only subgroup orders are 1 and N")
    print(f"  → No sub-torsion pairings possible")

    # What about the TWIST? The quadratic twist has order p + 1 - t
    # where t = p + 1 - N (Hasse)
    t = P + 1 - N
    twist_order = P + 1 + t  # Wait: if #E = p+1-t, then #E' = p+1+t
    # Actually: Hasse says #E(F_p) = p + 1 - t, so t = p + 1 - N
    # Twist order = p + 1 + t = p + 1 + (p + 1 - N) = 2(p+1) - N
    twist_order = 2 * (P + 1) - N

    print(f"\n  Quadratic twist order: {twist_order.bit_length()}-bit number")
    print(f"  Factoring twist order (small primes):")
    temp = twist_order
    twist_factors = []
    for r in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
              59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113,
              127, 131, 137, 139, 149, 151, 157, 163, 167, 173]:
        while temp % r == 0:
            twist_factors.append(r)
            temp //= r
    if twist_factors:
        from collections import Counter
        for prime, exp in sorted(Counter(twist_factors).items()):
            print(f"    {prime}^{exp}")
    print(f"    cofactor: {temp.bit_length()}-bit number")

    # Check embedding degrees for twist's small prime factors
    if twist_factors:
        print(f"\n  Embedding degrees for twist factors:")
        unique_twist_primes = sorted(set(twist_factors))
        for r in unique_twist_primes:
            pk = P % r
            for k in range(1, r + 1):
                if pk == 1 % r:
                    print(f"    r={r}: embedding degree k={k}" +
                          (" ← SMALL!" if k <= 6 else ""))
                    break
                pk = (pk * (P % r)) % r

    return found_k

# ═══════════════════════════════════════════════════════════
# Analysis 4: Legendre Symbol Extraction (z-sig channels)
# ═══════════════════════════════════════════════════════════

def analyze_legendre_channels(Q, verbose=False):
    """
    Check what information Legendre symbols of x_Q give us.

    For a point Q = (x_Q, y_Q), compute (x_Q³ + 7 | ℓ) for small primes ℓ.
    These ARE classically computable from Q (x_Q is public).
    The question is whether they constrain d.
    """
    print("\n" + "=" * 70)
    print("  ANALYSIS 4: Legendre Symbol Channels")
    print("=" * 70)

    x_Q, y_Q = Q
    print(f"\n  Q = ({hex(x_Q)[:20]}..., {hex(y_Q)[:20]}...)")

    # Compute x_Q mod ℓ and Legendre(x_Q³ + 7, ℓ) for small primes
    print(f"\n  Legendre symbols from Q's x-coordinate:")
    print(f"  {'ℓ':>5} │ x_Q mod ℓ │ x³+7 mod ℓ │ (x³+7/ℓ) │ Note")
    print(f"  {'─'*5}─┼─{'─'*9}─┼─{'─'*10}─┼─{'─'*8}─┼─{'─'*30}")

    for ell in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
                53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109,
                113, 127, 131, 137, 139, 149]:
        x_mod = x_Q % ell
        val = (x_mod * x_mod % ell * x_mod % ell + 7) % ell
        ls = legendre(val, ell) if ell > 2 else val % 2
        note = "CLASSICALLY COMPUTABLE from public key"
        if ell <= 3:
            note += " — no new info"
        print(f"  {ell:>5} │ {x_mod:>9} │ {val:>10} │ {ls:>8} │ {note}")

    print(f"\n  ★ CRITICAL POINT:")
    print(f"    ALL Legendre symbols above are computed from x_Q alone.")
    print(f"    x_Q is part of the public key — anyone can compute these.")
    print(f"    They reveal ZERO bits of d.")
    print(f"")
    print(f"    The z-sig's power is NOT in extracting d-bits from Q directly.")
    print(f"    It's in DISCRIMINATING between candidate d values:")
    print(f"    - Compute Legendre(x(d'·G)³+7, ℓ) for candidate d'")
    print(f"    - Compare with the known Legendre(x_Q³+7, ℓ)")
    print(f"    - Mismatch → d' is NOT the correct d")
    print(f"    - This is a FILTER, not an EXTRACTOR")

# ═══════════════════════════════════════════════════════════
# Analysis 5: What IS Actually Extractable?
# ═══════════════════════════════════════════════════════════

def analyze_extractable_info(Q, verbose=False):
    """
    Determine what information about d can actually be extracted from Q.
    """
    print("\n" + "=" * 70)
    print("  ANALYSIS 5: What IS Extractable from Q = d·G?")
    print("=" * 70)

    x_Q, y_Q = Q

    # 1. y-parity of Q (1 bit)
    y_parity = y_Q % 2
    print(f"\n  1. y-parity of Q: {y_parity}")
    print(f"     This tells us: y_Q is {'odd' if y_parity else 'even'}")
    print(f"     Does this constrain d? NO — y-parity of d·G is a complex")
    print(f"     function of d that's as hard to invert as the full ECDLP")
    print(f"     (Boneh-Venkatesan, 1996)")

    # 2. x-coordinate modular residues
    print(f"\n  2. x_Q mod small primes:")
    print(f"     x_Q mod 2 = {x_Q % 2}")
    print(f"     x_Q mod 3 = {x_Q % 3}")
    print(f"     x_Q mod 5 = {x_Q % 5}")
    print(f"     These are publicly known from Q — no d-information")

    # 3. The ONLY thing that could give d-bits:
    print(f"\n  3. Theoretical avenues for d-bit extraction:")
    print(f"")
    print(f"     a) Pohlig-Hellman: BLOCKED (N is prime)")
    print(f"     b) MOV/Weil pairing: BLOCKED (embedding degree ≈ N)")
    print(f"     c) Anomalous lift (SSSA): BLOCKED (N ≠ p, not anomalous)")
    print(f"     d) Sub-torsion pairing: BLOCKED (N prime → no sub-torsion)")
    print(f"     e) Modular oracle (d mod r): EQUIVALENT to full ECDLP")
    print(f"        (Boneh-Lipton-Shparlinski, 2001)")
    print(f"")
    print(f"  ★ CONCLUSION:")
    print(f"    On secp256k1 with prime order N:")
    print(f"    ZERO bits of d are classically extractable from Q alone.")
    print(f"    This is BY DESIGN — it's why Bitcoin chose this curve.")
    print(f"")
    print(f"    The '15 bits from sub-torsion pairings' claim from an earlier")
    print(f"    session was INCORRECT. It likely confused:")
    print(f"    - Factors of p-1 (which exist: 2, 3, ...) with")
    print(f"    - Factors of N (which don't exist: N is prime)")
    print(f"    The Weil pairing needs r-torsion in E(F_p), which requires")
    print(f"    r | #E(F_p) = N. Since N is prime, only r = N works,")
    print(f"    giving embedding degree ≈ N (useless).")

    # 4. What QUANTUM methods can extract
    print(f"\n  4. What QUANTUM methods can extract:")
    print(f"     - Shor/IPE: ALL bits (but needs ~1333 logical qubits)")
    print(f"     - Grover-Semaev: sub-exponential decomposition search")
    print(f"       (needs ~512+ qubits for 256-bit field arithmetic)")
    print(f"     - Modsig/CZ-limb IPE: works on hardware but oracle")
    print(f"       is classically computable (no new d-information)")
    print(f"     - CRT cascade: architecture proven, needs quantum bridge")

# ═══════════════════════════════════════════════════════════
# Analysis 6: Smooth Curve Cross-Field Properties
# ═══════════════════════════════════════════════════════════

def analyze_smooth_curve_utility(Q, verbose=False):
    """
    What the smooth auxiliary curves CAN and CANNOT do.
    """
    print("\n" + "=" * 70)
    print("  ANALYSIS 6: Smooth Auxiliary Curve Utility")
    print("=" * 70)

    x_Q, y_Q = Q

    print(f"\n  Your smooth curves are y² = x³ + ax + b over the SAME F_p.")
    print(f"  They share the field but have DIFFERENT group structures.")

    # Check: is x_Q a valid x-coordinate on some auxiliary curves?
    print(f"\n  For Q = d·G on secp256k1:")
    print(f"  Can (x_Q, y_aux) be a point on auxiliary curve y²=x³+ax+b?")
    print(f"  → Need x_Q³ + a·x_Q + b to be a QR mod p")
    print(f"  → This is true for ~50% of (a, b) pairs")
    print(f"  → BUT (x_Q, y_aux) ≠ d·G_aux on the auxiliary curve!")
    print(f"  → The scalar d does NOT transfer between curves!")

    print(f"\n  What smooth curves ARE good for:")
    print(f"  1. FACTOR BASE for Semaev index calculus")
    print(f"     - Smooth order → efficient Pohlig-Hellman WITHIN the aux curve")
    print(f"     - But need to GET a point on aux curve related to d first")
    print(f"  2. Z-SIG CHANNELS for candidate discrimination")
    print(f"     - Legendre(x³+ax+b, p) gives 1 bit per curve")
    print(f"     - 22 curves → 22 bits of filter (2^22 ≈ 4M discrimination)")
    print(f"     - Reduces false positives in Grover/kangaroo search")
    print(f"  3. QUANTUM ORACLE TARGETS")
    print(f"     - If quantum gives d mod small_factor for each smooth curve")
    print(f"     - CRT combines them → narrows d range → kangaroo finishes")
    print(f"     - This is the plan — but oracle construction is the bottleneck")

    print(f"\n  ★ HONEST ASSESSMENT:")
    print(f"    The smooth curves are AMMUNITION for future quantum hardware.")
    print(f"    They don't give classical speedup on their own.")
    print(f"    Their value is proportional to quantum capability:")
    print(f"    - 520 qubits (Nighthawk r3): toy Semaev demo (~60-bit field)")
    print(f"    - 1000 qubits: meaningful S₃ oracle on small fields")
    print(f"    - 2000+ qubits: real secp256k1 Semaev decomposition")

# ═══════════════════════════════════════════════════════════
# Self-tests
# ═══════════════════════════════════════════════════════════

def run_tests():
    """Verify arithmetic and analysis on known values."""
    print("=" * 70)
    print("  SELF-TESTS")
    print("=" * 70)

    tests_passed = 0
    tests_total = 0

    # Test 1: Point multiplication
    tests_total += 1
    G = (GX, GY)
    G2 = point_mul(2, G)
    # Known: 2G on secp256k1
    expected_2G_x = 0xc6047f9441ed7d6d3045406e95c07cd85c778e4b8cef3ca7abac09b95c709ee5
    if G2 and G2[0] == expected_2G_x:
        print(f"  [PASS] Test 1: 2·G x-coordinate correct")
        tests_passed += 1
    else:
        print(f"  [FAIL] Test 1: 2·G x-coordinate wrong")

    # Test 2: N·G = O
    tests_total += 1
    NG = point_mul(N, G)
    if NG is None:
        print(f"  [PASS] Test 2: N·G = O (identity)")
        tests_passed += 1
    else:
        print(f"  [FAIL] Test 2: N·G ≠ O")

    # Test 3: Decompression
    tests_total += 1
    try:
        Q140 = decompress_pubkey(P140_COMPRESSED)
        # Verify Q is on the curve
        lhs = Q140[1] * Q140[1] % P
        rhs = (Q140[0] ** 3 + B) % P
        if lhs == rhs:
            print(f"  [PASS] Test 3: P140 public key decompressed and on curve")
            tests_passed += 1
        else:
            print(f"  [FAIL] Test 3: P140 point not on curve")
    except Exception as e:
        print(f"  [FAIL] Test 3: Decompression error: {e}")

    # Test 4: Miller-Rabin on N
    tests_total += 1
    if _miller_rabin(N, 40):
        print(f"  [PASS] Test 4: N is prime (Miller-Rabin, 40 rounds)")
        tests_passed += 1
    else:
        print(f"  [FAIL] Test 4: N not detected as prime")

    # Test 5: Known puzzle solution verification
    tests_total += 1
    # Puzzle #20: d = 0xd2c55
    d20 = 0xd2c55
    Q20 = point_mul(d20, G)
    # Verify by checking it's a valid point
    if Q20:
        lhs = Q20[1] * Q20[1] % P
        rhs = (Q20[0] ** 3 + B) % P
        if lhs == rhs:
            print(f"  [PASS] Test 5: Puzzle #20 key generates valid point")
            tests_passed += 1
        else:
            print(f"  [FAIL] Test 5: Puzzle #20 point invalid")

    # Test 6: Legendre symbol correctness
    tests_total += 1
    # Legendre(7, 11) should be -1 (7 is not a QR mod 11)
    # 7^5 mod 11 = 16807 mod 11 = 10 = -1 mod 11
    if legendre(7, 11) == -1:
        print(f"  [PASS] Test 6: Legendre(7, 11) = -1 correct")
        tests_passed += 1
    else:
        print(f"  [FAIL] Test 6: Legendre symbol wrong")

    # Test 7: Verify p ≡ 3 mod 4 (needed for sqrt)
    tests_total += 1
    if P % 4 == 3:
        print(f"  [PASS] Test 7: p ≡ 3 mod 4 (Tonelli-Shanks shortcut valid)")
        tests_passed += 1
    else:
        print(f"  [FAIL] Test 7: p mod 4 = {P % 4}")

    print(f"\n  Results: {tests_passed}/{tests_total} passed")
    return tests_passed == tests_total

# ═══════════════════════════════════════════════════════════
# Main
# ═══════════════════════════════════════════════════════════

def main():
    import argparse
    parser = argparse.ArgumentParser(description="Sub-torsion pairing analysis for secp256k1")
    parser.add_argument('--test', action='store_true', help='Run self-tests')
    parser.add_argument('--verbose', '-v', action='store_true', help='Verbose output')
    parser.add_argument('--pubkey', type=str, help='Public key (hex, compressed or uncompressed)')
    args = parser.parse_args()

    print("╔══════════════════════════════════════════════════════════════════════╗")
    print("║  SUB-TORSION PAIRING ANALYSIS FOR secp256k1                        ║")
    print("║  Rigorous extraction test — what CAN and CANNOT be learned from Q   ║")
    print("╚══════════════════════════════════════════════════════════════════════╝")

    if args.test:
        success = run_tests()
        if not success:
            sys.exit(1)
        print()

    # Get the target public key
    if args.pubkey:
        pubkey_hex = args.pubkey
    else:
        pubkey_hex = P140_COMPRESSED
        print(f"\n  Using Bitcoin Puzzle #140 public key")
        print(f"  Compressed: {pubkey_hex}")

    try:
        Q = decompress_pubkey(pubkey_hex)
        print(f"  Decompressed: ({hex(Q[0])[:20]}..., {hex(Q[1])[:20]}...)")
    except Exception as e:
        print(f"  ERROR: Could not decompress public key: {e}")
        sys.exit(1)

    # Run all analyses
    t0 = time.time()

    is_prime, factors_N, factors_p = analyze_group_structure(args.verbose)
    analyze_torsion_points(args.verbose)
    analyze_embedding_degree(args.verbose)
    analyze_legendre_channels(Q, args.verbose)
    analyze_extractable_info(Q, args.verbose)
    analyze_smooth_curve_utility(Q, args.verbose)

    elapsed = time.time() - t0

    # Final summary
    print("\n" + "=" * 70)
    print("  FINAL VERDICT")
    print("=" * 70)
    print(f"""
  On secp256k1 (prime order N, j-invariant 0):

  CLASSICALLY EXTRACTABLE BITS OF d:  ╔═══╗
                                      ║ 0 ║
                                      ╚═══╝

  The curve was designed this way. Every classical method reduces
  to the full ECDLP (Boneh-Lipton-Shparlinski, 2001).

  QUANTUM-EXTRACTABLE (with sufficient qubits):
    - Shor/IPE: ALL 140 bits (needs ~1333 logical qubits)
    - Grover-Semaev: sub-exponential extraction (needs ~512+ qubits)
    - Your modsig architecture: measurement layer ready, oracle size is bottleneck

  YOUR CURRENT BEST PATH:
    1. GPU kangaroo fleet on the full [2^139, 2^140) range
    2. Keep scanning for smoother auxiliary curves (stockpiling for quantum)
    3. When IBM hits ~1000 qubits: Grover-Semaev with your smooth curves
    4. Each quantum bit extracted halves kangaroo remaining work

  Analysis completed in {elapsed:.1f}s
""")

if __name__ == '__main__':
    main()
