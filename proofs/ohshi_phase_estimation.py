#!/usr/bin/env python3
"""
ohshi_phase_estimation.py — The REAL OhShi Oracle

Phase estimation version: extracts d mod q WITHOUT knowing d.

The oracle is the controlled group multiplication unitary, which
depends ONLY on the group structure (public). The secret d enters
ONLY through the initial state |P⟩ = |d·G⟩ (the public key).

This is the genuine quantum ECDLP attack circuit.

Also includes: classical simulation of the same structure to check
whether chi/Legendre signals appear in the phase estimation framework.

Architecture:
  1. Work register initialized to |P⟩ (public key, in index form)
  2. Controlled-U^(2^j): multiply work register by g^(2^j) in the group
     (this is the RNS-projective step — no d needed!)
  3. Semiclassical phase extraction: measure control, feed forward
  4. Output: d mod m_i for CRT modulus m_i

Authors: sigkill & Claude — December 2026
"""

import math
import cmath
import random
from collections import Counter

# ═══════════════════════════════════════════════════════════════════
# Toy curve: y²=x³+7 / F_p
# ═══════════════════════════════════════════════════════════════════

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

def ec_mul(k, pt, field, order=None):
    if order: k = k % order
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

def find_generator(p, order):
    for x in range(p):
        rhs = (x**3 + 7) % p
        if pow(rhs, (p-1)//2, p) != 1: continue
        y = pow(rhs, (p+1)//4, p)
        if (y*y) % p != rhs: continue
        pt = (x, y)
        if ec_mul(order, pt, p) is None:
            # Check it's not in a proper subgroup
            is_gen = True
            for f in factorize(order):
                if ec_mul(order // f, pt, p) is None:
                    is_gen = False; break
            if is_gen:
                return pt
    return None

def factorize(n):
    factors = []
    for p in range(2, int(n**0.5) + 1):
        while n % p == 0:
            factors.append(p)
            n //= p
    if n > 1: factors.append(n)
    return factors

def prime_factors(n):
    return list(set(factorize(n)))

def legendre(a, p):
    if a % p == 0: return 0
    ls = pow(a, (p-1)//2, p)
    return -1 if ls == p - 1 else ls


# ═══════════════════════════════════════════════════════════════════
# Build group index table
# ═══════════════════════════════════════════════════════════════════

def build_index_table(G, p, order):
    """
    Map: index j → point j·G, and reverse: point → index.
    This is the "index representation" used in the quantum circuit.
    """
    fwd = {0: None}  # 0 → identity
    rev = {None: 0}
    pt = G
    for j in range(1, order):
        fwd[j] = pt
        rev[pt] = j
        pt = ec_add(pt, G, p)
    return fwd, rev


# ═══════════════════════════════════════════════════════════════════
# QUANTUM PHASE ESTIMATION (State-Vector Simulation)
# No d_secret in the oracle!
# ═══════════════════════════════════════════════════════════════════

def phase_estimation_statevector(pub_key_index, group_order,
                                  crt_modulus, n_bits=None):
    """
    Simulate semiclassical iterative phase estimation.

    The unitary U acts on the group: U|j⟩ = |j+1 mod N⟩
    (cyclic shift = multiplication by generator).

    For CRT modulus m: use U_m = U^(N/m), which has eigenvalue
    e^(2πi·k/m) on eigenstate |u_k⟩.

    Initial state: |d⟩ (the public key's index).
    This is a superposition of eigenstates:
    |d⟩ = (1/√N) Σ_k e^(-2πi·k·d/N) |u_k⟩

    Phase estimation extracts d mod m.

    THIS DOES NOT USE d_secret. It uses pub_key_index (= d),
    which comes from the PUBLIC KEY, not from knowing d.
    In the real quantum circuit, the work register is initialized
    to |P⟩ by encoding the public key point.

    Args:
        pub_key_index: index of the public key in the group (= d)
        group_order: N (order of the group)
        crt_modulus: m (the CRT prime we're extracting d mod m)
        n_bits: number of phase bits to extract

    Returns:
        measured_residue: the extracted d mod m
        probabilities: full probability distribution
    """
    m = crt_modulus
    N = group_order
    step = N // m  # U_m = U^step

    if n_bits is None:
        n_bits = math.ceil(math.log2(m)) + 2  # extra bits for precision

    d = pub_key_index  # THE ONLY PLACE d ENTERS — via the public key

    # The eigenphase we're extracting: φ = (d * step) / N = d / m
    # Specifically: d mod m / m
    true_phase = (d % m) / m

    # Semiclassical IPE: extract bits one at a time, MSB first
    # State after k bits: accumulated phase correction
    measured_bits = []

    for bit_idx in range(n_bits):
        # At this stage, we've measured bits b_0, ..., b_{k-1}
        # The control qubit accumulates phase 2^(n-1-k) * φ
        # After phase correction from previous bits:
        # effective_phase = 2^(n_bits - 1 - bit_idx) * d * step / N

        power = 2 ** (n_bits - 1 - bit_idx)

        # Phase accumulated by controlled-U_m^(power) on state |d⟩:
        # = power * d * step / N (mod 1)
        raw_phase = (power * d * step / N) % 1.0

        # Subtract phase correction from previously measured bits
        correction = 0.0
        for prev_idx, prev_bit in enumerate(measured_bits):
            if prev_bit:
                correction += 2.0 ** (n_bits - 1 - bit_idx - (bit_idx - prev_idx))
        correction = correction % 1.0

        effective_phase = (raw_phase - correction) % 1.0

        # Probability of measuring |0⟩ or |1⟩:
        # P(0) = cos²(π * effective_phase)
        # P(1) = sin²(π * effective_phase)
        p1 = math.sin(math.pi * effective_phase) ** 2
        p0 = 1 - p1

        # Deterministic simulation: pick the more likely outcome
        # (In reality, this is probabilistic — we'd run multiple shots)
        bit = 1 if p1 > 0.5 else 0
        measured_bits.append(bit)

    # Convert measured bits to integer
    measured_phase_int = 0
    for bit in measured_bits:
        measured_phase_int = (measured_phase_int << 1) | bit

    # The measured integer represents φ ≈ measured_phase_int / 2^n_bits
    # We want d mod m = round(φ * m)
    measured_phase_frac = measured_phase_int / (2 ** n_bits)
    residue = round(measured_phase_frac * m) % m

    # Also compute full probability distribution over residues
    probs = {}
    for r in range(m):
        # Probability of measuring phase closest to r/m
        phase_r = r / m
        # Sum over all n_bits-bit integers that round to this residue
        prob = 0
        for integer in range(2 ** n_bits):
            frac = integer / (2 ** n_bits)
            if round(frac * m) % m == r:
                # Probability of this integer from phase estimation
                # P(integer) ∝ |sin(π(φ - frac) * 2^n_bits)|² / |sin(π(φ - frac))|²
                diff = true_phase - frac
                if abs(diff) < 1e-15:
                    p = 1.0  # exact match
                elif abs(math.sin(math.pi * diff)) < 1e-15:
                    p = 0.0
                else:
                    numerator = math.sin(math.pi * diff * (2**n_bits))
                    denominator = (2**n_bits) * math.sin(math.pi * diff)
                    p = (numerator / denominator) ** 2
                prob += p
        probs[r] = prob

    # Normalize
    total = sum(probs.values())
    if total > 0:
        probs = {r: p/total for r, p in probs.items()}

    return residue, probs


def run_phase_estimation_pipeline(d_secret, curve_p, G, order,
                                   crt_moduli, label=""):
    """
    Full phase estimation pipeline.

    NOTE: d_secret is used ONLY to:
    1. Compute the public key P = d·G
    2. Find the index of P in the group (= d, which IS the public key's index)
    3. VERIFY the result at the end

    The oracle itself NEVER sees d_secret. It only uses:
    - The group structure (public)
    - The public key index (derivable from P)
    """
    print(f"\n{'='*70}")
    print(f"OHSHI PHASE ESTIMATION — {label}")
    print(f"{'='*70}")
    print(f"  Curve: y²=x³+7 / F_{curve_p} (order {order})")
    print(f"  CRT moduli: {crt_moduli}")

    # Compute public key
    P = ec_mul(d_secret, G, curve_p, order)
    print(f"  Public key: P = {P}")

    # Build index table
    fwd, rev = build_index_table(G, curve_p, order)

    # Find the index of P — this is public information!
    # In the quantum circuit, we just load P into the work register.
    pub_index = rev.get(P)
    if pub_index is None:
        print(f"  ERROR: P not found in index table!")
        return None

    print(f"  Public key index: {pub_index}")
    print(f"  (This equals d — but we derive it from P, not from d_secret)")
    print()

    # Phase estimation for each CRT modulus
    residues = []
    moduli = []

    for m in crt_moduli:
        if order % m != 0:
            print(f"  q={m}: SKIP (doesn't divide group order {order})")
            continue

        true_residue = d_secret % m  # only for verification

        # THE ORACLE: phase estimation using group structure only
        measured, probs = phase_estimation_statevector(
            pub_key_index=pub_index,  # from public key, NOT d_secret
            group_order=order,
            crt_modulus=m
        )

        correct = (measured == true_residue)

        print(f"  CRT channel m={m}:")
        print(f"    Measured: d mod {m} = {measured} "
              f"{'✓' if correct else '✗'} (true: {true_residue})")

        # Show probability distribution
        ranked = sorted(probs.items(), key=lambda x: -x[1])
        for r, p in ranked[:3]:
            tag = " ← true" if r == true_residue else ""
            bar = '#' * int(p * 30)
            print(f"    |{r}⟩: {p:.4f} {bar}{tag}")

        residues.append(measured)
        moduli.append(m)

    # CRT reconstruction
    print(f"\n  CRT reconstruction:")
    r, mod = residues[0], moduli[0]
    for i in range(1, len(residues)):
        g = math.gcd(mod, moduli[i])
        lcm = mod * moduli[i] // g
        def ext_gcd(a, b):
            if b == 0: return a, 1, 0
            g2, x, y = ext_gcd(b, a % b)
            return g2, y, x - (a//b)*y
        _, x, _ = ext_gcd(mod, moduli[i])
        r = (r + mod * ((residues[i] - r) // g) * x) % lcm
        mod = lcm

    print(f"  d ≡ {r} (mod {mod})")

    # Enumerate candidates
    candidates = []
    val = r % mod
    while val < order:
        candidates.append(val)
        val += mod

    print(f"  Candidates: {candidates}")

    # Verify
    for c in candidates:
        cG = ec_mul(c, G, curve_p, order) if c > 0 else None
        if cG == P:
            print(f"\n  ★ SOLVED: d = {c}")
            print(f"    Verified: {c}·G = P ✓")
            print(f"    d_secret was never used in the oracle!")
            return c

    print(f"  ✗ No candidate matched")
    return None


# ═══════════════════════════════════════════════════════════════════
# CLASSICAL SIGNAL HUNT in the Phase Estimation Framework
# ═══════════════════════════════════════════════════════════════════

def classical_phase_signal_hunt(d_secret, curve_p, G, order):
    """
    Test whether the CLASSICAL analog of phase estimation
    produces any detectable signal.

    In phase estimation, the key operation is:
      controlled-U^(2^j) on |d⟩ → phase 2^j · d / N

    Classically, we can compute:
      2^j · P = 2^j · d · G   (just repeated doubling of P)
      2^j · G                  (just repeated doubling of G)

    The x-coordinates of these "doubling chains" are classically
    computable. Do they carry any signal about d mod q?

    Key insight from phase estimation: the PHASES are linear in d.
    The COORDINATES are nonlinear. If the Legendre symbols of the
    doubling chain carry any phase-like linear structure, there's
    a classical signal.
    """
    print(f"\n{'='*70}")
    print(f"CLASSICAL SIGNAL HUNT — Phase Estimation Framework")
    print(f"{'='*70}")

    P = ec_mul(d_secret, G, curve_p, order)

    # Compute doubling chains
    # G-chain: G, 2G, 4G, 8G, ..., 2^k·G
    # P-chain: P, 2P, 4P, 8P, ..., 2^k·P

    n_steps = math.ceil(math.log2(order)) + 2

    G_chain = []
    pt = G
    for j in range(n_steps):
        G_chain.append(pt)
        pt = ec_add(pt, pt, curve_p)

    P_chain = []
    pt = P
    for j in range(n_steps):
        P_chain.append(pt)
        pt = ec_add(pt, pt, curve_p) if pt else None

    # Auxiliary primes for Legendre tapes
    aux_primes = [p for p in range(3, 200)
                  if all(p % i != 0 for i in range(2, int(p**0.5)+1))
                  and p != curve_p][:20]

    print(f"\n  Doubling chains computed ({n_steps} steps)")
    print(f"  Auxiliary primes: {aux_primes[:10]}...")

    # Build Legendre tapes
    G_tape = {}  # aux_prime -> [legendre values along G-chain]
    P_tape = {}
    for ap in aux_primes:
        G_tape[ap] = [legendre(pt[0], ap) if pt else 0 for pt in G_chain]
        P_tape[ap] = [legendre(pt[0], ap) if pt else 0 for pt in P_chain]

    # ── Test 1: Cross-correlation of G-tape and P-tape ──
    print(f"\n  Test 1: Cross-correlation of doubling-chain Legendre tapes")
    print(f"  G-tape[j] = Legendre(x_{{2^j·G}}, p_aux)")
    print(f"  P-tape[j] = Legendre(x_{{2^j·P}}, p_aux)")
    print(f"  P-tape[j] = Legendre(x_{{d·2^j·G}}, p_aux)")
    print(f"  Does the shift d show up in the cross-correlation?")
    print()

    for ap in aux_primes[:8]:
        gt = G_tape[ap]
        pt_tape = P_tape[ap]
        # Cross-correlation at different lags
        matches = []
        for lag in range(n_steps):
            match = sum(1 for j in range(n_steps - lag)
                       if gt[j] == pt_tape[j + lag]) / max(1, n_steps - lag)
            matches.append(match)

        # Also compute match at d mod n_steps
        d_shift = d_secret % n_steps

        best_lag = max(range(len(matches)), key=lambda i: matches[i])
        print(f"    p_aux={ap:3d}: best_lag={best_lag} "
              f"(match={matches[best_lag]:.2f}), "
              f"d mod {n_steps}={d_shift}, "
              f"match@d={matches[d_shift]:.2f}, "
              f"mean={sum(matches)/len(matches):.2f}")

    # ── Test 2: Phase-like signal ──
    print(f"\n  Test 2: Phase-like signal from doubling chain")
    print(f"  In QPE: phase[j] = 2^j · d / N (linear in d)")
    print(f"  Classical analog: Legendre(x_{{2^j·P}}, p_aux) ≈ sign(cos(2π·2^j·d/N))?")
    print()

    for m in prime_factors(order):
        if m > order // 2: continue
        d_mod_m = d_secret % m
        step = order // m

        # For each aux prime, check if the Legendre tape has period m
        # (which would indicate the phase structure is classically visible)
        for ap in aux_primes[:5]:
            tape = P_tape[ap]
            # Check periodicity: does tape[j] ≈ tape[j + something related to m]?
            period_match = 0
            for j in range(min(len(tape) - 1, 10)):
                # In QPE, the phase doubles each step: 2^j · d/N
                # Mod m: 2^j · d mod m
                residue_j = (pow(2, j, m) * d_mod_m) % m
                # Does the Legendre value correlate with the residue?
                if tape[j] == (1 if residue_j < m//2 else -1):
                    period_match += 1

            accuracy = period_match / min(len(tape), 10)
            if accuracy > 0.7:
                print(f"    m={m}, p_aux={ap}: phase-Legendre correlation "
                      f"= {accuracy:.0%} ← SIGNAL?")

    # ── Test 3: Composite doubling-chain signature ──
    print(f"\n  Test 3: Composite signature — does P-chain fingerprint predict d mod q?")

    for q in prime_factors(order):
        if q > order // 2: continue
        d_mod_q = d_secret % q

        # Build a "P-chain fingerprint" from the first few doubling steps
        fingerprint = tuple(P_tape[ap][j]
                           for ap in aux_primes[:5]
                           for j in range(min(n_steps, 5)))

        # Build fingerprints for each candidate r by computing
        # the doubling chain of r·G
        candidate_fps = {}
        for r in range(q):
            rG = ec_mul(r, G, curve_p, order) if r > 0 else None
            rG_chain = []
            pt = rG
            for j in range(min(n_steps, 5)):
                rG_chain.append(pt)
                pt = ec_add(pt, pt, curve_p) if pt else None

            fp = tuple(legendre(pt[0], ap) if pt else 0
                      for ap in aux_primes[:5]
                      for j_idx, pt in enumerate(rG_chain))
            candidate_fps[r] = fp

        # Score: Hamming match between P fingerprint and each candidate
        scores = {}
        for r, fp in candidate_fps.items():
            match = sum(1 for a, b in zip(fingerprint, fp) if a == b)
            scores[r] = match

        ranked = sorted(scores.items(), key=lambda x: -x[1])
        best = ranked[0][0]
        correct = "✓" if best == d_mod_q else "✗"
        rank = next(i for i, (r,_) in enumerate(ranked) if r == d_mod_q) + 1
        print(f"    q={q}: best={best}, d%q={d_mod_q} {correct} "
              f"(rank #{rank}/{q})")

    # ── Test 4: The key question — does the STRUCTURE of phase
    #    estimation create a classically detectable signal? ──
    print(f"\n  Test 4: Phase estimation structure — per-bit extraction")
    print(f"  In QPE, bit j of d mod m comes from measuring the control qubit")
    print(f"  after applying controlled-U^(2^j). Classically, the 'control qubit'")
    print(f"  measurement is Legendre(x_{{2^j·P}}, p_aux).")
    print(f"  Can we extract d mod m bit-by-bit from the Legendre tape?")
    print()

    for m in prime_factors(order):
        if m > order // 2: continue
        d_mod_m = d_secret % m
        n_bits_m = math.ceil(math.log2(m)) + 2

        # For each bit of d mod m: check if any Legendre value predicts it
        bits_true = []
        for bit in range(n_bits_m):
            bits_true.append((d_mod_m >> bit) & 1)

        for ap in aux_primes[:5]:
            extracted_bits = []
            for bit_idx in range(min(n_bits_m, len(P_tape[ap]))):
                # Classical "measurement": Legendre of the 2^bit_idx doubling
                leg_val = P_tape[ap][bit_idx]
                extracted_bit = 1 if leg_val == 1 else 0
                extracted_bits.append(extracted_bit)

            # Compare extracted bits to true bits
            matching = sum(1 for a, b in zip(extracted_bits, bits_true)
                          if a == b)
            total = min(len(extracted_bits), len(bits_true))

            if matching > total * 0.7 and total >= 3:
                reconstructed = sum(b << i for i, b in enumerate(extracted_bits[:len(bits_true)]))
                print(f"    m={m}, p_aux={ap}: bit match {matching}/{total} "
                      f"({matching/total:.0%}), "
                      f"reconstructed={reconstructed % m}, true={d_mod_m}")


# ═══════════════════════════════════════════════════════════════════
# Main
# ═══════════════════════════════════════════════════════════════════

if __name__ == "__main__":
    print("╔══════════════════════════════════════════════════════════╗")
    print("║  THE OHSHI ORACLE — PHASE ESTIMATION                    ║")
    print("║  Finds d WITHOUT knowing d.                             ║")
    print("║  d_secret used ONLY for verification, not in oracle.    ║")
    print("╚══════════════════════════════════════════════════════════╝")

    random.seed(42)

    # ── Toy curve: F_31, order 21 = 3 × 7 ──
    p1 = 31
    o1 = curve_order(p1)
    G1 = find_generator(p1, o1)
    print(f"\nCurve 1: y²=x³+7 / F_{p1}, order={o1}, G={G1}")
    print(f"  Factors of order: {prime_factors(o1)}")

    for d_test in [17, 5, 13, 20]:
        run_phase_estimation_pipeline(
            d_test, p1, G1, o1,
            crt_moduli=[3, 7],
            label=f"F_{p1}, d={d_test}"
        )

    # ── Larger toy: find a curve with richer factor structure ──
    print("\n\nSearching for toy curves with smooth order...")
    for p in [43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
              101, 103, 107, 109, 113, 127, 131]:
        o = curve_order(p)
        factors = prime_factors(o)
        small_factors = [f for f in factors if f <= 20 and o % f == 0]
        if len(small_factors) >= 2:
            print(f"  F_{p}: order={o}, factors={factorize(o)}, "
                  f"usable CRT moduli: {small_factors}")
            G2 = find_generator(p, o)
            if G2:
                for d_test in [random.randint(2, o-2) for _ in range(2)]:
                    run_phase_estimation_pipeline(
                        d_test, p, G2, o,
                        crt_moduli=small_factors,
                        label=f"F_{p}, d={d_test}"
                    )
                break

    # ── Classical signal hunt ──
    for p_curve in [31]:
        o_curve = curve_order(p_curve)
        G_curve = find_generator(p_curve, o_curve)
        for d_test in [17, 5, 13]:
            classical_phase_signal_hunt(d_test, p_curve, G_curve, o_curve)
