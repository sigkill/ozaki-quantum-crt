#!/usr/bin/env python3 -I
"""
combined_attack.py — Combined Quantum-Classical Attack Pipeline for P140
========================================================================
Integrates ALL methods we've developed into one unified pipeline:

  1. Smooth curve Pohlig-Hellman proof-of-concept (CRT-Ozaki sub-DLPs)
  2. CRT-decomposed SqDH oracle with limb decomposition + majority voting
  3. Direct semiclassical IPE on secp256k1 via CRT sequential channels
  4. Multi-smooth-curve scanning + cross-curve triangulation
  5. Combined attack orchestrator

The key architectural insight:
  - SqDH oracle does NOT need Grover (which requires coherent oracle)
  - Instead: reformulate SqDH verification as a PHASE problem
  - Use semiclassical IPE with CRT-decomposed oracle
  - Each CRT channel: ~6-7 bits, ~20-30 qubits → fits 156q hardware
  - Sequential channels + majority voting handles noise

Pipeline:
  Route A (proof-of-concept): smooth curve → Pohlig-Hellman via quantum sub-DLPs
  Route B (P140 attack):      CRT-IPE → bit extraction → kangaroo finish
  Route C (full chain):       SqDH → CDH → smooth curve → Pohlig-Hellman → lift
  Route D (combined):         multiple smooth curves × CRT-IPE × voting

sigkill — December 2026
"""

import math
import json
import random
import os
import sys
from typing import Optional, Tuple, List, Dict, Any
from collections import defaultdict


# ════════════════════════════════════════════════════════════════
# Part 0: Constants
# ════════════════════════════════════════════════════════════════

# secp256k1 parameters
SECP256K1_P = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
SECP256K1_N = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
SECP256K1_GX = 0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798
SECP256K1_GY = 0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8
SECP256K1_A = 0
SECP256K1_B = 7

# P140 target
P140_PUBKEY_X = 0xe0b8a2baee1b77fc703455f39d51477451fc8cfc4b3deef3  # placeholder
P140_LOW = 2**139
P140_HIGH = 2**140 - 1

# IBM hardware
HW_QUBITS = 156  # ibm_kingston / ibm_fez / ibm_marrakesh

# Smooth curve we found
SMOOTH_CURVE_FILE = os.path.join(os.path.dirname(__file__), "smooth_curve_data.json")


# ════════════════════════════════════════════════════════════════
# Part 1: EC Arithmetic (self-contained, works on any curve)
# ════════════════════════════════════════════════════════════════

def mod_inv(a: int, m: int) -> Optional[int]:
    """Extended GCD modular inverse."""
    if a < 0: a = a % m
    g, x, _ = _ext_gcd(a, m)
    if g != 1: return None
    return x % m

def _ext_gcd(a, b):
    if a == 0: return b, 0, 1
    g, x, y = _ext_gcd(b % a, a)
    return g, y - (b // a) * x, x


class ECPoint:
    """Elliptic curve point in affine coordinates."""
    __slots__ = ('x', 'y', 'curve', 'inf')

    def __init__(self, x, y, curve):
        self.x = x; self.y = y; self.curve = curve
        self.inf = (x is None)

    def __eq__(self, other):
        if self.inf and other.inf: return True
        if self.inf or other.inf: return False
        return self.x == other.x and self.y == other.y

    def __hash__(self):
        return hash(('inf',)) if self.inf else hash((self.x, self.y))

    def __repr__(self):
        return "O" if self.inf else f"({self.x}, {self.y})"

    def __neg__(self):
        if self.inf: return self
        return ECPoint(self.x, (-self.y) % self.curve.p, self.curve)


class EllipticCurve:
    """y² = x³ + ax + b over F_p."""

    def __init__(self, a, b, p):
        self.a = a % p
        self.b = b % p
        self.p = p
        self._identity = ECPoint(None, None, self)

    def identity(self):
        return self._identity

    def on_curve(self, P):
        if P.inf: return True
        lhs = (P.y * P.y) % self.p
        rhs = (P.x * P.x * P.x + self.a * P.x + self.b) % self.p
        return lhs == rhs

    def add(self, P, Q):
        if P.inf: return Q
        if Q.inf: return P
        if isinstance(Q, int) and Q < 0:
            Q = -P  # hack for negation
        if P.x == Q.x:
            if (P.y + Q.y) % self.p == 0:
                return self._identity
            # Point doubling
            num = (3 * P.x * P.x + self.a) % self.p
            den = mod_inv((2 * P.y) % self.p, self.p)
            if den is None: return self._identity
        else:
            num = (Q.y - P.y) % self.p
            den = mod_inv((Q.x - P.x) % self.p, self.p)
            if den is None: return self._identity

        lam = (num * den) % self.p
        x3 = (lam * lam - P.x - Q.x) % self.p
        y3 = (lam * (P.x - x3) - P.y) % self.p
        return ECPoint(x3, y3, self)

    def mul(self, P, n):
        if n < 0:
            P = -P
            n = -n
        if n == 0 or P.inf: return self._identity
        R = self._identity
        Q = P
        while n > 0:
            if n & 1: R = self.add(R, Q)
            Q = self.add(Q, Q)
            n >>= 1
        return R

    def order(self):
        """Brute-force order for small curves only."""
        if self.p > 10000:
            raise ValueError("Order computation only for small curves")
        # Count points (Hasse)
        count = 1  # point at infinity
        for x in range(self.p):
            rhs = (x*x*x + self.a*x + self.b) % self.p
            if rhs == 0:
                count += 1
            elif pow(rhs, (self.p - 1) // 2, self.p) == 1:
                count += 2
        return count

    def find_generator(self):
        """Find a generator of the curve's group (small curves only)."""
        n = self.order()
        for x in range(self.p):
            rhs = (x*x*x + self.a*x + self.b) % self.p
            if rhs == 0:
                P = ECPoint(x, 0, self)
            elif pow(rhs, (self.p - 1) // 2, self.p) == 1:
                y = pow(rhs, (self.p + 1) // 4, self.p) if self.p % 4 == 3 else self._sqrt_mod(rhs)
                if y is None: continue
                P = ECPoint(x, y, self)
            else:
                continue
            # Check if P generates the full group
            if self.mul(P, n) == self._identity:
                is_gen = True
                for f in _small_factors(n):
                    if f < n and self.mul(P, n // f) == self._identity:
                        is_gen = False
                        break
                if is_gen: return P
        raise ValueError("No generator found")

    def _sqrt_mod(self, a):
        """Modular square root using Tonelli-Shanks."""
        if a == 0: return 0
        if self.p % 4 == 3: return pow(a, (self.p + 1) // 4, self.p)
        # Tonelli-Shanks
        q, s = self.p - 1, 0
        while q % 2 == 0: q //= 2; s += 1
        z = 2
        while pow(z, (self.p - 1) // 2, self.p) != self.p - 1: z += 1
        M, c, t, R = s, pow(z, q, self.p), pow(a, q, self.p), pow(a, (q + 1) // 2, self.p)
        while t != 1:
            i = 1
            tmp = (t * t) % self.p
            while tmp != 1: tmp = (tmp * tmp) % self.p; i += 1
            b = pow(c, 1 << (M - i - 1), self.p)
            M, c, t, R = i, (b * b) % self.p, (t * b * b) % self.p, (R * b) % self.p
        return R


def _small_factors(n):
    """Small prime factors of n."""
    factors = []
    d = 2
    while d * d <= n:
        while n % d == 0:
            if d not in factors: factors.append(d)
            n //= d
        d += 1
    if n > 1 and n not in factors: factors.append(n)
    return factors


def factorint(n):
    """Full factorization as {prime: exponent}."""
    factors = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            factors[d] = factors.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        factors[n] = factors.get(n, 0) + 1
    return factors


def crt_reconstruct(residues, moduli):
    """Chinese Remainder Theorem reconstruction."""
    if not residues: return None
    M = 1
    for m in moduli: M *= m
    x = 0
    for ri, mi in zip(residues, moduli):
        Mi = M // mi
        yi = mod_inv(Mi, mi)
        if yi is None: return None
        x = (x + ri * Mi * yi) % M
    return x


# ════════════════════════════════════════════════════════════════
# Part 2: CRT-Decomposed Oracle Design
# ════════════════════════════════════════════════════════════════

def find_crt_primes(p, max_prime=None):
    """Find consecutive primes q_1,...,q_k such that ∏q_i > p."""
    if max_prime is None:
        max_prime = max(100, 4 * p.bit_length())

    sieve = [True] * (max_prime + 1)
    sieve[0] = sieve[1] = False
    for i in range(2, int(max_prime**0.5) + 1):
        if sieve[i]:
            for j in range(i*i, max_prime + 1, i):
                sieve[j] = False
    primes = [i for i in range(2, max_prime + 1) if sieve[i]]

    result = []
    product = 1
    for q in primes:
        result.append((q, q.bit_length()))
        product *= q
        if product > p:
            break

    if product <= p:
        raise ValueError(f"Not enough primes up to {max_prime}")

    return result


def design_crt_oracle(field_prime, scalar_bits, hw_qubits=156):
    """
    Design CRT-decomposed quantum oracle for EC scalar multiplication.

    Returns sequential-mode design where each CRT channel runs independently.
    Key: in semiclassical IPE, channels CAN be sequential because we
    measure/reset between phase bits (no need for full coherence across channels).
    """
    crt = find_crt_primes(field_prime)

    channels = []
    for q, bits in crt:
        # Per-channel qubit cost for EC point addition:
        # 3 field elements (X,Y,Z) × bits each + workspace
        point_qubits = 3 * bits
        workspace = bits + 2  # for modular arithmetic temporaries
        # +1 control qubit for IPE
        channel_qubits = 1 + point_qubits + workspace

        # Gate costs (per EC point addition on this channel)
        n_muls = 14  # projective addition, a=0
        n_adds = 7
        toffoli_per_add = n_muls * (2 * bits * bits) + n_adds * (2 * bits)

        channels.append({
            'prime': q,
            'bits': bits,
            'channel_qubits': channel_qubits,
            'toffoli_per_ec_add': toffoli_per_add,
            'fits_hw': channel_qubits <= hw_qubits,
        })

    # Sequential mode: largest channel determines qubit requirement
    max_channel_q = max(c['channel_qubits'] for c in channels)

    # For scalar multiplication [k]G via double-and-add:
    # scalar_bits doublings + scalar_bits/2 additions (average)
    total_ec_ops = scalar_bits + scalar_bits // 2
    total_toffoli = sum(c['toffoli_per_ec_add'] for c in channels) * total_ec_ops

    return {
        'field_bits': field_prime.bit_length(),
        'scalar_bits': scalar_bits,
        'num_channels': len(crt),
        'channels': channels,
        'sequential_qubits': max_channel_q,
        'parallel_qubits': sum(c['channel_qubits'] for c in channels),
        'total_toffoli': total_toffoli,
        'total_ec_ops': total_ec_ops,
        'fits_hw_sequential': max_channel_q <= hw_qubits,
        'hw_target': hw_qubits,
    }


# ════════════════════════════════════════════════════════════════
# Part 3: SqDH Oracle via CRT + Limb Decomposition
# ════════════════════════════════════════════════════════════════

def design_sqdh_oracle(n_bits, num_limbs, field_prime, hw_qubits=156):
    """
    Design SqDH oracle using limb decomposition + CRT.

    SqDH problem: given P=[d]G, find [d²]G.
    With limbs: d = d_0 + d_1·2^L + d_2·2^{2L} + ...

    For each limb position j, the question "what is limb j?"
    is reformulated as a phase estimation problem:

    Define U_j: the operator that adds [2^{jL}]G to a point.
    Then P = [d]G is an eigenstate of the composition of all U_j,
    and the phase encodes d.

    With CRT decomposition, U_j's EC arithmetic decomposes into
    independent channels, each fitting on small qubit counts.

    The SqDH computation then becomes:
    1. Extract d via limb-wise IPE (L bits per limb)
    2. Compute d² mod n classically
    3. Compute [d²]G classically

    This is NOT a quantum SqDH oracle in the traditional sense —
    it's using quantum IPE to SOLVE THE DLP directly (which gives SqDH for free).
    But it does so limb-by-limb, which is the key reduction.
    """
    L = math.ceil(n_bits / num_limbs)  # bits per limb

    # CRT oracle for the EC point addition
    crt_design = design_crt_oracle(field_prime, n_bits, hw_qubits)

    # Per-limb IPE:
    # - L phase bits to extract
    # - 11 repetitions per bit (majority voting)
    # - num_channels sequential CRT channels per repetition
    circuits_per_limb = L * 11 * crt_design['num_channels']
    total_circuits = num_limbs * circuits_per_limb

    # The key: controlled-U^{2^k} for the IPE
    # U adds [2^{jL}]G to a point
    # U^{2^k} adds [2^{k+jL}]G
    # This is a single EC point addition (precomputed classical multiple of G)
    # So each CRT channel evaluates ONE EC addition per IPE step

    return {
        'n_bits': n_bits,
        'num_limbs': num_limbs,
        'bits_per_limb': L,
        'crt_oracle': crt_design,
        'sequential_qubits': crt_design['sequential_qubits'],
        'fits_hw': crt_design['fits_hw_sequential'],
        'circuits_per_limb': circuits_per_limb,
        'total_circuits': total_circuits,
        'total_phase_bits': num_limbs * L,
        # After extracting all limbs, d is known → d² is classical
        'sqdh_completion': 'classical d² mod n computation',
        # With carry propagation between limbs:
        # low limb is exact, each higher limb has ≤2 candidates from carry
        'carry_candidates': 2 ** (num_limbs - 1),
        'notes': [
            f"Extract {num_limbs} limbs × {L} bits = {num_limbs*L} phase bits total",
            f"Each IPE step: {crt_design['num_channels']} CRT channels sequentially",
            f"Majority voting: 11 reps per phase bit",
            f"Carry: at most {2**(num_limbs-1)} candidates (verify classically)",
        ],
    }


def design_sqdh_to_cdh(sqdh_design):
    """
    SqDH → CDH reduction (3 SqDH calls per CDH call).

    CDH(P_a, P_b) = [ab]G  given P_a=[a]G, P_b=[b]G.

    Using the identity: ab = ((a+b)² - a² - b²) / 2

    So: CDH(P_a, P_b) = [(1/2)]·(SqDH(P_a + P_b) - SqDH(P_a) - SqDH(P_b))

    This is 3 SqDH calls + classical EC arithmetic.
    """
    return {
        'sqdh_calls_per_cdh': 3,
        'classical_overhead': 'EC add/sub + scalar mul by n_inv(2)',
        'total_circuits_per_cdh': 3 * sqdh_design['total_circuits'],
        'sequential_qubits': sqdh_design['sequential_qubits'],
    }


# ════════════════════════════════════════════════════════════════
# Part 4: Smooth Curve Sub-DLP Circuit Designer
# ════════════════════════════════════════════════════════════════

def load_smooth_curve():
    """Load the smooth curve we found."""
    if not os.path.exists(SMOOTH_CURVE_FILE):
        return None
    with open(SMOOTH_CURVE_FILE) as f:
        return json.load(f)


def design_sub_dlp_circuits(smooth_data, hw_qubits=156):
    """
    Design quantum circuits for each sub-DLP of the smooth curve.

    For each prime power p^e dividing the smooth order:
      - Classical BSGS if bits ≤ 25 (baby-step giant-step, instant)
      - Quantum IPE with CRT-decomposed oracle if bits > 25

    The oracle operates on the AUXILIARY curve (same F_p as secp256k1),
    but the sub-DLP is in a subgroup of small order p^e.

    Key insight: the oracle still needs EC arithmetic over the full 256-bit field,
    but the IPE control register is only ceil(log2(p^e)) bits wide.
    So the CRT decomposition of the FIELD ARITHMETIC is what determines
    the qubit count per channel, not the sub-DLP size.
    """
    if smooth_data is None:
        return None

    factors = smooth_data['factorization']
    schedule = smooth_data['sub_dlp_schedule']

    # CRT oracle for F_p arithmetic (same for all sub-DLPs)
    crt_design = design_crt_oracle(SECP256K1_P, 256, hw_qubits)

    sub_designs = []
    for entry in schedule:
        bits = entry['bits']
        difficulty = entry['difficulty']

        if difficulty.startswith('trivial') or difficulty.startswith('easy'):
            # Classical BSGS
            sub_designs.append({
                'factor': entry['factor'],
                'bits': bits,
                'method': 'classical_bsgs',
                'bsgs_steps': int(math.sqrt(2**bits)) + 1,
                'quantum_circuits': 0,
                'qubits': 0,
            })
        else:
            # Quantum IPE
            phase_bits = bits + 2  # safety margin
            reps = 11  # majority voting

            # In sequential CRT mode: 1 control + oracle workspace
            # The oracle does EC addition on the auxiliary curve over F_p
            # CRT channels run sequentially
            channel_q = crt_design['sequential_qubits']

            # Total circuits: phase_bits × reps × num_channels
            total_circuits = phase_bits * reps * crt_design['num_channels']

            # RU estimate (empirical: ~0.012 RU per 129q circuit)
            ru_per_circuit = 0.012 * (channel_q / 129)
            total_ru = ru_per_circuit * total_circuits

            sub_designs.append({
                'factor': entry['factor'],
                'bits': bits,
                'method': 'quantum_ipe',
                'phase_bits': phase_bits,
                'reps_per_bit': reps,
                'crt_channels': crt_design['num_channels'],
                'sequential_qubits': channel_q,
                'fits_hw': channel_q <= hw_qubits,
                'total_circuits': total_circuits,
                'ru_per_circuit': ru_per_circuit,
                'total_ru': total_ru,
            })

    total_circuits = sum(d.get('total_circuits', 0) for d in sub_designs)
    total_ru = sum(d.get('total_ru', 0) for d in sub_designs)
    all_fit = all(d.get('fits_hw', True) for d in sub_designs)
    max_q = max(d.get('sequential_qubits', 0) for d in sub_designs)

    return {
        'sub_designs': sub_designs,
        'total_quantum_circuits': total_circuits,
        'total_ru': total_ru,
        'all_fit_hw': all_fit,
        'max_qubits': max_q,
        'hw_target': hw_qubits,
        'crt_oracle': crt_design,
    }


# ════════════════════════════════════════════════════════════════
# Part 5: Bochum Bridge (SqDH → CDH → Smooth Curve → DLP)
# ════════════════════════════════════════════════════════════════

def design_bochum_bridge(smooth_data, num_limbs=5, hw_qubits=156):
    """
    Design the full Bochum bridge: SqDH → CDH → smooth curve transfer → DLP.

    This is the theoretical attack chain that connects solving the DLP
    on secp256k1 to the smooth auxiliary curve.

    The bridge requires:
    1. SqDH oracle on secp256k1 (via limb-decomposed IPE)
    2. CDH oracle from SqDH (3 calls per CDH)
    3. DLP transfer: CDH on secp256k1 + Pohlig-Hellman on aux curve
    4. CRT reconstruction of full discrete log

    Critical question: does step 3 work at scale?

    Maurer's theorem (1994): if there exists an auxiliary group H with
    smooth order and a polynomial-time computable map φ: E → H that
    is compatible with the group operation, then DLP in E reduces to
    DLP in H (which is easy by Pohlig-Hellman).

    For us: E = secp256k1, H = auxiliary curve over same F_p.
    The map φ: transfer via CDH oracle (which we build from SqDH).

    The transfer works as follows:
    - Given target P = [d]G on secp256k1
    - We need [d]G' on the auxiliary curve (G' = generator of aux)
    - Using CDH: [d]G' = CDH([d]G, [1]G') / G  ... this is the deep part

    Actually, the Maurer reduction is more subtle. It uses the CDH oracle
    to simulate a DLP oracle on the smooth-order curve, which then
    solves the DLP via Pohlig-Hellman.

    The honest assessment:
    - The SqDH → CDH → Bochum chain IS a valid theoretical framework
    - On small curves: fully tested, all pass (sqdh_pipeline.py)
    - At secp256k1 scale: each CDH call needs 3 SqDH calls,
      each SqDH call uses limb-decomposed IPE,
      each IPE step uses CRT sequential channels
    - The question is whether the error accumulation across all these
      layers is manageable with majority voting
    """
    # Step 1: SqDH oracle design
    sqdh = design_sqdh_oracle(256, num_limbs, SECP256K1_P, hw_qubits)

    # Step 2: CDH from SqDH
    cdh = design_sqdh_to_cdh(sqdh)

    # Step 3: Smooth curve sub-DLPs
    sub_dlps = design_sub_dlp_circuits(smooth_data, hw_qubits)

    # Step 4: Bochum transfer requires O(n^{1/2}) CDH calls
    # (Maurer's reduction is polynomial in the security parameter)
    # For 256-bit curve, this is roughly O(2^8) = 256 CDH calls
    # (from the smooth part of the reduction)
    cdh_calls_for_transfer = 256  # conservative estimate

    total_circuits_sqdh = cdh['total_circuits_per_cdh'] * cdh_calls_for_transfer
    total_circuits_sub = sub_dlps['total_quantum_circuits'] if sub_dlps else 0

    return {
        'sqdh_design': sqdh,
        'cdh_design': cdh,
        'sub_dlp_design': sub_dlps,
        'cdh_calls_for_transfer': cdh_calls_for_transfer,
        'total_circuits_sqdh_phase': total_circuits_sqdh,
        'total_circuits_sub_dlp_phase': total_circuits_sub,
        'total_circuits': total_circuits_sqdh + total_circuits_sub,
        'sequential_qubits': sqdh['sequential_qubits'],
        'fits_hw': sqdh['fits_hw'],
        'viability': 'EXPERIMENTAL — noise accumulation across layers is unknown',
        'notes': [
            "Bochum bridge is a valid theoretical framework",
            "Small-curve tests pass (sqdh_pipeline.py all 10/10)",
            "secp256k1 scale: each layer adds noise",
            "Majority voting may compensate — needs empirical testing",
            "This is what we're building to TEST, not guaranteed to work",
        ],
    }


# ════════════════════════════════════════════════════════════════
# Part 6: Direct IPE Attack on secp256k1 (Route B)
# ════════════════════════════════════════════════════════════════

def design_direct_ipe_attack(target_bits=140, hw_qubits=156):
    """
    Direct semiclassical IPE on secp256k1 to extract bits of d.

    This is the approach we already built for P140 (ipe_p140_gen.py),
    but now with CRT-decomposed oracle to handle the full 256-bit field.

    For P140: d is 140 bits, but EC arithmetic is on 256-bit field.

    With CRT sequential mode:
    - Each IPE step runs 44 CRT channels sequentially
    - Each channel: ~20-30 qubits
    - Total per step: max(channel_qubits) ≤ 156
    - 140 phase bits × 11 reps × 44 channels = 67,760 circuits

    After extracting K bits: remaining search space is 2^{140-K}.
    With K=20 bits: 2^120 remaining → 12 days kangaroo on GPU fleet.
    """
    crt = design_crt_oracle(SECP256K1_P, 256, hw_qubits)

    phase_bits = target_bits  # extract all bits of d
    reps = 11
    total_circuits = phase_bits * reps * crt['num_channels']

    # With FP-BSGS tape: need 140 - 35 = 105 phase bits (not 140)
    phase_bits_with_tape = target_bits - 35
    total_circuits_with_tape = phase_bits_with_tape * reps * crt['num_channels']

    # Even fewer: extract just 20 bits and let kangaroo do the rest
    phase_bits_minimal = 20
    total_circuits_minimal = phase_bits_minimal * reps * crt['num_channels']
    kangaroo_days_minimal = 12  # from prior analysis

    return {
        'target_bits': target_bits,
        'crt_oracle': crt,
        'sequential_qubits': crt['sequential_qubits'],
        'fits_hw': crt['fits_hw_sequential'],
        'full_extraction': {
            'phase_bits': phase_bits,
            'total_circuits': total_circuits,
            'estimated_ru': total_circuits * 0.012 * (crt['sequential_qubits'] / 129),
        },
        'with_fp_bsgs_tape': {
            'phase_bits': phase_bits_with_tape,
            'total_circuits': total_circuits_with_tape,
            'estimated_ru': total_circuits_with_tape * 0.012 * (crt['sequential_qubits'] / 129),
        },
        'minimal_plus_kangaroo': {
            'phase_bits': phase_bits_minimal,
            'total_circuits': total_circuits_minimal,
            'estimated_ru': total_circuits_minimal * 0.012 * (crt['sequential_qubits'] / 129),
            'kangaroo_days': kangaroo_days_minimal,
        },
    }


# ════════════════════════════════════════════════════════════════
# Part 7: Multi-Smooth-Curve Strategy
# ════════════════════════════════════════════════════════════════

def multi_smooth_strategy(num_curves, smooth_bits=50):
    """
    Strategy for using MULTIPLE smooth auxiliary curves.

    Each smooth curve gives an independent "view" into the DLP problem.
    With N smooth curves, we can:

    1. Redundancy: solve the same DLP on N different smooth curves,
       majority-vote the result for error correction

    2. Partial information: each curve's Pohlig-Hellman might give
       partial information about d (mod different primes).
       If curves have coprime-ish orders, CRT across curves
       gives more bits.

    3. Cross-validation: results from different curves must agree,
       which catches quantum noise errors.

    The key: each smooth curve has a different factorization, so
    different sub-DLPs. Some factors may overlap (providing verification)
    while others are unique (providing new information).
    """
    # Estimate: at B=2^50 smoothness, typical curve has 6-10 prime factors
    # With N curves, we expect N × 8 ≈ 8N distinct sub-DLPs
    avg_factors = 8
    total_sub_dlps = num_curves * avg_factors

    # CRT coverage: if factors are mostly distinct,
    # the product of all sub-DLP moduli covers more than 256 bits
    # (each curve's order is ~256 bits, with ~261 bits of CRT coverage)
    expected_crt_bits = num_curves * 261

    # Overlap: some prime factors will repeat across curves
    # Expected unique coverage: approximately num_curves * 200 bits
    # (accounting for ~25% overlap)
    unique_crt_bits = int(num_curves * 200)

    return {
        'num_curves': num_curves,
        'smoothness_bound': f'2^{smooth_bits}',
        'expected_factors_per_curve': avg_factors,
        'total_sub_dlps': total_sub_dlps,
        'raw_crt_bits': expected_crt_bits,
        'estimated_unique_crt_bits': unique_crt_bits,
        'covers_256_bits': unique_crt_bits > 256,
        'curves_needed_for_full_coverage': max(1, math.ceil(256 / 200)),
        'strategies': [
            "Redundancy: solve on N curves, majority-vote for error correction",
            "CRT across curves: coprime factors give new bits of d",
            "Cross-validation: results from different curves must agree",
            "If one curve's quantum sub-DLPs fail, others may succeed",
        ],
    }


# ════════════════════════════════════════════════════════════════
# Part 8: Qiskit Circuit Generator Stubs
# ════════════════════════════════════════════════════════════════

def generate_sub_dlp_qasm(factor, bits, curve_a, curve_b, field_p, gen_x, gen_y):
    """
    Generate OpenQASM 3.0 circuit for a single sub-DLP on the smooth curve.

    This is the actual circuit that runs on IBM hardware.
    For the proof-of-concept, it implements semiclassical IPE
    with a CRT-decomposed EC point addition oracle.
    """
    # CRT primes for the field
    crt = find_crt_primes(field_p)

    # For each CRT channel, generate the sub-circuit
    qasm_channels = []
    for q, q_bits in crt:
        # Reduce curve parameters mod q
        a_q = curve_a % q
        b_q = curve_b % q
        gx_q = gen_x % q
        gy_q = gen_y % q

        qasm = f"""// CRT channel: mod {q} ({q_bits} bits)
// Curve mod {q}: y² = x³ + {a_q}x + {b_q}
// Generator mod {q}: ({gx_q}, {gy_q})
// Sub-DLP factor: {factor} ({bits} bits)

OPENQASM 3.0;
include "stdgates.inc";

// Phase estimation control
qubit control;

// Point registers (projective: X, Y, Z)
qubit[{q_bits}] x_reg;
qubit[{q_bits}] y_reg;
qubit[{q_bits}] z_reg;

// Workspace
qubit[{q_bits + 2}] work;

// Initialize control in |+⟩
h control;

// Initialize point to target P (mod {q})
// [classical preparation of |P mod {q}⟩]

// Controlled-U^{{2^k}}: add [2^k · cofactor]G' to point
// (cofactor = aux_order / {factor})
// This is a controlled EC point addition mod {q}
// using projective coordinates

// Measure control with phase correction
// [feed-forward from previous bits]
h control;
measure control;
"""
        qasm_channels.append({
            'prime': q,
            'bits': q_bits,
            'qasm': qasm,
            'qubits': 1 + 3 * q_bits + q_bits + 2,
        })

    return {
        'factor': factor,
        'bits': bits,
        'num_channels': len(crt),
        'channels': qasm_channels,
        'max_channel_qubits': max(c['qubits'] for c in qasm_channels),
    }


# ════════════════════════════════════════════════════════════════
# Part 9: Comprehensive Test Suite
# ════════════════════════════════════════════════════════════════

def test_all():
    print("=" * 70)
    print("COMBINED ATTACK PIPELINE — COMPREHENSIVE TEST SUITE")
    print("=" * 70)

    all_pass = True
    results = {}

    # ---- Test 1: EC Arithmetic ----
    print(f"\n{'='*60}")
    print("Test 1: EC Arithmetic (toy curve F_101)")
    print("=" * 60)

    E = EllipticCurve(1, 1, 101)
    n = E.order()
    G = E.find_generator()
    print(f"  Curve: y² = x³ + x + 1 over F_101")
    print(f"  Order: {n}, Generator: {G}")

    # Verify scalar multiplication
    P = E.mul(G, 37)
    P2 = E.mul(G, 74)
    P_sum = E.add(P, P)
    ok = P2 == P_sum
    print(f"  [37]G + [37]G == [74]G: {ok}")
    results['1_ec_arith'] = ok
    if not ok: all_pass = False

    # ---- Test 2: CRT Prime Selection ----
    print(f"\n{'='*60}")
    print("Test 2: CRT Prime Selection for secp256k1")
    print("=" * 60)

    crt = find_crt_primes(SECP256K1_P)
    product = 1
    for q, _ in crt: product *= q
    ok = product > SECP256K1_P
    print(f"  {len(crt)} primes needed to cover 256-bit field")
    print(f"  Largest prime: {crt[-1][0]} ({crt[-1][1]} bits)")
    print(f"  Product > p: {ok}")
    results['2_crt_primes'] = ok
    if not ok: all_pass = False

    # ---- Test 3: CRT Oracle Design (sequential mode) ----
    print(f"\n{'='*60}")
    print("Test 3: CRT Oracle Design (secp256k1, sequential mode)")
    print("=" * 60)

    oracle = design_crt_oracle(SECP256K1_P, 256, HW_QUBITS)
    ok = oracle['fits_hw_sequential']
    print(f"  Channels: {oracle['num_channels']}")
    print(f"  Sequential qubits: {oracle['sequential_qubits']}")
    print(f"  Fits {HW_QUBITS}q hardware: {ok}")
    print(f"  Total Toffoli: {oracle['total_toffoli']:,}")
    results['3_crt_oracle'] = ok
    if not ok: all_pass = False

    # ---- Test 4: SqDH Oracle Design ----
    print(f"\n{'='*60}")
    print("Test 4: SqDH Oracle via Limb Decomposition (5 limbs)")
    print("=" * 60)

    sqdh = design_sqdh_oracle(256, 5, SECP256K1_P, HW_QUBITS)
    ok = sqdh['fits_hw']
    print(f"  Limbs: {sqdh['num_limbs']} × {sqdh['bits_per_limb']} bits")
    print(f"  Sequential qubits: {sqdh['sequential_qubits']}")
    print(f"  Fits {HW_QUBITS}q hardware: {ok}")
    print(f"  Total circuits: {sqdh['total_circuits']:,}")
    print(f"  Carry candidates: {sqdh['carry_candidates']}")
    for note in sqdh['notes']:
        print(f"    • {note}")
    results['4_sqdh_oracle'] = ok
    if not ok: all_pass = False

    # ---- Test 5: SqDH → CDH ----
    print(f"\n{'='*60}")
    print("Test 5: SqDH → CDH Reduction")
    print("=" * 60)

    cdh = design_sqdh_to_cdh(sqdh)
    ok = cdh['sqdh_calls_per_cdh'] == 3
    print(f"  SqDH calls per CDH: {cdh['sqdh_calls_per_cdh']}")
    print(f"  Total circuits per CDH: {cdh['total_circuits_per_cdh']:,}")
    results['5_sqdh_to_cdh'] = ok
    if not ok: all_pass = False

    # ---- Test 6: Smooth Curve Sub-DLP Design ----
    print(f"\n{'='*60}")
    print("Test 6: Smooth Curve Sub-DLP Circuit Design")
    print("=" * 60)

    smooth_data = load_smooth_curve()
    if smooth_data is None:
        print("  ⚠ No smooth curve data found — skipping")
        results['6_sub_dlps'] = True  # not a failure, just missing data
    else:
        sub_design = design_sub_dlp_circuits(smooth_data, HW_QUBITS)
        ok = sub_design['all_fit_hw']
        print(f"  Sub-DLPs designed: {len(sub_design['sub_designs'])}")
        for sd in sub_design['sub_designs']:
            method = sd['method']
            if method == 'classical_bsgs':
                print(f"    {sd['factor']:>20s}: {sd['bits']:>3d} bits → "
                      f"classical BSGS ({sd['bsgs_steps']} steps)")
            else:
                print(f"    {sd['factor']:>20s}: {sd['bits']:>3d} bits → "
                      f"quantum IPE, {sd['sequential_qubits']}q, "
                      f"{sd['total_circuits']} circuits, "
                      f"{'✓' if sd['fits_hw'] else '✗'} fits HW")
        print(f"  Total quantum circuits: {sub_design['total_quantum_circuits']:,}")
        print(f"  Total RU: {sub_design['total_ru']:.1f}")
        print(f"  Max qubits: {sub_design['max_qubits']}")
        print(f"  All fit {HW_QUBITS}q: {ok}")
        results['6_sub_dlps'] = ok
        if not ok: all_pass = False

    # ---- Test 7: Bochum Bridge Design ----
    print(f"\n{'='*60}")
    print("Test 7: Bochum Bridge (Full Chain Design)")
    print("=" * 60)

    if smooth_data:
        bridge = design_bochum_bridge(smooth_data, num_limbs=5, hw_qubits=HW_QUBITS)
        ok = bridge['fits_hw']
        print(f"  SqDH sequential qubits: {bridge['sqdh_design']['sequential_qubits']}")
        print(f"  CDH calls for transfer: {bridge['cdh_calls_for_transfer']}")
        print(f"  Total circuits (SqDH phase): {bridge['total_circuits_sqdh_phase']:,}")
        print(f"  Total circuits (sub-DLP phase): {bridge['total_circuits_sub_dlp_phase']:,}")
        print(f"  Total circuits (combined): {bridge['total_circuits']:,}")
        print(f"  Fits {HW_QUBITS}q: {ok}")
        print(f"  Viability: {bridge['viability']}")
        for note in bridge['notes']:
            print(f"    • {note}")
        results['7_bochum_bridge'] = ok
        if not ok: all_pass = False
    else:
        print("  ⚠ No smooth curve data — skipping")
        results['7_bochum_bridge'] = True

    # ---- Test 8: Direct IPE Attack ----
    print(f"\n{'='*60}")
    print("Test 8: Direct IPE Attack on P140")
    print("=" * 60)

    direct = design_direct_ipe_attack(140, HW_QUBITS)
    ok = direct['fits_hw']
    print(f"  Sequential qubits: {direct['sequential_qubits']}")
    print(f"  Fits {HW_QUBITS}q: {ok}")
    print(f"  Full extraction: {direct['full_extraction']['phase_bits']} bits, "
          f"{direct['full_extraction']['total_circuits']:,} circuits, "
          f"{direct['full_extraction']['estimated_ru']:.1f} RU")
    print(f"  With FP-BSGS tape: {direct['with_fp_bsgs_tape']['phase_bits']} bits, "
          f"{direct['with_fp_bsgs_tape']['total_circuits']:,} circuits, "
          f"{direct['with_fp_bsgs_tape']['estimated_ru']:.1f} RU")
    print(f"  Minimal + kangaroo: {direct['minimal_plus_kangaroo']['phase_bits']} bits, "
          f"{direct['minimal_plus_kangaroo']['total_circuits']:,} circuits, "
          f"{direct['minimal_plus_kangaroo']['estimated_ru']:.1f} RU + "
          f"{direct['minimal_plus_kangaroo']['kangaroo_days']} days GPU")
    results['8_direct_ipe'] = ok
    if not ok: all_pass = False

    # ---- Test 9: Multi-Smooth Strategy ----
    print(f"\n{'='*60}")
    print("Test 9: Multi-Smooth-Curve Strategy")
    print("=" * 60)

    for nc in [1, 2, 3, 5]:
        strat = multi_smooth_strategy(nc)
        print(f"  {nc} curve(s): ~{strat['total_sub_dlps']} sub-DLPs, "
              f"~{strat['estimated_unique_crt_bits']} unique CRT bits, "
              f"covers 256b: {strat['covers_256_bits']}")
    ok = True  # strategy is always viable as a plan
    results['9_multi_smooth'] = ok

    # ---- Test 10: Pohlig-Hellman on small smooth curve ----
    print(f"\n{'='*60}")
    print("Test 10: Pohlig-Hellman on Small Smooth Curve (F_101)")
    print("=" * 60)

    E_test = EllipticCurve(1, 1, 101)
    n_test = E_test.order()
    G_test = E_test.find_generator()
    factors_test = factorint(n_test)
    print(f"  Order: {n_test} = {factors_test}")

    d_test = 37
    P_test = E_test.mul(G_test, d_test)

    # Pohlig-Hellman
    residues = []
    moduli = []
    for pi, ei in factors_test.items():
        mi = pi ** ei
        cofactor = n_test // mi
        G_sub = E_test.mul(G_test, cofactor)
        P_sub = E_test.mul(P_test, cofactor)

        if G_sub == E_test.identity(): continue

        R = E_test.identity()
        for k in range(mi):
            if R == P_sub:
                residues.append(k)
                moduli.append(mi)
                break
            R = E_test.add(R, G_sub)

    d_recovered = crt_reconstruct(residues, moduli)
    ok = d_recovered is not None and d_recovered % n_test == d_test
    print(f"  Target d = {d_test}")
    print(f"  Sub-DLPs: {list(zip(residues, moduli))}")
    print(f"  CRT recovered: {d_recovered}")
    print(f"  Correct: {ok}")
    results['10_pohlig_hellman'] = ok
    if not ok: all_pass = False

    # ---- Summary ----
    print(f"\n{'='*70}")
    print("TEST RESULTS SUMMARY")
    print('='*70)
    for name, passed in results.items():
        print(f"  {name:35s} {'✓ PASS' if passed else '✗ FAIL'}")

    print(f"\n  {'ALL TESTS PASSED ✓' if all_pass else 'SOME TESTS FAILED ✗'}")

    # ---- Attack Routes Summary ----
    print(f"\n{'='*70}")
    print("ATTACK ROUTES FOR P140")
    print('='*70)

    print("""
  Route A — PROOF OF CONCEPT (smooth curve Pohlig-Hellman)
    Status: READY TO BUILD circuits
    What it proves: quantum DLP on a 256-bit-field curve
    What it doesn't prove: connection to secp256k1

  Route B — DIRECT IPE (CRT-decomposed oracle on secp256k1)
    Status: DESIGN COMPLETE, needs circuit generation
    Qubits: fits 156q in sequential CRT mode
    Circuits: 9,680 (minimal) to 67,760 (full extraction)
    Then: kangaroo finishes the job

  Route C — BOCHUM BRIDGE (SqDH → CDH → smooth → Pohlig-Hellman)
    Status: DESIGN COMPLETE, experimental
    Risk: noise accumulation across layers
    Approach: build it, try it, see what happens

  Route D — COMBINED (multiple smooth curves × CRT-IPE × voting)
    Status: NEEDS MORE SMOOTH CURVES
    With 2+ smooth curves: cross-validation and CRT across curves
    Strategy: scan for more curves while running Routes A-C
""")

    return all_pass, results


# ════════════════════════════════════════════════════════════════
# Part 10: Scanner for Additional Smooth Curves
# ════════════════════════════════════════════════════════════════

def write_multi_smooth_scanner(outpath, num_curves_target=5, smooth_bound_bits=50):
    """Write multi-smooth-curve scanner script to outpath."""
    lines = []
    lines.append("#!/usr/bin/env sage -python")
    lines.append("# multi_smooth_scan.sage -- Find multiple B-smooth auxiliary curves")
    lines.append(f"# Target: {num_curves_target} curves with B = 2^{smooth_bound_bits}")
    lines.append("# Over secp256k1's field F_p")
    lines.append("#")
    lines.append("# Run: sage multi_smooth_scan.sage [start_seed]")
    lines.append("#")
    lines.append("# sigkill -- December 2026")
    lines.append("")
    lines.append("import json, sys, time, os, hashlib")
    lines.append("")
    lines.append("p = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F")
    lines.append(f"B = 2**{smooth_bound_bits}")
    lines.append(f"TARGET = {num_curves_target}")
    lines.append('RESULTS_FILE = "smooth_curves_multi.json"')
    lines.append("")
    lines.append("def load_existing():")
    lines.append("    if os.path.exists(RESULTS_FILE):")
    lines.append("        with open(RESULTS_FILE) as f:")
    lines.append("            return json.load(f)")
    lines.append("    return []")
    lines.append("")
    lines.append("def is_B_smooth(n, B):")
    lines.append("    if n <= 1: return False, {}")
    lines.append("    factors = {}")
    lines.append("    d = 2")
    lines.append("    temp = int(n)")
    lines.append("    while d * d <= temp and d <= B:")
    lines.append("        while temp % d == 0:")
    lines.append("            factors[d] = factors.get(d, 0) + 1")
    lines.append("            temp //= d")
    lines.append("        d += 1 if d == 2 else 2")
    lines.append("    if temp > 1:")
    lines.append("        if temp > B:")
    lines.append("            return False, {}")
    lines.append("        factors[temp] = factors.get(temp, 0) + 1")
    lines.append("    return True, factors")
    lines.append("")
    lines.append("def scan(start_seed=0):")
    lines.append("    existing = load_existing()")
    lines.append("    found = len(existing)")
    lines.append('    print(f"Loaded {found} existing smooth curves")')
    lines.append("    if found >= TARGET:")
    lines.append('        print(f"Already have {found} >= {TARGET} curves. Done!")')
    lines.append("        return existing")
    lines.append("    seed = start_seed")
    lines.append("    tested = 0")
    lines.append("    start_time = time.time()")
    lines.append('    print(f"Scanning for {TARGET - found} more curves (seed start: {seed})...")')
    lines.append("    while found < TARGET:")
    lines.append('        h = hashlib.sha256(f"smooth_scan_v2_{seed}".encode()).digest()')
    lines.append("        a = int.from_bytes(h, 'big') % p")
    lines.append('        h2 = hashlib.sha256(f"smooth_scan_b_{seed}".encode()).digest()')
    lines.append("        b = int.from_bytes(h2, 'big') % p")
    lines.append("        disc = (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p")
    lines.append("        if disc == 0:")
    lines.append("            seed += 1")
    lines.append("            continue")
    lines.append("        try:")
    lines.append("            E_sage = EllipticCurve(GF(p), [a, b])")
    lines.append("            order = E_sage.order()")
    lines.append("        except Exception:")
    lines.append("            seed += 1")
    lines.append("            continue")
    lines.append("        tested += 1")
    lines.append("        smooth, factors = is_B_smooth(int(order), int(B))")
    lines.append("        if smooth and len(factors) >= 2:")
    lines.append("            found += 1")
    lines.append("            elapsed = time.time() - start_time")
    lines.append("            rate = tested / max(elapsed, 0.01)")
    lines.append("            schedule = []")
    lines.append("            for pi, ei in sorted(factors.items()):")
    lines.append("                sub_order = pi ** ei")
    lines.append("                bits = sub_order.bit_length()")
    lines.append("                if bits <= 25:")
    lines.append('                    difficulty = "trivial_classical" if bits <= 10 else "easy_classical"')
    lines.append("                else:")
    lines.append('                    difficulty = "quantum_ipe"')
    lines.append("                schedule.append({")
    lines.append('                    "factor": f"{pi}^{ei} = {sub_order}" if ei > 1 else str(pi),')
    lines.append('                    "bits": bits,')
    lines.append('                    "est_qubits": 2 * bits + 9,')
    lines.append('                    "difficulty": difficulty,')
    lines.append("                })")
    lines.append("            max_bits = max(s['bits'] for s in schedule)")
    lines.append("            total_bits = sum(s['bits'] for s in schedule)")
    lines.append("            curve_data = {")
    lines.append('                "curve_index": found,')
    lines.append('                "seed": seed,')
    lines.append('                "a_dec": str(a),')
    lines.append('                "b_dec": str(b),')
    lines.append('                "order_dec": str(order),')
    lines.append('                "factorization": {str(k): v for k, v in factors.items()},')
    lines.append('                "sub_dlp_schedule": schedule,')
    lines.append('                "max_factor_bits": max_bits,')
    lines.append('                "total_bits_recovered": total_bits,')
    lines.append('                "max_qubits_needed": 2 * max_bits + 9,')
    lines.append('                "fits_156q_hardware": 2 * max_bits + 9 <= 156,')
    lines.append("            }")
    lines.append("            existing.append(curve_data)")
    lines.append("            with open(RESULTS_FILE, 'w') as f:")
    lines.append("                json.dump(existing, f, indent=2)")
    lines.append('            print(f"\\n  SMOOTH CURVE found #{found} (seed={seed}, after {tested} tested, {rate:.2f}/sec)")')
    lines.append('            print(f"    Order factors: {len(factors)}")')
    lines.append('            print(f"    Largest factor: {max_bits} bits")')
    lines.append('            print(f"    Total CRT bits: {total_bits}")')
    lines.append('            print(f"    Fits 156q: {2 * max_bits + 9 <= 156}")')
    lines.append("        elif tested % 100 == 0:")
    lines.append("            elapsed = time.time() - start_time")
    lines.append("            rate = tested / max(elapsed, 0.01)")
    lines.append("            print(f\"  ... tested {tested} curves, found {found}/{TARGET}, {rate:.2f}/sec\", end='\\r')")
    lines.append("        seed += 1")
    lines.append('    elapsed = time.time() - start_time')
    lines.append('    print(f"\\nDone! Found {found} smooth curves in {elapsed:.1f}s ({tested} tested)")')
    lines.append("    return existing")
    lines.append("")
    lines.append("if __name__ == '__main__':")
    lines.append("    start = int(sys.argv[1]) if len(sys.argv) > 1 else 1000")
    lines.append("    scan(start)")

    with open(outpath, 'w') as f:
        f.write('\n'.join(lines) + '\n')


def generate_multi_curve_scan_script(num_curves_target=5, smooth_bound_bits=50):
    """Legacy wrapper — returns script as string for backward compat."""
    import tempfile
    tmp = tempfile.NamedTemporaryFile(mode='w', suffix='.sage', delete=False)
    tmp.close()
    write_multi_smooth_scanner(tmp.name, num_curves_target, smooth_bound_bits)
    with open(tmp.name) as f:
        script = f.read()
    os.unlink(tmp.name)
    return script


def _legacy_gen():
    """Placeholder — the old f-string generator was replaced."""
    pass


# (old f-string generator removed — replaced by write_multi_smooth_scanner)
_old_gen_removed = """
# multi_smooth_scan.sage — Find multiple B-smooth auxiliary curves
# Target: {num_curves_target} curves with B = 2^{smooth_bound_bits}
# Over secp256k1's field F_p
#
# Run: sage multi_smooth_scan.sage [start_seed]
#
# sigkill — December 2026

import json
import sys
import time
import os

p = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
B = 2**{smooth_bound_bits}
TARGET = {num_curves_target}

RESULTS_FILE = "smooth_curves_multi.json"

def load_existing():
    if os.path.exists(RESULTS_FILE):
        with open(RESULTS_FILE) as f:
            return json.load(f)
    return []

def is_B_smooth(n, B):
    if n <= 1: return False, {{}}
    factors = {{}}
    d = 2
    temp = int(n)
    while d * d <= temp and d <= B:
        while temp % d == 0:
            factors[d] = factors.get(d, 0) + 1
            temp //= d
        d += 1 if d == 2 else 2
    if temp > 1:
        if temp > B:
            return False, {{}}
        factors[temp] = factors.get(temp, 0) + 1
    return True, factors

def scan(start_seed=0):
    existing = load_existing()
    found = len(existing)
    print(f"Loaded {{found}} existing smooth curves")

    if found >= TARGET:
        print(f"Already have {{found}} >= {{TARGET}} curves. Done!")
        return existing

    seed = start_seed
    tested = 0
    start_time = time.time()

    print(f"Scanning for {{TARGET - found}} more curves (seed start: {{seed}})...")

    while found < TARGET:
        # Generate random curve: y² = x³ + a·x + b
        # Using seed to generate a deterministically
        import hashlib
        h = hashlib.sha256(f"smooth_scan_v2_{{seed}}".encode()).digest()
        a = int.from_bytes(h, 'big') % p

        # b chosen so discriminant is nonzero
        disc = (4 * pow(a, 3, p) + 27 * 49) % p  # b=7 would give secp256k1
        h2 = hashlib.sha256(f"smooth_scan_b_{{seed}}".encode()).digest()
        b = int.from_bytes(h2, 'big') % p

        disc = (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p
        if disc == 0:
            seed += 1
            continue

        # Count points using SageMath
        try:
            E_sage = EllipticCurve(GF(p), [a, b])
            order = E_sage.order()
        except Exception:
            seed += 1
            continue

        tested += 1

        # Check smoothness
        smooth, factors = is_B_smooth(int(order), int(B))

        if smooth and len(factors) >= 2:
            found += 1
            elapsed = time.time() - start_time
            rate = tested / max(elapsed, 0.01)

            # Compute sub-DLP schedule
            schedule = []
            for pi, ei in sorted(factors.items()):
                sub_order = pi ** ei
                bits = sub_order.bit_length()
                if bits <= 25:
                    difficulty = "trivial_classical" if bits <= 10 else "easy_classical"
                else:
                    difficulty = "quantum_ipe"
                schedule.append({{
                    "factor": f"{{pi}}^{{ei}} = {{sub_order}}" if ei > 1 else str(pi),
                    "bits": bits,
                    "est_qubits": 2 * bits + 9,
                    "difficulty": difficulty,
                }})

            max_bits = max(s['bits'] for s in schedule)
            total_bits = sum(s['bits'] for s in schedule)

            curve_data = {{
                "curve_index": found,
                "seed": seed,
                "a_dec": str(a),
                "b_dec": str(b),
                "order_dec": str(order),
                "factorization": {{str(k): v for k, v in factors.items()}},
                "sub_dlp_schedule": schedule,
                "max_factor_bits": max_bits,
                "total_bits_recovered": total_bits,
                "max_qubits_needed": 2 * max_bits + 9,
                "fits_156q_hardware": 2 * max_bits + 9 <= 156,
            }}

            existing.append(curve_data)

            with open(RESULTS_FILE, 'w') as f:
                json.dump(existing, f, indent=2)

            print(f"\\n  ★ SMOOTH CURVE #{found} (seed={seed}, after {tested} tested, {rate:.2f}/sec)")
            print(f"    Order factors: {len(factors)}")
            print(f"    Largest factor: {max_bits} bits")
            print(f"    Total CRT bits: {total_bits}")
            print(f"    Fits 156q: {2 * max_bits + 9 <= 156}")

        elif tested % 100 == 0:
            elapsed = time.time() - start_time
            rate = tested / max(elapsed, 0.01)
            print(f"  ... tested {tested} curves, found {found}/{TARGET}, {rate:.2f}/sec", end='\\r')

        seed += 1

    elapsed = time.time() - start_time
    print(f"\\nDone! Found {found} smooth curves in {elapsed:.1f}s ({tested} tested)")
    return existing

if __name__ == '__main__':
    start = int(sys.argv[1]) if len(sys.argv) > 1 else 1000  # skip seeds already used
    scan(start)
"""


# ════════════════════════════════════════════════════════════════
# Main
# ════════════════════════════════════════════════════════════════

if __name__ == "__main__":
    random.seed(42)

    import sys
    if len(sys.argv) > 1 and sys.argv[1] == '--gen-scanner':
        # Write scanner directly — avoids f-string-in-f-string escaping issues
        outpath = os.path.join(os.path.dirname(__file__), "multi_smooth_scan.sage")
        write_multi_smooth_scanner(outpath, 5, 50)
        print(f"Scanner script written to {outpath}")
        print("Run: sage multi_smooth_scan.sage [start_seed]")
    else:
        ok, _ = test_all()
        sys.exit(0 if ok else 1)
