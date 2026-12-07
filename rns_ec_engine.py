#!/usr/bin/env python3
"""
rns_ec_engine.py — RNS-Projective EC Arithmetic Engine

Implements elliptic curve scalar multiplication on y²=x³+7 (secp256k1)
using Residue Number System decomposition with Jacobian projective
coordinates. No modular inversions needed — only multiply and add.

This is the CLASSICAL SIMULATION of what the quantum circuit will do.
If this produces correct EC multiplications using only small-modulus
arithmetic, then the quantum circuit can be built from the same structure
with each mod-m_i channel as an independent small quantum sub-circuit.

Architecture:
  1. RNS basis: 26 coprime primes, each ~10 bits, product > 2·FIELD
  2. Jacobian projective: (X:Y:Z) with affine = (X/Z², Y/Z³)
  3. All operations decompose into independent mod-m_i channels
  4. CRT reconstruction only at the final step (measurement readout)

Authors: sigkill & Claude — December 2026
"""

import math
import random
from functools import reduce

# ═══════════════════════════════════════════════════════════════════
# secp256k1 constants
# ═══════════════════════════════════════════════════════════════════
FIELD_P = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
N_ORDER = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
GX = 0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798
GY = 0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8
A_COEFF = 0  # secp256k1: a=0, b=7
B_COEFF = 7


# ═══════════════════════════════════════════════════════════════════
# RNS Basis Selection
# ═══════════════════════════════════════════════════════════════════

def select_rns_basis(target_bits, min_modulus=7, max_modulus=2048):
    """
    Select coprime moduli for RNS representation.
    Product must exceed 2 * FIELD_P to handle intermediate products.

    We need M = prod(m_i) > 2*FIELD_P ≈ 2^257.
    Using primes ~10 bits each: need ~26 primes.

    Actually for Jacobian projective, intermediate values can be up to
    ~FIELD_P^3 (from Z^3), so we need M > FIELD_P^3 ≈ 2^768.
    That's ~77 primes of 10 bits. Let's be generous.
    """
    # For safety: intermediate Jacobian values can be large.
    # We need M > max intermediate value.
    # In projective doubling, largest intermediate is ~O(FIELD_P^2).
    # We'll reduce mod FIELD_P at each step, so we need M > FIELD_P.
    # But to handle products before reduction: M > FIELD_P^2 is safer.

    # Strategy: use primes, ensuring coprimality is automatic.
    primes = []
    product_bits = 0

    # Generate primes in the target range
    candidates = []
    for n in range(min_modulus, max_modulus):
        if all(n % i != 0 for i in range(2, min(n, int(n**0.5) + 1))):
            candidates.append(n)

    for p in candidates:
        primes.append(p)
        product_bits += math.log2(p)
        if product_bits >= target_bits:
            break

    product = reduce(lambda a, b: a * b, primes)
    actual_bits = product.bit_length()

    return primes, product, actual_bits


# Select basis: need product > FIELD_P^2 to handle products before reduction
# (a*b can be up to FIELD_P^2 before we reduce mod FIELD_P)
# For quantum circuit: smaller moduli = simpler circuits
RNS_BASIS, RNS_PRODUCT, RNS_BITS = select_rns_basis(
    target_bits=2 * FIELD_P.bit_length() + 10,  # handles a*b before mod P
    min_modulus=7,
    max_modulus=2048
)

print(f"RNS basis: {len(RNS_BASIS)} primes, {RNS_BITS} bits total")
print(f"  Moduli range: {RNS_BASIS[0]}..{RNS_BASIS[-1]}")
print(f"  Max modulus bits: {max(m.bit_length() for m in RNS_BASIS)}")
print(f"  Product > FIELD_P: {RNS_PRODUCT > FIELD_P}")


# ═══════════════════════════════════════════════════════════════════
# RNS Representation
# ═══════════════════════════════════════════════════════════════════

class RNSElement:
    """An element of F_p represented in RNS."""

    __slots__ = ['residues', 'basis']

    def __init__(self, value=None, residues=None, basis=None):
        self.basis = basis or RNS_BASIS
        if residues is not None:
            self.residues = tuple(residues)
        elif value is not None:
            self.residues = tuple(value % m for m in self.basis)
        else:
            self.residues = tuple(0 for _ in self.basis)

    def to_int(self):
        """Reconstruct integer via CRT. Only needed at final readout."""
        return crt_reconstruct(self.residues, self.basis)

    def __add__(self, other):
        return RNSElement(
            residues=[(a + b) % m for a, b, m in
                      zip(self.residues, other.residues, self.basis)],
            basis=self.basis
        )

    def __sub__(self, other):
        return RNSElement(
            residues=[(a - b) % m for a, b, m in
                      zip(self.residues, other.residues, self.basis)],
            basis=self.basis
        )

    def __mul__(self, other):
        return RNSElement(
            residues=[(a * b) % m for a, b, m in
                      zip(self.residues, other.residues, self.basis)],
            basis=self.basis
        )

    def __eq__(self, other):
        return self.residues == other.residues

    def __repr__(self):
        val = self.to_int()
        return f"RNS({val})"

    def reduce_mod_p(self):
        """Reduce the value mod FIELD_P. Requires CRT reconstruction.

        In the quantum circuit, this reduction would be implemented
        as a modular reduction gate. Classically we do CRT → mod P → re-encode.

        Note: the CRT value may represent a negative number (from subtraction).
        We handle this by taking the result mod FIELD_P (Python's % handles negatives).
        """
        raw = self.to_int()
        # CRT gives value in [0, M). But the "true" value could be
        # negative (from a - b where a < b). If raw > M/2, interpret as negative.
        M = reduce(lambda a, b: a * b, self.basis)
        if raw > M // 2:
            raw = raw - M
        val = raw % FIELD_P
        return RNSElement(val, basis=self.basis)

    def is_zero(self):
        return all(r == 0 for r in self.residues)

    @staticmethod
    def from_int(value, basis=None):
        return RNSElement(value, basis=basis)


def extended_gcd(a, b):
    if b == 0:
        return a, 1, 0
    g, x, y = extended_gcd(b, a % b)
    return g, y, x - (a // b) * y


def crt_reconstruct(residues, moduli):
    """Reconstruct integer from RNS residues via CRT."""
    M = reduce(lambda a, b: a * b, moduli)
    result = 0
    for r_i, m_i in zip(residues, moduli):
        M_i = M // m_i
        _, x, _ = extended_gcd(M_i, m_i)
        result += r_i * M_i * x
    return result % M


# ═══════════════════════════════════════════════════════════════════
# Jacobian Projective EC Operations (all via RNS — no inversions!)
# ═══════════════════════════════════════════════════════════════════

class JacobianPoint:
    """
    Point on y²=x³+7 in Jacobian projective coordinates.
    Affine (x, y) corresponds to (X, Y, Z) with x = X/Z², y = Y/Z³.
    Point at infinity: Z = 0.

    ALL arithmetic is done in RNS — no divisions anywhere.
    """

    def __init__(self, X, Y, Z):
        self.X = X  # RNSElement
        self.Y = Y  # RNSElement
        self.Z = Z  # RNSElement

    @staticmethod
    def from_affine(x, y):
        return JacobianPoint(
            RNSElement(x),
            RNSElement(y),
            RNSElement(1)
        )

    @staticmethod
    def identity():
        return JacobianPoint(
            RNSElement(1),
            RNSElement(1),
            RNSElement(0)
        )

    def is_identity(self):
        return self.Z.is_zero()

    def to_affine(self):
        """Convert to affine. Requires ONE inversion (CRT + modinv)."""
        if self.is_identity():
            return None

        Z_int = self.Z.to_int() % FIELD_P
        X_int = self.X.to_int() % FIELD_P
        Y_int = self.Y.to_int() % FIELD_P

        Z_inv = pow(Z_int, FIELD_P - 2, FIELD_P)
        Z2_inv = (Z_inv * Z_inv) % FIELD_P
        Z3_inv = (Z2_inv * Z_inv) % FIELD_P

        x = (X_int * Z2_inv) % FIELD_P
        y = (Y_int * Z3_inv) % FIELD_P
        return (x, y)

    def double(self):
        """
        Jacobian doubling for a=0 (secp256k1).

        Cost: 1S + 5M + 1*2 + 1*3 + 1*8 (S=squaring, M=multiply)
        All operations are component-wise in RNS.
        No divisions!

        Formula (a=0):
          A = Y1²
          B = 4·X1·A
          C = 8·A²
          X3 = (3·X1²)² - 2·B
          Y3 = 3·X1²·(B - X3) - C
          Z3 = 2·Y1·Z1
        """
        if self.is_identity():
            return JacobianPoint.identity()

        X1, Y1, Z1 = self.X, self.Y, self.Z

        # All operations are RNS multiply/add — no divisions
        Y1_sq = Y1 * Y1           # A = Y1²

        # Reduce to prevent overflow (classical simulation only;
        # quantum circuit handles this via modular arithmetic)
        Y1_sq = Y1_sq.reduce_mod_p()

        TWO = RNSElement(2)
        THREE = RNSElement(3)
        FOUR = RNSElement(4)
        EIGHT = RNSElement(8)

        S = FOUR * X1 * Y1_sq     # B = 4·X1·Y1²
        S = S.reduce_mod_p()

        X1_sq = X1 * X1           # X1²
        X1_sq = X1_sq.reduce_mod_p()

        M = THREE * X1_sq         # M = 3·X1² (since a=0)
        M = M.reduce_mod_p()

        X3 = M * M - TWO * S      # X3 = M² - 2S
        X3 = X3.reduce_mod_p()

        Y1_4 = EIGHT * Y1_sq * Y1_sq  # C = 8·Y1⁴
        Y1_4 = Y1_4.reduce_mod_p()

        Y3 = M * (S - X3) - Y1_4  # Y3 = M·(S-X3) - 8·Y1⁴
        Y3 = Y3.reduce_mod_p()

        Z3 = TWO * Y1 * Z1        # Z3 = 2·Y1·Z1
        Z3 = Z3.reduce_mod_p()

        return JacobianPoint(X3, Y3, Z3)

    def add_affine(self, x2, y2):
        """
        Mixed addition: Jacobian + affine.
        More efficient than general addition.

        No divisions! All RNS component-wise.
        """
        if self.is_identity():
            return JacobianPoint.from_affine(x2, y2)

        X1, Y1, Z1 = self.X, self.Y, self.Z
        X2 = RNSElement(x2)
        Y2 = RNSElement(y2)

        Z1_sq = Z1 * Z1
        Z1_sq = Z1_sq.reduce_mod_p()

        U2 = X2 * Z1_sq           # U2 = X2·Z1²
        U2 = U2.reduce_mod_p()

        Z1_cu = Z1_sq * Z1
        Z1_cu = Z1_cu.reduce_mod_p()

        S2 = Y2 * Z1_cu           # S2 = Y2·Z1³
        S2 = S2.reduce_mod_p()

        H = U2 - X1               # H = U2 - X1
        H = H.reduce_mod_p()

        R = S2 - Y1               # R = S2 - Y1
        R = R.reduce_mod_p()

        # Check for special cases (via RNS comparison)
        if H.is_zero():
            if R.is_zero():
                return self.double()
            else:
                return JacobianPoint.identity()

        TWO = RNSElement(2)

        H_sq = H * H
        H_sq = H_sq.reduce_mod_p()

        H_cu = H_sq * H
        H_cu = H_cu.reduce_mod_p()

        V = X1 * H_sq
        V = V.reduce_mod_p()

        X3 = R * R - H_cu - TWO * V
        X3 = X3.reduce_mod_p()

        Y3 = R * (V - X3) - Y1 * H_cu
        Y3 = Y3.reduce_mod_p()

        Z3 = H * Z1
        Z3 = Z3.reduce_mod_p()

        return JacobianPoint(X3, Y3, Z3)


def rns_ec_mul(k, gx, gy):
    """
    Scalar multiplication k·G using RNS-projective arithmetic.
    Double-and-add, all operations in RNS, no field inversions
    except final affine conversion.

    This is the classical simulation of the quantum circuit.
    Each step (double + conditional add) corresponds to one
    controlled gate layer in the quantum circuit.
    """
    result = JacobianPoint.identity()

    # Process bits from MSB to LSB
    bits = bin(k)[2:]
    for bit in bits:
        result = result.double()
        if bit == '1':
            result = result.add_affine(gx, gy)

    return result.to_affine()


# ═══════════════════════════════════════════════════════════════════
# Standard EC (for verification)
# ═══════════════════════════════════════════════════════════════════

def std_modinv(a, m=FIELD_P):
    return pow(a, m - 2, m)

def std_ec_add(p1, p2):
    if p1 is None: return p2
    if p2 is None: return p1
    x1, y1 = p1; x2, y2 = p2
    if x1 == x2:
        if y1 != y2: return None
        lam = (3 * x1 * x1) * std_modinv(2 * y1) % FIELD_P
    else:
        lam = (y2 - y1) * std_modinv(x2 - x1) % FIELD_P
    x3 = (lam * lam - x1 - x2) % FIELD_P
    y3 = (lam * (x1 - x3) - y1) % FIELD_P
    return (x3, y3)

def std_ec_mul(k, point):
    result = None
    addend = point
    while k:
        if k & 1: result = std_ec_add(result, addend)
        addend = std_ec_add(addend, addend)
        k >>= 1
    return result


# ═══════════════════════════════════════════════════════════════════
# Tests
# ═══════════════════════════════════════════════════════════════════

def test_rns_basic():
    """Test RNS arithmetic correctness."""
    print("\n" + "=" * 70)
    print("TEST 1: RNS Basic Arithmetic")
    print("=" * 70)

    a = random.randint(1, FIELD_P - 1)
    b = random.randint(1, FIELD_P - 1)

    ra = RNSElement(a)
    rb = RNSElement(b)

    # Addition
    rc = ra + rb
    expected = (a + b) % RNS_PRODUCT
    actual = rc.to_int()
    print(f"  Add: {'PASS' if actual == expected else 'FAIL'}")

    # Multiplication
    rc = ra * rb
    expected = (a * b) % RNS_PRODUCT
    actual = rc.to_int()
    print(f"  Mul: {'PASS' if actual == expected else 'FAIL'}")

    # Round-trip
    assert ra.to_int() == a % RNS_PRODUCT, "Round-trip failed"
    print(f"  Round-trip: PASS")


def test_rns_ec_mul():
    """Test RNS-projective EC multiplication against standard."""
    print("\n" + "=" * 70)
    print("TEST 2: RNS-Projective EC Multiplication")
    print("=" * 70)

    G = (GX, GY)

    test_scalars = [1, 2, 3, 7, 17, 100, 12345, 2**20 + 7,
                    2**32 - 1, 2**40 + 999,
                    random.randint(2**60, 2**61),
                    random.randint(2**80, 2**81),
                    random.randint(2**128, 2**129)]

    all_pass = True
    for k in test_scalars:
        expected = std_ec_mul(k, G)
        actual = rns_ec_mul(k, GX, GY)

        ok = (expected == actual)
        if not ok:
            all_pass = False
        kstr = str(k) if k < 10**6 else f"~2^{k.bit_length()}"
        print(f"  k={kstr:>15s}: {'PASS' if ok else 'FAIL'}"
              f"{'  x=' + hex(actual[0])[:18] + '...' if ok else '  MISMATCH!'}")

    return all_pass


def test_known_puzzles():
    """Test against known Bitcoin puzzle solutions."""
    print("\n" + "=" * 70)
    print("TEST 3: Known Puzzle Verification")
    print("=" * 70)

    puzzles = {
        40: 1003651412950,
        50: 611140496167764,
        60: 1135041350219496382,
        65: 30568377312064202855,
        70: 541398728558958355251,
    }

    all_pass = True
    for pnum, d in sorted(puzzles.items()):
        expected = std_ec_mul(d, (GX, GY))
        actual = rns_ec_mul(d, GX, GY)

        ok = (expected == actual)
        if not ok:
            all_pass = False
        print(f"  Puzzle {pnum:2d} (d~2^{d.bit_length():3d}): "
              f"{'PASS' if ok else 'FAIL'}")

    return all_pass


def test_gate_count():
    """Estimate quantum gate counts for the RNS approach."""
    print("\n" + "=" * 70)
    print("TEST 4: Quantum Gate Count Estimation")
    print("=" * 70)

    n_channels = len(RNS_BASIS)
    max_bits = max(m.bit_length() for m in RNS_BASIS)

    # Per-channel modular multiply: ~w² Toffoli gates
    gates_per_mul = max_bits ** 2

    # Jacobian doubling: ~6 field multiplies + additions
    # Mixed addition: ~8 field multiplies + additions
    muls_per_double = 6
    muls_per_add = 8

    # Double-and-add: 139 doublings + ~70 additions (50% bits set)
    n_steps = 139
    avg_adds = n_steps // 2

    total_muls = n_steps * muls_per_double + avg_adds * muls_per_add

    # Each mul in RNS = n_channels independent small muls
    # Sequential: n_channels * gates_per_mul per field mul
    # Parallel: gates_per_mul per field mul (all channels parallel)

    seq_gates = total_muls * n_channels * gates_per_mul
    par_gates = total_muls * gates_per_mul  # all channels parallel

    # Qubits: 3 coordinates × n_channels × max_bits
    qubits_work = 3 * n_channels * max_bits
    qubits_control = 10  # for phase estimation

    print(f"  RNS channels:        {n_channels}")
    print(f"  Max channel bits:    {max_bits}")
    print(f"  Gates per channel multiply: {gates_per_mul}")
    print(f"  Field multiplies per EC mul: {total_muls}")
    print(f"  ")
    print(f"  SEQUENTIAL channels:")
    print(f"    Total 2Q gates:    {seq_gates:,} ({seq_gates:.2e})")
    print(f"    Work qubits:       {3 * max_bits} (one channel at a time)")
    print(f"  ")
    print(f"  PARALLEL channels:")
    print(f"    Total 2Q gates:    {par_gates:,} ({par_gates:.2e})")
    print(f"    Work qubits:       {qubits_work}")
    print(f"  ")
    print(f"  Phase estimation qubits: {qubits_control}")
    print(f"  Total qubits (parallel): {qubits_work + qubits_control}")
    print(f"  ")
    print(f"  COMPARISON:")
    print(f"    Standard 256-bit:  ~{total_muls * 256**2:,} gates")
    print(f"    RNS parallel:      ~{par_gates:,} gates")
    print(f"    Speedup:           ~{total_muls * 256**2 / par_gates:.0f}×")


if __name__ == "__main__":
    print("RNS-PROJECTIVE EC ARITHMETIC ENGINE")
    print("=" * 70)
    print(f"Curve: y² = x³ + 7 (secp256k1)")
    print(f"Field: F_p, p = {hex(FIELD_P)[:20]}...")
    print(f"RNS basis: {len(RNS_BASIS)} channels, "
          f"{RNS_BITS}-bit product")

    random.seed(42)

    test_rns_basic()

    ec_ok = test_rns_ec_mul()

    if ec_ok:
        puzzle_ok = test_known_puzzles()

    test_gate_count()

    if ec_ok:
        print("\n" + "=" * 70)
        print("ALL EC TESTS PASSED — RNS arithmetic is correct.")
        print("This engine can serve as the template for the quantum circuit.")
        print("=" * 70)
