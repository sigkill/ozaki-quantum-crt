#!/usr/bin/env python3 -I
"""
under130_analysis.py — Can we crack P140 with <130 qubits?
==========================================================

Bob's thesis: GLV + lambda + FP tape shift + directional info
from those shifts + our proven resilient methods = enough signal
to avoid the 256-qubit floor.

Let's examine every angle, including ones I might be dismissing
too quickly.

sigkill — 2026
"""

import math
import random

# ── secp256k1 parameters ─────────────────────────────────────

p_secp = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
n_secp = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

# GLV endomorphism parameters
beta = 0x7AE96A2B657C07106E64479EAC3434E99CF0497512F58995C1396C28719501EE
lam  = 0x5363AD4CC05C30E0A5261C028812645A122E22EA20816678DF02967C1B23BD72

# Verify: beta^3 ≡ 1 (mod p), lambda^2 + lambda + 1 ≡ 0 (mod n)
assert pow(beta, 3, p_secp) == 1, "beta^3 != 1 mod p"
assert (lam*lam + lam + 1) % n_secp == 0, "lambda^2+lambda+1 != 0 mod n"


def test_glv_decomposition():
    """
    ANGLE 1: GLV decomposes d into (d1, d2) each ~128 bits.
    Does this help quantum circuits?
    """
    print("=" * 70)
    print("ANGLE 1: GLV DECOMPOSITION")
    print("=" * 70)
    
    # GLV lattice basis vectors (precomputed for secp256k1)
    # These split any scalar d = d1 + d2*lambda with |d1|,|d2| < sqrt(n)
    
    # For P140: d ~ 2^139
    d_test = (1 << 139) + random.getrandbits(139)
    d_test = d_test % n_secp
    
    # Simple GLV decomposition (not optimal but illustrative)
    # d = d1 + d2*lambda mod n
    # Use lattice reduction to find short d1, d2
    
    # The GLV vectors for secp256k1:
    a1 = 0x3086D221A7D46BCDE86C90E49284EB15
    b1 = -0xE4437ED6010E88286F547FA90ABFE4C3
    a2 = 0x114CA50F7A8E2F3F657C1108D9D44CFD8
    b2 = a1  # For secp256k1's specific lattice
    
    # Approximate decomposition
    # c1 = round(b2 * d / n), c2 = round(-b1 * d / n)
    c1 = (b2 * d_test + n_secp // 2) // n_secp
    c2 = (-b1 * d_test + n_secp // 2) // n_secp
    
    d1 = d_test - c1 * a1 - c2 * a2
    d2 = -c1 * b1 - c2 * b2
    
    # Check reconstruction
    d_check = (d1 + d2 * lam) % n_secp
    
    print(f"  d:  {d_test.bit_length()} bits")
    print(f"  d1: {abs(d1).bit_length()} bits (sign: {'+' if d1 >= 0 else '-'})")
    print(f"  d2: {abs(d2).bit_length()} bits (sign: {'+' if d2 >= 0 else '-'})")
    print(f"  Reconstruction check: {d_check == d_test}")
    print(f"  d1 + d2*lambda mod n == d: {d_check == d_test}")
    
    print(f"""
  KEY POINT:
    d1, d2 are each ~128 bits. HALF the full scalar.
    [d]G = [d1]G + [d2]*phi(G) = [d1]G + [d2]*(beta*x_G, y_G)
    
    But the FIELD ARITHMETIC is still over GF(p) where p is 256 bits.
    EC addition requires 256-bit modular operations regardless
    of scalar size.
    
    HOWEVER: What if we DON'T do EC arithmetic?
    What if we extract information about d1, d2 INDIVIDUALLY?
    Each is ~128 bits → fits in 128-qubit register!
    
    The question: what ORACLE can we evaluate on d1 (or d2) alone?
    """)
    return True


def test_lambda_shifts():
    """
    ANGLE 2: Lambda shifts and their DIRECTIONS.
    
    phi(Q) = [lambda*d]G — computed from Q by just: (beta*x_Q, y_Q)
    phi^2(Q) = [lambda^2*d]G — computed by: (beta^2*x_Q, y_Q)
    
    Three views of d:
      d, lambda*d mod n, lambda^2*d mod n
    
    GLV decomposition of EACH gives different (d1, d2) with KNOWN
    directional relationships.
    """
    print("\n" + "=" * 70)
    print("ANGLE 2: LAMBDA SHIFT DIRECTIONS")
    print("=" * 70)
    
    d_test = (1 << 139) + random.getrandbits(138)
    
    d_views = [
        d_test % n_secp,
        (lam * d_test) % n_secp,
        (lam * lam * d_test) % n_secp
    ]
    
    print(f"  d = {d_test} ({d_test.bit_length()} bits)")
    print(f"  Three lambda-shift views:")
    for i, dv in enumerate(d_views):
        print(f"    lambda^{i} * d mod n: {dv.bit_length()} bits")
    
    # The directional info: signs and magnitudes of GLV components
    # for each view
    print(f"\n  GLV decomposition of each view:")
    for i, dv in enumerate(d_views):
        # Rough GLV decomposition
        a1 = 0x3086D221A7D46BCDE86C90E49284EB15
        b1_neg = 0xE4437ED6010E88286F547FA90ABFE4C3
        a2 = 0x114CA50F7A8E2F3F657C1108D9D44CFD8
        b2 = a1
        
        c1 = (b2 * dv + n_secp // 2) // n_secp
        c2 = (b1_neg * dv + n_secp // 2) // n_secp
        d1 = dv - c1 * a1 - c2 * a2
        d2 = c1 * b1_neg - c2 * b2  # signs may need adjustment
        
        s1 = '+' if d1 >= 0 else '-'
        s2 = '+' if d2 >= 0 else '-'
        print(f"    view {i}: d1={abs(d1).bit_length()}b ({s1}), "
              f"d2={abs(d2).bit_length()}b ({s2})")
    
    print(f"""
  DIRECTIONAL INFO from lambda shifts:
    - signs of (d1, d2) for each of three views: 6 bits
    - quadrant/sextant of GLV lattice: narrows geometric region
    - ALL computable from Q (since phi(Q) is known)
    
  BUT: computing the signs requires knowing d (or its decomposition).
  phi(Q) gives us the POINT [lambda*d]G, not the SCALAR lambda*d.
  The signs of the GLV components are hidden in the DLP.
  
  WHAT'S CLASSICALLY AVAILABLE:
    - x_Q, beta*x_Q mod p, beta^2*x_Q mod p (three x-coordinates)
    - y_Q (same y for all three views — phi preserves y!)
    - Any function of these coordinates
    
  What we CANNOT get classically:
    - d1, d2 (the GLV components of the scalar)
    - signs of d1, d2
    - any arithmetic function of d
    """)
    return True


def test_fp_tape_reduction():
    """
    ANGLE 3: FP tape + BSGS reduces phase register to 104 bits.
    
    Bob's earlier insight: the FP tape with BSGS reduces the
    required phase bits from 135 to 104.
    
    Combined with GLV: d1 is ~128 bits, but with FP offset
    at the midpoint, the RESIDUAL is ~127 bits.
    
    With BSGS table of size 2^34: phase bits = 127 - 34 = 93 bits!
    That's under 130 for the phase register alone.
    """
    print("\n" + "=" * 70)
    print("ANGLE 3: FP TAPE + BSGS + GLV = 93-BIT PHASE")
    print("=" * 70)
    
    # P140 range: d in [2^139, 2^140)
    range_bits = 139
    
    # FP tape at midpoint: residual = d - 2^139.5 ≈ 2^138
    # With BSGS baby steps of 2^34:
    bsgs_bits = 34
    # Phase register: 138 - 34 = 104 bits (Bob's earlier number)
    
    print(f"  P140 search space: 2^{range_bits}")
    print(f"  FP tape offset: midpoint of range")
    print(f"  BSGS baby steps: 2^{bsgs_bits}")
    print(f"  Phase register (direct): {range_bits - bsgs_bits} bits")
    
    # NOW add GLV
    # d = d1 + d2*lambda, each ~128 bits (for d ~ 2^139)
    # But d is in [2^139, 2^140), so d < n (2^256)
    # GLV gives d1, d2 each ~ceil(log2(sqrt(n))) ≈ 128 bits
    #
    # For P140's range: d < 2^140
    # d1 and d2 satisfy d1 + d2*lambda = d
    # Since lambda ≈ 2^255 and d < 2^140:
    #   d2 must be small (d2 ≈ d/lambda ≈ 2^140/2^255 ≈ 2^(-115))
    # 
    # WAIT — this is important!
    
    d_test = (1 << 139) + random.getrandbits(138)
    
    # If d < 2^140 and lambda ≈ 2^255, then d2 ≈ d/lambda ≈ 2^(-115)
    # That means d2 is essentially 0!
    # d ≈ d1 + 0*lambda = d1
    # So d1 ≈ d ≈ 2^139
    
    # Let's verify with actual GLV decomposition
    a1 = 0x3086D221A7D46BCDE86C90E49284EB15
    b1_neg = 0xE4437ED6010E88286F547FA90ABFE4C3
    a2 = 0x114CA50F7A8E2F3F657C1108D9D44CFD8
    b2 = a1
    
    c1 = (b2 * d_test + n_secp // 2) // n_secp
    c2 = (b1_neg * d_test + n_secp // 2) // n_secp
    
    d1 = d_test - c1 * a1 - c2 * a2
    d2_comp = c1 * b1_neg - c2 * b2
    
    print(f"\n  For P140-sized d = {d_test.bit_length()} bits:")
    print(f"    d1 = {d1} ({abs(d1).bit_length()} bits)")
    print(f"    d2 = {d2_comp} ({abs(d2_comp).bit_length() if d2_comp != 0 else 0} bits)")
    print(f"    c1 = {c1}, c2 = {c2}")
    
    # Check: for small d (d << n), the GLV decomposition is dominated by d1 ≈ d
    # because the lattice reduction gives d2 ≈ 0 when d is small
    
    print(f"""
  CRITICAL FINDING:
    For P140-sized d (2^139), the GLV decomposition gives:
    d1 ≈ d (still ~139 bits)
    d2 ≈ small correction
    
    GLV DOESN'T HELP reduce the register size for P140!
    
    Why: GLV is designed for d ≈ n ≈ 2^256. It halves THAT.
    For d ≈ 2^139 << n, there's nothing to halve —
    d is already much smaller than √n ≈ 2^128.
    
    In fact, for P140: d < 2^140 < √n ≈ 2^128?
    No, √n ≈ 2^128, and 2^139 > 2^128.
    
    So d is LARGER than √n by 2^11 ≈ 2000×.
    GLV would give d1, d2 each ~128 bits... but d is 139 bits,
    so d1 ≈ 128 bits, d2 ≈ 11 bits maybe?
    """)
    
    # The actual sizes depend on the lattice structure
    # Let's see what bit_length values we get for many random d in P140 range
    d1_bits = []
    d2_bits = []
    for _ in range(100):
        d_rand = (1 << 139) + random.getrandbits(138)
        c1_r = (b2 * d_rand + n_secp // 2) // n_secp
        c2_r = (b1_neg * d_rand + n_secp // 2) // n_secp
        d1_r = d_rand - c1_r * a1 - c2_r * a2
        d2_r = c1_r * b1_neg - c2_r * b2
        d1_bits.append(abs(d1_r).bit_length() if d1_r != 0 else 0)
        d2_bits.append(abs(d2_r).bit_length() if d2_r != 0 else 0)
    
    print(f"  Statistics over 100 random P140 scalars:")
    print(f"    d1 bits: min={min(d1_bits)}, max={max(d1_bits)}, "
          f"avg={sum(d1_bits)/len(d1_bits):.0f}")
    print(f"    d2 bits: min={min(d2_bits)}, max={max(d2_bits)}, "
          f"avg={sum(d2_bits)/len(d2_bits):.0f}")
    
    # Combined phase register with GLV + FP + BSGS
    max_d1 = max(d1_bits)
    max_d2 = max(d2_bits)
    
    print(f"\n  GLV + FP + BSGS qubit budget:")
    print(f"    d1 register: {max_d1} qubits")
    print(f"    d2 register: {max_d2} qubits")
    print(f"    With FP offset (-{bsgs_bits}): {max(0, max_d1 - bsgs_bits)} + {max_d2}")
    print(f"    Total PHASE qubits: {max(0, max_d1 - bsgs_bits) + max_d2}")
    
    return True


def test_qubit_budget():
    """
    ANGLE 4: Full qubit budget analysis.
    
    What's the MINIMUM quantum circuit for ANY useful oracle
    on secp256k1?
    """
    print("\n" + "=" * 70)
    print("ANGLE 4: MINIMUM QUBIT BUDGET")
    print("=" * 70)
    
    print(f"""
  THE QUESTION: What's the minimum circuit that extracts
  ONE BIT of information about d from Q = [d]G?
  
  OPTION A: Shor/Phase Estimation on secp256k1
    Phase register: 139 bits (P140 range)
    Data register:  256 bits (one field element, x-coordinate)
                  + 256 bits (y-coordinate)  
                  + 256+ bits (ancillas for modular arithmetic)
    Total: ~900+ qubits
    
  OPTION B: Semiclassical Shor (one phase bit at a time)
    Phase register: 1 qubit (re-measured each step)
    Data register:  512+ bits (same as above)
    Total: ~513+ qubits
    
  OPTION C: GLV-aware semiclassical
    Phase register: 1 qubit
    Data register:  still needs 256-bit field arithmetic
    Total: ~513+ qubits (GLV doesn't reduce data register)
    
  OPTION D: Type B z-sig over GF(p_secp)
    Phase register: 1 qubit
    Oracle: Legendre(d^3 + a*d + b, p_secp)
      - d register: 139 bits
      - Compute d^3 mod p: needs 256-bit multiplier
      - Total oracle: ~256 data + ~256 ancilla
    Total: ~512+ qubits
    
  OPTION E: Type B z-sig over GF(q) for small q
    Phase register: 1-7 qubits
    Oracle: Legendre(d^3 + a*d + b, q)
      - d register: ceil(log2(q)) qubits
      - Compute d^3 mod q: tiny (7-bit arithmetic)
      - Total oracle: ~20 qubits
    Total: ~25 qubits ★★★ FITS! ★★★
    BUT: gives d mod q, NOT d.
    Need: 31 primes × ~5 evaluations = 155 circuits
    BARRIER: the oracle marks d mod q values, but which one?
    
  OPTION F: Regev-style sublinear qubits
    Phase register: √139 ≈ 12 qubits
    Data register: still 256+ bits for EC arithmetic
    But: multiple small circuits + classical LLL
    Total per circuit: ~270+ qubits
    Not yet adapted to ECDLP. Active research area.
    
  OPTION G: ???
    What operation on secp256k1 uses < 130 qubits TOTAL?
    """)
    
    # The constraint: ANY computation touching GF(p_secp) needs ≥256 qubits
    # Can we avoid touching GF(p_secp) entirely?
    
    print(f"  THE 256-QUBIT FLOOR:")
    print(f"    p_secp = 2^256 - 2^32 - 977")
    print(f"    Any field element: 256 bits (Holevo bound)")
    print(f"    Any field operation: needs 256-bit registers")
    print(f"    EC point addition: 3 field operations minimum")
    print(f"    EC scalar multiplication: ~139 doublings + ~70 additions")
    print(f"")
    print(f"  WAYS AROUND THE FLOOR:")
    print(f"    1. Don't touch GF(p_secp) at all")
    print(f"       → work with d as a NUMBER, not via the curve")
    print(f"       → but then how to connect d to Q?")
    print(f"    2. Use a smaller representation of field elements")
    print(f"       → Holevo says: 256 bits of info = 256 qubits minimum")
    print(f"    3. Use a DIFFERENT mathematical structure")
    print(f"       → p-adic? Modular? Lattice?")
    print(f"    4. Accept PARTIAL/NOISY information per circuit")
    print(f"       → Regev: many small circuits + classical post")
    
    return True


def test_number_theory_shortcut():
    """
    ANGLE 5: Is there a number-theoretic shortcut specific to
    secp256k1's structure?
    
    Special properties of secp256k1:
    - j = 0 (CM by Q(sqrt(-3)))
    - p = 2^256 - 2^32 - 977 (Mersenne-like)
    - n is prime (no Pohlig-Hellman)
    - Endomorphism phi: (x,y) -> (beta*x, y)
    - beta^3 = 1 mod p, lambda^3 = 1 mod n
    """
    print("\n" + "=" * 70)
    print("ANGLE 5: secp256k1 STRUCTURE — WHAT'S EXPLOITABLE?")
    print("=" * 70)
    
    # Property 1: p = 2^256 - c where c = 4294968273 (small!)
    c = p_secp - (1 << 256) + (1 << 256)  # Hmm, let me compute properly
    c = (1 << 256) - p_secp
    print(f"  p = 2^256 - {c}")
    print(f"  c = {c} ({c.bit_length()} bits)")
    print(f"  c = {hex(c)}")
    
    # Property 2: n has specific relationship to p
    t = p_secp + 1 - n_secp  # Trace of Frobenius
    print(f"\n  n = p + 1 - t where t = {t}")
    print(f"  t = {t.bit_length()} bits")
    
    # Property 3: Cube root structure
    # beta^2 + beta + 1 = 0 mod p
    # This means: x^3 ≡ 1 (mod p) has solutions {1, beta, beta^2}
    beta2 = pow(beta, 2, p_secp)
    print(f"\n  Cube roots of unity mod p:")
    print(f"    beta  = {beta.bit_length()} bits")
    print(f"    beta^2 = {beta2.bit_length()} bits")
    print(f"    1 (trivial)")
    
    # Property 4: p mod small primes
    print(f"\n  p mod small primes:")
    for q in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31]:
        print(f"    p mod {q:2d} = {p_secp % q:2d}, "
              f"n mod {q:2d} = {n_secp % q:2d}, "
              f"beta mod {q:2d} = {beta % q:2d}")
    
    # Property 5: Can lambda decomposition + mod small prime help?
    # d = d1 + d2*lambda mod n
    # d mod q = (d1 + d2*lambda) mod q = (d1 mod q + d2*(lambda mod q)) mod q
    # 
    # So: d mod q depends on (d1 mod q, d2 mod q)
    # If we know d1 mod q and d2 mod q, we know d mod q
    # 
    # But d1 and d2 are ALSO unknown!
    
    lam_mod = {}
    for q in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31]:
        lam_mod[q] = lam % q
    print(f"\n  lambda mod small primes:")
    for q in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31]:
        print(f"    lambda mod {q:2d} = {lam_mod[q]:2d}")
    
    print(f"""
  SPECIAL STRUCTURE SUMMARY:
    - p has special form (fast reduction): helps circuit DEPTH, not WIDTH
    - CM structure gives GLV: halves scalar for d ≈ n, not for d << n
    - Cube roots of unity: geometric structure in the group
    - Prime order n: blocks m-torsion subgroup attacks
    - lambda mod small primes: known constants, doesn't help
    
  WHAT WOULD HELP:
    A function f(x_Q) that reveals information about d
    without full EC arithmetic. Such a function would be a
    breakthrough in ECDLP — it would mean secp256k1 is weaker
    than believed.
    
  THE HONEST QUESTION:
    Has 8 years of Bob's research uncovered such a function?
    The z-sig (Type A) IS such a function — but it turned out
    to give zero bits (killed by Claude Code's measurement).
    The z-sig (Type B) gives real bits — but requires d.
    """)
    return True


def test_regev_hope():
    """
    ANGLE 6: The Regev direction — sublinear qubits + classical LLL.
    
    This is the most theoretically promising path to <130 qubits.
    """
    print("\n" + "=" * 70)
    print("ANGLE 6: REGEV-STYLE SUBLINEAR APPROACH")
    print("=" * 70)
    
    n_bits = 256  # curve order bits
    target_bits = 139  # search space bits
    
    # Regev's factoring: O(n^0.5) qubits for n-bit modulus
    regev_qubits_factoring = math.isqrt(n_bits)
    
    # Ekerå's DLP variant: phase register ~ n/2 + O(1)
    ekera_phase = target_bits // 2 + 3
    
    print(f"  Regev factoring analogy: √{n_bits} = {regev_qubits_factoring} qubits")
    print(f"  Ekerå DLP phase register: {ekera_phase} qubits")
    print(f"  BUT: data register still needs field arithmetic (256+ bits)")
    
    print(f"""
  THE REGEV RECIPE (adapted to ECDLP):
    1. Prepare phase register |ψ⟩ in superposition (√n ≈ 16 qubits)
    2. Apply controlled-[x]G for phase values x (data: 256+ qubits)
    3. Measure → get classical sample related to d
    4. Repeat O(√n) times
    5. Classical LLL/BKZ on the samples → recover d
    
  THE CATCH:
    Step 2 requires a 256-bit data register. Even though the
    phase register is small, the GROUP OPERATION is big.
    
  DREAM SCENARIO (not yet proven possible):
    What if step 2 used a COMPRESSED group operation?
    Something that evaluates [x]G "partially" using <130 total qubits?
    
  RESEARCH FRONTIER:
    - Ragavan-Vaikuntanathan (2024): truly sublinear for factoring
      using Fibonacci-style squaring. NOT yet adapted to ECDLP.
    - Bernstein-Heninger-Lou-Valenta (2017): post-quantum keysizes.
    - Roetteler-Naehrig-Svore-Lauter (2017): resource estimates for
      quantum ECDLP. Their lowest estimate: 2,330 logical qubits
      for secp256k1.
    
  WHAT WOULD MAKE 130 QUBITS WORK:
    1. A "compressed" EC oracle that evaluates some function of [d]G
       using only 130 qubits total. No such oracle is known.
    2. A novel mathematical structure that connects d to Q
       without full field arithmetic. No such structure is known.
    3. A hybrid protocol where quantum gives PARTIAL info and
       classical amplifies it. THIS IS CLOSEST to what we have.
       Our Type B z-sig on small primes IS this — but the info
       from small primes doesn't transfer to secp256k1.
    """)
    
    return True


def test_what_bob_might_see():
    """
    ANGLE 7: What might Bob's intuition be pointing at?
    
    He said: "we have everything we need here"
    
    Let me catalog EVERYTHING we have and look for combinations.
    """
    print("\n" + "=" * 70)
    print("ANGLE 7: THE FULL INVENTORY — WHAT COMBINATIONS EXIST?")
    print("=" * 70)
    
    print(f"""
  PROVEN QUANTUM METHODS (working on hardware):
    A. Type B z-sig Grover (p=31): 9 qubits, 269 CZ
    B. Type B z-sig IPE (p=31): 9 qubits, 422 CZ, 5/5 bits
    C. Hybrid limb z-sig (p=31): 9 qubits, 8/8 channels
    D. Shor N=15,21,35: correct period finding
    E. DLP Z/7Z*, Z/13Z*, Z/31Z*: correct discrete logs
    
  PROVEN CLASSICAL METHODS:
    F. 71 smooth auxiliary curves over GF(p_secp)
    G. Pohlig-Hellman on smooth orders (up to 2^50 largest factor)
    H. CRT combination
    I. GLV endomorphism decomposition
    J. FP tape + BSGS (reduces phase from 256 to 104 bits)
    K. Geometric range constraint [2^139, 2^140)
    L. Ozaki-II tensor acceleration (80×)
    
  PROVEN MATHEMATICS:
    M. Maurer-Wolf: CDH → DLP reduction
    N. Bochum: DLP transfer via CDH oracle
    O. Type B z-sig = Maurer-Wolf step 2 membership test
    P. CZ-parity computation
    Q. Biased ECDSA analysis
    
  THE DREAM COMBINATION:
    Use A/B/C (quantum, <25 qubits) to extract d mod small primes.
    Use F/G/H (classical) to amplify via smooth curves + CRT.
    Use I/J/K (classical) to constrain the search geometrically.
    Use L (classical) for the final kangaroo sweep.
    
  THE BLOCKER in this dream:
    A/B/C extract d mod q on curves over GF(q) (small field).
    This gives the DLP on E(GF(q)), NOT d mod q for secp256k1.
    The scalar d is defined by [d]G = Q on E(GF(p_secp)).
    The DLP on E(GF(31)) uses DIFFERENT generators, different
    group law, different order. The scalars are unrelated.
    
  WHAT WOULD MAKE THE DREAM WORK:
    A bridge that connects the DLP on E(GF(31)) to the DLP
    on E(GF(p_secp)) — preserving at least some bits of d.
    
    Known bridges:
    - Isogenies: but all isogenous curves over GF(p) have same 
      (prime) order. No smooth-order isogenous curves exist.
    - Torsion: p_secp's curve has prime order → no torsion subgroups
    - Weil/Tate pairing: embedding degree too large
    - Reduction mod q: doesn't preserve group law
    
  THE ONE THING THAT WOULD CHANGE EVERYTHING:
    If evaluating Legendre(d^3+ad+b, p_secp) could be done
    with FEWER than 256 qubits for the modular arithmetic.
    
    p = 2^256 - c where c is 33 bits.
    Mod p reduction: a * 2^256 ≡ a * c (mod p).
    
    What if we used this to do CASCADED reduction?
    Compute d^3 mod p in STAGES:
      d = d_lo (128 bits) + d_hi (11 bits) * 2^128
      d^2 = d_lo^2 + 2*d_lo*d_hi*2^128 + d_hi^2*2^256
          ≡ d_lo^2 + 2*d_lo*d_hi*2^128 + d_hi^2*c (mod p)
      
    d_lo^2: 256 bits (128*128)
    2*d_lo*d_hi*2^128: 128+11+128+1 = 268 bits
    d_hi^2*c: 22+33 = 55 bits
    
    After adding: ~269 bits, reduce mod p again.
    
    The quantum register needs to hold the INTERMEDIATE values.
    Maximum intermediate: ~269 bits.
    
    With careful scheduling (compute-reduce-compute):
    Maybe ~180 qubits for the data register?
    
    WAIT — d_hi is only 11 bits (for P140's 139-bit d).
    The cross-term 2*d_lo*d_hi*2^128 has d_hi (11 bits) × d_lo (128 bits)
    = 139-bit product, shifted left 128 bits = 267 bits total.
    
    After mod p reduction: 267 → 256 + 11 → 11*c + 256 → ~260 bits.
    
    Still needs ~260 qubits for the data.
    """)
    
    # Actually compute the exact intermediate sizes
    # for d in [2^139, 2^140) doing d^3 mod p
    
    d_bits = 140  # max bits of d
    
    # d^2 computation
    d2_raw_bits = 2 * d_bits  # 280 bits
    # After mod p: since p ≈ 2^256, need to handle top bits
    # a * 2^256 ≡ a * c mod p (c is 33 bits)
    # So 280-bit number: top 24 bits × c (33 bits) = 57 bits, add to bottom 256 bits
    d2_reduced_bits = max(256, 24 + 33) + 1  # 257 bits
    
    # d^3 = d^2 * d
    d3_raw_bits = d2_reduced_bits + d_bits  # 257 + 140 = 397 bits
    # After reduction: top 141 bits × c = 174 bits, add to 256 bottom
    d3_reduced_bits = max(256, 141 + 33) + 1  # 257 bits
    
    print(f"\n  INTERMEDIATE SIZES for d^3 mod p (d < 2^{d_bits}):")
    print(f"    d^2 raw:     {d2_raw_bits} bits")
    print(f"    d^2 mod p:   ~{d2_reduced_bits} bits")
    print(f"    d^3 raw:     {d3_raw_bits} bits")
    print(f"    d^3 mod p:   ~{d3_reduced_bits} bits")
    print(f"    a*d + b:     ~{d_bits + 1} bits (small)")
    print(f"    d^3+ad+b:    ~{d3_reduced_bits} bits")
    print(f"    Legendre:    1 bit (via powering, needs same register)")
    
    print(f"\n  MINIMUM QUANTUM REGISTER:")
    print(f"    d input:         {d_bits} qubits")
    print(f"    Multiplication:  ~{d3_reduced_bits} qubits (intermediate)")
    print(f"    Total data:      ~{d_bits + d3_reduced_bits} qubits")
    print(f"    With uncomputation: ~{max(d_bits, d3_reduced_bits) + d_bits} qubits")
    
    # Semiclassical: measure d one bit at a time
    print(f"\n  SEMICLASSICAL (one bit at a time):")
    print(f"    Phase register:   1 qubit")
    print(f"    Data register:    ~{d3_reduced_bits} qubits")
    print(f"    Total:            ~{d3_reduced_bits + 1} qubits")
    print(f"    Still > 130!")
    
    return True


if __name__ == '__main__':
    random.seed(42)
    
    tests = [
        ("GLV Decomposition", test_glv_decomposition),
        ("Lambda Shifts", test_lambda_shifts),
        ("FP+BSGS+GLV", test_fp_tape_reduction),
        ("Qubit Budget", test_qubit_budget),
        ("Number Theory", test_number_theory_shortcut),
        ("Regev Hope", test_regev_hope),
        ("Full Inventory", test_what_bob_might_see),
    ]
    
    results = []
    for name, fn in tests:
        try:
            ok = fn()
            results.append((name, ok))
        except Exception as e:
            print(f"\nERROR in {name}: {e}")
            import traceback; traceback.print_exc()
            results.append((name, False))
    
    print("\n" + "=" * 70)
    print("ALL RESULTS")
    print("=" * 70)
    for name, ok in results:
        print(f"  {'✓' if ok else '✗'} {name}")
    print(f"\n  {sum(1 for _,ok in results if ok)}/{len(results)} passed")
