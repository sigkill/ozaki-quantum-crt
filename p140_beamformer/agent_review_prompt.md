# Independent Review Prompt: Z-Sig ↔ Maurer-Wolf DLP Reduction

## Your Role
You are an independent cryptographic reviewer. Your job is to verify or refute the claims below, check the math, and identify any errors, gaps, or overlooked angles. Be adversarial — try to break every claim. If something holds, say so with the specific theorem or reference that supports it. If something fails, explain exactly where and why.

## Background Context

We are working on Bitcoin Puzzle #140: find private key d ∈ [2^139, 2^140) on secp256k1 (y² = x³ + 7 over F_p, p = 2^256 - 2^32 - 977). The public key Q = dG is known. The group order n ≈ 2^256.

We have built a signal stack for kangaroo walk optimization. During this work, we discovered an equivalence between our "z-sig" detection signal and the Maurer-Wolf DLP reduction framework. This document asks you to verify that equivalence and assess its implications.

## Claim 1: Z-Sig Type B = Maurer-Wolf Step 2

**The Maurer-Wolf framework (1996):**
Given curve E(F_p) and target Q = dG, choose auxiliary curves E_i over the same field F_p with smooth group orders. For each auxiliary curve E_i: y² = x³ + a_i·x + b_i:
- Step 1: Transfer the DLP instance to E_i (requires CDH oracle)
- Step 2: Check if d is a valid x-coordinate on E_i, i.e., check whether d³ + a_i·d + b_i is a quadratic residue mod p
- Step 3: If yes, do Pohlig-Hellman on E_i's smooth subgroups to get d mod q_j for each small prime factor q_j of |E_i|
- Step 4: CRT reconstruction from all residues

**Our z-sig Type B:**
For auxiliary curve E_i: y² = x³ + a_i·x + b_i over F_p:
```
z_sig_B(d, E_i) = Legendre(d³ + a_i·d + b_i, p)
                = (d³ + a_i·d + b_i)^((p-1)/2) mod p
                = +1 if d is a valid x-coord on E_i
                = -1 otherwise
```

**Claim:** z_sig_B(d, E_i) is *mathematically identical* to Maurer-Wolf step 2. Both compute the same Legendre symbol. The z-sig IS the membership test.

**Verify:**
1. Is this identification correct? Check the Maurer-Wolf 1996 paper (or Maurer-Wolf 1999, "The Relationship Between Breaking the Diffie-Hellman Protocol and Computing Discrete Logarithms").
2. Does the Legendre symbol Legendre(d³+a·d+b, p) correctly decide whether d is a valid x-coordinate on y² = x³+a·x+b over F_p?
3. Are there edge cases (d = 0, result = 0 mod p, etc.) that break this?

## Claim 2: Signal Composite Achieves CDH Equivalence on Small Curves

On small test curves (20-26 bit), we built a signal composite from:
- Z-sig Type B (Legendre checks across K auxiliary curves)
- Smooth curve residues (d mod q_i from Pohlig-Hellman)
- Biased ECDSA constraints (HNP from nonce leakage)
- Chi-signal (y-parity correlation from walk proximity)
- FP tape (fingerprint tape from distinguished points)

The composite achieved 100% key recovery on all test instances, matching what a CDH oracle would provide.

**Verify:**
1. Does 100% recovery on small curves actually demonstrate CDH equivalence, or just that the search space is small enough to brute-force?
2. The CDH oracle gives you [d²]G, [d·k]G, etc. — polynomial evaluations "in the exponent." Does the signal composite provide EQUIVALENT information, or just correlated information?
3. What breaks when scaling from 20-bit to 140-bit?

## Claim 3: Type A vs Type B Are Algebraically Unrelated

**Z-sig Type A (walk fingerprint):**
```
z_sig_A(P, q_i) = Legendre(x_P³ + 7, q_i)
```
- Input: a POINT P = (x_P, y_P) on secp256k1
- Modulus: small prime q_i ≈ 1000
- Computable from Q without knowing d
- Subject to chi-signal plateau at W ≈ 256

**Z-sig Type B (Maurer-Wolf / scalar):**
```
z_sig_B(d, E_i) = Legendre(d³ + a_i·d + b_i, p)
```
- Input: the SCALAR d
- Modulus: field prime p ≈ 2^256
- NOT computable from Q without knowing d
- No range limitation

**Claim:** These are algebraically unrelated. No known map from Type A to Type B or vice versa.

**Verify:**
1. Is there ANY algebraic connection between Legendre(x_P³+7, q) where P = dG, and Legendre(d³+a'd+b', p)? Note different variables (x_P vs d), different moduli (q vs p), different polynomials.
2. Could reduction mod small primes create a bridge? (E.g., does x_{dG} mod q relate to d mod q in any exploitable way?)
3. Check: the map d → x_{dG} is a rational function of degree ~n/2 (the Weierstrass x-coordinate map). Does this high degree provably prevent linearization?

## Claim 4: Legendre Oracle is Cheapest Known Quantum ECDLP Oracle

**Standard quantum ECDLP oracle (for Grover/Shor):**
- Needs reversible EC scalar multiplication: d → dG
- Cost: ~1,280 field multiplications in-circuit
- Qubits: ~2,500+ (field arithmetic + EC point storage + ancillas)

**Legendre oracle (our proposal):**
- Computes Legendre(d³+a_i·d+b_i, p) for K auxiliary curves
- Cost per curve: ~385 modular multiplications (Euler criterion)
- Qubits: ~1,164 (140 for d + 768 for field workspace + 256 ancillas)
- No EC arithmetic whatsoever

**Claim:** The Legendre oracle is roughly half the qubit cost of the EC arithmetic oracle.

**Verify:**
1. Check the qubit count: is 140 + 768 + 256 = 1,164 accurate for reversible modular exponentiation on 256-bit numbers?
2. Are there cheaper known quantum approaches to ECDLP that we're missing?
3. Is the comparison fair? The Legendre oracle needs the target z-sig pattern, while the EC oracle is self-contained. What's the total system cost including pattern determination?

## Claim 5: Target Pattern Cannot Be Derived from Q

**Claim:** Given Q = dG, there is no known polynomial-time method to compute z_sig_B(d, E_i) = Legendre(d³+a_i·d+b_i, p) for ANY auxiliary curve E_i.

**The one exception (Lauter-Stange):** The EDS ratio Legendre(W_{E,G}(d+1)/W_{E,G}(d), p) IS computable from Q in O((log p)³) time — but only for the MAIN curve E, not auxiliary curves. And it gives ratio/transition information, not absolute QR values.

**Verify:**
1. Is the Lauter-Stange result correctly stated? Check their 2007 paper "Elliptic Divisibility Sequences and Undecidability."
2. Could the EDS ratio be extended to auxiliary curves? What would that require?
3. Is there a known result that PROVES the target pattern is uncomputable from Q (i.e., a formal reduction showing "computing z_sig_B from Q implies solving ECDLP")?
4. The Lauter-Stange paper says the EDS residue problem is "as hard as ECDLP." Is this a proof or a conjecture?

## Claim 6: The Chi-Signal Plateau Is the Weil Bound

**Claim:** The empirical plateau at W ≈ 256 (where the chi-signal correlation between two FP tapes dies to chance) is a consequence of the Hasse-Weil bound on character sums over elliptic curves.

**Verify:**
1. Is there a formal proof connecting the chi-signal plateau to the Weil bound?
2. The Weil bound bounds |Σ χ(f(x))| ≤ 2√p for characters χ and polynomials f of degree d. How does this translate to a specific W value?
3. Could there exist curves where the plateau is significantly larger than 256?
4. Is the plateau a property of the CURVE or of the MEASUREMENT? I.e., could a different measurement function (not y-parity) have a different plateau?

## What To Look For

Beyond verifying the claims above:

1. **Overlooked connections:** Is there any published work connecting signal processing / detection theory to the Maurer-Wolf framework? Check EUROCRYPT, CRYPTO, ASIACRYPT 2024-2026.

2. **The bridge we might be missing:** Is there ANY known method to get information about d³+a·d+b (mod p) from Q = dG? Even partial information? Even a single bit with probability > 1/2?

3. **Alternative quantum approaches:** Beyond Shor and Grover, are there quantum algorithms (quantum walks, adiabatic, variational) that could exploit the Legendre oracle structure without needing the target pattern?

4. **Practical engineering value:** Given the Type A z-sig catch radius of ±W ≈ 1024 in a kangaroo walk with DP spacing ~2^20, what is the actual speedup? Our estimate is ~5 bits (~32×). Is this correct? Could the DP spacing be reduced to 2W to maximize the catch radius benefit, and what would the memory cost be?

## References to Check
- Maurer & Wolf, "The Relationship Between Breaking the Diffie-Hellman Protocol and Computing Discrete Logarithms" (1999)
- Lauter & Stange, on EDS residue and ECDLP hardness (~2007-2015)
- Galbraith, Pollard, Ruprai on kangaroo method optimization (2010-2013)
- Boneh & Venkatesan on hidden number problem (1996)
- Our code: `cdh_signal_composite.py`, `cdh_oracle_ipe.py`, `signal_demo.py` in this repo

## Output Format
For each claim, give:
- **VERIFIED** / **REFUTED** / **PARTIALLY CORRECT** / **UNRESOLVED**
- One paragraph explaining why
- Any references that support or contradict
- If refuted: what specifically is wrong and what the correct statement is
