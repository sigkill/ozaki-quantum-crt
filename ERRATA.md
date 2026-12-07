# Errata and Corrections

**Last updated:** December 7, 2026

This document tracks corrections, retracted claims, and clarifications across all papers in the OhShi Oracle / CRT-Ozaki research program.

---

## Paper 1: CRT-Ozaki Phase Estimation

**No errata.** Core architecture (CRT noise decomposition, 6 IBM hardware experiments, 136-qubit ECDLP record) stands as published.

---

## Paper 2: Universal Multi-Curve CRT-Ozaki + Lattice

**No errata.** Multi-curve universality (secp256k1, P-256, Curve25519, BN254) and lattice integration results stand.

---

## Paper 3: CZ-Limb Beamforming

### ERRATUM 3.1: CZ Parity Oracle Is Classically Computable

**Original claim:** CZ-limb beamforming extracts DLP parity bits via quantum oracle, reducing qubit requirement from 257 to 129.

**Correction:** The CZ parity oracle computes a function of `x_Q` and `x_{Q + 2^j * G}`, both of which are derivable from the public key `Q` alone via classical EC point addition. The oracle is therefore **Type A** (classically computable) and does not provide information about `d` that cannot be obtained classically. The 24/24 IPE steps completed on ibm_fez confirm the hardware works, but the extracted bits are classically computable and do not narrow the DLP search space.

**What survives:**
- The CZ phase-separability theorem (Theorem 1) is correct
- The parity additivity result (Theorem 2) is correct
- The carry boundedness analysis (Lemma 4) is correct
- The BitNet/MoE architectural parallel remains a valid observation
- The 129-qubit architecture correctly implements the CZ-parity circuit
- The hardware validation (ibm_fez, 156 qubits) confirms the circuit runs

**What does not survive:**
- Any claim that the CZ-limb circuit extracts bits of `d` that reduce the classical search space
- The implication that this architecture alone enables ECDLP on current hardware

---

## Paper 4: Comprehensive Methods (current version)

### ERRATUM 4.1: Sub-Torsion Weil Pairing (Retracted)

**Original claim (earlier drafts):** ~15 "free bits" of `d` extractable classically via sub-torsion Weil pairing.

**Correction:** secp256k1 has prime group order N. No sub-torsion exists in E(F_p) because there are no non-trivial subgroups. The ~15 bits claim confused factors of `p - 1` with factors of `N`. **Zero bits of `d` are classically extractable from the public key on secp256k1.** This was confirmed by subtorsion_extract.py and is consistent with the Boneh-Lipton-Shparlinski result (computing `d mod q` for any `q > 1` from the public key is equivalent to the full ECDLP).

### ERRATUM 4.2: Signal Composite Projection (Retracted)

**Original claim (earlier drafts):** 87-117 bit reduction via composite signal projection.

**Correction:** This projection was entirely contingent on quantum IPE residues from Type B oracles. Without quantum oracle access, smooth curves provide **0 classical bits** of reduction. The projection assumed quantum-extracted CRT bits that have not been obtained for secp256k1.

### ERRATUM 4.3: Smooth Curve Transfer (Clarified)

**Original framing:** Smooth auxiliary curves as "quantum fuel" for CRT pipeline, with implication of eventual DLP transfer.

**Clarification (Tate's theorem):** No isogeny exists between secp256k1 (prime order N) and any smooth-order curve over the same field (composite order != N). This is a mathematical impossibility, not a computational barrier. The smooth curves cannot transfer DLP information to secp256k1 regardless of algorithmic advances. Verified: 0/87 curves share order with secp256k1; P140's public key lies on 0/87 smooth curves; coordinate reduction mod small primes fails for all tested primes <= 113. The smooth curves remain valid for DLP instances *on those curves themselves* but are isolated from secp256k1 by Tate's theorem.

### ERRATUM 4.4: RNS Gate Reduction (Corrected)

**Original claim (earlier draft):** 25x gate reduction via RNS encoding.

**Correction:** The 25x figure was for the initial 26-channel, 10-bit RNS basis. The production rns_ec_engine.py uses 75 channels of 9 bits (product > FIELD_P^2 for correct subtraction handling), yielding **809x** parallel gate reduction. The 809x figure is the verified one; the 25x was from an earlier, insufficient basis.

### CORRECTION 4.5: Bits Extracted from P140

**Clarification:** To date, **zero real bits** of the P140 private key have been extracted from the public key via any quantum method. All IBM hardware demonstrations used toy curves with known `d` values. The Kingston CRT pipeline (129 bits from 25 primes) used Type B z-sig oracles on toy curves, not P140. The 88% honest Grover DLP result was on y^2 = x^3 + x + 2 over F_5 (order 4), not secp256k1.

---

## General Corrections

### Classical Signal Space: CLOSED

590+ probes across 71+ paradigm classes (single-point, multi-point, differential, endomorphism-aware, lattice, neural, p-adic, polar/Eisenstein/torus coordinate reframings, cross-system interference stacking) — ALL null at scale. Trained classifier on 33 features: AUC 0.50-0.54 (chance). Chi signal is a delta function at `d` (requires knowing `d`). No classical shortcut exists for secp256k1 ECDLP.

### Hardware Qubit Gap

The OhShi Oracle architecture requires ~1,000 qubits for secp256k1 EC arithmetic (256-bit point coordinates in quantum superposition + arithmetic ancilla). Current IBM hardware provides 120-156 physical qubits. The architecture is proven on toy curves (88% on 4 qubits) but cannot attack production curves until error-corrected hardware reaches ~300 logical qubits (IBM Starling, projected 2029).
