#!/usr/bin/env python3 -I
"""
sprint_48h.py — 48-Hour Build Plan for P140 Pipeline
What we build NOW to close the remaining 5 gaps.

sigkill, December 2026
"""

def sprint_plan():
    print("""
╔══════════════════════════════════════════════════════════════════╗
║               48-HOUR BUILD SPRINT — P140 PIPELINE              ║
║                                                                  ║
║  Goal: Close maximum gaps. Build the machinery that solves it    ║
║  when the last piece drops.                                      ║
╚══════════════════════════════════════════════════════════════════╝

BUILD 1: SMOOTH CURVE SCANNER (Hours 0-8)
═════════════════════════════════════════
Target: Gap #10 (Schoof/SEA for 256-bit)

What: Find elliptic curves over F_p (secp256k1's field) whose
      group order is B-smooth (all prime factors ≤ B).

Why:  This is the CRITICAL missing piece for the Bochum pipeline.
      Once we have a smooth curve, CRT-Ozaki decomposes the DLP
      into sub-problems that FIT on ibm_kingston (156 qubits).

How:
  - Use SageMath's EllipticCurve.order() (Schoof/SEA/Satoh)
  - Random curves: y² = x³ + ax + b, random a,b ∈ F_p
  - Smoothness test: factor #E(F_p), check all factors ≤ B
  - Target: B = 2^40 (40-bit sub-DLPs → ~130 qubits each)

Math check:
  - p ≈ 2^256, group orders ≈ 2^256
  - Prob(2^256 is 2^40-smooth) ≈ (256/40)^(-256/40) ≈ 6.4^(-6.4)
  - ≈ 1 in 60,000 curves
  - Schoof for 256-bit: ~5 sec/curve in SageMath
  - 60,000 × 5 = 300,000 sec ≈ 83 hours single-core
  - 20 parallel SageMath workers: ~4 hours ✓
  
Deliverable: smooth_curve_scanner.py
  - Parallelized Schoof/SEA scanner
  - Outputs: curve equation, group order, factorization
  - Sorted by smoothness bound


BUILD 2: CRT ORACLE CIRCUIT DESIGNER (Hours 8-16)
══════════════════════════════════════════════════
Target: Gap #13 (Quantum Semaev oracle) + ECDSA.Fail entry

What: Design quantum circuits for EC point addition using
      CRT-decomposed modular arithmetic (projective coords).

Why:  Novel approach nobody else is using. Projective coords
      avoid modular inversion. CRT splits 256-bit arithmetic
      into parallel k-bit operations.

How:
  - Projective point addition formulas (no division)
  - CRT: p represented via coprime moduli m₁,...,mₖ
  - Each sub-circuit: point add mod mᵢ (~3⌈log₂(mᵢ)⌉ qubits)
  - All sub-circuits run in parallel (quantum register)
  - Total: k × 3⌈log₂(mᵢ)⌉ + ancilla qubits
  
Key insight: CRT doesn't save QUBITS (register ≥ 768 for 256-bit)
             but it CAN save GATES (depth O(k²) vs O(n²))
             AND enables partial computation on current hardware

Deliverable: crt_oracle_designer.py
  - Circuit design + resource estimation
  - Comparison with ECDSA.Fail leaderboard
  - Qiskit circuit generation for sub-problems


BUILD 3: END-TO-END PIPELINE INTEGRATOR (Hours 16-24)
════════════════════════════════════════════════════
Target: Gaps #9, #12 (SqDH at scale, Bochum at scale)

What: A single script that RUNS the full attack when given
      the missing pieces as inputs.

Why:  When hardware/algorithms catch up, we plug in and GO.
      No re-implementation needed. Every piece tested.

Pipeline:
  Input: Q (public key from P140)
  
  Stage 1: Smooth Curve Selection
    → Uses scanner output (Build 1)
    → Selects best smooth curve E' for given hardware
    → Computes Pohlig-Hellman decomposition of #E'
  
  Stage 2: DLP Transfer (placeholder for CDH oracle)
    → Maps Q to Q' on E' via Bochum reduction
    → Requires CDH oracle (pluggable interface)
    → For now: works on small test curves end-to-end
  
  Stage 3: Sub-DLP Extraction
    → Pohlig-Hellman decomposes DLP on E'
    → Each sub-DLP → quantum circuit (CRT-Ozaki)
    → Semiclassical IPE with majority voting
    → IBM submission queue management
  
  Stage 4: CRT Reconstruction
    → Combine sub-DLP results via CRT
    → Recover d mod #E'
    → If #E' > search range: done
    → If not: narrows range for kangaroo
  
  Stage 5: Kangaroo Finish
    → Feed narrowed range to RCKangaroo
    → GPU fleet handles remaining bits
  
Deliverable: p140_full_pipeline.py
  - Pluggable CDH oracle interface
  - Works end-to-end on test curves NOW
  - Scales to secp256k1 when CDH oracle exists


BUILD 4: QUANTUM WALK SqDH ANALYZER (Hours 24-32)
═════════════════════════════════════════════════
Target: Gap #9 (SqDH oracle at scale)

What: Design a quantum walk on the factor-base decomposition
      graph for SqDH relation collection.

Why:  Quantum walks can achieve BETTER-THAN-GROVER speedups
      for structured search. If this works:
      - SqDH cost drops from 2^51.2 → potentially 2^34
      - With GEMM on the author's GPUs: further constant factor
      - Makes the full Bochum pipeline FEASIBLE

How:
  - Model SqDH relation-finding as graph problem
  - Semaev polynomial defines the graph structure
  - Quantum walk on the Johnson graph (Ambainis)
  - Estimate walk parameters for secp256k1
  
Deliverable: quantum_walk_sqdh.py
  - Graph model for SqDH decomposition
  - Quantum walk circuit design
  - Resource estimates (qubits, gates, time)
  - Comparison: Grover vs quantum walk vs classical


BUILD 5: ECDSA.FAIL SUBMISSION + PAPER 4 (Hours 32-48)
═════════════════════════════════════════════════════
Target: Visibility + community validation

What: Package our CRT-Ozaki approach as:
  (a) ECDSA.Fail competition entry
  (b) Paper 4: "CRT-Decomposed Quantum Oracles for ECDLP"

Why:  
  - Nobody else is decomposing via CRT
  - Our approach is COMPLEMENTARY to Luo/Google/EUROCRYPT
  - Competition entry gets immediate community review
  - Paper establishes priority

Paper 4 structure:
  1. CRT decomposition of EC point arithmetic (projective)
  2. Semiclassical IPE with CRT sub-oracles
  3. Connection to Ozaki Scheme II (GEMM acceleration)
  4. Gate depth analysis vs monolithic oracle
  5. Near-term partial extraction on current hardware
  6. Full pipeline: smooth curve + Bochum + CRT-Ozaki

Deliverable: paper4.tex + ecdsa_fail_submission/


WHAT THIS GIVES US AFTER 48 HOURS:
══════════════════════════════════
Before sprint:  8/13 gaps closed (62%)
After sprint:   potentially 11/13 (85%)

  Gap #9  (SqDH at scale):     quantum walk design → PATH FORWARD
  Gap #10 (Schoof/SEA):        scanner built + possibly curves found
  Gap #11 (835q machine):      hardware → can't close, but timeline clear
  Gap #12 (Bochum at scale):   pipeline built, needs CDH oracle plug-in
  Gap #13 (Semaev oracle):     CRT oracle designed + circuits generated

DEPENDENCY CHAIN TO d:
  smooth_curve_scanner → curve found?
    YES → p140_full_pipeline(test_mode) → verify end-to-end
      CDH oracle available? (future)
        YES → p140_full_pipeline(live) → IBM submit → kangaroo → d
        NO  → quantum_walk_sqdh → build SqDH oracle → CDH → pipeline

THE SINGLE REMAINING HARD PROBLEM:
  CDH oracle on secp256k1.
  Everything else is built or buildable.
  CDH = "given [a]G, [b]G, compute [ab]G" = equivalent to ECDLP.
  UNLESS: quantum walk makes SqDH feasible → SqDH gives CDH.
""")

if __name__ == "__main__":
    sprint_plan()
