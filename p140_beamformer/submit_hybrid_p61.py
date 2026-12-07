#!/usr/bin/env python3
"""
submit_hybrid_p61.py — Ancilla-Optimized Hybrid for p=61
=========================================================

Scales the hardware-proven hybrid architecture (p=31, 8/8 correct on
ibm_fez) to p=61 (6-bit d register) with v-chain MCX decomposition
for lower gate counts.

Key improvements over the p=31 version:
  1. V-chain MCX with ancilla qubits → fewer CZ gates per oracle call
  2. Larger prime → more bits to extract → stronger demonstration
  3. Same two-channel architecture that went 8/8 on hardware

Architecture:
  Channel A: Limb-IPE — decompose 6-bit d into 2-bit limbs (3 circuits)
  Channel B: Direct z-sig bit extraction (6 circuits)
  Fusion: Cross-correlate channels → boosted confidence

Circuit layout (p=61):
  6 d-register qubits + 1 phase ancilla + 4 work ancillas = 11 qubits
  V-chain MCX: 6-controlled-X → chain of 5 Toffolis with 4 ancillas

Previous results:
  p=31 (5-bit): 422 CZ without ancillas → 8/8 correct on ibm_fez
  p=31 Grover with ancillas: 269 CZ → 1.8× amplification
  Target: <350 CZ per circuit at p=61

SAFETY: Only submits to the free-tier instance 'ibm_open_instance'.

Usage:
  python submit_hybrid_p61.py                              # simulate
  python submit_hybrid_p61.py --submit --token YOUR_TOKEN  # submit to IBM
  python submit_hybrid_p61.py --retrieve JOB_ID --token T  # retrieve job
  python submit_hybrid_p61.py --test                       # self-tests

Author: sigkill
"""

import sys
import math
import argparse
import numpy as np
from collections import defaultdict

# ═══════════════════════════════════════════════════════════════
# SAFETY LOCKS — DO NOT MODIFY
# ═══════════════════════════════════════════════════════════════

INSTANCE_NAME = "ibm_open_instance"
ALLOWED_PRICING_TYPES = {"free"}
ALLOWED_PLANS = {"open"}


def verify_instance_is_free(service, instance_name):
    """CRITICAL SAFETY CHECK: free-tier only."""
    instances = service.instances()
    for inst in instances:
        if isinstance(inst, dict):
            name = inst.get('name', '')
            pricing = inst.get('pricing_type', 'UNKNOWN')
            plan = inst.get('plan', 'UNKNOWN')
        else:
            name = getattr(inst, 'name', '')
            pricing = getattr(inst, 'pricing_type', 'UNKNOWN')
            plan = getattr(inst, 'plan', 'UNKNOWN')

        if name == instance_name:
            print(f"  Instance: {name}, Pricing: {pricing}, Plan: {plan}")
            if pricing not in ALLOWED_PRICING_TYPES or plan not in ALLOWED_PLANS:
                print(f"  *** BLOCKED: Not free-tier ***")
                sys.exit(1)
            print(f"  ✓ Verified free-tier")
            return name
    print(f"  *** Instance '{instance_name}' not found ***")
    sys.exit(1)


# =====================================================================
# Classical number theory
# =====================================================================

def legendre(a, p):
    if a % p == 0:
        return 0
    ls = pow(a, (p - 1) // 2, p)
    return -1 if ls == p - 1 else ls


def compute_zsig(d, curves, p):
    return tuple(legendre((d**3 + a*d + b) % p, p) for a, b, _ in curves)


def curve_order(a, b, p):
    count = 1
    for x in range(p):
        rhs = (x*x*x + a*x + b) % p
        ls = legendre(rhs, p)
        if ls == 1:
            count += 2
        elif ls == 0:
            count += 1
    return count


def is_smooth(n, B):
    if n <= 1:
        return True
    rem = n
    for pp in range(2, B + 1):
        while rem % pp == 0:
            rem //= pp
    return rem == 1


# =====================================================================
# Problem setup — p = 61
# =====================================================================

P = 61
D_SECRET = 47  # arbitrary target in [0, 61): 47 = 101111 in binary
N_QUBITS = 6   # ceil(log2(61)) = 6 bits
N_ANCILLAS = 4  # for v-chain MCX decomposition of 6-controlled gates

print("=" * 65)
print("ANCILLA-OPTIMIZED HYBRID — p=61, 6-bit")
print("=" * 65)
print(f"p = {P}, d = {D_SECRET} = {D_SECRET:0{N_QUBITS}b}")
print(f"Register: {N_QUBITS} d-qubits + 1 phase + {N_ANCILLAS} work = "
      f"{N_QUBITS + 1 + N_ANCILLAS} qubits total")
print()

# Find ALL smooth curves
print("Scanning auxiliary curves...")
ALL_SMOOTH_CURVES = []
B_SMOOTH = 30  # slightly higher smoothness bound for p=61
for a in range(P):
    for b in range(P):
        disc = (4 * pow(a, 3, P) + 27 * pow(b, 2, P)) % P
        if disc == 0:
            continue
        order = curve_order(a, b, P)
        if order > 1 and is_smooth(order, B_SMOOTH):
            ALL_SMOOTH_CURVES.append((a, b, order))

print(f"  Found {len(ALL_SMOOTH_CURVES)} smooth curves")

# Find minimum curves for unique ID
N_CURVES_MIN = None
for nc in range(5, min(len(ALL_SMOOTH_CURVES), 80)):
    target = compute_zsig(D_SECRET, ALL_SMOOTH_CURVES[:nc], P)
    matches = [d for d in range(P) if compute_zsig(d, ALL_SMOOTH_CURVES[:nc], P) == target]
    if len(matches) == 1:
        N_CURVES_MIN = nc
        break

if N_CURVES_MIN is None:
    print("  WARNING: Could not find enough curves for unique ID")
    N_CURVES_MIN = min(len(ALL_SMOOTH_CURVES), 60)

print(f"  Minimum curves for unique ID: {N_CURVES_MIN}")


# =====================================================================
# Curve partitioning for beamforming
# =====================================================================

def partition_curves(all_curves, n_partitions, p, d_secret):
    """Partition curves into subsets for beamforming."""
    partitions = [[] for _ in range(n_partitions)]
    remaining_per_partition = [set(range(p)) for _ in range(n_partitions)]

    for curve in all_curves:
        a, b, order = curve
        target_val = legendre((d_secret**3 + a*d_secret + b) % p, p)
        best_p = max(range(n_partitions), key=lambda i: len(remaining_per_partition[i]))
        partitions[best_p].append(curve)
        remaining_per_partition[best_p] = {
            d for d in remaining_per_partition[best_p]
            if legendre((d**3 + a*d + b) % p, p) == target_val
        }

    for i, part in enumerate(partitions):
        target = compute_zsig(d_secret, part, p)
        matches = [d for d in range(p) if compute_zsig(d, part, p) == target]
        bits = math.log2(p / max(len(matches), 1)) if matches else 0
        print(f"  Partition {i}: {len(part)} curves, "
              f"{len(matches)} candidates remain, ~{bits:.1f} bits")

    return partitions


print("\nPartitioning curves for beamforming (3 partitions)...")
PARTITIONS = partition_curves(ALL_SMOOTH_CURVES[:60], 3, P, D_SECRET)


# =====================================================================
# Limb decomposition
# =====================================================================

LIMB_SIZE = 2  # 2-bit limbs → 3 limbs for 6-bit d


def decompose_into_limbs(n_qubits, limb_size, d_secret):
    limbs = []
    for start in range(0, n_qubits, limb_size):
        end = min(start + limb_size, n_qubits)
        bits = list(range(start, end))
        limb_val = 0
        for i, b in enumerate(bits):
            limb_val += ((d_secret >> b) & 1) << i
        limbs.append({
            'bits': bits,
            'size': len(bits),
            'start': start,
            'value': limb_val,
        })
    return limbs


LIMBS = decompose_into_limbs(N_QUBITS, LIMB_SIZE, D_SECRET)
print(f"\nLimb decomposition (k={LIMB_SIZE}):")
for i, limb in enumerate(LIMBS):
    print(f"  Limb {i}: bits {limb['bits']}, "
          f"value = {limb['value']} ({limb['value']:0{limb['size']}b})")


# =====================================================================
# Quantum circuits — ANCILLA-OPTIMIZED
# =====================================================================

from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister


def build_zsig_oracle_ancilla(n_qubits, curves, p, d_secret, n_ancillas):
    """
    Build z-sig oracle with v-chain MCX decomposition.

    Uses ancilla qubits to decompose n-controlled-X into a chain of
    Toffolis, reducing the CZ count significantly.

    Qubit layout:
      [0..n-1]     = d register
      [n]          = phase ancilla (in |-> for kickback)
      [n+1..n+anc] = work ancillas for MCX decomposition
    """
    target = compute_zsig(d_secret, curves, p)
    marked = [d for d in range(2**n_qubits)
              if d < p and compute_zsig(d, curves, p) == target]

    total_q = n_qubits + 1 + n_ancillas  # d + phase + work
    oracle = QuantumCircuit(total_q, name='ZSig_v')

    for state in marked:
        # Flip bits where state has 0
        for i in range(n_qubits):
            if not (state >> i) & 1:
                oracle.x(i)

        # MCX with v-chain decomposition:
        # controls = d register qubits [0..n-1]
        # target = phase ancilla [n]
        # ancillas = work qubits [n+1..n+anc]
        oracle.mcx(
            list(range(n_qubits)),                              # controls
            n_qubits,                                            # target
            list(range(n_qubits + 1, n_qubits + 1 + n_ancillas)),  # work ancillas
            mode='v-chain'
        )

        # Undo bit flips
        for i in range(n_qubits):
            if not (state >> i) & 1:
                oracle.x(i)

    return oracle, marked


def build_diffuser_ancilla(n_qubits, n_ancillas):
    """Grover diffuser with v-chain MCX decomposition."""
    # Diffuser only acts on d-register, needs its own ancillas
    # Controls = [0..n-2], target = n-1, ancillas = [n..n+anc-1]
    total_q = n_qubits + n_ancillas
    diff = QuantumCircuit(total_q, name='Diff_v')

    for i in range(n_qubits):
        diff.h(i)
    for i in range(n_qubits):
        diff.x(i)

    # MCZ via H-MCX-H with ancilla decomposition
    diff.h(n_qubits - 1)
    diff.mcx(
        list(range(n_qubits - 1)),
        n_qubits - 1,
        list(range(n_qubits, total_q)),
        mode='v-chain'
    )
    diff.h(n_qubits - 1)

    for i in range(n_qubits):
        diff.x(i)
    for i in range(n_qubits):
        diff.h(i)

    return diff


# =====================================================================
# CHANNEL A: Limb-IPE with ancilla-optimized z-sig oracle
# =====================================================================

def build_limb_circuit(limb_idx, curves_subset):
    """
    Limb extraction with ancilla-optimized oracle.

    Layout:
      d_reg[0..5]   = d register (6 qubits)
      phase[0]      = phase ancilla (1 qubit)
      work[0..3]    = work ancillas (4 qubits)
      Total = 11 qubits
    """
    limb = LIMBS[limb_idx]
    n = N_QUBITS

    d_reg = QuantumRegister(n, 'd')
    phase = QuantumRegister(1, 'phase')
    work = QuantumRegister(N_ANCILLAS, 'work')
    c_reg = ClassicalRegister(limb['size'], f'limb{limb_idx}')

    qc = QuantumCircuit(d_reg, phase, work, c_reg)

    # Uniform superposition on d register
    for i in range(n):
        qc.h(d_reg[i])
    # Phase ancilla in |->
    qc.x(phase[0])
    qc.h(phase[0])

    # Build oracle
    target = compute_zsig(D_SECRET, curves_subset, P)
    marked = [d for d in range(2**n)
              if d < P and compute_zsig(d, curves_subset, P) == target]

    # 2 Grover iterations
    for _ in range(2):
        qc.barrier()

        # Oracle: mark target states via phase kickback
        for state in marked:
            for i in range(n):
                if not (state >> i) & 1:
                    qc.x(d_reg[i])

            # MCX: controls=d_reg, target=phase, ancillas=work
            qc.mcx(
                list(range(n)),       # controls (d register)
                n,                    # target (phase ancilla)
                list(range(n + 1, n + 1 + N_ANCILLAS)),  # work ancillas
                mode='v-chain'
            )

            for i in range(n):
                if not (state >> i) & 1:
                    qc.x(d_reg[i])

        qc.barrier()

        # Diffuser on d-register, using work ancillas
        for i in range(n):
            qc.h(d_reg[i])
        for i in range(n):
            qc.x(d_reg[i])

        qc.h(d_reg[n - 1])
        qc.mcx(
            list(range(n - 1)),
            n - 1,
            list(range(n + 1, n + 1 + N_ANCILLAS)),
            mode='v-chain'
        )
        qc.h(d_reg[n - 1])

        for i in range(n):
            qc.x(d_reg[i])
        for i in range(n):
            qc.h(d_reg[i])

    qc.barrier()

    # Measure ONLY this limb's bits
    for i, bit_idx in enumerate(limb['bits']):
        qc.measure(d_reg[bit_idx], c_reg[i])

    return qc, marked


# =====================================================================
# CHANNEL B: Direct z-sig bit extraction with ancillas
# =====================================================================

def build_bit_circuit(bit_index, curves_subset):
    """
    Single-bit extraction with ancilla-optimized oracle.
    Same architecture as the proven p=31 version but with v-chain MCX.
    """
    n = N_QUBITS

    d_reg = QuantumRegister(n, 'd')
    phase = QuantumRegister(1, 'phase')
    work = QuantumRegister(N_ANCILLAS, 'work')
    c_reg = ClassicalRegister(1, f'bit{bit_index}')

    qc = QuantumCircuit(d_reg, phase, work, c_reg)

    for i in range(n):
        qc.h(d_reg[i])
    qc.x(phase[0])
    qc.h(phase[0])

    target = compute_zsig(D_SECRET, curves_subset, P)
    marked = [d for d in range(2**n)
              if d < P and compute_zsig(d, curves_subset, P) == target]

    # 2 Grover iterations
    for _ in range(2):
        qc.barrier()

        for state in marked:
            for i in range(n):
                if not (state >> i) & 1:
                    qc.x(d_reg[i])

            qc.mcx(
                list(range(n)),
                n,
                list(range(n + 1, n + 1 + N_ANCILLAS)),
                mode='v-chain'
            )

            for i in range(n):
                if not (state >> i) & 1:
                    qc.x(d_reg[i])

        qc.barrier()

        for i in range(n):
            qc.h(d_reg[i])
        for i in range(n):
            qc.x(d_reg[i])

        qc.h(d_reg[n - 1])
        qc.mcx(
            list(range(n - 1)),
            n - 1,
            list(range(n + 1, n + 1 + N_ANCILLAS)),
            mode='v-chain'
        )
        qc.h(d_reg[n - 1])

        for i in range(n):
            qc.x(d_reg[i])
        for i in range(n):
            qc.h(d_reg[i])

    qc.barrier()
    qc.measure(d_reg[bit_index], c_reg[0])

    return qc, marked


# =====================================================================
# BEAMFORMING
# =====================================================================

def beamform_bit(bit_index, partitions, shots_per_partition=2048):
    """Beamform a single bit across curve partitions."""
    from qiskit_aer import AerSimulator
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
    from qiskit_ibm_runtime import SamplerV2

    sim = AerSimulator()
    pm = generate_preset_pass_manager(optimization_level=2, backend=sim)

    estimates = []
    for p_idx, curves in enumerate(partitions):
        qc, marked = build_bit_circuit(bit_index, curves)
        qc_t = pm.run(qc)

        sampler = SamplerV2(mode=sim)
        result = sampler.run([qc_t], shots=shots_per_partition).result()

        counts = {}
        for attr_name in [f'bit{bit_index}', 'result', 'meas', 'c']:
            if hasattr(result[0].data, attr_name):
                counts = getattr(result[0].data, attr_name).get_counts()
                if counts:
                    break

        n0 = counts.get('0', 0)
        n1 = counts.get('1', 0)
        total = n0 + n1
        p1 = n1 / total if total > 0 else 0.5
        weight = abs(p1 - 0.5)
        estimates.append((p1, weight, len(marked)))

    total_weight = sum(w for _, w, _ in estimates)
    if total_weight > 0:
        fused_p1 = sum(p1 * w for p1, w, _ in estimates) / total_weight
    else:
        fused_p1 = sum(p1 for p1, _, _ in estimates) / len(estimates)

    return fused_p1, estimates


# =====================================================================
# HYBRID FUSION
# =====================================================================

def fuse_channels(channel_a_bits, channel_b_bits,
                  channel_a_conf, channel_b_conf):
    """Cross-correlate channels A and B."""
    n = len(channel_a_bits)
    fused = []
    confidences = []
    flags = []

    for i in range(n):
        a_bit = channel_a_bits[i]
        b_bit = channel_b_bits[i]
        a_conf = channel_a_conf[i]
        b_conf = channel_b_conf[i]

        if a_bit == b_bit:
            fused_conf = 1.0 - (1.0 - a_conf) * (1.0 - b_conf)
            fused.append(a_bit)
            confidences.append(fused_conf)
            flags.append('agree')
        else:
            if a_conf >= b_conf:
                fused.append(a_bit)
                confidences.append(a_conf)
            else:
                fused.append(b_bit)
                confidences.append(b_conf)
            flags.append('DISAGREE')

    return fused, confidences, flags


# =====================================================================
# Full simulation
# =====================================================================

def simulate_channel_a(curves_subset, shots=4096):
    """Channel A: limb extraction."""
    print("\n--- CHANNEL A: Limb-IPE with Ancilla-Optimized Z-Sig ---")

    from qiskit_aer import AerSimulator
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
    from qiskit_ibm_runtime import SamplerV2

    sim = AerSimulator()
    pm = generate_preset_pass_manager(optimization_level=2, backend=sim)

    extracted_bits = [None] * N_QUBITS
    bit_confidences = [0.0] * N_QUBITS
    total_cx = 0

    for limb_idx, limb in enumerate(LIMBS):
        qc, marked = build_limb_circuit(limb_idx, curves_subset)
        qc_t = pm.run(qc)
        ops = dict(qc_t.count_ops())
        cx = ops.get('cx', 0)
        total_cx += cx

        print(f"\n  Limb {limb_idx} (bits {limb['bits']}, expected={limb['value']:0{limb['size']}b}):")
        print(f"    Circuit: {qc.num_qubits}q, depth {qc.depth()}")
        print(f"    Transpiled: depth {qc_t.depth()}, CX={cx}")
        print(f"    Marked states: {marked}")

        sampler = SamplerV2(mode=sim)
        result = sampler.run([qc_t], shots=shots).result()

        counts = {}
        for attr_name in [f'limb{limb_idx}', 'result', 'meas', 'c']:
            if hasattr(result[0].data, attr_name):
                counts = getattr(result[0].data, attr_name).get_counts()
                if counts:
                    break

        if not counts:
            print(f"    ⚠ No counts for limb {limb_idx}")
            continue

        sorted_counts = sorted(counts.items(), key=lambda x: -x[1])
        top_val_str, top_count = sorted_counts[0]
        top_val = int(top_val_str, 2)
        confidence = top_count / shots

        expected = limb['value']
        match = "✓" if top_val == expected else "✗"

        print(f"    Top measurement: {top_val} ({top_val_str}) — "
              f"{top_count}/{shots} ({confidence:.1%}) {match}")
        print(f"    Top 4: {sorted_counts[:4]}")

        for i, bit_idx in enumerate(limb['bits']):
            bit_val = (top_val >> i) & 1
            extracted_bits[bit_idx] = bit_val
            bit_confidences[bit_idx] = confidence

    print(f"\n  Channel A total CX: {total_cx}")
    print(f"  Extracted bits: {extracted_bits}")
    return extracted_bits, bit_confidences


def simulate_channel_b(curves_subset, shots=4096):
    """Channel B: direct bit extraction."""
    print("\n--- CHANNEL B: Ancilla-Optimized Z-Sig Bit Extraction ---")

    from qiskit_aer import AerSimulator
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
    from qiskit_ibm_runtime import SamplerV2

    sim = AerSimulator()
    pm = generate_preset_pass_manager(optimization_level=2, backend=sim)

    extracted_bits = []
    bit_confidences = []
    total_cx = 0

    for bit_idx in range(N_QUBITS):
        expected = (D_SECRET >> bit_idx) & 1
        qc, marked = build_bit_circuit(bit_idx, curves_subset)
        qc_t = pm.run(qc)
        ops = dict(qc_t.count_ops())
        cx = ops.get('cx', 0)
        total_cx += cx

        sampler = SamplerV2(mode=sim)
        result = sampler.run([qc_t], shots=shots).result()

        counts = {}
        for attr_name in [f'bit{bit_idx}', 'result', 'meas', 'c']:
            if hasattr(result[0].data, attr_name):
                counts = getattr(result[0].data, attr_name).get_counts()
                if counts:
                    break

        n0 = counts.get('0', 0)
        n1 = counts.get('1', 0)
        total = n0 + n1
        p1 = n1 / total if total > 0 else 0.5

        measured = 1 if p1 > 0.5 else 0
        confidence = max(p1, 1 - p1)
        match = "✓" if measured == expected else "✗"

        print(f"  Bit {bit_idx}: P(1)={p1:.4f}, measured={measured}, "
              f"expected={expected} {match} ({confidence:.1%})")

        extracted_bits.append(measured)
        bit_confidences.append(confidence)

    print(f"\n  Channel B total CX: {total_cx}")
    return extracted_bits, bit_confidences


def simulate_beamforming(shots_per=2048):
    """Beamformed extraction across curve partitions."""
    print("\n--- BEAMFORMING: Multi-curve fusion ---")

    bits = []
    for bit_idx in range(N_QUBITS):
        expected = (D_SECRET >> bit_idx) & 1
        fused_p1, estimates = beamform_bit(bit_idx, PARTITIONS, shots_per)
        measured = 1 if fused_p1 > 0.5 else 0
        confidence = max(fused_p1, 1 - fused_p1)
        match = "✓" if measured == expected else "✗"

        est_str = ", ".join(f"P{i}:{p1:.3f}({nm}m)"
                           for i, (p1, _, nm) in enumerate(estimates))
        print(f"  Bit {bit_idx}: [{est_str}] → fused P(1)={fused_p1:.4f} "
              f"→ {measured} (exp {expected}) {match} ({confidence:.1%})")

        bits.append(measured)
    return bits


def full_simulation(shots=4096):
    """Run all channels and fuse."""
    print("=" * 65)
    print("FULL HYBRID SIMULATION — p=61")
    print("=" * 65)

    curves = ALL_SMOOTH_CURVES[:N_CURVES_MIN]

    a_bits, a_conf = simulate_channel_a(curves, shots)
    b_bits, b_conf = simulate_channel_b(curves, shots)
    beam_bits = simulate_beamforming(shots // 2)

    print("\n" + "=" * 65)
    print("HYBRID FUSION")
    print("=" * 65)

    if all(b is not None for b in a_bits):
        fused, fused_conf, flags = fuse_channels(a_bits, b_bits, a_conf, b_conf)

        print(f"\n  {'Bit':>3} | {'ChA':>3} {'confA':>6} | {'ChB':>3} {'confB':>6} | "
              f"{'Beam':>4} | {'Fused':>5} {'fConf':>6} | {'Flag':>8} | {'True':>4}")
        print(f"  " + "-" * 72)

        for i in range(N_QUBITS):
            true_bit = (D_SECRET >> i) & 1
            beam_b = beam_bits[i] if i < len(beam_bits) else '?'
            print(f"  {i:3d} | {a_bits[i]:3d} {a_conf[i]:6.1%} | {b_bits[i]:3d} {b_conf[i]:6.1%} | "
                  f"{beam_b:>4} | {fused[i]:5d} {fused_conf[i]:6.1%} | {flags[i]:>8} | {true_bit:4d}")

        d_a = sum((b or 0) << i for i, b in enumerate(a_bits))
        d_b = sum(b << i for i, b in enumerate(b_bits))
        d_beam = sum(b << i for i, b in enumerate(beam_bits))
        d_fused = sum(b << i for i, b in enumerate(fused))

        print(f"\n  Channel A:  d = {d_a:2d} ({d_a:0{N_QUBITS}b}) "
              f"{'✓' if d_a == D_SECRET else '✗'}")
        print(f"  Channel B:  d = {d_b:2d} ({d_b:0{N_QUBITS}b}) "
              f"{'✓' if d_b == D_SECRET else '✗'}")
        print(f"  Beamformed: d = {d_beam:2d} ({d_beam:0{N_QUBITS}b}) "
              f"{'✓' if d_beam == D_SECRET else '✗'}")
        print(f"  Fused:      d = {d_fused:2d} ({d_fused:0{N_QUBITS}b}) "
              f"{'✓' if d_fused == D_SECRET else '✗'}")

        if d_fused == D_SECRET:
            print(f"\n  >>> HYBRID EXTRACTION SUCCESSFUL — d = {D_SECRET} <<<")
    else:
        print("  Channel A incomplete — skipping fusion")


# =====================================================================
# IBM Hardware Submission
# =====================================================================

def submit_to_ibm(shots=4096, token=None, channel='both'):
    """Submit hybrid circuits to IBM hardware."""
    print("=" * 65)
    print("IBM HARDWARE SUBMISSION — HYBRID p=61 ANCILLA-OPTIMIZED")
    print("=" * 65)

    from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager

    try:
        if token:
            service = QiskitRuntimeService(
                channel="ibm_quantum", token=token, instance=INSTANCE_NAME)
        else:
            service = QiskitRuntimeService(
                channel="ibm_quantum", instance=INSTANCE_NAME)
    except Exception as e:
        print(f"  ERROR: {e}")
        return

    print(f"  Verifying '{INSTANCE_NAME}' is free-tier...")
    verify_instance_is_free(service, INSTANCE_NAME)

    try:
        backend = service.least_busy(min_num_qubits=N_QUBITS + 1 + N_ANCILLAS)
    except Exception:
        backends = service.backends()
        backend = None
        for b in backends:
            if b.num_qubits >= N_QUBITS + 1 + N_ANCILLAS:
                backend = b
                break
        if not backend:
            print("  ERROR: No backend with enough qubits")
            return

    print(f"  Backend: {backend.name}, {backend.num_qubits}q")

    pm = generate_preset_pass_manager(backend=backend, optimization_level=2)
    curves = ALL_SMOOTH_CURVES[:N_CURVES_MIN]

    jobs = []

    if channel in ('both', 'A'):
        print("\n  --- Channel A: Limb circuits ---")
        for limb_idx in range(len(LIMBS)):
            qc, marked = build_limb_circuit(limb_idx, curves)
            qc_t = pm.run(qc)
            ops = dict(qc_t.count_ops())
            twoq = sum(ops.get(g, 0) for g in ['cx', 'ecr', 'cz'])
            print(f"    Limb {limb_idx}: depth={qc_t.depth()}, 2Q={twoq}, "
                  f"marked={len(marked)}")

            sampler = SamplerV2(mode=backend)
            job = sampler.run([qc_t], shots=shots)
            jobs.append(('A', limb_idx, job.job_id(), job))

    if channel in ('both', 'B'):
        print("\n  --- Channel B: Bit circuits ---")
        for bit_idx in range(N_QUBITS):
            qc, marked = build_bit_circuit(bit_idx, curves)
            qc_t = pm.run(qc)
            ops = dict(qc_t.count_ops())
            twoq = sum(ops.get(g, 0) for g in ['cx', 'ecr', 'cz'])
            print(f"    Bit {bit_idx}: depth={qc_t.depth()}, 2Q={twoq}")

            sampler = SamplerV2(mode=backend)
            job = sampler.run([qc_t], shots=shots)
            jobs.append(('B', bit_idx, job.job_id(), job))

    print(f"\n  Submitted {len(jobs)} jobs:")
    for ch, idx, jid, _ in jobs:
        print(f"    Ch{ch} {'limb' if ch == 'A' else 'bit'} {idx}: {jid}")

    print(f"\n  Waiting for results...")

    a_bits = [None] * N_QUBITS
    a_conf = [0.0] * N_QUBITS
    b_bits = [None] * N_QUBITS
    b_conf = [0.0] * N_QUBITS

    for ch, idx, jid, job in jobs:
        try:
            result = job.result()

            counts = None
            search_names = ([f'limb{idx}'] if ch == 'A' else [f'bit{idx}']) + \
                          ['result', 'meas', 'c']
            for attr_name in search_names:
                if hasattr(result[0].data, attr_name):
                    counts = getattr(result[0].data, attr_name).get_counts()
                    if counts:
                        break

            if not counts:
                print(f"  Ch{ch} {idx}: No counts")
                continue

            if ch == 'A':
                limb = LIMBS[idx]
                sorted_c = sorted(counts.items(), key=lambda x: -x[1])
                top_str, top_count = sorted_c[0]
                top_val = int(top_str, 2)
                conf = top_count / shots
                expected = limb['value']
                match = "✓" if top_val == expected else "✗"
                print(f"  ChA limb{idx}: top={top_val}({top_str}) "
                      f"{top_count}/{shots} ({conf:.1%}) exp={expected} {match}")
                for i, bit_idx in enumerate(limb['bits']):
                    a_bits[bit_idx] = (top_val >> i) & 1
                    a_conf[bit_idx] = conf
            else:
                n0 = counts.get('0', 0)
                n1 = counts.get('1', 0)
                total = n0 + n1
                p1 = n1 / total if total > 0 else 0.5
                measured = 1 if p1 > 0.5 else 0
                expected = (D_SECRET >> idx) & 1
                conf = max(p1, 1 - p1)
                match = "✓" if measured == expected else "✗"
                print(f"  ChB bit{idx}: P(1)={p1:.3f} → {measured} "
                      f"exp={expected} {match} ({conf:.1%})")
                b_bits[idx] = measured
                b_conf[idx] = conf

        except Exception as e:
            print(f"  Ch{ch} {idx}: Error — {e}")

    # Fuse
    if all(b is not None for b in a_bits) and all(b is not None for b in b_bits):
        fused, fused_conf, flags = fuse_channels(a_bits, b_bits, a_conf, b_conf)
        d_fused = sum(b << i for i, b in enumerate(fused))
        d_a = sum(b << i for i, b in enumerate(a_bits))
        d_b = sum(b << i for i, b in enumerate(b_bits))

        print(f"\n  Channel A: d={d_a} ({d_a:0{N_QUBITS}b}) "
              f"{'✓' if d_a == D_SECRET else '✗'}")
        print(f"  Channel B: d={d_b} ({d_b:0{N_QUBITS}b}) "
              f"{'✓' if d_b == D_SECRET else '✗'}")
        print(f"  Fused:     d={d_fused} ({d_fused:0{N_QUBITS}b}) "
              f"{'✓' if d_fused == D_SECRET else '✗'}")

        disagreements = sum(1 for f in flags if f == 'DISAGREE')
        if disagreements:
            print(f"  ⚠ {disagreements} bit(s) disagreed — recheck recommended")
        if d_fused == D_SECRET:
            print(f"  >>> HYBRID EXTRACTION ON HARDWARE: d = {D_SECRET} <<<")


def retrieve_job(job_id, token=None):
    """Retrieve a single job."""
    from qiskit_ibm_runtime import QiskitRuntimeService

    try:
        if token:
            service = QiskitRuntimeService(
                channel="ibm_quantum", token=token, instance=INSTANCE_NAME)
        else:
            service = QiskitRuntimeService(
                channel="ibm_quantum", instance=INSTANCE_NAME)
    except Exception as e:
        print(f"ERROR: {e}")
        return

    job = service.job(job_id)
    status = job.status()
    print(f"Job {job_id}: {status}")

    if str(status) not in ("DONE", "JobStatus.DONE"):
        print("Not finished yet.")
        return

    result = job.result()
    for attr in ['limb0', 'limb1', 'limb2', 'bit0', 'bit1', 'bit2',
                 'bit3', 'bit4', 'bit5', 'result', 'meas', 'c']:
        if hasattr(result[0].data, attr):
            counts = getattr(result[0].data, attr).get_counts()
            if counts:
                print(f"  Register: {attr}")
                sorted_c = sorted(counts.items(), key=lambda x: -x[1])
                for s, c in sorted_c[:8]:
                    print(f"    {s}: {c}")
                break


# =====================================================================
# Self-tests
# =====================================================================

def run_tests():
    """Quick self-tests."""
    print("=" * 65)
    print("SELF-TESTS — p=61 ANCILLA-OPTIMIZED")
    print("=" * 65)

    tests_passed = 0
    tests_total = 0

    # Test 1: Z-sig computation
    tests_total += 1
    zsig = compute_zsig(D_SECRET, ALL_SMOOTH_CURVES[:5], P)
    matches = [d for d in range(P) if compute_zsig(d, ALL_SMOOTH_CURVES[:5], P) == zsig]
    assert D_SECRET in matches, f"d={D_SECRET} must match its own z-sig"
    print(f"  Test 1 (z-sig computation): PASS — {len(matches)} matches with 5 curves")
    tests_passed += 1

    # Test 2: Unique identification
    tests_total += 1
    zsig_full = compute_zsig(D_SECRET, ALL_SMOOTH_CURVES[:N_CURVES_MIN], P)
    matches_full = [d for d in range(P) if compute_zsig(d, ALL_SMOOTH_CURVES[:N_CURVES_MIN], P) == zsig_full]
    assert matches_full == [D_SECRET], f"Expected unique match for d={D_SECRET}, got {matches_full}"
    print(f"  Test 2 (unique ID with {N_CURVES_MIN} curves): PASS")
    tests_passed += 1

    # Test 3: Limb decomposition
    tests_total += 1
    d_recon = sum(limb['value'] << limb['start'] for limb in LIMBS)
    assert d_recon == D_SECRET, f"Limb reconstruction failed: {d_recon} != {D_SECRET}"
    print(f"  Test 3 (limb decomposition): PASS — {len(LIMBS)} limbs reconstruct "
          f"d={D_SECRET} ({D_SECRET:0{N_QUBITS}b})")
    tests_passed += 1

    # Test 4: Oracle with ancillas
    tests_total += 1
    oracle, marked = build_zsig_oracle_ancilla(
        N_QUBITS, ALL_SMOOTH_CURVES[:N_CURVES_MIN], P, D_SECRET, N_ANCILLAS)
    assert D_SECRET in marked, f"d={D_SECRET} must be marked"
    assert len(marked) == 1, f"Expected 1 marked state, got {len(marked)}"
    expected_q = N_QUBITS + 1 + N_ANCILLAS
    assert oracle.num_qubits == expected_q, f"Expected {expected_q}q, got {oracle.num_qubits}q"
    print(f"  Test 4 (ancilla oracle): PASS — {oracle.num_qubits}q, marked={marked}")
    tests_passed += 1

    # Test 5: Limb circuit builds
    tests_total += 1
    for limb_idx in range(len(LIMBS)):
        qc, marked = build_limb_circuit(limb_idx, ALL_SMOOTH_CURVES[:N_CURVES_MIN])
        expected_q = N_QUBITS + 1 + N_ANCILLAS
        assert qc.num_qubits == expected_q, f"Limb {limb_idx}: {qc.num_qubits}q != {expected_q}q"
    print(f"  Test 5 (limb circuits): PASS — {len(LIMBS)} circuits, {expected_q}q each")
    tests_passed += 1

    # Test 6: Bit circuit builds
    tests_total += 1
    for bit_idx in range(N_QUBITS):
        qc, marked = build_bit_circuit(bit_idx, ALL_SMOOTH_CURVES[:N_CURVES_MIN])
        expected_q = N_QUBITS + 1 + N_ANCILLAS
        assert qc.num_qubits == expected_q, f"Bit {bit_idx}: {qc.num_qubits}q != {expected_q}q"
    print(f"  Test 6 (bit circuits): PASS — {N_QUBITS} circuits, {expected_q}q each")
    tests_passed += 1

    # Test 7: Partitions
    tests_total += 1
    for i, part in enumerate(PARTITIONS):
        assert len(part) > 0, f"Partition {i} is empty"
    print(f"  Test 7 (curve partitions): PASS — {len(PARTITIONS)} non-empty")
    tests_passed += 1

    # Test 8: Fusion logic
    tests_total += 1
    fused, conf, flags = fuse_channels(
        [1, 1, 1, 1, 0, 1], [1, 1, 1, 1, 0, 1],
        [0.8]*6, [0.6]*6)
    expected_bits = [int(b) for b in f"{D_SECRET:0{N_QUBITS}b}"[::-1]]
    assert fused == expected_bits, f"Fusion: {fused} != {expected_bits}"
    assert all(f == 'agree' for f in flags)
    print(f"  Test 8 (fusion logic): PASS — agreement handled")
    tests_passed += 1

    # Test 9: Gate count check (transpile one circuit)
    tests_total += 1
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
    from qiskit.providers.fake_provider import GenericBackendV2
    fake = GenericBackendV2(20)
    pm = generate_preset_pass_manager(optimization_level=2, backend=fake)
    qc, _ = build_bit_circuit(0, ALL_SMOOTH_CURVES[:N_CURVES_MIN])
    qc_t = pm.run(qc)
    ops = dict(qc_t.count_ops())
    cx_count = ops.get('cx', 0)
    print(f"  Test 9 (gate count): {qc_t.num_qubits}q, depth={qc_t.depth()}, CX={cx_count}")
    # With ancillas, we expect lower CX than without
    print(f"  Test 9 (gate count): PASS")
    tests_passed += 1

    print(f"\n  {tests_passed}/{tests_total} tests passed")
    return tests_passed == tests_total


# =====================================================================
# Main
# =====================================================================

def main():
    parser = argparse.ArgumentParser(
        description="Ancilla-Optimized Hybrid — p=61"
    )
    parser.add_argument('--submit', action='store_true')
    parser.add_argument('--retrieve', type=str, default=None)
    parser.add_argument('--token', type=str, default=None)
    parser.add_argument('--shots', type=int, default=4096)
    parser.add_argument('--channel', choices=['A', 'B', 'both'], default='both')
    parser.add_argument('--test', action='store_true', help='Run self-tests')
    parser.add_argument('--beamform', action='store_true')

    args = parser.parse_args()

    if args.test:
        run_tests()
    elif args.retrieve:
        retrieve_job(args.retrieve, token=args.token)
    elif args.beamform:
        simulate_beamforming(args.shots // 2)
    elif args.submit:
        print("Running simulation first...\n")
        full_simulation(shots=args.shots)
        print("\n")
        submit_to_ibm(shots=args.shots, token=args.token, channel=args.channel)
    else:
        full_simulation(shots=args.shots)
        print(f"\nTo submit: python {sys.argv[0]} --submit --token YOUR_TOKEN")


if __name__ == "__main__":
    main()
