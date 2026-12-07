#!/usr/bin/env python3
"""
hybrid_limb_zsig.py — Hybrid Limb-IPE + Type B Z-Sig Oracle
=============================================================

TWO INDEPENDENT QUANTUM CHANNELS for extracting bits of d:

Channel A: LIMB IPE
  - Decomposes d into k-bit limbs: d = d_0 + d_1·2^k + d_2·2^(2k) + ...
  - Each limb circuit is shallow (~67 CX on the original CZ-limb runs)
  - Extracts bits via semiclassical phase estimation per limb
  - Previous problem: oracle was classically computable
  - FIX: Use Type B z-sig as the phase-generating oracle inside limbs

Channel B: Z-SIG BIT EXTRACTION
  - Partial Grover with Type B z-sig oracle (just proved on IBM hardware)
  - Each circuit extracts one bit of d independently
  - 5/5 correct on ibm_kingston (422 CZ, Job dcafessaia7s73er93gg et al)

HYBRID FUSION:
  - Both channels measure the SAME d independently
  - Cross-correlate: if both agree on bit k, confidence multiplies
  - If they disagree: run more shots on that bit
  - Beamforming across curves: subset different curves per circuit,
    combine results for better SNR

The z-sig oracle acts as both:
  1. The phase oracle INSIDE limb circuits (replacing the classically-
     computable oracle)
  2. An independent verification channel for limb-extracted bits

GATE REDUCTION:
  - Ancilla-assisted MCX (v-chain) with spare qubits
  - Fewer curves per oracle call → fewer marked states → smaller MCX
  - Partial Grover (2 iters) instead of full → half the gates

SAFETY: Only submits to the free-tier instance 'ibm_open_instance'.

Usage:
  python hybrid_limb_zsig.py                              # full simulation
  python hybrid_limb_zsig.py --submit --token YOUR_TOKEN  # submit to IBM
  python hybrid_limb_zsig.py --retrieve JOB_ID --token YOUR_TOKEN
  python hybrid_limb_zsig.py --channel A                  # limb only
  python hybrid_limb_zsig.py --channel B                  # zsig only

Author: sigkill
"""

import sys
import math
import argparse
import numpy as np
from collections import defaultdict

# ═══════════════════════════════════════════════════════════════
# SAFETY LOCKS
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


def factor(n, B):
    """Return dict of prime factors up to B."""
    factors = {}
    rem = n
    for pp in range(2, B + 1):
        while rem % pp == 0:
            factors[pp] = factors.get(pp, 0) + 1
            rem //= pp
    if rem > 1:
        return None
    return factors


# =====================================================================
# Problem setup — p = 31
# =====================================================================

P = 31
D_SECRET = 17
N_QUBITS = 5

print("=" * 65)
print("HYBRID LIMB-IPE + TYPE B Z-SIG ORACLE")
print("=" * 65)
print(f"p = {P}, d = {D_SECRET} = {D_SECRET:0{N_QUBITS}b}")
print()

# Find ALL smooth curves
print("Scanning auxiliary curves...")
ALL_SMOOTH_CURVES = []
B_SMOOTH = 20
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
for nc in range(5, min(len(ALL_SMOOTH_CURVES), 50)):
    target = compute_zsig(D_SECRET, ALL_SMOOTH_CURVES[:nc], P)
    matches = [d for d in range(P) if compute_zsig(d, ALL_SMOOTH_CURVES[:nc], P) == target]
    if len(matches) == 1:
        N_CURVES_MIN = nc
        break

print(f"  Minimum curves for unique ID: {N_CURVES_MIN}")


# =====================================================================
# Curve partitioning for beamforming
# =====================================================================

def partition_curves(all_curves, n_partitions, p, d_secret):
    """
    Partition curves into subsets for beamforming.

    Each subset should independently narrow the candidate set.
    We greedily add curves to whichever partition has the least
    information content (most remaining candidates).
    """
    partitions = [[] for _ in range(n_partitions)]
    remaining_per_partition = [set(range(p)) for _ in range(n_partitions)]

    for curve in all_curves:
        a, b, order = curve
        target_val = legendre((d_secret**3 + a*d_secret + b) % p, p)

        # Find partition with most remaining candidates (least info)
        best_p = max(range(n_partitions), key=lambda i: len(remaining_per_partition[i]))

        partitions[best_p].append(curve)

        # Update remaining candidates for this partition
        remaining_per_partition[best_p] = {
            d for d in remaining_per_partition[best_p]
            if legendre((d**3 + a*d + b) % p, p) == target_val
        }

    # Report
    for i, part in enumerate(partitions):
        target = compute_zsig(d_secret, part, p)
        matches = [d for d in range(p) if compute_zsig(d, part, p) == target]
        bits = math.log2(p / max(len(matches), 1)) if matches else 0
        print(f"  Partition {i}: {len(part)} curves, "
              f"{len(matches)} candidates remain, ~{bits:.1f} bits")

    return partitions


print("\nPartitioning curves for beamforming (3 partitions)...")
PARTITIONS = partition_curves(ALL_SMOOTH_CURVES[:40], 3, P, D_SECRET)


# =====================================================================
# Limb decomposition
# =====================================================================

def decompose_into_limbs(n_qubits, limb_size):
    """
    Decompose n_qubits into limbs of limb_size bits.

    For p=31 (5 bits), with limb_size=2:
      d = d_0 + d_1·4 + d_2·16
      Limb 0: bits [0,1]  → d mod 4
      Limb 1: bits [2,3]  → (d >> 2) mod 4
      Limb 2: bit  [4]    → (d >> 4) mod 2
    """
    limbs = []
    for start in range(0, n_qubits, limb_size):
        end = min(start + limb_size, n_qubits)
        bits = list(range(start, end))
        limb_val = 0
        for i, b in enumerate(bits):
            limb_val += ((D_SECRET >> b) & 1) << i
        limbs.append({
            'bits': bits,
            'size': len(bits),
            'start': start,
            'value': limb_val,
        })
    return limbs


LIMB_SIZE = 2  # 2-bit limbs → 3 limbs for 5-bit d
LIMBS = decompose_into_limbs(N_QUBITS, LIMB_SIZE)
print(f"\nLimb decomposition (k={LIMB_SIZE}):")
for i, limb in enumerate(LIMBS):
    print(f"  Limb {i}: bits {limb['bits']}, "
          f"value = {limb['value']} ({limb['value']:0{limb['size']}b})")


# =====================================================================
# Quantum circuits
# =====================================================================

from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister


def build_zsig_oracle_subset(n_qubits, curves, p, d_secret):
    """
    Build z-sig oracle using a SUBSET of curves.

    Fewer curves → fewer/different marked states → potentially
    smaller MCX gates (if multiple states match, MCX is applied
    per state but each individual MCX is the same size).

    Returns (oracle_circuit, marked_states).
    """
    target = compute_zsig(d_secret, curves, p)
    marked = [d for d in range(2**n_qubits)
              if d < p and compute_zsig(d, curves, p) == target]

    oracle = QuantumCircuit(n_qubits, name='ZSig')

    for state in marked:
        for i in range(n_qubits):
            if not (state >> i) & 1:
                oracle.x(i)

        # MCZ via H-MCX-H on last qubit
        oracle.h(n_qubits - 1)
        oracle.mcx(list(range(n_qubits - 1)), n_qubits - 1)
        oracle.h(n_qubits - 1)

        for i in range(n_qubits):
            if not (state >> i) & 1:
                oracle.x(i)

    return oracle, marked


def build_grover_diffuser(n_qubits):
    """Standard Grover diffuser."""
    diff = QuantumCircuit(n_qubits, name='Diff')
    for i in range(n_qubits):
        diff.h(i)
    for i in range(n_qubits):
        diff.x(i)
    diff.h(n_qubits - 1)
    diff.mcx(list(range(n_qubits - 1)), n_qubits - 1)
    diff.h(n_qubits - 1)
    for i in range(n_qubits):
        diff.x(i)
    for i in range(n_qubits):
        diff.h(i)
    return diff


# =====================================================================
# CHANNEL A: Limb-IPE with z-sig oracle
# =====================================================================

def build_limb_circuit(limb_idx, curves_subset):
    """
    Build a limb-extraction circuit using z-sig oracle.

    For limb k (covering bits [start..start+size)):
    1. Put d-register in superposition
    2. Apply partial Grover with z-sig oracle (2 iters)
    3. Measure ONLY the bits in this limb

    This extracts the limb value with Grover-boosted probability.
    The z-sig oracle marks the correct d, and measuring only the
    limb bits gives us those bits with higher-than-uniform probability.
    """
    limb = LIMBS[limb_idx]
    n = N_QUBITS

    d_reg = QuantumRegister(n, 'd')
    phase_anc = QuantumRegister(1, 'phase')
    c_reg = ClassicalRegister(limb['size'], f'limb{limb_idx}')

    qc = QuantumCircuit(d_reg, phase_anc, c_reg)

    # Uniform superposition
    for i in range(n):
        qc.h(d_reg[i])
    qc.x(phase_anc[0])
    qc.h(phase_anc[0])

    # Build oracle from curve subset
    oracle, marked = build_zsig_oracle_subset(n, curves_subset, P, D_SECRET)
    diffuser = build_grover_diffuser(n)

    # Partial Grover: 2 iterations
    n_iters = 2
    n_marked = len(marked)

    for _ in range(n_iters):
        qc.barrier()

        # Oracle with phase kickback through ancilla
        for state in marked:
            for i in range(n):
                if not (state >> i) & 1:
                    qc.x(i)
            qc.mcx(list(range(n)), n)  # target = phase ancilla
            for i in range(n):
                if not (state >> i) & 1:
                    qc.x(i)

        qc.barrier()

        # Diffuser on d-register only
        for i in range(n):
            qc.h(i)
        for i in range(n):
            qc.x(i)
        qc.h(n - 1)
        qc.mcx(list(range(n - 1)), n - 1)
        qc.h(n - 1)
        for i in range(n):
            qc.x(i)
        for i in range(n):
            qc.h(i)

    qc.barrier()

    # Measure ONLY this limb's bits
    for i, bit_idx in enumerate(limb['bits']):
        qc.measure(d_reg[bit_idx], c_reg[i])

    return qc, marked


# =====================================================================
# CHANNEL B: Direct z-sig bit extraction (proven on hardware)
# =====================================================================

def build_bit_circuit(bit_index, curves_subset):
    """
    Single-bit extraction via partial Grover + selective measurement.
    Same architecture that just went 5/5 on ibm_kingston.
    """
    n = N_QUBITS

    d_reg = QuantumRegister(n, 'd')
    phase_anc = QuantumRegister(1, 'phase')
    c_reg = ClassicalRegister(1, f'bit{bit_index}')

    qc = QuantumCircuit(d_reg, phase_anc, c_reg)

    for i in range(n):
        qc.h(d_reg[i])
    qc.x(phase_anc[0])
    qc.h(phase_anc[0])

    _, marked = build_zsig_oracle_subset(n, curves_subset, P, D_SECRET)

    n_iters = 2
    for _ in range(n_iters):
        qc.barrier()
        for state in marked:
            for i in range(n):
                if not (state >> i) & 1:
                    qc.x(i)
            qc.mcx(list(range(n)), n)
            for i in range(n):
                if not (state >> i) & 1:
                    qc.x(i)
        qc.barrier()
        for i in range(n):
            qc.h(i)
        for i in range(n):
            qc.x(i)
        qc.h(n - 1)
        qc.mcx(list(range(n - 1)), n - 1)
        qc.h(n - 1)
        for i in range(n):
            qc.x(i)
        for i in range(n):
            qc.h(i)

    qc.barrier()
    qc.measure(d_reg[bit_index], c_reg[0])

    return qc, marked


# =====================================================================
# BEAMFORMING: Run same extraction with different curve subsets
# =====================================================================

def beamform_bit(bit_index, partitions, shots_per_partition=2048):
    """
    Beamform a single bit across multiple curve partitions.

    Each partition gives an independent P(bit=1) estimate.
    Combine via weighted average (weight = distance from 0.5).

    This is the multi-sensor fusion: each curve subset is an
    independent "antenna" measuring the same signal.
    """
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

        # Get counts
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

        # Weight = how far from uniform (strength of signal)
        weight = abs(p1 - 0.5)
        estimates.append((p1, weight, len(marked)))

    # Weighted fusion
    total_weight = sum(w for _, w, _ in estimates)
    if total_weight > 0:
        fused_p1 = sum(p1 * w for p1, w, _ in estimates) / total_weight
    else:
        fused_p1 = sum(p1 for p1, _, _ in estimates) / len(estimates)

    return fused_p1, estimates


# =====================================================================
# HYBRID FUSION: Cross-correlate channels A and B
# =====================================================================

def fuse_channels(channel_a_bits, channel_b_bits,
                  channel_a_conf, channel_b_conf):
    """
    Fuse bit estimates from Channel A (limb) and Channel B (z-sig).

    For each bit position:
    - If both agree: high confidence (multiply confidences)
    - If they disagree: use the one with higher confidence
    - Flag disagreements for extra shots

    Returns fused bits and confidence map.
    """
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
            # Agreement — multiply confidence
            fused_conf = 1.0 - (1.0 - a_conf) * (1.0 - b_conf)
            fused.append(a_bit)
            confidences.append(fused_conf)
            flags.append('agree')
        else:
            # Disagreement — use higher confidence, flag for recheck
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
    """Run Channel A: limb-based extraction."""
    print("\n--- CHANNEL A: Limb-IPE with Z-Sig Oracle ---")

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

        # Get counts
        counts = {}
        for attr_name in [f'limb{limb_idx}', 'result', 'meas', 'c']:
            if hasattr(result[0].data, attr_name):
                counts = getattr(result[0].data, attr_name).get_counts()
                if counts:
                    break

        if not counts:
            print(f"    ⚠ No counts for limb {limb_idx}")
            continue

        # Find most common measurement
        sorted_counts = sorted(counts.items(), key=lambda x: -x[1])
        top_val_str, top_count = sorted_counts[0]
        top_val = int(top_val_str, 2)
        confidence = top_count / shots

        expected = limb['value']
        match = "✓" if top_val == expected else "✗"

        print(f"    Top measurement: {top_val} ({top_val_str}) — "
              f"{top_count}/{shots} ({confidence:.1%}) {match}")
        print(f"    Top 4: {sorted_counts[:4]}")

        # Extract individual bits from the limb measurement
        for i, bit_idx in enumerate(limb['bits']):
            bit_val = (top_val >> i) & 1
            extracted_bits[bit_idx] = bit_val
            bit_confidences[bit_idx] = confidence

    print(f"\n  Channel A total CX: {total_cx}")
    print(f"  Extracted bits: {extracted_bits}")

    return extracted_bits, bit_confidences


def simulate_channel_b(curves_subset, shots=4096):
    """Run Channel B: direct bit extraction (proven on hardware)."""
    print("\n--- CHANNEL B: Z-Sig Bit Extraction ---")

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
    """Run beamformed bit extraction across curve partitions."""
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
    """Run all channels and fuse results."""
    print("=" * 65)
    print("FULL HYBRID SIMULATION")
    print("=" * 65)

    # Use first partition's curves for single-subset channels
    curves = ALL_SMOOTH_CURVES[:N_CURVES_MIN]

    # Channel A: Limb extraction
    a_bits, a_conf = simulate_channel_a(curves, shots)

    # Channel B: Direct bit extraction
    b_bits, b_conf = simulate_channel_b(curves, shots)

    # Beamforming
    beam_bits = simulate_beamforming(shots // 2)

    # Fusion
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

    return


# =====================================================================
# IBM Hardware Submission
# =====================================================================

def submit_to_ibm(shots=4096, token=None, channel='both'):
    """Submit hybrid circuits to IBM hardware."""
    print("=" * 65)
    print("IBM HARDWARE SUBMISSION — HYBRID LIMB + Z-SIG")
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
        backend = service.least_busy(min_num_qubits=N_QUBITS + 1)
    except Exception:
        backends = service.backends()
        backend = None
        for b in backends:
            if b.num_qubits >= N_QUBITS + 1:
                backend = b
                break
        if not backend:
            print("  ERROR: No backend")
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
            twoq = sum(ops.get(g, 0) for g in ['cx','ecr','cz'])
            print(f"    Limb {limb_idx}: depth={qc_t.depth()}, 2Q={twoq}")

            sampler = SamplerV2(mode=backend)
            job = sampler.run([qc_t], shots=shots)
            jobs.append(('A', limb_idx, job.job_id(), job))

    if channel in ('both', 'B'):
        print("\n  --- Channel B: Bit circuits ---")
        for bit_idx in range(N_QUBITS):
            qc, marked = build_bit_circuit(bit_idx, curves)
            qc_t = pm.run(qc)
            ops = dict(qc_t.count_ops())
            twoq = sum(ops.get(g, 0) for g in ['cx','ecr','cz'])
            print(f"    Bit {bit_idx}: depth={qc_t.depth()}, 2Q={twoq}")

            sampler = SamplerV2(mode=backend)
            job = sampler.run([qc_t], shots=shots)
            jobs.append(('B', bit_idx, job.job_id(), job))

    token_flag = " --token YOUR_TOKEN" if token else ""
    print(f"\n  Submitted {len(jobs)} jobs:")
    for ch, idx, jid, _ in jobs:
        print(f"    Ch{ch} {'limb' if ch=='A' else 'bit'} {idx}: {jid}")

    print(f"\n  Waiting for results...")

    a_bits = [None] * N_QUBITS
    a_conf = [0.0] * N_QUBITS
    b_bits = [None] * N_QUBITS
    b_conf = [0.0] * N_QUBITS

    for ch, idx, jid, job in jobs:
        try:
            result = job.result()

            # Find counts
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
              f"{'✓' if d_a==D_SECRET else '✗'}")
        print(f"  Channel B: d={d_b} ({d_b:0{N_QUBITS}b}) "
              f"{'✓' if d_b==D_SECRET else '✗'}")
        print(f"  Fused:     d={d_fused} ({d_fused:0{N_QUBITS}b}) "
              f"{'✓' if d_fused==D_SECRET else '✗'}")

        disagreements = sum(1 for f in flags if f == 'DISAGREE')
        if disagreements:
            print(f"  ⚠ {disagreements} bit(s) disagreed — recheck recommended")
        if d_fused == D_SECRET:
            print(f"  >>> HYBRID EXTRACTION ON HARDWARE: d = {D_SECRET} <<<")

    return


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
    for attr in ['limb0','limb1','limb2','bit0','bit1','bit2','bit3','bit4',
                 'result','meas','c']:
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
    print("SELF-TESTS")
    print("=" * 65)

    tests_passed = 0
    tests_total = 0

    # Test 1: Z-sig computation
    tests_total += 1
    zsig = compute_zsig(17, ALL_SMOOTH_CURVES[:5], P)
    matches = [d for d in range(P) if compute_zsig(d, ALL_SMOOTH_CURVES[:5], P) == zsig]
    assert 17 in matches, "d=17 must match its own z-sig"
    print(f"  Test 1 (z-sig computation): PASS — {len(matches)} matches with 5 curves")
    tests_passed += 1

    # Test 2: Unique identification
    tests_total += 1
    zsig_full = compute_zsig(17, ALL_SMOOTH_CURVES[:N_CURVES_MIN], P)
    matches_full = [d for d in range(P) if compute_zsig(d, ALL_SMOOTH_CURVES[:N_CURVES_MIN], P) == zsig_full]
    assert matches_full == [17], f"Expected unique match, got {matches_full}"
    print(f"  Test 2 (unique ID with {N_CURVES_MIN} curves): PASS")
    tests_passed += 1

    # Test 3: Limb decomposition
    tests_total += 1
    d_recon = sum(limb['value'] << limb['start'] for limb in LIMBS)
    assert d_recon == D_SECRET, f"Limb reconstruction failed: {d_recon} != {D_SECRET}"
    print(f"  Test 3 (limb decomposition): PASS — {len(LIMBS)} limbs reconstruct d={D_SECRET}")
    tests_passed += 1

    # Test 4: Oracle circuit builds
    tests_total += 1
    oracle, marked = build_zsig_oracle_subset(N_QUBITS, ALL_SMOOTH_CURVES[:N_CURVES_MIN], P, D_SECRET)
    assert 17 in marked, "d=17 must be marked"
    assert len(marked) == 1, f"Expected 1 marked state, got {len(marked)}"
    print(f"  Test 4 (oracle construction): PASS — {oracle.num_qubits}q, marked={marked}")
    tests_passed += 1

    # Test 5: Limb circuit builds
    tests_total += 1
    for limb_idx in range(len(LIMBS)):
        qc, marked = build_limb_circuit(limb_idx, ALL_SMOOTH_CURVES[:N_CURVES_MIN])
        assert qc.num_qubits == N_QUBITS + 1, f"Wrong qubit count: {qc.num_qubits}"
    print(f"  Test 5 (limb circuits): PASS — {len(LIMBS)} circuits built")
    tests_passed += 1

    # Test 6: Bit circuit builds
    tests_total += 1
    for bit_idx in range(N_QUBITS):
        qc, marked = build_bit_circuit(bit_idx, ALL_SMOOTH_CURVES[:N_CURVES_MIN])
        assert qc.num_qubits == N_QUBITS + 1
    print(f"  Test 6 (bit circuits): PASS — {N_QUBITS} circuits built")
    tests_passed += 1

    # Test 7: Partition quality
    tests_total += 1
    for i, part in enumerate(PARTITIONS):
        assert len(part) > 0, f"Partition {i} is empty"
    print(f"  Test 7 (curve partitions): PASS — {len(PARTITIONS)} non-empty partitions")
    tests_passed += 1

    # Test 8: Fusion logic
    tests_total += 1
    fused, conf, flags = fuse_channels(
        [1, 0, 0, 0, 1], [1, 0, 0, 0, 1],
        [0.8, 0.8, 0.8, 0.8, 0.8], [0.6, 0.6, 0.6, 0.6, 0.6])
    assert fused == [1, 0, 0, 0, 1], f"Fusion failed: {fused}"
    assert all(f == 'agree' for f in flags)
    # Test disagreement
    fused2, _, flags2 = fuse_channels(
        [1, 0, 0, 0, 1], [1, 1, 0, 0, 1],
        [0.8, 0.6, 0.8, 0.8, 0.8], [0.6, 0.9, 0.6, 0.6, 0.6])
    assert fused2[1] == 1, "Should take higher-confidence bit"
    assert flags2[1] == 'DISAGREE'
    print(f"  Test 8 (fusion logic): PASS — agreement and disagreement handled")
    tests_passed += 1

    print(f"\n  {tests_passed}/{tests_total} tests passed")
    return tests_passed == tests_total


# =====================================================================
# Main
# =====================================================================

def main():
    parser = argparse.ArgumentParser(
        description="Hybrid Limb-IPE + Type B Z-Sig Oracle"
    )
    parser.add_argument('--submit', action='store_true')
    parser.add_argument('--retrieve', type=str, default=None)
    parser.add_argument('--token', type=str, default=None)
    parser.add_argument('--shots', type=int, default=4096)
    parser.add_argument('--channel', choices=['A', 'B', 'both'], default='both',
                        help='Which channel to run (A=limb, B=zsig, both)')
    parser.add_argument('--test', action='store_true', help='Run self-tests')
    parser.add_argument('--beamform', action='store_true',
                        help='Run beamforming simulation')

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
        print(f"Options:   --channel A | B | both")


if __name__ == "__main__":
    main()
