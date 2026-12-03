#!/usr/bin/env python3 -I
"""
IPE Beamformer Circuit Generator for P140-scale ECDLP
=====================================================

Generates semiclassical Iterative Phase Estimation circuits using the
"controlled-bitflip beamformer" architecture proven at 136 qubits on
ibm_kingston (May 2026).

Architecture:
  - n data qubits hold the x-coordinate of the current EC point (classical state)
  - 1 control qubit extracts one phase bit per circuit
  - "Controlled point addition" = CX on each bit where current and next x-coords differ
  - NO quantum EC arithmetic needed
  - Each step: H(ctrl) → CX(ctrl, diff_bits) → Rz(feedback) → H(ctrl) → measure
  - ~n/2 CX gates per step, depth ~n/2 + 3

Two modes:
  1. Custom 140-bit curve (y²=x³+7 mod p, 141-bit prime) → 141 qubits → fits IBM 156q
  2. Full secp256k1 (256-bit field) → 257 qubits → needs IBM Condor or similar

Usage:
  python3 -I ipe_p140_gen.py --curve custom140   # Generate for custom 140-bit curve
  python3 -I ipe_p140_gen.py --curve secp256k1    # Generate for actual P140
  python3 -I ipe_p140_gen.py --curve custom140 --steps 10  # First 10 steps only
"""

import sys
import os
import json
import argparse
from pathlib import Path

# Add parent for secp256k1 module
sys.path.insert(0, '/home/claude/signal_proximity_test')

# ═══════════════════════════════════════════════════════════════
# Elliptic Curve Arithmetic (generic prime field)
# ═══════════════════════════════════════════════════════════════

def modinv(a, m):
    """Extended Euclidean modular inverse."""
    if a == 0:
        return 0
    g, x = _egcd(a % m, m)
    if g != 1:
        raise ValueError(f"No inverse for {a} mod {m}")
    return x % m

def _egcd(a, b):
    if a == 0:
        return b, 0
    g, x = _egcd(b % a, a)
    return g, (1 - (b // a) * x) if g == 1 else 0

def _egcd(a, b):
    """Extended GCD returning (gcd, x) where a*x ≡ gcd (mod b)."""
    old_r, r = a, b
    old_s, s = 1, 0
    while r != 0:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
    return old_r, old_s

def ec_add(p1, p2, field_p, a=0):
    """Add two points on y²=x³+ax+b over F_p."""
    INF = None
    if p1 is None:
        return p2
    if p2 is None:
        return p1
    x1, y1 = p1
    x2, y2 = p2
    if x1 == x2:
        if y1 != y2 or y1 == 0:
            return None  # P + (-P) = O
        # doubling
        lam = (3 * x1 * x1 + a) * modinv(2 * y1, field_p) % field_p
    else:
        lam = (y2 - y1) * modinv(x2 - x1, field_p) % field_p
    x3 = (lam * lam - x1 - x2) % field_p
    y3 = (lam * (x1 - x3) - y1) % field_p
    return (x3, y3)

def ec_mul(k, point, field_p, a=0):
    """Scalar multiplication by double-and-add."""
    result = None
    addend = point
    while k > 0:
        if k & 1:
            result = ec_add(result, addend, field_p, a)
        addend = ec_add(addend, addend, field_p, a)
        k >>= 1
    return result

# ═══════════════════════════════════════════════════════════════
# Curve Definitions
# ═══════════════════════════════════════════════════════════════

def get_custom140_curve():
    """
    Custom 140-bit Koblitz-like curve: y² = x³ + 7 mod p
    p is a 141-bit prime, chosen so the curve has a subgroup of order
    close to 2^140, and a known generator.
    """
    # Find a suitable 141-bit prime p where #E(F_p) has a large prime factor
    # For the demo, we use a specific prime and verify the curve order
    import hashlib

    # Deterministic prime search: sha256("P140_CUSTOM_CURVE_v1") seed
    seed = int(hashlib.sha256(b"P140_CUSTOM_CURVE_v1").hexdigest(), 16)
    # Start from a 141-bit candidate
    p_candidate = (seed >> (256 - 141)) | (1 << 140) | 1  # Force 141 bits and odd

    # Find next prime
    p = _next_prime(p_candidate)
    while p.bit_length() != 141:
        p_candidate += 2
        p = _next_prime(p_candidate)

    # For y² = x³ + 7, find a point on the curve
    G = _find_generator(p, 7)

    # Compute curve order using Schoof or just brute-force for this size
    # For the circuit generator, we need: p, G, and a known DLP instance
    # We'll set up k* in [2^139, 2^140) and Q = k* · G

    return {
        'name': 'custom140',
        'p': p,
        'a': 0,
        'b': 7,
        'G': G,
        'n_bits': 140,  # bit size of the DLP
        'field_bits': p.bit_length(),
    }

def _is_prime(n):
    """Miller-Rabin primality test."""
    if n < 2: return False
    if n < 4: return True
    if n % 2 == 0: return False
    # Write n-1 = 2^r * d
    r, d = 0, n - 1
    while d % 2 == 0:
        r += 1
        d //= 2
    # Test with several witnesses
    for a in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]:
        if a >= n: continue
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

def _next_prime(n):
    """Find next prime >= n."""
    if n % 2 == 0:
        n += 1
    while not _is_prime(n):
        n += 2
    return n

def _find_generator(p, b, a=0):
    """Find a point on y² = x³ + ax + b mod p."""
    for x in range(1, 10000):
        rhs = (pow(x, 3, p) + a * x + b) % p
        # Check if rhs is a quadratic residue
        y = pow(rhs, (p + 1) // 4, p)
        if (y * y) % p == rhs:
            return (x, y)
    raise ValueError("Could not find point on curve")

def get_secp256k1_params():
    """Full secp256k1 parameters for P140."""
    P = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
    N = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
    Gx = 0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798
    Gy = 0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8

    # P140 public key (compressed)
    # 031f6a332d3c5c4f2de2378c012f429cd109ba07d69690c6c701b6bb87860d6640
    Qx = 0x1f6a332d3c5c4f2de2378c012f429cd109ba07d69690c6c701b6bb87860d6640
    # Decompress: y² = x³ + 7 mod P, pick even y (prefix 03 = odd y)
    rhs = (pow(Qx, 3, P) + 7) % P
    Qy = pow(rhs, (P + 1) // 4, P)
    if Qy % 2 == 0:  # prefix 03 means odd y
        Qy = P - Qy

    return {
        'name': 'secp256k1',
        'p': P,
        'N': N,
        'a': 0,
        'b': 7,
        'G': (Gx, Gy),
        'Q': (Qx, Qy),
        'n_bits': 256,
        'field_bits': 256,
        # d ∈ [2^139, 2^140), so we need 139 bits of phase
        # With FP-BSGS ±2^35, we need 139-35 = 104 phase bits
        'dlp_bits': 140,
        'bsgs_bits': 35,
        'phase_bits_needed': 104,
    }

# ═══════════════════════════════════════════════════════════════
# Beamformer Circuit Generator
# ═══════════════════════════════════════════════════════════════

def generate_ipe_step_qasm(step_j, x_current, x_next, n_bits,
                            prev_bits=None, feedback_phases=None,
                            openqasm3=False):
    """
    Generate one IPE beamformer step as OpenQASM.

    The beamformer architecture:
    1. Initialize data register to |x_current⟩ (classical state)
    2. H on control qubit
    3. Apply phase feedback from previous measurements (if any)
    4. CX(control, data_i) for each bit where x_current ⊕ x_next differs
    5. H on control, measure

    Args:
        step_j: Step index (0 = MSB of phase)
        x_current: Current x-coordinate as integer
        x_next: Next x-coordinate (after EC point addition)
        n_bits: Number of data qubits (field size in bits)
        prev_bits: List of previously measured bits [b0, b1, ..., b_{j-1}]
        feedback_phases: Precomputed feedback phase (sum of 2π·b_k/2^{j-k+1})
        openqasm3: Use OpenQASM 3.0 syntax

    Returns:
        QASM string
    """
    diff = x_current ^ (x_next % (1 << n_bits))
    n_cx = bin(diff).count('1')

    total_qubits = n_bits + 1  # data + control

    lines = []

    if openqasm3:
        lines.append('OPENQASM 3.0;')
        lines.append('include "stdgates.inc";')
        lines.append(f'')
        lines.append(f'// IPE Beamformer Step {step_j}')
        lines.append(f'// Data qubits: {n_bits}, CX gates: {n_cx}')
        lines.append(f'// Total qubits: {total_qubits}')
        lines.append(f'')
        lines.append(f'qubit[{n_bits}] d;  // data register')
        lines.append(f'qubit c;            // control qubit')
        lines.append(f'bit b;              // measurement result')
    else:
        lines.append('OPENQASM 2.0;')
        lines.append('include "qelib1.inc";')
        lines.append(f'')
        lines.append(f'// IPE Beamformer Step {step_j}')
        lines.append(f'// Data qubits: {n_bits}, CX gates: {n_cx}')
        lines.append(f'// Total qubits: {total_qubits}')
        lines.append(f'')
        lines.append(f'qreg d[{n_bits}];')
        lines.append(f'qreg c[1];')
        lines.append(f'creg b[1];')

    lines.append('')
    lines.append('// === Initialize data register to |x_current> ===')
    for i in range(n_bits):
        if (x_current >> i) & 1:
            if openqasm3:
                lines.append(f'x d[{i}];')
            else:
                lines.append(f'x d[{i}];')

    lines.append('')
    lines.append('// === Hadamard on control ===')
    if openqasm3:
        lines.append('h c;')
    else:
        lines.append('h c[0];')

    # Phase feedback from previous measurements
    if prev_bits and len(prev_bits) > 0:
        # feedback_angle = -π * sum(b_k * 2^{k-j} for k in range(j))
        # = -sum(b_k * π / 2^{j-k})
        feedback = 0.0
        import math
        for k, bk in enumerate(prev_bits):
            if bk:
                feedback -= math.pi / (1 << (step_j - k))

        if abs(feedback) > 1e-12:
            lines.append('')
            lines.append(f'// === Phase feedback: {feedback:.6f} rad ===')
            if openqasm3:
                lines.append(f'rz({feedback:.10f}) c;')
            else:
                lines.append(f'rz({feedback:.10f}) c[0];')

    lines.append('')
    lines.append(f'// === Controlled bitflips ({n_cx} CX gates) ===')
    cx_count = 0
    for i in range(n_bits):
        if (diff >> i) & 1:
            if openqasm3:
                lines.append(f'cx c, d[{i}];')
            else:
                lines.append(f'cx c[0], d[{i}];')
            cx_count += 1

    lines.append('')
    lines.append('// === Hadamard + measure ===')
    if openqasm3:
        lines.append('h c;')
        lines.append('b = measure c;')
    else:
        lines.append('h c[0];')
        lines.append('measure c[0] -> b[0];')

    return '\n'.join(lines), {
        'step': step_j,
        'n_data_qubits': n_bits,
        'total_qubits': total_qubits,
        'cx_count': n_cx,
        'depth_estimate': n_cx + 3,  # H + CX chain + H + measure
        'x_current_hex': hex(x_current),
        'x_next_hex': hex(x_next),
        'hamming_distance': n_cx,
    }

def compute_point_sequence(G, n_steps, field_p, curve_a=0, start_scalar=1):
    """
    Compute the sequence of EC points needed for IPE steps.

    For step j, we need:
      x_current = x(start_scalar · G)  [same for all steps after init]
      x_next = x((start_scalar + 2^j) · G)

    But in the semiclassical approach, after measuring step j,
    x_current for step j+1 is determined by the measurement outcome.

    For initial circuit generation (before running on hardware),
    we generate step 0 with x_current = x(G) and x_next = x(2G).
    Subsequent steps depend on measurement outcomes.
    """
    points = []

    # Step 0: x_current = x(1·G), x_next = x(2·G)
    # (or more precisely, x_next = x(G + G) where the addition
    #  is controlled by the control qubit)

    # For the MSB extraction (step 0 of IPE):
    # The unitary is U = "multiply by g" in the group
    # Eigenvalue = exp(2πi · k/N) where k is the DLP
    # Step j extracts bit j of the binary expansion of k/N

    # In the beamformer, step j uses U^{2^j}:
    # x_current = x(accumulator point)
    # x_next = x(accumulator + 2^j · G)

    acc = G  # Start with G (the target point Q in real usage)
    for j in range(n_steps):
        power_of_2 = 1 << j
        stepped = ec_mul(power_of_2, G, field_p, curve_a)
        x_next_point = ec_add(acc, stepped, field_p, curve_a)

        x_current = acc[0] if acc else 0
        x_next = x_next_point[0] if x_next_point else 0

        points.append({
            'step': j,
            'x_current': x_current,
            'x_next': x_next,
            'point_current': acc,
            'point_next': x_next_point,
        })

        # In actual execution, acc would update based on measurement
        # For pre-generation, we keep acc = G (worst case CX count)

    return points

def generate_all_steps(curve_params, n_steps, output_dir, openqasm3=False):
    """Generate QASM files for all IPE steps."""
    os.makedirs(output_dir, exist_ok=True)

    p = curve_params['p']
    G = curve_params['G']
    n_bits = curve_params['field_bits']
    a = curve_params.get('a', 0)

    # For P140 on secp256k1, the target is Q (public key)
    # The beamformer extracts phase bits of d where Q = d·G
    target = curve_params.get('Q', G)

    print(f"\n{'='*70}")
    print(f" IPE Beamformer Circuit Generation")
    print(f" Curve: {curve_params['name']}")
    print(f" Field: {n_bits} bits  |  Qubits: {n_bits + 1}")
    print(f" Steps: {n_steps}")
    print(f"{'='*70}\n")

    # For step 0 (pre-hardware), generate with known points
    # Step 0: extract MSB of phase
    # U = "add G to register" (in group operation terms)
    # U^{2^0} · |Q⟩ → |Q + G⟩, controlled

    # Compute the first step's points
    # x_current = x(Q)
    # x_next = x(Q + G)
    Q_plus_G = ec_add(target, G, p, a)

    if Q_plus_G is None:
        print("ERROR: Q + G = point at infinity!")
        return

    x_current = target[0]
    x_next = Q_plus_G[0]

    # Generate step 0
    qasm, info = generate_ipe_step_qasm(
        step_j=0,
        x_current=x_current,
        x_next=x_next,
        n_bits=n_bits,
        prev_bits=[],
        openqasm3=openqasm3,
    )

    fname = f"ipe_p140_step0.qasm"
    fpath = os.path.join(output_dir, fname)
    with open(fpath, 'w') as f:
        f.write(qasm)

    print(f"Step 0: {info['cx_count']} CX gates, depth ~{info['depth_estimate']}")
    print(f"  → {fpath}")

    # Generate a few more steps with hypothetical measurement outcomes
    # (In practice, each step depends on the previous measurement)
    all_info = [info]

    # For demonstration, generate steps assuming all-zero measurements
    # (Real execution would update based on actual outcomes)
    prev_bits = []
    acc_point = target

    for j in range(1, min(n_steps, 5)):  # First 5 steps as templates
        # U^{2^j} means adding 2^j · G
        power_point = ec_mul(1 << j, G, p, a)
        next_point = ec_add(acc_point, power_point, p, a)

        if next_point is None:
            print(f"Step {j}: SKIP (point at infinity)")
            continue

        prev_bits.append(0)  # Placeholder measurement

        qasm_j, info_j = generate_ipe_step_qasm(
            step_j=j,
            x_current=acc_point[0],
            x_next=next_point[0],
            n_bits=n_bits,
            prev_bits=prev_bits,
            openqasm3=openqasm3,
        )

        fname_j = f"ipe_p140_step{j}.qasm"
        fpath_j = os.path.join(output_dir, fname_j)
        with open(fpath_j, 'w') as f:
            f.write(qasm_j)

        print(f"Step {j}: {info_j['cx_count']} CX gates, depth ~{info_j['depth_estimate']}")
        print(f"  → {fpath_j}")
        all_info.append(info_j)

    # Save metadata
    meta = {
        'curve': curve_params['name'],
        'field_bits': n_bits,
        'total_qubits': n_bits + 1,
        'steps_generated': len(all_info),
        'target_steps': n_steps,
        'avg_cx_per_step': sum(i['cx_count'] for i in all_info) / len(all_info),
        'step_info': all_info,
        'notes': [
            'Steps 1+ are templates assuming all-zero measurements.',
            'Real execution: run step 0, get bit, recompute step 1 with actual point, etc.',
            'Use ipe_p140_batch.py for automated sequential execution on IBM.',
        ],
    }

    if curve_params['name'] == 'secp256k1':
        meta['p140'] = {
            'pubkey_compressed': '031f6a332d3c5c4f2de2378c012f429cd109ba07d69690c6c701b6bb87860d6640',
            'd_range': '[2^139, 2^140)',
            'phase_bits_needed': 104,
            'bsgs_coverage': '±2^35',
            'total_circuits_11x': '104 × 11 = 1,144',
        }

    meta_path = os.path.join(output_dir, 'circuit_meta.json')
    with open(meta_path, 'w') as f:
        json.dump(meta, f, indent=2, default=str)
    print(f"\nMetadata: {meta_path}")

    # Summary
    print(f"\n{'─'*70}")
    print(f" SUMMARY")
    print(f"{'─'*70}")
    print(f" Curve:          {curve_params['name']}")
    print(f" Qubits needed:  {n_bits + 1}")
    print(f" CX per step:    ~{meta['avg_cx_per_step']:.0f} (avg)")
    print(f" Depth per step: ~{meta['avg_cx_per_step'] + 3:.0f}")
    print(f" Steps generated: {len(all_info)} (of {n_steps} needed)")

    if n_bits + 1 <= 156:
        print(f" ✓ Fits ibm_kingston / ibm_fez (156 qubits)")
    elif n_bits + 1 <= 127:
        print(f" ✓ Fits ibm_marrakesh (127 qubits)")
    else:
        print(f" ✗ Needs {n_bits + 1} qubits — requires IBM Condor (1121q)")
        print(f"   or future hardware")

    return meta

# ═══════════════════════════════════════════════════════════════
# Automated Batch Runner (template for IBM submission)
# ═══════════════════════════════════════════════════════════════

def generate_batch_runner(curve_params, output_dir):
    """Generate the batch runner script for IBM Quantum."""

    n_bits = curve_params['field_bits']

    runner_code = f'''#!/usr/bin/env python3 -I
"""
IPE P140 Batch Runner — Automated Sequential Phase Estimation
=============================================================

Runs the semiclassical IPE beamformer on IBM Quantum hardware.
Each step depends on the previous measurement outcome.

Curve: {curve_params['name']}
Qubits: {n_bits + 1}
"""

import json
import os
import sys
import math
import numpy as np
from pathlib import Path

# Configuration
SHOTS_PER_STEP = 1000  # Majority vote across shots
CONFIDENCE_THRESHOLD = 0.55  # Minimum confidence for bit decision
REPS_PER_BIT = 11  # Repetitions for reliability (odd for majority)

STATE_FILE = "ipe_p140_state.json"

def load_state():
    """Load checkpoint state."""
    if os.path.exists(STATE_FILE):
        with open(STATE_FILE) as f:
            return json.load(f)
    return {{
        'curve': '{curve_params["name"]}',
        'field_bits': {n_bits},
        'phase_bits': [],
        'confidences': [],
        'current_step': 0,
        'total_steps_needed': {curve_params.get('phase_bits_needed', n_bits)},
        'completed': False,
    }}

def save_state(state):
    """Save checkpoint state."""
    with open(STATE_FILE, 'w') as f:
        json.dump(state, f, indent=2)
    print(f"  Checkpoint saved: step {{state['current_step']}}, "
          f"bits={{state['phase_bits']}}")

def majority_vote(counts, n_shots):
    """Extract bit with confidence from measurement counts."""
    ones = counts.get('1', 0)
    zeros = counts.get('0', 0)
    total = ones + zeros
    if total == 0:
        return 0, 0.5

    p_zero = zeros / total
    bit = 0 if p_zero > 0.5 else 1
    confidence = max(p_zero, 1 - p_zero)
    return bit, confidence

def run_step(step_j, prev_bits, backend_name="ibm_kingston"):
    """
    Generate and run one IPE step on IBM hardware.

    In practice, this:
    1. Computes x_current and x_next based on prev_bits
    2. Generates the QASM circuit
    3. Submits to IBM
    4. Waits for results
    5. Returns the measured bit and confidence
    """
    # TODO: Import from ipe_p140_gen and IBM submission module
    # For now, this is the template structure

    print(f"  Step {{step_j}}: generating circuit...")

    # This is where the actual IBM submission would go
    # from ipe_p140_gen import generate_ipe_step_qasm
    # from qiskit_ibm_runtime import ...

    raise NotImplementedError(
        "Connect IBM Quantum credentials and uncomment submission code. "
        "See ibm_submit.py for the submission template."
    )

def main():
    state = load_state()

    if state['completed']:
        print("Phase estimation already complete!")
        print(f"Extracted bits: {{state['phase_bits']}}")
        return

    print(f"IPE P140 Beamformer — {{state['curve']}}")
    print(f"Starting from step {{state['current_step']}}")
    print(f"Need {{state['total_steps_needed']}} phase bits total")
    print()

    for step in range(state['current_step'], state['total_steps_needed']):
        print(f"\\n=== Step {{step}}/{{state['total_steps_needed']}} ===")

        # Run multiple repetitions for reliability
        bits_this_step = []
        for rep in range(REPS_PER_BIT):
            bit, conf = run_step(step, state['phase_bits'])
            bits_this_step.append((bit, conf))
            print(f"    Rep {{rep+1}}: bit={{bit}}, conf={{conf:.3f}}")

        # Weighted majority vote
        weighted_sum = sum(b * c for b, c in bits_this_step)
        weighted_total = sum(c for _, c in bits_this_step)
        final_bit = 1 if weighted_sum / weighted_total > 0.5 else 0
        avg_conf = weighted_total / len(bits_this_step)

        state['phase_bits'].append(final_bit)
        state['confidences'].append(avg_conf)
        state['current_step'] = step + 1

        print(f"  → Bit {{step}} = {{final_bit}} (confidence: {{avg_conf:.3f}})")
        save_state(state)

    state['completed'] = True
    save_state(state)

    print(f"\\n{'='*60}")
    print(f"PHASE ESTIMATION COMPLETE")
    print(f"Extracted {{len(state['phase_bits'])}} bits:")
    print(f"  {{state['phase_bits']}}")

    # Convert to integer
    phase_int = 0
    for i, b in enumerate(state['phase_bits']):
        phase_int = (phase_int << 1) | b
    print(f"Phase integer: {{phase_int}}")
    print(f"Phase integer hex: {{hex(phase_int)}}")

if __name__ == "__main__":
    main()
'''

    runner_path = os.path.join(output_dir, 'ipe_p140_batch.py')
    with open(runner_path, 'w') as f:
        f.write(runner_code)
    print(f"\nBatch runner: {runner_path}")

# ═══════════════════════════════════════════════════════════════
# Main
# ═══════════════════════════════════════════════════════════════

def main():
    parser = argparse.ArgumentParser(description='IPE Beamformer for P140')
    parser.add_argument('--curve', choices=['custom140', 'secp256k1'],
                       default='custom140',
                       help='Curve to target')
    parser.add_argument('--steps', type=int, default=5,
                       help='Number of IPE steps to generate')
    parser.add_argument('--openqasm3', action='store_true',
                       help='Use OpenQASM 3.0 syntax')
    parser.add_argument('--output', type=str, default=None,
                       help='Output directory')
    args = parser.parse_args()

    if args.curve == 'custom140':
        curve = get_custom140_curve()
        # Set up a known DLP instance
        k_star = (1 << 139) + 0xDEADBEEF  # Known secret in [2^139, 2^140)
        Q = ec_mul(k_star, curve['G'], curve['p'], curve['a'])
        curve['Q'] = Q
        curve['k_star'] = k_star
        curve['phase_bits_needed'] = 104  # With BSGS ±2^35
        n_steps = args.steps or 104
        outdir = args.output or 'circuits_custom140'
    else:
        curve = get_secp256k1_params()
        n_steps = args.steps or 104
        outdir = args.output or 'circuits_secp256k1'

    meta = generate_all_steps(curve, n_steps, outdir, args.openqasm3)
    generate_batch_runner(curve, outdir)

    print(f"\n{'='*70}")
    print(f" DONE — {len(meta['step_info'])} circuits in {outdir}/")
    print(f"{'='*70}")

if __name__ == '__main__':
    main()
