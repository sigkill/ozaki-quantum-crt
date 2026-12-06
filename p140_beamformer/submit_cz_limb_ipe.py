#!/usr/bin/env python3 -I
"""
IBM Quantum Submission Script for CZ-Limb IPE Beamformer
========================================================

Submits 129-qubit CZ-limb circuits to IBM Quantum hardware for
iterative phase estimation of Bitcoin Puzzle #140 on secp256k1.

SAFETY:
  - ONLY submits to free-tier instances
  - Checks pricing_type=="free" AND plan=="open" before EVERY submission
  - Checkpoint/resume: saves progress after each step
  - 11-rep majority voting for error mitigation
  - Semiclassical feedback: each step uses prior measurement results

USAGE:
  python3 submit_cz_limb_ipe.py --steps 24

  Hardcoded to free-tier instance 'YOUR_INSTANCE'. NEVER use a paid instance.

Author: sigkill
"""

import os
import sys
import json
import math
import time
import argparse
from pathlib import Path

# ═══════════════════════════════════════════════════════════════
# SAFETY LOCKS — DO NOT MODIFY
# ═══════════════════════════════════════════════════════════════

ALLOWED_PRICING_TYPES = {"free"}
ALLOWED_PLANS = {"open"}

def verify_instance_is_free(service, instance_name):
    """
    CRITICAL SAFETY CHECK: Verify the instance is free-tier.
    Returns the backend name if safe. Raises SystemExit if paid.
    """
    instances = service.instances()
    for inst in instances:
        # Handle both dict and object API responses
        if isinstance(inst, dict):
            name = inst.get('name', '')
            pricing = inst.get('pricing_type', 'UNKNOWN')
            plan = inst.get('plan', 'UNKNOWN')
        else:
            name = getattr(inst, 'name', '')
            pricing = getattr(inst, 'pricing_type', 'UNKNOWN')
            plan = getattr(inst, 'plan', 'UNKNOWN')

        if name == instance_name:
            print(f"  Instance: {name}")
            print(f"  Pricing:  {pricing}")
            print(f"  Plan:     {plan}")

            if pricing not in ALLOWED_PRICING_TYPES:
                print(f"\n  *** BLOCKED: pricing_type='{pricing}' is NOT free ***")
                print(f"  This script ONLY submits to free-tier instances.")
                sys.exit(1)

            if plan not in ALLOWED_PLANS:
                print(f"\n  *** BLOCKED: plan='{plan}' is NOT open ***")
                print(f"  This script ONLY submits to free-tier instances.")
                sys.exit(1)

            print(f"  ✓ Instance verified as free-tier")
            return name

    print(f"\n  *** ERROR: Instance '{instance_name}' not found ***")
    print(f"  Available instances:")
    for inst in instances:
        if isinstance(inst, dict):
            n = inst.get('name', '?')
            p = inst.get('pricing_type', '?')
        else:
            n = getattr(inst, 'name', '?')
            p = getattr(inst, 'pricing_type', '?')
        print(f"    {n} (pricing={p})")
    sys.exit(1)


# ═══════════════════════════════════════════════════════════════
# EC Arithmetic (duplicated for self-containment)
# ═══════════════════════════════════════════════════════════════

def modinv(a, m):
    if a == 0: return 0
    old_r, r = a % m, m
    old_s, s = 1, 0
    while r != 0:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
    return old_s % m if old_r == 1 else None

def ec_add(p1, p2, p, a=0):
    if p1 is None: return p2
    if p2 is None: return p1
    x1, y1 = p1; x2, y2 = p2
    if x1 == x2:
        if y1 != y2 or y1 == 0: return None
        lam = (3*x1*x1 + a) * modinv(2*y1, p) % p
    else:
        lam = (y2 - y1) * modinv(x2 - x1, p) % p
    x3 = (lam*lam - x1 - x2) % p
    y3 = (lam*(x1 - x3) - y1) % p
    return (x3, y3)

def ec_mul(k, point, p, a=0):
    result = None; addend = point
    while k > 0:
        if k & 1: result = ec_add(result, addend, p, a)
        addend = ec_add(addend, addend, p, a)
        k >>= 1
    return result

SECP256K1_P = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
SECP256K1_Gx = 0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798
SECP256K1_Gy = 0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8
P140_Qx = 0x1f6a332d3c5c4f2de2378c012f429cd109ba07d69690c6c701b6bb87860d6640

def get_p140_pubkey():
    rhs = (pow(P140_Qx, 3, SECP256K1_P) + 7) % SECP256K1_P
    Qy = pow(rhs, (SECP256K1_P + 1) // 4, SECP256K1_P)
    if Qy % 2 == 0: Qy = SECP256K1_P - Qy
    return (P140_Qx, Qy)


# ═══════════════════════════════════════════════════════════════
# CZ-Limb QASM Generation (inline for submission)
# ═══════════════════════════════════════════════════════════════

LIMB_SIZE = 128
TOTAL_QUBITS = 129

def generate_cz_limb_qasm(step_j, x_current, x_next, prev_bits):
    """Generate one CZ-limb IPE step with semiclassical feedback."""
    lower_mask = (1 << LIMB_SIZE) - 1
    x_cur_lo = x_current & lower_mask
    x_cur_hi = (x_current >> LIMB_SIZE) & lower_mask
    x_nxt_lo = x_next & lower_mask
    x_nxt_hi = (x_next >> LIMB_SIZE) & lower_mask
    diff_lo = x_cur_lo ^ x_nxt_lo
    diff_hi = x_cur_hi ^ x_nxt_hi

    lines = []
    lines.append('OPENQASM 2.0;')
    lines.append('include "qelib1.inc";')
    lines.append(f'// CZ-Limb IPE Step {step_j} (129 qubits)')
    lines.append(f'qreg d[{LIMB_SIZE}];')
    lines.append('qreg c[1];')
    lines.append('creg b[1];')

    # H on control
    lines.append('h c[0];')

    # Lower limb: load, CZ, reset
    for i in range(LIMB_SIZE):
        if (x_cur_lo >> i) & 1:
            lines.append(f'x d[{i}];')
    for i in range(LIMB_SIZE):
        if (diff_lo >> i) & 1 and (x_cur_lo >> i) & 1:
            lines.append(f'cz c[0], d[{i}];')
    for i in range(LIMB_SIZE):
        if (x_cur_lo >> i) & 1:
            lines.append(f'x d[{i}];')

    # Upper limb: load, CZ, reset
    for i in range(LIMB_SIZE):
        if (x_cur_hi >> i) & 1:
            lines.append(f'x d[{i}];')
    for i in range(LIMB_SIZE):
        if (diff_hi >> i) & 1 and (x_cur_hi >> i) & 1:
            lines.append(f'cz c[0], d[{i}];')
    for i in range(LIMB_SIZE):
        if (x_cur_hi >> i) & 1:
            lines.append(f'x d[{i}];')

    # Semiclassical feedback
    if prev_bits:
        feedback = 0.0
        for k, bk in enumerate(prev_bits):
            if bk:
                feedback -= math.pi / (1 << (step_j - k))
        if abs(feedback) > 1e-12:
            lines.append(f'rz({feedback:.15e}) c[0];')

    # H + measure
    lines.append('h c[0];')
    lines.append('measure c[0] -> b[0];')

    return '\n'.join(lines)


# ═══════════════════════════════════════════════════════════════
# Checkpoint Management
# ═══════════════════════════════════════════════════════════════

def load_checkpoint(path):
    if os.path.exists(path):
        with open(path) as f:
            return json.load(f)
    return {'measured_bits': [], 'job_ids': [], 'completed_steps': 0}

def save_checkpoint(path, state):
    with open(path, 'w') as f:
        json.dump(state, f, indent=2)


# ═══════════════════════════════════════════════════════════════
# Main Submission Loop
# ═══════════════════════════════════════════════════════════════

def main():
    parser = argparse.ArgumentParser(
        description='Submit CZ-Limb IPE to IBM Quantum')
    parser.add_argument('--instance', type=str, default='YOUR_INSTANCE',
                        help='IBM Quantum instance name (default: YOUR_INSTANCE, MUST be free-tier)')
    parser.add_argument('--steps', type=int, default=24,
                        help='Number of IPE steps (default: 24)')
    parser.add_argument('--reps', type=int, default=11,
                        help='Repetitions per step for majority vote (default: 11)')
    parser.add_argument('--shots', type=int, default=4096,
                        help='Shots per circuit (default: 4096)')
    parser.add_argument('--checkpoint', type=str,
                        default='cz_limb_checkpoint.json',
                        help='Checkpoint file path')
    parser.add_argument('--token', type=str, default=None,
                        help='IBM Quantum API token (or use saved credentials)')
    parser.add_argument('--dry-run', action='store_true',
                        help='Generate circuits but do not submit')

    args = parser.parse_args()

    print(f"\n{'='*70}")
    print(f" CZ-LIMB IPE — IBM QUANTUM SUBMISSION")
    print(f" Target:   Bitcoin Puzzle #140 (secp256k1)")
    print(f" Qubits:   {TOTAL_QUBITS} (128 data + 1 control)")
    print(f" Steps:    {args.steps}")
    print(f" Reps:     {args.reps} (majority vote)")
    print(f" Shots:    {args.shots}")
    print(f" Instance: {args.instance}")
    print(f"{'='*70}")

    if args.dry_run:
        print(f"\n  *** DRY RUN — circuits will be generated but NOT submitted ***")

    # Load checkpoint
    state = load_checkpoint(args.checkpoint)
    start_step = state['completed_steps']
    prev_bits = state['measured_bits']

    if start_step > 0:
        print(f"\n  Resuming from step {start_step}")
        print(f"  Prior bits: {''.join(str(b) for b in prev_bits)}")

    if not args.dry_run:
        try:
            from qiskit_ibm_runtime import QiskitRuntimeService
        except ImportError:
            print("\n  ERROR: qiskit-ibm-runtime not installed.")
            print("  Install: pip install qiskit-ibm-runtime --break-system-packages")
            sys.exit(1)

        if args.token:
            service = QiskitRuntimeService(
                channel="ibm_quantum_platform",
                token=args.token,
                instance=args.instance)
        else:
            service = QiskitRuntimeService(instance=args.instance)
        verified_name = verify_instance_is_free(service, args.instance)

        # Get a least-busy backend with enough qubits
        backend = service.least_busy(min_num_qubits=TOTAL_QUBITS)
        print(f"  Backend:  {backend.name}")
        print(f"  Qubits:   {backend.num_qubits}")

    # Compute EC points
    P = SECP256K1_P
    G = (SECP256K1_Gx, SECP256K1_Gy)
    Q = get_p140_pubkey()

    for step_j in range(start_step, args.steps):
        print(f"\n  === Step {step_j}/{args.steps-1} ===")

        # Compute points
        power_G = ec_mul(1 << step_j, G, P)
        Q_next = ec_add(Q, power_G, P)
        if Q_next is None:
            print(f"    Point at infinity — recording bit=0")
            prev_bits.append(0)
            state['measured_bits'] = prev_bits
            state['completed_steps'] = step_j + 1
            save_checkpoint(args.checkpoint, state)
            continue

        # Generate QASM with semiclassical feedback
        qasm = generate_cz_limb_qasm(step_j, Q[0], Q_next[0], prev_bits)

        # Count gates
        n_cz = qasm.count('cz c[0]')
        n_x = qasm.count('\nx d[')
        print(f"    CZ gates: {n_cz}, X gates: {n_x}")

        if args.dry_run:
            print(f"    [DRY RUN] Would submit {args.reps} reps × {args.shots} shots")
            # Simulate random bit for dry-run
            import random
            bit = random.randint(0, 1)
            print(f"    [DRY RUN] Simulated bit: {bit}")
            prev_bits.append(bit)
            state['measured_bits'] = prev_bits
            state['completed_steps'] = step_j + 1
            save_checkpoint(args.checkpoint, state)
            continue

        # Submit reps for majority voting
        # RE-VERIFY instance is free before EVERY submission
        verify_instance_is_free(service, args.instance)

        from qiskit import QuantumCircuit
        from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
        from qiskit_ibm_runtime import SamplerV2

        circuit = QuantumCircuit.from_qasm_str(qasm)

        # Transpile to backend's native gate set (required since March 2024)
        print(f"    Transpiling for {backend.name}...", end='', flush=True)
        pm = generate_preset_pass_manager(backend=backend, optimization_level=1)
        transpiled = pm.run(circuit)
        print(f" done ({transpiled.depth()} depth, {transpiled.count_ops().get('cx', 0)} CX)")

        job_ids = []
        results_bits = []

        for rep in range(args.reps):
            print(f"    Rep {rep+1}/{args.reps}: submitting...", end='', flush=True)

            try:
                sampler = SamplerV2(mode=backend)
                job = sampler.run([transpiled], shots=args.shots)
                job_id = job.job_id()
                job_ids.append(job_id)
                print(f" job={job_id}")

                # Wait for result
                result = job.result()
                counts = result[0].data.b.get_counts()
                n0 = counts.get('0', 0)
                n1 = counts.get('1', 0)
                bit = 1 if n1 > n0 else 0
                results_bits.append(bit)
                print(f"      0: {n0}, 1: {n1} → bit={bit}")

            except Exception as e:
                print(f" ERROR: {e}")
                results_bits.append(-1)

            # Rate limiting
            time.sleep(2)

        # Majority vote
        valid = [b for b in results_bits if b >= 0]
        if len(valid) == 0:
            print(f"    *** ALL REPS FAILED — recording bit=0 ***")
            final_bit = 0
        else:
            ones = sum(valid)
            zeros = len(valid) - ones
            final_bit = 1 if ones > zeros else 0
            print(f"    Majority vote: {ones} ones, {zeros} zeros → bit={final_bit}")

        prev_bits.append(final_bit)
        state['measured_bits'] = prev_bits
        state['job_ids'].extend(job_ids)
        state['completed_steps'] = step_j + 1
        save_checkpoint(args.checkpoint, state)
        print(f"    Checkpoint saved. Bits so far: {''.join(str(b) for b in prev_bits)}")

    print(f"\n{'='*70}")
    print(f" COMPLETE")
    print(f" Measured bits: {''.join(str(b) for b in prev_bits)}")
    print(f" Total steps:   {len(prev_bits)}")
    print(f" Jobs:          {len(state.get('job_ids', []))}")
    print(f"{'='*70}")


if __name__ == '__main__':
    main()
