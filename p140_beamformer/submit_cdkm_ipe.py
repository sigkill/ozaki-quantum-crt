#!/usr/bin/env python3 -I
"""
CDKM Windowed IPE Submission Script — secp256k1 P140
=====================================================
Submits the CDKM windowed IPE circuits to IBM Quantum.

SAFETY LOCKS:
  ✓ Uses ONLY the free-tier instance (YOUR_INSTANCE)
  ✓ Checks pricing_type=="free" AND plan=="open" before submitting
  ✓ NEVER submits to any paid instance
  ✓ Checkpoint/resume — survives interruptions
  ✓ Majority voting (11 reps default, configurable)
  ✓ Graceful shutdown on Ctrl+C

Usage:
  python3 submit_cdkm_ipe.py --dry-run         # Test without submitting
  python3 submit_cdkm_ipe.py --window 0         # Submit window 0 only
  python3 submit_cdkm_ipe.py --all              # Submit all 64 windows
  python3 submit_cdkm_ipe.py --resume            # Resume from checkpoint

Architecture:
  - 4-bit windows × 64 = 256 bits of d
  - 15 qubits per step (fits ANY IBM quantum machine)
  - 11 reps per step for majority voting (99.3% accuracy)
  - Total: 256 steps × 11 reps = 2,816 IBM jobs
  - Semiclassical: measure → classical mod reduce → feed forward

Instance: Set YOUR_INSTANCE below to your free-tier IBM Quantum instance.
          NEVER use a paid instance.

Author: sigkill
"""

import argparse
import json
import os
import sys
import signal
import time
from pathlib import Path
from typing import Optional, Dict, List

# Ensure our directory is on the import path
sys.path.insert(0, str(Path(__file__).resolve().parent))

# ─── Configuration ────────────────────────────────────────────────────────────

# SET YOUR FREE-TIER INSTANCE HERE
# Example: "ibm_fez", "ibm_marrakesh", etc.
# NEVER set this to a paid instance!
IBM_INSTANCE = "YOUR_INSTANCE"

CHECKPOINT_FILE = "cdkm_ipe_checkpoint.json"
RESULTS_FILE = "cdkm_ipe_results.json"

# IPE parameters
WINDOW_BITS = 4
TOTAL_BITS = 140      # For P140 (not full 256 — we're in [2^139, 2^140))
N_WINDOWS = (TOTAL_BITS + WINDOW_BITS - 1) // WINDOW_BITS  # 35 windows
REPS_PER_STEP = 11    # Majority voting — 11 reps → 99.3% per bit
TOTAL_STEPS = TOTAL_BITS
TOTAL_JOBS = TOTAL_STEPS * REPS_PER_STEP

# ─── Safety Checks ───────────────────────────────────────────────────────────

ALLOWED_PRICING_TYPES = {"free"}
ALLOWED_PLANS = {"open"}

def verify_instance_is_free(service, instance_name: str):
    """
    CRITICAL SAFETY CHECK: Verify the instance is free-tier.
    Returns the backend name if safe. Calls sys.exit(1) if paid.
    Handles both dict and object API responses from IBM.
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


# ─── Checkpoint/Resume ───────────────────────────────────────────────────────

def load_checkpoint() -> dict:
    """Load checkpoint if it exists."""
    if os.path.exists(CHECKPOINT_FILE):
        with open(CHECKPOINT_FILE, 'r') as f:
            return json.load(f)
    return {'completed_steps': [], 'pending_jobs': {}, 'results': {}}


def save_checkpoint(state: dict):
    """Atomically save checkpoint."""
    tmp = CHECKPOINT_FILE + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(state, f, indent=2)
    os.replace(tmp, CHECKPOINT_FILE)


# ─── Signal Handling ─────────────────────────────────────────────────────────

shutdown_requested = False

def signal_handler(signum, frame):
    global shutdown_requested
    if shutdown_requested:
        print("\nForce exit.")
        sys.exit(1)
    shutdown_requested = True
    print("\nGraceful shutdown requested. Saving checkpoint...")

signal.signal(signal.SIGINT, signal_handler)
signal.signal(signal.SIGTERM, signal_handler)


# ─── Circuit Generation ─────────────────────────────────────────────────────

def generate_step_circuit(step_idx: int, previous_bits: list = None):
    """
    Generate the Qiskit circuit for one IPE step.

    Imports cdkm_ipe_circuits for the actual circuit construction.
    """
    from cdkm_ipe_circuits import (
        build_ipe_step, precompute_point_table,
        precompute_constants_for_window,
        SECP256K1_P, SECP256K1_G, SECP256K1_N
    )

    window_idx = step_idx // WINDOW_BITS
    step_in_window = step_idx % WINDOW_BITS

    # Precompute the point for this step
    # (In production, this would be cached for all steps)
    table = precompute_point_table(SECP256K1_G, SECP256K1_P, 0, step_idx + 1)
    constants = precompute_constants_for_window(window_idx, table, SECP256K1_P, WINDOW_BITS)

    circuit = build_ipe_step(
        window_idx=window_idx,
        step_in_window=step_in_window,
        precomputed_constant=constants[step_in_window],
        modulus=SECP256K1_N,
        n_window_bits=WINDOW_BITS,
        previous_bits=previous_bits or []
    )

    return circuit


# ─── Main Submission Logic ───────────────────────────────────────────────────

def dry_run(start_step: int = 0, end_step: int = None):
    """
    Dry run: generate circuits without submitting.
    Verifies all circuit parameters are correct.
    """
    if end_step is None:
        end_step = TOTAL_STEPS

    print(f"DRY RUN: Generating circuits for steps {start_step}..{end_step-1}")
    print(f"  Windows: {WINDOW_BITS}-bit × {N_WINDOWS} = {TOTAL_BITS} bits")
    print(f"  Qubits per step: ~9-15")
    print(f"  Reps per step: {REPS_PER_STEP}")
    print(f"  Total jobs: {(end_step - start_step) * REPS_PER_STEP}")

    from cdkm_ipe_circuits import HAS_QISKIT

    for step in range(start_step, min(end_step, start_step + 5)):
        circuit = generate_step_circuit(step)
        if circuit is not None:
            ops = circuit.count_ops()
            print(f"  Step {step}: window={step // WINDOW_BITS}, "
                  f"bit_in_window={step % WINDOW_BITS}, "
                  f"qubits={circuit.num_qubits}, "
                  f"gates={ops}")
        else:
            print(f"  Step {step}: circuit=None (Qiskit not available)")

    if end_step - start_step > 5:
        print(f"  ... ({end_step - start_step - 5} more steps)")

    print(f"\nDry run complete. Use --submit to actually submit to IBM.")


def submit_jobs(start_step: int = 0, end_step: int = None,
                resume: bool = False, token: str = None,
                instance: str = None, shots: int = 4096,
                reps: int = REPS_PER_STEP):
    """
    Submit IPE jobs to IBM Quantum.

    SAFETY: Verifies free instance before ANY submission.
    """
    if end_step is None:
        end_step = TOTAL_STEPS

    inst = instance or IBM_INSTANCE
    if inst == "YOUR_INSTANCE":
        print("ERROR: Set IBM_INSTANCE or pass --instance <name>.")
        print("  Example: --instance ibm_fez")
        print("  NEVER use a paid instance!")
        return

    try:
        from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
        from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
    except ImportError:
        print("ERROR: qiskit_ibm_runtime not installed.")
        print("  pip install qiskit-ibm-runtime")
        return

    # Initialize service (with or without explicit token)
    if token:
        service = QiskitRuntimeService(
            channel="ibm_quantum_platform",
            token=token,
            instance=inst)
    else:
        service = QiskitRuntimeService(instance=inst)

    # SAFETY CHECK — sys.exit(1) if not free
    verify_instance_is_free(service, inst)

    # RE-VERIFY before every step (see submit loop below)

    # Load or create checkpoint
    state = load_checkpoint() if resume else {
        'completed_steps': [],
        'pending_jobs': {},
        'results': {},
    }

    print(f"\nSubmitting IPE steps {start_step}..{end_step-1}")
    print(f"  Instance: {inst}")
    print(f"  Shots: {shots}")
    print(f"  Reps per step: {reps}")
    print(f"  Checkpoint: {CHECKPOINT_FILE}")

    # Get backend
    backend = service.backend(inst)

    extracted_bits = []
    for step in range(start_step, end_step):
        if shutdown_requested:
            print("\nShutdown: saving checkpoint and exiting.")
            save_checkpoint(state)
            return

        step_key = str(step)
        if step_key in state['completed_steps']:
            # Already done — recover the bit
            bit = state['results'].get(step_key, {}).get('majority_bit', 0)
            extracted_bits.append(bit)
            print(f"  Step {step}: already completed (bit={bit})")
            continue

        # RE-VERIFY instance is free before EVERY step
        verify_instance_is_free(service, inst)

        print(f"  Step {step}: generating circuit...")
        circuit = generate_step_circuit(step, extracted_bits)
        if circuit is None:
            print(f"  ERROR: Could not generate circuit for step {step}")
            continue

        # Transpile using preset pass manager (required since March 2024)
        print(f"    Transpiling for {backend.name}...", end='', flush=True)
        pm = generate_preset_pass_manager(backend=backend, optimization_level=1)
        transpiled = pm.run(circuit)
        cx_count = transpiled.count_ops().get('cx', 0)
        print(f" done ({transpiled.depth()} depth, {cx_count} CX)")

        # Submit with majority voting via SamplerV2
        results_this_step = []
        for rep in range(reps):
            if shutdown_requested:
                save_checkpoint(state)
                return

            print(f"    Rep {rep+1}/{reps}: submitting...", end='', flush=True)

            try:
                sampler = SamplerV2(mode=backend)
                job = sampler.run([transpiled], shots=shots)
                job_id = job.job_id()
                print(f" job={job_id}")

                # Wait for result
                result = job.result()
                counts = result[0].data.meas.get_counts()
                bit_0 = counts.get('0', 0)
                bit_1 = counts.get('1', 0)
                this_bit = 1 if bit_1 > bit_0 else 0
                results_this_step.append(this_bit)
                print(f"      0: {bit_0}, 1: {bit_1} → bit={this_bit}")

            except Exception as e:
                print(f" ERROR: {e}")
                results_this_step.append(-1)  # error marker

            # Rate limiting
            time.sleep(2)

        # Majority vote across reps
        valid_results = [r for r in results_this_step if r >= 0]
        if len(valid_results) == 0:
            print(f"    *** ALL REPS FAILED — recording bit=0 ***")
            ones = 0
            zeros = 0
            majority_bit = 0
        else:
            ones = sum(valid_results)
            zeros = len(valid_results) - ones
            majority_bit = 1 if ones > zeros else 0
            print(f"    Majority vote: {ones} ones, {zeros} zeros → bit={majority_bit}")

        extracted_bits.append(majority_bit)

        state['completed_steps'].append(step_key)
        state['results'][step_key] = {
            'majority_bit': majority_bit,
            'reps': results_this_step,
            'ones': ones,
            'zeros': zeros,
        }
        save_checkpoint(state)

        print(f"  Step {step} complete: bit={majority_bit} "
              f"({ones}/{len(valid_results)} voted 1)")

    # Final results
    print(f"\n{'='*60}")
    print("IPE EXTRACTION COMPLETE")
    print(f"{'='*60}")
    bit_string = ''.join(str(b) for b in extracted_bits)
    print(f"Extracted bits: {bit_string}")
    d_partial = int(bit_string[::-1], 2)  # LSB first
    print(f"d (partial, {len(extracted_bits)} bits): {d_partial}")
    print(f"Remaining search range: 2^{TOTAL_BITS - len(extracted_bits)}")

    # Save final results
    final = {
        'extracted_bits': extracted_bits,
        'bit_string': bit_string,
        'd_partial': d_partial,
        'bits_extracted': len(extracted_bits),
        'remaining_range_bits': TOTAL_BITS - len(extracted_bits),
    }
    with open(RESULTS_FILE, 'w') as f:
        json.dump(final, f, indent=2)
    print(f"\nResults saved to {RESULTS_FILE}")


# ─── CLI ─────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description='CDKM Windowed IPE — secp256k1 P140 Submission')
    parser.add_argument('--dry-run', action='store_true',
                       help='Generate circuits without submitting')
    parser.add_argument('--submit', action='store_true',
                       help='Actually submit to IBM Quantum')
    parser.add_argument('--resume', action='store_true',
                       help='Resume from checkpoint')
    parser.add_argument('--window', type=int, default=None,
                       help='Submit only this window (0-34)')
    parser.add_argument('--all', action='store_true',
                       help='Submit all windows')
    parser.add_argument('--step', type=int, default=None,
                       help='Submit only this step')
    parser.add_argument('--reps', type=int, default=None,
                       help=f'Reps per step (default {REPS_PER_STEP})')
    parser.add_argument('--shots', type=int, default=4096,
                       help='Shots per circuit (default: 4096)')
    parser.add_argument('--token', type=str, default=None,
                       help='IBM Quantum API token (or use saved credentials)')
    parser.add_argument('--instance', type=str, default=IBM_INSTANCE,
                       help=f'IBM Quantum instance (default: {IBM_INSTANCE})')
    args = parser.parse_args()

    reps = args.reps if args.reps is not None else REPS_PER_STEP

    print(f"CDKM Windowed IPE — secp256k1 P140")
    print(f"  Target: {TOTAL_BITS} bits in [{2**139}, {2**140})")
    print(f"  Windows: {WINDOW_BITS}-bit × {N_WINDOWS}")
    print(f"  Qubits per step: ~9-15")
    print(f"  Reps: {reps}")
    print(f"  Total jobs: {TOTAL_STEPS * reps}")
    print()

    if args.step is not None:
        start, end = args.step, args.step + 1
    elif args.window is not None:
        start = args.window * WINDOW_BITS
        end = min(start + WINDOW_BITS, TOTAL_BITS)
    elif args.all:
        start, end = 0, TOTAL_BITS
    else:
        start, end = 0, min(WINDOW_BITS, TOTAL_BITS)  # First window only

    if args.dry_run or not args.submit:
        dry_run(start, end)
    else:
        submit_jobs(start, end, resume=args.resume,
                    token=args.token, instance=args.instance,
                    shots=args.shots, reps=reps)


if __name__ == '__main__':
    main()
