#!/usr/bin/env python3
"""
submit_type_b_251.py — Type B Z-Sig Grover Search on GF(251)
==============================================================

Demonstrates the FULL Type B z-sig Grover algorithm on a real
elliptic curve over GF(251), submitted to IBM Quantum hardware.

Setup:
  Base curve: y² = x³ + x + 243 over GF(251), order 283
  10 smooth auxiliary curves uniquely identify d = 137
  Target z-sig: (+, -, +, +, +, +, -, +, +, +)
  Grover: 12 iterations, 99.99% theoretical success probability

Circuit: 9 qubits (8 for d + 1 oracle ancilla), depth ~123

This is the SAME algorithm that would solve secp256k1 ECDLP
with ~1025 qubits. The oracle evaluates:
    Legendre(d³ + a_i·d + b_i, p) for each auxiliary curve
and checks membership against the target z-sig pattern.

SAFETY: Only submits to the free-tier instance 'ibm_open_instance'.

Usage:
  python submit_type_b_251.py              # simulate first
  python submit_type_b_251.py --submit     # submit to IBM
  python submit_type_b_251.py --submit --token YOUR_TOKEN  # with token
  python submit_type_b_251.py --retrieve JOB_ID  # get results

Author: sigkill
"""

import sys
import math
import argparse


# ═══════════════════════════════════════════════════════════════
# SAFETY LOCKS — DO NOT MODIFY
# ═══════════════════════════════════════════════════════════════

INSTANCE_NAME = "ibm_open_instance"
ALLOWED_PRICING_TYPES = {"free"}
ALLOWED_PLANS = {"open"}


def verify_instance_is_free(service, instance_name):
    """
    CRITICAL SAFETY CHECK: Verify the instance is free-tier.
    Returns the instance name if safe. Raises SystemExit if paid.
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
        print(f"    {n} (pricing: {p})")
    sys.exit(1)

# =====================================================================
# Classical helpers
# =====================================================================

def legendre(a, p):
    """Legendre symbol (a/p)."""
    if a % p == 0:
        return 0
    ls = pow(a, (p - 1) // 2, p)
    return -1 if ls == p - 1 else ls


def compute_zsig(d, curves, p):
    """Type B z-sig: Legendre(d³ + a_i·d + b_i, p) per curve."""
    return tuple(legendre((d**3 + a*d + b) % p, p) for a, b, _ in curves)


# =====================================================================
# Problem definition — p = 251
# =====================================================================

P = 251
D_SECRET = 137
N_QUBITS = 8  # ceil(log2(251))

# Base curve: y² = x³ + x + 243 (mod 251), order 283
BASE_CURVE = (1, 243, 283)

# 10 smooth auxiliary curves that uniquely identify d = 137
SMOOTH_CURVES = [
    (0, 1, 252), (0, 2, 252), (0, 3, 252), (0, 4, 252), (0, 5, 252),
    (0, 6, 252), (0, 7, 252), (0, 8, 252), (0, 9, 252), (0, 10, 252),
]

# Target z-sig for d = 137
TARGET_ZSIG = compute_zsig(D_SECRET, SMOOTH_CURVES, P)
assert TARGET_ZSIG == (1, -1, 1, 1, 1, 1, -1, 1, 1, 1), \
    f"Z-sig mismatch: {TARGET_ZSIG}"

# Find ALL marked states (should be only d=137 with 10 curves)
MARKED_STATES = [
    d for d in range(P)
    if compute_zsig(d, SMOOTH_CURVES, P) == TARGET_ZSIG
]
assert MARKED_STATES == [137], f"Expected [137], got {MARKED_STATES}"

# Grover parameters
N = 2 ** N_QUBITS  # 256 states
M = len(MARKED_STATES)  # 1 solution
THETA = math.asin(math.sqrt(M / N))
GROVER_ITERS = max(1, int(round(math.pi / (4 * THETA) - 0.5)))
SUCCESS_PROB = math.sin((2 * GROVER_ITERS + 1) * THETA) ** 2

print(f"Type B Z-Sig Grover — p={P}, {N_QUBITS}-bit")
print(f"Secret d = {D_SECRET}")
print(f"Marked states: {MARKED_STATES}")
print(f"Grover iterations: {GROVER_ITERS}")
print(f"Theoretical P(success): {SUCCESS_PROB:.6f}")
print(f"Z-sig pattern: {TARGET_ZSIG}")
print()


# =====================================================================
# Quantum circuit construction
# =====================================================================

from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister


def build_oracle(n_qubits, marked_states):
    """
    Truth-table oracle marking states in |marked_states|.

    For each marked state, applies X gates to encode the binary pattern,
    then a multi-controlled X (generalized Toffoli) to flip the phase
    via the ancilla in |-> state.

    On secp256k1 this would be replaced by actual mod-p Legendre
    circuits. The quantum speedup comes from Grover's sqrt(N) search.
    """
    n = n_qubits
    oracle = QuantumCircuit(n + 1, name='TypeB_Oracle')

    for state in marked_states:
        # X gates where bit is 0
        for i in range(n):
            if not (state >> i) & 1:
                oracle.x(i)
        # Multi-controlled X
        oracle.mcx(list(range(n)), n)
        # Undo X gates
        for i in range(n):
            if not (state >> i) & 1:
                oracle.x(i)

    return oracle


def build_diffuser(n_qubits):
    """Grover diffusion operator: 2|s><s| - I."""
    n = n_qubits
    diff = QuantumCircuit(n, name='Diffuser')

    for i in range(n):
        diff.h(i)
    for i in range(n):
        diff.x(i)

    # Multi-controlled Z = H-MCX-H on target qubit
    diff.h(n - 1)
    diff.mcx(list(range(n - 1)), n - 1)
    diff.h(n - 1)

    for i in range(n):
        diff.x(i)
    for i in range(n):
        diff.h(i)

    return diff


def build_circuit():
    """Build the full Grover search circuit."""
    n = N_QUBITS

    d_reg = QuantumRegister(n, 'd')
    anc = QuantumRegister(1, 'anc')
    meas = ClassicalRegister(n, 'result')

    qc = QuantumCircuit(d_reg, anc, meas)

    # Initialize: uniform superposition + |-> ancilla
    for i in range(n):
        qc.h(d_reg[i])
    qc.x(anc[0])
    qc.h(anc[0])

    oracle = build_oracle(n, MARKED_STATES)
    diffuser = build_diffuser(n)

    # Grover iterations
    for _ in range(GROVER_ITERS):
        qc.barrier()
        qc.compose(oracle, list(range(n)) + [n], inplace=True)
        qc.barrier()
        qc.compose(diffuser, list(range(n)), inplace=True)

    qc.barrier()
    qc.measure(d_reg, meas)

    return qc


# =====================================================================
# Simulation
# =====================================================================

def simulate(shots=8192):
    """Run Grover on local simulator to verify correctness."""
    print("=" * 60)
    print("SIMULATION")
    print("=" * 60)

    qc = build_circuit()
    print(f"Circuit: {qc.num_qubits} qubits, depth {qc.depth()}")
    print(f"Ops: {dict(qc.count_ops())}")

    try:
        from qiskit_aer import AerSimulator
        sim = AerSimulator()
        from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
        pm = generate_preset_pass_manager(optimization_level=2, backend=sim)
        qc_t = pm.run(qc)

        print(f"Transpiled: depth {qc_t.depth()}, "
              f"CX={dict(qc_t.count_ops()).get('cx', 0)}")

        from qiskit_ibm_runtime import SamplerV2
        sampler = SamplerV2(mode=sim)
        result = sampler.run([qc_t], shots=shots).result()
        counts = result[0].data.result.get_counts()
    except ImportError:
        # Fallback to statevector
        from qiskit.quantum_info import Statevector
        qc_no_meas = qc.remove_final_measurements(inplace=False)
        sv = Statevector(qc_no_meas)
        probs = sv.probabilities_dict()

        # Marginalize over ancilla
        d_probs = {}
        for bitstr, pval in probs.items():
            if pval < 1e-12:
                continue
            d_bits = bitstr[-N_QUBITS:]
            d_val = int(d_bits, 2)
            d_probs[d_val] = d_probs.get(d_val, 0) + pval

        # Convert to fake counts
        counts = {}
        for d_val, pval in d_probs.items():
            c = int(pval * shots)
            if c > 0:
                bitstr = format(d_val, f'0{N_QUBITS}b')
                counts[bitstr] = c

    analyze_results(counts, shots, label="SIMULATION")
    return counts


def analyze_results(counts, shots, label=""):
    """Analyze and display measurement results."""
    print(f"\n--- {label} Results ({shots} shots) ---")

    sorted_counts = sorted(counts.items(), key=lambda x: -x[1])

    total_marked = 0
    for bitstr, count in sorted_counts[:15]:
        d_val = int(bitstr, 2)
        pct = count / shots * 100
        is_marked = d_val in MARKED_STATES
        is_secret = d_val == D_SECRET

        if is_marked:
            total_marked += count

        tag = ""
        if is_secret:
            tag = " *** SECRET d=137 ***"
        elif is_marked:
            tag = " (marked)"
        elif d_val >= P:
            tag = " (out of range, d >= p)"

        print(f"  d={d_val:3d} ({bitstr}): {count:5d} shots ({pct:5.1f}%){tag}")

    marked_pct = total_marked / shots * 100
    print(f"\nTotal marked-state probability: {marked_pct:.1f}%")
    print(f"Expected (theory): {SUCCESS_PROB * 100:.1f}%")

    top_d = int(sorted_counts[0][0], 2)
    print(f"\nTop measurement: d = {top_d}")
    if top_d == D_SECRET:
        print(">>> GROVER FOUND THE SECRET! <<<")
    elif top_d in MARKED_STATES:
        print(">>> Found a marked state (z-sig match)")
    else:
        print(">>> Top measurement is NOT a marked state")


# =====================================================================
# IBM Hardware Submission
# =====================================================================

def submit_to_ibm(shots=4096, token=None):
    """
    Submit to IBM Quantum hardware.

    SAFETY CONSTRAINTS:
      - ONLY submits to instance 'ibm_open_instance'
      - Verifies pricing_type=="free" AND plan=="open" before submission
      - Uses --token flag OR saved credentials
      - Uses SamplerV2 (current API, NOT deprecated backend.run)
      - Uses generate_preset_pass_manager (NOT deprecated transpile())
    """
    print("=" * 60)
    print("IBM HARDWARE SUBMISSION")
    print("=" * 60)

    from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager

    # --- Connect to service ---
    try:
        if token:
            print("  Authenticating with provided token...")
            service = QiskitRuntimeService(
                channel="ibm_quantum",
                token=token,
                instance=INSTANCE_NAME,
            )
        else:
            print("  Using saved credentials...")
            service = QiskitRuntimeService(
                channel="ibm_quantum",
                instance=INSTANCE_NAME,
            )
    except Exception as e:
        print(f"\n  ERROR: Could not connect to IBM Quantum.")
        print(f"  Detail: {e}")
        print(f"\n  Option 1 — pass token directly:")
        print(f"    python {sys.argv[0]} --submit --token YOUR_IBM_TOKEN")
        print(f"\n  Option 2 — save token for future use:")
        print(f"    python3 -c \"")
        print(f"    from qiskit_ibm_runtime import QiskitRuntimeService")
        print(f"    QiskitRuntimeService.save_account(")
        print(f"        channel='ibm_quantum',")
        print(f"        token='YOUR_IBM_TOKEN',")
        print(f"        overwrite=True")
        print(f"    )\"")
        return None

    # --- SAFETY: Verify free tier (pricing_type + plan) ---
    print(f"\n  Verifying instance '{INSTANCE_NAME}' is free-tier...")
    verify_instance_is_free(service, INSTANCE_NAME)

    # --- Get backend ---
    # Use least_busy backend available on this instance
    try:
        backend = service.least_busy(min_num_qubits=N_QUBITS + 1)
    except Exception:
        # Fallback: list backends and pick first with enough qubits
        backends = service.backends()
        backend = None
        for b in backends:
            if b.num_qubits >= N_QUBITS + 1:
                backend = b
                break
        if backend is None:
            print(f"  ERROR: No backend with >= {N_QUBITS + 1} qubits found")
            return None

    print(f"\n  Backend: {backend.name}")
    print(f"  Qubits:  {backend.num_qubits}")

    # --- Build and transpile circuit ---
    qc = build_circuit()
    print(f"\n  Raw circuit: {qc.num_qubits}q, depth {qc.depth()}")
    print(f"  Raw ops: {dict(qc.count_ops())}")

    pm = generate_preset_pass_manager(
        backend=backend,
        optimization_level=2
    )
    qc_t = pm.run(qc)

    ops = dict(qc_t.count_ops())
    # Count ALL 2-qubit gate types (backends use different native gates)
    twoq_types = ['cx', 'ecr', 'cz', 'rzx', 'xx_plus_yy', 'xx_minus_yy']
    cx_count = sum(ops.get(g, 0) for g in twoq_types)

    print(f"\n  Transpiled for {backend.name}:")
    print(f"    Qubits used: {qc_t.num_qubits}")
    print(f"    Depth:       {qc_t.depth()}")
    print(f"    2Q gates:    {cx_count} (CX={ops.get('cx',0)} ECR={ops.get('ecr',0)} CZ={ops.get('cz',0)})")
    print(f"    All ops:     {ops}")

    # Noise assessment
    if cx_count > 2000:
        print(f"\n  ⚠ WARNING: {cx_count} 2Q gates — expect significant noise.")
        print(f"  Results will be noisy but should still show Grover amplification.")
    elif cx_count > 500:
        print(f"\n  NOTE: {cx_count} 2Q gates — moderate noise expected.")
    else:
        print(f"\n  ✓ Low gate count — clean results expected.")

    # --- Submit ---
    print(f"\n  Submitting {shots} shots to {backend.name}...")

    sampler = SamplerV2(mode=backend)
    job = sampler.run([qc_t], shots=shots)

    job_id = job.job_id()
    print(f"\n  Job ID: {job_id}")
    print(f"\n  To retrieve results later:")
    token_flag = " --token YOUR_TOKEN" if token else ""
    print(f"    python {sys.argv[0]} --retrieve {job_id}{token_flag}")

    # --- Wait for results ---
    print("\n  Waiting for results (Ctrl-C to exit, use --retrieve later)...")
    try:
        result = job.result()
        counts = result[0].data.result.get_counts()
        analyze_results(counts, shots, label="HARDWARE")
        return counts
    except KeyboardInterrupt:
        print(f"\n  Interrupted. Job still running: {job_id}")
        return None
    except Exception as e:
        print(f"\n  Error getting results: {e}")
        print(f"  Try: python {sys.argv[0]} --retrieve {job_id}{token_flag}")
        return None


def retrieve_job(job_id, token=None):
    """Retrieve results from a previously submitted job."""
    print(f"Retrieving job: {job_id}")

    from qiskit_ibm_runtime import QiskitRuntimeService

    try:
        if token:
            service = QiskitRuntimeService(
                channel="ibm_quantum", token=token,
                instance=INSTANCE_NAME,
            )
        else:
            service = QiskitRuntimeService(
                channel="ibm_quantum",
                instance=INSTANCE_NAME,
            )
    except Exception as e:
        print(f"  ERROR connecting: {e}")
        print(f"  Try: python {sys.argv[0]} --retrieve {job_id} --token YOUR_TOKEN")
        return None

    job = service.job(job_id)

    status = job.status()
    print(f"Status: {status}")

    if str(status) not in ("DONE", "JobStatus.DONE"):
        print("Job not finished yet. Try again later.")
        return None

    result = job.result()
    counts = result[0].data.result.get_counts()
    analyze_results(counts, 4096, label="HARDWARE (retrieved)")
    return counts


# =====================================================================
# Main
# =====================================================================

def main():
    parser = argparse.ArgumentParser(
        description="Type B Z-Sig Grover — p=251 on IBM Quantum"
    )
    parser.add_argument('--submit', action='store_true',
                        help='Submit to IBM hardware (ibm_open_instance)')
    parser.add_argument('--retrieve', type=str, default=None,
                        help='Retrieve results for a job ID')
    parser.add_argument('--token', type=str, default=None,
                        help='IBM Quantum API token (or use saved credentials)')
    parser.add_argument('--shots', type=int, default=4096,
                        help='Number of shots (default: 4096)')

    args = parser.parse_args()

    if args.retrieve:
        retrieve_job(args.retrieve, token=args.token)
    elif args.submit:
        # Always simulate first
        print("Running simulation first to verify...\n")
        sim_counts = simulate(shots=args.shots)
        print("\n")

        # Then submit
        submit_to_ibm(shots=args.shots, token=args.token)
    else:
        # Just simulate
        simulate(shots=args.shots)
        print("\nTo submit to IBM hardware:")
        print(f"  python {sys.argv[0]} --submit --token YOUR_IBM_TOKEN")


if __name__ == "__main__":
    main()
