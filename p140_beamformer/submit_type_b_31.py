#!/usr/bin/env python3
"""
submit_type_b_31.py — Type B Z-Sig Grover Search on GF(31)
============================================================

Smallest practical Type B z-sig demo for real IBM hardware.
5-qubit d register = small MCX gates = manageable 2Q gate count.

Setup:
  Base curve: y² = x³ + 0·x + 7 over GF(31), order 24
  27 smooth auxiliary curves uniquely identify d = 17
  Grover: 4 iterations, 99.9% theoretical success probability

Circuit: 6 qubits (5 for d + 1 oracle ancilla)

The MCX gates here are 5-controlled-X, which decompose into
~20 CZ gates each — MUCH cheaper than the 8-controlled-X in
the p=251 version. Total 2Q gate count should be ~200-500,
well within noise tolerance for 156-qubit hardware.

SAFETY: Only submits to the free-tier instance 'ibm_open_instance'.

Usage:
  python submit_type_b_31.py                              # simulate
  python submit_type_b_31.py --submit --token YOUR_TOKEN  # submit
  python submit_type_b_31.py --retrieve JOB_ID --token YOUR_TOKEN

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
    Checks pricing_type=="free" AND plan=="open".
    Returns the instance name if safe. Raises SystemExit if paid.
    """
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


def curve_order(a, b, p):
    """Naive point count for y² = x³ + ax + b over GF(p)."""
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
    """Check if n is B-smooth."""
    if n <= 1:
        return True
    rem = n
    for pp in range(2, B + 1):
        while rem % pp == 0:
            rem //= pp
    return rem == 1


# =====================================================================
# Problem definition — p = 31
# =====================================================================

P = 31
D_SECRET = 17
N_QUBITS = 5  # ceil(log2(31))

# Find smooth auxiliary curves at module load
print(f"Type B Z-Sig Grover — p={P}, {N_QUBITS}-bit")
print(f"Finding smooth auxiliary curves...")

SMOOTH_CURVES = []
B_SMOOTH = 20
for a in range(P):
    for b in range(P):
        disc = (4 * pow(a, 3, P) + 27 * pow(b, 2, P)) % P
        if disc == 0:
            continue
        order = curve_order(a, b, P)
        if order > 1 and is_smooth(order, B_SMOOTH):
            SMOOTH_CURVES.append((a, b, order))

print(f"  Found {len(SMOOTH_CURVES)} smooth curves")

# Find minimum curves for unique identification of d=17
N_CURVES = None
for nc in range(5, min(len(SMOOTH_CURVES), 50)):
    target = compute_zsig(D_SECRET, SMOOTH_CURVES[:nc], P)
    matches = [d for d in range(P) if compute_zsig(d, SMOOTH_CURVES[:nc], P) == target]
    if len(matches) == 1:
        N_CURVES = nc
        break

if N_CURVES is None:
    N_CURVES = min(len(SMOOTH_CURVES), 40)

TARGET_ZSIG = compute_zsig(D_SECRET, SMOOTH_CURVES[:N_CURVES], P)
MARKED_STATES = [
    d for d in range(2 ** N_QUBITS)
    if d < P and compute_zsig(d, SMOOTH_CURVES[:N_CURVES], P) == TARGET_ZSIG
]

# Grover parameters
N_STATES = 2 ** N_QUBITS  # 32
M_SOLUTIONS = len(MARKED_STATES)
THETA = math.asin(math.sqrt(M_SOLUTIONS / N_STATES))
GROVER_ITERS = max(1, int(round(math.pi / (4 * THETA) - 0.5)))
SUCCESS_PROB = math.sin((2 * GROVER_ITERS + 1) * THETA) ** 2

print(f"  Using {N_CURVES} curves for unique ID")
print(f"  Secret d = {D_SECRET}")
print(f"  Marked states: {MARKED_STATES}")
print(f"  Grover iterations: {GROVER_ITERS}")
print(f"  Theoretical P(success): {SUCCESS_PROB:.6f}")
print()


# =====================================================================
# Quantum circuit — ancilla-assisted MCX for lower CZ count
# =====================================================================

from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister


def build_oracle_v2(n_qubits, marked_states, ancilla_qubits):
    """
    Oracle using ancilla-assisted decomposition.

    For 5-control MCX, we use the V-chain (linear) decomposition
    with ancilla qubits to reduce the Toffoli depth. With 2 extra
    ancillas, a 5-controlled-X becomes a chain of 4 Toffolis
    instead of a direct 5-controlled gate.
    """
    total_qubits = n_qubits + 1 + ancilla_qubits  # d + phase_anc + work_ancs
    oracle = QuantumCircuit(total_qubits, name='TypeB_Oracle')

    for state in marked_states:
        # X gates where bit is 0
        for i in range(n_qubits):
            if not (state >> i) & 1:
                oracle.x(i)

        # MCX using all available qubits for decomposition
        # Target is qubit n_qubits (the phase ancilla in |->)
        oracle.mcx(
            list(range(n_qubits)),       # controls
            n_qubits,                     # target (phase ancilla)
            list(range(n_qubits + 1, total_qubits)),  # ancillas for decomp
            mode='v-chain'
        )

        # Undo X gates
        for i in range(n_qubits):
            if not (state >> i) & 1:
                oracle.x(i)

    return oracle


def build_diffuser_v2(n_qubits, ancilla_qubits):
    """Diffuser with ancilla-assisted MCX decomposition."""
    total_qubits = n_qubits + ancilla_qubits
    diff = QuantumCircuit(total_qubits, name='Diffuser')

    for i in range(n_qubits):
        diff.h(i)
    for i in range(n_qubits):
        diff.x(i)

    # Multi-controlled Z = H-MCX-H on last d-qubit
    diff.h(n_qubits - 1)
    diff.mcx(
        list(range(n_qubits - 1)),       # controls
        n_qubits - 1,                     # target
        list(range(n_qubits, total_qubits)),  # ancillas
        mode='v-chain'
    )
    diff.h(n_qubits - 1)

    for i in range(n_qubits):
        diff.x(i)
    for i in range(n_qubits):
        diff.h(i)

    return diff


def build_circuit(use_ancillas=True, n_work_ancillas=3):
    """
    Build the full Grover circuit.

    With use_ancillas=True, allocates extra work qubits for cheaper
    MCX decomposition. On 156-qubit hardware we have plenty of room.
    """
    n = N_QUBITS

    d_reg = QuantumRegister(n, 'd')
    phase_anc = QuantumRegister(1, 'phase')
    meas = ClassicalRegister(n, 'result')

    if use_ancillas:
        work_anc = QuantumRegister(n_work_ancillas, 'work')
        qc = QuantumCircuit(d_reg, phase_anc, work_anc, meas)
    else:
        n_work_ancillas = 0
        qc = QuantumCircuit(d_reg, phase_anc, meas)

    # Initialize: uniform superposition + |-> phase ancilla
    for i in range(n):
        qc.h(d_reg[i])
    qc.x(phase_anc[0])
    qc.h(phase_anc[0])

    # Build oracle and diffuser
    if use_ancillas:
        oracle = build_oracle_v2(n, MARKED_STATES, n_work_ancillas)
        diffuser = build_diffuser_v2(n, n_work_ancillas)
    else:
        # Fallback: simple MCX (no ancilla help)
        oracle = QuantumCircuit(n + 1, name='Oracle')
        for state in MARKED_STATES:
            for i in range(n):
                if not (state >> i) & 1:
                    oracle.x(i)
            oracle.mcx(list(range(n)), n)
            for i in range(n):
                if not (state >> i) & 1:
                    oracle.x(i)

        diffuser = QuantumCircuit(n, name='Diffuser')
        for i in range(n):
            diffuser.h(i)
        for i in range(n):
            diffuser.x(i)
        diffuser.h(n - 1)
        diffuser.mcx(list(range(n - 1)), n - 1)
        diffuser.h(n - 1)
        for i in range(n):
            diffuser.x(i)
        for i in range(n):
            diffuser.h(i)

    # Grover iterations
    total_q = n + 1 + n_work_ancillas
    oracle_qubits = list(range(total_q))
    diffuser_qubits_anc = list(range(n)) + list(range(n + 1, total_q))
    diffuser_qubits_no_anc = list(range(n))

    for _ in range(GROVER_ITERS):
        qc.barrier()
        qc.compose(oracle, oracle_qubits, inplace=True)
        qc.barrier()
        if use_ancillas:
            qc.compose(diffuser, diffuser_qubits_anc, inplace=True)
        else:
            qc.compose(diffuser, diffuser_qubits_no_anc, inplace=True)

    qc.barrier()
    qc.measure(d_reg, meas)

    return qc


# =====================================================================
# Simulation
# =====================================================================

def simulate(shots=8192):
    """Run Grover on local simulator."""
    print("=" * 60)
    print("SIMULATION")
    print("=" * 60)

    qc = build_circuit(use_ancillas=True)
    print(f"Circuit: {qc.num_qubits} qubits, depth {qc.depth()}")
    print(f"Ops: {dict(qc.count_ops())}")

    try:
        from qiskit_aer import AerSimulator
        sim = AerSimulator()
        from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
        pm = generate_preset_pass_manager(optimization_level=2, backend=sim)
        qc_t = pm.run(qc)

        ops_t = dict(qc_t.count_ops())
        print(f"Transpiled: depth {qc_t.depth()}, "
              f"CX={ops_t.get('cx', 0)}")

        from qiskit_ibm_runtime import SamplerV2
        sampler = SamplerV2(mode=sim)
        result = sampler.run([qc_t], shots=shots).result()
        counts = result[0].data.result.get_counts()
    except ImportError:
        from qiskit.quantum_info import Statevector
        qc_no_meas = qc.remove_final_measurements(inplace=False)
        sv = Statevector(qc_no_meas)
        probs = sv.probabilities_dict()

        d_probs = {}
        for bitstr, pval in probs.items():
            if pval < 1e-12:
                continue
            d_bits = bitstr[-N_QUBITS:]
            d_val = int(d_bits, 2)
            d_probs[d_val] = d_probs.get(d_val, 0) + pval

        counts = {}
        for d_val, pval in d_probs.items():
            c = int(pval * shots)
            if c > 0:
                counts[format(d_val, f'0{N_QUBITS}b')] = c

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
            tag = " *** SECRET d=17 ***"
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

    # Statistical significance check for hardware runs
    if label.startswith("HARDWARE"):
        uniform_expected = shots / N_STATES
        top_count = sorted_counts[0][1]
        ratio = top_count / uniform_expected
        print(f"\n  Uniform expectation: {uniform_expected:.1f} shots/state")
        print(f"  Top state got: {top_count} ({ratio:.1f}× uniform)")
        if ratio > 1.5:
            print(f"  ✓ Signal detected ({ratio:.1f}× above uniform)")
        else:
            print(f"  ✗ No clear signal (need >1.5× uniform)")


# =====================================================================
# IBM Hardware Submission
# =====================================================================

def submit_to_ibm(shots=4096, token=None):
    """Submit to IBM Quantum hardware (ibm_open_instance only, free-tier only)."""
    print("=" * 60)
    print("IBM HARDWARE SUBMISSION")
    print("=" * 60)

    from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager

    # --- Connect ---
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
        print(f"\n  python {sys.argv[0]} --submit --token YOUR_IBM_TOKEN")
        return None

    # --- SAFETY: Verify free tier ---
    print(f"\n  Verifying instance '{INSTANCE_NAME}' is free-tier...")
    verify_instance_is_free(service, INSTANCE_NAME)

    # --- Get backend ---
    try:
        backend = service.least_busy(min_num_qubits=N_QUBITS + 1)
    except Exception:
        backends = service.backends()
        backend = None
        for b in backends:
            if b.num_qubits >= N_QUBITS + 1:
                backend = b
                break
        if backend is None:
            print(f"  ERROR: No backend found")
            return None

    print(f"\n  Backend: {backend.name}")
    print(f"  Qubits:  {backend.num_qubits}")

    # --- Build and transpile ---
    qc = build_circuit(use_ancillas=True)
    print(f"\n  Raw circuit: {qc.num_qubits}q, depth {qc.depth()}")
    print(f"  Raw ops: {dict(qc.count_ops())}")

    pm = generate_preset_pass_manager(
        backend=backend,
        optimization_level=2
    )
    qc_t = pm.run(qc)

    ops = dict(qc_t.count_ops())
    twoq_types = ['cx', 'ecr', 'cz', 'rzx', 'xx_plus_yy', 'xx_minus_yy']
    twoq_count = sum(ops.get(g, 0) for g in twoq_types)

    print(f"\n  Transpiled for {backend.name}:")
    print(f"    Qubits used: {qc_t.num_qubits}")
    print(f"    Depth:       {qc_t.depth()}")
    print(f"    2Q gates:    {twoq_count} ", end="")
    print(f"(CX={ops.get('cx',0)} ECR={ops.get('ecr',0)} CZ={ops.get('cz',0)})")
    print(f"    All ops:     {ops}")

    if twoq_count > 2000:
        print(f"\n  ⚠ WARNING: {twoq_count} 2Q gates — expect significant noise.")
    elif twoq_count > 500:
        print(f"\n  NOTE: {twoq_count} 2Q gates — moderate noise expected.")
    else:
        print(f"\n  ✓ Low gate count — clean results expected.")

    # --- Submit ---
    print(f"\n  Submitting {shots} shots to {backend.name}...")

    sampler = SamplerV2(mode=backend)
    job = sampler.run([qc_t], shots=shots)

    job_id = job.job_id()
    token_flag = " --token YOUR_TOKEN" if token else ""
    print(f"\n  Job ID: {job_id}")
    print(f"  To retrieve: python {sys.argv[0]} --retrieve {job_id}{token_flag}")

    # --- Wait ---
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
        print(f"\n  Error: {e}")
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
        print(f"  ERROR: {e}")
        print(f"  Try: python {sys.argv[0]} --retrieve {job_id} --token YOUR_TOKEN")
        return None

    job = service.job(job_id)
    status = job.status()
    print(f"Status: {status}")

    if str(status) not in ("DONE", "JobStatus.DONE"):
        print("Job not finished yet.")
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
        description="Type B Z-Sig Grover — p=31 on IBM Quantum"
    )
    parser.add_argument('--submit', action='store_true',
                        help='Submit to IBM hardware (ibm_open_instance)')
    parser.add_argument('--retrieve', type=str, default=None,
                        help='Retrieve results for a job ID')
    parser.add_argument('--token', type=str, default=None,
                        help='IBM Quantum API token')
    parser.add_argument('--shots', type=int, default=4096,
                        help='Number of shots (default: 4096)')

    args = parser.parse_args()

    if args.retrieve:
        retrieve_job(args.retrieve, token=args.token)
    elif args.submit:
        print("Running simulation first to verify...\n")
        simulate(shots=args.shots)
        print("\n")
        submit_to_ibm(shots=args.shots, token=args.token)
    else:
        simulate(shots=args.shots)
        print("\nTo submit to IBM hardware:")
        print(f"  python {sys.argv[0]} --submit --token YOUR_IBM_TOKEN")


if __name__ == "__main__":
    main()
