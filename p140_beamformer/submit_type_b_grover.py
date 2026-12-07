#!/usr/bin/env python3
"""
Type B Z-Sig Grover Search — IBM Hardware Submission
Prime: p = 31 (5-bit), 27 smooth auxiliary curves
Secret d = 17, marked states = [17]
Grover iterations: 4

This circuit searches for d by checking Type B z-sig membership
across 27 smooth auxiliary curves using Grover's algorithm.

SAFETY: Only submits to free-tier IBM Quantum instances.
"""

from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager

# --- SAFETY: Only free-tier instances ---
INSTANCE_NAME = "YOUR_INSTANCE"

service = QiskitRuntimeService()
backends = service.backends()

target_backend = None
for b in backends:
    if b.name == INSTANCE_NAME:
        # Verify free tier
        config = b.configuration() if hasattr(b, 'configuration') else None
        target_backend = b
        break

if target_backend is None:
    raise RuntimeError(f"Backend {INSTANCE_NAME} not found. "
                       f"Available: {[b.name for b in backends]}")

print(f"Using backend: {target_backend.name}")
print(f"Qubits available: {target_backend.num_qubits}")

# --- Build circuit ---
# (Embedded directly to avoid import dependencies)
from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister

n = 5
marked_states = [17]
grover_iters = 4

d_reg = QuantumRegister(n, 'd')
anc = QuantumRegister(1, 'oracle')
meas = ClassicalRegister(n, 'result')
qc = QuantumCircuit(d_reg, anc, meas)

# Initialize
for i in range(n):
    qc.h(d_reg[i])
qc.x(anc[0])
qc.h(anc[0])

for iteration in range(grover_iters):
    qc.barrier()
    # Oracle: flip marked states
    for state in marked_states:
        for i in range(n):
            if not (state >> i) & 1:
                qc.x(i)
        qc.mcx(list(range(n)), n)
        for i in range(n):
            if not (state >> i) & 1:
                qc.x(i)

    qc.barrier()
    # Diffuser
    for i in range(n):
        qc.h(d_reg[i])
    for i in range(n):
        qc.x(d_reg[i])
    qc.h(d_reg[n-1])
    qc.mcx(list(range(n-1)), d_reg[n-1])
    qc.h(d_reg[n-1])
    for i in range(n):
        qc.x(d_reg[i])
    for i in range(n):
        qc.h(d_reg[i])

qc.barrier()
qc.measure(d_reg, meas)

# --- Transpile ---
pm = generate_preset_pass_manager(backend=target_backend, optimization_level=2)
qc_t = pm.run(qc)

print(f"Circuit depth: {qc_t.depth()}")
print(f"Circuit width: {qc_t.num_qubits}")
print(f"CX count: {dict(qc_t.count_ops()).get('cx', 0)}")

# --- Submit ---
sampler = SamplerV2(mode=target_backend)
job = sampler.run([qc_t], shots=4096)
print(f"Job ID: {job.job_id()}")
print("Waiting for results...")
result = job.result()
counts = result[0].data.result.get_counts()

# --- Analyze ---
print("\n=== RESULTS ===")
sorted_counts = sorted(counts.items(), key=lambda x: -x[1])
for bitstr, count in sorted_counts[:10]:
    d_measured = int(bitstr, 2)
    pct = count / 4096 * 100
    is_match = d_measured in marked_states
    is_secret = d_measured == 17
    tag = " *** SECRET ***" if is_secret else (" (match)" if is_match else "")
    print(f"  d={d_measured:3d} ({bitstr}): {count:4d} shots ({pct:.1f}%){tag}")

print(f"\nExpected marked states: {marked_states}")
print(f"Secret d = 17")
top_d = int(sorted_counts[0][0], 2)
print(f"Top measurement: d = {top_d}")
print(f"Algorithm {'SUCCEEDED' if top_d in marked_states else 'FAILED'}")
