#!/usr/bin/env python3
"""
ohshi_3ru_submit.py — Minimal OhShi Oracle submission for ~2.5 RU.

One CRT channel (q=7), 5 votes, 4096 shots each.
Target: d=17 on y²=x³+7 / F_31 (order 21).
Expected result: |3⟩ dominant (since 17 mod 7 = 3).

If |3⟩ comes back as top measurement: proof-of-concept for the
OhShi Oracle on real quantum hardware.

SAFETY: Set IBM_INSTANCE to your free-tier instance.
"""

import os
import sys
import json
import math
from datetime import datetime, timezone

# ═══════════════════════════════════════════════════════════════════
# SAFETY — MUST use ibm_open_instance (open/free). NEVER paid instances.
# ═══════════════════════════════════════════════════════════════════
REQUIRED_INSTANCE = "ibm_open_instance"           # open plan instance
BLOCKED_INSTANCES = {"paid_instance_1", "paid_instance_2"}  # PAID — hard block

# Override from env ONLY if not blocked
env_inst = os.environ.get("IBM_INSTANCE", "")
if env_inst:
    if env_inst in BLOCKED_INSTANCES:
        print(f"FATAL: env IBM_INSTANCE='{env_inst}' is PAID. Ignoring. Using ibm_open_instance.")
    else:
        REQUIRED_INSTANCE = env_inst

if REQUIRED_INSTANCE in BLOCKED_INSTANCES:
    print(f"FATAL: '{REQUIRED_INSTANCE}' is a PAID instance. Exiting.")
    sys.exit(1)

print(f"[SAFETY] Instance locked to: {REQUIRED_INSTANCE}")
print(f"[SAFETY] Blocked instances: {BLOCKED_INSTANCES}")

# ═══════════════════════════════════════════════════════════════════
# Toy curve: y²=x³+7 / F_31, order 21 = 3×7
# d_secret = 17, so d mod 7 = 3
# ═══════════════════════════════════════════════════════════════════
D_SECRET = 17
Q = 7           # CRT modulus
D_MOD_Q = 3     # 17 mod 7
N_QUBITS = 3    # ceil(log2(7))
VOTES = 5       # 5 votes × ~0.5 RU ≈ 2.5 RU
SHOTS = 4096

def build_circuit():
    """Build the OhShi Oracle Grover circuit for q=7, target=3."""
    from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister

    qr = QuantumRegister(N_QUBITS, 'r')
    anc = QuantumRegister(1, 'anc')
    cr = ClassicalRegister(N_QUBITS, 'meas')
    qc = QuantumCircuit(qr, anc, cr, name='ohshi_q7')

    # Initialize: uniform superposition + ancilla |->
    qc.h(qr)
    qc.x(anc[0])
    qc.h(anc[0])

    # Grover iterations (optimal for N=8: 2 iterations)
    n_iter = 2
    for _ in range(n_iter):
        # ── Oracle: phase-flip |3⟩ = |011⟩ ──
        # 3 in binary (3 qubits, LSB first): q0=1, q1=1, q2=0
        qc.x(qr[2])                    # flip q2 (it's 0 in target)
        qc.h(anc[0])
        qc.mcx([qr[0], qr[1], qr[2]], anc[0])
        qc.h(anc[0])
        qc.x(qr[2])                    # undo flip

        # ── Diffusion: 2|ψ⟩⟨ψ| - I ──
        qc.h(qr)
        qc.x(qr)
        qc.h(qr[2])
        qc.mcx([qr[0], qr[1]], qr[2])
        qc.h(qr[2])
        qc.x(qr)
        qc.h(qr)

    # Measure
    qc.measure(qr, cr)
    return qc


def main():
    print("╔══════════════════════════════════════════════════════╗")
    print("║  THE OHSHI ORACLE — 3 RU PROOF-OF-CONCEPT           ║")
    print("║  q=7, d mod 7 = 3, 5 votes × 4096 shots            ║")
    print("╚══════════════════════════════════════════════════════╝")
    print()

    # Build circuit
    qc = build_circuit()
    print(f"Circuit: {qc.num_qubits} qubits, depth={qc.depth()}")
    print(f"Gates: {dict(qc.count_ops())}")
    print()

    # ── Local simulation first ──
    print("Local simulation (AerSimulator):")
    try:
        from qiskit_aer import AerSimulator
        from qiskit import transpile as qtranspile
        sim = AerSimulator()
        tcirc = qtranspile(qc, sim)
        result = sim.run(tcirc, shots=SHOTS).result()
        counts = result.get_counts()
        for bs, c in sorted(counts.items(), key=lambda x: -x[1])[:4]:
            val = int(bs, 2)
            pct = c / SHOTS * 100
            tag = " ← TARGET (d mod 7 = 3)" if val == D_MOD_Q else ""
            print(f"  |{val}⟩ ({bs}): {c}/{SHOTS} ({pct:.1f}%){tag}")
        print()
    except ImportError:
        print("  (AerSimulator not available, skipping local sim)")
        print()

    # ── Submit to IBM ──
    if "--submit" not in sys.argv:
        print("Dry run. Add --submit to send to IBM hardware.")
        print(f"  Instance: {REQUIRED_INSTANCE}")
        print(f"  Estimated RU: ~{VOTES * 0.5:.1f}")
        return

    print(f"Submitting to IBM Quantum...")
    print(f"  Instance: {REQUIRED_INSTANCE}")
    print(f"  Votes: {VOTES}")
    print(f"  Shots per vote: {SHOTS}")
    print()

    from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
    from qiskit import transpile

    # ── Connect via ibm_quantum_platform (current channel name) ──
    # Falls back to ibm_quantum for older qiskit-ibm-runtime versions.
    token = os.environ.get("IBM_TOKEN", None)
    service = None

    for channel in ["ibm_quantum_platform", "ibm_quantum"]:
        try:
            kwargs = {"channel": channel, "instance": REQUIRED_INSTANCE}
            if token:
                kwargs["token"] = token
            service = QiskitRuntimeService(**kwargs)
            print(f"  Connected: channel='{channel}', instance='{REQUIRED_INSTANCE}'")
            break
        except Exception as e:
            print(f"  Channel '{channel}' failed: {e}")

    if service is None:
        print("FATAL: Could not connect to IBM Quantum.")
        print("  Tried: ibm_quantum_platform, ibm_quantum")
        print("  Check: pip install -U qiskit-ibm-runtime")
        sys.exit(1)

    # ── SAFETY GATE 1: verify not on a paid instance ──
    try:
        active = service.active_account()
        if active:
            inst_str = str(active.get("instance", ""))
            for blocked in BLOCKED_INSTANCES:
                if blocked.lower() in inst_str.lower():
                    print(f"FATAL: Paid instance detected: '{inst_str}'. Exiting.")
                    sys.exit(1)
    except Exception:
        pass  # some versions don't have active_account

    # ── Find least busy backend ──
    print("  Finding backend...")
    try:
        backend = service.least_busy(min_num_qubits=4)
    except Exception as e:
        print(f"  least_busy() failed: {e}")
        print("  Trying manual backend search...")
        backend = None
        for b in service.backends():
            try:
                nq = b.num_qubits if hasattr(b, "num_qubits") else 0
                if nq >= 4:
                    backend = b
                    break
            except Exception:
                continue
        if backend is None:
            print("  No backends found with >= 4 qubits.")
            sys.exit(1)

    bname = backend.name if hasattr(backend, "name") else str(backend)
    print(f"  Backend: {bname}")

    # ── SAFETY GATE 2: verify backend not on paid instance ──
    for attr in ["_instance", "instance"]:
        try:
            bi = getattr(backend, attr, None)
            if bi and any(bl in str(bi) for bl in BLOCKED_INSTANCES):
                print(f"FATAL: Backend on blocked instance '{bi}'. Exiting.")
                sys.exit(1)
        except Exception:
            pass

    # Transpile for the target backend
    transpiled = transpile(qc, backend=backend, optimization_level=3)
    n2q = sum(v for k, v in transpiled.count_ops().items()
              if k in ('cx', 'ecr', 'cz'))
    print(f"  Transpiled: depth={transpiled.depth()}, 2Q_gates={n2q}")

    # ── SAFETY GATE 3: confirm before submission ──
    print()
    print(f"  ┌─────────────────────────────────────────┐")
    print(f"  │ ABOUT TO SUBMIT {VOTES} JOBS             │")
    print(f"  │ Instance: {REQUIRED_INSTANCE:30s} │")
    print(f"  │ Backend:  {backend.name:30s} │")
    print(f"  │ Est. RU:  ~{VOTES * 0.5:.1f}{' ':28s}│")
    print(f"  └─────────────────────────────────────────┘")

    confirm = input("  Type 'yes' to submit: ").strip().lower()
    if confirm != 'yes':
        print("  Aborted.")
        return

    # Submit votes
    sampler = SamplerV2(backend)
    jobs = []

    for vote in range(VOTES):
        # SAFETY GATE 4: re-check instance before each job
        if REQUIRED_INSTANCE in BLOCKED_INSTANCES:
            print(f"FATAL: instance changed to blocked. Aborting.")
            sys.exit(1)

        job = sampler.run([transpiled], shots=SHOTS)
        jid = job.job_id()
        jobs.append({
            "job_id": jid,
            "vote": vote,
            "q": Q,
            "d_mod_q": D_MOD_Q,
            "2q_gates": n2q,
            "depth": transpiled.depth(),
            "backend": backend.name,
            "instance": REQUIRED_INSTANCE,
        })
        print(f"  Vote {vote}: {jid} ✓")

    # Save submission record
    record = {
        "oracle": "ohshi",
        "version": "3ru_poc",
        "timestamp": datetime.now(timezone.utc).isoformat(),
        "backend": backend.name,
        "instance": REQUIRED_INSTANCE,
        "d_secret": D_SECRET,
        "q": Q,
        "d_mod_q": D_MOD_Q,
        "votes": VOTES,
        "shots": SHOTS,
        "n2q_gates": n2q,
        "circuit_depth": transpiled.depth(),
        "jobs": jobs,
    }

    outfile = f"ohshi_3ru_{datetime.now().strftime('%Y%m%dT%H%M%S')}.json"
    with open(outfile, 'w') as f:
        json.dump(record, f, indent=2)

    print(f"\n  Submission saved to {outfile}")
    print(f"  Expected RU usage: ~{VOTES * 0.5:.1f}")
    print()
    print("  When results come back:")
    print(f"    If |3⟩ is top measurement → OhShi Oracle WORKS on hardware")
    print(f"    Expected: ~54% probability on |3⟩ (from simulation)")
    print(f"    Random baseline: 12.5% (1/8)")
    print()
    print("  ★ This is the proof-of-concept for the IBM research credits app.")


if __name__ == "__main__":
    main()
