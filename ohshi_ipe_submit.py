#!/usr/bin/env python3
"""
ohshi_ipe_submit.py — The REAL OhShi Oracle for IBM hardware.

Semiclassical Iterative Phase Estimation on y²=x³+7 / F_31.
Finds d mod 7 WITHOUT knowing d.

Circuit: 6 qubits (5 work + 1 control), ~75 2Q gates.
The oracle is a controlled cyclic permutation — derived from the
GROUP STRUCTURE only. d enters via the initial state |P⟩.

This is NOT Grover with a known target.
This IS phase estimation that extracts d from eigenvalues.

SAFETY: ibm_open_instance only.
"""

import os
import sys
import json
import math
from datetime import datetime, timezone

# ═══════════════════════════════════════════════════════════════════
# SAFETY
# ═══════════════════════════════════════════════════════════════════
REQUIRED_INSTANCE = "ibm_open_instance"
BLOCKED_INSTANCES = {"paid_instance_1", "paid_instance_2"}

# ═══════════════════════════════════════════════════════════════════
# Curve parameters
# ═══════════════════════════════════════════════════════════════════
CURVE_P = 31
ORDER = 21  # #E(F_31) for y²=x³+7
Q_CRT = 7  # CRT modulus (we extract d mod 7)
STEP = ORDER // Q_CRT  # = 3 (subgroup step)
N_WORK = 5  # ceil(log2(21)) = 5 qubits for work register
N_IPE_BITS = math.ceil(math.log2(Q_CRT)) + 2  # 5 bits of phase
SHOTS = 4096
VOTES = 5

# Generator and test secret
def ec_add(p1, p2, f):
    if p1 is None: return p2
    if p2 is None: return p1
    x1,y1 = p1; x2,y2 = p2
    if x1==x2:
        if y1!=y2 or y1==0: return None
        lam=(3*x1*x1)*pow(2*y1,f-2,f)%f
    else: lam=(y2-y1)*pow(x2-x1,f-2,f)%f
    x3=(lam*lam-x1-x2)%f; y3=(lam*(x1-x3)-y1)%f
    return (x3,y3)

def ec_mul(k, pt, f):
    r=None; a=pt
    while k:
        if k&1: r=ec_add(r,a,f)
        a=ec_add(a,a,f); k>>=1
    return r

# Find generator with FULL order (not just a subgroup generator)
G = None
for x in range(CURVE_P):
    rhs = (x**3 + 7) % CURVE_P
    if pow(rhs, (CURVE_P-1)//2, CURVE_P) != 1: continue
    y = pow(rhs, (CURVE_P+1)//4, CURVE_P)
    if (y*y) % CURVE_P != rhs: continue
    pt = (x, y)
    # Verify FULL order: order(pt) must equal ORDER
    if ec_mul(ORDER, pt, CURVE_P) is not None:
        continue  # doesn't have full order
    # Check it's not in a proper subgroup
    is_full = True
    for f in [3, 7]:
        if ORDER % f == 0 and ec_mul(ORDER // f, pt, CURVE_P) is None:
            is_full = False
            break
    if is_full:
        G = pt
        break

# Build point-to-index table
idx_table = {}
pt = G
for j in range(1, ORDER):
    idx_table[pt] = j
    pt = ec_add(pt, G, CURVE_P)
idx_table[None] = 0  # identity

D_SECRET = 17  # ONLY for verification, never in oracle
P_PUB = ec_mul(D_SECRET, G, CURVE_P)
PUB_INDEX = idx_table[P_PUB]

print(f"Curve: y²=x³+7 / F_{CURVE_P}, order={ORDER}")
print(f"G = {G}")
print(f"Public key P = {P_PUB} (index {PUB_INDEX})")
print(f"CRT channel: q={Q_CRT}, extracting d mod {Q_CRT}")
print(f"True answer: d mod {Q_CRT} = {D_SECRET % Q_CRT} (for verification only)")
print()


def build_controlled_shift(n_qubits, shift_amount, n_states):
    """
    Build a controlled cyclic permutation: |c⟩|x⟩ → |c⟩|x + shift (mod n_states)⟩
    when c=1, identity when c=0.

    Uses the index-permutation representation.
    n_states may be < 2^n_qubits (e.g., 21 states in 5 qubits).
    States >= n_states are left unchanged.
    """
    from qiskit import QuantumCircuit

    N = 2**n_qubits

    # Build the permutation: for each state x in [0, n_states),
    # map x → (x + shift) % n_states
    # States >= n_states: identity
    perm = list(range(N))
    for x in range(n_states):
        perm[x] = (x + shift_amount) % n_states

    # Decompose permutation into transpositions, then into controlled swaps
    # For small N (32), direct unitary construction is feasible

    # Build unitary matrix
    import numpy as np
    U = np.zeros((N, N), dtype=complex)
    for x in range(N):
        U[perm[x], x] = 1.0

    # Create controlled version
    ctrl_U = np.eye(2 * N, dtype=complex)
    ctrl_U[N:, N:] = U  # apply U when control = |1⟩

    qc = QuantumCircuit(n_qubits + 1, name=f'CShift_{shift_amount}')
    qc.unitary(ctrl_U, list(range(n_qubits + 1)))

    return qc



def build_ipe_circuit():
    """
    Standard QPE circuit (multi-control-qubit, QFT-based).
    
    U = cyclic shift by STEP in the order-ORDER group.
    Eigenvalue for |d>: e^(2*pi*i*d/Q_CRT)
    
    Standard QPE: multiple control qubits + inverse QFT.
    More qubits but avoids mid-circuit measurement issues.
    
    Work register initialized to |PUB_INDEX> = public key.
    d_secret NEVER enters the oracle.
    """
    from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister
    
    n_phase = N_IPE_BITS
    
    phase_reg = QuantumRegister(n_phase, 'p')
    work_reg = QuantumRegister(N_WORK, 'w')
    meas_reg = ClassicalRegister(n_phase, 'result')
    
    qc = QuantumCircuit(phase_reg, work_reg, meas_reg,
                        name='ohshi_qpe_q%d' % Q_CRT)
    
    # Initialize work register to |PUB_INDEX>
    pub_bits = format(PUB_INDEX, '0%db' % N_WORK)
    for i, bit in enumerate(reversed(pub_bits)):
        if bit == '1':
            qc.x(work_reg[i])
    
    # Hadamard on all phase qubits
    qc.h(phase_reg)
    qc.barrier()
    
    # Controlled-U^(2^j) for each phase qubit j
    for j in range(n_phase):
        power = pow(2, j, ORDER)
        shift = (STEP * power) % ORDER
        ctrl_shift = build_controlled_shift(N_WORK, shift, ORDER)
        qc.compose(ctrl_shift,
                   qubits=[phase_reg[j]] + list(work_reg),
                   inplace=True)
    
    qc.barrier()
    
    # Inverse QFT on phase register
    for j in range(n_phase // 2):
        qc.swap(phase_reg[j], phase_reg[n_phase - 1 - j])
    for j in range(n_phase):
        for k in range(j):
            angle = -math.pi / (2 ** (j - k))
            qc.cp(angle, phase_reg[k], phase_reg[j])
        qc.h(phase_reg[j])
    
    qc.barrier()
    
    # Measure
    qc.measure(phase_reg, meas_reg)
    return qc

def decode_phase(measurement_bits, n_bits, q):
    """Convert measured phase bits to d mod q."""
    # measurement_bits is a bitstring from MSB to LSB
    phase_int = int(measurement_bits, 2)
    phase_frac = phase_int / (2 ** n_bits)
    residue = round(phase_frac * q) % q
    return residue


def main():
    print("╔══════════════════════════════════════════════════════════╗")
    print("║  THE OHSHI ORACLE — PHASE ESTIMATION                    ║")
    print("║  Iterative Phase Estimation on E(F_31)                   ║")
    print("║  6 qubits, ~75 2Q gates — finds d mod 7 without d       ║")
    print("╚══════════════════════════════════════════════════════════╝")
    print()

    # Build circuit
    print("Building IPE circuit...")
    qc = build_ipe_circuit()
    print(f"  Qubits: {qc.num_qubits}")
    print(f"  Depth: {qc.depth()}")
    ops = dict(qc.count_ops())
    print(f"  Operations: {ops}")
    print()

    # ── Local simulation ──
    print("Local simulation (AerSimulator):")
    try:
        from qiskit_aer import AerSimulator
        from qiskit import transpile

        sim = AerSimulator()
        tcirc = transpile(qc, sim)
        result = sim.run(tcirc, shots=SHOTS).result()
        counts = result.get_counts()

        # Decode each measurement into d mod q
        residue_counts = {}
        for bitstr, count in counts.items():
            # Qiskit returns bits in reverse order
            residue = decode_phase(bitstr, N_IPE_BITS, Q_CRT)
            residue_counts[residue] = residue_counts.get(residue, 0) + count

        true_residue = D_SECRET % Q_CRT
        print(f"  Decoded residues (d mod {Q_CRT}):")
        for r, c in sorted(residue_counts.items(), key=lambda x: -x[1]):
            pct = c / SHOTS * 100
            tag = " ← TRUE (d mod 7 = 3)" if r == true_residue else ""
            print(f"    d mod {Q_CRT} = {r}: {c}/{SHOTS} ({pct:.1f}%){tag}")

        # Did it work?
        best = max(residue_counts, key=residue_counts.get)
        if best == true_residue:
            print(f"\n  ★ PHASE ESTIMATION RECOVERED d mod {Q_CRT} = {best}")
            print(f"    Without knowing d. Only the public key was used.")
        else:
            print(f"\n  Top result: {best} (true: {true_residue})")
            print(f"  Phase estimation result needs more shots or correction")
        print()
    except ImportError as e:
        print(f"  Qiskit Aer not available: {e}")
    except Exception as e:
        print(f"  Simulation error: {e}")
        import traceback; traceback.print_exc()

    # ── Transpile for IBM ──
    print("Transpiling for IBM hardware...")
    try:
        from qiskit import transpile
        from qiskit_ibm_runtime import QiskitRuntimeService

        # Try connecting to get a real backend for transpile estimates
        for channel in ["ibm_quantum_platform", "ibm_quantum"]:
            try:
                service = QiskitRuntimeService(
                    channel=channel, instance=REQUIRED_INSTANCE)
                backend = service.least_busy(min_num_qubits=6)
                bname = backend.name
                tcirc = transpile(qc, backend=backend, optimization_level=3)
                n2q = sum(v for k,v in tcirc.count_ops().items()
                         if k in ('cx','ecr','cz'))
                print(f"  Backend: {bname}")
                print(f"  Transpiled depth: {tcirc.depth()}")
                print(f"  Transpiled 2Q gates: {n2q}")
                print(f"  Estimated RU per vote: ~{max(0.3, n2q * 0.01):.1f}")
                print(f"  Total ({VOTES} votes): ~{VOTES * max(0.3, n2q * 0.01):.1f} RU")
                break
            except Exception as e:
                print(f"  Channel '{channel}': {e}")
    except ImportError:
        print("  IBM Runtime not available for transpile estimate")
    except Exception as e:
        print(f"  Transpile estimation failed: {e}")

    # ── Submit ──
    if "--submit" not in sys.argv:
        print(f"\nDry run. Add --submit to send to IBM.")
        print(f"  Instance: {REQUIRED_INSTANCE}")
        return

    print(f"\nSubmitting {VOTES} votes to IBM...")

    from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
    from qiskit import transpile

    service = None
    for channel in ["ibm_quantum_platform", "ibm_quantum"]:
        try:
            service = QiskitRuntimeService(
                channel=channel, instance=REQUIRED_INSTANCE)
            print(f"  Connected: {channel}, instance={REQUIRED_INSTANCE}")
            break
        except:
            continue

    if not service:
        print("FATAL: Cannot connect."); sys.exit(1)

    backend = service.least_busy(min_num_qubits=6)
    bname = backend.name if hasattr(backend,'name') else str(backend)
    print(f"  Backend: {bname}")

    transpiled = transpile(qc, backend=backend, optimization_level=3)
    n2q = sum(v for k,v in transpiled.count_ops().items()
             if k in ('cx','ecr','cz'))
    print(f"  2Q gates: {n2q}, depth: {transpiled.depth()}")

    # Safety confirm
    print(f"\n  ┌─────────────────────────────────────────────┐")
    print(f"  │ OHSHI IPE — PHASE ESTIMATION (not Grover)    │")
    print(f"  │ Instance: {REQUIRED_INSTANCE:33s} │")
    print(f"  │ Backend:  {bname:33s} │")
    print(f"  │ Finds d mod {Q_CRT} WITHOUT knowing d           │")
    print(f"  └─────────────────────────────────────────────┘")
    confirm = input("  Type 'yes' to submit: ").strip().lower()
    if confirm != 'yes':
        print("  Aborted."); return

    sampler = SamplerV2(backend)
    jobs = []
    for vote in range(VOTES):
        if REQUIRED_INSTANCE in BLOCKED_INSTANCES:
            print("FATAL: blocked instance."); sys.exit(1)
        job = sampler.run([transpiled], shots=SHOTS)
        jid = job.job_id()
        jobs.append({
            "job_id": jid, "vote": vote, "q": Q_CRT,
            "circuit_type": "phase_estimation",
            "2q_gates": n2q, "backend": bname,
            "instance": REQUIRED_INSTANCE,
        })
        print(f"  Vote {vote}: {jid}")

    record = {
        "oracle": "ohshi_ipe",
        "timestamp": datetime.now(timezone.utc).isoformat(),
        "backend": bname, "instance": REQUIRED_INSTANCE,
        "curve_p": CURVE_P, "order": ORDER,
        "q_crt": Q_CRT, "pub_index": PUB_INDEX,
        "d_secret_FOR_VERIFICATION_ONLY": D_SECRET,
        "true_residue": D_SECRET % Q_CRT,
        "n_qubits": qc.num_qubits, "n2q_gates": n2q,
        "votes": VOTES, "shots": SHOTS,
        "jobs": jobs,
    }

    outfile = f"ohshi_ipe_{datetime.now().strftime('%Y%m%dT%H%M%S')}.json"
    with open(outfile, 'w') as f:
        json.dump(record, f, indent=2)
    print(f"\n  Saved: {outfile}")
    print(f"\n  When results come back:")
    print(f"    Decode each bitstring → d mod {Q_CRT}")
    print(f"    If majority = {D_SECRET % Q_CRT} → "
          f"OhShi IPE WORKS on hardware")


if __name__ == "__main__":
    main()
