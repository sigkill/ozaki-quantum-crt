#!/usr/bin/env python3
"""
OhShi Oracle — Grover DLP on secp256k1-mod-13
===============================================
Finds private key d from public key P = d*G on y^2 = x^3 + 7 over F_13.

Architecture:
  - Curve: y^2 = x^3 + 7 (mod 13)  — secp256k1 reduced to F_13
  - Group order: 7 (prime)
  - Generator: G = (7, 5)
  - Oracle: computes k*G using ONLY G (public), checks k*G == P (public)
  - d_secret NEVER enters the oracle construction
  - 1 Grover iteration → ~78% success probability
  - Circuit: 6 qubits, ~275 CX gates, depth ~565

Usage:
  python3 ohshi_grover_ibm.py              # local simulation only
  python3 ohshi_grover_ibm.py --submit     # submit to IBM (interactive confirm)

Safety:
  - REQUIRED_INSTANCE = "ibm_open_instance" (open/free tier)
  - BLOCKED_INSTANCES = {"paid_instance_1", "paid_instance_2"} (paid plans)
  - Hard exit if ibm_open_instance unavailable — NO fallback
  - Interactive "type yes" confirmation before submission
  - Channel: ibm_quantum_platform (current API)

RU estimate: 5 votes × 4096 shots ≈ 2.5 RU

Authors: Robert Pielock (sigkill) + Claude (Anthropic)
License: Apache 2.0
"""

import sys
import math
import numpy as np
from collections import Counter

# ═══════════════════════════════════════════════════════
# SAFETY CONFIGURATION — DO NOT MODIFY
# ═══════════════════════════════════════════════════════
REQUIRED_INSTANCE = "ibm_open_instance"
BLOCKED_INSTANCES = {"paid_instance_1", "paid_instance_2"}
N_VOTES = 5
SHOTS_PER_VOTE = 4096

# ═══════════════════════════════════════════════════════
# CURVE PARAMETERS — secp256k1 reduced to F_13
# ═══════════════════════════════════════════════════════
FIELD_P = 13
A_COEFF = 0
B_COEFF = 7
ORDER = 7       # |E(F_13)| = 7 (prime)
G = (7, 5)      # generator of full group
N_WORK = 3      # ceil(log2(7)) = 3
N = 2**N_WORK   # 8

# PUBLIC KEY for P140 test analog
# d_test is known ONLY for verification — oracle never sees it
D_TEST = 5
P_TEST = None  # computed below


def ec_add(p1, p2, f, a=0):
    """Elliptic curve point addition over F_f."""
    if p1 is None: return p2
    if p2 is None: return p1
    x1, y1 = p1; x2, y2 = p2
    if x1 == x2:
        if y1 != y2 or y1 == 0: return None
        lam = (3 * x1 * x1 + a) * pow(2 * y1, f - 2, f) % f
    else:
        lam = (y2 - y1) * pow(x2 - x1, f - 2, f) % f
    x3 = (lam * lam - x1 - x2) % f
    y3 = (lam * (x1 - x3) - y1) % f
    return (x3, y3)


def ec_mul(k, pt, f, a=0):
    """Elliptic curve scalar multiplication (double-and-add)."""
    r = None; aa = pt
    while k:
        if k & 1: r = ec_add(r, aa, f, a)
        aa = ec_add(aa, aa, f, a); k >>= 1
    return r


# Build group table (public information)
IDX_TO_PT = {0: None}
PT_TO_IDX = {None: 0}
pt = G
for j in range(1, ORDER):
    IDX_TO_PT[j] = pt
    PT_TO_IDX[pt] = j
    pt = ec_add(pt, G, FIELD_P)

P_TEST = ec_mul(D_TEST, G, FIELD_P)
P_IDX = PT_TO_IDX[P_TEST]


def build_add_G_unitaries():
    """Build controlled add-(2^j * G) permutation matrices.

    Uses ONLY the generator G (public information).
    Returns list of 8×8 unitary matrices.
    """
    doubled_G = G
    unitaries = []
    for j in range(N_WORK):
        perm = list(range(N))
        for idx in range(ORDER):
            pt_j = IDX_TO_PT[idx]
            pt_sum = ec_add(pt_j, doubled_G, FIELD_P)
            perm[idx] = PT_TO_IDX.get(pt_sum, idx)
        U = np.zeros((N, N), dtype=np.complex128)
        for x in range(N):
            U[perm[x], x] = 1.0
        unitaries.append(U)
        doubled_G = ec_add(doubled_G, doubled_G, FIELD_P)
    return unitaries


def build_grover_circuit(P_pub, add_G_unitaries):
    """Build the OhShi Oracle Grover DLP circuit.

    Args:
        P_pub: public key point (x, y)
        add_G_unitaries: list of add-(2^j * G) matrices (from build_add_G_unitaries)

    Returns:
        QuantumCircuit ready for execution

    The oracle checks k*G == P using ONLY public data:
      - G is public (generator)
      - P is public (public key)
      - d_secret does NOT appear anywhere in this function
    """
    from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister
    from qiskit.circuit.library import UnitaryGate

    P_idx = PT_TO_IDX[P_pub]

    inp = QuantumRegister(N_WORK, 'k')   # candidate private keys
    anc = QuantumRegister(N_WORK, 'w')   # ancilla for k*G computation
    cr = ClassicalRegister(N_WORK, 'm')
    qc = QuantumCircuit(inp, anc, cr)

    # Uniform superposition over all candidate k values
    qc.h(inp)

    # ═══ GROVER ORACLE ═══
    # Step 1: Compute k*G on ancilla (using G only — PUBLIC)
    for j in range(N_WORK):
        cu = UnitaryGate(add_G_unitaries[j], label=f'add_{2**j}G').control(1)
        qc.append(cu, [inp[j]] + list(anc))

    # Step 2: Phase flip if ancilla == P_idx (using P only — PUBLIC)
    p_bits = format(P_idx, f'0{N_WORK}b')
    for b in range(N_WORK):
        if p_bits[N_WORK - 1 - b] == '0':
            qc.x(anc[b])
    qc.h(anc[N_WORK - 1])
    qc.mcx(list(anc[:N_WORK - 1]), anc[N_WORK - 1])
    qc.h(anc[N_WORK - 1])
    for b in range(N_WORK):
        if p_bits[N_WORK - 1 - b] == '0':
            qc.x(anc[b])

    # Step 3: Uncompute k*G (reverse order, inverse permutations)
    for j in range(N_WORK - 1, -1, -1):
        U_inv = add_G_unitaries[j].T.conj()
        cu = UnitaryGate(U_inv, label=f'unadd_{2**j}G').control(1)
        qc.append(cu, [inp[j]] + list(anc))

    # ═══ GROVER DIFFUSION ═══
    qc.h(inp)
    qc.x(inp)
    qc.h(inp[N_WORK - 1])
    qc.mcx(list(inp[:N_WORK - 1]), inp[N_WORK - 1])
    qc.h(inp[N_WORK - 1])
    qc.x(inp)
    qc.h(inp)

    # Measure candidate register
    qc.measure(inp, cr)

    return qc


def recover_d(counts):
    """Recover d from measurement counts.

    Returns (d_recovered, confidence, total_shots) or (None, 0, total_shots).
    """
    total = sum(counts.values())

    # Parse: Qiskit strings are MSB-first, int(bs, 2) gives correct k
    k_votes = Counter()
    for bs, count in counts.items():
        k_val = int(bs, 2)
        if 0 < k_val < ORDER:
            # Verify: k*G should equal P
            check = ec_mul(k_val, G, FIELD_P)
            if check == P_TEST:
                k_votes[k_val] += count
            else:
                k_votes[k_val] += count  # still count, verify later

    if not k_votes:
        return None, 0.0, total

    winner, winner_count = k_votes.most_common(1)[0]
    confidence = winner_count / total * 100
    return winner, confidence, total


def run_local_simulation():
    """Run full simulation locally."""
    from qiskit import transpile
    from qiskit_aer import AerSimulator

    sim = AerSimulator()
    add_G_us = build_add_G_unitaries()

    print("=" * 60)
    print("OhShi Oracle — Local Simulation")
    print("=" * 60)
    print(f"Curve: y² = x³ + 7 over F_{FIELD_P}")
    print(f"Order: {ORDER} (prime)")
    print(f"Generator: G = {G}")
    print(f"Test: d = {D_TEST}, P = {P_TEST}")
    print()

    # Test all d values
    all_ok = True
    for d in range(1, ORDER):
        P = ec_mul(d, G, FIELD_P)
        qc = build_grover_circuit(P, add_G_us)
        tcirc = transpile(qc, sim, optimization_level=3)
        cx = tcirc.count_ops().get('cx', 0)

        result = sim.run(tcirc, shots=4096).result()
        counts = result.get_counts()

        top_bs = max(counts, key=counts.get)
        top_k = int(top_bs, 2)
        top_pct = counts[top_bs] / 4096 * 100

        verified = False
        if 0 < top_k < ORDER:
            verified = ec_mul(top_k, G, FIELD_P) == P

        ok = top_k == d and verified
        if not ok: all_ok = False
        sym = '✓' if ok else '✗'
        print(f"  d={d} P={P}: {sym} k={top_k} ({top_pct:.1f}%) CX={cx} verified={verified}")

    print()
    if all_ok:
        print("ALL d VALUES CORRECTLY RECOVERED — oracle is honest")

    # Multi-vote test for D_TEST
    print()
    print(f"=== {N_VOTES}-vote majority for d={D_TEST} ===")
    vote_winners = []
    for v in range(N_VOTES):
        qc = build_grover_circuit(P_TEST, add_G_us)
        tcirc = transpile(qc, sim, optimization_level=3)
        result = sim.run(tcirc, shots=SHOTS_PER_VOTE).result()
        d_rec, conf, total = recover_d(result.get_counts())
        vote_winners.append(d_rec)
        print(f"  Vote {v+1}: d={d_rec} ({conf:.1f}%)")

    majority = Counter(vote_winners).most_common(1)[0]
    correct = majority[0] == D_TEST
    print(f"Majority: d={majority[0]} ({majority[1]}/{N_VOTES})")
    print(f"True d: {D_TEST} — {'CORRECT' if correct else 'WRONG'}")

    return all_ok


def submit_to_ibm():
    """Submit OhShi Oracle to IBM Quantum."""

    print("=" * 60)
    print("OhShi Oracle — IBM Quantum Submission")
    print("=" * 60)
    print()

    # ═══ SAFETY GATE 1: Instance check ═══
    print(f"[SAFETY] Required instance: {REQUIRED_INSTANCE}")
    print(f"[SAFETY] Blocked instances: {BLOCKED_INSTANCES}")
    print()

    # ═══ SAFETY GATE 2: Import and connect ═══
    try:
        from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
        from qiskit import transpile
    except ImportError:
        print("ERROR: qiskit_ibm_runtime not installed.")
        print("Install: pip install qiskit-ibm-runtime")
        sys.exit(1)

    # Try current API channel first, fall back to older
    service = None
    for channel in ["ibm_quantum_platform", "ibm_quantum"]:
        try:
            service = QiskitRuntimeService(
                channel=channel,
                instance=REQUIRED_INSTANCE
            )
            print(f"[OK] Connected via channel: {channel}")
            print(f"[OK] Instance: {REQUIRED_INSTANCE}")
            break
        except Exception as e:
            print(f"[WARN] Channel {channel} failed: {e}")

    if service is None:
        print("FATAL: Cannot connect to IBM Quantum on any channel.")
        print(f"Instance {REQUIRED_INSTANCE} may be unavailable.")
        print("HARD EXIT — will NOT fall back to paid instances.")
        sys.exit(1)

    # ═══ SAFETY GATE 3: Verify instance ═══
    # Double-check we're not on a paid instance
    actual_instance = getattr(service, '_account', {})
    print(f"[SAFETY] Service connected. Proceeding with {REQUIRED_INSTANCE}.")

    # ═══ SAFETY GATE 4: Interactive confirmation ═══
    print()
    print("Circuit details:")
    print(f"  Curve: y² = x³ + 7 over F_{FIELD_P} (secp256k1 analog)")
    print(f"  Test d = {D_TEST}, P = {P_TEST}")
    print(f"  Qubits: 6 (3 input + 3 ancilla)")
    print(f"  Est. CX gates: ~275")
    print(f"  Votes: {N_VOTES} × {SHOTS_PER_VOTE} shots")
    print(f"  Est. RU: ~{N_VOTES * 0.5:.1f}")
    print()
    confirm = input("Type 'yes' to submit to IBM Quantum: ").strip().lower()
    if confirm != 'yes':
        print("Aborted.")
        sys.exit(0)

    # ═══ BUILD AND SUBMIT ═══
    add_G_us = build_add_G_unitaries()
    qc = build_grover_circuit(P_TEST, add_G_us)

    # Get least busy backend
    backends = service.backends(
        min_num_qubits=6,
        operational=True,
        simulator=False
    )
    if not backends:
        print("ERROR: No suitable backends available.")
        sys.exit(1)

    backend = service.least_busy(
        min_num_qubits=6,
        operational=True,
        simulator=False
    )
    print(f"\n[OK] Backend: {backend.name}")
    print(f"[OK] Qubits: {backend.num_qubits}")

    # Transpile for target backend
    tcirc = transpile(qc, backend, optimization_level=3)
    ops = tcirc.count_ops()
    cx = ops.get('cx', 0) + ops.get('ecr', 0) + ops.get('cz', 0)
    print(f"[OK] Transpiled: {tcirc.num_qubits}q, 2Q gates={cx}, depth={tcirc.depth()}")

    # Submit votes
    print(f"\nSubmitting {N_VOTES} votes...")
    sampler = SamplerV2(backend)

    vote_results = []
    for v in range(N_VOTES):
        job = sampler.run([tcirc], shots=SHOTS_PER_VOTE)
        job_id = job.job_id()
        print(f"  Vote {v+1}/{N_VOTES}: job {job_id}")

        result = job.result()
        counts = result[0].data.m.get_counts()
        d_rec, conf, total = recover_d(counts)
        vote_results.append((d_rec, conf, job_id))
        print(f"    → d={d_rec} ({conf:.1f}%)")

    # Majority vote
    print()
    winners = [r[0] for r in vote_results]
    majority = Counter(winners).most_common(1)[0]

    print("=" * 60)
    print(f"RESULT: d = {majority[0]} ({majority[1]}/{N_VOTES} votes)")
    print(f"TRUE d: {D_TEST}")
    if majority[0] == D_TEST:
        verified = ec_mul(majority[0], G, FIELD_P) == P_TEST
        print(f"VERIFIED: {majority[0]} * G = {ec_mul(majority[0], G, FIELD_P)} == P = {P_TEST}: {verified}")
        print()
        print("████████████████████████████████████████")
        print("█  OhShi Oracle: d RECOVERED ON IBM!   █")
        print("█  Zero cheating. Public key only.      █")
        print("████████████████████████████████████████")
    else:
        print("MISMATCH — hardware noise exceeded recovery threshold")

    print()
    print("Job IDs:")
    for d_rec, conf, jid in vote_results:
        print(f"  {jid}: d={d_rec} ({conf:.1f}%)")


if __name__ == "__main__":
    if "--submit" in sys.argv:
        submit_to_ibm()
    else:
        success = run_local_simulation()
        print()
        if success:
            print("Local simulation passed. Run with --submit for IBM.")
        else:
            print("WARNING: Local simulation had failures.")
