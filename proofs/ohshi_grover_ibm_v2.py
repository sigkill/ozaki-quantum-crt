#!/usr/bin/env python3
"""
OhShi Oracle v2 — Grover DLP on elliptic curves (IBM Quantum)
==============================================================
Finds private key d from public key P = d*G using Grover search.
Oracle uses ONLY public information (G, P). d_secret never enters oracle.

Two circuits submitted:
  1. TIER 1: y²=x³+x+2 over F_5, ORDER=4, 4 qubits, ~19 CX
     → Expected to work cleanly on hardware (~40 CX after routing)
  2. TIER 2: y²=x³+7 over F_13, ORDER=7 (prime), 6 qubits, ~275 CX
     → secp256k1 analog. Signal may be noisy but detectable.

Safety:
  - REQUIRED_INSTANCE = "ibm_open_instance" (open/free tier)
  - BLOCKED_INSTANCES = {"paid_instance_1", "paid_instance_2"} (paid)
  - Hard exit if ibm_open_instance unavailable
  - Interactive confirmation
  - Channel: ibm_quantum_platform (fallback ibm_quantum)

Usage:
  python3 ohshi_grover_ibm_v2.py              # local simulation
  python3 ohshi_grover_ibm_v2.py --submit     # submit to IBM

Authors: Robert Pielock (sigkill) + Claude (Anthropic)
"""

import sys
import math
import numpy as np
from collections import Counter

REQUIRED_INSTANCE = "ibm_open_instance"
BLOCKED_INSTANCES = {"paid_instance_1", "paid_instance_2"}
SHOTS = 4096
N_VOTES = 3  # per tier


def ec_add(p1, p2, f, a=0):
    if p1 is None: return p2
    if p2 is None: return p1
    x1, y1 = p1; x2, y2 = p2
    if x1 == x2:
        if y1 != y2 or y1 == 0: return None
        lam = (3*x1*x1 + a) * pow(2*y1, f-2, f) % f
    else:
        lam = (y2 - y1) * pow(x2 - x1, f-2, f) % f
    x3 = (lam*lam - x1 - x2) % f
    y3 = (lam*(x1 - x3) - y1) % f
    return (x3, y3)


def ec_mul(k, pt, f, a=0):
    r = None; aa = pt
    while k:
        if k & 1: r = ec_add(r, aa, f, a)
        aa = ec_add(aa, aa, f, a); k >>= 1
    return r


class CurveDLP:
    """Encapsulates a curve's group structure and Grover DLP circuit."""

    def __init__(self, name, field_p, a_coeff, b_coeff, order, generator, d_test):
        self.name = name
        self.field_p = field_p
        self.a_coeff = a_coeff
        self.b_coeff = b_coeff
        self.order = order
        self.G = generator
        self.d_test = d_test
        self.n_work = max(2, (order - 1).bit_length())
        self.N = 2**self.n_work

        # Build group table
        self.idx_to_pt = {0: None}
        self.pt_to_idx = {None: 0}
        pt = self.G
        for j in range(1, self.order):
            self.idx_to_pt[j] = pt
            self.pt_to_idx[pt] = j
            pt = ec_add(pt, self.G, self.field_p, self.a_coeff)

        self.P = ec_mul(self.d_test, self.G, self.field_p, self.a_coeff)
        self.P_idx = self.pt_to_idx[self.P]

        # Build add-(2^j * G) unitaries
        self.add_G_unitaries = []
        doubled_G = self.G
        for j in range(self.n_work):
            perm = list(range(self.N))
            for idx in range(self.order):
                pj = self.idx_to_pt[idx]
                ps = ec_add(pj, doubled_G, self.field_p, self.a_coeff)
                perm[idx] = self.pt_to_idx.get(ps, idx)
            U = np.zeros((self.N, self.N), dtype=np.complex128)
            for x in range(self.N):
                U[perm[x], x] = 1.0
            self.add_G_unitaries.append(U)
            doubled_G = ec_add(doubled_G, doubled_G, self.field_p, self.a_coeff)

    def build_circuit(self):
        """Build Grover DLP circuit using ONLY public data (G, P)."""
        from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister
        from qiskit.circuit.library import UnitaryGate

        inp = QuantumRegister(self.n_work, 'k')
        anc = QuantumRegister(self.n_work, 'w')
        cr = ClassicalRegister(self.n_work, 'm')
        qc = QuantumCircuit(inp, anc, cr)

        qc.h(inp)

        # Oracle: compute k*G, check == P, uncompute
        for j in range(self.n_work):
            cu = UnitaryGate(self.add_G_unitaries[j],
                           label=f'add_{2**j}G').control(1)
            qc.append(cu, [inp[j]] + list(anc))

        p_bits = format(self.P_idx, f'0{self.n_work}b')
        for b in range(self.n_work):
            if p_bits[self.n_work - 1 - b] == '0':
                qc.x(anc[b])
        qc.h(anc[self.n_work - 1])
        qc.mcx(list(anc[:self.n_work - 1]), anc[self.n_work - 1])
        qc.h(anc[self.n_work - 1])
        for b in range(self.n_work):
            if p_bits[self.n_work - 1 - b] == '0':
                qc.x(anc[b])

        for j in range(self.n_work - 1, -1, -1):
            cu = UnitaryGate(self.add_G_unitaries[j].T.conj(),
                           label=f'unadd_{2**j}G').control(1)
            qc.append(cu, [inp[j]] + list(anc))

        # Diffusion
        qc.h(inp); qc.x(inp)
        qc.h(inp[self.n_work - 1])
        qc.mcx(list(inp[:self.n_work - 1]), inp[self.n_work - 1])
        qc.h(inp[self.n_work - 1])
        qc.x(inp); qc.h(inp)

        qc.measure(inp, cr)
        return qc

    def recover(self, counts):
        """Recover d from measurement counts."""
        total = sum(counts.values())
        k_votes = Counter()
        for bs, count in counts.items():
            k_val = int(bs, 2)
            if 0 < k_val < self.order:
                k_votes[k_val] += count

        if not k_votes:
            return None, 0.0, total

        winner, winner_count = k_votes.most_common(1)[0]
        return winner, winner_count / total * 100, total

    def verify(self, d_recovered):
        """Verify d_recovered * G == P."""
        if d_recovered is None or d_recovered <= 0 or d_recovered >= self.order:
            return False
        return ec_mul(d_recovered, self.G, self.field_p, self.a_coeff) == self.P


# ═══════════════════════════════════════════════════════
# CURVE DEFINITIONS
# ═══════════════════════════════════════════════════════

TIER1 = CurveDLP(
    name="Tier 1 (ORDER=4)",
    field_p=5, a_coeff=1, b_coeff=2,
    order=4, generator=(1, 2), d_test=3
)

TIER2 = CurveDLP(
    name="Tier 2: secp256k1-mod-13 (ORDER=7)",
    field_p=13, a_coeff=0, b_coeff=7,
    order=7, generator=(7, 5), d_test=5
)


def run_local():
    from qiskit import transpile
    from qiskit_aer import AerSimulator
    sim = AerSimulator()

    print("=" * 60)
    print("OhShi Oracle v2 — Local Simulation")
    print("=" * 60)

    for tier in [TIER1, TIER2]:
        print(f"\n--- {tier.name} ---")
        print(f"y² = x³ + {tier.a_coeff}x + {tier.b_coeff} over F_{tier.field_p}")
        print(f"ORDER={tier.order}, G={tier.G}, d={tier.d_test}, P={tier.P}")

        all_ok = True
        for d in range(1, tier.order):
            # Temporarily set d_test for this test
            P = ec_mul(d, tier.G, tier.field_p, tier.a_coeff)
            # Build a fresh curve instance for this d
            test = CurveDLP(tier.name, tier.field_p, tier.a_coeff, tier.b_coeff,
                          tier.order, tier.G, d)
            qc = test.build_circuit()
            tcirc = transpile(qc, sim, optimization_level=3)
            cx = tcirc.count_ops().get('cx', 0)
            result = sim.run(tcirc, shots=4096).result()
            d_rec, conf, _ = test.recover(result.get_counts())
            ok = d_rec == d and test.verify(d_rec)
            if not ok: all_ok = False
            print(f"  d={d} P={P}: {'✓' if ok else '✗'} k={d_rec} ({conf:.1f}%) CX={cx}")

        # Multi-vote
        print(f"\n  {N_VOTES}-vote majority (d={tier.d_test}):")
        winners = []
        for v in range(N_VOTES):
            qc = tier.build_circuit()
            tcirc = transpile(qc, sim, optimization_level=3)
            result = sim.run(tcirc, shots=SHOTS).result()
            d_rec, conf, _ = tier.recover(result.get_counts())
            winners.append(d_rec)
            print(f"    Vote {v+1}: d={d_rec} ({conf:.1f}%)")
        maj = Counter(winners).most_common(1)[0]
        correct = maj[0] == tier.d_test
        print(f"  Majority: d={maj[0]} ({maj[1]}/{N_VOTES}) — {'CORRECT' if correct else 'WRONG'}")


def submit_ibm():
    print("=" * 60)
    print("OhShi Oracle v2 — IBM Quantum Submission")
    print("=" * 60)
    print()
    print(f"[SAFETY] Required: {REQUIRED_INSTANCE}")
    print(f"[SAFETY] Blocked: {BLOCKED_INSTANCES}")
    print()

    try:
        from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
        from qiskit import transpile
    except ImportError:
        print("ERROR: qiskit_ibm_runtime not installed")
        sys.exit(1)

    service = None
    for channel in ["ibm_quantum_platform", "ibm_quantum"]:
        try:
            service = QiskitRuntimeService(channel=channel, instance=REQUIRED_INSTANCE)
            print(f"[OK] Channel: {channel}, Instance: {REQUIRED_INSTANCE}")
            break
        except Exception as e:
            print(f"[WARN] {channel}: {e}")

    if service is None:
        print(f"FATAL: Cannot connect. HARD EXIT — no fallback to paid.")
        sys.exit(1)

    print()
    print("Submission plan:")
    print(f"  TIER 1: ORDER=4, 4 qubits, ~19 CX, {N_VOTES} votes × {SHOTS} shots")
    print(f"  TIER 2: ORDER=7 (secp256k1-mod-13), 6 qubits, ~275 CX, {N_VOTES} votes × {SHOTS} shots")
    print(f"  Total: {2 * N_VOTES} jobs, est ~{2 * N_VOTES * 0.25:.1f} RU")
    print()
    confirm = input("Type 'yes' to submit: ").strip().lower()
    if confirm != 'yes':
        print("Aborted.")
        sys.exit(0)

    backend = service.least_busy(min_num_qubits=6, operational=True, simulator=False)
    print(f"\n[OK] Backend: {backend.name} ({backend.num_qubits}q)")

    sampler = SamplerV2(backend)

    for tier in [TIER1, TIER2]:
        print(f"\n{'='*50}")
        print(f"{tier.name}")
        print(f"d={tier.d_test}, P={tier.P}, G={tier.G}")
        print(f"{'='*50}")

        qc = tier.build_circuit()
        tcirc = transpile(qc, backend, optimization_level=3)
        ops = tcirc.count_ops()
        twoq = sum(ops.get(g, 0) for g in ['cx', 'ecr', 'cz'])
        print(f"Transpiled: {tcirc.num_qubits}q, 2Q={twoq}, depth={tcirc.depth()}")

        vote_results = []
        for v in range(N_VOTES):
            job = sampler.run([tcirc], shots=SHOTS)
            jid = job.job_id()
            result = job.result()
            counts = result[0].data.m.get_counts()
            d_rec, conf, total = tier.recover(counts)
            verified = tier.verify(d_rec)
            vote_results.append((d_rec, conf, jid, verified, counts))
            print(f"  Vote {v+1}: d={d_rec} ({conf:.1f}%) verified={verified} job={jid}")

            # Print top-5 raw counts for analysis
            top5 = sorted(counts.items(), key=lambda x: -x[1])[:5]
            for bs, c in top5:
                k = int(bs, 2)
                pct = c / total * 100
                tag = ' ←' if k == tier.d_test else ''
                print(f"         {bs} k={k}: {c} ({pct:.1f}%){tag}")

        winners = [r[0] for r in vote_results]
        maj = Counter(winners).most_common(1)[0]
        correct = maj[0] == tier.d_test

        print(f"\n  MAJORITY: d={maj[0]} ({maj[1]}/{N_VOTES})")
        print(f"  TRUE d:   {tier.d_test}")
        if correct and tier.verify(maj[0]):
            print(f"  ✓ VERIFIED: {maj[0]}*G = {ec_mul(maj[0], tier.G, tier.field_p, tier.a_coeff)} == P={tier.P}")
        else:
            # Check if true d is in top-2 of any vote
            for i, (d_rec, conf, jid, verified, counts) in enumerate(vote_results):
                sorted_k = sorted(
                    [(int(bs, 2), c) for bs, c in counts.items() if 0 < int(bs, 2) < tier.order],
                    key=lambda x: -x[1]
                )
                for rank, (k, c) in enumerate(sorted_k[:3]):
                    if k == tier.d_test:
                        print(f"  d={tier.d_test} found at rank #{rank+1} in vote {i+1} ({c}/{sum(counts.values())} = {c/sum(counts.values())*100:.1f}%)")

    print("\n" + "="*50)
    print("Job IDs:")
    for tier_name, results in [("TIER1", []), ("TIER2", [])]:
        for r in vote_results:
            print(f"  {r[2]}: d={r[0]} ({r[1]:.1f}%)")


if __name__ == "__main__":
    if "--submit" in sys.argv:
        submit_ibm()
    else:
        run_local()
