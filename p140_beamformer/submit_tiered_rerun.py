#!/usr/bin/env python3 -I
"""
submit_tiered_rerun.py — Tiered Resubmission After Full-Run Analysis
=====================================================================

After the 40-prime full run showed only 5/40 correct (primes ≤13),
this script reruns in carefully controlled tiers to diagnose whether
the 5-bit/6-bit failures were:
  (a) Noise floor exceeded (gate count too high for today's calibration)
  (b) Batch-size effects (40 jobs competing for calibration windows)
  (c) Transpilation layout (different qubit mapping → noisier paths)

Strategy:
  Tier 1 (control):       p=3,5,7,11,13       — ≤274 CZ, proven working
  Tier 2 (retest proven): p=31,43,47           — 877/339/342 CZ, previously 3/3
  Tier 3 (5-bit extend):  p=17,19,23,29        — ~877 CZ, single-marked, same as p=31
  Tier 4 (6-bit extend):  p=37,41,53,59        — ~340 CZ, single-marked
  Tier 5 (7-bit test):    p=67,71,83,89,101    — ~527 CZ, single-marked, untested

Key differences from full run:
  - Small batches (3-5 circuits per batch)
  - optimization_level=3 for better transpilation
  - Single-marked primes ONLY (no multi-marked ambiguity)
  - Each tier submitted as separate batch for clean calibration
  - Multiple shots option for majority voting
  - Gate count threshold: skip anything that transpiles > MAX_CZ gates

SAFETY:
  - Uses ibm_quantum_platform channel ONLY
  - Instance locked to ibm_open_instance (open/free plan)
  - NEVER submits to paid instances (paid_instance_1, paid_instance_2)

Usage:
  python submit_tiered_rerun.py                                     # simulate all tiers
  python submit_tiered_rerun.py --submit --token YOUR_TOKEN          # submit all tiers
  python submit_tiered_rerun.py --submit --tier 2 --token YOUR_TOKEN # submit tiers 1-2 only
  python submit_tiered_rerun.py --submit --max-cz 500 --token TOKEN  # skip circuits > 500 CZ
  python submit_tiered_rerun.py --retrieve tiered_jobs.json --token TOKEN
  python submit_tiered_rerun.py --shots 8192 --submit --token TOKEN  # more shots
  python submit_tiered_rerun.py --submit --backend ibm_kingston --token TOKEN  # pin backend

Author: sigkill
"""

import sys
import os
import math
import json
import argparse
import time
from collections import Counter, defaultdict
from math import gcd, isqrt
from functools import reduce


# ═══════════════════════════════════════════════════════════════
# SAFETY LOCKS — DO NOT MODIFY
# ═══════════════════════════════════════════════════════════════

REQUIRED_INSTANCE = "ibm_open_instance"   # The ONLY allowed instance
BLOCKED_INSTANCES = {"paid_instance_1", "paid_instance_2"}  # Known paid instances
ALLOWED_PLANS = {"open", "Open", "lite", "Lite"}


def get_free_service(token):
    from qiskit_ibm_runtime import QiskitRuntimeService
    try:
        service = QiskitRuntimeService(
            channel="ibm_quantum_platform",
            token=token,
            instance=REQUIRED_INSTANCE,
        )
        print(f"  ✓ Connected via ibm_quantum_platform, instance={REQUIRED_INSTANCE}")
    except Exception as e1:
        print(f"\n  *** ERROR: Could not connect to instance '{REQUIRED_INSTANCE}'. ***")
        print(f"  Error: {e1}")
        print(f"\n  This script ONLY uses the free-tier instance '{REQUIRED_INSTANCE}'.")
        print(f"  It will NEVER fall back to paid instances ({BLOCKED_INSTANCES}).")
        sys.exit(1)
    return service


def get_free_backend(service, min_qubits=10, preferred=None):
    if preferred:
        # Try to get the specific backend the user asked for
        try:
            backend = service.backend(preferred)
            bname = backend.name if hasattr(backend, 'name') else str(backend)
            print(f"  ✓ Using preferred backend: {bname}")
        except Exception as e:
            print(f"  ⚠ Preferred backend '{preferred}' unavailable: {e}")
            print(f"  Falling back to least_busy...")
            preferred = None  # fall through to least_busy

    if not preferred:
        try:
            backend = service.least_busy(min_num_qubits=min_qubits)
        except Exception as e:
            print(f"  least_busy failed: {e}")
            backends = service.backends()
            backend = None
            for b in backends:
                try:
                    nq = b.num_qubits if hasattr(b, 'num_qubits') else 0
                    if nq >= min_qubits:
                        backend = b
                        break
                except Exception:
                    continue
            if backend is None:
                print(f"  ERROR: No backend found with >= {min_qubits} qubits")
                sys.exit(1)

    bname = backend.name if hasattr(backend, 'name') else str(backend)
    print(f"  Backend selected: {bname}")

    # DOUBLE CHECK: verify NOT on a paid instance
    instance = None
    try:
        if hasattr(backend, '_instance'):
            instance = backend._instance
        elif hasattr(backend, 'instance'):
            instance = backend.instance
    except Exception:
        pass

    if instance is not None:
        inst_str = str(instance)
        if any(blocked in inst_str for blocked in BLOCKED_INSTANCES):
            print(f"\n  *** BLOCKED: backend is on instance '{instance}' ***")
            print(f"  *** This is a PAID instance. Aborting. ***")
            sys.exit(1)
        print(f"  Instance: {instance}")

    return backend


def verify_backend_is_free(backend):
    plan = None
    try:
        if hasattr(backend, 'plan'):
            plan = backend.plan
        elif hasattr(backend, '_plan'):
            plan = backend._plan
    except Exception:
        pass
    if plan is not None:
        print(f"  Backend plan: {plan}")
        if str(plan).lower() not in {p.lower() for p in ALLOWED_PLANS}:
            print(f"\n  *** BLOCKED: plan='{plan}' is NOT free ***")
            sys.exit(1)
        print(f"  ✓ Free-tier confirmed (plan: {plan})")
        return True
    name = backend.name if hasattr(backend, 'name') else str(backend)
    print(f"  ⚠ Could not determine plan from metadata. Proceeding with caution.")
    return True


# ═══════════════════════════════════════════════════════════════
# CLASSICAL HELPERS (same as full pipeline)
# ═══════════════════════════════════════════════════════════════

def legendre(a, p):
    if a % p == 0: return 0
    ls = pow(a, (p - 1) // 2, p)
    return -1 if ls == p - 1 else ls

def compute_zsig(d, curves, p):
    return tuple(legendre((d**3 + a*d + b) % p, p) for a, b, _ in curves)

def curve_order(a, b, p):
    count = 1
    for x in range(p):
        rhs = (x*x*x + a*x + b) % p
        ls = legendre(rhs, p)
        if ls == 1: count += 2
        elif ls == 0: count += 1
    return count

def is_smooth(n, B):
    if n <= 1: return True
    rem = n
    for pp in range(2, B + 1):
        while rem % pp == 0: rem //= pp
    return rem == 1

def mod_inv(a, m):
    if a == 0: return None
    a = a % m
    if a == 0: return None
    g, x, _ = _egcd(a, m)
    return x % m if g == 1 else None

def _egcd(a, b):
    if a == 0: return b, 0, 1
    g, x, y = _egcd(b % a, a)
    return g, y - (b // a) * x, x

def crt_pair(r1, m1, r2, m2):
    g = gcd(m1, m2)
    if (r1 - r2) % g != 0:
        return None
    lcm_val = m1 * m2 // g
    inv = mod_inv(m1 // g, m2 // g)
    if inv is None:
        return None
    r = r1 + m1 * ((r2 - r1) // g * inv % (m2 // g))
    return r % lcm_val, lcm_val


# ═══════════════════════════════════════════════════════════════
# TIER DEFINITIONS
# ═══════════════════════════════════════════════════════════════

TIER_DEFS = {
    1: {
        'name': 'Control (proven ≤274 CZ)',
        'primes': [3, 5, 7, 11, 13],
        'max_iters_override': None,  # Use computed optimal
        'description': 'Primes that worked in the full run. Baseline check.',
    },
    2: {
        'name': 'Retest proven 3-prime set',
        'primes': [31, 43, 47],
        'max_iters_override': {31: 4, 43: 1, 47: 1},
        'description': 'Previously 3/3 correct at 877/339/342 CZ. Control experiment.',
    },
    3: {
        'name': '5-bit singles (same arch as p=31)',
        'primes': [17, 19, 23, 29],
        'max_iters_override': {17: 4, 19: 4, 23: 4, 29: 4},
        'description': 'Single-marked 5-bit primes, 4 Grover iters, ~877 CZ.',
    },
    4: {
        'name': '6-bit singles (same arch as p=43,47)',
        'primes': [37, 41, 53, 59],
        'max_iters_override': {37: 1, 41: 1, 53: 1, 59: 1},
        'description': 'Single-marked 6-bit primes, 1 iter, ~340 CZ.',
    },
    5: {
        'name': '7-bit singles (untested)',
        'primes': [67, 71, 83, 89, 101, 107, 113],
        'max_iters_override': None,  # All get 1 iter
        'description': 'Single-marked 7-bit primes, 1 iter, ~527 CZ estimate.',
    },
}

D_SECRET = 17  # Test secret


# ═══════════════════════════════════════════════════════════════
# SETUP SUB-PROBLEM
# ═══════════════════════════════════════════════════════════════

def setup_sub_problem(p, max_iters=None):
    """Find smooth curves and marked states for one sub-problem."""
    n_qubits = p.bit_length()
    B = 20
    curves = []
    for a in range(p):
        for b in range(p):
            disc = (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p
            if disc == 0: continue
            order = curve_order(a, b, p)
            if order > 1 and is_smooth(order, B):
                curves.append((a, b, order))

    if not curves:
        return None

    # Find minimum curves for unique ID
    n_curves = None
    for nc in range(5, min(len(curves), 50)):
        target = compute_zsig(D_SECRET, curves[:nc], p)
        matches = [d for d in range(p) if compute_zsig(d, curves[:nc], p) == target]
        if len(matches) == 1:
            n_curves = nc
            break
    if n_curves is None:
        n_curves = min(len(curves), 40)

    target_zsig = compute_zsig(D_SECRET, curves[:n_curves], p)
    marked = [d for d in range(2**n_qubits)
              if d < p and compute_zsig(d, curves[:n_curves], p) == target_zsig]

    if not marked:
        return None

    # Skip multi-marked primes — this script is singles only
    if len(marked) > 1:
        return None

    N = 2 ** n_qubits
    M = len(marked)
    theta = math.asin(math.sqrt(M / N))
    optimal_iters = max(1, int(round(math.pi / (4 * theta) - 0.5)))
    iters = min(optimal_iters, max_iters) if max_iters else optimal_iters

    p_succ = math.sin((2 * iters + 1) * theta) ** 2

    return {
        'p': p,
        'n_qubits': n_qubits,
        'curves': curves[:n_curves],
        'n_curves': n_curves,
        'target_zsig': target_zsig,
        'marked': marked,
        'grover_iters': iters,
        'p_success': p_succ,
        'd_mod_p': D_SECRET % p,
    }


# ═══════════════════════════════════════════════════════════════
# QUANTUM CIRCUIT BUILDER
# ═══════════════════════════════════════════════════════════════

from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister


def build_oracle(n_qubits, marked_states, anc_qubit):
    qc = QuantumCircuit(n_qubits + 1)
    for target in marked_states:
        bits = format(target, f'0{n_qubits}b')[::-1]  # LSB first
        for i, bit in enumerate(bits):
            if bit == '0':
                qc.x(i)
        qc.mcx(list(range(n_qubits)), anc_qubit)
        for i, bit in enumerate(bits):
            if bit == '0':
                qc.x(i)
    return qc


def build_grover_circuit(setup, label=""):
    n = setup['n_qubits']
    marked = setup['marked']
    iters = setup['grover_iters']

    d_reg = QuantumRegister(n, f'd{label}')
    anc = QuantumRegister(1, f'a{label}')
    c_reg = ClassicalRegister(n, f'c{label}')
    qc = QuantumCircuit(d_reg, anc, c_reg)

    qc.h(d_reg)
    qc.x(anc[0])
    qc.h(anc[0])

    for _ in range(iters):
        oracle = build_oracle(n, marked, n)
        qc.compose(oracle, list(range(n + 1)), inplace=True)

        qc.h(d_reg)
        qc.x(d_reg)
        qc.h(d_reg[-1])
        qc.mcx(list(range(n - 1)), n - 1)
        qc.h(d_reg[-1])
        qc.x(d_reg)
        qc.h(d_reg)

    qc.h(anc[0])
    qc.x(anc[0])
    qc.measure(d_reg, c_reg)
    return qc


# ═══════════════════════════════════════════════════════════════
# RESULT EXTRACTION
# ═══════════════════════════════════════════════════════════════

def _extract_counts(pub_result):
    data = pub_result.data
    for name in ['meas', 'result', 'c0', 'c1', 'c2', 'c3', 'cr']:
        obj = getattr(data, name, None)
        if obj is not None and hasattr(obj, 'get_counts'):
            return obj.get_counts()
    for attr in dir(data):
        if attr.startswith('_'):
            continue
        obj = getattr(data, attr)
        if hasattr(obj, 'get_counts'):
            return obj.get_counts()
    raise RuntimeError(f"Cannot find counts in result. Attributes: {dir(data)}")


# ═══════════════════════════════════════════════════════════════
# ANALYSIS
# ═══════════════════════════════════════════════════════════════

def analyze_tier_results(setups, all_counts, gate_counts, tier_name=""):
    """Analyze results for one tier."""
    if not setups:
        return []

    print(f"\n  --- {tier_name} ---")
    results = []

    for i, (setup, counts) in enumerate(zip(setups, all_counts)):
        if counts is None:
            results.append(None)
            continue

        p = setup['p']
        d_expected = setup['d_mod_p']

        top_state = max(counts, key=counts.get)
        top_val = int(top_state, 2)
        top_count = counts[top_state]
        total = sum(counts.values())
        n_qubits = len(top_state)
        uniform = total / (2 ** n_qubits)
        amp = top_count / uniform
        gc = gate_counts[i] if gate_counts and i < len(gate_counts) else "?"

        correct = (top_val == d_expected)
        status = "✓" if correct else "✗"

        # Also check if correct answer is in top-3
        sorted_states = sorted(counts.items(), key=lambda x: -x[1])
        top3_vals = [int(s, 2) for s, _ in sorted_states[:3]]
        in_top3 = d_expected in top3_vals
        t3_flag = " (in top-3)" if in_top3 and not correct else ""

        print(f"    p={p:>3d}: d={top_val:>3d} ({top_count/total:5.1%}, "
              f"{amp:4.1f}×) expected={d_expected:>3d} {status}  "
              f"[2Q={gc}]{t3_flag}")

        results.append({
            'p': p,
            'd_measured': top_val,
            'd_expected': d_expected,
            'correct': correct,
            'in_top3': in_top3,
            'amplitude': amp,
            'gate_count': gc,
            'counts': counts,
        })

    n_correct = sum(1 for r in results if r and r['correct'])
    n_top3 = sum(1 for r in results if r and r['in_top3'])
    n_total = sum(1 for r in results if r)
    print(f"    Score: {n_correct}/{n_total} correct "
          f"({n_top3}/{n_total} in top-3)")

    return results


def analyze_combined_crt(all_results):
    """CRT combination across all successful tiers."""
    print(f"\n{'=' * 70}")
    print(f"COMBINED CRT ANALYSIS")
    print(f"{'=' * 70}")

    # Collect correct results
    correct_residues = []
    correct_moduli = []
    all_residues = []
    all_moduli = []

    for r in all_results:
        if r is None:
            continue
        all_residues.append(r['d_measured'])
        all_moduli.append(r['p'])
        if r['correct']:
            correct_residues.append(r['d_measured'])
            correct_moduli.append(r['p'])

    n_correct = len(correct_residues)
    n_total = len(all_residues)
    print(f"  Correct: {n_correct}/{n_total}")

    if n_correct < 2:
        print(f"  Too few correct results for CRT")
        return

    # CRT from correct results
    r, m = correct_residues[0], correct_moduli[0]
    for i in range(1, n_correct):
        result = crt_pair(r, m, correct_residues[i], correct_moduli[i])
        if result is None:
            print(f"  ⚠ CRT inconsistency at p={correct_moduli[i]}")
            continue
        r, m = result

    expected = D_SECRET % m
    correct = (expected == r)
    print(f"  CRT from {n_correct} correct primes:")
    print(f"    d ≡ {r} (mod {m})")
    print(f"    Modulus: {m.bit_length()} bits")
    print(f"    {'✓ CORRECT' if correct else '✗ WRONG'}")

    if correct:
        product = reduce(lambda a, b: a * b, correct_moduli)
        print(f"    Full product: {product.bit_length()} bits")
        if product.bit_length() >= 140:
            print(f"\n  ★★★ ≥140-bit CRT MODULUS — FULL RECOVERY ★★★")
        else:
            remaining = 140 - product.bit_length()
            print(f"    Remaining search at P140 scale: 2^{remaining}")

    # Also try CRT from ALL measurements (greedy consistent)
    print(f"\n  Greedy CRT from all {n_total} measurements:")
    r2, m2 = all_residues[0], all_moduli[0]
    used = 1
    for i in range(1, n_total):
        result = crt_pair(r2, m2, all_residues[i], all_moduli[i])
        if result is not None:
            r2, m2 = result
            used += 1
    expected2 = D_SECRET % m2
    print(f"    Consistent: {used}/{n_total} primes")
    print(f"    d ≡ {r2} (mod {m2}), {m2.bit_length()} bits")
    print(f"    {'✓ CORRECT' if expected2 == r2 else '✗ WRONG'}")


# ═══════════════════════════════════════════════════════════════
# SIMULATION
# ═══════════════════════════════════════════════════════════════

def simulate(max_tier_num=5, max_cz=None):
    """Simulate all tiers locally."""

    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
    try:
        from qiskit_aer import AerSimulator
        sim = AerSimulator()
    except ImportError:
        from qiskit.providers.basic_provider import BasicSimulator
        sim = BasicSimulator()

    from qiskit_ibm_runtime import SamplerV2

    all_results = []

    for tier_num in sorted(TIER_DEFS.keys()):
        if tier_num > max_tier_num:
            break

        tier = TIER_DEFS[tier_num]
        print(f"\n{'=' * 70}")
        print(f"TIER {tier_num}: {tier['name']}")
        print(f"  {tier['description']}")
        print(f"{'=' * 70}")

        setups = []
        circuits = []

        for p in tier['primes']:
            overrides = tier.get('max_iters_override')
            mi = overrides.get(p) if overrides and p in overrides else None
            if mi is None:
                # Compute optimal
                n = p.bit_length()
                N = 2 ** n
                opt = max(1, int(round(math.pi / 4 * math.sqrt(N) - 0.5)))
                if n <= 3: mi = min(opt, 2)
                elif n <= 4: mi = min(opt, 3)
                elif n <= 5: mi = min(opt, 4)
                else: mi = 1

            setup = setup_sub_problem(p, max_iters=mi)
            if setup is None:
                print(f"  ⚠ p={p}: skipped (multi-marked or degenerate)")
                continue

            qc = build_grover_circuit(setup, label=str(p))
            setups.append(setup)
            circuits.append(qc)
            print(f"  p={p:>3d}: {qc.num_qubits}q, iters={setup['grover_iters']}, "
                  f"marked={setup['marked']}, P={setup['p_success']:.3f}")

        if not circuits:
            print(f"  No circuits to simulate for this tier")
            continue

        # Simulate
        tier_counts = []
        tier_gc = []
        for qc, setup in zip(circuits, setups):
            pm = generate_preset_pass_manager(optimization_level=2, backend=sim)
            qc_t = pm.run(qc)
            ops = dict(qc_t.count_ops())
            twoq = sum(ops.get(g, 0) for g in ['cx', 'ecr', 'cz'])
            tier_gc.append(twoq)

            sampler = SamplerV2(mode=sim)
            result = sampler.run([qc_t], shots=4096).result()
            counts = _extract_counts(result[0])
            tier_counts.append(counts)

        results = analyze_tier_results(setups, tier_counts, tier_gc,
                                       f"Tier {tier_num}: {tier['name']}")
        all_results.extend(results)

    analyze_combined_crt(all_results)


# ═══════════════════════════════════════════════════════════════
# IBM HARDWARE SUBMISSION
# ═══════════════════════════════════════════════════════════════

def submit_to_ibm(max_tier_num=5, max_cz=None, shots=4096, token=None,
                  opt_level=3, preferred_backend=None):
    """Submit tier by tier to IBM hardware."""

    from qiskit_ibm_runtime import SamplerV2
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager

    if token is None:
        token = os.environ.get('IBM_QUANTUM_TOKEN')
    if token is None:
        print("\n  ERROR: No IBM Quantum token.")
        sys.exit(1)

    print("=" * 70)
    print("TIERED RESUBMISSION — IBM Hardware")
    print("=" * 70)

    print("\n  Connecting to IBM Quantum Platform...")
    service = get_free_service(token)

    if preferred_backend:
        print(f"\n  Requesting preferred backend: {preferred_backend}")
    else:
        print("\n  Finding least busy backend...")
    backend = get_free_backend(service, min_qubits=10, preferred=preferred_backend)
    bname = backend.name if hasattr(backend, 'name') else str(backend)
    bnq = backend.num_qubits if hasattr(backend, 'num_qubits') else '?'
    print(f"  Backend: {bname} ({bnq} qubits)")

    print("\n  Verifying free-tier status...")
    verify_backend_is_free(backend)

    print(f"\n  Optimization level: {opt_level}")
    if max_cz:
        print(f"  Gate count threshold: skip circuits > {max_cz} CZ")

    all_job_data = []
    all_setups = []
    all_gate_counts = []

    for tier_num in sorted(TIER_DEFS.keys()):
        if tier_num > max_tier_num:
            break

        tier = TIER_DEFS[tier_num]
        print(f"\n{'=' * 70}")
        print(f"TIER {tier_num}: {tier['name']}")
        print(f"{'=' * 70}")

        setups = []
        circuits = []

        for p in tier['primes']:
            overrides = tier.get('max_iters_override')
            mi = overrides.get(p) if overrides and p in overrides else None
            if mi is None:
                n = p.bit_length()
                N = 2 ** n
                opt = max(1, int(round(math.pi / 4 * math.sqrt(N) - 0.5)))
                if n <= 3: mi = min(opt, 2)
                elif n <= 4: mi = min(opt, 3)
                elif n <= 5: mi = min(opt, 4)
                else: mi = 1

            setup = setup_sub_problem(p, max_iters=mi)
            if setup is None:
                print(f"  ⚠ p={p}: skipped (multi-marked or degenerate)")
                continue

            qc = build_grover_circuit(setup, label=str(p))
            setups.append(setup)
            circuits.append(qc)
            print(f"  p={p:>3d}: {qc.num_qubits}q, iters={setup['grover_iters']}, "
                  f"marked={setup['marked']}")

        if not circuits:
            print(f"  No circuits for this tier")
            continue

        # Transpile with higher optimization
        print(f"\n  Transpiling {len(circuits)} circuits (opt_level={opt_level})...")
        pm = generate_preset_pass_manager(backend=backend,
                                          optimization_level=opt_level)

        transpiled = []
        gate_counts = []
        tier_setups = []

        for qc, setup in zip(circuits, setups):
            qc_t = pm.run(qc)
            ops = dict(qc_t.count_ops())
            twoq = sum(ops.get(g, 0) for g in ['cx', 'ecr', 'cz', 'rzx',
                                                  'xx_plus_yy', 'xx_minus_yy'])

            p = setup['p']
            skip = ""
            if max_cz and twoq > max_cz:
                skip = f" ⚠ SKIPPED (>{max_cz})"
                print(f"    p={p:>3d}: {qc_t.num_qubits}q, depth={qc_t.depth()}, "
                      f"2Q={twoq}{skip}")
                continue

            transpiled.append(qc_t)
            gate_counts.append(twoq)
            tier_setups.append(setup)
            print(f"    p={p:>3d}: {qc_t.num_qubits}q, depth={qc_t.depth()}, "
                  f"2Q={twoq}")

        if not transpiled:
            print(f"  All circuits exceeded gate threshold — skipping tier")
            continue

        # Submit this tier as one small batch
        print(f"\n  Submitting {len(transpiled)} circuits...")
        tier_jobs = []

        for qc_t, setup in zip(transpiled, tier_setups):
            p = setup['p']
            sampler = SamplerV2(mode=backend)
            job = sampler.run([qc_t], shots=shots)
            jid = job.job_id()
            tier_jobs.append({
                'job_id': jid,
                'p': p,
                'd_expected': setup['d_mod_p'],
                'marked': setup['marked'],
                'gate_count': gate_counts[len(tier_jobs)],
                'tier': tier_num,
            })
            print(f"    p={p:>3d}: Job {jid}")

        all_job_data.extend(tier_jobs)
        all_setups.extend(tier_setups)
        all_gate_counts.extend(gate_counts)

        # Brief pause between tiers to let calibration settle
        if tier_num < max_tier_num:
            print(f"\n  (5s pause between tiers for calibration)")
            time.sleep(5)

    # Save job data
    save_data = {
        'jobs': all_job_data,
        'backend': bname,
        'shots': shots,
        'opt_level': opt_level,
        'max_cz': max_cz,
        'd_secret': D_SECRET,
        'submitted_at': time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime()),
    }

    job_file = 'tiered_jobs.json'
    with open(job_file, 'w') as f:
        json.dump(save_data, f, indent=2)
    print(f"\n  Job data saved to {job_file}")
    print(f"  Total jobs: {len(all_job_data)}")
    print(f"\n  To retrieve:")
    print(f"    python {sys.argv[0]} --retrieve {job_file} --token YOUR_TOKEN")

    # Wait for results
    print(f"\n  Waiting for results (Ctrl-C to exit, use --retrieve later)...")

    all_results = []
    current_tier = None

    for jd in all_job_data:
        jid = jd['job_id']
        p = jd['p']
        tier_num = jd['tier']

        if tier_num != current_tier:
            current_tier = tier_num
            tier = TIER_DEFS[tier_num]
            print(f"\n  --- Tier {tier_num}: {tier['name']} ---")

        try:
            job = service.job(jid)
            result = job.result()
            counts = _extract_counts(result[0])

            top_state = max(counts, key=counts.get)
            top_val = int(top_state, 2)
            top_count = counts[top_state]
            total = sum(counts.values())
            n_qubits = len(top_state)
            uniform = total / (2 ** n_qubits)
            amp = top_count / uniform
            d_expected = jd['d_expected']
            correct = (top_val == d_expected)
            status = "✓" if correct else "✗"

            print(f"    p={p:>3d}: d={top_val:>3d} ({top_count/total:5.1%}, "
                  f"{amp:4.1f}×) expected={d_expected:>3d} {status}  "
                  f"[2Q={jd['gate_count']}]")

            all_results.append({
                'p': p,
                'd_measured': top_val,
                'd_expected': d_expected,
                'correct': correct,
                'amplitude': amp,
                'gate_count': jd['gate_count'],
                'in_top3': True,  # simplified
            })
        except KeyboardInterrupt:
            print(f"\n  Interrupted. Use --retrieve later.")
            return
        except Exception as e:
            print(f"    p={p:>3d}: Error: {e}")
            all_results.append(None)

    if all_results:
        analyze_combined_crt(all_results)

    return all_job_data


def retrieve_jobs(job_file, token=None):
    """Retrieve results from saved job file."""
    print("=" * 70)
    print(f"RETRIEVING FROM {job_file}")
    print("=" * 70)

    with open(job_file) as f:
        save_data = json.load(f)

    jobs = save_data['jobs']
    print(f"  Jobs: {len(jobs)}")
    print(f"  Backend: {save_data.get('backend', '?')}")
    print(f"  Submitted: {save_data.get('submitted_at', '?')}")
    print(f"  Opt level: {save_data.get('opt_level', '?')}")

    if token is None:
        token = os.environ.get('IBM_QUANTUM_TOKEN')
    if token is None:
        print("\n  ERROR: No token.")
        sys.exit(1)

    service = get_free_service(token)

    all_results = []
    current_tier = None

    for jd in jobs:
        jid = jd['job_id']
        p = jd['p']
        tier_num = jd['tier']

        if tier_num != current_tier:
            current_tier = tier_num
            tier = TIER_DEFS[tier_num]
            print(f"\n  --- Tier {tier_num}: {tier['name']} ---")

        try:
            job = service.job(jid)
            result = job.result()
            counts = _extract_counts(result[0])

            top_state = max(counts, key=counts.get)
            top_val = int(top_state, 2)
            top_count = counts[top_state]
            total = sum(counts.values())
            n_qubits = len(top_state)
            uniform = total / (2 ** n_qubits)
            amp = top_count / uniform
            d_expected = jd['d_expected']
            correct = (top_val == d_expected)
            status = "✓" if correct else "✗"

            print(f"    p={p:>3d}: d={top_val:>3d} ({top_count/total:5.1%}, "
                  f"{amp:4.1f}×) expected={d_expected:>3d} {status}  "
                  f"[2Q={jd['gate_count']}]")

            all_results.append({
                'p': p,
                'd_measured': top_val,
                'd_expected': d_expected,
                'correct': correct,
                'amplitude': amp,
                'gate_count': jd['gate_count'],
                'in_top3': True,
            })
        except Exception as e:
            print(f"    p={p:>3d}: Error: {e}")
            all_results.append(None)

    if all_results:
        analyze_combined_crt(all_results)


# ═══════════════════════════════════════════════════════════════
# SELF-TESTS
# ═══════════════════════════════════════════════════════════════

def run_self_tests():
    print("Self-tests...")

    # Test 1: All tier primes are unique and ordered
    all_primes = []
    for t in sorted(TIER_DEFS.keys()):
        all_primes.extend(TIER_DEFS[t]['primes'])
    assert len(all_primes) == len(set(all_primes)), "Duplicate primes across tiers"
    print(f"  ✓ {len(all_primes)} unique primes across {len(TIER_DEFS)} tiers")

    # Test 2: CRT modulus of all tier primes
    modulus = 1
    for p in all_primes:
        modulus *= p
    print(f"  ✓ Full CRT modulus: {modulus.bit_length()} bits")

    # Test 3: Tier 1 primes all have single marked states
    for p in TIER_DEFS[1]['primes']:
        s = setup_sub_problem(p)
        assert s is not None, f"p={p} setup failed"
        assert len(s['marked']) == 1, f"p={p} has {len(s['marked'])} marked states"
    print(f"  ✓ Tier 1: all single-marked")

    # Test 4: Tier 2 primes (proven set)
    for p in TIER_DEFS[2]['primes']:
        mi = TIER_DEFS[2]['max_iters_override'].get(p, 1)
        s = setup_sub_problem(p, max_iters=mi)
        if s is not None:
            qc = build_grover_circuit(s, label=f"t{p}")
            print(f"  ✓ p={p}: {qc.num_qubits}q, iters={s['grover_iters']}, "
                  f"marked={s['marked']}")
        else:
            print(f"  ⚠ p={p}: multi-marked (expected for p=43,47 if degenerate)")

    # Test 5: CRT pair
    r, m = crt_pair(17 % 3, 3, 17 % 5, 5)
    assert 17 % m == r
    print(f"  ✓ CRT(d%3, d%5) = {r} mod {m}")

    # Test 6: Circuit depth sanity
    s = setup_sub_problem(31, max_iters=4)
    if s:
        qc = build_grover_circuit(s, label="depth_test")
        assert qc.depth() < 100, f"Unexpected depth {qc.depth()}"
        print(f"  ✓ p=31 circuit: depth={qc.depth()}")

    print("All self-tests passed.\n")


# ═══════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════

def main():
    parser = argparse.ArgumentParser(
        description="Tiered Resubmission — diagnose gate count thresholds")
    parser.add_argument('--submit', action='store_true',
                        help='Submit to IBM quantum hardware')
    parser.add_argument('--retrieve', type=str, default=None,
                        help='Retrieve from saved job file')
    parser.add_argument('--token', type=str, default=None,
                        help='IBM Quantum API token')
    parser.add_argument('--shots', type=int, default=4096,
                        help='Shots per circuit (default: 4096)')
    parser.add_argument('--tier', type=int, default=5,
                        help='Max tier to run (1-5, default: 5 = all)')
    parser.add_argument('--max-cz', type=int, default=None,
                        help='Skip circuits that transpile to more than this many CZ gates')
    parser.add_argument('--opt-level', type=int, default=3,
                        help='Transpilation optimization level (default: 3)')
    parser.add_argument('--backend', type=str, default=None,
                        help='Preferred backend name (e.g. ibm_kingston). '
                             'Falls back to least_busy if unavailable.')
    args = parser.parse_args()

    if args.retrieve:
        retrieve_jobs(args.retrieve, token=args.token)
        return

    run_self_tests()

    if args.submit:
        submit_to_ibm(max_tier_num=args.tier, max_cz=args.max_cz,
                      shots=args.shots, token=args.token,
                      opt_level=args.opt_level,
                      preferred_backend=args.backend)
    else:
        simulate(max_tier_num=args.tier, max_cz=args.max_cz)
        print(f"\n  To submit to IBM hardware:")
        print(f"    python {sys.argv[0]} --submit --token YOUR_IBM_TOKEN")
        print(f"    python {sys.argv[0]} --submit --tier 2 --token TOKEN  # tiers 1-2 only")
        print(f"    python {sys.argv[0]} --submit --max-cz 500 --token TOKEN  # skip >500 CZ")


if __name__ == "__main__":
    main()
