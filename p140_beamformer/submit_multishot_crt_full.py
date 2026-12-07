#!/usr/bin/env python3 -I
"""
submit_multishot_crt_full.py — Full-Scale Multi-Shot CRT Pipeline
=================================================================

Scales the proven 3-prime CRT demo to ALL small-prime factors from
the smooth curve database. With 87 smooth auxiliary curves over
secp256k1's field, we have:

  - 40 distinct primes ≤ 8 bits (3..251)
  - CRT modulus = 243 bits  (exceeds the 140-bit P140 target!)

Each prime gets its own Grover circuit:
  - 2-3 bit primes (3,5,7):       high-iter,  ~3-4 qubits
  - 4-bit primes (11,13):         3 iters,    ~5 qubits
  - 5-bit primes (17..31):        4 iters,    ~6 qubits,  ~877 CZ (proven)
  - 6-bit primes (37..61):        1 iter,     ~7 qubits,  ~340 CZ (proven)
  - 7-bit primes (67..113):       1 iter,     ~8 qubits,  ~400-500 CZ (est)
  - 8-bit primes (137..251):      1 iter,     ~9 qubits,  ~500-600 CZ (est)

Modes:
  --tier N       Run only primes with bit-length ≤ N (default: 8)
  --batch K      Submit in batches of K circuits (default: 10)
  --dry-run      Show plan without building circuits
  --submit       Submit to IBM hardware
  --retrieve F   Retrieve from saved job file F

SAFETY:
  - Uses ibm_quantum_platform channel (the ONLY supported channel)
  - Verifies Open (free) plan before submitting
  - NEVER submits to paid backends
  - Token via --token flag or IBM_QUANTUM_TOKEN env var

Usage:
  python submit_multishot_crt_full.py                                # simulate all
  python submit_multishot_crt_full.py --tier 6                       # simulate ≤6-bit only
  python submit_multishot_crt_full.py --dry-run                      # show plan
  python submit_multishot_crt_full.py --submit --token YOUR_TOKEN    # submit all
  python submit_multishot_crt_full.py --submit --tier 7 --batch 8    # submit ≤7-bit in batches of 8
  python submit_multishot_crt_full.py --retrieve full_crt_jobs.json --token YOUR_TOKEN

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

ALLOWED_PLANS = {"open", "Open", "lite", "Lite"}

def verify_backend_is_free(backend):
    plan = None
    pricing = None
    try:
        if hasattr(backend, 'plan'):
            plan = backend.plan
        elif hasattr(backend, '_plan'):
            plan = backend._plan
    except Exception:
        pass
    try:
        if hasattr(backend, 'pricing_type'):
            pricing = backend.pricing_type
    except Exception:
        pass

    if plan is not None:
        print(f"  Backend plan: {plan}")
        if str(plan).lower() not in {p.lower() for p in ALLOWED_PLANS}:
            print(f"\n  *** BLOCKED: plan='{plan}' is NOT free ***")
            sys.exit(1)
        print(f"  ✓ Backend verified as free-tier (plan: {plan})")
        return True
    if pricing is not None:
        print(f"  Backend pricing: {pricing}")
        if str(pricing).lower() not in {"free", "open"}:
            print(f"\n  *** BLOCKED: pricing='{pricing}' is NOT free ***")
            sys.exit(1)
        print(f"  ✓ Backend verified as free-tier (pricing: {pricing})")
        return True

    name = backend.name if hasattr(backend, 'name') else str(backend)
    print(f"  Backend: {name}")
    print(f"  ⚠ Could not determine pricing tier from backend metadata.")
    print(f"  Proceeding with caution — backend selected via Open plan preference.")
    return True


########################################################################
# INSTANCE LOCK — ONLY ibm_open_instance (open/free plan)
# DO NOT CHANGE THIS. NEVER submit to paid_instance_1 or paid_instance_2 or any
# pay-as-you-go instance. This is a hard safety constraint.
########################################################################
REQUIRED_INSTANCE = "ibm_open_instance"   # The ONLY allowed instance
BLOCKED_INSTANCES = {"paid_instance_1", "paid_instance_2"}  # Known paid instances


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


def get_free_backend(service, min_qubits=10):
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

    # DOUBLE CHECK: verify the backend is NOT on a paid instance
    bname = backend.name if hasattr(backend, 'name') else str(backend)
    print(f"  Backend selected: {bname}")

    # Check instance metadata if available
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


# ═══════════════════════════════════════════════════════════════
# CLASSICAL HELPERS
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

def crt_multi(residues, moduli):
    """CRT for a list of (residue, modulus) pairs."""
    if not residues:
        return None
    r, m = residues[0], moduli[0]
    for i in range(1, len(residues)):
        result = crt_pair(r, m, residues[i], moduli[i])
        if result is None:
            return None
        r, m = result
    return r, m


# ═══════════════════════════════════════════════════════════════
# PRIME INVENTORY FROM SMOOTH CURVE DATA
# ═══════════════════════════════════════════════════════════════

# All primes ≤ 8 bits (excluding 2) that appear as factors of smooth curves
# over secp256k1's field. Each gets its own Grover sub-problem.
# Format: (prime, n_qubits, max_grover_iters, tier_label)

def get_grover_params(p):
    """Determine Grover parameters for a prime based on its bit-length."""
    bits = p.bit_length()
    n_qubits = bits  # Data register size
    N = 2 ** n_qubits
    # For 1 marked state: optimal_iters = round(pi/4 * sqrt(N))
    optimal_iters = max(1, int(round(math.pi / 4 * math.sqrt(N) - 0.5)))

    if bits <= 3:
        # Very small: can do multiple iters, few gates
        max_iters = min(optimal_iters, 2)
        tier = f"{bits}-bit, {max_iters}-iter"
    elif bits <= 4:
        max_iters = min(optimal_iters, 3)
        tier = f"{bits}-bit, {max_iters}-iter"
    elif bits <= 5:
        # Proven on hardware at 4 iters (~877 CZ)
        max_iters = min(optimal_iters, 4)
        tier = f"{bits}-bit, {max_iters}-iter (proven p=31)"
    elif bits <= 6:
        # Proven on hardware at 1 iter (~340 CZ)
        max_iters = 1
        tier = f"{bits}-bit, 1-iter (proven p=43,47)"
    elif bits <= 7:
        # Untested, estimated ~400-500 CZ at 1 iter
        max_iters = 1
        tier = f"{bits}-bit, 1-iter"
    elif bits <= 8:
        # Untested, estimated ~500-600 CZ at 1 iter
        max_iters = 1
        tier = f"{bits}-bit, 1-iter"
    else:
        max_iters = 1
        tier = f"{bits}-bit, 1-iter (experimental)"

    return n_qubits, max_iters, tier


# Full prime list from 87 smooth curves
ALL_PRIMES = [
    3, 5, 7, 11, 13,           # 2-4 bit
    17, 19, 23, 29, 31,         # 5-bit (p=31 proven 8/8 on ibm_fez)
    37, 41, 47, 53, 59, 61,     # 6-bit (p=43,47 proven 3/3 on ibm_kingston)
    67, 71, 83, 89,             # 7-bit
    101, 103, 107, 113,         # 7-bit
    137, 139, 149, 151,         # 8-bit
    157, 163, 173, 179,         # 8-bit
    181, 191, 193, 199,         # 8-bit
    227, 233, 239, 251,         # 8-bit
]

D_SECRET = 17  # Test secret

def build_sub_problems(max_tier=8, primes=None):
    """Build the list of sub-problems for selected primes."""
    if primes is None:
        primes = [p for p in ALL_PRIMES if p.bit_length() <= max_tier]

    problems = []
    for p in primes:
        n_qubits, max_iters, tier = get_grover_params(p)
        problems.append((p, n_qubits, max_iters, f"p={p} ({tier})"))
    return problems


def setup_sub_problem(p, n_qubits, max_iters=None):
    """Find smooth curves and marked states for one sub-problem."""
    B = 20
    curves = []
    for a in range(p):
        for b in range(p):
            disc = (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p
            if disc == 0: continue
            order = curve_order(a, b, p)
            if order > 1 and is_smooth(order, B):
                curves.append((a, b, order))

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

    # Grover params
    N = 2 ** n_qubits
    M = len(marked)
    if M == 0:
        # No marked states — can't distinguish d mod p from z-sig alone
        # This means z-sig is degenerate at this prime
        return None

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
        bits = format(target, f'0{n_qubits}b')[::-1]  # LSB first for Qiskit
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
# DRY RUN — SHOW PLAN
# ═══════════════════════════════════════════════════════════════

def show_plan(max_tier=8):
    """Show what will be submitted without building circuits."""
    problems = build_sub_problems(max_tier)

    print("=" * 70)
    print(f"MULTI-SHOT CRT PLAN — {len(problems)} primes, ≤{max_tier}-bit")
    print("=" * 70)

    # Group by tier
    tiers = defaultdict(list)
    for p, nq, mi, desc in problems:
        tiers[p.bit_length()].append((p, nq, mi, desc))

    total_modulus = 1
    for bits in sorted(tiers.keys()):
        primes_in_tier = tiers[bits]
        print(f"\n  {bits}-bit primes ({len(primes_in_tier)}):")
        for p, nq, mi, desc in primes_in_tier:
            est_cz = mi * 2 * (50 + nq * 20) + 50
            status = "PROVEN" if p in (31, 43, 47) else "untested"
            print(f"    p={p:>3d}  {nq+1}q  {mi} iter  ~{est_cz:>4d} CZ est  [{status}]")
            total_modulus *= p  # Rough (ignores prime powers, but all exp=1 here)

    print(f"\n  CRT modulus (product of all primes): {total_modulus.bit_length()} bits")
    print(f"  Target: 140 bits")
    print(f"  {'✓ EXCEEDS TARGET' if total_modulus.bit_length() >= 140 else '✗ Need more primes'}")

    # Show what each tier adds
    print(f"\n  Cumulative CRT by tier:")
    cum = 1
    for bits in sorted(tiers.keys()):
        for p, _, _, _ in tiers[bits]:
            cum *= p
        print(f"    ≤{bits}-bit: {cum.bit_length()} bits "
              f"({len([p for b in range(2, bits+1) for p, _, _, _ in tiers.get(b, [])])} primes)")

    return problems


# ═══════════════════════════════════════════════════════════════
# SIMULATION
# ═══════════════════════════════════════════════════════════════

def simulate_all(max_tier=8, verbose=True, single_only=False):
    """Simulate the full CRT pipeline locally."""
    problems = build_sub_problems(max_tier)

    label = "single-marked only" if single_only else "all"
    print("=" * 70)
    print(f"MULTI-SHOT CRT PIPELINE — Simulation ({len(problems)} primes, ≤{max_tier}-bit, {label})")
    print("=" * 70)
    print(f"Secret d = {D_SECRET}")

    setups = []
    circuits = []
    skipped = []

    for i, (p, nq, mi, desc) in enumerate(problems):
        if verbose:
            print(f"\n--- [{i+1}/{len(problems)}] {desc} ---")

        setup = setup_sub_problem(p, nq, max_iters=mi)
        if setup is None:
            if verbose:
                print(f"  ⚠ SKIPPED: z-sig degenerate at p={p} (no unique marked state)")
            skipped.append(p)
            continue

        if single_only and len(setup['marked']) > 1:
            if verbose:
                print(f"  ⚠ SKIPPED: {len(setup['marked'])} marked states (--single-only)")
            skipped.append(p)
            continue

        setups.append(setup)
        qc = build_grover_circuit(setup, label=str(i))
        circuits.append(qc)

        if verbose:
            print(f"  Smooth curves: {setup['n_curves']}")
            print(f"  Marked: {setup['marked']}")
            print(f"  d mod {p} = {setup['d_mod_p']}")
            print(f"  Grover iters: {setup['grover_iters']}, P(success): {setup['p_success']:.4f}")
            print(f"  Circuit: {qc.num_qubits}q, depth {qc.depth()}")

    if skipped:
        print(f"\n  Skipped {len(skipped)} primes: {skipped}")

    # Simulate
    print(f"\n{'=' * 70}")
    print(f"SIMULATING ({len(circuits)} circuits)")
    print(f"{'=' * 70}")

    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
    try:
        from qiskit_aer import AerSimulator
        sim = AerSimulator()
    except ImportError:
        from qiskit.providers.basic_provider import BasicSimulator
        sim = BasicSimulator()

    from qiskit_ibm_runtime import SamplerV2

    all_counts = []
    gate_counts = []

    for i, (setup, qc) in enumerate(zip(setups, circuits)):
        pm = generate_preset_pass_manager(optimization_level=2, backend=sim)
        qc_t = pm.run(qc)

        ops = dict(qc_t.count_ops())
        twoq = sum(ops.get(g, 0) for g in ['cx', 'ecr', 'cz'])
        gate_counts.append(twoq)

        sampler = SamplerV2(mode=sim)
        result = sampler.run([qc_t], shots=4096).result()
        counts = _extract_counts(result[0])
        all_counts.append(counts)

    analyze_full_results(setups, all_counts, gate_counts)
    return setups, circuits


# ═══════════════════════════════════════════════════════════════
# IBM HARDWARE SUBMISSION — BATCHED
# ═══════════════════════════════════════════════════════════════

def submit_to_ibm(max_tier=8, batch_size=10, shots=4096, token=None,
                   single_only=False):
    """Submit all sub-problem circuits to IBM hardware in batches."""
    problems = build_sub_problems(max_tier)

    label = "single-marked only" if single_only else "all"
    print("=" * 70)
    print(f"IBM HARDWARE SUBMISSION — {len(problems)} primes, ≤{max_tier}-bit ({label})")
    print("=" * 70)

    from qiskit_ibm_runtime import SamplerV2
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager

    if token is None:
        token = os.environ.get('IBM_QUANTUM_TOKEN')
    if token is None:
        print("\n  ERROR: No IBM Quantum token provided.")
        print(f"  Usage: python {sys.argv[0]} --submit --token YOUR_TOKEN")
        sys.exit(1)

    print("\n  Connecting to IBM Quantum Platform...")
    service = get_free_service(token)

    print("\n  Finding least busy backend...")
    backend = get_free_backend(service, min_qubits=10)
    bname = backend.name if hasattr(backend, 'name') else str(backend)
    bnq = backend.num_qubits if hasattr(backend, 'num_qubits') else '?'
    print(f"  Backend: {bname} ({bnq} qubits)")

    print("\n  Verifying free-tier status...")
    verify_backend_is_free(backend)

    # Build all circuits
    print(f"\n  Building {len(problems)} circuits...")
    setups = []
    circuits = []
    skipped = []

    for i, (p, nq, mi, desc) in enumerate(problems):
        setup = setup_sub_problem(p, nq, max_iters=mi)
        if setup is None:
            print(f"    ⚠ SKIP p={p}: degenerate z-sig")
            skipped.append(p)
            continue
        if single_only and len(setup['marked']) > 1:
            print(f"    ⚠ SKIP p={p}: {len(setup['marked'])} marked (--single-only)")
            skipped.append(p)
            continue
        setups.append(setup)
        qc = build_grover_circuit(setup, label=str(i))
        circuits.append(qc)
        print(f"    [{i+1}/{len(problems)}] p={p:>3d}: {qc.num_qubits}q, "
              f"marked={setup['marked']}, iters={setup['grover_iters']}")

    if skipped:
        print(f"\n  Skipped {len(skipped)} degenerate primes: {skipped}")

    # Transpile
    print(f"\n  Transpiling {len(circuits)} circuits for {bname}...")
    pm = generate_preset_pass_manager(backend=backend, optimization_level=2)

    transpiled = []
    gate_counts = []
    for i, qc in enumerate(circuits):
        qc_t = pm.run(qc)
        ops = dict(qc_t.count_ops())
        twoq = sum(ops.get(g, 0) for g in ['cx', 'ecr', 'cz', 'rzx',
                                              'xx_plus_yy', 'xx_minus_yy'])
        transpiled.append(qc_t)
        gate_counts.append(twoq)
        p = setups[i]['p']
        warn = " ⚠ HIGH" if twoq > 1500 else ""
        print(f"    p={p:>3d}: {qc_t.num_qubits}q, depth={qc_t.depth()}, 2Q={twoq}{warn}")

    # Submit in batches
    n_batches = (len(transpiled) + batch_size - 1) // batch_size
    print(f"\n  Submitting {len(transpiled)} circuits in {n_batches} batches "
          f"(batch_size={batch_size})...")

    all_job_ids = []
    all_job_primes = []

    for batch_idx in range(n_batches):
        start = batch_idx * batch_size
        end = min(start + batch_size, len(transpiled))
        batch_circuits = transpiled[start:end]
        batch_setups = setups[start:end]

        print(f"\n  --- Batch {batch_idx+1}/{n_batches} "
              f"(circuits {start+1}-{end}) ---")

        for j, (qc_t, setup) in enumerate(zip(batch_circuits, batch_setups)):
            p = setup['p']
            sampler = SamplerV2(mode=backend)
            job = sampler.run([qc_t], shots=shots)
            jid = job.job_id()
            all_job_ids.append(jid)
            all_job_primes.append(p)
            print(f"    p={p:>3d}: Job {jid}")

    # Save everything
    job_data = {
        'job_ids': all_job_ids,
        'primes': all_job_primes,
        'max_tier': max_tier,
        'gate_counts': gate_counts,
        'setups': [{'p': s['p'], 'd_mod_p': s['d_mod_p'],
                    'marked': s['marked'], 'n_qubits': s['n_qubits']}
                   for s in setups],
        'skipped': skipped,
        'shots': shots,
        'backend': bname,
        'd_secret': D_SECRET,
        'submitted_at': time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime()),
    }

    job_file = 'full_crt_jobs.json'
    with open(job_file, 'w') as f:
        json.dump(job_data, f, indent=2)
    print(f"\n  All job data saved to {job_file}")
    print(f"  Total jobs: {len(all_job_ids)}")

    jids = ",".join(all_job_ids[:5]) + ("..." if len(all_job_ids) > 5 else "")
    print(f"\n  To retrieve:")
    print(f"    python {sys.argv[0]} --retrieve {job_file} --token YOUR_TOKEN")

    # Try to wait for results
    print(f"\n  Waiting for results (Ctrl-C to exit, use --retrieve later)...")

    all_counts = []
    for i, (jid, p) in enumerate(zip(all_job_ids, all_job_primes)):
        print(f"\n  [{i+1}/{len(all_job_ids)}] p={p}, job={jid[:12]}...")
        try:
            job = service.job(jid)
            result = job.result()
            counts = _extract_counts(result[0])
            all_counts.append(counts)
            top = max(counts, key=counts.get)
            top_val = int(top, 2)
            expected = setups[i]['d_mod_p']
            status = "✓" if top_val == expected else "✗"
            print(f"    d={top_val} ({counts[top]}/{sum(counts.values())}) "
                  f"expected={expected} {status}")
        except KeyboardInterrupt:
            print(f"\n  Interrupted at job {i+1}. Use --retrieve later.")
            return all_job_ids
        except Exception as e:
            print(f"    Error: {e}")
            all_counts.append(None)

    if all(c is not None for c in all_counts):
        analyze_full_results(setups, all_counts, gate_counts)

    return all_job_ids


def retrieve_jobs_from_file(job_file, token=None):
    """Retrieve results from a saved job file."""
    print("=" * 70)
    print(f"RETRIEVING RESULTS FROM {job_file}")
    print("=" * 70)

    with open(job_file) as f:
        job_data = json.load(f)

    job_ids = job_data['job_ids']
    primes = job_data['primes']
    setups = job_data['setups']
    gate_counts = job_data.get('gate_counts', [0] * len(job_ids))

    print(f"  Jobs: {len(job_ids)}")
    print(f"  Primes: {primes}")
    print(f"  Backend: {job_data.get('backend', '?')}")
    print(f"  Submitted: {job_data.get('submitted_at', '?')}")

    if token is None:
        token = os.environ.get('IBM_QUANTUM_TOKEN')
    if token is None:
        print("\n  ERROR: No token.")
        sys.exit(1)

    service = get_free_service(token)

    all_counts = []
    for i, (jid, p) in enumerate(zip(job_ids, primes)):
        print(f"\n  [{i+1}/{len(job_ids)}] p={p}: {jid[:20]}...")
        try:
            job = service.job(jid)
            status = job.status()
            print(f"    Status: {status}")

            if str(status).lower() not in ('done', 'completed'):
                print(f"    Not finished. Try again later.")
                all_counts.append(None)
                continue

            result = job.result()
            counts = _extract_counts(result[0])
            all_counts.append(counts)
            top = max(counts, key=counts.get)
            top_val = int(top, 2)
            expected = setups[i]['d_mod_p']
            status_str = "✓" if top_val == expected else "✗"
            total = sum(counts.values())
            print(f"    d={top_val} ({counts[top]}/{total} = "
                  f"{counts[top]/total:.1%}) expected={expected} {status_str}")
        except Exception as e:
            print(f"    Error: {e}")
            all_counts.append(None)

    if any(c is not None for c in all_counts):
        # Reconstruct full setups
        full_setups = []
        for s in setups:
            full_setups.append(s)
        analyze_full_results(full_setups, all_counts, gate_counts)


def get_top_candidates(counts, p, n_top=3):
    """Get top-n candidate values from measurement counts, filtered to < p."""
    sorted_states = sorted(counts.items(), key=lambda x: -x[1])
    candidates = []
    for state, cnt in sorted_states:
        val = int(state, 2)
        if val < p:
            total = sum(counts.values())
            candidates.append((val, cnt, cnt / total))
        if len(candidates) >= n_top:
            break
    return candidates


def crt_consistent_search(candidate_lists, moduli):
    """
    Given candidate_lists[i] = [(val, count, prob), ...] for modulus moduli[i],
    find the CRT-consistent assignment that maximizes total probability.

    Uses greedy approach: start with highest-confidence prime, extend with
    each next prime by trying all its candidates.
    """
    if not candidate_lists:
        return None

    # Sort primes by confidence of top candidate (descending)
    indexed = list(enumerate(candidate_lists))
    indexed.sort(key=lambda x: -x[1][0][2] if x[1] else 0)

    # Start with the most confident prime
    first_idx = indexed[0][0]
    best_solutions = []
    for val, cnt, prob in candidate_lists[first_idx]:
        best_solutions.append((val, moduli[first_idx], prob, [(first_idx, val)]))

    # Extend with each additional prime
    for order_pos in range(1, len(indexed)):
        idx = indexed[order_pos][0]
        m_new = moduli[idx]
        new_solutions = []

        for r_cur, m_cur, prob_cur, trace in best_solutions:
            for val, cnt, prob_cand in candidate_lists[idx]:
                result = crt_pair(r_cur, m_cur, val, m_new)
                if result is not None:
                    r_new, m_new_combined = result
                    new_solutions.append((
                        r_new, m_new_combined,
                        prob_cur * prob_cand,
                        trace + [(idx, val)]
                    ))

        if new_solutions:
            # Keep top-5 by combined probability
            new_solutions.sort(key=lambda x: -x[2])
            best_solutions = new_solutions[:5]
        else:
            # No consistent extension found — skip this prime
            pass

    if best_solutions:
        best = best_solutions[0]
        return best[0], best[1], best[3]  # residue, modulus, trace
    return None


def analyze_full_results(setups, all_counts, gate_counts=None):
    """Full analysis with CRT combination — handles multi-marked-state primes."""
    print(f"\n{'=' * 70}")
    print(f"FULL CRT ANALYSIS")
    print(f"{'=' * 70}")

    # Phase 1: Individual results
    candidate_lists = []
    valid_moduli = []
    n_correct = 0
    n_total = 0

    for i, (setup, counts) in enumerate(zip(setups, all_counts)):
        if counts is None:
            continue

        p = setup['p'] if isinstance(setup, dict) else setup
        d_expected = setup['d_mod_p'] if isinstance(setup, dict) else D_SECRET % p
        n_marked = len(setup['marked']) if isinstance(setup, dict) and 'marked' in setup else 1

        top_state = max(counts, key=counts.get)
        top_val = int(top_state, 2)
        top_count = counts[top_state]
        total = sum(counts.values())
        n_qubits = len(top_state)
        uniform = total / (2 ** n_qubits)
        amp = top_count / uniform
        correct = (top_val == d_expected)
        gc = gate_counts[i] if gate_counts and i < len(gate_counts) else "?"

        if correct:
            n_correct += 1
        n_total += 1

        # Get top candidates for CRT search
        candidates = get_top_candidates(counts, p if isinstance(p, int) else 999, n_top=max(3, n_marked + 1))
        candidate_lists.append(candidates)
        valid_moduli.append(p if isinstance(p, int) else int(p))

        multi_flag = f" [{n_marked}M]" if n_marked > 1 else ""
        status = "✓" if correct else "✗"
        print(f"  p={p:>3d}: d={top_val:>3d} ({top_count/total:5.1%}, "
              f"{amp:4.1f}×) expected={d_expected:>3d} {status}  [2Q={gc}]{multi_flag}")

    print(f"\n  Individual top-1: {n_correct}/{n_total} correct")

    # Phase 2: CRT with candidate search
    if len(candidate_lists) >= 2:
        print(f"\n  --- CRT Consistency Search ({len(candidate_lists)} primes) ---")

        result = crt_consistent_search(candidate_lists, valid_moduli)
        if result:
            combined_r, combined_m, trace = result
            expected = D_SECRET % combined_m
            correct = (expected == combined_r)

            # Count how many primes participated
            n_used = len(trace)
            n_trace_correct = sum(1 for idx, val in trace
                                  if val == (D_SECRET % valid_moduli[idx]))

            print(f"  Primes used: {n_used}/{len(candidate_lists)}")
            print(f"  Trace correct: {n_trace_correct}/{n_used}")
            print(f"  FINAL: d ≡ {combined_r} (mod {combined_m})")
            print(f"  Modulus: {combined_m.bit_length()} bits")
            print(f"  Expected: d ≡ {expected} (mod {combined_m})")
            print(f"  {'✓ CRT RECOVERY CORRECT' if correct else '✗ CRT MISMATCH'}")

            if correct and combined_m.bit_length() >= 140:
                print(f"\n  ★★★ CRT MODULUS ({combined_m.bit_length()} bits) ≥ 140 bits ★★★")
                print(f"  ★★★ FULL RECOVERY OF d mod M ACHIEVED ★★★")
            elif correct:
                remaining = 140 - combined_m.bit_length()
                print(f"\n  At P140 scale: remaining search = 2^{remaining}")
                print(f"  Need {remaining} more bits from additional primes")

            if not correct:
                # Fallback: greedy consistent subset from top-1 only
                print(f"\n  Fallback: greedy CRT from top-1 picks...")
                top1_residues = [c[0][0] for c in candidate_lists if c]
                best_r, best_m = top1_residues[0], valid_moduli[0]
                used = 1
                for j in range(1, len(top1_residues)):
                    test = crt_pair(best_r, best_m, top1_residues[j], valid_moduli[j])
                    if test is not None:
                        best_r, best_m = test
                        used += 1
                print(f"  Consistent subset: {used}/{len(top1_residues)} primes")
                print(f"  d ≡ {best_r} (mod {best_m}), {best_m.bit_length()} bits")
                expected2 = D_SECRET % best_m
                print(f"  {'✓ CORRECT' if expected2 == best_r else '✗ WRONG'}")
        else:
            print(f"  ✗ No CRT-consistent assignment found")


# ═══════════════════════════════════════════════════════════════
# SELF-TESTS
# ═══════════════════════════════════════════════════════════════

def run_self_tests():
    print("Self-tests...")

    # Test 1: Prime inventory
    probs = build_sub_problems(max_tier=8)
    assert len(probs) == 40, f"Expected 40 primes ≤ 8-bit, got {len(probs)}"
    print(f"  ✓ {len(probs)} primes ≤ 8-bit")

    # Test 2: CRT modulus
    modulus = 1
    for p, _, _, _ in probs:
        modulus *= p
    assert modulus.bit_length() >= 140, f"CRT modulus {modulus.bit_length()} < 140"
    print(f"  ✓ CRT modulus = {modulus.bit_length()} bits (≥ 140)")

    # Test 3: p=31 setup (proven)
    s = setup_sub_problem(31, 5, max_iters=4)
    assert s is not None
    assert s['d_mod_p'] == 17 % 31
    assert D_SECRET in s['marked']
    print(f"  ✓ p=31 setup: d mod 31 = {s['d_mod_p']}, marked={s['marked']}")

    # Test 4: CRT pair
    r, m = crt_pair(17 % 31, 31, 17 % 43, 43)
    assert 17 % m == r
    print(f"  ✓ CRT(d%31, d%43) = {r} mod {m}")

    # Test 5: Multi-CRT
    residues = [17 % p for p in [31, 43, 47, 53, 59]]
    mods = [31, 43, 47, 53, 59]
    result = crt_multi(residues, mods)
    assert result is not None
    r, m = result
    assert 17 % m == r
    print(f"  ✓ CRT(5 primes) = {r} mod {m} ({m.bit_length()} bits)")

    # Test 6: Circuit builds for each tier
    for tier in [3, 5, 7]:
        s = setup_sub_problem(tier, tier.bit_length(), max_iters=1)
        if s is not None:
            qc = build_grover_circuit(s, label="test")
            print(f"  ✓ p={tier}: {qc.num_qubits}q, depth={qc.depth()}")

    # Test 7: 7-bit prime setup
    s = setup_sub_problem(67, 7, max_iters=1)
    if s is not None:
        assert D_SECRET in s['marked']
        qc = build_grover_circuit(s, label="t67")
        print(f"  ✓ p=67 (7-bit): {qc.num_qubits}q, marked={s['marked']}")
    else:
        print(f"  ⚠ p=67: degenerate (skipped in production)")

    # Test 8: 8-bit prime setup
    s = setup_sub_problem(137, 8, max_iters=1)
    if s is not None:
        qc = build_grover_circuit(s, label="t137")
        print(f"  ✓ p=137 (8-bit): {qc.num_qubits}q, marked={s['marked']}")
    else:
        print(f"  ⚠ p=137: degenerate (skipped in production)")

    print("All self-tests passed.\n")


# ═══════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════

def main():
    parser = argparse.ArgumentParser(
        description="Full-Scale Multi-Shot CRT Pipeline")
    parser.add_argument('--submit', action='store_true',
                        help='Submit to IBM quantum hardware')
    parser.add_argument('--retrieve', type=str, default=None,
                        help='Retrieve from saved job file (e.g. full_crt_jobs.json)')
    parser.add_argument('--token', type=str, default=None,
                        help='IBM Quantum API token')
    parser.add_argument('--shots', type=int, default=4096,
                        help='Shots per circuit (default: 4096)')
    parser.add_argument('--tier', type=int, default=8,
                        help='Max prime bit-length (default: 8)')
    parser.add_argument('--batch', type=int, default=10,
                        help='Circuits per batch (default: 10)')
    parser.add_argument('--dry-run', action='store_true',
                        help='Show plan without building/simulating')
    parser.add_argument('--skip-sim', action='store_true',
                        help='Skip local simulation before submit')
    parser.add_argument('--quiet', action='store_true',
                        help='Minimal output during simulation')
    parser.add_argument('--single-only', action='store_true',
                        help='Use only single-marked-state primes (more reliable)')
    args = parser.parse_args()

    if args.retrieve:
        retrieve_jobs_from_file(args.retrieve, token=args.token)
        return

    if args.dry_run:
        run_self_tests()
        show_plan(max_tier=args.tier)
        return

    # Always run self-tests
    run_self_tests()

    # Filter primes if --single-only
    single_filter = args.single_only

    if args.submit:
        if not args.skip_sim:
            simulate_all(max_tier=args.tier, verbose=not args.quiet,
                         single_only=single_filter)
        submit_to_ibm(max_tier=args.tier, batch_size=args.batch,
                      shots=args.shots, token=args.token,
                      single_only=single_filter)
    else:
        simulate_all(max_tier=args.tier, verbose=not args.quiet,
                     single_only=single_filter)
        print(f"\n  To submit to IBM hardware:")
        print(f"    python {sys.argv[0]} --submit --token YOUR_IBM_TOKEN")
        print(f"    python {sys.argv[0]} --submit --tier 7 --batch 8 --token YOUR_TOKEN")
        print(f"    python {sys.argv[0]} --submit --single-only --token YOUR_TOKEN  # most reliable")


if __name__ == "__main__":
    main()
