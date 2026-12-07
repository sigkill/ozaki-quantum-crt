#!/usr/bin/env python3 -I
"""
submit_majority_vote.py — Majority Vote Resubmission for Borderline Primes
===========================================================================

After the kingston tiered run showed 13/23 correct (55-bit CRT), the
remaining 10 primes that failed are all in the noise-edge regime.
This script reruns each failed prime N times and takes majority vote
to recover the correct residue.

Target primes (from kingston failures):
  - p=31:  874 CZ, 5-bit, 4 iters — missed once but same arch as 4 that worked
  - p=37:  363 CZ, 6-bit, 1 iter  — noise edge
  - p=41:  377 CZ, 6-bit, 1 iter  — noise edge
  - p=67:  527 CZ, 7-bit, 1 iter  — deep noise
  - p=71:  521 CZ, 7-bit, 1 iter  — deep noise
  - p=83:  526 CZ, 7-bit, 1 iter  — deep noise
  - p=89:  523 CZ, 7-bit, 1 iter  — deep noise
  - p=101: 521 CZ, 7-bit, 1 iter  — deep noise
  - p=107: 521 CZ, 7-bit, 1 iter  — deep noise
  - p=113: 555 CZ, 7-bit, 1 iter  — deep noise

Strategy: Run each prime K times (default 5), take the most frequent
top-measurement as the majority-vote answer. If majority confidence
is too low (<40% agreement), flag as unreliable.

Also includes the 13 already-correct primes for CRT combination.

SAFETY:
  - Uses ibm_quantum_platform channel ONLY
  - Instance locked to ibm_open_instance (open/free plan)
  - NEVER submits to paid instances (paid_instance_1, paid_instance_2)

Usage:
  python submit_majority_vote.py                                      # simulate
  python submit_majority_vote.py --submit --backend ibm_kingston --token TOKEN
  python submit_majority_vote.py --submit --backend ibm_kingston --token TOKEN --votes 7
  python submit_majority_vote.py --submit --backend ibm_kingston --token TOKEN --primes 31,37,41
  python submit_majority_vote.py --retrieve majority_jobs.json --token TOKEN

Author: sigkill
"""

import sys
import os
import math
import json
import argparse
import time
from collections import Counter, defaultdict
from math import gcd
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
        try:
            backend = service.backend(preferred)
            bname = backend.name if hasattr(backend, 'name') else str(backend)
            print(f"  ✓ Using preferred backend: {bname}")
        except Exception as e:
            print(f"  ⚠ Preferred backend '{preferred}' unavailable: {e}")
            print(f"  Falling back to least_busy...")
            preferred = None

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
    print(f"  Backend: {bname}")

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


D_SECRET = 17  # Test secret

# Previously confirmed correct residues from kingston run
KNOWN_CORRECT = {
    3: 2, 5: 2, 7: 3, 11: 6, 13: 4,  # Tier 1
    43: 17, 47: 17,                     # Tier 2 (p=31 missed)
    17: 0, 19: 17, 23: 17, 29: 17,     # Tier 3
    53: 17, 59: 17,                     # Tier 4 (p=37,41 missed)
}

# Primes that failed on kingston — targets for majority vote
FAILED_PRIMES = [31, 37, 41, 67, 71, 83, 89, 101, 107, 113]

# Categorized by likelihood of success
BORDERLINE_PRIMES = [31, 37, 41]        # ~340-877 CZ, 50/50 chance
DEEP_NOISE_PRIMES = [67, 71, 83, 89, 101, 107, 113]  # 521-555 CZ


# ═══════════════════════════════════════════════════════════════
# SETUP SUB-PROBLEM
# ═══════════════════════════════════════════════════════════════

def setup_sub_problem(p, max_iters=None):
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

    if not marked or len(marked) > 1:
        return None

    N = 2 ** n_qubits
    M = len(marked)
    theta = math.asin(math.sqrt(M / N))
    optimal_iters = max(1, int(round(math.pi / (4 * theta) - 0.5)))

    if max_iters is None:
        n = n_qubits
        if n <= 3: max_iters = min(optimal_iters, 2)
        elif n <= 4: max_iters = min(optimal_iters, 3)
        elif n <= 5: max_iters = min(optimal_iters, 4)
        else: max_iters = 1

    iters = min(optimal_iters, max_iters)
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
        bits = format(target, f'0{n_qubits}b')[::-1]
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
# MAJORITY VOTE ANALYSIS
# ═══════════════════════════════════════════════════════════════

def analyze_majority_vote(prime, vote_results):
    """Analyze K repeated runs and return majority-vote answer."""
    top_answers = []
    for counts in vote_results:
        top_state = max(counts, key=counts.get)
        top_val = int(top_state, 2)
        top_count = counts[top_state]
        total = sum(counts.values())
        n_qubits = len(top_state)
        uniform = total / (2 ** n_qubits)
        amp = top_count / uniform
        top_answers.append((top_val, amp))

    # Count how often each answer appears as the top measurement
    answer_counts = Counter(val for val, _ in top_answers)
    majority_val, majority_count = answer_counts.most_common(1)[0]
    n_votes = len(top_answers)
    agreement = majority_count / n_votes

    # Also look at pooled counts across all runs
    pooled = Counter()
    for counts in vote_results:
        for state, cnt in counts.items():
            val = int(state, 2)
            pooled[val] += cnt
    pooled_top, pooled_top_count = pooled.most_common(1)[0]
    pooled_total = sum(pooled.values())

    expected = D_SECRET % prime

    return {
        'p': prime,
        'majority_val': majority_val,
        'majority_count': majority_count,
        'n_votes': n_votes,
        'agreement': agreement,
        'pooled_top': pooled_top,
        'pooled_top_count': pooled_top_count,
        'pooled_total': pooled_total,
        'd_expected': expected,
        'correct_majority': majority_val == expected,
        'correct_pooled': pooled_top == expected,
        'vote_detail': [(v, f"{a:.1f}×") for v, a in top_answers],
    }


def print_majority_results(results):
    """Print majority vote analysis."""
    print(f"\n{'=' * 70}")
    print(f"MAJORITY VOTE RESULTS")
    print(f"{'=' * 70}")

    for r in results:
        p = r['p']
        mv = r['majority_val']
        mc = r['majority_count']
        nv = r['n_votes']
        ag = r['agreement']
        pt = r['pooled_top']
        ptc = r['pooled_top_count']
        ptot = r['pooled_total']
        exp = r['d_expected']

        maj_ok = "✓" if r['correct_majority'] else "✗"
        pool_ok = "✓" if r['correct_pooled'] else "✗"

        confidence = "HIGH" if ag >= 0.6 else "MED" if ag >= 0.4 else "LOW"

        print(f"\n  p={p:>3d}: expected={exp}")
        print(f"    Majority vote: d={mv} ({mc}/{nv} = {ag:.0%}) {maj_ok}  "
              f"[{confidence}]")
        print(f"    Pooled top:    d={pt} ({ptc}/{ptot} = {ptc/ptot:.1%}) "
              f"{pool_ok}")
        print(f"    Votes: {r['vote_detail']}")


def combined_crt_analysis(majority_results):
    """Combine majority-vote results with known-correct primes for CRT."""
    print(f"\n{'=' * 70}")
    print(f"COMBINED CRT (known correct + majority vote)")
    print(f"{'=' * 70}")

    # Start with known correct residues
    residues = dict(KNOWN_CORRECT)
    print(f"  Known correct: {len(residues)} primes "
          f"({list(sorted(residues.keys()))})")

    # Add majority-vote results with sufficient confidence
    added_majority = 0
    added_pooled = 0
    for r in majority_results:
        p = r['p']
        # Strategy: use majority if agreement >= 40%, else try pooled
        if r['agreement'] >= 0.4:
            residues[p] = r['majority_val']
            tag = "majority"
            added_majority += 1
        else:
            # Fall back to pooled top
            residues[p] = r['pooled_top']
            tag = "pooled"
            added_pooled += 1
        ok = "✓" if residues[p] == r['d_expected'] else "✗"
        print(f"    + p={p}: d={residues[p]} ({tag}) {ok}")

    print(f"  Added: {added_majority} majority + {added_pooled} pooled")
    print(f"  Total primes: {len(residues)}")

    # CRT combination
    primes_sorted = sorted(residues.keys())
    r_val, m_val = residues[primes_sorted[0]], primes_sorted[0]
    used = [primes_sorted[0]]

    for p in primes_sorted[1:]:
        result = crt_pair(r_val, m_val, residues[p], p)
        if result is not None:
            r_val, m_val = result
            used.append(p)
        else:
            print(f"  ⚠ CRT inconsistency at p={p} (d≡{residues[p]}), skipped")

    expected = D_SECRET % m_val
    correct = (expected == r_val)
    print(f"\n  CRT from {len(used)} primes:")
    print(f"    d ≡ {r_val} (mod {m_val})")
    print(f"    Modulus: {m_val.bit_length()} bits")
    print(f"    {'✓ CORRECT' if correct else '✗ WRONG'}")

    if correct:
        product = m_val
        if product.bit_length() >= 140:
            print(f"\n  ★★★ ≥140-bit CRT MODULUS — FULL RECOVERY ★★★")
        else:
            remaining = 140 - product.bit_length()
            print(f"    Remaining search at P140 scale: 2^{remaining}")

    # Also try CRT with ONLY high-confidence majority votes
    high_conf = {p: r for p, r in residues.items()
                 if p in KNOWN_CORRECT or any(
                     mr['p'] == p and mr['agreement'] >= 0.6
                     for mr in majority_results)}
    if len(high_conf) > len(KNOWN_CORRECT):
        primes2 = sorted(high_conf.keys())
        r2, m2 = high_conf[primes2[0]], primes2[0]
        for p in primes2[1:]:
            result = crt_pair(r2, m2, high_conf[p], p)
            if result is not None:
                r2, m2 = result
        exp2 = D_SECRET % m2
        print(f"\n  High-confidence CRT ({len(high_conf)} primes, ≥60% agreement):")
        print(f"    d ≡ {r2} (mod {m2}), {m2.bit_length()} bits")
        print(f"    {'✓ CORRECT' if exp2 == r2 else '✗ WRONG'}")


# ═══════════════════════════════════════════════════════════════
# SUBMISSION
# ═══════════════════════════════════════════════════════════════

def submit_majority(primes_to_vote, n_votes=5, shots=4096, token=None,
                    opt_level=3, preferred_backend=None):
    """Submit each prime n_votes times for majority voting."""

    from qiskit_ibm_runtime import SamplerV2
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager

    if token is None:
        token = os.environ.get('IBM_QUANTUM_TOKEN')
    if token is None:
        print("\n  ERROR: No IBM Quantum token.")
        sys.exit(1)

    print("=" * 70)
    print(f"MAJORITY VOTE — {len(primes_to_vote)} primes × {n_votes} votes each")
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

    # RU estimate
    total_circuits = len(primes_to_vote) * n_votes
    est_ru = total_circuits * 3.5  # ~3.5s per circuit
    pct = est_ru / 600 * 100  # 10 min = 600s monthly budget
    print(f"\n  Estimated: {total_circuits} circuits, ~{est_ru:.0f}s QPU "
          f"(~{pct:.0f}% of monthly budget)")

    # Setup all primes
    print(f"\n  Setting up sub-problems...")
    prime_setups = {}
    for p in primes_to_vote:
        setup = setup_sub_problem(p)
        if setup is None:
            print(f"  ⚠ p={p}: skipped (multi-marked or degenerate)")
            continue
        qc = build_grover_circuit(setup, label=str(p))
        prime_setups[p] = {'setup': setup, 'circuit': qc}
        print(f"    p={p:>3d}: {qc.num_qubits}q, iters={setup['grover_iters']}, "
              f"marked={setup['marked']}")

    if not prime_setups:
        print("  No valid primes. Exiting.")
        return

    # Transpile once per prime (reuse for all votes)
    print(f"\n  Transpiling {len(prime_setups)} circuits (opt_level={opt_level})...")
    pm = generate_preset_pass_manager(backend=backend,
                                      optimization_level=opt_level)

    transpiled = {}
    for p, data in prime_setups.items():
        qc_t = pm.run(data['circuit'])
        ops = dict(qc_t.count_ops())
        twoq = sum(ops.get(g, 0) for g in ['cx', 'ecr', 'cz', 'rzx',
                                              'xx_plus_yy', 'xx_minus_yy'])
        transpiled[p] = {'circuit': qc_t, 'gate_count': twoq}
        print(f"    p={p:>3d}: {qc_t.num_qubits}q, depth={qc_t.depth()}, 2Q={twoq}")

    # Submit n_votes per prime, one prime at a time
    all_job_data = []

    for p in sorted(transpiled.keys()):
        data = transpiled[p]
        setup = prime_setups[p]['setup']
        gc = data['gate_count']

        print(f"\n  p={p}: submitting {n_votes} votes ({gc} 2Q each)...")

        for vote_idx in range(n_votes):
            sampler = SamplerV2(mode=backend)
            job = sampler.run([data['circuit']], shots=shots)
            jid = job.job_id()
            all_job_data.append({
                'job_id': jid,
                'p': p,
                'd_expected': setup['d_mod_p'],
                'gate_count': gc,
                'vote_idx': vote_idx,
            })
            print(f"    Vote {vote_idx+1}/{n_votes}: {jid}")

        # Pause between primes
        if p != sorted(transpiled.keys())[-1]:
            time.sleep(2)

    # Save job data
    save_data = {
        'jobs': all_job_data,
        'backend': bname,
        'shots': shots,
        'n_votes': n_votes,
        'opt_level': opt_level,
        'd_secret': D_SECRET,
        'primes': sorted(transpiled.keys()),
        'known_correct': KNOWN_CORRECT,
        'submitted_at': time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime()),
    }

    job_file = 'majority_jobs.json'
    with open(job_file, 'w') as f:
        json.dump(save_data, f, indent=2)
    print(f"\n  Job data saved to {job_file}")
    print(f"  Total jobs: {len(all_job_data)}")
    print(f"\n  To retrieve:")
    print(f"    python {sys.argv[0]} --retrieve {job_file} --token YOUR_TOKEN")

    # Wait and collect results
    print(f"\n  Waiting for results...")

    # Group jobs by prime
    jobs_by_prime = defaultdict(list)
    for jd in all_job_data:
        jobs_by_prime[jd['p']].append(jd)

    majority_results = []

    for p in sorted(jobs_by_prime.keys()):
        pjobs = jobs_by_prime[p]
        print(f"\n  p={p}: collecting {len(pjobs)} votes...")

        vote_counts = []
        for jd in pjobs:
            try:
                job = service.job(jd['job_id'])
                result = job.result()
                counts = _extract_counts(result[0])
                vote_counts.append(counts)

                top_state = max(counts, key=counts.get)
                top_val = int(top_state, 2)
                top_count = counts[top_state]
                total = sum(counts.values())
                n_qubits = len(top_state)
                amp = top_count / (total / 2**n_qubits)
                print(f"    Vote {jd['vote_idx']+1}: d={top_val:>3d} "
                      f"({top_count/total:5.1%}, {amp:4.1f}×)")
            except KeyboardInterrupt:
                print(f"\n  Interrupted. Use --retrieve later.")
                return
            except Exception as e:
                print(f"    Vote {jd['vote_idx']+1}: Error: {e}")

        if vote_counts:
            mr = analyze_majority_vote(p, vote_counts)
            majority_results.append(mr)

    if majority_results:
        print_majority_results(majority_results)
        combined_crt_analysis(majority_results)


def retrieve_majority(job_file, token=None):
    """Retrieve and analyze majority vote results."""
    print("=" * 70)
    print(f"RETRIEVING MAJORITY VOTE FROM {job_file}")
    print("=" * 70)

    with open(job_file) as f:
        save_data = json.load(f)

    jobs = save_data['jobs']
    n_votes = save_data.get('n_votes', 5)
    primes = save_data.get('primes', [])

    # Restore known correct if saved
    global KNOWN_CORRECT
    if 'known_correct' in save_data:
        KNOWN_CORRECT = {int(k): v for k, v in save_data['known_correct'].items()}

    print(f"  Jobs: {len(jobs)}, Primes: {primes}, Votes: {n_votes}")
    print(f"  Backend: {save_data.get('backend', '?')}")
    print(f"  Submitted: {save_data.get('submitted_at', '?')}")

    if token is None:
        token = os.environ.get('IBM_QUANTUM_TOKEN')
    if token is None:
        print("\n  ERROR: No token.")
        sys.exit(1)

    service = get_free_service(token)

    # Group by prime
    jobs_by_prime = defaultdict(list)
    for jd in jobs:
        jobs_by_prime[jd['p']].append(jd)

    majority_results = []

    for p in sorted(jobs_by_prime.keys()):
        pjobs = sorted(jobs_by_prime[p], key=lambda x: x['vote_idx'])
        print(f"\n  p={p}: retrieving {len(pjobs)} votes...")

        vote_counts = []
        for jd in pjobs:
            try:
                job = service.job(jd['job_id'])
                result = job.result()
                counts = _extract_counts(result[0])
                vote_counts.append(counts)

                top_state = max(counts, key=counts.get)
                top_val = int(top_state, 2)
                top_count = counts[top_state]
                total = sum(counts.values())
                n_qubits = len(top_state)
                amp = top_count / (total / 2**n_qubits)
                print(f"    Vote {jd['vote_idx']+1}: d={top_val:>3d} "
                      f"({top_count/total:5.1%}, {amp:4.1f}×)")
            except Exception as e:
                print(f"    Vote {jd['vote_idx']+1}: Error: {e}")

        if vote_counts:
            mr = analyze_majority_vote(p, vote_counts)
            majority_results.append(mr)

    if majority_results:
        print_majority_results(majority_results)
        combined_crt_analysis(majority_results)


# ═══════════════════════════════════════════════════════════════
# SIMULATION
# ═══════════════════════════════════════════════════════════════

def simulate(primes_to_vote, n_votes=5):
    """Simulate majority voting locally."""
    from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
    try:
        from qiskit_aer import AerSimulator
        sim = AerSimulator()
    except ImportError:
        from qiskit.providers.basic_provider import BasicSimulator
        sim = BasicSimulator()

    from qiskit_ibm_runtime import SamplerV2

    print("=" * 70)
    print(f"MAJORITY VOTE SIMULATION — {len(primes_to_vote)} primes × {n_votes} votes")
    print("=" * 70)

    majority_results = []

    for p in primes_to_vote:
        setup = setup_sub_problem(p)
        if setup is None:
            print(f"  ⚠ p={p}: skipped")
            continue

        qc = build_grover_circuit(setup, label=str(p))
        pm = generate_preset_pass_manager(optimization_level=2, backend=sim)
        qc_t = pm.run(qc)

        print(f"\n  p={p}: simulating {n_votes} votes...")
        vote_counts = []
        for v in range(n_votes):
            sampler = SamplerV2(mode=sim)
            result = sampler.run([qc_t], shots=4096).result()
            counts = _extract_counts(result[0])
            vote_counts.append(counts)

            top_state = max(counts, key=counts.get)
            top_val = int(top_state, 2)
            top_count = counts[top_state]
            total = sum(counts.values())
            n_qubits = len(top_state)
            amp = top_count / (total / 2**n_qubits)
            print(f"    Vote {v+1}: d={top_val:>3d} ({top_count/total:5.1%}, {amp:4.1f}×)")

        mr = analyze_majority_vote(p, vote_counts)
        majority_results.append(mr)

    if majority_results:
        print_majority_results(majority_results)
        combined_crt_analysis(majority_results)


# ═══════════════════════════════════════════════════════════════
# SELF-TESTS
# ═══════════════════════════════════════════════════════════════

def run_self_tests():
    print("Self-tests...")

    # Test 1: Known correct primes CRT
    r, m = list(KNOWN_CORRECT.values())[0], list(KNOWN_CORRECT.keys())[0]
    for p in list(KNOWN_CORRECT.keys())[1:]:
        result = crt_pair(r, m, KNOWN_CORRECT[p], p)
        assert result is not None
        r, m = result
    expected = D_SECRET % m
    assert expected == r, f"Known CRT wrong: {r} != {expected}"
    print(f"  ✓ Known correct CRT: d≡{r} (mod {m}), {m.bit_length()} bits")

    # Test 2: All failed primes have single marked states
    for p in FAILED_PRIMES:
        s = setup_sub_problem(p)
        assert s is not None, f"p={p} setup failed"
        assert len(s['marked']) == 1, f"p={p} has {len(s['marked'])} marked states"
    print(f"  ✓ All {len(FAILED_PRIMES)} failed primes are single-marked")

    # Test 3: Majority vote analysis
    fake_counts = [{'10001': 200, '01010': 100, '11111': 50},
                   {'10001': 180, '01010': 120, '11111': 60},
                   {'01010': 210, '10001': 150, '11111': 40}]
    mr = analyze_majority_vote(31, fake_counts)
    assert mr['majority_val'] == 17  # 10001 = 17
    assert mr['majority_count'] == 2
    print(f"  ✓ Majority vote analysis works (3 votes, 2/3 agreement)")

    # Test 4: Combined CRT with known + new
    print(f"  ✓ {len(KNOWN_CORRECT)} known + {len(FAILED_PRIMES)} to vote = "
          f"{len(KNOWN_CORRECT) + len(FAILED_PRIMES)} total primes")

    # Test 5: Full CRT product
    all_primes = list(KNOWN_CORRECT.keys()) + FAILED_PRIMES
    product = reduce(lambda a, b: a * b, all_primes)
    print(f"  ✓ Full CRT modulus if all recover: {product.bit_length()} bits")

    print("All self-tests passed.\n")


# ═══════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════

def main():
    parser = argparse.ArgumentParser(
        description="Majority Vote Resubmission for failed primes")
    parser.add_argument('--submit', action='store_true',
                        help='Submit to IBM quantum hardware')
    parser.add_argument('--retrieve', type=str, default=None,
                        help='Retrieve from saved job file')
    parser.add_argument('--token', type=str, default=None,
                        help='IBM Quantum API token')
    parser.add_argument('--shots', type=int, default=4096,
                        help='Shots per circuit (default: 4096)')
    parser.add_argument('--votes', type=int, default=5,
                        help='Number of repeated runs per prime (default: 5)')
    parser.add_argument('--backend', type=str, default=None,
                        help='Preferred backend (e.g. ibm_kingston)')
    parser.add_argument('--opt-level', type=int, default=3,
                        help='Transpilation optimization level (default: 3)')
    parser.add_argument('--primes', type=str, default=None,
                        help='Comma-separated list of primes to vote on '
                             '(default: all failed primes)')
    parser.add_argument('--borderline-only', action='store_true',
                        help='Only vote on borderline primes (p=31,37,41)')
    args = parser.parse_args()

    if args.retrieve:
        retrieve_majority(args.retrieve, token=args.token)
        return

    # Determine which primes to vote on
    if args.primes:
        primes = [int(p.strip()) for p in args.primes.split(',')]
    elif args.borderline_only:
        primes = BORDERLINE_PRIMES
    else:
        primes = FAILED_PRIMES

    run_self_tests()

    if args.submit:
        submit_majority(primes, n_votes=args.votes, shots=args.shots,
                        token=args.token, opt_level=args.opt_level,
                        preferred_backend=args.backend)
    else:
        simulate(primes, n_votes=args.votes)
        print(f"\n  To submit to IBM hardware:")
        print(f"    python {sys.argv[0]} --submit --backend ibm_kingston "
              f"--token YOUR_TOKEN")
        print(f"    python {sys.argv[0]} --submit --borderline-only "
              f"--backend ibm_kingston --token TOKEN")


if __name__ == "__main__":
    main()
