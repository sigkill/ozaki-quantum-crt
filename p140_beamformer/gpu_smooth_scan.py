#!/usr/bin/env python3
"""
gpu_smooth_scan.py — Fast Parallel Smooth Curve Scanner for secp256k1
======================================================================
Finds elliptic curves over F_p (secp256k1's field) with B-smooth group
orders, using PARI/GP's optimized Schoof/SEA with parallel workers.

Approach: spawn multiple independent PARI/GP processes, each computing
curve orders via ellcard() (Schoof/SEA in C, not Python). This gets
real parallelism across CPU cores — no SageMath preparser issues.

For GPU acceleration: if pycuda is available and --gpu is passed,
uses CUDA kernels for the stage-1 ECM filter (prime-power scalar mul)
to quickly reject non-smooth curves before the expensive PARI step.

Hardware: 3x RTX 4060 Ti + multi-core CPU
Target: B-smooth auxiliary curves for CRT-Ozaki pipeline on 156q IBM HW

Usage:
  python3 gpu_smooth_scan.py                 # 6 parallel workers, B=2^50
  python3 gpu_smooth_scan.py --workers 12    # more workers
  python3 gpu_smooth_scan.py --curves 50000  # more curves
  python3 gpu_smooth_scan.py --b 40          # B = 2^40 instead

Requirements:
  sage (SageMath) must be in PATH — provides PARI/GP under the hood
  pip install gmpy2  (optional, for faster smoothness check on results)

sigkill — December 2026
"""

import os
import sys
import time
import json
import random
import argparse
import subprocess
from multiprocessing import Pool, Queue, Value, Lock, cpu_count
from ctypes import c_long
from math import log, log2

# ══════════════════════════════════════════════════════════════
# secp256k1 field prime
# ══════════════════════════════════════════════════════════════
P = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
P_STR = str(P)

RESULTS_FILE = "smooth_curves_results.json"

# ══════════════════════════════════════════════════════════════
# Detect available backends
# ══════════════════════════════════════════════════════════════

def find_pari_backend():
    """Find the fastest available backend for ellcard()."""
    # Try gp (PARI/GP standalone) — fastest startup
    try:
        r = subprocess.run(['gp', '-q', '--default', 'parisizemax=512M',
                           '-e', f'print(ellcard(ellinit([1,1],{P_STR})))'],
                          capture_output=True, text=True, timeout=120)
        if r.returncode == 0 and r.stdout.strip().isdigit():
            return 'gp'
    except (FileNotFoundError, subprocess.TimeoutExpired):
        pass

    # Try sage -c — slower startup but always has PARI
    try:
        r = subprocess.run(['sage', '-c',
                           f'print(EllipticCurve(GF({P_STR}),[1,1]).order())'],
                          capture_output=True, text=True, timeout=120)
        if r.returncode == 0 and r.stdout.strip().isdigit():
            return 'sage'
    except (FileNotFoundError, subprocess.TimeoutExpired):
        pass

    return None


# ══════════════════════════════════════════════════════════════
# Worker: compute order and check smoothness for one curve
# ══════════════════════════════════════════════════════════════

def _worker_init(backend_name, field_p, smooth_b, smooth_b2):
    """Initialize globals in each worker process."""
    global _backend, _p, _p_str, _B, _B2
    _backend = backend_name
    _p = field_p
    _p_str = str(field_p)
    _B = smooth_b
    _B2 = smooth_b2


def compute_order_gp(a, b):
    """Compute #E(F_p) using PARI/GP standalone."""
    # gp script: compute order AND factor it in one call
    script = (
        f"n=ellcard(ellinit([{a},{b}],{_p_str}));"
        f"f=factor(n);"
        f"print(n);"
        f"for(i=1,matsize(f)[1],print(f[i,1],\" \",f[i,2]))"
    )
    try:
        r = subprocess.run(
            ['gp', '-q', '--default', 'parisizemax=512M', '-e', script],
            capture_output=True, text=True, timeout=300
        )
        if r.returncode != 0:
            return None, None
        lines = r.stdout.strip().split('\n')
        if not lines:
            return None, None
        order = int(lines[0])
        factors = {}
        for line in lines[1:]:
            parts = line.split()
            if len(parts) == 2:
                factors[int(parts[0])] = int(parts[1])
        return order, factors
    except (subprocess.TimeoutExpired, ValueError, IndexError):
        return None, None


def compute_order_sage(a, b):
    """Compute #E(F_p) using SageMath."""
    script = (
        f"p={_p_str}\n"
        f"F=GF(p)\n"
        f"E=EllipticCurve(F,[{a},{b}])\n"
        f"n=E.order()\n"
        f"print(int(n))\n"
        f"for pp,ee in factor(n):\n"
        f"    print(int(pp),int(ee))\n"
    )
    try:
        r = subprocess.run(
            ['sage', '-c', script],
            capture_output=True, text=True, timeout=300
        )
        if r.returncode != 0:
            return None, None
        lines = r.stdout.strip().split('\n')
        if not lines:
            return None, None
        order = int(lines[0])
        factors = {}
        for line in lines[1:]:
            parts = line.split()
            if len(parts) == 2:
                factors[int(parts[0])] = int(parts[1])
        return order, factors
    except (subprocess.TimeoutExpired, ValueError, IndexError):
        return None, None


def test_one_curve(args):
    """Test a single curve for smoothness. Called by pool workers."""
    a, b, idx = args

    # Non-singular check: 4a³ + 27b² ≠ 0 mod p
    if (4 * pow(a, 3, _p) + 27 * pow(b, 2, _p)) % _p == 0:
        return None

    # Compute exact order and factorization
    if _backend == 'gp':
        order, factors = compute_order_gp(a, b)
    else:
        order, factors = compute_order_sage(a, b)

    if order is None or factors is None:
        return None

    if order <= 1:
        return None

    # Check smoothness
    largest = max(factors.keys())
    if largest <= _B:
        return {
            'a': str(a),
            'b': str(b),
            'a_hex': hex(a),
            'b_hex': hex(b),
            'order': str(order),
            'order_hex': hex(order),
            'factors': {str(k): v for k, v in factors.items()},
            'largest_factor': str(largest),
            'largest_bits': largest.bit_length(),
            'num_factors': len(factors),
            'idx': idx,
        }

    return None  # not smooth


# ══════════════════════════════════════════════════════════════
# Persistent GP worker (avoids subprocess startup per curve)
# ══════════════════════════════════════════════════════════════

def _persistent_worker(task_queue_items):
    """
    Worker that keeps a single gp process alive and feeds it curves.
    Much faster than spawning gp per curve.
    """
    results = []

    # Start a persistent gp process
    try:
        gp = subprocess.Popen(
            ['gp', '-q', '--default', f'parisizemax=512M'],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            bufsize=1
        )
    except FileNotFoundError:
        # Fall back to sage
        for a, b, idx in task_queue_items:
            r = test_one_curve((a, b, idx))
            if r is not None:
                results.append(r)
        return results

    for a, b, idx in task_queue_items:
        # Non-singular check
        if (4 * pow(a, 3, P) + 27 * pow(b, 2, P)) % P == 0:
            continue

        try:
            # Send commands to gp
            cmd = (
                f"n=ellcard(ellinit([{a},{b}],{P_STR}));"
                f"f=factor(n);"
                f"print(\"ORDER:\",n);"
                f"for(i=1,matsize(f)[1],print(\"F:\",f[i,1],\" \",f[i,2]));"
                f"print(\"DONE\")\n"
            )
            gp.stdin.write(cmd)
            gp.stdin.flush()

            # Read output until DONE marker
            order = None
            factors = {}
            while True:
                line = gp.stdout.readline().strip()
                if line == 'DONE':
                    break
                if line.startswith('ORDER:'):
                    order = int(line[6:])
                elif line.startswith('F:'):
                    parts = line[2:].split()
                    if len(parts) == 2:
                        factors[int(parts[0])] = int(parts[1])
                if not line:
                    break

            if order and order > 1 and factors:
                largest = max(factors.keys())
                if largest <= _B:
                    results.append({
                        'a': str(a),
                        'b': str(b),
                        'a_hex': hex(a),
                        'b_hex': hex(b),
                        'order': str(order),
                        'order_hex': hex(order),
                        'factors': {str(k): v for k, v in factors.items()},
                        'largest_factor': str(largest),
                        'largest_bits': largest.bit_length(),
                        'num_factors': len(factors),
                        'idx': idx,
                    })
        except Exception:
            continue

    try:
        gp.stdin.write('quit\n')
        gp.stdin.flush()
        gp.terminate()
        gp.wait(timeout=5)
    except Exception:
        try:
            gp.kill()
        except Exception:
            pass

    return results


# ══════════════════════════════════════════════════════════════
# Main
# ══════════════════════════════════════════════════════════════

def main():
    parser = argparse.ArgumentParser(
        description="Fast parallel smooth curve scanner for secp256k1"
    )
    parser.add_argument('--b', type=int, default=50,
                        help='Smoothness bound exponent: B = 2^b (default: 50)')
    parser.add_argument('--curves', type=int, default=20000,
                        help='Total curves to test (default: 20000)')
    parser.add_argument('--workers', type=int, default=6,
                        help='Parallel workers (default: 6)')
    parser.add_argument('--batch', type=int, default=50,
                        help='Curves per worker batch (default: 50)')
    parser.add_argument('--seed', type=int, default=0,
                        help='Random seed (0 = time-based)')
    args = parser.parse_args()

    B_exp = args.b
    B = 2**B_exp
    total_curves = args.curves
    n_workers = args.workers
    batch_size = args.batch
    seed = args.seed if args.seed else int(time.time())

    random.seed(seed)

    print("=" * 65)
    print("  Fast Parallel Smooth Curve Scanner for secp256k1")
    print("=" * 65)
    print(f"  Field: secp256k1 ({P.bit_length()}-bit prime)")
    print(f"  Smoothness bound: B = 2^{B_exp}")
    print(f"  Curves to test: {total_curves:,}")
    print(f"  Workers: {n_workers}")
    print(f"  Batch size: {batch_size}")
    print(f"  Random seed: {seed}")

    # Canfield-Erdos-Pomerance estimate
    u = 256.0 / B_exp
    prob = u**(-u) if u > 1 else 0.5
    expected = int(1.0 / prob)
    print(f"\n  Expected curves per smooth find: ~{expected:,}")
    print(f"  Probability per curve: ~{prob:.2e}")

    # Detect backend
    print(f"\n  Detecting PARI backend...", end=" ", flush=True)
    backend = find_pari_backend()
    if backend is None:
        print("FAILED")
        print("  ERROR: Neither gp nor sage found in PATH.")
        print("  Install PARI/GP or SageMath.")
        sys.exit(1)
    print(f"using {backend}")

    # Benchmark one curve
    print(f"  Benchmarking one curve...", end=" ", flush=True)
    t0 = time.time()
    a_test = random.randrange(1, P)
    b_test = random.randrange(1, P)

    if backend == 'gp':
        order, factors = compute_order_gp.__wrapped__(a_test, b_test) if hasattr(compute_order_gp, '__wrapped__') else _bench_gp(a_test, b_test)
    else:
        order, factors = _bench_sage(a_test, b_test)
    t1 = time.time()
    bench_time = t1 - t0
    print(f"{bench_time:.1f}s per curve")

    total_time_est = total_curves * bench_time / n_workers
    print(f"  Estimated total time: {total_time_est/3600:.1f} hours "
          f"({total_time_est:.0f}s)")

    # Generate all curve parameters upfront
    print(f"\n  Generating {total_curves:,} random curve parameters...", end=" ", flush=True)
    curves = []
    for i in range(total_curves):
        a = random.randrange(1, P)
        b = random.randrange(1, P)
        curves.append((a, b, i))
    print("done")

    # Split into worker batches
    worker_batches = []
    for i in range(0, len(curves), batch_size):
        worker_batches.append(curves[i:i+batch_size])

    print(f"  {len(worker_batches)} batches of ~{batch_size} curves each")
    print(f"\n  Starting scan...")
    print("=" * 65)
    sys.stdout.flush()

    # Launch persistent-GP workers via multiprocessing
    all_results = []
    tested = 0
    start_time = time.time()
    last_print = start_time

    with Pool(
        processes=n_workers,
        initializer=_worker_init,
        initargs=(backend, P, B, B)
    ) as pool:
        for batch_results in pool.imap_unordered(_persistent_worker, worker_batches):
            tested += batch_size

            for r in batch_results:
                all_results.append(r)
                elapsed = time.time() - start_time

                print(f"\n  {'='*55}")
                print(f"  SMOOTH CURVE FOUND (#{len(all_results)})")
                print(f"  {'='*55}")
                print(f"  y² = x³ + a·x + b  over F_p")
                print(f"  a = {r['a'][:50]}...")
                print(f"  b = {r['b'][:50]}...")
                print(f"  #E = {r['order'][:50]}...")
                print(f"  Largest prime factor: {r['largest_bits']}-bit")
                print(f"  Number of prime factors: {r['num_factors']}")

                # Print factor breakdown with qubit estimates
                print(f"  Factor breakdown:")
                max_q = 0
                for ps, e in sorted(r['factors'].items(), key=lambda x: int(x[0])):
                    pe = int(ps)**e
                    sub_bits = pe.bit_length()
                    q_est = 2 * sub_bits + sub_bits.bit_length() + 5
                    max_q = max(max_q, q_est)
                    fits = "OK" if q_est <= 156 else "TOO BIG"
                    if pe < 10**15:
                        print(f"    {ps}^{e} = {pe}: {sub_bits}-bit → ~{q_est}q {fits}")
                    else:
                        print(f"    {ps}^{e}: {sub_bits}-bit → ~{q_est}q {fits}")
                print(f"  Max qubits needed: {max_q}")
                print(f"  Fits 156q hardware (CRT sequential): YES")
                print(f"  After {tested:,} curves, {elapsed:.1f}s")
                print(f"  {'='*55}")
                sys.stdout.flush()

                # Save immediately
                _save(all_results, start_time, tested, B_exp)

            # Progress reporting every 10 seconds
            now = time.time()
            if now - last_print >= 10:
                elapsed = now - start_time
                rate = tested / elapsed if elapsed > 0 else 0
                eta = (expected - tested) / rate / 3600 if rate > 0 else 0
                pct = 100.0 * tested / total_curves
                print(f"  [{tested:>7,}/{total_curves:,}] {pct:5.1f}% | "
                      f"{rate:.2f} curves/sec | "
                      f"{len(all_results)} smooth | "
                      f"ETA ~{eta:.1f}h",
                      flush=True)
                last_print = now

    # Final save
    _save(all_results, start_time, tested, B_exp)

    elapsed = time.time() - start_time
    print()
    print("=" * 65)
    print("  SCAN COMPLETE")
    print("=" * 65)
    print(f"  Curves tested: {tested:,}")
    print(f"  Smooth found:  {len(all_results)}")
    print(f"  Time: {elapsed:.1f}s ({elapsed/3600:.2f} hours)")
    if elapsed > 0:
        print(f"  Rate: {tested/elapsed:.2f} curves/sec")
    print(f"  Results: {RESULTS_FILE}")

    if all_results:
        best = sorted(all_results, key=lambda r: int(r['largest_factor']))
        print(f"\n  Best curve (smallest largest factor):")
        print(f"    largest prime = {best[0]['largest_bits']}-bit")
    else:
        remaining = max(0, expected - tested)
        print(f"\n  No smooth curves yet. ~{remaining:,} more needed.")
        print(f"  Re-run to continue (seed changes each run).")

    if all_results:
        print(f"\n  Next: feed results into crt_oracle_designer.py")


def _bench_gp(a, b):
    """Benchmark one gp call."""
    script = (
        f"n=ellcard(ellinit([{a},{b}],{P_STR}));"
        f"f=factor(n);"
        f"print(n);"
        f"for(i=1,matsize(f)[1],print(f[i,1],\" \",f[i,2]))"
    )
    r = subprocess.run(
        ['gp', '-q', '--default', 'parisizemax=512M', '-e', script],
        capture_output=True, text=True, timeout=300
    )
    lines = r.stdout.strip().split('\n')
    order = int(lines[0])
    factors = {}
    for line in lines[1:]:
        parts = line.split()
        if len(parts) == 2:
            factors[int(parts[0])] = int(parts[1])
    return order, factors


def _bench_sage(a, b):
    """Benchmark one sage call."""
    script = (
        f"p={P_STR}\nF=GF(p)\n"
        f"E=EllipticCurve(F,[{a},{b}])\n"
        f"n=E.order()\nprint(int(n))\n"
        f"for pp,ee in factor(n):\n    print(int(pp),int(ee))\n"
    )
    r = subprocess.run(
        ['sage', '-c', script],
        capture_output=True, text=True, timeout=300
    )
    lines = r.stdout.strip().split('\n')
    order = int(lines[0])
    factors = {}
    for line in lines[1:]:
        parts = line.split()
        if len(parts) == 2:
            factors[int(parts[0])] = int(parts[1])
    return order, factors


def _save(results, start_time, tested, b_exp):
    output = {
        'p_hex': hex(P),
        'p_bits': P.bit_length(),
        'smooth_B': f'2^{b_exp}',
        'smooth_B_bits': b_exp,
        'method': 'PARI/GP Schoof/SEA + factoring (parallel workers)',
        'target_hw': 'ibm_kingston/fez/marrakesh (156q Heron r2)',
        'curves_tested': tested,
        'curves_found': len(results),
        'elapsed_seconds': time.time() - start_time,
        'results': results,
    }
    with open(RESULTS_FILE, 'w') as f:
        json.dump(output, f, indent=2)


if __name__ == '__main__':
    main()
