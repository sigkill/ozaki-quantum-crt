#!/usr/bin/env python3
"""
vast_smooth_scan.py — Long-Running Smooth Curve Scanner for Vast.ai / Remote Hosts
====================================================================================
Finds elliptic curves over F_p (secp256k1's field) with B-smooth group orders,
using PARI/GP's optimized Schoof/SEA with parallel persistent workers.

Designed for month-long runs on rented compute (Vast.ai, Lambda, etc.):
  - Checkpoint/resume: survives restarts, preemptions, crashes
  - Stream-generates curve params (no 48 GB memory for 1B curves)
  - Atomic saves: results file won't corrupt on kill
  - Graceful shutdown on SIGTERM/SIGINT (saves checkpoint before exit)
  - Status file for remote monitoring (tail -f scan_status.txt)
  - Tracks smoothness distribution (histogram of largest-factor sizes)

This is CPU-bound work (Schoof/SEA). GPUs don't help here.
Use --workers to match your CPU core count (auto-detected by default).

Usage:
  # First run:
  bash vast_setup.sh                                    # install PARI/GP
  screen -S scan
  python3 -I vast_smooth_scan.py --curves 1000000000    # auto-detects workers

  # Resume after restart/preemption:
  python3 -I vast_smooth_scan.py --resume

  # Monitor:
  tail -f scan_status.txt
  cat smooth_curves_results.json | python3 -m json.tool | head

Requirements:
  gp (PARI/GP) in PATH — apt-get install pari-gp

sigkill — December 2026
"""

import os
import sys
import time
import json
import random
import signal
import argparse
import tempfile
import subprocess
from multiprocessing import Pool, cpu_count
from math import log2
from datetime import datetime, timezone

# ══════════════════════════════════════════════════════════════
# Constants
# ══════════════════════════════════════════════════════════════
P = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
P_STR = str(P)

RESULTS_FILE = "smooth_curves_results.json"
CHECKPOINT_FILE = "scan_checkpoint.json"
STATUS_FILE = "scan_status.txt"
HISTOGRAM_FILE = "smooth_histogram.json"

# Global: path to gp binary (resolved at startup)
GP_BIN = None

# Global shutdown flag
_shutdown = False


def find_gp_binary():
    """Find the PARI/GP binary. Checks GP_PATH env, common Homebrew/Linux paths."""
    # 1. Explicit env var
    env_path = os.environ.get('GP_PATH')
    if env_path and os.path.isfile(env_path):
        return env_path

    # 2. Common install locations (avoids shell alias issues)
    candidates = [
        '/opt/homebrew/bin/gp',       # macOS Homebrew ARM
        '/usr/local/bin/gp',          # macOS Homebrew Intel / Linux manual
        '/opt/homebrew/bin/gp-2.19',  # versioned Homebrew
        '/usr/bin/gp',                # Linux apt
    ]
    for path in candidates:
        if os.path.isfile(path):
            return path

    # 3. Fall back to shutil.which (may hit aliases in some shells, but
    #    subprocess bypasses shell aliases anyway)
    import shutil
    found = shutil.which('gp')
    if found:
        return found

    return None


def _signal_handler(signum, frame):
    global _shutdown
    _shutdown = True
    sig_name = signal.Signals(signum).name if hasattr(signal, 'Signals') else str(signum)
    print(f"\n  [{sig_name}] Graceful shutdown requested — finishing current batch...",
          flush=True)


signal.signal(signal.SIGTERM, _signal_handler)
signal.signal(signal.SIGINT, _signal_handler)


# ══════════════════════════════════════════════════════════════
# Curve parameter generation (deterministic from seed + index)
# ══════════════════════════════════════════════════════════════

def generate_curve_batch(seed, start_idx, count):
    """Generate curve (a, b, idx) tuples deterministically from seed + index.
    Uses a separate RNG so the main process RNG isn't affected."""
    rng = random.Random(seed + start_idx)
    batch = []
    for i in range(count):
        a = rng.randrange(1, P)
        b = rng.randrange(1, P)
        batch.append((a, b, start_idx + i))
    return batch


# ══════════════════════════════════════════════════════════════
# Worker: persistent PARI/GP subprocess
# ══════════════════════════════════════════════════════════════

def _worker_init(smooth_b, gp_bin):
    global _B, _GP_BIN
    _B = smooth_b
    _GP_BIN = gp_bin


def _persistent_worker(task_queue_items):
    """
    Worker that keeps a single gp process alive and feeds it curves.
    Returns list of (smooth_result_or_None, largest_factor_bits_or_None) tuples.
    """
    results = []
    histogram_data = []  # (largest_factor_bits,) for every successfully tested curve

    try:
        gp = subprocess.Popen(
            [_GP_BIN, '-q', '--default', 'parisizemax=512M'],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            bufsize=1
        )
    except FileNotFoundError:
        print("  ERROR: gp not found. Install PARI/GP.", flush=True)
        return results, histogram_data

    for a, b, idx in task_queue_items:
        # Non-singular check
        if (4 * pow(a, 3, P) + 27 * pow(b, 2, P)) % P == 0:
            continue

        try:
            cmd = (
                f"n=ellcard(ellinit([{a},{b}],{P_STR}));"
                f"f=factor(n);"
                f"print(\"ORDER:\",n);"
                f"for(i=1,matsize(f)[1],print(\"F:\",f[i,1],\" \",f[i,2]));"
                f"print(\"DONE\")\n"
            )
            gp.stdin.write(cmd)
            gp.stdin.flush()

            order = None
            factors = {}
            deadline = time.time() + 300  # 5 min timeout per curve
            while time.time() < deadline:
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
                largest_bits = largest.bit_length()
                histogram_data.append(largest_bits)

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
                        'largest_bits': largest_bits,
                        'num_factors': len(factors),
                        'idx': idx,
                    })
        except Exception:
            continue

    # Shutdown gp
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

    return results, histogram_data


# ══════════════════════════════════════════════════════════════
# Atomic file writes
# ══════════════════════════════════════════════════════════════

def atomic_json_write(filepath, data):
    """Write JSON atomically: write to temp, then rename."""
    dirname = os.path.dirname(filepath) or '.'
    fd, tmp_path = tempfile.mkstemp(dir=dirname, suffix='.tmp', prefix='.scan_')
    try:
        with os.fdopen(fd, 'w') as f:
            json.dump(data, f, indent=2)
        os.rename(tmp_path, filepath)
    except Exception:
        try:
            os.unlink(tmp_path)
        except OSError:
            pass
        raise


def save_results(results, start_time, tested, b_exp, seed):
    """Save results atomically."""
    output = {
        'p_hex': hex(P),
        'p_bits': P.bit_length(),
        'smooth_B': f'2^{b_exp}',
        'smooth_B_bits': b_exp,
        'method': 'PARI/GP Schoof/SEA + factoring (parallel persistent workers)',
        'target_hw': 'ibm_kingston/fez/marrakesh (156q Heron r2)',
        'curves_tested': tested,
        'curves_found': len(results),
        'elapsed_seconds': time.time() - start_time,
        'seed': seed,
        'results': sorted(results, key=lambda r: int(r['largest_factor'])),
    }
    atomic_json_write(RESULTS_FILE, output)


def save_checkpoint(seed, curves_tested, total_curves, b_exp, start_time, results):
    """Save checkpoint for resume."""
    ckpt = {
        'seed': seed,
        'curves_tested': curves_tested,
        'total_curves': total_curves,
        'b_exp': b_exp,
        'wall_seconds_so_far': time.time() - start_time,
        'results_count': len(results),
        'timestamp': datetime.now(timezone.utc).isoformat(),
    }
    atomic_json_write(CHECKPOINT_FILE, ckpt)


def load_checkpoint():
    """Load checkpoint if it exists."""
    if not os.path.exists(CHECKPOINT_FILE):
        return None
    try:
        with open(CHECKPOINT_FILE) as f:
            return json.load(f)
    except (json.JSONDecodeError, IOError):
        return None


def load_existing_results():
    """Load existing results if they exist."""
    if not os.path.exists(RESULTS_FILE):
        return []
    try:
        with open(RESULTS_FILE) as f:
            data = json.load(f)
        return data.get('results', [])
    except (json.JSONDecodeError, IOError):
        return []


def update_status(tested, total, found, elapsed, rate, best_bits, histogram):
    """Write a human-readable status file for remote monitoring."""
    now = datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')
    pct = 100.0 * tested / total if total > 0 else 0
    eta_hours = (total - tested) / rate / 3600 if rate > 0 else float('inf')

    # Histogram summary: show counts for each bit range
    hist_lines = []
    if histogram:
        for bits in sorted(histogram.keys()):
            count = histogram[bits]
            bar = '█' * min(count, 50)
            hist_lines.append(f"    {bits:3d}-bit: {count:>8,}  {bar}")

    status = f"""Smooth Curve Scanner — Status
{'='*50}
  Updated:      {now}
  Progress:     {tested:>12,} / {total:,} ({pct:.2f}%)
  Smooth found: {found}
  Best (smallest largest factor): {best_bits}-bit
  Rate:         {rate:.2f} curves/sec ({rate*3600:.0f}/hour)
  Elapsed:      {elapsed/3600:.1f} hours
  ETA:          {eta_hours:.1f} hours ({eta_hours/24:.1f} days)
{'='*50}

Largest-factor distribution (all tested curves):
{chr(10).join(hist_lines) if hist_lines else '    (collecting data...)'}
"""
    try:
        with open(STATUS_FILE, 'w') as f:
            f.write(status)
    except IOError:
        pass


# ══════════════════════════════════════════════════════════════
# Main
# ══════════════════════════════════════════════════════════════

def main():
    parser = argparse.ArgumentParser(
        description="Long-running smooth curve scanner for secp256k1 (Vast.ai/remote)"
    )
    parser.add_argument('--b', type=int, default=50,
                        help='Smoothness bound exponent: B = 2^b (default: 50)')
    parser.add_argument('--curves', type=int, default=1_000_000_000,
                        help='Total curves to test (default: 1,000,000,000)')
    parser.add_argument('--workers', type=int, default=0,
                        help='Parallel workers (default: auto = nproc - 2)')
    parser.add_argument('--batch', type=int, default=100,
                        help='Curves per worker batch (default: 100)')
    parser.add_argument('--seed', type=int, default=0,
                        help='Random seed (0 = time-based)')
    parser.add_argument('--resume', action='store_true',
                        help='Resume from checkpoint')
    parser.add_argument('--save-every', type=int, default=5000,
                        help='Save checkpoint every N curves (default: 5000)')
    parser.add_argument('--gp-path', type=str, default='',
                        help='Full path to gp binary (overrides auto-detect)')
    args = parser.parse_args()

    B_exp = args.b
    B = 2**B_exp
    total_curves = args.curves
    batch_size = args.batch
    save_every = args.save_every

    # Auto-detect workers
    n_workers = args.workers
    if n_workers <= 0:
        n_workers = max(1, cpu_count() - 2)

    # Resume logic
    resume_from = 0
    all_results = []
    prior_wall = 0.0
    histogram = {}  # bits -> count

    if args.resume:
        ckpt = load_checkpoint()
        if ckpt:
            resume_from = ckpt['curves_tested']
            total_curves = ckpt['total_curves']
            B_exp = ckpt['b_exp']
            B = 2**B_exp
            prior_wall = ckpt.get('wall_seconds_so_far', 0)
            seed = ckpt['seed']
            all_results = load_existing_results()
            print(f"  Resuming from checkpoint: {resume_from:,} curves done, "
                  f"{len(all_results)} smooth found")
        else:
            print("  No checkpoint found — starting fresh")
            args.resume = False

    if not args.resume:
        seed = args.seed if args.seed else int(time.time() * 1000) % (2**31)

    # Load existing histogram if present
    if os.path.exists(HISTOGRAM_FILE):
        try:
            with open(HISTOGRAM_FILE) as f:
                loaded_hist = json.load(f)
            histogram = {int(k): v for k, v in loaded_hist.items()}
        except (json.JSONDecodeError, IOError):
            pass

    print("=" * 65)
    print("  Smooth Curve Scanner — Vast.ai / Remote Host Edition")
    print("=" * 65)
    print(f"  Field: secp256k1 ({P.bit_length()}-bit prime)")
    print(f"  Smoothness bound: B = 2^{B_exp}")
    print(f"  Curves to test: {total_curves:,} (starting at {resume_from:,})")
    print(f"  Workers: {n_workers} (of {cpu_count()} CPUs)")
    print(f"  Batch size: {batch_size}")
    print(f"  Seed: {seed}")
    print(f"  Checkpoint every: {save_every:,} curves")

    # Canfield-Erdos-Pomerance estimate
    u = 256.0 / B_exp
    prob = u**(-u) if u > 1 else 0.5
    expected_per_hit = int(1.0 / prob)
    remaining = total_curves - resume_from
    expected_hits = remaining * prob
    print(f"\n  Expected hit rate: ~1 per {expected_per_hit:,} curves")
    print(f"  Expected new hits from remaining: ~{expected_hits:,.0f}")

    # Find and verify gp binary
    global GP_BIN
    if args.gp_path:
        os.environ['GP_PATH'] = args.gp_path
    print(f"\n  Finding PARI/GP binary...", end=" ", flush=True)
    GP_BIN = find_gp_binary()
    if GP_BIN is None:
        print("FAILED")
        print("  ERROR: gp not found anywhere.")
        print("  macOS:  brew install pari")
        print("  Linux:  apt-get install pari-gp")
        print("  Or set: GP_PATH=/path/to/gp")
        sys.exit(1)
    print(f"found: {GP_BIN}")

    print(f"  Verifying...", end=" ", flush=True)
    try:
        # Light check: pipe a command into gp via stdin (more reliable than -e,
        # which on some macOS builds doesn't exit after the expression)
        r = subprocess.run(
            [GP_BIN, '-q'],
            input='print(2^256);\n\\q\n',
            capture_output=True, text=True, timeout=15
        )
        if r.returncode != 0 or not r.stdout.strip().isdigit():
            print("FAILED")
            print(f"  ERROR: {GP_BIN} not working (exit={r.returncode})")
            if r.stderr.strip():
                print(f"  stderr: {r.stderr.strip()[:200]}")
            sys.exit(1)
        print("OK")
    except subprocess.TimeoutExpired:
        print("FAILED (timeout)")
        sys.exit(1)

    # Benchmark
    print(f"  Benchmarking one curve...", end=" ", flush=True)
    rng_bench = random.Random(seed)
    a_test = rng_bench.randrange(1, P)
    b_test = rng_bench.randrange(1, P)
    t0 = time.time()
    bench_script = (
        f"default(parisizemax,\"512M\");"
        f"n=ellcard(ellinit([{a_test},{b_test}],{P_STR}));"
        f"print(n);\n\\q\n"
    )
    subprocess.run([GP_BIN, '-q'],
                   input=bench_script,
                   capture_output=True, text=True, timeout=300)
    bench_time = time.time() - t0
    effective_rate = n_workers / bench_time
    total_est_hours = remaining / effective_rate / 3600
    print(f"{bench_time:.1f}s per curve")
    print(f"  Estimated throughput: {effective_rate:.1f} curves/sec")
    print(f"  Estimated time for remaining {remaining:,}: {total_est_hours:.0f} hours "
          f"({total_est_hours/24:.1f} days)")

    print(f"\n  Starting scan...")
    print("=" * 65)
    sys.stdout.flush()

    # Main scan loop
    start_time = time.time()
    tested = resume_from
    last_save = tested
    last_status = time.time()

    best_bits = min((int(r['largest_bits']) for r in all_results), default=999)

    with Pool(processes=n_workers, initializer=_worker_init, initargs=(B, GP_BIN)) as pool:

        # Generate and submit batches on-the-fly
        cursor = resume_from
        pending_batches = []

        while cursor < total_curves and not _shutdown:
            # Generate a super-batch of work (enough for all workers)
            super_batch_size = n_workers * batch_size
            end = min(cursor + super_batch_size, total_curves)

            # Generate batches for the pool
            worker_batches = []
            for batch_start in range(cursor, end, batch_size):
                batch_end = min(batch_start + batch_size, end)
                batch = generate_curve_batch(seed, batch_start, batch_end - batch_start)
                worker_batches.append(batch)

            cursor = end

            # Process batches
            for batch_results, batch_histogram in pool.imap_unordered(
                _persistent_worker, worker_batches
            ):
                if _shutdown:
                    break

                tested += batch_size

                # Update histogram
                for bits in batch_histogram:
                    histogram[bits] = histogram.get(bits, 0) + 1

                # Process smooth curve hits
                for r in batch_results:
                    all_results.append(r)
                    bits = r['largest_bits']
                    is_new_best = bits < best_bits
                    best_bits = min(best_bits, bits)

                    marker = " ★ NEW BEST!" if is_new_best else ""
                    elapsed = time.time() - start_time + prior_wall

                    print(f"\n  {'='*55}")
                    print(f"  SMOOTH CURVE FOUND (#{len(all_results)}){marker}")
                    print(f"  {'='*55}")
                    print(f"  idx={r['idx']}, largest factor: {r['largest_bits']}-bit, "
                          f"{r['num_factors']} factors")
                    print(f"  Factors:", end="")
                    for ps, e in sorted(r['factors'].items(), key=lambda x: int(x[0])):
                        pe = int(ps)**e
                        print(f" {ps}^{e}" if e > 1 else f" {ps}", end="")
                    print()
                    print(f"  After {tested:,} curves, {elapsed/3600:.1f}h elapsed")
                    print(f"  {'='*55}")
                    sys.stdout.flush()

                    # Save immediately on any hit
                    save_results(all_results, start_time, tested, B_exp, seed)
                    save_checkpoint(seed, tested, total_curves, B_exp,
                                    start_time + prior_wall, all_results)

                # Periodic checkpoint
                if tested - last_save >= save_every:
                    save_checkpoint(seed, tested, total_curves, B_exp,
                                    start_time + prior_wall, all_results)
                    save_results(all_results, start_time, tested, B_exp, seed)
                    atomic_json_write(HISTOGRAM_FILE, histogram)
                    last_save = tested

                # Status update every 30 seconds
                now = time.time()
                if now - last_status >= 30:
                    elapsed = now - start_time + prior_wall
                    rate = (tested - resume_from) / (now - start_time) if now > start_time else 0
                    pct = 100.0 * tested / total_curves
                    eta_h = (total_curves - tested) / rate / 3600 if rate > 0 else 0

                    print(f"  [{tested:>12,}/{total_curves:,}] {pct:5.2f}% | "
                          f"{rate:.1f} c/s | "
                          f"{len(all_results)} smooth (best: {best_bits}b) | "
                          f"ETA {eta_h:.1f}h ({eta_h/24:.1f}d)",
                          flush=True)

                    update_status(tested, total_curves, len(all_results),
                                  elapsed, rate, best_bits, histogram)
                    last_status = now

    # Final save
    elapsed = time.time() - start_time + prior_wall
    save_results(all_results, start_time, tested, B_exp, seed)
    save_checkpoint(seed, tested, total_curves, B_exp,
                    start_time + prior_wall, all_results)
    atomic_json_write(HISTOGRAM_FILE, histogram)

    rate = (tested - resume_from) / (time.time() - start_time) if time.time() > start_time else 0
    update_status(tested, total_curves, len(all_results), elapsed, rate, best_bits, histogram)

    print()
    print("=" * 65)
    if _shutdown:
        print("  SCAN PAUSED (graceful shutdown)")
        print(f"  Resume with: python3 -I vast_smooth_scan.py --resume")
    else:
        print("  SCAN COMPLETE")
    print("=" * 65)
    print(f"  Curves tested: {tested:,}")
    print(f"  Smooth found:  {len(all_results)}")
    print(f"  Best largest factor: {best_bits}-bit")
    print(f"  Wall time: {elapsed/3600:.1f} hours ({elapsed/86400:.1f} days)")
    if rate > 0:
        print(f"  Rate: {rate:.1f} curves/sec ({rate*3600:.0f}/hour)")
    print(f"  Results: {RESULTS_FILE}")
    print(f"  Checkpoint: {CHECKPOINT_FILE}")
    print(f"  Status: {STATUS_FILE}")
    print(f"  Histogram: {HISTOGRAM_FILE}")

    if all_results:
        best = sorted(all_results, key=lambda r: int(r['largest_factor']))
        print(f"\n  Top 5 smoothest curves found:")
        for i, r in enumerate(best[:5]):
            print(f"    #{i+1}: {r['largest_bits']}-bit largest, "
                  f"{r['num_factors']} factors, idx={r['idx']}")

    print()


if __name__ == '__main__':
    main()
