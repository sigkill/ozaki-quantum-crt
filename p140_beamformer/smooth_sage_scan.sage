#!/usr/bin/env sage
"""
smooth_sage_scan.sage — Smooth Curve Scanner for secp256k1
============================================================
Finds elliptic curves over F_p (secp256k1's field) with B-smooth
group orders, using SageMath's optimized Schoof/SEA point counting.

Hardware target: 156-qubit Heron r2 (ibm_kingston, ibm_fez, ibm_marrakesh)
  With CRT-decomposed sequential channels, even 2^50-smooth works
  (each CRT channel is ~50-70 qubits regardless of sub-DLP size).

Usage:
  sage smooth_sage_scan.sage              # Full scan (2^50-smooth, recommended)
  sage smooth_sage_scan.sage fast         # Quick test (1000 curves only)
  sage smooth_sage_scan.sage medium       # Medium run (50K curves)

sigkill — December 2026
"""

import random, time, json, sys, os

# ══════════════════════════════════════════════════════════════
# Configuration
# ══════════════════════════════════════════════════════════════

# secp256k1 field prime
p = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F

# Parse mode
mode = os.environ.get("SCAN_MODE", "full").lower()
for arg in sys.argv[1:]:
    bare = arg.lstrip("-").lower()
    if bare in ("fast", "medium", "full"):
        mode = bare
        break

# B = 2^50 for all real scans — CRT sequential channels mean sub-DLP
# size doesn't set the qubit count; each CRT channel is ~50-70q.
B = Integer(2)**50

if mode == "fast":
    TOTAL_CURVES = 1000
    print("=== FAST MODE: 1,000 curves (pipeline validation) ===")
elif mode == "medium":
    TOTAL_CURVES = 50000
    print("=== MEDIUM MODE: 50,000 curves ===")
else:
    TOTAL_CURVES = 5000000
    print("=== FULL MODE: 5,000,000 curves ===")

RESULTS_FILE = "smooth_curves_results.json"
SAVE_INTERVAL = 50     # save results every N smooth finds
PROGRESS_INTERVAL = 100 # print progress every N curves tested

F = GF(p)
print(f"Field: secp256k1 ({p.nbits()}-bit prime)")
print(f"Smoothness bound: B = 2^50 ({B})")
print(f"Curves to scan: {TOTAL_CURVES:,}")

# Canfield-Erdos-Pomerance estimate
u = 256.0 / 50.0
prob = u**(-u)
expected = int(1.0 / prob)
hours_est = expected * 5.0 / 3600.0
print(f"Expected curves to find one: ~{expected:,}")
print(f"Estimated time (~5s/curve): ~{hours_est:,.1f} hours")
print("=" * 60)
sys.stdout.flush()

# ══════════════════════════════════════════════════════════════
# Scan
# ══════════════════════════════════════════════════════════════

random.seed(int(time.time()))
results = []
tested = 0
start = time.time()

for trial in range(TOTAL_CURVES):
    a = F.random_element()
    b = F.random_element()

    # Non-singular check: 4a^3 + 27b^2 != 0
    if 4*a**3 + 27*b**2 == 0:
        continue

    tested += 1

    try:
        E = EllipticCurve(F, [a, b])
        n = E.order()   # Schoof/SEA via PARI — the expensive step
    except Exception:
        continue

    if n <= 1:
        continue

    # Factor the order
    try:
        fac = factor(n)
    except Exception:
        continue

    largest_prime = max(pp for pp, _ in fac)

    # Check smoothness
    if largest_prime <= B:
        elapsed = time.time() - start

        result = {
            'a': str(a.lift()),
            'b': str(b.lift()),
            'order': str(n),
            'order_hex': hex(int(n)),
            'factors': {str(pp): int(ee) for pp, ee in fac},
            'largest_factor': str(largest_prime),
            'largest_bits': int(largest_prime).nbits(),
            'curves_tested': tested,
            'time_found': elapsed,
        }
        results.append(result)

        print(f"\n  *** SMOOTH CURVE FOUND (#{len(results)}) ***")
        print(f"      y^2 = x^3 + {a.lift()}*x + {b.lift()}  over F_p")
        print(f"      #E = {n}")
        print(f"      Largest prime: {largest_prime} ({int(largest_prime).nbits()} bits)")
        print(f"      Factors: {len(list(fac))} prime powers")
        for pp, ee in sorted(fac):
            sub_bits = int(pp**ee).bit_length()
            qubits_est = 2 * sub_bits + sub_bits.bit_length() + 5
            print(f"        {pp}^{ee} = {pp**ee}: {sub_bits}-bit sub-DLP -> ~{qubits_est}q")
        print(f"      After {tested} curves, {elapsed:.1f}s")
        print()
        sys.stdout.flush()

        # Save incrementally
        if len(results) % SAVE_INTERVAL == 0 or len(results) == 1:
            _save(results, start)

    # Progress
    if tested % PROGRESS_INTERVAL == 0:
        elapsed = time.time() - start
        rate = tested / elapsed if elapsed > 0 else 0
        eta = (expected - tested) / rate / 3600.0 if rate > 0 else 0
        print(f"  [{tested:>7,}] {rate:.2f} curves/sec | {len(results)} smooth | ETA ~{eta:.1f}h")
        sys.stdout.flush()

# ══════════════════════════════════════════════════════════════
# Save and report
# ══════════════════════════════════════════════════════════════

def _save(res, t0):
    output = {
        'p_hex': hex(p),
        'p_bits': int(p.nbits()),
        'smooth_B': str(B),
        'smooth_B_bits': 50,
        'mode': mode,
        'target_hw': 'ibm_kingston/fez/marrakesh (156q Heron r2)',
        'curves_found': len(res),
        'elapsed_seconds': time.time() - t0,
        'results': res,
    }
    with open(RESULTS_FILE, 'w') as f:
        json.dump(output, f, indent=2)

_save(results, start)

elapsed = time.time() - start
print()
print("=" * 60)
print(f"SCAN COMPLETE")
print(f"=" * 60)
print(f"  Curves tested: {tested:,}")
print(f"  Smooth found:  {len(results)}")
print(f"  Time: {elapsed:.1f}s ({elapsed/3600:.2f} hours)")
if elapsed > 0:
    print(f"  Rate: {tested/elapsed:.2f} curves/sec")
print(f"  Results: {RESULTS_FILE}")

if results:
    best = sorted(results, key=lambda r: int(r['largest_factor']))
    print(f"\n  Best curve (smallest largest factor):")
    print(f"    largest prime = {best[0]['largest_bits']}-bit")
    print(f"    order has {len(best[0]['factors'])} prime-power factors")

if not results:
    remaining = max(0, expected - tested)
    print(f"\n  No smooth curves yet. ~{remaining:,} more needed.")
    print(f"  Re-run to continue (random seed changes each run).")
else:
    print(f"\n  Next: feed results into crt_oracle_designer.py")
