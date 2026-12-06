#!/usr/bin/env sage -python
# multi_smooth_scan.sage -- Find multiple B-smooth auxiliary curves
# Target: 5 curves with B = 2^50
# Over secp256k1's field F_p
#
# Run: sage multi_smooth_scan.sage [start_seed]
#
# sigkill -- December 2026

import json, sys, time, os, hashlib

p = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
B = 2**50
TARGET = 5
RESULTS_FILE = "smooth_curves_multi.json"

def load_existing():
    if os.path.exists(RESULTS_FILE):
        with open(RESULTS_FILE) as f:
            return json.load(f)
    return []

def is_B_smooth(n, B):
    if n <= 1: return False, {}
    factors = {}
    d = 2
    temp = int(n)
    while d * d <= temp and d <= B:
        while temp % d == 0:
            factors[d] = factors.get(d, 0) + 1
            temp //= d
        d += 1 if d == 2 else 2
    if temp > 1:
        if temp > B:
            return False, {}
        factors[temp] = factors.get(temp, 0) + 1
    return True, factors

def scan(start_seed=0):
    existing = load_existing()
    found = len(existing)
    print(f"Loaded {found} existing smooth curves")
    if found >= TARGET:
        print(f"Already have {found} >= {TARGET} curves. Done!")
        return existing
    seed = start_seed
    tested = 0
    start_time = time.time()
    print(f"Scanning for {TARGET - found} more curves (seed start: {seed})...")
    while found < TARGET:
        h = hashlib.sha256(f"smooth_scan_v2_{seed}".encode()).digest()
        a = int.from_bytes(h, 'big') % p
        h2 = hashlib.sha256(f"smooth_scan_b_{seed}".encode()).digest()
        b = int.from_bytes(h2, 'big') % p
        disc = (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p
        if disc == 0:
            seed += 1
            continue
        try:
            E_sage = EllipticCurve(GF(p), [a, b])
            order = E_sage.order()
        except Exception:
            seed += 1
            continue
        tested += 1
        smooth, factors = is_B_smooth(int(order), int(B))
        if smooth and len(factors) >= 2:
            found += 1
            elapsed = time.time() - start_time
            rate = tested / max(elapsed, 0.01)
            schedule = []
            for pi, ei in sorted(factors.items()):
                sub_order = pi ** ei
                bits = sub_order.bit_length()
                if bits <= 25:
                    difficulty = "trivial_classical" if bits <= 10 else "easy_classical"
                else:
                    difficulty = "quantum_ipe"
                schedule.append({
                    "factor": f"{pi}^{ei} = {sub_order}" if ei > 1 else str(pi),
                    "bits": bits,
                    "est_qubits": 2 * bits + 9,
                    "difficulty": difficulty,
                })
            max_bits = max(s['bits'] for s in schedule)
            total_bits = sum(s['bits'] for s in schedule)
            curve_data = {
                "curve_index": found,
                "seed": seed,
                "a_dec": str(a),
                "b_dec": str(b),
                "order_dec": str(order),
                "factorization": {str(k): v for k, v in factors.items()},
                "sub_dlp_schedule": schedule,
                "max_factor_bits": max_bits,
                "total_bits_recovered": total_bits,
                "max_qubits_needed": 2 * max_bits + 9,
                "fits_156q_hardware": 2 * max_bits + 9 <= 156,
            }
            existing.append(curve_data)
            with open(RESULTS_FILE, 'w') as f:
                json.dump(existing, f, indent=2)
            print(f"\n  SMOOTH CURVE found #{found} (seed={seed}, after {tested} tested, {rate:.2f}/sec)")
            print(f"    Order factors: {len(factors)}")
            print(f"    Largest factor: {max_bits} bits")
            print(f"    Total CRT bits: {total_bits}")
            print(f"    Fits 156q: {2 * max_bits + 9 <= 156}")
        elif tested % 100 == 0:
            elapsed = time.time() - start_time
            rate = tested / max(elapsed, 0.01)
            print(f"  ... tested {tested} curves, found {found}/{TARGET}, {rate:.2f}/sec", end='\r')
        seed += 1
    elapsed = time.time() - start_time
    print(f"\nDone! Found {found} smooth curves in {elapsed:.1f}s ({tested} tested)")
    return existing

if __name__ == '__main__':
    start = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    scan(start)
