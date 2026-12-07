#!/usr/bin/env python3
"""
pull_all_jobs.py — Retrieve all IBM Quantum job results from submission JSONs.

Reads one or more submission JSON files, extracts job_ids, pulls results
from IBM Quantum via QiskitRuntimeService, and saves a consolidated
results JSON with vote distributions, CRT computation, and candidate
expansion analysis.

Usage:
    python3 pull_all_jobs.py submissions.json [more_files.json ...]
    python3 pull_all_jobs.py --all-json   # reads every .json in cwd

Output:
    results_<timestamp>.json — full results with per-prime analysis

SAFETY: Uses YOUR_INSTANCE placeholder. Set INSTANCE below to your
free-tier instance name. Will NOT fall back to paid instances.
"""

import json
import sys
import os
import time
import math
from datetime import datetime, timezone
from collections import Counter
from pathlib import Path
from functools import reduce

# ═══════════════════════════════════════════════════════════════════
# SAFETY: Instance configuration
# ═══════════════════════════════════════════════════════════════════
INSTANCE = os.environ.get("IBM_INSTANCE", "YOUR_INSTANCE")
BLOCKED_INSTANCES = {"paid_instance_1", "paid_instance_2"}  # paid — NEVER use
CHANNEL = "ibm_quantum"

# ═══════════════════════════════════════════════════════════════════
# CRT utilities
# ═══════════════════════════════════════════════════════════════════

def extended_gcd(a, b):
    if b == 0:
        return a, 1, 0
    g, x, y = extended_gcd(b, a % b)
    return g, y, x - (a // b) * y


def crt_pair(r1, m1, r2, m2):
    """CRT for two congruences. Returns (residue, modulus) or (None, None)."""
    g = math.gcd(m1, m2)
    if (r1 - r2) % g != 0:
        return None, None
    lcm = m1 * m2 // g
    _, x, _ = extended_gcd(m1, m2)
    r = (r1 + m1 * ((r2 - r1) // g) * x) % lcm
    return r, lcm


def crt_list(residues, moduli):
    """CRT for a list of congruences."""
    r, m = residues[0], moduli[0]
    for i in range(1, len(residues)):
        r, m = crt_pair(r, m, residues[i], moduli[i])
        if m is None:
            return None, None
    return r, m


def hamming_distance(a, b):
    return bin(a ^ b).count('1')


def bit_flip_neighbors(val, n_bits, max_flips=2):
    """Generate all values within max_flips bit-flips of val."""
    neighbors = {val}
    for flip1 in range(n_bits):
        v1 = val ^ (1 << flip1)
        neighbors.add(v1)
        if max_flips >= 2:
            for flip2 in range(flip1 + 1, n_bits):
                neighbors.add(v1 ^ (1 << flip2))
    return neighbors


# ═══════════════════════════════════════════════════════════════════
# Parse submission JSONs
# ═══════════════════════════════════════════════════════════════════

def parse_submission_files(filepaths):
    """Parse one or more submission JSONs, extract all job entries."""
    all_objects = []
    for fp in filepaths:
        with open(fp) as f:
            content = f.read()
        decoder = json.JSONDecoder()
        idx = 0
        while idx < len(content):
            stripped = content[idx:].lstrip()
            if not stripped:
                break
            idx = len(content) - len(stripped)
            try:
                obj, end = decoder.raw_decode(content, idx)
                all_objects.append(obj)
                idx += end
            except json.JSONDecodeError:
                break
    return all_objects


def extract_job_ids(objects):
    """Extract all job_ids organized by source type."""
    jobs = {}  # job_id -> metadata

    for obj in objects:
        backend = obj.get("backend", "unknown")
        d_secret = obj.get("d_secret")
        timestamp = obj.get("timestamp", obj.get("submitted_at", ""))

        # Format 1: "jobs" -> { prime -> { bin -> [job entries] } }  (marrakesh binned)
        if "jobs" in obj and isinstance(obj["jobs"], dict):
            first_key = next(iter(obj["jobs"]), None)
            if first_key and isinstance(obj["jobs"][first_key], dict):
                for q_str, bins in obj["jobs"].items():
                    q = int(q_str)
                    for bin_str, entries in bins.items():
                        for entry in entries:
                            jid = entry.get("job_id")
                            if jid:
                                jobs[jid] = {
                                    "q": q,
                                    "bin": int(bin_str),
                                    "vote": entry.get("vote"),
                                    "2q_gates": entry.get("2q_gates"),
                                    "backend": backend,
                                    "source": "binned",
                                    "d_secret": d_secret,
                                    "timestamp": timestamp,
                                }

        # Format 2: "primes" -> { prime -> [job entries] }  (kingston per-prime)
        if "primes" in obj and isinstance(obj["primes"], dict):
            first_val = next(iter(obj["primes"].values()), None)
            if isinstance(first_val, list) and first_val and isinstance(first_val[0], dict):
                for q_str, entries in obj["primes"].items():
                    q = int(q_str)
                    for entry in entries:
                        jid = entry.get("job_id")
                        if jid:
                            jobs[jid] = {
                                "q": q,
                                "vote": entry.get("vote"),
                                "2q_gates": entry.get("2q_gates"),
                                "backend": backend,
                                "source": "per_prime",
                                "d_secret": d_secret,
                                "timestamp": timestamp,
                            }

        # Format 3: "job_ids" flat list (fez 40-prime, kingston 3-prime)
        if "job_ids" in obj and isinstance(obj["job_ids"], list):
            setups = obj.get("setups", [])
            primes_list = obj.get("primes", [])
            for i, jid in enumerate(obj["job_ids"]):
                meta = {
                    "backend": backend,
                    "source": "flat_list",
                    "d_secret": d_secret,
                    "timestamp": timestamp,
                    "job_index": i,
                }
                # Try to associate with a prime from setups
                if i < len(setups):
                    setup = setups[i]
                    meta["q"] = setup.get("p", setup.get("q"))
                    meta["d_mod_q"] = setup.get("d_mod_p", setup.get("d_mod_q"))
                    meta["marked"] = setup.get("marked", [])
                jobs[jid] = meta

        # Already-computed results (skip for pulling, but note them)
        if "results" in obj and isinstance(obj["results"], dict):
            print(f"  [INFO] Found pre-computed results block with "
                  f"{len(obj['results'])} primes")
            for q_str, res in obj["results"].items():
                q = int(q_str)
                print(f"    q={q:3d}: residue={res['residue']}, "
                      f"correct={res['correct']}, conf={res['confidence']:.0%}")

    return jobs


# ═══════════════════════════════════════════════════════════════════
# Pull results from IBM
# ═══════════════════════════════════════════════════════════════════

def pull_results(jobs_dict, batch_size=50, skip_pulled=True):
    """Pull job results from IBM Quantum. Returns {job_id: counts_dict}."""
    try:
        from qiskit_ibm_runtime import QiskitRuntimeService
    except ImportError:
        print("ERROR: qiskit_ibm_runtime not installed.")
        print("  pip install qiskit-ibm-runtime")
        sys.exit(1)

    # Safety check
    if INSTANCE in BLOCKED_INSTANCES:
        print(f"FATAL: Instance '{INSTANCE}' is in BLOCKED list. Exiting.")
        sys.exit(1)
    if INSTANCE == "YOUR_INSTANCE":
        print("ERROR: Set INSTANCE variable or IBM_INSTANCE env var to your "
              "free-tier instance name.")
        sys.exit(1)

    print(f"\nConnecting to IBM Quantum (instance={INSTANCE})...")
    service = QiskitRuntimeService(channel=CHANNEL, instance=INSTANCE)

    results = {}
    job_ids = list(jobs_dict.keys())
    total = len(job_ids)
    pulled = 0
    errors = 0
    pending = 0

    print(f"Pulling {total} jobs...")

    for i in range(0, total, batch_size):
        batch = job_ids[i:i + batch_size]
        for jid in batch:
            try:
                job = service.job(jid)
                status = job.status()

                if status.name == "DONE":
                    result = job.result()
                    # Extract counts from the result
                    if hasattr(result, '__getitem__') and len(result) > 0:
                        # PrimitiveResult format
                        pub_result = result[0]
                        if hasattr(pub_result, 'data'):
                            # Try to get counts/bitstrings
                            data = pub_result.data
                            if hasattr(data, 'c') and hasattr(data.c, 'get_counts'):
                                counts = data.c.get_counts()
                            elif hasattr(data, 'meas'):
                                counts = data.meas.get_counts()
                            else:
                                # Try generic approach
                                for attr_name in dir(data):
                                    attr = getattr(data, attr_name)
                                    if hasattr(attr, 'get_counts'):
                                        counts = attr.get_counts()
                                        break
                                else:
                                    counts = {"ERROR": f"cannot extract counts from {dir(data)}"}
                        else:
                            counts = dict(result[0].get_counts()) if hasattr(result[0], 'get_counts') else {"ERROR": "unknown format"}
                    elif hasattr(result, 'get_counts'):
                        counts = dict(result.get_counts())
                    elif hasattr(result, 'quasi_dists'):
                        counts = {str(k): v for k, v in result.quasi_dists[0].items()}
                    else:
                        counts = {"ERROR": f"unknown result type: {type(result)}"}

                    results[jid] = {
                        "status": "DONE",
                        "counts": counts,
                    }
                    pulled += 1
                elif status.name in ("QUEUED", "RUNNING", "VALIDATING"):
                    results[jid] = {"status": status.name}
                    pending += 1
                else:
                    results[jid] = {"status": status.name}
                    errors += 1

            except Exception as e:
                results[jid] = {"status": "ERROR", "error": str(e)}
                errors += 1

            # Progress
            done = pulled + errors + pending
            if done % 10 == 0 or done == total:
                print(f"  [{done}/{total}] pulled={pulled} pending={pending} "
                      f"errors={errors}", end="\r")

        # Rate limit courtesy
        if i + batch_size < total:
            time.sleep(1)

    print(f"\n  Done: {pulled} pulled, {pending} pending, {errors} errors")
    return results


# ═══════════════════════════════════════════════════════════════════
# Analyze results
# ═══════════════════════════════════════════════════════════════════

def analyze_results(jobs_dict, raw_results):
    """Analyze pulled results: majority vote, candidate expansion, CRT."""

    # Group by prime
    prime_votes = {}  # q -> list of (measured_value, counts_dict)
    for jid, meta in jobs_dict.items():
        if jid not in raw_results:
            continue
        res = raw_results[jid]
        if res.get("status") != "DONE":
            continue
        counts = res.get("counts", {})
        if not counts or "ERROR" in counts:
            continue

        q = meta.get("q")
        if q is None:
            continue

        # Find the peak measurement
        # counts is {bitstring: count}
        total_shots = sum(counts.values())
        peak_val = max(counts, key=counts.get)
        peak_count = counts[peak_val]

        # Convert bitstring to int
        if isinstance(peak_val, str):
            peak_int = int(peak_val, 2) if all(c in '01' for c in peak_val) else int(peak_val)
        else:
            peak_int = int(peak_val)

        if q not in prime_votes:
            prime_votes[q] = []
        prime_votes[q].append({
            "job_id": jid,
            "peak": peak_int,
            "peak_count": peak_count,
            "total_shots": total_shots,
            "enhancement": peak_count / (total_shots / (2 ** meta.get("n_qubits", math.ceil(math.log2(q)) + 1))) if total_shots > 0 else 0,
            "full_counts": counts,
        })

    # Per-prime majority vote
    print("\n" + "=" * 70)
    print("PER-PRIME MAJORITY VOTE ANALYSIS")
    print("=" * 70)

    majority_results = {}
    for q in sorted(prime_votes.keys()):
        votes = prime_votes[q]
        peaks = [v["peak"] for v in votes]
        counter = Counter(peaks)
        mode_val, mode_count = counter.most_common(1)[0]
        n_votes = len(votes)
        confidence = mode_count / n_votes

        d_secret = None
        for jid, meta in jobs_dict.items():
            if meta.get("q") == q and meta.get("d_secret") is not None:
                d_secret = meta["d_secret"]
                break

        expected = d_secret % q if d_secret is not None else None
        correct = (mode_val == expected) if expected is not None else None

        majority_results[q] = {
            "residue": mode_val,
            "confidence": confidence,
            "votes": n_votes,
            "majority_count": mode_count,
            "distribution": dict(counter),
            "expected": expected,
            "correct": correct,
        }

        status = "✓" if correct else ("✗" if correct is not None else "?")
        print(f"  q={q:3d}: residue={mode_val:4d}  conf={confidence:.0%}  "
              f"({mode_count}/{n_votes})  expected={expected}  {status}")
        if len(counter) > 1:
            top3 = counter.most_common(3)
            dist_str = ", ".join(f"{v}:{c}" for v, c in top3)
            print(f"         dist: {dist_str}")

    # Candidate expansion + CRT sieve
    print("\n" + "=" * 70)
    print("CANDIDATE EXPANSION + CRT SIEVE")
    print("=" * 70)

    n_bits_map = {q: math.ceil(math.log2(q)) + 1 for q in prime_votes}

    candidate_sets = {}
    for q, result in majority_results.items():
        n_bits = n_bits_map.get(q, 7)
        dist = result["distribution"]
        candidates = set()
        for val, count in dist.items():
            val = int(val)
            # Include the value and its bit-flip neighbors
            candidates.update(bit_flip_neighbors(val, n_bits, max_flips=2))
        # Filter to valid range [0, q-1]
        candidates = {c for c in candidates if 0 <= c < q}
        candidate_sets[q] = candidates
        print(f"  q={q:3d}: {len(candidates)} candidates from {len(dist)} "
              f"observed values")

    # CRT computation
    print("\n" + "=" * 70)
    print("CRT COMPUTATION")
    print("=" * 70)

    # Use high-confidence primes for CRT
    crt_primes = []
    crt_residues = []
    for q in sorted(majority_results.keys()):
        res = majority_results[q]
        if res["confidence"] >= 0.5:  # At least majority
            crt_primes.append(q)
            crt_residues.append(res["residue"])

    if crt_primes:
        r, m = crt_list(crt_residues, crt_primes)
        if m is not None:
            crt_bits = m.bit_length()
            print(f"  CRT from {len(crt_primes)} primes (conf >= 50%):")
            print(f"  d ≡ {r} (mod {m})")
            print(f"  CRT modulus: {crt_bits} bits")
            print(f"  Primes used: {crt_primes}")

            # For P140: remaining search
            remaining = 139 - crt_bits
            if remaining > 0:
                print(f"\n  P140 remaining search: 2^{remaining}")
                print(f"  Kangaroo: 2^{remaining/2:.1f} ops")
                if remaining <= 30:
                    print(f"  BRUTE FORCE: {2**remaining} candidates — "
                          f"trivial CPU enumeration")
            else:
                print(f"\n  CRT FULLY COVERS P140 search space!")
                print(f"  Direct solve: enumerate d = r + k*M for small k")
        else:
            print("  CRT FAILED — inconsistent residues")
    else:
        print("  No primes with >= 50% confidence")

    return {
        "majority_results": {str(q): r for q, r in majority_results.items()},
        "candidate_sets": {str(q): list(cs) for q, cs in candidate_sets.items()},
        "crt": {
            "residue": r if m else None,
            "modulus": m if m else None,
            "bits": m.bit_length() if m else 0,
            "primes_used": crt_primes,
        }
    }


# ═══════════════════════════════════════════════════════════════════
# Main
# ═══════════════════════════════════════════════════════════════════

def main():
    if len(sys.argv) < 2:
        print("Usage: python3 pull_all_jobs.py <submission.json> [...]")
        print("       python3 pull_all_jobs.py --all-json")
        print("       python3 pull_all_jobs.py --analyze-only <results.json>")
        sys.exit(1)

    # Collect input files
    if sys.argv[1] == "--all-json":
        filepaths = sorted(Path(".").glob("*.json"))
        print(f"Found {len(filepaths)} JSON files in cwd")
    elif sys.argv[1] == "--analyze-only":
        # Re-analyze a previously saved results file
        with open(sys.argv[2]) as f:
            saved = json.load(f)
        print(f"Loaded {len(saved.get('raw_results', {}))} raw results")
        analysis = analyze_results(saved["jobs"], saved["raw_results"])
        return
    else:
        filepaths = sys.argv[1:]

    # Parse all submissions
    print(f"Parsing {len(filepaths)} file(s)...")
    objects = parse_submission_files(filepaths)
    print(f"  Found {len(objects)} JSON objects")

    # Extract all job IDs
    jobs = extract_job_ids(objects)
    print(f"\n  Total unique jobs: {len(jobs)}")

    # Count by backend
    backends = Counter(m.get("backend", "?") for m in jobs.values())
    for b, c in backends.most_common():
        print(f"    {b}: {c} jobs")

    # Count by prime
    primes = Counter(m.get("q") for m in jobs.values() if m.get("q"))
    print(f"  Primes covered: {len(primes)}")
    print(f"    {sorted(primes.keys())}")

    # Pull results from IBM
    print("\n" + "=" * 70)
    print("PULLING RESULTS FROM IBM QUANTUM")
    print("=" * 70)
    raw_results = pull_results(jobs)

    # Save raw results
    ts = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S")
    outfile = f"results_{ts}.json"

    # Analyze
    analysis = analyze_results(jobs, raw_results)

    # Save everything
    output = {
        "timestamp": ts,
        "jobs": {jid: meta for jid, meta in jobs.items()},
        "raw_results": raw_results,
        "analysis": analysis,
    }

    # Convert non-serializable types
    class SafeEncoder(json.JSONEncoder):
        def default(self, obj):
            if isinstance(obj, set):
                return list(obj)
            return super().default(obj)

    with open(outfile, "w") as f:
        json.dump(output, f, indent=2, cls=SafeEncoder)
    print(f"\nResults saved to {outfile}")


if __name__ == "__main__":
    main()
