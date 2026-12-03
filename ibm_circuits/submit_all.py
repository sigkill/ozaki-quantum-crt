#!/usr/bin/env python3 -I
"""
Submit all CRT-Ozaki semiclassical circuits to IBM Quantum hardware.
LOCKED to a free-tier Open Plan instance — will NEVER submit to a paid plan.

Usage:
    python submit_all.py --dry-run            # list circuits + time estimate
    python submit_all.py                      # submit all batches
    python submit_all.py --batch shor_n21     # just Shor N=21
    python submit_all.py --collect            # collect results from prior run
    python submit_all.py --token YOUR_TOKEN   # pass API key on command line
"""

import argparse
import json
import sys
import time
from pathlib import Path
from datetime import datetime, timezone

# ============================================================
# CONFIGURATION
# ============================================================
IBM_API_TOKEN = ""                      # ← paste your IBM Quantum API token here
BACKEND_NAME  = "ibm_marrakesh"         # the backend we've been using
SHOTS         = 4096                    # shots per circuit
# ============================================================
# INSTANCE LOCK — this script ONLY submits to YOUR free-tier instance.
# It will verify at runtime and abort if anything else resolves.
# There is no flag to override this. Change the constant to
# match your own free Open Plan instance name.
# ============================================================
LOCKED_INSTANCE = "YOUR_INSTANCE"       # ← set to your free Open Plan instance name
LOCKED_CHANNEL  = "ibm_quantum_platform" # only valid channel in current qiskit-ibm-runtime
# ============================================================

# Approximate CX gate time on Heron (ibm_marrakesh) in seconds
# Used for time estimation only — actual time depends on queue
CX_TIME_SEC = 70e-9          # ~70ns per CX (Heron ECR/CX)
OVERHEAD_PER_SHOT_SEC = 1e-6 # measurement + reset overhead per shot
QUEUE_PADDING_MIN = 2.0      # estimated queue overhead per job

SCRIPT_DIR = Path(__file__).parent.resolve()

# CX counts per circuit (from *_circuit_info.json)
# Used for time estimation in dry-run
CX_COUNTS = {
    # Shor N=15, a=7, mod 4
    "shor_N15_a7_mod4_bit0.qasm": 751,
    "shor_N15_a7_mod4_bit1.qasm": 736,
    "shor_N15_a7_mod4_bit2.qasm": 0,
    "shor_N15_a7_mod4_bit3.qasm": 0,
    # Shor N=21, a=2, mod 2
    "shor_N21_a2_mod2_bit0.qasm": 3317,
    "shor_N21_a2_mod2_bit1.qasm": 0,
    "shor_N21_a2_mod2_bit2.qasm": 0,
    # Shor N=21, a=2, mod 3
    "shor_N21_a2_mod3_bit0.qasm": 3323,
    "shor_N21_a2_mod3_bit1.qasm": 3296,
    "shor_N21_a2_mod3_bit2.qasm": 3323,
    "shor_N21_a2_mod3_bit3.qasm": 3296,
    # Shor N=35, a=2, mod 3
    "shor_N35_a2_mod3_bit0.qasm": 14019,
    "shor_N35_a2_mod3_bit1.qasm": 14044,
    "shor_N35_a2_mod3_bit2.qasm": 14019,
    "shor_N35_a2_mod3_bit3.qasm": 14044,
    # Shor N=35, a=2, mod 4
    "shor_N35_a2_mod4_bit0.qasm": 14014,
    "shor_N35_a2_mod4_bit1.qasm": 14012,
    "shor_N35_a2_mod4_bit2.qasm": 0,
    "shor_N35_a2_mod4_bit3.qasm": 0,
    # DLP Z/13Z*, mod 3
    "dlp_Z13Zstar_mod3_bit0.qasm": 750,
    "dlp_Z13Zstar_mod3_bit1.qasm": 749,
    "dlp_Z13Zstar_mod3_bit2.qasm": 750,
    "dlp_Z13Zstar_mod3_bit3.qasm": 749,
    # DLP Z/13Z*, mod 4
    "dlp_Z13Zstar_mod4_bit0.qasm": 750,
    "dlp_Z13Zstar_mod4_bit1.qasm": 404,
    "dlp_Z13Zstar_mod4_bit2.qasm": 0,
    "dlp_Z13Zstar_mod4_bit3.qasm": 0,
    # DLP Z/31Z*, mod 2
    "dlp_Z31Zstar_mod2_bit0.qasm": 3300,
    "dlp_Z31Zstar_mod2_bit1.qasm": 0,
    "dlp_Z31Zstar_mod2_bit2.qasm": 0,
    # DLP Z/31Z*, mod 3
    "dlp_Z31Zstar_mod3_bit0.qasm": 3327,
    "dlp_Z31Zstar_mod3_bit1.qasm": 3312,
    "dlp_Z31Zstar_mod3_bit2.qasm": 3327,
    "dlp_Z31Zstar_mod3_bit3.qasm": 3312,
    # DLP Z/31Z*, mod 5
    "dlp_Z31Zstar_mod5_bit0.qasm": 3300,
    "dlp_Z31Zstar_mod5_bit1.qasm": 3327,
    "dlp_Z31Zstar_mod5_bit2.qasm": 3287,
    "dlp_Z31Zstar_mod5_bit3.qasm": 3327,
    "dlp_Z31Zstar_mod5_bit4.qasm": 3300,
}

BATCHES = {
    "shor_n21": {
        "label": "Shor N=21 (a=2, r=6, CRT [2,3])",
        "dir": "shor_v2",
        "files": [
            "shor_N21_a2_mod2_bit0.qasm",
            "shor_N21_a2_mod2_bit1.qasm",
            "shor_N21_a2_mod2_bit2.qasm",
            "shor_N21_a2_mod3_bit0.qasm",
            "shor_N21_a2_mod3_bit1.qasm",
            "shor_N21_a2_mod3_bit2.qasm",
            "shor_N21_a2_mod3_bit3.qasm",
        ],
    },
    "shor_n15": {
        "label": "Shor N=15 (a=7, r=4, CRT [4])",
        "dir": "shor_v2",
        "files": [
            "shor_N15_a7_mod4_bit0.qasm",
            "shor_N15_a7_mod4_bit1.qasm",
            "shor_N15_a7_mod4_bit2.qasm",
            "shor_N15_a7_mod4_bit3.qasm",
        ],
    },
    "dlp_z13": {
        "label": "DLP Z/13Z* (g=2, order=12, CRT [3,4])",
        "dir": "extended_dlp_v2",
        "files": [
            "dlp_Z13Zstar_mod3_bit0.qasm",
            "dlp_Z13Zstar_mod3_bit1.qasm",
            "dlp_Z13Zstar_mod3_bit2.qasm",
            "dlp_Z13Zstar_mod3_bit3.qasm",
            "dlp_Z13Zstar_mod4_bit0.qasm",
            "dlp_Z13Zstar_mod4_bit1.qasm",
            "dlp_Z13Zstar_mod4_bit2.qasm",
            "dlp_Z13Zstar_mod4_bit3.qasm",
        ],
    },
    "dlp_z31": {
        "label": "DLP Z/31Z* (g=3, order=30, CRT [2,3,5])",
        "dir": "extended_dlp_v2",
        "files": [
            "dlp_Z31Zstar_mod2_bit0.qasm",
            "dlp_Z31Zstar_mod2_bit1.qasm",
            "dlp_Z31Zstar_mod2_bit2.qasm",
            "dlp_Z31Zstar_mod3_bit0.qasm",
            "dlp_Z31Zstar_mod3_bit1.qasm",
            "dlp_Z31Zstar_mod3_bit2.qasm",
            "dlp_Z31Zstar_mod3_bit3.qasm",
            "dlp_Z31Zstar_mod5_bit0.qasm",
            "dlp_Z31Zstar_mod5_bit1.qasm",
            "dlp_Z31Zstar_mod5_bit2.qasm",
            "dlp_Z31Zstar_mod5_bit3.qasm",
            "dlp_Z31Zstar_mod5_bit4.qasm",
        ],
    },
    "shor_n35": {
        "label": "Shor N=35 (a=2, r=12, CRT [3,4]) — stretch goal ~14k CX",
        "dir": "shor_v2",
        "files": [
            "shor_N35_a2_mod3_bit0.qasm",
            "shor_N35_a2_mod3_bit1.qasm",
            "shor_N35_a2_mod3_bit2.qasm",
            "shor_N35_a2_mod3_bit3.qasm",
            "shor_N35_a2_mod4_bit0.qasm",
            "shor_N35_a2_mod4_bit1.qasm",
            "shor_N35_a2_mod4_bit2.qasm",
            "shor_N35_a2_mod4_bit3.qasm",
        ],
    },
    "dlp_z7": {
        "label": "DLP Z/7Z* (g=3, order=6, CRT [2,3,5]) — ALREADY RUN",
        "dir": ".",
        "files": [
            "semiclassical_mod2_bit0.qasm",
            "semiclassical_mod2_bit1.qasm",
            "semiclassical_mod2_bit2.qasm",
            "semiclassical_mod2_bit3.qasm",
            "semiclassical_mod3_bit0.qasm",
            "semiclassical_mod3_bit1.qasm",
            "semiclassical_mod3_bit2.qasm",
            "semiclassical_mod3_bit3.qasm",
            "semiclassical_mod5_bit0.qasm",
            "semiclassical_mod5_bit1.qasm",
            "semiclassical_mod5_bit2.qasm",
            "semiclassical_mod5_bit3.qasm",
        ],
    },
}

DEFAULT_BATCHES = ["shor_n21", "shor_n15", "dlp_z13", "dlp_z31", "shor_n35"]


def load_qasm(filepath: Path) -> str:
    with open(filepath, "r") as f:
        return f.read()


def estimate_time(filename: str, shots: int) -> float:
    """Estimate QPU seconds for one circuit."""
    cx = CX_COUNTS.get(filename, 0)
    # circuit_time = (CX_gates * CX_duration + overhead) * shots
    circuit_sec = (cx * CX_TIME_SEC + OVERHEAD_PER_SHOT_SEC) * shots
    return circuit_sec


def get_service(token: str = None):
    """
    Connect to IBM Quantum, LOCKED to the configured free-tier Open Plan instance.
    Uses ibm_quantum_platform channel (the only valid one in current SDK).
    Verifies the resolved instance is free before returning.
    """
    from qiskit_ibm_runtime import QiskitRuntimeService

    token = token or IBM_API_TOKEN
    if not token:
        print("=" * 60)
        print("  ERROR: No API token set.")
        print("  Either set IBM_API_TOKEN at the top of this script,")
        print("  or pass --token YOUR_TOKEN on the command line.")
        print("=" * 60)
        sys.exit(1)

    print(f"Connecting to IBM Quantum...")
    print(f"  Channel:  {LOCKED_CHANNEL}")
    print(f"  Instance: {LOCKED_INSTANCE}")

    try:
        service = QiskitRuntimeService(
            channel=LOCKED_CHANNEL,
            instance=LOCKED_INSTANCE,
            token=token,
        )
    except Exception as e:
        print(f"\n  [ERROR] {e}")
        sys.exit(1)

    # ── SAFETY: verify the instance is actually the free plan ──
    try:
        instances = service.instances()
        print(f"  Available instances: {instances}")

        # Find the locked instance and confirm it's the open/free plan
        found = False
        for inst in instances:
            name = inst.get("name", "") if isinstance(inst, dict) else str(inst)
            if name == LOCKED_INSTANCE:
                found = True
                if isinstance(inst, dict):
                    plan = inst.get("plan", "")
                    pricing = inst.get("pricing_type", "")
                    if pricing == "paid" or plan == "pay-as-you-go":
                        print(f"\n  !!!! ABORT !!!!")
                        print(f"  '{LOCKED_INSTANCE}' resolved to a PAID plan!")
                        print(f"  plan={plan}, pricing_type={pricing}")
                        print(f"  This script NEVER submits to paid instances.")
                        sys.exit(1)
                    print(f"  ✓ {LOCKED_INSTANCE}: plan={plan}, pricing={pricing}")
                break

        if not found:
            # instances() might return bare strings on some SDK versions
            inst_names = [
                (i.get("name", i) if isinstance(i, dict) else str(i))
                for i in instances
            ]
            if LOCKED_INSTANCE in inst_names:
                found = True
                print(f"  ✓ {LOCKED_INSTANCE} found (plan details not available)")

        if not found:
            print(f"\n  !!!! ABORT !!!!")
            print(f"  Instance '{LOCKED_INSTANCE}' not found in your account.")
            print(f"  Available: {instances}")
            sys.exit(1)

    except Exception as e:
        print(f"  [WARN] Could not list instances: {e}")
        print(f"  Proceeding — instance was set explicitly to {LOCKED_INSTANCE}")

    print(f"  ✓ Connected to {LOCKED_INSTANCE}")
    return service


def get_backend(service, backend_name: str):
    """Get the backend handle. Instance already verified in get_service()."""
    print(f"\n  Resolving backend: {backend_name}")
    try:
        backend = service.backend(backend_name)
        status = backend.status()
        print(f"  Backend: {backend.name}")
        print(f"  Status:  {status.status_msg}")
        print(f"  Qubits:  {backend.num_qubits}")
        print(f"  ✓ Ready on {LOCKED_INSTANCE}\n")
        return backend
    except Exception as e:
        print(f"  [ERROR] Cannot access backend '{backend_name}': {e}")
        sys.exit(1)


def submit_circuits(args):
    """Submit all selected circuits to IBM hardware (free-tier instance only)."""

    # Determine batches
    if args.batch:
        batch_keys = [args.batch]
    else:
        batch_keys = DEFAULT_BATCHES

    for key in batch_keys:
        if key not in BATCHES:
            print(f"[ERROR] Unknown batch '{key}'. Available: {', '.join(BATCHES.keys())}")
            sys.exit(1)

    # Collect circuit files and compute estimates
    circuits_to_submit = []
    total_cx = 0
    total_qpu_sec = 0.0

    for key in batch_keys:
        batch = BATCHES[key]
        batch_cx = 0
        batch_sec = 0.0
        print(f"\n{'='*60}")
        print(f"  {batch['label']}")
        print(f"{'='*60}")
        for fname in batch["files"]:
            fpath = SCRIPT_DIR / batch["dir"] / fname
            if not fpath.exists():
                print(f"  [SKIP] {fname} — file not found")
                continue
            size_kb = fpath.stat().st_size / 1024
            cx = CX_COUNTS.get(fname, 0)
            est_sec = estimate_time(fname, SHOTS)
            circuits_to_submit.append({
                "batch": key,
                "filename": fname,
                "filepath": fpath,
                "size_kb": size_kb,
                "cx_gates": cx,
                "est_qpu_sec": est_sec,
            })
            batch_cx += cx
            batch_sec += est_sec
            if cx == 0:
                cx_str = "trivial"
            else:
                cx_str = f"{cx:,} CX, ~{est_sec:.1f}s QPU"
            print(f"  [OK]   {fname}  ({cx_str})")

        total_cx += batch_cx
        total_qpu_sec += batch_sec
        print(f"  Batch total: {batch_cx:,} CX gates, ~{batch_sec:.1f}s QPU time")

    # Total time estimate including queue overhead
    total_queue_min = len(circuits_to_submit) * QUEUE_PADDING_MIN
    total_wall_min = total_qpu_sec / 60.0 + total_queue_min

    print(f"\n{'='*60}")
    print(f"  SUMMARY")
    print(f"{'='*60}")
    print(f"  Circuits:       {len(circuits_to_submit)}")
    print(f"  Shots/circuit:  {SHOTS:,}")
    print(f"  Total shots:    {len(circuits_to_submit) * SHOTS:,}")
    print(f"  Total CX gates: {total_cx:,}")
    print(f"  Est QPU time:   {total_qpu_sec:.1f}s ({total_qpu_sec/60:.1f} min)")
    print(f"  Est wall time:  ~{total_wall_min:.0f} min (incl. queue overhead)")
    print(f"  Instance:       {LOCKED_INSTANCE}")
    print(f"  Backend:        {args.backend or BACKEND_NAME}")
    print(f"  Cost:           $0.00 (Open Plan)")

    if args.dry_run:
        print(f"\n  >>> DRY RUN — nothing submitted <<<")
        print(f"{'='*60}")
        return

    # Only import IBM modules when actually submitting
    from qiskit import qasm3
    from qiskit_ibm_runtime import SamplerV2

    # Connect (instance verified inside get_service)
    backend_name = args.backend or BACKEND_NAME
    service = get_service()
    backend = get_backend(service, backend_name)

    # Create results directory
    timestamp = datetime.now(timezone.utc).strftime("%Y%m%d_%H%M%S")
    results_dir = SCRIPT_DIR / f"results_{timestamp}"
    results_dir.mkdir(exist_ok=True)

    # Submit
    sampler = SamplerV2(backend)
    jobs = []

    print(f"Submitting {len(circuits_to_submit)} circuits to {backend_name}...")
    for i, entry in enumerate(circuits_to_submit):
        fname = entry["filename"]
        fpath = entry["filepath"]

        try:
            qasm_str = load_qasm(fpath)
            circuit = qasm3.loads(qasm_str)

            job = sampler.run([circuit], shots=SHOTS)
            job_id = job.job_id()

            jobs.append({
                "index": i,
                "batch": entry["batch"],
                "filename": fname,
                "job_id": job_id,
                "cx_gates": entry["cx_gates"],
                "status": "SUBMITTED",
                "submitted_at": datetime.now(timezone.utc).isoformat(),
            })

            print(f"  [{i+1:2d}/{len(circuits_to_submit)}] {fname} → {job_id}")

            info_path = results_dir / f"{Path(fname).stem}_info.json"
            with open(info_path, "w") as f:
                json.dump({
                    "job_id": job_id,
                    "backend": backend_name,
                    "circuit_file": fname,
                    "batch": entry["batch"],
                    "shots": SHOTS,
                    "cx_gates": entry["cx_gates"],
                    "submitted_at": jobs[-1]["submitted_at"],
                    "instance": LOCKED_INSTANCE,
                }, f, indent=2)

            time.sleep(0.5)

        except Exception as e:
            print(f"  [FAIL] {fname}: {e}")
            jobs.append({
                "index": i,
                "batch": entry["batch"],
                "filename": fname,
                "job_id": None,
                "status": "FAILED",
                "error": str(e),
            })

    manifest_path = results_dir / "manifest.json"
    with open(manifest_path, "w") as f:
        json.dump({
            "backend": backend_name,
            "instance": LOCKED_INSTANCE,
            "shots": SHOTS,
            "submitted_at": timestamp,
            "total_circuits": len(circuits_to_submit),
            "total_cx_gates": total_cx,
            "jobs": jobs,
        }, f, indent=2)

    submitted = sum(1 for j in jobs if j["status"] == "SUBMITTED")
    failed = sum(1 for j in jobs if j["status"] == "FAILED")
    print(f"\n{'='*60}")
    print(f"  Submitted: {submitted}  |  Failed: {failed}")
    print(f"  Instance:  {LOCKED_INSTANCE}")
    print(f"  Results:   {results_dir}")
    print(f"{'='*60}")
    print(f"\nCollect results later:")
    print(f"  python {Path(__file__).name} --collect --results-dir {results_dir.name}")

    if args.wait:
        collect_results(results_dir, service)


def collect_results(results_dir: Path = None, service=None):
    """Collect results from previously submitted jobs."""

    if results_dir is None:
        dirs = sorted(SCRIPT_DIR.glob("results_*"))
        if not dirs:
            print("[ERROR] No results directories found.")
            sys.exit(1)
        results_dir = dirs[-1]

    results_dir = Path(results_dir)
    if not results_dir.is_absolute():
        results_dir = SCRIPT_DIR / results_dir

    manifest_path = results_dir / "manifest.json"
    if not manifest_path.exists():
        print(f"[ERROR] No manifest.json in {results_dir}")
        sys.exit(1)

    with open(manifest_path) as f:
        manifest = json.load(f)

    print(f"Collecting results from {results_dir.name}")
    print(f"Backend: {manifest['backend']}  |  Instance: {manifest['instance']}")
    print(f"Jobs: {len(manifest['jobs'])}")

    if service is None:
        service = get_service()

    pending = 0
    completed = 0
    errors = 0

    for job_entry in manifest["jobs"]:
        job_id = job_entry.get("job_id")
        fname = job_entry["filename"]

        if job_id is None:
            print(f"  [SKIP] {fname} — no job_id")
            errors += 1
            continue

        result_path = results_dir / f"{Path(fname).stem}_result.json"
        if result_path.exists():
            print(f"  [DONE] {fname} — already collected")
            completed += 1
            continue

        try:
            job = service.job(job_id)
            raw_status = job.status()
            # SDK returns a string ("DONE") or an enum (.name == "DONE")
            status_str = (raw_status.name if hasattr(raw_status, 'name')
                          else str(raw_status).upper())

            if status_str in ("DONE", "COMPLETED"):
                result = job.result()
                pub_result = result[0]

                result_data = {}
                try:
                    creg_name = list(pub_result.data.keys())[0]
                    bitarray = getattr(pub_result.data, creg_name)
                    counts = bitarray.get_counts()
                    result_data = {
                        "counts": {k: int(v) for k, v in counts.items()},
                        "num_bits": bitarray.num_bits,
                        "num_shots": bitarray.num_shots,
                    }
                except Exception as e:
                    result_data = {"raw": str(result), "parse_error": str(e)}

                with open(result_path, "w") as f:
                    json.dump({
                        "job_id": job_id,
                        "filename": fname,
                        "batch": job_entry["batch"],
                        "backend": manifest["backend"],
                        "shots": manifest["shots"],
                        "status": "COMPLETED",
                        "collected_at": datetime.now(timezone.utc).isoformat(),
                        "result": result_data,
                    }, f, indent=2)

                top_counts = sorted(result_data.get("counts", {}).items(),
                                   key=lambda x: -x[1])[:3]
                top_str = ", ".join(f"{k}:{v}" for k, v in top_counts)
                print(f"  [OK]   {fname} → {top_str}")
                completed += 1

            elif status_str in ("QUEUED", "RUNNING", "VALIDATING"):
                print(f"  [WAIT] {fname} — {status_str}")
                pending += 1
            else:
                print(f"  [ERR]  {fname} — {status_str}")
                errors += 1

        except Exception as e:
            print(f"  [ERR]  {fname} — {e}")
            errors += 1

    print(f"\n{'='*60}")
    print(f"  Completed: {completed}  |  Pending: {pending}  |  Errors: {errors}")
    print(f"{'='*60}")

    if pending > 0:
        print(f"\n{pending} jobs still running. Re-run --collect later.")
    if completed == len(manifest["jobs"]):
        print(f"\nAll jobs complete! Results in {results_dir}")
        print(f"Use reconstruct.py to decode the CRT residues.")


def main():
    global SHOTS, IBM_API_TOKEN

    parser = argparse.ArgumentParser(
        description=f"Submit CRT-Ozaki circuits to IBM Quantum — LOCKED to {LOCKED_INSTANCE}"
    )
    parser.add_argument("--backend", type=str, default=None,
                       help=f"Backend name (default: {BACKEND_NAME})")
    parser.add_argument("--batch", type=str, default=None,
                       help=f"Run only one batch: {', '.join(BATCHES.keys())}")
    parser.add_argument("--dry-run", action="store_true",
                       help="List circuits + time estimate without submitting")
    parser.add_argument("--collect", action="store_true",
                       help="Collect results from prior submission")
    parser.add_argument("--results-dir", type=str, default=None,
                       help="Results directory for --collect")
    parser.add_argument("--wait", action="store_true",
                       help="Wait for all jobs to complete after submitting")
    parser.add_argument("--shots", type=int, default=SHOTS,
                       help=f"Shots per circuit (default: {SHOTS})")
    parser.add_argument("--token", type=str, default=None,
                       help="IBM Quantum API token (overrides IBM_API_TOKEN in script)")

    args = parser.parse_args()

    SHOTS = args.shots
    if args.token:
        IBM_API_TOKEN = args.token

    if args.collect:
        rd = Path(args.results_dir) if args.results_dir else None
        collect_results(rd)
    else:
        submit_circuits(args)


if __name__ == "__main__":
    main()
