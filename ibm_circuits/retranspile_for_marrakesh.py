#!/usr/bin/env python3
"""
Re-transpile all QASM 3.0 circuits for the REAL ibm_marrakesh coupling map.

The v2 circuits were transpiled against a GenericBackendV2 with ISA gates
but no coupling constraints, so CX gates may land on qubit pairs that aren't
physically connected on ibm_marrakesh. This script re-transpiles them using
the actual backend object from your account.

Usage:
    python3 retranspile_for_marrakesh.py --token YOUR_IBM_TOKEN

It will:
  1. Connect to your free-tier instance and pull the real ibm_marrakesh backend
  2. Load each .qasm file from shor_v2/ and extended_dlp_v2/
  3. Re-transpile with optimization_level=2 against the real backend
  4. Overwrite each .qasm file with the properly-routed version
  5. Update the *_circuit_info.json files with new gate counts
"""

import argparse
import json
import sys
from pathlib import Path
from datetime import datetime, timezone

SCRIPT_DIR = Path(__file__).parent.resolve()
LOCKED_INSTANCE = "YOUR_INSTANCE"  # ← set to your free-tier Open Plan instance name
LOCKED_CHANNEL = "ibm_quantum_platform"
BACKEND_NAME = "ibm_marrakesh"

DIRS_TO_PROCESS = [
    SCRIPT_DIR / "shor_v2",
    SCRIPT_DIR / "extended_dlp_v2",
]


def main():
    parser = argparse.ArgumentParser(description="Re-transpile circuits for ibm_marrakesh")
    parser.add_argument("--token", required=True, help="IBM Quantum API token")
    parser.add_argument("--dry-run", action="store_true", help="List files without re-transpiling")
    parser.add_argument("--optimization-level", type=int, default=2, help="Transpiler optimization level (default: 2)")
    args = parser.parse_args()

    # Collect all QASM files
    qasm_files = []
    for d in DIRS_TO_PROCESS:
        if d.exists():
            qasm_files.extend(sorted(d.glob("*.qasm")))

    print(f"Found {len(qasm_files)} QASM files to re-transpile")
    for f in qasm_files:
        print(f"  {f.relative_to(SCRIPT_DIR)}")

    if args.dry_run:
        print("\n>>> DRY RUN — nothing changed <<<")
        return

    # Connect to IBM
    from qiskit_ibm_runtime import QiskitRuntimeService
    from qiskit import qasm3, transpile

    print(f"\nConnecting to {LOCKED_INSTANCE} via {LOCKED_CHANNEL}...")
    service = QiskitRuntimeService(
        channel=LOCKED_CHANNEL,
        instance=LOCKED_INSTANCE,
        token=args.token,
    )

    print(f"Getting real backend: {BACKEND_NAME}...")
    backend = service.backend(BACKEND_NAME)
    print(f"  Backend: {backend.name}")
    print(f"  Qubits:  {backend.num_qubits}")
    print(f"  Basis gates: {backend.operation_names[:10]}...")

    # Track per-directory circuit info for JSON updates
    circuit_info_updates = {}  # dir -> list of circuit entries

    success = 0
    failed = 0

    for qasm_path in qasm_files:
        fname = qasm_path.name
        rel = qasm_path.relative_to(SCRIPT_DIR)
        parent_dir = qasm_path.parent.name

        try:
            # Load the QASM
            qasm_str = qasm_path.read_text()
            circuit = qasm3.loads(qasm_str)

            original_cx = circuit.count_ops().get("cx", 0)
            original_qubits = circuit.num_qubits

            # Re-transpile against the REAL backend
            transpiled = transpile(
                circuit,
                backend=backend,
                optimization_level=args.optimization_level,
            )

            # Count new gates
            ops = transpiled.count_ops()
            new_cx = ops.get("cx", 0) + ops.get("ecr", 0)  # marrakesh may use ECR
            new_qubits = transpiled.num_qubits
            new_depth = transpiled.depth()
            total_gates = sum(ops.values())

            # Export back to QASM 3.0
            new_qasm = qasm3.dumps(transpiled)
            qasm_path.write_text(new_qasm)

            print(f"  [OK] {rel}: {original_cx} CX → {new_cx} CX/ECR, "
                  f"{new_qubits}q, depth {new_depth}")

            # Track for circuit_info.json
            if parent_dir not in circuit_info_updates:
                circuit_info_updates[parent_dir] = []

            circuit_info_updates[parent_dir].append({
                "filename": fname,
                "qubits": new_qubits,
                "cx_gates": new_cx,
                "total_gates": total_gates,
                "depth": new_depth,
                "ops": {k: int(v) for k, v in ops.items()},
            })

            success += 1

        except Exception as e:
            print(f"  [FAIL] {rel}: {e}")
            failed += 1

    # Update circuit_info.json files
    for parent_dir, entries in circuit_info_updates.items():
        # Find existing info files in this directory
        info_dir = SCRIPT_DIR / parent_dir
        for info_path in info_dir.glob("*_circuit_info.json"):
            try:
                with open(info_path) as f:
                    info = json.load(f)

                # Update matching entries
                for stored in info.get("circuits", []):
                    for new_entry in entries:
                        if stored["filename"] == new_entry["filename"]:
                            stored["qubits"] = new_entry["qubits"]
                            stored["cx_gates"] = new_entry["cx_gates"]
                            stored["total_gates"] = new_entry["total_gates"]
                            stored["depth"] = new_entry["depth"]
                            stored["retranspiled_for"] = BACKEND_NAME
                            stored["retranspiled_at"] = datetime.now(timezone.utc).isoformat()

                with open(info_path, "w") as f:
                    json.dump(info, f, indent=2)
                print(f"\n  Updated {info_path.relative_to(SCRIPT_DIR)}")

            except Exception as e:
                print(f"  [WARN] Could not update {info_path}: {e}")

    print(f"\n{'='*60}")
    print(f"  Re-transpiled: {success}  |  Failed: {failed}")
    print(f"  Target: {BACKEND_NAME} (real coupling map)")
    print(f"  Optimization level: {args.optimization_level}")
    print(f"{'='*60}")

    if success > 0:
        print(f"\nCircuits are now routed for {BACKEND_NAME}.")
        print(f"NOTE: CX counts in submit_all.py may need updating.")
        print(f"Check the output above for new gate counts.")
        print(f"\nRe-run submit_all.py to submit the fixed circuits.")


if __name__ == "__main__":
    main()
