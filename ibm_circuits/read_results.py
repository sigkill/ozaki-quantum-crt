#!/usr/bin/env python3
"""
Read IBM Quantum result ZIP files and show what's inside.
No prompts, no interaction — just dumps the data.

Usage: python3 read_results.py *.zip
"""

import sys
import os
import json
import zipfile


def dump_zip(zip_path):
    print(f"\n{'='*60}")
    print(f"  {os.path.basename(zip_path)}")
    print(f"{'='*60}")
    try:
        with zipfile.ZipFile(zip_path, 'r') as zf:
            for name in zf.namelist():
                raw = zf.read(name)
                print(f"\n  [{name}] ({len(raw)} bytes)")
                if name.endswith('.json'):
                    try:
                        data = json.loads(raw)
                        print(json.dumps(data, indent=2)[:3000])
                        if len(json.dumps(data)) > 3000:
                            print("  ... (truncated)")
                    except:
                        print(raw.decode('utf-8', errors='replace')[:2000])
                elif name.endswith('.csv') or name.endswith('.txt'):
                    text = raw.decode('utf-8', errors='replace')
                    print(text[:2000])
                    if len(text) > 2000:
                        print("  ... (truncated)")
                else:
                    print(f"  (binary, {len(raw)} bytes)")
    except Exception as e:
        print(f"  Error: {e}")


if __name__ == '__main__':
    files = [f for f in sys.argv[1:] if os.path.exists(f)]
    if not files:
        # Try to find zips in current directory
        files = sorted(f for f in os.listdir('.') if f.endswith('.zip'))

    if not files:
        print("No ZIP files found. Usage: python3 read_results.py *.zip")
        sys.exit(1)

    print(f"Found {len(files)} file(s)")
    for f in sorted(files):
        dump_zip(f)
