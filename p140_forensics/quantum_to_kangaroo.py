#!/usr/bin/env python3
"""
Quantum → RCKangaroo Handoff
==============================
Takes IPE measurement results, decodes phase bits,
computes the narrowed search range, and outputs the
exact RCKangaroo command line.

Target: 120 bits remaining → 19 good quantum bits → ~12 days kangaroo

Usage:
  python3 quantum_to_kangaroo.py --measurements p140_ipe_state.json
  python3 quantum_to_kangaroo.py --demo   # simulate with test key

Author: sigkill
"""

import json
import os
import sys
import math
import argparse

# ============================================================
# secp256k1 parameters
# ============================================================
P = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
N = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
Gx = 0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798
Gy = 0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8

P140_PUBKEY = "031f6a332d3c5c4f2de2378c012f429cd109ba07d69690c6c701b6bb87860d6640"
P140_RANGE_LO = 1 << 139
P140_RANGE_HI = (1 << 140) - 1

# Custom140 curve order (must match ipe_p140_gen.py)
CUSTOM140_P = (1 << 141) - 57


def decode_phase_bits(bits, curve="secp256k1"):
    """
    Convert measured IPE bits → approximate private key d.

    IPE semiclassical encoding: bit_0 = MSB of phase.
    phase = sum(bit_i * 2^(-(i+1)))

    The phase encodes d/N where N is the group order.
    d_approx = round(phase * N), then clamp to P140 range.

    For CZ parity bits (oracle_mode='cz'), the bits encode
    parity information rather than continuous phase. The
    decode still works but uncertainty is larger.
    """
    k = len(bits)

    # Reconstruct phase fraction
    phase = sum(b * 2**(-(i+1)) for i, b in enumerate(bits))

    if curve == "custom140":
        n_curve = CUSTOM140_P
        # custom140: d is an offset within the curve's group
        # r_approx is the offset from P140_RANGE_LO
        range_size = 1 << 139  # P140 range is [2^139, 2^140)
        r_approx = round(phase * range_size)
    else:
        # secp256k1: d itself is in [2^139, 2^140)
        # Phase encodes d/N. Since d << N (140 bits vs 256 bits),
        # phase is small: phase ≈ d/N, so d ≈ phase * N
        n_curve = N
        r_approx = round(phase * n_curve)

    # Clamp to P140 range
    d_approx = max(P140_RANGE_LO, min(P140_RANGE_HI, r_approx))

    # If d_approx landed below P140 range, it means phase*N < 2^139
    # which is fine — d IS in [2^139, 2^140), so if the decode
    # gives something outside, we clamp and widen the uncertainty
    if r_approx < P140_RANGE_LO or r_approx > P140_RANGE_HI:
        # Phase decode missed the range — widen uncertainty
        uncertainty = max(1 << 130, (1 << 139) >> max(0, k - 10))
    else:
        # Normal uncertainty: range_size / 2^k
        range_size = 1 << 139
        uncertainty = range_size >> k

    return d_approx, uncertainty, phase


def compute_search_range(d_approx, uncertainty):
    """
    Compute the [start, end] range for RCKangaroo,
    clamped to the P140 valid range [2^139, 2^140).
    """
    # Center ± uncertainty, padded by 10% for safety margin
    margin = uncertainty + (uncertainty >> 3)  # 1.125x safety

    range_lo = max(P140_RANGE_LO, d_approx - margin)
    range_hi = min(P140_RANGE_HI, d_approx + margin)

    range_size = range_hi - range_lo
    range_bits = range_size.bit_length()

    return range_lo, range_hi, range_bits


def generate_kangaroo_command(range_lo, range_hi, pubkey=P140_PUBKEY):
    """Generate the RCKangaroo command line."""
    # RCKangaroo format
    cmd = (f"RCKangaroo "
           f"-start {range_lo:x} "
           f"-end {range_hi:x} "
           f"-pubkey {pubkey}")
    return cmd


def main():
    parser = argparse.ArgumentParser(
        description="Decode quantum phase bits → RCKangaroo search range")
    parser.add_argument("--measurements", "-m", type=str,
                        help="Path to IPE state file (JSON)")
    parser.add_argument("--demo", action="store_true",
                        help="Run demo with simulated measurements")
    parser.add_argument("--bits", type=str,
                        help="Manual bit string, e.g. '10110100110...'")
    args = parser.parse_args()

    print("╔═══════════════════════════════════════════════════╗")
    print("║  Quantum → RCKangaroo Handoff                    ║")
    print("║  Target: 120 bits remaining → ~12 days kangaroo  ║")
    print("╚═══════════════════════════════════════════════════╝\n")

    # ── Load or simulate phase bits ──
    if args.measurements and os.path.exists(args.measurements):
        with open(args.measurements) as f:
            state = json.load(f)
        bits = state.get("measured_bits", [])
        # Auto-detect: CZ-limb checkpoint or old-style IPE state
        curve = state.get("curve", "secp256k1")
        if "oracle_mode" in state:
            print(f"Detected CZ-limb checkpoint ({state.get('oracle_mode', 'cz')} oracle)")
        print(f"Loaded {len(bits)} measured bits from {args.measurements}")

    elif args.bits:
        bits = [int(c) for c in args.bits if c in '01']
        curve = "secp256k1"
        print(f"Manual input: {len(bits)} bits")

    elif args.demo:
        # Simulate: use the test key from submit_p140_ipe.py
        print("DEMO MODE — simulating 24 IPE steps with known test key")
        print()

        demo_key = 0x800000000000000000000000000000DEADBEEF
        demo_r = demo_key - P140_RANGE_LO

        # Phase on custom140
        phase_exact = demo_r / CUSTOM140_P

        # Extract 24 bits (simulate 82% fidelity — flip ~4 bits)
        bits = []
        pf = phase_exact
        for i in range(24):
            pf *= 2
            if pf >= 1:
                bits.append(1)
                pf -= 1
            else:
                bits.append(0)

        # Simulate noise: flip bits 8, 15, 19, 22 (4 out of 24 ≈ 83% fidelity)
        noise_positions = [8, 15, 19, 22]
        for pos in noise_positions:
            if pos < len(bits):
                bits[pos] ^= 1

        curve = "secp256k1"
        print(f"  True key:    {demo_key:#x}")
        print(f"  True r:      {demo_r:#x}")
        print(f"  Noisy bits:  {''.join(str(b) for b in bits)}")
        print(f"  Flipped:     positions {noise_positions}")
        print(f"  Fidelity:    {(len(bits)-len(noise_positions))/len(bits):.0%}")
    else:
        print("Usage:")
        print("  python3 quantum_to_kangaroo.py --measurements p140_ipe_state.json")
        print("  python3 quantum_to_kangaroo.py --demo")
        print("  python3 quantum_to_kangaroo.py --bits '101101001...'")
        sys.exit(1)

    # ── Decode ──
    print(f"\n{'─'*55}")
    print("PHASE DECODE")
    print(f"{'─'*55}")

    d_approx, uncertainty, phase = decode_phase_bits(bits, curve)

    print(f"  Bits:        {len(bits)}")
    print(f"  Phase:       {phase:.15f}")
    print(f"  d_approx:    {d_approx:#x}")
    print(f"  Uncertainty: ±2^{uncertainty.bit_length()} ({uncertainty:#x})")

    # ── Compute range ──
    range_lo, range_hi, range_bits = compute_search_range(d_approx, uncertainty)

    print(f"\n{'─'*55}")
    print("SEARCH RANGE")
    print(f"{'─'*55}")
    print(f"  Range start: {range_lo:#x}")
    print(f"  Range end:   {range_hi:#x}")
    print(f"  Range size:  2^{range_bits} ({range_bits} bits)")

    # ── Kangaroo estimates ──
    gpu_rate = 2**40
    kangaroo_ops = 2 ** (range_bits / 2)
    seconds = kangaroo_ops / gpu_rate

    if seconds < 1:
        time_str = f"{seconds*1000:.1f} ms"
    elif seconds < 60:
        time_str = f"{seconds:.1f} sec"
    elif seconds < 3600:
        time_str = f"{seconds/60:.1f} min"
    elif seconds < 86400:
        time_str = f"{seconds/3600:.1f} hrs"
    elif seconds < 86400 * 365:
        time_str = f"{seconds/86400:.1f} days"
    else:
        time_str = f"{seconds/86400/365:.1f} years"

    print(f"\n{'─'*55}")
    print("KANGAROO ESTIMATE")
    print(f"{'─'*55}")
    print(f"  Kangaroo ops:  2^{range_bits/2:.1f}")
    print(f"  At 2^40/sec:   {time_str}")

    # ── Verification (demo only) ──
    if args.demo:
        in_range = range_lo <= demo_key <= range_hi
        print(f"\n  DEMO CHECK: true key in range? {'✅ YES' if in_range else '❌ NO'}")
        if not in_range:
            print(f"    (Noise flipped bits moved d_approx away from true key)")
            print(f"    With better fidelity or more bits, range would contain it)")

    # ── RCKangaroo command ──
    cmd = generate_kangaroo_command(range_lo, range_hi)

    print(f"\n{'─'*55}")
    print("RCKANGAROO COMMAND")
    print(f"{'─'*55}")
    print(f"\n  {cmd}")
    print()

    # Also save to file for easy copy
    outfile = "rckangaroo_p140_command.txt"
    with open(outfile, "w") as f:
        f.write(f"# P140 narrowed search — {range_bits} bits remaining\n")
        f.write(f"# Generated from {len(bits)} quantum phase bits\n")
        f.write(f"# Estimated kangaroo time: {time_str}\n")
        f.write(f"#\n")
        f.write(f"# Range: [{range_lo:#x}, {range_hi:#x}]\n")
        f.write(f"# Range size: 2^{range_bits}\n\n")
        f.write(cmd + "\n")
    print(f"  Saved to: {outfile}")

    print(f"\n{'═'*55}")
    print("NO MODIFICATIONS TO RCKANGAROO NEEDED.")
    print("It natively accepts -start/-end range parameters.")
    print("Just paste the command above and run on your GPUs.")
    print(f"{'═'*55}")


if __name__ == "__main__":
    main()
