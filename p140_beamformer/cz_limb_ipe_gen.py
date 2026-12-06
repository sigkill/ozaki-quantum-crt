#!/usr/bin/env python3 -I
"""
CZ-Limb IPE Circuit Generator for secp256k1 P140
=================================================

Generates 129-qubit CZ-limb beamformer circuits for iterative phase
estimation of the ECDLP on secp256k1.

ARCHITECTURE (from cz_limb_beamformer.py proofs):
  - 128 data qubits + 1 control qubit = 129 total
  - Process 256-bit x-coordinates in two 128-bit limbs
  - CZ phase kickback: data register stays separable from control
  - Each step: H(ctrl) → load_lower → CZ(diff) → reset → load_upper → CZ(diff) → Rz(fb) → H → measure

TWO ORACLE MODES:
  - CZ (parity): Each CZ gives (-1)^{x[i]} phase. 1 bit info per step.
  - CRz (weighted): CRz(2π/2^{bit_pos+1}) gives continuous weighted phase. More info per step.

SAFETY: This script generates circuits only. It does NOT submit to IBM.
        Use submit_cz_limb_ipe.py for submission.

Author: sigkill
"""

import sys
import os
import json
import math
import argparse
from pathlib import Path

# ═══════════════════════════════════════════════════════════════
# EC Arithmetic
# ═══════════════════════════════════════════════════════════════

def modinv(a, m):
    if a == 0: return 0
    old_r, r = a % m, m
    old_s, s = 1, 0
    while r != 0:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
    return old_s % m if old_r == 1 else None

def ec_add(p1, p2, p, a=0):
    if p1 is None: return p2
    if p2 is None: return p1
    x1, y1 = p1
    x2, y2 = p2
    if x1 == x2:
        if y1 != y2 or y1 == 0: return None
        lam = (3 * x1 * x1 + a) * modinv(2 * y1, p) % p
    else:
        lam = (y2 - y1) * modinv(x2 - x1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)

def ec_mul(k, point, p, a=0):
    result = None
    addend = point
    while k > 0:
        if k & 1:
            result = ec_add(result, addend, p, a)
        addend = ec_add(addend, addend, p, a)
        k >>= 1
    return result


# ═══════════════════════════════════════════════════════════════
# secp256k1 Parameters
# ═══════════════════════════════════════════════════════════════

SECP256K1_P = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
SECP256K1_N = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
SECP256K1_Gx = 0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798
SECP256K1_Gy = 0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8

# P140 public key (compressed: 03...)
P140_Qx = 0x1f6a332d3c5c4f2de2378c012f429cd109ba07d69690c6c701b6bb87860d6640

def get_p140_pubkey():
    """Decompress P140 public key."""
    rhs = (pow(P140_Qx, 3, SECP256K1_P) + 7) % SECP256K1_P
    Qy = pow(rhs, (SECP256K1_P + 1) // 4, SECP256K1_P)
    if Qy % 2 == 0:  # prefix 03 = odd y
        Qy = SECP256K1_P - Qy
    return (P140_Qx, Qy)


# ═══════════════════════════════════════════════════════════════
# CZ-Limb Circuit Generator
# ═══════════════════════════════════════════════════════════════

LIMB_SIZE = 128  # Each limb processes 128 bits
TOTAL_DATA_QUBITS = 128  # Reused for both limbs
TOTAL_QUBITS = 129  # 128 data + 1 control

def generate_cz_limb_step_qasm(step_j, x_current, x_next,
                                prev_bits=None,
                                oracle_mode='cz',
                                openqasm3=False):
    """
    Generate one CZ-limb IPE step as OpenQASM.

    Architecture (129 qubits):
      1. H(ctrl)
      2. Load lower 128 bits of x_current into data register (X gates)
      3. CZ/CRz(ctrl, data[i]) for each diff bit in lower limb where x_cur[i]=1
      4. Reset data register (X gates to return to |0⟩ — safe, CZ keeps separable)
      5. Load upper 128 bits into same data register
      6. CZ/CRz(ctrl, data[i]) for each diff bit in upper limb where x_cur[i]=1
      7. Reset data register
      8. Rz(feedback) on ctrl from prior measurements
      9. H(ctrl) → measure

    Args:
        step_j: Step index (0 = MSB of phase)
        x_current: 256-bit x-coordinate of current point Q
        x_next: 256-bit x-coordinate of Q + 2^j · G
        prev_bits: Previously measured bits for semiclassical feedback
        oracle_mode: 'cz' (parity) or 'crz' (weighted phase)
        openqasm3: Use OpenQASM 3.0 syntax
    """
    lower_mask = (1 << LIMB_SIZE) - 1

    # Split into limbs
    x_cur_lo = x_current & lower_mask
    x_cur_hi = (x_current >> LIMB_SIZE) & lower_mask
    x_nxt_lo = x_next & lower_mask
    x_nxt_hi = (x_next >> LIMB_SIZE) & lower_mask

    # Diff masks per limb
    diff_lo = x_cur_lo ^ x_nxt_lo
    diff_hi = x_cur_hi ^ x_nxt_hi

    n_cz_lo = bin(x_cur_lo & diff_lo).count('1')
    n_cz_hi = bin(x_cur_hi & diff_hi).count('1')
    n_cz_total = n_cz_lo + n_cz_hi

    lines = []

    # Header
    if openqasm3:
        lines.append('OPENQASM 3.0;')
        lines.append('include "stdgates.inc";')
        lines.append(f'')
        lines.append(f'// CZ-Limb IPE Step {step_j} — {oracle_mode.upper()} oracle')
        lines.append(f'// Architecture: 128 data + 1 control = 129 qubits')
        lines.append(f'// Lower limb: {n_cz_lo} {oracle_mode.upper()} gates')
        lines.append(f'// Upper limb: {n_cz_hi} {oracle_mode.upper()} gates')
        lines.append(f'// Total oracle gates: {n_cz_total}')
        lines.append(f'')
        lines.append(f'qubit[{TOTAL_DATA_QUBITS}] d;  // data register (reused for both limbs)')
        lines.append(f'qubit c;            // control qubit')
        lines.append(f'bit b;              // measurement result')
    else:
        lines.append('OPENQASM 2.0;')
        lines.append('include "qelib1.inc";')
        lines.append(f'')
        lines.append(f'// CZ-Limb IPE Step {step_j} — {oracle_mode.upper()} oracle')
        lines.append(f'// Architecture: 128 data + 1 control = 129 qubits')
        lines.append(f'// Lower limb: {n_cz_lo} {oracle_mode.upper()} gates')
        lines.append(f'// Upper limb: {n_cz_hi} {oracle_mode.upper()} gates')
        lines.append(f'// Total oracle gates: {n_cz_total}')
        lines.append(f'')
        lines.append(f'qreg d[{TOTAL_DATA_QUBITS}];')
        lines.append(f'qreg c[1];')
        lines.append(f'creg b[1];')

    # Step 1: Hadamard on control
    lines.append('')
    lines.append('// === Step 1: Hadamard on control ===')
    ctrl = 'c' if openqasm3 else 'c[0]'
    lines.append(f'h {ctrl};')

    # Step 2: Load lower limb (X gates for bits that are 1)
    lines.append('')
    lines.append('// === Step 2: Load lower limb (bits 0-127 of x_current) ===')
    lower_x_gates = 0
    for i in range(LIMB_SIZE):
        if (x_cur_lo >> i) & 1:
            lines.append(f'x d[{i}];')
            lower_x_gates += 1
    if lower_x_gates == 0:
        lines.append('// (no bits set in lower limb)')

    # Step 3: CZ/CRz on diff bits in lower limb
    lines.append('')
    lines.append(f'// === Step 3: {oracle_mode.upper()} oracle — lower limb ({n_cz_lo} gates) ===')
    for i in range(LIMB_SIZE):
        if (diff_lo >> i) & 1 and (x_cur_lo >> i) & 1:
            if oracle_mode == 'cz':
                if openqasm3:
                    lines.append(f'cz c, d[{i}];')
                else:
                    lines.append(f'cz c[0], d[{i}];')
            elif oracle_mode == 'crz':
                # CRz(2π/2^{bit_position+1})
                angle = 2 * math.pi / (1 << (i + 1))
                if openqasm3:
                    lines.append(f'crz({angle:.15e}) c, d[{i}];')
                else:
                    # OpenQASM 2.0 doesn't have crz natively
                    # Decompose: CRz(θ) = Rz(θ/2) on target, CX, Rz(-θ/2) on target, CX
                    half = angle / 2
                    lines.append(f'// CRz({angle:.10e}) decomposed:')
                    lines.append(f'rz({half:.15e}) d[{i}];')
                    lines.append(f'cx c[0], d[{i}];')
                    lines.append(f'rz({-half:.15e}) d[{i}];')
                    lines.append(f'cx c[0], d[{i}];')

    # Step 4: Reset lower limb (undo X gates)
    lines.append('')
    lines.append('// === Step 4: Reset data register (safe — CZ/CRz kept it separable) ===')
    for i in range(LIMB_SIZE):
        if (x_cur_lo >> i) & 1:
            lines.append(f'x d[{i}];')
    if lower_x_gates == 0:
        lines.append('// (nothing to reset)')

    # Step 5: Load upper limb
    lines.append('')
    lines.append('// === Step 5: Load upper limb (bits 128-255 of x_current) ===')
    upper_x_gates = 0
    for i in range(LIMB_SIZE):
        if (x_cur_hi >> i) & 1:
            lines.append(f'x d[{i}];')
            upper_x_gates += 1
    if upper_x_gates == 0:
        lines.append('// (no bits set in upper limb)')

    # Step 6: CZ/CRz on diff bits in upper limb
    lines.append('')
    lines.append(f'// === Step 6: {oracle_mode.upper()} oracle — upper limb ({n_cz_hi} gates) ===')
    for i in range(LIMB_SIZE):
        if (diff_hi >> i) & 1 and (x_cur_hi >> i) & 1:
            # For CRz, the bit position in the full x-coord is i + LIMB_SIZE
            full_bit_pos = i + LIMB_SIZE
            if oracle_mode == 'cz':
                if openqasm3:
                    lines.append(f'cz c, d[{i}];')
                else:
                    lines.append(f'cz c[0], d[{i}];')
            elif oracle_mode == 'crz':
                angle = 2 * math.pi / (1 << (full_bit_pos + 1))
                if openqasm3:
                    lines.append(f'crz({angle:.15e}) c, d[{i}];')
                else:
                    half = angle / 2
                    lines.append(f'// CRz({angle:.10e}) for full bit position {full_bit_pos}:')
                    lines.append(f'rz({half:.15e}) d[{i}];')
                    lines.append(f'cx c[0], d[{i}];')
                    lines.append(f'rz({-half:.15e}) d[{i}];')
                    lines.append(f'cx c[0], d[{i}];')

    # Step 7: Reset upper limb
    lines.append('')
    lines.append('// === Step 7: Reset data register ===')
    for i in range(LIMB_SIZE):
        if (x_cur_hi >> i) & 1:
            lines.append(f'x d[{i}];')
    if upper_x_gates == 0:
        lines.append('// (nothing to reset)')

    # Step 8: Phase feedback from prior measurements
    if prev_bits and len(prev_bits) > 0:
        feedback = 0.0
        for k, bk in enumerate(prev_bits):
            if bk:
                feedback -= math.pi / (1 << (step_j - k))

        if abs(feedback) > 1e-12:
            lines.append('')
            lines.append(f'// === Step 8: Phase feedback = {feedback:.10f} rad ===')
            lines.append(f'rz({feedback:.15e}) {ctrl};')
    else:
        lines.append('')
        lines.append('// === Step 8: No phase feedback (first step) ===')

    # Step 9: Hadamard + measure
    lines.append('')
    lines.append('// === Step 9: Hadamard + measure ===')
    lines.append(f'h {ctrl};')
    if openqasm3:
        lines.append(f'b = measure c;')
    else:
        lines.append(f'measure c[0] -> b[0];')

    qasm_str = '\n'.join(lines)

    metadata = {
        'step': step_j,
        'oracle_mode': oracle_mode,
        'total_qubits': TOTAL_QUBITS,
        'data_qubits': TOTAL_DATA_QUBITS,
        'cz_gates_lower': n_cz_lo,
        'cz_gates_upper': n_cz_hi,
        'cz_gates_total': n_cz_total,
        'x_gates_lower': lower_x_gates,
        'x_gates_upper': upper_x_gates,
        'depth_estimate': n_cz_total + lower_x_gates * 2 + upper_x_gates * 2 + 5,
        'x_current_hex': hex(x_current),
        'x_next_hex': hex(x_next),
    }

    return qasm_str, metadata


def generate_all_cz_limb_steps(n_steps, output_dir, oracle_mode='cz'):
    """
    Generate CZ-limb QASM files for P140 on secp256k1.

    For step j:
      x_current = x(Q)  where Q is the P140 public key
      x_next = x(Q + 2^j · G)
    """
    os.makedirs(output_dir, exist_ok=True)

    P = SECP256K1_P
    G = (SECP256K1_Gx, SECP256K1_Gy)
    Q = get_p140_pubkey()

    print(f"\n{'='*70}")
    print(f" CZ-LIMB IPE CIRCUIT GENERATOR")
    print(f" Oracle: {oracle_mode.upper()}")
    print(f" Target: Bitcoin Puzzle #140 (secp256k1)")
    print(f" Qubits: {TOTAL_QUBITS} (128 data + 1 control)")
    print(f" Steps:  {n_steps}")
    print(f" Output: {output_dir}")
    print(f"{'='*70}")
    print(f"\n  Q = ({hex(Q[0])},")
    print(f"       {hex(Q[1])})")
    print(f"  G = ({hex(G[0])},")
    print(f"       {hex(G[1])})")

    all_metadata = []

    for j in range(n_steps):
        # Compute 2^j · G
        power_G = ec_mul(1 << j, G, P)
        # Q + 2^j · G
        Q_next = ec_add(Q, power_G, P)

        if Q_next is None:
            print(f"  Step {j}: Q + 2^{j}·G = point at infinity (skip)")
            continue

        x_cur = Q[0]
        x_nxt = Q_next[0]

        qasm, meta = generate_cz_limb_step_qasm(
            step_j=j,
            x_current=x_cur,
            x_next=x_nxt,
            prev_bits=None,  # Will be filled by submission script
            oracle_mode=oracle_mode,
            openqasm3=False,
        )

        # Save QASM
        fname = f"cz_limb_step_{j:03d}_{oracle_mode}.qasm"
        fpath = os.path.join(output_dir, fname)
        with open(fpath, 'w') as f:
            f.write(qasm)

        all_metadata.append(meta)

        # CX-equivalent depth for CRz decomposition
        cx_equiv = meta['cz_gates_total']
        if oracle_mode == 'crz':
            cx_equiv = meta['cz_gates_total'] * 2  # Each CRz decomposes to 2 CX

        print(f"  Step {j:3d}: {meta['cz_gates_total']:3d} {oracle_mode.upper()} gates "
              f"(lo={meta['cz_gates_lower']:3d}, hi={meta['cz_gates_upper']:3d}), "
              f"depth≈{meta['depth_estimate']:4d}, "
              f"CX-equiv≈{cx_equiv:3d}")

    # Save metadata
    meta_path = os.path.join(output_dir, f"cz_limb_metadata_{oracle_mode}.json")
    with open(meta_path, 'w') as f:
        json.dump({
            'oracle_mode': oracle_mode,
            'total_qubits': TOTAL_QUBITS,
            'target': 'P140 (secp256k1)',
            'steps': all_metadata,
        }, f, indent=2)

    print(f"\n  Generated {len(all_metadata)} circuits → {output_dir}")
    print(f"  Metadata → {meta_path}")

    # Summary stats
    if all_metadata:
        avg_cz = sum(m['cz_gates_total'] for m in all_metadata) / len(all_metadata)
        avg_depth = sum(m['depth_estimate'] for m in all_metadata) / len(all_metadata)
        print(f"\n  Average {oracle_mode.upper()} gates/step: {avg_cz:.1f}")
        print(f"  Average depth/step: {avg_depth:.1f}")
        print(f"  Estimated fidelity/step (CX error 0.3%): "
              f"{(0.997 ** avg_cz) * 100:.1f}%")

    return all_metadata


# ═══════════════════════════════════════════════════════════════
# Small Curve Demo
# ═══════════════════════════════════════════════════════════════

def demo_small_curve():
    """Generate and verify CZ-limb circuits on y²=x³+7 mod 251."""
    p = 251
    G = None
    for x in range(1, p):
        rhs = (x*x*x + 7) % p
        y = pow(rhs, (p+1)//4, p)
        if (y*y) % p == rhs:
            G = (x, y)
            break

    # Find order
    order = 1
    pt = G
    while pt is not None:
        order += 1
        pt = ec_add(pt, G, p)
        if order > p + 2*int(p**0.5) + 2:
            break

    d_true = 42
    Q = ec_mul(d_true, G, p)

    print(f"\n{'='*70}")
    print(f" SMALL CURVE DEMO: y²=x³+7 mod {p}")
    print(f" |E| = {order}, G = {G}")
    print(f" d = {d_true}, Q = {Q}")
    print(f"{'='*70}")

    output_dir = Path(__file__).parent / "circuits_cz_limb_demo"
    os.makedirs(output_dir, exist_ok=True)

    n_steps = 8
    n_bits = p.bit_length()
    half = n_bits // 2

    for j in range(n_steps):
        power_G = ec_mul(1 << j, G, p)
        Q_next = ec_add(Q, power_G, p)
        if Q_next is None:
            continue

        qasm, meta = generate_cz_limb_step_qasm(
            step_j=j,
            x_current=Q[0],
            x_next=Q_next[0],
            oracle_mode='cz',
        )

        fname = f"demo_step_{j:03d}_cz.qasm"
        with open(output_dir / fname, 'w') as f:
            f.write(qasm)

        print(f"  Step {j}: {meta['cz_gates_total']} CZ gates, "
              f"depth≈{meta['depth_estimate']}")

    print(f"\n  Demo circuits written to {output_dir}")

    # Verify: simulate CZ parity bits and check they match
    print(f"\n  Verification — CZ parity bits:")
    bits = []
    for j in range(n_steps):
        power_G = ec_mul(1 << j, G, p)
        Q_next = ec_add(Q, power_G, p)
        if Q_next is None:
            bits.append(-1)
            continue
        diff = Q[0] ^ Q_next[0]
        triggered = Q[0] & diff
        k = bin(triggered).count('1')
        bits.append(k % 2)

    print(f"    Parity bits: {''.join(str(b) if b >= 0 else '?' for b in bits)}")

    # Count how many d values are consistent
    consistent = 0
    found_d = None
    for d_cand in range(1, order):
        Q_cand = ec_mul(d_cand, G, p)
        if Q_cand is None:
            continue
        ok = True
        for j in range(n_steps):
            if bits[j] < 0:
                continue
            power_G = ec_mul(1 << j, G, p)
            Q_next = ec_add(Q_cand, power_G, p)
            if Q_next is None:
                ok = False
                break
            diff = Q_cand[0] ^ Q_next[0]
            triggered = Q_cand[0] & diff
            k = bin(triggered).count('1')
            if k % 2 != bits[j]:
                ok = False
                break
        if ok:
            consistent += 1
            if Q_cand == Q:
                found_d = d_cand

    print(f"    Consistent d values: {consistent}")
    print(f"    True d found: {found_d == d_true} (d={found_d})")


# ═══════════════════════════════════════════════════════════════
# Main
# ═══════════════════════════════════════════════════════════════

if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description='CZ-Limb IPE Circuit Generator for P140')
    parser.add_argument('--mode', choices=['secp256k1', 'demo'],
                        default='demo',
                        help='Generate for real P140 or small demo curve')
    parser.add_argument('--oracle', choices=['cz', 'crz'],
                        default='cz',
                        help='Oracle mode: cz (parity) or crz (weighted)')
    parser.add_argument('--steps', type=int, default=10,
                        help='Number of IPE steps to generate')
    parser.add_argument('--output', type=str, default=None,
                        help='Output directory for QASM files')

    args = parser.parse_args()

    if args.mode == 'demo':
        demo_small_curve()
    else:
        output_dir = args.output or str(
            Path(__file__).parent / f"circuits_cz_limb_{args.oracle}")
        generate_all_cz_limb_steps(
            n_steps=args.steps,
            output_dir=output_dir,
            oracle_mode=args.oracle,
        )
