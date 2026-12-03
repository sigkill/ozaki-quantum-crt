#!/usr/bin/env python3
"""
Regenerate ALL IBM-compatible QASM circuits for Shor's and Extended DLP demos.
Properly transpiled to ISA gates (cx, sx, rz, x) in QASM 3.0 format.
"""
import sys, os, json
sys.path.insert(0, '.')

from math import ceil, log2
import numpy as np
from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister, transpile
from qiskit.providers.fake_provider import GenericBackendV2
import qiskit.qasm3

# Import mult_permutation_matrix
from ozaki_quantum_demo import mult_permutation_matrix

# ISA backend
backend = GenericBackendV2(num_qubits=16, basis_gates=['cx', 'id', 'rz', 'sx', 'x'])

EXTRA_PE = 2  # Must match reconstruct.py

def build_semiclassical(generator, mod, group_order, m_i, bit_index, prev_bits):
    """Build semiclassical IPE circuit: 1 ancilla + n_work qubits, 1 classical bit."""
    n_work = ceil(log2(mod))
    n_pe = max(ceil(log2(m_i)), 1) + EXTRA_PE
    
    qr_anc = QuantumRegister(1, 'anc')
    qr_work = QuantumRegister(n_work, 'work')
    cr = ClassicalRegister(1, 'bit_0')
    qc = QuantumCircuit(qr_anc, qr_work, cr)
    
    # Init work to |1⟩ (group identity)
    qc.x(qr_work[0])
    
    # Hadamard on ancilla
    qc.h(qr_anc[0])
    
    # Semiclassical phase corrections from previous bits
    for prev_j, prev_bit in enumerate(prev_bits):
        if prev_bit:
            correction_angle = -np.pi / (2 ** (bit_index - prev_j))
            qc.p(correction_angle, qr_anc[0])
    
    # Controlled-U^{(N/m_i) * 2^bit_index}
    base_power = group_order // m_i
    power = (base_power * (2 ** bit_index)) % group_order
    if power != 0:
        g_pow = pow(generator, power, mod)
        U = mult_permutation_matrix(g_pow, mod)
        gate = QuantumCircuit(n_work, name=f'U_{g_pow}')
        gate.unitary(U, range(n_work))
        ctrl_gate = gate.to_gate().control(1)
        qc.append(ctrl_gate, [qr_anc[0]] + list(qr_work))
    
    # H + measure
    qc.h(qr_anc[0])
    qc.measure(qr_anc[0], cr[0])
    
    return qc


def generate_circuits(name, generator, mod, group_order, crt_moduli, output_dir):
    """Generate all semiclassical circuits for a given problem."""
    os.makedirs(output_dir, exist_ok=True)
    
    info = {
        'problem': name,
        'generator': generator,
        'modulus': mod,
        'group_order': group_order,
        'crt_moduli': crt_moduli,
        'extra_pe': EXTRA_PE,
        'circuits': []
    }
    
    for m_i in crt_moduli:
        n_pe = max(ceil(log2(m_i)), 1) + EXTRA_PE
        print(f'  mod-{m_i}: {n_pe} bits')
        
        for bit_idx in range(n_pe):
            # For bit0, no previous bits. For others, we use placeholder [0,0,...] 
            # since the actual prev_bits come from hardware results.
            # bit0 always has prev_bits=[]
            # For higher bits, the phase correction depends on actual measurements,
            # so we generate bit0 unconditionally and higher bits with prev_bits=0
            # (the user feeds back the real values)
            prev_bits = [0] * bit_idx  # placeholder
            
            qc = build_semiclassical(generator, mod, group_order, m_i, bit_idx, prev_bits)
            
            # Transpile to ISA
            tqc = transpile(qc, backend, optimization_level=2)
            
            # Count gates
            ops = dict(tqc.count_ops())
            cx_count = ops.get('cx', 0)
            total_gates = sum(v for k, v in ops.items() if k != 'measure')
            
            # Export QASM3
            filename = f'{name}_mod{m_i}_bit{bit_idx}.qasm'
            filepath = os.path.join(output_dir, filename)
            qasm_str = qiskit.qasm3.dumps(tqc)
            with open(filepath, 'w') as f:
                f.write(qasm_str)
            
            circuit_info = {
                'filename': filename,
                'modulus': m_i,
                'bit_index': bit_idx,
                'n_pe_total': n_pe,
                'prev_bits': prev_bits,
                'qubits': tqc.num_qubits,
                'cx_gates': cx_count,
                'total_gates': total_gates,
                'depth': tqc.depth()
            }
            info['circuits'].append(circuit_info)
            
            print(f'    bit{bit_idx}: {tqc.num_qubits}q, {cx_count} CX, depth={tqc.depth()} → {filename}')
    
    # Save metadata
    info_path = os.path.join(output_dir, f'{name}_circuit_info.json')
    with open(info_path, 'w') as f:
        json.dump(info, f, indent=2)
    
    return info


# ============================================================
# SHOR'S FACTORING DEMOS
# ============================================================
print('=' * 60)
print('GENERATING SHOR\'S FACTORING CIRCUITS')
print('=' * 60)

shor_dir = 'ibm_circuits/shor_v2'

# N=15, a=7: order r=4, CRT moduli for 4: [4] (4 is prime power, no CRT split needed)
# Actually for CRT-Ozaki, we factor the ORDER r into coprime parts
# r=4=4 (prime power), so CRT moduli = [4]
print('\nN=15, a=7, r=4:')
generate_circuits('shor_N15_a7', generator=7, mod=15, group_order=4, 
                  crt_moduli=[4], output_dir=shor_dir)

# N=21, a=2: order r=6, CRT moduli = [2, 3]
print('\nN=21, a=2, r=6:')
generate_circuits('shor_N21_a2', generator=2, mod=21, group_order=6,
                  crt_moduli=[2, 3], output_dir=shor_dir)

# N=35, a=2: order r=12, CRT moduli = [4, 3] (12=4*3)
print('\nN=35, a=2, r=12:')
generate_circuits('shor_N35_a2', generator=2, mod=35, group_order=12,
                  crt_moduli=[4, 3], output_dir=shor_dir)

# ============================================================
# EXTENDED DLP DEMOS
# ============================================================
print('\n' + '=' * 60)
print('GENERATING EXTENDED DLP CIRCUITS')
print('=' * 60)

dlp_dir = 'ibm_circuits/extended_dlp_v2'

# Z/13Z*: g=2, order=12, CRT moduli = [4, 3]
print('\nZ/13Z*, g=2, order=12:')
generate_circuits('dlp_Z13Zstar', generator=2, mod=13, group_order=12,
                  crt_moduli=[4, 3], output_dir=dlp_dir)

# Z/31Z*: g=3, order=30, CRT moduli = [2, 3, 5]
print('\nZ/31Z*, g=3, order=30:')
generate_circuits('dlp_Z31Zstar', generator=3, mod=31, group_order=30,
                  crt_moduli=[2, 3, 5], output_dir=dlp_dir)

print('\n' + '=' * 60)
print('ALL CIRCUITS GENERATED')
print('=' * 60)
