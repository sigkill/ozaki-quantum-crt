OPENQASM 3.0;
include "stdgates.inc";
// CRT-Ozaki IPE: U = add-2-mod-6, label=G_mod3
// Data register: 3 qubits, Control: 1 qubit
// Phase bits: 3

qubit[3] data;
qubit ctrl;
bit[3] phase_bits;

// Initialize data register to |0> (identity element)
// Data register represents indices in Z/6Z

// --- Step 0: U^4 = add-2-mod-6 ---
h ctrl;
// Controlled add 2 mod 6
// QFT
h data[0];
ctrl @ rz(1.5707963268) data[1], data[0];
ctrl @ rz(0.7853981634) data[2], data[0];
h data[1];
ctrl @ rz(1.5707963268) data[2], data[1];
h data[2];
swap data[0], data[2];
ctrl @ rz(1.5707963268) ctrl, data[0];
ctrl @ rz(3.1415926536) ctrl, data[1];
// QFT†
swap data[0], data[2];
h data[2];
ctrl @ rz(-1.5707963268) data[2], data[1];
h data[1];
ctrl @ rz(-0.7853981634) data[2], data[0];
ctrl @ rz(-1.5707963268) data[1], data[0];
h data[0];
// Mod 6 correction (conditional subtract)
h ctrl;
phase_bits[0] = measure ctrl;
reset ctrl;

// --- Step 1: U^2 = add-4-mod-6 ---
h ctrl;
// Controlled add 4 mod 6
// QFT
h data[0];
ctrl @ rz(1.5707963268) data[1], data[0];
ctrl @ rz(0.7853981634) data[2], data[0];
h data[1];
ctrl @ rz(1.5707963268) data[2], data[1];
h data[2];
swap data[0], data[2];
ctrl @ rz(3.1415926536) ctrl, data[0];
// QFT†
swap data[0], data[2];
h data[2];
ctrl @ rz(-1.5707963268) data[2], data[1];
h data[1];
ctrl @ rz(-0.7853981634) data[2], data[0];
ctrl @ rz(-1.5707963268) data[1], data[0];
h data[0];
// Mod 6 correction (conditional subtract)
// Semiclassical feedback
if (phase_bits[0]) rz(-1.5707963268) ctrl;
h ctrl;
phase_bits[1] = measure ctrl;
reset ctrl;

// --- Step 2: U^1 = add-2-mod-6 ---
h ctrl;
// Controlled add 2 mod 6
// QFT
h data[0];
ctrl @ rz(1.5707963268) data[1], data[0];
ctrl @ rz(0.7853981634) data[2], data[0];
h data[1];
ctrl @ rz(1.5707963268) data[2], data[1];
h data[2];
swap data[0], data[2];
ctrl @ rz(1.5707963268) ctrl, data[0];
ctrl @ rz(3.1415926536) ctrl, data[1];
// QFT†
swap data[0], data[2];
h data[2];
ctrl @ rz(-1.5707963268) data[2], data[1];
h data[1];
ctrl @ rz(-0.7853981634) data[2], data[0];
ctrl @ rz(-1.5707963268) data[1], data[0];
h data[0];
// Mod 6 correction (conditional subtract)
// Semiclassical feedback
if (phase_bits[0]) rz(-0.7853981634) ctrl;
if (phase_bits[1]) rz(-1.5707963268) ctrl;
h ctrl;
phase_bits[2] = measure ctrl;
reset ctrl;

// Measure data register (collapsed eigenstate)
bit[3] data_out;
data_out[0] = measure data[0];
data_out[1] = measure data[1];
data_out[2] = measure data[2];