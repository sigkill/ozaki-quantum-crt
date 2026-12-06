OPENQASM 2.0;
include "qelib1.inc";

// CZ-Limb IPE Step 5 — CZ oracle
// Architecture: 128 data + 1 control = 129 qubits
// Lower limb: 3 CZ gates
// Upper limb: 0 CZ gates
// Total oracle gates: 3

qreg d[128];
qreg c[1];
creg b[1];

// === Step 1: Hadamard on control ===
h c[0];

// === Step 2: Load lower limb (bits 0-127 of x_current) ===
x d[0];
x d[1];
x d[5];
x d[7];

// === Step 3: CZ oracle — lower limb (3 gates) ===
cz c[0], d[0];
cz c[0], d[1];
cz c[0], d[7];

// === Step 4: Reset data register (safe — CZ/CRz kept it separable) ===
x d[0];
x d[1];
x d[5];
x d[7];

// === Step 5: Load upper limb (bits 128-255 of x_current) ===
// (no bits set in upper limb)

// === Step 6: CZ oracle — upper limb (0 gates) ===

// === Step 7: Reset data register ===
// (nothing to reset)

// === Step 8: No phase feedback (first step) ===

// === Step 9: Hadamard + measure ===
h c[0];
measure c[0] -> b[0];