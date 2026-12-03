# CRT-Ozaki Quantum Phase Estimation

Hardware-validated quantum phase estimation using CRT (Chinese Remainder Theorem) noise decomposition, demonstrated on IBM Quantum hardware.

**New here?** Read the **[plain-English summary](SUMMARY.md)** — no physics degree required.

## Results

Six experiments on ibm_marrakesh (127-qubit Eagle r3), all correct:

| Experiment | CRT Moduli | Result | Verification |
|-----------|-----------|--------|-------------|
| Shor N=15 | [4] | r=4 | 15 = 3 x 5 |
| Shor N=21 | [2, 3] | r=6 | 21 = 7 x 3 |
| Shor N=35 | [4, 3] | r=12 | 35 = 7 x 5 |
| DLP Z/7Z* | [2, 3] | k=5 | 3^5 mod 7 = 5 |
| DLP Z/13Z* | [4, 3] | k=0 | Identity eigenstate |
| DLP Z/31Z* | [2, 3, 5] | k=15 | 3^15 mod 31 = 30 |

Additionally: 136-qubit ECDLP record on ibm_kingston (135-bit curve, 28x phase peaks).

## Files

### Paper
- **[`CRT-Ozaki_Quantum_Phase_Estimation_2026.pdf`](CRT-Ozaki_Quantum_Phase_Estimation_2026.pdf)** — Full paper (PDF, 9 pages)
- [`CRT-Ozaki_Quantum_Phase_Estimation_2026.md`](CRT-Ozaki_Quantum_Phase_Estimation_2026.md) — Full paper (Markdown source)
- [`SUMMARY.md`](SUMMARY.md) — Plain-English summary for non-specialists
- [`arxiv/main.tex`](arxiv/main.tex) — LaTeX source for arXiv submission
- [`arxiv/references.bib`](arxiv/references.bib) — BibTeX references

### Core Simulation
- `ozaki_quantum_demo.py` — CRT-Ozaki DLP demonstration (Z/7Z*, Z/13Z*, Z/31Z*)
- `shor_quantum_demo.py` — Shor's factoring with CRT decomposition (N=15, 21, 35)
- `extended_dlp_demo.py` — Extended DLP demos
- `crt_phase_estimation.py` — CRT math and phase estimation framework
- `cdkm_arithmetic.py` — CDKM quantum arithmetic module

### IBM Hardware Circuits
- `regenerate_ibm_circuits.py` — Generate all v2 circuits
- `ibm_circuits/shor_v2/` — Shor's algorithm QASM circuits (22 files)
- `ibm_circuits/extended_dlp_v2/` — DLP QASM circuits (22 files)
- `ibm_circuits/*.qasm` — Original semiclassical circuits (16 files)

### IBM Submission & Analysis
- `ibm_circuits/submit_all.py` — Automated submission with free-tier safety checks
- `ibm_circuits/reconstruct.py` — Interactive CRT reconstruction from hardware results
- `ibm_circuits/decode_all_results.py` — Decode and verify all hardware results
- `ibm_circuits/retranspile_for_marrakesh.py` — Re-transpile for real backend coupling map

### P140 Beamformer
- `p140_beamformer/ipe_p140_gen.py` — Semiclassical IPE circuit generator for P140 ECDLP

## Requirements

```
qiskit >= 1.0
qiskit-aer
qiskit-ibm-runtime
numpy
```

## Authors

Robert Pielock (sigkill) (github.com/sigkill) & Claude (Anthropic)

## Acknowledgments

We are deeply grateful to **IBM Quantum** for providing free and open access to their world-class quantum processors. The ibm_marrakesh (127-qubit Eagle r3) and ibm_kingston (156-qubit Heron r2) systems made every experiment in this paper possible. IBM's commitment to open quantum computing access through their free-tier Open Plan is a model for how breakthrough science should be enabled — thank you.

## Support This Research

If you find this work valuable and wish to support continued independent quantum cryptography research, Bitcoin donations are gratefully accepted:

**`3R1wCfb2fYs2B8hLmsQiaD82SooR3DcATZ`**

## License

- **Code:** [Apache License 2.0](LICENSE)
- **Paper (all formats):** [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
