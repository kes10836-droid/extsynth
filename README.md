# extsynth — Exterior-Algebraic Fault-Tolerant Quantum Chemistry Compiler

[![License: AGPL v3](https://img.shields.io/badge/License-AGPL%20v3-blue.svg)](https://www.gnu.org/licenses/agpl-3.0)
[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)
[![OpenQASM 3.0](https://img.shields.io/badge/OpenQASM-3.0-informational.svg)](https://openqasm.com/)
[![Zero Heavy SDK](https://img.shields.io/badge/dependencies-numpy%20%2B%20scipy-success.svg)](#installation)

**`extsynth` v1.1.0** is a lightweight, zero-SDK-dependency fault-tolerant quantum compiler for molecular electronic-structure Hamiltonians and discrete Clifford+$T$ phase polynomials, exporting standards-compliant **OpenQASM 3.0** with built-in exact unitary and strict $\bmod 8$ phase verification.

- **Preprint (Zenodo, v1.2.0, Open Access CC BY 4.0):** [Exterior-Algebraic Compilation of Quantum Chemistry Hamiltonians: Affine Support Collapse and Free GL(3,2) CS-Absorption](https://zenodo.org/records/25657716) — Version DOI: `10.5281/zenodo.25657716` | Concept DOI (all versions): `10.5281/zenodo.25629810`

> **Dual Licensing:** `extsynth` is free and open-source for academic research, laboratories, and AGPLv3-compatible projects under the **GNU AGPLv3**. Commercial entities integrating `extsynth` into proprietary quantum compilers, cloud services, or closed-source SDKs without AGPLv3 source disclosure require a commercial license. See [`COMMERCIAL_LICENSE.md`](COMMERCIAL_LICENSE.md).

## What's New in v1.1.0

- **$O(md)$ Walsh–Hadamard Algebraic Detector (Arbitrary Rank $d$):** Replaced the $2^d$ state-enumeration cutoff ($d \le 10$) in Engine A with exact $O(md)$ hashing + iterative subspace doubling (Proposition 3.3 of the preprint), enabling affine support collapse at arbitrary active rank (e.g., `240 T` at rank 11 vs. `5,214 T` in v1.0.0).
- **Exact Residual Clifford Emission & Strict $\bmod 8$ Verification (Engine B):** Engine B now computes and emits exact residual diagonal Clifford corrections ($S, Z, S^\dagger, \mathrm{CZ}$ at $0$ $T$-cost) into OpenQASM 3.0 and verifies strict $\bmod 8$ equality (up to global phase only).
- **Strict Coefficient Tolerance (`coeff_tol=1e-12`):** Tightened magnitude-bucket grouping from `1e-7` to `1e-12` (configurable via `--coeff-tol`) and upgraded verification to compare against the original unrounded Hamiltonian coefficients.
- **Explicit Temporary-AND Accounting:** OpenQASM 3.0 headers and JSON reports explicitly note that emitted circuits use unitary `ccx`/`ccx` pairs for statevector verification while `4 T/Toffoli` estimates assume Gidney (2018) measurement-based uncomputation.

## Why `extsynth`?

Standard fault-tolerant compilers leave two major sources of algebraic redundancy untouched in equal-angle commuting Pauli cliques of molecular Hamiltonians:

1. **Continuous-Angle Trotterization (`Engine A` — `extsynth.continuous`):**
   - Gidney's Hamming-Weight Phasing (HWP) treats equal-angle commuting Pauli cliques as unstructured multisets.
   - `extsynth` exploits low-codimension affine spectral support via **Antipodal Affine Support Collapse** (Layer 1A, detected in $O(md)$ time via Walsh–Hadamard duality) and **Multi-Affine Sub-Clique Peeling** (Layer 1B), falling back to exact binary HWP (Layer 2) on unstructured residuals.
   - By cost-model selection on each clique, Engine A never exceeds Naive Trotterization or standalone Gidney HWP, cutting both arbitrary-angle $R_Z$ rotations and ancilla-computing Toffoli gates.

2. **Discrete Clifford+$T$ Phase Polynomials (`Engine B` — `extsynth.clifford_t`, experimental):**
   - Diagonalized molecular cliques carry substantial quadratic $\mathrm{CS}$ layers ($f_2 \in \Lambda^2(\mathbb{F}_2^d)$) alongside cubic $\mathrm{CCZ}$ layers ($f_3 \in \Lambda^3(\mathbb{F}_2^d)$).
   - `extsynth` combines exact $\bmod 8$ Darboux decomposition of $f_2$, exterior-algebraic $K_1$/$K_2$ factorization, **$\mathrm{CS}$-Guided Alternating Flip-Graph Search (FGS)**, **Exact $\mathrm{GL}(3,2)$ Free $\mathrm{CS}$-Absorption** via maximum bipartite matching, and exact residual diagonal Clifford corrections.

3. **Encoding Invariance (Up to Clifford Carry Layers):** Under invertible $\mathbb{F}_2$-linear fermion-to-qubit basis changes (Jordan–Wigner, Bravyi–Kitaev, parity, ternary-tree), the exterior-algebraic invariants ($\dim K_1$, $\dim K_2$, Darboux rank, $\mathrm{CCZ}$ rank, free $\mathrm{CS}$-absorption, and affine support codimension) are invariant, while 2-adic carries between phase layers are absorbed into diagonal Clifford corrections.

## Verified Benchmarks

### Engine A: Real Ab-Initio STO-3G Molecular Hamiltonians (OpenQASM 3.0)

Single Trotter step (`dt=0.1`, `coeff_tol=1e-12`). Resource estimates use the Gridsynth $\epsilon = 10^{-10}$ formula ($102\,T/R_Z + 4\,T/\mathrm{Toffoli}$, assuming Gidney 2018 measurement-based temporary-AND uncomputation). Reported unitary errors are **ideal-$R_Z$** OpenQASM 3.0 statevector verification errors (full circuit for $\mathrm{H}_2$; up to 25 selected affine blocks for $\mathrm{LiH}, \mathrm{BeH}_2, \mathrm{H}_2\mathrm{O}$), distinct from Gridsynth approximation error $\epsilon$:

| Molecule (STO-3G) | Qubits / Paulis | Naive Trotter | Gidney HWP | **`extsynth` v1.1** | vs. Naive | **vs. HWP** | Toffolis vs. HWP | Ideal-$R_Z$ Max Err |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **$\mathrm{H}_2$** | 4q / 14 | 1,428 $T$ | 1,338 $T$ | **1,228 $T$** | −14.0% | **−8.2%** | −66.7% | $3.47 \times 10^{-16}$ |
| **$\mathrm{LiH}$** | 12q / 630 | 64,260 $T$ | 45,630 $T$ | **40,800 $T$** | −36.5% | **−10.6%** | −45.5% | $2.22 \times 10^{-16}$ |
| **$\mathrm{BeH}_2$** | 14q / 665 | 67,830 $T$ | 49,240 $T$ | **43,790 $T$** | −35.4% | **−11.1%** | −45.0% | $2.22 \times 10^{-16}$ |
| **$\mathrm{H}_2\mathrm{O}$** | 14q / 1,085 | 110,670 $T$ | 84,420 $T$ | **73,990 $T$** | −33.1% | **−12.3%** | −38.0% | $2.22 \times 10^{-16}$ |

Compilation time for 14-qubit $\mathrm{H}_2\mathrm{O}$: **0.11 s** on a single CPU core.

### Engine B: Discrete Clifford+$T$ Molecular Cliques (Directly Reproducible CLI Output)

Exact output of `extsynth clifford-t --qubits 8,10,12 --steps 150` on Jordan–Wigner $\alpha\beta$ double-excitation cliques (100% strict $\bmod 8$ verified; `Full T = 4*CCZ + 3*Net_CS + Lin_T1`, `Factory = 2*CCZ + 2*Net_CS + Lin_T1`):

| System | Cliques / Paulis | CCZ | Free $\mathrm{CS}$-Abs | Net $\mathrm{CS}$ | Lin. $T_1$ | Full $T$ (vs. Naive) | Factory $T$-eq (vs. Naive) | Time |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **8q** | 18 / 288 | 44 | 8 / 8 (**100%**) | 0 | 0 | **176 (−38.9%)** | **88 (−69.4%)** | 0.46 s |
| **10q** | 48 / 800 | 132 | 24 / 39 (**61.5%**) | 15 | 21 | **594 (−25.8%)** | **315 (−60.6%)** | 1.38 s |
| **12q** | 91 / 1,800 | 386 | 95 / 215 (**44.2%**) | 120 | 271 | **2,175 (+20.8%)** | **1,283 (−28.7%)** | 5.33 s |

At 12 qubits, greedy clique partitioning increases unabsorbed $\mathrm{CS}$ and linear $T_1$ overhead so Full $T$ rises by `+20.8%` while Magic-State Factory cost remains `-28.7%` below naive — documenting the exact scaling boundary of the current greedy FGS prototype.

### Honest Boundary Diagnostic: Dense $\mathrm{GF}(2^p)$ Multiplication Tensors

Engine B's lightweight $K_2$ + FGS kernel on dense pure-cubic $\mathrm{GF}(2^p)$ tensors ($f_2 = 0$, $K_1 = 0$):
- $\mathrm{GF}(2^2)$: **3 $\mathrm{CCZ}$** (SOTA: 3)
- $\mathrm{GF}(2^3)$: **6 $\mathrm{CCZ}$** (SOTA: 6)
- $\mathrm{GF}(2^4)$: **11 $\mathrm{CCZ}$** (SOTA: 9)
- $\mathrm{GF}(2^5)$: **18 $\mathrm{CCZ}$** (SOTA: 13)

Dense bilinear multiplication tensors without quadratic structure remain better served by dedicated TODD / RL / BCO+SGE solvers.

## Installation

```bash
git clone https://github.com/kes10836-droid/extsynth.git
cd extsynth
pip install -e .
```

Run the built-in verification test suite:

```bash
python -m unittest discover -s tests -v
```

## Quickstart

### CLI

```bash
# Run full 4-molecule STO-3G benchmark (H2, LiH, BeH2, H2O)
extsynth bench --molecules h2,lih,beh2,h2o

# Compile a preset or external JSON / Qiskit SparsePauliOp Hamiltonian to OpenQASM 3.0
extsynth compile --molecule h2o --dt 0.1 --coeff-tol 1e-12 --output h2o.qasm --report h2o_report.json
extsynth compile --input my_hamiltonian.json --dt 0.1 --output circuit.qasm

# Run Engine B discrete Clifford+T benchmark
extsynth clifford-t --qubits 8,10,12 --steps 150
```

### Python API

```python
from extsynth import get_preset_hamiltonian, compile_hamiltonian_trotter

mol = get_preset_hamiltonian("h2o")
qasm3, report = compile_hamiltonian_trotter(mol["hamiltonian"], dt=0.1, name=mol["name"])
print(report["extsynth"])
```

## Commercial Licensing & Roadmap

- **Academic & Open-Source Use:** Free under **GNU AGPLv3**.
- **Commercial / Proprietary Use:** Embedding `extsynth` in closed-source quantum SDKs, cloud compilers, or commercial SaaS platforms requires a commercial license (see [`COMMERCIAL_LICENSE.md`](COMMERCIAL_LICENSE.md)).
- **Planned v2.0 Roadmap:** C++20 / SIMD bitmask core, PyPI packaging, OpenFermion/PySCF/Qiskit/FTCircuitBench adapters, and Double-Factorization support. Contact: **Oleksandr Kiselov** (`kes10836@gmail.com`).

## Citation

If you use `extsynth` in academic research, please cite the Zenodo preprint:

```bibtex
@misc{kiselov2026extsynth,
  author       = {Oleksandr Kiselov},
  title        = {Exterior-Algebraic Compilation of Quantum Chemistry Hamiltonians:
                  Affine Support Collapse and Free GL(3,2) CS-Absorption},
  year         = {2026},
  month        = dec,
  publisher    = {Zenodo},
  version      = {1.2.0},
  doi          = {10.5281/zenodo.25657716},
  url          = {https://zenodo.org/records/25657716}
}
```
