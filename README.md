# extsynth — Exterior-Algebraic Fault-Tolerant Quantum Chemistry Compiler

[![License: AGPL v3](https://img.shields.io/badge/License-AGPL%20v3-blue.svg)](https://www.gnu.org/licenses/agpl-3.0)
[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)
[![OpenQASM 3.0](https://img.shields.io/badge/OpenQASM-3.0-informational.svg)](https://openqasm.com/)
[![Zero Heavy SDK](https://img.shields.io/badge/dependencies-numpy%20%2B%20scipy-success.svg)](#installation)
**Preprint (Zenodo, Open Access, DOI: `10.5281/zenodo.25629811`):** O. Kiselov, *Exterior-Algebraic Compilation of Quantum Chemistry Hamiltonians: Affine Support Collapse and Free GL(3,2) CS-Absorption* (2026) — [https://zenodo.org/records/25629811](https://zenodo.org/records/25629811)

**`extsynth`** is a lightweight, zero-SDK-dependency fault-tolerant quantum compiler for molecular electronic-structure Hamiltonians and discrete Clifford+$T$ phase polynomials, exporting standards-compliant **OpenQASM 3.0** with built-in exact unitary and $\bmod 8$ verification.

> **Dual Licensing:** `extsynth` is free and open-source for academic research, laboratories, and AGPLv3-compatible projects under the **GNU AGPLv3**. Commercial entities integrating `extsynth` into proprietary quantum compilers, cloud services, or closed-source SDKs without AGPLv3 source disclosure require a commercial license. See [`COMMERCIAL_LICENSE.md`](COMMERCIAL_LICENSE.md).

## Why `extsynth`?

Standard fault-tolerant compilers leave two major sources of algebraic redundancy untouched in molecular Hamiltonians:

1. **Continuous-Angle Trotterization (`Engine A` — `extsynth.continuous`):**
   - Gidney's Hamming-Weight Phasing (HWP) treats equal-angle commuting Pauli cliques as unstructured multisets.
   - `extsynth` exploits the low-codimension affine spectral support of fermionic excitations via **Antipodal Affine Support Collapse** (Layer 1A) and **Multi-Affine Sub-Clique Peeling** (Layer 1B), falling back to exact binary HWP (Layer 2) only on unstructured residuals.
   - Strictly dominates both Naive Trotterization and standalone Gidney HWP on every clique, cutting both arbitrary-angle $R_Z$ rotations and ancilla-computing Toffoli gates.

2. **Discrete Clifford+$T$ Phase Polynomials (`Engine B` — `extsynth.clifford_t`):**
   - Recent pure-cubic tensor solvers assume $f_2 = 0$, whereas diagonalized molecular cliques carry substantial quadratic $\mathrm{CS}$ layers ($f_2 \in \Lambda^2(\mathbb{F}_2^d)$).
   - `extsynth` performs exact $\bmod 8$ Darboux decomposition of $f_2$, exterior-algebraic $K_1$/$K_2$ factorization (OF2-M/Q), **$\mathrm{CS}$-Guided Alternating Flip-Graph Search (FGS)**, and **Exact $\mathrm{GL}(3,2)$ Free $\mathrm{CS}$-Absorption** via maximum bipartite matching—absorbing up to **100%** of Darboux $\mathrm{CS}$ gates into $4T$ temporary-AND $\mathrm{CCZ}$ ancillas at **0 extra $T$-cost**.

3. **Encoding Invariance:** All exterior-algebraic non-Clifford invariants ($\dim K_1$, $\dim K_2$, Darboux rank, $\mathrm{CCZ}$ rank, free $\mathrm{CS}$-absorption, and affine support codimension) are strictly invariant across Jordan–Wigner, Bravyi–Kitaev, parity, and ternary-tree fermion-to-qubit encodings.

## Verified Benchmarks

### Engine A: Real Ab-Initio STO-3G Molecular Hamiltonians (OpenQASM 3.0)

Single Trotter step, Gridsynth $\epsilon = 10^{-10}$ ($102\,T/R_Z + 4\,T/\mathrm{Toffoli}$), exact statevector unitary verification on emitted OpenQASM 3.0:

| Molecule (STO-3G) | Qubits / Paulis | Naive Trotter | Gidney HWP | **`extsynth` v1.0** | vs. Naive | **vs. HWP** | Toffolis vs. HWP | Max QASM3 Error |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **$\mathrm{H}_2$** | 4q / 14 | 1,428 $T$ | 1,338 $T$ | **1,228 $T$** | −14.0% | **−8.2%** | −66.7% | $3.47 \times 10^{-16}$ |
| **$\mathrm{LiH}$** | 12q / 630 | 64,260 $T$ | 45,630 $T$ | **40,800 $T$** | −36.5% | **−10.6%** | −45.5% | $2.22 \times 10^{-16}$ |
| **$\mathrm{BeH}_2$** | 14q / 665 | 67,830 $T$ | 49,240 $T$ | **43,790 $T$** | −35.4% | **−11.1%** | −45.0% | $2.22 \times 10^{-16}$ |
| **$\mathrm{H}_2\mathrm{O}$** | 14q / 1,085 | 110,670 $T$ | 84,420 $T$ | **73,990 $T$** | −33.1% | **−12.4%** | −38.0% | $2.22 \times 10^{-16}$ |

Compilation time for 14-qubit $\mathrm{H}_2\mathrm{O}$: **0.15 s** (1.17 s including ab-initio STO-3G RHF integral generation) on a single CPU core.

### Engine B: Discrete Clifford+$T$ Molecular Cliques (100% $\bmod 8$ Verified)

Jordan–Wigner $\alpha\beta$ double-excitation molecular cliques under Unitary ($4T/\mathrm{CCZ} + 3T/\mathrm{CS}$) and Magic-State Factory ($2T/\mathrm{CCZ} + 2T/\mathrm{CS}$) cost models:

| System | Cliques / Paulis | Naive JW | Free $\mathrm{CS}$-Absorption | Full $T$ ($4\mathrm{CCZ}+3\mathrm{CS}$) | Factory ($2\mathrm{CCZ}+2\mathrm{CS}$) | Time |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **8q** | 18 / 288 | 288 $T$ | 8 / 8 (**100%**) | **176 $T$ (−38.9%)** | **88 $T$-eq (−69.4%)** | 0.71 s |
| **10q** | 54 / 800 | 800 $T$ | 33 / 35 (**94.3%**) | **574 $T$ (−28.2%)** | **292 $T$-eq (−63.5%)** | 2.33 s |
| **12q** | 96 / 1,800 | 1,800 $T$ | 62 / 116 (**53.4%**) | **1,490 $T$ (−17.2%)** | **810 $T$-eq (−55.0%)** | 4.51 s |

### Honest Boundary Diagnostic: Dense $\mathrm{GF}(2^p)$ Multiplication Tensors

To document exact domain boundaries, Engine B's lightweight $K_2$ + FGS kernel was also tested on dense pure-cubic $\mathrm{GF}(2^p)$ tensors ($f_2 = 0$, $K_1 = 0$):
- $\mathrm{GF}(2^2)$: **3 $\mathrm{CCZ}$** (exact SOTA: 3, 0.03 s)
- $\mathrm{GF}(2^3)$: **6 $\mathrm{CCZ}$** (exact SOTA: 6, 0.02 s)
- $\mathrm{GF}(2^4)$: **11 $\mathrm{CCZ}$** (SOTA: 9, 0.85 s)
- $\mathrm{GF}(2^5)$: **18 $\mathrm{CCZ}$** (SOTA: 13, 5.09 s)

Dense bilinear multiplication tensors without quadratic structure remain best served by dedicated deep RL or BCO+SGE solvers, whereas sparse fermionic chemistry Hamiltonians with affine support and $f_2 \neq 0$ are the exact regime where `extsynth` excels.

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
extsynth compile --molecule h2o --dt 0.1 --output h2o.qasm --report h2o_report.json
extsynth compile --input my_hamiltonian.json --dt 0.1 --output circuit.qasm

# Run Engine B discrete Clifford+T benchmark
extsynth clifford-t --qubits 8,10
```

### Python API

```python
from extsynth import get_preset_hamiltonian, compile_hamiltonian_trotter

mol = get_preset_hamiltonian("h2o")
qasm3, report = compile_hamiltonian_trotter(mol["hamiltonian"], dt=0.1, name=mol["name"])
print(report["extsynth"])
```

## Commercial Licensing & Enterprise C++20 Roadmap

- **Academic & Open-Source Use:** Free under **GNU AGPLv3**.
- **Commercial / Proprietary Use:** Embedding `extsynth` in closed-source quantum SDKs, cloud compilers, or commercial SaaS platforms requires a commercial license (see [`COMMERCIAL_LICENSE.md`](COMMERCIAL_LICENSE.md)).
- **Enterprise Scaling & R&D:** A high-throughput **C++20 / SIMD bitmask backend** targeting 50–100+ qubit active spaces ($10^5\text{--}10^6$ Pauli terms, Double Factorization, and Qubitization `SELECT` integration) is available for R&D partnerships and custom integration. Contact: **Oleksandr Kiselov** (`kes10836@gmail.com`).

## Citation
**Preprint (Zenodo, Open Access, DOI: `10.5281/zenodo.25629811`):** O. Kiselov, *Exterior-Algebraic Compilation of Quantum Chemistry Hamiltonians: Affine Support Collapse and Free GL(3,2) CS-Absorption* (2026) — [https://zenodo.org/records/25629811](https://zenodo.org/records/25629811)

If you use `extsynth` in academic research, please cite:

```bibtex
@misc{kiselov2026extsynth,
  author       = {Oleksandr Kiselov},
  title        = {Exterior-Algebraic Compilation of Quantum Chemistry Hamiltonians:
                  Affine Support Collapse and Free GL(3,2) CS-Absorption},
  year         = {2026},
  howpublished = {Preprint / Software release extsynth v1.0.0},
  note         = {Available at https://github.com/kes10836-droid/extsynth}
}
```
