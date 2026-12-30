# extsynth — Exterior-Algebraic Fault-Tolerant Quantum Chemistry Compiler

[License: AGPL v3](https://www.google.com/search?q=https%3A%2F%2Fwww.gnu.org%2Flicenses%2Fagpl-3.0)
[Python 3.10+](https://www.google.com/search?q=https%3A%2F%2Fwww.python.org%2Fdownloads%2F)
[OpenQASM 3.0](https://www.google.com/search?q=https%3A%2F%2Fopenqasm.com%2F)
[](#installation)

**`extsynth` v2.1.0** is a lightweight, zero-SDK-dependency fault-tolerant quantum compiler for molecular electronic-structure Hamiltonians, discrete Clifford+$T$ phase polynomials, and high-distance ($d_Z \in \{4, 5, 6\}$) Magic State Distillation (MSD) resource estimation, exporting standards-compliant **OpenQASM 3.0** with built-in exact unitary and strict $\bmod 8$ phase verification.

- **Compiler Preprint (Zenodo, v1.2.0, CC BY 4.0):** [Exterior-Algebraic Compilation of Quantum Chemistry Hamiltonians: Affine Support Collapse and Free GL(3,2) CS-Absorption](https://www.google.com/search?q=https%3A%2F%2Fzenodo.org%2Frecords%2F25657716) — Version DOI: `10.5281/zenodo.25657716` | Concept DOI: `10.5281/zenodo.25629810`
- **MSD Factory Preprint (Zenodo, v1.0.0, CC BY 4.0):** [Compact High-Distance Generalised Triorthogonal Magic State Distillation Beyond n=54](https://doi.org/10.5281/zenodo.25792076) — Version DOI: `10.5281/zenodo.25792076`

> **Dual Licensing:** `extsynth` is free and open-source for academic research, laboratories, and AGPLv3-compatible projects under the **GNU AGPLv3**. Commercial entities integrating `extsynth` into proprietary quantum compilers, cloud services, or closed-source SDKs without AGPLv3 source disclosure require a commercial license. See [COMMERCIAL\_LICENSE.md](https://www.google.com/search?q=COMMERCIAL_LICENSE.md).

## What's New in v2.1.0

- **Strict Unitary Fix & Exhaustive Verification (Engine B):** Finalized GL(3,2)-absorbed CCZ bases before computing residual diagonal Clifford corrections and propagated Pauli signs from Clifford diagonalization. Exhaustive 3-qubit $Z$-subset QASM unitary verification passes **127/127** (`max_dist = 3.14e-16`), alongside commuting $X/Y/Z$ cliques.
- **High-Distance MSD Factory Library Beyond $n=54$ (`factories.py`):** Added 6 independently verified $d_Z \in \{4, 5, 6\}$ generalised triorthogonal factories (`msd_beyond54_catalog.json`, `verify_msd_beyond54.py`) with exact 60-digit MacWilliams batch and per-output marginal error rates (`eps_per_output_max`) and exact incomplete-batch rounding.
- **$O(md)$ Walsh–Hadamard Algebraic Detector (Arbitrary Rank $d$):** Exact $O(md)$ hashing + iterative subspace doubling in Engine A scales cleanly to 42-qubit molecular Hamiltonians (125,699 Paulis) with no $2^d$ cutoff.
- **Strict Coefficient Tolerance (`coeff_tol=1e-12`):** Tightened magnitude-bucket grouping from `1e-7` to `1e-12` (configurable via `--coeff-tol`) and verified against unrounded Hamiltonian coefficients.

## Why `extsynth`?

Standard fault-tolerant compilers leave two major sources of algebraic redundancy untouched in equal-angle commuting Pauli cliques of molecular Hamiltonians:

1. **Continuous-Angle Trotterization (`Engine A` — `extsynth.continuous`):**
   - Gidney's Hamming-Weight Phasing (HWP) treats equal-angle commuting Pauli cliques as unstructured multisets.
   - `extsynth` exploits low-codimension affine spectral support via **Antipodal Affine Support Collapse** (Layer 1A, detected in $O(md)$ time via Walsh–Hadamard duality) and **Multi-Affine Sub-Clique Peeling** (Layer 1B), falling back to exact binary HWP (Layer 2) on unstructured residuals.
   - By cost-model selection on each clique, Engine A never exceeds Naive Trotterization or standalone Gidney HWP, cutting both arbitrary-angle $R_Z$ rotations and ancilla-computing Toffoli gates.

2. **Discrete Clifford+$T$ Phase Polynomials (`Engine B` — `extsynth.clifford_t`, experimental):**
   - Diagonalized molecular cliques carry substantial quadratic $\mathrm{CS}$ layers ($f_2 \in \Lambda^2(\mathbb{F}_2^d)$) alongside cubic $\mathrm{CCZ}$ layers ($f_3 \in \Lambda^3(\mathbb{F}_2^d)$).
   - `extsynth` combines exact $\bmod 8$ Darboux decomposition of $f_2$, exterior-algebraic $K_1$/$K_2$ factorization, **$\mathrm{CS}$-Guided Alternating Flip-Graph Search (FGS)**, **Exact $\mathrm{GL}(3,2)$ Free $\mathrm{CS}$-Absorption** via maximum bipartite matching, and exact residual diagonal Clifford corrections.

3. **High-Distance Generalised Triorthogonal MSD Backend (`extsynth.factories`):**
   - Extends the $n \le 54$ classification (`arXiv:2609.30860`) to $n \in \{64, 93, 127, 128\}$ with exact MacWilliams batch and per-output marginal error rates and a standalone zero-trust matrix verifier (`verify_msd_beyond54.py`).

## Verified Benchmarks

### Engine A: Real Ab-Initio STO-3G Molecular Hamiltonians (4 to 42 Qubits)

Single Trotter step (`dt=0.1`, `coeff_tol=1e-12`). Resource estimates use the Gridsynth $\epsilon = 10^{-10}$ formula ($102\,T/R_Z + 4\,T/\mathrm{Toffoli}$, assuming Gidney 2018 measurement-based temporary-AND uncomputation). Reported unitary errors are **ideal-$R_Z$** OpenQASM 3.0 statevector verification errors (full circuit for $\mathrm{H}_2$; up to 25 selected affine blocks for larger molecules), distinct from Gridsynth approximation error $\epsilon$:

| Molecule (STO-3G) | Qubits / Paulis | Naive Trotter | Gidney HWP | **`extsynth` v2.1** | vs. Naive | **vs. HWP** | Toffolis vs. HWP | Engine A Time | Ideal-$R_Z$ Max Err |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **$\mathrm{H}_2$** | 4q / 14 | 1,428 $T$ | 1,338 $T$ | **1,228 $T$** | −14.0% | **−8.2%** | −66.7% | 0.01 s | $3.47 \times 10^{-16}$ |
| **$\mathrm{LiH}$** | 12q / 630 | 64,260 $T$ | 45,630 $T$ | **40,800 $T$** | −36.5% | **−10.6%** | −45.5% | 0.06 s | $2.22 \times 10^{-16}$ |
|| **$\mathrm{N}_2$** | 20q / 2,950 | 300,900 $T$ | 179,906 $T$ | **167,076 $T$** | −44.5% | **−7.1%** | −38.8% | $2.22 \times 10^{-16}$ |
| **$\mathrm{H}_2\mathrm{CO}$** | 24q / 9,256 | 944,112 $T$ | 669,402 $T$ | **599,822 $T$** | −36.5% | **−10.4%** | −41.8% | $2.22 \times 10^{-16}$ |
| **$\mathrm{C}_2\mathrm{H}_4$** | 28q / 8,918 | 909,636 $T$ | 629,916 $T$ | **574,126 $T$** | −36.9% | **−8.9%** | −44.8% | $3.89 \times 10^{-16}$ |
| **$\mathrm{CO}_2$** | 30q / 16,169 | 1,649,238 $T$ | 945,836 $T$ | **885,506 $T$** | −46.3% | **−6.4%** | −37.9% | $2.22 \times 10^{-16}$ |
| **$\mathrm{C}_3\mathrm{H}_6$** | 42q / 125,699 | 12,821,298 $T$ | 6,333,748 $T$ | **6,050,988 $T$** | −52.8% | **−4.5%** | −28.7% | $4.58 \times 10^{-16}$ |

Compilation time: **0.11 s** (14q $\mathrm{H}_2\mathrm{O}$), **1.95 s** (30q $\mathrm{CO}_2$), **44.26 s** (42q $\mathrm{C}_3\mathrm{H}_6$, 125,699 Paulis, −31,828 Toffolis and −282,760 $T$ vs. Gidney HWP).

### High-Distance MSD Factories Beyond $n=54$ (`factories.py`, Zenodo DOI `10.5281/zenodo.25792076`)

Exact 60-digit MacWilliams evaluations verified via `python3 verify_msd_beyond54.py msd_beyond54_catalog.json` (PASS 6/6):

| Protocol | Parameters | Leading $a_d$ (batch / max marginal) | $p = 10^{-3}$: T/out & $\max_i \varepsilon_i$ | $p = 10^{-4}$: T/out & $\max_i \varepsilon_i$ |
| :--- | :--- | :---: | :---: | :---: |
| **`CYC-127T-to-5T-d5`** | `[[127, 5, d_Z=5]]`, $N=19$ | 16,002 / 8,126 | **28.84 T/out**, $8.33 \times 10^{-12}$ | **25.72 T/out**, $8.14 \times 10^{-17}$ |
| **`CANON-93T-to-3T-d5`** | `[[93, 3, d_Z=5]]`, $N=18$, `|B|=0` | 1,023 / 651 | **34.02 T/out**, $6.68 \times 10^{-13}$ | **31.29 T/out**, $6.52 \times 10^{-18}$ |
| **`HYBRID-93T-to-CS-d5`** | `[[93, 2, d_Z=5]]`, $N=17$, $\mathrm{CS}_{12}$ | 702 | **102.07 T/CS**, $7.23 \times 10^{-13}$ | **93.87 T/CS**, $7.04 \times 10^{-18}$ |
| **`RM26-64T-to-2CCZ-d4`** | `[[64, 6, d_Z=4]]`, $N=13$, $\mathrm{CCZ}^2$ | 9,968 / 8,512 | **34.12 T/CCZ**, $8.55 \times 10^{-9}$ | — |
| **`EXT-128-CCZ-k3-d6`** | `[[128, 3, d_Z=6]]`, $N=18$, $\mathrm{CCZ}_{123}$ | 298,512 | **145.49 T/CCZ**, $3.00 \times 10^{-13}$ | — |
 **$\mathrm{BeH}_2$** | 14q / 665 | 67,830 $T$ | 49,240 $T$ | **43,790 $T$** | −35.4% | **−11.1%** | −45.0% | 0.07 s | $2.22 \times 10^{-16}$ |
| **$\mathrm{H}_2\mathrm{O}$** | 14q / 1,085 | 110,670 $T$ | 84,420 $T$ | **73,990 $T$** | −33.1% | **−12.3%** | −38.0% | 0.11 s | $2.22 \times 10^{-16}$ |
| **$\mathrm{N}_2$** | 20q / 2,950 | 300,900 $T$ | 179,906 $T$ | **167,076 $T$** | −44.5% | **−7.1%** | −38.8% | 0.32 s | $2.22 \times 10^{-16}$ |
| **$\mathrm{H}_2\mathrm{CO}$** | 24q / 9,256 | 944,112 $T$ | 669,402 $T$ | **599,822 $T$** | −36.5% | **−10.4%** | −41.8% | 1.05 s | $2.22 \times 10^{-16}$ |
| **$\mathrm{C}_2\mathrm{H}_4$** | 28q / 8,918 | 909,636 $T$ | 629,916 $T$ | **574,126 $T$** | −36.9% | **−8.9%** | −44.8% | 0.98 s | $3.89 \times 10^{-16}$ |
| **$\mathrm{CO}_2$** | 30q / 16,169 | 1,649,238 $T$ | 945,836 $T$ | **885,506 $T$** | −46.3% | **−6.4%** | −37.9% | 1.95 s | $2.22 \times 10^{-16}$ |
| **$\mathrm{C}_3\mathrm{H}_6$** (cyclopropane) | 42q / 125,699 | 12,821,298 $T$ | 6,333,748 $T$ | **6,050,988 $T$** | −52.8% | **−4.5%** | −28.7% | 44.26 s | $4.58 \times 10^{-16}$ |

On 42-qubit cyclopropane ($\mathrm{C}_3\mathrm{H}_6$, 14,625 commuting cliques), affine support collapse triggers on 7,280 cliques, cutting **31,828 Toffolis (−28.7%)** and **282,760 $T$-gates** per Trotter step relative to Gidney HWP.

### High-Distance MSD Factories Beyond $n=54$ (`factories.py`)

Exact 60-digit Krawtchouk–MacWilliams evaluations verified directly from raw binary generator matrices via `python3 verify_msd_beyond54.py msd_beyond54_catalog.json` (PASS 6/6):

| Protocol | Parameters | Leading $a_d$ (batch / max marginal) | $p = 10^{-3}$: T/out & $\max_i \varepsilon_i$ | $p = 10^{-4}$: T/out & $\max_i \varepsilon_i$ |
| :--- | :--- | :---: | :---: | :---: |
| **`CYC-127T-to-5T-d5`** | `[[127, 5, d_Z=5]]`, $N=19$ | 16,002 / 8,126 | **28.84 T/out**, $8.33 \times 10^{-12}$ | **25.72 T/out**, $8.14 \times 10^{-17}$ |
| **`CANON-93T-to-3T-d5`** | `[[93, 3, d_Z=5]]`, $N=18$, `|B|=0` | 1,023 / 651 | **34.02 T/out**, $6.68 \times 10^{-13}$ | **31.29 T/out**, $6.52 \times 10^{-18}$ |
| **`HYBRID-93T-to-CS-d5`** | `[[93, 2, d_Z=5]]`, $N=17$, $\mathrm{CS}_{12}$ | 702 | **102.07 T/CS**, $7.23 \times 10^{-13}$ | **93.87 T/CS**, $7.04 \times 10^{-18}$ |
| **`RM26-64T-to-2CCZ-d4`** | `[[64, 6, d_Z=4]]`, $N=13$, $\mathrm{CCZ}^2$ | 9,968 / 8,512 | **34.12 T/CCZ**, $8.55 \times 10^{-9}$ | — |
| **`EXT-128-CCZ-k3-d6`** | `[[128, 3, d_Z=6]]`, $N=18$, $\mathrm{CCZ}_{123}$ | 298,512 | **145.49 T/CCZ**, $3.00 \times 10^{-13}$ | — |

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

Run the built-in verification test suite and standalone MSD matrix verifier:

```bash
python -m unittest discover -s tests -v
python verify_msd_beyond54.py msd_beyond54_catalog.json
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
- **Commercial / Proprietary Use:** Embedding `extsynth` in closed-source quantum SDKs, cloud compilers, or commercial SaaS platforms requires a commercial license (see [COMMERCIAL\_LICENSE.md](https://www.google.com/search?q=COMMERCIAL_LICENSE.md)).
- **Planned Roadmap:** C++20 / SIMD bitmask core, PyPI packaging, OpenFermion/PySCF/Qiskit/Qualtran/QRE adapters, and Double-Factorization support. Contact: **Oleksandr Kiselov** (`kes10836@gmail.com`).

## Citation

If you use `extsynth` in academic research, please cite the Zenodo preprints:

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

@misc{kiselov2026msdbeyond54,
  author       = {Oleksandr Kiselov},
  title        = {Compact High-Distance Generalised Triorthogonal Magic State Distillation Beyond n=54},
  year         = {2026},
  month        = dec,
  publisher    = {Zenodo},
  version      = {1.0.0},
  doi          = {10.5281/zenodo.25792076},
  url          = {https://doi.org/10.5281/zenodo.25792076}
}
```
