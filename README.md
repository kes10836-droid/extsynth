extsynth — Exterior-Algebraic Fault-Tolerant Quantum Chemistry Compiler
​License: AGPL v3
Python 3.10+
OpenQASM 3.0

​extsynth v2.1.0 is a lightweight, zero-SDK-dependency fault-tolerant quantum compiler for molecular electronic-structure Hamiltonians, discrete Clifford+T phase polynomials, and high-distance (d_Z \in \{4, 5, 6\}) Magic State Distillation (MSD) resource estimation, exporting standards-compliant OpenQASM 3.0 with built-in exact unitary and strict \bmod 8 phase verification.
​Compiler Preprint (Zenodo, v1.2.0, CC BY 4.0): Exterior-Algebraic Compilation of Quantum Chemistry Hamiltonians: Affine Support Collapse and Free GL(3,2) CS-Absorption — Version DOI: 10.5281/zenodo.25657716 | Concept DOI: 10.5281/zenodo.25629810
​MSD Factory Preprint (Zenodo, v1.0.0, CC BY 4.0): Compact High-Distance Generalised Triorthogonal Magic State Distillation Beyond n=54 — Version DOI: 10.5281/zenodo.25792076
​Dual Licensing: extsynth is free and open-source for academic research, laboratories, and AGPLv3-compatible projects under the GNU AGPLv3. Commercial entities integrating extsynth into proprietary quantum compilers, cloud services, or closed-source SDKs without AGPLv3 source disclosure require a commercial license. See COMMERCIAL_LICENSE.md.
​What's New in v2.1.0
​Strict Unitary Fix & Exhaustive Verification (Engine B): Finalized GL(3,2)-absorbed CCZ bases before computing residual diagonal Clifford corrections and propagated Pauli signs from Clifford diagonalization. Exhaustive 3-qubit Z-subset QASM unitary verification passes 127/127 (max_dist = 3.14e-16), alongside commuting X/Y/Z cliques.
​High-Distance MSD Factory Library Beyond n=54 (factories.py): Added 6 independently verified d_Z \in \{4, 5, 6\} generalised triorthogonal factories (msd_beyond54_catalog.json, verify_msd_beyond54.py) with exact 60-digit MacWilliams batch and per-output marginal error rates (eps_per_output_max) and exact incomplete-batch rounding.
​O(md) Walsh–Hadamard Algebraic Detector (Arbitrary Rank d): Exact O(md) hashing + iterative subspace doubling in Engine A scales cleanly to 42-qubit molecular Hamiltonians (125,699 Paulis) with no 2^d cutoff.
​Strict Coefficient Tolerance (coeff_tol=1e-12): Tightened magnitude-bucket grouping from 1e-7 to 1e-12 (configurable via --coeff-tol) and verified against unrounded Hamiltonian coefficients.
​Why extsynth?
​Standard fault-tolerant compilers leave two major sources of algebraic redundancy untouched in equal-angle commuting Pauli cliques of molecular Hamiltonians:
​1. Continuous-Angle Trotterization (Engine A — extsynth.continuous):
​Gidney's Hamming-Weight Phasing (HWP) treats equal-angle commuting Pauli cliques as unstructured multisets.
​extsynth exploits low-codimension affine spectral support via Antipodal Affine Support Collapse (Layer 1A, detected in O(md) time via Walsh–Hadamard duality) and Multi-Affine Sub-Clique Peeling (Layer 1B), falling back to exact binary HWP (Layer 2) on unstructured residuals.
​By cost-model selection on each clique, Engine A never exceeds Naive Trotterization or standalone Gidney HWP, cutting both arbitrary-angle R_Z rotations and ancilla-computing Toffoli gates.
​2. Discrete Clifford+T Phase Polynomials (Engine B — extsynth.clifford_t, experimental):
​Diagonalized molecular cliques carry substantial quadratic \mathrm{CS} layers (f_2 \in \Lambda^2(\mathbb{F}_2^d)) alongside cubic \mathrm{CCZ} layers (f_3 \in \Lambda^3(\mathbb{F}_2^d)).
​extsynth combines exact \bmod 8 Darboux decomposition of f_2, exterior-algebraic K_1/K_2 factorization, \mathrm{CS}-Guided Alternating Flip-Graph Search (FGS), Exact \mathrm{GL}(3,2) Free \mathrm{CS}-Absorption via maximum bipartite matching, and exact residual diagonal Clifford corrections.
​3. High-Distance Generalised Triorthogonal MSD Backend (extsynth.factories):
​Extends the n \le 54 classification (arXiv:2609.30860) to n \in \{64, 93, 127, 128\} with exact MacWilliams batch and per-output marginal error rates and a standalone zero-trust matrix verifier (verify_msd_beyond54.py).
​Verified Benchmarks
​Engine A: Real Ab-Initio STO-3G Molecular Hamiltonians (4 to 42 Qubits)
​Single Trotter step (dt=0.1, coeff_tol=1e-12). Resource estimates use the Gridsynth \epsilon = 10^{-10} formula (102\,T/R_Z + 4\,T/\mathrm{Toffoli}, assuming Gidney 2018 measurement-based temporary-AND uncomputation). Reported unitary errors are ideal-R_Z OpenQASM 3.0 statevector verification errors (full circuit for \mathrm{H}_2; up to 25 selected affine blocks for larger molecules), distinct from Gridsynth approximation error \epsilon:
