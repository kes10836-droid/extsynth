"""
extsynth v2.1.0 — Exterior-Algebraic Fault-Tolerant Quantum Chemistry Compiler.

Two unified compilation engines with OpenQASM 3.0 export & exact verification:
  - Engine A (Continuous-Angle Trotter): Layer 1A O(m*d) Walsh-Hadamard Affine Collapse +
    Layer 1B Multi-Affine Peeling + Layer 2 Exact Hamming-Weight Phasing.
  - Engine B (Clifford+T Phase-Polynomial): Darboux(f_2) + K_1/K_2 Exterior Factorization +
    CS-Guided Alternating Flip-Graph Search + GL(3,2) Free CS-Absorption + exact residual
    Clifford correction emission.
"""

__version__ = "2.1.0"

from .chemistry import (
    PRESET_MOLECULES,
    compute_sto3g_rhf,
    build_jw_hamiltonian,
    load_hamiltonian_json,
    save_hamiltonian_json,
    get_preset_hamiltonian,
)
from .continuous import compile_hamiltonian_trotter, compile_equal_angle_block
from .clifford_t import compile_clifford_t_clique, benchmark_molecular_clifford_t
from .verify import simulate_qasm3_unitary, exact_pauli_sum_unitary, unitary_distance_up_to_phase

__all__ = [
    "__version__",
    "PRESET_MOLECULES",
    "compute_sto3g_rhf",
    "build_jw_hamiltonian",
    "load_hamiltonian_json",
    "save_hamiltonian_json",
    "get_preset_hamiltonian",
    "compile_hamiltonian_trotter",
    "compile_equal_angle_block",
    "compile_clifford_t_clique",
    "benchmark_molecular_clifford_t",
    "simulate_qasm3_unitary",
    "exact_pauli_sum_unitary",
    "unitary_distance_up_to_phase",
]
