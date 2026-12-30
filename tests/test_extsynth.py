import json
import os
import tempfile
import unittest
import numpy as np

from extsynth import (
    get_preset_hamiltonian,
    save_hamiltonian_json,
    load_hamiltonian_json,
    compile_hamiltonian_trotter,
    compile_equal_angle_block,
    compile_clifford_t_clique,
    benchmark_molecular_clifford_t,
    simulate_qasm3_unitary,
    exact_pauli_sum_unitary,
    unitary_distance_up_to_phase,
)
from extsynth.verify import eval_phase_from_A


def _build_antipodal_z_block(n_qubits, k, x0_int=0, l_bit=None):
    """Build an exact m = 2^k antipodal Z-Pauli block of active rank d = k + 1."""
    if l_bit is None:
        l_bit = k
    assert l_bit < n_qubits and k < n_qubits and l_bit >= k
    paulis = []
    signs = []
    for mask in range(1 << k):
        # Vector a = e_{l_bit} + sum_{r: bit r in mask} e_r
        chars = ['I'] * n_qubits
        chars[l_bit] = 'Z'
        parity = 0
        for r in range(k):
            if (mask >> r) & 1:
                chars[r] = 'Z'
                parity ^= (x0_int >> r) & 1
        paulis.append(''.join(chars))
        signs.append(1 if parity == 0 else -1)
    return paulis, signs


class TestExtSynthV1(unittest.TestCase):
    def test_h2_exact_qasm3_and_savings(self):
        mol = get_preset_hamiltonian("h2")
        self.assertAlmostEqual(mol["E_hf"], -1.116999, places=5)
        qasm, rep = compile_hamiltonian_trotter(mol["hamiltonian"], dt=0.1, name=mol["name"], verify=True)
        self.assertIn("OPENQASM 3.0;", qasm)
        self.assertIn("Gidney (2018)", qasm)
        self.assertLess(rep["max_unitary_error"], 1e-13)
        self.assertLess(rep["extsynth"]["t_count"], rep["hwp"]["t_count"])

    def test_external_json_roundtrip(self):
        mol = get_preset_hamiltonian("h2")
        with tempfile.TemporaryDirectory() as td:
            p = os.path.join(td, "h2.json")
            save_hamiltonian_json(p, mol["hamiltonian"], name="H2_JSON")
            loaded = load_hamiltonian_json(p)
            _, rep = compile_hamiltonian_trotter(loaded["hamiltonian"], dt=0.1, name=loaded["name"], verify=True)
            self.assertLess(rep["max_unitary_error"], 1e-13)

    def test_lih_and_h2o_beat_hwp(self):
        for key in ("lih", "h2o"):
            mol = get_preset_hamiltonian(key)
            _, rep = compile_hamiltonian_trotter(mol["hamiltonian"], dt=0.1, name=mol["name"], verify=True, max_verify_blocks=10)
            self.assertLess(rep["max_unitary_error"], 1e-13)
            self.assertLess(rep["extsynth"]["vs_hwp_pct"], -9.0)

    def test_high_rank_affine_collapse_d_gt_10(self):
        # Active rank d = 11 (k = 10, m = 1024): v1.0.0 failed (5,214 T); v1.1.0 must achieve 240 T
        ps11, ss11 = _build_antipodal_z_block(n_qubits=11, k=10, x0_int=0b1010101010, l_bit=10)
        _, st11 = compile_equal_angle_block(ps11, ss11, theta=0.07, n_qubits=11, rz_t_cost=102, toff_t_cost=4)
        self.assertEqual(st11["method"], "ext_affine")
        self.assertEqual(st11["opt_rz"], 2)
        self.assertEqual(st11["opt_toff"], 9)
        self.assertEqual(102 * st11["opt_rz"] + 4 * st11["opt_toff"], 240)

        # Active rank d = 15 (k = 8, m = 256)
        ps15, ss15 = _build_antipodal_z_block(n_qubits=15, k=8, x0_int=0b11001010, l_bit=14)
        _, st15 = compile_equal_angle_block(ps15, ss15, theta=0.05, n_qubits=15, rz_t_cost=102, toff_t_cost=4)
        self.assertEqual(st15["method"], "ext_affine")
        self.assertEqual(st15["opt_rz"], 2)
        self.assertEqual(st15["opt_toff"], 7)

        # Exact unitary verification of algebraic detector on d = 4 (k = 3, m = 8)
        ps4, ss4 = _build_antipodal_z_block(n_qubits=4, k=3, x0_int=0b101, l_bit=3)
        ops4, st4 = compile_equal_angle_block(ps4, ss4, theta=0.13, n_qubits=4)
        self.assertEqual(st4["method"], "ext_affine")
        U_ex = exact_pauli_sum_unitary(ps4, ss4, 0.13)
        U_qa = simulate_qasm3_unitary(ops4, 4, st4["opt_anc"])
        self.assertLess(unitary_distance_up_to_phase(U_ex, U_qa), 1e-13)

        # Corrupted sign on one term must be rejected by affine detector (falls back to HWP)
        ss4_bad = list(ss4)
        ss4_bad[-1] *= -1
        ops4_bad, st4_bad = compile_equal_angle_block(ps4, ss4_bad, theta=0.13, n_qubits=4)
        self.assertEqual(st4_bad["method"], "hwp")
        U_ex_bad = exact_pauli_sum_unitary(ps4, ss4_bad, 0.13)
        U_qa_bad = simulate_qasm3_unitary(ops4_bad, 4, st4_bad["opt_anc"])
        self.assertLess(unitary_distance_up_to_phase(U_ex_bad, U_qa_bad), 1e-13)

    def test_coeff_tol_prevents_silent_merge_and_verifies_original(self):
        H = {
            "ZZII": 0.25000000,
            "IIZZ": 0.25000005,  # differs by 5e-8
            "ZIZI": 0.25000000,
            "IZIZ": 0.25000000,
        }
        _, rep_strict = compile_hamiltonian_trotter(H, dt=0.1, name="StrictTol", verify=True)
        self.assertEqual(rep_strict["n_cliques"], 2)
        self.assertLess(rep_strict["max_unitary_error"], 1e-13)

        _, rep_loose = compile_hamiltonian_trotter(H, dt=0.1, name="LooseTol", coeff_tol=1e-6, verify=True)
        self.assertEqual(rep_loose["n_cliques"], 1)
        self.assertGreater(rep_loose["max_unitary_error"], 1e-9)

    def test_engine_b_clifford_t_8q_and_exact_qasm3_unitary(self):
        res = benchmark_molecular_clifford_t(8, fgs_steps=100)
        self.assertTrue(res["verified"])
        self.assertEqual(res["n_ccz"], 44)
        self.assertEqual(res["n_cs_net"], 0)
        self.assertEqual(res["full_t"], 176)

        # Full statevector unitary check on a 5-qubit diagonal clique with non-trivial residual Cliffords
        diag_clique = ["ZIIII", "ZZIII", "ZZZII", "ZZZZI", "IZZZZ", "IIZZZ", "ZIZIZ", "IZZIZ"]
        ops, st = compile_clifford_t_clique(diag_clique, fgs_steps=80, verify=True)
        self.assertTrue(st["verified"])
        A = np.array([[1 if c == 'Z' else 0 for c in p] for p in diag_clique], dtype=np.uint8)
        target_phases = eval_phase_from_A(A)
        U_ex = np.diag(np.exp(0.25j * np.pi * target_phases))
        U_qa = simulate_qasm3_unitary(ops, n_sys=5, n_anc=3)
        self.assertLess(unitary_distance_up_to_phase(U_ex, U_qa), 1e-13)


if __name__ == "__main__":
    unittest.main()



class TestExtSynthV21(unittest.TestCase):
    def test_engine_b_127_exhaustive_qasm_unitary(self):
        from itertools import combinations
        import numpy as np
        from extsynth.clifford_t import compile_clifford_t_clique
        from extsynth.verify import simulate_qasm3_unitary, exact_pauli_sum_unitary, unitary_distance_up_to_phase
        paulis_7 = ["ZII", "IZI", "IIZ", "ZZI", "ZIZ", "IZZ", "ZZZ"]
        for r in range(1, 8):
            for sub in combinations(paulis_7, r):
                ops, st = compile_clifford_t_clique(list(sub))
                self.assertTrue(st["verified"], f"verified=False on {sub}")
                U_q = simulate_qasm3_unitary(ops, 3, 3)
                U_t = exact_pauli_sum_unitary(list(sub), [1.0] * len(sub), np.pi / 8.0)
                dist = unitary_distance_up_to_phase(U_q, U_t)
                self.assertLess(dist, 1e-10, f"Unitary mismatch {dist} on {sub}")

    def test_engine_b_commuting_xyz_cliques(self):
        import numpy as np
        from extsynth.clifford_t import compile_clifford_t_clique
        from extsynth.verify import simulate_qasm3_unitary, exact_pauli_sum_unitary, unitary_distance_up_to_phase
        for clq in [["XXI", "YYI", "ZZI"], ["XYI", "YXI", "IIZ"], ["XXX", "ZZI", "IZZ", "ZIZ"]]:
            ops, st = compile_clifford_t_clique(clq)
            self.assertTrue(st["verified"], f"verified=False on {clq}")
            U_q = simulate_qasm3_unitary(ops, 3, 3)
            U_t = exact_pauli_sum_unitary(clq, [1.0] * len(clq), np.pi / 8.0)
            self.assertLess(unitary_distance_up_to_phase(U_q, U_t), 1e-10, f"Mismatch on {clq}")

    def test_factories_exact_marginals(self):
        from extsynth.factories import FACTORY_REGISTRY, estimate_circuit_budget
        _, _, eps_127 = FACTORY_REGISTRY["CYC-127T-to-5T-d5"].evaluate(1e-3)
        self.assertAlmostEqual(eps_127, 8.333e-12, delta=1e-14)
        _, _, eps_93 = FACTORY_REGISTRY["CANON-93T-to-3T-d5"].evaluate(1e-3)
        self.assertAlmostEqual(eps_93, 6.675e-13, delta=1e-15)
        b = estimate_circuit_budget(t_count=1, p_in=1e-3, target_circuit_eps=1e-11)
        self.assertGreater(b["selections"]["T"]["rounds_expected"], 1.0)
