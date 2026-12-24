import json
import os
import tempfile
import unittest

from extsynth import (
    get_preset_hamiltonian,
    save_hamiltonian_json,
    load_hamiltonian_json,
    compile_hamiltonian_trotter,
    benchmark_molecular_clifford_t,
)

class TestExtSynthV1(unittest.TestCase):
    def test_h2_exact_qasm3_and_savings(self):
        mol = get_preset_hamiltonian("h2")
        self.assertAlmostEqual(mol["E_hf"], -1.116999, places=5)
        qasm, rep = compile_hamiltonian_trotter(mol["hamiltonian"], dt=0.1, name=mol["name"], verify=True)
        self.assertIn("OPENQASM 3.0;", qasm)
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

    def test_engine_b_clifford_t_8q(self):
        res = benchmark_molecular_clifford_t(8, fgs_steps=100)
        self.assertTrue(res["verified"])
        self.assertEqual(res["n_ccz"], 44)
        self.assertEqual(res["n_cs_net"], 0)
        self.assertEqual(res["full_t"], 176)

if __name__ == "__main__":
    unittest.main()
