"""Command-line interface for extsynth v1.1.0."""

import argparse
import json
import sys

from .chemistry import PRESET_MOLECULES, get_preset_hamiltonian, load_hamiltonian_json
from .continuous import compile_hamiltonian_trotter
from .clifford_t import benchmark_molecular_clifford_t

def _print_trotter_report(rep):
    e = rep["extsynth"]; h = rep["hwp"]; n = rep["naive"]
    print(f"=== {rep['name']} ({rep['n_qubits']}q, {rep['n_paulis']} Paulis -> {rep['n_cliques']} cliques, {rep['runtime_sec']}s) ===")
    print(f"  Methods: {rep['methods']} | Verified: {rep['verified_blocks']} blocks (max err={rep['max_unitary_error']:.2e})")
    print(f"  Naive Trotter: {n['rz']:4d} R_Z,    0 Toff -> {n['t_count']:7d} T")
    print(f"  Gidney HWP:    {h['rz']:4d} R_Z, {h['toffoli']:4d} Toff -> {h['t_count']:7d} T ({h['vs_naive_pct']:+.1f}% vs Naive)")
    print(f"  extsynth v1.1: {e['rz']:4d} R_Z, {e['toffoli']:4d} Toff -> {e['t_count']:7d} T ({e['vs_naive_pct']:+.1f}% vs Naive, {e['vs_hwp_pct']:+.1f}% vs HWP, {e['toffoli_vs_hwp_pct']:+.1f}% Toff)\n")

def main(argv=None):
    parser = argparse.ArgumentParser(prog="extsynth", description="Exterior-Algebraic Fault-Tolerant Quantum Chemistry Compiler (v1.1.0)")
    sub = parser.add_subparsers(dest="cmd", required=True)

    # compile
    p_comp = sub.add_parser("compile", help="Compile a preset molecule or external JSON Hamiltonian to OpenQASM 3.0")
    src = p_comp.add_mutually_exclusive_group(required=True)
    src.add_argument("--molecule", choices=sorted(PRESET_MOLECULES.keys()), help="Built-in ab-initio STO-3G molecule")
    src.add_argument("--input", help="Path to external JSON Hamiltonian (dict or Qiskit list format)")
    p_comp.add_argument("--dt", type=float, default=0.1, help="Trotter time step (default: 0.1)")
    p_comp.add_argument("--eps", type=float, default=1e-10, help="Gridsynth R_Z synthesis precision (default: 1e-10)")
    p_comp.add_argument("--coeff-tol", type=float, default=1e-12, help="Magnitude bucket grouping tolerance (default: 1e-12)")
    p_comp.add_argument("--output", "-o", help="Output OpenQASM 3.0 file path")
    p_comp.add_argument("--report", help="Optional JSON resource estimation report output path")
    p_comp.add_argument("--no-verify", action="store_true", help="Skip built-in OpenQASM 3.0 statevector verification")

    # bench
    p_bench = sub.add_parser("bench", help="Run Engine A continuous-angle benchmark on built-in STO-3G molecules")
    p_bench.add_argument("--molecules", default="h2,lih,beh2,h2o", help="Comma-separated preset molecules (default: h2,lih,beh2,h2o)")
    p_bench.add_argument("--dt", type=float, default=0.1)
    p_bench.add_argument("--eps", type=float, default=1e-10)
    p_bench.add_argument("--coeff-tol", type=float, default=1e-12)

    # clifford-t
    p_ct = sub.add_parser("clifford-t", help="Run Engine B Clifford+T CS-Guided FGS benchmark on molecular double-excitation cliques")
    p_ct.add_argument("--qubits", default="8,10", help="Comma-separated qubit counts (e.g., 8,10,12)")
    p_ct.add_argument("--steps", type=int, default=150, help="FGS search steps per clique (default: 150)")

    args = parser.parse_args(argv)

    if args.cmd == "compile":
        mol = get_preset_hamiltonian(args.molecule) if args.molecule else load_hamiltonian_json(args.input)
        qasm, rep = compile_hamiltonian_trotter(
            mol["hamiltonian"], dt=args.dt, name=mol["name"],
            eps_rz=args.eps, coeff_tol=args.coeff_tol, verify=not args.no_verify
        )
        if args.output:
            with open(args.output, "w") as f: f.write(qasm)
        if args.report:
            with open(args.report, "w") as f: json.dump(rep, f, indent=2)
        _print_trotter_report(rep)
        if args.output: print(f"Saved OpenQASM 3.0 circuit to: {args.output}")
    elif args.cmd == "bench":
        for m in [x.strip() for x in args.molecules.split(",") if x.strip()]:
            mol = get_preset_hamiltonian(m)
            _, rep = compile_hamiltonian_trotter(
                mol["hamiltonian"], dt=args.dt, name=mol["name"],
                eps_rz=args.eps, coeff_tol=args.coeff_tol, verify=True
            )
            _print_trotter_report(rep)
    elif args.cmd == "clifford-t":
        for nq in [int(x.strip()) for x in args.qubits.split(",") if x.strip()]:
            res = benchmark_molecular_clifford_t(nq, fgs_steps=args.steps)
            print(f"=== Engine B Clifford+T ({nq}q, {res['n_cliques']} cliques, {res['naive_t']} Paulis, {res['runtime_sec']}s, verified={res['verified']}) ===")
            print(f"  CCZ={res['n_ccz']} | Lin.T1={res['n_t1']} | CS: raw={res['n_cs_raw']} -> Darboux={res['n_cs_darboux']} -> Free GL(3,2) Abs={res['n_cs_absorbed']} -> Net CS={res['n_cs_net']}")
            print(f"  Full T (4CCZ+3CS+T1): {res['full_t']} ({res['full_t_vs_naive_pct']:+.1f}%) | Factory (2CCZ+2CS+T1): {res['factory_t']} ({res['factory_vs_naive_pct']:+.1f}%)\n")

if __name__ == "__main__":
    main()
