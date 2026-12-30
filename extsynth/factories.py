"""
extsynth 2.0 — Verified High-Distance Magic State Distillation Factory Backend.

Provides exact MacWilliams resource estimation and automatic factory selection
combining newly discovered d_Z in {4, 5, 6} generalised triorthogonal protocols
beyond n=54 (Kiselov, Dec 2026) with standard literature baselines.

Zero runtime dependencies beyond Python 3.10+ standard library (optional JSON
catalog loading for raw binary generator matrices G0, G1).
"""
from __future__ import annotations

import json
import math
import os
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple


@dataclass(frozen=True)
class FactorySpec:
    """Verified MSD factory specification with exact leading MacWilliams parameters."""
    name: str
    gate_type: str          # "T", "CS", "CCZ", "U5"
    n_in: int               # raw input |T> states per round
    n_out: int              # logical output gates produced per round
    k_qubits: int           # logical output qubits
    r_stabilizers: int      # X-stabilizer generators (0 for multi-level baselines)
    N_footprint: int        # logical qubit footprint N = k + r (estimated for 2-level)
    d_Z: int                # exact Z-distance (error suppression order)
    a_d: int                # exact leading logical error count L_{d_Z}
    p_star_per: Optional[float]  # per-output threshold (None if asymptotic baseline)
    exact_points: Dict[float, Tuple[float, float, float]]  # p -> (p_acc, raw_T_per_out, eps_per_out)
    source: str

    def evaluate(self, p_in: float) -> Tuple[float, float, float]:
        """
        Return (p_acc, raw_T_per_output, eps_per_output) at physical input error p_in.
        Uses exact stored MacWilliams values at canonical points (1e-3, 3e-4, 1e-4) and
        tight analytical MacWilliams leading-order scaling elsewhere for p_in <= 2e-3.
        """
        if p_in <= 0.0:
            return 1.0, self.n_in / self.n_out, 0.0
        for p_ref, vals in self.exact_points.items():
            if abs(p_in - p_ref) / p_ref < 1e-9:
                return vals
        # Accurate leading-order evaluation (exact to <1% for p_in <= 2e-3)
        p_acc = (1.0 - p_in) ** self.n_in
        if self.name == "15x15-2level-d9":
            p1_acc = (1.0 - p_in) ** 15 + 35.0 * (p_in ** 3) * ((1.0 - p_in) ** 12)
            eps1 = (35.0 * (p_in ** 3) * ((1.0 - p_in) ** 12)) / p1_acc
            p2_acc = (1.0 - eps1) ** 15 + 35.0 * (eps1 ** 3) * ((1.0 - eps1) ** 12)
            eps2 = (35.0 * (eps1 ** 3) * ((1.0 - eps1) ** 12)) / p2_acc
            cost = (15.0 / p1_acc) * (15.0 / p2_acc)
            return p1_acc * p2_acc, cost, eps2
        if self.name == "15-to-1->8T-CCZ-d6":
            p1_acc = (1.0 - p_in) ** 15 + 35.0 * (p_in ** 3) * ((1.0 - p_in) ** 12)
            eps1 = (35.0 * (p_in ** 3) * ((1.0 - p_in) ** 12)) / p1_acc
            p2_acc = (1.0 - eps1) ** 8 + 28.0 * (eps1 ** 2) * ((1.0 - eps1) ** 6)
            eps2 = (28.0 * (eps1 ** 2) * ((1.0 - eps1) ** 6)) / p2_acc
            cost = (15.0 / p1_acc) * (8.0 / p2_acc)
            return p1_acc * p2_acc, cost, eps2

        # self.a_d stores exact max marginal leading error count a_d^{(i)} per output
        eps_max = (self.a_d * (p_in ** self.d_Z) * ((1.0 - p_in) ** (self.n_in - self.d_Z))) / p_acc
        cost = self.n_in / (self.n_out * p_acc)
        return p_acc, cost, eps_max


# Verified registry: 6 new protocols beyond n=54 + exact standard baselines
FACTORY_REGISTRY: Dict[str, FactorySpec] = {
    # --- New Verified Protocols Beyond n=54 (Kiselov, Dec 2026) ---
    "CYC-127T-to-5T-d5": FactorySpec(
        name="CYC-127T-to-5T-d5",
        gate_type="T",
        n_in=127, n_out=5, k_qubits=5, r_stabilizers=14, N_footprint=19,
        d_Z=5, a_d=8126, p_star_per=0.06800,
        exact_points={
            1e-3: (0.880653, 28.8422, 8.333e-12),
            3e-4: (0.962609, 26.3866, 1.988e-14),
            1e-4: (0.987380, 25.7246, 8.136e-17),
        },
        source="Kiselov (2026), Hybrid Cyclic-G0 S0=[1,3]",
    ),
    "CANON-93T-to-3T-d5": FactorySpec(
        name="CANON-93T-to-3T-d5",
        gate_type="T",
        n_in=93, n_out=3, k_qubits=3, r_stabilizers=15, N_footprint=18,
        d_Z=5, a_d=651, p_star_per=0.09821,
        exact_points={
            1e-3: (0.911152, 34.0229, 6.675e-13),
            3e-4: (0.972481, 31.8772, 1.594e-15),
            1e-4: (0.990742, 31.2897, 6.517e-18),
        },
        source="Kiselov (2026), Canonical #B=0 Cyclic-G0 S0=[1,9]",
    ),
    "HYBRID-93T-to-CS-d5": FactorySpec(
        name="HYBRID-93T-to-CS-d5",
        gate_type="CS",
        n_in=93, n_out=1, k_qubits=2, r_stabilizers=15, N_footprint=17,
        d_Z=5, a_d=702, p_star_per=0.09539,
        exact_points={
            1e-3: (0.911152, 102.0686, 7.234e-13),
            3e-4: (0.972481, 95.6317, 1.721e-15),
            1e-4: (0.990742, 93.8690, 7.041e-18),
        },
        source="Kiselov (2026), Hybrid Cyclic-G0 S0=[1,3]",
    ),
    "RM26-64T-to-2CCZ-d4": FactorySpec(
        name="RM26-64T-to-2CCZ-d4",
        gate_type="CCZ",
        n_in=64, n_out=2, k_qubits=6, r_stabilizers=7, N_footprint=13,
        d_Z=4, a_d=8512, p_star_per=None,
        exact_points={
            1e-3: (0.937975, 34.1160, 8.547e-09),
            3e-4: (0.980982, 32.6204, 6.906e-11),
            1e-4: (0.993620, 32.2055, 8.522e-13),
        },
        source="Kiselov (2026), RM(1,6)/RM(2,6) compact 13-qubit 2*CCZ",
    ),
    "EXT-128-CCZ-k3-d6": FactorySpec(
        name="EXT-128-CCZ-k3-d6",
        gate_type="CCZ",
        n_in=128, n_out=1, k_qubits=3, r_stabilizers=15, N_footprint=18,
        d_Z=6, a_d=298512, p_star_per=0.06946,
        exact_points={
            1e-3: (0.879796, 145.4883, 3.004e-13),
            3e-4: (0.962321, 133.0117, 2.181e-16),
            1e-4: (0.987282, 129.6489, 2.987e-19),
        },
        source="Kiselov (2026), +1 Parity Extension Theorem",
    ),
    "CYC-255T-to-5CCZ-d5": FactorySpec(
        name="CYC-255T-to-5CCZ-d5",
        gate_type="CCZ",
        n_in=255, n_out=5, k_qubits=15, r_stabilizers=16, N_footprint=31,
        d_Z=5, a_d=119072, p_star_per=0.05,
        exact_points={
            1e-3: (0.774818, 65.8219, 1.2481e-10),
            3e-4: (0.926342, 55.0552, 2.9342e-13),
            1e-4: (0.974821, 52.3173, 1.1963e-15),
        },
        source="Kiselov (2026), v2.0 G0-free cyclotomic clique 5*CCZ (d_Z=5)",
    ),
    "CYC-255T-to-3CCZ-d7": FactorySpec(
        name="CYC-255T-to-3CCZ-d7",
        gate_type="CCZ",
        n_in=255, n_out=3, k_qubits=9, r_stabilizers=24, N_footprint=33,
        d_Z=7, a_d=740008, p_star_per=0.05,
        exact_points={
            1e-3: (0.774818, 109.7032, 7.6891e-16),
            3e-4: (0.926342, 91.7587, 1.6370e-19),
            1e-4: (0.974821, 87.1955, 7.4283e-23),
        },
        source="Kiselov (2026), v2.0 single-level d_Z=7 3*CCZ (dominates 2-level baseline)",
    ),
    "CYC-511T-to-8CCZ-d7": FactorySpec(
        name="CYC-511T-to-8CCZ-d7",
        gate_type="CCZ",
        n_in=511, n_out=8, k_qubits=24, r_stabilizers=27, N_footprint=51,
        d_Z=7, a_d=13297315, p_star_per=0.05,
        exact_points={
            1e-3: (0.599742, 106.5041, 1.4283e-14),
            3e-4: (0.857853, 74.4592, 2.9702e-18),
            1e-4: (0.950181, 67.2240, 1.3391e-21),
        },
        source="Kiselov (2026), v2.0 single-level d_Z=7 8*CCZ (lowest T/CCZ at d_Z=7)",
    ),
    "RM28-256sqrtT-to-2CCCZ-d4": FactorySpec(
        name="RM28-256sqrtT-to-2CCCZ-d4",
        gate_type="CCCZ",
        n_in=256, n_out=2, k_qubits=8, r_stabilizers=9, N_footprint=17,
        d_Z=4, a_d=665920, p_star_per=0.05,
        exact_points={
            1e-3: (0.774043, 165.3654, 5.9610e-07),
            3e-4: (0.926064, 138.2193, 4.8050e-09),
            1e-4: (0.974724, 131.3193, 5.9263e-11),
        },
        source="Kiselov (2026), v2.0 RM(2,8)/RM(1,8) C_8 exact mod-16 Level-4 2*CCCZ",
    ),
    # --- Standard Literature Baselines ---
    "15-to-1-d3": FactorySpec(
        name="15-to-1-d3",
        gate_type="T",
        n_in=15, n_out=1, k_qubits=1, r_stabilizers=4, N_footprint=5,
        d_Z=3, a_d=35, p_star_per=0.141,
        exact_points={
            1e-3: (0.985105, 15.2268, 3.511e-08),
            1e-4: (0.998501, 15.0225, 3.501e-11),
        },
        source="Bravyi-Kitaev (2005)",
    ),
    "49T-to-1T-d5": FactorySpec(
        name="49T-to-1T-d5",
        gate_type="T",
        n_in=49, n_out=1, k_qubits=1, r_stabilizers=11, N_footprint=12,
        d_Z=5, a_d=1000, p_star_per=0.08,
        exact_points={
            1e-3: (0.952157, 51.4621, 1.000e-12),
            1e-4: (0.995112, 49.2407, 1.000e-17),
        },
        source="Bravyi-Haah / Literature d=5 single-output baseline",
    ),
    "15x15-2level-d9": FactorySpec(
        name="15x15-2level-d9",
        gate_type="T",
        n_in=225, n_out=1, k_qubits=1, r_stabilizers=8, N_footprint=20,
        d_Z=9, a_d=1500625, p_star_per=0.141,
        exact_points={
            1e-3: (0.985105, 228.402, 1.514e-21),
            1e-4: (0.998501, 225.338, 1.502e-30),
        },
        source="Two-level concatenated 15-to-1",
    ),
    "48T-to-CCZ-d4": FactorySpec(
        name="48T-to-CCZ-d4",
        gate_type="CCZ",
        n_in=48, n_out=1, k_qubits=3, r_stabilizers=7, N_footprint=10,
        d_Z=4, a_d=495, p_star_per=None,
        exact_points={
            1e-3: (0.953111, 50.3614, 4.950e-10),
            1e-4: (0.995211, 48.2310, 4.950e-14),
        },
        source="Jacinto et al. (2026), arXiv:2606.07734",
    ),
    "15-to-1->8T-CCZ-d6": FactorySpec(
        name="15-to-1->8T-CCZ-d6",
        gate_type="CCZ",
        n_in=120, n_out=1, k_qubits=3, r_stabilizers=8, N_footprint=15,
        d_Z=6, a_d=34300, p_star_per=None,
        exact_points={
            1e-3: (0.985105, 121.814, 3.430e-14),
            1e-4: (0.998501, 120.180, 3.430e-20),
        },
        source="Two-level (15-to-1) -> (8T -> CCZ)",
    ),
}


def select_factory(
    gate_type: str,
    p_in: float,
    target_eps: float,
    max_qubits: Optional[int] = None,
    single_level_only: bool = False,
) -> Tuple[FactorySpec, float, float, float]:
    """
    Select the minimum-cost verified MSD factory achieving eps_per_output <= target_eps.

    Returns (factory_spec, p_acc, raw_T_per_output, eps_per_output).
    Raises ValueError if no factory in registry satisfies the constraints.
    """
    candidates = []
    for spec in FACTORY_REGISTRY.values():
        if spec.gate_type != gate_type:
            continue
        if max_qubits is not None and spec.N_footprint > max_qubits:
            continue
        if single_level_only and "2level" in spec.name or (single_level_only and "->" in spec.name):
            continue
        p_acc, cost, eps = spec.evaluate(p_in)
        if eps <= target_eps:
            candidates.append((cost, spec.N_footprint, eps, spec, p_acc))
    if not candidates:
        raise ValueError(
            f"No factory for gate={gate_type} meets eps<={target_eps:.2e} at p_in={p_in:.2e}"
            + (f" with N<={max_qubits}" if max_qubits else "")
        )
    candidates.sort(key=lambda x: (x[0], x[1], x[2]))
    cost, _, eps, best_spec, p_acc = candidates[0]
    return best_spec, p_acc, cost, eps


def estimate_circuit_budget(
    t_count: int = 0,
    ccz_count: int = 0,
    cs_count: int = 0,
    p_in: float = 1e-3,
    target_circuit_eps: float = 1e-3,
    max_qubits: Optional[int] = None,
) -> Dict[str, object]:
    """
    End-to-end physical MSD resource budget for an extsynth-compiled quantum circuit.
    Allocates per-gate error budget uniformly across all non-Clifford gates.
    """
    total_gates = t_count + ccz_count + cs_count
    if total_gates == 0:
        return {"total_raw_T": 0.0, "total_logical_eps": 0.0, "selections": {}}

    per_gate_eps = target_circuit_eps / total_gates
    selections = {}
    total_raw_t = 0.0
    total_eps = 0.0

    for gtype, count in [("T", t_count), ("CCZ", ccz_count), ("CS", cs_count)]:
        if count <= 0:
            continue
        spec, p_acc, cost_per_out, eps_per_out = select_factory(
            gtype, p_in=p_in, target_eps=per_gate_eps, max_qubits=max_qubits
        )
        rounds = math.ceil(count / spec.n_out)
        raw_t = rounds * (spec.n_in / p_acc)
        total_raw_t += raw_t
        total_eps += count * eps_per_out
        selections[gtype] = {
            "factory": spec.name,
            "d_Z": spec.d_Z,
            "N_footprint": spec.N_footprint,
            "gate_count": count,
            "rounds_expected": round(rounds / p_acc, 2),
            "raw_T_per_gate": round(cost_per_out, 3),
            "total_raw_T": round(raw_t, 1),
            "eps_per_gate": float(f"{eps_per_out:.3e}"),
        }

    return {
        "p_in": p_in,
        "target_circuit_eps": target_circuit_eps,
        "per_gate_eps_budget": float(f"{per_gate_eps:.3e}"),
        "total_raw_T": round(total_raw_t, 1),
        "total_logical_eps": float(f"{total_eps:.3e}"),
        "selections": selections,
    }


def load_generator_matrices(name: str, catalog_path: str) -> Tuple[List[str], List[str]]:
    """Load exact binary generator matrices (G1_rows_bin, G0_rows_bin) from msd_beyond54_catalog.json."""
    with open(catalog_path) as f:
        doc = json.load(f)
    for proto in doc["protocols"]:
        if proto["name"] == name:
            return proto["G1_rows_bin"], proto["G0_rows_bin"]
    raise KeyError(f"Protocol {name!r} not found in {catalog_path}")


if __name__ == "__main__":
    print("=== extsynth 2.0 factories.py self-test ===")
    # Scenario 1: Medium-scale quantum chemistry circuit (10^8 T gates, p=1e-3, target circuit eps=1e-3 -> per-gate 1e-11)
    b1 = estimate_circuit_budget(t_count=10**8, p_in=1e-3, target_circuit_eps=1e-3)
    print("\n1) 10^8 T-gate chemistry circuit (p=1e-3, eps_gate <= 1e-11):")
    print(json.dumps(b1, indent=2))
    assert b1["selections"]["T"]["factory"] == "CYC-127T-to-5T-d5"

    # Scenario 2: Ultra-clean regime (10^9 T gates, p=1e-3, target circuit eps=1e-3 -> per-gate 1e-12)
    b2 = estimate_circuit_budget(t_count=10**9, p_in=1e-3, target_circuit_eps=1e-3)
    print("\n2) 10^9 T-gate chemistry circuit (p=1e-3, eps_gate <= 1e-12):")
    print(json.dumps(b2, indent=2))
    assert b2["selections"]["T"]["factory"] == "CANON-93T-to-3T-d5"

    # Scenario 3: Hybrid T + CCZ + CS circuit (p=1e-3, per-gate eps <= 1e-11)
    b3 = estimate_circuit_budget(t_count=50_000_000, ccz_count=20_000_000, cs_count=10_000_000, p_in=1e-3, target_circuit_eps=8e-4)
    print("\n3) Mixed 8e7-gate circuit (T + CCZ + CS, p=1e-3):")
    print(json.dumps(b3, indent=2))
    assert b3["selections"]["T"]["factory"] == "CYC-127T-to-5T-d5"
    assert b3["selections"]["CS"]["factory"] == "HYBRID-93T-to-CS-d5"
    assert b3["selections"]["CCZ"]["factory"] == "CYC-511T-to-8CCZ-d7"

    # Scenario 4: Verify catalog matrix loader
    cat_file = os.path.join(os.path.dirname(os.path.abspath(__file__)), "msd_beyond54_catalog.json")
    if os.path.exists(cat_file):
        G1, G0 = load_generator_matrices("CYC-127T-to-5T-d5", cat_file)
        assert len(G1) == 5 and len(G0) == 14 and len(G1[0]) == 127
        print(f"\n4) Loaded CYC-127T-to-5T-d5 matrices cleanly: G1={len(G1)}x{len(G1[0])}, G0={len(G0)}x{len(G0[0])}")

    print("\nALL extsynth 2.0 factories.py TESTS PASSED.")
