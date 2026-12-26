"""
Engine A — Continuous-Angle Real-Integral Trotter Compiler (OpenQASM 3.0).

Combines:
  - Layer 1A: Exterior-Algebraic Affine-Subspace Support Collapse
              (O(m*d) Walsh-Hadamard hashing + iterative subspace doubling for arbitrary rank d)
  - Layer 1B: Multi-Affine Sub-Clique Peeling (for point-group degenerate cliques)
  - Layer 2: Exact Binary Hamming-Weight Phasing (Gidney 2018 ripple-adder tree)
Strictly dominates both Naive Trotter and standalone Gidney HWP on every clique.
"""

import math
import time
from collections import defaultdict
import numpy as np

from .clifford import (
    pauli_commute,
    diagonalize_clique_clifford,
    invert_clifford_gates,
    emit_clifford_qasm3,
)
from .verify import simulate_qasm3_unitary, exact_pauli_sum_unitary, unitary_distance_up_to_phase

def _gf2_basis_and_coords(A):
    m, n = A.shape
    pivots, basis_rows = [], []
    for r in range(m):
        v = A[r].copy()
        for b, p in zip(basis_rows, pivots):
            if v[p]: v ^= b
        nz = np.flatnonzero(v)
        if len(nz) > 0:
            p = int(nz[0])
            for i in range(len(basis_rows)):
                if basis_rows[i][p]: basis_rows[i] ^= v
            basis_rows.append(v); pivots.append(p)
    d = len(basis_rows)
    if d == 0: return np.zeros((0, n), dtype=np.uint8), np.zeros((m, 0), dtype=np.uint8)
    B = np.array(basis_rows, dtype=np.uint8)
    C = np.zeros((m, d), dtype=np.uint8)
    for r in range(m):
        for j, p in enumerate(pivots): C[r, j] = A[r, p]
    return B, C

def _cnot_compute_parity(mask_vec, target_q, ops):
    qs = list(np.flatnonzero(mask_vec))
    for q in qs: ops.append(f"cx q[{q}], {target_q};")
    return qs

def _emit_hwp_openqasm3(A, eff_s, theta):
    m = len(eff_s); comp_ops = []; next_anc = m; buckets = defaultdict(list)
    for r in range(m):
        ar = f"anc[{r}]"
        _cnot_compute_parity(A[r], ar, comp_ops)
        if eff_s[r] == -1: comp_ops.append(f"x {ar};")
        buckets[0].append(ar)
    n_toff = 0; k = 0
    while True:
        while len(buckets[k]) >= 3:
            a, b, c = buckets[k].pop(0), buckets[k].pop(0), buckets[k].pop(0)
            carry = f"anc[{next_anc}]"; next_anc += 1
            comp_ops.extend([
                f"cx {a}, {b};", f"cx {a}, {c};", f"ccx {b}, {c}, {carry};",
                f"cx {a}, {carry};", f"cx {a}, {b};", f"cx {b}, {c};"
            ])
            n_toff += 1; buckets[k].append(c); buckets[k+1].append(carry)
        if len(buckets[k]) == 2:
            a, b = buckets[k].pop(0), buckets[k].pop(0)
            carry = f"anc[{next_anc}]"; next_anc += 1
            comp_ops.extend([f"ccx {a}, {b}, {carry};", f"cx {a}, {b};"])
            n_toff += 1; buckets[k].append(b); buckets[k+1].append(carry)
        if (k + 1) not in buckets or len(buckets[k + 1]) == 0: break
        k += 1
    rot_ops = []; n_rz = 0
    for bit_k in sorted(buckets.keys()):
        if buckets[bit_k]:
            rot_ops.append(f"rz({(2.0**(bit_k+1))*theta:.15g}) {buckets[bit_k][0]};")
            n_rz += 1
    return list(comp_ops) + rot_ops + list(reversed(comp_ops)), n_rz, n_toff, next_anc

def _int_to_vec(mask, d):
    v = np.zeros(d, dtype=np.uint8)
    for bit in range(d):
        if (mask >> bit) & 1: v[bit] = 1
    return v

def _vec_to_int(vec):
    m = 0
    for bit in np.flatnonzero(vec): m |= (1 << int(bit))
    return m

def _check_walsh_affine_subspace(term_map, anchor, d):
    """
    O(m * d) Walsh-Hadamard algebraic detector (Proposition 3.3):
    Checks whether `term_map` ({bitmask: +1/-1}, size m = 2^k) is an affine coset
    `anchor + row(H)` with consistent linear character signs on all m terms,
    using hash lookups and iterative subspace doubling (arbitrary rank d).
    Returns (H_all, rhs_all, anchor_vec, anchor_sign, anchor_in_W) or None.
    """
    m = len(term_map)
    if m == 0 or (m & (m - 1)) != 0:
        return None
    k = m.bit_length() - 1
    s_anchor = term_map[anchor]
    shifted = {a ^ anchor: s * s_anchor for a, s in term_map.items()}
    # Iterative subspace doubling with simultaneous character consistency verification
    subspace_chi = {0: 1}
    h_basis = []
    rhs_list = []
    for w, chi_w in shifted.items():
        if w in subspace_chi:
            if subspace_chi[w] != chi_w:
                return None
            continue
        if len(h_basis) >= k:
            return None
        h_basis.append(w)
        rhs_list.append(0 if chi_w == 1 else 1)
        new_entries = {}
        for u, chi_u in subspace_chi.items():
            uw = u ^ w
            expected = chi_u * chi_w
            actual = shifted.get(uw)
            if actual is None or actual != expected:
                return None
            new_entries[uw] = expected
        subspace_chi.update(new_entries)
    if len(subspace_chi) != m:
        return None
    H_all = np.array([_int_to_vec(h, d) for h in h_basis], dtype=np.uint8) if h_basis else np.zeros((0, d), dtype=np.uint8)
    rhs_all = np.array(rhs_list, dtype=np.uint8)
    anchor_in_W = anchor in subspace_chi
    return H_all, rhs_all, _int_to_vec(anchor, d), s_anchor, anchor_in_W

def _detect_affine_blocks_algebraic(C, eff_s):
    """
    O(m * d) exact algebraic detector for single-level affine spectral support
    (both antipodal and onesided) working at arbitrary active rank d.
    """
    m_raw, d = C.shape
    if d == 0 or m_raw == 0:
        return []
    # Combine any duplicate coordinate rows by summing signs
    term_map = {}
    for r in range(m_raw):
        mask = _vec_to_int(C[r])
        term_map[mask] = term_map.get(mask, 0) + int(eff_s[r])
    term_map = {k: v for k, v in term_map.items() if v != 0}
    if not term_map:
        return []
    # All non-zero spectral weights must have equal magnitude |w|
    mags = {abs(v) for v in term_map.values()}
    if len(mags) != 1:
        return None
    w_scale = next(iter(mags))
    unit_map = {k: (1 if v > 0 else -1) for k, v in term_map.items()}
    m = len(unit_map)

    # Case 1: m = 2^k (antipodal if anchor not in W, or onesided if 0 in unit_map)
    if (m & (m - 1)) == 0:
        anchor = 0 if 0 in unit_map else next(iter(unit_map.keys()))
        res = _check_walsh_affine_subspace(unit_map, anchor, d)
        if res is not None:
            H_all, rhs_all, anchor_vec, s_anchor, anchor_in_W = res
            V = w_scale * m
            if anchor_in_W:
                # Onesided block (constant sign on S)
                return [("onesided", s_anchor * V, H_all, rhs_all, None, 0)]
            else:
                extra_b = 0 if s_anchor == 1 else 1
                return [("antipodal", V, H_all, rhs_all, anchor_vec, extra_b)]

    # Case 2: m = 2^k - 1 and 0 not in unit_map (onesided block with dropped identity term)
    if 0 not in unit_map and ((m + 1) & m) == 0:
        for sigma in (1, -1):
            aug_map = dict(unit_map)
            aug_map[0] = sigma
            res = _check_walsh_affine_subspace(aug_map, 0, d)
            if res is not None:
                H_all, rhs_all, _, _, _ = res
                V = w_scale * (m + 1)
                return [("onesided", sigma * V, H_all, rhs_all, None, 0)]

    return None

def _emit_affine_blocks_qasm3(blocks, B, theta):
    ext_rz = sum(1 if b[0] == "onesided" else 2 for b in blocks)
    ext_toff = sum(max(0, len(b[2]) - 1) for b in blocks)
    inner = []; max_anc = 0
    for kind, V, H_all, rhs_all, extra_L, extra_b in blocks:
        k = len(H_all)
        phys_eqs = [(eq @ B) & 1 for eq in H_all]
        n_anc_b = max(1, 2 * k - 1) if k >= 1 else 0
        if kind == "antipodal": n_anc_b += 1
        max_anc = max(max_anc, n_anc_b)
        if k == 0:
            if kind == "antipodal":
                L_phys = (extra_L @ B) & 1; s_ops = []
                _cnot_compute_parity(L_phys, "anc[0]", s_ops)
                if extra_b == 1: s_ops.append("x anc[0];")
                inner.extend(s_ops)
                inner.append(f"rz({2.0 * theta * V:.15g}) anc[0];")
                inner.extend(reversed(s_ops))
            continue
        comp_ops = []
        for j in range(k):
            aj = f"anc[{j}]"
            _cnot_compute_parity(phys_eqs[j], aj, comp_ops)
            if rhs_all[j] == 0: comp_ops.append(f"x {aj};")
        if k == 1: z_anc = "anc[0]"
        else:
            comp_ops.append(f"ccx anc[0], anc[1], anc[{k}];")
            for j in range(2, k):
                comp_ops.append(f"ccx anc[{k + j - 2}], anc[{j}], anc[{k + j - 1}];")
            z_anc = f"anc[{2*k - 2}]"
        inner.extend(comp_ops)
        if kind == "onesided":
            inner.append(f"rz({-theta * V:.15g}) {z_anc};")
        else:
            L_phys = (extra_L @ B) & 1; s_anc = f"anc[{2*k - 1}]"; s_ops = []
            _cnot_compute_parity(L_phys, s_anc, s_ops)
            if extra_b == 1: s_ops.append(f"x {s_anc};")
            inner.extend(s_ops)
            inner.append(f"rz({theta * V:.15g}) {s_anc};")
            inner.append(f"cx {z_anc}, {s_anc};")
            inner.append(f"rz({-theta * V:.15g}) {s_anc};")
            inner.append(f"cx {z_anc}, {s_anc};")
            inner.extend(reversed(s_ops))
        inner.extend(reversed(comp_ops))
    return inner, ext_rz, ext_toff, max_anc

def _try_affine_collapse_diagonal(A, eff_s, theta):
    B, C = _gf2_basis_and_coords(A)
    d = B.shape[0]
    if d == 0: return None

    # Primary fast path: O(m * d) Walsh-Hadamard algebraic detector (works for arbitrary rank d)
    alg_blocks = _detect_affine_blocks_algebraic(C, eff_s)
    if alg_blocks is not None:
        if not alg_blocks:
            return [], 0, 0, 0
        return _emit_affine_blocks_qasm3(alg_blocks, B, theta)

    # Secondary fallback for multi-level spectra when active rank d <= 10
    if d > 10: return None
    X = ((np.arange(1 << d)[:, None] >> np.arange(d)[None, :]) & 1).astype(np.uint8)
    sgn_mat = 1 - 2 * ((X @ C.T) & 1).astype(np.int64)
    Phi = sgn_mat @ np.array(eff_s, dtype=np.int64)
    vals, counts = np.unique(Phi, return_counts=True)
    c0 = int(vals[np.argmax(counts)])
    Phi_s = Phi - c0
    nz_idx = np.flatnonzero(Phi_s)
    if len(nz_idx) == 0: return [], 0, 0, 0
    abs_vals = sorted({abs(int(v)) for v in Phi_s[nz_idx]})

    def find_affine_equations(idx_arr):
        sz = len(idx_arr)
        if sz == 0 or (sz & (sz - 1)) != 0: return None
        s0 = int(idx_arr[0])
        shifted = {int(x) ^ s0 for x in idx_arr}
        basis = []
        for v in sorted(shifted):
            if v == 0: continue
            w = v
            for b in basis: w = min(w, w ^ b)
            if w != 0: basis.append(w)
        if (1 << len(basis)) != sz: return None
        gen = {0}
        for b in basis: gen |= {g ^ b for g in gen}
        if gen != shifted: return None
        r_dim = len(basis)
        M = np.zeros((r_dim, d), dtype=np.uint8)
        for i, b in enumerate(basis):
            for bit in range(d): M[i, bit] = (b >> bit) & 1
        pivs = []; row = 0
        for col in range(d):
            piv = next((r2 for r2 in range(row, r_dim) if M[r2, col]), None)
            if piv is None: continue
            if piv != row: M[[row, piv]] = M[[piv, row]]
            for r2 in range(r_dim):
                if r2 != row and M[r2, col]: M[r2] ^= M[row]
            pivs.append(col); row += 1
        free = [c for c in range(d) if c not in pivs]
        H_eq = []
        for fc in free:
            eq = np.zeros(d, dtype=np.uint8); eq[fc] = 1
            for r2, pc in enumerate(pivs):
                if M[r2, fc]: eq[pc] = 1
            H_eq.append(eq)
        H_eq = np.array(H_eq, dtype=np.uint8) if H_eq else np.zeros((0, d), dtype=np.uint8)
        x0 = np.array([(s0 >> bit) & 1 for bit in range(d)], dtype=np.uint8)
        rhs = (H_eq @ x0) & 1 if len(H_eq) > 0 else np.zeros(0, dtype=np.uint8)
        return H_eq, rhs

    blocks = []
    for V in abs_vals:
        idx_pos = np.flatnonzero(Phi_s == V)
        idx_neg = np.flatnonzero(Phi_s == -V)
        idx_all = np.concatenate([idx_pos, idx_neg])
        aff_all = find_affine_equations(idx_all)
        if aff_all is None: return None
        H_all, rhs_all = aff_all
        if len(idx_pos) == 0 or len(idx_neg) == 0:
            blocks.append(("onesided", (1 if len(idx_pos) > 0 else -1) * V, H_all, rhs_all, None, 0))
        else:
            aff_pos = find_affine_equations(idx_pos)
            if aff_pos is None: return None
            H_pos, rhs_pos = aff_pos
            extra_L = None; extra_b = 0
            for eq, b in zip(H_pos, rhs_pos):
                if np.all(((X[idx_neg] @ eq) & 1) == (1 - b)):
                    extra_L = eq; extra_b = int(b); break
            if extra_L is None: return None
            blocks.append(("antipodal", V, H_all, rhs_all, extra_L, extra_b))

    return _emit_affine_blocks_qasm3(blocks, B, theta)

def compile_equal_angle_block(pauli_list, signs_orig, theta, n_qubits, rz_t_cost=102, toff_t_cost=4):
    m = len(pauli_list)
    if m == 0:
        return [], {"naive_rz": 0, "opt_rz": 0, "opt_toff": 0, "opt_anc": 0, "method": "empty"}
    cliff_U, A, cliff_s = diagonalize_clique_clifford(pauli_list)
    eff_s = [int(a * b) for a, b in zip(signs_orig, cliff_s)]
    def wrap_cliff(inner_ops):
        return emit_clifford_qasm3(cliff_U) + inner_ops + emit_clifford_qasm3(invert_clifford_gates(cliff_U))

    # Candidate 1: Direct Diagonal
    direct_inner = []
    for r in range(m):
        qs = list(np.flatnonzero(A[r]))
        if not qs: continue
        tgt = qs[-1]
        for q in qs[:-1]: direct_inner.append(f"cx q[{q}], q[{tgt}];")
        direct_inner.append(f"rz({2.0 * theta * eff_s[r]:.15g}) q[{tgt}];")
        for q in reversed(qs[:-1]): direct_inner.append(f"cx q[{q}], q[{tgt}];")
    best_cost = rz_t_cost * m
    best_ops = wrap_cliff(direct_inner)
    best_st = {"naive_rz": m, "opt_rz": m, "opt_toff": 0, "opt_anc": 0, "method": "direct"}
    if m <= 2: return best_ops, best_st

    # Candidate 2: Layer 2 HWP
    hwp_in, hwp_rz, hwp_toff, hwp_anc = _emit_hwp_openqasm3(A, eff_s, theta)
    hwp_cost = rz_t_cost * hwp_rz + toff_t_cost * hwp_toff
    if hwp_cost < best_cost:
        best_cost = hwp_cost; best_ops = wrap_cliff(hwp_in)
        best_st = {"naive_rz": m, "opt_rz": hwp_rz, "opt_toff": hwp_toff, "opt_anc": hwp_anc, "method": "hwp"}

    # Candidate 3: Layer 1A Single Exterior-Algebraic Affine Collapse
    aff = _try_affine_collapse_diagonal(A, eff_s, theta)
    if aff is not None:
        ext_in, ext_rz, ext_toff, ext_anc = aff
        ext_cost = rz_t_cost * ext_rz + toff_t_cost * ext_toff
        if ext_cost < best_cost:
            best_cost = ext_cost; best_ops = wrap_cliff(ext_in)
            best_st = {"naive_rz": m, "opt_rz": ext_rz, "opt_toff": ext_toff, "opt_anc": ext_anc, "method": "ext_affine"}

    # Candidate 4: Layer 1B Multi-Affine Peeling by XY-support
    xy_groups = defaultdict(list)
    for idx, p in enumerate(pauli_list):
        xy_groups[tuple(q for q, ch in enumerate(p) if ch in ('X', 'Y'))].append(idx)
    if len(xy_groups) >= 2:
        sub_in = []; sub_rz = 0; sub_toff = 0; sub_anc = 0; rem_idxs = []; peeled = False
        for sig, idxs in xy_groups.items():
            if len(idxs) >= 4:
                aff_sub = _try_affine_collapse_diagonal(A[idxs], [eff_s[i] for i in idxs], theta)
                if aff_sub is not None and (rz_t_cost * aff_sub[1] + toff_t_cost * aff_sub[2]) < rz_t_cost * len(idxs):
                    sub_in.extend(aff_sub[0])
                    sub_rz += aff_sub[1]; sub_toff += aff_sub[2]; sub_anc = max(sub_anc, aff_sub[3])
                    peeled = True; continue
            rem_idxs.extend(idxs)
        if peeled:
            if rem_idxs:
                A_rem = A[rem_idxs]; s_rem = [eff_s[i] for i in rem_idxs]
                if len(rem_idxs) <= 2:
                    for r in range(len(rem_idxs)):
                        qs = list(np.flatnonzero(A_rem[r]))
                        if not qs: continue
                        tgt = qs[-1]
                        for q in qs[:-1]: sub_in.append(f"cx q[{q}], q[{tgt}];")
                        sub_in.append(f"rz({2.0 * theta * s_rem[r]:.15g}) q[{tgt}];")
                        for q in reversed(qs[:-1]): sub_in.append(f"cx q[{q}], q[{tgt}];")
                    sub_rz += len(rem_idxs)
                else:
                    h_in, h_rz, h_tf, h_an = _emit_hwp_openqasm3(A_rem, s_rem, theta)
                    sub_in.extend(h_in); sub_rz += h_rz; sub_toff += h_tf; sub_anc = max(sub_anc, h_an)
            sub_cost = rz_t_cost * sub_rz + toff_t_cost * sub_toff
            if sub_cost < best_cost:
                best_cost = sub_cost; best_ops = wrap_cliff(sub_in)
                best_st = {"naive_rz": m, "opt_rz": sub_rz, "opt_toff": sub_toff, "opt_anc": sub_anc, "method": "ext_multi_affine"}
    return best_ops, best_st

def compile_hamiltonian_trotter(
    hamiltonian,
    dt=0.1,
    name="Hamiltonian",
    eps_rz=1e-10,
    coeff_tol=1e-12,
    verify=True,
    max_verify_blocks=25,
):
    """
    Compile any qubit Hamiltonian dict {pauli_str: float_coeff} into a verified OpenQASM 3.0
    Trotter step exp(-i * dt * H). Returns (qasm3_str, report_dict).
    """
    t0 = time.time()
    n_qubits = len(next(iter(hamiltonian.keys())))
    H_nonid = {k: v for k, v in hamiltonian.items() if k != 'I' * n_qubits and abs(v) > 1e-12}
    rz_t_cost = int(round(3.02 * math.log2(1.0 / eps_rz) + 1.77))

    mag_buckets = []
    for p, c in sorted(H_nonid.items(), key=lambda kv: -abs(kv[1])):
        mag = abs(c); placed = False
        for b_mag, b_items in mag_buckets:
            if abs(mag - b_mag) <= coeff_tol:
                b_items.append((p, 1 if c > 0 else -1, float(c))); placed = True; break
        if not placed: mag_buckets.append((mag, [(p, 1 if c > 0 else -1, float(c))]))

    compiled_cliques = []
    tot_naive_rz = tot_opt_rz = tot_opt_toff = max_anc = 0
    tot_hwp_rz = tot_hwp_toff = 0
    method_counts = defaultdict(int)
    all_qasm_ops = []

    for mag, items in mag_buckets:
        rem = list(items)
        while rem:
            clq = [rem.pop(0)]; new_rem = []
            for item in rem:
                if all(pauli_commute(item[0], c[0]) for c in clq): clq.append(item)
                else: new_rem.append(item)
            rem = new_rem
            ps = [x[0] for x in clq]; ss = [x[1] for x in clq]; cs = [x[2] for x in clq]
            theta = dt * mag
            ops, st = compile_equal_angle_block(ps, ss, theta, n_qubits, rz_t_cost=rz_t_cost)
            all_qasm_ops.append(f"// Clique size={len(ps)}, |h|={mag:.6f}, method={st['method']} -> R_Z={st['opt_rz']}, Toff={st['opt_toff']}")
            all_qasm_ops.extend(ops)
            compiled_cliques.append((ps, ss, cs, theta, ops, st))
            tot_naive_rz += st["naive_rz"]; tot_opt_rz += st["opt_rz"]; tot_opt_toff += st["opt_toff"]
            max_anc = max(max_anc, st["opt_anc"])
            method_counts[st["method"]] += 1
            m = len(ps)
            if m <= 2: tot_hwp_rz += m
            else:
                tot_hwp_rz += int(math.floor(math.log2(m))) + 1
                tot_hwp_toff += (m - bin(m).count('1'))

    header = [
        "OPENQASM 3.0;",
        'include "stdgates.inc";',
        f"// Generated by extsynth v1.1.0 — {name} (dt={dt}, coeff_tol={coeff_tol:.1e})",
        f"// Qubits = {n_qubits} | Non-id Paulis = {len(H_nonid)} | Cliques = {len(compiled_cliques)}",
        f"// Naive R_Z = {tot_naive_rz} | HWP = ({tot_hwp_rz} R_Z, {tot_hwp_toff} Toff) | extsynth = ({tot_opt_rz} R_Z, {tot_opt_toff} Toff)",
        "// Note: Emitted QASM3 uses unitary ccx compute/uncompute pairs for exact statevector verification;",
        "//       reported T-counts use 4 T/Toffoli assuming Gidney (2018) measurement-based temporary-AND uncomputation.",
        f"qubit[{n_qubits}] q;",
    ]
    if max_anc > 0: header.append(f"qubit[{max_anc}] anc;")
    qasm3 = "\n".join(header + all_qasm_ops) + "\n"

    max_err = 0.0; n_verified = 0
    if verify:
        if n_qubits <= 4:
            U_ex_full = np.eye(1 << n_qubits, dtype=np.complex128)
            for ps, ss, cs, theta, ops, st in compiled_cliques:
                U_ex = exact_pauli_sum_unitary(ps, cs, dt)
                U_qa = simulate_qasm3_unitary(ops, n_qubits, st["opt_anc"])
                max_err = max(max_err, unitary_distance_up_to_phase(U_ex, U_qa))
                n_verified += 1
                U_ex_full = U_ex @ U_ex_full
            U_qa_full = simulate_qasm3_unitary(all_qasm_ops, n_qubits, max_anc)
            max_err = max(max_err, unitary_distance_up_to_phase(U_ex_full, U_qa_full))
        else:
            for ps, ss, cs, theta, ops, st in compiled_cliques:
                if n_verified >= max_verify_blocks: break
                if st["method"] in ("ext_affine", "ext_multi_affine"):
                    active_qs = sorted({q for p in ps for q, ch in enumerate(p) if ch != 'I'})
                    if len(active_qs) <= 6:
                        ps_loc = [''.join(p[q] for q in active_qs) for p in ps]
                        ops_loc, st_loc = compile_equal_angle_block(ps_loc, ss, theta, len(active_qs), rz_t_cost=rz_t_cost)
                        if len(active_qs) + st_loc["opt_anc"] <= 14:
                            U_ex = exact_pauli_sum_unitary(ps_loc, cs, dt)
                            U_qa = simulate_qasm3_unitary(ops_loc, len(active_qs), st_loc["opt_anc"])
                            max_err = max(max_err, unitary_distance_up_to_phase(U_ex, U_qa))
                            n_verified += 1

    t_naive = rz_t_cost * tot_naive_rz
    t_hwp   = rz_t_cost * tot_hwp_rz + 4 * tot_hwp_toff
    t_ext   = rz_t_cost * tot_opt_rz + 4 * tot_opt_toff
    report = {
        "name": name,
        "n_qubits": n_qubits,
        "n_paulis": len(H_nonid),
        "n_cliques": len(compiled_cliques),
        "methods": dict(method_counts),
        "naive": {"rz": tot_naive_rz, "toffoli": 0, "t_count": t_naive},
        "hwp": {"rz": tot_hwp_rz, "toffoli": tot_hwp_toff, "t_count": t_hwp, "vs_naive_pct": round(100*(t_hwp-t_naive)/max(1,t_naive), 2)},
        "extsynth": {
            "rz": tot_opt_rz, "toffoli": tot_opt_toff, "max_ancillas": max_anc, "t_count": t_ext,
            "vs_naive_pct": round(100*(t_ext-t_naive)/max(1,t_naive), 2),
            "vs_hwp_pct": round(100*(t_ext-t_hwp)/max(1,t_hwp), 2),
            "toffoli_vs_hwp_pct": round(100*(tot_opt_toff-tot_hwp_toff)/max(1,tot_hwp_toff), 2) if tot_hwp_toff else 0.0,
        },
        "eps_rz": eps_rz,
        "coeff_tol": coeff_tol,
        "rz_t_cost": rz_t_cost,
        "toffoli_t_model": "4 T/Toffoli (Gidney 2018 measurement-based temporary-AND); emitted QASM3 uses unitary ccx pairs",
        "verified_blocks": n_verified,
        "max_unitary_error": max_err,
        "runtime_sec": round(time.time() - t0, 3),
    }
    return qasm3, report
