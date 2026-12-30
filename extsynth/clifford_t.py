"""
Engine B — Discrete Clifford+T Phase-Polynomial Compiler (CS-Guided FGS + K_1/K_2 + Darboux).

Synthesizes commuting Pauli phase-polynomial blocks U_f|x> = exp(i*pi/4 * f(x))|x>
into minimal {CNOT, Clifford, CCZ/Toffoli, CS, T} circuits with:
  - Exact Darboux decomposition of f_2 in Lambda^2(F_2^d)
  - Exact K_1 (OF2-M) & K_2 (OF2-Q) exterior-algebra factorization of f_3 in Lambda^3(F_2^d)
  - CS-Guided Alternating Flip-Graph Search (FGS)
  - Exact GL(3,2)-invariant FREE CS-absorption into Toffoli ancillas via maximum bipartite matching
  - Exact residual diagonal Clifford correction emission (S/Z/Sdg/CZ, 0 T-cost)
  - OpenQASM 3.0 export & strict mod-8 exact phase verification
"""

import random
import time
from itertools import combinations
import numpy as np

from .clifford import pauli_commute, diagonalize_clique_clifford, invert_clifford_gates, emit_clifford_qasm3
from .chemistry import jw_double_excitation_paulis
from .verify import eval_phase_from_A

def _gf2_rref(M):
    A = M.copy().astype(np.uint8)
    rows, cols = A.shape
    pivs = []; r = 0
    for c in range(cols):
        p = next((i for i in range(r, rows) if A[i, c]), None)
        if p is None: continue
        if p != r: A[[r, p]] = A[[p, r]]
        for i in range(rows):
            if i != r and A[i, c]: A[i] ^= A[r]
        pivs.append(c); r += 1
    return A, pivs

def _gf2_rank(M):
    return len(_gf2_rref(M)[1])

def _gf2_nullspace(M):
    A, pivs = _gf2_rref(M)
    cols = M.shape[1]
    free = [c for c in range(cols) if c not in pivs]
    ns = []
    for fc in free:
        v = np.zeros(cols, dtype=np.uint8); v[fc] = 1
        for r, pc in enumerate(pivs):
            if A[r, fc]: v[pc] = 1
        ns.append(v)
    return np.array(ns, dtype=np.uint8) if ns else np.zeros((0, cols), dtype=np.uint8)

def exact_phase_poly_mod8(A, signs=None):
    R, d = A.shape
    w = np.ones(R, dtype=np.int64) if signs is None else np.array([1 if s >= 0 else 7 for s in signs], dtype=np.int64)
    c1 = np.array([int((A[:, i] * w).sum()) % 8 for i in range(d)])
    c2 = {}
    for i, j in combinations(range(d), 2):
        v = (-int(((A[:, i] & A[:, j]) * w).sum())) % 4
        if v % 2 == 1: c2[(i, j)] = v
    c3 = set()
    for i, j, k in combinations(range(d), 3):
        if int(((A[:, i] & A[:, j] & A[:, k]) * w).sum()) % 2 == 1:
            c3.add((i, j, k))
    return c1, c2, c3

def darboux_2form(Q_pairs, d, rng=None):
    M = np.zeros((d, d), dtype=np.uint8)
    for i, j in Q_pairs: M[i, j] ^= 1; M[j, i] ^= 1
    out = []
    while np.any(M):
        nz = np.argwhere(M)
        pick = nz[0] if rng is None else nz[rng.randrange(len(nz))]
        i, j = int(pick[0]), int(pick[1])
        u = M[i].copy(); v = M[j].copy()
        M ^= (np.outer(u, v) ^ np.outer(v, u)).astype(np.uint8)
        out.append((u, v))
    return out

def cs_cubic_part(u, v):
    U = list(np.flatnonzero(u)); V = list(np.flatnonzero(v))
    c3 = set()
    for i, j in combinations(U, 2):
        for k in V:
            if k != i and k != j:
                t = tuple(sorted((int(i), int(j), int(k))))
                if t in c3: c3.remove(t)
                else: c3.add(t)
    for k, l in combinations(V, 2):
        for i in U:
            if i != k and i != l:
                t = tuple(sorted((int(i), int(k), int(l))))
                if t in c3: c3.remove(t)
                else: c3.add(t)
    return c3

def wedge3(v1, v2, v3):
    res = set()
    for i in np.flatnonzero(v1):
        for j in np.flatnonzero(v2):
            if j == i: continue
            for k in np.flatnonzero(v3):
                if k == i or k == j: continue
                t = tuple(sorted((int(i), int(j), int(k))))
                if t in res: res.remove(t)
                else: res.add(t)
    return res

def _k2_factor_small(c3, d):
    if not c3: return []
    def contract_L(O3, L_vec):
        p = int(np.flatnonzero(L_vec)[0])
        return [tuple(x for x in t if x != p) for t in O3 if p in t]
    # K_1 (OF2-M)
    quads = list(combinations(range(d), 4))
    if not quads:
        K1 = np.eye(d, dtype=np.uint8)
    else:
        qidx = {q: i for i, q in enumerate(quads)}
        M = np.zeros((len(quads), d), dtype=np.uint8)
        for l in range(d):
            for i, j, k in c3:
                if l not in (i, j, k): M[qidx[tuple(sorted((l, i, j, k)))], l] ^= 1
        K1 = _gf2_nullspace(M)
    if K1.shape[0] > 0:
        L = K1[0]; uvs = darboux_2form(contract_L(c3, L), d)
        return [(L, u, v) for u, v in uvs]
    # K_2 (OF2-Q)
    if d < 5: return None
    pairs = list(combinations(range(d), 2)); quints = list(combinations(range(d), 5))
    qidx = {q: i for i, q in enumerate(quints)}
    M = np.zeros((len(quints), len(pairs)), dtype=np.uint8)
    for pi, (a, b) in enumerate(pairs):
        for i, j, k in c3:
            if a not in (i, j, k) and b not in (i, j, k):
                M[qidx[tuple(sorted((a, b, i, j, k)))], pi] ^= 1
    K2 = _gf2_nullspace(M); k2d = K2.shape[0]
    best = None
    for mask in range(1, 1 << min(k2d, 10)):
        v = np.zeros(len(pairs), dtype=np.uint8)
        for b in range(min(k2d, 10)):
            if (mask >> b) & 1: v ^= K2[b]
        MQ = np.zeros((d, d), dtype=np.uint8)
        for pi, (a, b) in enumerate(pairs):
            if v[pi]: MQ[a, b] = 1; MQ[b, a] = 1
        if _gf2_rank(MQ) != 2: continue
        L1, L2 = darboux_2form([(a, b) for pi, (a, b) in enumerate(pairs) if v[pi]], d)[0]
        v1 = None
        for p in range(d):
            if L1[p] == 1 and L2[p] == 0:
                v1 = np.zeros(d, dtype=np.uint8); v1[p] = 1; break
        if v1 is None:
            for p, q in combinations(range(d), 2):
                if (L1[p] ^ L1[q]) == 1 and (L2[p] ^ L2[q]) == 0:
                    v1 = np.zeros(d, dtype=np.uint8); v1[p] = 1; v1[q] = 1; break
        if v1 is None: continue
        Q1 = set()
        for p in np.flatnonzero(v1):
            for t in c3:
                if p in t:
                    rem = tuple(x for x in t if x != p)
                    if rem in Q1: Q1.remove(rem)
                    else: Q1.add(rem)
        uv1 = darboux_2form(list(Q1), d)
        part1 = set()
        for u, w in uv1: part1 ^= wedge3(L1, u, w)
        uv2 = darboux_2form(contract_L(c3 ^ part1, L2), d)
        cczs = [(L1, u, w) for u, w in uv1] + [(L2, u, w) for u, w in uv2]
        if best is None or len(cczs) < len(best): best = cczs
    return best

def recursive_k2_factor(c3, d):
    if not c3: return []
    active = sorted({v for t in c3 for v in t}); da = len(active)
    if da < 3: return []
    amap = {v: i for i, v in enumerate(active)}
    c3_loc = {tuple(sorted((amap[a], amap[b], amap[c]))) for a, b, c in c3}
    def lift(cczs_loc):
        out = []
        for u, v, w in cczs_loc:
            U = np.zeros(d, dtype=np.uint8); V = np.zeros(d, dtype=np.uint8); W = np.zeros(d, dtype=np.uint8)
            for idx, orig in enumerate(active):
                U[orig] = u[idx]; V[orig] = v[idx]; W[orig] = w[idx]
            out.append((U, V, W))
        return out
    if da <= 10:
        res = _k2_factor_small(c3_loc, da)
        if res is not None: return lift(res)
    best_p, best_score, best_uvs = None, None, None
    for p in range(da):
        Qp = [tuple(x for x in t if x != p) for t in c3_loc if p in t]
        if not Qp: continue
        uvs = darboux_2form(Qp, da)
        sc = (len(uvs), -len(Qp))
        if best_score is None or sc < best_score:
            best_score, best_p, best_uvs = sc, p, uvs
    ep = np.zeros(da, dtype=np.uint8); ep[best_p] = 1
    part = [(ep, u, v) for u, v in best_uvs]
    rem = recursive_k2_factor({t for t in c3_loc if best_p not in t}, da)
    return lift(part + rem)

def canon_3d(a, b, c):
    basis, pivots = [], []
    for v in (a, b, c):
        for bv, bp in zip(basis, pivots):
            if (v >> bp) & 1: v ^= bv
        if v == 0: return None
        p = v.bit_length() - 1
        for i in range(len(basis)):
            if (basis[i] >> p) & 1: basis[i] ^= v
        basis.append(v); pivots.append(p)
    pairs = sorted(zip(pivots, basis), reverse=True)
    return (pairs[0][1], pairs[1][1], pairs[2][1])

def _v2m(v):
    m = 0
    for i in np.flatnonzero(v): m |= (1 << int(i))
    return m

def _m2v(m, d):
    v = np.zeros(d, dtype=np.uint8)
    for i in range(d):
        if (m >> i) & 1: v[i] = 1
    return v

def _sub7(V):
    a, b, c = V
    return (a, b, c, a^b, a^c, b^c, a^b^c)

def _reduce_terms(terms):
    terms = list(terms); changed = True
    while changed:
        changed = False; n = len(terms)
        for i in range(n):
            Vi = terms[i]; si = set(_sub7(Vi)); merged = False
            for j in range(i+1, n):
                Vj = terms[j]; inter = [x for x in _sub7(Vj) if x in si]
                if len(inter) == 7:
                    terms.pop(j); terms.pop(i); changed = merged = True; break
                elif len(inter) == 3:
                    x, y = inter[0], inter[1]; iset = set(inter)
                    z1 = next(v for v in Vi if v not in iset)
                    z2 = next(v for v in Vj if v not in iset)
                    nv = canon_3d(x, y, z1 ^ z2); terms.pop(j)
                    if nv is None: terms.pop(i)
                    else: terms[i] = nv
                    changed = merged = True; break
            if merged: break
    return terms

def gl32_cs_absorption(cs_pairs, ccz_terms):
    """Exact GL(3,2)-invariant maximum bipartite matching of CS 2D planes into CCZ 3D subspaces."""
    cs_masks = [(_v2m(u), _v2m(v)) for u, v in cs_pairs]
    ccz_sets = [set(_sub7(V)) for V in ccz_terms]
    adj = [[ci for ci, s in enumerate(ccz_sets) if um in s and vm in s] for um, vm in cs_masks]
    match_ccz = {}
    def dfs(u_idx, vis):
        for ci in adj[u_idx]:
            if ci in vis: continue
            vis.add(ci)
            if ci not in match_ccz or dfs(match_ccz[ci], vis):
                match_ccz[ci] = u_idx; return True
        return False
    for u_idx in range(len(cs_masks)): dfs(u_idx, set())
    return len(match_ccz), match_ccz

def cs_guided_fgs(init_terms, cs_pairs, max_steps=160, restarts=3, seed=42, w_ccz=4, w_cs=3):
    rng = random.Random(seed); n_cs = len(cs_pairs)
    def eval_cost(terms):
        if n_cs == 0: return (w_ccz * len(terms), len(terms), 0)
        ab, _ = gl32_cs_absorption(cs_pairs, terms)
        net = n_cs - ab
        return (w_ccz * len(terms) + w_cs * net, len(terms), net)
    best = _reduce_terms(init_terms); best_cost = eval_cost(best)
    if len(best) <= 1: return best, best_cost
    cs_vecs = set()
    for u, v in cs_pairs:
        um, vm = _v2m(u), _v2m(v)
        cs_vecs.update((um, vm, um ^ vm))
    for _ in range(restarts):
        cur = list(best); cur_cost = best_cost
        for _ in range(max_steps):
            n = len(cur)
            if n <= 1: break
            by_vec = {}
            for idx, V in enumerate(cur):
                for x in _sub7(V):
                    if x in by_vec: by_vec[x].append(idx)
                    else: by_vec[x] = [idx]
            cands = [(x, idxs) for x, idxs in by_vec.items() if len(idxs) >= 2]
            if not cands: break
            chosen = None
            if cs_vecs and rng.random() < 0.4:
                biased = [(x, idxs) for x, idxs in cands if x in cs_vecs]
                if biased: chosen = rng.choice(biased)
            if chosen is None: chosen = rng.choice(cands)
            x, idxs = chosen; i, j = rng.sample(idxs, 2); Vi, Vj = cur[i], cur[j]
            ri = [v for v in _sub7(Vi) if v != x]; y1 = rng.choice(ri)
            z1 = rng.choice([v for v in ri if v != y1 and v != (x ^ y1)])
            rj = [v for v in _sub7(Vj) if v != x]; y2 = rng.choice(rj)
            z2 = rng.choice([v for v in rj if v != y2 and v != (x ^ y2)])
            v1n = canon_3d(x, y1 ^ y2, z1); v2n = canon_3d(x, y2, z1 ^ z2)
            if v1n is None or v2n is None:
                nc = [cur[k] for k in range(n) if k != i and k != j]
                if v1n is not None: nc.append(v1n)
                if v2n is not None: nc.append(v2n)
                nc = _reduce_terms(nc)
            else:
                nc = list(cur); nc[i] = v1n; nc[j] = v2n; nc = _reduce_terms(nc)
            ncost = eval_cost(nc)
            if ncost <= cur_cost or len(nc) <= len(cur):
                cur, cur_cost = nc, ncost
                if cur_cost < best_cost: best, best_cost = list(cur), cur_cost
    return best, best_cost

def _compute_residual_clifford_mod8(A, t1_idxs, cs_pairs, emitted_ccz_bases, d, signs=None):
    """
    Algebraically computes the exact residual diagonal Clifford phase
    Delta(x) = (target(x) - synth_nonclifford(x)) mod 8
    using weight-1 and weight-2 basis probes (polynomial time for any d).
    IMPORTANT: emitted_ccz_bases must be the EXACT (um, vm, wm) triples emitted into
    OpenQASM 3.0 (AFTER GL(3,2) basis selection), because 4*(u*v*w) mod 8 is NOT
    basis-invariant in its degree-1 and degree-2 parts.
    Returns (lin_mod8, quad_cz_pairs) or (None, None) if non-Clifford residual exists.
    """
    if d == 0:
        return [], []
    probes = []
    for i in range(d):
        v = np.zeros(d, dtype=np.uint8); v[i] = 1
        probes.append(v)
    pair_list = []
    for i in range(d):
        for j in range(i + 1, d):
            v = np.zeros(d, dtype=np.uint8); v[i] = 1; v[j] = 1
            probes.append(v)
            pair_list.append((i, j))
    P = np.array(probes, dtype=np.uint8)
    par = (P @ A.T) & 1
    if signs is None:
        target_p = par.sum(axis=1) % 8
    else:
        w = np.array([1 if s >= 0 else 7 for s in signs], dtype=np.int64)
        target_p = (par @ w) % 8
    synth_p = np.zeros(len(probes), dtype=np.int64)
    for i in t1_idxs:
        synth_p = (synth_p + P[:, i]) % 8
    for u, v in cs_pairs:
        synth_p = (synth_p + 2 * (((P @ u) & 1) & ((P @ v) & 1))) % 8
    for um, vm, wm in emitted_ccz_bases:
        va, vb, vc = _m2v(um, d), _m2v(vm, d), _m2v(wm, d)
        synth_p = (synth_p + 4 * (((P @ va) & 1) & ((P @ vb) & 1) & ((P @ vc) & 1))) % 8
    delta = (target_p - synth_p) % 8
    lin_mod8 = [int(delta[i]) for i in range(d)]
    if any(v % 2 != 0 for v in lin_mod8):
        return None, None
    quad_cz_pairs = []
    for idx, (i, j) in enumerate(pair_list):
        dij = (int(delta[d + idx]) - lin_mod8[i] - lin_mod8[j]) % 8
        if dij == 4:
            quad_cz_pairs.append((i, j))
        elif dij != 0:
            return None, None
    return lin_mod8, quad_cz_pairs

def compile_clifford_t_clique(pauli_list, fgs_steps=160, darboux_trials=3, verify=True):
    """
    Compile a commuting Pauli clique with uniform T-angle (pi/4) using Engine B
    (Darboux(f_2) + K_1/K_2 + CS-Guided FGS + GL(3,2) Free CS-Absorption +
    exact residual diagonal Clifford corrections).
    Returns (qasm3_ops, stats_dict).
    """
    n_qubits = len(pauli_list[0])
    cliff_U, A_full, signs = diagonalize_clique_clifford(pauli_list)
    # Restrict to active qubit columns
    active_cols = [q for q in range(n_qubits) if np.any(A_full[:, q])]
    A = A_full[:, active_cols]; d = len(active_cols)
    c1, c2, c3 = exact_phase_poly_mod8(A, signs)
    t1_idxs = [i for i in range(d) if c1[i] % 2 == 1]

    rng = random.Random(123)
    trials = darboux_trials if len(c2) > 0 else 1
    best_sol = None
    for tr in range(trials):
        cs_pairs = darboux_2form(list(c2.keys()), d, None if tr == 0 else rng)
        c3_rem = set(c3)
        for u, v in cs_pairs: c3_rem ^= cs_cubic_part(u, v)
        k2_cczs = recursive_k2_factor(c3_rem, d)
        init_terms = [canon_3d(_v2m(a), _v2m(b), _v2m(c)) for a, b, c in k2_cczs]
        fgs_terms, cost_t = cs_guided_fgs(init_terms, cs_pairs, max_steps=fgs_steps, restarts=3, seed=42+tr)
        if best_sol is None or cost_t < best_sol[0]:
            best_sol = (cost_t, cs_pairs, c3_rem, fgs_terms)

    _, cs_pairs, c3_rem, fgs_terms = best_sol
    abs_cnt, match_ccz = gl32_cs_absorption(cs_pairs, fgs_terms)
    cs_net = len(cs_pairs) - abs_cnt

    # Finalize the EXACT emitted CCZ bases (um, vm, wm) FIRST (after GL(3,2) CS absorption)
    absorbed_cs_idxs = set(match_ccz.values())
    emitted_ccz_plan = []
    for ci, V in enumerate(fgs_terms):
        if ci in match_ccz:
            u_vec, v_vec = cs_pairs[match_ccz[ci]]
            um, vm = _v2m(u_vec), _v2m(v_vec)
            wm = next(x for x in _sub7(V) if x not in (um, vm, um ^ vm))
            has_free_s = True
        else:
            um, vm, wm = V
            has_free_s = False
        emitted_ccz_plan.append((um, vm, wm, has_free_s))
    emitted_ccz_bases = [(um, vm, wm) for um, vm, wm, _ in emitted_ccz_plan]

    # Exact residual diagonal Clifford corrections computed AGAINST the finalized emitted bases!
    lin_mod8, quad_cz_pairs = _compute_residual_clifford_mod8(
        A, t1_idxs, cs_pairs, emitted_ccz_bases, d, signs=signs
    )

    # Strict verification: exact mod-8 phase equality using finalized emitted bases & signs
    ok = (lin_mod8 is not None)
    if verify and ok:
        rec = set()
        for um, vm, wm in emitted_ccz_bases: rec ^= wedge3(_m2v(um, d), _m2v(vm, d), _m2v(wm, d))
        if rec != c3_rem: ok = False
        if ok and d <= 10:
            X = ((np.arange(1 << d)[:, None] >> np.arange(d)[None, :]) & 1).astype(np.uint8)
            target = eval_phase_from_A(A, signs)
            synth = np.zeros(1 << d, dtype=np.int64)
            for i in t1_idxs: synth = (synth + X[:, i]) % 8
            for u, v in cs_pairs: synth = (synth + 2 * (((X @ u) & 1) & ((X @ v) & 1))) % 8
            for um, vm, wm in emitted_ccz_bases:
                va, vb, vc = _m2v(um, d), _m2v(vm, d), _m2v(wm, d)
                synth = (synth + 4 * (((X @ va) & 1) & ((X @ vb) & 1) & ((X @ vc) & 1))) % 8
            for i, val in enumerate(lin_mod8):
                if val: synth = (synth + val * X[:, i]) % 8
            for i, j in quad_cz_pairs:
                synth = (synth + 4 * (X[:, i] & X[:, j])) % 8
            diff = (target - synth) % 8
            ok = bool(np.all(diff == diff[0]))

    # Emit OpenQASM 3.0 operations (using 3 ancillas: anc[0]=L1, anc[1]=L2, anc[2]=y=L1*L2)
    ops = emit_clifford_qasm3(cliff_U)
    for i in t1_idxs: ops.append(f"t q[{active_cols[i]}];")
    if lin_mod8 is not None:
        for i, val in enumerate(lin_mod8):
            if val == 2: ops.append(f"s q[{active_cols[i]}];")
            elif val == 4: ops.append(f"z q[{active_cols[i]}];")
            elif val == 6: ops.append(f"sdg q[{active_cols[i]}];")
        for i, j in quad_cz_pairs:
            ops.append(f"cz q[{active_cols[i]}], q[{active_cols[j]}];")
    for um, vm, wm, has_free_s in emitted_ccz_plan:
        comp = []
        for bit in range(d):
            if (um >> bit) & 1: comp.append(f"cx q[{active_cols[bit]}], anc[0];")
            if (vm >> bit) & 1: comp.append(f"cx q[{active_cols[bit]}], anc[1];")
        comp.append("ccx anc[0], anc[1], anc[2];")
        ops.extend(comp)
        if has_free_s:
            ops.append("s anc[2]; // FREE GL(3,2)-absorbed CS gate (0 extra T!)")
        for bit in range(d):
            if (wm >> bit) & 1: ops.append(f"cz q[{active_cols[bit]}], anc[2];")
        ops.extend(reversed(comp))
    # Remaining unabsorbed CS gates
    for idx_cs, (u_vec, v_vec) in enumerate(cs_pairs):
        if idx_cs in absorbed_cs_idxs: continue
        comp = []
        for bit in np.flatnonzero(u_vec): comp.append(f"cx q[{active_cols[int(bit)]}], anc[0];")
        for bit in np.flatnonzero(v_vec): comp.append(f"cx q[{active_cols[int(bit)]}], anc[1];")
        ops.extend(comp)
        ops.append("cs anc[0], anc[1];")
        ops.extend(reversed(comp))
    ops.extend(emit_clifford_qasm3(invert_clifford_gates(cliff_U)))

    stats = {
        "naive_t": len(pauli_list),
        "n_t1": len(t1_idxs),
        "n_ccz": len(fgs_terms),
        "n_cs_raw": len(c2),
        "n_cs_darboux": len(cs_pairs),
        "n_cs_absorbed": abs_cnt,
        "n_cs_net": cs_net,
        "n_clifford_corr": (sum(1 for v in lin_mod8 if v) + len(quad_cz_pairs)) if lin_mod8 is not None else 0,
        "full_t": len(t1_idxs) + 4 * len(fgs_terms) + 3 * cs_net,
        "factory_t": len(t1_idxs) + 2 * len(fgs_terms) + 2 * cs_net,
        "verified": ok,
    }
    return ops, stats

def benchmark_molecular_clifford_t(n_qubits, fgs_steps=150):
    t0 = time.time()
    all_paulis = set()
    for p in range(0, n_qubits, 2):
        for q in range(1, n_qubits, 2):
            for r in range(0, n_qubits, 2):
                for s in range(1, n_qubits, 2):
                    if len({p, q, r, s}) == 4 and (p < r or (p == r and q < s)):
                        all_paulis.update(jw_double_excitation_paulis(n_qubits, p, q, r, s).keys())
    rem = sorted(all_paulis); cliques = []
    while rem:
        clq = [rem.pop(0)]; nrem = []
        for p in rem:
            if all(pauli_commute(p, c) for c in clq): clq.append(p)
            else: nrem.append(p)
        cliques.append(clq); rem = nrem
    cliques.sort(key=len, reverse=True)

    tot = {k: 0 for k in ("naive_t", "n_t1", "n_ccz", "n_cs_raw", "n_cs_darboux", "n_cs_absorbed", "n_cs_net", "full_t", "factory_t")}
    all_ok = True
    for clq in cliques:
        _, st = compile_clifford_t_clique(clq, fgs_steps=fgs_steps)
        for k in tot: tot[k] += st[k]
        all_ok = all_ok and st["verified"]
    tot["n_qubits"] = n_qubits; tot["n_cliques"] = len(cliques)
    tot["verified"] = all_ok; tot["runtime_sec"] = round(time.time() - t0, 2)
    tot["full_t_vs_naive_pct"] = round(100 * (tot["full_t"] - tot["naive_t"]) / max(1, tot["naive_t"]), 1)
    tot["factory_vs_naive_pct"] = round(100 * (tot["factory_t"] - tot["naive_t"]) / max(1, tot["naive_t"]), 1)
    return tot
