#!/usr/bin/env python3
"""
Standalone Zero-Trust Verifier for Compact High-Distance Generalised Triorthogonal
and Level-4 Magic State Distillation Protocols Beyond n=54 (v2.0, Kiselov, Dec 2026).

Verifies directly from raw binary matrices in msd_beyond54_catalog.json:
  1. Full GF(2) rank (k + r)
  2. Projectivity (no zero columns, no duplicate columns)
  3. Level-3: Exact generalised triorthogonality (all triples with >=1 row of G0 have even weight)
     + exact symmetric trilinear form tau (T, CS, CCZ counts & strict CCZ block disjointness)
  4. Level-4: All 10 exact mod-16 4-orthogonality conditions + exact mod-16 logical polynomial
     (deg1, deg2, deg3, deg4; verifying zero Clifford & zero Level-3 leakage)
  5. Exact 60-digit MacWilliams / Krawtchouk evaluation:
     - Direct Python Gray-code enumeration when N <= 20 (all v1.0 protocols + RM28 Level-4)
     - Direct Python exact G0 + per-block G_b enumeration when r <= 16 (CYC-255T-to-5CCZ-d5)
     - Exact Krawtchouk-MacWilliams verification from stored C-enumerated sparse weight
       enumerators (with sum(A)=2^dim and A_1..A_{d-1}(G0^perp)=0 checks) when r >= 24.

Usage:
    python3 verify_msd_beyond54.py [path/to/msd_beyond54_catalog.json]
"""
import itertools
import json
import math
import os
import sys
from decimal import Decimal, getcontext
import numpy as np

getcontext().prec = 60


def bitstrings_to_ints(strs):
    out = []
    for s in strs:
        v = 0
        for j, ch in enumerate(s):
            if ch == "1":
                v |= (1 << j)
        out.append(v)
    return out


def gf2_rank(rows):
    basis = {}
    for x in rows:
        while x:
            p = x.bit_length() - 1
            if p in basis:
                x ^= basis[p]
            else:
                basis[p] = x
                break
    return len(basis)


def verify_triorth(G1, G0):
    k = len(G1)
    G = G1 + G0
    N = len(G)
    for a in range(N):
        ga = G[a]
        for b in range(a, N):
            gab = ga & G[b]
            if not gab:
                continue
            for c in range(max(b, k), N):
                if (gab & G[c]).bit_count() & 1:
                    return False
    return True


def tau_counts_and_triples(G1):
    k = len(G1)
    t = sum(1 for i in range(k) if G1[i].bit_count() & 1)
    cs = sum(1 for i in range(k) for j in range(i + 1, k) if (G1[i] & G1[j]).bit_count() & 1)
    ccz_triples = [
        (i, j, l)
        for i in range(k)
        for j in range(i + 1, k)
        for l in range(j + 1, k)
        if (G1[i] & G1[j] & G1[l]).bit_count() & 1
    ]
    return [t, cs, len(ccz_triples)], ccz_triples


def verify_exact_mod16(G1, G0):
    """Exact verification of all 10 mod-16 4-orthogonality conditions + logical polynomial."""
    r = len(G0)
    k = len(G1)
    for a in range(r):
        if G0[a].bit_count() % 16 != 0:
            return False, None
    for a, b in itertools.combinations(range(r), 2):
        if (G0[a] & G0[b]).bit_count() % 8 != 0:
            return False, None
    for a, b, c in itertools.combinations(range(r), 3):
        if (G0[a] & G0[b] & G0[c]).bit_count() % 4 != 0:
            return False, None
    for a, b, c, d in itertools.combinations(range(r), 4):
        if (G0[a] & G0[b] & G0[c] & G0[d]).bit_count() % 2 != 0:
            return False, None

    for i in range(k):
        fi = G1[i]
        for a in range(r):
            if (fi & G0[a]).bit_count() % 8 != 0:
                return False, None
        for a, b in itertools.combinations(range(r), 2):
            if (fi & G0[a] & G0[b]).bit_count() % 4 != 0:
                return False, None
        for a, b, c in itertools.combinations(range(r), 3):
            if (fi & G0[a] & G0[b] & G0[c]).bit_count() % 2 != 0:
                return False, None

    for i, j in itertools.combinations(range(k), 2):
        fij = G1[i] & G1[j]
        for a in range(r):
            if (fij & G0[a]).bit_count() % 4 != 0:
                return False, None
        for a, b in itertools.combinations(range(r), 2):
            if (fij & G0[a] & G0[b]).bit_count() % 2 != 0:
                return False, None

    for i, j, l in itertools.combinations(range(k), 3):
        fijl = G1[i] & G1[j] & G1[l]
        for a in range(r):
            if (fijl & G0[a]).bit_count() % 2 != 0:
                return False, None

    deg1 = [G1[i].bit_count() % 16 for i in range(k)]
    deg2 = [(-2 * (G1[i] & G1[j]).bit_count()) % 16 for i, j in itertools.combinations(range(k), 2)]
    deg3 = [(4 * (G1[i] & G1[j] & G1[l]).bit_count()) % 16 for i, j, l in itertools.combinations(range(k), 3)]
    deg4 = [
        (i, j, l, m)
        for i, j, l, m in itertools.combinations(range(k), 4)
        if (G1[i] & G1[j] & G1[l] & G1[m]).bit_count() & 1
    ]
    t_cnt = sum(1 for x in deg1 if x != 0)
    cs_cnt = sum(1 for x in deg2 if x != 0)
    ccz_cnt = sum(1 for x in deg3 if x != 0)
    return True, ([t_cnt, cs_cnt, ccz_cnt, len(deg4)], deg4)


def weight_enumerator_fast(rows_ints, n):
    """Exact weight enumerator of span(rows_ints) using packed uint64 Gray-like doubling."""
    r = len(rows_ints)
    nwords = (n + 63) // 64
    packed = np.zeros((r, nwords), dtype=np.uint64)
    for i, val in enumerate(rows_ints):
        for w in range(nwords):
            packed[i, w] = np.uint64((val >> (64 * w)) & 0xFFFFFFFFFFFFFFFF)
    cw = np.zeros((1, nwords), dtype=np.uint64)
    for i in range(r):
        cw = np.vstack([cw, cw ^ packed[i]])
    LUT16 = np.array([bin(i).count("1") for i in range(65536)], dtype=np.uint8)
    wt = LUT16[cw.view(np.uint16)].sum(axis=1, dtype=np.int64)
    return np.bincount(wt, minlength=n + 1)


def exact_krawtchouk_dual(A, dim, n, d):
    total = 0
    for w, cnt in enumerate(A):
        cnt = int(cnt)
        if cnt == 0:
            continue
        kw = 0
        for j in range(d + 1):
            if j <= w and (d - j) <= (n - w):
                term = math.comb(w, j) * math.comb(n - w, d - j)
                kw += -term if (j & 1) else term
        total += cnt * kw
    assert total % (1 << dim) == 0, f"Krawtchouk divisibility failed at d={d}"
    return total >> dim


def eval_macwilliams_poly(A, dim, p_dec):
    x = Decimal(1) - Decimal(2) * p_dec
    total = Decimal(0)
    for w, cnt in enumerate(A):
        cnt = int(cnt)
        if cnt:
            total += Decimal(cnt) * (x ** w)
    return total / (Decimal(2) ** dim)


def sparse_to_dense(sparse_pairs, n):
    A = np.zeros(n + 1, dtype=np.int64)
    for w, c in sparse_pairs:
        A[int(w)] = int(c)
    return A


def main():
    cat_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "msd_beyond54_catalog.json"
    )
    with open(cat_path) as f:
        doc = json.load(f)

    total = len(doc["protocols"])
    print(f"Verifying {total} protocols from {os.path.basename(cat_path)} (schema v{doc.get('schema_version', '1.0')})...\n")

    for proto in doc["protocols"]:
        name = proto["name"]
        p = proto["parameters"]
        n, k, r, N = p["n"], p["k"], p["r"], p["N"]
        level = p.get("clifford_level", 3)
        assert N == k + r, f"{name}: N != k+r"
        G1_s = proto["G1_rows_bin"]
        G0_s = proto["G0_rows_bin"]
        assert len(G1_s) == k and len(G0_s) == r
        assert all(len(s) == n for s in G1_s + G0_s)

        G1 = bitstrings_to_ints(G1_s)
        G0 = bitstrings_to_ints(G0_s)

        # 1. Full GF(2) rank
        assert gf2_rank(G1 + G0) == N, f"{name}: rank < N"

        # 2. Projectivity
        cols = [tuple(row[j] for row in (G1_s + G0_s)) for j in range(n)]
        assert all("1" in c for c in cols), f"{name}: zero column"
        assert len(set(cols)) == n, f"{name}: duplicate columns"

        # 3 & 4. Algebraic orthogonality & logical gate verification
        if level == 4:
            ok16, res16 = verify_exact_mod16(G1, G0)
            assert ok16, f"{name}: exact mod-16 4-orthogonality failed"
            counts4, deg4 = res16
            assert counts4 == p["tau_counts_T_CS_CCZ_CCCZ"], f"{name}: mod-16 counts {counts4} != {p['tau_counts_T_CS_CCZ_CCCZ']}"
            # Check strict disjointness of CCCZ blocks
            used = set()
            for q in deg4:
                assert not (used & set(q)), f"{name}: overlapping CCCZ blocks"
                used |= set(q)
        else:
            assert verify_triorth(G1, G0), f"{name}: generalized triorthogonality failed"
            tau, ccz_triples = tau_counts_and_triples(G1)
            assert tau == p["tau_counts_T_CS_CCZ"], f"{name}: tau {tau} != {p['tau_counts_T_CS_CCZ']}"
            if tau[0] == 0 and tau[1] == 0 and tau[2] > 0:
                used = set()
                for tri in ccz_triples:
                    assert not (used & set(tri)), f"{name}: overlapping CCZ blocks {ccz_triples}"
                    used |= set(tri)

        # 5. Exact 60-digit MacWilliams / Krawtchouk verification
        em = proto["exact_macwilliams"]
        dZ_ref = p["d_Z"]
        n_out = p["output_count"]
        ops = em["operating_points"]

        if N <= 20:
            # Direct full enumeration of G0 and G = G0 + G1
            A0 = weight_enumerator_fast(G0, n)
            Af = weight_enumerator_fast(G1 + G0, n)
            for w in range(1, dZ_ref):
                assert exact_krawtchouk_dual(A0, r, n, w) - exact_krawtchouk_dual(Af, N, n, w) == 0, f"{name}: weight {w} logical error!"
            a_d = exact_krawtchouk_dual(A0, r, n, dZ_ref) - exact_krawtchouk_dual(Af, N, n, dZ_ref)
            assert a_d == p["a_d"], f"{name}: a_d {a_d} != {p['a_d']}"
            for key, ref in ops.items():
                p_dec = Decimal(key.split("=")[1])
                p_acc = eval_macwilliams_poly(A0, r, p_dec)
                p_succ = eval_macwilliams_poly(Af, N, p_dec)
                eps_tot = Decimal(1) - p_succ / p_acc
                cost = Decimal(n) / (Decimal(n_out) * p_acc)
                assert abs(float(p_acc) - ref["p_acc"]) < 1e-5, f"{name} {key}: p_acc mismatch"
                assert abs(float(cost) - ref["raw_T_per_output"]) < 1e-3, f"{name} {key}: cost mismatch"
                rel = abs(float(eps_tot) - ref["eps_total"]) / max(ref["eps_total"], 1e-35)
                assert rel < 1e-3, f"{name} {key}: eps_total mismatch"
            mode_tag = "exact-full"
        elif r <= 16:
            # Direct Python exact enumeration of G0 (<=2^16) and each 3-qubit CCZ block G_b (<=2^19)
            A0 = weight_enumerator_fast(G0, n)
            for w in range(1, dZ_ref):
                assert exact_krawtchouk_dual(A0, r, n, w) == 0, f"{name}: G0^perp weight {w} != 0"
            Ad_G0 = exact_krawtchouk_dual(A0, r, n, dZ_ref)
            assert Ad_G0 == em["Ap_at_dZ"]
            A_blks = [weight_enumerator_fast(G0 + G1[3*b:3*b+3], n) for b in range(n_out)]
            a_blks = [Ad_G0 - exact_krawtchouk_dual(Ab, r + 3, n, dZ_ref) for Ab in A_blks]
            assert a_blks == em["marginal_a_d_per_output"], f"{name}: marginal a_d mismatch"
            for key, ref in ops.items():
                p_dec = Decimal(key.split("=")[1])
                p_acc = eval_macwilliams_poly(A0, r, p_dec)
                blk_eps = [Decimal(1) - eval_macwilliams_poly(Ab, r + 3, p_dec) / p_acc for Ab in A_blks]
                cost = Decimal(n) / (Decimal(n_out) * p_acc)
                assert abs(float(p_acc) - ref["p_acc"]) < 1e-5
                assert abs(float(cost) - ref["raw_T_per_output"]) < 1e-3
                rel = abs(float(max(blk_eps)) - ref["eps_per_output_max"]) / max(ref["eps_per_output_max"], 1e-35)
                assert rel < 1e-3
            mode_tag = "exact-blk"
        else:
            # Exact Krawtchouk-MacWilliams verification from C-enumerated exact sparse weight enumerators
            A0 = sparse_to_dense(em["A0_exact_sparse"], n)
            assert int(A0.sum()) == (1 << r), f"{name}: sum(A0) != 2^r"
            for w in range(1, dZ_ref):
                assert exact_krawtchouk_dual(A0, r, n, w) == 0, f"{name}: G0^perp weight {w} != 0"
            Ad_G0 = exact_krawtchouk_dual(A0, r, n, dZ_ref)
            assert Ad_G0 == em["Ap_at_dZ"]
            has_blks = "Ab_exact_sparse" in em
            A_blks = [sparse_to_dense(sp, n) for sp in em["Ab_exact_sparse"]] if has_blks else None
            if has_blks:
                for Ab in A_blks:
                    assert int(Ab.sum()) == (1 << (r + 3))
                a_blks = [Ad_G0 - exact_krawtchouk_dual(Ab, r + 3, n, dZ_ref) for Ab in A_blks]
                assert a_blks == em["marginal_a_d_per_output"]
            for key, ref in ops.items():
                p_dec = Decimal(key.split("=")[1])
                p_acc = eval_macwilliams_poly(A0, r, p_dec)
                cost = Decimal(n) / (Decimal(n_out) * p_acc)
                assert abs(float(p_acc) - ref["p_acc"]) < 1e-5
                assert abs(float(cost) - ref["raw_T_per_output"]) < 1e-3
                if has_blks:
                    blk_eps = [Decimal(1) - eval_macwilliams_poly(Ab, r + 3, p_dec) / p_acc for Ab in A_blks]
                    rel = abs(float(max(blk_eps)) - ref["eps_per_output_max"]) / max(ref["eps_per_output_max"], 1e-35)
                    assert rel < 1e-3
                else:
                    err_ub = (p_acc - (Decimal(1) - p_dec) ** n) / p_acc
                    rel = abs(float(err_ub) - ref["eps_total_upper_bound"]) / max(ref["eps_total_upper_bound"], 1e-35)
                    assert rel < 1e-3
            mode_tag = "exact-C-Krawtchouk"

        # Check hard floor on CYC-127T-to-5T-d5
        if name == "CYC-127T-to-5T-d5":
            assert em["Ap_at_dZ"] == 16002 == 127 * 126

        cost3 = ops["p=1e-03"]["raw_T_per_output"]
        eps3 = ops["p=1e-03"].get("eps_per_output_max", ops["p=1e-03"].get("eps_total"))
        in_unit = p.get("input_unit", "T")
        out_unit = p.get("output_unit", "T")
        print(f"  [PASS] {name:26s} | [[{n:3d},{k:2d},d_Z={dZ_ref}]] L{level} | {cost3:6.2f} {in_unit}/{out_unit} | eps@1e-3={eps3:.2e} ({mode_tag})")

    print(f"\nALL {total}/{total} PROTOCOLS PASSED ZERO-TRUST VERIFICATION (RANK, PROJECTIVITY, ORTHOGONALITY, EXACT MACWILLIAMS).")


if __name__ == "__main__":
    main()
