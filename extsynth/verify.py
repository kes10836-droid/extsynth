"""Built-in OpenQASM 3.0 statevector unitary verifier and mod-8 Clifford equivalence verifier."""

import numpy as np
from scipy.linalg import expm

def simulate_qasm3_unitary(qasm_ops, n_sys, n_anc):
    n_tot = n_sys + n_anc
    dim_sys = 1 << n_sys; dim_tot = 1 << n_tot
    psi = np.zeros((dim_sys, dim_tot), dtype=np.complex128)
    for x in range(dim_sys): psi[x, x] = 1.0
    def qidx(tok):
        tok = tok.strip().rstrip(';')
        if tok.startswith('q['): return int(tok[2:-1])
        if tok.startswith('anc['): return n_sys + int(tok[4:-1])
        raise ValueError(f"Unknown qubit: {tok}")
    H_mat = np.array([[1, 1], [1, -1]], dtype=np.complex128) / np.sqrt(2)
    for line in qasm_ops:
        line = line.split('//', 1)[0].strip()
        if not line or line.startswith(('OPENQASM', 'include', 'qubit')): continue
        parts = line.rstrip(';').split(None, 1)
        g = parts[0]; args = [a.strip() for a in parts[1].split(',')]
        if g == 'x':
            q = qidx(args[0])
            psi = psi.reshape(dim_sys, -1, 2, 1 << q)[:, :, [1, 0], :].reshape(dim_sys, dim_tot)
        elif g == 'h':
            q = qidx(args[0])
            psi = np.einsum('ab,sibj->siaj', H_mat, psi.reshape(dim_sys, -1, 2, 1 << q)).reshape(dim_sys, dim_tot)
        elif g == 'z':
            q = qidx(args[0])
            v = psi.reshape(dim_sys, -1, 2, 1 << q); v[:, :, 1, :] *= -1.0; psi = v.reshape(dim_sys, dim_tot)
        elif g == 's':
            q = qidx(args[0])
            v = psi.reshape(dim_sys, -1, 2, 1 << q); v[:, :, 1, :] *= 1j; psi = v.reshape(dim_sys, dim_tot)
        elif g == 'sdg':
            q = qidx(args[0])
            v = psi.reshape(dim_sys, -1, 2, 1 << q); v[:, :, 1, :] *= -1j; psi = v.reshape(dim_sys, dim_tot)
        elif g == 't':
            q = qidx(args[0])
            v = psi.reshape(dim_sys, -1, 2, 1 << q); v[:, :, 1, :] *= np.exp(0.25j * np.pi); psi = v.reshape(dim_sys, dim_tot)
        elif g.startswith('rz('):
            ang = float(g[3:-1]); q = qidx(args[0])
            v = psi.reshape(dim_sys, -1, 2, 1 << q)
            v[:, :, 0, :] *= np.exp(-0.5j * ang); v[:, :, 1, :] *= np.exp(+0.5j * ang)
            psi = v.reshape(dim_sys, dim_tot)
        elif g == 'cx':
            c, t = qidx(args[0]), qidx(args[1])
            idx = np.arange(dim_tot); msk = ((idx >> c) & 1) == 1
            psi[:, idx[msk]] = psi[:, idx[msk] ^ (1 << t)]
        elif g == 'cz':
            c, t = qidx(args[0]), qidx(args[1])
            idx = np.arange(dim_tot); msk = (((idx >> c) & 1) == 1) & (((idx >> t) & 1) == 1)
            psi[:, idx[msk]] *= -1.0
        elif g == 'cs':
            c, t = qidx(args[0]), qidx(args[1])
            idx = np.arange(dim_tot); msk = (((idx >> c) & 1) == 1) & (((idx >> t) & 1) == 1)
            psi[:, idx[msk]] *= 1j
        elif g == 'ccx':
            c1, c2, t = qidx(args[0]), qidx(args[1]), qidx(args[2])
            idx = np.arange(dim_tot); msk = (((idx >> c1) & 1) == 1) & (((idx >> c2) & 1) == 1)
            psi[:, idx[msk]] = psi[:, idx[msk] ^ (1 << t)]
        else:
            raise ValueError(f"Unsupported gate: {line}")
    if n_anc > 0:
        leak = float(np.max(np.abs(psi[:, dim_sys:])))
        assert leak < 1e-11, f"Ancilla uncomputation leakage: {leak}"
    return psi[:, :dim_sys].T

def exact_pauli_sum_unitary(pauli_list, coeffs, theta):
    pm = {'I': np.eye(2), 'X': np.array([[0,1],[1,0]]), 'Y': np.array([[0,-1j],[1j,0]]), 'Z': np.array([[1,0],[0,-1]])}
    H = np.zeros((1 << len(pauli_list[0]), 1 << len(pauli_list[0])), dtype=np.complex128)
    for p, c in zip(pauli_list, coeffs):
        M = pm[p[-1]]
        for ch in reversed(p[:-1]): M = np.kron(M, pm[ch])
        H += c * M
    return expm(-1j * theta * H)

def unitary_distance_up_to_phase(U1, U2):
    idx = np.unravel_index(np.argmax(np.abs(U1)), U1.shape)
    return float(np.max(np.abs(U1 * (U2[idx] / U1[idx]) - U2)))

def eval_phase_from_A(A, signs=None):
    R, d = A.shape
    X = ((np.arange(1 << d)[:, None] >> np.arange(d)[None, :]) & 1).astype(np.uint8)
    par = (X @ A.T) & 1
    if signs is None:
        return par.sum(axis=1) % 8
    w = np.array([1 if s >= 0 else 7 for s in signs], dtype=np.int64)
    return (par @ w) % 8

def is_clifford_phase(diff_mod8, d):
    f = diff_mod8.astype(np.int64).copy()
    for bit in range(d):
        step = 1 << bit
        for i in range(0, 1 << d, 2 * step):
            f[i + step : i + 2 * step] = (f[i + step : i + 2 * step] - f[i : i + step]) % 8
    for mask in range(1, 1 << d):
        w = mask.bit_count(); val = int(f[mask]) % 8
        if w == 1:
            if val % 2 != 0: return False
        elif w == 2:
            if val % 4 != 0: return False
        else:
            if val != 0: return False
    return True
