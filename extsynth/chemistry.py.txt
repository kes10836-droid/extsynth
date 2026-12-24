"""
Exact ab-initio STO-3G RHF integral calculator (Hehre, Stewart, Pople 1969),
fast bitmask Jordan-Wigner mapper, and external JSON/Pauli-list loader.
"""

import json
import math
from collections import defaultdict
import numpy as np
from scipy.special import erf
from scipy.linalg import eigh

BOHR_PER_ANG = 1.8897261246257702

_STO3G_1S_UNIT = [(2.227660584, 0.1543289673), (0.4057711562, 0.5353281423), (0.1098175104, 0.4446345422)]
_STO3G_2S_UNIT = [(0.9942027295, -0.09996722919), (0.2310309583, 0.3995128261), (0.07513855999, 0.7001154689)]
_STO3G_2P_UNIT = [(0.9942027295, 0.1559162750), (0.2310309583, 0.6076837186), (0.07513855999, 0.3919573931)]

_STO3G_ZETA = {
    'H':  (1.24, None),
    'Li': (2.69, 0.80),
    'Be': (3.68, 1.15),
    'C':  (5.67, 1.72),
    'N':  (6.67, 1.95),
    'O':  (7.66, 2.25),
}

_H2O_HALF = math.radians(104.5 / 2.0)

PRESET_MOLECULES = {
    "h2": {
        "name": "H2 (STO-3G, R=0.735 A)",
        "atoms": [('H', 1, [0.0, 0.0, 0.0]), ('H', 1, [0.0, 0.0, 0.735])],
        "n_elec": 2,
    },
    "lih": {
        "name": "LiH (STO-3G, R=1.595 A)",
        "atoms": [('Li', 3, [0.0, 0.0, 0.0]), ('H', 1, [0.0, 0.0, 1.595])],
        "n_elec": 4,
    },
    "beh2": {
        "name": "BeH2 (STO-3G, linear R=1.326 A)",
        "atoms": [('Be', 4, [0.0, 0.0, 0.0]), ('H', 1, [0.0, 0.0, 1.326]), ('H', 1, [0.0, 0.0, -1.326])],
        "n_elec": 6,
    },
    "h2o": {
        "name": "H2O (STO-3G, R=0.957 A, 104.5 deg)",
        "atoms": [
            ('O', 8, [0.0, 0.0, 0.0]),
            ('H', 1, [0.0, 0.957 * math.sin(_H2O_HALF), 0.957 * math.cos(_H2O_HALF)]),
            ('H', 1, [0.0, -0.957 * math.sin(_H2O_HALF), 0.957 * math.cos(_H2O_HALF)]),
        ],
        "n_elec": 10,
    },
}

def _get_sto3g_atom_basis(sym):
    z1s, z2sp = _STO3G_ZETA[sym]
    orbs = [('1s', [(a * z1s * z1s, c) for a, c in _STO3G_1S_UNIT])]
    if z2sp is not None:
        z2 = z2sp * z2sp
        orbs.append(('2s',  [(a * z2, c) for a, c in _STO3G_2S_UNIT]))
        orbs.append(('2px', [(a * z2, c) for a, c in _STO3G_2P_UNIT]))
        orbs.append(('2py', [(a * z2, c) for a, c in _STO3G_2P_UNIT]))
        orbs.append(('2pz', [(a * z2, c) for a, c in _STO3G_2P_UNIT]))
    return orbs

def _dfact(n):
    r = 1
    for k in range(n, 0, -2): r *= k
    return r

def _norm_prim(alpha, lmn):
    lx, ly, lz = lmn; L = lx + ly + lz
    return ((2*alpha/np.pi)**0.75) * np.sqrt((4*alpha)**L / (_dfact(2*lx-1)*_dfact(2*ly-1)*_dfact(2*lz-1)))

def _boys(m, T):
    if T < 1e-10: return 1.0/(2*m+1) - T/(2*m+3) + T*T/(2*(2*m+5))
    if m == 0: return 0.5*np.sqrt(np.pi/T)*erf(np.sqrt(T))
    if T > 1.0:
        val = 0.5*np.sqrt(np.pi/T)*erf(np.sqrt(T)); eT = np.exp(-T)
        for k in range(m): val = ((2*k+1)*val - eT)/(2*T)
        return val
    val = 0.0; term = 1.0
    for k in range(35):
        val += term/(2*m+2*k+1); term *= -T/(k+1)
        if abs(term) < 1e-16: break
    return val

def _ov1d(la, lb, xpa, xpb, p):
    res = 0.0
    for i in range(la+1):
        for j in range(lb+1):
            if (i+j) % 2 == 0:
                res += math.comb(la,i)*math.comb(lb,j)*(xpa**(la-i))*(xpb**(lb-j))*_dfact(i+j-1)/((2*p)**((i+j)/2))
    return res * np.sqrt(np.pi/p)

def _ov_prim(a, A, la, b, B, lb):
    p = a+b; P = (a*A+b*B)/p
    return np.exp(-a*b/p*np.dot(A-B,A-B))*_ov1d(la[0],lb[0],P[0]-A[0],P[0]-B[0],p)*_ov1d(la[1],lb[1],P[1]-A[1],P[1]-B[1],p)*_ov1d(la[2],lb[2],P[2]-A[2],P[2]-B[2],p)

def _kin_prim(a, A, la, b, B, lb):
    t = b*(2*sum(lb)+3)*_ov_prim(a,A,la,b,B,lb)
    for ax in range(3):
        lp = list(lb); lp[ax] += 2
        t -= 2*b*b*_ov_prim(a,A,la,b,B,tuple(lp))
        if lb[ax] >= 2:
            lm = list(lb); lm[ax] -= 2
            t -= 0.5*lb[ax]*(lb[ax]-1)*_ov_prim(a,A,la,b,B,tuple(lm))
    return t

def _E_coeff(i, j, t, Qx, a, b):
    p = a+b; q = a*b/p
    if t < 0 or t > i+j: return 0.0
    if i == 0 and j == 0 and t == 0: return np.exp(-q*Qx*Qx)
    if j == 0:
        return (1/(2*p))*_E_coeff(i-1,0,t-1,Qx,a,b) - (q*Qx/a)*_E_coeff(i-1,0,t,Qx,a,b) + (t+1)*_E_coeff(i-1,0,t+1,Qx,a,b)
    return (1/(2*p))*_E_coeff(i,j-1,t-1,Qx,a,b) + (q*Qx/b)*_E_coeff(i,j-1,t,Qx,a,b) + (t+1)*_E_coeff(i,j-1,t+1,Qx,a,b)

def _R_herm(t, u, v, n, p, PCx, PCy, PCz):
    T = p*(PCx*PCx + PCy*PCy + PCz*PCz)
    if t == 0 and u == 0 and v == 0: return ((-2*p)**n)*_boys(n, T)
    if t > 0:
        val = PCx*_R_herm(t-1,u,v,n+1,p,PCx,PCy,PCz)
        if t > 1: val += (t-1)*_R_herm(t-2,u,v,n+1,p,PCx,PCy,PCz)
        return val
    if u > 0:
        val = PCy*_R_herm(0,u-1,v,n+1,p,PCx,PCy,PCz)
        if u > 1: val += (u-1)*_R_herm(0,u-2,v,n+1,p,PCx,PCy,PCz)
        return val
    val = PCz*_R_herm(0,0,v-1,n+1,p,PCx,PCy,PCz)
    if v > 1: val += (v-1)*_R_herm(0,0,v-2,n+1,p,PCx,PCy,PCz)
    return val

def _nuc_prim(a, A, la, b, B, lb, C):
    p = a+b; P = (a*A+b*B)/p; PC = P-C; val = 0.0
    for t in range(la[0]+lb[0]+1):
        Ex = _E_coeff(la[0],lb[0],t,A[0]-B[0],a,b)
        if abs(Ex) < 1e-15: continue
        for u in range(la[1]+lb[1]+1):
            Ey = _E_coeff(la[1],lb[1],u,A[1]-B[1],a,b)
            if abs(Ey) < 1e-15: continue
            for v in range(la[2]+lb[2]+1):
                Ez = _E_coeff(la[2],lb[2],v,A[2]-B[2],a,b)
                if abs(Ez) < 1e-15: continue
                val += Ex*Ey*Ez*_R_herm(t,u,v,0,p,PC[0],PC[1],PC[2])
    return (2*np.pi/p)*val

def _eri_prim(a, A, la, b, B, lb, c, C, lc, d, D, ld):
    p = a+b; q = c+d; P = (a*A+b*B)/p; Q = (c*C+d*D)/q
    al = p*q/(p+q); PQ = P-Q
    Ex1 = [_E_coeff(la[0],lb[0],t,A[0]-B[0],a,b) for t in range(la[0]+lb[0]+1)]
    Ey1 = [_E_coeff(la[1],lb[1],u,A[1]-B[1],a,b) for u in range(la[1]+lb[1]+1)]
    Ez1 = [_E_coeff(la[2],lb[2],v,A[2]-B[2],a,b) for v in range(la[2]+lb[2]+1)]
    Ex2 = [_E_coeff(lc[0],ld[0],t,C[0]-D[0],c,d) for t in range(lc[0]+ld[0]+1)]
    Ey2 = [_E_coeff(lc[1],ld[1],u,C[1]-D[1],c,d) for u in range(lc[1]+ld[1]+1)]
    Ez2 = [_E_coeff(lc[2],ld[2],v,C[2]-D[2],c,d) for v in range(lc[2]+ld[2]+1)]
    val = 0.0
    for t, ex1 in enumerate(Ex1):
        if abs(ex1) < 1e-15: continue
        for u, ey1 in enumerate(Ey1):
            if abs(ey1) < 1e-15: continue
            for v, ez1 in enumerate(Ez1):
                if abs(ez1) < 1e-15: continue
                c1 = ex1*ey1*ez1
                for tau, ex2 in enumerate(Ex2):
                    if abs(ex2) < 1e-15: continue
                    for nu, ey2 in enumerate(Ey2):
                        if abs(ey2) < 1e-15: continue
                        for phi, ez2 in enumerate(Ez2):
                            if abs(ez2) < 1e-15: continue
                            sgn = -1.0 if ((tau+nu+phi) % 2 == 1) else 1.0
                            val += c1*ex2*ey2*ez2*sgn*_R_herm(t+tau,u+nu,v+phi,0,al,PQ[0],PQ[1],PQ[2])
    return 2*(np.pi**2.5)/(p*q*np.sqrt(p+q))*val

def compute_sto3g_rhf(atoms, n_elec):
    basis = []
    lmn_map = {'1s': (0,0,0), '2s': (0,0,0), '2px': (1,0,0), '2py': (0,1,0), '2pz': (0,0,1)}
    abohr = [(sym, Z, np.array(pos, dtype=float)*BOHR_PER_ANG) for sym, Z, pos in atoms]
    for sym, Z, pos in abohr:
        for oname, prims in _get_sto3g_atom_basis(sym):
            lmn = lmn_map[oname]
            basis.append((pos, lmn, [(a, c*_norm_prim(a, lmn)) for a, c in prims]))
    nb = len(basis)
    S = np.zeros((nb, nb)); T = np.zeros((nb, nb)); V = np.zeros((nb, nb))
    for i in range(nb):
        Ai, li, pi = basis[i]
        for j in range(i, nb):
            Aj, lj, pj = basis[j]
            s = t = v = 0.0
            for a, ca in pi:
                for b, cb in pj:
                    w = ca*cb
                    s += w*_ov_prim(a,Ai,li,b,Aj,lj)
                    t += w*_kin_prim(a,Ai,li,b,Aj,lj)
                    for _, Z, C in abohr: v -= w*Z*_nuc_prim(a,Ai,li,b,Aj,lj,C)
            S[i,j]=S[j,i]=s; T[i,j]=T[j,i]=t; V[i,j]=V[j,i]=v
    Hcore = T + V
    ERI = np.zeros((nb, nb, nb, nb))
    for i in range(nb):
        Ai, li, pi = basis[i]
        for j in range(i, nb):
            Aj, lj, pj = basis[j]; ij = i*(i+1)//2 + j
            for k in range(nb):
                Ak, lk, pk = basis[k]
                for l in range(k, nb):
                    kl = k*(k+1)//2 + l
                    if kl < ij: continue
                    Al, ll, pl = basis[l]; val = 0.0
                    for a, ca in pi:
                        for b, cb in pj:
                            wab = ca*cb
                            for c, cc in pk:
                                for d, cd in pl:
                                    val += wab*cc*cd*_eri_prim(a,Ai,li,b,Aj,lj,c,Ak,lk,d,Al,ll)
                    for p1,p2,p3,p4 in [(i,j,k,l),(j,i,k,l),(i,j,l,k),(j,i,l,k),(k,l,i,j),(l,k,i,j),(k,l,j,i),(l,k,j,i)]:
                        ERI[p1,p2,p3,p4] = val
    E_nuc = sum(abohr[i][1]*abohr[j][1]/np.linalg.norm(abohr[i][2]-abohr[j][2])
                for i in range(len(abohr)) for j in range(i+1, len(abohr)))
    evals, evecs = eigh(S)
    X = evecs @ np.diag(evals**-0.5) @ evecs.T
    D = np.zeros((nb, nb)); n_occ = n_elec // 2
    for _ in range(80):
        J = np.einsum('ijkl,kl->ij', ERI, D)
        K = np.einsum('ikjl,kl->ij', ERI, D)
        F = Hcore + 2*J - K
        _, Cp = eigh(X.T @ F @ X)
        C = X @ Cp
        D_new = C[:, :n_occ] @ C[:, :n_occ].T
        if np.linalg.norm(D_new - D) < 1e-11: D = D_new; break
        D = D_new
    E_hf = E_nuc + np.sum(D * (Hcore + F))
    h_mo = C.T @ Hcore @ C
    g_mo = np.einsum('ip,jq,kr,ls,ijkl->pqrs', C, C, C, C, ERI, optimize=True)
    return E_nuc, E_hf, h_mo, g_mo

def _pmul_bitmask(x1, z1, x2, z2):
    pos = ((x1 & ~z1 & x2 & z2) | (x1 & z1 & ~x2 & z2) | (~x1 & z1 & x2 & ~z2)).bit_count()
    neg = ((x1 & z1 & x2 & ~z2) | (~x1 & z1 & x2 & z2) | (x1 & ~z1 & ~x2 & z2)).bit_count()
    return x1 ^ x2, z1 ^ z2, (1, 1j, -1, -1j)[(pos - neg) & 3]

def _mul_bm_dict(d1, d2):
    out = defaultdict(complex)
    for (x1, z1), c1 in d1.items():
        for (x2, z2), c2 in d2.items():
            x, z, ph = _pmul_bitmask(x1, z1, x2, z2)
            out[(x, z)] += c1 * c2 * ph
    return {k: v for k, v in out.items() if abs(v) > 1e-12}

def _bm_to_str(x, z, n):
    return ''.join(('I', 'Z', 'X', 'Y')[(((x >> q) & 1) << 1) | ((z >> q) & 1)] for q in range(n))

def build_jw_hamiltonian(E_nuc, h_mo, g_mo, thresh=1e-8):
    nb = h_mo.shape[0]; n = 2 * nb
    H = defaultdict(complex); H[(0, 0)] += E_nuc
    adag = [{(1 << i, (1 << i) - 1): 0.5, (1 << i, ((1 << i) - 1) | (1 << i)): -0.5j} for i in range(n)]
    aann = [{(1 << i, (1 << i) - 1): 0.5, (1 << i, ((1 << i) - 1) | (1 << i)): +0.5j} for i in range(n)]
    dd = {}; aa = {}
    for i in range(n):
        for j in range(n):
            if i != j:
                dd[(i, j)] = _mul_bm_dict(adag[i], adag[j])
                aa[(i, j)] = _mul_bm_dict(aann[i], aann[j])
    for p in range(nb):
        for q in range(nb):
            if abs(h_mo[p, q]) < thresh: continue
            for s in (0, 1):
                for k, v in _mul_bm_dict(adag[2*p+s], aann[2*q+s]).items():
                    H[k] += h_mo[p, q] * v
    for p in range(nb):
        for q in range(nb):
            for r in range(nb):
                for s in range(nb):
                    val = 0.5 * g_mo[p, q, r, s]
                    if abs(val) < thresh: continue
                    for sig in (0, 1):
                        for tau in (0, 1):
                            i1, i2, i3, i4 = 2*p+sig, 2*r+tau, 2*s+tau, 2*q+sig
                            if i1 == i2 or i3 == i4: continue
                            for k, v in _mul_bm_dict(dd[(i1, i2)], aa[(i3, i4)]).items():
                                H[k] += val * v
    return {_bm_to_str(x, z, n): float(v.real) for (x, z), v in H.items() if abs(v.real) > thresh}

def jw_double_excitation_paulis(n, p, q, r, s):
    """Return Pauli strings (dict -> real coeff) of a^dag_p a^dag_q a_r a_s + h.c. in JW."""
    adag = [{(1 << i, (1 << i) - 1): 0.5, (1 << i, ((1 << i) - 1) | (1 << i)): -0.5j} for i in range(n)]
    aann = [{(1 << i, (1 << i) - 1): 0.5, (1 << i, ((1 << i) - 1) | (1 << i)): +0.5j} for i in range(n)]
    t1 = _mul_bm_dict(_mul_bm_dict(adag[p], adag[q]), _mul_bm_dict(aann[r], aann[s]))
    t2 = _mul_bm_dict(_mul_bm_dict(adag[s], adag[r]), _mul_bm_dict(aann[q], aann[p]))
    out = defaultdict(complex)
    for k, v in t1.items(): out[k] += v
    for k, v in t2.items(): out[k] += v
    return {_bm_to_str(x, z, n): float(v.real) for (x, z), v in out.items() if abs(v.real) > 1e-12}

def get_preset_hamiltonian(key):
    spec = PRESET_MOLECULES[key.lower()]
    E_nuc, E_hf, h_mo, g_mo = compute_sto3g_rhf(spec["atoms"], spec["n_elec"])
    H = build_jw_hamiltonian(E_nuc, h_mo, g_mo)
    return {"name": spec["name"], "E_hf": float(E_hf), "n_qubits": 2 * h_mo.shape[0], "hamiltonian": H}

def load_hamiltonian_json(path):
    """
    Load external qubit Hamiltonian from JSON:
      Format 1: {"hamiltonian": {"XXYY": 0.181, "ZZII": -0.39, ...}, "name": "..."}
      Format 2: {"XXYY": 0.181, "ZZII": -0.39, ...}
      Format 3: [["XXYY", 0.181], ["ZZII", -0.39], ...] (Qiskit SparsePauliOp.to_list() style)
    """
    with open(path, "r") as f:
        data = json.load(f)
    if isinstance(data, list):
        H = {str(p): float(c) for p, c in data}
        name = path
    elif isinstance(data, dict) and "hamiltonian" in data:
        H = {str(p): float(c) for p, c in data["hamiltonian"].items()}
        name = str(data.get("name", path))
    elif isinstance(data, dict):
        H = {str(p): float(c) for p, c in data.items()}
        name = path
    else:
        raise ValueError("Unsupported JSON Hamiltonian format")
    n_qubits = len(next(iter(H.keys())))
    return {"name": name, "n_qubits": n_qubits, "hamiltonian": H}

def save_hamiltonian_json(path, H, name="Custom Hamiltonian"):
    with open(path, "w") as f:
        json.dump({"name": name, "n_qubits": len(next(iter(H.keys()))), "hamiltonian": H}, f, indent=2)
