"""Exact Clifford diagonalizer for commuting Pauli cliques with OpenQASM 3.0 gate emission."""

import numpy as np

def pauli_commute(p1, p2):
    return (sum(1 for a, b in zip(p1, p2) if a != 'I' and b != 'I' and a != b) % 2) == 0

def _apply_clifford_to_paulis(paulis, signs, gate, q1, q2=None):
    tbl = {
        ('I','I'):('I','I',1), ('I','X'):('I','X',1), ('I','Y'):('Z','Y',1), ('I','Z'):('Z','Z',1),
        ('X','I'):('X','X',1), ('X','X'):('X','I',1), ('X','Y'):('Y','Z',1), ('X','Z'):('Y','Y',-1),
        ('Y','I'):('Y','X',1), ('Y','X'):('Y','I',1), ('Y','Y'):('X','Z',-1),('Y','Z'):('X','Y',1),
        ('Z','I'):('Z','I',1), ('Z','X'):('Z','X',1), ('Z','Y'):('I','Y',1), ('Z','Z'):('I','Z',1),
    }
    new_p, new_s = [], []
    for p, s in zip(paulis, signs):
        lst = list(p)
        if gate == 'h':
            c = lst[q1]
            if c == 'X': lst[q1] = 'Z'
            elif c == 'Z': lst[q1] = 'X'
            elif c == 'Y': s = -s
        elif gate == 'sdg':
            c = lst[q1]
            if c == 'X': lst[q1] = 'Y'; s = -s
            elif c == 'Y': lst[q1] = 'X'
        elif gate == 's':
            c = lst[q1]
            if c == 'X': lst[q1] = 'Y'
            elif c == 'Y': lst[q1] = 'X'; s = -s
        elif gate == 'cx':
            n1, n2, ph = tbl[(lst[q1], lst[q2])]
            lst[q1], lst[q2] = n1, n2; s *= ph
        new_p.append(''.join(lst)); new_s.append(s)
    return new_p, new_s

def diagonalize_clique_clifford(pauli_list):
    n = len(pauli_list[0])
    cur_p = list(pauli_list); cur_s = [1] * len(pauli_list); gates = []
    def emit(g, q1, q2=None):
        nonlocal cur_p, cur_s
        gates.append((g, q1, q2))
        cur_p, cur_s = _apply_clifford_to_paulis(cur_p, cur_s, g, q1, q2)
    while True:
        row = next((r for r, p in enumerate(cur_p) if any(c in ('X', 'Y') for c in p)), None)
        if row is None: break
        xy_qs = [q for q, c in enumerate(cur_p[row]) if c in ('X', 'Y')]
        for q in xy_qs:
            if cur_p[row][q] == 'Y': emit('sdg', q)
        q0 = xy_qs[0]
        for q in xy_qs[1:]: emit('cx', q0, q)
        emit('h', q0)
    A = np.zeros((len(pauli_list), n), dtype=np.uint8)
    for r, p in enumerate(cur_p):
        for q, c in enumerate(p):
            if c == 'Z': A[r, q] = 1
    return gates, A, cur_s

def invert_clifford_gates(gates):
    inv = []
    for g, q1, q2 in reversed(gates):
        if g == 's': inv.append(('sdg', q1, None))
        elif g == 'sdg': inv.append(('s', q1, None))
        else: inv.append((g, q1, q2))
    return inv

def emit_clifford_qasm3(gates):
    ops = []
    for g, q1, q2 in gates:
        if g == 'cx': ops.append(f"cx q[{q1}], q[{q2}];")
        else: ops.append(f"{g} q[{q1}];")
    return ops
