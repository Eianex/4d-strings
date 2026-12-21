# ruff: noqa  (scratch)
"""Full non-abelian gauge invariance of a monomial of weight states (beyond the Cartan test).

Multiplets = components joined by roots with the same twist and H-momentum. In every simple factor
each field of the term must be a singlet or a fundamental / antifundamental weight of an SU(n)
(true for every field of A5^4D4 #23 that enters the terms checked here; otherwise ValueError).
A term passes if the bosonic symmetrisation (over fields in the same multiplet) of the product of
weight vectors has a non-zero projection on the invariant tensors. The invariants factorise over
the simple factors, so the projection is computed factor by factor and the norm of the symmetrised
sum through its Gram matrix."""
import itertools
import numpy as np


def multiplet_ids(cm):
    M = cm.M; idx = {}; n = 0
    for q in sorted(cm.fset):
        if q in idx: continue
        comp, st = {q}, [q]
        while st:
            p = st.pop()
            for r in M.roots:
                p2 = tuple(a + b for a, b in zip(p, r))
                if p2 in cm.fset and p2 not in comp and cm.twist[p2] == cm.twist[p] and cm.hmom[p2] == cm.hmom[p]:
                    comp.add(p2); st.append(p2)
        for p in comp: idx[p] = n
        n += 1
    return idx


def _sl_gens(n):
    gs = []
    for i in range(n):
        for j in range(n):
            if i != j:
                m = np.zeros((n, n)); m[i, j] = 1; gs.append(m)
    for i in range(n - 1):
        m = np.zeros((n, n)); m[i, i] = 1; m[i + 1, i + 1] = -1; gs.append(m)
    return gs


_CH = {}


def _state(cm, q, c):
    """(n, conj, index) of the weight q in the SU(n) factor with roots c; None if singlet."""
    M = cm.M
    if not any(M.ip(q, r) for r in c): return None
    key = tuple(c[0])
    if key not in _CH: _CH[key] = M.chain(c)
    ch = _CH[key]; n = len(ch) + 1
    lab = [int(M.ip(q, a)) for a in ch]
    for k in range(n):
        f = [(1 if i == k else 0) - (1 if i + 1 == k else 0) for i in range(n - 1)]
        if lab == f: return (n, False, k)
        if lab == [-x for x in f]: return (n, True, k)
    raise ValueError('not a fundamental weight: %s' % lab)


def _inv_proj(slots):
    dims = [s[0] for s in slots]; D = int(np.prod(dims))
    C = np.zeros((D, D)); n = dims[0]
    for g in _sl_gens(n):
        tot = np.zeros((D, D))
        for k, (nn, conj) in enumerate(slots):
            gk = -g.T if conj else g
            m = np.eye(1)
            for j in range(len(slots)):
                m = np.kron(m, gk if j == k else np.eye(dims[j]))
            tot = tot + m
        C = C + tot.T @ tot
    w, v = np.linalg.eigh(C)
    null = v[:, w < 1e-9]
    return null @ null.T


def invariant_component(cm, fields, facs, mid):
    """(non-zero symmetrised invariant component?, dim of invariants before symmetrisation)."""
    per = []
    for c in facs:
        st = [_state(cm, q, c) for q in fields]
        idx = [k for k, s in enumerate(st) if s is not None]
        if not idx: continue
        slots = [(st[k][0], st[k][1]) for k in idx]
        P = _inv_proj(slots)
        per.append((idx, {k: st[k][2] for k in idx}, slots[0][0], P))
    groups = {}
    for k, q in enumerate(fields): groups.setdefault(mid[q], []).append(k)
    perms = {tuple(range(len(fields)))}
    for g in groups.values():
        if len(g) > 1:
            new = set()
            for p in perms:
                for pg in itertools.permutations(g):
                    p2 = list(p)
                    for a, b in zip(g, pg): p2[a] = p[b]
                    new.add(tuple(p2))
            perms = new
    perms = sorted(perms)

    def vec(f, p):
        idx, ks, n, P = f
        flat = 0
        for k in idx:
            flat = flat * n + ks[p[k]]
        e = np.zeros(P.shape[0]); e[flat] = 1
        return P @ e
    vecs = [[vec(f, p) for f in per] for p in perms]
    G = sum(np.prod([float(x @ y) for x, y in zip(a, b)]) for a in vecs for b in vecs)
    dimI = int(np.prod([round(np.trace(f[3])) for f in per])) if per else 1
    return bool(G > 1e-9), dimI
