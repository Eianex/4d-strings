"""Cubic theta^2 couplings of the N = 1 golay (2,1) model, and the hidden SU(2) that rules them.

theta^2 acts on the left as a pure shift, so its massless states are exp(i p.X) with p in L* + 2h,
p^2 = 2 (22 dimensions), times ONE right twist field (D_2 = 1). Left momentum is conserved and the
gauge group of the theta^2 theory, with explicit cocycles, fixes each cubic coefficient up to a
number.
A  roots, irreps and images under theta; the currents of the SU(3) that theta reverses
B  method 1: every zero sum p1 + p2 + p3 = 0 of the 486 states, by irrep
C  method 2: invariant cubic polynomials, null space of the raising and lowering operators
D  invariants of the surviving group with its hidden SU(2) included, up to order 5
Run (scripts of local-dot-bridge on PYTHONPATH): python FILE
"""

import json
from collections import Counter, defaultdict
from itertools import combinations_with_replacement as cwr

import e6_dot_golay_couplings as gc
import e6_dot_lattices as dl
import e6_dot_n1_spectrum as sp
import e6_dot_three as t3
import e6_dot_three_forces as f1
import numpy as np
from scipy.optimize import linprog

EPS = 1e-5
r = json.loads((dl.DATA.parent / "e6_dot_three_models.json").read_text())["golay 21 susy"]
x = t3.lattice("golay")
h = t3.shift(x, r)
P, fixed = x.sector2(np.array(r["h3"]) @ x.b / 3)


def key(v):
    return tuple((np.round(6 * v @ x.g, 2) + 0.).tolist())


def structure():
    """Simple factors (simple roots) of the theta^2 theory, label of every state, Dynkin labels."""
    g = x.roots[dl.is_int(2 * x.roots @ x.g @ h)]
    ip = np.round(g @ x.g @ g.T).astype(int)
    left, comps = np.ones(len(g), bool), []
    while left.any():
        on = np.zeros(len(g), bool)
        on[np.flatnonzero(left)[0]] = True
        while (new := (ip[on] != 0).any(0)).sum() > on.sum():
            on = new
        comps.append(g[on])
        left &= ~on
    f = np.random.default_rng(3).normal(size=28)
    sim = []
    for c in comps:
        pos = c[c @ f > 0]
        sim.append(np.array([q for q in pos if not any(
            np.abs(u + w - q).max() < EPS for u in pos for w in pos)]))
    s = np.vstack(sim)
    idx = {key(v): i for i, v in enumerate(P)}
    lab = -np.ones(len(P), int)
    for i in range(len(P)):
        if lab[i] < 0:
            lab[i], todo = lab.max() + 1, [i]
            while todo:
                j = todo.pop()
                for a in (*s, *-s):
                    m = idx.get(key(P[j] + a))
                    if m is not None and lab[m] < 0:
                        lab[m] = lab[i]
                        todo.append(m)
    return comps, sim, s, idx, lab, np.round(P @ x.g @ s.T).astype(int)


def sm_names(idx, lab, dyn):
    """Name of each irrep: charges of its members under colour, weak, Y (13/3 and flipped sign)."""
    _, co, y, *_ = sp.load("golay 21 susy")
    q = P @ x.ch
    c = np.round(np.column_stack([q @ z for z in co] + [-6 * q @ y])).astype(int)
    out = {}
    for t in range(lab.max() + 1):
        n = Counter()
        for a, b, w, z in c[lab == t]:
            if (a, b) in ((0, 0), (1, 0), (0, 1)) and w >= 0:
                n[{(0, 0): "1", (1, 0): "3", (0, 1): "3b"}[a, b] + ("x2" if w else ""), int(z)] += 1
        out[t] = ", ".join(f"{k[0]}_{k[1]}:{m}" for k, m in sorted(n.items()))
    return out


def cocycle(s):
    """eps(a, b) = (-1)^(a^T M b), M = strictly lower part of the Cartan matrix, plus diagonal/2."""
    c = np.round(s @ x.g @ s.T).astype(int)
    return np.tril(c, -1) + np.eye(len(s), dtype=int)


def invariants(tri, s, idx, lab, sym):
    """Dimension of the invariant polynomials on three irreps (equal ones: symmetric or not)."""
    m = cocycle(s)
    inv = np.linalg.inv(np.round(s @ x.g @ s.T))
    base = {t: P[lab == t][0] for t in set(tri)}

    def act(a, i):
        """E_a |p_i> = eps(a, p_i - base) |p_i + a>."""
        j = idx.get(key(P[i] + s[abs(a) - 1] * np.sign(a)))
        if j is None:
            return None
        b = np.round((P[i] - base[lab[i]]) @ x.g @ s.T @ inv).astype(int)
        e = np.zeros(len(s), int)
        e[abs(a) - 1] = np.sign(a)
        return j, (-1) ** int(e @ m @ b)
    mem = [np.flatnonzero(lab == t).tolist() for t in tri]
    mono = {}

    def norm(u):
        return tuple(sorted(u)) if sym else u
    for i in mem[0]:
        for j in mem[1]:
            k = idx.get(key(-P[i] - P[j]))
            if k is not None and lab[k] == tri[2]:
                mono.setdefault(norm((i, j, k)), len(mono))
    if not mono:
        return 0, 0
    # derivation phi_i -> eps phi_(i - a), dual to E_a; W = sum c_u phi_u must be killed by all
    rows = defaultdict(lambda: np.zeros(len(mono)))
    for a in [*range(1, len(s) + 1), *range(-len(s), 0)]:
        for u, n in mono.items():
            for z in range(3):
                got = act(-a, u[z])
                if got is not None:
                    rows[a, norm((*u[:z], got[0], *u[z + 1:]))][n] += act(a, got[0])[1]
    a = np.array(list(rows.values()))
    return len(mono), len(mono) - np.linalg.matrix_rank(a, tol=1e-6)


def spins(name="golay 21 susy"):
    """Multiplets of the surviving group with the spins of the hidden SU(2) (j -> 2j)."""
    m, car = gc.multiplets(name)
    out = []
    for lb, u, s, k, txt in m:
        js = {(2, 1): [0], (2, 3): [2], (2, 5): [2, 0, 0], (1, 2): [1], (3, 2): [1],
              (3, 4): [1, 1]}[s, k]
        for j in sorted(set(js)):
            out.append(([*lb, (j,)], u, s, js.count(j), f"{txt} th{s} 2j={j}"))
    return out, [*car, np.array([[2]])]


def higher():
    m, car = spins()
    q0 = [i for i, f in enumerate(m) if not any(f[0][0]) and f[0][1] == (0,)
          and "[0," in f[4]]                    # highest weight neutral
    # multiplets of the broken SU(2)s with a neutral lower component
    q0 += [i for i, f in enumerate(m) if not any(f[0][0]) and f[0][1] == (0,) and i not in q0
           and ("[6," in f[4] or "[-6," in f[4]) and any(z == (1,) for z in f[0][2:5])]

    def find(*t):
        got = [i for i, f in enumerate(m) if all(z in f[4] for z in t)]
        assert len(got) == 1, (t, got)
        return got[0]
    dd = find("10 0 0 0 0 00 10 [-2,-2]"), find("01 0 0 0 0 00 01 [2,-4]")
    ph = find("00 1 1 0 0 00 00")
    qq = find("10 1 0 0 0 00 10")
    qc = find("01 0 1 0 0 00 01")
    oc = find("11 0 0 0 0 10 00")
    ql = find("00 1 0 0 0 00 00")
    for name, base in (("D dc", dd), ("Phi Phi", (ph, ph)), ("Q qc Phi", (qq, qc, ph)),
                       ("octet octet", (oc, oc)), ("Q Q D", (qq, qq, dd[0])),
                       ("Q L dc", (qq, ql, dd[1]))):
        print(f" {name} times neutral fields:")
        for n in range(1, 6 - len(base)):
            tot = 0
            for ex in cwr(q0, n):
                t = [*base, *ex]
                if sum(m[i][1] for i in t).any() or sum(m[i][2] for i in t) % 6:
                    continue
                k = np.prod([gc.singlets([m[i][0][j] for i in t], car[j])
                             for j in range(len(car))])
                if k:
                    tot += 1
                    if tot <= 12:
                        print(f"   order {len(t)}:", "  *  ".join(m[i][4] for i in ex),
                              f"[{int(k)}]")
            print(f"   order {len(base) + n}: {tot} products")


def splitting(tol=.5):
    """Least M_D / M_L (three triplet pairs, two extra doublet pairs) for a one-loop miss <= tol."""
    for hi in (1e12, 1e4):
        best = (np.inf,)
        for z in np.arange(5, 30, .05):
            names, g, lo, up, rr = f1.setup("golay 13/3", z, "B", susy_hi=hi)
            i, j = names.index("d"), names.index("L")
            a = np.array(g, float).T
            a = np.column_stack([a, a[:, i] / 3])       # last column: the three pairs D
            a[:, i] *= 2 / 3                            # the other six
            c = np.zeros(a.shape[1])
            c[j], c[-1] = 1, -1
            q = linprog(c, np.vstack([a, -a]), np.concatenate([rr + tol, tol - rr]),
                        bounds=[*zip(lo, up, strict=True), (0, up[i])])
            if q.status == 0:
                best = min(best, (np.exp(2 * np.pi * q.fun), z))
        print(f"   superpartners up to {hi:.0e}: M_D / M_L >= {best[0]:.1e} (at x = {best[1]:.2f})")


if __name__ == "__main__":
    comps, sim, s, idx, lab, dyn = structure()
    assert lab.max() == 17 and (np.bincount(lab) == 27).all()
    where = {key(v): i for i, c in enumerate(comps) for v in c}
    img = [where[key(c[0] @ x.a)] for c in comps]
    print(f"A  theta^2 gauge group SU(3)^{len(comps)}; image of each factor under theta:", img)
    for i, c in enumerate(comps):
        if img[i] == i:
            print("   factor", i, "roots fixed by theta:", int(x.is_fixed(c).sum()),
                  "| reversed:", int((np.abs(c @ x.a + c).max(1) < EPS).sum()),
                  "| h.root integer:", int(dl.is_int(c @ x.g @ h).sum()))
    names = sm_names(idx, lab, dyn)
    hw = {}
    for t in range(18):
        top = [d for d in dyn[lab == t] if (d >= 0).all()]
        assert len(top) == 1
        hw[t] = "".join({(0, 0): ".", (1, 0): "3", (0, 1): "b"}[tuple(z)]
                        for z in top[0].reshape(-1, 2).tolist())
    th = {t: int(lab[idx[key(P[lab == t][0] @ x.a)]]) for t in range(18)}
    for t in range(18):
        print(f"   irrep {t:2d} {hw[t]} theta-> {th[t]:2d}  {names[t]}")
    # massless Weyl fermions of the exact engine (e6_dot_three_check.txt) against the charged ones
    _, _, _, v, _, n, *_ = sp.load("golay 21 susy")
    print("   exact engine 346 = charged chiral", int(n.sum()), "+ charged gauginos", len(v),
          "+ 14 Cartan +", 346 - int(n.sum()) - len(v) - 14, "neutral: the hidden SU(2)")
    print("B  zero sums p1 + p2 + p3 = 0 by irrep (ordered triples):")
    c = Counter()
    for i in range(len(P)):
        for j in range(len(P)):
            k = idx.get(key(-P[i] - P[j])) if (lab[i] <= lab[j]) else None
            if k is not None and lab[k] >= lab[j]:
                c[int(lab[i]), int(lab[j]), int(lab[k])] += 1
    for t, n in sorted(c.items()):
        same = len(set(t)) < 3
        print("  ", t, n, "| monomials, invariants:",
              tuple(map(int, invariants(t, s, idx, lab, False))),
              "| symmetric (one commuting field):" if same else "",
              tuple(map(int, invariants(t, s, idx, lab, True))) if same else "")
    print("D  gauge invariants with the hidden SU(2), theta sectors adding to 0 mod 6:")
    higher()
    print("E  one loop, golay with k_Y = 13/3, splitting that the couplings need:")
    splitting()
