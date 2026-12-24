"""Fields, selection rules and invariant couplings of the three-family models on det 192.

Every left-handed massless field: 22 charges p, sector k, H-momentum r (sum 1), right momentum P_R.
The right twist phi of Z6-I on E6 is rewritten as a shift d of E6 (inner automorphism): a twist field
of theta^k is exp(i P_R X), P_R in E6* + k d with P_R^2 / 2 its weight. The theta phase
    p.V - P_R.d - r.phi - k (V^2 - d^2 - phi^2) / 2 = 0 mod 1
selects the P_R of each field; the number of solutions has to be the multiplicity (`right`).
Order n of the superpotential: sum p = 0, sum k = 0 mod 6, sum r = (1, 1, 1) + (n - 3 lowered planes),
sum P_R + (one root per lowered plane, from the support of dX_i) = 0. n = 3: sum P_R = 0.
Coefficients: kernel of the raising operators of the whole level-1 group, multiplet by multiplet;
order 3 has one invariant per set of multiplets, all components of modulus 1.

Input files (not in this branch): models and vevs of local-det192-check, list of index-audit.
"""

import itertools
import sys
from collections import defaultdict
from fractions import Fraction as Fr

import numpy as np

EPS = 1e-6
PHI = np.array([1 / 6, 1 / 6, -1 / 3])
RT = {1: (1, 1, 4), 2: (2, 2, 2), 3: (3, 3, 0)}                         # 6 r
C = 2 * np.eye(6)
for _i, _j in ((0, 2), (2, 3), (3, 4), (4, 5), (1, 3)):
    C[_i, _j] = C[_j, _i] = -1
MARKS = (1, 1, 2, 2, 3, 2, 1)


def e6_roots():
    out, todo = {tuple(x) for x in np.eye(6, dtype=int).tolist()}, np.eye(6).tolist()
    while todo:
        x = np.array(todo.pop())
        for i in range(6):
            y = x.copy()
            y[i] -= x @ C[i]
            t = tuple(int(z) for z in y)
            if t not in out:
                out.add(t)
                todo.append(y.tolist())
    return np.array(sorted(out), float)


class Right:
    """Shift d of E6 equivalent to phi, momenta of the ground states, support of dX_i."""

    def __init__(self):
        self.ro = ro = e6_roots()
        w = np.linalg.inv(C)                                            # rows: weights in simple roots
        want = {0: 6, 1: 14, 2: 13, 3: 12, 4: 13, 5: 14}
        self.found = []
        for s in itertools.product(range(7), repeat=6):
            s0 = 6 - sum(a * b for a, b in zip(s, MARKS[1:], strict=True))
            if s0 < 0:
                continue
            d = np.array(s) @ w / 6
            if np.abs(6 * d - np.round(6 * d)).max() > EPS:
                continue
            ph = np.round(6 * (ro @ C @ d)).astype(int) % 6
            if all((ph == k).sum() == n for k, n in want.items()):
                self.found.append(d)
        assert self.found
        self.d = self.found[0]
        z = np.array(list(itertools.product(range(-2, 3), repeat=6)), float)
        self.low = {}
        for k, norm in ((1, 1 / 2), (2, 2 / 3), (3, 1 / 2)):
            out = []
            for c in range(3):
                x = z + c * w[0] + k * self.d - np.round(c * w[0] + k * self.d)
                n = np.einsum("ni,ij,nj->n", x, C, x)
                assert n.min() > norm - EPS or k == 3
                out += [(c, y) for y in x[np.abs(n - norm) < EPS]]
            self.low[k] = out
        self.d2 = self.d @ C @ self.d

    def momenta(self, k, phase):
        """Ground states P_R of theta^k (all classes) with P_R.d = phase mod 1."""
        out = []
        for c, y in self.low[k]:
            t = y @ C @ self.d - phase
            if abs(t - round(t)) < 1e-4:
                out.append((c, y))
        return out


class Fields:
    """p (n x 22), V, k, 6 r, P_R, raising operators e of all roots."""

    def __init__(self, right, p, v, k, plane, tag, roots, e, cls):
        self.p, self.v, self.k, self.roots, self.e = p, v, np.asarray(k), roots, e
        n = len(p)
        self.r, self.pr = np.zeros((n, 3), int), np.zeros((n, 6))
        self.bad = 0
        v2 = v @ v
        memo = defaultdict(list)
        for i in range(n):
            memo[self.k[i], round(float(p[i] @ v) % 1, 4) % 1, cls[i]].append(i)
        for i in range(n):
            if self.k[i] == 0:
                self.r[i, plane[i]] = 6
                continue
            kk = int(self.k[i])
            self.r[i] = RT[kk]
            ph = p[i] @ v - self.r[i] @ PHI / 6 - kk * (v2 - right.d2 - PHI @ PHI) / 2
            s = [y for c, y in right.momenta(kk, ph) if c == cls[i]]
            if tag[i] >= len(s):
                self.bad += 1
                continue
            self.pr[i] = s[tag[i]]
            self.need = getattr(self, "need", {})
            self.need[kk, len(s)] = self.need.get((kk, len(s)), 0) + 1
        self.pos = [i for i, x in enumerate(roots) if x @ GEN > 0]
        s = {tuple(np.round(roots[i], 4) + 0.) for i in self.pos}
        self.simple = [i for i in self.pos if not any(
            tuple(np.round(roots[i] - roots[j], 4) + 0.) in s for j in self.pos)]
        self.multiplets()

    def multiplets(self):
        n = len(self.p)
        lab = np.arange(n)

        def root(i):
            while lab[i] != i:
                i = lab[i]
            return i
        for a in self.simple:
            c = self.e[a].tocoo()
            for i, j in zip(c.row.tolist(), c.col.tolist(), strict=True):
                x, y = root(i), root(j)
                lab[max(x, y)] = min(x, y)
        r = [root(i) for i in range(n)]
        num = {x: i for i, x in enumerate(sorted(set(r)))}
        self.mult = np.array([num[x] for x in r])
        # row i of the derivation: phi_i -> sum_j E_ij phi_j
        self.act = [{} for _ in self.simple]
        for d, a in zip(self.act, self.simple, strict=True):
            c = self.e[a].tocoo()
            for i, j, z in zip(c.row.tolist(), c.col.tolist(), c.data.tolist(), strict=True):
                d.setdefault(i, []).append((j, z))


GEN = np.random.default_rng(8).normal(size=22)
HASH = np.random.default_rng(5).normal(size=22) * 1e3


def key(x):
    return np.round(np.asarray(x) @ HASH, 3)


def monomials3(f):
    """All cubic monomials with zero charge; split in allowed and only charge-neutral."""
    h, n = f.p @ HASH, len(f.p)
    o = np.argsort(h)
    good, other = [], []
    for i in range(n):
        j = np.arange(i, n)
        t = -(h[i] + h[j])
        a, b = np.searchsorted(h[o], t - 1e-4), np.searchsorted(h[o], t + 1e-4)
        for x in np.flatnonzero(b > a):
            for k in o[a[x]:b[x]].tolist():
                m = (i, int(j[x]), k)
                if k < m[1]:
                    continue
                m = list(m)
                ok = f.k[m].sum() % 6 == 0 and (f.r[m].sum(0) == 6).all()
                pr = np.abs(f.pr[m].sum(0)).max() < 1e-4
                (good if ok and pr else other).append((*m, ok))
    return [m[:3] for m in good], other


def invariants(f, monos):
    """monos: complete zero-weight monomials. [(monomials, kernel columns)] by set of multiplets."""
    groups = defaultdict(list)
    for m in monos:
        groups[tuple(sorted(f.mult[list(m)].tolist()))].append(tuple(sorted(m)))
    out = []
    for g, ms in groups.items():
        rows, im = [], {}
        for c, m in enumerate(ms):
            for a, act in enumerate(f.act):
                for x in range(len(m)):
                    for j, z in act.get(m[x], ()):
                        t = (a, *sorted((*m[:x], j, *m[x + 1:])))
                        rows.append((im.setdefault(t, len(im)), c, z))
        mat = np.zeros((max(1, len(im)), len(ms)), complex)
        for r, c, z in rows:
            mat[r, c] += z
        _, s, vh = np.linalg.svd(mat, full_matrices=True)
        rank = int((s > 1e-8).sum())
        out.append((g, ms, vh[rank:].conj().T))
    return out


# ------------------------------------------------------------------ input
def from_check(right, name, data):
    """The three models of det192_check, with its fields and stored vevs (vector v)."""
    import json
    from pathlib import Path

    import det192_check_breaking as br
    import det192_check_spectrum as sp
    sp.DATA = Path(data) / "det192_check_models.json"
    m = sp.Model(name)
    m.summary()
    em, g = br.Embedding(m), br.Fields(m)
    frame3 = g.frame * 3                                               # for vectors over den
    v = m.v @ frame3
    k = [x[0] for x in g.lab]
    assert set(k) <= {0, 1, 2, 3} or set(k) <= {0, 5, 4, 3}, set(k)
    flip = 5 in k
    plane = [0] * len(k)
    for i, x in enumerate(g.lab):
        if x[0] == 0:
            q = [float(z) for z in x[1][1:]]
            s = np.sign(sum(q))
            plane[i] = int(np.argmax([-z * s for z in q])) if s else -1
    p = g.p
    kk = np.array([(6 - x) % 6 if flip else x for x in k])
    cls = [int(c) for c in (g.ip - 3 * np.outer(kk * (1 if not flip else -1), m.v))
           @ sp.FORM @ m.g3 // (3 * m.den**2) % 3]
    tag, seen = [], {}
    for x in g.lab:
        t = (x[0], x[3]) if x[0] else (x[0], x[3], x[1])
        tag.append(seen.get(t, 0))
        seen[t] = tag[-1] + 1
    if flip:
        v = -v
    rows = json.loads((Path(data) / "det192_check_vevs.json").read_text())
    vev = np.zeros(len(p), complex)
    at = {(x[0], x[2], " ".join(str(Fr(int(t), 3 * m.den)) for t in x[3])): i
          for i, x in enumerate(g.lab)}
    for x in next(r for r in rows if r["model"] == name)["vev"]:
        vev[at[x["sector"], x["copy"], x["p"]]] += complex(*x["v"])
    f = Fields(right, p, v, kk, plane, tag, g.rootp, g.e, cls)
    f.name, f.vev, f.lab = name, vev, g.lab
    f.halves = np.array([3 * x for x in em.halves]) @ g.frame
    f.y = em.y @ frame3 / 6
    f.trace = p.sum(0)
    return f


if __name__ == "__main__":
    ri = Right()
    print("shifts d:", [np.round(6 * d).astype(int).tolist() for d in ri.found], "d^2", ri.d2,
          {k: len(v) for k, v in ri.low.items()})
    for name in sys.argv[2:]:
        f = from_check(ri, name, sys.argv[1])
        good, other = monomials3(f)
        inv = invariants(f, good)
        dims = [k.shape[1] for _, _, k in inv]
        mod = max((np.abs(np.abs(k[:, 0]) / np.abs(k[:, 0]).max() - 1).max() for _, _, k in inv
                   if k.shape[1] == 1), default=0)
        pat = sum(1 for m in other if m[3])
        print(name, "fields", len(f.p), "multiplets", f.mult.max() + 1, "not placed", f.bad, f.need,
              "| cubic: allowed", len(good), "couplings", len(inv), "invariants per coupling",
              {d: dims.count(d) for d in set(dims)}, f"moduli of the components: spread {mod:.1e}",
              "| forbidden by P_R only", pat, "| by k or r", len(other) - pat, flush=True)
