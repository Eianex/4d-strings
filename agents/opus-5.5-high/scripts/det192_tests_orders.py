"""Mass matrices and up couplings with 4, 5, ... fields, random coefficients invariant under the
group.

Rules of order n: sum p = 0, sum k = 0 mod 6, sum r = (1, 1, 1) + (n1, n2, n3) with n1 + n2 + n3 =
n - 3,
and sum P_R + (n_i roots of the support of the current dX_i) = 0. The three currents commute and
have 6, 5 and 6 roots (det192_tests_pco.json: found numerically, sparsest basis).
Each allowed monomial is completed to its weight space under the level-1 group; a random vector of
the
kernel of the raising operators, modulus at most 1, is its coupling. If the kernel does not contain
the monomial it is forbidden by the group.

Run: PYTHONPATH=src;agents/opus-5.5-high/scripts;(index_audit_*.py) python FILE H_DIR LIST ROW NMAX
[SEEDS]
"""

import itertools
import json
import sys
import time
from pathlib import Path

import det192_tests_rules as ru
import det192_tests_scan as sc
import det192_tests_vacuum as va
import numpy as np

PCO = Path(__file__).resolve().parents[1] / "data/det192_tests_pco.json"


def multisets(h, k):
    """(sums, rows) of all multisets of size k."""
    n = len(h)
    idx, s = np.arange(n, dtype=np.int16)[:, None], h.copy()
    for _ in range(k - 1):
        rep = n - idx[:, -1].astype(int)
        base = np.repeat(np.arange(len(idx)), rep)
        off = np.arange(len(base)) - np.repeat(np.cumsum(rep) - rep, rep)
        new = (idx[base, -1] + off).astype(np.int16)
        idx, s = np.column_stack([idx[base], new]), s[base] + h[new]
    return s, idx


class Orders:
    def __init__(self, f, vac):
        self.f, self.vac = f, vac
        self.h = f.p @ ru.HASH
        self.s = np.flatnonzero((vac.lab == 0).all(1) & (np.abs(vac.v) > 1e-9))
        self.lev = {}
        self.pco = [np.array(x, float) for x in json.loads(PCO.read_text())["support"]]
        self.sign, self.act2 = {}, None
        self.lower = [{} for _ in f.act]
        for lo, act in zip(self.lower, f.act, strict=True):
            for i, xs in act.items():
                for j, z in xs:
                    lo.setdefault(j, []).append((i, np.conj(z)))
        self.known = {}

    def level(self, k):
        if k not in self.lev:
            s, i = multisets(self.h[self.s], k)
            o = np.argsort(s)
            self.lev[k] = s[o], i[o]
        return self.lev[k]

    def match(self, head, k):
        """Rows of k vev fields that cancel the charge of the fields `head`."""
        t = -self.h[list(head)].sum()
        b = min(k, 3)
        sb, ib = self.level(b)
        if k == b:
            lo, hi = np.searchsorted(sb, t - 1e-4), np.searchsorted(sb, t + 1e-4)
            return self.s[ib[lo:hi]]
        sa, ia = self.level(k - b)
        lo, hi = np.searchsorted(sb, t - sa - 1e-4), np.searchsorted(sb, t - sa + 1e-4)
        c = hi - lo
        w = np.repeat(np.arange(len(sa)), c)
        off = np.arange(len(w)) - np.repeat(np.cumsum(c) - c, c)
        out = np.sort(np.column_stack([ia[w], ib[lo[w] + off]]), 1)
        return self.s[np.unique(out, axis=0)] if len(out) else np.zeros((0, k), int)

    def rules(self, head, rows):
        f = self.f
        m = np.column_stack([np.repeat([head], len(rows), 0), rows])
        # the hash can coincide by chance
        m = m[np.abs(f.p[m].sum(1)).max(1) < 1e-5]
        n = m.shape[1]
        r = f.r[m].sum(1) - 6
        ok = (f.k[m].sum(1) % 6 == 0) & (r % 6 == 0).all(1) & (r >= 0).all(1)
        ok &= r.sum(1) == 6 * (n - 3)
        return [x for x, t in zip(m[ok], r[ok] // 6, strict=True)
                if self.right(tuple(t.tolist()), f.pr[x].sum(0))]

    def right(self, planes, pr):
        """Is -pr a sum of planes[i] roots of dX_i (or all of their conjugates)?"""
        if planes not in self.sign:
            out = {}
            for sg in (1, -1):
                sums = np.zeros((1, 6))
                for x, n in zip(self.pco, planes, strict=True):
                    for _ in range(n):
                        sums = np.unique((sums[:, None] + sg * x[None]).reshape(-1, 6), axis=0)
                out[sg] = {tuple(np.round(t).astype(int).tolist()) for t in sums}
            self.sign[planes] = out
        t = np.round(-pr).astype(int)
        assert np.abs(pr + t).max() < 1e-4
        got = [sg for sg in (1, -1) if tuple(t.tolist()) in self.sign[planes][sg]]
        for sg in got:
            self.used[sg] = self.used.get(sg, 0) + 1
        return -1 in got if self.only == -1 else 1 in got if self.only == 1 else bool(got)

    used, only = {}, 0

    def space(self, m, top=6000):
        """Weight space joined to m by E_a^+ E_a."""
        m = tuple(sorted(int(x) for x in m))
        at, todo, rows, image = {m: 0}, [m], [], {}
        while todo:
            x = todo.pop()
            for a, act in enumerate(self.f.act):
                for p in range(len(x)):
                    for j, z in act.get(x[p], ()):
                        y = tuple(sorted((*x[:p], j, *x[p + 1:])))
                        new = (a, y) not in image
                        rows.append((image.setdefault((a, y), len(image)), at[x], z))
                        if new:
                            for q in range(len(y)):
                                for i, _ in self.lower[a].get(y[q], ()):
                                    w = tuple(sorted((*y[:q], i, *y[q + 1:])))
                                    if w not in at:
                                        at[w] = len(at)
                                        todo.append(w)
            if len(at) > top:
                return None, None
        mat = np.zeros((max(1, len(image)), len(at)), complex)
        for r, c, z in rows:
            mat[r, c] += z
        w, u = np.linalg.eigh(mat.conj().T @ mat)
        return at, u[:, w < 1e-9 * max(1, w[-1])]

    def couple(self, m, rng):
        """Adds the random coupling that contains m; False if the group forbids it."""
        m = tuple(sorted(int(x) for x in m))
        if m in self.known:
            return
        at, ker = self.space(m)
        if at is None:
            self.big += 1
            self.known[m] = 0
            return
        c = ker @ (rng.normal(size=ker.shape[1]) + 1j * rng.normal(size=ker.shape[1]))
        if len(c) and np.abs(c).max(initial=0) > 1e-9:
            c = c / np.abs(c).max() * np.exp(2j * np.pi * rng.random())
        for x, i in at.items():
            self.known[x] = c[i] if ker.shape[1] else 0

    big = 0

    def terms(self, heads, k, rng):
        """Random invariant couplings of order len(head) + k that contain the heads."""
        n = 0
        for h in heads:
            for m in self.rules(h, self.match(h, k)):
                self.couple(m, rng)
                n += 1
        return n


def heads(vac, *labels):
    z = [np.flatnonzero((vac.lab == t).all(1)).tolist() for t in labels]
    return list(itertools.product(*z))


def tensor(vac, known):
    """Up couplings with any number of vevs."""
    q = vac.states(va.TYPES["Q"])
    u, h = vac.states((-1, 0, 0, -4), False), vac.states((0, 0, -1, 3), False)
    y = np.zeros((q.shape[1], u.shape[1], h.shape[1]), complex)
    want = {(1, 0, 1, 1): 0, (-1, 0, 0, -4): 1, (0, 0, -1, 3): 2}
    lab = [tuple(x) for x in vac.lab.tolist()]
    v = vac.v * va.UNIT
    for m, c in known.items():
        at = [None] * 3
        for i in m:
            t = want.get(lab[i])
            if t is not None:
                at[t] = i
            elif any(lab[i]):
                break
            else:
                c = c * v[i]
        else:
            if None not in at and c:
                y += c * np.einsum("a,b,c->abc", q[at[0]], u[at[1]], h[at[2]])
    return y


def run(f, nmax, seeds=1):
    good, _ = ru.monomials3(f)
    inv = ru.invariants(f, good)
    for seed in range(seeds):
        t0 = time.time()
        vac = va.Vacuum(f, seed=seed)
        o, rng = Orders(f, vac), np.random.default_rng(seed)
        o.known = {m: c for m, c in va.terms3(inv, seed)}
        for n in range(3, nmax + 1):
            count = {}
            if n > 3:
                for a, t in va.TYPES.items():
                    count[a] = o.terms(heads(vac, t, va.bar(t)), n - 2, rng)
                count["up"] = o.terms(heads(vac, va.TYPES["Q"], (-1, 0, 0, -4), (0, 0, -1, 3)),
                                      n - 3, rng)
            w = va.second(f, o.known.items(), vac.v * va.UNIT)
            res = va.masses(vac, w)
            y = tensor(vac, o.known)
            print(f.name, "seed", seed, "order <=", n, "vev fields", len(o.s), "terms", count,
                  "signs",
                  o.used, "too big", o.big, round(time.time() - t0), "s")
            for a, (sh, r, s, _) in res.items():
                if min(sh):
                    print(f"   {a:8s} pairs {min(sh)} rank {r} masses/g_st",
                          np.array2string(s[:min(sh)], precision=2, max_line_width=200))
            print("   up tensor: largest", f"{np.abs(y).max(initial=0):.3f}", "couplings of H_u",
                  va.rank(y.reshape(-1, y.shape[2]))[0], flush=True)
        yield vac, o, res, y


if __name__ == "__main__":
    right, rows = ru.Right(), list(sc.rows22(sys.argv[2]))
    f = sc.from_audit(right, sys.argv[1], rows[int(sys.argv[3])])
    for _ in run(f, int(sys.argv[4]), int(sys.argv[5]) if len(sys.argv) > 5 else 1):
        pass
