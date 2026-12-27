# ruff: noqa: E501
"""Smaller sets of vevs inside one candidate set: does one keep every extra pair heavy, one H_u light (no mass term with up
to K vevs) and exactly one up family heavy at cubic order? Random search: a "no" is "not found".
Each trial picks an H_u with a cubic coupling, switches off vevs until its mass terms are gone, then keeps the D-flat part.
Run: python FILE DEFINITIONS.json CHECK.jsonl VACUA.jsonl OUT.jsonl K TRIES LINE ..."""

import itertools
import json
import sys
import time
from collections import Counter

import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import a2cubed_rank_tests as rt
import numpy as np
from scipy.optimize import linprog


class Terms(pv.Vacuum):
    """All mass and Yukawa terms once, as lists, to be filtered by the set that is on."""

    def collect(self, ky):
        st, f, self.lists = self.st, self.f, {}
        for a, b in self.g.pairs():
            A, B = st.comps(a) if a in st.by else [], st.comps(b) if b in st.by else []
            out = []
            for (r, (i, x)), (c, (j, y)) in itertools.product(enumerate(A), enumerate(B)):
                if a == b and (j, y) < (i, x):
                    continue
                qa, qb = f.mult[i]["high"][x], f.mult[j]["low"][y]
                for m in st.monomials((i, j), -(qa + qb), self.k):
                    z = self.term((i, j), (x, y), m, [qa, qb])
                    if z:
                        out += [((r, c), m, z)] + ([((c, r), m, z)] if a == b and r != c else [])
            self.lists[a, b] = (len(A), len(B)), out
        Q, U, D, E, H, Ls = (st.comps(t) for t in (ps.Q, ps.U, ps.D, ps.E, ps.HU, ps.L))
        self.H = H
        for name, A, B, C in (("up", Q, U, H), ("down", Q, D, Ls), ("lepton", Ls, Ls, E)):
            out = []
            for (r, a), (s, b), (c, d) in itertools.product(enumerate(A), enumerate(B), enumerate(C)):
                if name == "lepton" and s <= r:
                    continue
                p = sum(f.mult[i]["perp"][j] for i, j in (a, b, d))
                if (p % 6).any():
                    continue
                for m in st.monomials((a[0], b[0], d[0]), -(p // 6), ky, 0):
                    if not m and not st.sm_n((a[0], b[0], d[0]), (a[1], b[1], d[1])):
                        continue
                    z = self.term((a[0], b[0], d[0]), (a[1], b[1], d[1]), m, None)
                    if z:
                        out += [((r, s, c), m, z)] + ([((s, r, c), m, -z)] if name == "lepton" else [])
            self.lists[name] = (len(A), len(B), len(C)), out

    def mu_support(self, h, on):
        """Vevs of one solution of: charge of H_u + some L + (non-negative powers of the vevs) = 0. None: the H_u h has no
        mass term at any order. Phases of the kept group are used too."""
        st, f = self.st, self.f
        q, ids = self.st.vq[on].astype(float).T / rf.en.U, np.flatnonzero(on)
        for i, b in st.comps(ps.L):
            if not self.same[h, i, b]:
                continue
            c = (f.mult[self.H[h][0]]["high"][self.H[h][1]] + f.mult[i]["low"][b]).astype(float) / rf.en.U
            z = linprog(self.cost[ids], A_eq=q, b_eq=-c, bounds=(0, None), method="highs")
            if z.status == 0:
                return [int(ids[k]) for k in np.flatnonzero(z.x > 1e-9)]
        return None

    def phases_mu(self):
        """{(h, L multiplet, component): does the kept group allow the mass term?}"""
        g = self.g
        x, w, _, mod = g.phases(pv.kept(g, self.s))
        at = {c: k for k, c in enumerate(g.comp)}
        self.same = {(k, *b): all((u + v - t) % n == 0 for u, v, t, n in zip(x[at[a]], x[at[b]], w, mod, strict=True))
                     for k, a in enumerate(self.H) for b in self.st.comps(ps.L)}

    def build(self, key, on, kmax):
        shape, terms = self.lists[key]
        x = np.zeros(shape, complex)
        for i, m, z in terms:
            if len(m) <= kmax and all(on[k] for k in m):
                x[i] += z
        return x

    def score(self, on):
        """Everything asked of a set: dictionary."""
        lt, miss = {}, {}
        for a, b in self.g.pairs():
            m = self.build((a, b), on, self.k)
            if min(m.shape) == 0:
                lt[a], lt[b] = np.eye(m.shape[0]), np.eye(m.shape[1])
                continue
            if ps.HU in (a, b):
                m = m if a == ps.HU else m.T
                u, s, v = np.linalg.svd(m)
                rk = rt.rank(m)
                self.dbl = u, s, v, rk
                miss["L"] = min(m.shape) - 1 - rk
                continue
            lt[a], lt[b] = rt.null(m), rt.null(m.T)
            if min(m.shape) > rt.rank(m):
                miss[rt.name(b)] = min(m.shape) - rt.rank(m)
        u, s, v, rk = self.dbl
        hu, null = u[:, -1].conj(), v[min(u.shape[0] - 1, rk):].conj()
        if u.shape[0] - rk > 1:  # several massless H_u: a generic combination
            hu = u[:, rk:].conj() @ np.array([1, *[0.3] * (u.shape[0] - rk - 1)])
            hu /= np.linalg.norm(hu)
            null = v[u.shape[0] - 1:].conj()
        if any(lt[t].shape[1] != 3 for t in (ps.Q, ps.U, ps.D, ps.E)):
            return {"missing": miss}
        Y = {k: lt[ps.Q].T @ np.tensordot(self.build("up", on, k), hu, (2, 0)) @ lt[ps.U] for k in (0, self.k)}
        sv = np.linalg.svd(Y[0], compute_uv=False)
        # WRONG H_d: null[0] is any massless doublet, leptons included, so the ranks below count noise (R7073).
        down = lt[ps.Q].T @ np.tensordot(self.build("down", on, self.k), null[0], (2, 0)) @ lt[ps.D]
        lep = null[1:] @ np.tensordot(null[0], self.build("lepton", on, self.k), (0, 0)) @ lt[ps.E]
        return {"missing": miss, "mu / largest doublet mass": 0.0 if rk < u.shape[0] else float(s[-1] / s[0]),
                "massless H_u": u.shape[0] - rk, "H_u": {int(self.H[i][0]): round(float(abs(hu[i]) ** 2), 4) for i in np.argsort(-abs(hu))[:3]},
                "cubic up": [float(f"{x:.2e}") for x in sv], "ranks up, down, lepton": [rt.rank(Y[self.k], 1e-9), rt.rank(down, 1e-9), rt.rank(lep, 1e-9)]}


def main(defs, check, vacua, out, kmax, tries, *lines):
    known, never = ps.rows(check), str(kmax).endswith("n")  # 6n: no mass term for H_u at any order
    kmax = int(str(kmax).rstrip("n"))
    todo = [json.loads(x) for x in open(vacua, encoding="utf8")]
    for ln in map(int, lines):
        r, t0 = todo[ln], time.time()
        f = rf.load(defs, r["row"], *known[r["row"]][:2])
        g = ps.Group(f)
        at = {tuple(c): j for j, c in enumerate(g.comp)}
        s = [g.s.index(at[tuple(c)]) for c in r["set"]]
        t = Terms(f, g, s, pv.exact(g, s), kmax)
        t.collect(kmax)
        t.phases_mu()
        n, rng, stat, best = len(s), np.random.default_rng(0), Counter(), []
        key = next(k for k in t.lists if ps.HU in k)
        side = 0 if key[0] == ps.HU else 1
        tops = sorted({i[2] for i, m, _ in t.lists["up"][1] if not m}) or list(range(len(t.H)))
        print(r["row"], "terms", {str(k): len(v[1]) for k, v in t.lists.items()}, "H_u with cubic coupling", [t.H[i][0] for i in tops],
              f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
        seen = set()
        for k in range(int(tries)):
            h, on = tops[k % len(tops)], np.ones(n, bool)
            mass = [set(m) for i, m, _ in t.lists[key][1] if i[side] == h]
            while True:
                left = [m for m in mass if all(on[i] for i in m)]
                if not left:
                    break
                c = Counter(i for m in left for i in m)
                ids = list(c)
                p = np.array([c[i] for i in ids], float) ** rng.choice([0.5, 1, 2, 4])
                on[rng.choice(ids, p=p / p.sum())] = False
            t.cost = rng.random(n)
            while never and on.any() and (sup := t.mu_support(h, on)) is not None:
                if not sup:  # neutral without vevs
                    on[:] = False
                    break
                on[rng.choice(sup)] = False
            fl = g.flat([s[i] for i in np.flatnonzero(on)])
            if fl is None or pv.roots_left(g, fl):
                stat["not D-flat or larger group"] += 1
                continue
            if tuple(fl) in seen:
                continue
            seen.add(tuple(fl))
            stat["D-flat, only the Standard Model"] += 1
            z = t.score(np.isin(s, fl))
            z["vevs"] = len(fl)
            z["positions"] = fl
            bad = sum(z["missing"].values())
            sv = z.get("cubic up", [0, 0, 0])
            one = sv[0] > 0.2 and sv[1] < 1e-3 * sv[0]
            stat["one heavy up family"] += one
            stat["all extra pairs heavy"] += not bad
            best.append((bad, not one, -sum(z.get("ranks up, down, lepton", [0])), z))
        best.sort(key=lambda x: x[:3])
        print("  ", dict(stat), f"{time.time() - t0:.0f} s {cm.memory():.0f} MB")
        for b in best[:3]:
            z = b[3]
            if b[0] == 0 or b is best[0]:
                gens = pv.kept(g, z["positions"])
                op = g.test(gens)
                y = pv.exact(g, z["positions"])
                z |= {"group kept": [q for _, q in gens], "grade": op and ps.best(op), "exact D-flat": y is not None}
                z["set"] = [[int(v) for v in g.comp[g.s[p]]] for p in z.pop("positions")]
                z["|v|^2"] = y and [str(v) for v in y]
                with open(out, "a", encoding="utf8") as o:
                    o.write(json.dumps({"row": r["row"], "line": ln, "K": kmax, "no mu at any order": never, "trials": int(tries), "statistics": stat, **z}, default=int, separators=(",", ":")) + "\n")
            print("  ", {k: v for k, v in z.items() if k not in ("set", "|v|^2", "positions")}, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
