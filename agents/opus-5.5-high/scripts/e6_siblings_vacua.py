"""Supersymmetric vacua with an R symmetry of a three-family sibling (e6_siblings_model.py).

An R charge rho (W has 1) is fixed by `need` independent neutral fields with rho = 0, `need` = rank
of the charges broken when only hypercharge is left. All neutral fields with rho = 0 are on, so
W = 0, the fields with rho = 0 have F = 0, and only the fields with rho = 1 give equations. It is
kept if it is D-flat (positive solution with the anomalous U(1)) and if the equations are not more
than the free fields; `check` then tests the exponents of the equations (e6_s5_vacua.solvable:
no circuit, solution for generic coefficients) and gives the lowest orders of all masses and
Yukawas with the all-order rules of e6_s5_vacua.Oracle.
`anneal` walks over such sets by changing one field of the basis; it can miss solutions.
`couplings`: one loop, k = (5/3, 1, 1), no thresholds.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE DIR LATTICE,MODEL [SECONDS]
     writes data/e6_siblings_vacua.json; with no argument prints the couplings.
"""

import json
import sys
import time
from pathlib import Path

import e6_model_s5 as s5
import e6_s5_vacua as sv
import numpy as np
import sympy as sp
from scipy.optimize import linear_sum_assignment, linprog

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_siblings_vacua.json"
K = 6                                  # degree in the neutral fields used by the search
SM, SUSY = np.array([41 / 10, -19 / 6, -7]), np.array([33 / 5, 1, -3])
ADJOINTS, TRIPLETS, DOUBLETS = np.array([0, 2, 3]), np.array([2 / 5, 0, 1]), np.array([3 / 5, 1, 0])


def bits(t):
    return sum(1 << i for i in set(t))


class Walk:
    def __init__(self, point, model, on, hu, hd):
        """hu, hd: numbers of the Higgs doublets that should stay light."""
        self.m, self.on, f, m = model, sorted(on), model.n, model.m
        w = sorted(sv.monomials(f, self.on, (), K))
        rows = [[t.count(j) for j in range(len(f))] for t in w]
        self.eq = []
        for i, x in enumerate(f):
            for t in sorted(sv.monomials(f, self.on, (x,), K - 1)):
                self.eq.append((i, bits(t)))
                rows.append([t.count(j) + (j == i) for j in range(len(f))])
        rows = np.array(rows, float)
        self.r0 = np.linalg.lstsq(rows, np.ones(len(rows)), rcond=None)[0]
        assert np.abs(rows @ self.r0 - 1).max() < 1e-6       # an R symmetry up to this degree
        self.w = np.array([bits(t) for t in w], np.uint64)
        self.fi = np.array([i for i, _ in self.eq])
        self.fm = np.array([b for _, b in self.eq], np.uint64)
        c = list(sp.Matrix(model.q[self.on].astype(int).tolist()).rref()[1])
        assert len(c) == model.need
        self.q, self.t = model.q[:, c], np.array(point.T, float)[c]
        ls, self.pairs = model.flip["H", "L"], {}
        for (a, b), ys in model.flip.items():
            if a == "H":
                self.pairs["H L"] = self.table([h for i, h in enumerate(m["H"]) if i != hu],
                                               [y for j, y in enumerate(ls) if j != hd])
            elif a not in "OT":
                self.pairs[f"{a} {b}"] = self.table(m[a], ys)
        g, _ = s5.matter(point)
        (q, d, y1), (lp, e, y2) = g["Q d L"], g["L e L"]
        self.yukawa = {"up": self.table(m["Q"], m["u"], model.lower[hu]),
                       "down": self.table(q, d, y1[hd]), "lepton": self.table(lp, e, y2[hd])}

    def table(self, xs, ys, *z):
        a = [(i, j, bits(t)) for i, x in enumerate(xs) for j, y in enumerate(ys)
             for t in sv.least(sv.monomials(self.m.n, self.on, (x, y, *z), K))]
        return (len(xs), len(ys)), np.array([t[:2] for t in a], int).reshape(-1, 2), np.array(
            [t[2] for t in a], np.uint64)

    @staticmethod
    def rank(tab, on):
        shape, ij, mono = tab
        z, ok = np.zeros(shape, int), (mono & ~on) == 0
        z[ij[ok, 0], ij[ok, 1]] = 1
        r, c = linear_sum_assignment(-z)
        return int(z[r, c].sum())

    def value(self, basis):
        """(score, fields on, numbers) or None."""
        a = self.q[basis]
        if abs(np.linalg.det(a)) < 1e-6:
            return None
        rho = self.r0 + self.q @ np.linalg.solve(a, -self.r0[basis])
        on = [i for i in self.on if abs(rho[i]) < 1e-7]
        b = np.uint64(bits(on))
        assert not ((self.w & ~b) == 0).any()
        eq = len(set(self.fi[(self.fm & ~b) == 0].tolist()))
        light = {k: min(t[0]) - self.rank(t, b) for k, t in self.pairs.items()}
        yuk = {k: self.rank(t, b) for k, t in self.yukawa.items()}
        free = len(on) - len(basis)
        score = -1.5 * max(0, eq - free) - 1.5 * sum(light.values()) + .2 * sum(yuk.values())
        return score, tuple(on), {"light pairs": light, "yukawa ranks": yuk, "F equations": eq,
                                  "free fields": free}

    def flat(self, on):
        return linprog(np.zeros(len(on)), A_eq=self.q[list(on)].T, b_eq=-self.t,
                       bounds=[(1e-3, None)] * len(on), method="highs").status == 0

    def anneal(self, seconds, seed=0, hot=1.5, cold=.25):
        """{fields on: numbers} of the solvable sets that were met."""
        rng, best, flat, t0 = np.random.default_rng(seed), {}, {}, time.time()
        while True:
            basis = list(rng.choice(self.on, self.m.need, False))
            cur = self.value(basis)
            if cur and self.flat(cur[1]):
                break
        while (t := time.time() - t0) < seconds:
            temp = hot * (cold / hot) ** (t % (seconds / 4) / (seconds / 4))
            new = list(basis)
            new[rng.integers(len(new))] = int(rng.choice([i for i in self.on if i not in basis]))
            v = self.value(new)
            if v is None or v[0] < cur[0] and rng.random() > np.exp((v[0] - cur[0]) / temp):
                continue
            if v[1] not in flat:
                flat[v[1]] = self.flat(v[1])
            if flat[v[1]]:
                basis, cur = new, v
                if v[2]["F equations"] <= v[2]["free fields"]:
                    best[v[1]] = v[2]
        return best


def check(point, model, on, hu, hd):
    """All-order rules on one set."""
    o, a, m = sv.Oracle(model), frozenset(on), model.m
    g, _ = s5.matter(point)
    (q, d, y1), (lp, e, y2) = g["Q d L"], g["L e L"]
    neq, rk, bad = sv.solvable(model, a, K)
    out = {"on": sorted(a), "rank": int(np.linalg.matrix_rank(model.q[sorted(a)])),
           "W, U(1)_R broken": sv.breaking(o, a), "F equations": neq, "their rank": rk,
           "circuit": bad, "mu": o.order((m["H"][hu], model.flip["H", "L"][hd]), a)}
    out |= {f"{s} {t}": o.matrix(m[s], ys, a) for (s, t), ys in model.flip.items()}
    return out | {"up": o.matrix(m["Q"], m["u"], a, model.lower[hu]),
                  "down": o.matrix(q, d, a, y1[hd]), "lepton": o.matrix(lp, e, a, y2[hd])}


def couplings(m_s, top, light=ADJOINTS):
    """1/alpha at `top` GeV: Standard Model below m_s, then the MSSM plus `light`."""
    a = np.array([59.0, 29.6, 8.47]) - SM * np.log(m_s / 91.19) / 2 / np.pi
    return a - (SUSY + light) * np.log(top / m_s) / 2 / np.pi


def main():
    if len(sys.argv) > 2:
        import e6_siblings_model as sm
        key, sec = tuple(map(int, sys.argv[2].split(","))), float((sys.argv[3:] or [60])[0])
        s, out = dict(sm.load(sys.argv[1], [key]))[key], []
        pts = [("generic", s.w.generic())] + [
            (str(q), s.w.with_doublet(q)) for q in sm.doublets(s.point())]
        for name, h in pts:
            try:
                p = h and s.point(h)
            except AssertionError:                     # a field without label at this point
                continue
            if not p:
                continue
            model = sv.Model(p, name)
            for on, (x, info) in model.characters(2)[1].items():
                x = np.array(x)

                def odd(ys, t, x=x, model=model):
                    return [i for i, y in enumerate(ys) if int(np.array(
                        model.g.cls(sv.int_vec(y)), dtype=np.int64) @ x % 2) == t]
                pu, pd = info[0]["H_u, H_d"]
                hs, ls = odd(model.m["H"], pu), odd(model.flip["H", "L"], pd)
                if len(hs) > 1 or len(on) < model.need + 2:
                    continue
                found = Walk(p, model, on, hs[0], ls[0]).anneal(sec)
                print(name, len(on), "sets", len(found), flush=True)
                for a, v in sorted(found.items(), key=lambda t: sum(
                        t[1]["light pairs"].values()))[:2]:
                    rec = {"point": name, "parity keeps": len(on), "H_u, H_d": [hs[0], ls[0]],
                           "solvable sets met": len(found)} | v | check(p, model, a, hs[0], ls[0])
                    out.append(s5.plain(rec))
                    print(json.dumps(out[-1]), flush=True)
        DATA.write_text(json.dumps({sys.argv[2]: out}) + "\n")
    for text, light in (("octet, triplet", ADJOINTS), ("and one D, d", ADJOINTS + TRIPLETS)):
        for m_s in (1e8, 1e9, 1e10, 1e11):
            a = couplings(m_s, 5e17, light)
            print(f"{text}: m_S {m_s:.0e} GeV, 1/alpha(5e17)", np.round(a, 1),
                  f"spread {np.ptp(a) / a.mean():.1%}")


if __name__ == "__main__":
    main()
