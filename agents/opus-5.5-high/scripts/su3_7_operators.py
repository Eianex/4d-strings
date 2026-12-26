# ruff: noqa: E501
"""Lowest degree at which each Standard Model operator is allowed at a generic D = F = 0 point of one
embedding of the SU(3)^7 model (task su3-7-breaking).

Same rules as su3_7_allorders.py (torus charges, trialities, sector sum, discrete R); every neutral field may
have a vev.  One small integer program per operator: components with definite colour and weak weights are
chosen from the blocks where the light fields live.  Allowed is a necessary condition only: symmetry of
repeated fields and the size of the coefficient are not looked at.
Run: python FILE EMBEDDING_NUMBER          (writes data/su3_7_operators_NUMBER.json)
"""

import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import su3_7_allorders as so
import su3_7_flat as sf
import su3_7_read as sr
from scipy.optimize import Bounds, LinearConstraint, milp

DATA = Path(__file__).parent.parent / "data"
W3 = [(1, 0), (-1, 1), (0, -1)]


class Operators:
    def __init__(self, num, seed=5):
        self.w = w = so.Weights(num)
        md = w.md
        rng = np.random.default_rng(seed)
        gen = md.gen.reshape(-1, md.dim, md.dim)
        while True:
            z, r = w.pr.solve(rng.normal(size=len(w.pr.tags)) + 1j * rng.normal(size=len(w.pr.tags)))
            phi = w.pr.basis @ z
            if r < 1e-9 and sf.structure(sf.unbroken(md, phi, 1e-3)[0]) == (12, 1):
                break
        assert len(gen)
        self.light, _ = sr.light_fields(md, w.sup, w.emb, w.ys, phi)
        on = {t for t in w.tag if np.linalg.norm(phi[self.slice(t)]) > 1e-6}
        self.vevs = [i for i, t in enumerate(w.tag) if t in on]
        self.on = on
        # all components with their colour weight, 2 T3, commutant charges
        std = sf.standard(w.emb, w.ys)
        diag = [np.real(np.diag(md.matrix(x))) for x in (std[6], std[7], std[10], std[11])]
        tor = [np.real(np.diag(md.matrix({i: np.diag(t).astype(complex) for i, t in el.items()}))) for el in so.torus(md, w.emb, w.ys)]
        self.comp = defaultdict(list)
        for t in md.blocks:
            s = self.slice(t)
            if t[0] == "P":
                continue  # adjoint components are not weight vectors in this basis; H in P is looked at apart
            for k in range(s.start, s.stop):
                c = (round(2 * diag[0][k]), round(2 * 3**0.5 * diag[1][k]), round(2 * diag[2][k]), round(6 * diag[3][k]))
                self.comp[c].append((t, tuple(int(round(x[k])) for x in tor)))

    def slice(self, t):
        at, _, d = self.w.md.blocks[t]
        return slice(at, at + int(np.prod(d)))

    def where(self, key):
        """Weight of a class of light fields in every block."""
        v = self.light[key]
        n = {t: float(np.linalg.norm(v[self.slice(t)]) ** 2) for t in self.w.md.blocks}
        return {t: round(x / v.shape[1], 3) for t, x in n.items() if x > 1e-9}

    def lowest(self, legs, top=40, least=0):
        """legs = [(colour weight a, b, 2 T3, 6 Y, blocks)]: smallest degree of an allowed term with >= least vevs, or None."""
        w = self.w
        fields = {}
        cols, owner = [], []
        for n, (a, b, t3, y6, blocks) in enumerate(legs):
            for t, q in sorted(set(self.comp[a, b, t3, y6])):
                if blocks is None or t in blocks:
                    if t not in fields:
                        i = {"A": [0, 1, 2]}.get(t)
                        fields[t] = i
                    cols.append((t, q))
                    owner.append(n)
        tri = {t: x for t, x in zip(w.tag, w.tri.tolist(), strict=True)}
        for t, f in self.triality().items():
            tri.setdefault(t, f)
        rows = []
        for t, q in cols:
            rows.append([*q, *tri[t], so.GRADE[so.short(t)], so.R6[so.short(t)]])
        for i in self.vevs:
            rows.append([*w.q[i], *w.tri[i], w.grade[i], w.r6[i]])
        m = np.array(rows, float).T
        nq = w.q.shape[1]
        mods = [0] * nq + [3] * 6 + [6, 18]
        slack = np.array([[mods[i] if j == i - nq else 0 for j in range(8)] for i in range(nq + 8)], float)
        a = np.hstack([m, slack])
        rhs = np.zeros(nq + 8)
        rhs[-1] = 6
        pick = np.zeros((len(legs), a.shape[1]))
        for k, n in enumerate(owner):
            pick[n, k] = 1
        if not all(pick[n].any() for n in range(len(legs))):
            return "no such component"
        vv = np.zeros((1, a.shape[1]))
        vv[0, len(cols) : m.shape[1]] = 1
        cost = np.concatenate([np.ones(m.shape[1]), np.zeros(8)])
        r = milp(cost, constraints=[LinearConstraint(a, rhs, rhs), LinearConstraint(pick, 1, 1), LinearConstraint(vv, least, 400)], integrality=np.ones(a.shape[1]),
                 bounds=Bounds(np.concatenate([np.zeros(m.shape[1]), -60 * np.ones(8)]), np.concatenate([top * np.ones(m.shape[1]), 60 * np.ones(8)])), options={"time_limit": 60})
        if r.x is None:
            return None
        x = np.round(r.x).astype(int)
        used = [cols[k][0] for k in range(len(cols)) if x[k]]
        vev = [w.tag[i] for k, i in enumerate(self.vevs) for _ in range(x[len(cols) + k])]
        return [int(round(r.fun)), " ".join(used) + " | " + " ".join(sorted(vev))]

    def triality(self):
        import su3_7_embed as se
        out = {}
        for name, _, f, n in se.fields():
            for c in range(n):
                out[f"{name}{c + 1}" if n > 1 else name] = [{se.F3: 1, se.B3: -1}.get(f.get(i), 0) for i in range(6)]
        return out


def main(num):
    op = Operators(num)
    print("".join(op.w.emb), "blocks with vevs", sorted(op.on))
    keys = {k: v.shape[1] for k, v in op.light.items()}
    sign = 1 if ("3", 2, 1) in keys and keys["3", 2, 1] > keys.get(("3b", 2, 1), 0) else -1
    s = "" if sign > 0 else "b"
    bar = "b" if sign > 0 else ""
    cls = {"Q": (f"3{s}", 2, 1), "u": (f"3{bar}", 1, -4), "d": (f"3{bar}", 1, 2), "D": (f"3{s}", 1, -2), "L": ("1", 2, -3), "H": ("1", 2, 3), "e": ("1", 1, 6), "E": ("1", 1, -6)}
    blocks = {k: op.where(c) for k, c in cls.items() if c in op.light}
    for k, b in blocks.items():
        print("light", k, op.light[cls[k]].shape[1], b)
    col = [(sign * a, sign * b) for a, b in W3]  # colour weights of Q, in units (2 T3, 2 sqrt3 T8): converted below

    def cw(i, conj=False):
        a, b = col[i]
        x = (a, a + 2 * b)
        return (-x[0], -x[1]) if conj else x

    def leg(k, i=0, t=0):
        y6 = cls[k][2]
        c = (0, 0) if k in "LHeE" else cw(i, k in "ud")
        return (*c, t, y6, set(blocks[k]))

    ops = {"mass d D": [leg("d", 0), leg("D", 0)], "mass e E": [leg("e"), leg("E")], "mass L H": [leg("L", t=1), leg("H", t=-1)],
           "top Q u H": [leg("Q", 0, 1), leg("u", 0), leg("H", t=-1)], "down Q d L": [leg("Q", 0, 1), leg("d", 0), leg("L", t=-1)], "lepton L L e": [leg("L", t=1), leg("L", t=-1), leg("e")],
           "u d d": [leg("u", 0), leg("d", 1), leg("d", 2)], "Q Q D": [leg("Q", 0, 1), leg("Q", 1, -1), leg("D", 2)], "u e D": [leg("u", 0), leg("e"), leg("D", 0)],
           "Q Q Q L": [leg("Q", 0, 1), leg("Q", 1, 1), leg("Q", 2, -1), leg("L", t=-1)], "u u d e": [leg("u", 0), leg("u", 1), leg("d", 2), leg("e")]}
    ops = {k: v for k, v in ops.items() if all(len(x) == 5 for x in v)}
    res = {k: op.lowest(v) for k, v in ops.items()}
    # D_i^3 and A^3 are zero (one (3,3,3) each): cubic terms of that kind are replaced by the next allowed degree
    for k, v in list(res.items()):
        n = 0
        while isinstance(v, list) and v[0] == 3 and v[1].split("|")[0].split() in (["D1"] * 3, ["D2"] * 3, ["D3"] * 3, ["A"] * 3):
            n += 1
            v = op.lowest(ops[k], least=n)
            res[k] = v
    for k, v in res.items():
        print(k, v, flush=True)
    (DATA / f"su3_7_operators_{num}.json").write_text(json.dumps({"embedding": "".join(op.w.emb), "vevs in": sorted(op.on), "light fields by block": {k: [op.light[cls[k]].shape[1], b] for k, b in blocks.items()}, "lowest allowed degree": res}, indent=0))


if __name__ == "__main__":
    main(int(sys.argv[1]))
