# ruff: noqa: E501
"""Final check of a protected set (a2cubed-51): exact D = 0, integer covector, and the order of EVERY mass and Yukawa entry at any number of
vevs (up to 40), by one small integer programme for each entry: charges, sectors (6, 3), H-momentum r_B, kept group. The rules on P_R and on
the reversed momentum are checked on the terms found (P_R) or not at all beyond seven vevs, so orders above 7 are lower bounds.
Run: python FILE VACUA.jsonl LINE TABLE.npz SETS.jsonl OUT.json NUMBER [H_u index, -1 = first] [N:c1,c2,... character]
"""

import json
import sys
import time

import a2cubed_51_anneal as an
import a2cubed_51_cone as cone
import a2cubed_51_sets as cs
import a2cubed_proton_vacuum as pv
import numpy as np
from a2cubed_51_cone import L
from scipy.optimize import Bounds, LinearConstraint, milp


class Order:
    """Least number of vevs of a term."""

    def __init__(self, m, on, top=40):
        self.m, self.on, self.top = m, on, top
        f = m.f
        self.g = np.array([f.mult[i]["g"] for i, _ in m.g.comp])
        n = len(on)
        z = np.zeros((m.qf.shape[1], 5))
        self.a = np.vstack([np.c_[m.qf[on].T, z], np.c_[self.g[on].T, np.array([[-6, 0], [0, -3]]), np.zeros((2, 3))], np.c_[m.r[on].T, np.zeros((3, 2)), 6 * np.eye(3)]])
        self.b = Bounds(np.r_[np.zeros(n), [-40, -40, 0, 0, 0]], np.r_[np.full(n, top), [80, 80, 60, 60, 60]])
        self.c = np.r_[np.ones(n), np.zeros(5)]

    def __call__(self, ids):
        m, ids = self.m, list(ids)
        if not m.ok(*ids):
            return an.NO, None
        rhs = np.r_[-m.qf[ids].sum(0), -self.g[ids].sum(0), -m.r[ids].sum(0) - 6]
        tol = np.r_[np.full(m.qf.shape[1], 1e-7), np.zeros(5)]
        z = milp(self.c, constraints=[LinearConstraint(self.a, rhs - tol, rhs + tol), LinearConstraint(self.c[None], 0, self.top)], integrality=np.ones(len(self.c)), bounds=self.b, options={"time_limit": 5})
        if z.x is None:
            return (an.NO if z.status == 2 else 41.0), None
        x = np.round(z.x[: len(self.on)]).astype(int)
        assert not (sum(int(k) * m.q[i] for k, i in zip(x, self.on, strict=True)) + sum(m.q[i] for i in ids)).any()
        return float(x.sum()), x


def full(m, d, s, on, mask):
    """Tables of d completed with the entries beyond K; returns the orders of a2cubed_51_anneal.Score with them."""
    o, extra, t0 = Order(m, on), {}, time.time()
    pos = d.pos
    old = d.tm

    def fill(key, tuples):
        at, k, x = old.get(key, (np.zeros((0, len(tuples[0][0])), np.int16), np.zeros(0, np.int8), np.zeros(0, np.uint64)))
        have = {tuple(v) for v in at[(x & ~mask) == 0].tolist()}
        new = []
        for idx, ids in tuples:
            if idx in have or (key in ("W-W", "L-L-e") and (idx[1], idx[0], *idx[2:]) in have):
                continue
            v, _ = o(ids)
            if v < 40.5:
                new.append((idx, max(v, d.K + 1)))
        extra[key] = len(new)
        if new:
            old[key] = (np.vstack([at, np.array([i for i, _ in new])]), np.r_[k.astype(float), [v for _, v in new]], np.r_[x, np.zeros(len(new), np.uint64)])

    def two(a, b):
        return [((i, j), (x, y)) for i, x in enumerate(pos[a]) for j, y in enumerate(pos[b]) if m.ok(x, y)]

    for a, b in (("H", "L"), ("e", "eb"), ("d", "db"), ("u", "ub")):
        if pos[a] and pos[b]:
            fill(f"{a}-{b}", two(a, b))
    ls = [j for j in range(len(pos["L"])) if d.even[s.h, j]]
    h = pos["H"][s.h]
    fill("H-Q-u", [((s.h, i, j), (h, x, y)) for i, x in enumerate(pos["Q"]) for j, y in enumerate(pos["u"]) if m.ok(h, x, y)])
    fill("L-Q-d", [((c, i, j), (pos["L"][c], x, y)) for c in ls for i, x in enumerate(pos["Q"]) for j, y in enumerate(pos["d"]) if m.ok(pos["L"][c], x, y)])
    fill("L-L-e", [((c, i, j), (pos["L"][c], x, y)) for c in ls for i, x in enumerate(pos["L"]) if i != c for j, y in enumerate(pos["e"]) if m.ok(pos["L"][c], x, y)])
    big, an.BIG = an.BIG, an.NO
    out = s.orders(np.array([bool(int(mask) >> k & 1) for k in range(d.n)]))
    an.BIG = big
    return out, extra, round(time.time() - t0)


def main(path, line, table, sets, out, number, hu=-1, *chi):
    """hu: index of the light H_u in the list H of the table (-1: the first with a cubic top). chi: "N:c1,c2,..." a character of the label group in place of the group kept by the vacuum of that line."""
    r = cone.vacua(path)[int(line)]
    m = cone.Model(r["row"])
    m.symmetry([(np.array([int(v) for v in c.split(":")[1].split(",")], dtype=object), int(c.split(":")[0])) for c in chi] or pv.kept(m.g, cone.positions(m, r)))
    at = {tuple(map(int, c)): i for i, c in enumerate(m.g.comp)}
    res, seen = [], set()
    for z in sorted((json.loads(x) for x in open(sets, encoding="utf8")), key=lambda z: z["value"]):
        if str(z["set"]) in seen or len(res) >= int(number):
            continue
        seen.add(str(z["set"]))
        d = an.Data(table)
        s = an.Score(d, None if int(hu) < 0 else int(hu))
        on = [at[tuple(c)] for c in z["set"]]
        p = [m.neutral.index(i) for i in on]
        h = d.pos["H"][s.h]
        ls = [j for j in cone.sets(m, L) if m.ok(h, j)]
        y, cv = pv.exact(m.g, p), cs.covector(m, on, [(h, j) for j in ls])
        a = np.array([c in z["set"] for c in d.z["vev"].tolist()])
        o, extra, sec = full(m, d, s, on, s.mask(a))
        e = {"row": m.row, "vevs": len(on), "set": z["set"], "|v|^2": y and [str(v) for v in y], "covector (charges, planes)": cv and [str(v) for v in cv], "columns": m.col,
             "extra roots": pv.roots_left(m.g, p), "group kept": [n for _, n in pv.kept(m.g, p)], "orders": o, "natural forces": [an.natural(o), an.natural(o, 1e10), an.natural(o, 1e12)],
             "Majorana or L L H H": "forbidden by the kept Z3"}
        res.append(e)
        print(json.dumps({k: v for k, v in e.items() if k not in ("set", "|v|^2", "covector (charges, planes)", "columns")}, default=float), "| exact D", y is not None, "covector", cv is not None, "| entries beyond K", extra, sec, "s", flush=True)
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump(res, fo, default=float, indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
