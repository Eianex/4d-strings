# ruff: noqa: E501
"""Sets of fields inside an R class of M14 with F and D under control to a degree and as many massive pairs as possible, masses of up to K vevs (task m14-vacuum, step 2).

controlled_sets_lead.py with the mass products of 5 and more vevs listed on the fields of the class only (over all neutral fields they do not fit in memory).
F terms above degree TOP are not looked at: they are the size of the supersymmetry breaking that is left, m_S ~ 0.2^(TOP) M_s / M_P units.
Run: python FILE LABELS.pkl CLASSES.pkl CLASS K T TOP SECONDS LEAD OUT.jsonl [WHOLE] [MUST] [H_u] [FAMILIES] [LATE] [LIMIT] [WHOLE NUMBERS]     WHOLE as in controlled_sets_lead.py; MUST: blocks where every pair is asked to weigh, e.g. Qd; H_u: light Higgs field; FAMILIES: vevs for full up, down and lepton matrices, asked as well; LATE: class 61 only, the Q and d pairs that no set reaches early must have a charge-neutral product of at most LATE vevs, 14d or 14Q for one kind only (H_u = '-': none chosen)
"""

import inspect
import json
import pickle
import sys
import textwrap
import time

import controlled_sets_classes as cc
import controlled_sets_support as cs
import numpy as np

CHANGES = {
    "solve": [("want - (slack or 0)", "want - (0 if k in self.must else (slack or 0))"), ("    cost = {}\n", "    cost = {}\n    var = self.reach(rows, var, at)\n"),
              ("b0, b1 = np.zeros(var), np.ones(var)", "b0, b1 = np.zeros(var), np.ones(var)\n    for v, q in self.most_of.items():\n        b1[v] = q\n        integ[v] = self.whole")],
    "lazy": [("max(5, min(60, ", "max(5, min(self.limit, ")],
}
PATCH = {}
for name, ch in CHANGES.items():
    src = textwrap.dedent(inspect.getsource(getattr(cs.Search, name)))
    for old, new in ch:
        assert src.count(old) == 1
        src = src.replace(old, new)
    exec(src, cs.__dict__, PATCH)  # noqa: S102


class Search(cs.Search):
    solve, lazy = PATCH["solve"], PATCH["lazy"]                   # the blocks of MUST need every pair
    late, longest, whole, limit = [], 14, 1, 60                   # LATE: [[[entry, ...], ...], ...] masses asked at any order: in each item one of the lists of entries (pairs of fields)

    def reach(self, rows, var, at):
        """Numbers n_i <= 6 (field on) of vevs, LONGEST in all, that cancel the gauge charges of every entry asked in LATE."""
        self.most_of = {}
        g, neu = self.ct.m.gauge, self.ct.neu
        use = np.flatnonzero(np.abs(g[neu]).any(0))
        for item in self.late:
            pick = []
            for entries in item:
                z, var = var, var + 1
                pick.append((z, 1))
                for x, y in entries:
                    n0, var = var, var + len(at)
                    for i in at.values():
                        self.most_of[n0 + i] = 6
                        rows.append(([(n0 + i, 1), (i, -6)], -np.inf, 0))
                    rows.append(([(n0 + i, 1) for i in range(len(at))], -np.inf, self.longest))
                    for c in use:
                        q = g[x, c] + g[y, c]
                        it = [(n0 + i, float(g[neu[p], c])) for p, i in at.items() if g[neu[p], c]]
                        rows.append((it + ([(z, float(q))] if q else []), 0, 0))
            rows.append((pick, 1, np.inf))
        return var

    def __init__(self, labels, most, rec, must=""):
        super().__init__(labels, min(most, 4))
        self.must = set(must)
        self.most, c, neu = most, self.c, self.ct.neu
        keep, tab = c.v, c.tab
        c.v, c.tab, on = [int(neu[i]) for i in rec["on"]], {}, rec["on"]
        for k, (a, b) in self.ct.blocks.items():
            t = self.tb.mass[k][3]
            for i, x in enumerate(a):
                for j, y in enumerate(b):
                    for n in range(5, most + 1):
                        e = [(n, cc.bits(on[q] for q in r), tuple(int(on[q]) for q in r)) for r in c.terms([x, y], n)]
                        if e:
                            t.setdefault((i, j), []).extend(e)
        c.v, c.tab = keep, tab


def families(s, rec, hu, most):
    """Matchings for the three families as further blocks: up with the heavy Q (4 Q of the class of the light ones against 3 u and the anti-Q that takes one away), down, and the leptons
    (two L of the class that pairs with H_u against the e of their class, one of the other class).  H_d is any L of its class: K decides the mixture."""
    c, m, b = s.c, s.ct.m, s.ct.m.lattice(s.ct.neu[rec["on"]])
    red = lambda *j: cs.reduce(b, sum(m.x[i] for i in j))  # noqa: E731
    t, zero, no = cs.reduce(b, m.t), cs.reduce(b, 0 * m.t), c.name.index
    st = {ty: [j for j, z in enumerate(m.type) if z == ty] for ty in ("Q", "Qb", "u", "d", "L", "e")}
    h = no(hu)
    q = [j for j in st["Q"] if red(j, st["u"][0], h) == t]
    hd = [j for j in st["L"] if red(j, h) == zero]
    partner = [j for j in st["L"] if red(j, h) == t]
    other = [j for j in st["L"] if j not in hd and j not in partner]
    qb = [j for j in st["Qb"] if red(q[0], j) == t]
    assert len(q) == 4 and len(qb) == 1 and len(hd) == 3 and len(partner) == len(other) == 2, (q, qb, hd, partner, other)
    keep, tab, on = c.v, c.tab, rec["on"]
    c.v, c.tab = [int(s.ct.neu[i]) for i in on], {}

    def block(rows, cols, fields, off):
        e = {}
        for i, x in enumerate(rows):
            for j, y in enumerate(cols):
                v = [(n, cc.bits(on[z] for z in r), tuple(int(on[z]) for z in r)) for f in fields(x, y) if red(*f) == t for n in range(most + 1) for r in c.terms(f, n)]
                if v:
                    e[i, j] = v
        return len(rows), len(cols), off, e

    out = {
        "up": block(q, [*st["u"], *qb], lambda x, y: [[x, y, h]] if y in st["u"] else [[x, y]], 0),
        "down": block(q, st["d"], lambda x, y: [[x, y, z] for z in hd], 1),
        "lep": block(partner, st["e"], lambda x, y: [[z, x, y] for z in hd], 0),
        "tau": block(other, st["e"], lambda x, y: [[z, x, y] for z in hd], 1),
    }
    c.v, c.tab = keep, tab
    print("families", {k: (v[0], v[1], v[2], {(i, j): min(z[0] for z in x) for (i, j), x in v[3].items()}) for k, v in out.items()}, flush=True)
    return out


def main(labels, classes, which, k, t, top, seconds, lead, out, whole=0, must="", hu=None, fam=0, late=0, limit=60, whole_n=1):
    with open(classes, "rb") as h:
        rec = pickle.load(h)[int(which)]
    t0 = time.time()
    s = Search(labels, int(k), rec, must)
    count = int(np.linalg.matrix_rank(s.ct.dq, tol=1e-7))
    s.strict, s.lead = False, int(lead)
    nm = [s.c.name[j] for j in s.ct.neu]
    s.setup(rec)
    s.deep, s.least = int(whole) >= 2, 0
    s.turn = int(whole) == 3
    hu = None if hu == "-" else hu
    if hu:                                                        # this H_u, with a cubic top, gets no mass product to K vevs and stays out of the matching
        s.strict, s.tops = True, [z for z in s.tops if z[2] == hu and z[3] == 0][:1]
        i = s.ct.blocks["L"][0].index(s.c.name.index(hu))
        for (a, b), v in s.mass["L"][3].items():
            if a == i:
                for _, _, r in v:
                    s.eq[("mu", b), tuple(r)] = 0                 # degree 0: never balanced
    if int(fam):
        s.mass = {**s.mass, **families(s, rec, hu, int(fam))}
        s.must |= {"up", "down", "lep", "tau"}
    late, kinds = int(str(late).rstrip("Qd")), str(late).lstrip("0123456789") or "Qd"
    if late:
        no = s.c.name.index
        two = lambda a, b: [[(no(a[0]), no(b[0])), (no(a[1]), no(b[1]))], [(no(a[0]), no(b[1])), (no(a[1]), no(b[0]))]]  # noqa: E731
        s.late = [two(("77.0", "90.1"), ("19.0", "47.0"))] * ("Q" in kinds) + [two(("46.0", "51.0"), ("25.0", "74.0")), [[(no("70.0"), no("53.1"))]]] * ("d" in kinds)
        s.longest, s.limit, s.whole = late, int(limit), int(whole_n)
    want = sum(max(a - e - (q == "L"), 0) for q, (a, _, e, _) in s.mass.items())
    print("tables", {q: sum(map(len, v[3].values())) for q, v in s.mass.items()}, "wanted", want, f"{time.time() - t0:.0f} s", flush=True)
    o = {"key": s.c.d["key"], "class": int(which), "wanted": want, "K": int(k), "T": float(t), "top": int(top), "lead": int(lead), "deep": s.deep, "must": must, "light H_u": hu, "families to vevs": int(fam), "late masses to vevs": late, "late kinds": kinds if late else ""}
    while True:
        st, q, rounds = s.lazy(-1, int(top), float(t), float(seconds), slack=99, count=count)
        if not q or not s.ct.leftover(q[0])[1]:
            break
        g = s.ct.dq                                               # a U(1) is left: one more field outside the span of these
        _, w, u = np.linalg.svd(g[q[0]])
        u = u[int((w > 1e-7).sum()) :]
        s.cuts.append(([], [(z,) for z in rec["on"] if np.abs(u @ g[z]).max() > 1e-7]))
        print("  U(1) left, pairs", sum(map(len, q[2].values())), "one of", len(s.cuts[-1][1]), "more", f"{time.time() - t0:.0f} s", flush=True)
    o |= {"result": st, "rounds": rounds, "cuts": len(s.cuts)}
    if q:
        o |= {"pairs": sum(map(len, q[2].values())), "bound": round(-q[3][1] / 4.6, 2), "vevs of the masses": q[2], "equations": sorted(s.c.name[j] for j in q[4]), "on": [nm[z] for z in q[0]],
              "size": [float(x) for x, z in zip(q[1], rec["on"], strict=True) if z in set(q[0])], "U(1) left": s.ct.leftover(q[0])}
    o["seconds"] = round(time.time() - t0)
    print({a: b for a, b in o.items() if a not in ("on", "size")}, flush=True)
    with open(out, "a") as h:
        h.write(json.dumps(o) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
