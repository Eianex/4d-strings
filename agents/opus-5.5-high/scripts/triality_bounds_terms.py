# ruff: noqa: E501
"""All real terms of one class of characters, written to a file (triality-bounds): the solvers read it and need neither the engine nor the rules, which keeps them small.

Rules, supports and W: those of protected_two_real.Terms and protected_two_fzero.superpotential; only the enumeration is done in pieces (Orders, split), with the same result. Several components of one hidden multiplet may be on.
File: `vevs` (invariant neutral components), `q`, `t` (exact integer charges and trace, independent columns), `r` (6 r_B), `mult`, `roots` (vevs that break each hidden root), `types` {type: names},
`eaten` {type: pairs}, `light` (phases), `entries` {"a b" or "a b c": [[order, bit mask of vevs], ...]} without redundant supports, `W` [[powers as {vev: n}]], `cubic` (Q, u, H_u).
Yukawas only with H_u and H_d (third field) of the charge of the light ones. Run: python FILE DEFS.json a2cubed_wide.json CLASSES.json OUTDIR K DEG KEY:CLASS ...
      K = masses[,Yukawas][,Q=8]; CLASSES of KEY = point N of a scan file if it is a .jsonl.
"""

import itertools
import json
import os
import sys
import time
from collections import Counter

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import numpy as np
import protected_two_fzero as fz  # it also makes room for more than six vevs in pv.Vacuum
import protected_two_real as re2
import protected_two_sets as p2
import wide_proton_scan as ws
import wide_proton_set as st

PART = 1 << 12


def split(st, base, goal, k, top=4):
    """The monomials of a2cubed_rank_tests.Study.monomials with exactly k vevs, in small pieces and without repetition: k = c + a + b sorted, a and b at most `top` vevs. Any k up to 13."""
    with np.errstate(over="ignore"):
        t = np.int64(np.asarray(goal, np.int64) @ st.h)
        b = min(top, k - k // 2)
        a = min(top, k - b)
        (sa, ia), (sb, ib), o = st.S[a], st.S[b], st.O[b]
        so = sb[o]
        for c in itertools.combinations_with_replacement(range(len(st.v)), k - a - b):
            tc = t - sum((st.h1[i] for i in c), np.int64(0))
            lo0 = 0 if not c else int(np.searchsorted(ia[:, 0], c[-1])) if a else 0  # rows of ia are in lexicographic order
            for i0 in range(lo0, len(sa), PART):
                w = tc - sa[i0 : i0 + PART]
                lo = np.searchsorted(so, w)
                n = np.searchsorted(so, w, "right") - lo
                if not n.any():
                    continue
                x = np.repeat(np.arange(len(w)), n)
                y = o[np.arange(len(x)) - np.repeat(np.cumsum(n) - n, n) + np.repeat(lo, n)]
                x += i0
                if a and b:
                    z = ia[x, -1] <= ib[y, 0]
                    x, y = x[z], y[z]
                z = np.hstack([np.tile(np.array(c, np.int32).reshape(1, -1), (len(x), 1)), ia[x], ib[y]]).astype(np.int64)
                if len(z):
                    yield from map(tuple, z[st.srp(base, z)].tolist())


class Orders(re2.Terms):
    """re2.Terms order by order: a monomial that contains a support already found is skipped before its coefficient is computed. Same result."""

    first = False

    def __init__(self, m):
        super().__init__(m, 4)
        self.mult, st = list(range(len(m.vev))), self.v.st
        st.h1 = st.S[1][0][np.argsort(st.S[1][1][:, 0])]
        for _ in range(2):  # products of three and four vevs, in lexicographic order, without the lists of Python tuples of protected_two_all_on.deeper
            i = st.S[-1][1]
            n = len(st.v) - i[:, -1]
            x = np.repeat(np.arange(len(i)), n)
            last = (np.arange(len(x)) - np.repeat(np.cumsum(n) - n, n) + i[x, -1]).astype(np.int32)
            i = np.column_stack([i[x].astype(np.int32), last])
            with np.errstate(over="ignore"):
                st.S.append((st.h1[i].sum(1), i))
            st.O.append(np.argsort(st.S[-1][0], kind="stable"))

    def __call__(self, ids, kmax, kmin=0):
        v, f, comp = self.v, self.m.f, self.m.g.comp
        c = [comp[i] for i in ids]
        base, hs, q = tuple(a for a, _ in c), tuple(h for _, h in c), None
        if len(ids) == 2:
            q = [f.mult[c[0][0]]["high"][c[0][1]], f.mult[c[1][0]]["low"][c[1][1]]]
            goal = -(q[0] + q[1])
        else:
            p = sum(f.mult[a]["perp"][h] for a, h in c)
            if (p % 6).any():
                return []
            goal = -(p // 6)
        out = []
        for k in range(kmin, kmax + 1):
            new = set()
            for t in split(v.st, base, goal, k):
                s = frozenset(t)
                if s in new or any(r <= s for _, r in out):
                    continue
                if (t or q is not None or v.st.sm_n(base, hs)) and v.term(base, hs, t, q):
                    new.add(s)
                    if self.first:
                        return [(k, s)]
            out += [(k, s) for s in new if not any(r < s for r in new)]
        return sorted(out, key=lambda z: (z[0], len(z[1]), sorted(z[1])))


NAMES = {"Q": ps.Q, "u": ps.U, "d": ps.D, "L": ps.L, "e": ps.E, "Hu": ps.HU, "Qb": ps.bar(ps.Q), "ub": ps.bar(ps.U), "db": ps.bar(ps.D), "eb": ps.bar(ps.E)}


def setup(defs, wide, classes, key, c):
    n, x = next((n, x) for n, x in enumerate(ws.definitions(wide, defs)) if x["key"] == key)
    rf.FULL, rf.EVEN, rf.ODD = rf.sums()
    f = st.rf.load(defs, n, *x["engine (order of planes, torsion)"])
    g = ps.Group(f)
    m = st.model(f, g, key)
    if classes.endswith("l"):
        at = {tuple(q): j for j, q in enumerate(g.comp)}
        r = next(json.loads(v) for v in open(classes, encoding="utf8") if key in v)
        m.symmetry(pv.kept(g, [g.s.index(at[tuple(q)]) for q in r["points"][c]["set"]]))
    else:
        m.symmetry([(json.load(open(classes, encoding="utf8"))[key][c]["chi"], 3)])
    return m


def light(m):
    """Phases of the light fields: the option of highest grade (only one for the symmetries used here)."""
    import wide_proton_six as wx

    o = wx.best(m.g.test(m.gens), [n for _, n in m.gens])
    return {k: tuple(o["phases"][k]) for k in ("Hu", "Hd")} | {k: tuple(o["phases"][k][0]) for k in "QudLe"}


def main(defs, wide, classes, out, kk, deg, *which):
    fz.watch(float(os.environ.get("CAP", 118)))
    km, ky = (int(v) for v in ([v for v in kk.split(",") if "=" not in v] * 2)[:2])
    more = {v.split("=")[0]: int(v.split("=")[1]) for v in kk.split(",") if "=" in v}
    deg = int(deg)
    for w in which:
        t0, (key, c) = time.time(), w.split(":")
        m = setup(defs, wide, classes, key, int(c))
        s, bit = (lambda ty, m=m: co.sets(m, ty)), lambda q: sum(1 << i for i in q)
        lt = light(m)
        cub = m.cubic_up()  # before Terms, which enlarges the tables
        t = Orders(m)
        ent = {}

        def put(ids, k, t=t, m=m, ent=ent, bit=bit):
            if m.ok(*ids):
                z = t(ids, k)
                if z:
                    ent[" ".join(m.name(i) for i in ids)] = [[o, bit(q)] for o, q in z]

        for ty, a in (*re2.MASS.items(), ("L", ps.L)):
            for i, j in itertools.product(s(ps.bar(a)), s(a)):
                put((i, j), more.get(ty, km))
        print(key, c, "invariant", len(m.vev), "masses", len(ent), sum(map(len, ent.values())), f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
        hu, hd = [i for i in s(ps.HU) if m.ph[i] == lt["Hu"]], [i for i in s(ps.L) if m.ph[i] == lt["Hd"]]
        for a, b, h in (*itertools.product(s(ps.Q), s(ps.U), hu), *itertools.product(s(ps.Q), s(ps.D), hd), *((a, b, h) for a, b, h in itertools.product(s(ps.L), s(ps.E), hd) if a != h)):
            put((a, b, h), ky)
        print("   with Yukawas", len(ent), sum(map(len, ent.values())), f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
        pw = [Counter(q) for d in range(3, deg + 1) for q in split(t.v.st, (), np.zeros(22, int), d) if t.v.term((), (), q, [])]
        print("   W by degree", dict(sorted(Counter(sum(q.values()) for q in pw).items())), f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
        rec = {"key": key, "class": int(c), "K": [km, ky], "more": more, "deg": deg, "chi": [[[int(v) for v in x], int(n)] for x, n in m.gens], "vevs": [m.name(i) for i in m.vev], "mult": [int(m.g.comp[i][0]) for i in m.vev],
               "q": [[int(m.q[i][k]) for k in m.col] for i in m.vev], "t": [int(m.t[k]) for k in m.col], "r": [[int(v) for v in m.r[i]] for i in m.vev], "roots": p2.breaking(m),
               "types": {k: [m.name(i) for i in s(a)] for k, a in {**NAMES, "W": re2.W3, "8": re2.MASS["8"]}.items()}, "eaten": {k: int(m.g.eat_type.count(a)) for k, a in NAMES.items()},
               "phase": {m.name(i): list(map(int, m.ph[i])) for i in range(len(m.g.comp)) if m.g.type[i] != ps.ONE}, "light": lt, "Hu": [m.name(i) for i in hu], "Hd": [m.name(i) for i in hd],
               "charge": {m.name(i): [[int(m.q[i][k]) for k in m.col], [int(v) for v in m.r[i]]] for i in range(len(m.g.comp)) if m.g.type[i] != ps.ONE},
               "cubic": [[m.name(i) for i in q] for q in cub], "entries": ent, "W": [{str(a): int(b) for a, b in q.items()} for q in pw]}
        name = f"{out}/{key}_{c}_K{km}{ky}_W{deg}.json"
        json.dump(rec, open(name, "w", encoding="utf8", newline="\n"), separators=(",", ":"))
        tops = [q for q in cub if (m.ph[q[0]], m.ph[q[1]], m.ph[q[2]]) == (lt["Q"], lt["u"], lt["Hu"])]
        print("   cubic", rec["cubic"], "inside the light charges", [[m.name(i) for i in q] for q in tops], "eaten", {k: v for k, v in rec["eaten"].items() if v}, os.path.getsize(name) // 1024, "KB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
