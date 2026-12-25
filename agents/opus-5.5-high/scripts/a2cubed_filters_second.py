# ruff: noqa: E501
"""Contents of a2cubed-wide through code that does not use a2cubed_proton_*, wide_* or a2cubed_*_tests (a2cubed-filters, second check).

`scan KEY,..  OUT.jsonl`  every family-independent Z2, Z3 with neutral W, and the Z6 products: a2cubed_51_neutrinos_scan.py on these models;
`wide KEY,..  OUT.jsonl`  the same for order 3 with own counting, W neutral and W charged;
`dump KEY OUT.json`       field list in the format of a2cubed_51_check_fields.json from two extractions (a2cubed_rules, a2cubed_rank_fields)
                          that are compared component by component; the scan's flat characters are kept in "sets" with an exact D = 0 point.
`protective KEY`          D = 0 with every hidden generator for the characters that forbid udd, QQQL and uude.
Shared input: definition and torsion from a2cubed_wide.json and the partition function of a2cubed-check.
"""

import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import a2cubed_51_check_symmetry as sy
import a2cubed_51_neutrinos_models as mo
import a2cubed_51_neutrinos_scan as sc
import a2cubed_check_models as cm
import a2cubed_lattices as al
import a2cubed_rank_fields as rf
import a2cubed_rules as rr
import a2cubed_wide_filters as wf
import numpy as np
from a2cubed_check_left import Left
from scipy.optimize import least_squares, linprog

DATA = Path(__file__).resolve().parents[1] / "data"


def study(key):
    d = json.loads((DATA / "a2cubed_wide.json").read_text(encoding="utf8"))
    e = next(x for x in d["models"] if x["key"] == key)
    b = list(al.cases().values())[int(e["case"])]
    lat = Left(b.kinds, b.code.tolist(), b.perm, b.sign)
    return e, wf.Study(lat, {"h": e["432 h"], "s": e["432 s"], "frame": e["432 frame a, b, w, F"]}, *e["engine (order of planes, torsion)"], cm.glue_vectors(lat))


def case(key):
    if key.isdigit():                                                  # one of the 78 contents: order and torsion of a2cubed_check.jsonl
        r = next(r for r in map(json.loads, open(DATA / "a2cubed_check.jsonl", encoding="utf8")) if r["row"] == int(key))
        k = next(x for x in r["models"] if x["difference with the author's index, all charges"] == 0)
        return sc.Case(int(key), k["order"], k["torsion"]), None
    _, s = study(key)
    old = cm.models
    cm.models = lambda *a: iter([(0, 0, s.mod, s.fr)])                # the scan builds its model through this one call
    try:
        return sc.Case(key, 0, 0), s
    finally:
        cm.models = old


def scan(keys, out):
    for key in keys.split(","):
        t0 = time.time()
        c, _ = case(key)
        z = {"row": key, "pairs": dict(Counter(c.name.values())), "gauge rank": c.rk, **c.study()}
        print(json.dumps(z), f"{time.time() - t0:.0f} s", flush=True)
        with open(out, "a", encoding="utf8") as h:
            h.write(json.dumps(z) + "\n")


class Wide:
    """Characters of order 3 that also act on W: gauge part on the charges, k = 1 on the finite part of the charges of a2cubed_51_neutrinos_models.trivial()."""

    def __init__(self, c):
        self.c = c
        q = sy.Quotient([*c.m.lab.tolist(), sy.W], mo.trivial())
        v = np.array([q.value(x) for x in c.m.lab.tolist()], dtype=object)
        fin = [i for i, d in enumerate(q.div) if d]
        assert len(fin) == 1 and q.div[fin[0]] % 3 == 0, q.div
        w = q.value(sy.W)
        self.t, self.w = (v[:, fin[0]] % 3).astype(int), int(w[fin[0]]) % 3
        free = [i for i, d in enumerate(q.div) if not d]
        assert self.w and not any(w[i] for i in free)
        self.co = (v[:, free] % 3).astype(np.int64)
        self.group = q.div

    def scan(self, k):
        """k = 0: W neutral (again, with all fields counted differently); k = 1: W charged. Three equal families."""
        c = self.c
        w = k * self.w % 3
        co = np.c_[self.co, k * self.t % 3]
        # equal on the components of a multiplet: the steps between components have no charge
        step = [co[i] - co[v[0]] for v in c.at.values() for i in v[1:]]
        eq = np.unique(np.array([*step, co[c.by["Q"][0]]]) % 3, axis=0)
        n = co.shape[1] - 1
        out, cnt = [], Counter()
        # unknown chi in Z3^n with chi.eq[:, :n] = - eq[:, n]
        part = solve3(eq[:, :n], -eq[:, n] % 3)
        if part is None:
            return out, cnt
        ns = sc.nullspace(eq[:, :n].tolist(), 3) if len(eq) else np.eye(n, dtype=int)
        for lo in range(0, 3 ** len(ns), 1 << 15):
            d = np.array(np.unravel_index(np.arange(lo, min(3 ** len(ns), lo + (1 << 15))), (3,) * len(ns))).T
            chi = (d @ ns + part) % 3
            x = (chi @ co[:, :n].T + co[:, n]) % 3

            def cnts(r, x=x):
                y = x[:, c.by[r]] if r in c.by else np.zeros((len(x), 0), int)
                return np.stack([(y == v).sum(1) for v in range(3)], 1)

            def net(a, b):
                return cnts(a) - cnts(b)[:, (w - np.arange(3)) % 3]
            nq, nu, nd, ne, nl = net("Q", "Qb"), net("u", "ub"), net("d", "db"), net("e", "eb"), net("L", "H")
            h = cnts("H")
            ok = np.ones(len(x), bool)
            for z in (nq, nu, nd, ne, nl):
                ok &= (z.max(1) == 3) & (np.abs(z).sum(1) == 3)
            for r in ("W3", "octet"):
                z = cnts(r)
                ok &= ~(z - z[:, (w - np.arange(3)) % 3]).any(1)
            ok &= ~net("six", "sixb").any(1)
            for i in np.flatnonzero(ok):
                q, u, dd, e, ll = (int(z[i].argmax()) for z in (nq, nu, nd, ne, nl))
                hu = (w - q - u) % 3
                hd = (w - q - dd) % 3
                if not h[i][hu] or (ll + e + hd - w) % 3:
                    continue
                f = lambda *z: (sum(z) - w) % 3 == 0  # noqa: E731
                ops = {"udd": f(u, dd, dd), "QLd": f(q, ll, dd), "LLe": f(ll, ll, e), "LHu": f(ll, hu), "QQQL": f(q, q, q, ll), "uude": f(u, u, dd, e), "Majorana": f(ll, ll, hu, hu), "mu": f(hu, hd)}
                name = "forbids " + " ".join(o for o, y in ops.items() if not y)
                even = [(a, j) for a, j in c.neutral if not x[i, j]]
                cnt[name] += 1
                good = len(even) >= c.rk - 4 and np.linalg.matrix_rank(c.a[[j for _, j in even]], 1e-8) == c.rk - 4 and c.flat(even)
                if good:
                    cnt[name + ", flat"] += 1
                    out.append({"k": k, "chi": chi[i].tolist(), "ops": ops, "phases Q u d e L Hu Hd W": [q, u, dd, e, ll, hu, hd, w],
                                "even": [list(a) for a, _ in even]})
        return out, cnt


def solve3(a, b):
    """One solution of a x = b mod 3, or None."""
    m = np.c_[a, b] % 3
    r, piv = 0, []
    for j in range(a.shape[1]):
        i = next((i for i in range(r, len(m)) if m[i, j]), None)
        if i is None:
            continue
        m[[r, i]] = m[[i, r]]
        m[r] = m[r] * m[r, j] % 3
        for i in range(len(m)):
            if i != r:
                m[i] = (m[i] - m[i, j] * m[r]) % 3
        piv.append(j)
        r += 1
    if m[r:, -1].any():
        return None
    x = np.zeros(a.shape[1], int)
    x[piv] = m[: len(piv), -1]
    return x


def wide(keys, out):
    for key in keys.split(","):
        t0 = time.time()
        g = Wide(case(key)[0])
        res = {"row": key, "group": g.group}
        for k in (0, 1):
            f, cnt = g.scan(k)
            res["W charged" if k else "W neutral"] = {"counts": dict(cnt), "flat": [x for x in f if not x["ops"]["udd"] and not x["ops"]["QQQL"] and not x["ops"]["uude"]]}
            print(key, "W charge", k * g.w % 3, dict(cnt), f"{time.time() - t0:.0f} s", flush=True)
        with open(out, "a", encoding="utf8") as h:
            h.write(json.dumps(res, separators=(",", ":")) + "\n")


def full_dflat(c, even, starts=40):
    """D = 0 on the fields `even` in three senses: Cartan only (linear programme), and all hidden generators (least squares from random
    complex starts: smallest |D| found with the Fayet-Iliopoulos vector of size 1, and how many of the broken directions act)."""
    a, n, q = c.a[[i for _, i in even]].T, len(even), [c.q[i].astype(int) for _, i in even]
    u, s, _ = np.linalg.svd(np.c_[a, c.t], full_matrices=False)
    u = u[:, s > 1e-8 * s[0]]
    a, b = u.T @ a, -(u.T @ c.t)
    a, b = a / np.abs(b).max(), b / np.abs(b).max()
    z = linprog(np.zeros(n), A_eq=a, b_eq=b, bounds=(0, None), method="highs")
    res = {"Cartan D = 0": z.status == 0}
    g = c.m.f.lat.gram
    hid = [r.astype(int) for r in c.m.f.roots if all(abs(r @ g @ x) < 1e-6 for x in c.m.f.sm)]
    v = np.random.default_rng(5).normal(size=22)
    pos = [r for r in hid if r @ v > 0]
    key = {tuple(r) for r in pos}
    simple = [r for r in pos if not any(tuple(r - x) in key for x in pos)]
    ops = {tuple(r): np.array([[float(even[i][0][0] == even[j][0][0] and np.array_equal(q[i], q[j] + r)) for j in range(n)] for i in range(n)]) for r in simple}
    while len(ops) < len(pos):
        for r in pos:
            for x in simple:
                k = tuple(r - x)
                if tuple(r) not in ops and k in ops:
                    ops[tuple(r)] = ops[tuple(x)] @ ops[k] - ops[k] @ ops[tuple(x)]
    ops = [o for o in ops.values() if o.any()]

    def f(z):
        w = z[:n] + 1j * z[n:]
        off = [w.conj() @ o @ w for o in ops]
        return np.r_[a @ abs(w) ** 2 - b, np.real(off), np.imag(off)]
    rng, hist = np.random.default_rng(0), []
    for _ in range(starts):
        s = least_squares(f, rng.normal(size=2 * n), max_nfev=2000)
        w = s.x[:n] + 1j * s.x[n:]
        t = np.array([*(a * w), *(o @ w for o in ops), *(o.T @ w for o in ops)])
        hist.append((float(f"{np.sqrt(2 * s.cost):.1e}"), int(np.linalg.matrix_rank(np.c_[t.real, t.imag], 1e-4)), int(np.linalg.matrix_rank(a, 1e-8)) + 2 * len(ops)))
    return res | {"hidden roots that act": 2 * len(ops), "starts with |D| < 1e-6": sum(h[0] < 1e-6 for h in hist), "directions broken in them, most": max((h[1] for h in hist if h[0] < 1e-6), default=0),
                  "of": hist[0][2], "smallest |D|": min(hist)[0]}


def protective(key):
    """D = 0 for every W-neutral character that forbids udd, QQQL and uude, by full_dflat."""
    c = case(key)[0]
    print(key, "hidden multiplets with more than one component", Counter(k[0] for k, _ in c.neutral).most_common(4), flush=True)
    for chi in c.characters(3):
        for x, h, el in c.light(chi, 3):
            if h and el and tuple(x) < tuple(-x % 3):
                v = c.co @ x % 3
                even = [(k, i) for k, i in c.neutral if not v[i]]
                print("  ", sc.KNOWN[3, h, el], "invariant fields", len(even), "one component per multiplet:", c.flat(even, 200), full_dflat(c, even), flush=True)


def dump(key, out):
    e, s = study(key)
    mod, fr = s.mod, s.fr
    a, b = rr.Fields(key, mod, fr), rf.Fields(mod, fr, key)
    comps = [(x["id"], h, x["g"], tuple((q - i * b.sm[0] - j * b.sm[1] - k * b.sm[2]).tolist()), tuple(-v for v in x["rB"]), x["PR"])
             for x in b.mult for h, q in enumerate(x["high"]) for i, j, k in x["smw"]]
    ka = Counter((x.n, x.charge, tuple(x.r.tolist()), tuple((6 * x.pr).tolist())) for x in a.f)
    kb = Counter((g, c, r, pr) for _, _, g, c, r, pr in comps)
    print(key, "components", sum(ka.values()), sum(kb.values()), "difference", sum(((ka - kb) + (kb - ka)).values()), flush=True)
    pool = defaultdict(list)
    for x in a.f:
        pool[x.n, x.charge, tuple(x.r.tolist()), tuple((6 * x.pr).tolist())].append(x)
    fields = []
    for i, h, g, c, r, pr in comps:
        x = pool[g, c, r, pr].pop(0)
        fields.append({"m": i, "h": h, "n": g, "charge": c, "odd": x.odd, "pr": x.pr.tolist(), "ro": x.ro.tolist(), "r": r})
    for (g, c, r, pr), left in pool.items():                           # the second state of zero weight of an octet
        for x in left:
            i, h = next((i, h) for i, h, *z in comps if tuple(z) == (g, c, r, pr))
            fields.append({"m": i, "h": h, "n": g, "charge": c, "odd": x.odd, "pr": x.pr.tolist(), "ro": x.ro.tolist(), "r": r})
    f = b.lat
    res = {"note": f"content {key} of a2cubed-wide: same format as a2cubed_51_check_fields.json", "gram": np.round(f.gram).astype(int).tolist(),
           "sm roots a, b, w": b.sm.tolist(), "roots": b.roots.tolist(), "6Y functional (6 q gram y / 432)": [round(float(v), 9) for v in b.y],
           "rank": int(b.spec.gauge[(0,) * 22]), "right roots of dbar X (even; odd), twelfths": [[e.tolist(), o.tolist()] for e, o in a.s], "flip": bool(b.flip),
           "sets": [], "fields": fields}
    Path(out).write_text(json.dumps(res, default=int).replace('{"m"', '\n{"m"') + "\n")


if __name__ == "__main__":
    {"scan": scan, "wide": wide, "dump": dump, "protective": protective}[sys.argv[1]](*sys.argv[2:])
