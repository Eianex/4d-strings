# ruff: noqa: E501
"""One integer programme over ALL sets of vevs of a symmetry class: masses, light cubic top, rank-3 Yukawas, D = 0 and the necessary part of F = 0 (task wide2-filters).

Unknowns: which invariant neutral components are on (any number in a hidden multiplet) and |v|^2. Everything is relaxed towards `possible`, so that `infeasible` holds for every set:
 - D = 0 only for the Cartan part, with the Fayet-Iliopoulos term; root D-terms ignored;
 - masses: a matching of real terms (all rules) with at most K vevs, for every extra pair not eaten by a broken vector; the Q, u and H_u of one cubic coupling are left out (they are the light ones);
 - Yukawas: perfect matching of the enlarged matrices [[Y, M_Q], [M_u, 0]] etc. with at most KY vevs in Y; H_u is that of the cubic coupling, H_d any mixture; an eaten L pair may be missing;
 - F: no F equation of W, cut at degree DEG, has exactly one term that is on (it could not cancel).
The solver is HiGHS (floating point, no certificate). Supports are not truncated. The process stops itself above LIMIT MB.
Run: python wide2_filters_run.py run TREE wide2_filters_joint OUT.jsonl KEY CLASS K KE KY DEG SECONDS WHAT [TOP]
CLASS: number of invariant fields of the class (first character with it), or iN for line N of the characters; KE: K for the e pairs; WHAT: letters of M (masses) U D L (Yukawas) F (F = 0) N (D = 0) m (mu of that H_u absent up to K vevs).
"""

import json
import sys
import time

import a2cubed_51_check_rules as ru
import a2cubed_check_models as cm
import a2cubed_filters_all as al
import a2cubed_filters_protect as pr
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix
from wide2_filters_ceiling import general

NAME = {"Q": "Qb Q", "u": "ub u", "d": "db d", "e": "eb e", "W3": "W3 W3", "octet": "octet octet", "six": "sixb six", "X": "Xb X"}


def minimal(sets):
    """Minimal supports; bit masks."""
    out = []
    for s in sorted(set(sets), key=lambda b: (b.bit_count(), b)):
        if not any(o & s == o for o in out):
            out.append(s)
    return out


class Prog:
    def __init__(self, n):
        self.n, self.c, self.up, self.int = n, [0.0] * n, [1.0] * n, [1] * n
        self.i, self.j, self.v, self.lo, self.hi, self.z = [], [], [], [], [], {}

    def var(self, hi=1.0):
        self.c.append(0.0)
        self.up.append(hi)
        self.int.append(0)
        return len(self.c) - 1

    def add(self, terms, lo, hi):
        for j, v in terms:
            self.i.append(len(self.lo))
            self.j.append(j)
            self.v.append(v)
        self.lo.append(lo)
        self.hi.append(hi)

    def bits(self, b):
        return [k for k in range(self.n) if b >> k & 1]

    def on(self, b):
        """Variable that can only be 1 if all fields of b are on."""
        k = self.bits(b)
        if len(k) == 1:
            return k[0]
        if b not in self.z:
            z = self.z[b] = self.var()
            for i in k:
                self.add([(z, 1), (i, -1)], -np.inf, 0)
        return self.z[b]

    def entry(self, sets):
        x = self.var()
        if 0 not in sets:
            self.add([(x, 1), *((self.on(b), -1) for b in sets)], -np.inf, 0)
        return x

    def match(self, rows, cols, ent, need):
        r, c = {a: [] for a in rows}, {a: [] for a in cols}
        for (a, b), s in ent.items():
            if a in r and b in c and s:
                x = self.entry(s)
                r[a].append(x)
                c[b].append(x)
        for z in (*r.values(), *c.values()):
            if z:
                self.add([(x, 1) for x in z], 0, 1)
        self.add([(x, 1) for z in r.values() for x in z] or [(0, 0.0)], need, np.inf)

    def solve(self, seconds):
        m = coo_matrix((self.v, (self.i, self.j)), shape=(len(self.lo), len(self.c))).tocsr()
        return milp(np.array(self.c), integrality=np.array(self.int), bounds=Bounds(np.zeros(len(self.c)), np.array(self.up)), constraints=LinearConstraint(m, self.lo, self.hi), options={"time_limit": seconds})


def main(out, key, cls, k, ke, ky, deg, seconds, what, top=0):
    k, ke, ky, deg, seconds, t0 = int(k), int(ke), int(ky), int(deg), float(seconds), time.time()
    v, ce = pr.Vac(key), general()
    c, r = v.c, v.ru
    row = json.loads((ru.DATA / "a2cubed_filters_all.json").read_text())[key]
    eaten = row["forces"]["vectors"]
    chars = [(n, chi) for n, s in row["symmetries"].items() for a, z in s.items() if a.startswith("D = 0") and "top" in a and ("net" not in a or n != "B+L-2Y" or int(a.split("net ")[1]) > 0) for chi in z["chi"]]
    for no, (name, chi) in enumerate(chars):
        p = 2 if name == "matter parity" else 3
        val, even = al.even(c, np.array(chi), p)
        if (cls[0] == "i" and no == int(cls[1:])) or (cls[0] != "i" and len(even) == int(cls)):
            break
    else:
        sys.exit("no such class")
    ph, x = ce.phases(c, val, p), {q: int(val[i]) for q, i in c.top.items()}
    tops = [t for t in v.cubic if (x[t[0]], x[t[1]], x[t[2]]) == (ph["Q"], ph["u"], ph["Hu"])]
    q0, u0, hu = tops[int(top)]
    comps = [r.neutral[a] for a, _ in even]
    ix, n = {j: i for i, j in enumerate(comps)}, len(comps)
    f = ru.Finder(r, comps, (max(k, ke, ky, deg if "F" in what else 0) + 1) // 2)

    def sup(ids, a, b):
        """Supports of the terms with a to b vevs."""
        s = []
        for m in range(a, b + 1):
            s += [sum({1 << ix[q] for q in t}) for t in f.terms(ids, m)]
            if m == 0 and s:
                return [0]
        return minimal(s)
    P = Prog(n)
    info = {"key": key, "symmetry": name, "character": no, "invariant": n, "top": [list(z) for z in (q0, u0, hu)], "K, KE, KY, DEG": [k, ke, ky, deg], "what": what}
    if "N" in what:
        a = v.a[[i for _, i in even]].T
        s0 = np.abs(v.t).max()
        y = [P.var(200.0) for _ in range(n)]
        for q, t in zip(a, v.t, strict=True):
            P.add([(y[i], float(z)) for i, z in enumerate(q) if abs(z) > 1e-12] or [(0, 0.0)], -t / s0, -t / s0)
        for i in range(n):
            P.add([(y[i], 1), (i, -200.0)], -np.inf, 0)
    M, need = {}, {}
    for t, o in {**NAME, "L": "H L"}.items():
        ends = [z[0] for z in ru.OPS[o]]
        if not all(r.by.get(z) for z in ends):
            continue
        lr, lc = ru.legs(r, o)
        M[t] = {(i, j): s for i, ci in lr for j, cj in lc if (x[i] + x[j]) % p == 0 and (s := sup([ci, cj], 1, ke if t == "e" else k))}
        need[t] = ([i for i, _ in lr if i != hu], [j for j, _ in lc if (t, j) not in (("Q", q0), ("u", u0))], min(len(lr), len(lc)) - (t == "L") - eaten.get(t, 0))
    if "M" in what:
        for t, z in need.items():
            P.match(*z[:2], M[t], z[2])
    lq, lu, lh = ru.legs(r, "Q u H")
    dq, ld, ll = ru.legs(r, "Q d L")
    l1, l2, le = ru.legs(r, "L L e")
    bar = lambda t: [a for a, _ in ru.legs(r, NAME[t])[0]] if t in M else []  # noqa: E731
    turn = lambda t: {(j, i): s for (i, j), s in M.get(t, {}).items()}  # noqa: E731
    if "U" in what:
        h = next(i for a, i in lh if a == hu)
        e = {(a, b): s for a, i in lq for b, j in lu if (x[a] + x[b] + x[hu]) % p == 0 and (s := sup([i, j, h], 0, ky))}
        P.match([a for a, _ in lq] + bar("u"), [a for a, _ in lu] + bar("Q"), {**e, **turn("Q"), **M.get("u", {})}, len(lq) + len(bar("u")))
    if "D" in what:
        e = {(a, b): s for a, i in dq for b, j in ld if (s := minimal([z for d, h in ll if x[d] == ph["Hd"] and (x[a] + x[b] + x[d]) % p == 0 for z in sup([i, j, h], 0, ky)]))}
        P.match([a for a, _ in dq] + bar("d"), [a for a, _ in ld] + bar("Q"), {**e, **turn("Q"), **M.get("d", {})}, len(dq) + len(bar("d")))
    if "L" in what and ph["L"] != ph["Hd"]:
        rows = [(a, i) for a, i in l1 if x[a] == ph["L"]]
        e = {(a, b): s for a, i in rows for b, j in le if (s := minimal([z for d, h in l2 if x[d] == ph["Hd"] and (x[a] + x[b] + x[d]) % p == 0 for z in sup([i, h, j], 0, ky)]))}
        hs = [a for a, _ in ru.legs(r, "H L")[0] if x[a] == -ph["L"] % p]
        P.match([a for a, _ in rows] + bar("e"), [a for a, _ in le] + hs, {**e, **turn("L"), **M.get("e", {})}, len(rows) + len(bar("e")) - eaten.get("L", 0))
    if "m" in what:
        for b in minimal([s for (i, _), z in M["L"].items() if i == hu for s in z]):
            P.add([(i, 1) for i in P.bits(b)], -np.inf, b.bit_count() - 1)
    eqs = {}
    if "F" in what:
        for m in range(3, deg + 1):
            for t in f.terms([], m):
                for i in set(t):
                    o = list(t)
                    o.remove(i)
                    eqs.setdefault(i, []).append(sum({1 << ix[q] for q in o}))
        for ts in eqs.values():
            z = []
            for b in ts:
                g = P.bits(b)
                a = P.var()
                P.add([(a, 1), *((i, -1) for i in g)], 1 - len(g), np.inf)
                for i in g:
                    P.add([(a, 1), (i, -1)], -np.inf, 0)
                z.append(a)
            for a in z:
                P.add([(q, -1.0 if q == a else 1.0) for q in z], 0, np.inf)
    info |= {"F equations": len(eqs), "F terms": sum(map(len, eqs.values())), "supports": len(P.z), "variables": len(P.c), "rows": len(P.lo), "built s": round(time.time() - t0), "MB": round(cm.memory())}
    print(json.dumps(info), flush=True)
    s = P.solve(seconds)
    info["status"] = {0: "possible", 1: "time", 2: "infeasible"}.get(s.status, str(s.status))
    if s.x is not None:
        on = sum(1 << i for i in range(n) if s.x[i] > 0.5)
        info["set"] = [list(even[i][0]) for i in P.bits(on)]
        info["lone F terms in it"] = sum(sum(b & on == b for b in ts) == 1 for ts in eqs.values())
        info["U(1) left"] = int(c.rk - 4 - np.linalg.matrix_rank(v.a[[even[i][1] for i in P.bits(on)]], 1e-7))
    info |= {"seconds": round(time.time() - t0), "peak MB": round(cm.memory())}
    print({a: b for a, b in info.items() if a in ("status", "set", "lone F terms in it", "U(1) left", "seconds", "peak MB")}, flush=True)
    with open(out, "a", encoding="utf8", newline="\n") as h:
        h.write(json.dumps(info, default=int, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
