# ruff: noqa: E501
"""Contents with a root rho that has the charge of e: can SU(2)_R x U(1)_X survive step 1, and which exact symmetry survives both steps? (task lr-protected)

Step 1: vevs of Standard Model singlets orthogonal to rho, D = 0 with Fayet-Iliopoulos. Step 2: chi, chi' neutral with weights of rho of opposite sign.
Symmetry: every character of order 2, 3 of the gauge charges with W neutral, equal for the three families after all masses (Case.light of
a2cubed_51_neutrinos_scan.py), 0 on the vevs of both steps. "flat": a point with one component per hidden multiplet exists (proof);
"Cartan": only the linear programme with all components (necessary).
With KIND = L the kept vectors are those with the charges of L and H (four roots: the weak SU(2) sits in an SU(3)) instead of rho.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE WIDE2.json OUT.jsonl [ONLY,..] [KIND = e]
"""

import json
import sys
import time
from collections import Counter

import a2cubed_51_neutrinos_scan as sc
import a2cubed_check_models as cm
import a2cubed_filters_second as se
import a2cubed_lattices as al
import a2cubed_wide_filters as wf
import numpy as np
from a2cubed_check_left import Left
from scipy.optimize import linprog

DATA, U = se.DATA, 432


def contents(wide2):
    """(name, list, reason to look, maker of the Case); only those with roots beyond the Standard Model that carry its charges."""
    for r in map(json.loads, open(DATA / "a2cubed_check.jsonl", encoding="utf8")):
        for k in r["models"]:
            if k["difference with the author's index, all charges"] == 0 and k["roots with some Standard Model charge"] > 8:
                yield f"{r['row']}:{k['order']}:{k['torsion']}", "78", lambda r=r, k=k: sc.Case(r["row"], k["order"], k["torsion"])
    for e in json.loads((DATA / "a2cubed_wide.json").read_text(encoding="utf8"))["models"]:
        if e["roots with SM charge beyond the SM"]:
            yield e["key"], "91" if all(e["passes [P<=18, F3, F4, F5]"]) else "wide", lambda e=e: build(e["key"], e, e["engine (order of planes, torsion)"])
    for e in json.load(open(wide2, encoding="utf8"))["models"]:
        if e["extra vectors"]:
            yield e["key"], "wide2", lambda e=e: build(e["key"], e, (e["order"], e["torsion"]))


def build(key, e, engine):
    b = list(al.cases().values())[int(e["case"])]
    lat = Left(b.kinds, b.code.tolist(), b.perm, b.sign)
    s = wf.Study(lat, {"h": e["432 h"], "s": e["432 s"], "frame": e["432 frame a, b, w, F"]}, *engine, cm.glue_vectors(lat))
    old, cm.models = cm.models, lambda *a: iter([(0, 0, s.mod, s.fr)])
    try:
        return sc.Case(key, 0, 0)
    finally:
        cm.models = old


class Step:
    """Geometry of one content: roots by Standard Model charge, neutral fields by weight of rho."""

    def __init__(self, c, kind="e"):
        self.c, f = c, c.m.f
        g = f.lat.gram
        r = f.roots.astype(float)
        self.r = r
        sm = f.sm.astype(float)
        dyn = np.stack([np.round(2 * (r @ g @ x) / (x @ g @ x)).astype(int) for x in sm], 1)
        y6 = np.round(6 * (r @ g @ np.array(f.y, float)) / U).astype(int)
        self.kind = [(*d, abs(y)) for d, y in zip(dyn.tolist(), y6.tolist(), strict=True)]
        self.is_sm = [abs(y) == 0 and (any(d)) for *d, y in self.kind]
        self.other = Counter(tuple([*map(abs, k[:3]), k[3]]) for k, z in zip(self.kind, self.is_sm, strict=True) if not z and any(k))
        v = np.random.default_rng(3).normal(size=r.shape[1])
        if kind == "e":
            self.rho = [i for i, k in enumerate(self.kind) if k[:3] == (0, 0, 0) and k[3] == 6 and r[i] @ v > 0]
            self.keep = 10                                               # roots left after step 1
        else:                                                            # one of each set {+-rho, +-(rho - w)}: the same weights on weak singlets
            z = [i for i, k in enumerate(self.kind) if (k[0], k[1], abs(k[2]), k[3]) == (0, 0, 1, 3) and r[i] @ v > 0]
            self.rho = [i for i in z if self.kind[i][2] == 1]
            self.rho += [i for i in z if self.kind[i][2] == -1 and not any(np.allclose(r[j] - sm[2], r[i]) or np.allclose(sm[2] - r[j], -r[i]) for j in self.rho)]
            self.keep = 12
        self.q = c.q.astype(float)
        self.g = g
        self.level = [round(2 * U**2 / float(r[i] @ g @ r[i]), 3) for i in self.rho]

    def weight(self, i):
        """Dynkin label under rho of every neutral component."""
        x = self.r[i]
        return {k: int(round(2 * float(self.q[j] @ self.g @ x) / float(x @ self.g @ x))) for k, j in self.c.neutral}

    def cartan(self, on, left):
        """Largest support of D = 0 with Fayet-Iliopoulos on these components: (rank ok, roots left), or None."""
        c = self.c
        if not on or np.linalg.matrix_rank(c.a[on], 1e-8) < c.rk - left:
            return None
        a, n = c.a[on].T, len(on)
        z = linprog(np.r_[-np.ones(n), np.zeros(n + 1)], A_eq=np.c_[a, a, c.t], b_eq=np.zeros(len(a)), bounds=[(0, 1)] * n + [(0, None)] * n + [(1, None)], method="highs")
        if z.status:
            return None
        s = [i for i, x in zip(on, z.x[:n], strict=True) if x > 1e-6]
        return (np.linalg.matrix_rank(c.a[s], 1e-8) == c.rk - left, int((np.abs(c.rootsf @ c.a[s].T).max(1) < 1e-6).sum()), s) if s else None

    def flat(self, even, left, roots, tries=40, rng=None):
        """As Case.flat, with `left` Cartan directions and `roots` roots unbroken; the number of vevs or 0."""
        rng, by = rng or np.random.default_rng(0), {}
        for k, i in even:
            by.setdefault(k[0], []).append(i)
        for _ in range(tries if any(len(v) > 1 for v in by.values()) else 1):
            z = self.cartan([int(rng.choice(v)) for v in by.values()], left)
            if z and z[0] and z[1] == roots:
                return len(z[2])
        return 0


def ops(p, h, el):
    """What a W-neutral family-independent character (Q 0, u -h, d h, e h - l, L l, H_u h) forbids."""
    f = {"udd": h, "QLd": el + h, "LLe": 2 * el + h - el, "LHu": el + h, "QQQL": el, "uude": -2 * h + h + h - el, "Majorana": 2 * (el + h)}
    return [k for k, v in f.items() if v % p]


def study(name, group, make, kind="e"):
    t0 = time.time()
    c = make()
    s = Step(c, kind)
    out = {"name": name, "list": group, "rank": c.rk, "roots": len(s.r), "roots with Standard Model charge": {str(k): v for k, v in s.other.items()}, "fields": dict(Counter(c.name.values())),
           "rho": len(s.rho), "level": s.level, "step 1": []}
    chars = None
    for j, i in enumerate(s.rho):
        w = s.weight(i)
        zero = [(k, x) for k, x in c.neutral if not w[k]]
        a = s.cartan([x for _, x in zero], 5)
        r = {"rho": j, "level": s.level[j], "singlets": len(zero), "chi +, -": [sum(v > 0 for v in w.values()), sum(v < 0 for v in w.values())],
             "Cartan": bool(a and a[0] and a[1] == s.keep), "roots left": a[1] if a else None}
        out["step 1"].append(r)
        if not r["Cartan"] or min(r["chi +, -"]) == 0:
            continue
        r["flat"] = s.flat(zero, 5, s.keep)
        if chars is None:
            chars = [(p, x, h, el) for p in (2, 3) for chi in c.characters(p) for x, h, el in c.light(chi, p) if (h or el) and (p == 2 or tuple(x) < tuple(-x % 3))]
        seen = {}
        for p, x, h, el in chars:
            v = c.co @ x % p
            if p == 3 and (h, el) in ((2, 1), (2, 2), (0, 2), (2, 0)):
                v, h, el = -v % 3, -h % 3, -el % 3
            even = [(k, i) for k, i in c.neutral if not v[i]]
            one, two = [(k, i) for k, i in even if not w[k]], [w[k] for k, _ in even if w[k]]
            t = seen.setdefault(f"Z{p} {sc.KNOWN.get((p, h, el), (h, el))}", Counter())
            t["characters"] += 1
            t["forbids " + " ".join(ops(p, h, el))] = 1
            b = s.cartan([i for _, i in one], 5)
            if not (b and b[0] and b[1] == s.keep):
                continue
            t["step 1 Cartan"] += 1
            if not (any(x > 0 for x in two) and any(x < 0 for x in two)):
                continue
            t["both steps, Cartan"] += 1
            n = s.flat(one, 5, s.keep)
            if n:
                t["both steps, flat"] += 1
                lw = (el + h) % p
                nn = Counter(int(v[i]) for _, i in c.neutral)
                t[f"net N {nn[-lw % p] - nn[lw]}" if lw and p == 3 else "N invariant or odd"] += 1
                r.setdefault("examples", []).append({"p": p, "chi": (x if (c.co @ x % p == v).all() else -x % p).tolist(), "h, l": [h, el], "vevs": n, "invariant": len(even), "chi fields": len(two)})
        r["symmetries"] = {k: dict(v) for k, v in seen.items()}
        r["examples"] = r.get("examples", [])[:400]
    out["seconds"] = round(time.time() - t0)
    return out


def main(wide2, out, only="", kind="e"):
    only = set(filter(None, only.split(",")))
    for name, group, make in contents(wide2):
        if only and name not in only:
            continue
        try:
            z = study(name, group, make, kind)
        except (AssertionError, KeyError, StopIteration, IndexError) as e:
            z = {"name": name, "list": group, "error": repr(e)[:200]}
        with open(out, "a", encoding="utf8") as h:
            h.write(json.dumps(z, default=int) + "\n")
        y = {k: v for k, v in z.items() if k != "step 1"} | {"step 1": [{k: v for k, v in r.items() if k != "examples"} for r in z.get("step 1", [])]}
        print(json.dumps(y, default=int), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
