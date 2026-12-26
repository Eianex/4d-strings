# ruff: noqa: E501
# isort: skip_file
r"""wide-check-all: the tests of wide_check.py and wide_check_flat.py on ONE content of a2cubed_wide.json or wide2.json; one line per content in OUT.jsonl.

wide_check.py and wide_check_flat.py (local-wide-check @ b8e38125) and lr_check_engine.py (local-lr-check @ 546701dc) are used from PYTHONPATH; the only change is in wide_check_all_engine.py.
New here: definitions of wide2.json, the bounded search for a replacement point (steps 1 to 3 of the report), one record per content.
Run: python FILE WIDE.json|WIDE2.json KEY FIELDS.json OUT.jsonl      WIDE.json is always needed for the lattices: set WIDE=path if the list is wide2.json
"""

import json
import os
import sys
import time
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import wide_check_all_engine  # noqa: F401  must come before wide_check
import wide_check as wc
import wide_check_flat as wf
from scipy.optimize import linprog

D = wc.D


def definition(path, key):
    d = json.loads(Path(path).read_text(encoding="utf8"))
    m = next(x for x in d["models"] if x["key"] == key)
    cases = d.get("cases") or json.loads(Path(os.environ["WIDE"]).read_text(encoding="utf8"))["cases"]
    return cases[str(m["case"])], m


class Search(wf.Point):
    """Steps 2 and 3. A field is (tag, multiplet, copy); every copy takes one component, so E_alpha sends different vevs to different states."""

    def fields(self, q, sector):
        """As in wide_check_flat.py; if that finds nothing because an octet and a triplet share the charge, the singlets are what is left after their zero weights."""
        out = super().fields(q, sector)
        if not out:
            c, n = self.c, Counter((wf.tag(s), s["q"]) for s in self.c.st)
            for z in {t for t, p in n if p == q}:
                k = n[z, q] - sum(n[z, tuple((np.array(q) + r).tolist())] for r in (c.a, c.b, c.w))
                out += [(z, i) for i in range(k)]
        return out

    def multiplets(self):
        c, count = self.c, Counter((wf.tag(s), s["q"]) for s in self.c.st)
        fields = {}
        for z, q in count:
            fields.setdefault(z, set()).add(q)
        out = []
        for z, qs in fields.items():
            for m in self.connected(qs):  # whole gauge multiplets, Standard Model weights included
                ok = [q for q in m if any(q) and not c.labels(np.array(q)).any() and not any(tuple((np.array(q) + r).tolist()) in qs for r in (c.a, c.b, c.w))]
                if ok:
                    out.append((z, sorted(ok), min(count[z, q] for q in ok)))
        return out

    def split(self, tries=200, seed=1):
        c, rng = self.c, np.random.default_rng(seed)
        t = c.q.astype(object).sum(0)
        base, g = np.array(wc.le.hnf(c.q.tolist()), dtype=object), c.g.astype(object)
        mult = [(z, m) for z, m, n in self.multiplets() for _ in range(n)]
        for k in range(tries):
            q = [m[rng.integers(len(m))] for _, m in mult]
            on = largest(np.array(q, dtype=object) @ g @ base.T, -(t @ g @ base.T))
            if on is None or c.rank - rank([q[i] for i in on[0]]) != 4 or len(self.roots_left([(q[i], mult[i][0]) for i in on[0]])) != 8:
                continue
            x = wf.exact((np.array(q, dtype=object) @ g @ base.T)[on[0]], -(t @ g @ base.T), on[1])
            if x is None:
                continue
            p = [(q[i], mult[i][0], z) for i, z in zip(on[0], x, strict=True)]
            s = sum((z * np.array(v, dtype=object) for v, _, z in p), np.zeros(22, dtype=object))
            assert not any(s + t) and min(x) > 0
            left = self.roots_left([(v, z) for v, z, _ in p])
            assert all(c.is_sm(r) for r in left)
            return {"draw": k, "point": [{"charge": [y // 2 for y in v], "|v|^2": str(x), "sector": sector(z)} for v, z, x in p]}
        return None

    def roots_left(self, pick):
        c, out = self.c, []
        for r in c.roots:
            if not any(int(c.ip(np.array(q), r)) or tuple((np.array(q) + r).tolist()) in self.by[z] or tuple((np.array(q) - r).tolist()) in self.by[z] for q, z in pick):
                out.append(r)
        return out

    def root_terms(self, need):
        """D of each hidden root when two vevs share a multiplet: one term |v_i||v_j| c per pair, c^2 = 1 (doublets) or 2 (triplet weights).
        With free phases the sum can vanish only if no term exceeds the sum of the others (polygon rule); a lone term never vanishes."""
        c, by = self.c, {}
        for i, j in need:
            r = np.array(self.q[i]) - np.array(self.q[j])
            k = max(tuple(r.tolist()), tuple((-r).tolist()))
            lab = abs(Fr(2 * int(c.ip(np.array(self.q[i]), r)), int(c.ip(r, r))))
            by.setdefault(k, []).append((float(self.x[i] * self.x[j] * (1 if lab == 1 else 2)) ** 0.5, str(lab)))
        t = [sorted((round(v, 6) for v, _ in z), reverse=True) for z in by.values()]
        return {"terms per root": t, "labels": sorted({x for z in by.values() for _, x in z}), "a root with a sum that no phases cancel": any(z[0] > sum(z[1:]) + 1e-6 for z in t)}

    def bound(self):
        """Necessary: all weights of all singlets at once, Cartan part only. What the largest support leaves unbroken stays unbroken at every such point."""
        c = self.c
        t = c.q.astype(object).sum(0)
        base, g = np.array(wc.le.hnf(c.q.tolist()), dtype=object), c.g.astype(object)
        w = [(q, z) for z, m, _ in self.multiplets() for q in m]
        on = largest(np.array([q for q, _ in w], dtype=object) @ g @ base.T, -(t @ g @ base.T))
        if on is None:
            return {"Cartan D = 0 possible": False}
        s = [w[i] for i in on[0]]
        return {"Cartan D = 0 possible": True, "weights": len(w), "weights that can be on": len(s), "left at least (Cartan, roots)": [c.rank - rank([q for q, _ in s]), len(self.roots_left(s))]}


def sector(z):
    a, b, p = z[0]
    return [next(k for k in range(6) if k % 2 == a and k % 3 == b), p]


def rank(q):
    return int(np.linalg.matrix_rank(np.array(q, float).reshape(-1, 22) / D))


def largest(a, b):
    """Largest support of x >= 0 with x a = s b, s >= 1: (indices, x at s = 1) or None."""
    n, sc = len(a), float(np.abs(a.astype(float)).max())
    r = linprog(np.r_[np.zeros(n + 1), -np.ones(n)], A_eq=np.c_[a.T.astype(float) / sc, -b.astype(float) / sc, np.zeros((len(b), n))], b_eq=np.zeros(len(b)),
                A_ub=np.c_[-np.eye(n), np.zeros(n), np.eye(n)], b_ub=np.zeros(n), bounds=[(0, None)] * n + [(1, None)] + [(0, 1)] * n, method="highs")
    if r.status:
        return None
    on = [i for i in range(n) if r.x[i] > 1e-7]
    return on, r.x[on] / r.x[n]


def published_side(m, rec):
    """Agreement with the numbers of the JSON file."""
    g, x, cub = rec["group"], rec["matter"], rec["cubic Q u H_u"]
    byrank = {k: v for k, v in Counter(str(z[1]) for z in cub["coupled H_u (theta, phi sector; rank; entries)"]).items()}
    if "total rank" in m:
        t = m["cubic top by charges"]
        return {"group": g["factors"] == sorted(m["gauge group [roots/level/short roots]"].split()), "rank": g["rank"] == m["total rank"], "extra roots": g["roots with SM charge beyond the SM"] == m["roots with SM charge beyond the SM"],
                "separate factor": g["SM a separate factor"] == m["SM a separate factor"], "pairs": x["extra pairs"] == m["extra pairs (l1, l2, 2T, 6Y)"], "number of pairs": sum(x["extra pairs"].values()) == m["P"],
                "Q, u, H_u": cub["numbers Q, u, H_u"] == t["Q, u, H_u"], "cubic": cub["coupled H_u (theta, phi sector; rank; entries)"] == sorted(t["coupled H_u (sector, rank, entries)"])}
    return {"group": g["factors"] == sorted(m["gauge group"].split()), "separate factor": g["SM a separate factor"] == (m["kind"] == "S"), "cubic": byrank == {k: v for k, v in m["H_u by rank"].items() if k != "0"}}


def main(path, key, fields, out):
    t0 = time.time()
    wc.definition = lambda k: definition(path, k)
    pub, point = wc.published(key, fields), json.loads(Path(fields).read_text(encoding="utf8"))["point"]
    diff, c = {}, None
    for o in (0, 1):
        for t in range(3):
            e = wc.Content(key, o, t)
            diff[f"{o}:{t}"] = d = min(wc.compare(e, pub))
            if c is None and d <= 1:
                c = e
            del e
        if c is not None:
            break
    rec = {"key": key, "list": Path(path).name, "case": str(wc.definition(key)[1]["case"]), "states, published": sum(pub.values()), "differences by my (order:torsion)": diff}
    if c is not None:
        rec |= {"states": len(c.st), "states in one list only": wc.explain(c, pub), "conjugate names": c.sign, "group": c.group(), "matter": c.matter(), "anomalies": c.anomaly(), "charges": c.integral(), "energies": c.tachyons(), "cubic Q u H_u": wc.cubic(c)}
        rec["as published"] = published_side(c.pub, rec)
        e = rec["energies"]
        rec["own tests"] = {"three families, nothing else": wc.x3(rec["matter"]["net"]), "levels 2, 2, 10/3": rec["group"]["levels (colour, weak, Y)"] == ["2", "2", "10/3"], "N = 1": e["gravity multiplet"].get("gravitini, helicity -") == 1 == e["gravity multiplet"].get("gravitini, helicity +"),
                            "no tachyon": e["level-matched states with negative energy"] == 0, "Green-Schwarz": rec["anomalies"]["violations of c = 1/12"] == 0, "Tr Y = 0": rec["anomalies"]["Tr 6Y"] == "0",
                            "integral charges, every level": rec["charges"]["F.Lambda integral"] and all(rec["charges"]["F.U_T integral, F even"]) and rec["charges"]["colour singlets with charge not integral"] == 0 and rec["charges"]["massless F.q mod 1"] == [0]}
        rec["Tr q (left-handed, basis of simple roots, over 864)"] = [int(v) for v in c.t]
        p = Search(c, point["vevs"])
        if point["vevs"]:
            rec["published point"] = s = p.study()
            if not s["a choice of fields with every root part of D zero exists"]:
                s["root parts"] = p.root_terms(s["of these, possibly in one multiplet"])
            good = s["Cartan: sum |v|^2 q + Tr q = 0, exact"] and s["all |v|^2 > 0"] and s["a choice of fields with every root part of D zero exists"] and s["left is exactly SU(3) x SU(2) x U(1)_Y"]
        else:
            good = False
        if good:
            rec["replacement"] = {"result": "not needed"}
        elif not any(c.t):
            rec["replacement"] = {"result": "no anomalous U(1): not treated"}
        else:
            z = p.complete()
            if z:
                s = z[1]
                assert s["Cartan: sum |v|^2 q + Tr q = 0, exact"] and s["all |v|^2 > 0"]
                rec["replacement"] = {"result": "found, step 1", "vevs": s["vevs"], "opposite sign solvable": s["same fields, opposite sign of the term: solvable"], "point": z[0]}
            elif z := p.split():
                rec["replacement"] = {"result": "found, step 2", "vevs": len(z["point"]), **z}
            else:
                b = p.bound()
                hard = not b["Cartan D = 0 possible"] or b["left at least (Cartan, roots)"] != [4, 8]
                rec["replacement"] = {"result": "impossible" if hard else "not found", **b}
    ok = c is not None and not rec["states in one list only"] and all(rec["own tests"].values()) and all(rec["as published"].values())
    rec["spectrum"] = "holds" if ok else "LOOK"
    rec["seconds, MB"] = [round(time.time() - t0, 1), round(wc.memory())]
    with open(out, "a", encoding="utf8", newline="\n") as fo:
        fo.write(json.dumps(rec, default=str) + "\n")
    pp = rec.get("published point", {})
    print(key, rec["spectrum"], diff, "SM apart", rec.get("group", {}).get("SM a separate factor"), "| F3: Cartan", pp.get("Cartan: sum |v|^2 q + Tr q = 0, exact"), "roots", pp.get("a choice of fields with every root part of D zero exists"),
          (pp.get("root parts") or {}).get("a root with a sum that no phases cancel"), "left", pp.get("Cartan left"), pp.get("roots left"), "|", {k: v for k, v in rec.get("replacement", {}).items() if k != "point"}, rec["seconds, MB"], flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
