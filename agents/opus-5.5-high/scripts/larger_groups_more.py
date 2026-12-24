"""Extension of local-larger-groups: from all the hypercharges of larger_groups_hyper.py to a
table in the format of larger_groups_table.py.

A family of Y counts only at its points fixed by singlets or by roots that are neutral under colour
and weak (Y orthogonal to a hidden group that may survive); elsewhere a U(1) stays unbroken.
Then, cheap tests first: three net families, exact D = 0 necessary condition (`test` of
larger_groups_flat.py), and one-loop forces with a free mass for EVERY type of pair at once: a
reading that misses by more than 0.5 even so fails test 5 whatever its masses are.
Run: PYTHONPATH=CHECK_SCRIPTS python FILE SPECTRA HYPER TABLE OUT_TABLE OUT_FLAT
"""

import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from types import SimpleNamespace

import larger_groups_flat as lf
import larger_groups_hyper as lh
import numpy as np
import z3xz6_check_content as ct
import z3xz6_sib_flat as sf
import z3xz6_sib_forces as fo
from larger_groups_table import describe, families, fingerprint


def loose_forces(r, content, m, spec, rl):
    """Least one-loop miss with every type free, broken gauge bosons subtracted."""
    left = Counter(content)
    c = ct.multiplets(rl[m.rest].tolist(), [1] * int(m.rest.sum())) if m.rest.any() else {}
    for w, k in c.items():
        left[w] -= k
    types, u = {}, r["charge unit"]
    s = u // 6
    for w, k in left.items():
        if w < ct.bar(w) or not any(w):
            continue
        p = min(k, left[ct.bar(w)])
        if w == ct.bar(w):
            p = k // 2 if w[2] % 2 else k
        p -= w[:3] == (0, 0, 1) and abs(w[3]) == 3 * s
        if p > 0:
            frac = abs((x := w[3] / u - w[2] / 2 - (w[0] - w[1]) / 3 * r["o"]) - round(x)) > 1e-6
            floor = 1e12 if frac else 1e16 if w[0] or w[1] else 1e3
            types[str(w)] = {"n": p, "db": fo.db(w, u, p), "floor": floor, "light k": None}
    lev = (*r["levels"], Fr(r["kY"]).limit_denominator(144))
    b = fo.miss(lev, types, list(types), fo.XS[::5])
    return round(b[0], 3), b[1], sum(t["n"] for t in types.values())


def main(spectra, hyper, table, out, outflat):
    known = set()
    for t in open(table, encoding="utf8"):
        r = json.loads(t)
        known.add(tuple(r["model"]) + (r["print"],))
    rows = defaultdict(list)
    for t in open(hyper, encoding="utf8"):
        r = json.loads(t)
        rows[tuple(r["model"])].append(r)
    stat, seen, tab, fla = Counter(), {}, [], []
    for line in open(spectra, encoding="utf8"):
        if line[:20].split('"')[3] not in {k[0] for k in rows}:
            continue
        d = json.loads(line)
        key = d["name"], d["torsion"], d["lift"]
        if key not in rows:
            continue
        x = lh.Spec(d)
        for h in rows[key]:
            fr = np.array(h["a, b, w"])
            x.use(fr)
            x.x = x.q @ x.u.T
            co = np.array([2 * a / (a @ a) for a in fr])
            fix = SimpleNamespace(u=x.u, x=np.vstack([x.x, x.root @ x.u.T]))
            neutral = np.abs(np.vstack([x.q, x.root]) @ co.T).max(1) < 1e-5
            pts = []
            for g in h["readings"]:
                y, di = np.array(g["Y"]), np.array(g["dirs"]).reshape(-1, 18)
                stat["readings"] += 1
                if not len(di):
                    pts.append(y)
                    continue
                stat["families"] += 1
                pts += sf.vertices(fix, y, di, neutral)
            for y in sorted(pts, key=lambda y: y @ y):
                fp = fingerprint(x, fr, y)
                if fp in seen:
                    continue
                seen[fp] = 1
                try:
                    u, _, c, rl = describe(x, fr, y)
                except ValueError:
                    stat["no charge unit"] += 1
                    continue
                sg = families(ct.net(c), u)
                if not sg:
                    stat["not three families at the point"] += 1
                    continue
                if sg < 0:
                    y = -y
                    u, _, c, rl = describe(x, fr, y)
                stat["points"] += 1
                r = {
                    "row": f"{key[0]}y{len(tab)}", "model": list(key), "group": h["group"],
                    "levels": h["levels"], "kY": float(2 * y @ y), "charge unit": u, "hidden": "",
                    "a, b, w": h["a, b, w"], "Y": y.tolist(), "print": fp,
                }  # fmt: skip
                r["same as"] = [r["row"], *key[1:]]
                r["o"] = -1 if ct.net(c).get((1, 0, 1, u // 6)) else 1
                m = lf.Model(d, r)
                hid = m.r[m.hid]
                if len(hid):
                    r["hidden"] = " ".join(f"{a}({k})" for a, k, _ in ct.factors(hid))
                r["clean Y"] = not m.rest.any()
                r["main set"] = (*key, fp) in known
                t = lf.test(m)
                stat[t["result"]] += 1
                stat["clean"] += r["clean Y"]
                stat["main"] += r["main set"]
                if t["result"] == "yes":
                    lo = loose_forces(r, c, m, x, rl)
                    r["loose miss, 1/alpha, extras"] = lo
                    stat["yes, forces possible"] += lo[0] <= 0.5
                    if not r["main set"] and lo[0] <= 0.5:
                        print(r["row"], key, r["group"], "| hidden", r["hidden"], "| kY",
                              round(r["kY"], 4), u, "clean" if r["clean Y"] else "", lo,
                              "singlets", t["singlets"], flush=True)  # fmt: skip
                tab.append(r)
                fla.append({"row": r["row"], "model": r["model"], "kY": r["kY"], **t})
    print(dict(stat))
    for p, z in ((out, tab), (outflat, fla)):
        with open(p, "w", encoding="utf8", newline="\n") as f:
            for r in z:
                f.write(json.dumps(r) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
