# ruff: noqa: E501
r"""Light content of the 18 three-family contents of z6ii-rest with the engine of z6ii-check (task z6ii-forces).

That engine (z6ii_check_engine.py, branch local-z6ii-check, 0adcd77f) shares no code with z6ii-rest except the definitions. Contents
3, 5-9, 11, 12, 16: z6ii_check_definitions.json; the other nine: z6ii_forces_definitions.json, exported with z6ii_rest_define.py.
Writes the vector-like pairs (one Higgs pair removed from L), the charges of the extra gauge vectors and the checks.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE OUT.json DEFINITIONS.json...
"""

import json
import sys
from collections import Counter

import z6ii_check_engine as ze

NET = {"Q": 3, "u": 3, "d": 3, "L": 3, "e": 3}


def pairs(c):
    """{type: pairs} from the counter of highest weights; checks that the net content is three families."""
    out, net = Counter(), {}
    for t, n in c.items():
        b = ze.bar(t)
        if t == b:
            out[ze.name(t)] += n
        elif n > c[b] or (n == c[b] and t > b):
            out[ze.name(t).rstrip("~")] += c[b]
            net[ze.name(t).rstrip("~")] = n - c[b]
    net = {t: n for t, n in net.items() if n}
    singlets = out.pop("1", 0)
    x = [t for t in out if "5" in t]
    assert len(x) <= 1
    if x:
        out["X"] = out.pop(x[0])
    out["L"] -= 1
    return {t: n for t, n in sorted(out.items()) if n}, net, singlets


def main(out, *files):
    shifts, res = ze.right_shift(), []
    for f in files:
        data = json.load(open(f, encoding="utf8"))
        for rec in data["models"]:
            m = ze.Model(rec, data["form"], shifts, int(rec["torsion k"]))
            info = ze.analyse(m)
            p, net, one = pairs(ze.content(m, m.chi))
            vw = Counter()
            for q, n in m.vec.items():
                if any(q):
                    vw[tuple(m.weights([q])[0].tolist())] += n
            sm = {(1, 1, 0, 0), (2, -1, 0, 0), (-1, 2, 0, 0), (-1, -1, 0, 0), (1, -2, 0, 0), (-2, 1, 0, 0), (0, 0, 2, 0), (0, 0, -2, 0)}
            extra = {str(t): n for t, n in vw.items() if any(t) and t not in sm}
            vec = []
            for t, n in vw.items():
                if t in ze.NAMES and any(t) and t not in sm:
                    vec += [ze.NAMES[t]] * n
                if t not in ze.NAMES and ze.bar(t) in ze.NAMES and t not in sm and t == ze.bar(t):
                    vec += ["?"]
            zz = dict(p)
            zz["L"] = zz.get("L", 0) + 1
            old = {("X" if "5" in t else t): n for t, n in rec["pairs"].items()}
            gs = ze.green_schwarz(m, m.chi)
            r = {"content": str(rec["content"]), "group": rec["group"], "pairs": p, "vectors": vec, "net": net, "singlets": one,
                 "extra vector weights": extra, "algebra": [list(a[:3]) for a in ze.algebra(m)], "tachyons": info["tachyons"],
                 "neutral vectors": info["neutral vectors"], "bosons = fermions": info["bosons = fermions"], "Green-Schwarz error": gs[0],
                 "integral charges": ze.integral(m)[0], "net is three families": net == NET,
                 "pairs of z6ii-rest agree": {t: n for t, n in zz.items() if t != "triplet"} == {t: n for t, n in old.items() if n}}
            res.append(r)
            print(r, flush=True)
    res.sort(key=lambda r: int(r["content"]))
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump(res, fo, indent=0)
        fo.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
