# ruff: noqa: E501
r"""What is really light in the 34 contents of relations-3 (task relations-4): counting class by class, whole numbers only.

relations3_order9.light sets aside three families and one Higgs pair and asks how the OTHER fields pair up.  But W knows nothing of that choice: a mass term allowed by the classes joins any two fields whose classes add up
to t.  With every allowed mass on, the massless states of type A in class q are  max(0, A(q) - B(t - q)),  with A and its partners B counted without the fields eaten by broken vectors.
A character is kept if what is left is three Q, u, d, L, e with one class each, H_u and H_d in their classes, and vector-like pairs whose two classes add up to 0 (mass from K).
It is also checked that the character is a Z3 (all its values are multiples of 3 mod 9, on every field and on W) and that the classes of the residual symmetry are, up to hypercharge, the universal ones.
Run: python FILE CACHE.jsonl HIDDEN.jsonl OUT.json
"""

import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from relations3_order9 import FAM, Content, D, E, L, Q, U, bar

NAME = {Q: "Q", U: "u", D: "d", L: "L", E: "e"}
Y6 = {"Q": 1, "u": -4, "d": 2, "L": -3, "e": 6}


def left(c, x):
    """{type: ({class: fields left}, {class: partners left})}, classes mod 9."""
    out = {}
    for k in FAM:
        (a, ea), (b, eb) = ([(u[:, c.free] @ x + 3 * c.s * u[:, c.tors[0]]) % 9 for u in c.cols(z)] for z in (k, bar(k)))
        n = Counter(a.tolist())
        n.subtract(ea.tolist())
        m = Counter(b.tolist())
        m.subtract(eb.tolist())
        r = {q: min(n[q], m[(3 - q) % 9]) for q in range(9)}
        out[NAME[k]] = {q: n[q] - r[q] for q in range(9) if n[q] > r[q]}, {q: m[q] - r[(3 - q) % 9] for q in range(9) if m[q] > r[(3 - q) % 9]}
    return out


def triplets(c, x, cl):
    """(heavy d pairs with mass from W, those not in the class of the light d: they couple to QL and ud, or to QQ and ue)."""
    (a, ea), (b, eb) = ([(u[:, c.free] @ x + 3 * c.s * u[:, c.tors[0]]) % 9 for u in c.cols(z)] for z in (D, bar(D)))
    n, m = Counter(a.tolist()), Counter(b.tolist())
    n.subtract(ea.tolist())
    m.subtract(eb.tolist())
    r = {q: min(n[q], m[(3 - q) % 9]) for q in range(9)}
    return sum(r.values()), sum(v for q, v in r.items() if q != cl[2])


def judge(w, cl):
    """(verdict, light vector-like pairs by type) for the classes CL = Q u d L e Hu Hd of the families and the Higgs pair."""
    hu, hd, pairs = cl[5], cl[6], {}
    a, b = ({k: dict(v[i]) for k, v in w.items()} for i in (0, 1))
    if not b["L"].get(hu) or not a["L"].get(hd):
        return "a Higgs doublet takes a mass from W with an extra doublet", pairs
    a["L"][hd] -= 1
    b["L"][hu] -= 1
    for k, q in zip("QudLe", cl, strict=False):
        if a[k].get(q, 0) < 3:
            return "a family is missing in its class", pairs
        a[k][q] -= 3
        x, y = (Counter({q: n for q, n in s[k].items() if n}) for s in (a, b))
        if any(x[q] != y[-q % 9] for q in range(9)):
            return "light extra fields that K cannot pair", pairs
        if sum(x.values()):
            pairs[k] = sum(x.values())
    return "kept", pairs


def main(cache, hidden, out):
    cs = {r["key"]: r for r in map(json.loads, open(cache))}
    tab = {r["key"]: r for r in json.load(open(Path(__file__).resolve().parents[1] / "data" / "relations3_table.json"))["rows"] if r["stops at"] == "passes"}
    res, seen = [], 0
    for r in map(json.loads, open(hidden)):
        if r["key"] not in tab:
            continue
        c = Content(cs[r["key"]])
        t = defaultdict(lambda: {"characters": 0, "verdict": Counter(), "light pairs": Counter(), "heavy d pairs, those that couple to baryon and lepton number": Counter(), "best free - F of the kept": None, "example of a character left out": None})
        for z in r["kept"]:
            if z["D"] != "every charge broken" or z["free"] < len(z["class t"]):
                continue
            x = np.array(z["x"])
            seen += 1
            every = (c.co[:, c.free] @ x + 3 * c.s * c.co[:, c.tors[0]]) % 9
            assert not (every % 3).any() and not (x % 3).any(), "a Z3"
            q, u, d, le, e, hu, hd = z["classes"]                           # equal to theta = 6 on matter and 0 on the Higgs fields, up to s times 6Y (Q was put at 0 or 3 there)
            assert any(all((v - 6 - s * Y6[k]) % 9 == 0 for k, v in zip("QudLe", (q, u, d, le, e), strict=True)) and (hu - 3 * s) % 9 == 0 and (hd + 3 * s) % 9 == 0 for s in range(9)), z["classes"]
            v, p = judge(left(c, x), z["classes"])
            o = t[json.dumps(z["from K"], sort_keys=True)]
            o["characters"] += 1
            o["verdict"][v] += 1
            if v == "kept":
                o["heavy d pairs, those that couple to baryon and lepton number"][str(triplets(c, x, z["classes"]))] += 1
                o["light pairs"][json.dumps(p, sort_keys=True)] += 1
                o["best free - F of the kept"] = max(o["best free - F of the kept"] if o["best free - F of the kept"] is not None else -99, z["free"] - len(z["class t"]))
            else:
                o["example of a character left out"] = {k: [{str(q): n for q, n in s.items()} for s in v] for k, v in left(c, x).items()}
        for p, o in t.items():
            res.append({"key": r["key"], "from K": json.loads(p)} | {k: dict(v) if isinstance(v, Counter) else v for k, v in o.items()})
    json.dump(res, open(out, "w"), indent=0)
    good = [o for o in res if o["light pairs"]]
    print("characters", seen, "all of them a Z3 | contents", len({o["key"] for o in res}), "| kept", len({o["key"] for o in good}))
    for o in sorted(res, key=lambda o: (not o["light pairs"], str(o["from K"]))):
        print(o["key"], o["from K"], o["characters"], o["verdict"], o["light pairs"], o["best free - F of the kept"])


if __name__ == "__main__":
    main(*sys.argv[1:])
