# ruff: noqa: E501
r"""The extra pair with mass from K: which class it has, how it decays and whether it mediates proton decay (task m15-physics). Whole numbers only.

Classes in units of theta, Z3, up to hypercharge: light matter 1, Higgs pair 0, W 2, K 0 (relations-3, R8443).  A pair (X, Xb) from K has classes (c, -c), c = 0, 1 or 2.
c = 2 (any kind Q, u, d, L, e): Xb has class 1 and pairs in W with a family.  L with c = 1: Lb has class 2 and pairs in W with H_d.  Both destroy the light spectrum.
operators   every product of at most five light superfields with an extra field, allowed by SU(3) x SU(2) x U(1) (existence of an invariant, no Fermi statistics except where noted) and by the class in W;
            baryon and lepton number of X are then unknowns: the first degree at which no assignment keeps both is the degree of proton decay (or of Delta L = 2 only)
contents    class of the extra pair in every solution stored by relations3_hidden.py
Run: python FILE OUT.json [CACHE.jsonl HIDDEN.jsonl TABLE.json]
"""

import itertools
import json
import sys
from collections import Counter

import numpy as np

# colour (dimension with sign), weak dimension, 6Y, 3B, L, class
SMF = {"Q": (3, 2, 1, 1, 0, 1), "u": (-3, 1, -4, -1, 0, 1), "d": (-3, 1, 2, -1, 0, 1), "L": (1, 2, -3, 0, 1, 1), "e": (1, 1, 6, 0, -1, 1), "Hu": (1, 2, 3, 0, 0, 0), "Hd": (1, 2, -3, 0, 0, 0)}
KIND = {"Q": (3, 2, 1), "u": (-3, 1, -4), "d": (-3, 1, 2), "L": (1, 2, -3), "e": (1, 1, 6), "W": (1, 3, 0)}


def gauge(ms):
    """A singlet of SU(3) x SU(2) x U(1) exists."""
    if sum(m[2] for m in ms):
        return False
    a, b = sum(m[0] == 3 for m in ms), sum(m[0] == -3 for m in ms)
    if (a - b) % 3:
        return False
    n = sum(m[1] == 2 for m in ms)
    w = sum(m[1] == 3 for m in ms)
    return n % 2 == 0 and not (w == 1 and n == 0)


def fields(kind, c):
    col, wk, y = KIND[kind]
    f = {k: v[:3] + (v[5],) for k, v in SMF.items()} | {"X": (col, wk, y, c)}
    if kind != "W":
        f["Xb"] = (-col if abs(col) == 3 else col, wk, -y, -c % 3)
    return f


def operators(kind, c, top=5, target=2):
    f = fields(kind, c)
    out = []
    for n in range(2, top + 1):
        for s in itertools.combinations_with_replacement(f, n):
            if not {"X", "Xb"} & set(s) or s == ("X", "Xb") or {"X", "Xb"} <= set(s):
                continue
            if sum(f[k][3] for k in s) % 3 == target and gauge([f[k] for k in s]):
                if kind == "u" and s == ("Xb", "Xb", "Xb"):
                    continue
                out.append(s)
    return out


def numbers(kind, ops):
    """(first degree at which 3B, L cannot both be kept, (d3B, dL) of the light operators left by exchanging one X): one equation  (3B, L of the light fields) + n (b, l) = 0  per operator, n = X - Xb."""
    first, seen = None, {}
    for s in ops:
        n = s.count("X") - s.count("Xb")
        v = tuple(sum(SMF[k][i] for k in s if k in SMF) for i in (3, 4))
        if abs(n) == 1:
            seen.setdefault((-n * v[0], -n * v[1]), s)
        if first is None and len(seen) > 1:
            first = len(s)
    k = sorted(seen.items(), key=lambda z: len(z[1]))
    return first, [{"3B, L of X": list(a), "operator": " ".join(s)} for a, s in k[:4]]


def exchange(kind, ops):
    """Pairs of operators, linear in X, whose difference breaks B: the lowest sum of degrees."""
    one = []
    for s in ops:
        n = s.count("X") - s.count("Xb")
        if abs(n) == 1 and s.count("X") + s.count("Xb") == 1:
            one.append((s, tuple(-n * sum(SMF[k][i] for k in s if k in SMF) for i in (3, 4))))
    best = min(((len(a) + len(b), " ".join(a), " ".join(b), [(x - y) // 3 for x, y in ((va[0], vb[0]),)] + [va[1] - vb[1]]) for (a, va), (b, vb) in itertools.combinations(one, 2) if va[0] != vb[0]), default=None)
    return best


def spoils(kind, c):
    """The bilinear of W that removes a light field, or None."""
    f = fields(kind, c)
    for s in operators(kind, c, 2):
        return " ".join(s)
    return None if f else None


def contents(cache, hidden, table):
    from relations3_order9 import D, E, L, Q, U, bar

    cs = {r["key"]: r for r in map(json.loads, open(cache))}
    ok = {r["key"]: {p for p, v in r["patterns"].items() if v["D with hidden steps"]} for r in json.load(open(table))["rows"] if r["stops at"] == "passes"}
    rows = []
    for h in map(json.loads, open(hidden)):
        r = cs[h["key"]]
        if h["key"] not in ok:
            continue
        div = r["div"]
        fr, to = [i for i, d in enumerate(div) if not d], next(i for i, d in enumerate(div) if d)
        s = pow(r["w"][to], -1, 3)
        co, ec, ty, et = np.array(r["co"]), np.array(r["eaten labels"]).reshape(-1, len(div)), [tuple(t) for t in r["type"]], [tuple(t) for t in r["eaten"]]
        tab, five = Counter(), []
        for x in h["kept"]:
            p = json.dumps(x["from K"], sort_keys=True)
            if p not in ok[h["key"]] or not x["mu from K"] or x["D"] != "every charge broken" or x["free"] < len(x["class t"]):
                continue
            v, ev = ((z[:, fr] @ np.array(x["x"]) + 3 * s * z[:, to]) % 9 for z in (co, ec))
            cl = x["classes"]
            m = next((k for k in range(9) if all((a - b - k * y) % 9 == 0 for a, b, y in zip(cl, (6, 6, 6, 6, 6, 0, 0), (1, -4, 2, -3, 6, 3, -3), strict=True))), None)
            if m is None:
                tab[p, "not the invisible symmetry"] += 1
                continue
            net = {}
            for k, t in (("Q", Q), ("u", U), ("d", D), ("L", L), ("e", E)):
                sh = m * t[3]
                n = Counter(int(v[i] - sh) % 9 for i in range(len(ty)) if ty[i] == t)
                n.subtract(Counter(int(ev[i] - sh) % 9 for i in range(len(et)) if et[i] == t))
                n.subtract(Counter(int(3 - v[i] - sh) % 9 for i in range(len(ty)) if ty[i] == bar(t)))
                n.update(Counter(int(3 - ev[i] - sh) % 9 for i in range(len(et)) if et[i] == bar(t)))
                n[6] -= 3
                if k == "L":
                    n[0] -= 1
                    n[3] += 1
                net[k] = n
            dn = [int(v[i] - m * D[3]) % 9 for i in range(len(ty)) if ty[i] == D] + [int(3 - v[i] - m * D[3]) % 9 for i in range(len(ty)) if ty[i] == bar(D)]
            # generic light content by class (units of theta): what W cannot pair, whatever the coefficients
            low = {k: {z // 3 * 2 % 3: n[z] + 3 * (z == 6) + (k == "L") * ((z == 0) - (z == 3)) for z in (0, 3, 6)} for k, n in net.items()}
            good = all(v[1] >= 3 for v in low.values()) and low["L"][0] >= 1 and low["L"][2] <= -1 and not any(n[z] for n in net.values() for z in range(9) if z % 3)
            extra = []
            for k, v in low.items():
                v = dict(v)
                v[1] -= 3
                if k == "L":
                    v[0] -= 1
                    v[2] += 1
                if any(v.values()):
                    extra.append(f"{k} {v}")
            if good:                                                       # d pairs from W of classes (0, 2) and (2, 0): both ends counted, half of it
                five.append((sum(z in (0, 3) for z in dn) - 2 * (p.count('"d"') > 0)) // 2)
            tab[p, "light spectrum kept" if good else "a family or a Higgs doublet pairs in W", "; ".join(extra)] += 1
        rows.append({"key": h["key"], "pattern, verdict, light states beyond the MSSM by class (fields minus partners)": [[*k, n] for k, n in sorted(tab.items())], "d pairs that couple to baryon and lepton number at once": sorted(set(five)), "d pairs from W": sum(t == D for t in ty) - 3 - ('"d"' in "".join(k[0] for k in tab if k[1] == "light spectrum kept"))})
        print(rows[-1], flush=True)
    return rows


def main(out, *files):
    res = {"operators": []}
    for kind in KIND:
        for c in (0,) if kind == "W" else (0, 1, 2):
            ops = operators(kind, c)
            s = spoils(kind, c)
            row = {"kind": kind, "class": c, "bilinear in W": s, "lowest": [" ".join(z) for z in ops if len(z) == len(ops[0])][:8] if ops else None, "K, three fields, holomorphic": [" ".join(z) for z in operators(kind, c, 3, 0)], "exchange that breaks B: degrees, operators, (dB, dL)": exchange(kind, ops)}
            res["operators"].append(row)
            print(json.dumps(row))
    if files:
        res["contents"] = contents(*files)
    json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
