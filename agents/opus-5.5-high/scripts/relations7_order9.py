# ruff: noqa: E501, E741
r"""Order 9 in the 205 stored A2^3 contents with ANY number of pairs from K (task relations-7).

Class t of W of order 3, one class per kind of matter, three families, B = class of QQQL: 3 B = (k + l + 1) t (k, l of R8442).  If k + l is not 2 mod 3, B has order 9 and reduces mod 3 to an ordinary baryon triality (z = 1 or 2 of relations3_order9.pattern).
Every pair, from W or from K, has class sum 0 mod 3, so step 1 is exact for any number of pairs from K:
  1. characters mod 3 with z != 0: three net families of one class per kind, nothing else net; D = 0 by charges on the neutral fields of class 0;
  2. all lifts mod 9 with class of W = 3 where every pair can be massive from W or from K without limit, Yukawas and LLHuHu in W, mu neutral or in W;
  3. D = 0 again on the neutral fields of class 0 mod 9 (linear programme), with every charge broken or with charges left.
Not covered: B divisible by 3 in the group of classes (a character with values in Z27).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE CACHE.jsonl OUT.jsonl [KEY,KEY]     then     python FILE table OUT.jsonl DATA.json   (data/relations7_order9.json)
"""

import itertools
import json
import sys
import time
from collections import Counter

import numpy as np
from relations3_order9 import (
    FAM,
    HU,
    Content,
    D,
    E,
    L,
    Q,
    Tree,
    U,
    bar,
    base9,
    cost,
    cycles,
    flat,
    net_one,
    pattern,
    real,
    scan3,
    two,
)

MOST = 60                                                                       # no content has so many pairs


def word(f):
    return "none" if f is None else "every charge broken" if f[1] else "charges left"


def classes(c, a, n):
    """Class of the three families of each kind for one ordinary character a mod n (class of W zero)."""
    return [int(np.argmax(net_one({z: tuple((x[:, c.free] @ a)[None] % n for x in c.cols(z)) for z in (k, bar(k))}, k, n, 0)[0])) for k in FAM]


def lifts(c, tree, a0):
    base = base9(c, a0)
    price = lambda k, m: np.zeros(len(m[0]), int) if k == L else np.minimum(cost(k, m).min(1), 99)  # noqa: E731
    x = a0 + 3 * tree.grow(9, 3, price, MOST, base).astype(np.int64)
    for i in range(0, len(x), 20000):
        y = x[i : i + 20000]
        val = {k: tuple((y @ u[:, c.free].T + 3 * c.s * u[:, c.tors[0]]) % 9 for u in c.cols(k)) for k in base}
        q = {k: cost(k, two(val, k, 9, 3)) for k in tree.order}
        aL, bL = two(val, L, 9, 3)
        for qq, uu, dd, ee in itertools.product(*(np.flatnonzero((q[k] <= MOST).any(0)) for k in (Q, U, D, E))):
            hu, hd = (3 - qq - uu) % 9, (3 - qq - dd) % 9
            ll = (3 - ee - hd) % 9
            if (2 * ll + 2 * hu - 3) % 9 or (hu + hd) % 9 not in (0, 3):
                continue
            j = np.flatnonzero((q[Q][:, qq] <= MOST) & (q[U][:, uu] <= MOST) & (q[D][:, dd] <= MOST) & (q[E][:, ee] <= MOST))
            a, b = aL[j].copy(), bL[j].copy()
            a[:, ll] -= 3
            a[:, hd] -= 1
            b[:, (3 - hu) % 9] -= 1
            m = np.where((a.min(1) < 0) | (b.min(1) < 0), 99, 0)
            m = np.where(m == 0, cycles(np.maximum(a, 0), np.maximum(b, 0)), 99)
            for h, nl in zip(j[m <= MOST], m[m <= MOST], strict=True):
                re = {str(k): real(val[k][0][h]) for k in c.kinds if k == bar(k)}
                if any(v[1] for v in re.values()):
                    continue
                n = {"Q": int(q[Q][h, qq]), "u": int(q[U][h, uu]), "d": int(q[D][h, dd]), "L": int(nl), "e": int(q[E][h, ee])} | {str(k): int(v[h, 0]) for k, v in q.items() if k not in FAM} | {k: v[0] for k, v in re.items()}
                op = {"QQQL": 3 * qq + ll, "uude": 2 * uu + dd + ee, "udd": uu + 2 * dd, "QdL": qq + dd + ll, "LHu": ll + hu}
                yield y[h], [int(v) for v in (qq, uu, dd, ll, ee, hu, hd)], bool((hu + hd) % 9 == 0), {k: v for k, v in n.items() if v}, [k for k, v in op.items() if (v - 3) % 9 == 0]


def main(cache, out, keys=""):
    for r in map(json.loads, open(cache)):
        if keys and r["key"] not in keys.split(","):
            continue
        t0, c = time.time(), Content(r)
        tree = Tree(c)
        p = scan3(c, tree).astype(np.int64)
        z = [pattern(classes(c, a, 3)) for a in p]
        res = {"key": c.key, "mod 3": len(p), "z": dict(Counter(str(v and v[1]) for v in z)), "D mod 3": Counter(), "rows": Counter(), "kept": []}
        for a0, v in zip(p, z, strict=True):
            if not v or not v[1]:
                continue
            f = flat(c, [i for i in c.neu if not c.co[i, c.free] @ a0 % 3])
            res["D mod 3"][word(f)] += 1
            for y, cl, mu, n, op in lifts(c, tree, a0):
                w = (c.co[c.neu][:, c.free] @ y + 3 * c.s * c.co[c.neu][:, c.tors[0]]) % 9
                g = flat(c, [i for i, u in zip(c.neu, w, strict=True) if u == 0]) if f else None
                res["rows"][json.dumps(n, sort_keys=True), "mu K" if mu else "mu W", " ".join(op), word(g)] += 1
                if g:
                    res["kept"].append({"x": y.tolist(), "classes Q u d L e Hu Hd": cl, "mu from K": mu, "from K": n, "allowed": op, "D": word(g), "zero": int((w == 0).sum()), "vevs": g[0]})
        res["rows"] = [[*k, v] for k, v in sorted(res["rows"].items())]
        res["kept"] = sorted(res["kept"], key=lambda s: (not s["mu from K"], sum(s["from K"].values())))[:400]
        res["seconds"] = round(time.time() - t0, 1)
        print(c.key, res["mod 3"], res["z"], dict(res["D mod 3"]), "solutions", sum(v[-1] for v in res["rows"]), "mu K", sum(v[-1] for v in res["rows"] if v[1] == "mu K"), "with D = 0", sum(v[-1] for v in res["rows"] if v[3] != "none"), res["seconds"], flush=True)
        with open(out, "a") as f:
            f.write(json.dumps(res) + "\n")


def table(found, out):
    """Every solution by k, l mod 3 and D; the contents with some D = 0."""
    tab, d0, n, three = Counter(), [], 0, []
    for r in map(json.loads, open(found)):
        n += 1
        if r["D mod 3"]:
            three.append(r["key"])
        for p, mu, op, d, m in r["rows"]:
            x = json.loads(p)
            assert not op and not set(x) - set(KW), "with mu neutral or not, no operator"
            k, l = (sum(KW[a][i] * b for a, b in x.items()) for i in (0, 1))
            tab[mu, k % 3, l % 3, d] += m
            if d != "none":
                d0.append({"key": r["key"], "from K": x, "k, l": [k, l], "mu": mu, "D": d, "characters": m})
    res = {"note": __doc__, "contents": n, "with an ordinary triality mod 3": three, "rows (mu, k mod 3, l mod 3, D, characters)": [[*a, b] for a, b in sorted(tab.items())], "with D = 0 by charges": d0}
    json.dump(res, open(out, "w"), indent=0)
    print(n, len(three), *res["rows (mu, k mod 3, l mod 3, D, characters)"], *d0, sep="\n")


KW = {"Q": (1, 1), "u": (0, -1), "d": (1, -1), "L": (-1, 1), "e": (-1, 0), "(0, 0, 2, 0)": (-1, 2), "(1, 1, 0, 0)": (4, -3)}
assert HU == bar(L)

if __name__ == "__main__":
    table(*sys.argv[2:]) if sys.argv[1] == "table" else main(*sys.argv[1:])
