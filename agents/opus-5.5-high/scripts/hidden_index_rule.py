# ruff: noqa: E501
r"""The hidden index from the axion, derived again (task hidden-index, question 1).

Counting.  One instanton of the simple factor a has 2 C_a gaugino zero modes and 2 T(r) zero modes for every chiral field r.  A symmetry chi (classes of the superfields, W has class t,
the gaugino has theta, 2 theta = t) changes its amplitude by the class
    A_a = C_a t + sum_r 2 T(r) (chi_r - theta).
The amplitude is exp(-2 pi k_a S) at level k_a and S is the only axion that couples to F Fdual, so A_a = k_a delta, one delta for the whole model.
A pair r + rbar with chi sum s adds 2T (s - t).  Sum t (mass from W): 0.  Sum t - j t (mass of order m_3/2^j, because m_3/2 has the class of W): -j t.  Hence, with
    C_eff = C_a - sum_j j n_j     (n_j: pairs counted with 2T; j = 1 is mass from K, j = 2 is sum -t)
A_a = C_eff t, and between two groups with levels k and k'   (k' C_eff - k C'_eff) t = 0.

`universal`: independent check on the label files.  The classes are kept as elements of the full group of labels (gauge charges, sector numbers, right-moving numbers), so one vanishing vector proves
the rule for EVERY character of every order at once, before any vev is chosen.  Indices from the weights themselves, 2 T = sum_w w(alpha)^2 / 2 for a long root alpha.
`table`: the congruences.
Run: python FILE LABELDIR OUT.json
"""

import json
import sys
from collections import Counter
from itertools import product
from pathlib import Path

import numpy as np
from generic_count_lib import Model, hnf, inside

COX = {"A": lambda n: n + 1, "D": lambda n: 2 * n - 2, "E": lambda n: {6: 12, 7: 18, 8: 30}[n], "B": lambda n: 2 * n - 1, "C": lambda n: n + 1}
PATTERNS = {"none": (0, 0, 0), "Q": (2, 1, 1), "L e": (0, -2, 1), "W W": (0, -2, 4), "u d": (2, 1, -2), "octet": (3, 4, -3)}      # units of t taken from colour, k, l of relations-3


def sm_index(kind):
    """(2 T of colour summed over the weak components, 2 T of weak summed over colour, dimension)."""
    p, q, w, _ = kind
    d = (p + 1) * (q + 1) * (p + q + 2) // 2
    c2 = p * p + q * q + p * q + 3 * p + 3 * q                                 # 3 C_2
    return d * c2 // 12 * (w + 1), d * w * (w + 1) * (w + 2) // 6, d * (w + 1)


def group(f, gram, scale):
    """(name, C, level, long simple root) of a simple factor from its simple roots."""
    s = np.array(f["simple"], dtype=np.int64)
    g = s @ gram @ s.T
    n, ln = len(s), np.diag(g)
    a = np.rint(2 * g / ln[:, None]).astype(int)
    short, det = int((ln < ln.max()).sum()), round(float(np.linalg.det(a)))
    if not short:
        kind = "A" if det == n + 1 and (np.count_nonzero(a, axis=1) <= 3).all() else "D" if det == 4 else "E"
    else:
        kind = "B" if short == 1 and n > 2 else "C"
    return f"{kind}{n}", COX[kind](n), round(2 * scale**2 / ln.max()), s[int(ln.argmax())], short


def anomalies(m):
    """{factor: (level, C, class vector A)}; the Standard Model factors first."""
    d, c = m.d, m.c
    gram = np.rint(d["gram"]).astype(np.int64)
    kinds = [tuple(int(z) for z in t) for x in d["mult"] for t in x["types"]]
    th = m.t // 2
    x = np.array(m.x, dtype=object) - th
    i3, i2, dim = (np.array(v, dtype=object) for v in zip(*map(sm_index, kinds), strict=True))
    sm = np.array(d["sm"], dtype=np.int64)
    lev = [round(2 * d["U"] ** 2 / int(s @ gram @ s)) for s in sm]
    g3 = g2 = 0                                                                 # gauginos of the other roots, charged under colour or weak: weights again, theta + root
    for r in m.roots:
        if any(r["sm"]) and any(r["row"]):
            z = np.array([int(v) for v in r["row"]], dtype=object) + th
            g3, g2 = g3 + r["sm"][0] ** 2 * z, g2 + r["sm"][2] ** 2 * z
    half = lambda v: v if isinstance(v, int) else v // 2  # noqa: E731
    out = {"colour": (lev[0], 3, 3 * m.t + i3 @ x + half(g3)), "weak": (lev[2], 2, 2 * m.t + i2 @ x + half(g2))}
    y = np.array(d["y"], float)
    for i, f in enumerate(d["factors"]):
        name, cox, k, al, _ = group(f, gram, d["U"])
        if np.abs(np.array(f["simple"], float) @ gram @ y).max() > 1e-6:
            continue                                                            # it carries hypercharge: not hidden
        w = 2 * (c.q @ gram @ al) // int(al @ gram @ al)
        out[f"{i} {name}_{k}"] = (k, cox, cox * m.t + (w * w * dim) @ x // 2 if not ((w * w * dim) @ x % 2).any() else None)
    return out


def universal(path):
    m = Model(path)
    b, an = hnf(m.mods), anomalies(m)
    names, bad = list(an), []
    for i, p in enumerate(names):
        for q in names[i + 1 :]:
            (k, _, a), (n, _, c) = an[p], an[q]
            if a is None or c is None or not inside(b, n * a - k * c if k != n else a - c):
                bad.append((p, q))
    hid = [(k, a) for n, (k, _, a) in an.items() if " " in n]
    one = [a for k, a in hid if k == 1]
    return {"key": m.d["key"], "factors": names, "pairs of factors": len(names) * (len(names) - 1) // 2, "not universal": bad, "colour is twice a level-one factor": inside(b, an["colour"][2] - 2 * one[0]) if one else None}


def solve(c3, k, n, kc=2):
    """C_eff mod n for a hidden group of level k when colour (level kc) has C_eff = c3, from kc C = k c3 (mod n) and, if kc = 2 divides k, C = (k / kc) c3."""
    if k % kc == 0:
        return [k // kc * c3 % n]
    return [c for c in range(n) if (kc * c - k * c3) % n == 0]


def table():
    """{pattern: {order of t: {...}}}: is mu neutral (k = 4 mod order), is the blind solution possible (l = -2), C_eff of level 1, 2, 3, 4."""
    out = {}
    for (p, (i3, k, ell)), n in product(PATTERNS.items(), (2, 3, 4, 6)):
        c3 = 3 - i3
        out.setdefault(p, {})[n] = {"colour C_eff": c3, "mu from K": (k - 4) % n == 0, "blind to the Standard Model": (k - 4) % n == 0 and (ell + 2) % n == 0, "C_eff mod the order, by level": {q: solve(c3, q, n) for q in (1, 2, 3, 4)}}
    return out


def main(labels, out):
    rows = []
    for p in sorted(Path(labels).glob("L_*.pkl")):
        r = universal(str(p))
        rows.append(r)
        print(r, flush=True)
    t = table()
    for p, z in t.items():
        for n, v in z.items():
            print(p, n, v)
    print("contents", len(rows), "with failures", sum(bool(r["not universal"]) for r in rows), Counter(f.split()[1] for r in rows for f in r["factors"] if " " in f))
    json.dump({"universality on the full label group": rows, "table": t}, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
