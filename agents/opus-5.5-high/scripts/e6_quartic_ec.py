"""Quartic terms of model P (D-flat pairs) and e^c against nu^c in model 2532.

Commands (DIR: folder with orb0.pkl, and energy2532.pkl for the last four):
    p DIR y2 ...    model P: lambda + lambda' and 2 |mu| for A = 127 and B, B' = 215, 223, with
                    y_n^2 = (m_3/2)^2 / 2 (one or two minutes each)
    mirror DIR      model 2532: isometries of the 14 charges that map the list of massless states
                    into itself (sector, H-momentum, multiplicity) and send nu^c = 23 to e^c
    classes DIR     lambda depends only on q_A.q_B and on the class of the momentum of the exchanged
                    chi modulo sign: classes of nu^c and e^c, and D-flat rays with equal data
    point DIR       exact sums over D-flat pairs at the two stored points where nu^c wins (6 min)
    ray DIR         steepest descent of the quartic potential of the neutral fields and the masses
                    of the charged ones on it
Results: data/e6_quartic_ec.json. Labels of the fields as in e6_endpoint_2532.py.
"""

import itertools
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

DATA = Path(__file__).resolve().parents[1] / "data"
NU, EC = (23, 25, 27), (41, 43, 45)
PAIRS = (227, 248), (228, 239), (231, 241)
OTHERS = {29: "uc", 31: "uc", 33: "uc", 53: "dc", 55: "dc", 57: "dc", 47: "L", 49: "L", 51: "L"}


def model_p(folder, ys):
    import e6_mixed_quartic as mq
    import e6_pair_quartic as pq
    import e6_valley_p_quartic as vq
    e = vq.Exchange(folder)
    for y2 in ys:
        e.at(y2)
        total = sum(sum(e.quartic(127, j, n=20, s_bound=10.)) for j in (215, 223))
        pairs = pq.expansions(e, 127, 215, 223, s_bound=15.)
        mu, one, two = pq.quartic(*pairs)
        print("y_n^2", y2, "m_3/2 / M_s", round((2 * float(mq.Fraction(y2)))**.5, 4),
              "lambda + lambda'", round(total, 5), "2 |mu|", round(2 * abs(mu), 5), "crossing",
              abs(abs(np.r_[one, two]) - 1).max(), flush=True)


def key(q):
    return tuple(np.round(6 * np.asarray(q)).astype(int).tolist())


def mirror(folder):
    import e6_region_masses as em
    m, tag = em.example(2532, folder, "generic"), defaultdict(Counter)
    for t, rows in (("S", m.S), ("F", m.F)):
        for x in rows:
            tag[key(x["q"])][t, x["k"], tuple(x["L"][20:])] += x["n"]
    for r in m.roots:
        tag[tuple(r)]["V", 0, 0] += 1
    a, kind = np.array(list(tag)) / 6, [frozenset(t.items()) for t in tag.values()]
    at, g = {q: i for i, q in enumerate(tag)}, np.round(a @ m.gi @ a.T, 4)
    prof = [(k, tuple(sorted(Counter(zip(row.tolist(), map(hash, kind), strict=True)).items())))
            for k, row in zip(kind, g, strict=True)]
    same, start = defaultdict(list), at[key(m.S[NU[0]]["q"])]
    for i, p in enumerate(prof):
        same[p].append(i)
    basis = [start]
    for i in sorted(range(len(a)), key=lambda i: len(same[prof[i]])):
        if np.linalg.matrix_rank(a[[*basis, i]], 1e-6) == len(basis) + 1:
            basis.append(i)
    inv = np.linalg.inv(a[basis])

    def go(im):
        if len(im) == len(basis):
            t = inv @ a[im]
            q = 6 * a @ t
            ok = abs(q - np.round(q)).max() < 1e-5 and all(
                kind[at[k]] == z if (k := tuple(r)) in at else False
                for r, z in zip(np.round(q).astype(int).tolist(), kind, strict=True))
            return t if ok else None
        for c in same[prof[basis[len(im)]]]:
            if all(g[c, x] == g[basis[len(im)], y] for x, y in zip(im, basis, strict=False)):
                t = go([*im, c])
                if t is not None:
                    return t
        return None
    for i in (*NU, *EC):
        t = go([at[key(m.S[i]["q"])]])
        if t is not None:
            to = {j: next((k for k, x in enumerate(m.S) if x["k"] == m.S[j]["k"] and key(x["q"])
                           == key(m.S[j]["q"] @ t)), None) for j in (*NU, *EC, *sum(PAIRS, ()))}
            q = m.S[29]["q"] @ t
            to["uc 29 ->"] = [z["Y"] for z in m.S if key(z["q"]) == key(q)]
        print("23 ->", i, "none" if t is None else to, flush=True)


def tables(folder):
    """{(i, j): (q_A.q_B, class of q_A - q_B, class of q_A + q_B)}, and the `Quartic`."""
    import e6_cubics_2532 as c
    q = c.Quartic(folder)
    s, m, ref, out = q.states.S, q.m, [], {}
    pin = np.linalg.pinv(q.ker)
    off = 2 * m.h + m.delta

    def cls(q6):
        t, v = np.round(np.array(q6) - 6 * off @ m.g @ m.ib.T).astype(int), np.zeros(28)
        for row, u in zip(q.h, q.u, strict=False):
            if row.any():
                j = np.flatnonzero(row)[0]
                k = t[j] // row[j]
                t, v = t - k * row, v + k * (u @ q.dual)
        assert not t.any()
        v = (v + off) @ q.minus
        for n, r in enumerate(ref):
            for sign in (1, -1):
                x = (v - sign * r) @ pin
                if abs(v - sign * r - x @ q.ker).max() < 1e-6 and abs(x - np.round(x)).max() < 1e-5:
                    return n
        ref.append(v)
        return len(ref) - 1
    for i, j in itertools.product((*NU, *EC), sum(PAIRS, ())):
        a, b = np.array(key(s[i]["q"])), np.array(key(s[j]["q"]))
        out[i, j] = round(float(a @ q.states.gi @ b) / 36, 3) + 0., cls(a - b), cls(a + b)
    return q, out


def classes(folder):
    _, t = tables(folder)
    for i in (*NU, *EC):
        print(i, {p: [t[i, j] for j in p] for p in PAIRS})


def dflat(q, fields):
    return {i: [round(sum(q.pair(i, j)[2] for j in p) / 2, 3) for p in PAIRS] for i in fields}


def point(folder):
    import e6_cubics_2532 as c
    q = c.Quartic(folder)
    for name, p in json.loads((DATA / "e6_quartic_ec.json").read_text())["points"].items():
        q.at(frames=tuple(map(np.array, p["frames"])))
        print(name, dflat(q, (*NU, *EC, *OTHERS)), flush=True)


def ray(folder):
    import e6_region_masses as em
    raw = json.loads((DATA / "e6_endpoint_2532.json").read_text())
    s, gi = em.example(2532, folder, "generic").S, np.array(raw["ginv"])
    on = raw["A"] + raw["B"]
    for name in ("inner", "generic"):
        t = {(r[0], r[1]): r[3] for r in raw["charged"]["points"][name] + raw["points"][name]}

        def el(i, j, t=t):
            a, b = (s[k]["k"] == (5, 0) for k in (i, j))
            return float(s[i]["q"] @ gi @ s[j]["q"]) if a == b else t[(i, j) if a else (j, i)]
        m, rng = np.array([[el(i, j) for j in on] for i in on]), np.random.default_rng(0)

        def f(x, m=m):
            r = x * x
            return .5 * r @ m @ r / r.sum()**2
        best = min((minimize(f, rng.normal(size=len(on)) * (rng.random(len(on)) < .5),
                             method="BFGS") for _ in range(100)), key=lambda z: z.fun)
        r = best.x**2 / (best.x**2).sum()
        print(name, "V/(g^2 R^4)", round(best.fun, 3), "|phi|^2/R^2", {
            i: round(float(x), 3) for i, x in zip(on, r, strict=True) if x > 2e-3})
        for i in map(int, raw["charged"]["fields"]):
            print("   m^2/(g^2 R^2)", i, s[i]["k"], (s[i]["col"], s[i]["t3"], s[i]["Y"]),
                  round(sum(x * el(i, n) for n, x in zip(on, r, strict=True)), 2))


if __name__ == "__main__":
    assert len(sys.argv) > 2, __doc__
    command, where, *rest = sys.argv[1:]
    if command == "p":
        model_p(where, rest)
    else:
        {"mirror": mirror, "classes": classes, "point": point, "ray": ray}[command](where)
