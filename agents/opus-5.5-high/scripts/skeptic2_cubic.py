# ruff: noqa: E501
"""All cubic couplings of an a2cubed model with the full momentum of every field (task skeptic-2).

Rules used. In the basis of a2cubed_check_engine.py every right rotation of order 3 is a shift, so a
physical state of an even sector (no involution N) is |P> or |P> + c |NP>, P = (p_L; P_R; r) with 22 + 6 + 4
components, all of them conserved: the cubic F-term has no picture changing (pictures -1, -1/2, -1/2). In an odd
sector only the N-even part of P is conserved; the N-odd part is a Z2 twist field. Rules:
  R1 sectors add to 0        R2 the 15 charges add to 0        R3 the H-momenta add to (0; -1, -1, -1)
  R4 the N-even part of P_R adds to 0 (planes 1, 2: one component each; plane 3: two)
  R5 even x even x even: P1 + P2 + P3 = 0 in 28 dimensions for some choice of images under N
  R6 even x odd x odd: <B| V_P |A> between twist ground states. With d = 1 it is a pure phase times a
     positive number; with one odd oscillator it is proportional to the odd part of p_L in that direction.
Run: PYTHONPATH=<scripts of a2cubed-check> python FILE DEFINITIONS.json FIELDS.json ROW
"""

import collections
import itertools
import json
import sys

import a2cubed_check_models as cm
import numpy as np
from a2cubed_check_engine import EPS, G18, U, ints

KIND = {(0, 1, 1, 1): "Q", (1, 0, 0, -4): "u", (0, 0, 1, 3): "H"}


def states(m, g):
    """Physical massless left-handed states of the sector g: dicts with the full momentum."""
    lat, u, odd = m.lat, m.shift(g), g[0] % 2
    top = 2 - (lat.n / 8 if odd else 0)
    pl = lat.projected(u[:22], top) if odd else lat.dual(u[:22], top)
    lev = (top - np.einsum("ni,ij,nj->n", pl, lat.gram, pl)) / 2
    f = 2 if odd else 1
    ok = np.abs(f * lev - np.round(f * lev)) < 1e-5
    pl, lev = pl[ok], np.round(f * lev[ok]) / f
    lab = m.label(pl - u[:22], [2] if odd else None)
    out = []
    for t, pr, r in m.right_states(g, 0.0):
        if abs(r[0] + 0.5) > EPS:
            continue
        allow = {(t[2],)} if odd else {k for k, c in m.right["glue"].items() if t in c}
        idx = [i for i, x in enumerate(lab) if x in allow]
        if not idx:
            continue
        p = np.hstack([pl[idx], np.tile(np.concatenate([pr, r]), (len(idx), 1))])
        lv = lev[idx]
        fixed = np.abs(p[:, :28] @ m.nn28 - p[:, :28]).max(1) < EPS
        ph = np.zeros((len(idx), 2), complex)
        for h in G18:
            x = np.exp(2j * np.pi * (m.base(g, h, p, lv) + m.c[g, h])) / 9
            ph[:, h[0] % 2] += x
        for i, x in enumerate(p):
            keep = round(ph[i, 0].real)
            if not odd and not keep:
                continue
            out.append(
                {
                    "g": g,
                    "p": x,
                    "lev": float(lv[i]),
                    "even": ph[i, 0].real,
                    "n": ph[i, 1],
                    "fixed": bool(fixed[i]),
                }
            )
    return out


def physical(m, g):
    """States after the N projection: one entry per N-orbit in the even sectors."""
    st, res = states(m, g), []
    n, r0 = m.lat.n, m.lat.r
    if g[0] % 2:
        for s in st:
            lv = s["lev"]
            w = 1 if lv == 0 else n * (n + 1) // 2 + r0 if lv == 1 else n
            num = m.d * w * (s["even"] + s["n"].real) / 2
            assert abs(num - round(num)) < 1e-5
            if round(num):
                res.append({**s, "num": round(num), "img": [s["p"]]})
        return res
    big = np.eye(32)
    big[:28, :28] = m.nn28
    seen = set()
    for s in st:
        key = tuple(np.round(s["p"], 5) + 0.0)
        if key in seen:
            continue
        im = s["p"] @ big
        seen |= {key, tuple(np.round(im, 5) + 0.0)}
        if s["fixed"]:
            a, b = (1, 1) if s["lev"] == 0 else (22, r0 - n)
            num = (a + b * s["n"].real) / 2
        else:
            num = 1 if s["lev"] == 0 else 22
        assert abs(num - round(num)) < 1e-5
        if round(num):
            res.append({**s, "num": round(num), "img": [s["p"]] + ([] if s["fixed"] else [im])})
    return res


def main(defs, table, row):
    c = json.load(open(table, encoding="utf8"))[f"content {row}"]
    tor = c["definition"]["torsion (a2cubed_check_engine)"]
    _, _, m, fr = next(cm.models(defs, int(row), (0,), (tor,), (0,)))
    assert np.round(432 * m.R).astype(int).tolist() == c["definition"]["432 (r1, r2, r3)"]
    lat = m.lat
    a, b, w, f = fr
    y = f - (4 * a + 2 * b) / 3 - w
    allst = {g: physical(m, g) for g in G18}
    # control: the published field list, component by component
    mine = collections.Counter()
    for g, lst in allst.items():
        for s in lst:
            q = tuple(ints(s["p"][:22] @ lat.proj * U, 1e-3).tolist())
            s["q"], s["rB"] = q, np.round(6 * s["p"][28:]).astype(int) + [3, -3, -3, -3]
            mine[g, q, tuple(s["rB"].tolist())] += s["num"]
    pub = collections.Counter()
    for x in c["fields"]:
        for q in x["components"]:
            pub[tuple(x["sector"]), tuple(q), tuple(x["6 r_B"])] += 1
    d1, d2 = mine - pub, pub - mine
    print(
        "control: missing",
        sum(d2.values()),
        "extra (gauginos expected)",
        sum(d1.values()),
        {k[0::2] for k in d1},
    )
    print("degeneracy d of the twisted ground states:", m.d, " reversed left, right:", lat.n, m.nr)
    fs = collections.defaultdict(list)
    for g, lst in allst.items():
        for s in lst:
            v = np.array(s["q"]) / U
            lab = [round(2 * float(lat.ip(v, z))) for z in (a, b, w)]
            k = KIND.get((*lab, round(6 * float(lat.ip(v, y)))))
            if k:
                fs[k].append(s)
                pe = (s["p"][22:28] + s["p"][22:28] @ m.sig) / 2
                print(
                    k,
                    len(fs[k]) - 1,
                    "sector",
                    g,
                    "6rB",
                    s["rB"][1:].tolist(),
                    "copies",
                    s["num"],
                    "level",
                    s["lev"],
                    "images",
                    len(s["img"]),
                    "12 P_R",
                    np.round(12 * pe, 2).tolist(),
                )
    res = []
    for (i, q), (j, uu), (k, h) in itertools.product(*(list(enumerate(fs[x])) for x in "QuH")):
        t = [q, uu, h]
        rules = {}
        rules["R1"] = not (sum(x["g"][0] for x in t) % 6 or sum(x["g"][1] for x in t) % 3)
        tot = np.sum([x["q"] for x in t], 0) / U
        # highest weights: Q(0,1;1) + u(1,0;0) + H(0,0;1) = a + b + w for an invariant
        rest = tot - (a + b) - w
        rules["R2"] = bool(np.abs(rest).max() < 1e-5)
        rules["R3"] = bool((np.sum([x["rB"] for x in t], 0) == [0, -6, -6, -6]).all())
        if rules["R1"] and rules["R2"]:
            res.append((i, j, k, rules, t))
    print("sector and charge allow", len(res))
    for i, j, k, rules, t in res:
        pr = np.sum([x["p"][22:28] for x in t], 0)
        ev = (pr + pr @ m.sig) / 2
        rules["R4"] = bool(np.abs(ev).max() < 1e-5)
        print(
            "Q",
            i,
            "u",
            j,
            "H",
            k,
            "sectors",
            [x["g"] for x in t],
            rules,
            "even P_R sum",
            ev.tolist(),
        )
    return m, allst, res


if __name__ == "__main__":
    main(*sys.argv[1:4])
