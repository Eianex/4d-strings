# ruff: noqa: E501
"""Forces of E62FC0CF2572, F7127FEAD9A5 and 5FFD60EB0115 with alist_forces.py (task lean-fine, points 4, 6 and 8).

Every part of alist_forces.py runs unchanged. Added: the three contents; broken vectors with the charge of L (the weak SU(3) of the first two), b = (0, -2, -2) for each pair
above U eps; octets and weak triplets (orders of lean_orders.py); `invent` with the types of the content, seed 7350, 11 to 20 pairs; `higgs`, m_S from m_t and m_h.
Run: python FILE ORDERS_DIR OUT.json PART KEY [CLASS] | python FILE higgs OUT.json KEY
"""

import json
import sys
from math import log, pi
from pathlib import Path

import alist_forces as af
import b8_forces as bf
import b8_invent as bi
import numpy as np

a, NONE = af.a, af.NONE
A, B, C = "E62FC0CF2572", "F7127FEAD9A5", "5FFD60EB0115"
af.DELTA |= {A: (-5.44084142, -5.44084142, -5.4732959), B: (-7.25523329, -7.25523329, -7.28768777), C: (-4.04759184, -3.94559001, -5.21782843)}
af.VEC |= {A: 1, B: 1, C: 3}
VB = {A: (0, -2.0, -2.0), B: (0, -2.0, -2.0)}  # one pair of vectors: -3 T + the eaten pair T
CONTENT = {A: {"d": 6, "L": 3, "e": 2, "Q": 1}, B: {"d": 7, "L": 4, "e": 2, "Q": 1}, C: {"d": 7, "L": 6, "e": 2, "Q": 2, "u": 1, "8": 1, "T": 1}}
YT = {A: 2 ** (1 / 3), B: 2 ** (1 / 3), C: 2 ** (1 / 6)}
bf.FLOOR |= {"8": 2.5e3, "T": 1e3}
BV = [np.array([0, 0, -4.0])]


def piece(col, weak, y6, num, kind):
    if col == "V":
        return BV[0] * (kind == "f"), np.zeros((3, 3)), np.zeros((3, 3))
    return af._piece(col, weak, y6, num, kind)


a.piece = af.piece = piece
bi.S |= {t: a.piece(*a.EXTRA[t], "f")[0] * 3 / 2 for t in ("8", "T")}
_orders = af.orders


def orders(folder, key, cls, top=None):
    out = _orders(folder, key, cls, top)
    p = Path(folder) / f"lean_{key}.json"
    if p.exists():
        for t, r in json.loads(p.read_text(encoding="utf8"))[str(cls)]["real"].items():
            out[{"W": "T"}.get(t, t)] = tuple(r["effective orders"]) + (NONE,) * r["without mass"]
    return out


def score(g, o, vec, rng=None):
    """af.score with the vector piece of the content and the types of `o`."""
    s = {t: bi.S[t] / 2 / pi for t in o} | {"V": BV[0] / 2 / pi}
    must = [t for t, v in o.items() for k in v if k == NONE]
    if len(must) > 1:
        return [9.0, 9.0]
    copies = [("V", 1)] * vec + [(t, k) for t, v in o.items() for k in v if k != NONE]
    shift = np.zeros(len(copies)) if rng is None else rng.uniform(-log(3), log(3), len(copies))
    f, off = g.f0, {}
    for (t, k), c in zip(copies, shift, strict=True):
        if (t, k, c) not in off:
            off[t, k, c] = g.lam(g.end + bf.LU + g.e * k + c)[:, None] * s[t]
        f = f - off[t, k, c]
    top = {t: g.lam(np.full(len(g.x), log(bf.FLOOR[t]))) for t in o}
    if must:
        return [9.0, float(bi.line(f, s[must[0]], top[must[0]]).min())]
    return [float(np.abs(f).max(1).min()), min(float(bi.line(f + u, s[t], top[t]).min()) for (t, _, _), u in off.items() if t != "V")]


def free(folder, key, cls, *_):
    """One mass for each type; the vectors at M_s."""
    c = CONTENT[key]
    out = {"content": c}
    for ms in bf.GRID:
        m = af.Heavy(ms, content=c, delta=af.DELTA[key], floors={t: 2.5e3 for t in ("d", "Q", "u", "8") if t in c})
        m.xmin = bf.XMIN
        v, z = m.solve()
        out[f"m_S {ms:.0e}"] = {"miss": round(v, 4), **af.gev(m.names, z)}
        print(key, f"{ms:.0e}", out[f"m_S {ms:.0e}"], flush=True)
    return out


def invent(folder, key, cls, top="0", number=1000):
    t = None if top == "any" else int(top)
    o = af.deeper(af.orders(folder, key, cls, t), folder, key, cls, t)
    ty = [*bi.T, *(t for t in ("8", "T") if t in o)]
    pool = {t: tuple(k for k in o.get(t, ()) if k != NONE) or (1, 2, 3) for t in ty}
    bi.DELTA = af.DELTA[key]
    g = bi.Grid(np.linspace(bf.XMIN, 20, 73), np.linspace(log(0.03), log(0.6), 19), bf.GRID)
    me = score(g, o, af.VEC[key])
    rng, r = np.random.default_rng(7350), []
    for _ in range(int(number)):
        t = rng.choice(ty, rng.integers(11, 21))
        r.append(score(g, {k: tuple(sorted(int(v) for v in rng.choice(pool[k], int((t == k).sum())))) for k in ty if (t == k).any()}, af.VEC[key]))
    r = np.array(r)
    out = {"orders": o, "content (no copy, at most one copy chosen)": np.round(me, 3).tolist(), "invented": len(r), "within 0.5": (r <= 0.5).sum(0).tolist(),
           "not worse than the content": [int((r[:, i] <= me[i] + 1e-3).sum()) if me[i] < 9 else None for i in range(2)]}  # fmt: skip
    print(key, cls, json.dumps(out), flush=True)
    return out


def higgs(out, key):
    """m_S and tan beta from m_t and m_h: alist_higgs.py with these contents."""
    import a2cubed_two_loops_higgs as h
    import b8_higgs as bh

    bh.CONTENT, bh.DELTA, bh.FL = CONTENT[key], af.DELTA[key], {t: 2.5e3 for t in ("d", "Q", "u", "8") if t in CONTENT[key]}
    h.Y, h.GRID, h.points = YT[key], 10 ** np.arange(3, 13.1, 1.0), bh.points
    h.main(out)
    p = Path(out)
    r = json.loads(p.read_text(encoding="utf8"))
    p.write_text(json.dumps({"key": key, "y_t / g": YT[key], "content": CONTENT[key], **r}, indent=1) + "\n", encoding="utf8", newline="\n")


if __name__ == "__main__":
    af.orders, af.score, af.free, af.invent = orders, score, free, invent
    if sys.argv[1] == "higgs":
        af.guard(119)
        higgs(*sys.argv[2:])
    else:
        if len(sys.argv) > 4:
            BV[0] = np.array(VB.get(sys.argv[4], (0, 0, -4.0)))
        af.main(*sys.argv[1:])
