# ruff: noqa: E501
"""Test of protected_f.py (task protected-f).  Only agents/opus-5.5-high/data/protected_f.json is read.

1. Eaten pairs: in content 52 the two broken vectors with Standard Model charge each move exactly ONE field direction (one L, one H_u), so one pair is eaten and not two.
2. Every stored set, recounted from the charges with whole numbers: D-flat, every U(1) broken outside an unbroken hidden group, H_u H_d forbidden by one covector, conditions F, margin and missing masses as stored.
3. The stored zero of content 52 (degree 6, one draw of the coefficients): V < 1e-50 from the 50 stored digits, and the rank of the derivative.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/protected_f_test.py
"""

import json
import tempfile
from pathlib import Path

import mpmath as mp
import numpy as np
import protected_f as pf
import protected_f_zero as pz
import zero_scan as zs

DATA = Path(__file__).resolve().parents[1] / "data" / "protected_f.json"


def contents(d):
    with tempfile.NamedTemporaryFile("w", suffix=".jsonl", delete=False) as f:
        f.writelines(json.dumps(r) + "\n" for r in d["contents"])
    out = {c.key: c for c in zs.cache(f.name, {r["key"] for r in d["contents"]})}
    Path(f.name).unlink()
    return out


def eaten(r, c, on):
    """{type of the vector: fields moved from the vevs}, by charges and torsion."""
    red = lambda x: tuple(int(a) % m if m else int(a) for a, m in zip(x, r["div"], strict=True))  # noqa: E731
    co, moved = np.array(r["co"]), {}
    for t, e in zip(r["eaten"], np.array(r["eaten labels"]), strict=True):
        moved[tuple(t)] = {(i, j) for i in on for j in range(len(co)) if list(r["type"][j]) == list(t) and red(co[j] - co[i]) == red(e)}
    return moved


def main():
    d = json.loads(DATA.read_text(encoding="utf8"))
    cs = contents(d)
    for s in d["sets"]:
        c = cs[s["key"]]
        at = {n: i for i, n in enumerate(c.name)}
        w = pf.Walk(c, at[s["H_u"]], at[s["H_d"]], 0)
        on = pf.bits(at[n] for n in s["names"])
        assert w.flat(on) == on and w.protected(on), s["key"]
        miss, short, m = pf.value(w, on)
        assert (m["margin"], m["F"], m["single"], w.left(on), short) == (s["margin"], s["F"], s["single"], 0, s["missing"]), (s["key"], m, short)
        print(s["key"], "H_d", s["H_d"], "vevs", len(s["names"]), "margin", m["margin"], "missing", short)
    r = next(r for r in d["contents"] if r["key"] == "52")
    z = d["zero"]
    c = cs["52"]
    at = {n: i for i, n in enumerate(c.name)}
    on = [at[n] for n in z["names"]]
    moved = eaten(r, c, on)
    assert len(moved) == 2 and all(moved.values()) and c.eaten(zs.L) == 1
    print("eaten in 52:", {t: len(v) for t, v in moved.items()}, "-> one L and one H_u: 1 pair")
    p = pz.Point(c, on, z["degree"], z["seed"])
    mp.mp.dps = 60
    y = [mp.mpc(a, b) for a, b in z["point"]]
    v, _ = pz.newton(p, np.r_[[float(mp.re(a)) for a in y], [float(mp.im(a)) for a in y]])
    sv = np.linalg.svd(p.every(np.r_[[float(mp.re(a)) for a in y], [float(mp.im(a)) for a in y]])[1], compute_uv=False)
    assert v < mp.mpf(10) ** -50 and int((sv > 1e-9 * sv[0]).sum()) == z["rank"]
    print("zero of 52: V =", mp.nstr(v, 3), "rank", z["rank"], "of", 2 * len(on))


if __name__ == "__main__":
    main()
