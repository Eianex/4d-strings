#!/usr/bin/env python3
"""core-64 (R996): the five R621/R804 points where SU(5) could be broken only above k_Y = 1.7.

R622/R804 rejected them because forcing an SU(5)-charged SM singlet to Y = 0 (needed to break
SU(5) with a vev) costs k_Y >= 2197/987, 2911/1329 or 8/3, outside the old window. Here: at every
such breaking flat (core_thirty.floor with the breaker forced to Y = 0), the net chiral content
and every multiplet with fractional electric charge (chiral or vector-like).

Usage: python scripts/core64_su5.py <repo root> <out.json>. opus-5.5-high, 2026-12-17.
"""
import json
import sys
import time
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, sys.argv[1] + "/src")
from strings4d import core_sixtyfour as m64  # noqa: E402
from strings4d import core_thirty as c30  # noqa: E402
from strings4d import core_thirtynine as c39  # noqa: E402
from strings4d import core_thirtytwo as m32  # noqa: E402

L = Path("/home/ubuntu/work/4d-strings/local")
POINTS = [  # (name, raw loader, colour, weak, conj)
    ("D4+E7+E8", lambda: dict(json.loads(c30.TRI_DATA.read_text()), name="D4+E7+E8"),
     (0, 0), (0, 3), True),
    ("D4+E8^2", lambda: json.loads((L / "core32/points/bal-D4+E8^2.json").read_text()),
     (1, 0), (1, 2), True),
    ("A2+D4+E6+E8", lambda: json.loads((L / "core32/points/bal-A2+D4+E6+E8.json").read_text()),
     (0, 0), (0, 4), False),
    ("A2^2+D4+E6+E8",
     lambda: json.loads((L / "core32/points/bal-A2^2+D4+E6+E8.json").read_text()),
     (0, 0), (0, 4), False),
    ("A1+D4+E6+E8", lambda: json.loads((L / "core45/bal-A1+D4+E6+E8.json").read_text()),
     (0, 0), (0, 3), False),
]


def frac_mults(p, x) -> dict:
    """Multiplets whose charge breaks Q + triality/3 in Z, split into chiral / vector-like."""
    cnt = {}
    for hw, nl, r, m in p.mults:
        y = c30._dot(r, x)
        tri = (hw[0] + 2 * hw[1]) % 3
        if (y + F(nl, 2) + F(tri, 3)).denominator != 1:
            k = (hw, nl, y)
            cnt[k] = cnt.get(k, 0) + m
    chiral = vect = 0
    for (hw, nl, y), m in cnt.items():
        mc = cnt.get(((hw[1], hw[0]), nl, -y), 0)
        chiral += max(0, m - mc)
        vect += min(m, mc)
    return {"fractional_multiplets": sum(cnt.values()), "chiral_unpaired": chiral,
            "vector_like_paired": vect}


out = {}
for name, load, col, weak, conj in POINTS:
    t = time.time()
    raw = load()
    pt = m32.bal_point(raw, col, weak)
    p = c30.conjugate(pt) if conj else pt
    base = c30.floor(p, 3)
    g = m32.gut_obstruction(raw, col, weak, conj, base["S"], run_floors=False)
    rec = {"floor_5_3": str(base["exact"]), "breakers": g["breakers"], "flats": {}}
    for i in g["breakers"]:
        r = c30.floor(p, 3, extra=((i, F(0)),), max_nodes=400_000)
        if r.get("exact") is None:
            rec["flats"][str(i)] = None
            continue
        net = c39.net_spectrum(p, r["x"])
        rec["flats"][str(i)] = {"k_y": str(r["exact"]), "attained": r.get("attained"),
                                "audit": m64.audit_net(net), "net": net,
                                "fractional": frac_mults(p, r["x"])}
    out[name] = rec
    Path(sys.argv[2]).write_text(json.dumps(out, indent=1, default=str))
    print(name, {k: (v or {}).get("k_y") for k, v in rec["flats"].items()},
          round(time.time() - t), flush=True)
