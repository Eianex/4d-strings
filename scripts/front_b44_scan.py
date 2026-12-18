#!/usr/bin/env python3
"""Front B-44 scans (R2120, R2123, R2125): where the colour antitriplets could come from.

Author: opus-5.5-high (2026-12-18). Note: notes/front-b-44.md. Several hours on one core
(use --jobs N for N processes).

1. theta2: for the 12 D_1 = 3 planes of omega.(2 3)(4 5) (R1982) and the 10 planes of the 1.2.3
   element (R2040), every chiral coset: number of massless states in theta^2 and theta^4 and the
   net chirality of the pair at every charge (exact engine).
2. b3_colour: the colour Dynkin labels of the net theta^2 charges of the 1.2.3 planes (colour
   simple roots = the A2 among the c^2 = 1/3 roots of the first coset).
3. theta2k: for the 12 D_1 = 3 planes, every chiral coset: the theta^2 k sector of <theta^2 k>
   and the theta k sector of <theta k> (k = theta^3 on the left, shift 3h included).
4. involutions: the left involutions commuting with omega.(2 3)(4 5) (front_b44.left_involutions).

Writes tests/data/front_b44_scan.json.
"""
from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from fractions import Fraction as Fr
from multiprocessing import Pool
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import sympy as sp  # noqa: E402

from strings4d import front_b25 as f25  # noqa: E402
from strings4d import front_b39 as f39  # noqa: E402
from strings4d import front_b42 as f42  # noqa: E402
from strings4d import front_b44 as f  # noqa: E402

TRIPLET = {(1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (-1, 0)}


def tags() -> list[tuple]:
    reps = f42.b3_planes()[2]
    return ([("D4", i) for i in range(len(f.d4_planes()))]
            + [("B3", (d, i)) for d in sorted(reps) for i in range(len(reps[d]))])


def model(tag):
    kind, i = tag
    return f.d4_model_on(i) if kind == "D4" else f42.b3_model(*i)


def theta2_job(tag):
    m, rows = model(tag), []
    for key, a in f25.chiral_shifts(m).items():
        orb = f25.orbifold(m, a, "Z6-II")
        net = f.pair_net(orb)
        rows.append({"key": str(key), "n2": sum(orb.sector(2).values()),
                     "n4": sum(orb.sector(4).values()),
                     "net": {str(tuple(str(x) for x in q)): n for q, n in net.items()}})
    return str(tag), rows


def _colour_labels(orb, nets, only_index_six: bool):
    """(c^2 of the colour roots, Counter of colour Dynkin labels of the net charges); colour =
    an A2 among the c^2 = 1/3 roots (only_index_six) or among all roots; (None, {}) if none."""
    g = sp.Matrix(orb.I.G.tolist())
    gi = g.inv()

    def nrm(c):
        return (sp.Matrix([list(c)]) * gi * sp.Matrix(list(c)))[0]
    roots = [c for (c, r, _), n in orb.sector(0).items()
             if r[0] == 1 and not any(r[1:]) and any(c)]
    if only_index_six:
        roots = [c for c in roots if nrm(c) == sp.Rational(1, 3)]
    simple = f42.colour_simple_roots(roots, g)
    cnt = Counter()
    if simple is None:
        return None, cnt
    for net in nets:
        for qs in net:
            q = tuple(Fr(x) for x in qs.strip("()").replace("'", "").split(", "))
            cnt[tuple(int(x) for x in f42.dynkin(q, simple, g))] += 1
    return str(nrm(simple[0])), cnt


def b3_colour(theta2: dict) -> dict:
    """Colour labels of the net theta^2 charges of the 1.2.3 planes: det I = 432 with the index-6
    colour of the first coset (every coset keeps it, R2041); det I = 108 coset by coset with any
    A2 of roots."""
    planes, total, tri = {}, 0, 0
    for tag in tags():
        if tag[0] != "B3":
            continue
        m = model(tag)
        shifts = list(f25.chiral_shifts(m).items())
        rows = theta2[str(tag)]
        cnt, cos = Counter(), Counter()
        if tag[1][0] == 432:
            orb = f25.orbifold(m, shifts[0][1], "Z6-II")
            c2, cnt = _colour_labels(orb, [r["net"] for r in rows], True)
            cos[c2] = len(rows)
        else:
            for (_, a), r in zip(shifts, rows, strict=True):
                c2, c = _colour_labels(f25.orbifold(m, a, "Z6-II"), [r["net"]], False)
                cos[str(c2)] += 1
                cnt.update(c)
        planes[str(tag)] = {"colour_c2": dict(cos), "dynkin": {str(k): v for k, v in cnt.items()}}
        total += sum(cnt.values())
        tri += sum(v for k, v in cnt.items() if k in TRIPLET)
    return {"planes": planes, "net_charges": total, "antitriplet_net": tri}


def theta2k_job(i):
    m, rows = f.d4_model_on(i), []
    for key, a in f25.chiral_shifts(m).items():
        rows.append({"key": str(key), **f.theta2k_readout(m, a)})
    return str(("D4", i)), rows


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--out", default=str(ROOT / "tests" / "data" / "front_b44_scan.json"))
    args = ap.parse_args()
    with Pool(args.jobs) as p:
        theta2 = dict(p.map(theta2_job, tags(), chunksize=1))
        theta2k = dict(p.map(theta2k_job, range(len(f.d4_planes())), chunksize=1))
    inv = f.left_involutions(f39.d4_element())
    data = {"theta2": theta2, "b3_colour": b3_colour(theta2), "theta2k": theta2k,
            "involutions": {"count": len(inv),
                            "is_w_cubed": inv == [f39.d4_element() ** 3]}}
    Path(args.out).write_text(json.dumps(data, indent=1) + "\n")


if __name__ == "__main__":
    main()
