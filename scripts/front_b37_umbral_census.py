#!/usr/bin/env python3
"""Front B-37 census (R1842): every 6A-shaped block-monomial element of N(A1^24) and N(A2^12),
its rootless A2(2) planes with D_1 = 3 (det I = 1728) and condition H1 on each.

Author: opus-5.5-high (2026-12-18). Note: notes/front-b-37.md. About 30 min on one core.

O(N(A1^24)) = 2^24 : M24 (signed permutations preserving the binary Golay code) and
O(N(A2^12)) = W(A2)^12 : 2.M12 (block-monomial maps preserving the ternary Golay code). Up to
conjugation an element is a permutation class with a monodromy class per cycle; R1842 lists the
combinations with the 6A frame shape (front_b37.frame_solutions). This script realises them:

* A1^24: M24 6A (unsigned) and M24 3A with 2 of the 6 fixed points and 2 of the 6 three-cycles
  negated (all 225 choices);
* A2^12: one permutation per M12 cycle shape (found by 5-transitive completion of the hexad
  system), both lifts to 2.M12, and every choice of Weyl class {1, r, s} on one block per cycle.

Writes tests/data/front_b37_umbral_census.json.
"""
from __future__ import annotations

import itertools
import json
import random
import sys
from collections import Counter
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from strings4d import front_b37 as f  # noqa: E402
from strings4d.niemeier_glue import code  # noqa: E402


def planes_report(name, w):
    det_s, cnt, reps = f.a2_2_planes(name, w)
    h1 = [f.h1_holds(name, u, v, w) for u, v in reps.get(1728, [])]
    return {"det_S": det_s, "planes": {str(k): v for k, v in sorted(cnt.items())},
            "d1_three_planes": len(h1), "d1_three_h1": sum(h1)}


def a1_census():
    out = []
    w = f.a1_element(f.M24_6A)
    out.append({"element": "M24 6A", **planes_report("A1^24", w)})
    cyc = f.cycles(f.M24_3A)
    fix = [c for c in cyc if len(c) == 1]
    tri = [c for c in cyc if len(c) == 3]
    golay = code("A1^24")
    for fs in itertools.combinations(range(6), 2):
        for ts in itertools.combinations(range(6), 2):
            signs = [1] * 24
            for k in fs:
                signs[fix[k][0]] = -1
            for k in ts:
                signs[tri[k][0]] = -1
            flip = {fix[k][0] for k in fs} | {i for k in ts for i in tri[k]}
            octad = tuple(1 if i in flip else 0 for i in range(24)) in golay
            w = f.a1_element(f.M24_3A, signs)
            assert f.is_six_a(w)
            out.append({"element": f"M24 3A signed {fs} {ts}", "octad": octad,
                        **planes_report("A1^24", w)})
            print(out[-1], flush=True)
    return out


def _hexad_completion(hexads, h_list, img5):
    p = list(img5) + [None] * 7

    def rec(k, used):
        if k == 12:
            return list(p)
        for t in range(12):
            if t in used:
                continue
            p[k] = t
            if all(frozenset(p[i] for i in h) in hexads for h in h_list if max(h) == k):
                r = rec(k + 1, used | {t})
                if r:
                    return r
        p[k] = None
        return None
    return rec(5, set(img5))


def m12_representatives(seed=5):
    cw = code("A2^12")
    hexads = {frozenset(i for i in range(12) if x[i]) for x in cw if sum(1 for y in x if y) == 6}
    h_list = list(hexads)
    rng, reps = random.Random(seed), {}
    while len(reps) < len(f.M12_SHAPES) - 1:            # 1^12 is the identity
        p = _hexad_completion(hexads, h_list, rng.sample(range(12), 5))
        if p is not None:
            s = f.cycle_shape(p)
            if s in f.M12_SHAPES:
                reps.setdefault(s, p)
    reps[(1,) * 12] = list(range(12))
    return reps


def a2_census():
    out = []
    weyl = {"1": sp.eye(2), "r": f.A2_ROT, "s": f.A2_REF}
    exps = {}
    for ln in (1, 2, 3, 6):
        for lab, mu in f.MONODROMY_A2.items():
            e = f._cyclotomic_exponents(f._cycle_poly(ln, mu))
            exps[(ln, lab)] = None if e is None else tuple(e[n] for n in (1, 2, 3, 6))
    target = (8, 4, 4, 2)
    for shape, p in sorted(m12_representatives().items()):
        lifts = [e for e in itertools.product((1, -1), repeat=12)
                 if f.preserves_code("A2^12", p, e)]
        cyc = f.cycles(p)
        for e in lifts:
            sign = [1 if sp.prod([e[i] for i in c]) == 1 else -1 for c in cyc]
            for choice in itertools.product("1rs", repeat=len(cyc)):
                # monodromy of a cycle = (product of the lift signs) x (Weyl element on its first
                # block); cheap frame-shape test on the cyclotomic exponents first
                labs = [ch if sg == 1 else "-" + ch for ch, sg in zip(choice, sign, strict=True)]
                vecs = [exps[(len(c), lab)] for c, lab in zip(cyc, labs, strict=True)]
                if any(v is None for v in vecs):
                    continue
                if tuple(map(sum, zip(*vecs, strict=True))) != target:
                    continue
                first = {c[0]: weyl[ch] for c, ch in zip(cyc, choice, strict=True)}
                blocks = {i: (p[i], first.get(i, sp.eye(2)) * e[i]) for i in range(12)}
                w = f.a2_element(blocks)
                assert f.is_six_a(w)
                out.append({"element": f"M12 {shape} lift {e[0]} monodromies {labs}",
                            "shape": list(shape), **planes_report("A2^12", w)})
                print(out[-1], flush=True)
    return out


if __name__ == "__main__":
    data = {"A1^24": a1_census(), "A2^12": a2_census()}
    summary = {name: Counter((r["det_S"], r["d1_three_planes"], r["d1_three_h1"],
                              r.get("octad"), tuple(r.get("shape", ()))) for r in rows)
               for name, rows in data.items()}
    data["summary"] = {k: [list(map(str, key)) + [n] for key, n in v.items()]
                       for k, v in summary.items()}
    path = ROOT / "tests" / "data" / "front_b37_umbral_census.json"
    path.write_text(json.dumps(data, indent=1, default=str) + "\n")
    print(json.dumps(data["summary"], indent=1))
