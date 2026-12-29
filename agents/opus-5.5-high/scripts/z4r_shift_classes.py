# ruff: noqa: E501, E402, E741
r"""Fields with all momenta of the strings with one more order-3 shift, every half turn with W -> -W, and the test of Z4R of z4r_build_classes.py  (task z4r-shift, step 3)

fields(lat, h, s, kappa): a2cubed_check_engine.py (18 elements); the name of planes 1 and 2 and the label of the torsion are fixed by comparing all net numbers with a2cubed_index.py.
Run: python FILE INDEX.json OUT.json EXE [from to [quick|full|forces|auto [turn|pure [largest k_Y]]]]      quick: only the extra pairs and the forces; forces: half turns only where the forces can meet; auto: full for k_Y <= 5/3, forces above
"""
import json
import sys
import time
import types
from collections import Counter
from fractions import Fraction as Fr

import a2cubed_index as ai
import a2cubed_lattices as al
import numpy as np

if "z4r_build_engine" not in sys.modules:                                      # keep the engine with 18 elements: z4r_build_engine.py replaces it by one with 6
    sys.modules["z4r_build_engine"] = types.ModuleType("z4r_build_engine")
import a2cubed_check_engine as ce
import a2cubed_couplings as co
import a2cubed_rules as ru
import z4r_build_classes as zc
import z4r_build_phases as zp
from a2cubed_check_left import Left
from forces_filter_lists import extra, short
from forces_filter_lists import test as test_forces
from z4r_build_index import algebra
from z4r_shift_index import roots
from z4r_shift_scan import turn

assert len(ce.G18) == 18
HALF = ("1++-", "1---", "1+-+", "1-++")
LEFT = {}


def right():
    """Right side of a2cubed_check_engine.py; without a turn in phi when z4r_shift_scan.turn("pure") is on."""
    d = dict(ce.a2cubed_right())
    if not ai.ANG[1].any():
        zero = (Fr(0),) * 3
        d["V"], d["r"] = (d["V"][0], zero), (d["r"][0], (*zero, Fr(0)))
    return d


def vectors(fl):
    """a2cubed_couplings.vectors with the gauge bosons of the sectors of phi (they exist only when phi does not move the right side)."""
    out = {}
    for g, pl, pr, _, lv, _ in ru.states(fl.m, 1.0):
        if lv == 0:
            assert g[0] == 0 and not pr.any()
            m = pl @ fl.lat.nu
            out[tuple(ru.ints(216 * (pl + m), 1e-3).tolist())] = 0, (*ru.ints(216 * (pl - m), 1e-3).tolist(), *(0,) * 6)
    return out


def fields(lat, h, s, kappa):
    k = id(lat)
    if k not in LEFT:
        LEFT[k] = Left(lat.kinds, lat.code, lat.perm, lat.sign)
        assert np.array_equal(LEFT[k].nu, lat.nu)
    m = ai.Index(lat, h, s, kappa)
    p, n = m.net()
    b, seen = ai.merged(lat, p, n), []
    for order in ((0, 1, 2), (1, 0, 2)):
        for t in ((kappa + 1) % 3, (kappa + 2) % 3, kappa):                    # the first one is right in most lattices
            fl = ru.Fields(0, ce.Model(LEFT[k], right(), lat.R[list(order)], h, s, t), None)
            q = np.array([f.charge for f in fl.f], float) / 432
            a = ai.merged(lat, q, np.ones(len(q)))
            d = min(sum(abs(a.get(x, 0) - g * b.get(x, 0)) for x in {*a, *b}) for g in (1, -1))
            if not d:
                fl.engine = (order, t)
                return fl, m
            seen.append(d)
    raise AssertionError(("engine and index disagree", seen))


def load(lat, h, s, kappa, c, w, Y):
    """As z4r_build_phases.load: fields with labels (l1, l2, 2T, 6Y), Q = (0, 1, 1, 1)."""
    fl, m = fields(lat, h, s, kappa)
    alg, back = algebra(lat.euclid(roots(m))), np.linalg.inv(lat.chol)
    a, b = alg[c][2] @ back
    wk, y, k3 = alg[w][2][0] @ back, np.array(Y) @ back, alg[c][1]
    q = np.array([f.charge for f in fl.f]) / 432
    lab = np.stack([2 * lat.ip(q, v) / lat.ip(v, v) for v in (a, b, wk)], 1).round().astype(int)
    if (lab == (0, 1, 1)).all(1).sum() < (lab == (1, 0, 1)).all(1).sum():
        a, b, lab = b, a, lab[:, [1, 0, 2]]
    y6 = 6 * lat.ip(q, y)
    if np.median(y6[(lab == (0, 1, 1)).all(1)]) < 0:
        y6, y = -y6, -y
    for f, l, t in zip(fl.f, lab, y6, strict=True):
        f.lab = (*map(int, l), int(round(t)) if abs(t - round(t)) < 1e-3 else round(float(t), 3))
    fl.fr, fl.y, fl.sign, fl.alg, fl.k3 = [a, b, wk, y + (4 * a + 2 * b) / 3 + wk], y, 1, alg, k3
    return fl


def forces(fl, kY, level):
    """Extra pairs, and the range of 1/alpha where the three forces meet (forces_filter_rule.py: one loop, free masses, tolerance 0.5) for m_S = 1e9, 1e10, 1e11, 5e11.  level: common level of colour and weak force; the range is that of 1/alpha_3 = level x 1/alpha."""
    name = {(1, -1): "Q", (-1, -1): "~Q", (1, 0): "3", (-1, 0): "3b", (0, -1): "2", (0, 0): "1"}
    E = extra(Counter((name[f.lab[1], f.lab[2]], float(f.lab[3])) for f in fl.f if f.lab[0] == 0 and f.lab[1:3] in name))
    return short(E), test_forces(E, kY / level)


def fast():
    """Lift.quad as one product of matrices, and Rows.torus computed once (same results)."""
    import a2cubed_28_z4r_symmetry as sy

    def quad(s, k):
        if getattr(s, "_low", None) is None:
            s._low, s._dg = np.tril(s.B, -1).astype(np.int64), np.diag(s.B).astype(np.int64)
        k = np.asarray(k, dtype=np.int64)
        return Fr(int(k @ s._low @ k + (k * (k - 1) // 2) @ s._dg) % 2, 2)
    sy.Lift.quad = quad
    old = zc.Rows.torus

    def torus(s):                                                              # the same for every target
        if getattr(s, "_torus", None) is None:
            s._torus = old(s)
        return s._torus
    if old.__name__ == "torus" and old.__module__ != __name__:
        zc.Rows.torus = torus


def unique(acts):
    """One of each action on the fields."""
    seen, out = set(), []
    for a in acts:
        k = (tuple(a["image"]), tuple(a["phase"]))
        if k not in seen:
            seen.add(k)
            out.append(a)
    return out


def main(src, path, exe, first="0", last="1000000", quick="", kind="turn", kmax="3.7"):
    turn(kind)
    co.vectors = vectors
    fast()
    lats, out, tot = zp.lats(), [], Counter()
    for n, r in enumerate(json.load(open(src))["rows"]):
        if not int(first) <= n < int(last):
            continue
        lat, h, s = lats[r["case"]], np.array(r["h"]) / 144, np.array(r["s432"]) / 432
        for x in r["sm"]:
            for y in x["sol"]:
                if y["free"] or y["kY"] / x["levels"][1] > float(kmax):
                    tot["free Y or k_Y too large"] += 1
                    continue
                t0 = time.time()
                fl = load(lat, h, s, r["kappa"], x["c"], x["w"], y["Y"])
                ex, fo = forces(fl, y["kY"], x["levels"][0])
                tot["forces can meet, m_S >= 1e9"] += bool(fo and any(fo.values()))
                if quick == "quick" or ((quick == "forces" or (quick == "auto" and y["kY"] / x["levels"][1] > 1.67)) and not (fo and any(fo.values()))):
                    out.append({"row": n, "parent": r["parent"], "algebra": r["algebra"], "kY": y["kY"], "levels": x["levels"], "extra": ex, "forces": fo})
                    print(n, r["parent"], r["algebra"], "k_Y", y["kY"], x["levels"], "extra pairs [Q, u, d, H, e], others", ex, "forces", fo, flush=True)
                    json.dump({"count": dict(tot), "rows": out}, open(path, "w"), default=str)
                    continue
                try:
                    acts, m = zp.actions(fl, r["case"], h, want=HALF, s=s)
                except (AssertionError, StopIteration) as e:
                    acts, m = [], f"no lift: {repr(e)[:60]}"
                acts = unique(acts)
                res = [{"kind": a["kind"], "with left lattice": a["with left lattice"], "cubic": a["cubic"], "violations": a["cubic violations"], "control": a["control W + 1/2: violations"]} | zc.test(fl, a, exe) for a in acts]
                for t, a in zip(res, acts, strict=True):                       # without a solution modulo 2 there is none with extra pairs of class 0 either
                    t["loose"] = zc.loose(fl, a, exe) if t.get("parities") else None
                cont = Counter(f.lab for f in fl.f)
                rec = {"row": n, "parent": r["parent"], "case": r["case"], "h": r["h"], "s432": r["s432"], "kappa": r["kappa"], "members": r["members"], "c": x["c"], "w": x["w"], "Y": y["Y"], "kY": y["kY"], "levels": x["levels"], "algebra": r["algebra"], "extra pairs [Q, u, d, H, e], others": ex, "forces": fo,
                       "fields": len(fl.f), "half turns": m, "tests": res, "content": sorted((str(k), v) for k, v in cont.items() if k[0] == 0 and k[1] in (0, 1, -1) and k[2] <= 0)}
                out.append(rec)
                tot["looked at"] += 1
                tot["no action" if not res else "with an action"] += 1
                tot["clean"] += any(t.get("good") for t in res)
                tot["families alike"] += any((t.get("loose") or {}).get("core") for t in res)
                tot["violations"] += sum(t["violations"] for t in res)
                tot["cubics"] += sum(t["cubic"] for t in res)
                print(n, r["parent"], r["algebra"], "k_Y", y["kY"], x["levels"], "half turns", m, [(t["kind"], t["cubic"], t["violations"], t.get("note"), t.get("parities"), t.get("good"), t.get("planted found"), t.get("loose") and {k: t["loose"][k] for k in ("core", "all")}) for t in res], round(time.time() - t0), "s", flush=True)
                json.dump({"count": dict(tot), "rows": out}, open(path, "w"), default=str)
    print(dict(tot))


if __name__ == "__main__":
    main(*sys.argv[1:])
