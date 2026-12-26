# ruff: noqa: E501
"""B565D9970A05 class 18 once more with the complete selection rules (task b565-redo).

Table: RULE_I=exact b565_walk.py table ... 18 T.pkl 10 8 7 6 6; b565_top_rule_walk.py exact; FILE zeros (the zero terms of b565-descent, by monomial); exact_higher_apply.py table (computed degree 5 and 6).
The W of a draw: m.draw(default_rng(HIGH)) on the complete table, with the computed degree-5 and degree-6 values imposed inside every hidden invariant (exact_higher_apply.constrained).
Two laws for everything that is drawn (W and the mass tensors), same seeds: U modulus uniform in 0.5 to 1.5 (the law of the code), L modulus log-uniform in 1/3 to 3; free phase.
`counts`   rows of the table by tensor and total degree against the stored classification of rule-i-audit and against the raw table without rule I.
`ref`      the degree-10 vacuum B (a zero of the incomplete W, data/b565_descent_points.jsonl) followed to the W of each draw and law, certified in 113-bit numbers, six draws of the masses.
`jac`, `seek`, `hop`, `cross`, `table`   those of b565_descent.py on the complete table with the law given; the mu term of the cost is the window 1e2 to 1e4 GeV.
Every forces number carries the string thresholds of the content at the orbifold point (DELTA); certified points also give the number without them.
`nu`       neutrinos and pair masses with spectra in 50-digit numbers, no double-precision massless threshold.
`store`    certificate with field names, every coefficient of W and every point written with 51 digits (b565_degree9_check.py check reads it with mpmath alone); `summary` the thirteen checks of every certified point of a file.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE counts T.pkl AUDIT.json RAW.pkl OUT.json | python FILE zeros X.pkl data/b565_descent_zeros.json Z.pkl
     ... python FILE ref NEW.pkl OLD.pkl POINTS.jsonl OUT.jsonl HIGH [HIGH ...]
     ... python FILE jac|seek|hop|cross|table LAW ARGUMENTS OF b565_descent.py
     ... python FILE store LAW NEW.pkl POINTS.jsonl HIGH OUT.json.gz [TAG] | python FILE summary POINTS.jsonl OUT.json
     ... python FILE walk LAW ARGUMENTS OF b565_top_rule_walk.py walk | python FILE classcert LAW ARGUMENTS OF b565_degree9_classes.py certify   (other classes, forces with the thresholds)
"""

import gzip
import json
import pickle
import sys
from collections import Counter
from math import pi

import a2cubed_b8_walk as bw
import a2cubed_two_loops as tl
import b565_degree9_solve as so
import b565_degree9_three as th
import b565_descent as bd
import b565_top_rule_true as tz
import exact_higher_apply as xa
import numpy as np
import z3xz6_solve as zs

LAW = "U"
WINDOW = (2.0, 4.0)                                                      # log10 of mu in GeV
LAWS = {"U": "modulus uniform in 0.5 to 1.5, free phase", "L": "modulus log-uniform in 1/3 to 3, free phase"}
CHECKS = ("2 mu <= 1e10 GeV", "2w mu in 1e2 to 1e4 GeV", "3 top H_u", "4 Q d octet massive", "5 e massive", "6 L W3 massive", "7 forces", "8 proton dim 5", "9 proton dim 6", "10 up hierarchy", "11 bottom/top", "12 tau/bottom", "13 neutrino")
DELTA = (-4.93337448, -5.09642232, -5.50411946)                         # Delta/k of colour, weak, hypercharge at the orbifold point (class_thresholds.thresholds, local-551d-thresholds @ 74d77e6b, R7748)
SHIFT = np.array(DELTA) * tl.K / 4 / pi                                  # what a2cubed_two_loops.Model.miss subtracts from F_a
OLD_SETUP, OLD_PARTS, OLD_CERTIFY = bd.setup, bd.parts, bd.certify


class Loops(bw.Loops):
    """Every forces number carries the string thresholds of the content (b565_walk.Phys starts from Delta = 0)."""

    def __init__(self):
        super().__init__()
        self.f0 = self.f0 - SHIFT


bw.Loops = Loops


def modulus(rng, n):
    return rng.uniform(0.5, 1.5, n) if LAW == "U" else np.exp(rng.uniform(-np.log(3), np.log(3), n))


def coefficient(rng, n):
    return modulus(rng, n) * np.exp(2j * pi * rng.random(n))


def draw_masses(self, rng):
    z = self.d["size"]
    self.c = np.where(z != 0, z, modulus(rng, len(z))) * np.exp(2j * pi * rng.random(len(z)))


def law(name):
    global LAW
    assert name in LAWS
    LAW = name
    zs.coefficient, bw.Phys.draw = coefficient, draw_masses
    th.STORE.clear()


def setup(path, high):
    """b565_descent.setup with the computed degree-5 and degree-6 coefficients imposed on the draw."""
    d, m, p = OLD_SETUP(path, high)
    was = {tuple(x): c for x, c in zip(np.asarray(m.x).tolist(), m.c, strict=True)}
    c, stat = xa.constrained(m, m.ex, was)
    bd.put(m, c)
    m.stat = {k: v for k, v in stat.items() if 4 < k < 7}
    return d, m, p


def parts(q):
    """The cost of b565-descent with the mu term as a window."""
    out = OLD_PARTS(q)
    if "mu" in out:
        lg = float(np.log10(max(q["mu GeV"], 1e-300)))
        out["mu"] = 0.6 * (max(0, lg - WINDOW[1]) + max(0, WINDOW[0] - lg))
    return out




OLD_MEASURE, ROBUST = bd.measure, False


def measure(d, p, v, k=bd.K, seed=100):
    """bd.measure; with ROBUST the weight of the top H_u is the least over the six draws of the masses (a descent on one draw alone lost the top in the other draws)."""
    q, r = OLD_MEASURE(d, p, v, k, seed)
    if ROBUST and seed == 100:
        w = [q["top weight"]]
        for s in range(101, 106):
            if ("c", s, k) not in th.STORE:
                OLD_MEASURE(d, p, v, k, s)
            p.c = th.STORE["c", s, k].copy()
            ml = p.tensors(v)["ML"]
            w.append(float(abs(p.higgs(ml[np.ix_(p.oh, p.ol)])[0][d["cubic"][0]]) ** 2))
        p.c = th.STORE["c", seed, k].copy()
        q["top weight"] = min(w)
    return q, r


def thirteen(points, scores, vev):
    """Pass (True or False) of the thirteen checks of one draw of the masses, and of the three additions."""
    p = [z == 2 for z in points]
    return [p[0], WINDOW[0] <= scores[0] <= WINDOW[1], *p[1:]], [scores[8] >= -6, 10 ** scores[13] >= 0.4, vev <= 0.5]


def digest(rec):
    """Thirteen checks over the six draws of the masses of a certified record."""
    six = rec["six draws"]
    rows = [thirteen(p, s, rec["largest vev"]) for p, s in zip(six["points"], six["scores (names in SCORES)"], strict=True)]
    frac = np.array([r[0] for r in rows]).mean(0)
    add = np.array([r[1] for r in rows]).mean(0)
    sc = np.array(six["scores (names in SCORES)"])
    return {"checks": list(CHECKS), "share of the six mass draws that pass": frac.round(2).tolist(), "pass (at least 4 of 6), of the thirteen with the mu window": int((frac[1:] >= 4 / 6 - 1e-9).sum()), "safe (6 of 6)": int((frac[1:] == 1).sum()),
            "with octet and W3 chosen, forces pass in": float(np.mean([f <= 0.5 for f in six["forces, octet and W3 chosen"]])), "additions (up/top >= 1e-6, y_t >= 0.4, vev <= 0.5), share": add.round(2).tolist(),
            "median scores": dict(zip(bd.SCORES, np.median(sc, 0).round(3).tolist(), strict=True)), "min scores": np.min(sc, 0).round(3).tolist(), "max scores": np.max(sc, 0).round(3).tolist(), "cost": [round(c, 2) for c in six["cost"]]}


def certify(d, m, p, v, tag, h, extra):
    rec = OLD_CERTIFY(d, m, p, v, tag, h, {"law": LAW, "law of the draws": LAWS[LAW], **extra})
    if rec["solved"]:
        x = np.array([complex(*z) for z in rec["v"]])
        base, on = bd.moduli(m, x)
        f0 = p.f.f0
        p.f.f0 = f0 + SHIFT                                              # once without the thresholds, to compare with older reports
        bare = [bd.measure(d, p, x, bd.K, s)[0] for s in range(100, 106)]
        p.f.f0 = f0
        rec["thirteen"] = digest(rec) | {"real flat directions that are not gauge (numbers chosen)": len(base), "forces with string thresholds, six draws": [q["forces"] for q in (bd.measure(d, p, x, bd.K, s)[0] for s in range(100, 106))],
                                         "forces without string thresholds, six draws": [q["forces"] for q in bare], "forces, octet and W3 chosen, without string thresholds": [q["forces, octet and W3 chosen"] for q in bare], "forces, octet and W3 chosen, with string thresholds": rec["six draws"]["forces, octet and W3 chosen"],
                                         "Delta/k used (colour, weak, hypercharge)": list(DELTA)}
        h.write(json.dumps({"tag": tag, "solved": False, "kind": "thirteen checks of the point above", "law": LAW, "draw": extra.get("draw"), **rec["thirteen"]}, default=float) + "\n")
        h.flush()
        print("    thirteen:", rec["thirteen"]["share of the six mass draws that pass"], "pass", rec["thirteen"]["pass (at least 4 of 6), of the thirteen with the mu window"], "safe", rec["thirteen"]["safe (6 of 6)"], "moduli", len(base), "mu", 10 ** rec["thirteen"]["median scores"]["log mu GeV"], flush=True)
    return rec


bd.setup, bd.parts, bd.certify, bd.measure = setup, parts, certify, measure


def ref(path, old, points, out, *highs):
    """B of every draw: from the incomplete W to the complete W of law U, then from law U to law L."""
    log = lambda s: print(s, flush=True)  # noqa: E731
    fine = tuple(np.linspace(0, 1, 21))
    with open(out, "a", encoding="utf8") as h:
        for high in map(int, highs):
            law("U")
            r = [z for z in map(json.loads, open(points, encoding="utf8")) if z.get("solved") and z["tag"] == f"draw {high} | B, degree-10 vacuum"][-1]
            v = np.array([complex(*z) for z in r["v"]])
            d0, m0, _ = OLD_SETUP(old, high)
            was = {tuple(x): c for x, c in zip(np.asarray(m0.x).tolist(), m0.c, strict=True)}
            done = {}
            for name in ("U", "L"):
                law(name)
                d, m, p = setup(path, high)
                c1, x = m.c.copy(), np.asarray(m.x)
                if name == "U":
                    c0 = bd.projected(m, lambda t, was=was: was.get(t, 0))
                    start = v
                    print("draw", high, "monomials", len(c1), "by degree", np.bincount(x.sum(1))[3:].tolist(), "not in the old table", sum(tuple(t) not in was for t in x.tolist()), "| computed entries", json.dumps(m.stat), flush=True)
                elif "U" in done:
                    assert (x == done["U"][1]).all()
                    c0, start = done["U"][2], done["U"][0]
                else:
                    c0, start = bd.projected(m, lambda t, was=was: was.get(t, 0)), v
                tag = f"draw {high} law {name} | B, degree-10 vacuum | complete tables"
                print("  ", tag, flush=True)
                for steps in (None, fine):
                    th.STORE.clear()
                    y, e, off = bd.follow(m, start, c0, c1, log) if steps is None else bd.follow(m, start, c0, c1, log, steps)
                    if e < 1e-8 and np.abs(y).max() < 0.7:
                        break
                bd.put(m, c1)
                if e < 1e-8 and np.abs(y).max() < 0.7:
                    ok = (y != 0) & (start != 0)
                    rec = certify(d, m, p, y, tag, h, {"draw": high, "start": "B, degree-10 vacuum", "from": r["tag"] if name == "U" or "U" not in done else done["U"][3], "steps of the homotopy": 11 if steps is None else 21, "switched off": [str(d["keys"][i]) for i in off],
                                                        "moved, largest change of log10 |v|": float(np.abs(np.log10(np.abs(y[ok]) / np.abs(start[ok]))).max()), "computed entries by degree": m.stat})
                    if rec["solved"]:
                        done[name] = (np.array([complex(*z) for z in rec["v"]]), x.copy(), c1, tag)
                else:
                    h.write(json.dumps({"tag": tag, "solved": False, "law": name, "misfit": e, "draw": high, "largest vev": float(np.abs(y).max()), "kind": "not followed"}) + "\n")
                    h.flush()
                    print("    NOT FOLLOWED", tag, e, flush=True)


def counts(path, audit, raw, out):
    with open(path, "rb") as h:
        d = pickle.load(h)
    a = json.load(open(audit, encoding="utf8"))
    n = d["n"]
    legs = dict(zip(d["names"], [0, *(so.LEGS[t[0]] for t in d["names"][1:])], strict=True))
    deg = np.array([legs[d["names"][t]] for t in d["ten"]]) + (d["pos"] < n).sum(1)
    mine = Counter((d["names"][t], int(g)) for t, g in zip(d["ten"], deg, strict=True))
    theirs = {(k, g): z.get("kept by the exact rule", 0) for k, g, z in a["by tensor and total degree"]}
    diff = {f"{k} {g}": [mine.get((k, g), 0), theirs.get((k, g), 0)] for k, g in sorted(set(mine) | set(theirs)) if mine.get((k, g), 0) != theirs.get((k, g), 0)}
    by = lambda key: {k: sum(z.get(key, 0) for kk, _, z in a["by tensor and total degree"] if kk == k) for k in d["names"]}  # noqa: E731
    miss, miss_c, ex, ex_c = (by(s) for s in ("MISSING in old tables: flagged by the shortcut, inside a true invariant", "MISSING in old tables: flagged by the shortcut, inside a true invariant (a leg has hidden charge)",
                                                "kept by the shortcut, outside every invariant", "kept by the shortcut, outside every invariant (a leg has hidden charge)"))
    key = lambda q: {(int(t), int(e), tuple(sorted(int(i) for i in r if i < n))) for t, e, r in zip(q["ten"], q["ent"], q["pos"], strict=True)}  # noqa: E731
    with open(raw, "rb") as h:
        r = pickle.load(h)
    assert r["names"] == d["names"] and (np.asarray(r["ids"]) == np.asarray(d["ids"])).all()
    kd, kr = key(d), key(r)
    w = d["ten"] == 0
    res = {"note": "Rows of the complete class-18 table (RULE_I=exact) against the stored classification of rule-i-audit (same rule applied to the raw table) and against the raw table without rule I.",
           "rows": len(d["ten"]), "rows in the stored classification": sum(theirs.values()), "tensor and total degree where the counts differ (here, stored)": diff,
           "W by degree": np.bincount((d["pos"][w] < n).sum(1))[3:].tolist(), "W by degree, second code (inside an invariant, before the zeros)": [21, 62, 10, 242, 712, 2584, 5935, 18409],
           "rows by tensor": {k: sum(v for (kk, _), v in mine.items() if kk == k) for k in d["names"]},
           "raw table without rule I: rows": len(kr), "rows here that are not in the raw table": len(kd - kr), "rows of the raw table that the exact rule takes out": len(kr - kd),
           "against the table of exact-higher, by tensor: missing there with singlet legs (it had them)": miss, "missing there with a hidden-charged leg (new here)": miss_c, "kept there outside every invariant, singlet legs (out here)": ex, "the same with a hidden-charged leg (out here)": ex_c,
           "totals: new here in the tensors, out here in the tensors, out here in W": [sum(v for k, v in miss_c.items() if k != "W"), sum(v for k, v in ex.items() if k != "W") + sum(v for k, v in ex_c.items() if k != "W"), ex["W"] + ex_c["W"]]}
    json.dump(res, open(out, "w", encoding="utf8"), indent=1, default=int)
    print(json.dumps(res, indent=1, default=int), flush=True)


def zeros(table, file, out):
    """The zero terms of b565-descent taken out BY MONOMIAL (b565_descent_zeros.apply goes by row number of the old table, which is another table)."""
    import b565_descent_zeros as bz

    with open(table, "rb") as h:
        d = pickle.load(h)
    old = {tuple(q) for q in json.loads(open(file, encoding="utf8").read())["zero monomials"]}
    keep, stat = np.ones(len(d["ten"]), bool), Counter()
    for k, name, deg, q in bz.rows(d):
        if q in old:
            keep[k] = False
            stat["W" if name == "W" else "tensors", deg] += 1
    for k in ("ten", "ent", "pos", "size", "value"):
        d[k] = d[k][keep]
    d["zeros taken out"] = int((~keep).sum())
    with open(out, "wb") as h:
        pickle.dump(d, h)
    print("rows", len(keep), "zero monomials in the list", len(old), "rows taken out", int((~keep).sum()), sorted(stat.items()), "W rows left by degree", sorted(Counter(((d["pos"] < d["n"]).sum(1))[d["ten"] == 0].tolist()).items()), flush=True)


def store(name, path, points, high, out, tag=""):
    """bd.store with the law in the certificate; Q and xi with every digit they have."""
    import subprocess

    law(name)
    d, m, _ = setup(path, high)
    coef = tz.sharp(m)
    x = np.asarray(m.x)
    text = lambda z: np.format_float_scientific(z, precision=50, unique=False)  # noqa: E731  (51 significant digits: the 113-bit number itself, written out; not 51 digits of accuracy of the solution)
    num = lambda z: float(z) if isinstance(z, (float, np.float64)) else text(z)  # noqa: E731  (a double goes as a JSON number, which is read back exactly; its shortest decimal text is NOT the same number in 40 digits)
    cert = {"model": d["key"], "class": d["line"], "chi": d["chi"],
            "table": {"commit": subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, check=False).stdout.strip(), "command": "RULE_I=exact b565_walk.py table ... 18 T.pkl 10 8 7 6 6; b565_top_rule_walk.py exact; b565_redo.py zeros; exact_higher_apply.py table; b565_redo.setup",
                      "degree": bd.K, "seed": int(high), "high": int(high), "law": LAWS[name], "draw": "b565_redo.setup(ZC.pkl, seed): numpy default_rng(seed) for every term of degree 5 to 10 without a computed value, projected on the hidden invariants; computed degree-5 and degree-6 values imposed",
                      "exact": "21 cubic and 62 quartic terms; computed terms of degree 5 and 6 (exact-higher); zeros of b565-descent absent", "sharp": "coefficients made invariant under the hidden roots to 1e-30"},
            "fields": [{"name": str(a), "charges": np.asarray(q).astype(int).tolist()} for a, q in zip(d["keys"], d["charges"], strict=True)], "Q": [[num(z) for z in r] for r in np.asarray(m.Q)], "xi": [num(z) for z in np.asarray(m.xi)],
            "roots": [[[int(i), int(j), num(o[i, j])] for i, j in zip(*np.nonzero(o), strict=True)] for o in m.op],
            "W": {"exponents": [[[int(i), int(r[i])] for i in np.flatnonzero(r)] for r in x], "coefficients": [[text(z.real), text(z.imag)] for z in coef]}, "points": {}}
    for r in map(json.loads, open(points, encoding="utf8")):
        if r.get("solved") and r["draw"] == int(high) and r.get("law") == name and tag in r["tag"]:
            y, big_v, _, _ = tz.fine(m, np.array([complex(*z) for z in r["v"]]), bd.K, 30, 1e-15, coef)
            cert["points"][r["tag"]] = {"v": [[text(z.real), text(z.imag)] for z in y], "V at storing": big_v}
            print(r["tag"], f"V {big_v:.1e} on {(y != 0).sum()}", flush=True)
    with gzip.GzipFile(out, "wb", mtime=0) as h:
        h.write(json.dumps(cert, separators=(",", ":")).encode())
    print("written", out, "points", len(cert["points"]), "monomials", len(x), flush=True)


def summary(points, out):
    rows, last = [], None
    for r in map(json.loads, open(points, encoding="utf8")):
        if r.get("solved"):
            last = {"tag": r["tag"], "law": r.get("law"), "draw": r["draw"], "V": r["V"], "relative F": r["relative residual"], "relative D": r["relative residual of D"], "on": r["on"], "generators": r["generators"], "largest vev": r["largest vev"]}
            rows.append(last)
        elif r.get("kind") == "thirteen checks of the point above" and last and last["tag"] == r["tag"]:
            last |= {k: z for k, z in r.items() if k not in ("tag", "solved", "kind", "law", "draw")}
        elif r.get("kind") == "not followed":
            rows.append({"tag": r["tag"], "law": r["law"], "draw": r["draw"], "not followed, misfit": r["misfit"]})
    res = {"window of mu, log10 GeV": list(WINDOW), "laws": LAWS, "points": rows, "by law, the degree-10 vacuum B": {}}
    for name in LAWS:
        b = [r for r in rows if r["law"] == name and r["tag"].endswith("B, degree-10 vacuum | complete tables") and "checks" in r]
        if b:
            f = np.array([r["share of the six mass draws that pass"] for r in b])
            n = [r["pass (at least 4 of 6), of the thirteen with the mu window"] for r in b]
            res["by law, the degree-10 vacuum B"][name] = {"draws": [r["draw"] for r in b], "checks": list(CHECKS), "share of mass draws that pass, by W draw": f.tolist(), "of thirteen, passing by W draw": n, "min, median, max": [int(min(n)), float(np.median(n)), int(max(n))],
                                                           "pass in every W draw (at least 4 of 6 mass draws)": [CHECKS[i] for i in range(1, 13) if (f[:, i] >= 4 / 6 - 1e-9).all()], "safe in every W draw (6 of 6)": [CHECKS[i] for i in range(1, 13) if (f[:, i] == 1).all()],
                                                           "numbers chosen": sorted({r["real flat directions that are not gauge (numbers chosen)"] for r in b}), "median scores by W draw": [r["median scores"] for r in b]}
    json.dump(res, open(out, "w", encoding="utf8"), indent=1, default=float)
    print(json.dumps(res["by law, the degree-10 vacuum B"], indent=1, default=float), flush=True)
    for r in rows:
        print(r["tag"], "|", r.get("V"), r.get("share of the six mass draws that pass"), r.get("pass (at least 4 of 6), of the thirteen with the mu window"), r.get("cost"), flush=True)


def jacsum(file, out):
    """The count of b565_descent.jac read again with the thirteen checks (mu window, up/top >= 1e-6): which scores fail at the point and their rank along the flat set."""
    r = json.load(open(file, encoding="utf8"))
    j, q = np.array(r["J"]), r["at the point"]
    sc, pts = q["scores"], q["points"]
    rows = {0: not WINDOW[0] <= sc[0] <= WINDOW[1], 1: pts[1] < 2, 2: pts[2] < 2, 3: pts[3] < 2, 4: pts[4] < 2, 5: pts[5] < 2, 6: pts[6] < 2, 7: pts[7] < 2, 8: pts[8] < 2 and (sc[8] > -3 or sc[8] < -6) or sc[8] < -6, 9: sc[9] > np.log10(0.03), 10: pts[9] < 2, 11: pts[10] < 2, 12: pts[11] < 2}
    fail = [i for i, z in rows.items() if z]
    scale = np.maximum(np.abs(j).max(1), 1e-12)
    sv = np.linalg.svd(j[fail] / scale[fail, None], compute_uv=False) if fail else np.zeros(0)
    res = {"tag": r["tag"], "fields on": r["fields on"], "real flat directions": r["real flat directions"], "gauge directions": r["gauge directions"], "complex moduli": r["complex moduli"], "scores at the point (one draw of the masses, seed 100)": dict(zip(bd.SCORES, sc, strict=True)),
           "failing scores (thirteen checks, first draw of the masses)": [bd.SCORES[i] for i in fail], "singular values of the failing scores (each divided by its largest slope)": sv.round(4).tolist(), "rank of the failing scores (cut 1e-3)": int((sv > 1e-3 * sv.max(initial=1e-300)).sum()),
           "largest slope of each score": r["largest slope of each score along a flat direction"], "rank of the pair masses": r["rank, pair masses (how many can be chosen independently on the flat set, first order)"], "second differences": r["second differences (largest change of a score, +eps and -eps against the point)"]}
    json.dump(res, open(out, "w", encoding="utf8"), indent=1, default=float)
    print(json.dumps(res, indent=1, default=float), flush=True)


def nu(name, path, points, high, out, tag=""):
    """Neutrinos and the pair masses once more WITHOUT a double-precision threshold: the tensors are summed and their spectra taken in 50-digit numbers (mpmath) at the certified point
    (113-bit vevs), consistent order, six draws of the masses. Neutrinos: singular values of Y N^-1 Y^T with the whole N (no state is called massless); the light L and H_u come from the
    double-precision masses (they are well separated). Returned next to the double-precision answer of b565_walk.Phys.numbers (threshold 1e-13 on N)."""
    import a2cubed_alist_walk as aw
    import mpmath as mp

    mp.mp.dps = 50
    law(name)
    d, m, p = setup(path, high)
    coef, n, ph = tz.sharp(m), d["n"], d["phase"]
    big = lambda z: mp.mpf(np.format_float_scientific(z, precision=45, unique=False))  # noqa: E731
    res = []
    for r in map(json.loads, open(points, encoding="utf8")):
        if not (r.get("solved") and r["draw"] == int(high) and r.get("law") == name and tag in r["tag"]):
            continue
        y = tz.fine(m, np.array([complex(*z) for z in r["v"]]), bd.K, 30, 1e-15, coef)[0]
        x = y.astype(complex)
        vm = [mp.mpc(big(z.real), big(z.imag)) for z in y]
        rows = []
        for s in range(100, 106):
            q, rr = bd.measure(d, p, x, bd.K, s)                          # leaves in p.c the coefficients of this draw cut at consistent order
            t = p.tensors(x)

            def tensor(nm, p=p, vm=vm):
                i = d["names"].index(nm)
                o = [mp.mpc(0)] * int(np.prod(d["shape"][nm]))
                for k in np.flatnonzero((d["ten"] == i) & (p.c != 0)):
                    z = mp.mpc(float(p.c[k].real), float(p.c[k].imag))
                    for a in d["pos"][k]:
                        if a < n:
                            z *= vm[a]
                    o[int(d["ent"][k])] += z
                return np.array(o, object).reshape(d["shape"][nm])

            sv = lambda a: sorted(float(mp.log10(z)) if z > 0 else -999.0 for z in mp.svd_c(mp.matrix(a.tolist()), compute_uv=False))  # noqa: E731
            mn = tensor("MN")
            big_n = mp.matrix((mn + mn.T).tolist())
            sn = sorted(mp.svd_c(big_n, compute_uv=False))
            ml = t["ML"]
            hu = p.higgs(ml[np.ix_(p.oh, p.ol)])[0]
            la, lb = p.r["L"] != ph["Hu"], p.co["L"] == ph["L"]
            ll = bw.null(ml[np.ix_(la, lb)], 3)
            yn = tensor("yn")
            yy = mp.matrix(3, yn.shape[2])
            for i in range(3):
                for c in range(yn.shape[2]):
                    yy[i, c] = sum(yn[a, b, c] * mp.mpc(complex(ll[a, i])) * mp.mpc(complex(hu[b])) for a in range(yn.shape[0]) for b in range(yn.shape[1]))
            see = yy * (mp.inverse(big_n) * yy.T)
            mnu = sorted(float(z * aw.VH**2 / aw.MS * 1e9) for z in mp.svd_c(see, compute_uv=False))
            md, mlm = tensor("Md"), tensor("ML")
            od, ev, ob, eb = p.co["d"] == ph["d"], p.co["d"] != ph["d"], p.r["d"] == ph["d"], p.r["d"] != ph["d"]
            pairs = {"Q": sv(tensor("MQ")), "d, odd block": sv(md[np.ix_(ob, od)]), "d, even block": sv(md[np.ix_(eb, ev)]), "Higgs block of L": sv(mlm[np.ix_(p.oh, p.ol)]), "L block": sv(mlm[np.ix_(la, lb)]),
                     "W3": [float(mp.log10(abs(2 * z))) for z in tensor("MW3").ravel()], "octet": [float(mp.log10(abs(2 * z))) for z in tensor("Moctet").ravel()]}
            rows.append({"mass draw": s, "N: number of states": len(sn), "N: log10 of the three smallest masses (string units), 50 digits": [float(mp.log10(z)) for z in sn[:3]], "N: smallest mass GeV": float(sn[0] * aw.MS),
                         "N below 1e-13 (called massless in double precision)": int(sum(z < mp.mpf("1e-13") for z in sn)), "neutrinos eV, 50 digits, whole N (Majorana)": mnu,
                         "double precision: N without mass, Dirac eV, seesaw eV": [int(rr["N without mass"]), float(rr["Dirac, eV"]), [float(z) for z in rr["neutrinos, eV"]]],
                         "check 13 passes, 50 digits": bool(0.03 <= mnu[-1] <= 0.5), "check 13 passes, double precision": bool(q["points"][11] == 2),
                         "log10 singular values of the pair mass blocks, 50 digits (string units; the L block has 3 fewer rows than columns? see shapes)": pairs,
                         "double precision, sorted masses by kind": {k: np.sort(np.asarray(rr[k]).ravel()).tolist() for k in p.kinds}})
            print(r["tag"], "mass draw", s, "| N smallest log10", rows[-1]["N: log10 of the three smallest masses (string units), 50 digits"], "| nu eV (50 digits)", [f"{z:.3g}" for z in mnu], "| double:", rows[-1]["double precision: N without mass, Dirac eV, seesaw eV"][:2], flush=True)
        res.append({"tag": r["tag"], "law": name, "draw": int(high), "digits": 50, "six draws of the masses": rows, "check 13 (neutrino between 0.03 and 0.5 eV): share of the six, 50 digits": float(np.mean([z["check 13 passes, 50 digits"] for z in rows])),
                    "heaviest neutrino eV, min median max over the six": np.percentile([z["neutrinos eV, 50 digits, whole N (Majorana)"][-1] for z in rows], [0, 50, 100]).tolist()})
    with open(out, "a", encoding="utf8") as h:
        for z in res:
            h.write(json.dumps(z, default=float) + "\n")


def with_law(f):
    def run(name, *a):
        global ROBUST
        if name.endswith("+top"):                                        # LAW+top: the top H_u is asked in all six draws of the masses at every accepted step
            name, ROBUST = name[:-4], True
        law(name)
        return f(*a)
    return run


if __name__ == "__main__":
    import b565_degree9_classes as cl
    import b565_top_rule_walk as tw

    f = {"counts": counts, "zeros": zeros, "jacsum": jacsum, "nu": nu, "ref": ref, "store": store, "summary": summary, **{k: with_law(getattr(bd, k)) for k in ("jac", "seek", "hop", "cross", "table")}, "walk": with_law(tw.walk), "classcert": with_law(cl.certify)}
    f[sys.argv[1]](*sys.argv[2:])
