# ruff: noqa: E501
"""Joint descent along the flat set of the class-18 vacua of B565D9970A05, degree 10 (task b565-descent).

Table: the one of b565_walk.py + b565_top_rule_walk.py exact, without the terms that the zero rules kill (b565_descent_zeros.py apply). All terms of W of degree >= 5 that stay are
drawn with one seed (HIGH) and projected on the hidden invariants of the monomials that stay; cubic and quartic terms are exact.
`carry`    the stored points (certificate of b565-degree9 and the end of its descent on the forces) are zeros of the OLD coefficients. They are followed to the new ones:
           coefficients (1 - t) old + t new, both projected on the new invariants, t in steps, least squares in log v at each step; then the certificate in 113-bit numbers.
`jac`      Jacobian of the scores (the twelve points as continuous numbers) against the flat directions at a zero, by finite differences, solving again after each step.
`descend`  projected-gradient descent of the joint cost of the criteria; the gradient is taken along the flat directions themselves (moduli and phases).
`store`    certificate with field names for b565_degree9_check.py check.
`table`    the numbers of one point for the report.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE carry TABLE.pkl CERT.json.gz THREE.json OUT.jsonl HIGH [HIGH ...]
     ... python FILE jac TABLE.pkl POINTS.jsonl TAG OUT.json | python FILE descend TABLE.pkl POINTS.jsonl TAG SECONDS OUT.jsonl
     ... python FILE store TABLE.pkl POINTS.jsonl HIGH OUT.json.gz [TAG] | python FILE table TABLE.pkl POINTS.jsonl TAG OUT.json
"""

import gzip
import json
import sys
import time

import a2cubed_28_joint as jt
import a2cubed_alist_walk as aw
import b565_degree9_solve as so
import b565_degree9_three as th
import b565_top_rule_true as tz
import b565_top_rule_walk as tw
import numpy as np

K = 10
SCORES = ("log mu GeV", "top weight", "log least Q d octet", "log least e", "log least L W3", "forces", "dim 5", "dim 6", "log up/top", "log charm/top", "log bottom/top", "log tau/bottom", "log nu eV", "log y_t")


def setup(path, high):
    d, m, p = tw.setup(path, K)
    m.draw(np.random.default_rng(int(high)))
    m.charges, m.seen, m.xold = d["charges"], None, None
    return d, m, p


def put(m, c):
    m.c, m.seen, m.xold = np.asarray(c), None, None


def projected(m, get):
    """The coefficients get(exponents) on the rows of m.x, projected on the hidden invariants of m (degree >= 5 only; the exact ones stay)."""
    val = {}
    for x, blocks, _ in m.part:
        a, b = np.array([get(tuple(r)) for r in x.tolist()]), np.zeros(len(x), complex)
        for k, s in blocks:
            b[k] = s.T @ (s @ a[k])
        for r, z in zip(x.tolist(), b, strict=True):
            val[tuple(r)] = z
    return np.array([c if sum(r) <= 4 else val[tuple(r)] for r, c in zip(m.x.tolist(), m.c, strict=True)])


def measure(d, p, v, k=K, seed=100):
    """The numbers of one draw of the mass terms at consistent order."""
    q, r = th.measure(d, p, v, k, seed)
    lg = lambda x: float(np.log10(max(x, 1e-300)))  # noqa: E731
    low = lambda *t: lg(min(float(np.min(r[a])) for a in t if a in r and len(r[a])) * aw.MS)  # noqa: E731
    q |= {"bottom/top": float(r["yd"][2] / r["yu"][2]), "tau/bottom": float(r["ye"][2] / max(r["yd"][2], 1e-300)), "nu eV": float(max(r["neutrinos, eV"][2], r["Dirac, eV"])), "vev": float(np.abs(v).max()),
          "strange/bottom": float(r["yd"][1] / max(r["yd"][2], 1e-300)), "down/bottom": float(r["yd"][0] / max(r["yd"][2], 1e-300)), "mu/tau": float(r["ye"][1] / max(r["ye"][2], 1e-300)), "e/tau": float(r["ye"][0] / max(r["ye"][2], 1e-300))}
    q["log pair masses GeV"] = [lg(float(x) * aw.MS) for t in p.kinds for x in np.sort(np.asarray(r[t]).ravel())]
    q["scores"] = [lg(q["mu GeV"]), q["top weight"], low("Q", "d", "octet"), low("e"), low("L", "W3"), q["forces"], q["dim 5"], q["dim 6"], lg(q["up/top"]), lg(q["charm/top"]), lg(q["bottom/top"]), lg(q["tau/bottom"]), lg(q["nu eV"]), lg(q["y_t"])]
    return q, r


CHOSEN = False                                                           # second column (owner, 25 December): the masses of the octet and the weak triplet are chosen by hand


def cost(q):
    """The joint cost of the criteria (section 4), zero inside every window. With CHOSEN the miss of the forces is the one with the octet and W3 masses chosen."""
    lg = lambda x: float(np.log10(max(x, 1e-300)))  # noqa: E731
    up, ch, bt, tb, nu = lg(q["up/top"]), lg(q["charm/top"] / 0.03), lg(q["bottom/top"]), lg(q["tau/bottom"]), q["nu eV"]
    parts = {"forces": 2 * max(0, q["forces, octet and W3 chosen" if CHOSEN else "forces"] - 0.5), "dim 5": 0.7 * max(0, q["dim 5"] - 10), "dim 6": 0.5 * max(0, q["dim 6"]), "up": max(0, -6 - up) + max(0, up + 3), "charm": 2 * max(0, ch),
             "bottom": max(0, -3 - bt) + 2 * max(0, bt + 1), "tau": max(0, abs(tb) - 1), "nu": 0.5 * (max(0, lg(0.03 / max(nu, 1e-300))) + max(0, lg(nu / 0.5))), "mu": 0.6 * max(0, lg(q["mu GeV"]) - 10), "vev": 10 * max(0, q["vev"] - 0.5)}
    return float(sum(parts.values())), {a: round(b, 3) for a, b in parts.items() if b}




def strict(q, chosen=False):
    """All twelve points of b565_walk.points and the three additions of the criteria; `chosen`: point 7 with the octet and W3 masses chosen by hand."""
    pts = list(q["points"])
    if chosen:
        pts[5] = 2 if q["forces, octet and W3 chosen"] <= 0.5 else 0
    return bool(min(pts) == 2 and q["up/top"] >= 1e-6 and q["y_t"] >= 0.4 and q["vev"] <= 0.5)


def certify(d, m, p, v, tag, h, extra):
    rec = so.finish_quad(d, m, p, v, K, tag, h, extra)
    if rec["solved"]:
        x = np.array([complex(*z) for z in rec["v"]])
        rows = [measure(d, p, x, K, s)[0] for s in range(100, 106)]
        rec["six draws"] = {"points": [q["points"] for q in rows], "passes all twelve with the additions": [strict(q) for q in rows], "the same with octet and W3 chosen": [strict(q, True) for q in rows], "forces, octet and W3 chosen": [q["forces, octet and W3 chosen"] for q in rows], "cost": [cost(q)[0] for q in rows],
                            "pass, points 2 to 13": (np.array([q["points"] for q in rows]) == 2).mean(0).round(2).tolist(), "scores (names in SCORES)": [q["scores"] for q in rows]}
        print("    six draws of the masses: pass", rec["six draws"]["pass, points 2 to 13"], "all twelve", rec["six draws"]["passes all twelve with the additions"], "with octet and W3 chosen", rec["six draws"]["the same with octet and W3 chosen"], "cost", [round(c, 2) for c in rec["six draws"]["cost"]], flush=True)
    return rec


def starts(cert, three):
    with gzip.open(cert, "rt", encoding="utf8") as h:
        c = json.loads(h.read())
    n = len(c["fields"])
    old = {}
    for e, (a, b) in zip(c["W"]["exponents"], c["W"]["coefficients"], strict=True):
        r = [0] * n
        for i, pw in e:
            r[i] = pw
        old[tuple(r)] = complex(float(a), float(b))
    pts = [np.array([complex(float(a), float(b)) for a, b in z["v"]]) for z in c["points"].values()]
    t = json.loads(open(three, encoding="utf8").read())
    pts.append(np.array([complex(*z) for z in next(iter(t.values()))["move"]["descent on forces"]["v"]]))
    return old, dict(zip(("A, end of the old joint descent", "B, degree-10 vacuum", "C, end of the old descent on the forces"), [pts[1], pts[0], pts[2]], strict=True)), [f["name"] for f in c["fields"]]


def follow(m, v, c0, c1, log, steps=(0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)):
    """The zero v of the coefficients c0 followed to c1; (v, misfit, fields switched off)."""
    off, e = [], 9.0
    for t in steps:
        put(m, (1 - t) * c0 + t * c1)
        x, e, o, _, left = so.reduce(m, v, K, rounds=4)
        log(f"      t {t:.1f} misfit {e:.1e} on {(x != 0).sum()} largest vev {np.abs(x).max():.2f} switched off {o} left {left[:4]}")
        if e > 1e-8 or np.abs(x).max() > 1.0:
            return x, e, off
        v, off = x, off + o
    return v, e, off


def carry(path, cert, three, out, *highs):
    old, pts, names = starts(cert, three)
    log = lambda s: print(s, flush=True)  # noqa: E731
    with open(out, "a", encoding="utf8") as h:
        for high in map(int, highs):
            d, m, p = setup(path, high)
            assert [str(a) for a in d["keys"]] == names
            c1 = m.c.copy()
            c0 = projected(m, lambda r: old.get(r, 0))
            x = np.asarray(m.x)
            print("draw", high, "monomials", len(c1), "by degree", np.bincount(x.sum(1))[3:].tolist(), "| old coefficients moved by the projection on the invariants that stay:", float(np.abs(c0 - np.array([old.get(tuple(r), 0) for r in x.tolist()])).max()), flush=True)
            for name, v in pts.items():
                th.STORE.clear()
                tag = f"draw {high} | {name}"
                print("  ", tag, flush=True)
                y, e, off = follow(m, v, c0, c1, log)
                put(m, c1)
                if e < 1e-8 and np.abs(y).max() < 0.6:
                    certify(d, m, p, y, tag, h, {"draw": high, "start": name, "switched off": [names[i] for i in off], "moved, largest change of log10 |v|": float(np.abs(np.log10(np.abs(y[(y != 0) & (v != 0)]) / np.abs(v[(y != 0) & (v != 0)]))).max())})
                else:
                    h.write(json.dumps({"tag": tag, "solved": False, "misfit": e, "draw": high, "start": name, "largest vev": float(np.abs(y).max())}) + "\n")
                    h.flush()


def load(points, tag):
    rows = [r for r in map(json.loads, open(points, encoding="utf8")) if r.get("solved") and tag in r["tag"]]
    return rows[-1], np.array([complex(*z) for z in rows[-1]["v"]])


def jac(path, points, tag, out, eps=0.03):
    r, v = load(points, tag)
    d, m, p = setup(path, r["draw"])
    base, on = th.flat(m, v, K)
    a, b = m.broken(v)
    here = measure(d, p, v)[0]
    n, rows, moved = len(on), [], []
    for g in base:
        s = []
        for sg in (1, -1):
            y = v.copy()
            y[on] = y[on] * np.exp(sg * eps * (g[:n] + 1j * g[n:]))
            y, e, _, _ = so.lm(m, y, K, 40, seconds=10)
            q = measure(d, p, y)[0]
            s.append(q["scores"] + q["log pair masses GeV"] if e < 1e-9 else None)
        if s[0] and s[1]:
            rows.append((np.array(s[0]) - np.array(s[1])) / 2 / eps)
            moved.append(float(np.abs(np.array(s[0]) + np.array(s[1]) - 2 * np.array(here["scores"] + here["log pair masses GeV"])).max()))
    j = np.array(rows).T                                                 # scores x directions
    ns = len(SCORES)
    j, jm = j[:ns], j[ns:]                                               # the scores, and log10 of every pair mass
    fail = [i for i, z in enumerate(here["points"]) if z < 2]
    idx = {2: 0, 3: 1, 4: 2, 5: 3, 6: 4, 7: 5, 8: 6, 9: 7, 10: (8, 9), 11: 10, 12: 11, 13: 12}
    rows_fail = sorted({z for i in fail for z in np.atleast_1d(idx[i + 2]).tolist()} | ({8} if here["up/top"] < 1e-6 else set()))
    sv = lambda x: np.linalg.svd(x, compute_uv=False) if x.size else np.zeros(0)  # noqa: E731
    rk = lambda s: int((s > 1e-3 * max(s.max(initial=0), 1e-300)).sum())  # noqa: E731
    scale = np.maximum(np.abs(j).max(1), 1e-12)
    res = {"tag": r["tag"], "fields on": n, "real flat directions": len(base), "gauge directions": a, "complex moduli": (len(base) - a) / 2, "directions solved both ways": len(rows), "scores": list(SCORES), "at the point": here,
           "largest slope of each score along a flat direction": dict(zip(SCORES, np.abs(j).max(1).round(4).tolist(), strict=True)), "singular values, all scores": sv(j[:13]).round(5).tolist(), "rank, twelve points (13 numbers)": rk(sv(j[:13])),
           "singular values, each score divided by its largest slope": sv(j[:13] / scale[:13, None]).round(5).tolist(), "rank after that scaling": rk(sv(j[:13] / scale[:13, None])),
           "failing scores": [SCORES[i] for i in rows_fail], "singular values, failing scores (scaled)": sv(j[rows_fail] / scale[rows_fail, None]).round(5).tolist(), "rank, failing scores": rk(sv(j[rows_fail] / scale[rows_fail, None])),
           "second differences (largest change of a score, +eps and -eps against the point)": float(max(moved, default=0)), "J": j.round(5).tolist(), "pair masses (kinds in order, sorted inside each)": {t: int(np.asarray(measure(d, p, v)[1][t]).size) for t in p.kinds}, "log10 pair masses GeV at the point": here["log pair masses GeV"],
           "singular values, log pair masses against the flat directions": sv(jm).round(5).tolist(), "rank, pair masses (how many can be chosen independently on the flat set, first order)": rk(sv(jm)),
           "rank with a cut at 1e-2": int((sv(jm) > 1e-2 * sv(jm).max(initial=1e-300)).sum()), "largest slope of each log pair mass": np.abs(jm).max(1).round(3).tolist(), "J pair masses": jm.round(5).tolist()}
    with open(out, "w", encoding="utf8") as h:
        h.write(json.dumps(res, indent=1, default=float) + "\n")
    print(json.dumps({k: z for k, z in res.items() if k not in ("J", "J pair masses", "at the point")}, indent=1, default=float), flush=True)


def descend(path, points, tag, seconds, out, chosen=""):
    global CHOSEN
    CHOSEN = bool(chosen)
    r, v = load(points, tag)
    d, m, p = setup(path, r["draw"])
    rng, t1 = np.random.default_rng(31), time.time()
    x, c = v, measure(d, p, v)[0]
    f, first = cost(c), c["massless"]
    ok = lambda q: q["y_t"] >= 0.4 and q["top weight"] >= 0.9 and q["massless"] <= first and q["vev"] <= 0.6  # noqa: E731
    print(r["tag"], "start: cost", round(f[0], 3), f[1], c["points"], flush=True)
    n = acc = fail = 0
    hist = [[0.0, f[0]]]
    while time.time() - t1 < float(seconds) and fail < 4:
        n += 1
        base, on = th.flat(m, x, K)
        k, g = len(on), []
        for b in base:                                                   # slope of the cost along each flat direction (moduli and phases; the gauge ones give zero)
            y = x.copy()
            y[on] = y[on] * np.exp(0.04 * (b[:k] + 1j * b[k:]))
            g.append((cost(measure(d, p, y)[0])[0] - f[0]) / 0.04)
        dlt, done = -(base.T @ np.array(g)), False
        slope = float(np.linalg.norm(g))
        if np.abs(dlt).max() > 1e-12:
            for size in (0.5, 0.2, 0.07, 0.02, 0.006):
                y, e = x.copy(), size * dlt / np.abs(dlt).max()
                y[on] = y[on] * np.exp(e[:k] + 1j * e[k:])
                y, e, _, _ = so.solve(m, y, K, 15)
                if e > 1e-9 or (y != 0).sum() != (x != 0).sum():
                    continue
                q = measure(d, p, y)[0]
                if ok(q) and cost(q)[0] < f[0] - 1e-6:
                    x, c, f, acc, done = y, q, cost(q), acc + 1, True
                    break
        if not done:
            for _ in range(3):
                y = th.step(m, x, K, rng, 10 ** rng.uniform(-1.5, -0.5))
                if y is not None and ok(q := measure(d, p, y)[0]) and cost(q)[0] < f[0] - 1e-6:
                    x, c, f, acc, done = y, q, cost(q), acc + 1, True
                    break
        fail = 0 if done else fail + 1
        hist.append([round(time.time() - t1), f[0]])
        print("   ", n, acc, f"{time.time() - t1:.0f} s cost {f[0]:.3f} slope {slope:.2f}", f[1], c["points"], {t: float(f"{c[t]:.3g}") for t in ("forces", "dim 5", "dim 6", "up/top", "charm/top", "bottom/top", "tau/bottom", "nu eV", "mu GeV", "vev")}, flush=True)
        np.save(out + ".last.npy", x)
    why = "four tries in a row without an accepted step" if fail >= 4 else "time"
    print("   stopped by:", why, "| steps", n, "accepted", acc, flush=True)
    with open(out, "a", encoding="utf8") as h:
        certify(d, m, p, x, r["tag"].split(" | joint descent")[0] + (" | joint descent, octet and W3 chosen" if CHOSEN else " | joint descent"), h, {"draw": r["draw"], "start": r["start"], "steps": n, "accepted": acc, "stopped by": why, "octet and W3 masses chosen in the cost": CHOSEN, "seconds": round(time.time() - t1), "cost at the start": hist[0][1], "cost at the end, first draw of masses": f[0],
                                                              "cost by part": f[1], "history (seconds, cost)": hist[:: max(1, len(hist) // 60)], "one draw of the masses": {a: b for a, b in c.items() if a != "scores"}})


def store(path, points, high, out, tag=""):
    import subprocess

    d, m, _ = setup(path, high)
    coef = tz.sharp(m)
    x = np.asarray(m.x)
    text = lambda z: np.format_float_scientific(z, unique=True)  # noqa: E731
    cert = {"model": d["key"], "class": d["line"], "chi": d["chi"],
            "table": {"commit": subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, check=False).stdout.strip(), "command": "b565_walk.py table ... 18 T.pkl 10 8 7 6 6; b565_top_rule_walk.py exact T.pkl X.pkl; b565_descent_zeros.py apply X.pkl data/b565_descent_zeros.json Z.pkl",
                      "degree": K, "seed": int(high), "high": int(high), "draw": "b565_descent.setup(Z.pkl, seed): numpy default_rng(seed) for every term of degree 5 to 10 that the zero rules leave, projected on the hidden invariants",
                      "exact": "the 21 cubic and 62 quartic terms of W (data/b565_top_rule_quartic.json); terms of degree >= 5 killed by the zero rules are absent", "sharp": "coefficients made invariant under the hidden roots to 1e-30"},
            "fields": [{"name": str(a), "charges": np.asarray(q).astype(int).tolist()} for a, q in zip(d["keys"], d["charges"], strict=True)], "Q": np.asarray(m.Q).tolist(), "xi": np.asarray(m.xi).tolist(),
            "roots": [[[int(i), int(j), float(o[i, j])] for i, j in zip(*np.nonzero(o), strict=True)] for o in m.op],
            "W": {"exponents": [[[int(i), int(r[i])] for i in np.flatnonzero(r)] for r in x], "coefficients": [[text(z.real), text(z.imag)] for z in coef]}, "points": {}}
    for r in map(json.loads, open(points, encoding="utf8")):
        if r.get("solved") and r["draw"] == int(high) and tag in r["tag"]:
            y, big_v, _, _ = tz.fine(m, np.array([complex(*z) for z in r["v"]]), K, 30, 1e-15, coef)
            cert["points"][r["tag"]] = {"v": [[text(z.real), text(z.imag)] for z in y], "V at storing": big_v}
            print(r["tag"], f"V {big_v:.1e} on {(y != 0).sum()}", flush=True)
    with gzip.GzipFile(out, "wb", mtime=0) as h:
        h.write(json.dumps(cert, separators=(",", ":")).encode())
    print("written", out, "points", len(cert["points"]), "monomials", len(x), flush=True)


def table(path, points, tag, out):
    """Everything about one point: six draws of the masses, masses of the pairs, mixing of the quarks, mediators, hidden generators, moduli."""
    r, v = load(points, tag)
    d, m, p = setup(path, r["draw"])
    rows, raw, mix = [], [], []
    for s in range(100, 106):
        q, num = measure(d, p, v, K, s)
        rows.append(q)
        z = th.STORE["z"]["rot"]
        mix.append(np.abs(z["u"][0].conj().T @ z["d"][0]).round(4).tolist())          # |V|: rows up, charm, top; columns down, strange, bottom
        raw.append({a: (b.tolist() if isinstance(b, np.ndarray) else b) for a, b in num.items() if a in (*p.kinds, "vector", "yu", "yd", "ye", "neutrinos, eV", "Dirac, eV", "N without mass", "lightest N", "QQQL and uude, direct", "forces", "p5, p6")} | {"m_S of the least miss, GeV": float(jt.FMS[int(np.argmin(num["forces"]))])})
    keys = [a for a in rows[0] if isinstance(rows[0][a], float)]
    med = {a: [float(f"{z:.3g}") for z in np.percentile([q[a] for q in rows], [0, 50, 100])] for a in keys}
    base, on = th.flat(m, v, K)
    a, b = m.broken(v)
    res = {"tag": r["tag"], "V": r["V"], "relative residual": r["relative residual"], "fields on": int((v != 0).sum()), "largest vev": float(np.abs(v).max()), "vevs above 0.3": int((np.abs(v) > 0.3).sum()), "hidden generators broken": [a, b],
           "U(1) rank": int(np.linalg.matrix_rank(m.Q[np.abs(v) > aw.TINY], 1e-6)), "real flat directions": len(base), "complex moduli = numbers chosen by hand": (len(base) - a) / 2, "min, median, max over six draws": med,
           "points by draw": [q["points"] for q in rows], "strict by draw": [strict(q) for q in rows], "strict with octet and W3 chosen, by draw": [strict(q, True) for q in rows], "forces with every pair mass free (first draw)": th.ideal(p, measure(d, p, v, K, 100)[1]), "cost by draw": [cost(q) for q in rows], "masses GeV, first draw": {t: (np.array(raw[0][t]) * aw.MS).tolist() for t in (*p.kinds, "vector")}, "draws": raw, "quark mixing |V| by draw (rows up, charm, top; columns down, strange, bottom)": mix,
           "mediators of dimension 6": th.mediators(d, p, v, K), "mass scale MS GeV": aw.MS}
    with open(out, "w", encoding="utf8") as h:
        h.write(json.dumps(res, indent=1, default=lambda z: z.tolist() if hasattr(z, "tolist") else float(z)) + "\n")
    print(json.dumps({k: z for k, z in res.items() if k != "draws"}, indent=1, default=lambda z: z.tolist() if hasattr(z, "tolist") else float(z)), flush=True)


if __name__ == "__main__":
    {"carry": carry, "jac": jac, "descend": descend, "store": store, "table": table}[sys.argv[1]](*sys.argv[2:])
