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


FOCUS = None                                                             # first stage of a descent from a far point: only these terms (the old route went through the up mass first)
CHOSEN = False                                                           # second column (owner, 25 December): the masses of the octet and the weak triplet are chosen by hand


def parts(q):
    """The terms of the joint cost of the criteria (section 4), each zero inside its window. With CHOSEN the miss of the forces is the one with the octet and W3 masses chosen."""
    lg = lambda x: float(np.log10(max(x, 1e-300)))  # noqa: E731
    up, ch, bt, tb, nu = lg(q["up/top"]), lg(q["charm/top"] / 0.03), lg(q["bottom/top"]), lg(q["tau/bottom"]), q["nu eV"]
    out = {"forces": 2 * max(0, q["forces, octet and W3 chosen" if CHOSEN else "forces"] - 0.5), "dim 5": 0.7 * max(0, q["dim 5"] - 10), "dim 6": 0.5 * max(0, q["dim 6"]), "up": max(0, -6 - up) + max(0, up + 3), "charm": 2 * max(0, ch),
            "bottom": max(0, -3 - bt) + 2 * max(0, bt + 1), "tau": max(0, abs(tb) - 1), "nu": 0.5 * (max(0, lg(0.03 / max(nu, 1e-300))) + max(0, lg(nu / 0.5))), "mu": 0.6 * max(0, lg(q["mu GeV"]) - 10), "vev": 10 * max(0, q["vev"] - 0.5)}
    return out if FOCUS is None else {a: out[a] for a in FOCUS}


def cost(q):
    pr = parts(q)
    return float(sum(pr.values())), {a: round(b, 3) for a, b in pr.items() if b}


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
        h.write(json.dumps({"tag": tag, "solved": False, "kind": "six draws of the masses of the point above", "draw": extra.get("draw"), **rec["six draws"]}, default=float) + "\n")
        h.flush()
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


def cross(path, points, tag, out, *highs):
    """A certified point of one draw followed to other draws of the coefficients that are still random (same monomials), and certified there."""
    r, v = load(points, tag)
    d, m, p = setup(path, r["draw"])
    c0, x0 = m.c.copy(), np.asarray(m.x).copy()
    log = lambda s: print(s, flush=True)  # noqa: E731
    with open(out, "a", encoding="utf8") as h:
        for high in map(int, highs):
            d, m, p = setup(path, high)
            assert (np.asarray(m.x) == x0).all()
            c1 = m.c.copy()
            th.STORE.clear()
            name = r["tag"].split(" | ")
            tag2 = f"draw {high} | {name[1]} | carried from draw {r['draw']}: {name[-1]}"
            print("  ", tag2, flush=True)
            y, e, off = follow(m, v, c0, c1, log)
            put(m, c1)
            if e < 1e-8 and np.abs(y).max() < 0.7:
                certify(d, m, p, y, tag2, h, {"draw": high, "start": r["start"], "from": r["tag"], "switched off": [str(d["keys"][i]) for i in off]})
            else:
                h.write(json.dumps({"tag": tag2, "solved": False, "misfit": e, "draw": high, "start": r["start"], "largest vev": float(np.abs(y).max())}) + "\n")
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


def moduli(m, v):
    """Orthonormal flat directions (log v, real and imaginary parts) without the gauge ones, and the fields that are on."""
    base, on = th.flat(m, v, K)
    w = v[on]
    gauge = [np.r_[np.zeros(len(on)), q] for q in m.Q[on].T]
    for o in m.op:
        for t in ((o - o.T) @ v, 1j * (o + o.T) @ v):
            z = t[on] / w
            gauge.append(np.r_[z.real, z.imag])
    gq = np.linalg.svd(np.array(gauge), full_matrices=False)
    gq = gq[2][gq[1] > 1e-9 * gq[1][0]]
    rest = base - (base @ gq.T) @ gq
    u, s, vt = np.linalg.svd(rest, full_matrices=False)
    return vt[s > 1e-6], on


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

    def attempt(y):
        """The point solved again and its numbers, or None."""
        y, e, _, _ = so.solve(m, y, K, 15)
        if e > 1e-9 or (y != 0).sum() != (x != 0).sum():
            return None
        q = measure(d, p, y)[0]
        return (y, q, cost(q)) if ok(q) and cost(q)[0] < f[0] - 1e-6 else None

    while time.time() - t1 < float(seconds) and fail < 4:
        n += 1
        base, on = moduli(m, x)
        k, g = len(on), []
        for b in base:                                                   # slope of the cost along each flat direction that is not gauge, central differences (they average the two sides of a kink)
            two = []
            for sg in (1, -1):
                y = x.copy()
                y[on] = y[on] * np.exp(sg * 0.04 * (b[:k] + 1j * b[k:]))
                two.append(cost(measure(d, p, y)[0])[0])
            g.append((two[0] - two[1]) / 0.08)
        dlt, got = -(base.T @ np.array(g)), None
        slope, how = float(np.linalg.norm(g)), "none"
        if np.abs(dlt).max() > 1e-12:
            for size in (0.5, 0.2, 0.07, 0.02, 0.006, 0.002):
                y, e = x.copy(), size * dlt / np.abs(dlt).max()
                y[on] = y[on] * np.exp(e[:k] + 1j * e[k:])
                if got := attempt(y):
                    how = f"gradient {size}"
                    break
        if not got:                                                      # random directions of the flat set, both signs: a point is called stationary only if these fail too
            for _ in range(10):
                e = base.T @ rng.normal(size=len(base))
                e = 10 ** rng.uniform(-2.3, -0.7) * e / np.abs(e).max()
                for sg in (1, -1):
                    y = x.copy()
                    y[on] = y[on] * np.exp(sg * (e[:k] + 1j * e[k:]))
                    if got := attempt(y):
                        how = "random"
                        break
                if got:
                    break
        if got:
            (x, c, f), acc = got, acc + 1
        fail = 0 if got else fail + 1
        hist.append([round(time.time() - t1), f[0]])
        print("   ", n, acc, f"{time.time() - t1:.0f} s cost {f[0]:.3f} slope {slope:.2f} step {how}", f[1], c["points"], {t: float(f"{c[t]:.3g}") for t in ("forces", "forces, octet and W3 chosen", "dim 5", "dim 6", "up/top", "charm/top", "bottom/top", "tau/bottom", "nu eV", "mu GeV", "vev")}, flush=True)
        np.save(out + ".last.npy", x)
    why = "four tries in a row without an accepted step" if fail >= 4 else "time"
    print("   stopped by:", why, "| steps", n, "accepted", acc, flush=True)
    with open(out, "a", encoding="utf8") as h:
        certify(d, m, p, x, r["tag"].split(" | joint descent")[0] + (" | joint descent, octet and W3 chosen" if CHOSEN else " | joint descent"), h, {"draw": r["draw"], "start": r["start"], "steps": n, "accepted": acc, "stopped by": why, "octet and W3 masses chosen in the cost": CHOSEN, "seconds": round(time.time() - t1), "cost at the start": hist[0][1], "cost at the end, first draw of masses": f[0],
                                                              "cost by part": f[1], "history (seconds, cost)": hist[:: max(1, len(hist) // 60)], "one draw of the masses": {a: b for a, b in c.items() if a != "scores"}})


def gauss_newton(d, m, p, v, seconds, rng, show=True, first=None):
    """Gauss-Newton with damping on the sum of the squares of the terms of the cost (a smooth merit: the plain sum has kinks where the gradient descent stops); a step is accepted
    if the merit goes down under the hard conditions: (point, numbers, terms, steps, accepted, why it stopped, history)."""
    t1 = time.time()
    vec = lambda q: np.array(list(parts(q).values()))  # noqa: E731
    x, c = v, measure(d, p, v)[0]
    pr, first = vec(c), c["massless"] if first is None else first
    ok = lambda q: q["y_t"] >= 0.4 and q["top weight"] >= 0.9 and q["massless"] <= first and q["vev"] <= 0.6  # noqa: E731
    n = acc = fail = 0
    hist = [[0.0, cost(c)[0]]]

    def attempt(y):
        y, e, _, _ = so.solve(m, y, K, 15)
        if e > 1e-9 or (y != 0).sum() != (x != 0).sum():
            return None
        q = measure(d, p, y)[0]
        return (y, q, vec(q)) if ok(q) and vec(q) @ vec(q) < (pr @ pr) * (1 - 1e-4) else None

    while time.time() - t1 < float(seconds) and fail < 4 and pr @ pr > 0:
        n += 1
        base, on = moduli(m, x)
        k, jac, got, how = len(on), [], None, "none"
        for b in base:
            two = []
            for sg in (1, -1):
                y = x.copy()
                y[on] = y[on] * np.exp(sg * 0.03 * (b[:k] + 1j * b[k:]))
                two.append(vec(measure(d, p, y)[0]))
            jac.append((two[0] - two[1]) / 0.06)
        jac, lam = np.array(jac).T, 1e-2                                 # terms x directions
        for _ in range(7):
            step = -np.linalg.solve(jac.T @ jac + lam * np.eye(len(base)), jac.T @ pr)
            e = base.T @ step
            e = e * min(1, 0.5 / max(np.abs(e).max(), 1e-300))
            y = x.copy()
            y[on] = y[on] * np.exp(e[:k] + 1j * e[k:])
            if got := attempt(y):
                how = f"Gauss-Newton, damping {lam:.0e}"
                break
            lam *= 6
        if not got:
            for _ in range(10):
                e = base.T @ rng.normal(size=len(base))
                e = 10 ** rng.uniform(-2.3, -0.7) * e / np.abs(e).max()
                for sg in (1, -1):
                    y = x.copy()
                    y[on] = y[on] * np.exp(sg * (e[:k] + 1j * e[k:]))
                    if got := attempt(y):
                        how = "random"
                        break
                if got:
                    break
        if got:
            (x, c, pr), acc = got, acc + 1
        fail = 0 if got else fail + 1
        f = cost(c)
        hist.append([round(time.time() - t1), f[0]])
        if show:
            print("   ", n, acc, f"{time.time() - t1:.0f} s cost {f[0]:.3f} merit {pr @ pr:.3f} step {how}", f[1], c["points"], {t: float(f"{c[t]:.3g}") for t in ("forces", "forces, octet and W3 chosen", "dim 5", "dim 6", "up/top", "charm/top", "bottom/top", "tau/bottom", "nu eV", "mu GeV", "vev")}, flush=True)
    why = "every term zero" if pr @ pr == 0 else "four tries in a row without an accepted step" if fail >= 4 else "time"
    return x, c, pr, n, acc, why, hist


def seek(path, points, tag, seconds, out, chosen="", pre=0):
    """One Gauss-Newton descent from a stored point, then its certificate. The cost reported and every pass or fail are those of the criteria.
    PRE seconds first on the up and vev terms alone (from the far starts B and C the joint merit stalls at once; the old descent reached the region of A through the up mass)."""
    global CHOSEN, FOCUS
    CHOSEN = bool(chosen) and chosen != "-"
    r, v = load(points, tag)
    d, m, p = setup(path, r["draw"])
    c = measure(d, p, v)[0]
    print(r["tag"], "seek, octet and W3 chosen" if CHOSEN else "seek", "start: cost", round(cost(c)[0], 3), cost(c)[1], c["points"], flush=True)
    if float(pre) > 0:
        FOCUS = ("up", "vev")
        v, cc, _, n0, a0, w0, _ = gauss_newton(d, m, p, v, float(pre), np.random.default_rng(40), True, c["massless"])
        FOCUS = None
        print("   first stage on the up mass alone: stopped by", w0, "| steps", n0, "accepted", a0, "| joint cost now", round(cost(cc)[0], 3), flush=True)
    x, c, pr, n, acc, why, hist = gauss_newton(d, m, p, v, float(seconds) - float(pre), np.random.default_rng(41), True, c["massless"])
    print("   stopped by:", why, "| steps", n, "accepted", acc, flush=True)
    f = cost(c)
    with open(out, "a", encoding="utf8") as h:
        certify(d, m, p, x, r["tag"].split(" | ")[0] + " | " + r["tag"].split(" | ")[1] + (" | Gauss-Newton, octet and W3 chosen" if CHOSEN else " | Gauss-Newton"), h,
                {"draw": r["draw"], "start": r["start"], "from": r["tag"], "steps": n, "accepted": acc, "stopped by": why, "octet and W3 masses chosen in the cost": CHOSEN, "seconds": hist[-1][0], "first stage on the up mass, seconds": float(pre), "cost at the start": hist[0][1],
                 "cost at the end, first draw of masses": f[0], "cost by part": f[1], "history (seconds, cost)": hist[:: max(1, len(hist) // 60)], "one draw of the masses": {a: b for a, b in c.items() if a != "scores"}})


def hop(path, points, tag, seconds, out, chosen=""):
    """Kicks along the flat set from the best point so far, each followed by a short Gauss-Newton descent; a kick is kept if the merit ends lower. Then the certificate."""
    global CHOSEN
    CHOSEN = bool(chosen)
    r, v = load(points, tag)
    d, m, p = setup(path, r["draw"])
    rng, t1 = np.random.default_rng(51), time.time()
    best, c = v, measure(d, p, v)[0]
    pr, first = np.array(list(parts(c).values())), c["massless"]
    print(r["tag"], "hop, octet and W3 chosen" if CHOSEN else "hop", "start: cost", round(cost(c)[0], 3), cost(c)[1], c["points"], flush=True)
    tried = kept = 0
    while time.time() - t1 < float(seconds) and pr @ pr > 0:
        tried += 1
        base, on = moduli(m, best)
        k, e = len(on), base.T @ rng.normal(size=len(base))
        size = 10 ** rng.uniform(-1.3, -0.4)
        e = size * e / np.abs(e).max()
        y = best.copy()
        y[on] = y[on] * np.exp(e[:k] + 1j * e[k:])
        y, mis, _, _ = so.solve(m, y, K, 15)
        if mis > 1e-9 or (y != 0).sum() != (best != 0).sum() or np.abs(y).max() > 0.6:
            print("    kick", tried, f"size {size:.2f}: no zero there", flush=True)
            continue
        q = measure(d, p, y)[0]
        if q["y_t"] < 0.4 or q["top weight"] < 0.9 or q["massless"] > first:
            print("    kick", tried, f"size {size:.2f}: top or a pair mass lost", flush=True)
            continue
        x, cx, px, n, acc, why, _ = gauss_newton(d, m, p, y, min(150, float(seconds) - (time.time() - t1)), rng, False, first)
        good = px @ px < pr @ pr
        if good:
            best, c, pr, kept = x, cx, px, kept + 1
        print("    kick", tried, f"size {size:.2f}: {time.time() - t1:.0f} s, after {n} steps cost {cost(cx)[0]:.3f} merit {px @ px:.3f}", "KEPT" if good else "not kept", cost(cx)[1], cx["points"],
              {t: float(f"{cx[t]:.3g}") for t in ("forces", "forces, octet and W3 chosen", "dim 6", "up/top", "charm/top", "bottom/top", "mu GeV", "vev")}, flush=True)
    f = cost(c)
    with open(out, "a", encoding="utf8") as h:
        certify(d, m, p, best, r["tag"].split(" | ")[0] + " | " + r["tag"].split(" | ")[1] + (" | kicks and Gauss-Newton, octet and W3 chosen" if CHOSEN else " | kicks and Gauss-Newton"), h,
                {"draw": r["draw"], "start": r["start"], "from": r["tag"], "kicks": tried, "kept": kept, "octet and W3 masses chosen in the cost": CHOSEN, "seconds": round(time.time() - t1), "cost at the end, first draw of masses": f[0], "cost by part": f[1],
                 "one draw of the masses": {a: b for a, b in c.items() if a != "scores"}})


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
    {"carry": carry, "jac": jac, "descend": descend, "seek": seek, "hop": hop, "cross": cross, "store": store, "table": table}[sys.argv[1]](*sys.argv[2:])
