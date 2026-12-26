# ruff: noqa: E501
"""551D40AD725A, character 39: the degree-8 obstruction of the 38-field support, and the certified climb from degree 7 to 8, 9 and 10 with the exact hidden rule
(task 551d-climb). Table: b565_walk.py table data/chosen_551d_class.json 0 T.pkl 10 8 7 6 KN (RULE_I=exact, the default), then `exact` here.

exact     T.pkl X.pkl                      b565_top_rule_walk.exact with data/chosen_551d_quartic.json
obstruct  X.pkl OUT.json [SIZE]            the single-term F equations of the support of the degree-7 point at degree 8, 9, 10 (monomial of each), and every
                                           smallest set of fields switched off or on after which no F equation has a single term (iterative deepening; exact)
stored    X.pkl OUT.json [DRAWS]           the 60 + 34 stored zeros of degree 8 and 9: pair masses at consistent order with the complete tensors, both laws
climb     X.pkl OUT.jsonl K SECONDS SOURCE [HIGH2]
                                           zeros of degree K of the W of (seed 1, high 1002, HIGH2 above degree 7) from the points of SOURCE (a certificate .json.gz
                                           or a .jsonl of this command): the point, the point with fields put on, pruned supports; each certified in 113 bits
Laws of the mass coefficients: A = moduli uniform in 0.5 to 1.5 (a2cubed_b8_walk.Phys.draw), B = moduli log-uniform in 1/3 to 3; free phase; exact cubic and quartic.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE ...
"""

import gzip
import itertools
import json
import sys
import time
from math import pi

import a2cubed_alist_walk as aw
import a2cubed_b8_walk as bw
import b565_degree9_solve as so
import b565_degree9_three as th
import b565_top_rule_walk as tw
import chosen_551d_descent as cd
import chosen_551d_solve as cs
import numpy as np

DATA = cs.ru.DATA
BEST = DATA / "chosen_551d_cert_degree7_best.json.gz"
SEED, HIGH = 1, 1002
LAW_A = bw.Phys.draw
FIXED = bool(__import__("os").environ.get("FIXED"))                      # hunt: solve with exactly the fields of the support on


def law_b(self, rng):
    z = self.d["size"]
    self.c = np.where(z != 0, z, np.exp(rng.uniform(-np.log(3), np.log(3), len(z)))) * np.exp(2j * pi * rng.random(len(z)))


def law(name):
    bw.Phys.draw = LAW_A if name == "A" else law_b
    th.STORE.clear()


def exact(path, out):
    tw.FILE = DATA / "chosen_551d_quartic.json"
    tw.exact(path, out)


def setup(path, k, high2=None):
    """W of (SEED, HIGH) up to degree 7; above degree 7 the same draw, or the draw HIGH2 if given."""
    d, m, p = cs.setup(path, SEED, HIGH, k)
    if high2 is not None:
        old = {tuple(a): b for a, b in zip(m.x.tolist(), m.c, strict=True) if sum(a) <= 7}
        m.draw(np.random.default_rng(int(high2)))
        m.c = np.array([old.get(tuple(a), b) for a, b in zip(m.x.tolist(), m.c, strict=True)])
        assert sum(sum(a) <= 7 for a in m.x.tolist()) == len(old)
    return d, m, p


def points(d, file):
    """{tag: v} of a certificate with field names, or of a jsonl of zeros (v in the order of the table)."""
    at = {str(k): i for i, k in enumerate(d["keys"])}
    out = {}
    if str(file).endswith(".json.gz"):
        c = json.load(gzip.open(file))
        names = [f["name"] for f in c["fields"]]
        for tag, r in c["points"].items():
            v = np.zeros(d["n"], complex)
            for n, (a, b) in zip(names, r["v"], strict=True):
                v[at[n]] = float(a) + 1j * float(b)
            out[tag] = v
    else:
        for r in map(json.loads, gzip.open(file, "rt", encoding="utf8") if str(file).endswith(".jsonl.gz") else open(file, encoding="utf8")):
            if r.get("solved"):
                out[r["tag"]] = np.array([complex(*z) for z in r["v"]])
    return out


def mono(keys, row):
    return " ".join(f"{keys[i]}" + (f"^{row[i]}" if row[i] > 1 else "") for i in np.flatnonzero(row))


def terms(x, on, i):
    """Monomials (rows of x) that enter the F equation of field i on the support."""
    out = x[:, ~on].sum(1)
    if on[i]:
        return np.flatnonzero((out == 0) & (x[:, i] > 0))
    return np.flatnonzero((out == 1) & (x[:, i] == 1))


def obstruct(path, out, size=4):
    d, m, _ = setup(path, 10)
    keys = [str(a) for a in d["keys"]]
    v0 = points(d, BEST)["seed 1 start 1 | joint descent"]
    on0 = v0 != 0
    xall = np.asarray(m.x)
    res = {"point": "seed 1 start 1 | joint descent", "fields on": [keys[i] for i in np.flatnonzero(on0)], "fields off": [keys[i] for i in np.flatnonzero(~on0)]}
    for k in (7, 8, 9, 10):
        x = xall[xall.sum(1) <= k]
        sg = cd.singles(x, on0)
        row = {"monomials": len(x), "monomials with every field on": int((x[:, ~on0].sum(1) == 0).sum()), "single-term equations": [{"field": keys[i], "field is on": bool(on0[i]), "degree of the term": int(x[j].sum()), "term": mono(keys, x[j])} for i, j in sg]}
        res[f"degree {k}"] = row
        print("degree", k, "monomials", len(x), "single-term equations", len(sg), flush=True)
        for z in row["single-term equations"]:
            print("   ", z, flush=True)
        if k == 7:
            continue
        # every smallest set of flips: any solution must flip a field of the term of the first single equation, that field itself, or switch on a field that is off
        t0, best, found, seen = time.time(), None, [], set()

        def search(on, flips, depth, x=x, found=found, seen=seen):
            sg = cd.singles(x, on)
            if not sg:
                found.append(tuple(sorted(flips)))
                return
            if depth == 0:
                return
            i, j = sg[0]
            cand = set(np.flatnonzero((x[j] > 0) & on).tolist()) | {i} | set(np.flatnonzero(~on).tolist())
            for a in sorted(cand):
                if a in flips:
                    continue
                key = tuple(sorted([*flips, a]))
                if key in seen:
                    continue
                seen.add(key)
                on[a] = not on[a]
                search(on, [*flips, a], depth - 1, x, found, seen)
                on[a] = not on[a]

        for r in range(1, int(size) + 1):
            seen.clear()
            search(on0.copy(), [], r)
            if found or time.time() - t0 > 900:
                best = r
                break
        found = sorted(set(found))
        row["smallest number of fields changed (exact, by iterative deepening)" if found else "no set found up to this size"] = best if found else int(size)
        row["number of smallest sets"] = len(found)
        info = []
        rng = np.random.default_rng(8)
        for f in found:
            on = on0.copy()
            on[list(f)] = ~on[list(f)]
            ids = np.flatnonzero(on)
            eqs = sum(len(terms(x, on, i)) > 0 for i in range(m.n))
            rank = int(np.linalg.matrix_rank(m.Q[ids], 1e-6))
            y = aw.bw.flat_point(m.Q[ids], m.xi, np.maximum(np.abs(v0[ids]) ** 2, 1e-4))
            flat = y is not None and y.max() < 0.36
            info.append({"off": [keys[a] for a in f if on0[a]], "on": [keys[a] for a in f if not on0[a]], "fields on": int(on.sum()), "F equations with a term": int(eqs), "directions (fields on minus 16 generators)": int(on.sum()) - 16,
                         "U(1) rank": rank, "D-flat point with every |v| below 0.6": bool(flat)})
        del rng
        row["smallest sets"] = info[:400]
        print("   smallest change", best, "sets", len(found), "D-flat with rank 14:", sum(z["D-flat point with every |v| below 0.6"] and z["U(1) rank"] == 14 for z in info), round(time.time() - t0), "s", flush=True)
        for z in info[:12]:
            print("      ", z, flush=True)
    json.dump(res, open(out, "w"), indent=1)


def lows(d, p, v, k, seeds):
    rows = [cd.measure(d, p, v, k, s)[0] for s in seeds]
    return rows


def stored(path, out, draws=20):
    res = []
    for k, name in ((8, "rule_i_audit_551d_cert_degree8.json.gz"), (9, "rule_i_audit_551d_cert_degree9.json.gz")):
        d, m, p = setup(path, k)
        cd.K = k
        v7 = points(d, BEST)["seed 1 start 1 | joint descent"]
        pts = points(d, DATA / name)
        for tag, v in pts.items():
            row = {"tag": tag, "degree": k, "fields on": int((v != 0).sum()), "moved from the degree-7 point": float(np.abs(np.abs(v) - np.abs(v7)).max()), "fields changed": int(((v != 0) != (v7 != 0)).sum())}
            for nm in "AB":
                law(nm)
                rows = lows(d, p, v, k, range(100, 100 + int(draws)))
                ms = np.array([q["massless"] for q in rows])
                row[f"law {nm}"] = {"massless pairs: median, fraction of draws with none": [float(np.median(ms)), float((ms == 0).mean())], "y_t": float(np.median([q["y_t"] for q in rows])), "top weight": float(np.median([q["top weight"] for q in rows])),
                                    "mu GeV": float(np.median([q["mu GeV"] for q in rows])), "least coloured GeV": float(np.median([q["least coloured GeV"] for q in rows])), "least colourless GeV": float(np.median([q["least colourless GeV"] for q in rows])),
                                    "items 3 to 13 passed, median": float(np.median([sum(cd.items(q)) for q in rows]))}
            res.append(row)
            print(tag, "on", row["fields on"], "moved", round(row["moved from the degree-7 point"], 3), "A", row["law A"]["massless pairs: median, fraction of draws with none"], "B", row["law B"]["massless pairs: median, fraction of draws with none"],
                  "y_t", round(row["law A"]["y_t"], 3), "mu", f"{row['law A']['mu GeV']:.1e}", "items", row["law A"]["items 3 to 13 passed, median"], flush=True)
            json.dump(res, open(out, "w"), indent=0)
    law("A")


def starts(m, x, v0, rng, n):
    """Start n from the point v0: 0 the point; odd n: fields that are off put on, then pruned; even n: pruned only."""
    if n == 0:
        return v0.copy(), "the point"
    v = v0.copy()
    if n % 2:
        off = np.flatnonzero(v == 0)
        pick = rng.choice(off, rng.integers(1, min(8, len(off)) + 1), replace=False)
        v[pick] = 10 ** rng.uniform(-3, -1, len(pick)) * np.exp(2j * np.pi * rng.random(len(pick)))
    on = cd.prune(x, v, rng)
    if on is None:
        return None, "no support"
    ids = np.flatnonzero(on)
    if np.linalg.matrix_rank(m.Q[ids], 1e-6) < m.Q.shape[1]:
        return None, "a U(1) left"
    y = aw.bw.flat_point(m.Q[ids], m.xi, np.maximum(np.abs(v[ids]) ** 2, 1e-5) * np.exp(0.3 * rng.normal(size=len(ids))))
    if y is None or y.max() > 0.3:
        return None, "not D-flat"
    w = np.zeros(m.n, complex)
    w[ids] = np.sqrt(y) * np.exp(1j * np.angle(v[ids]))
    return w, "pruned" + (", fields put on" if n % 2 else "")


def climb(path, out, k, seconds, source, high2=None, only=""):
    k = int(k)
    cd.K = k
    high2 = None if high2 in (None, "-") else int(high2)
    d, m, p = setup(path, k, high2)
    v7 = points(d, BEST)["seed 1 start 1 | joint descent"]
    pts = [(t, v) for t, v in points(d, source).items() if only in t]
    so.lm(m, pts[0][1], k, steps=0)
    x = np.asarray(m.x)
    x = x[x.sum(1) <= k]
    rng, t0, seen, stat, n = np.random.default_rng(9000 + k + (high2 or 0)), time.time(), set(), {"starts": 0, "no start": 0, "seen": 0, "no zero": 0, "certified": 0, "certified with every pair massive": 0}, 0
    law("A")
    with open(out, "a", encoding="utf8") as h:
        while time.time() - t0 < float(seconds):
            tag0, v0 = pts[n % len(pts)]
            rnd = n // len(pts)
            n += 1
            w, how = starts(m, x, v0, rng, rnd)
            if w is None:
                stat["no start"] += 1
                continue
            key = (w != 0).tobytes()
            if key in seen and rnd > 0:
                stat["seen"] += 1
                continue
            seen.add(key)
            stat["starts"] += 1
            try:
                if rnd == 0:
                    z, e = cs.zero(m, w, k, rng=rng)[:2]
                else:
                    z, e, _ = cd.settle(m, w, k)
            except (np.linalg.LinAlgError, ValueError, FloatingPointError):
                e, z = 9.0, w
            name = f"climb degree {k} high {high2} | {how} | from {tag0}"
            if not (e < 1e-9 and np.abs(z).max() < 0.6):
                stat["no zero"] += 1
                continue
            rec = so.finish_quad(d, m, p, z, k, name, h, {"seed": SEED, "high": HIGH, "high above 7": high2, "moved from the degree-7 point": float(np.abs(np.abs(z) - np.abs(v7)).max()), "fields changed from the degree-7 point": int(((z != 0) != (v7 != 0)).sum())})
            if rec["solved"]:
                stat["certified"] += 1
                q = cd.measure(d, p, np.array([complex(*a) for a in rec["v"]]), k)[0]
                stat["certified with every pair massive"] += q["massless"] == 0
                print("    massless pairs", q["massless"], "y_t", round(q["y_t"], 3), "top weight", round(q["top weight"], 3), "moved", round(rec["moved from the degree-7 point"], 3), "mu", f"{q['mu GeV']:.1e}", flush=True)
    print(json.dumps(stat, default=int), round(time.time() - t0), "s", flush=True)


def joint(path, out, size=4, degrees="8,9,10"):
    """Every smallest set of flips after which no F equation has a single term at ANY of the truncations DEGREES (a support that can be a zero at each degree of the climb)."""
    d, m, _ = setup(path, 10)
    keys = [str(a) for a in d["keys"]]
    v0 = points(d, BEST)["seed 1 start 1 | joint descent"]
    on0 = v0 != 0
    xall = np.asarray(m.x)
    xs = [xall[xall.sum(1) <= int(k)] for k in degrees.split(",")]
    found, seen, t0 = [], set(), time.time()

    def first(on):
        for x in xs:
            sg = cd.singles(x, on)
            if sg:
                return x, sg[0]
        return None

    def search(on, flips, depth):
        f = first(on)
        if f is None:
            found.append(tuple(sorted(flips)))
            return
        if depth == 0:
            return
        x, (i, j) = f
        for a in sorted(set(np.flatnonzero((x[j] > 0) & on).tolist()) | {i} | set(np.flatnonzero(~on).tolist())):
            key = tuple(sorted([*flips, a]))
            if a in flips or key in seen:
                continue
            seen.add(key)
            on[a] = not on[a]
            search(on, [*flips, a], depth - 1)
            on[a] = not on[a]

    def flat_ok(f):
        on = on0.copy()
        on[list(f)] = ~on[list(f)]
        ids = np.flatnonzero(on)
        if np.linalg.matrix_rank(m.Q[ids], 1e-6) < 14:
            return False
        y = aw.bw.flat_point(m.Q[ids], m.xi, np.maximum(np.abs(v0[ids]) ** 2, 1e-4))
        return y is not None and y.max() < 0.36

    best = None
    for r in range(0, int(size) + 1):
        seen.clear()
        found.clear()
        search(on0.copy(), [], r)
        if found and best is None:
            best = r
        if any(flat_ok(f) for f in set(found)) or time.time() - t0 > 1500:
            break
    found = sorted(set(found), key=lambda f: (len(f), f))
    found = [f for f in found if not any(set(g) < set(f) for g in found)]      # minimal by inclusion
    info = []
    for f in found:
        on = on0.copy()
        on[list(f)] = ~on[list(f)]
        ids = np.flatnonzero(on)
        y = aw.bw.flat_point(m.Q[ids], m.xi, np.maximum(np.abs(v0[ids]) ** 2, 1e-4))
        info.append({"off": [keys[a] for a in f if on0[a]], "on": [keys[a] for a in f if not on0[a]], "fields on": int(on.sum()), "F equations with a term, by degree": [int(sum(len(terms(x, on, i)) > 0 for i in range(m.n))) for x in xs],
                     "directions (fields on minus 16 generators)": int(on.sum()) - 16, "U(1) rank": int(np.linalg.matrix_rank(m.Q[ids], 1e-6)), "D-flat point with every |v| below 0.6": bool(y is not None and y.max() < 0.36)})
    print("degrees", degrees, "smallest change", best, "sets", len(found), "D-flat with rank 14:", sum(z["D-flat point with every |v| below 0.6"] and z["U(1) rank"] == 14 for z in info), round(time.time() - t0), "s", flush=True)
    info.sort(key=lambda z: (not (z["D-flat point with every |v| below 0.6"] and z["U(1) rank"] == 14), len(z["off"]) + len(z["on"]), len(z["off"])))
    for z in info[:40]:
        print("   ", z, flush=True)
    json.dump({"degrees": degrees, "smallest number of fields changed": best, "searched up to": int(size), "sets": info}, open(out, "w"), indent=1)


def on_sets(path, out, k, sets, tries=6, high2=None, source=None, tag=""):
    """Zeros of degree K on the supports of SETS (json of `joint` or of `obstruct`): the start point with the listed fields switched off (D-flat point again) or on at
    1e-4 to 1e-1.5 with random phases; plain least squares on (F, D), Newton on the relative equations with no field switched off; certificate."""
    from scipy.optimize import least_squares

    k = int(k)
    cd.K = k
    high2 = None if high2 in (None, "-") else int(high2)
    d, m, p = setup(path, k, high2)
    keys = [str(a) for a in d["keys"]]
    at = {a: i for i, a in enumerate(keys)}
    v7 = points(d, BEST)["seed 1 start 1 | joint descent"]
    v0 = v7 if source in (None, "-") else next(v for t, v in points(d, source).items() if tag in t)
    q = json.load(open(sets))
    rows = q["sets"] if "sets" in q else q[f"degree {k}"]["smallest sets"]
    so.lm(m, v0, k, steps=0)
    rng, stat = np.random.default_rng(9100 + k + (high2 or 0)), {"starts": 0, "no zero": 0, "certified": 0, "certified with every pair massive": 0}
    law("A")
    with open(out, "a", encoding="utf8") as h:
        for n, r in enumerate(rows):
            if not (r["U(1) rank"] == 14 and r["D-flat point with every |v| below 0.6"]):
                continue
            for s in range(int(tries)):
                v = v0.copy()
                for a in r["off"]:
                    v[at[a]] = 0
                for a in r["on"]:
                    if v[at[a]] == 0:
                        v[at[a]] = 10 ** rng.uniform(-4, -1.5) * np.exp(2j * np.pi * rng.random())
                ids = np.flatnonzero(v)
                cols = np.r_[ids, ids + m.n]

                def emb(z, cols=cols):
                    full = np.zeros(2 * m.n)
                    full[cols] = z
                    return full

                stat["starts"] += 1
                z = least_squares(lambda z, e=emb: m.residual(e(z), k)[0] * 1e3, cd.wk.real(v)[cols], jac=lambda z, e=emb, c=cols: m.residual(e(z), k)[1][:, c] * 1e3, max_nfev=500, xtol=1e-15, ftol=1e-15, gtol=1e-15).x
                V = float((m.residual(emb(z), k)[0] ** 2).sum())
                z = emb(z)
                w = z[: m.n] + 1j * z[m.n:]
                name = f"degree {k} high {high2} | set {n} off {r['off']} on {r['on']} | start {s}"
                e, x = 9.0, w
                if V < 1e-16 and np.abs(w).max() < 0.6:
                    for low in (0, 1e-12, 1e-9, 1e-6, 1e-4):                 # a field that the least squares sends to zero is switched off exactly
                        try:
                            x, e = cd.tz.newton(m, np.where(np.abs(w) > low, w, 0), k)
                        except (np.linalg.LinAlgError, ValueError):
                            e = 9.0
                        if e < 1e-9:
                            break
                if not (e < 1e-9 and np.abs(x).max() < 0.6):
                    stat["no zero"] += 1
                    print(name, f"least squares V {V:.1e} least |v| on {np.abs(w[ids]).min():.1e} misfit {e:.1e}: no zero", flush=True)
                    continue
                rec = so.finish_quad(d, m, p, x, k, name, h, {"seed": SEED, "high": HIGH, "high above 7": high2, "moved from the degree-7 point": float(np.abs(np.abs(x) - np.abs(v7)).max()), "fields changed from the degree-7 point": int(((x != 0) != (v7 != 0)).sum()),
                                                              "new fields": {a: float(abs(x[at[a]])) for a in r["on"]}, "fields of the degree-7 point switched off": [keys[i] for i in np.flatnonzero((v7 != 0) & (x == 0))]})
                if rec["solved"]:
                    stat["certified"] += 1
                    qq = cd.measure(d, p, np.array([complex(*a) for a in rec["v"]]), k)[0]
                    stat["certified with every pair massive"] += qq["massless"] == 0
                    print("    massless pairs", qq["massless"], "y_t", round(qq["y_t"], 3), "top weight", round(qq["top weight"], 3), "moved", round(rec["moved from the degree-7 point"], 3), "mu", f"{qq['mu GeV']:.1e}", "new", rec["new fields"], "off", rec["fields of the degree-7 point switched off"], flush=True)
    print(json.dumps(stat, default=int), flush=True)


def clean(xs, v, rng, bare=True):
    """A support without single-term equations at every truncation of xs (and, with bare, without a monomial fully on at the highest): chosen_551d_descent.prune, repeated."""
    on = v != 0
    for _ in range(6):
        w = np.where(on, v, 0)
        on = cd.prune(xs[-1], w, rng, bare=bare)
        if on is None:
            return None
        bad = False
        for x in xs[:-1]:
            if cd.singles(x, on):
                bad = True
                on = cd.prune(x, np.where(on, v, 0), rng)
                if on is None:
                    return None
        if not bad:
            return on
    return None


def fixed(m, w, k, rng, tries=8):
    """A zero of degree k with EXACTLY the fields of w on: least squares on (F, D) in those fields from w and from jittered copies, Newton on the relative equations;
    refused if a field falls below 1e-7. (v, misfit, least |v| reached by the best refused attempt)."""
    from scipy.optimize import least_squares

    ids = np.flatnonzero(w)
    cols, least = np.r_[ids, ids + m.n], 0.0

    def emb(z):
        full = np.zeros(2 * m.n)
        full[cols] = z
        return full

    for t in range(int(tries)):
        v = w.copy()
        if t:
            v[ids] = v[ids] * np.exp(0.15 * t * rng.normal(size=len(ids)) + 2j * np.pi * rng.random(len(ids)))
            y = aw.bw.flat_point(m.Q[ids], m.xi, np.maximum(np.abs(v[ids]) ** 2, 1e-5))
            if y is None or y.max() > 0.3:
                continue
            v[ids] = np.sqrt(y) * np.exp(1j * np.angle(v[ids]))
        z = least_squares(lambda z: m.residual(emb(z), k)[0] * 1e3, cd.wk.real(v)[cols], jac=lambda z: m.residual(emb(z), k)[1][:, cols] * 1e3, max_nfev=400, xtol=1e-15, ftol=1e-15, gtol=1e-15).x
        V = float((m.residual(emb(z), k)[0] ** 2).sum())
        z = emb(z)
        y = z[: m.n] + 1j * z[m.n:]
        least = max(least, float(np.abs(y[ids]).min())) if V < 1e-16 else least
        if V > 1e-16 or np.abs(y).max() > 0.6 or np.abs(y[ids]).min() < 1e-7:
            continue
        try:
            x, e = cd.tz.newton(m, y, k)
        except (np.linalg.LinAlgError, ValueError):
            continue
        if e < 1e-9 and np.abs(x).max() < 0.6 and (x[ids] != 0).all():
            return x, e, least
    return w, 9.0, least


def hunt(path, out, k, tries=1500, top=30, high2=None, extra=""):
    """Supports clean at every degree from 8 to K, around the degree-7 point and the stored zeros of degree 8, 9 and 10 (fields put on at random, then pruned), ranked by the
    pair masses at consistent order at a D-flat point (three fixed draws, law A) BEFORE F is solved; the best TOP are solved at degree 8, ..., K in turn and certified."""
    k = int(k)
    cd.K = k
    high2 = None if high2 in (None, "-") else int(high2)
    d, m, p = setup(path, k, high2)
    keys = [str(a) for a in d["keys"]]
    v7 = points(d, BEST)["seed 1 start 1 | joint descent"]
    base = [("degree-7 point", v7)]
    for f in ("rule_i_audit_551d_cert_degree8.json.gz", "rule_i_audit_551d_cert_degree9.json.gz", "chosen_551d_zeros.jsonl.gz", *([extra] if extra else [])):
        base += list(points(d, f if "/" in f else DATA / f).items())
    xall = np.asarray(m.x)
    xs = [xall[xall.sum(1) <= j] for j in range(8, k + 1)]
    so.lm(m, v7, k, steps=0)
    rng, t0, pool, stat = np.random.default_rng(9300 + k + (high2 or 0)), time.time(), {}, {"base points": len(base), "no support": 0, "a U(1) left": 0, "not D-flat": 0, "judged": 0}
    law("A")
    for n in range(int(tries)):
        name, v0 = base[n % len(base)] if n < 3 * len(base) else base[rng.integers(len(base))]
        v = v0.copy()
        if n >= len(base):
            off = np.flatnonzero(v == 0)
            pick = rng.choice(off, rng.integers(1, min(10, len(off)) + 1), replace=False)
            v[pick] = 10 ** rng.uniform(-2.5, -0.7, len(pick)) * np.exp(2j * np.pi * rng.random(len(pick)))
        on = clean(xs, v, rng, bare=n % 3 != 2)
        if on is None:
            stat["no support"] += 1
            continue
        ids = np.flatnonzero(on)
        if on.tobytes() in pool:
            continue
        if np.linalg.matrix_rank(m.Q[ids], 1e-6) < m.Q.shape[1]:
            stat["a U(1) left"] += 1
            continue
        y = aw.bw.flat_point(m.Q[ids], m.xi, np.maximum(np.abs(v[ids]) ** 2, 1e-4))
        if y is None or y.max() > 0.3:
            stat["not D-flat"] += 1
            continue
        w = np.zeros(m.n, complex)
        w[ids] = np.sqrt(y) * np.exp(1j * np.angle(v[ids]))
        c = cd.cost(d, p, w, cd.SEEDS[:3])
        pool[on.tobytes()] = (int(np.median([q["massless"] for q in c[2]])), c[0], w, float(np.median([q["y_t"] for q in c[2]])), float(np.median([q["top weight"] for q in c[2]])), name)
        stat["judged"] += 1
    rows = sorted(pool.values(), key=lambda z: (z[0] + 3 * (z[3] < 0.4), z[1]))
    print(json.dumps(stat), "supports", len(rows), "massless pairs at the D-flat point (count of supports):", np.bincount([z[0] for z in rows]).tolist(), "with none and y_t >= 0.4:", sum(z[0] == 0 and z[3] >= 0.4 for z in rows), round(time.time() - t0), "s", flush=True)
    done = {"solved at the top degree": 0, "with every pair massive": 0}
    with open(out, "a", encoding="utf8") as h:
        for n, (low, c0, w, yt, tw_, name) in enumerate(rows[: int(top)]):
            print(f"rank {n}: on {(w != 0).sum()} massless {low} y_t {yt:.2f} top weight {tw_:.2f} proxy cost {c0:.1f} from {name[:50]}", flush=True)
            z = w
            for j in range(8, k + 1):
                cd.K = j
                try:
                    z, e, least = fixed(m, z, j, rng) if FIXED else cd.settle(m, z, j)
                except (np.linalg.LinAlgError, ValueError, FloatingPointError):
                    e, least = 9.0, 0.0
                if not (e < 1e-9 and np.abs(z).max() < 0.6):
                    print(f"    degree {j}: no zero (misfit {e:.1e}; fixed support: least field reached {least:.1e})", flush=True)
                    break
                rec = so.finish_quad(d, m, p, z, j, f"hunt degree {j} of {k} high {high2} | rank {n} | from {name}", h, {"seed": SEED, "high": HIGH, "high above 7": high2, "moved from the degree-7 point": float(np.abs(np.abs(z) - np.abs(v7)).max()),
                                     "fields changed from the degree-7 point": int(((z != 0) != (v7 != 0)).sum()), "fields on (names)": [keys[i] for i in np.flatnonzero(z)]})
                if not rec["solved"]:
                    break
                z = np.array([complex(*a) for a in rec["v"]])
                q = cd.measure(d, p, z, j)[0]
                print("    degree", j, "on", rec["on"], "massless pairs", q["massless"], "y_t", round(q["y_t"], 3), "top weight", round(q["top weight"], 3), "moved", round(rec["moved from the degree-7 point"], 3), "mu", f"{q['mu GeV']:.1e}", "V", f"{rec['V']:.0e}", flush=True)
                if j == k:
                    done["solved at the top degree"] += 1
                    done["with every pair massive"] += q["massless"] == 0
    print(json.dumps(done, default=int), round(time.time() - t0), "s", flush=True)


THR = (-6.65713273, -6.27655853, -6.82010302)                            # Delta_a / k_a of 551D40AD725A at the orbifold point: colour, weak, hypercharge (R7746-R7753, local-551d-thresholds @ 74d77e6b)


def thresholds(on):
    """The running of every Phys built afterwards with the string thresholds of the content (on) or without any (off: a2cubed_b8_walk.Loops as it is)."""
    import a2cubed_two_loops as tl

    if not hasattr(thresholds, "old"):
        thresholds.old = bw.Loops.__init__
    if not on:
        bw.Loops.__init__ = thresholds.old
        return

    def init(self):
        old = tl.Model.__init__
        tl.Model.__init__ = lambda s, *a, **k: old(s, *a, **{**k, "delta": THR})
        try:
            cd.jt.Forces.__init__(self)
        finally:
            tl.Model.__init__ = old

    bw.Loops.__init__ = init


def checks(path, source, tag, out, k, draws=200, high2=None):
    """Items 3 to 13 of the criteria at one certified zero: laws A and B of the mass coefficients, forces without and with the string thresholds (octet and W3 chosen)."""
    k = int(k)
    cd.K = k
    high2 = None if high2 in (None, "-") else int(high2)
    res = {"degree": k, "draws": int(draws), "seeds": "100 onward", "thresholds Delta/k (colour, weak, hypercharge)": THR}
    for thr in (False, True):
        thresholds(thr)
        d, m, p = setup(path, k, high2)
        pts = points(d, source)
        name = next(t for t in pts if tag in t)
        v = pts[name]
        y, V, _, _ = cd.tz.fine(m, v, k, 30, 1e-15, cd.tz.sharp(m))
        rf, rd = cd.relative(m, y, k, cd.tz.sharp(m))
        a, b = m.broken(v)
        res |= {"tag": name, "V in 113 bits": V, "relative residual F, D": [rf, rd], "fields on": int((v != 0).sum()), "generators broken, of": [a, b], "largest vev": float(np.abs(v).max()), "least vev": float(np.abs(v[v != 0]).min())}
        for nm in "AB":
            law(nm)
            rows = [cd.measure(d, p, v, k, s)[0] for s in range(100, 100 + int(draws))]
            it = np.array([cd.items(q) for q in rows])
            tot = it.sum(1) + 2
            qs = lambda key, rows=rows: [float(f"{x:.3g}") for x in np.percentile([q[key] for q in rows], [5, 50, 95])]  # noqa: E731
            res[f"law {nm}, {'with' if thr else 'without'} string thresholds"] = {
                "pass by item": dict(zip(cd.ITEMS, it.mean(0).round(3).tolist(), strict=True)), "histogram of the number passed of 13": np.bincount(tot, minlength=14).tolist(),
                "fraction with at least 11, 12, 13": [float((tot >= n).mean()) for n in (11, 12, 13)], "M in at least 5 % and in at least 50 % of the draws": [int(np.sort(tot)[::-1][max(0, int(np.ceil(0.05 * len(tot))) - 1)]), int(np.median(tot))],
                "massless pairs (median, fraction of draws with none)": [float(np.median([q["massless"] for q in rows])), float(np.mean([q["massless"] == 0 for q in rows]))],
                "quantiles 5, 50, 95 %": {key: qs(key) for key in ("mu GeV", "forces", "forces, octet and W3 chosen", "dim 5", "dim 6", "y_t", "top weight", "charm/top", "up/top", "bottom/top", "strange/bottom", "down/bottom", "tau/bottom", "mu/tau", "e/tau", "least coloured GeV", "least colourless GeV", "Dirac eV", "N without mass")}}
            print(name, "law", nm, "thresholds", thr, json.dumps({a: b for a, b in res[f"law {nm}, {'with' if thr else 'without'} string thresholds"].items() if a != "quantiles 5, 50, 95 %"}), flush=True)
            json.dump(res, open(out, "w"), indent=1)
    thresholds(False)
    law("A")


if __name__ == "__main__":
    _ = itertools
    {"exact": exact, "obstruct": obstruct, "stored": stored, "climb": climb, "joint": joint, "on_sets": on_sets, "hunt": hunt, "checks": checks}[sys.argv[1]](*sys.argv[2:])
