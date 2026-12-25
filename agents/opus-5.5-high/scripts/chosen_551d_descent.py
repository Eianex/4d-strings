# ruff: noqa: E501
"""551D40AD725A, character 39: zeros of degree K near the stored point, the thirteen measured items at each, a joint descent along the flat set, and the count of chosen
numbers against reproduced items (task 551d-chosen). The descent is the one of b565_descent.py (branch b565-descent, not integrated): gradient of a cost by central
differences along the flat directions that are not gauge, solving F = D = 0 again after every step; here the cost follows the criteria of reports/551d-chosen.md.

`scan`     starts around the stored point (widths 0.1 to 0.6 in log v, fields that are off put on in half of them), plain least squares on (F, D) of degree K, Newton on the
           relative equations, certificate in 113-bit numbers (V < 1e-50, relative residuals < 1e-9), numbers at consistent order.
`supports` many random supports of that kind (mode bare or strict), ranked by the masses at a D-flat point before F is solved; the best are solved and certified.
`descend`  from a certified zero; every accepted step is a zero in double precision, the end point is certified. Forces in the cost: with the octet and W3 masses chosen.
`count`    DRAWS draws of the coefficients that are not exact at one certified zero: which of the thirteen items pass, how many together, the chosen pair masses that the
           forces need (chosen_review_forces: any mass, and at most ten times the computed one), the triplets to raise for dimension 6 (chosen_review_proton), all ratios.
`rank`     generic rank of the up matrix on the light Q by number of vevs (b565_degree9_three.up_rank), and of the masses of the even triplets.
`greedy`   supports on which no F equation has a single term up to degree K (fields switched off at random, small vevs first), then the same solver and certificate.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE scan TABLE.pkl OUT.jsonl SEED STARTS [K] | python FILE greedy TABLE.pkl OUT.jsonl SEED TRIES [SOURCE.jsonl] [K] [SECONDS] [bare] | python FILE supports TABLE.pkl OUT.jsonl SEED TRIES [TOP] [K] [bare|strict] | python FILE descend TABLE.pkl POINTS.jsonl TAG SECONDS OUT.jsonl
     ... python FILE count TABLE.pkl POINTS.jsonl TAG OUT.json [DRAWS] [K] [DRAWS FOR THE CHOSEN MASSES] | python FILE rank TABLE.pkl POINTS.jsonl TAG
     ... python FILE store TABLE.pkl POINTS.jsonl OUT.json.gz SEED HIGH(- for none) K TAG [TAG ...] | python FILE store_old OUT.json.gz        certificates for b565_degree9_check.py check
"""

import json
import sys
import time

import a2cubed_28_joint as jt
import a2cubed_28_joint_walk as wk
import a2cubed_alist_walk as aw
import b565_degree9_solve as so
import b565_degree9_three as th
import b565_top_rule_true as tz
import b565_walk as bk
import chosen_551d_solve as cs
import chosen_review_forces as cf
import numpy as np
from scipy.optimize import least_squares

K = 10
ITEMS = ("3 mu <= m_S", "4-5 forces", "6 dim 5", "7 dim 6", "8 pairs", "9 top", "10 up", "11 bottom/top", "12 tau/bottom", "13 neutrinos")
lg = lambda x: float(np.log10(max(x, 1e-300)))  # noqa: E731


def measure(d, p, v, k=K, seed=100):
    """Numbers of one draw of the mass terms at consistent order."""
    if ("c", seed, k) not in th.STORE:
        p.draw(np.random.default_rng(seed))
        so.cut(p, d, k)
        th.STORE["c", seed, k] = p.c.copy()
    p.c = th.STORE["c", seed, k].copy()
    with np.errstate(all="ignore"):
        r = p.numbers(v, True)
    col = min(float(np.min(r[t])) for t in ("Q", "d", "octet") if t in r) * aw.MS
    oth = min(float(np.min(r[t])) for t in ("e", "L", "W3") if t in r) * aw.MS
    yu, yd, ye = r["yu"], r["yd"], r["ye"]
    q = {"mu GeV": float(r["mu"] * aw.MS), "top weight": float(r["top weight"]), "forces": float(np.min(r["forces"])), "forces, octet and W3 chosen": float(r["forces, octet and W3 chosen"]),
         "dim 5": float(10 + r["p5, p6"][0] / 2), "dim 6": float(r["p5, p6"][1]), "least coloured GeV": col, "least colourless GeV": oth, "y_t": float(yu[2]), "charm/top": float(yu[1] / max(yu[2], 1e-300)), "up/top": float(yu[0] / max(yu[2], 1e-300)),
         "bottom/top": float(yd[2] / max(yu[2], 1e-300)), "strange/bottom": float(yd[1] / max(yd[2], 1e-300)), "down/bottom": float(yd[0] / max(yd[2], 1e-300)), "tau/bottom": float(ye[2] / max(yd[2], 1e-300)),
         "mu/tau": float(ye[1] / max(ye[2], 1e-300)), "e/tau": float(ye[0] / max(ye[2], 1e-300)), "nu eV": [float(x) for x in r["neutrinos, eV"]], "Dirac eV": float(r["Dirac, eV"]), "N without mass": int(r["N without mass"]),
         "lightest N GeV": float(r["lightest N"] * aw.MS), "QQQL and uude, direct": r["QQQL and uude, direct"], "vev": float(np.abs(v).max()),
         "massless": sum(int((np.asarray(r[t]) < 1e-12).sum()) for t in p.kinds), "log pair masses GeV": {t: [round(lg(float(x) * aw.MS), 2) for x in np.sort(np.asarray(r[t]).ravel())] for t in p.kinds}}
    return q, r


def items(q, ms=None, forces=None):
    """The items 3 to 13 of the criteria for one draw. ms: log10 of the m_S used (default: the least that passes dimension 5, at most 12); forces: the miss to judge."""
    ms = min(max(q["dim 5"], 9.0), 12.0) if ms is None else ms
    nu = max(q["nu eV"][2], q["Dirac eV"])
    f = q["forces, octet and W3 chosen"] if forces is None else forces
    return [lg(q["mu GeV"]) <= ms, f <= 0.5, q["dim 5"] <= ms, q["dim 6"] <= 0, q["least coloured GeV"] > 2.5e3 and q["least colourless GeV"] > 1e3, q["y_t"] >= 0.4,
            q["charm/top"] <= 0.03 and 1e-7 <= q["up/top"] <= 1e-3, 1e-3 <= q["bottom/top"] <= 0.6, 0.1 <= q["tau/bottom"] <= 10, 0.03 <= nu <= 0.5]


def parts(q):
    """Distance of every failing item to its threshold, in decades (in 1/alpha for the forces)."""
    nu, up, bt, tb = max(q["nu eV"][2], q["Dirac eV"]), lg(q["up/top"]), lg(q["bottom/top"]), lg(q["tau/bottom"])
    return {"mu": 0.3 * max(0, lg(q["mu GeV"]) - 11), "forces": 2 * max(0, q["forces, octet and W3 chosen"] - 0.5), "dim 5": 0.7 * max(0, q["dim 5"] - 11), "dim 6": 0.5 * max(0, q["dim 6"]),
            "pairs": min(12, max(0, 3.4 - lg(q["least coloured GeV"]))) + min(12, max(0, 3 - lg(q["least colourless GeV"]))) + 12 * q["massless"], "top": 8 * min(6, max(0, lg(0.4) - lg(q["y_t"]))),
            "up": min(12, max(0, -7 - up) + max(0, up + 3)), "charm": 2 * max(0, lg(q["charm/top"]) - lg(0.03)), "bottom": min(12, max(0, -3 - bt) + 2 * max(0, bt - lg(0.6))), "tau": min(12, max(0, abs(tb) - 1)),
            "nu": 0.5 * min(12, max(0, lg(0.03) - lg(nu)) + max(0, lg(nu) - lg(0.5))), "vev": 10 * max(0, q["vev"] - 0.5)}


SEEDS = tuple(range(100, 112))


def cost(d, p, v, seeds=SEEDS):
    """Median over the fixed draws of the sum of the parts, the median parts, and the numbers of the first draw."""
    rows = [measure(d, p, v, K, s)[0] for s in seeds]
    pr = [parts(q) for q in rows]
    tot = float(np.median([sum(x.values()) for x in pr]))
    return tot, {a: round(float(np.median([x[a] for x in pr])), 2) for a in pr[0] if np.median([x[a] for x in pr]) > 0}, rows


def brief(rows):
    med = lambda k: float(f"{np.median([q[k] for q in rows]):.3g}")  # noqa: E731
    out = {k: med(k) for k in ("mu GeV", "forces", "forces, octet and W3 chosen", "dim 5", "dim 6", "y_t", "charm/top", "up/top", "bottom/top", "tau/bottom", "least coloured GeV", "least colourless GeV", "vev", "massless", "N without mass")}
    out["nu eV"] = float(f"{np.median([max(q['nu eV'][2], q['Dirac eV']) for q in rows]):.3g}")
    it = np.array([items(q) for q in rows])
    out["pass by item"] = dict(zip(ITEMS, it.mean(0).round(2).tolist(), strict=True))
    out["items passed together (of 10 here; 1 and 2 are structural), by draw"] = it.sum(1).tolist()
    return out


def relative(m, y, k, coef):
    """b565_degree9_solve.relative, with 0 for F when no equation has a term (a support on which every monomial has two fields off)."""
    x = np.asarray(m.x)
    keep = x.sum(1) <= k
    x, c = x[keep], np.asarray(coef)[keep].astype(np.clongdouble)
    pos = np.array([np.r_[np.repeat(np.arange(m.n), r), np.full(k - r.sum(), m.n)] for r in x], dtype=int).reshape(-1, k)
    e = np.append(y.astype(np.clongdouble), 1)[pos]
    f, s = np.zeros(m.n + 1, np.clongdouble), np.zeros(m.n + 1, np.longdouble)
    for a in range(k):
        t = c * np.delete(e, a, 1).prod(1)
        np.add.at(f, pos[:, a], t)
        np.add.at(s, pos[:, a], np.abs(t))
    f, s = f[:-1], s[:-1]
    a2 = np.abs(y.astype(np.clongdouble)) ** 2
    q = m.Q.astype(np.longdouble)
    dd = np.abs(a2 @ q - np.asarray(m.xi).astype(np.longdouble)) / (a2 @ np.abs(q) + np.abs(np.asarray(m.xi)))
    return float(np.max(np.abs(f[s > 0]) / s[s > 0], initial=0)), float(dd.max())


so.relative = relative


def certify(d, m, p, v, tag, h, extra):
    rec = so.finish_quad(d, m, p, v, K, tag, h, extra)
    return rec


def write(h, rec):
    h.write(json.dumps(rec, default=lambda z: z.tolist() if hasattr(z, "tolist") else float(z)) + "\n")
    h.flush()


def scan(path, out, seed, starts, k=K):
    global K
    K = int(k)
    d, m, p = cs.setup(path, int(seed), None, K)
    v0, rng, t0 = cs.stored(d), np.random.default_rng(900 + int(seed)), time.time()
    so.lm(m, v0, K, steps=0)
    n = 0
    with open(out, "a", encoding="utf8") as h:
        for s in range(int(starts)):
            w = 0.1 * (s % 6)
            v = v0 * np.exp(w * rng.normal(size=m.n) + 3j * w * rng.normal(size=m.n))
            off = v == 0
            if s % 2:
                v[off] = 10 ** rng.uniform(-4, -1.5, off.sum()) * np.exp(2j * np.pi * rng.random(off.sum()))
            z = least_squares(lambda z: m.residual(z, K)[0] * 1e3, wk.real(v), jac=lambda z: m.residual(z, K)[1] * 1e3, max_nfev=600, xtol=1e-15, ftol=1e-15, gtol=1e-15).x
            V = float((m.residual(z, K)[0] ** 2).sum())
            y, x, e = z[: m.n] + 1j * z[m.n:], None, 9.0
            if V < 1e-16 and np.abs(y).max() < 0.6:
                for low in (1e-9, 1e-6, 1e-4):
                    x1, e1 = tz.newton(m, np.where(np.abs(y) > low, y, 0), K)
                    if e1 < 1e-9 and np.abs(x1).max() < 0.6:
                        x = x1
                        break
            tag = f"scan seed {seed} degree {K} start {s} width {w:.1f}{' off fields on' if s % 2 else ''}"
            if x is None:
                print(tag, f"V {V:.1e} largest vev {np.abs(y).max():.2f}: no zero", flush=True)
                continue
            n += 1
            rec = certify(d, m, p, x, tag, h, {"draw": int(seed), "start": s, "moved from the stored point": float(np.abs(np.abs(x) - np.abs(v0)).max()), "fields above 1e-3 on one side only": int(((np.abs(x) > 1e-3) != (np.abs(v0) > 1e-3)).sum())})
            if rec["solved"]:
                c = cost(d, p, np.array([complex(*a) for a in rec["v"]]))
                write(h, {"tag": tag + " | cost", "cost": c[0], "parts": c[1], "brief": brief(c[2])})
                print("    cost", round(c[0], 2), c[1], json.dumps(brief(c[2])), flush=True)
    print("starts", starts, "zeros in double precision", n, round(time.time() - t0), "s")


def singles(x, on):
    """Equations with one term on the support `on` (exponent rows x): [(field, monomial)]; no choice of coefficients solves them."""
    out = x[:, ~on].sum(1)
    res, a, b = [], np.flatnonzero(out == 0), np.flatnonzero(out == 1)
    cnt = (x[a] > 0).sum(0)
    for i in np.flatnonzero(on & (cnt == 1)):
        res.append((int(i), int(a[np.flatnonzero(x[a, i] > 0)[0]])))
    if len(b):
        which = np.argmax(x[b] * ~on, 1)
        one = x[b, which] == 1                                           # the field that is off appears once: the term enters its equation
        ids, c = np.unique(which[one], return_counts=True)
        for j in ids[c == 1]:
            res.append((int(j), int(b[one][np.flatnonzero(which[one] == j)[0]])))
    return res


def prune(x, v, rng, keep=(), bare=False):
    """Fields switched off, one at a time, until no equation has a single term: for one such equation at random, one of the other factors of its term, small vevs first.
    `bare`: also until no monomial has all its fields on, so that F = 0 holds on the support whatever the vevs and only the equations of the fields that are off are left.
    bare = "strict": until every monomial has two fields off; then F = 0 for every field at every D-flat point of the support, to the degree of the table."""
    on = v != 0
    for _ in range(len(v)):
        sg = singles(x, on)
        if bare and not sg:
            a = np.flatnonzero(x[:, ~on].sum(1) <= (1 if bare == "strict" else 0))
            sg = [(-1, int(a[rng.integers(len(a))]))] if len(a) else []
        if not sg:
            return on
        i, t = sg[rng.integers(len(sg))]
        f = [a for a in np.flatnonzero((x[t] > 0) & on) if a != i and a not in keep]
        if not f:
            return None
        w = 1 / (np.abs(v[f]) + 1e-3) ** 2
        on[rng.choice(f, p=w / w.sum())] = False
    return None


def settle(m, w, k):
    """Least squares in log v on the relative equations (b565_degree9_solve.reduce); if that fails, plain least squares on (F of every field, D) in the fields that are on and
    Newton on the relative equations: (v, misfit, V of the plain least squares or 0)."""
    x, e, off, _, left = so.reduce(m, w, k, rounds=6)                   # first in log v, where no field can drift to zero: a field is switched off only if an equation asks for it
    if e < 1e-9 and np.abs(x).max() < 0.6:
        return x, e, 0.0
    on = np.flatnonzero(w)
    cols = np.r_[on, on + m.n]

    def emb(z):
        full = np.zeros(2 * m.n)
        full[cols] = z
        return full

    z = least_squares(lambda z: m.residual(emb(z), k)[0] * 1e3, wk.real(w)[cols], jac=lambda z: m.residual(emb(z), k)[1][:, cols] * 1e3, max_nfev=300, xtol=1e-15, ftol=1e-15, gtol=1e-15).x
    V = float((m.residual(emb(z), k)[0] ** 2).sum())
    z = emb(z)
    y = z[: m.n] + 1j * z[m.n:]
    if V > 1e-18 or np.abs(y).max() > 0.6:
        return y, 9.0, V
    for low in (1e-9, 1e-6, 1e-4):
        x, e = tz.newton(m, np.where(np.abs(y) > low, y, 0), k)
        if e < 1e-9:
            return x, e, V
    return y, 9.0, V


def greedy(path, out, seed, tries, source="", k=K, seconds=1e9, bare=""):
    """Supports without one-term equations up to degree K, from the stored point and from the zeros of SOURCE (jsonl); D-flat point on each, least squares in log v, certificate."""
    global K
    K = int(k)
    d, m, p = cs.setup(path, int(seed), None, K)
    pts = [("stored point", cs.stored(d))]
    if source:
        pts += [(r["tag"], np.array([complex(*z) for z in r["v"]])) for r in map(json.loads, open(source, encoding="utf8")) if r.get("solved") and r.get("seed", r.get("draw")) == int(seed)]
    so.lm(m, pts[0][1], K, steps=0)
    x = np.asarray(m.x)
    x = x[x.sum(1) <= K]
    rng, t0, seen, stat = np.random.default_rng(4000 + int(seed)), time.time(), set(), {"no support": 0, "seen": 0, "not D-flat or a U(1) left": 0, "no zero": 0, "zero in double": 0, "certified": 0}
    with open(out, "a", encoding="utf8") as h:
        for n in range(int(tries)):
            if time.time() - t0 > float(seconds):
                break
            name, v0 = pts[n % len(pts)]
            v = v0.copy()
            if n >= len(pts) and rng.random() < 0.5:                     # some fields that are off put on again before pruning
                off = np.flatnonzero(v == 0)
                pick = rng.choice(off, rng.integers(1, min(8, len(off)) + 1), replace=False)
                v[pick] = 10 ** rng.uniform(-3, -1, len(pick)) * np.exp(2j * np.pi * rng.random(len(pick)))
            on = prune(x, v, rng, bare=bool(bare) and n % 2 == 0)
            if on is None:
                stat["no support"] += 1
                continue
            key = on.tobytes()
            if key in seen:
                stat["seen"] += 1
                continue
            seen.add(key)
            ids = np.flatnonzero(on)
            y = aw.bw.flat_point(m.Q[ids], m.xi, np.maximum(np.abs(v[ids]) ** 2, 1e-5) * np.exp(0.3 * rng.normal(size=len(ids))))
            if y is None or y.max() > 0.3 or np.linalg.matrix_rank(m.Q[ids], 1e-6) < m.Q.shape[1]:
                stat["not D-flat or a U(1) left"] += 1
                continue
            w = np.zeros(m.n, complex)
            w[ids] = np.sqrt(y) * np.exp(1j * np.angle(v[ids]))
            z, e, V = settle(m, w, K)
            tag = f"greedy seed {seed} degree {K} try {n} from {name[:40]}"
            if not (e < 1e-9 and np.abs(z).max() < 0.6):
                stat["no zero"] += 1
                print(tag, f"on {len(ids)} all-on monomials {int((x[:, ~on].sum(1) == 0).sum())} least squares V {V:.1e} largest vev {np.abs(z).max():.2f}: no zero", flush=True)
                continue
            stat["zero in double"] += 1
            rec = certify(d, m, p, z, tag, h, {"draw": int(seed), "from": name, "moved from the stored point": float(np.abs(np.abs(z) - np.abs(pts[0][1])).max()), "fields on at the start of the solver": len(ids)})
            if rec["solved"]:
                stat["certified"] += 1
                c = cost(d, p, np.array([complex(*a) for a in rec["v"]]))
                write(h, {"tag": tag + " | cost", "cost": c[0], "parts": c[1], "brief": brief(c[2])})
                print("    cost", round(c[0], 2), c[1], json.dumps(brief(c[2])), flush=True)
    print(json.dumps(stat), round(time.time() - t0), "s", flush=True)


def supports(path, out, seed, tries, top=30, k=K, mode="strict"):
    """Random supports (prune) judged first by the masses at one D-flat point with the fixed draws (cheap: F is not solved), then the best TOP solved and certified."""
    global K
    K = int(k)
    d, m, p = cs.setup(path, int(seed), None, K)
    v0 = cs.stored(d)
    so.lm(m, v0, K, steps=0)
    x = np.asarray(m.x)
    x = x[x.sum(1) <= K]
    rng, t0, pool, stat = np.random.default_rng(5000 + int(seed)), time.time(), {}, {"no support": 0, "not D-flat or a U(1) left": 0, "judged": 0}
    for n in range(int(tries)):
        v = v0.copy() if n % 3 == 0 else np.zeros(m.n, complex)
        new = (v == 0) & (rng.random(m.n) < (0.3 if n % 3 == 0 else 1.0))
        v[new] = 10 ** rng.uniform(-2.5, -0.7, new.sum()) * np.exp(2j * np.pi * rng.random(new.sum()))
        on = prune(x, v, rng, bare=mode)
        if on is None:
            stat["no support"] += 1
            continue
        ids = np.flatnonzero(on)
        if on.tobytes() in pool or np.linalg.matrix_rank(m.Q[ids], 1e-6) < m.Q.shape[1]:
            stat["not D-flat or a U(1) left"] += on.tobytes() not in pool
            continue
        y = aw.bw.flat_point(m.Q[ids], m.xi, np.maximum(np.abs(v[ids]) ** 2, 1e-4))
        if y is None or y.max() > 0.3:
            stat["not D-flat or a U(1) left"] += 1
            continue
        w = np.zeros(m.n, complex)
        w[ids] = np.sqrt(y) * np.exp(2j * np.pi * rng.random(len(ids)))
        c = cost(d, p, w, SEEDS[:3])
        pool[on.tobytes()] = (c[0], w, c[1], int(np.median([q["massless"] for q in c[2]])), float(np.median([q["y_t"] for q in c[2]])))
        stat["judged"] += 1
    rows = sorted(pool.values(), key=lambda z: z[0])
    print(json.dumps(stat), "distinct supports", len(rows), "massless pairs (count of supports):", np.bincount([z[3] for z in rows]).tolist(), "with y_t >= 0.4:", sum(z[4] >= 0.4 for z in rows),
          "with both:", sum(z[4] >= 0.4 and z[3] == 0 for z in rows), "fields on, best 10:", [int((z[1] != 0).sum()) for z in rows[:10]], round(time.time() - t0), "s", flush=True)
    with open(out, "a", encoding="utf8") as h:
        for n, (c0, w, pr, low, yt) in enumerate(rows[: int(top)]):
            z, e, V = settle(m, w, K)
            tag = f"supports seed {seed} degree {K} {mode} rank {n}"
            print(tag, f"on {(w != 0).sum()} proxy cost {c0:.1f} massless {low} y_t {yt:.2g} {pr} | least squares V {V:.1e} misfit {e:.1e}", flush=True)
            if not (e < 1e-9 and np.abs(z).max() < 0.6):
                continue
            rec = certify(d, m, p, z, tag, h, {"draw": int(seed), "mode": mode, "moved from the stored point": float(np.abs(np.abs(z) - np.abs(v0)).max()), "fields of the stored support kept": int(((z != 0) & (v0 != 0)).sum())})
            if rec["solved"]:
                c = cost(d, p, np.array([complex(*a) for a in rec["v"]]))
                write(h, {"tag": tag + " | cost", "cost": c[0], "parts": c[1], "brief": brief(c[2])})
                print("    cost", round(c[0], 2), c[1], json.dumps(brief(c[2])), flush=True)


def load(points, tag):
    """The last certified zero whose tag contains TAG; its draw is (seed, high): r["draw"] is the seed where there is no "seed"."""
    rows = [r for r in map(json.loads, open(points, encoding="utf8")) if r.get("solved") and tag in r["tag"]]
    r = rows[-1]
    r["seed"], r["high"] = r.get("seed", r.get("draw")), r.get("high")
    return r, np.array([complex(*z) for z in r["v"]])


def moduli(m, v):
    """Orthonormal flat directions (log v, real and imaginary parts) without the gauge ones, and the fields that are on (b565_descent.moduli)."""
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
    _, s, vt = np.linalg.svd(rest, full_matrices=False)
    return vt[s > 1e-6], on


def descend(path, points, tag, seconds, out, k=K, nseeds=12):
    global K
    K = int(k)
    r, v = load(points, tag)
    d, m, p = cs.setup(path, r["seed"], r["high"], K)
    so.lm(m, v, K, steps=0)
    seeds = SEEDS[: int(nseeds)]
    rng, t1 = np.random.default_rng(31), time.time()
    x = v
    f = cost(d, p, x, seeds)
    first = max(q["massless"] for q in f[2])
    print(r["tag"], "start: cost", round(f[0], 3), f[1], flush=True)
    n = acc = fail = 0
    hist = [[0.0, f[0]]]

    def attempt(y):
        y, e, _, _ = so.solve(m, y, K, 15)
        if e > 1e-9 or (y != 0).sum() != (x != 0).sum() or np.abs(y).max() > 0.6:
            return None
        g = cost(d, p, y, seeds)
        if g[0] < f[0] - 1e-6 and np.median([q["y_t"] for q in g[2]]) >= min(0.4, np.median([q["y_t"] for q in f[2]])) and max(q["massless"] for q in g[2]) <= first:
            return y, g
        return None

    while time.time() - t1 < float(seconds) and fail < 4:
        n += 1
        base, on = moduli(m, x)
        kk, g = len(on), []
        for b in base:
            two = []
            for sg in (1, -1):
                y = x.copy()
                y[on] = y[on] * np.exp(sg * 0.04 * (b[:kk] + 1j * b[kk:]))
                two.append(cost(d, p, y, seeds[:4])[0])
            g.append((two[0] - two[1]) / 0.08)
        dlt, got, how = -(base.T @ np.array(g)), None, "none"
        if np.abs(dlt).max() > 1e-12:
            for size in (0.5, 0.2, 0.07, 0.02, 0.006):
                y, e = x.copy(), size * dlt / np.abs(dlt).max()
                y[on] = y[on] * np.exp(e[:kk] + 1j * e[kk:])
                if got := attempt(y):
                    how = f"gradient {size}"
                    break
        if not got:
            for _ in range(8):
                e = base.T @ rng.normal(size=len(base))
                e = 10 ** rng.uniform(-2.3, -0.7) * e / np.abs(e).max()
                for sg in (1, -1):
                    y = x.copy()
                    y[on] = y[on] * np.exp(sg * (e[:kk] + 1j * e[kk:]))
                    if got := attempt(y):
                        how = "random"
                        break
                if got:
                    break
        if got:
            (x, f), acc = got, acc + 1
        fail = 0 if got else fail + 1
        hist.append([round(time.time() - t1), f[0]])
        print("   ", n, acc, f"{time.time() - t1:.0f} s moduli {len(base)} cost {f[0]:.3f} step {how}", f[1], flush=True)
        np.save(out + ".last.npy", x)
    why = "four tries in a row without an accepted step" if fail >= 4 else "time"
    with open(out, "a", encoding="utf8") as h:
        rec = certify(d, m, p, x, r["tag"].split(" | ")[0] + " | joint descent", h, {"seed": r["seed"], "high": r["high"], "from": r["tag"], "steps": n, "accepted": acc, "stopped by": why, "history (seconds, cost)": hist[:: max(1, len(hist) // 60)],
                                                                                 "moved from the start": float(np.abs(np.abs(x) - np.abs(v)).max())})
        if rec["solved"]:
            c = cost(d, p, np.array([complex(*a) for a in rec["v"]]))
            write(h, {"tag": rec["tag"] + " | cost", "cost": c[0], "parts": c[1], "brief": brief(c[2])})
            print("    stopped by", why, "| cost", round(c[0], 2), c[1], json.dumps(brief(c[2])), flush=True)


def count(path, points, tag, out, draws=100, k=K, nch=4):
    global K
    K = int(k)
    r, v = load(points, tag)
    d, m, p = cs.setup(path, r["seed"], r["high"], K)
    a, b = m.broken(v)
    rows, raw, seen, old = [], [], [], bk.proton

    def catch(z):
        seen.append(z)
        return old(z)

    bk.proton = catch
    for s in range(100, 100 + int(draws)):
        q, rr = measure(d, p, v, K, s)
        rows.append(q)
        raw.append((rr, seen[-1]))
    bk.proton = old
    it = np.array([items(q) for q in rows])
    res = {"tag": r["tag"], "degree": K, "V": r["V"], "relative residual F, D": [r["relative residual"], r["relative residual of D"]], "fields on": r["on"], "largest vev": r["largest vev"], "least vev": r["least vev"],
           "hidden and U(1) generators broken, of": [a, b], "U(1) rank": r["U(1) rank"], "draws": len(rows),
           "note": "items 4-5 judged with the octet and W3 masses chosen (two chosen numbers); m_S per draw = what dimension 5 asks for, between 1e9 and 1e12 GeV; item 3 judged against that m_S",
           "pass by item": dict(zip(ITEMS, it.mean(0).round(3).tolist(), strict=True)), "items 3 to 13 passed together: histogram": np.bincount(it.sum(1), minlength=11).tolist(),
           "largest number passed together in at least 5 % and in at least 50 % of the draws (of 10; add 2 structural)": [int(np.sort(it.sum(1))[::-1][max(0, int(np.ceil(0.05 * len(rows))) - 1)]), int(np.median(it.sum(1)))]}
    qs = lambda f: [float(f"{x:.3g}") for x in np.percentile([f(q) for q in rows], [5, 25, 50, 75, 95])]  # noqa: E731
    res["quantiles 5, 25, 50, 75, 95 %"] = {k: qs(lambda q, k=k: q[k]) for k in ("mu GeV", "forces", "forces, octet and W3 chosen", "dim 5", "dim 6", "y_t", "top weight", "charm/top", "up/top", "bottom/top", "strange/bottom", "down/bottom", "tau/bottom", "mu/tau", "e/tau",
                                                                                  "least coloured GeV", "least colourless GeV", "Dirac eV", "N without mass", "lightest N GeV")}
    res["quantiles 5, 25, 50, 75, 95 %"] |= {"nu3 eV (seesaw)": qs(lambda q: q["nu eV"][2]), "nu2 eV": qs(lambda q: q["nu eV"][1]), "nu1 eV": qs(lambda q: q["nu eV"][0]), "QQQL direct": qs(lambda q: q["QQQL and uude, direct"][0]), "uude direct": qs(lambda q: q["QQQL and uude, direct"][1])}
    res["log10 pair masses GeV, first draw"] = rows[0]["log pair masses GeV"]
    # can mu be cancelled by changing one entry of the Higgs block by a factor between 1/3 and 3 (b565_walk.Phys.higgs with tuned)?
    p.tuned, tun = True, []
    for s in range(100, 120):
        p.c = th.STORE["c", s, K].copy()
        with np.errstate(all="ignore"):
            rr = p.numbers(v, True)
        tun.append((rr["tuned entry times"], float(rr["mu"] * aw.MS), float(rr["yu"][2]), float(rr["top weight"])))
    p.tuned = False
    res["mu tuned, 20 draws"] = {"draws where one entry cancels it": sum(t[0] is not None for t in tun), "of them with a factor between 1/3 and 3": sum(t[0] is not None and 1 / 3 <= t[0] <= 3 for t in tun),
                                 "median factor": float(np.median([t[0] for t in tun if t[0] is not None])) if any(t[0] is not None for t in tun) else None, "median y_t after": float(np.median([t[2] for t in tun]))}
    # chosen pair masses for the forces and triplets to raise for dimension 6, the first NCH draws
    xs, ch = range(0, len(p.f.x), 2), []
    for q, (rr, z) in list(zip(rows, raw, strict=True))[: int(nch)]:
        need = min(max(q["dim 5"], 9.0), 12.0)
        row = {"log m_S needed by dimension 5": round(q["dim 5"], 2), "forces as computed": round(q["forces"], 2)}
        st = np.array(z["S"], float)
        order, six = np.argsort(st), []
        for j in range(len(st) + 1):
            t = st.copy()
            t[order[:j]] = np.maximum(t[order[:j]], 2e16 / aw.MS)
            with np.errstate(all="ignore"):
                six.append([round(x, 2) for x in jt.proton(z | {"S": t}, 10 ** need)])
        row["log10 even triplet masses GeV"] = np.round(np.log10(aw.MS * np.sort(st)), 2).tolist()
        row["log10 rate over limit (dim 5, dim 6) with the j lightest triplets at 2e16 GeV"] = six
        ok = [j for j, (p5, p6) in enumerate(six) if p6 <= 0 and p5 <= 0]
        row["least j for dimensions 5 and 6 together"] = ok[0] if ok else None
        rr = rr | {"vector": np.zeros(0)}                               # no vector eats an e here (the nan put in for b565_walk.med must not reach the fit)
        cps = cf.copies(p, rr)
        for name, cap, least in (("any mass, m_S as dimension 5 asks", 0, need), ("at most ten times the computed mass, m_S as dimension 5 asks", 10, need)):
            ss = [j for j in range(0, len(jt.FMS), 2) if np.log10(jt.FMS[j]) >= least - 0.21]
            by, t2 = {}, time.time()
            for s in cf.subsets(cps, 4):
                kk = len(s)
                if time.time() - t2 > 25 and kk >= 3:                    # sizes 3 and 4 are an upper bound anyway (only the lightest or heaviest copies of each type)
                    break
                if by.get(kk, {"miss": 9})["miss"] <= 0.5 or any(by.get(j, {"miss": 9})["miss"] <= 0.5 for j in range(kk)):
                    continue
                miss, x, ms, lm = cf.fit(p, cf.base(p, rr, cps, s), [cps[i][0] for i in s], xs, ss, [cps[i][1] + np.log(float(cap)) for i in s] if cap else None)
                if miss < by.get(kk, {"miss": 9e9})["miss"]:
                    by[kk] = {"miss": round(miss, 3), "x": x, "m_S": ms, "chosen (type, log10 computed, log10 chosen)": [[cps[i][0], round(float(cps[i][1] / np.log(10)), 2), round(float(zz / np.log(10)), 2)] for i, zz in zip(s, lm, strict=True)]}
            kbest = min((kk for kk, zz in by.items() if zz["miss"] <= 0.5), default=None)
            row[name] = {"least K": kbest, "miss by K": {kk: zz["miss"] for kk, zz in sorted(by.items())}, "best": by.get(kbest)}
        ch.append(row)
        print(json.dumps(row), flush=True)
    res["chosen masses, first draws"] = ch
    with open(out, "w", encoding="utf8") as h:
        h.write(json.dumps(res, indent=1, default=float) + "\n")
    print(json.dumps({a: b for a, b in res.items() if a != "chosen masses, first draws"}, indent=1, default=float))


def text(x):
    return np.format_float_scientific(x, unique=True)


def store(path, source, out, seed, high, k, *tags):
    """Certificate with field names for b565_degree9_check.py check (same format): the zeros of SOURCE whose tag contains one of TAGS, solved again in 113-bit numbers."""
    import gzip
    import subprocess

    k, high = int(k), None if high == "-" else int(high)
    d, m, _ = cs.setup(path, int(seed), high, k)
    coef = tz.sharp(m)
    x = np.asarray(m.x)
    keep = x.sum(1) <= k
    commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, check=False).stdout.strip()
    cert = {"model": d["key"], "class": "character 39 of a2cubed_filters_all (matter parity), data/chosen_551d_class.json", "chi": d["chi"],
            "table": {"commit": commit, "command": f"b565_walk.py table data/chosen_551d_class.json 0 T.pkl {d['kw']} {d['km']} {d['kc']} {d['kd']} {d['kn']}; b565_top_rule_walk.exact(T.pkl, X.pkl) with FILE = data/chosen_551d_quartic.json", "degree": k, "seed": int(seed), "high": high,
                      "draw": "chosen_551d_solve.setup(X.pkl, seed, high, degree): numpy default_rng(seed) for the terms of degree 5 and more (default_rng(high) above degree 6 if high is given), projected on the hidden invariants",
                      "exact": "all 16 cubic and 13 quartic terms of W from data/chosen_551d_quartic.json (chosen_551d_couplings.py), quartic ones times g_st = 1.12 over the factorials of repeated fields; everything of degree 5 or more is drawn",
                      "sharp": "coefficients made invariant under the hidden root to 1e-30 (b565_top_rule_true.sharp)"},
            "fields": [{"name": str(a), "charges": np.asarray(q).astype(int).tolist()} for a, q in zip(d["keys"], d["charges"], strict=True)], "Q": np.asarray(m.Q).tolist(), "xi": np.asarray(m.xi).tolist(),
            "roots": [[[int(i), int(j), float(o[i, j])] for i, j in zip(*np.nonzero(o), strict=True)] for o in m.op],
            "W": {"exponents": [[[int(i), int(r[i])] for i in np.flatnonzero(r)] for r in x[keep]], "coefficients": [[text(z.real), text(z.imag)] for z in coef[keep]]}, "points": {}}
    for r in map(json.loads, open(source, encoding="utf8")):
        if not r.get("solved") or r["degree"] != k or not any(t in r["tag"] for t in tags) or r.get("high") != high:
            continue
        v = np.array([complex(*z) for z in r["v"]])
        y, big_v, _, _ = tz.fine(m, v, k, 30, 1e-15, coef)
        cert["points"][r["tag"]] = {"v": [[text(z.real), text(z.imag)] for z in y], "V at storing": big_v, "source": source.split("/")[-1]}
        print(r["tag"], f"V {big_v:.1e} on {(y != 0).sum()}", flush=True)
    with gzip.GzipFile(out, "wb", mtime=0) as h:
        h.write(json.dumps(cert, separators=(",", ":")).encode())
    print("written", out, "points", len(cert["points"]), "monomials", int(keep.sum()), flush=True)


def store_old(out):
    """The point of R7326 as it was found: W of a2cubed_filters_walk.Model (EVERY coefficient random, the cubic and quartic ones too, modulus 0.5 to 1.5; one component per
    hidden multiplet on), Newton in double precision as in tuned_higgs_551d.py and then in 113-bit numbers. Same certificate format; it has no hidden-root terms."""
    import gzip

    import a2cubed_filters_all as al
    import a2cubed_filters_protect as pr
    import a2cubed_filters_walk as wa

    r0 = json.loads(cs.STORED.read_text())[cs.NAME]
    c = pr.Vac(r0["key"]).c
    chi, hh, el = next(z for z in al.characters(c, 2) if z[0].tolist() == r0["chi"] and al.TYPE.get((2, *z[1:])) == r0["symmetry"])
    m = wa.Model(r0["key"], 2, chi, hh, el, 6, r0["KM"], r0["seed"], 1e16)
    keys = [tuple(m.even[i][0]) for i in range(m.N)]
    m.on = [keys.index(tuple(a)) for a in r0["on"]]
    m.n = len(m.on)
    m.table(m.v.ru, {m.v.ru.neutral[a]: n for n, (a, _) in enumerate(m.even)}, r0["KM"])
    y = np.array(r0["v"]).T.ravel()
    for i in range(400):
        r, j = m.eq(y)
        if (r**2).sum() < 1e-32:
            break
        dd = np.linalg.pinv(j, rcond=1e-8 if i < 200 else 1e-6) @ r
        y = y - dd * min(1, 0.1 / np.abs(dd).max())
    on = np.array(m.on)
    v = (y[: m.n] + 1j * y[m.n:]).astype(np.clongdouble)
    v[np.abs(v) < 1e-9] = 0                                              # the ten stored fields at 1e-22
    a, b = m.a.astype(np.longdouble), m.b.astype(np.longdouble)

    def res(v):
        full = np.zeros(m.N + 1, np.clongdouble)
        full[on] = v
        f = np.zeros(m.N, np.clongdouble)
        for deg, t in m.t.items():
            w = m.w[deg].astype(np.clongdouble)
            for i in range(deg):
                np.add.at(f, t[:, i], w * np.delete(full[t], i, 1).prod(1))
        dt = (a[:, on] @ np.abs(v) ** 2 - b) / np.sqrt(np.longdouble(2))
        return np.concatenate([f.real, f.imag, dt])

    live = np.flatnonzero(v != 0)
    cols = np.r_[live, live + m.n]
    for _ in range(12):
        r = res(v)
        V = float((r**2).sum())
        if V < 1e-60:
            break
        j = m.eq(np.r_[v.real, v.imag].astype(float))[1][:, cols]
        u, sv, vt = np.linalg.svd(j, full_matrices=False)
        g = sv > 1e-13 * sv[0]
        z = max(np.abs(r).max(), np.longdouble(1e-70))
        dz = (vt[g].T @ ((u[:, g].T @ (r / z).astype(float)) / sv[g])).astype(np.longdouble) * z
        v[live] -= dz[: len(live)] + 1j * dz[len(live):]
    full = np.zeros(m.N, np.clongdouble)
    full[on] = v
    ex, co = [], []
    for deg, t in m.t.items():
        for row, w in zip(t.tolist(), m.w[deg], strict=True):
            ex.append([[int(i), int(row.count(i))] for i in sorted(set(row))])
            co.append([text(np.longdouble(w.real)), text(np.longdouble(w.imag))])           # all the digits of the double, mpmath reads decimals
    cert = {"model": r0["key"], "class": "character 39 (matter parity), the walk of a2cubed-filters-91", "chi": r0["chi"],
            "table": {"commit": "a2cubed_filters_walk.Model(key, 2, chi, h, el, 6, 5, seed 1, 1e16)", "degree": 6, "seed": r0["seed"], "high": None,
                      "draw": "every coefficient of W random, modulus 0.5 to 1.5 and a free phase, the cubic and quartic ones too: this is NOT the W with the exact coefficients", "exact": "nothing", "sharp": "not applied"},
            "fields": [{"name": str(k), "charges": []} for k in keys], "Q": m.a.T.tolist(), "xi": m.b.tolist(), "roots": [],
            "W": {"exponents": ex, "coefficients": co}, "points": {"R7326, " + cs.NAME: {"v": [[text(z.real), text(z.imag)] for z in full], "V at storing": V, "source": "a2cubed_filters_walks2.json"}}}
    with gzip.GzipFile(out, "wb", mtime=0) as h:
        h.write(json.dumps(cert, separators=(",", ":")).encode())
    print("written", out, "V", V, "fields on", int((full != 0).sum()), "monomials", len(ex), flush=True)


def climb(path, points, tag, out, k, tries=40, seconds=300):
    """The zero of POINTS with TAG taken to degree k with the same draw: one-term equations on its support, the solver from the point itself, then pruned supports around it
    (as in greedy); every zero is certified and its pair masses counted."""
    global K
    K = int(k)
    r, v0 = load(points, tag)
    d, m, p = cs.setup(path, r["seed"], r["high"], K)
    so.lm(m, v0, K, steps=0)
    x = np.asarray(m.x)
    x = x[x.sum(1) <= K]
    sg = singles(x, v0 != 0)
    print(f"degree {K}: monomials {len(x)}, all-on monomials {int((x[:, v0 == 0].sum(1) == 0).sum())}, one-term equations on the support {len(sg)}, V at the point {float((m.residual(wk.real(v0), K)[0] ** 2).sum()):.1e}", flush=True)
    rng, t0, seen, stat = np.random.default_rng(7000 + K), time.time(), set(), {"no support": 0, "seen": 0, "not D-flat or a U(1) left": 0, "no zero": 0, "certified": 0, "certified with every pair massive": 0}
    with open(out, "a", encoding="utf8") as h:
        for n in range(int(tries) + 1):
            if time.time() - t0 > float(seconds):
                break
            if n == 0:
                z, e = cs.zero(m, v0, K, rng=rng)[:2]
                on = v0 != 0
            else:
                v = v0.copy()
                if rng.random() < 0.5:
                    off = np.flatnonzero(v == 0)
                    pick = rng.choice(off, rng.integers(1, min(8, len(off)) + 1), replace=False)
                    v[pick] = 10 ** rng.uniform(-3, -1, len(pick)) * np.exp(2j * np.pi * rng.random(len(pick)))
                on = prune(x, v, rng)
                if on is None:
                    stat["no support"] += 1
                    continue
                if on.tobytes() in seen:
                    stat["seen"] += 1
                    continue
                seen.add(on.tobytes())
                ids = np.flatnonzero(on)
                y = aw.bw.flat_point(m.Q[ids], m.xi, np.maximum(np.abs(v[ids]) ** 2, 1e-5) * np.exp(0.3 * rng.normal(size=len(ids))))
                if y is None or y.max() > 0.3 or np.linalg.matrix_rank(m.Q[ids], 1e-6) < m.Q.shape[1]:
                    stat["not D-flat or a U(1) left"] += 1
                    continue
                w = np.zeros(m.n, complex)
                w[ids] = np.sqrt(y) * np.exp(1j * np.angle(v[ids]))
                try:
                    z, e, _ = settle(m, w, K)
                except (np.linalg.LinAlgError, ValueError):
                    e = 9.0
            name = f"climb degree {K} try {n} from {tag}"
            if not (e < 1e-9 and np.abs(z).max() < 0.6):
                stat["no zero"] += 1
                print(name, f"on {int(on.sum())}: no zero (misfit {e:.1e})", flush=True)
                continue
            rec = certify(d, m, p, z, name, h, {"seed": r["seed"], "high": r["high"], "moved from the start": float(np.abs(np.abs(z) - np.abs(v0)).max())})
            if rec["solved"]:
                stat["certified"] += 1
                q = measure(d, p, np.array([complex(*a) for a in rec["v"]]), K)[0]
                stat["certified with every pair massive"] += q["massless"] == 0
                print("    massless pairs", q["massless"], "y_t", round(q["y_t"], 3), "top weight", round(q["top weight"], 3), "moved", round(rec["moved from the start"], 3), flush=True)
    print(json.dumps(stat, default=int), round(time.time() - t0), "s", flush=True)


def rank(path, points, tag, k=K):
    r, v = load(points, tag)
    d, m, p = cs.setup(path, r["seed"], r["high"], int(k))
    print(json.dumps(th.up_rank(d, p, v, int(k), 7), indent=1, default=float))


if __name__ == "__main__":
    {"scan": scan, "greedy": greedy, "supports": supports, "descend": descend, "count": count, "rank": rank, "climb": climb, "store": store, "store_old": store_old}[sys.argv[1]](*sys.argv[2:])
