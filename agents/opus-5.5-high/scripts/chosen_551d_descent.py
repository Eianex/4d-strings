# ruff: noqa: E501
"""551D40AD725A, character 39: zeros of degree K near the stored point, the thirteen measured items at each, a joint descent along the flat set, and the count of chosen
numbers against reproduced items (task 551d-chosen). The descent is the one of b565_descent.py (branch b565-descent, not integrated): gradient of a cost by central
differences along the flat directions that are not gauge, solving F = D = 0 again after every step; here the cost follows the criteria of reports/551d-chosen.md.

`scan`     starts around the stored point (widths 0.1 to 0.6 in log v, fields that are off put on in half of them), plain least squares on (F, D) of degree K, Newton on the
           relative equations, certificate in 113-bit numbers (V < 1e-50, relative residuals < 1e-9), numbers at consistent order.
`descend`  from a certified zero; every accepted step is a zero in double precision, the end point is certified. Forces in the cost: with the octet and W3 masses chosen.
`count`    DRAWS draws of the coefficients that are not exact at one certified zero: which of the thirteen items pass, how many together, the chosen pair masses that the
           forces need (chosen_review_forces: any mass, and at most ten times the computed one), the triplets to raise for dimension 6 (chosen_review_proton), all ratios.
`rank`     generic rank of the up matrix on the light Q by number of vevs (b565_degree9_three.up_rank), and of the masses of the even triplets.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE scan TABLE.pkl OUT.jsonl SEED STARTS [K] | python FILE descend TABLE.pkl POINTS.jsonl TAG SECONDS OUT.jsonl
     ... python FILE count TABLE.pkl POINTS.jsonl TAG OUT.json [DRAWS] | python FILE rank TABLE.pkl POINTS.jsonl TAG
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
         "dim 5": float(10 + r["p5, p6"][0] / 2), "dim 6": float(r["p5, p6"][1]), "least coloured GeV": col, "least colourless GeV": oth, "y_t": float(yu[2]), "charm/top": float(yu[1] / yu[2]), "up/top": float(yu[0] / yu[2]),
         "bottom/top": float(yd[2] / yu[2]), "strange/bottom": float(yd[1] / max(yd[2], 1e-300)), "down/bottom": float(yd[0] / max(yd[2], 1e-300)), "tau/bottom": float(ye[2] / max(yd[2], 1e-300)),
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
            "pairs": max(0, lg(2.5e3 / q["least coloured GeV"])) + max(0, lg(1e3 / q["least colourless GeV"])), "top": 8 * max(0, lg(0.4 / q["y_t"])), "up": max(0, -7 - up) + max(0, up + 3), "charm": 2 * max(0, lg(q["charm/top"] / 0.03)),
            "bottom": max(0, -3 - bt) + 2 * max(0, bt - lg(0.6)), "tau": max(0, abs(tb) - 1), "nu": 0.5 * (max(0, lg(0.03 / max(nu, 1e-300))) + max(0, lg(nu / 0.5))), "vev": 10 * max(0, q["vev"] - 0.5)}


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
                        x, e = x1, e1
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


def load(points, tag):
    rows = [r for r in map(json.loads, open(points, encoding="utf8")) if r.get("solved") and tag in r["tag"]]
    return rows[-1], np.array([complex(*z) for z in rows[-1]["v"]])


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
    d, m, p = cs.setup(path, r["draw"], None, K)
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
        rec = certify(d, m, p, x, r["tag"].split(" | ")[0] + " | joint descent", h, {"draw": r["draw"], "from": r["tag"], "steps": n, "accepted": acc, "stopped by": why, "history (seconds, cost)": hist[:: max(1, len(hist) // 60)],
                                                                                 "moved from the start": float(np.abs(np.abs(x) - np.abs(v)).max())})
        if rec["solved"]:
            c = cost(d, p, np.array([complex(*a) for a in rec["v"]]))
            write(h, {"tag": rec["tag"] + " | cost", "cost": c[0], "parts": c[1], "brief": brief(c[2])})
            print("    stopped by", why, "| cost", round(c[0], 2), c[1], json.dumps(brief(c[2])), flush=True)


def count(path, points, tag, out, draws=100, k=K):
    global K
    K = int(k)
    r, v = load(points, tag)
    d, m, p = cs.setup(path, r["draw"], None, K)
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
    # chosen pair masses for the forces and triplets to raise for dimension 6, twelve draws
    xs, ch = range(0, len(p.f.x), 2), []
    for q, (rr, z) in list(zip(rows, raw, strict=True))[:12]:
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
        cps = cf.copies(p, rr)
        for name, cap, least in (("any mass, m_S free", 0, 0), ("any mass, m_S as dimension 5 asks", 0, need), ("at most ten times the computed mass, m_S as dimension 5 asks", 10, need)):
            ss = [j for j in range(0, len(jt.FMS), 2) if np.log10(jt.FMS[j]) >= least - 0.21]
            by = {}
            for s in cf.subsets(cps, 5):
                kk = len(s)
                if by.get(kk, {"miss": 9})["miss"] <= 0.5 or any(by.get(j, {"miss": 9})["miss"] <= 0.5 for j in range(kk)):
                    continue
                miss, x, ms, lm = cf.fit(p, cf.base(p, rr, cps, s), [cps[i][0] for i in s], xs, ss, [cps[i][1] + np.log(float(cap)) for i in s] if cap else None)
                if miss < by.get(kk, {"miss": 9e9})["miss"]:
                    by[kk] = {"miss": round(miss, 3), "x": x, "m_S": ms, "chosen (type, log10 computed, log10 chosen)": [[cps[i][0], round(float(cps[i][1] / np.log(10)), 2), round(float(zz / np.log(10)), 2)] for i, zz in zip(s, lm, strict=True)]}
            kbest = min((kk for kk, zz in by.items() if zz["miss"] <= 0.5), default=None)
            row[name] = {"least K": kbest, "miss by K": {kk: zz["miss"] for kk, zz in sorted(by.items())}, "best": by.get(kbest)}
        ch.append(row)
        print(json.dumps(row), flush=True)
    res["chosen masses, twelve draws"] = ch
    with open(out, "w", encoding="utf8") as h:
        h.write(json.dumps(res, indent=1, default=float) + "\n")
    print(json.dumps({a: b for a, b in res.items() if a != "chosen masses, twelve draws"}, indent=1, default=float))


def rank(path, points, tag, k=K):
    r, v = load(points, tag)
    d, m, p = cs.setup(path, r["draw"], None, int(k))
    print(json.dumps(th.up_rank(d, p, v, int(k), 7), indent=1, default=float))


if __name__ == "__main__":
    {"scan": scan, "descend": descend, "count": count, "rank": rank}[sys.argv[1]](*sys.argv[2:])
