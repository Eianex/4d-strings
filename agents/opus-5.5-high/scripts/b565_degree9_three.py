# ruff: noqa: E501
"""The three failures of the class-18 vacua of B565D9970A05 (forces, dimension-6 proton decay, up mass): structural or a matter of the point? (task b565-degree9, step 3)

`up`      rank of the up-type matrix Q u H_u(top) by number of vevs, with generic vevs on the support of the vacuum and on all fields (a selection rule gives rank 2 at every order),
          and its three singular values at the vacuum by order.
`ideal`   least miss of the forces when every pair mass is free between 1e3 GeV and the string scale (the vector fixed): if this is above 0.5 no point can pass.
`proton`  the even colour triplets that mediate dimension 6 at the vacuum: mass, couplings to the light fields, and the scale M / sqrt(couplings) each one gives.
`move`    points of the set of zeros of degree k around the vacuum (steps along the flat directions, solved again each time), the spread of the three numbers there, and a
          greedy descent for each of them that keeps y_t >= 0.4, top weight >= 0.9 and every pair massive.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE all TABLE.pkl ZEROS.jsonl OUT.json SECONDS [TAG] [VACUA.json] [LIMIT] [only: skip `up` and `ideal`]
     ... python FILE push TABLE.pkl THREE.json ZEROS.jsonl OUT.jsonl SECONDS [WHICH DESCENT]
"""

import json
import sys
import time

import a2cubed_28_joint as jt
import a2cubed_alist_walk as aw
import b565_degree9_count as cn
import b565_degree9_solve as so
import b565_top_rule_true as tz
import b565_walk as bk
import numpy as np

STORE = {}


def _proton(z):
    STORE["z"] = z
    return jt.proton(z)


bk.proton = _proton


def measure(d, p, v, k, seed=100):
    if ("c", seed, k) not in STORE:
        p.draw(np.random.default_rng(seed))
        so.cut(p, d, k)
        STORE["c", seed, k] = p.c.copy()
    p.c = STORE["c", seed, k].copy()
    with np.errstate(all="ignore"):
        r = p.numbers(v, True)
    low = sum(int((np.asarray(r[t]) < 1e-12).sum()) for t in p.kinds)
    return {"forces": float(np.min(r["forces"])), "forces, octet and W3 chosen": float(r["forces, octet and W3 chosen"]), "dim 6": float(r["p5, p6"][1]), "dim 5": float(10 + r["p5, p6"][0] / 2), "up/top": float(r["yu"][0] / r["yu"][2]),
            "charm/top": float(r["yu"][1] / r["yu"][2]), "y_t": float(r["yu"][2]), "top weight": float(r["top weight"]), "massless": low, "mu GeV": float(r["mu"] * aw.MS), "points": bk.points(r)}, r


def up_rank(d, p, v, k, kmax):
    """Rank of yu[:, :, top H_u] (4 Q x 3 u) and of its projection on the light Q, by number of vevs; generic vevs on a support."""
    n, i = d["n"], d["names"].index("yu")
    nv = (d["pos"] < n).sum(1)
    rng, out = np.random.default_rng(11), {}
    for name, on in (("support of the vacuum", v != 0), ("all fields", np.ones(n, bool))):
        rows = []
        for q in range(kmax + 1):
            rk = []
            for _ in range(3):
                x = np.where(on, rng.uniform(0.3, 1, n) * np.exp(2j * np.pi * rng.random(n)), 0)
                p.draw(rng)
                p.c = np.where((d["ten"] == i) & (nv > q), 0, p.c)
                t = p.tensors(x)
                y = t["yu"][:, :, d["cubic"][0]]
                lq = aw.bw.null(t["MQ"], 3)
                rk.append((int(np.linalg.matrix_rank(y, 1e-9)), int(np.linalg.matrix_rank(lq.T @ y, 1e-9)), int(np.linalg.matrix_rank(np.einsum("abc,ai->ibc", t["yu"], lq).reshape(3, -1), 1e-9))))
            rows.append({"vevs up to": q, "rank of the 4 x 3 block of the top H_u": max(z[0] for z in rk), "rank on the light Q": max(z[1] for z in rk), "rank with both H_u": max(z[2] for z in rk)})
        out[name] = rows
    here = []
    for q in range(kmax + 1):
        p.draw(np.random.default_rng(100))
        so.cut(p, d, k)
        p.c = np.where((d["ten"] == i) & (nv > q), 0, p.c)
        with np.errstate(all="ignore"):
            r = p.numbers(v)
        here.append({"vevs up to": q, "yu": [float(z) for z in r["yu"]]})
    out["at the vacuum"] = here
    return out


def ideal(p, r, tries=400, seed=5):
    """Least miss of the forces with all pair masses free in [1e3 GeV, 1 / sqrt(alpha')]; also with only octet and W3 free and with the masses of the vacuum."""
    f, rng = p.f, np.random.default_rng(seed)
    kinds = [(aw.TYPE[t], len(r[t])) for t in p.kinds]
    lo, hi = np.log(1e3), np.log(aw.MS)
    vec = 2 * f.shift("e", np.log(aw.MS * np.maximum(r["vector"], 1e-15))) if len(r["vector"]) else 0

    def miss(x):
        g, a = f.f0 + vec, 0
        for t, c in kinds:
            g = g - f.shift(t, x[a:a + c])
            a += c
        return float(np.abs(g).max(2).min())

    n = sum(c for _, c in kinds)
    x0 = np.concatenate([np.log(aw.MS * np.maximum(r[t], 1e-15)) for t in p.kinds]).clip(lo, hi)
    best = (miss(x0), x0)
    for _ in range(tries):
        x = rng.uniform(lo, hi, n) if rng.random() < 0.5 else (best[1] + rng.normal(size=n) * 2).clip(lo, hi)
        c = miss(x)
        for _ in range(3):
            for i in rng.permutation(n):
                for s in (3.0, -3.0, 1.0, -1.0, 0.3, -0.3):
                    y = x.copy()
                    y[i] = np.clip(y[i] + s, lo, hi)
                    cy = miss(y)
                    if cy < c - 1e-9:
                        x, c = y, cy
        if c < best[0]:
            best = (c, x)
        if best[0] < 0.05:
            break
    a, masses = 0, {}
    for t, c in kinds:
        masses[t] = [float(f"{z:.1e}") for z in np.exp(best[1][a:a + c])]
        a += c
    return {"with the masses of the vacuum": miss(x0), "all pair masses free": best[0], "masses that reach it, GeV": masses, "pairs by type": dict(kinds)}


def mediators(d, p, v, k):
    """Even triplets of the dimension-6 exchange at the vacuum."""
    _, r = measure(d, p, v, k)
    z = STORE["z"]
    g = lambda t: [float(f"{x:.1e}") for x in np.abs(z[t]).reshape(-1, z[t].shape[-1]).max(0)]  # noqa: E731
    mass = (np.asarray(z["S"]) * aw.MS).tolist()
    a, ap, b, bp = g("A"), g("Ap"), g("B"), g("Bp")
    scale = [m / np.sqrt(max(x * y, s * t, 1e-300)) for m, x, y, s, t in zip(mass, a, ap, b, bp, strict=True)]
    n, nv, on = d["n"], (d["pos"] < d["n"]).sum(1), v != 0
    alive = (np.append(on, True)[d["pos"]]).all(1)
    order = {t: int(nv[(d["ten"] == d["names"].index(t)) & alive].min(initial=99)) for t in ("A", "Ap", "B", "Bp")}
    # mass matrix of the even triplets by number of vevs: generic rank on the support, and the largest entry at the vacuum
    i, ph, rng, by = d["names"].index("Md"), d["phase"], np.random.default_rng(3), []
    ev, eb = np.array(d["cols"]["d"]) != ph["d"], np.array(d["rows"]["d"]) != ph["d"]
    for q in range(1, d["km"] + 1):
        p.draw(rng)
        p.c = np.where((d["ten"] == i) & (nv != q), 0, p.c)
        gen = p.tensors(np.where(on, rng.uniform(0.3, 1, n) * np.exp(2j * np.pi * rng.random(n)), 0))["Md"][np.ix_(eb, ev)]
        p.draw(np.random.default_rng(100))
        p.c = np.where((d["ten"] == i) & (nv != q), 0, p.c)
        at = p.tensors(v)["Md"][np.ix_(eb, ev)]
        by.append({"vevs": q, "generic rank of the terms with exactly this many vevs": int(np.linalg.matrix_rank(gen, 1e-9)), "largest entry at the vacuum, GeV": float(f"{np.abs(at).max() * aw.MS:.1e}")})
    return {"even triplets (rows, columns)": [int(eb.sum()), int(ev.sum())], "mass terms by number of vevs": by, "mass GeV": [float(f"{m:.1e}") for m in mass], "largest |A| (QQ D)": a, "largest |Ap| (u e D)": ap, "largest |B| (Q L Dbar)": b, "largest |Bp| (u d Dbar)": bp, "scale M / sqrt(couplings), GeV": [float(f"{s:.1e}") for s in scale],
            "least number of vevs of a term that is on": order, "n": n}


def flat(m, v, k):
    tz.newton(m, v, k, 0)
    r, j, lab, on = so.system(m, v, k)
    s, vt = np.linalg.svd(j)[1:]
    s = np.r_[s, np.zeros(len(vt) - len(s))]
    return vt[s < 1e-8 * s[0]], on


def step(m, v, k, rng, size):
    base, on = flat(m, v, k)
    if not len(base):
        return None
    dlt = base.T @ rng.normal(size=len(base))
    dlt = size * dlt / np.abs(dlt).max()
    n, x = len(on), v.copy()
    x[on] = x[on] * np.exp(dlt[:n] + 1j * dlt[n:])
    x, e, _, _ = so.lm(m, x, k, 80, seconds=15)
    if e > 1e-9 or np.abs(x).max() > 0.6 or (x != 0).sum() != (v != 0).sum() or np.linalg.matrix_rank(m.Q[np.abs(x) > aw.TINY], 1e-6) < m.Q.shape[1]:
        return None
    return x


def move(d, m, p, v, k, seconds):
    """Spread along the set of zeros and three greedy descents."""
    rng, t0 = np.random.default_rng(9), time.time()
    base, _ = flat(m, v, k)
    a, b = m.broken(v)
    out = {"real flat directions": len(base), "of them gauge": a, "moduli (complex)": (len(base) - a) / 2}
    if len(base) <= a:
        return out
    here, _ = measure(d, p, v, k)
    out["at the zero"] = here
    pts, x, tried = [here], v, 0
    while time.time() - t0 < seconds / 4:
        tried += 1
        y = step(m, x, k, rng, 10 ** rng.uniform(-1.5, -0.3))
        if y is not None:
            x = y
            pts.append(measure(d, p, x, k)[0])
    out["random walk"] = {"points": len(pts), "steps tried": tried, **{t: [float(f"{z:.2g}") for z in np.percentile([q[t] for q in pts], [0, 25, 50, 75, 100])] for t in ("forces", "dim 6", "up/top", "y_t", "top weight", "massless", "forces, octet and W3 chosen")}}
    ok = lambda q: q["y_t"] >= 0.4 and q["top weight"] >= 0.9 and q["massless"] <= here["massless"]  # noqa: E731
    goals = {"forces": lambda q: q["forces"], "dim 6": lambda q: q["dim 6"], "up/top": lambda q: -np.log10(max(q["up/top"], 1e-300))}
    for name, f in goals.items():
        x, c, n, acc = descend(d, m, p, v, k, f, ok, seconds / 4, rng, here)
        V = float((m.residual(np.r_[x.real, x.imag], k)[0] ** 2).sum())
        out["descent on " + name] = {"steps": n, "accepted": acc, "start": {t: here[t] for t in ("forces", "dim 6", "up/top")}, "end": c, "largest vev": float(np.abs(x).max()), "least vev": float(np.abs(x[x != 0]).min()), "V in double precision": V,
                                     "v": [[z.real, z.imag] for z in x.tolist()]}
        print("    descent on", name, {t: z for t, z in out["descent on " + name].items() if t != "v"}, flush=True)
    return out


def descend(d, m, p, v, k, f, ok, seconds, rng, here=None, show=False):
    """Projected-gradient descent of the goal f along the set of zeros of degree k: (point, its numbers, steps, accepted)."""
    x, c, t1, n, acc, fail = v, here or measure(d, p, v, k)[0], time.time(), 0, 0, 0
    while time.time() - t1 < seconds and fail < 4:
        n += 1
        base, on = flat(m, x, k)
        g = np.zeros(2 * len(on))
        for a, i in enumerate(on):                                       # slope of the goal with the modulus of each vev, by finite differences
            y = x.copy()
            y[i] *= np.exp(0.05)
            g[a] = (f(measure(d, p, y, k)[0]) - f(c)) / 0.05
        dlt = -(base.T @ (base @ g))
        done = False
        if np.abs(dlt).max() > 1e-12:
            for size in (0.5, 0.2, 0.07, 0.02):
                y = x.copy()
                e = size * dlt / np.abs(dlt).max()
                y[on] = y[on] * np.exp(e[: len(on)] + 1j * e[len(on):])
                y, e, _, _ = so.solve(m, y, k, 15)
                if e > 1e-9 or np.abs(y).max() > 0.6 or (y != 0).sum() != (x != 0).sum():
                    continue
                q = measure(d, p, y, k)[0]
                if ok(q) and f(q) < f(c) - 1e-6:
                    x, c, acc, done = y, q, acc + 1, True
                    break
        fail = 0 if done else fail + 1
        if not done:                                                     # a random step, to leave a point where the slope along the flat set is zero
            y = step(m, x, k, rng, 10 ** rng.uniform(-1.5, -0.5))
            if y is not None and ok(q := measure(d, p, y, k)[0]) and f(q) < f(c):
                x, c, acc = y, q, acc + 1
        if show:
            print("     ", n, acc, round(f(c), 3), {t: float(f"{c[t]:.3g}") for t in ("forces", "forces, octet and W3 chosen", "dim 5", "dim 6", "up/top", "charm/top", "mu GeV")}, c["points"], round(float(np.abs(x).max()), 3), flush=True)
    return x, c, n, acc


def joint(q):
    """One number for the failures together: forces above 0.5, the proton above its limits (dimension 5 at m_S = 1e10 GeV and dimension 6), up below 1e-6 of the top, charm above 0.03, mu above 1e10 GeV."""
    return (2 * max(0, q["forces"] - 0.5) + 0.5 * max(0, q["dim 6"]) + 0.7 * max(0, q["dim 5"] - 10) + max(0, -6 - np.log10(max(q["up/top"], 1e-300))) + 2 * max(0, np.log10(q["charm/top"] / 0.03))
            + 0.6 * max(0, np.log10(max(q["mu GeV"], 1e-300)) - 10))


def push(path, three, zeros, out, seconds=600, which="descent on up/top", vacua=None):
    """From the end of a descent stored by `all`: a longer descent on the failures together, then the certificate in 113-bit numbers and the twelve points (b565_degree9_solve.finish)."""
    q = json.loads(open(vacua or cn.tw.ru.DATA / "b565_top_rule_vacua.json", encoding="utf8").read())
    rows = {r["tag"]: r for r in map(json.loads, open(zeros, encoding="utf8")) if r.get("solved")}
    with open(out, "a", encoding="utf8") as h:
        for tag, one in json.loads(open(three, encoding="utf8").read()).items():
            r, k = rows[tag], rows[tag]["degree"]
            d, m, p = cn.setup(path, k, q[r["vacuum"]]["seed"], 1000 + r["draw"])
            v = np.array([complex(*z) for z in one["move"][which]["v"]])
            here = measure(d, p, v, k)[0]
            ok = lambda z, here=here: z["y_t"] >= 0.4 and z["top weight"] >= 0.9 and z["massless"] <= here["massless"]  # noqa: E731
            print(tag, "from the end of the", which, "joint cost", round(joint(here), 3), flush=True)
            x, c, n, acc = descend(d, m, p, v, k, joint, ok, float(seconds), np.random.default_rng(21), here, True)
            print("   steps", n, "accepted", acc, "joint cost", round(joint(c), 3), c, flush=True)
            so.finish_quad(d, m, p, x, k, tag + " | after the descents", h, {"vacuum": r["vacuum"], "draw": r["draw"], "start": r["start"], "kind": r["kind"], "route": "descent", "switched off": r.get("switched off"), "one draw of the masses": c})


def main(path, zeros, out, seconds=600, tag="", vacua=None, limit=9, only=""):
    res = {}
    rows = [r for r in map(json.loads, open(zeros, encoding="utf8")) if r.get("solved") and tag in r["tag"]][: int(limit)]
    q = json.loads(open(vacua or cn.tw.ru.DATA / "b565_top_rule_vacua.json", encoding="utf8").read())
    for r in rows:
        k, v = r["degree"], np.array([complex(*z) for z in r["v"]])
        seed = q[r["vacuum"]]["seed"]
        d, m, p = cn.setup(path, k, seed, 1000 + r["draw"])
        print(r["tag"], "degree", k, flush=True)
        here, num = measure(d, p, v, k)
        one = {"degree": k, "at the zero": here}
        if not only:
            one["up"] = up_rank(d, p, v, k, min(d["kc"], k - 3))
            print("   up", json.dumps(one["up"]), flush=True)
            _, num = measure(d, p, v, k)
            one["ideal forces"] = ideal(p, num)
            print("   ideal forces", one["ideal forces"], flush=True)
        one["mediators of dimension 6"] = mediators(d, p, v, k)
        print("   mediators", one["mediators of dimension 6"], flush=True)
        one["move"] = move(d, m, p, v, k, float(seconds))
        print("   move", json.dumps({t: z for t, z in one["move"].items() if not t.startswith("descent")}), flush=True)
        res[r["tag"]] = one
        with open(out, "w", encoding="utf8") as h:
            h.write(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    {"all": main, "push": push}[sys.argv[1]](*sys.argv[2:])
