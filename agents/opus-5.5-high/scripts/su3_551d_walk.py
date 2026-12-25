# ruff: noqa: E501
"""Walk along F = D = 0 of a content with a hidden SU(3) kept, and W_0 and the dilaton there (task 551d-su3, steps 2 and 3).

Everything is b565_walk.py restricted to the fields neutral under the hidden SU(3) (vevs and N), plus the 7 x 7 mass matrix of the SU(3) triplets (tensor M3).
F = 0 for all even SU(3)-neutral fields; the F and D equations of the triplets hold at triplets = 0. Units 1/sqrt(alpha').
W_0 = sum of all terms at the vevs, in M_P^3 (canonical fields, coefficients of order one, U = 1/sqrt(alpha') = 1.36e18 GeV), error sqrt(V) |v|max; P = |det M3|^(1/3) of the vacuum.
Dilaton: hidden_condense_min.py, one condensate SU(3) level 1; x solves W_0 / P = single(x); no x if |W_0| / P is out of reach.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE table CLASSES.json CLASS OUT.pkl [KW KM KC KD KN]
     ... python FILE scan TABLE.pkl OUT.json SEEDS(a-b) SECONDS K [SETS.jsonl]        solved vacua of many draws of W, before any walk
     ... python FILE walk TABLE.pkl OUT.json SEED SECONDS K TOP [SETS.jsonl] [SCAN SECONDS]     b565_walk.walk with the triplets of SU(3) in the cost, then terms up to degree TOP
"""

import json
import sys
from math import pi
from pathlib import Path

import a2cubed_28_joint_walk as wk
import a2cubed_alist_walk as aw
import a2cubed_b8_walk as bw
import b565_walk as bz
import hidden_condense_min as hm
import numpy as np
import su3_551d_classes as cl
from scipy.optimize import brentq

U3 = (1.36e18 / hm.MP) ** 3


def single(c):
    s, _ = cl.su3(c)
    lab = cl.labels(c, s)
    return lambda k: not lab[c.neutral[k]].any()


def more(km):
    def add(c, x, fill):
        s, _ = cl.su3(c)
        lab = cl.labels(c, s)
        up, dn = ([(k, i) for k, i in c.neutral.items() if tuple(lab[i]) == t] for t in ((1, 0), (-1, 0)))
        assert len(up) == len(dn)
        fill("T3", (up, dn), 1, km)                                      # not called M..: b565_walk reads the M tensors as visible pairs
    return add


def table(source, cls, out, kw=8, km=6, kc=4, kd=3, kn=4):
    bz.W10 = max(10, int(kw))
    bz.table(source, cls, out, kw, km, kc, kd, kn, single, more(int(km)))



class Phys(bz.Phys):
    def numbers(self, v, full=False):
        out = super().numbers(v, full)
        i = self.d["names"].index("T3")
        k = self.d["ten"] == i
        w = self.c1(v)[k]
        m = (np.bincount(self.d["ent"][k], w.real, 49) + 1j * np.bincount(self.d["ent"][k], w.imag, 49)).reshape(7, 7)
        out["T3"] = np.sort(np.linalg.svd(m, compute_uv=False))
        out["P"] = float(np.exp(np.log(np.maximum(out["T3"], 1e-30)).sum() / 3))
        return out


def judge(r, plain=bz.judge):
    c = plain(r)
    c["triplets of SU(3)"] = 0.5 * sum(min(max(0, -11 - float(np.log10(x + 1e-30))), 8) for x in r["T3"])
    return c


def setup(path, k):
    bz.Phys, bz.judge = Phys, judge
    return bz.setup(path, k)


def w0(m, v, k=None):
    """W at the vevs by degree, and the degree at which the terms made of them lose a common weight."""
    k = k or m.k
    d = np.asarray(m.x).sum(1)
    t = m.c * np.append(v, 1)[m.pad(np.asarray(m.x))].prod(1) * (d <= k)
    V = float((m.residual(wk.real(v), k)[0] ** 2).sum())
    x, on = np.asarray(m.x), np.abs(v) > 1e-9
    made = (x[:, ~on].sum(1) == 0) & (d <= k)
    lost = None
    for j in range(3, k + 1):
        s = x[made & (d <= j)][:, on].astype(float)
        if len(s):
            w = np.linalg.lstsq(s, np.ones(len(s)), rcond=None)[0]
            if np.abs(s @ w - 1).max() > 1e-8:
                lost = j
                break
    return {"|W| (string units)": float(abs(t.sum())), "error": float(np.sqrt(V) * np.abs(v).max()), "V": V, "largest term": float(np.abs(t).max(initial=0)), "by degree": {int(j): float(abs(t[d == j].sum())) for j in np.unique(d) if j <= k},
            "terms made of the vevs": int(made.sum()), "common weight lost at degree": lost}


def dilaton(w, p):
    """Minimum of S for |W_0| (string units) and P: x = 1/alpha of the string, m_3/2, or why not."""
    r = w * U3 / max(p, 1e-300)
    f = lambda x: np.log(abs(hm.single(x, 1, 3)[0]) / r)  # noqa: E731
    if r <= 0 or f(0.3) < 0 or f(400) > 0:
        return {"W0 / P": r, "x": None}
    x = brentq(f, 0.3, 400)
    return {"W0 / P": r, "x": float(x), "m_3/2 (GeV)": float(hm.single(x, 1, 3)[1] * p)}


def look(p, m, v, seeds=range(100, 105)):
    """W_0 of the vacuum and medians over draws of the masses."""
    w, rows = w0(m, v), []
    for s in seeds:
        p.draw(np.random.default_rng(s))
        rows.append(p.numbers(v))
    med = lambda f: float(np.median([f(r) for r in rows]))  # noqa: E731
    P = med(lambda r: r["P"])
    low = {k: int(np.median([(np.array(r[k]) < 1e-12).sum() for r in rows])) for k in (*p.kinds, "T3")}
    a, b = m.broken(np.where(np.abs(v) > aw.TINY, v, 0))
    return {"W": w, "P": P, "S": dilaton(w["|W| (string units)"], P) if w["|W| (string units)"] > 100 * w["error"] else None, "massless": {k: z for k, z in low.items() if z}, "mu (GeV)": med(lambda r: r["mu"]) * aw.MS, "top weight": med(lambda r: r["top weight"]), "yu": [med(lambda r, i=i: r["yu"][i]) for i in (0, 1, 2)],
            "yd": [med(lambda r, i=i: r["yd"][i]) for i in (0, 1, 2)], "ye": [med(lambda r, i=i: r["ye"][i]) for i in (0, 1, 2)], "forces": med(lambda r: float(np.min(r["forces"]))), "T3": [med(lambda r, i=i: r["T3"][i]) for i in range(7)],
            "generators broken": [a, b], "largest vev": float(np.abs(v).max()), "vevs on": int((np.abs(v) > 1e-9).sum())}


def supports(path, cls):
    out = []
    if path:
        for r in map(json.loads, open(path, encoding="utf8")):
            if r["class"] == cls and "|v|^2" in r:
                out.append((r["on"], np.array(r["|v|^2"]), 6))
    return out


def scan(path, out, seeds, seconds, k, sets=""):
    d, m, p = setup(path, int(k))
    a, b = map(int, seeds.split("-"))
    f = Path(out)
    for seed in range(a, b + 1):
        m.draw(np.random.default_rng(seed))
        rng = np.random.default_rng(seed + 10**6)
        vac, stat = bz.scan(m, p, rng, float(seconds), supports(sets, d["line"]))
        rec = []
        for _, v, _ in vac:
            z = look(p, m, v)
            rec.append(z | {"v": [[float(x.real), float(x.imag)] for x in v]})
        old = json.loads(f.read_text()) if f.exists() else {}
        old[f"class {d['line']}, seed {seed}, degree {m.k}"] = {"scan": stat, "vacua": rec}
        f.write_text(json.dumps(old, separators=(",", ":"), default=float) + "\n")
        for z in rec[:4]:
            print("   ", seed, "W", f"{z['W']['|W| (string units)']:.1e} +- {z['W']['error']:.0e}", "lost", z["W"]["common weight lost at degree"], "P", f"{z['P']:.1e}", "S", z["S"], "massless", z["massless"], "mu", f"{z['mu (GeV)']:.0e}", "top", round(z["top weight"], 2), f"{z['yu'][2]:.1e}", "on", z["vevs on"], "gen", z["generators broken"], flush=True)



def line(z):
    s = z["S"]
    return " ".join([f"cost {z['cost']:.1f}" if "cost" in z else "", f"W {z['W']['|W| (string units)']:.1e} +- {z['W']['error']:.0e}", "lost", str(z["W"]["common weight lost at degree"]), f"P {z['P']:.1e}", f"x {s['x']:.1f} m32 {s['m_3/2 (GeV)']:.1e}" if s and s["x"] else f"no minimum {s}", "massless",
                     str(z["massless"]), f"mu {z['mu (GeV)']:.0e} topw {z['top weight']:.2f}", *(f"{k} " + "/".join(f"{x:.0e}" for x in z[k][::-1]) for k in ("yu", "yd", "ye")), f"forces {z['forces']:.1f} on {z['vevs on']} gen {z['generators broken']} vmax {z['largest vev']:.2f}"])


def lift(m, p, v, top, show=True):
    """The same vacuum with the terms of degree m.k + 1 ... top added one degree at a time."""
    out, k0 = [], m.k
    for j in range(k0 + 1, top + 1):
        m.k = j
        try:
            x, V = wk.project(m, v, j, 80, wk.CUT / 100)
            if V > 1e-30:
                x = m.solve(v, j, None, 300)[0]
                x, V = wk.project(m, x, j, 80, wk.CUT / 100)
        except np.linalg.LinAlgError:
            V = 1.0
        if V > 1e-30 or np.abs(x).max() > 0.6:
            out.append({"degree": j, "V": V, "lost": True})
            if show:
                print("      degree", j, "lost, V", V, flush=True)
            break
        z = look(p, m, x) | {"degree": j, "largest shift": float(np.abs(np.abs(x) - np.abs(v)).max()), "v": [[float(a.real), float(a.imag)] for a in x]}
        out.append(z)
        if show:
            print("      degree", j, "shift", f"{z['largest shift']:.1e}", line(z), flush=True)
        v = x
    m.k = k0
    return out


def walk(path, out, seed, seconds, k, top, sets="", first=60):
    """One draw of W: scan, walk at degree K, then the terms up to degree TOP."""
    d, m, p = setup(path, int(k))
    seconds, f = float(seconds), Path(out)
    m.draw(np.random.default_rng(int(seed)))                             # the draw goes degree by degree: the same low coefficients for any K
    rng = np.random.default_rng(int(seed) + 10**6)
    vac, stat = bz.scan(m, p, rng, float(first), supports(sets, d["line"]))
    if not vac:
        return
    ends = [aw.walk(m, p, z[1], seconds / 8, rng, show=False) for z in vac[:4]]
    ends.sort(key=lambda z: z[0])
    c, v, _ = aw.walk(m, p, ends[0][1], seconds / 2, rng, show=False)
    big, res = aw.Pot(d, int(top)), []
    big.draw(np.random.default_rng(int(seed)))
    assert (np.abs(big.f(v, m.k)[0] - m.f(v, m.k)[0])).max() < 1e-12
    big.k = m.k
    for cost, x in [(c, v), *((e[0], e[1]) for e in ends[1:3])]:
        z = look(p, m, x) | {"cost": cost, "degree": m.k, "v": [[float(a.real), float(a.imag)] for a in x]}
        print("  class", d["line"], "seed", seed, "degree", m.k, line(z), flush=True)
        z["higher"] = lift(big, p, x, int(top))
        res.append(z)
    old = json.loads(f.read_text()) if f.exists() else {}
    old[f"class {d['line']}, seed {seed}, degree {k}"] = {"scan": stat, "vacua": res}
    f.write_text(json.dumps(old, separators=(",", ":"), default=float) + "\n")


if __name__ == "__main__":
    {"table": table, "scan": scan, "walk": walk}[sys.argv[1]](*sys.argv[2:])
    _ = pi, bw
