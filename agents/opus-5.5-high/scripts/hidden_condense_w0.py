# ruff: noqa: E501
"""<W> at the stored F = D = 0 vacua of content 28 (a2cubed-28-tuned) and B565D9970A05 (b565-walk) (task hidden-condense, point 5).

The coefficients are drawn again from the stored seeds; V < 1e-28 at the stored vevs shows that they are the same ones. W = sum of all terms up to the degree of the vacuum,
in units of alpha'^(-3/2) (canonical fields, coefficients of order one). m_3/2 = e^(K/2) |W| / M_P^2 = |W| U^3 / M_P^2 / sqrt(2 Re S), U = 1.36e18 GeV, x = 10.
`cancel`: |W| over the sum of the moduli of its terms. Error of <W> from V: about sqrt(V) |v|.
Run: python FILE 28 CACHE.pkl tuned28.json OUT.json [DEGREE]     python FILE b565 TABLE.pkl b565_vacua.json CLASS OUT.json
     python FILE next TABLE.pkl b565_vacua.json CLASS OUT.json      (table with a larger degree: does a weight with W = 1 exist on the vevs, and size of the first terms beyond it)
"""

import json
import sys
from math import pi, sqrt
from pathlib import Path

import numpy as np

U, MP, X = 1.36e18, 2.435e18, 10.0


def value(m, v, k):
    t = m.c * (np.append(v, 1)[m.pad(np.asarray(m.x))].prod(1)) * (m.x.sum(1) <= k)
    d = np.asarray(m.x).sum(1)
    by = {int(j): float(abs(t[d == j].sum())) for j in np.unique(d) if j <= k}
    w = abs(t.sum())
    return {"|W|": float(w), "cancel": float(w / max(np.abs(t).sum(), 1e-300)), "by degree": by, "m_3/2 (GeV)": float(w * U**3 / MP**2 / sqrt(2 * X / 4 / pi)), "largest term": float(np.abs(t).max())}


def save(out, res):
    p = Path(out)
    old = json.loads(p.read_text()) if p.exists() else {}
    p.write_text(json.dumps(old | res, indent=0) + "\n")


def c28(cache, src, out, only="8"):
    import a2cubed_28_joint_walk as wk
    import a2cubed_28_tuned as tu

    if not Path(cache).exists():
        tu.cache(cache, max(map(int, only.split(","))))
    m, res = tu.Light(cache), {}
    for name, r in json.loads(Path(src).read_text()).items():
        for z in r["vacua"]:
            k = z["degree"]
            if str(k) not in only.split(","):
                continue
            m.draw(np.random.default_rng(r["seed"]))
            v = np.array([complex(*a) for a in z["v"]])
            V = float((m.residual(wk.real(v), k)[0] ** 2).sum())
            res[f"28 {name} degree {k}"] = {"V": V, **value(m, v, k), "vevs on, terms, weight with W = 1": weight(m, v, k), "largest vev": z["largest vev"], "median vev": z["median vev"]}
            print(name, k, {a: b if isinstance(b, (dict, tuple)) else float(f"{b:.2g}") for a, b in res[f"28 {name} degree {k}"].items() if a != "by degree"}, flush=True)
    save(out, res)


def b565(table, src, cls, out):
    import pickle

    import a2cubed_28_joint_walk as wk
    import a2cubed_alist_walk as aw

    with open(table, "rb") as h:
        d = pickle.load(h)
    res = {}
    for name, r in json.loads(Path(src).read_text()).items():
        if f"class {cls}," not in name:
            continue
        k = r["degree of W"]
        m = aw.Pot(d, k)
        m.draw(np.random.default_rng(r["seed"]))
        v = np.array([complex(*a) for a in r["v"]])
        V = float((m.residual(wk.real(v), k)[0] ** 2).sum())
        res[name] = {"V": V, **value(m, v, k), "vevs on, terms, weight with W = 1": weight(m, v, k), "largest vev": r["largest vev"], "median vev": r["median vev"]}
        print(name, res[name], flush=True)
    save(out, res)


def weight(m, v, k, cut=1e-9):
    """(vevs on, terms made of them up to degree k, is there a weight that gives 1 to all of them?)."""
    x = np.asarray(m.x)
    on = np.flatnonzero(np.abs(v) > cut)
    off = np.setdiff1d(np.arange(x.shape[1]), on)
    s = x[(x.sum(1) <= k) & (x[:, off].sum(1) == 0)][:, on].astype(float)
    if not len(s):
        return len(on), 0, True
    w = np.linalg.lstsq(s, np.ones(len(s)), rcond=None)[0]
    return len(on), len(s), bool(np.abs(s @ w - 1).max() < 1e-8)


def beyond(table, src, cls, out):
    """With a weight up to degree 8 and F = 0, W changes at first order only by the new terms: |W_d| at the old vevs, median of 20 draws."""
    import pickle

    import a2cubed_alist_walk as aw

    with open(table, "rb") as h:
        d = pickle.load(h)
    res = {}
    for name, r in json.loads(Path(src).read_text()).items():
        if f"class {cls}," not in name:
            continue
        v = np.array([complex(*a) for a in r["v"]])
        e = {"vevs on": int((np.abs(v) > 1e-9).sum()), "degrees": {}}
        for k in range(8, 13):
            m = aw.Pot(d, k)
            m.draw(np.random.default_rng(1000))
            if k > 8 and int(np.asarray(m.x).sum(1).max()) < k:
                break
            z = []
            for s in range(20):
                m.draw(np.random.default_rng(1000 + s))
                t = m.c * (np.append(v, 1)[m.pad(np.asarray(m.x))].prod(1)) * (m.x.sum(1) == k)
                z.append(abs(t.sum()))
            w = float(np.median(z))
            e["degrees"][k] = {"terms": weight(m, v, k)[1], "weight with W = 1": weight(m, v, k)[2], "|W_k| median": w, "m_3/2 (GeV)": w * U**3 / MP**2 / sqrt(2 * X / 4 / pi)}
        res["next: " + name] = e
        print(name, e, flush=True)
    save(out, res)


if __name__ == "__main__":
    {"28": c28, "b565": b565, "next": beyond}[sys.argv[1]](*sys.argv[2:])
