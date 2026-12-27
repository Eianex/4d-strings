# ruff: noqa: E501
"""Sizes with unit coefficients: families, Q Q Q L, pair masses, and the forces with those masses (heuristic).

Every term of lowest order k gets a random complex coefficient (modulus log-uniform in 1/2..2) times v^k, one v for
all fields. Light states come from the full mass matrices. The light Higgs is imposed by hand: H_u = field 71 (the
one of the cubic top) has its mass row removed, H_d is the null vector left.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [SETS.json]   (sets of a2cubed-28 @ c548d863)
"""

import itertools
import json
import sys
from math import log, pi

import a2cubed_28_challenge_forces as fo
import a2cubed_28_challenge_rules as ru
import a2cubed_28_challenge_symmetries as sy
import e6_dot_three_forces as f
import numpy as np
from scipy.optimize import linear_sum_assignment, linprog

KMAX = 5
# running Yukawas near 1e16 GeV without supersymmetry thresholds, orders of magnitude (H_u and H_d with tan beta = 10)
SEEN = {"up": (3e-6, 1.4e-3, 0.5), "down": (6e-5, 1.2e-3, 6e-2), "lepton": (2e-5, 4e-3, 7e-2)}


def tables(sp, ids):
    fi, out = ru.Finder(sp, ids, 3), {}
    for op in ("Q u H", "Q d L", "L L e", "D d", "L H", "E e", "six", "W3", "Q Q Q L", "Q Q D"):
        legs = ru.rows(sp, op)
        o = np.full([len(x) for x in legs], 99)
        for t in itertools.product(*(range(len(x)) for x in legs)):
            if op == "Q Q Q L" and (t[0] == t[1] == t[2] or t[0] > t[1]):
                continue
            if op == "Q Q D" and t[0] > t[1]:
                continue
            k = fi.order([legs[a][i][1] for a, i in enumerate(t)], 4 if op == "Q Q Q L" else KMAX)
            if k:
                o[t] = k[0]
                if op == "Q Q Q L":
                    o[t[1], t[0], t[2], t[3]] = k[0]
                if op == "Q Q D":
                    o[t[1], t[0], t[2]] = k[0]
        out[op] = o
    return out


def best(o):
    """Least total order with every row paired, one by one (99 = impossible up to KMAX)."""
    i, j = linear_sum_assignment(o)
    return sorted(o[i, j].tolist())


def draw(rng, o, v):
    c = np.exp(rng.uniform(log(.5), log(2), o.shape)) * np.exp(2j * pi * rng.random(o.shape))
    return np.where(o < 99, c * v ** np.minimum(o, 20.0), 0)


def light(m):
    """(singular values, null vectors as rows) of a mass matrix heavy x all."""
    _, s, vh = np.linalg.svd(m)
    r = int((s > 1e-14).sum())
    return s, vh[r:].conj()


def sample(sp, tab, v, rng, hu, top):
    s = {k: draw(rng, o, v) for k, o in tab.items()}
    dm, dl = light(s["D d"])
    em, el = light(s["E e"])
    odd_l, odd_h = top["lepton L"], top["Hu class"]
    even_l = [i for i in range(12) if i not in odd_l]
    even_h = [i for i in range(9) if i not in odd_h]
    lm, ll = light(s["L H"].T[np.ix_(even_h, odd_l)])
    hm, hl = light(s["L H"].T[np.ix_([i for i in odd_h if i != hu], even_l)])
    if len(dl) != 3 or len(el) != 3 or len(ll) != 3 or len(hl) != 1:
        return None
    lep, hd = np.zeros((3, 12), complex), np.zeros(12, complex)
    lep[:, odd_l], hd[even_l] = ll, hl[0]
    up = s["Q u H"][:, :, hu]
    down = np.einsum("qdl,ad,l->qa", s["Q d L"], dl, hd)
    le = np.einsum("lme,al,m,be->ab", s["L L e"], lep, hd, el)
    q4 = np.einsum("ijkl,al->ijka", s["Q Q Q L"], lep)
    uu, _, _ = np.linalg.svd(up)
    q4 = np.einsum("ijka,ip,jq,kr->pqra", q4, uu, uu, uu)          # quark doublets in the basis of u, c, t (columns 2, 1, 0)
    first = np.abs(q4[1:, 1:, 1:]).max()                            # only u and c doublets
    inv = np.linalg.pinv(s["D d"], rcond=1e-12)                     # exchange of the heavy triplets, d x D
    ex = np.einsum("ijx,yx,kyl,al->ijka", s["Q Q D"], inv, s["Q d L"], lep)
    ex = np.abs(np.einsum("ijka,ip,jq,kr->pqra", ex, uu, uu, uu))
    uuc = max(ex[2, 2, 1].max(), ex[2, 1, 2].max(), ex[1, 2, 2].max())             # two of the first, one of the second
    ex = ex[1:, 1:, 1:].max()
    sv = {k: np.linalg.svd(m, compute_uv=False)[::-1] for k, m in (("up", up), ("down", down), ("lepton", le))}
    return sv, (first, ex, uuc), {"d": dm, "e": em, "L": np.r_[lm, hm], "six": np.abs(s["six"]).ravel(), "W3": np.abs(s["W3"]).ravel()}


def miss(masses, m_lo=3, m_hi=17):
    """Least miss of 1/alpha over x and m_S for given pair masses / M_s; (miss, x, log10 m_S)."""
    rows = {"d": (1, 0, 2 / 3), "e": (0, 0, 2), "L": (0, 1, 1), "six": (5, 0, 4 / 3), "W3": (0, 2, 0)}
    t = sum(np.array(rows[k]) * float(-np.log(np.maximum(np.minimum(m, 1), 1e-14)).sum()) / 2 / pi for k, m in masses.items())
    out = (99, 0, 0)
    for x in np.arange(3, 30, 0.25):
        m = f.ms(x)
        r = fo.target(x, m) - t
        hi, lo = log(m / 10**m_lo) / 2 / pi, max(log(m / 10**m_hi) / 2 / pi, 0)
        s = linprog([0, 1], np.block([[fo.SUSY[:, None], -np.ones((3, 1))], [-fo.SUSY[:, None], -np.ones((3, 1))]]),
                    np.r_[r, -r], bounds=[(lo, hi), (0, None)])
        if s.fun < out[0]:
            out = float(s.fun), float(x), (log(m) - 2 * pi * s.x[0]) / log(10)
    return out


def main(path=None):
    sp, gr, ph, t, par = sy.main()
    y = ph.y @ par[0] % 2
    sets = {"67 even": [int(t.s[i]) for i in par[1]]}
    if path:
        exp = json.loads((ru.DATA / "a2cubed_check_fields.json").read_text())["content 28"]["fields"]
        for name, z in json.loads(open(path).read())["sets"].items():
            ids, used = [], set()
            for v in z["vevs"]:
                a, b = map(int, v.split("."))
                x = exp[a]
                i = next(i for i in t.s if i not in used and (sp.q[i] == x["components"][b]).all()
                         and sp.n[i].tolist() == x["sector"] and sp.r[i].tolist() == [-r for r in x["6 r_B"][1:]])
                used.add(i)
                ids.append(int(i))
            sets[name] = ids
    legs = {o: ru.rows(sp, o) for o in ru.OPS}
    hu = next(i for i, (m, _) in enumerate(legs["Q u H"][2]) if m == 71)
    par_of = {m: int(y[next(iter(sp.fields[m]["comp"].values()))]) for m in range(len(sp.fields))}
    top = {"lepton L": [i for i, (m, _) in enumerate(legs["Q d L"][2]) if par_of[m] == 0],
           "Hu class": [i for i, (m, _) in enumerate(legs["Q u H"][2]) if par_of[m] == 1]}
    assert [m for m, _ in legs["L H"][1]] == [m for m, _ in legs["Q u H"][2]]
    out, rng = {}, np.random.default_rng(6740)
    for name, ids in sets.items():
        tab = tables(sp, ids)
        orders = {o: best(tab[o]) for o in ("D d", "E e", "six", "W3")}
        orders["Q Q Q L lowest"] = int(tab["Q Q Q L"].min())
        lo = tab["L H"].T
        el = [i for i in range(12) if i not in top["lepton L"]]
        eh = [i for i in range(9) if i not in top["Hu class"]]
        orders["L H lepton"] = best(lo[np.ix_(eh, top["lepton L"])])
        orders["L H Higgs, without H_u"] = best(lo[np.ix_([i for i in top["Hu class"] if i != hu], el)])
        orders["H_u mass"] = int(lo[hu].min())
        print("\n", name, len(ids), orders, "\n up orders", tab["Q u H"][:, :, hu].tolist())
        res = out[name] = {"fields": ids, "orders": orders, "up orders": tab["Q u H"][:, :, hu].tolist(), "v": {}}
        for v in (.1, .15, .2, .25, .3):
            s = [z for z in (sample(sp, tab, v, rng, hu, top) for _ in range(200)) if z]
            if not s:
                print(v, "a light state too many")
                continue
            med = {k: [float(f"{x:.1e}") for x in np.median([z[0][k] for z in s], 0)] for k in SEEN}
            q4 = np.quantile([z[1] for z in s], [.16, .5, .84], axis=0)
            pm = {k: float(np.median([-np.log10(np.maximum(z[2][k], 1e-14)).sum() for z in s])) for k in s[0][2]}
            ms = [miss(z[2]) for z in s[:25]]
            b = min(ms)
            res["v"][v] = {"Yukawas": med, "QQQL": q4.tolist(), "sum of -log10 M/M_s": pm,
                           "forces, median miss": float(np.median([z[0] for z in ms])), "best (miss, x, log10 m_S)": b}
            print(v, med, "QQQL 16/50/84 %", [f"{z:.0e}" for z in q4[:, 0]], "by triplets", [f"{z:.0e}" for z in q4[:, 1]], "the same, u u c", [f"{z:.0e}" for z in q4[:, 2]], "-log10", {k: round(z, 1) for k, z in pm.items()},
                  "forces miss", round(float(np.median([z[0] for z in ms])), 1), "best", [round(z, 2) for z in b], flush=True)
    ru.DATA.joinpath("a2cubed_28_challenge_sizes.json").write_text(json.dumps(out, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
