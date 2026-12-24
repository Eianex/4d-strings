# ruff: noqa: E501
"""Terms of W that matter for the proton in one vacuum of content 28 (a2cubed-28-qqql).

For each flavour entry: list of (row of vevs, exact modulus or 0) up to KM vevs. Tensors (D = even triplet, d = even
antitriplet, small letters without mark = parity-odd matter):
  M D d | A Q Q D (symmetric) | Ap u e D | B Q L d | Bp u d' d | F Q Q Q L and R u u d' e, direct
  mE E e | mL L+ L- (odd) | mH H_u H_d | yu Q u H_u | yd Q d' H_d | ye L e H_d | mo D' d' (odd pairs)
and `solutions`: vevs with F = D = 0 (vacuum_degree6_24of25) or random phases on
the D-flat point (parity_light_higgs_31) or on random D-flat points with all even fields on (even).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE VACUUM OUT.pkl DRAWS [KM] [KC] [RSYM.json]
KM: vevs in masses, KC: in couplings. S20, S19, W16: sets of a2cubed-28-rsym @ cc0ebfb7, moduli of the saved D-flat points
(RSYM.json = its data/a2cubed_28_rsym_vacua.json) with random phases.
"""

import json
import pickle
import sys
import time
from collections import Counter
from fractions import Fraction

import a2cubed_couplings as co
import a2cubed_orders as ao
import a2cubed_rules as ru
import a2cubed_solve as so
import a2cubed_vacua as av
import numpy as np
from scipy.optimize import linprog


def positions(e, names):
    """Positions in e.ids of identifiers "id.component" of a2cubed_check_fields.json."""
    exp = json.loads((ru.DATA / "a2cubed_check_fields.json").read_text())["content 28"]["fields"]
    out, m = [], e.m
    for z in names:
        a, b = map(int, z.split("."))
        x = exp[a]
        i = [k for k, j in enumerate(e.ids) if k not in out and tuple(m.f[j].charge) == tuple(x["components"][b])
             and list(m.f[j].n) == x["sector"] and [abs(int(r)) for r in m.f[j].r] == [abs(r) for r in x["6 r_B"][1:]]]
        assert i, z
        out.append(i[0])
    return out


def align(m, ref, other):
    """`other` in the multiplet order of `ref`: the difference of charges is one fixed root."""
    d = m.q[other][:, None] - m.q[ref][None]
    root = Counter(map(tuple, d.reshape(-1, d.shape[-1]).tolist())).most_common(1)[0]
    assert root[1] >= len(ref), root[1]
    out = []
    for j in range(len(ref)):
        k = [other[i] for i in np.nonzero((d[:, j] == np.array(root[0])).all(1))[0]
             if m.f[other[i]].n == m.f[ref[j]].n and tuple(m.f[other[i]].r) == tuple(m.f[ref[j]].r) and other[i] not in out]
        assert k
        out.append(k[0])
    return out


def flat_point(a, b, rng):
    """|v|^2 (units 1 / 48 pi^2) with D = 0, every field on: mean of 60 random corners of least total size times 1.3."""
    n, out = a.shape[1], []
    low = linprog(np.ones(n), A_eq=a, b_eq=b, bounds=(0, None), method="highs").fun
    for _ in range(60):
        r = linprog(rng.normal(size=n), A_ub=np.ones((1, n)), b_ub=[1.3 * low], A_eq=a, b_eq=b, bounds=(0, None), method="highs")
        out.append(r.x)
    return np.maximum(np.mean(out, 0), 0)


def terms(e, mo, legs, km, sym=None):
    odd, f, out = co.Odd(e.m.fl), e.m.f, {}
    for idx in np.ndindex(*(len(x) for x in legs)):
        if sym and not sym(idx):
            continue
        ex = [x[i] for x, i in zip(legs, idx, strict=True)]
        r = []
        for k in range(max(0, 3 - len(ex)), km + 1):
            for t in mo.find(ex, k).tolist():
                if mo.present(ex, t):
                    size = odd.coefficient([co.part(f[z]) for z in (*ex, *mo.ids[t])]) if k + len(ex) == 3 else 0.0
                    r.append((t, float(size)))
        if r:
            out[idx] = r
    return {"shape": tuple(len(x) for x in legs), "terms": out}


def main(name, path, draws=200, km=7, kc=6, rsym=None):
    t0, km, kc = time.time(), int(km), int(kc)
    e = av.Parity(6, 1)
    m, g, t = e.m, e.m.sets(), e.m.t
    if name.startswith("vacuum"):
        z = json.loads((ru.DATA / "a2cubed_28_sets.json").read_text())["sets"][name]["vevs"]
        on = [1, 4, 6, 8, 10, 12, 13, 15, 16, 17, 18, 24, 27, 28, 29, 31, 32, 33, 35, 44, 45, 52, 55, 57, 59, 60, 62, 63, 65]
        assert len(z) == len(on)
    elif rsym:
        with open(rsym) as fh:
            z = json.load(fh)[name]
        on = z["A"]
        points = [48 * np.pi**2 * (np.array(y["v"]) ** 2).sum(1) for y in z["draws"]]
    elif name == "even":                          # all even neutral fields, one member of each hidden doublet; F is not zero
        a, b = m.x.system(e.ids)
        off = {e.ids.index(j) for _, j in m.x.clash}
        on = [i for i in range(len(e.ids)) if i not in off]
        points = [flat_point(a[:, on], b, np.random.default_rng(k)) for k in range(int(draws))]
    else:
        z = json.loads((ru.DATA / "a2cubed_flat_sets.json").read_text())["sets"][name]["|v|^2"]
        on = positions(e, z)
        size = np.array([float(Fraction(x)) for x in z.values()])
        q = m.q[[e.ids[i] for i in on]].astype(float)
        miss = np.abs(size @ q + m.q.sum(0)).max() / np.abs(m.q.sum(0)).max()
        print("D terms of the stored point, relative", miss)
        assert miss < 1e-9
        on, size = [on[i] for i in np.argsort(on)], size[np.argsort(on)]
    mo = ao.Monomials(m, (km + 1) // 2, [e.ids[i] for i in on])
    x = e.x
    qa, qb = align(m, g["Q"], t[1, -1, 1, 1]), align(m, g["Q"], t[-1, 0, -1, 1])
    u1, u2 = align(m, g["u"], g["u1"]), align(m, g["u"], g["u2"])
    big = [i for i in g["D"] if (x[i] + x[qa[0]] + x[qb[0]]) % 2 == 0]
    small = [j for j in g["d"] if (x[j] + x[big[0]]) % 2 == 0]
    dl, dh = [j for j in g["d"] if j not in small], [i for i in g["D"] if i not in big]
    d2 = align(m, dl, [j for j in g["d2"] if (x[j] + x[small[0]] + x[u1[0]]) % 2 == 0])
    lm, hd = [i for j, i in enumerate(g["L-"]) if j not in e.hd], [g["L-"][j] for j in e.hd]
    lp, hp = [i for j, i in enumerate(g["L+"]) if j not in e.hd], [g["L+"][j] for j in e.hd]
    hu, hum = [g["Hu+"][i] for i in e.hu], [g["Hu-"][i] for i in e.hu]
    lu = [y for i, y in enumerate(g["Hu+"]) if i not in e.hu]
    assert len(hp) == len(hd)
    print("vevs", len(on), "even triplets", len(big), len(small), "d'", len(dl), "D'", len(dh), "L", len(lm), "H", len(hu), len(hd))
    s2 = lambda i: i[0] <= i[1]  # noqa: E731
    k3 = min(km, kc)
    legs = {"M": ([big, small], km), "A": ([qa, qb, big], k3, s2), "Ap": ([g["u"], g["e"], big], k3),
            "B": ([g["Q"], lm, small], k3), "Bp": ([u1, d2, small], k3), "F": ([qa, qb, g["Q"], lm], 4, s2),
            "R": ([u1, u2, dl, g["e"]], 4), "mE": ([g["E"], g["e"]], km), "mL": ([lu, lm], km), "mH": ([hu, hd], km),
            "mo": ([dh, dl], km), "yu": ([g["Q"], g["u"], hum], k3), "yd": ([g["Q"], dl, hd], k3), "ye": ([lp, g["e"], hd], k3)}
    if name == "even":                            # the H_u of the cubic top is kept light by hand
        legs["mH"] = ([hu, hd], km, lambda i: hum[i[0]] != 121)
    out = {"name": name, "on": on, "tensors": {}, "ids": {"D": big, "d": small, "Q": g["Q"], "u": g["u"], "e": g["e"], "L": lm}}
    for k, a in legs.items():
        r = out["tensors"][k] = terms(e, mo, *a)
        low = {i: min(len(y) for y, _ in v) for i, v in r["terms"].items()}
        print(k, r["shape"], "entries by lowest number of vevs", dict(sorted(Counter(low.values()).items())), "terms",
              sum(len(v) for v in r["terms"].values()), round(time.time() - t0), "s", flush=True)
    rng, sol = np.random.default_rng(7030), []
    if name.startswith("vacuum"):
        vac = so.Vacuum(e, on, 6)
        while len(sol) < int(draws):
            v, size, _, _ = vac.solve(rng, 10)
            if size < 1e-6:
                sol.append(v[on])
        print("solved", len(sol), round(time.time() - t0), "s")
    elif rsym or name == "even":
        points = points if name == "even" else [points[k % len(points)] for k in range(int(draws))]
        sol = [np.sqrt(p / 48) / np.pi * np.exp(2j * np.pi * rng.random(len(on))) for p in points]
    else:
        for _ in range(int(draws)):
            sol.append(np.sqrt(size / 48) / np.pi * np.exp(2j * np.pi * rng.random(len(on))))
    out["vevs"] = np.array(sol)
    print("largest |v|: median", np.median(np.abs(out["vevs"]).max(1)))
    with open(path, "wb") as fh:
        pickle.dump(out, fh)


if __name__ == "__main__":
    main(*sys.argv[1:])
