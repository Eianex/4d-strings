# ruff: noqa: E501
r"""The rest of the light spectrum of M15 = 3D9BBDB6B447 at the stored zeros (task m15-physics).

group     labels of all massless states modulo the vevs: the whole unbroken symmetry of the couplings (whole numbers)
F         the class-t neutral fields: every one is an equation F = 0; least degree of its first allowed term with the vevs of the set, and size of the largest one
nu        N = neutral fields of class theta: Majorana masses N N from W, Yukawas L N H_u, and the light neutrino masses by the seesaw with the direct term L L H_u H_u (50 digits)
hidden    each hidden simple group kept whole: characters of the pattern {Q} whose class-0 singlets still solve D = 0 in the charges and break everything else; matter of that group left without mass by classes
Sizes: orders of magnitude, coefficients 1/2 to 2 with drawn phases, component by component (Clebsch-Gordan relations of the broken hidden groups not imposed).
Run: python FILE LABELS.pkl CACHE.jsonl HIDDEN.jsonl OUT.json DRAWS
"""

import json
import sys

import mpmath as mp
import numpy as np
import sympy as sy
from generic_count_lib import hnf, inside
from m15_physics_sizes import Point, points
from sympy.matrices.normalforms import smith_normal_form


def coord(v, base):
    v, out = [int(x) for x in v], []
    for c, p in base:
        assert v[c] % p[c] == 0
        out.append(v[c] // p[c])
        v = [a - out[-1] * x for a, x in zip(v, p, strict=True)]
    assert not any(v)
    return out


def group(m, on):
    """(free rank, orders of the finite part) of the labels modulo the vevs."""
    base = hnf([*m.x.tolist(), m.t.tolist(), *m.mods])
    s = smith_normal_form(sy.Matrix([coord(p, base) for _, p in m.lattice(on)]), domain=sy.ZZ)
    d = [abs(int(s[i, i])) for i in range(min(s.shape))]
    return len(base) - sum(z != 0 for z in d), [z for z in d if z > 1]


def neutral(p):
    """Neutral fields by class: 0, 2 (that of W), 1."""
    out = {}
    for v in p.st["1"].values():
        x = p.m.x[v[0]]
        out[0 if inside(p.b, x) else 2 if inside(p.b, p.m.t - x) else 1] = v
    return out


def neutrinos(p, n, draws, big):
    rows = []
    for s in range(draws):
        rng = np.random.default_rng(s)

        def num(v, rng=rng):
            return 0 if v is None else np.exp(v[0]) * rng.uniform(0.5, 2) * np.exp(2j * np.pi * rng.random())
        a = np.zeros((len(n), len(n)), complex)
        for i, j in enumerate(n):
            for k in range(i, len(n)):
                a[i, k] = a[k, i] = num(p.size([j, n[k]]))
        hu, nl = p.light("Hu", rng)[:, 0], p.light("L", rng)
        y = np.array([[sum(num(p.size([i, j, h])) * c for h, c in zip(p.g["Hu"], hu, strict=True)) for j in n] for i in p.g["L"]])
        w = np.array([[sum(num(p.size([i, j, h, h])) * c * c for h, c in zip(p.g["Hu"], hu, strict=True)) if i <= j else 0 for j in p.g["L"]] for i in p.g["L"]])
        y, w = nl.T @ y, nl.T @ ((w + w.T) / 2) @ nl
        with mp.workdps(50):
            A = mp.matrix(a.tolist())
            sv = sorted(float(z) for z in mp.svd_c(A, compute_uv=False))
            k = np.array([[complex(z) for z in r] for r in ((mp.matrix(y.tolist()) * mp.inverse(A)) * mp.matrix(y.T.tolist())).tolist()])
        rows.append({"lightest N, GeV": [float(f"{z * big:.1e}") for z in sv[:8]], "seesaw, eV": [float(f"{z:.1e}") for z in np.linalg.svd(k, compute_uv=False) * 174**2 / big * 1e9], "direct term, eV": [float(f"{z:.1e}") for z in np.linalg.svd(w, compute_uv=False) * 174**2 / big * 1e9]})
        print("   ", rows[-1], flush=True)
    return rows


def hidden(cache, kept, m):
    from relations3_order9 import Content, flat

    r = next(x for x in map(json.loads, open(cache)) if x["key"] == m.d["key"])
    c, comp, mult, out = Content(r), [tuple(z) for z in r["comp"]], m.d["mult"], []
    h = next(x for x in map(json.loads, open(kept)) if x["key"] == m.d["key"])
    full = int(np.linalg.matrix_rank(c.q[c.neu].astype(float)))
    for k, f in enumerate(m.d["factors"]):
        rank, dim = len(f["simple"]), {i: len(f["irreps"][mult[i]["hid"][k]][0]) for i in {a for a, _ in comp}}
        single = [j for j in c.neu if dim[comp[j][0]] == 1]
        index = sum(1 for j in range(len(comp)) if dim[comp[j][0]] > 1)      # components over the dimension: fields (all are fundamentals)
        sizes = {d for d in dim.values()}
        n = index
        mult_sm = {"Q": 6, "Qb": 6, "u": 3, "ub": 3, "d": 3, "db": 3, "L": 2, "H": 2}
        n = sum(mult_sm.get(m.type[j], 1) for j in range(len(comp)) if dim[comp[j][0]] > 1) / max(sizes)
        ok = 0
        rows = [x for x in h["kept"] if x["from K"] == {"Q": 1}]
        for x in rows:
            on = [j for j in x["zero"] if j in single]
            z = flat(c, on) if on else None
            ok += bool(z) and int(np.linalg.matrix_rank(c.q[z[0]].astype(float))) == full - rank
        N = rank + 1
        out.append({"group": f"SU({N})", "level": f["level"], "fundamentals and conjugates, massless spectrum": n, "b (3 N - matter)": 3 * N - n / 2, "b without matter": 3 * N, "characters of {Q}": len(rows), "of them, group kept whole with D = 0 and the rest broken": ok})
        print(out[-1], flush=True)
    return out


def main(labels, cache, kept, out, draws):
    res = {"key": "3D9BBDB6B447", "points": []}
    for i, (name, on, logs, x, _) in enumerate(points()):
        p = Point(labels, on, logs)
        m, cl = p.m, neutral(p)
        if not i:
            res["unbroken symmetry: free rank, finite part"] = group(m, p.on)
            res["charges broken by the vevs, of all neutral fields"] = [int(np.linalg.matrix_rank(m.gauge[v].astype(float))) for v in (p.on, m.one)]
            res["neutral fields of class 0, theta, t"] = [len(cl[k]) for k in (0, 1, 2)]
            print({k: v for k, v in res.items() if k != "points"})
            res["hidden groups"] = hidden(cache, kept, m)
        f = sorted((v[1] - 1, m.c.name[j], float(f"{np.exp(v[0]):.1e}")) for j in cl[2] if (v := p.size([j])))
        o = {"point": name, "F equations: degree of the first term, field, size of the largest term": f, "largest size beyond degree 12": max(s for k, _, s in f if k > 12)}
        print(name, [k for k, *_ in f], o["largest size beyond degree 12"], flush=True)
        o["neutrinos"] = neutrinos(p, cl[1], int(draws), 5.27e17 * np.sqrt(4 * np.pi / x))
        res["points"].append(o)
        json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
