"""Up-quark mass matrix of A8 (torsion 2, lift 1) for ANY vacuum, task a8-vacua.

`cubic`   the exact cubic couplings Q u H_u as a 3 x 3 x 3 pattern.
`bound`   pattern |C| = |eps_ijk| / sqrt(2): with |c| the length of the H_u direction in the three
          doublets, the squared singular values x (units g^2 |c|^2) solve x (x - 1)^2 = e with
          0 <= e <= 4/27, whatever the phases; so 1 <= y_1^2 <= 4/3 and 1/3 <= y_2^2 <= 1.
          sympy proof and random test.
`orders`  lowest order (number of vevs) of every entry Q_i u_j H_k with ALL neutral fields on, up to
          K, by the label group (lattice-allowed: safe side for "absent"), and the size a correction
          must have to reach y_c / y_t = 0.05 (Weyl inequality).
`sizes`   how large those entries can be with unit coefficients.
`twins`   differences of labels between D and H_u, d and L, Q, u and e.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [K]
"""

import itertools
import json
import sys
import time
from collections import Counter

import a8_model
import numpy as np
import sympy as sp
import z3xz6_check_spectrum as z
import z3xz6_vacua as vc
import z3xz6_yukawas as yk


def cubic():
    d = json.loads((z.HERE / "data/a8_couplings.json").read_text(encoding="utf8"))["table"]
    top = [r for r in d["couplings [role, multiplets, sectors, |C|]"] if r[0].startswith("top")]
    m = yk.Model(a8_model.KEY)
    g = m.sets()
    import z3xz6_check_orders as zo

    lab = list(range(len(m.f.f)))
    go = True
    while go:
        go = False
        for t in zo.lowering(m.f):
            for i, j in t.items():
                k = min(lab[i], lab[j])
                go |= lab[i] != lab[j]
                lab[i] = lab[j] = k
    names = {n: [lab[i] for i in g[n]] for n in ("Q", "u", "Hu-")}
    a = np.zeros([len(names[n]) for n in names])
    for _, ids, _, c in top:
        idx = [next(names[n].index(i) for i in ids if i in names[n]) for n in names]
        assert len(c) == 1
        a[tuple(idx)] = c[0]
    print("multiplets", names, "couplings", len(top), "Q copies", len(names["Q"]), "conjugate",
          len(g["Qb"]), "u copies", len(names["u"]), "conjugate", len(g["U"]))
    on = [k for k in range(a.shape[2]) if a[:, :, k].any()]
    b = a[:, :, on]
    ok = [
        (p, q) for p, q in itertools.product(itertools.permutations(range(3)), repeat=2)
        if all((b[p[i], q[j], k] > 0) == (len({i, j, k}) == 3)
               for i, j, k in itertools.product(range(3), repeat=3))
    ] if len(on) == 3 else []
    print("H_u with a cubic top", on, "values", Counter(np.round(a[a > 0], 6).tolist()),
          "| equal to |eps_ijk| after relabelling:", bool(ok))
    assert ok
    return m, on


def bound():
    c = sp.symbols("c0:3", positive=True)
    f, x = sp.symbols("phi x", real=True)
    ph = sp.exp(sp.I * f)                        # the only phase that rephasing cannot remove
    m = sp.Matrix([[0, c[2] * ph, c[1]], [c[2], 0, c[0]], [c[1], c[0], 0]])
    p = (x * sp.eye(3) - m.H * m).det()
    s = sum(a**2 for a in c)
    e = (c[0] * c[1] * c[2]) ** 2 * (2 + 2 * sp.cos(f))
    assert sp.simplify(sp.expand((p - (x * (x - s) ** 2 - e)).rewrite(sp.cos))) == 0
    print("proved: x (x - |c|^2)^2 = (c0 c1 c2)^2 (2 + 2 cos phi) <= 4 |c|^6 / 27; at the maximum",
          sp.factor(x * (x - 1) ** 2 - sp.Rational(4, 27)))
    rng, worst, lo, hi = np.random.default_rng(1), 1.0, 9.0, 0.0
    mask = np.array([[len({i, j, k}) == 3 for k in range(3)] for i in range(3) for j in range(3)])
    for _ in range(200000 // 100):
        t = np.exp(2j * np.pi * rng.random((100, 9, 3))) * mask
        v = rng.normal(size=(100, 3)) + 1j * rng.normal(size=(100, 3))
        v /= np.linalg.norm(v, axis=1)[:, None]
        w = np.linalg.svd(np.einsum("nak,nk->na", t, v).reshape(-1, 3, 3), compute_uv=False)
        worst = min(worst, (w[:, 1] / w[:, 0]).min())
        lo, hi = min(lo, w[:, 0].min()), max(hi, w[:, 0].max())
    print("random phases and directions, 200000: least y2/y1", worst, "| y1/(g|c|) from", lo,
          "to", hi)
    # Weyl: |s_i(M + X) - s_i(M)| <= ||X||; need s2 <= r s1 afterwards
    r = 0.05
    need = min((np.sqrt(b) - r * np.sqrt(a)) / (1 + r) for e in np.linspace(0, 4 / 27, 400)
               for a, b, _ in [sorted(np.roots([1, -2, 1, -e]).real.clip(0), reverse=True)])
    print("a correction of norm >=", need, "g |c| is needed for y2/y1 <= 0.05")


def orders(m, on, kmax):
    t0, g = time.time(), m.sets()
    mo = vc.Monomials(m, (kmax + 1) // 2)
    a = np.full((3, 3, len(g["Hu-"])), -1)
    for i, j, k in itertools.product(*map(range, a.shape)):
        f = g["Q"][i], g["u"][j], g["Hu-"][k]
        for n in range(kmax + 1):
            if len(mo.find(f, n)):
                a[i, j, k] = n
                break
    print("all", len(mo.ids), "neutral fields on, orders up to", kmax, "(-1: none)")
    for k in range(a.shape[2]):
        print("  H_u", k, "cubic" if k in on else "", a[:, :, k].tolist())
    print(round(time.time() - t0), "s")
    return a


def sizes(m, on, starts=6):
    """Largest sum of the monomials of one entry, all coefficients 1, on the sphere sum |v|^2 = 1
    (local maxima, best of `starts`); multiply by (alpha' sum |v|^2)^(order / 2)."""
    from scipy.optimize import minimize

    g, mo, rng = m.sets(), vc.Monomials(m, 3), np.random.default_rng(0)
    n, best = len(mo.ids), {}
    for k, o in itertools.product(range(len(g["Hu-"])), (3, 6)):
        for q, u in itertools.product(g["Q"], g["u"]):
            x = mo.find((q, u, g["Hu-"][k]), o)
            if not len(x):
                continue
            e = np.array([np.bincount(y, minlength=n) for y in x.tolist()])

            def f(z, e=e):
                s = np.abs(z) + 1e-9
                r = np.sqrt((s**2).sum())
                t = np.exp(e @ np.log(s / r))
                d = (t @ e) * r / s
                return -t.sum(), -(d - (d @ s) * s / r**2) / r * np.sign(z)

            top = max(-minimize(f, rng.random(n) + 0.1, jac=True, method="L-BFGS-B").fun
                      for _ in range(starts))
            key = "cubic H_u" if k in on else "other H_u", o
            a, b = best.get(key, (0, 0.0))
            best[key] = max(a, len(x)), max(b, top)
    print("largest entry, unit coefficients")
    print("   {(H_u, order): (monomials, sum at alpha' sum |v|^2 = 1)}", best)
    for r in (84 / 48 / np.pi**2, 0.5, 1.0):
        print("   alpha' sum |v|^2 =", round(r, 3), {k: round(b * r ** (k[1] / 2), 6)
                                                       for k, (_, b) in best.items()})
    print("   needed, same units (g_st): correction", 0.4949 / np.sqrt(2), "|c|; y_t >= 0.3 g =",
          0.3 / np.sqrt(2))


def twins(m):
    g, mo = m.sets(), vc.Monomials(m, 1)

    def lab(n):
        i = g[n]
        return [(*map(int, a), *map(int, b)) for a, b in zip(mo.lab.free[i], mo.lab.tors[i],
                                                              strict=True)]

    mod = [0] * 14 + mo.mod.tolist()
    for a, b in (("D", "Hu+"), ("d", "L-"), ("Q", "u"), ("Q", "e"), ("u", "e")):
        c = Counter()
        for x, y in itertools.product(lab(a), lab(b)):
            c[tuple((p - q) % n if n else p - q for p, q, n in zip(x, y, mod, strict=True))] += 1
        print("twins", a, len(g[a]), b, len(g[b]), "most copies with one common difference:",
              max(c.values()))


def main(kmax=7):
    m, on = cubic()
    bound()
    twins(m)
    a = orders(m, on, int(kmax))
    p = z.HERE / "data/a8_up_matrix.json"
    p.write_text(json.dumps({"entries": "Q, u, H_u; order, -1: none", "orders up to": int(kmax),
                             "cubic H_u": on, "order": a.tolist()}) + "\n", encoding="utf8")
    sizes(m, on)


if __name__ == "__main__":
    main(*sys.argv[1:])
