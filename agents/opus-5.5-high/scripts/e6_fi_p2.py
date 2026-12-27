"""P2 (relative 0_165_4_6_0 of e6_fi_search.py) and P3 (0_165_4_3_35): one neutral scalar phi of
one end has charge q = -Tr q/12 and norm 1, so it cancels the Fayet-Iliopoulos term alone.

`quartic`: exact tree-level lambda between phi, of theta^3 (theta), and each kind of scalar of
theta^-1 h (theta^3 h) at the other end, with exchange of
the whole tower, against the D-term value q_A.q_B, and the mass^2 it leaves in the condensate.
`valleys`: every start of the search, not only the first that ends in a valley.
    python e6_fi_p2.py DIR TAG quartic|valleys|rules [m]        needs DIR/TAG of e6_fi_search.py
"""

import itertools
import json
import pickle
import sys
from collections import Counter
from pathlib import Path

import e6_fi_readings as fr
import e6_fi_search as fs
import e6_model_p as mp
import e6_model_p_energy as en
import e6_region_masses as em
import e6_valley_p_quartic as vq
import numpy as np
from scipy.optimize import minimize

OUT = Path(__file__).resolve().parents[1] / "data" / "e6_fi_p2_quartic.json"


def quartic(folder, tag, m):
    c, mod, x = fr.load(folder, tag)
    r = json.loads((Path(folder) / tag / "result.json").read_text())
    w = fr.sp.Matrix([[fr.sp.Rational(z) for z in y] for y in r["plane"]]) * c.nb
    old = mp.get, mp.model
    mp.get, mp.model = (lambda _: (c, {"here": w})), (lambda _: x.s)
    try:
        e = vq.Exchange(Path(folder) / tag, "here")
    finally:
        mp.get, mp.model = old
    e.at(str(fr.sp.Rational(1, 20)) if abs(m - .3162) < 1e-9 else str(fr.sp.Rational(m * m / 2)))
    con = fr.Condensate(x, fr.gauge_roots(c, mod), m)
    v, f, _, mass = con.solve(10)
    on = np.flatnonzero(f)
    on = on[np.argsort(-np.abs(f[on]))]
    phi, w = con.id[on[0]], f[on[0]]**2
    theta3 = x.s.S[phi]["k"] == (3, 0)
    assert theta3 or x.s.S[phi]["k"] == (1, 0)
    assert np.allclose(con.q[on[0]], -con.t / 12)
    print("phi", x.s.S[phi]["k"], "|phi|^2", round(w, 3), "V", round(v, 3), flush=True)
    # the quartic code takes theta^-1 first and the component with right-moving charge > 0
    at = {(s["k"], *np.round(6 * s["q"]).astype(int)): i for i, s in enumerate(x.s.S)
          if s["L"][20] > 0}

    def pick(i):
        s = x.s.S[i]
        q = np.round(6 * s["q"]).astype(int)
        k, bar = s["k"], (-s["k"][0] % 6, s["k"][1])
        return at[(k, *q)] if k[0] != 1 and (k, *q) in at else at[(bar, *-q)]
    seen, rows, phi2, extra = {}, [], pick(phi), np.zeros(len(con.id))
    print("same component:", phi2 == phi, flush=True)
    for n, i in enumerate(con.id):
        s = x.s.S[i]
        if s["k"] != ((5, 1) if theta3 else (3, 1)):
            continue
        # fields of one multiplet of the gauge group at the valley have the same lambda and soft
        key = fs.name(s), round(float(s["q"] @ c.gi @ x.s.S[phi]["q"]), 3), round(con.soft[n], 3)
        if key in seen:
            extra[n] = seen[key]
            continue
        lam, dot = e.quartic(*((pick(i), phi2) if theta3 else (phi2, pick(i))))
        same = float(s["q"] @ c.gi @ con.q[on[0]])
        seen[key] = extra[n] = lam - same
        rows.append([*map(str, key[:1]), *map(float, key[1:]), round(dot, 4), round(lam, 5),
                     round(float(mass[n]), 3), round(float(mass[n] + (lam - same) * w), 3)])
        print("  ", rows[-1], flush=True)
    v, g, after = again(con, on[0], extra)
    names = [fs.name(x.s.S[i]) for i in con.id]
    roots = fr.gauge_roots(c, mod)
    vevs = [[names[n], *map(int, con.end[n]), round(float(g[n]**2), 3), "under:",
             [len(z) for z in fr.factors(roots, c.gi)
              if np.abs(z @ c.gi @ con.q[n]).max() > fr.EPS]] for n in np.flatnonzero(g)]
    # with two components of one doublet on, `after` lacks the root D-terms: neutral fields only
    low = {k: round(float(min(a for a, b in zip(after, names, strict=True) if b == k)), 3)
           for k in sorted(set(names))}
    print("minimum with these lambda: V", round(v, 3), vevs, "lowest mass^2", low, flush=True)
    old = json.loads(OUT.read_text()) if OUT.exists() else {}
    OUT.write_text(json.dumps(old | {tag: {"columns": ["field", "q.q_phi", "soft", "dot", "lambda",
                                           "mass^2 with D-terms", "mass^2 with lambda"],
                               "|phi|^2": w, "minimum with lambda": {
                                   "V": v, "vevs": vevs, "lowest mass^2": low},
                               "rows": rows}}, indent=1) + "\n")
    print("lowest", min(z[-1] for z in rows))


def rules(folder, tag, _):
    """Gauge charges alone (necessary conditions): which operators, Yukawas and vector-like masses
    are neutral up to a power n of phi, |n| < 7. String rules beyond charges are not used."""
    c, _, x = fr.load(folder, tag)
    step = np.round(6 * x.s.trace / 12).astype(int)
    for f in x.s.F:     # the net families are left-handed antiquark doublets: conjugate the names
        f["q"], f["Y"], f["t3"] = -f["q"], -f["Y"], -f["t3"]
        f["col"] = tuple(-z for z in f["col"])
    fer = {k: [np.round(6 * f["q"]).astype(int) for f in x.s.F
               if (f["col"], f["t3"], f["Y"]) == w] for k, w in em.WEIGHTS.items()}
    ok = {tuple((n * step).tolist()): n for n in range(-6, 7)}

    def hits(*parts):
        out = Counter()
        for z in itertools.product(*parts):
            n = ok.get(tuple((-sum(z)).tolist()))
            if n is not None:
                out[n] += 1
        return dict(out)
    print("fermions", {k: len(v) for k, v in fer.items() if v})
    comp = components(x.s)
    for name, (a, b, d, e, s) in em.OPERATORS.items():
        print("  ", name, hits(comp[a], comp[b], [s * -1 * q for q in comp[d]],
                               [s * -1 * q for q in comp[e]]))
    everyh = components(x.s, True)
    print("   up", hits(comp["Q"], comp["u"], everyh["Hu"]), "down",
          hits(comp["Q"], comp["d"], everyh["Hd"]), "lepton",
          hits(comp["L"], comp["e"], everyh["Hd"]))
    for k in ("Q", "d", "L", "e"):
        print("   mass", k, hits(fer[k], fer[k + "b"]))


def components(s, scalars=False):
    """Charges (times 6) of every colour and weak component of the light-type fields."""
    kinds = {"Hu": (0, 3), "Hd": (0, -3)} if scalars else {
        "Q": (1, 1), "u": (-1, -4), "d": (-1, 2), "L": (0, -3), "e": (0, 6)}
    out = {}
    for k, (c, y) in kinds.items():
        w = [(0, 0)] if c == 0 else [(c, 0), (-c, c), (0, -c)]
        out[k] = [np.array(q) for q in sorted({
            tuple(np.round(6 * f["q"]).astype(int).tolist()) for f in (s.S if scalars else s.F)
            if f["col"] in w and f["Y"] == y and abs(f["t3"]) == (k not in "ude")})]
    return out


def again(con, on, extra):
    """The minimum over all the scalars with V + sum_i extra_i |phi|^2 |phi_i|^2."""
    def fun(f):
        v, g = con.V(f)
        w = f * f
        g = g + 2 * f * extra * w[on]
        g[on] += 2 * f[on] * (extra @ w)
        return v + w[on] * (extra @ w), g
    rng, best = np.random.default_rng(0), None
    for _ in range(40):
        r = minimize(fun, rng.normal(size=len(extra)) * rng.choice([.3, 1, 2]), jac=True,
                     method="L-BFGS-B", options={"maxiter": 5000, "ftol": 1e-15, "gtol": 1e-9})
        if best is None or r.fun < best.fun - 1e-9:
            best = r
    f = np.where(np.abs(best.x) < 1e-4, 0, best.x)
    w = f * f
    mass = con.q @ con.gi @ (w @ con.q + con.t) + con.soft + extra * w[on]
    mass[on] += extra @ w
    return float(best.fun), f, mass


def valleys(folder, tag, m):
    sub, y2 = Path(folder) / tag, m * m / 2
    c, w = pickle.loads((sub / "child.pkl").read_bytes())
    old, mp.get = mp.get, lambda _: (c, {"zero": w})
    e = en.Energy(sub)
    mp.get = old
    todo = fs.starts_at(e, y2, 12, 1)
    for _, h, p in todo[:8]:
        p, done = fs.lowest(e, p, y2)
        t, n, al = e.split(p)
        t = t / np.sqrt(-n)
        print(f"  height {h:.2f}", "end" if done else "stopped", e.report(t, al, y2),
              (1e4 * e.hessian(t, al, y2)[:3]).round(2).tolist() if done else "", flush=True)


if __name__ == "__main__":
    {"quartic": quartic, "valleys": valleys, "rules": rules}[sys.argv[3]](
        *sys.argv[1:3], float(sys.argv[4]) if len(sys.argv) > 4 else .3162)
