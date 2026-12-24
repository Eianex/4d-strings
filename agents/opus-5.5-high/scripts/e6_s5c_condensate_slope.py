"""S5c: F = D = 0 at orders 4-5 against a stationary hidden condensate. Report, sections 12-13.

W = sum_a phi_a P_a(s) + w, w ~ m_h^(1/3), m_h in span(8 21 26, 8 22 25).
R = sum |F_s|^2 / (3 |W|^2).
`weights`   real weights p >= 0 of the vevs with every P_a homogeneous and weight 3 for m_h; then
            sum p_i s_i F_i = w + W sum p_i |s_i|^2 for any torus and any coefficients.
`supports`  the same as a linear program (least largest weight) on the 384 supports.
`order18`   largest product of vevs of a term of W of order >= 18 with D = 0 below the cap (F left
            out: an upper estimate from alternate maximisation, vevs and monomial).
`minimise`  least R at the tori of points 1-3, phi_a at their best value: with F = D = 0 and the
            control window, and with F = 0 alone (control: must stay above 4 / 3).
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts;agents/opus-5.5-high/exotics;DIR_OF_e6_s5c_top \
     python FILE JOINT.json
"""

import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares, linprog, minimize

OUT = Path(__file__).resolve().parents[1] / "data" / "e6_s5c_condensate_slope.json"
EVEN = (3, 5, 6, 7, 8, 9, 10, 11, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 31, 33, 35, 38, 39, 40)
ZERO = (31,)                                                    # weight 0; the other vevs, 1


def monomials():
    from e6_v18_family import S, T
    from e6_v21 import Vevs
    inv, v = {x: i for i, x in enumerate(S)}, Vevs(T, [S[i] for i in EVEN], 4)

    def get(off, k):
        return [tuple(sorted(inv[i] for i in m)) for m in v.terms(off, k)]
    return {k: get((), k) for k in range(1, 9)}, {k: get((4, 138), k) for k in range(8)}


def active(w, mh, on):
    p = {}
    for m in w:
        off = [i for i in m if i not in on]
        if len(off) == 1:
            p.setdefault(off[0], []).append([i for i in m if i in on])
    return p, [m for m in mh if set(m) <= set(on)]


def weights(w, mh, on):
    p = {i: 0 if i in ZERO else 1 for i in on}
    polys, mass = active(w, mh, on)
    return {"weights of the terms of each P": {a: [sum(p[i] for i in m) for m in ms]
                                               for a, ms in polys.items()},
            "terms of m_h": mass, "their weights": [sum(p[i] for i in m) for m in mass]}


def program(w, mh, on):
    """Least largest weight; None if there are no p >= 0 or m_h has no term of order 3."""
    polys, mass = active(w, mh, on)
    if not mass:
        return "no mass"
    n, eq, rhs = len(on), [], []

    def row(m):
        return np.array([m.count(i) for i in on], float)
    for ms in polys.values():
        eq += [row(m) - row(ms[0]) for m in ms[1:]]
    rhs = [0.] * len(eq) + [3.] * len(mass)
    eq = np.array(eq + [row(m) for m in mass])
    r = linprog(np.r_[np.zeros(n), 1], A_eq=np.c_[eq, np.zeros(len(eq))], b_eq=rhs,
                A_ub=np.c_[np.eye(n), -np.ones(n)], b_ub=np.zeros(n), bounds=[(0, None)] * (n + 1))
    return round(float(r.fun), 6) if r.status == 0 else None


class Slope:
    def __init__(self, c, g):
        import e6_s5c_top as st
        self.on = c["verdict"]["supports"]
        self.v = st.Vacuum(20, self.on, c["W"], "v1", st.G_ST)
        self.v.used = [i for i in self.v.eqs if i not in (28, 5)]               # as in s5c-joint
        self.n, self.kappa = len(self.on), g / 2
        self.x0 = np.r_[np.log(c["verdict"]["vevs"]), c["verdict"]["phases"]]
        self.cap = st.cap(c["lightest"][0], st.G_ST)
        self.p = np.array([i not in ZERO for i in self.on], float)

    def left(self, x, mon=(8, 21, 26)):
        """F_s / W with phi_a at the minimum of its length; the P_a are made to vanish exactly by
        a change of their coefficients (below the 0.5 per cent that s5c-joint allows)."""
        s = np.exp(x[:self.n] + 1j * x[self.n:])
        f = np.array([(i in mon) / 3 for i in self.on]) / s / self.kappa + self.kappa * s.conj()
        jac = []
        for a, ms in self.v.eqs.items():
            t = self.v.terms(a, x)
            t = t - abs(t) * t.sum() / abs(t).sum()
            r = np.zeros(self.n, complex)
            for y, (_, m) in zip(t, ms, strict=True):
                np.add.at(r, m, y)
            jac.append(r / s / np.linalg.norm(r / s))
        q, sv, _ = np.linalg.svd(np.array(jac).T, full_matrices=False)       # 6 rows of rank 4
        q = q[:, sv > 1e-9]
        assert q.shape[1] == 4, sv
        return f - q @ (q.conj().T @ f)

    def ratio(self, x, mon=(8, 21, 26)):
        return float(np.linalg.norm(self.left(x, mon))**2 / 3)

    def a(self, x):
        return float(self.kappa**2 * self.p @ np.exp(2 * x[:self.n]))

    def bound(self, x):
        a = self.a(x)
        return (1 + a)**2 / a / 3

    def minimise(self, seed, vacuum=True, least=.01):
        rng, n = np.random.default_rng([7, seed]), self.n
        top = self.cap if vacuum else 5.
        box = [(math.log(least), math.log(top))] * n + [(None, None)] * n
        x = self.x0.copy()
        if seed:
            x = np.r_[np.clip(x[:n] + rng.normal(size=n) * .5, box[0][0] + .01, box[0][1] - .01),
                      2 * math.pi * rng.random(n)]

        def eqs(x):
            e = self.v.equations(x)
            return e if vacuum else e[:2 * len(self.v.used)]

        def jacobian(f, x, h=1e-6):
            return np.array([(f(x + h * e) - f(x - h * e)) / 2 / h for e in np.eye(2 * n)]).T
        lo = np.array([-np.inf if y is None else y for y, _ in box])
        hi = np.array([np.inf if y is None else y for _, y in box])
        x = least_squares(eqs, np.clip(x, lo + 1e-9, hi - 1e-9), bounds=(lo, hi), max_nfev=200).x
        u, sv, _ = np.linalg.svd(jacobian(eqs, x), full_matrices=False)
        u = u[:, sv > 1e-7 * sv[0]]

        def cost(x):
            return math.log(self.ratio(x))
        r = minimize(cost, x, jac=lambda x: jacobian(cost, x), bounds=box, method="SLSQP",
                     constraints={"type": "eq", "fun": lambda x: u.T @ eqs(x),
                                  "jac": lambda x: u.T @ jacobian(eqs, x)},
                     options={"maxiter": 500, "ftol": 1e-10})
        x = r.x
        return {"R": self.ratio(x), "bound": self.bound(x), "a": self.a(x),
                "largest equation": float(abs(eqs(x)).max()), "worst F": max(
                    self.v.relative(x).values()), "vevs": np.exp(x[:n])}


    def several(self, want, tries=60, **kw):
        """Only the minimisations that end on the equations; the number of tries goes last."""
        out = []
        for j in range(tries):
            r = self.minimise(j, **kw)
            if r["largest equation"] < 1e-6:
                out.append(r)
            if len(out) == want:
                break
        return [*out, {"tries": j + 1}]


def order18(s, starts=6):
    from e6_s5c_decision import W_VEC
    from e6_v18_family import S, T
    from e6_v21 import MOD, vector
    from scipy.optimize import Bounds, LinearConstraint, milp
    k, best = s.n, (-np.inf, None)
    a = np.zeros((24, k + 10))
    a[:23, :k] = np.array([vector(T, S[i]) for i in s.on], float).T
    a[14, k] = a[15, k + 1] = 6
    a[22, k + 9] = 3
    a[16:23, k + 2:k + 9] = -np.diag(MOD)
    a[23, :k] = 1
    lo, hi = np.zeros(k + 10), np.r_[np.full(k, 60.), np.full(9, 999.), 1]
    lo[k + 2:k + 9] = -999
    u, sv, vh = np.linalg.svd(s.v.q.T, full_matrices=False)
    keep = sv > 1e-9 * sv[0]
    d, rhs = vh[keep], -(u.T @ s.v.xi)[keep] / sv[keep]
    for j in range(starts):
        rng = np.random.default_rng([9, j])
        ends = [linprog(-y, A_eq=d, b_eq=rhs, bounds=[(1e-4, s.cap**2)] * k).x
                for y in rng.exponential(size=(3, k))]
        y = np.mean(ends, 0) if j else np.exp(2 * s.x0[:k])
        for _ in range(6):
            z = milp(np.r_[-np.log(y) / 2, np.zeros(10)], integrality=np.ones(k + 10),
                     bounds=Bounds(lo, hi), options={"time_limit": 30},
                     constraints=LinearConstraint(a, np.r_[W_VEC, 1], np.r_[W_VEC, np.inf]))
            n = np.round(z.x[:k])
            m = minimize(lambda y, n=n: -n @ np.log(y) / 2, y, jac=lambda y, n=n: -n / y / 2,
                         bounds=[(1e-4, s.cap**2)] * k, method="SLSQP", constraints={
                             "type": "eq", "fun": lambda y: d @ y - rhs, "jac": lambda y: d})
            y = np.clip(m.x, 1e-4, s.cap**2)
            if abs(d @ y - rhs).max() < 1e-6 and -m.fun > best[0]:
                best = -m.fun, n
    return {"order": int(best[1].sum()), "powers": dict(zip(s.on, best[1].astype(int).tolist(),
                                                            strict=True)),
            "largest product": math.exp(best[0])}


def metric(a, b):
    """Least change t (over a) of v.dK, with 2 t in |v|^2, that allows R = 1: quartic K term."""
    t = np.linspace(0, 5, 500001)
    ok = (1 + a + 2 * t * a)**2 <= 3 * (b + 4 * t * a)
    return float(4 * t[np.argmax(ok)]) if ok.any() else None


def main(path):
    import e6_s5c_decision as sd
    c = json.loads(Path(path).read_text())
    w, mh = monomials()
    out = {"terms of W by order": {k: len(v) for k, v in w.items()},
           "terms of m_h by order": {k: len(v) for k, v in mh.items()}}
    tree, on = w[4] + w[5], c["candidate 3"]["verdict"]["supports"]
    out["weights"] = weights(tree, mh[3], on)
    sup = json.loads(sd.OUT.read_text())["census"]["supports"]
    count = {}
    for s in sup:
        r = str(program(tree, mh[3], s))
        count[r] = count.get(r, 0) + 1
    out["least largest weight on the supports of s5c-decision"] = count
    print(json.dumps(out, indent=1), flush=True)
    for i in (1, 2, 3):
        k = c[f"candidate {i}"]
        s = Slope(k, k["verdict"]["draws"][0]["g_st"])
        a = s.a(s.x0)
        q, xi = s.v.q, s.v.xi
        most = linprog(-s.p, A_eq=q.T, b_eq=-xi, bounds=[(1e-4, s.cap**2)] * s.n)
        amax = -most.fun * s.kappa**2
        row = {"at the point: R, bound, a": [s.ratio(s.x0), s.bound(s.x0), a],
               "R with 8 22 25": s.ratio(s.x0, (8, 22, 25)), "cap": s.cap,
               "largest a with D = 0 and the window": amax,
               "bound on R for any W with D = 0 and the window": (1 + amax)**2 / amax / 3,
               "change of the metric needed for R = 1, over the leading one": metric(a, a),
               "order 18": order18(s),
               "F = D = 0, window": s.several(12), "F = 0 alone": s.several(6, vacuum=False)}
        d = k["verdict"]["draws"][0]
        row["order 18"]["m_S (GeV)"] = d["m_S"]
        row["order 18"]["W / M_P^2 (GeV), coefficient 1, 1.3^15, 1.95^15"] = [
            x * row["order 18"]["largest product"] * (1.22e18 * d["g_st"])**3 / 2.435e18**2
            for x in (1, 1.3**15, (1.41 * 1.38)**15)]
        out[f"point {i}"] = row
        print(i, {x: y for x, y in row.items() if not isinstance(y, list) or len(y) == 3})
        for x in ("F = D = 0, window", "F = 0 alone"):
            print(x, *([round(r[y], 4) for y in ("R", "bound", "a")] + [
                f"{r['largest equation']:.0e} {r['worst F']:.0e}"] for r in row[x][:-1]),
                  row[x][-1], sep="\n  ", flush=True)
    OUT.write_text(json.dumps(out, default=lambda y: np.asarray(y).tolist()) + "\n")


if __name__ == "__main__":
    main(sys.argv[1])
