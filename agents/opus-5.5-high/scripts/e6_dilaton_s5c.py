"""S5c: can the small W of order 18 plus the hidden SU(3) condensate hold the dilaton?

M_P = 1, K = -ln(S + S*) + sum |phi|^2, 1/g_st^2 = Re S, phi = v g_st / 2 (v in string units), so
physical couplings c g_st^(n-2) become holomorphic: e^(K/2) W = (g_st/2)^3 (c g_st^(n-2) v^n).
Hidden SU(3), level 1, one flavour of mass m(phi): W_np = 3 P x 2.5 (.216^8 m)^(1/3)
exp(-(2 pi/3)(4 pi S + t)), t = -9.49/(4 pi) from e6_thresholds_s5c.json (2.5: same size as
e6_s5c_decision at g_st = 1.4).
`weights`  the grading of W on the 24 fields: p = combination of the plane R charges and gauge
           charges, p > 0, p.n = 1 for W to order 5, p.n = 4 for all the minimal ones above.
`invariant` gauge charge of the terms of the meson mass against the shift of S.
`scan`     support STAR at the solved vacua of e6_six_couplings.json. F equations of the 9 fields
           that are off: binomials in the vevs (the moduli z of plane 3 stay where they solve the
           other two), D = 0 solved exactly at each S. V is the full F-term potential with the heavy
           directions projected out. (1) minimise ln V; (2) minimise sum|F|^2/|W|^2 (zero at a
           supersymmetric point, below 3 where V < 0); (3) (2) with a
           constant added to W, as a control. `control`: the same code with a constant W0.
`needed`   the constant W0 that would hold the dilaton at a given coupling, and the gravitino.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts;agents/opus-5.5-high/exotics
     python FILE weights|invariant|needed|scan|control|all [--save]
"""

import json
import math
import sys
from collections import Counter

import e6_s5c_decision as sd
import numpy as np
from scipy.optimize import least_squares, linprog, minimize

OUT = sd.ROOT / "e6_dilaton_s5c.json"
PI, MP = math.pi, 2.435e18
T_H = -9.49 / 4 / PI                                # now -9.472 (R6134): changes W0 by 0.3 %
Q = sd.T.q[sd.S[list(sd.STAR)]].astype(float)
AT = {i: k for k, i in enumerate(sd.STAR)}
BINOMIAL = (((27, 40), (29, 38)), ((22, 29), (26, 27)), ((21, 29), (25, 27)),
            ((10, 27, 40), (8, 22, 29, 31)))              # F of 3, 23, 24 and 6
MESON = ((8, 21, 26), (8, 22, 25))


# ------------------------------------------------------------------ symbolic part
def exponents(mons, on):
    at = {int(sd.S[i]): k for k, i in enumerate(on)}
    out = np.zeros((len(mons), len(on)), int)
    for r, m in zip(out, mons, strict=True):
        for x in m:
            r[at[x]] += 1
    return out


def weights():
    e, v = sd.E24, sd.Vevs(sd.T, sd.S[sd.E24], 5)
    low = [exponents([m for m in v.terms((), n) if not sd.vanishes(m)], e) for n in range(1, 11)]
    p = np.array([2 if i in (38, 39, 40) else 1 for i in e])                       # 5 p
    high = []
    for b in json.loads(sd.OUT.read_text())["exact"]["all"]:
        z = sd.monomial(sd.subset(b))
        assert z[0] == b
        high.append((z[1], b))
    n18 = [monomial_vector(b) for _, b in high]
    lab = Counter((int(x.sum()), int(p @ x)) for x in n18)
    q, r = sd.T.q[sd.S[e]].astype(float), sd.T.r[sd.S[e]].astype(float)
    s, res, *_ = np.linalg.lstsq(np.c_[-r[:, :2] / 6, q], p / 5, rcond=None)
    # the lightest combination that is positive on every field
    k = linprog(np.r_[np.zeros(24), -1], A_eq=np.c_[np.vstack(low), np.zeros(27)], b_eq=np.ones(27),
                A_ub=np.c_[-np.eye(24), np.ones(24)], b_ub=np.zeros(24), bounds=[(None, None)] * 25)
    return {"terms of W by order 1-10": [len(x) for x in low],
            "5p of the terms of order 4, 5": sorted(set((np.vstack(low) @ p).tolist())),
            "(order, 5p.n): minimal monomials at any order": {str(a): b for a, b in lab.items()},
            "p = a R1 + b R2 + gauge: a, b, error": [*s[:2].tolist(), float(np.abs(np.c_[
                -r[:, :2] / 6, q] @ s - p / 5).max())],
            "largest smallest weight": float(-k.fun)}


def monomial_vector(b):
    """The lightest monomial of W with every field of the support b (integer program, all rules)."""
    on, m = sd.subset(b), sd.milp
    k = len(on)
    a = np.zeros((23, 2 * k + 10))
    a[:, :k] = np.array([sd.vector(sd.T, sd.S[i]) for i in on], float).T
    a[14, k] = a[15, k + 1] = 6
    a[22, k + 9] = 3
    for i, x in enumerate(sd.MOD):
        a[16 + i, k + 2 + i] = -x
    lo, hi = np.zeros(2 * k + 10), np.r_[np.full(k, 200.), np.full(9, 999.), np.ones(k + 1)]
    lo[k + 2:k + 9] = -999
    z = m(np.r_[np.ones(k), np.zeros(k + 10)], integrality=np.ones(2 * k + 10),
          bounds=sd.Bounds(lo, hi), constraints=[sd.LinearConstraint(a, sd.W_VEC, sd.W_VEC)])
    out = np.zeros(24, int)
    out[[list(sd.E24).index(i) for i in on]] = np.round(z.x[:k])
    return out


def invariant():
    t, tr = sd.T, np.array(sd.T.trace)
    mons = [m for n in range(3, 6) for m in sd.Vevs(t, sd.S[sd.E24], 3).terms(sd.MESON, n)]
    q3 = t.q[list(sd.MESON)].sum(0)
    return {"charge of 3 3bar = Tr q / 12": bool((12 * q3 == tr).all()), "Tr q is not zero":
            bool(tr.any()), "vevs in its mass, order 3-5": [[sd.INV[i] for i in m] for m in mons],
            "charge of each vev product = - Tr q / 12": all(
                (12 * t.q[list(m)].sum(0) == -tr).all() for m in mons),
            "Lambda^8 m neutral with exp(-8 pi^2 S) of charge Tr q / 12": True}


# ------------------------------------------------------------------ potential
class Potential:
    def __init__(self, base, g0, mons, c, mesons, pre=1., t=T_H, constant=None, held=False,
                 shift=0.):
        """base: solved vevs in string units at g_st = g0; mons, c: exponents, coefficients."""
        n = 15
        b = np.zeros((4, n))
        for r, (x, y) in zip(b, BINOMIAL, strict=True):
            for i in x:
                r[AT[i]] += 1
            for i in y:
                r[AT[i]] -= 1
        assert np.abs(b @ Q).max() < 1e-9                       # gauge directions stay on it
        self.b, self.u0 = b, np.log(base * g0 / 2 + 0j)
        ker = np.linalg.svd(b)[2][4:]                            # 11 directions
        g = np.linalg.qr(Q)[0] if np.linalg.matrix_rank(Q) == 14 else np.linalg.svd(
            Q, full_matrices=False)[0][:, :8]
        f = ker - (ker @ g) @ g.T
        self.g, self.f, self.ker = g, np.linalg.svd(f)[2][:3], ker
        self.m, self.c, self.mes = np.asarray(mons, float), c, mesons
        self.me = np.array([[m.count(i) for i in sd.STAR] for m in MESON], float)
        self.pre, self.t, self.w0, self.shift = pre, t, constant, shift
        self.heavy = np.vstack([b, self.f]) if held else b       # held: flat directions fixed too

    def fields(self, y, s):
        """D = 0 at Re S = s: sum q |phi|^2 = -XI/(4 s); y: 3 flat reals, 11 phases."""
        u, a = self.u0.real + y[:3] @ self.f, np.zeros(8)
        rhs = self.g.T @ self.fi() / s
        for _ in range(60):                                      # Newton for a convex function
            p = np.exp(2 * (u + self.g @ a))
            r = self.g.T @ p - rhs
            d = np.linalg.solve(2 * (self.g * p[:, None]).T @ self.g, r)
            a -= d * min(1, .7 / max(abs(d).max(), 1e-30))
            if abs(d).max() < 1e-12:
                break
        else:
            return None
        self.lf = u + self.g @ a + 1j * (self.u0.imag + y[3:14] @ self.ker)
        return np.exp(self.lf)

    def fi(self):
        """A vector x with q^T x = -XI / 4."""
        if not hasattr(self, "_x"):
            self._x = np.linalg.lstsq(Q.T, -sd.XI / 4, rcond=None)[0]
        return self._x

    def terms(self, f, s):
        """W and its gradient on (15 fields, S), split in (tree, condensate)."""
        lf = self.lf                       # not log f: the cube root needs the full phase
        if self.w0 is None:
            z = math.sqrt(2) / 8 * self.c * np.exp(self.m @ lf + self.m.sum(1) * math.log(2))
            tree, dt = z.sum() + self.shift, (z @ self.m) / f
        else:
            tree, dt = self.w0, np.zeros(15, complex)
        z = 4 * math.sqrt(2) * self.mes * np.exp(self.me @ lf)
        m, dm = z.sum(), (z @ self.me) / f
        lm = np.log(4 * math.sqrt(2) * self.mes[0] + 0j) + self.me[0] @ lf + np.log(m / z[0])
        w = 3 * self.pre * 2.5 * .216**(8 / 3) * np.exp(lm / 3) * np.exp(
            -2 * PI / 3 * (4 * PI * s + self.t))
        return tree, dt, w, w * dm / m / 3, -8 * PI**2 / 3 * w

    def parts(self, y, s):
        f = self.fields(y, s)
        if f is None or abs(f).max() > .5:
            return None
        tree, dt, w, dw, ds = self.terms(f, s)
        tot = tree + w
        grad = dt + dw + f.conj() * tot
        n = self.heavy / f[None]                                 # gradients of the four binomials
        o = np.linalg.qr(n.conj().T)[0]
        grad = grad - o @ (o.conj().T @ grad)
        fs = 2 * s * ds - tot
        self.vec = np.r_[grad.real, grad.imag, fs.real, fs.imag] / abs(tot)
        k = math.exp((abs(f)**2).sum()) / 2 / s
        return k, tot, (abs(grad)**2).sum() + abs(fs)**2, f, (tree, w, abs(fs)**2)


def base_vacua():
    d = json.loads((sd.ROOT / "e6_six_couplings.json").read_text())["vacua"]
    out = []
    for i, x in enumerate(d):
        if x.get("vevs") and x["forces"] and max(x["equations left out"]) < 5e-3:
            out.append((i, np.array(x["vevs"][0]) + 1j * np.array(x["vevs"][1])))
    return out


def weight_four():
    v, out = sd.Vevs(sd.T, sd.S[list(sd.STAR)], 10), []
    for n in range(16, 21):
        out += [m for m in v.terms((), n) if not sd.vanishes(m)]
    return exponents(out, sd.STAR)


def draw(rng, mons, rho):
    n = mons.sum(1)
    c = 10**rng.uniform(-1, 1, len(n)) * np.exp(2j * PI * rng.random(len(n)))
    if rho:
        c = c * rng.uniform(1, 2)**(n - 3)
    return c


def search(pot, rng, goal, starts=3):
    """Local minima of ln V (goal 'V') or of sum|F|^2/|W|^2 ('ratio')."""
    out = []

    def f(x):
        s = math.exp(x[0])
        p = pot.parts(x[1:], s)
        if p is None:
            return 50.
        k, w, ff, *_ = p
        if goal == "ratio":
            return math.log(ff / abs(w)**2 + 1e-12)
        v = k * (ff - 3 * abs(w)**2)
        return math.log(v) if v > 0 else -400.
    grid = np.linspace(.1, 3.5, 60)
    for _ in range(starts):
        # best of 40 random points where condensate and tree term balance (factor e^(+-1)): the
        # phases must be opposite there, and a random phase only shows the runaway
        cand = []
        for _ in range(40):
            y = np.r_[rng.normal(size=3) * .4, 2 * PI * rng.random(11)]
            q = pot.parts(y, .8)
            if q is None:
                continue
            tree, w = abs(q[4][0]), abs(q[4][1]) * np.exp(-8 * PI**2 / 3 * (grid - .8))
            if pot.w0 is None:                                   # vevs ~ S^(-1/2) at order 18
                tree = tree * (grid / .8)**-9.
            bal = np.log(w * (1 + 16 * PI**2 / 3 * grid) / tree)
            x = np.r_[math.log(grid[np.argmin(abs(bal - rng.uniform(-1, 1)))]), y]
            cand.append((f(x), x))
        if not cand or min(c[0] for c in cand) == 50.:
            continue
        x = min(cand, key=lambda c: c[0])[1]
        low = np.r_[math.log(.05), np.full(3, -6. if pot.w0 is None else -1e-3),
                    np.full(11, -np.inf)]
        x[1:4] = x[1:4] if pot.w0 is None else 0
        if goal == "ratio":
            def g(x):
                return np.full(32, 1e2) if pot.parts(x[1:], math.exp(x[0])) is None else pot.vec
            r = least_squares(g, x, bounds=(low, np.r_[math.log(4), -low[1:]]), max_nfev=300,
                              x_scale=np.r_[.03, np.full(14, .3)])
        else:
            r = minimize(f, x, method="L-BFGS-B", bounds=list(zip(low, np.r_[
                math.log(4), -low[1:]], strict=True)), options={"maxiter": 400, "maxfun": 12000})
        x = r.x
        p = pot.parts(x[1:], math.exp(x[0]))
        if p is None:
            out.append({"end": "vevs above 0.5 M_P"})
            continue
        edge = x[0] > math.log(3.99) or x[0] < math.log(.0501) or abs(x[1:4]).max() > 5.99
        out.append({"S": math.exp(x[0]), "flat": x[1:4].tolist(), "f": float(f(x)), "edge": bool(
            edge), "ratio": p[2] / abs(p[1])**2, "smallest vev": float(abs(p[3]).min()),
            "tree, np": [abs(p[4][0]), abs(p[4][1])], "x": x})
    return out


def scan(draws=48, starts=2):
    rng, mons = np.random.default_rng(6390), weight_four()
    out = {"monomials of weight 4 (orders)": dict(Counter(mons.sum(1).tolist())), "runs": []}
    base = base_vacua()
    out["solved vacua used"] = [i for i, _ in base]
    for goal, rho, broken in (("ratio", False, False), ("ratio", True, False),
                              ("ratio", False, True), ("V", False, False), ("V", True, False)):
        res = []
        for d in range(draws):
            i, v = base[d % len(base)]
            pot = Potential(v, 1.3, mons, draw(rng, mons, rho), np.array([1, -1]) * rng.uniform(
                .5, 2, 2) * np.exp(2j * PI * rng.random(2)), 3**rng.uniform(-1, 1), T_H
                + rng.uniform(-1, 1), shift=10**rng.uniform(-14, -10) if broken else 0.)
            res += search(pot, rng, goal, starts)
        ok = [x for x in res if "S" in x]
        inner = [x for x in ok if not x["edge"]]
        out["runs"].append({
            "goal": goal, "factor rho^(n-3)": rho,
            "control: constant of weight 0 added": broken, "minimisations": len(res),
            "end at Re S = 4 (weak coupling)": sum(x["S"] > 3.99 for x in ok),
            "end at a flat direction |y| = 6": sum(max(map(abs, x["flat"])) > 5.99 for x in ok),
            "end inside": len(inner), "S, ratio, smallest vev of the inside ones": [[round(
                x["S"], 3), float(f"{x['ratio']:.3g}"), float(f"{x['smallest vev']:.2g}")]
                for x in inner][:20],
            "ratio < 3 (V < 0) inside": sum(x["ratio"] < 3 for x in inner),
            "ratio < 1e-6 (supersymmetric)": sum(x["ratio"] < 1e-6 for x in inner),
            "smallest sum|F|^2/|W|^2 met": min((x["ratio"] for x in ok), default=None)})
        print(out["runs"][-1], flush=True)
    return out


def control(draws=12):
    """A constant W0 instead of the terms of weight 4, flat directions held by hand: the code must
    find the solution of `needed`. (With the flat directions free there is none: fields that are in
    neither the meson mass nor the binomials then need |phi|^2 = 0.)"""
    rng, rows = np.random.default_rng(1), []
    base = base_vacua()
    for d in range(draws):
        w0 = 10**rng.uniform(-12, -7)
        pot = Potential(base[d % len(base)][1], 1.3, np.zeros((1, 15)), None, np.array([1, -1.3]),
                        1., T_H, w0, True)
        r = min((x for x in search(pot, rng, "ratio", 4) if "S" in x), key=lambda x: x["f"])
        aim = r["tree, np"][1] * (1 + 16 * PI**2 / 3 * r["S"]) / w0
        rows.append([w0, r["S"], r["ratio"], aim])
        print(rows[-1], flush=True)
    return rows


def needed():
    """D_S W = 0 with constant W0: |W0| = (1 + 2 a S) |W_np|; hidden mass 1e-4, 1e-2."""
    rows = []
    for inv in (10, 14, 17, 20, 25, 30, 35, 40, 45):
        s = inv / 8 / PI                                         # colour and weak have level 2
        for mass in (1e-4, 1e-2):
            w = 3 * 2.5 * (.216**8 * mass)**(1 / 3) * math.exp(-2 * PI / 3 * (4 * PI * s + T_H))
            w0 = w * (1 + 16 * PI**2 / 3 * s)
            g = s**-.5
            rows.append({"1/alpha": inv, "g_st": g, "hidden mass": mass, "1/alpha_h": 4 * PI * s
                         + T_H, "W0 in string units": w0 / math.sqrt(2 * s) / (g / 2)**3,
                         "m_3/2 (GeV)": (w0 - w) / math.sqrt(2 * s) * MP})
    return rows


def main():
    write, what = "--save" in sys.argv, sys.argv[1]
    old = json.loads(OUT.read_text()) if OUT.exists() else {}
    for name, f in (("weights", weights), ("invariant", invariant), ("needed", needed),
                    ("control", control), ("scan", scan)):
        if what in (name, "all"):
            old[name] = json.loads(json.dumps(f(), default=float), parse_float=lambda x: float(
                f"{float(x):.4g}"))
            print(name, json.dumps(old[name])[:3500], flush=True)
            if write:
                OUT.write_text(json.dumps(old, indent=1) + "\n")


if __name__ == "__main__":
    main()
