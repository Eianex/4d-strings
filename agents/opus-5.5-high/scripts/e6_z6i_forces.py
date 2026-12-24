"""Do the three measured forces come out in the Z6-I spectra without supersymmetry? (z6i-forces)

`content`  massless multiplets of SU(3) x SU(2) x U(1)_Y (irreducible, by peeling of highest
           weights) of a row of data/e6_z6i_yukawa_orders.json: left-handed fermions, scalars and
           charged vectors, plus the total b_a of the full spectrum from the charges alone.
`Runs`     linear programme for the logs x_t = sum over copies of ln(M_s/M) / 2 pi of each type:
               1/alpha_i(M_s) = 1/alpha_i(M_Z) - SM running + shift - sum_t b_t,i x_t = inv
           for i = (1, 2, 3), M_s = 5.27e17 GeV sqrt(8 pi / inv), 0 <= x_t <= N_t X. At one loop
           only the sum of the logs of equal charges matters, so splitting them never helps.
`twoloop`  the same with two-loop gauge terms (no Yukawas except a fixed top term).
Rules in reports/z6i-forces.md. Convention: b = -11/3 V + 2/3 F + 1/3 S, alpha_1 with k = 5/3.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE content C.json
     ... tables C.json | more C.json MORE.json | final C.json MORE.json THRESHOLDS.json OUT.json
"""

import json
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import linprog

ORDERS = Path(__file__).resolve().parents[1] / "data" / "e6_z6i_yukawa_orders.json"
MZ, AEM, S2, A3 = 91.19, 1 / 127.93, .23122, .118
UP = np.array([.6 * (1 - S2) / AEM, S2 / AEM, 1 / A3])
SM = np.array([41 / 10, -19 / 6, -7])
LOW = 1e3
NAMES = {(0, 1, 2, 1): "Q", (1, 0, 1, -4): "u", (1, 0, 1, 2): "d", (0, 0, 2, -3): "L",
         (0, 0, 1, 6): "e", (0, 0, 3, 0): "T", (1, 1, 1, 0): "O", (0, 1, 2, -5): "X"}


def bar(t):
    return t[1], t[0], t[2], -t[3]


def name(t):
    return NAMES.get(t) or NAMES.get(bar(t)) or str(max(t, bar(t)))


def dims(t):
    p, q, d, y = t
    d3 = (p + 1) * (q + 1) * (p + q + 2) // 2
    c3 = (p * p + q * q + p * q + 3 * p + 3 * q) / 3
    return d3, d, c3, (d * d - 1) / 4, (y / 6)**2 * .6


def index(t):
    """Sum of the squared charges over a multiplet: Dynkin indices (g1 with 3/5)."""
    d3, d2, c3, c2, y2 = dims(t)
    return np.array([y2 * d3 * d2, c2 * d3 * d2 / 3, c3 * d3 * d2 / 8])


def beta2(t, kind):
    """Two-loop b_ij of one type: pair R + Rbar (or one real multiplet) of fermions, or scalars."""
    d3, d2, c3, c2, y2 = dims(t)
    s, cas, cg = index(t), np.array([y2, c2, c3]), np.array([0., 2, 3])
    k = .5 if t == bar(t) else 1.
    return k * (4 * np.outer(s, cas) + (20 / 3 if kind == "F" else 2 / 3) * np.diag(s * cg))


def su3_weights(p, q):
    """Weights (Dynkin labels) of SU(3) (p, q) with multiplicity."""
    out = Counter()
    for m13 in range(q, p + q + 1):
        for m23 in range(0, q + 1):
            for m in range(m23, m13 + 1):
                n = [m, m13 + m23 - m, p + 2 * q - m13 - m23]
                out[n[0] - n[1], n[1] - n[2]] += 1
    return out


def peel(weights):
    """Counter of irreps (p, q, 2T + 1, 6Y) of a Counter of weights (l1, l2, 2T3, 6Y)."""
    w, out = Counter(weights), Counter()
    w[0, 0, 0, 0] += 10**6                                    # singlets are not counted
    while True:
        w = +w
        if not w:
            return out
        t = max(w, key=lambda t: (2 * t[0] * t[0] + 2 * t[1] * t[1] + 2 * t[0] * t[1], t[2]))
        t = max((x for x in w if x[0] >= 0 and x[1] >= 0 and x[2] >= 0), key=lambda t: (
            t[0]**2 + t[1]**2 + t[0] * t[1], t[2]))
        n = w[t]
        out[t[0], t[1], t[2] + 1, t[3]] += n
        for (a, b), m in su3_weights(t[0], t[1]).items():
            for j in range(-t[2], t[2] + 1, 2):
                w[a, b, j, t[3]] -= n * m
                assert w[a, b, j, t[3]] >= 0, (t, a, b, j)


def content(row):
    import e6_z6i_rank as rk
    import e6_z6i_scan as sc
    import e6_z6i_states as st
    import e6_z6i_yukawa as yk
    m = st.Model(row)
    roots = rk.roots_of(m)
    out, seen = [], set()
    want = [r["pairs"] for r in row["readings"] if r["pass"]]
    s = m.s
    r0 = np.round(2 * s["r"][:, 0]).astype(int)
    for frame, sign in rk.frames(m, roots):
        a, b, w, f = frame
        q = s["q"]
        lab = np.stack([2 * q @ a, 2 * q @ b, 2 * q @ w], 1)
        y = 6 * q @ f - 4 * lab[:, 0] - 2 * lab[:, 1] - 3 * lab[:, 2]
        lab = np.hstack([lab, y[:, None]])
        assert np.abs(lab - np.round(lab)).max() < 1e-3        # no fractional charge
        lab = np.round(lab).astype(int)
        for sg in (sign, -sign):
            left = Counter(map(tuple, lab[r0 == sg].tolist()))
            irr = peel(left)
            net = {name(t): irr[t] - irr[bar(t)] for t in irr if t != bar(t) and t in NAMES}
            if net.get("Q") == 3:
                break
        assert net.get("Q") == 3, net
        pairs = {k: min(irr[t], irr[bar(t)]) for t, k in NAMES.items() if k in "QudLe"}
        old = {k: left[(*yk.FERMIONS[k + "b"][0], yk.FERMIONS[k + "b"][1])] for k in "QudLe"}
        if old not in want:                                    # counts of weights, as in the table
            continue
        zero = np.zeros(4, int)
        res = {"frame": [np.round(x, 12).tolist() for x in frame], "pairs": pairs,
               "fermions": sorted([list(map(int, t)), n] for t, n in irr.items()
                                   if t != (0, 0, 1, 0)),
               "scalars": sorted([list(map(int, t)), n] for t, n in peel(Counter(
                   map(tuple, lab[r0 == 0].tolist()))).items() if t != (0, 0, 1, 0))}
        rl = np.stack([2 * roots @ a, 2 * roots @ b, 2 * roots @ w], 1)
        ry = 6 * roots @ f - 4 * rl[:, 0] - 2 * rl[:, 1] - 3 * rl[:, 2]
        rl = np.round(np.hstack([rl, ry[:, None]])).astype(int)
        v = Counter(map(tuple, rl.tolist()))
        v[tuple(zero)] += 3                                    # Cartan of SU(3) x SU(2)
        v = peel(v)
        for t in ((1, 1, 1, 0), (0, 0, 3, 0)):
            assert v[t] >= 1
            v[t] -= 1
        res["vectors"] = sorted([list(map(int, t)), n] for t, n in (+v).items()
                                if t != (0, 0, 1, 0))
        # b_a of the whole spectrum from the charge sums: directions of the three forces
        yv = f - (4 * a + 2 * b) / 3 - w
        gen = [(yv, .6), (w, 1.), (a, 1.)]                     # Y; T3 = q.w; T of colour = q.a
        c = {1: 1 / 3, 0: 1 / 6, 2: -11 / 6}                   # full lists (both halves)
        res["b"] = [float(sum(n * k * ((q[np.abs(r0) == h] @ x)**2).sum() for h, n in c.items()
                              )) for x, k in gen]
        res["k"] = [float(1 / (2 * (x @ x))) for x, _ in gen]
        # b of every nonabelian factor
        fac = []
        for rank, n, lev, x in sc.components(roots):
            e = x[0] / (x[0] @ x[0])                          # q.e = half integers
            fac.append([f"{sc.label(rank, n)}_{lev}", float(sum(k * ((q[np.abs(r0) == h] @ e)**2
                        ).sum() for h, k in c.items())),
                        float(sum(k * ((q[np.abs(r0) == h] @ e)**2).sum()
                              for h, k in c.items() if h)),
                        "colour" if np.abs(x - a).max(1).min() < 1e-4 else
                        "weak" if np.abs(x - w).max(1).min() < 1e-4 else "hidden"])
        res["factors"] = fac
        key = json.dumps([res[k] for k in ("fermions", "scalars", "vectors")])
        if key not in seen:
            seen.add(key)
            out.append(res)
    return out


def main_content(path):
    rows = json.loads(ORDERS.read_text())["models"]
    out, t0 = {}, time.time()
    for r in rows:
        if any(x["pass"] for x in r["readings"]):
            c = content(r)
            out[r["n"]] = {"group": r["group"], "readings": c}
            t = c[0]
            print(r["n"], r["group"], len(c), t["pairs"], [name(tuple(x)) + f" {n}" for x, n in
                  t["fermions"]], "V", t["vectors"], "b", np.round(t["b"], 3), "k", t["k"],
                  round(time.time() - t0), flush=True)
            Path(path).write_text(json.dumps(out))


# ------------------------------------------------------------------ the fit

FAMILY = {"Q": 3, "u": 3, "d": 3, "L": 3, "e": 3}


def types(c):
    """({fermion type: (copies, b of one)}, {scalar type: ...}, {vector type: ...}) above the
    Standard Model; a type is a pair R + Rbar or one real multiplet."""
    out = []
    for key, k in (("fermions", 1 / 3), ("scalars", 1 / 6), ("vectors", -7 / 2)):
        irr = {tuple(t): n for t, n in c[key]}
        d = {}
        for t, n in irr.items():
            if t == bar(t):
                d[name(t)] = [n * (2 if key == "fermions" else 1), k * index(t), t]
            elif name(t) not in d:
                m = min(n, irr.get(bar(t), 0))
                assert abs(n - irr.get(bar(t), 0)) == (FAMILY.get(name(t), 0) if key == "fermions"
                                                       else 0), (t, n)
                f = 4 if key == "fermions" else 2               # left-handed list: both helicities
                if m:
                    d[name(t)] = [m, f * k * index(t), t]
        for x in d.values():                                    # real fermions: one Weyl = 2 lists
            if key == "fermions" and x[2] == bar(x[2]):
                x[0], x[1] = x[0] // 2, 2 * x[1]
        out.append({n: (x[0], x[1], x[2]) for n, x in d.items()})
    out[1]["L"] = (out[1]["L"][0] - 1, *out[1]["L"][1:])        # one Higgs doublet stays light
    return out


def check_b(c):
    """b of the content (with SM, all light) minus b from the charges."""
    f, s, v = types(c)
    tot = SM + sum(n * b for d in (f, s) for n, b, _ in d.values())
    tot = tot + sum(n * b * (22 / 21) for n, b, _ in v.values())     # without the eaten scalar
    return np.abs(tot - np.array(c["b"])).max()


def above(inv):
    """(M_s, ln(M_s / 1 TeV) / 2 pi, 1/alpha of the Standard Model alone at M_s)."""
    ms = 5.27e17 * np.sqrt(8 * np.pi / inv)
    return ms, np.log(ms / LOW) / 2 / np.pi, UP - SM * np.log(ms / MZ) / 2 / np.pi


def fit(d, shift=(0, 0, 0), tol=0., goal="low", grid=None, light=False):
    """Best solution over inv = 1/alpha(M_s). d = {type: (copies, b)}. goal `low`: the lightest mass
    as heavy as possible; `spread`: smallest ratio between the mean masses of the types; `count`:
    fewest multiplets below M_s / 10. None if there is no solution."""
    from scipy.optimize import LinearConstraint, milp
    names = list(d)
    n = np.array([d[t][0] for t in names], float)
    b = np.array([d[t][1] for t in names]).T                    # 3 x types
    best = None
    for inv in np.arange(2., 46., .5) if grid is None else grid:
        ms, x, z = above(inv)
        rhs = z + np.array(shift) - inv                         # b.x = rhs (+- tol on 1 and 3)
        m = len(n)
        if goal == "low":                                      # variables x_t, top
            c = np.r_[np.zeros(m), 1.]
            a = np.vstack([np.hstack([np.diag(1 / n), -np.ones((m, 1))])])
            ub, hi = np.zeros(m), np.r_[n * x, x]
        elif goal == "spread":                                 # x_t / n_t in [lo, hi]
            c = np.r_[np.zeros(m), -1., 1.]
            a = np.vstack([np.hstack([np.diag(1 / n), np.zeros((m, 1)), -np.ones((m, 1))]),
                           np.hstack([-np.diag(1 / n), np.ones((m, 1)), np.zeros((m, 1))])])
            ub, hi = np.zeros(2 * m), np.r_[n * x, x, x]
        else:                                                  # x_t, light copies n_t
            r = np.log(10) / 2 / np.pi
            c = np.r_[np.zeros(m), np.ones(m)]
            a = np.hstack([np.eye(m), -np.eye(m) * (x - r)])
            ub, hi = n * r, np.r_[n * x, n]
        k = len(c) - m
        eq = np.hstack([b, np.zeros((3, k))])
        w = np.array([tol, 0, tol])
        if goal == "count":
            r = milp(c, constraints=[LinearConstraint(a, -np.inf, ub), LinearConstraint(
                eq, rhs - w - 1e-9, rhs + w + 1e-9)], bounds=(np.zeros(m + k), hi),
                integrality=np.r_[np.zeros(m), np.ones(m)])
        else:
            r = linprog(c, np.vstack([a, eq, -eq]), np.r_[ub, rhs + w + 1e-9, -rhs + w + 1e-9],
                        bounds=list(zip(np.zeros(m + k), hi, strict=True)))
        if r.x is not None and (best is None or r.fun < best["goal"] - 1e-9):
            v = r.x[:m]
            best = {"goal": float(r.fun), "inv": float(inv), "M_s": float(ms), "masses": {
                t: float(ms * np.exp(-2 * np.pi * y / q)) for t, y, q in zip(names, v, n,
                                                                            strict=True)}}
            if goal == "count":
                best["light"] = {t: int(round(y)) for t, y in zip(names, r.x[m:], strict=True)
                                 if y > .5}
    return best


SM2 = np.array([[199 / 50, 27 / 10, 44 / 5], [9 / 10, 35 / 6, 12], [11 / 10, 9 / 2, -26]])
TOP = np.array([17 / 10, 3 / 2, 2])


def run_up(steps, ms, loops=2):
    """1/alpha_i(M_s) from the measured values; steps = [(mass, b, b_ij)] of the extra matter.
    Returns (values at M_s, smallest value on the way for each force)."""
    steps = sorted(steps, key=lambda x: x[0])

    def rhs(t, z, b, b2):
        a = 1 / z[:3]
        y2 = z[3]
        da = -(b + (loops > 1) * (b2 @ a / (4 * np.pi) - TOP * y2 / (16 * np.pi**2))) / 2 / np.pi
        g = 4 * np.pi * a
        dy = y2 / (8 * np.pi**2) * (4.5 * y2 - 8 * g[2] - 9 / 4 * g[1] - 17 / 20 * g[0])
        return np.r_[da, dy]

    def weak(t, z, b, b2):
        return z[:3].min() - .5
    weak.terminal = True
    z, t = np.r_[UP, .97**2], np.log(MZ)
    b, b2, low = SM.copy(), SM2.copy(), UP.copy()
    for m, x, x2 in [*steps, (ms, 0, 0)]:
        t1 = np.log(min(max(m, MZ), ms))
        if t1 > t:
            r = solve_ivp(rhs, (t, t1), z, args=(b, b2), rtol=1e-7, atol=1e-9, events=weak)
            z, low = r.y[:, -1], np.minimum(low, r.y[:3].min(1))
            if r.status == 1:
                return None, np.exp(r.t[-1])
            t = t1
        b, b2 = b + x, b2 + x2
    return z[:3], low


def steps_of(d, masses, kind="F"):
    return [(masses[t], n * b, n * beta2(q, kind)) for t, (n, b, q) in d.items() if t in masses]


def twoloop(d, goal="spread", rounds=6, extra=(0, 0, 0)):
    """`fit` with the two-loop shift of the solution itself. Returns (fit, shift, residual)."""
    shift = np.zeros(3)
    for _ in range(rounds):
        r = fit(d, shift + np.array(extra), goal=goal, grid=np.arange(4., 46., .25))
        if r is None:
            return None, shift, None
        st = steps_of(d, r["masses"])
        z2, z1 = run_up(st, r["M_s"])[0], run_up(st, r["M_s"], 1)[0]
        if z2 is None or z1 is None:
            return None, shift, None
        new = z2 - z1
        res, shift = np.abs(new - shift).max(), .5 * (shift + new) if _ else new
    return r, shift, res


def orders(row):
    """{type: list of mass orders of its copies (4 = more than 3)} from the table of ranks."""
    r = next(x for x in row["readings"] if x["pass"])["detail"]["ranks"]
    out = {}
    for t, v in r.items():
        low = [v[0], v[1] - v[0], v[2] - v[1], v[4] - v[2]]
        out[t] = [i + 1 for i, k in enumerate(low) for _ in range(k)]
    return out


def one_number(d, order, delta=(0., 0., 0.), eps=None):
    """Test D: masses M_s eps^order, one eps. Best eps by max(|D2|, |D3|), scalars at M_s."""
    best = None
    for e in np.exp(np.arange(-14., -.05, .05)) if eps is None else [eps]:
        inv = 35.
        for _ in range(40):
            ms, _, z = above(inv)
            for t, (n, b, _) in d.items():
                assert len(order[t]) == n, (t, n, order[t])
                for k in order[t]:
                    z = z - b * min(np.log(ms / LOW), -k * np.log(e)) / 2 / np.pi
            z = z + np.array(delta)
            if z[1] < 2 or z[0] < 2 or z[2] < 1:
                break
            inv = .5 * (inv + z[1])
        else:
            m = max(abs(z[0] - z[1]), abs(z[0] - z[2]))
            if best is None or m < best["miss"]:
                best = {"miss": float(m), "eps": float(e), "1/alpha": z.tolist(), "M_s": float(ms)}
    return best


TWO = np.array([-.35, -1.05, -.65])                             # typical two-loop shift of the fits


def coefficients(d, order, shift=TWO):
    """Smallest c such that masses k_t eps^order M_s, 1/c <= k_t <= c for each type, fit the three
    forces for some eps (scalars at M_s): (c, eps, {type: k_t}), or None."""
    names, best = list(d), None
    n = np.array([d[t][0] for t in names], float)
    b = np.array([d[t][1] for t in names]).T
    for le in np.arange(.25, 12., .25):
        for inv in np.arange(16., 37., 1.):
            ms, x, z = above(inv)
            x0 = np.array([sum(min(x, k * le / 2 / np.pi) for k in order[t]) for t in names])
            # x_t = x0_t + n_t s_t, |s_t| <= c, 0 <= x_t <= n_t x
            a = np.vstack([np.hstack([np.eye(len(n)), -np.ones((len(n), 1))]),
                           np.hstack([-np.eye(len(n)), -np.ones((len(n), 1))])])
            r = linprog(np.r_[np.zeros(len(n)), 1.], a, np.zeros(2 * len(n)),
                        np.hstack([b * n, np.zeros((3, 1))]), z + shift - inv - b @ x0,
                        bounds=[*zip(-x0 / n, x - x0 / n, strict=True), (0, None)])
            if r.x is not None and (best is None or r.fun < best[0]):
                best = r.fun, np.exp(-le), {t: float(np.exp(-2 * np.pi * y)) for t, y in
                                            zip(names, r.x[:-1], strict=True)}
    return best and (float(np.exp(2 * np.pi * best[0])), float(best[1]), best[2])


def one_sided(d, order, eps, shift=TWO):
    """Smallest c such that masses M_t <= c eps^order M_s (geometric mean of each type, any lower
    value allowed because the orders are lower bounds) fit the three forces; scalars at M_s."""
    n = np.array([y[0] for y in d.values()], float)
    b = np.array([y[1] for y in d.values()]).T
    best = None
    for inv in np.arange(4., 46., .25):
        _, x, z = above(inv)
        x0 = np.array([sum(min(x, -k * np.log(eps) / 2 / np.pi) for k in order[t]) for t in d])
        a = np.hstack([-np.eye(len(n)), -n[:, None]])            # x_t >= x0_t - n_t s
        r = linprog(np.r_[np.zeros(len(n)), 1.], a, -x0, np.hstack([b, np.zeros((3, 1))]),
                    z + shift - inv, bounds=[*[(0, y * x) for y in n], (0, None)])
        if r.x is not None and (best is None or r.fun < best):
            best = r.fun
    return None if best is None else float(np.exp(2 * np.pi * best))


def missing(d, shift=TWO):
    """Smallest t such that |1/alpha_i - inv| <= t for the three forces at M_s, any masses."""
    n = np.array([y[0] for y in d.values()], float)
    b = np.array([y[1] for y in d.values()]).T
    best, one = np.inf, np.ones((3, 1))
    for inv in np.arange(4., 46., .25):
        _, x, z = above(inv)
        r = linprog(np.r_[np.zeros(len(n)), 1.], np.vstack([np.hstack([b, -one]),
                    np.hstack([-b, -one])]), np.r_[z + shift - inv, inv - z - shift],
                    bounds=[*[(0, y * x) for y in n], (0, None)])
        best = min(best, r.fun)
    return float(best)


def ratio(d, up, down, shift=TWO):
    """Smallest value over all the fits of (mean mass of `up`) / (mean mass of `down`)."""
    names, best = list(d), None
    n = np.array([d[t][0] for t in names], float)
    b = np.array([d[t][1] for t in names]).T
    c = np.array([(t == down) / d[t][0] - (t == up) / d[t][0] for t in names])
    for inv in np.arange(6., 46., .25):
        _, x, z = above(inv)
        r = linprog(c, A_eq=b, b_eq=z + shift - inv, bounds=[(0, y * x) for y in n])
        if r.x is not None and (best is None or r.fun < best):
            best = r.fun
    return None if best is None else float(np.exp(2 * np.pi * best))


def sextet_order(row, frame, sign_net=3):
    """Lowest order of the mass term of the colour sextets (highest weights), 4 = more than 3."""
    import e6_z6i_states as st
    import e6_z6i_yukawa as yk
    m = st.Model(row)
    w = tuple(np.array(x) for x in frame)
    for sign in (1, -1):
        o = yk.Orders(m, w, sign)
        if len(o.f["Q"]) - len(o.f["Qb"]) == sign_net:
            break
    f = np.round(2 * m.s["r"][:, 0]).astype(int) == sign
    out = []
    for lab in ((2, 0, 0), (0, 2, 0)):
        for i in np.flatnonzero(f & (o.lab == lab).all(1)):
            for j in np.flatnonzero(f & (o.lab == -np.array(lab)).all(1) & (np.abs(o.y + o.y[i])
                                                                            < 1e-3)):
                k = o.lowest((i, j), (), 3, 1)
                out.append(4 if k is None else k)
    return min(out)


def orders_of(row, c, f):
    """Orders of every fermion type of `types`, sextets apart."""
    o = orders(row)
    for t in f:
        if t not in o:
            k = sextet_order(row, c["frame"])
            o[t] = [k] * f[t][0]
            o["d"] = o["d"][:]
            for _ in range(f[t][0]):                              # its d-like weight was counted
                o["d"].remove(min(o["d"], key=lambda y: (abs(y - k), -y)))
    return o


def main_more(path, out):
    """Tests C (one mass for all), D and E, and the two-loop fits."""
    rows = {r["n"]: r for r in json.loads(ORDERS.read_text())["models"]}
    data = json.loads(Path(path).read_text())
    res = {}
    for n, x in data.items():
        c = x["readings"][0]
        f, s, v = types(c)
        f = {t: y for t, y in f.items() if y[0]}
        o = orders_of(rows[int(n)], c, f)
        r = {"orders": o, "D": one_number(f, o)}
        fit2, shift, resid = twoloop(f)
        r["two loops"] = {"fit": fit2, "shift": shift.tolist(), "residual": resid}
        ms = above(25.)[0]
        z, low = run_up(steps_of(f, dict.fromkeys(f, 1e3)), ms)
        r["E all pairs at 1 TeV"] = (float(low) if z is None else z.tolist())
        fs = steps_of(f, dict.fromkeys(f, 1e3)) + steps_of(s, dict.fromkeys(s, 1e3), "S")
        z, low = run_up(fs, ms)
        r["E with scalars"] = float(low) if z is None else z.tolist()
        r["factors"] = c["factors"]
        res[n] = r
        d = r["D"]
        print(n, x["group"], "| D", d and f"{d['miss']:.2f} eps {d['eps']:.3f}", {t: Counter(y) for
              t, y in o.items()}, "| 2 loops", fit2 and f"{np.exp(2*np.pi*fit2['goal']):.1e} " +
              " ".join(f"{t} {m:.0e}" for t, m in fit2["masses"].items()), np.round(shift, 2),
              resid, "| E", r["E all pairs at 1 TeV"], r["E with scalars"], "|",
              [(y[0], round(y[1], 2), round(y[2], 2), y[3]) for y in c["factors"]], flush=True)
        Path(out).write_text(json.dumps(res))


def final(content, more, thr, out):
    """Two-loop fits without and with the exact thresholds, checked by running up again."""
    data, res = json.loads(Path(content).read_text()), {}
    old, th = (json.loads(Path(x).read_text()) for x in (more, thr))
    for n, t in th.items():
        f = {k: y for k, y in types(data[n]["readings"][0])[0].items() if y[0]}
        delta = np.array(t["Delta"]) / 4 / np.pi
        r = {"delta(1/alpha)": delta.tolist(), "D2, D3 of the thresholds": [
            float(delta[0] - delta[1]), float(delta[0] - delta[2])]}
        # the common part of delta only redefines g: keep the differences to the weak force
        dd = delta - delta[1]
        r["D"] = [one_number(f, old[n]["orders"], x) for x in (TWO, TWO - dd)]
        r["missing"] = [missing(f, x) for x in (TWO, TWO - dd)]
        for name_, e in (("no thresholds", np.zeros(3)), ("thresholds", -dd)):
            for goal in ("spread", "low"):
                y, shift, resid = twoloop(f, goal, 8, e)
                if y is None:
                    r[name_, goal] = None
                    continue
                z, low = run_up(steps_of(f, y["masses"]), y["M_s"])
                r[name_, goal] = {**y, "g_st": y["M_s"] / 5.27e17, "check 1/alpha - inv": (
                    z + e - y["inv"]).tolist(), "smallest 1/alpha": low.tolist()}
        res[n] = {k if isinstance(k, str) else ", ".join(k): v for k, v in r.items()}
        print(n, data[n]["group"], "delta", delta.round(3), "D2, D3", np.round(
            r["D2, D3 of the thresholds"], 3), "D", [round(x["miss"], 1) for x in r["D"]],
            "missing", np.round(r["missing"], 2), flush=True)
        for k, v in r.items():
            if not isinstance(k, str):
                print("    ", *k, v and (
                      f"{np.exp(2 * np.pi * v['goal']):.1e}", f"g {v['g_st']:.2f}",
                      " ".join(f"{a} {m:.1e}" for a, m in v["masses"].items()),
                      np.round(v["check 1/alpha - inv"], 3), np.round(v["smallest 1/alpha"], 1)))
        Path(out).write_text(json.dumps(res))


def main_tables(path):
    rows = {r["n"]: r for r in json.loads(ORDERS.read_text())["models"]}
    data = json.loads(Path(path).read_text())
    out = {}
    for n, x in data.items():
        c = x["readings"][0]
        f, s, v = types(c)
        assert check_b(c) < 1e-3, check_b(c)
        every = {**{f"f {t}": y for t, y in f.items()}, **{f"s {t}": y for t, y in s.items()},
                 **{f"v {t}": y for t, y in v.items()}}
        every = {t: y for t, y in every.items() if y[0]}
        r = {"A": fit(every), "A, tolerance 1": fit(every, tol=1.), "B": fit(f), "B, tolerance 1":
             fit(f, tol=1.), "spread": fit(f, goal="spread"), "count": fit(f, goal="count")}
        r["count with scalars"] = fit(every, goal="count")
        out[n] = r
        o = lambda y: "NO" if y is None else ""               # noqa: E731
        print(n, x["group"], "| A", o(r["A"]) or f"{min(r['A']['masses'].values()):.1e}",
              "| B", o(r["B"]) or f"{min(r['B']['masses'].values()):.1e} inv {r['B']['inv']}",
              o(r["B, tolerance 1"]),
              "| spread", o(r["spread"]) or f"{np.exp(2 * np.pi * r['spread']['goal']):.1e} "
              + " ".join(f"{t} {m:.0e}" for t, m in r["spread"]["masses"].items()),
              "| count", o(r["count"]) or (r["count"]["goal"], r["count"]["light"]),
              "with scalars", r["count with scalars"] and (r["count with scalars"]["goal"],
              r["count with scalars"]["light"]), flush=True)
    del rows
    return out


if __name__ == "__main__":
    if sys.argv[1] == "content":
        main_content(sys.argv[2])
    elif sys.argv[1] == "tables":
        main_tables(sys.argv[2])
    elif sys.argv[1] == "more":
        main_more(*sys.argv[2:])
    elif sys.argv[1] == "final":
        final(*sys.argv[2:])
