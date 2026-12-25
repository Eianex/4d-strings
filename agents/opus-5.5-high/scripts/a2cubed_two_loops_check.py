# ruff: noqa: E501
"""Second, separate code for a2cubed_two_loops.py: nothing is imported from it except to compare.

Coefficients: Standard Model matrix typed from the literature; above the superpartner scale the supersymmetric
formula of Martin and Vaughn (hep-ph/9311340, eqs. 2.1-2.3 and rules of section 3): B_ab = -6 C_a^2 d_ab + 2 C_a S_a d_ab + 4 sum S_a C_b,
summed over the exact list of chiral fields of content 28 (a2cubed_check_fields.json), not over the types.
Integrator: scipy DOP853 on g_a, segment by segment. One superpartner mass only.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE FIELDS.json [OUT.json]
"""

import json
import sys
from collections import Counter
from math import exp, log, pi, sqrt

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize

SU3 = {(0, 0): (1, 0, 0), (1, 0): (3, 1 / 2, 4 / 3), (0, 1): (3, 1 / 2, 4 / 3), (1, 1): (8, 3, 3),
       (2, 0): (6, 5 / 2, 10 / 3), (0, 2): (6, 5 / 2, 10 / 3)}  # fmt: skip


def chiral(l1, l2, tw, y6):
    """b and B of one left-handed chiral multiplet in a supersymmetric theory, order (3, 2, Y)."""
    d3, s3, c3 = SU3[l1, l2]
    d2, s2, c2 = tw + 1, tw * (tw + 1) * (tw + 2) / 12, tw * (tw + 2) / 4
    y = y6 / 6
    s, c, g = [s3 * d2, s2 * d3, d3 * d2 * y * y], [c3, c2, y * y], [3, 2, 0]
    return np.array(s), np.array(
        [[4 * s[a] * c[b] + (2 * g[a] * s[a] if a == b else 0) for b in range(3)] for a in range(3)]
    )


B_SM = np.array([-7, -19 / 6, 41 / 6]), np.array(
    [[-26, 9 / 2, 11 / 6], [12, 35 / 6, 3 / 2], [44 / 3, 9 / 2, 199 / 18]]
)
HIGGS = [(0, 0, 1, 3), (0, 0, 1, -3)]
FAMILY = [(1, 0, 1, 1), (0, 1, 0, -4), (0, 1, 0, 2), (0, 0, 1, -3), (0, 0, 0, 6)]


def total(fields):
    b, m = np.array([-9.0, -6, 0]), np.diag([-54.0, -24, 0])
    for f in fields:
        u, v = chiral(*f)
        b, m = b + u, m + v
    return b, m


def light_and_pairs(path, content="content 28"):
    """Three families, one Higgs pair, and the extra fields with their number, from the exact list."""
    d = json.load(open(path, encoding="utf8"))[content]
    c, sign = Counter(), int(d["family sign (-1: Q is stored as its conjugate, flip all signs)"])
    for f in d["fields"]:
        a, b, w = f["rep"][:3]
        n = 1
        for h in f["rep"][3:]:
            n *= h + 1
        y = f["6Y"]
        c[(a, b, w, y) if sign == 1 else (b, a, w, -y)] += n
    light = Counter({f: 3 for f in FAMILY}) + Counter(HIGGS)
    if c[(0, 1, 1, 1)] >= 3 and c[(1, 0, 1, 1)] < 3:  # families stored as conjugates in colour
        light = Counter({(b, a, w, y): n for (a, b, w, y), n in light.items()})
    assert not light - c, light - c
    rest = {}
    for (a, b, w, y), n in (c - light).items():
        if (a, b, w, y) == (0, 0, 0, 0):
            continue
        kind = {(6, 1): "6", (8, 1): "8", (3, 2): "Q", (1, 3): "T", (1, 2): "L", (1, 1): "e"}.get(
            (SU3[a, b][0], w + 1), "u" if abs(y) == 4 else "d"
        )
        rest.setdefault(kind, []).extend([(a, b, w, y)] * n)
    return list(light.elements()), rest


def run(light, rest, mass, scale, y0, t0, tanb):
    """1/alpha_a at `scale`; mass: {'susy': GeV, kind: GeV or one mass for each field of the kind}."""
    g = [sqrt(4 * pi / u) for u in y0[:3]] + list(y0[3:])
    steps = []
    for k, f in rest.items():
        m = np.broadcast_to(np.atleast_1d(mass[k]), len(f)) if np.ndim(mass[k]) == 0 else mass[k]
        steps += [(log(min(u, scale)), v) for u, v in zip(m, f, strict=True)]
    steps.sort(key=lambda u: u[0])
    ts, here, on = log(mass["susy"]), t0, []

    def go(t1, susy):
        nonlocal g, here
        if t1 <= here:
            return
        b, m = total(light + on) if susy else B_SM

        def f(_, u):
            g3, g2, g1, t, bo, ta = u
            q = np.array([g3, g2, g1]) ** 2
            if susy:
                yk = np.array([4 * t**2 + 4 * bo**2, 6 * t**2 + 6 * bo**2 + 2 * ta**2,
                               26 / 3 * t**2 + 14 / 3 * bo**2 + 6 * ta**2])  # fmt: skip
                dt = 6 * t**2 + bo**2 - 16 / 3 * q[0] - 3 * q[1] - 13 / 9 * q[2]
                db = 6 * bo**2 + t**2 + ta**2 - 16 / 3 * q[0] - 3 * q[1] - 7 / 9 * q[2]
                da = 4 * ta**2 + 3 * bo**2 - 3 * q[1] - 3 * q[2]
            else:
                yk = np.array([2 * t**2 + 2 * bo**2, 1.5 * t**2 + 1.5 * bo**2 + 0.5 * ta**2,
                               17 / 6 * t**2 + 5 / 6 * bo**2 + 2.5 * ta**2])  # fmt: skip
                dt = 4.5 * t**2 + 1.5 * bo**2 + ta**2 - 8 * q[0] - 9 / 4 * q[1] - 17 / 12 * q[2]
                db = 4.5 * bo**2 + 1.5 * t**2 + ta**2 - 8 * q[0] - 9 / 4 * q[1] - 5 / 12 * q[2]
                k = 5 / 3 * q[2]  # two loops, eq. (101) of 1307.3536
                dt += (t**2 * (36 * q[0] - 12 * t**2 + 225 * q[1] / 16 + 393 * k / 80) - 108 * q[0] ** 2
                       - 5.75 * q[1] ** 2 + 1187 / 600 * k**2 + 9 * q[0] * q[1] + 19 / 15 * q[0] * k
                       - 0.45 * q[1] * k) / 16 / pi**2  # fmt: skip
                da = 2.5 * ta**2 + 3 * t**2 + 3 * bo**2 - 9 / 4 * q[1] - 15 / 4 * q[2]
            w = 16 * pi**2
            dg = np.array([g3, g2, g1]) * q / w * (b + (m @ q - yk) / w)
            return [*dg, t * dt / w, bo * db / w, ta * da / w]

        s = solve_ivp(f, (here, t1), g, method="DOP853", rtol=1e-10, atol=1e-12)
        assert s.success
        g, here = list(s.y[:, -1]), t1

    assert ts <= steps[0][0] if steps else True
    go(ts, False)
    inv = [4 * pi / g[0] ** 2 - 1 / 4 / pi, 4 * pi / g[1] ** 2 - 1 / 6 / pi]
    dr = 1 - 1 / 3 / pi / inv[0]
    g = [sqrt(4 * pi / inv[0]), sqrt(4 * pi / inv[1]), g[2], g[3] * dr * sqrt(1 + tanb**-2),
         g[4] * dr * sqrt(1 + tanb**2), g[5] * sqrt(1 + tanb**2)]  # fmt: skip
    for t, f in steps:
        go(t, True)
        on.append(f)
    go(log(scale), True)
    return np.array([4 * pi / u**2 for u in g[:3]]), g


def compare(path):
    import a2cubed_two_loops as a

    light, rest = light_and_pairs(path)
    out = {"extra fields": {k: len(v) for k, v in rest.items()}}
    b, m = total(light)
    p = np.array([[25, 24, 9 / 5], [9, 14, 11 / 5], [27 / 5, 88 / 5, 199 / 25]])  # (4.5): 2, 3, 1
    q = np.diag([1, 1, 5 / 3])
    mv = p[np.ix_([1, 0, 2], [1, 0, 2])]
    out["MSSM against (4.5)"] = float(np.abs(np.linalg.inv(q) @ m @ np.linalg.inv(q) - mv).max())
    b, m = total(light + sum(rest.values(), []))
    mod = a.Model()
    b1 = a.SM[0] + mod.b.sum(0)
    m1 = a.SM[1] - a.SM[2] + mod.bb.sum(0) - mod.gy.sum(0)
    out["all fields, b"] = b.tolist()
    out["all fields, B"] = m.tolist()
    out["two formulas, b and B"] = [float(np.abs(b - b1).max()), float(np.abs(m - m1).max())]
    out["Standard Model matrix"] = float(np.abs(B_SM[1] - a.SM[1]).max())
    # integration: 600 random points of the box and the vertices of the window
    rng = np.random.default_rng(6810)
    zs = []
    for _ in range(600):
        x = rng.uniform(8, 12)
        hi = np.minimum(mod.hi, a.Model.end(x))
        hi[0] = log(1e5)
        lo = np.array([mod.lo[0], *np.maximum(mod.lo[1:], log(1e5))])  # superpartners lightest
        zs.append([x, *(lo + (hi - lo) * rng.random(len(hi)))])
    best = mod.solve()[1]
    vert = [mod.solve(s * c, best)[1] for c in np.eye(len(best)) for s in (1, -1)]
    for tag, pts in (("random points", zs), ("window vertices", vert)):
        d = skipped = 0
        for z in pts:
            mass = dict(zip(mod.names, np.exp(z[1:]), strict=True))
            end = exp(a.Model.end(z[0]))
            if not mod.run(np.array([log(end)]), np.array(z[1:]), full=True)[1].min() >= 3:
                skipped += 1  # some alpha above 1/3 on the way
                continue
            two, _ = run(light, rest, mass, end, mod.y0, mod.t0, mod.tanb)
            one = mod.run(np.array([log(end)]), np.array(z[1:]))[0, :3]
            d = max(d, float(np.abs(one - two).max()))
        out[f"largest difference in 1/alpha, {tag}"] = d
        out[f"{tag}: used, skipped because some alpha > 1/3"] = [len(pts) - skipped, skipped]
    # extremes of the window with another optimiser, on the second integrator
    n = len(best)

    def f(z):
        mass = dict(zip(mod.names, np.exp(np.minimum(z[1:], a.Model.end(z[0]))), strict=True))
        inv, _ = run(light, rest, mass, exp(a.Model.end(z[0])), mod.y0, mod.t0, mod.tanb)
        return inv - mod.k * z[0] - mod.shift

    ext = {}
    for i in range(n):
        for s in (1, -1):
            good = []
            for _ in range(3):
                z0 = best + rng.normal(0, 0.3, n)
                r = minimize(lambda z, s=s, i=i: s * z[i], z0, method="SLSQP",
                             constraints=[{"type": "eq", "fun": f},
                                          {"type": "ineq", "fun": lambda z: a.Model.end(z[0]) - z[1:]}],
                             bounds=[(1, 40), *((u, 60) for u in mod.lo)],
                             options={"maxiter": 200, "ftol": 1e-9})  # fmt: skip
                if np.abs(f(r.x)).max() < 1e-4:
                    good.append(s * r.x[i])
            ext.setdefault((["x", *mod.names])[i], []).append(s * min(good) if good else None)
    w = mod.window()
    out["window, linear programmes"] = w
    out["window, SLSQP"] = {k: [u / (1 if k == "x" else log(10)) for u in v] for k, v in ext.items()}
    out["largest difference of the extremes"] = {
        k: max(abs(u - v) for u, v in zip(w[k], out["window, SLSQP"][k], strict=True)) for k in w
    }
    return out


def published():
    import a2cubed_two_loops as a

    out = {}
    m = a.Model(content={}, susy=False, start=a.inputs(0.1184, 173.34, 80.384))
    y = m.run(np.array([log(1.2209e19)]), np.zeros((1, 0)))[0]
    v = [*np.sqrt(4 * pi / y[:3]) * [1, 1, sqrt(5 / 3)], y[3]]
    out["1307.3536 eq. 61 (g3, g2, g1, y_t)"] = {"ours": v, "there": [0.4873, 0.5055, 0.6154, 0.3825]}
    for tag, c, there in (("MSSM", {}, 2.4e16), ("5 + 5bar", {"d": 1, "L": 1}, 2.65e16),
                          ("10 + 10bar", {"Q": 1, "u": 1, "e": 1}, 8.3e16)):  # fmt: skip
        m = a.Model(content=c, start=a.inputs(0.1176, 173.1, 80.398))
        t = np.linspace(log(1e15), log(1e18), 3000)
        y = m.run(t, np.full((len(t), len(m.items)), log(600.0)))[:, :3]
        i = int(np.argmax(y[:, 2] * 0.6 < y[:, 1]))
        out[f"0910.2732 {tag}"] = {"ours": exp(t[i]), "there": there, "1/alpha_(3,2) there": y[i, :2].tolist()}  # fmt: skip
    return out


if __name__ == "__main__":
    res = {"published cases": published(), "content 28": compare(sys.argv[1])}
    print(json.dumps(res, indent=1))
    if len(sys.argv) > 2:
        with open(sys.argv[2], "w", encoding="utf8", newline="\n") as fo:
            json.dump(res, fo, indent=1)
            fo.write("\n")
