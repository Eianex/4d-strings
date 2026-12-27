# ruff: noqa: E501
r"""From a zero of F and D, along the zeros, towards vevs whose pair masses make the three forces meet (task relations-3).

The free directions of the vacuum are CHOSEN here: this asks whether the forces can be met on the set, it predicts nothing.  Zero of m13_zero.py (exact cubic sizes with M13_SIZES, drawn numbers above),
masses of relations3_point.py; the logarithm of a mass is linear in the logarithms of the vevs, so each step is a linear programme on the tangent space of the zeros, then Newton.
Run: M13_SIZES=KEY python FILE LABELS.pkl SETS.jsonl LINE DEGREE MORE STARTS OUT.json 'PATTERN' M_S STEPS [SEED] [ROOF] [FLOOR]     ROOF: largest vev allowed (0.4); STARTS may be a file of m13_zero.py, whose first zero is used
"""

import json
import sys
import time

import a2cubed_rank_tests as rt
import controlled_sets_zero as cz
import m1_m4_vacuum as mv
import m13_zero
import mpmath as mp
import numpy as np
from m13_point import GROW
from relations3_order9 import D, E, L, Q, U
from relations3_point import KIND, forces
from scipy.optimize import (
    Bounds,
    LinearConstraint,
    least_squares,
    linear_sum_assignment,
    linprog,
    milp,
)

TY = {"Q": Q, "u": U, "d": D, "e": E, "L": L, "W": (0, 0, 2, 0), "8": (1, 1, 0, 0)}
B = {k: np.array(rt.db(t), float).reshape(-1) / 2 / np.pi for k, t in TY.items()}


class Masses:
    """Matched pairs with their largest product: (kind, log mass, exponents)."""

    def __init__(self, m, on, light, most=30):
        from generic_count_lib import inside
        self.m, self.on, self.light, self.most = m, on, light, most
        st = {}
        for j, t in enumerate(m.type):
            st.setdefault(t, []).append(j)
        b, self.mats = m.lattice(on), {}
        for name, a, x in KIND:
            if a in st and x in st:
                self.mats[name] = [[None if (a == x and i != k) or not inside(b, m.t - m.x[i] - m.x[k]) else (tuple(m.x[i] + m.x[k]), tuple(m.c.r[i] + m.c.r[k])) for k in st[x]] for i in st[a]]
        self.pool = {}                                                       # products met so far, by pair of labels

    def exact(self, key, logs):
        m, n = self.m, len(self.on)
        mod = np.array(m.mod)
        k = np.flatnonzero(mod > 0)
        a = np.zeros((len(mod) + 3, n + len(k)))
        a[: len(mod), :n] = np.array(m.x[self.on]).T
        a[k, n + np.arange(len(k))] = mod[k]
        a[len(mod) :, :n] = m.c.r[self.on].T
        r, top = (m.t - np.array(key[0])).astype(float), -6 - np.array(key[1])
        s = milp(np.r_[-(logs + GROW), np.zeros(len(k))], constraints=LinearConstraint(a, np.r_[r, np.full(3, -np.inf)], np.r_[r, top]), integrality=np.ones(n + len(k)),
                 bounds=Bounds(np.r_[np.zeros(n), np.full(len(k), -1e4)], np.r_[np.full(n, self.most), np.full(len(k), 1e4)]), options={"time_limit": 20})
        return None if s.x is None else np.round(s.x[:n]).astype(int)

    def __call__(self, logs, full=True):
        out = []
        for name, mat in self.mats.items():
            for key in {k for r in mat for k in r if k is not None}:
                if full or key not in self.pool:
                    e = self.exact(key, logs)
                    p = self.pool.setdefault(key, [])
                    if e is not None and not any(np.array_equal(e, q) for q in p):
                        p.append(e)
            val = {k: max(((float(e @ logs + GROW * (e.sum() - 1)), i) for i, e in enumerate(self.pool[k])), default=None) for r in mat for k in r if k is not None}
            cost = np.array([[-(val[k][0] if k is not None and val[k] else -1e3) for k in r] for r in mat])
            u, v = linear_sum_assignment(cost)
            got = sorted(((-cost[i, j], self.pool[mat[i][j]][val[mat[i][j]][1]] if cost[i, j] < 900 else None) for i, j in zip(u, v, strict=True)), key=lambda z: -z[0])
            out += [(name, w, e) for w, e in got[: len(got) - self.light.get(name, 0) - (name == "L")]]
        return out


def table(ms):
    t = {}
    for k, w, e in ms:
        t.setdefault(k, []).append((float(np.exp(min(w, 5.0))), int(e.sum()) + 2 if e is not None else 0))
    return t


def tune(p, y, mass, light, m_s, steps, roof, floor=1e-6):
    n, best = p.t.n, None
    for it in range(steps):
        ms = mass(y[:n], full=it % 3 == 0)
        f = forces(table(ms), light, m_s)
        if it % 5 == 0:
            print("     step", it, f, f"vevs {np.exp(y[:n].min()):.1e} {np.exp(y[:n].max()):.2f}", flush=True)
        if best is None or f[0] < best[0]:
            best = f[0], y.copy(), f
        if f[0] < 0.02 and it % 3 == 0:
            break
        g = -sum(np.outer(B[k], e) for k, w, e in ms if e is not None and w < 0)   # d(1/alpha needed - given) = - sum b (- d log m)
        r, _ = np.array(f[2]), 0
        _, j = p.every(y)
        _, s, w = np.linalg.svd(j)
        null = w[int((s > 1e-8 * s[0]).sum()) :].T
        # r + A dlog - K dx: least largest entry, |dy| <= step, vevs between floor and roof
        a, step = -g @ null[:n], 1.0
        q = null.shape[1]
        rows, rhs = [], []
        for sg in (1, -1):
            rows.append(np.c_[sg * a, -sg * rt.K.reshape(3, 1), -np.ones((3, 1))])
            rhs.append(-sg * r)
            rows.append(np.c_[sg * null, np.zeros((2 * n, 2))])
            rhs.append(np.full(2 * n, step))
        rows += [np.c_[null[:n], np.zeros((n, 2))], np.c_[-null[:n], np.zeros((n, 2))]]
        rhs += [np.maximum(np.log(roof) - y[:n], 0), np.maximum(y[:n] - np.log(floor), 0)]
        s = linprog(np.r_[np.zeros(q + 1), 1], A_ub=np.vstack(rows), b_ub=np.concatenate(rhs), bounds=[(-20, 20)] * q + [(-2, 2), (0, None)], method="highs")
        if s.x is None:
            break
        d, new = null @ s.x[:q], None
        for z in (1, 0.5, 0.2, 0.05):
            new = p.newton(y + z * d)
            if new is not None and new[:n].max() < np.log(roof) + 0.1:
                break
            new = None
        if new is None:
            break
        y = new
    return best


def joint(p, mass, light, m_s, roof, seed, rounds=10, y=None, floor=1e-6):
    """F = D = 0 and the three forces solved together below ROOF (the matched products are renewed in every round): (error of the forces, cost of F and D, y, forces)."""
    n, rng, best = p.t.n, np.random.default_rng(seed), None
    if y is None:
        y = cz.start(p, roof, seed, 150)[2]
    x = 6.0
    big = lambda x: 5.27e17 * np.sqrt(4 * np.pi / x)  # noqa: E731
    lt = rt.SUSY / 2 / np.pi + sum((k * B[a] for a, k in light.items()), np.zeros(3))
    lo, hi = np.r_[np.full(n, np.log(floor)), np.full(n, -60.0), 1.5], np.r_[np.full(n, np.log(roof)), np.full(n, 60.0), 25.0]
    for it in range(rounds):
        ms = mass(np.clip(y[:n], lo[:n], hi[:n]), full=it % 2 == 0)
        a = sum((np.outer(B[k], e) for k, w, e in ms if e is not None and w < 0), np.zeros((3, n)))
        c = sum((GROW * (e.sum() - 1) * B[k] for k, w, e in ms if e is not None and w < 0), np.zeros(3))

        def need(z, a=a, c=c):
            return rt.INV - rt.SM * np.log(big(z[-1]) / rt.MZ) / 2 / np.pi - lt * np.log(big(z[-1]) / m_s) - z[-1] * rt.K + a @ z[:n] + c

        def res(z, need=need):
            return np.r_[p.every(z[:-1])[0], 0.1 * need(z)]

        def jac(z, a=a, need=need):
            h = z.copy()
            h[-1] += 1e-5
            return np.vstack([np.c_[p.every(z[:-1])[1], np.zeros(2 * p.ne + len(p.d(z[:-1])[0]))], np.c_[0.1 * a, np.zeros((3, n)), 0.1 * (need(h) - need(z)) / 1e-5]])

        z0 = np.clip(np.r_[y[:n], np.angle(np.exp(1j * y[n:])), x], lo + 1e-6, hi - 1e-6)
        r = least_squares(res, z0, jac, bounds=(lo, hi), xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=120)
        y, x = r.x[:-1], float(r.x[-1])
        v = float(np.sum(p.every(y)[0] ** 2))
        f = forces(table(mass(y[:n], full=True)), light, m_s)
        if best is None or (v > 1e-18, v if v > 1e-18 else 0, f[0]) < (best[1] > 1e-18, best[1] if best[1] > 1e-18 else 0, best[0]):
            best = f[0], v, y.copy(), f
        if v < 1e-18 and f[0] < 0.05:
            break
        if it > 3 and v > 1e-3:
            break
        y = y + 1e-3 * rng.normal(size=2 * n)
    return best


def main(labels, sets, line, degree, more, starts, out, pattern, m_s, steps, seed="1", roof="0.4", floor="1e-3"):
    rec, light, t0 = [json.loads(z) for z in open(sets)][int(line)], json.loads(pattern), time.time()
    degree, roof, res = int(degree), float(roof), {"key": rec["key"], "on": rec["on"], "from K": light, "m_S": float(m_s), "seed": int(seed), "points": []}
    p = m13_zero.Zero(labels, rec["on"], degree, int(seed), use=False)
    n = p.t.n
    mass = Masses(p.ct.m, p.t.on, light)
    print("vevs", n, "F", p.ne, f"{time.time() - t0:.0f} s", flush=True)
    given = []
    if not starts.isdigit():                                                 # the zero of the same degree in that file
        d = json.load(open(starts))["draws"][0]
        given = [np.array(z["vevs"]) for z in [d, *({"vevs": None} | t for t in d["then"])] if z["vevs"] and z.get("degree", degree) == degree][-1:]
    for s in range(1 if given else int(starts)):
        if given:
            y = p.newton(np.r_[given[0][:, 0], given[0][:, 1]])
            f = forces(table(mass(y[:n])), light, float(m_s))
            j = f[0], 0.0, y, f
        else:
            j = joint(p, mass, light, float(m_s), roof, 100 * (int(seed) - 1) + s)
        ok, cost, y = j[1] < 1e-18, j[1], j[2]
        print("  start", s, f"F, D {j[1]:.1e} forces {j[0]:.3f}", f"{time.time() - t0:.0f} s", flush=True)
        if not ok:
            print("  start", s, f"{cost:.1e}", flush=True)
            continue
        before = forces(table(mass(y[:n])), light, float(m_s))
        b = tune(p, y, mass, light, float(m_s), int(steps), roof, float(floor)) if int(steps) else (j[0], y, j[3])
        V, y = p.sharp(b[1])
        o = {"start": s, "degree": degree, "V": mp.nstr(V, 4), "forces before": before[0], "forces": b[2], "largest": float(np.exp(y[:n].max())), "least": float(np.exp(y[:n].min())), "masses": {k: [(float(f"{w:.2g}"), d) for w, d in v] for k, v in table(mass(y[:n])).items()}, "series": cz.series(p, y), "vevs": [[float(y[i]), float(y[n + i])] for i in range(n)], "then": []}
        print("  start", s, "V", o["V"], "forces", before[0], "->", b[2], o["masses"], f"{time.time() - t0:.0f} s", flush=True)
        q = p
        for k in range(degree + 1, degree + int(more) + 1):
            q = m13_zero.Zero(labels, rec["on"], k, int(seed), use=False)
            q.w = (q.k < k).astype(float)
            u, w = mv.grow(q, y) if (q.k == k).any() else (y, 1.0)
            if u is None:
                q.w[:] = 1
                ok, w, u = cz.start(q, 1.2 * roof, 0, 600, np.r_[y[:n], np.angle(np.exp(1j * y[n:]))])
                u = u if ok else None
            if u is None:
                o["then"].append({"degree": k, "lost": True})
                break
            V, y = q.sharp(u)
            ms = table(mass(y[:n]))
            o["then"].append({"degree": k, "equations": q.ne, "V": mp.nstr(V, 4), "largest": float(np.exp(y[:n].max())), "forces": forces(ms, light, float(m_s)), "masses": {a: [(float(f"{w:.2g}"), d) for w, d in v] for a, v in ms.items()}, "series": cz.series(q, y), "flat": q.flat(y), "vevs": [[float(y[i]), float(y[n + i])] for i in range(n)]})
        res["points"].append(o)
        print({k: v for k, v in o.items() if k not in ("vevs", "then")}, *["\n   then " + str({k: v for k, v in z.items() if k != "vevs"}) for z in o["then"]], f"{time.time() - t0:.0f} s", flush=True)
        json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
