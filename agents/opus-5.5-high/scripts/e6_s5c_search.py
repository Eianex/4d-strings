"""S5c: search of tori on v1.z = 0 (three free complex moduli) for `e6_s5c_joint`.

`descend`  from random tori: Newton-like descent of the limits on the four entries (top, second up
           entry, bottom, tau) and on the lightest state. The entries are holomorphic in z, so their
           Jacobian is computed once and updated (Broyden); the mass has a numerical gradient.
`polish`   the same with the threshold delta_12 and other targets.
`raise`    random walk that raises the largest y_t with |delta| < 0.5: linear programs over the
           vevs (D = 0 and the F equations of two terms, which fix ratios of |vevs|), with the
           zeta of a torus already judged.
Run: python FILE descend TORUS.pkl ORB5.pkl OUT.pkl SEED SECONDS
     python FILE polish  TORUS.pkl ORB5.pkl OUT.pkl IN.pkl I_TOP MASS DELTA_12
     python FILE raise   TORUS.pkl ORB5.pkl OUT.pkl IN.pkl "candidate 2" SEED SECONDS
Coarser grids than `e6_s5c_joint` (entries good to 5-10 %); candidates have to be judged there.
"""

import itertools
import json
import math
import pickle
import sys
import time
import types
from pathlib import Path

import e6_down_leptons_s5c as dl
import e6_s5c_joint as jo
import e6_s5c_top as st
import e6_six_couplings as six
import numpy as np
from e6_s5c_kahler import total
from scipy.optimize import linprog, minimize

GRID, DIRS = (1, 12, 10, 7), [(k, w) for k in range(3) for w in (1, 1j)]


def over(x):
    return max(0., x)


class Search:
    def __init__(self, torus, orb):
        self.fam = six.Family(torus)
        self.plane = self.fam.plane(np.array(json.loads(six.OUT.read_text())["couplings"][
            "vectors"]["v1"]))
        self.gauge, e = st.Gauge(self.fam, orb), jo.Entries(self.fam)
        self.entries = {s: (*e.up[s], e.b, e.tau) for s in e.up}
        fine = dl.Coupling.at_point
        for c in {id(c): c for v in self.entries.values() for c in v}.values():
            c.at_point = types.MethodType(lambda self, p, f=fine: f(self, p, 7.5), c)
        w = json.loads(six.OUT.read_text())["vacua"][13]["W"]
        self.vac, self.key = {s: jo.Vacuum(s, w, 1.38) for s in e.up}, {}
        for k, (h, a, b) in enumerate(six.TRIPLES):
            for p in itertools.permutations(range(3)):
                self.key[tuple(sorted([*h, a[p[0]], b[p[1]], six.G[p[2]]]))] = k, p

    def values(self, s, z):
        return np.array([c.value(jo.boost(z), GRID)[0] for c in self.entries[s]])

    def threshold(self, z):
        return self.fam.t.thresholds(jo.boost(z))[0][0]

    def random(self, rng):
        while True:
            z = (rng.normal(size=3) + 1j * rng.normal(size=3)) @ self.plane
            z *= rng.uniform(.8, 1.5) / np.linalg.norm(z)
            if self.gauge(z)[0] > .55:
                return z

    def descend(self, s, z, goal, limits, d12=None, steps=16, radius=.25, first=True):
        """goal: I_top, lightest state. limits: largest ratios to I_top of the other entries."""
        def penalty(i, m, d, z):
            a = np.maximum(abs(i), 1e-3)
            r = [3 * over(math.log(goal[0] / a[0])), 4 * over(math.log(goal[1] / max(m, .02))),
                 3 * over(np.linalg.norm(z) - 1.65), 4 * over(d - d12) if d12 is not None else 0]
            r += [2 * over(math.log(x / y / a[0])) for x, y in zip(a[1:], limits, strict=True)]
            return sum(x * x for x in r)
        f, m = self.values(s, z), self.gauge(z)[0]
        jac = np.array([(self.values(s, z + .02 * e) - f) / .02 for e in self.plane]).T
        d = self.threshold(z) if d12 is not None else 0.
        slope = np.array([(self.threshold(z + .04 * w * self.plane[k]) - d) / .04
                          for k, w in DIRS]) if d12 is not None else np.zeros(6)
        now, grad = penalty(f, m, d, z), None
        for n in range(steps):
            if now < .003 or radius < .008 or first and (n == 5 and now > 14 or n == 9 and now > 4):
                break
            if grad is None:
                grad = np.array([(self.gauge(z + .02 * w * self.plane[k])[0] - m) / .02
                                 for k, w in DIRS])

            def model(x, f=f, m=m, d=d, z=z, jac=jac, slope=slope, grad=grad, radius=radius):
                c = x[::2] + 1j * x[1::2]
                return penalty(f + jac @ c, m + grad @ x, d + slope @ x, z + c @ self.plane) + (
                    200 * over(np.linalg.norm(x) - radius)**2)
            rng = np.random.default_rng(n)
            x = min((minimize(model, rng.normal(size=6) * radius / 3 if k else np.full(6, 1e-3),
                              method="Nelder-Mead" if k % 2 else "BFGS", options={"maxiter": 300})
                     for k in range(8)), key=lambda r: r.fun).x
            x = x * min(1, radius / np.linalg.norm(x))
            c = x[::2] + 1j * x[1::2]
            y = z + c @ self.plane
            f1, m1 = self.values(s, y), self.gauge(y)[0]
            d1 = self.threshold(y) if d12 is not None else 0.
            new = penalty(f1, m1, d1, y)
            jac = jac + np.outer(f1 - f - jac @ c, c.conj()) / (c @ c.conj()).real
            slope = slope + (d1 - d - slope @ x) * x / (x @ x)
            if new < now:
                z, f, m, d, now, grad, radius = y, f1, m1, d1, new, None, min(.35, 1.3 * radius)
            else:
                radius *= .5
        print(s, f"|z| {np.linalg.norm(z):.2f} m {m:.3f} d12 {d:.2f} penalty {now:.3f}",
              np.round(abs(f), 1), flush=True)
        return {"s": s, "z": z, "penalty": now}

    def ratios(self, s, z):
        """F equations of two terms: [(exponents of the |vevs|, value)]."""
        out, vac = [], self.vac[s]
        for i in vac.used:
            if len(vac.eqs[i]) != 2:
                continue
            c = []
            for _, m in vac.eqs[i]:
                f = [i, *(vac.on[k] for k in m)]
                if len(f) == 4:
                    q = next(x for x in six.QUARTIC if x in f and six.QUARTIC[x] in f)
                    c.append(abs(self.fam.quartic(q, next(k for k in range(3) if six.G[
                        k] in f), z, (5, 10))))
                else:
                    c.append(abs(self.fam.quintic(*self.key[tuple(sorted(f))], z, (2, 12, 8, 6))))
            a, b = ([vac.on[k] for k in m] for _, m in vac.eqs[i])
            out.append(({x: a.count(x) - b.count(x) for x in {*a, *b} if a.count(x) != b.count(
                x)}, c[1] / c[0]))
        return out

    def program(self, s, rat, cap, i, c, delta):
        """Largest y_t (1 - delta / 2) for |vev| < cap; bottom and tau above their windows count
        against it. (y, s27 / s29, |s s'|, s10 s27 / |s s'|, delta)."""
        vac, best = self.vac[s], (0,)
        on, at, n = vac.on, vac.at, vac.n
        e = np.eye(n)
        for t in np.exp(np.linspace(-2.2, .6, 24)):
            a, b = [*vac.q.T, e[at[27]] - t * t * e[at[29]]], [*(-vac.xi), 0]
            for x, k in rat:
                u, v = sorted((y for y in x if y not in (27, 29)), key=lambda y: -x[y])
                a.append(e[at[u]] - (k * t**(-x[27]))**2 * e[at[v]])
                b.append(0)
            for u in np.linspace(0, 2.5, 5):
                cost = -.12 * math.exp(u / 2) * c - e[at[s]] - math.exp(u) * e[at[40]]
                r = linprog(cost, A_eq=np.array(a), b_eq=b, A_ub=[-2 * c], b_ub=[delta],
                            bounds=[(1e-4, cap**2)] * n)
                if r.status:
                    continue
                f = r.x
                ss = math.sqrt(f[at[s]] * f[at[40]])
                q = math.sqrt(f[at[10]] * f[at[27]]) / ss
                y = st.yukawa(ss, i[0], 1.35) * (1 + c @ f) * min(
                    1, .087 * i[0] / q / i[2]) * min(1, .142 * i[0] / q / i[3])
                if y > best[0]:
                    best = y, t, ss, q, -2 * float(c @ f)
        assert len(on) == n
        return best

    def climb(self, s, z, zeta, seed, seconds, delta=.5):
        c = 1.35**2 / 8 * (1 - zeta)

        def look(z):
            m = self.gauge(z)
            if m[0] < .25:
                return None
            i = abs(self.values(s, z))
            b = self.program(s, self.ratios(s, z), min(.3496, m[0] / st.G_ST), i, c, delta)
            return b[0] and {"s": s, "z": z, "lightest": m, "I": i, "program": b, "merit": math.log(
                b[0]) - 3 * over(math.log(i[1] / i[0] / .085))}
        rng, start, x, size, last, bad = np.random.default_rng(seed), time.time(), look(
            z), .08, None, 0
        while time.time() - start < seconds and bad < 22:
            d = rng.normal(size=3) + 1j * rng.normal(size=3)
            d = d / np.linalg.norm(d) if last is None else .6 * d / np.linalg.norm(d) + .8 * last
            d, new = d / np.linalg.norm(d), None
            for sign in (1, -1):
                y = look(x["z"] + sign * size * d @ self.plane)
                if y and y["merit"] > x["merit"] + .003 and self.threshold(y["z"]) < .5:
                    new, last = y, sign * d
                    break
            if new:
                x, bad, size = new, 0, min(.2, 1.3 * size)
                print({k: v for k, v in x.items() if k != "z"}, flush=True)
            else:
                bad, size, last = bad + 1, max(.012, .75 * size), None
        return x


def main(mode, torus, orb, out, *args):
    a, found = Search(torus, orb), []
    if mode == "descend":
        rng, start, n = np.random.default_rng(int(args[0])), time.time(), 0
        while time.time() - start < float(args[1]):
            found.append(a.descend((5, 20)[n % 2], a.random(rng), (100, .6), (.05, .17, .28)))
            n += 1
            Path(out).write_bytes(pickle.dumps([x for x in found if x["penalty"] < .5]))
        return
    for x in pickle.loads(Path(args[0]).read_bytes()):
        if mode == "polish":
            found.append(a.descend(x["s"], x["z"], (float(args[1]), float(args[2])), (
                .085, .195, .32), float(args[3]), 25, .15, False))
        else:
            old = json.loads(jo.OUT.read_text())[args[1]]["verdict"]
            zeta = total(old["zeta/kappa^2"], old["supports"])
            found.append(a.climb(x["s"], x["z"], zeta, int(args[2]), float(args[3])))
        Path(out).write_bytes(pickle.dumps(found))


if __name__ == "__main__":
    main(*sys.argv[1:])
