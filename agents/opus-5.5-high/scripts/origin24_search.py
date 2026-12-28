# ruff: noqa: E501, E741
r"""D = 6: search of tachyon-free strings in the classes with one generator (turns that break supersymmetry by themselves), by descent on the number of tachyons  (task origin-24).

Conditions put in from the start: level matching; no charged untwisted scalar (every root phase outside the angles of the planes); v outside the dual of L in every power that acts on the right side.
Run: python FILE CLASS OUT.pkl SECONDS_PER_LATTICE [WANTED] [LARGEST NUMBER OF ROOTS]
"""
import pickle
import sys
import time

import numpy as np
from origin22_half import components
from origin24_string import Class, Mod, String, gravity, lefts


class Search:
    def __init__(self, C):
        self.C, n = C, C.ord[0]
        self.n = n
        self.tach = np.zeros(C.N)
        top = {}
        for i, c in enumerate(C.cont):
            for nr, _ in c:
                if nr < 1 - 1e-5:
                    self.tach[i] = nr + 1                              # norm of the left partner (a coset has one tachyon level)
                    k = tuple(C.lab[i][1]), C.lab[i][0]
                    top[k] = max(top.get(k, 0), nr + 1)
        half = [a for a in range(1, n) if a <= n - a]
        self.todo = sorted(((a, c, t) for ((a, *_), c), t in top.items() if a in half), key=lambda x: x[2])
        self.bad = {round(n * a) % n for a in C.sh[0][1] if a} | {round(-n * a) % n for a in C.sh[0][1] if a}

    def tachyons(self, L, v, limit=np.inf):
        C, k = self.C, 0
        g = v @ v - C.g[0, 0]
        for a, c, t in self.todo:
            W = L.near(L.rep[c] + a * v, t)
            if not len(W):
                continue
            n = (W * W).sum(1)
            b = W @ v - g * a / 2
            for m, x in zip(n, b, strict=True):
                i = C.ix.get(C.key(c, (a,), [x]), -1)
                assert i >= 0
                k += abs(self.tach[i] - m) < 1e-4
            if k > limit:
                break
        return k

    def faithful(self, L, v):
        return not any(L.inL(a * v - r) for a in range(1, self.n) for r in L.rep if a < self.n)

    def run(self, L, seconds, want, rng, steps=40):
        n, R, t0 = self.n, L.roots(), time.time()
        S = np.concatenate(components(R))
        M = np.round(np.linalg.lstsq(S.T, R.T, rcond=None)[0].T).astype(int)
        D = np.round(L.L @ S.T).astype(int).T
        sol, zero = Mod(D, n), np.zeros(len(S), int)
        st, out = {"patterns": 0, "tried": 0, "best": 999}, []
        bad = np.array(sorted(self.bad))

        def small(x):
            return (x / n - np.round(x / n)) @ L.L
        while time.time() - t0 < seconds and len(out) < want:
            t = rng.integers(0, n, len(S)) * (rng.random(len(S)) < rng.choice([.1, .2, .35]))
            if np.isin(M @ t % n, bad).any():
                continue
            st["patterns"] += 1
            x = sol(t, rng)
            if x is None:
                continue

            def ok(x):
                v = small(x)
                z = n * (v @ v - self.C.g[0, 0]) / 2
                return abs(z - round(z)) < 1e-5
            x = next((y for y in ((x + sol(zero, rng)) % n for _ in range(30)) if ok(y)), None)
            if x is None:
                continue
            c = self.tachyons(L, small(x))
            st["tried"] += 1
            for _ in range(steps):
                if c == 0 or time.time() - t0 > seconds:
                    break
                y = (x + sol(zero, rng)) % n
                if not ok(y):
                    continue
                q = self.tachyons(L, small(y), c)
                if q <= c:
                    c, x = q, y
            st["best"] = min(st["best"], c)
            if c == 0 and self.faithful(L, small(x)):
                out.append(small(x))
        return out, st


if __name__ == "__main__":
    C, rng, res = Class(sys.argv[1]), np.random.default_rng(0), []
    s = Search(C)
    want, cap = int(sys.argv[4]) if len(sys.argv) > 4 else 3, int(sys.argv[5]) if len(sys.argv) > 5 else 1000
    tmpl = None
    print(C.name, "sectors with tachyons (power, glue, norm)", sorted({(a, round(t, 3)) for a, _, t in s.todo}), "root phases excluded", s.bad)
    for L in lefts(C, tmpl=tmpl, tries=100):
        if len(L.roots()) > cap:
            continue
        found, st = s.run(L, float(sys.argv[3]), want, rng)
        print(L.name, len(L.roots()), st, "found", len(found), flush=True)
        for v in found:
            sp = String(C, L, [v]).spectrum()
            cnt = {}
            for a, x in sp.items():
                for _, nr, k, m in x:
                    key = f"{a[0]}{k if nr > .999 else 'tachyon'}"
                    cnt[key] = cnt.get(key, 0) + m
            print("    ", cnt, "gravitational anomaly", gravity(sp), flush=True)
            res.append((L, [v], cnt))
            with open(sys.argv[2], "wb") as f:
                pickle.dump(res, f)
