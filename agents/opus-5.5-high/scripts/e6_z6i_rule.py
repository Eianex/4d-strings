"""Counting rule for the smooth one-loop mass of a scalar with k = 0 (task z6i-stability).

In field theory the quadratic divergence of a scalar mass is positive from the gauge loops and the
D-terms, 4 g^2 C, and negative from the Yukawa loops, -2 |Y|^2 for each pair of Weyl fermions.
Here
    C   sum of (q.alpha)-type matrix elements over the gauge bosons that are massless, Cartan
        included: q^2 + sum over roots of |<E_alpha>|^2, in units of g_a^2;
    N   number of pairs of massless Weyl fermions (gauginos of the broken directions included) with
        an allowed coupling to the scalar: sum of q, a, k, P and r zero.
        For theta^2 it is the mean over the states of one charge.
Rule: smooth mass = A C - B N + D, fitted to the k = 0 scalars of row 3 only.
`fit`      A, B, D from the stored 23-point masses of row 3.
`predict`  the scalars of the sector theta^3, k = 0, of each model, and the neutral pairs q, -q.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE fit | predict OUT [ROW ...]
"""

import json
import pickle
import sys
from pathlib import Path

import e6_z6i_free as fr
import e6_z6i_rank as rk
import e6_z6i_scan as sc
import e6_z6i_states as st
import e6_z6i_su4 as su
import numpy as np

TMP = Path("/tmp/z6i-stability")


class Counter:
    def __init__(self, row):
        self.m = m = st.Model(row)
        self.s = s = m.s
        self.roots = rk.roots_of(m)
        self.r0 = np.round(2 * s["r"][:, 0]).astype(int)
        self.lab = np.hstack([s["q"], s["P"], s["r"][:, 1:]])
        self.w = np.random.default_rng(7).normal(size=27)
        # one chirality: the other half are the CPT conjugates
        f = np.flatnonzero(np.abs(self.r0) == 1)
        h = self.lab[f] @ self.w
        o = np.argsort(h)
        self.f, self.h = f[o], h[o]
        self.sca = (self.r0 == 0) & (s["k"] == 0)

    def find(self, x, r):
        s = self.s
        return np.flatnonzero(self.sca & (np.abs(s["q"] - x).max(1) < 1e-4)
                              & (np.abs(s["r"] - r).max(1) < 1e-3))

    def casimir(self, x, r):
        q = self.s["q"][self.sca & (np.abs(self.s["r"] - r).max(1) < 1e-3)]

        def steps(a):
            k = 0
            while (np.abs(q - x - (k + 1) * a).max(1) < 1e-3).any():
                k += 1
            return k
        c = x @ x
        for a in self.roots:
            m = x @ a / (a @ a)
            j = max((steps(a) + steps(-a)) / 2, abs(m))
            c += a @ a / 2 * (j * (j + 1) - m * (m + 1))
        return c

    def pairs(self, c):
        """Pairs of Weyl fermions of one chirality that couple to the scalar state c."""
        s, n = self.s, 0
        for x in np.flatnonzero(np.abs(self.r0) == 1):
            t = -self.lab[c] - self.lab[x]
            i, j = np.searchsorted(self.h, [t @ self.w - 1e-3, t @ self.w + 1e-3])
            for y in self.f[i:j]:
                if (y >= x and self.r0[x] == self.r0[y] and np.abs(self.lab[y] - t).max() < 1e-3
                        and (s["a"][c] + s["a"][x] + s["a"][y]) % 6 == 0
                        and s["k"][x] == s["k"][y]):
                    n += 1
        return n

    def __call__(self, x, r):
        c = self.find(x, r)
        assert len(c)
        return float(self.casimir(x, r)), float(np.mean([self.pairs(i) for i in c]))


def stored():
    import e6_z6i_masses as ms
    c, X, Y, names = Counter(su.row_of("3")), [], [], []
    for name in ("0.0", "1.0", "2.0", "3.0"):
        f = pickle.loads((TMP / f"G3_{name}.fields").read_bytes())
        d = pickle.loads((TMP / f"G3_{name}.pkl").read_bytes())
        tot = ms.integrate(np.array([d[i] for i in range(23)]), ms.nodes())[0] * -3 / (4 * np.pi**4)
        for (q, r, _, _), t in zip(f, tot, strict=True):
            X.append([*c(sc.euclid(sc.proj(q))[0], r), 1.])
            Y.append(t)
            names.append(name)
    return np.array(X), np.array(Y), names


def fit():
    X, Y, names = stored()
    w = np.linalg.lstsq(X, Y, rcond=None)[0]
    e = X @ w - Y
    print("A, -B, D", w.round(3).tolist(), "rms", e.std().round(2), "spread of the masses",
          Y.std().round(2), "correlation", np.corrcoef(X @ w, Y)[0, 1].round(3))
    for n, x, y, z in zip(names, X, Y, X @ w, strict=True):
        print(n, x[:2].round(2).tolist(), y.round(1), z.round(1))
    (TMP / "rule.json").write_text(json.dumps(w.tolist()))


def predict(out, rows):
    w = np.array(json.loads((TMP / "rule.json").read_text()))
    models = json.loads(fr.DATA.read_text())["models"]
    res = {}
    for i in rows or [i for i, x in enumerate(models) if any(y["pass"] for y in x["readings"])]:
        c = Counter(su.row_of(f"Y{i}"))
        a, b, t, f = rk.frames(c.m, c.roots)[0][0]
        y = f - (4 * a + 2 * b) / 3 - t
        s = fr.chiral(c.m)
        res[i] = []
        for q, r in zip(s["q"][s["a"] == 3], s["r"][s["a"] == 3], strict=True):
            v = c(q, r)
            res[i].append({"x": q.round(6).tolist(), "sm": [round(float(z), 3) + 0. for z in (
                2 * q @ a, 2 * q @ b, 2 * q @ t, 6 * q @ y)], "C": round(v[0], 3), "N": v[1],
                "rule": round(float(v[0] * w[0] + v[1] * w[1] + w[2]), 2),
                "pair": bool(len(c.find(-q, r)))})
        n = [z for z in res[i] if not any(z["sm"])]
        print(i, "theta^3 scalars", len(res[i]), "neutral", len(n), "in pairs",
              sum(z["pair"] for z in n), "rule for them", sorted(z["rule"] for z in n if z["pair"]),
              "highest of all", max((z["rule"] for z in res[i]), default=None), flush=True)
        Path(out).write_text(json.dumps(res))


if __name__ == "__main__":
    if sys.argv[1] == "fit":
        fit()
    else:
        predict(sys.argv[2], [int(x) for x in sys.argv[3:]])
