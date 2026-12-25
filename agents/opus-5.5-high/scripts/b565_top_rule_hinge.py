# ruff: noqa: E501
"""F = D = 0 with every extra pair massive and the cubic top light, demanded together (task b565-top-rule).

Unknown: all even vevs. Equations: every F, every D, and one hinge for each kind of pair, w log10(m0 / s) if its least singular value s is below m0 (0 above), for Q, d, e, L (light
Higgs pair left out), W3 and octet; one more for y_t < 0.4 through the weight of the top H_u: the entries of its mass row are asked to stay below 1e-9 (hinge on log10 of the norm).
Levenberg-Marquardt from D-flat points; F and D are weighted more and more. A hit is V < 1e-30 with every hinge at zero after the hinges are dropped. "Not found" is a search result.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE TABLE.pkl SEED SECONDS OUT.json [K] [M0] [SETS.jsonl]
"""

import json
import sys
import time
from collections import Counter
from math import pi

import a2cubed_28_joint_walk as wk
import a2cubed_alist_walk as aw
import a2cubed_b8_walk as bw
import b565_top_rule_walk as tw
import b565_walk as bk
import numpy as np

LN = np.log(10)


class Hinge:
    def __init__(self, d, m, p, m0):
        self.d, self.m, self.p, self.m0, n = d, m, p, m0, d["n"]
        self.n, self.b = n, {}
        self.pad = np.append(np.arange(n), n)
        for t in ("MQ", "Md", "Me", "ML", "MW3", "Moctet"):
            self.b[t] = np.flatnonzero(d["ten"] == d["names"].index(t))
        self.oh, self.ol, self.top = p.oh, p.ol, p.top

    def matrix(self, t, v):
        """M and the list needed for its derivative."""
        d, k = self.d, self.b[t]
        u = np.where(np.abs(v) < 1e-30, 1e-30, v)
        w = self.p.c[k] * np.append(u, 1)[d["pos"][k]].prod(1)
        s = d["shape"][t]
        q = int(np.prod(s))
        return (np.bincount(d["ent"][k], w.real, q) + 1j * np.bincount(d["ent"][k], w.imag, q)).reshape(s), w, u

    def slope(self, t, w, u, left, right):
        """d (left^H M right) / d v (holomorphic)."""
        d, k = self.d, self.b[t]
        s = d["shape"][t]
        i, j = np.unravel_index(d["ent"][k], s)
        z = w * left.conj()[i] * right[j]
        pos = d["pos"][k]
        g = np.zeros(self.n + 1, complex)
        for a in range(pos.shape[1]):
            np.add.at(g, pos[:, a], z)
        return g[: self.n] / u

    def rows(self, v):
        """[(hinge value, gradient in (Re v, Im v))]."""
        out, state = [], {}
        lost = lambda s: max(0.0, np.log10(self.m0 / max(s, 1e-30)))  # noqa: E731

        def add(t, s, g):                                                # g = d s / dv holomorphic part: ds = Re(g dv)
            h = lost(s)
            if h > 0:
                g = g / max(s, 1e-30) / LN
                out.append((h, -np.r_[g.real, -g.imag]))

        for t in self.b:
            a, w, u = self.matrix(t, v)
            if t == "ML":
                o = [i for i in self.oh if i != self.top]
                o2 = [i for i in range(a.shape[0]) if i not in self.oh]
                blocks = [(o, self.ol, len(o)), (o2, [j for j in range(a.shape[1]) if j not in self.ol], len(o2))]
                r = a[self.top, self.ol]
                x = float(np.linalg.norm(r))
                state["mu row"] = x
                if x > 1e-9:                                             # the row of the top H_u must stay small
                    lf, rt = np.zeros(a.shape[0], complex), np.zeros(a.shape[1], complex)
                    lf[self.top], rt[self.ol] = 1, r.conj() / x
                    g = self.slope(t, w, u, lf, rt) / x / LN
                    out.append((np.log10(x / 1e-9), np.r_[g.real, -g.imag]))
            elif t == "Md" or t == "MQ":
                blocks = [(range(a.shape[0]), range(a.shape[1]), a.shape[0])]
            elif t == "Me":
                blocks = [(range(a.shape[0]), range(a.shape[1]), a.shape[0] - 1)]                                     # one pair is eaten
            else:
                blocks = [(range(1), range(1), 1)]
            for rr, cc, k in blocks:
                rr, cc = list(rr), list(cc)
                if not k:
                    continue
                y, s, z = np.linalg.svd(a[np.ix_(rr, cc)])
                state[t] = min(float(s[k - 1]), state.get(t, 9))
                for q in range(k):
                    if s[q] < self.m0:
                        lf, rt = np.zeros(a.shape[0], complex), np.zeros(a.shape[1], complex)
                        lf[rr], rt[cc] = y[:, q], z[q].conj()
                        add(t, float(s[q]), self.slope(t, w, u, lf, rt))
        return out, state

    def residual(self, z, k, big, small):
        r, j = self.m.residual(z, k)
        v = z[: self.n] + 1j * z[self.n:]
        h, _ = self.rows(v)
        a = np.maximum(0, np.abs(v) - 0.3)
        r, j = [big * r, a], [big * j, np.c_[np.diag(np.where(a > 0, v.real / np.maximum(np.abs(v), 1e-30), 0)), np.diag(np.where(a > 0, v.imag / np.maximum(np.abs(v), 1e-30), 0))]]
        if h:
            r.append(small * np.array([x for x, _ in h]))
            j.append(small * np.array([np.clip(g, -1e8, 1e8) for _, g in h]))
        return np.concatenate(r), np.vstack(j)

    def solve(self, v, k, big, steps, small=0.01):
        z, mu = wk.real(v), 1e-2
        r, j = self.residual(z, k, big, small)
        c = r @ r
        for _ in range(steps):
            y = np.tile(np.maximum(np.abs(z[: self.n] + 1j * z[self.n:]), 1e-3), 2)       # steps in proportion to the vevs
            a = j * y
            h, g = a.T @ a, a.T @ r
            for _ in range(8):
                x = -np.linalg.solve(h + mu * np.diag(np.diag(h) + 1e-12 * np.trace(h)), g)
                x = x * min(1, 0.7 / np.abs(x).max())
                z1 = z + x * y
                r1, j1 = self.residual(z1, k, big, small)
                if r1 @ r1 < c:
                    break
                mu *= 4
            else:
                break
            done, mu = (c - r1 @ r1) < 1e-4 * c, max(mu / 5, 1e-10)
            z, r, j, c = z1, r1, j1, float(r1 @ r1)
            if done:
                break
        return z[: self.n] + 1j * z[self.n:]


def main(path, seed, seconds, out, k=8, m0=1e-7, sup="-"):
    d, m, p = tw.setup(path, k)
    rng = np.random.default_rng(int(seed))
    m.draw(rng)
    p.draw(np.random.default_rng(0))
    hg, t0, tab, hits, near = Hinge(d, m, p, float(m0)), time.time(), Counter(), [], []
    s = []
    if sup != "-":
        for r in map(json.loads, open(sup, encoding="utf8")):
            if r["class"] == d["line"]:
                s.append((r["on"], np.array(r["|v|^2"])))
    n = 0
    while time.time() - t0 < float(seconds):
        n += 1
        if s and n % 2:
            on, y0 = s[rng.integers(len(s))]
            y = 1e-4 * np.exp(rng.normal(size=d["n"]))
            y[on] += y0
        else:
            y = 0.01 * np.exp(rng.choice((1, 2)) * rng.normal(size=d["n"]))
        y = bw.flat_point(m.Q, m.xi, y)
        if y is None or y.max() > 0.25:
            continue
        v = np.sqrt(y) * np.exp(2j * pi * rng.random(d["n"]))
        try:
            for big, steps in ((1, 40), (10, 40), (1e2, 40), (1e3, 40), (1e4, 60)):
                v = hg.solve(v, m.k, big, steps)
            q, V = wk.project(m, v, m.k, 80, wk.CUT / 100)
        except np.linalg.LinAlgError:
            tab["singular"] += 1
            continue
        if V > wk.GOOD or np.abs(q).max() > 0.6:
            tab["F or D not zero"] += 1
            near.append(float(V))
            continue
        _, st = hg.rows(q)
        a, b = m.broken(np.where(np.abs(q) > aw.TINY, q, 0))
        rank = int(np.linalg.matrix_rank(m.Q[np.abs(q) > aw.TINY], 1e-6))
        low = [t[1:] for t in hg.b if st[t] < 1e-12]
        tab[f"solved, rank {rank}, generators {a} of {b}, massless kinds {low}"] += 1
        c, r = aw.cost(p, q, (0,))
        full = rank == m.Q.shape[1] and not low
        if full or (not hits and rank == m.Q.shape[1]):
            hits.append((not full, c, q, r[0], st))
            print("  ", n, round(time.time() - t0), "s", "ALL MASSIVE" if full else "", "cost", round(c, 1), {t: float(f"{x:.1e}") for t, x in st.items()}, bk.points(r[0]), bk.brief(r[0]), flush=True)
        p.draw(np.random.default_rng(0))
    print(d["line"], "starts", n, dict(tab.most_common(12)), "V of the failures, quartiles", np.percentile(near, [0, 25, 50]) if near else None, flush=True)
    hits.sort(key=lambda z: z[:2])
    with open(out, "a", encoding="utf8") as h:
        h.write(json.dumps({"class": d["line"], "seed": int(seed), "degree": m.k, "starts": n, "outcomes": dict(tab), "hits": [{"all massive": not z[0], "cost": z[1], "v": [[x.real, x.imag] for x in z[2]], "masses": z[4]} for z in hits[:6]]}, default=float) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
