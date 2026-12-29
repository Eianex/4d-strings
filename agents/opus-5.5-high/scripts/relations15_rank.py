# ruff: noqa: E501, E741
r"""How many observables move independently along the flat directions  (task relations-15, step 4)

At the stored points of relations15_vacuum.py: tangent space of F = D = 0 (real), derivative of
  logarithms of the masses of every extra pair (up to two vevs), y_t and y_b-type couplings of the lightest Higgs pair to the light quarks (up to one vev), M_T = lightest massive d pair,
  and the two combinations of the forces  sum over extra pairs (b_2 - b_3) ln m,  sum (-b_Y + b_2 + 2/3 b_3) ln m  (R9551).
Rank = number of independent changes to first order.  Rank equal to the number of quantities: no equation among them holds on this set, at tree level.
Run: python relations15_rank.py SCAN2.json FORCES.json VAC.json OUT.json
"""
import json
import pathlib
import sys

import numpy as np
from asym_planes2_forces import shifts
from asym_planes2_strings import tensor
from relations15_flat import Gauge
from relations15_forced import mates
from relations15_masses import Couplings, Fields
from relations15_strings import Neutral
from relations15_vacuum import System, W, solve, start


def yukawa(K, vev):
    """Q_q x_a y_b: array 3 x 3|X| x 3|Y| with at most one vev."""
    Y = np.zeros((3, 3 * len(K.X), 3 * len(K.Y)), complex)
    for (i, j, t), c in zip(K.mon, K.c, strict=True):
        T = tensor([K.X[i][2], K.Y[j][2], K.fixed[2], *[K.S[k][2] for k in t]])
        for k in reversed(t):
            T = T @ vev[k]
        Y[:, 3 * i:3 * i + 3, 3 * j:3 * j + 3] += c * np.moveaxis(T, 2, 0)
    return Y


class Observables:
    def __init__(self, N, g):
        F = Fields(N, g)
        self.N = N
        self.K = {(a, b): Couplings(F, a, b) for a, b in mates(N.s.st)}
        Q = N.s.st["Q"][0]
        self.up, self.dn = Couplings(F, "u", "H_u", Q, 1), Couplings(F, "d", "L or H_d", Q, 1)

    def light(self, v, side, a):
        """Light fields of kind a as columns (null space of the mass matrix)."""
        for (x, y), K in self.K.items():
            if a in (x, y):
                M = K.matrix(v) if a == x else K.matrix(v).T
                u, s, _ = np.linalg.svd(M)
                k = int((s > 1e-7).sum())
                return u[:, k:].conj()
        return np.eye(3 * len(self.N.s.st[a]))

    def __call__(self, v):
        names, out = [], []
        c = np.zeros(3)
        for (a, b), K in self.K.items():
            M = K.matrix(v)
            s = np.linalg.svd(M, compute_uv=False)
            m = s[s > 1e-7]
            if a == b:
                m = m[::2]
            names += [f"ln m {a} {i}" for i in range(len(m))]
            out += np.log(m).tolist()
            c = c + (np.array(shifts(a)) + np.array(shifts(b)) * (a != b)) * np.log(m).sum()
            if a in ("d", "~d") and len(m):
                self.mt = np.log(m[-1])
        # the lightest Higgs pair
        K = self.K["L or H_d", "H_u"]
        _, _, V = np.linalg.svd(K.matrix(v))
        U = np.linalg.svd(K.matrix(v))[0]
        hu, hd = V[-1].conj(), U[:, min(K.matrix(v).shape) - 1].conj()
        yu = np.einsum("qab,b->qa", yukawa(self.up, v), hu) @ self.light(v, 0, "u")
        yd = np.einsum("qab,b->qa", yukawa(self.dn, v), hd) @ self.light(v, 0, "d")
        self.y = [np.linalg.svd(z, compute_uv=False)[:3] for z in (yu, yd)]
        few = [c[1] - c[2], -c[0] + c[1] + 2 / 3 * c[2], getattr(self, "mt", 0.), *self.y[0][:1], *self.y[1][:1]]
        return names, np.array(out), np.array(few)


FEW = ["b2 - b3", "-bY + b2 + 2/3 b3", "ln M_T (lightest)", "y_t", "y_b"]


def tangent(S, v):
    J = S.slope(v)
    _, s, Vh = np.linalg.svd(J)
    k = int((s > 1e-7 * s[0]).sum())
    return Vh[k:]


def rank(M):
    M = M[np.linalg.norm(M, axis=1) > 1e-7]
    if not len(M):
        return 0, []
    s = np.linalg.svd(M / np.linalg.norm(M, axis=1)[:, None], compute_uv=False)
    return int((s > 1e-5).sum()), s.tolist()


if __name__ == "__main__":
    scan, vac, out = json.loads(open(sys.argv[1]).read()), json.loads(open(sys.argv[3]).read()), []
    for l in vac:
        ok = [p for p in l["points"] if "null" in p]
        if not ok:
            continue
        allow = l["case"].endswith("c") and l["kind"] == 36
        N = Neutral(l["case"], scan[l["case"]][l["kind"]]["x"], l["w"], allow)
        g = Gauge(N)
        S = System(W(N, g), g)
        v = np.load(f"{pathlib.Path(sys.argv[3]).parent}/v_{l['case'].replace(' ', '_').replace('^', '')}_{l['kind']}_{l['confining']}.npy")
        obs = Observables(N, g)
        try:
            n0, m0, f0 = obs(v)
        except np.linalg.LinAlgError:
            continue
        y0 = [z.tolist() for z in obs.y]
        T = tangent(S, v)
        J, G, h = [], [], 1e-6
        for t in T:
            a, b = obs(S.add(v, h * t)), obs(S.add(v, -h * t))
            if len(a[1]) != len(m0) or len(b[1]) != len(m0):
                J.append(np.full(len(m0), np.nan))
                G.append((a[2] - b[2]) / 2 / h)
                continue
            J.append((a[1] - b[1]) / 2 / h)
            G.append((a[2] - b[2]) / 2 / h)
        J, G = np.array(J).T, np.array(G).T
        good = ~np.isnan(J).any(0)
        r, _ = rank(J[:, good])
        r5, s5 = rank(G[:, good])
        moving = [FEW[i] for i in range(5) if np.linalg.norm(G[i, good]) > 1e-7]
        p = {"case": l["case"], "kind": l["kind"], "kY": l["kY"], "confining": l["confining"], "seed": l["best seed"], "real directions, gauge included": len(T), "directions that keep the light spectrum": int(good.sum()), "masses of extra pairs": len(m0), "rank of their logarithms": r, "values": dict(zip(FEW, f0.tolist(), strict=True)), "Yukawas u, d": y0, "of the five, moving": moving, "rank of the five": r5, "singular values": s5}
        out.append(p)
        print(p, flush=True)
    json.dump(out, open(sys.argv[4], "w"))
    assert solve and start
