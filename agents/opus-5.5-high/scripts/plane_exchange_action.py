# ruff: noqa: E501
r"""Action of the half turn of one right plane on the massless fields (task plane-exchange).

For models where one A2 block A (kind '2', fixed by nu with its diagram automorphism) splits off L: L = A2 + L_B and A2* is glued to one right plane i
only, so the conformal field theory is Gamma_A(2, 2) x Gamma_B(20, 4) (x fermions). g0 = N_A . e(w . P): N_A flips the left block and swaps a1 <-> a2 in
plane i (basis of a2cubed_check_engine), w = (a1 + a2)/4 in plane i and 1/2 on the fermion of plane i. g0 is the 180-degree turn of the
plane times the diagram flip of the block; it does not touch the gauge charges. Phases eta mod 1 in units of 1/48:
  N-odd sectors, N_A twisted:      eta = lam_A^2/2 + (N-odd oscillators of the block)/2 + w . P,   lam_A = P_A - U_A   (spin of the twisted factor)
  N-even, N-odd momentum only in A: eta = -(W_theta - w) . P - gamma(g),  gamma = c(g, theta) - W_theta . U_g/2       (theta = 1 on physical states)
  N-even, no N-odd momentum in A:  eta = w . P
  N-even, N-odd momentum in A and outside: g0 exchanges two fields of equal labels: eta = e0, e0 + 1/2.
W has eta = 1/2. A term of W is allowed only if the eta of its fields add up to 1/2 (picture changes are neutral).
Checks: gamma linear in the sector; every exact cubic coupling invariant; mixed anomalies with one axion.
Run: python FILE ROW:TORSION ...
"""

import itertools
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import a2cubed_check_models as cm
import a2cubed_couplings as co
import a2cubed_rules as ru
import numpy as np
from a2cubed_check_engine import G18

N48 = 48


def f48(x, tol=1e-4):
    k = round(float(x) * N48)
    assert abs(float(x) * N48 - k) < tol, x
    return k % N48


class Action:
    def __init__(self, fl, block=None):
        self.fl, m = fl, fl.m
        lat = m.lat
        if block is None:
            block = next(i for i, k in enumerate(lat.kinds) if k == "2" and lat.perm[i] == i and lat.sign[i] < 0 and not np.array(lat.code)[:, i].any())
        self.block, self.sl = block, lat.at[block]
        w1 = np.zeros(22)
        w1[self.sl] = np.array([2, 1]) / 3
        lab = m.label(w1[None])[0]
        assert sum(x != 0 for x in lab) == 1
        self.plane = i = next(j for j, x in enumerate(lab) if x)
        assert m.sw[i]
        self.keep = np.zeros(28)
        self.keep[self.sl] = 1
        self.keep[22 + 2 * i : 24 + 2 * i] = 1
        self.w = np.zeros(32)
        self.w[22 + 2 * i : 24 + 2 * i] = 0.25
        self.w[29 + i] = 0.5
        self.met = m.met
        self.gam = {g: float(m.c[g, (1, 0)] - m.shift(g) @ self.met @ m.W[0] / 2) % 1 for g in G18}
        self.eta, self.half = [], []
        seen = defaultdict(list)
        for k, f in enumerate(fl.f):
            o = np.array([*f.odd, *f.ro])
            a, b = (o * self.keep).any(), (o * (1 - self.keep)).any()
            if not f.n[0] % 2 and a and b:
                x, y = (o * self.keep).tolist(), (o * (1 - self.keep)).tolist()
                key = f.n, f.charge, tuple(f.r), tuple(f.pr), *(max(tuple(z), tuple(-t for t in z)) for z in (x, y))
                seen[key].append(k)
        pair = {}
        for v in seen.values():
            assert len(v) == 2, len(v)
            pair[v[0]], pair[v[1]] = v[1], v[0]
        self.pair = pair
        copies = Counter()
        for k, f in enumerate(fl.f):
            p, g = self.momentum(f), f.n
            o = np.array([*f.odd, *f.ro])
            a, b = (o * self.keep).any(), (o * (1 - self.keep)).any()
            lin = float(self.w @ self.met @ p)
            if g[0] % 2:
                lam = (p - m.shift(g))[:28] * self.keep
                x = float(lam @ self.met[:28, :28] @ lam) / 2 + lin
                key = g, f.charge, tuple(f.r), tuple(f.pr), f.lev
                n = copies[key]
                copies[key] += 1
                if f.lev == 0.5 and n < m.d:  # first copies: the oscillator of the block; the others lie outside (the block has one fixed point)
                    x += 0.5
                assert f.lev in (0, 0.5), "level 1 in an N-odd sector"
            elif a and not b:
                x = -float((m.W[0] - self.w) @ self.met @ p) - self.gam[g]
            elif not a:
                x = lin
            else:  # e0^2 = e(2 w . P + X_A . (P - U))
                xa = np.zeros(32)
                xa[self.sl] = m.X[self.sl]
                xa[22 + 2 * self.plane : 24 + 2 * self.plane] = 0.5
                x = lin + float(xa @ self.met @ (p - m.shift(g))) / 2 + (0.5 if k > pair[k] else 0)
            self.eta.append(f48(x))
        self.linear()

    def momentum(self, f):
        """N-even part of P: enough, all the vectors used are N-even; r in the convention of the engine (scalar)."""
        return np.concatenate([np.array(f.charge) / 432, np.array(f.pr) / 12, [0.0], -np.array(f.r) / 6])

    def linear(self):
        """gamma(g) must be linear on the N-even sectors and N-odd sectors (offset)."""
        g = self.gam
        self.gl = {str(k): f48(v, 1e-2) if abs(v * 48 - round(v * 48)) < 1e-3 else round(v, 5) for k, v in g.items()}


def theta_check(act):
    """theta on every field from the same formulas applied to the whole N: must be a function of the sector, linear in it."""
    fl, m = act.fl, act.fl.m
    out = defaultdict(set)
    for f in fl.f:
        p, g = act.momentum(f), f.n
        o = np.array([*f.odd, *f.ro])
        if g[0] % 2:
            lam = (p - m.shift(g))[:28]
            x = float(lam @ m.met[:28, :28] @ lam) / 2 + f.lev + float(m.W[0] @ m.met @ p)
        elif not o.any():
            x = float(m.W[0] @ m.met @ p)
        else:
            continue
        out[g].add(round(x % 1, 5) % 1)
    return {g: sorted(v) for g, v in sorted(out.items())}


A4 = np.array([[2, -1, 0, 0], [-1, 2, -1, 0], [0, -1, 2, -1], [0, 0, -1, 2]])


def weights(lab):
    """Weight of (l1, l2, 2T, 6Y) on the coroots e1-e2, e2-e3, e3-e4, e4-e5 of SU(5) (integral charges); Q = (0, 1, 1, 1) as in a2cubed_rules."""
    l1, l2, t, y = np.asarray(lab, float).T
    x = np.stack([l1, l2, -(l1 + 2 * l2) / 3 - t / 2 - y / 6, t], 1)
    if np.abs(x - np.round(x)).max() > 1e-6:
        x = np.stack([l2, l1, -(l2 + 2 * l1) / 3 - t / 2 - y / 6, t], 1)
    assert np.abs(x - np.round(x)).max() < 1e-6
    return np.round(x).astype(np.int64)


def flux(act, eta=None, w=N48 // 2):
    """T_ij = sum over fermions (eta - w/2) x_i x_j + gauginos (w/2): must be c A4_ij; residues in 1/48 and the shift c. Hidden roots too."""
    fl = act.fl
    e = np.array(act.eta if eta is None else eta) * 2 - w  # units 1/96
    x = weights([f.lab for f in fl.f])
    t = np.einsum("n,ni,nj->ij", e, x, x)
    lat = fl.lat
    roots = np.array(list(co.vectors(fl)), float) / 432
    a, b, wk, f = fl.fr
    y = f - (4 * a + 2 * b) / 3 - wk
    lab = [[2 * lat.ip(r, v) / lat.ip(v, v) for v in (a, b, wk)] + [6 * lat.ip(r, y)] for r in roots]
    lab = np.round(lab).astype(int)
    if fl.sign == -1:
        lab = np.stack([lab[:, 1], lab[:, 0], lab[:, 2], -lab[:, 3]], 1)
    r = weights(lab)
    t = t + w * np.einsum("ni,nj->ij", r, r)
    c = -t[0, 1]
    res = (t - c * A4) % (2 * N48)
    hid = {}
    q = np.array([f.charge for f in fl.f]) / 432
    for v in roots[~lab.any(1)]:  # hidden roots: coroot 2 v / v^2, norm 4 / v^2 against 4 for a level-2 root
        n2 = float(lat.ip(v, v))
        z = np.round(2 * lat.ip(q, v) / n2).astype(int)
        zr = np.round(2 * lat.ip(roots, v) / n2).astype(int)
        s = int((e * z * z).sum() + w * (zr * zr).sum())
        hid[round(2 / n2)] = hid.get(round(2 / n2), set()) | {int(s % (2 * N48))}
    return {"shift c": int(c % (2 * N48)), "residues": res.tolist(), "hidden roots by level: [found], c x level": {k: [sorted(v), int(c * k % (2 * N48))] for k, v in hid.items()}}


def main(*which):
    for w in which:
        row, tor = map(int, w.split(":"))
        _, d, mod, fr = next(cm.models("data/a2cubed_definitions.json", row, (0,), (tor,), (0,)))
        fl = ru.Fields(row, mod, fr)
        act = Action(fl)
        print("content", row, "torsion", tor, "block", act.block, "plane", act.plane + 1, "fields", len(fl.f), "exchanged pairs", len(act.pair) // 2, "d", mod.d)
        print(" gamma", act.gl)
        print(" theta by formula", theta_check(act))
        print(" anomalies (1/96)", flux(act))
        c = ru.cubic(fl)
        split = Counter()
        for t in c:
            s = sum(act.eta[i] for i in t) % N48
            split[tuple(sorted(fl.f[i].n[0] % 2 for i in t)), any(i in act.pair for i in t), s] += 1
        print(" cubic terms: (N-odd sectors, with an exchanged pair, sum of eta x 48): number")
        for k, v in sorted(split.items()):
            print("   ", k, v)
        lab = defaultdict(Counter)
        for e, x in zip(act.eta, fl.f, strict=True):
            lab[x.lab][e] += 1
        for k in ((0, 1, 1, 1), (1, 0, 0, -4), (1, 0, 0, 2), (0, 0, 1, -3), (0, 0, 1, 3), (0, 0, 0, 6), (0, 0, 0, 0)):
            print("  ", k, dict(sorted(lab[k].items())))


if __name__ == "__main__":
    main(*sys.argv[1:])
    _ = itertools, json, Fr
