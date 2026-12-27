# ruff: noqa: E501
"""Supports of the SU(3)^7 model (reading CNcNNW) on which every F-term vanishes by exact selection rules (task su3-7-vacuum).

A support S is a set of weight components of the neutral scalars.  It is flat if no monomial with at most one field outside S
is neutral under the 7 Cartan charges of the commutant and passes the rules of su3_7_rules.py (integer program, degree <= TOP).
Any generic point on S then has F = 0; F = 0 is kept by the complexified gauge group, so the Kempf-Ness flow from it gives a
D = F = 0 point whenever the orbit is polystable.  Greedy maximal supports in random order.
A partial search: its failures decide nothing; the complete answer is su3_7_lattice.py.
Run: python FILE SEED TRIES       (appends to data/su3_7_supports.jsonl)
"""

import json
import sys
import time
from pathlib import Path

import numpy as np
import su3_7_flat as sf
import su3_7_read as sr
import su3_7_rules as ru
import su3_7_vacuum as sv
from scipy.optimize import Bounds, LinearConstraint, milp

DATA = Path(__file__).parent.parent / "data"
NUM = 2  # CNcNNW in su3_7_flat.solutions()


class Weights:
    """Neutral scalars in weight components: tag, integer torus charges, vector."""

    def __init__(self, num=NUM):
        import su3_7_allorders as so
        w = so.Weights(num)
        self.w, self.md, self.pr = w, w.md, w.pr
        self.tag, self.q, self.vec = w.tag, w.q, np.array(w.vec)
        self.n = len(w.tag)
        # rows: torus (7), triality of Y1..X3 (6), sector, 6 k_1, 6 k_3, Q1, 2 Q2
        rows = []
        for t, q in zip(self.tag, self.q, strict=True):
            h = ru.H[ru.kind(t)]
            tri = [ru.LEGS[t].get(i, 0) for i in range(6)]
            q1 = 1 if t[0] in "EP" or t == "B1" else 0
            q2 = 2 if t in ("A", "B2", "B3") else (1 if t[0] in "CPF" else 0)
            rows.append([*q, *tri, ru.SECTOR[t[0]], *[int(6 * x) for x in h], q1, q2])
        self.m = np.array(rows, float).T
        self.cuts = []

    def term(self, on, off=None, top=60, linear=True, time_limit=20):
        """Lowest allowed monomial with all fields in `on` but at most one (exactly the given `off` pair if a list): counts or None."""
        n = self.n
        nt = 7
        # slack: 6 trialities (mod 3), sector (mod 6), k1 k2 k3 (6 k_i + 6), m0, m
        ns = 6 + 1 + 3 + 2
        a = np.zeros((nt + 6 + 1 + 3 + 2, n + ns))
        a[: nt + 7, :n] = self.m[: nt + 7]
        rhs = np.zeros(len(a))
        for i in range(6):
            a[nt + i, n + i] = -3
        a[nt + 6, n + 6] = -6
        for i in range(3):
            a[nt + 7 + i, :n] = self.m[nt + 7 + i]
            a[nt + 7 + i, n + 7 + i] = -6
            rhs[nt + 7 + i] = 6
        a[nt + 10, :n], a[nt + 10, n + 10], rhs[nt + 10] = self.m[nt + 10], -3, 1
        a[nt + 11, :n], a[nt + 11, n + 11], rhs[nt + 11] = self.m[nt + 11], -6, 4
        cons = [LinearConstraint(a, rhs, rhs)]
        up = np.zeros((1, n + ns))
        up[0, n + 10], up[0, n + 7] = 1, -1  # m0 <= k1
        cons.append(LinearConstraint(up, -np.inf, 0))
        ub = np.zeros(n)
        ub[on] = top
        if linear:
            free = np.ones(n, bool)
            free[on] = False
            ub[free] = 1
            row = np.zeros((1, n + ns))
            row[0, :n][free] = 1
            cons.append(LinearConstraint(row, 0, 1))
        if off is not None:
            lo = np.zeros(n)
            for f in off:
                lo[f] += 1
            ub = np.maximum(ub, lo)
        else:
            lo = np.zeros(n)
        cost = np.concatenate([np.ones(n), np.zeros(ns)])
        low = np.concatenate([lo, -200 * np.ones(7), np.zeros(5)])
        r = milp(cost, constraints=cons, integrality=np.ones(n + ns), bounds=Bounds(low, np.concatenate([ub, 200 * np.ones(ns)])), options={"time_limit": time_limit})
        if r.x is None:
            if r.status not in (2,):
                raise RuntimeError(f"undecided {r.status} {r.message}")
            return None
        return np.round(r.x[:n]).astype(int)

    def show(self, c):
        return " ".join(f"{self.tag[i]}{i}" + (f"^{c[i]}" if c[i] > 1 else "") for i in np.flatnonzero(c))

    def violates(self, mask):
        """A stored cut violated by the support mask, i.e. a monomial with at most one field outside."""
        if not self.cuts:
            return False
        c = np.array(self.cuts)
        return bool((c[:, ~mask].sum(1) <= 1).any())

    def maximal(self, rng, start=(), weights=None):
        on = np.zeros(self.n, bool)
        on[list(start)] = True
        order = rng.permutation(self.n)
        if weights is not None:
            order = np.argsort(rng.exponential(size=self.n) / weights)
        for f in order:
            if on[f]:
                continue
            on[f] = True
            if self.violates(on):
                on[f] = False
                continue
            t = self.term(np.flatnonzero(on))
            if t is not None:
                self.cuts.append(t)
                on[f] = False
        return on


def dflat(w, on, rng, tries=2):
    """Generic point on the support, flowed to D = 0; (unbroken structure, point, |D|) or None (also if the orbit is not closed)."""
    md = w.md
    gen = md.gen.reshape(-1, md.dim, md.dim)
    best = None
    for _ in range(tries):
        c = np.where(on, rng.normal(size=w.n) + 1j * rng.normal(size=w.n), 0)
        phi = c @ w.vec
        rank = np.linalg.matrix_rank(gen @ phi, 1e-10)
        z = w.pr.basis.conj().T @ phi
        z, _ = w.pr.flow(z, 600)
        if z is None:
            continue
        phi = w.pr.basis @ z
        d = float(np.linalg.norm(np.real((gen @ phi) @ phi.conj())))
        if d > 1e-9:
            continue
        ub, s = sf.unbroken(md, phi, 1e-3)
        if 48 - len(ub) != rank:  # the orbit is not closed and rounding has left it: not a D = 0 point of this support
            continue
        st = sf.structure(ub)
        if best is None or st < best[0]:
            best = (st, phi, d)
    return best


def main(seed, tries):
    w = Weights()
    rng = np.random.default_rng(seed)
    t0 = time.time()
    seen = {}
    f = open(DATA / "su3_7_supports.jsonl", "a")  # noqa: SIM115
    for k in range(tries):
        on = w.maximal(rng)
        key = tuple(np.flatnonzero(on).tolist())
        if key in seen:
            continue
        r = dflat(w, on, rng)
        seen[key] = r[0] if r else None
        blocks = {}
        for i in key:
            blocks[w.tag[i]] = blocks.get(w.tag[i], 0) + 1
        print(k, len(key), blocks, "->", r[0] if r else "not polystable", f"cuts {len(w.cuts)} [{time.time() - t0:.0f} s]", flush=True)
        f.write(json.dumps({"support": key, "blocks": blocks, "unbroken": r[0] if r else None}) + "\n")
        f.flush()
    return w, seen


if __name__ == "__main__":
    print(sr.pick(NUM)[0], sv.__name__)
    main(int(sys.argv[1]), int(sys.argv[2]))
