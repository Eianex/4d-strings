# ruff: noqa: E501
"""Polynomials of W on chosen components of the SU(3)^7 model, and the F and D equations on the 64 neutral scalars (task su3-7-vacuum).

Every invariant of su3_7_w.py is expanded on the weight-zero monomials of its content by a linear fit at random points (checked at
other points).  Stored per invariant, so W can be redrawn at once.
Run: python FILE TOP          tables of W on the neutral scalars and of all mass matrices, degree <= TOP (/tmp/su3-7-vacuum/poly_TOP.pkl)
"""

import itertools
import math
import pickle
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import su3_7_flat as sf
import su3_7_pairs as sp
import su3_7_rules as ru
import su3_7_w as sw

TMP = Path("/tmp/su3-7-vacuum")
VAC = sw.VAC


# Yukawa couplings: weights of (Q up, u^c, H down), (Q down, d^c, L up) and (L up, L down, e^c)
TRIPLES = {"top": [((-1, 0), 1, 1), ((1, 0), 0, -4), ((0, 0), -1, 3)], "down": [((-1, 0), -1, 1), ((1, 0), 0, 2), ((0, 0), 1, -3)],
           "lep": [((0, 0), 1, -3), ((0, 0), -1, -3), ((0, 0), 0, 6)]}


class Vars:
    """Variables: the 64 neutral scalars, then the copies of one weight of a sector (x) and of its partner (y)."""

    def __init__(self, sector=None):
        self.names, comps, tor = sw.neutral_components()
        self.comps = {k: list(v) for k, v in comps.items()}
        self.part = [0] * 64
        full = sp.components()
        keys = [] if sector is None else TRIPLES[sector] if sector in TRIPLES else [sp.KEYS[sector], sp.anti(sp.KEYS[sector])]
        self.parts = len(keys)
        for part, key in enumerate(keys):
            for nm, ix, _, col, t3, y6 in full:
                if (col, t3, y6) == key:
                    self.comps.setdefault(nm, []).append((ix[0] if nm[0] == "P" else ix, len(self.names), 1.0))
                    self.names.append(nm)
                    self.part.append(part + 1)
        # full Cartan weights (12) of each variable, from its index tuples
        self.weight = np.zeros((len(self.names), 18), int)
        for nm, v in self.comps.items():
            for ix, var, _ in v:
                w = np.zeros((6, 3), int)
                for (f, s), i in zip(sw.axes(nm), ix, strict=True):
                    w[f, i] += s
                w0 = np.concatenate([w[0] - w[2], w[1], w[3], w[4], w[5], np.zeros(3, int)])  # colour: only the diagonal is seen by A
                w0 = np.concatenate([[w0[0] - w0[1], w0[1] - w0[2]], *[[w0[3 * k] - w0[3 * k + 1], w0[3 * k + 1] - w0[3 * k + 2]] for k in (1, 2, 3, 4)], np.zeros(8, int)])
                self.weight[var] = w0
        self.tensor = {}
        for nm in ru.NAMES:
            v = self.comps.get(nm, [])
            ids = sorted({x[1] for x in v})
            t = np.zeros((len(ids), *(3,) * len(sw.axes(nm))))
            for ix, var, c in v:
                t[(ids.index(var), *ix)] += c
            self.tensor[nm] = (ids, t)

    def dense(self, z):
        """{block: batch of tensors} at the values z (batch, variables)."""
        return {nm: np.tensordot(z[:, ids], t, 1) for nm, (ids, t) in self.tensor.items()}

    def monomials(self, c):
        """Weight-zero monomials of a content with exactly one variable of every part."""
        part = np.array(self.part)
        n_ = self.parts
        w = np.hstack([self.weight, *[(part == k + 1)[:, None] for k in range(n_)]]).astype(int)
        goal = np.array([0] * self.weight.shape[1] + [1] * n_)
        fine = lambda s: all(x <= 1 for x in s[len(s) - n_ :]) if n_ else True  # noqa: E731
        cur = {(0,) * w.shape[1]: [()]}
        blocks = [(x, n) for x, n in c.items() if n]
        blocks.sort(key=lambda t: len(self.tensor[t[0]][0]) ** t[1])
        for k, (nm, n) in enumerate(blocks):
            by = defaultdict(list)
            for m in itertools.combinations_with_replacement(self.tensor[nm][0], n):
                s = tuple(w[list(m)].sum(0).tolist())
                if fine(s):
                    by[s].append(m)
            new = defaultdict(list)
            for a, la in cur.items():
                if k == len(blocks) - 1:
                    lb = by.get(tuple((goal - np.array(a)).tolist()))
                    if lb:
                        new[tuple(goal.tolist())] += [x + y for x in la for y in lb]
                else:
                    for b, lb in by.items():
                        s = tuple(x + y for x, y in zip(a, b, strict=True))
                        if fine(s):
                            new[s] += [x + y for x in la for y in lb]
            cur = new
        return sorted(tuple(sorted(m)) for v in cur.values() for m in v)

    def expand(self, fields, pats, rng):
        """(monomials, matrix [monomial, invariant]) of a list of invariants."""
        c = Counter(fields)
        ms = self.monomials(c)
        if not ms:
            return [], np.zeros((0, len(pats)))
        part = np.array(self.part)
        groups = defaultdict(list)
        for i, m in enumerate(ms):
            groups[tuple(x for x in m if part[x])].append(i)
        out = np.zeros((len(ms), len(pats)))
        for ch, ids in groups.items():  # one charged field of every part at a time
            idx = np.array([ms[i] for i in ids])
            n = len(ids) + 8
            on = part == 0
            on[list(ch)] = True
            z = np.exp(2j * np.pi * rng.random((n, len(part)))) * rng.uniform(0.7, 1.3, (n, len(part))) * on
            # weights force equal powers of the parts, so one phase average on the first part leaves the multilinear terms
            v1 = 0
            for a in 1j ** np.arange(4) if self.parts else [1]:
                d = self.dense(z * np.where(part == 1, a, 1))
                v1 = v1 + np.array([sw.value(fields, p, d) for p in pats]).T * np.conj(a) / (4 if self.parts else 1)
            mon = np.prod(z[:, idx], axis=2)
            co, *_ = np.linalg.lstsq(mon, v1, rcond=None)
            err = np.abs(mon @ co - v1).max()
            assert err < 1e-7 * max(1, np.abs(v1).max()), (fields, err)
            assert np.abs(co.imag).max() < 1e-8
            out[ids] = co.real
        out[np.abs(out) < 1e-9] = 0
        keep = np.abs(out).max(1) > 0
        return [m for m, k in zip(ms, keep, strict=True) if k], out[keep]


def tables(top, sectors=("Q", "u", "d", "e", "L", "8", "W", "top", "down", "lep"), path=None):
    lib = sw.library(top, sw.at_most_two)
    rng = np.random.default_rng(3)
    out, t0 = {}, time.time()
    v = Vars()
    out["N"] = [(k, len(f), *v.expand(f, p, rng)) for k, (f, p) in lib.items() if p and set(f) <= VAC]
    print("W on the neutral scalars:", Counter(r[1] for r in out["N"] if r[2]), "contents,", sum(len(r[2]) for r in out["N"]), f"monomials [{time.time() - t0:.0f} s]", flush=True)
    for s in sectors:
        v = Vars(s)
        blocks = {n for n, p in zip(v.names, v.part, strict=True) if p}
        rows = []
        for k, (f, p) in lib.items():
            ch = [x for x in f if x not in VAC]
            if p and len(ch) <= 2 and set(f) & blocks:
                m, co = v.expand(f, p, rng)
                if m:
                    rows.append((k, len(f), m, co))
        out[s] = (v.names[64:], v.part[64:], rows)
        print(s, dict(Counter(v.part[64:])), Counter(r[1] for r in rows), sum(len(r[2]) for r in rows), f"[{time.time() - t0:.0f} s]", flush=True)
        (path or TMP / f"poly_{top}.pkl").write_bytes(pickle.dumps(out))
    return out


def norm(k):
    """1 / product of factorials of the repeated blocks."""
    r = 1.0
    for x in k.split():
        if "^" in x:
            r /= math.factorial(int(x.split("^")[1]))
    return r


def draw(rows, seed, law="A", top=99):
    """Coefficients: one per independent invariant; law A modulus 0.5 to 1.5, law B log-uniform 1/3 to 3; random signs."""
    out = {}
    for k, n, *_ in rows:
        if n > top:
            continue
        rng = np.random.default_rng([seed, *map(ord, k)])
        m = rows_len(rows, k)
        r = rng.uniform(0.5, 1.5, m) if law == "A" else 3 ** rng.uniform(-1, 1, m)
        out[k] = r * rng.choice([-1, 1], m) * norm(k)
    return out


def rows_len(rows, k):
    return next(r[3].shape[1] for r in rows if r[0] == k)


def embedding(v, md):
    """Columns: the variables as vectors of su3_7_flat.Model."""
    e = np.zeros((md.dim, len(v.names)), complex)
    for nm, (ids, t) in v.tensor.items():
        at, _, d = md.blocks[nm]
        for i, x in zip(ids, t, strict=True):
            y = np.array([2**0.5 * np.trace(g @ x) for g in sf.GM]) if nm[0] == "P" else x.ravel()
            e[at : at + int(np.prod(d)), i] = y
    assert np.abs(e.conj().T @ e - np.eye(len(v.names))).max() < 1e-12
    return e


if __name__ == "__main__":
    tables(int(sys.argv[1]))
