# ruff: noqa: E501
"""Mass matrices of an a2cubed model at vacua of Standard Model singlets (a2cubed-flat).

Terms: every hidden-SU(2) multiplet monomial with at most kmax vevs that passes the rules of
a2cubed_flat_lib.py; for each complete pairing of its doublets one random coefficient of modulus 1/3..3.
The functions are exact in the rules; coefficients are random, so sizes are only indicative.
"""

import itertools

import a2cubed_flat_lib as fl
import numpy as np
from scipy.optimize import minimize

PAIRS = {"d": ("d", "dc"), "L": ("H", "L"), "e": ("e", "ec"), "S": ("S", "Sc"), "T": ("T", "T")}


def pairings(n):
    if n == 0:
        yield ()
        return
    for j in range(1, n):
        rest = [k for k in range(1, n) if k != j]
        for p in pairings(n - 2):
            yield ((0, j), *((rest[a], rest[b]) for a, b in p))


class Masses:
    def __init__(self, f, on, kmax, kinds=PAIRS):
        self.f, self.on, self.kmax = f, sorted(on), kmax
        up = f.up[3] if f.nh else {}
        assert f.nh <= 1
        self.mult = {}  # component -> (multiplet = lower component, 0 lower / 1 upper) or (i, None)
        for i in range(f.n):
            if i in up:
                self.mult[i] = (i, 0)
            else:
                j = next((a for a, b in up.items() if b == i), None)
                self.mult[i] = (i, None) if j is None else (j, 1)
        self.mono = fl.Monomials(f, on, kmax)
        self.low = self.lowest_weights()
        self.terms = {}
        for name in kinds:
            a, b = PAIRS[name]
            for i, j in itertools.product(f.of[a], f.of[b]):
                if name == "T" and i > j:
                    continue
                self.terms[name, i, j] = {
                    k: self.collect(i, self.low[j], k) for k in range(1, kmax + 1)
                }

    def lowest_weights(self):
        """Component of each multiplet that is the conjugate weight of the highest one of the partner."""
        f, out = self.f, {}
        down = [{b: a for a, b in u.items()} for u in f.up[:3]]
        for i in range(f.n):
            j = i
            go = True
            while go:
                go = False
                for d in down:
                    if j in d:
                        j, go = d[j], True
            out[i] = j
        return out

    def collect(self, i, j, k):
        """{multiplet monomial of vevs}; the pair components i, j are fixed."""
        return {tuple(sorted(self.mult[x][0] for x in m)) for m in self.mono.allowed((i, j), k)}

    def doublet(self, i, v):
        """(lower, upper) of the multiplet i for the vevs v (dict component -> number)."""
        up = self.f.up[3]
        return np.array([v.get(i, 0), v.get(up[i], 0)])

    def matrix(self, name, v, rng, kmax=None, by_k=False):
        """Mass matrix; vevs outside `v` are zero. by_k: list of matrices per k."""
        a, b = (self.f.of[x] for x in PAIRS[name])
        kmax = kmax or self.kmax
        out = np.zeros((kmax + 1, len(a), len(b)), complex)
        shared = {}
        for (nm, i, j), t in self.terms.items():
            if nm != name:
                continue
            for k, monos in t.items():
                if k > kmax:
                    continue
                for m in sorted(monos):
                    out[k, a.index(i), b.index(j)] += self.value(i, j, m, v, rng, shared)
        if name == "T":
            out = out + np.swapaxes(out, 1, 2)
        return out if by_k else out.sum(0)

    def value(self, i, j, m, v, rng, shared):
        # coefficients shared by the two components of a hidden doublet among the pair fields
        ex = [self.mult[x if x == i else self.low[x]] for x in (i, j)]
        key = tuple(self.mult[x][0] for x in (i, self.low[j])), m
        neu = [x for x in m if x not in self.f.up[3]]
        dou = [self.doublet(x, v) for x in m if x in self.f.up[3]]
        for _, c in ex:
            if c is not None:
                dou.append(np.eye(2)[c])
        assert len(dou) % 2 == 0
        if key not in shared:
            n = max(1, len(list(pairings(len(dou)))))
            shared[key] = np.exp(rng.uniform(-np.log(3), np.log(3), n) + 2j * np.pi * rng.random(n))
        val = 0
        for c, p in zip(shared[key], pairings(len(dou)), strict=True):
            for s, t in p:
                c = c * (dou[s][0] * dou[t][1] - dou[s][1] * dou[t][0])
            val += c
        for x in neu:
            val = val * v.get(x, 0)
        return val


def flat_point(f, v, c=1.0):
    """D-flat point on the complexified gauge orbit of the vevs v (dict): minimum of the Kempf-Ness
    function, Cartan and hidden SU(2). Returns (vevs, largest |D| left)."""
    idx = sorted(v)
    x = f.x[idx] / 2592
    g = np.linalg.svd(x)[2][: np.linalg.matrix_rank(x)]  # directions the vevs see
    q, t = x @ g.T, c * (f.t / 2592) @ g.T
    up = f.up[3] if f.nh else {}
    low = np.array([v[i] for i in idx], complex)
    par = np.array([v.get(next((a for a, b in up.items() if b == i), -1), 0) for i in idx], complex)
    non = bool(par.any())

    def fun(p):
        z = p[-2] + 1j * p[-1]
        a = low + z * par
        e = np.exp(np.clip(q @ p[:-2], -200, 200))
        val = (np.abs(a) ** 2 * e).sum() + t @ p[:-2]
        gz = 2 * (np.conj(a) * par * e).sum() if non else 0
        return val, np.concatenate([(np.abs(a) ** 2 * e) @ q + t, [np.real(gz), -np.imag(gz)]])

    r = minimize(
        fun,
        np.zeros(q.shape[1] + 2),
        jac=True,
        method="BFGS",
        options={"gtol": 1e-10, "maxiter": 5000},
    )
    z = r.x[-2] + 1j * r.x[-1]
    new = (low + z * par) * np.exp(q @ r.x[:-2] / 2)
    return dict(zip(idx, new, strict=True)), float(np.abs(r.jac).max())


def matching(m):
    """Largest matching of a boolean matrix."""
    hit = {}

    def go(i, seen):
        for j in np.flatnonzero(m[i]):
            if j not in seen:
                seen.add(j)
                if j not in hit or go(hit[j], seen):
                    hit[j] = i
                    return True
        return False

    return sum(go(i, set()) for i in range(len(m)))
