"""Independent check of the det-192 three-family models: embedding, breaking, extra matter.

Spectrum from det192_check_spectrum.py (own code). Here, for each model:
  embedding   Y = F - (2 a + b)/3 - w/2 with a, b, w the sums of the two halves of colour and
              weak; Y must annihilate every half separately, or it does not commute with the
              diagonal group. Levels, exact net content, F in L' with F.V integer (integral
              charge for every p in L'* + k V: all sectors, all mass levels).
  fields      weight states |p>, level-1 algebra E_a |p> = exp(i pi B(a, p)) |p + a>, B the strict
              lower triangle of the Gram matrix of L', on every left-handed massless field.
  breaking    singlets of SU(3) x SU(2) x U(1)_Y; sum v^+ T_A v + (Fayet-Iliopoulos) = 0 for all
              generators A; dimension of {X in the complex algebra: X v = 0}; rank of the
              derivative of D on the singlets, against dim(commutant of the Standard Model) - 1.
  extras      content before the breaking and without the eaten multiplets, adj(G) - adj(SM).
Signs: left-handed superfields of charge q, V_D = (g^2/2) (sum q |v|^2 + kappa Tr q)^2, kappa > 0.
F = 0 is not looked at.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE [MODEL ...]
"""

import json
import sys
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import det192_check_spectrum as sp
import numpy as np
from scipy.optimize import least_squares, minimize
from scipy.sparse import coo_matrix

OUT = Path(__file__).resolve().parents[1] / "data/det192_check_vevs.json"
NAMES = {(1, 0, 1, 1): "Q", (0, 1, 0, -4): "u", (0, 1, 0, 2): "d", (0, 0, 1, -3): "L",
         (0, 0, 0, 6): "e", (1, 1, 0, 0): "octet", (0, 0, 2, 0): "triplet"}
FAMILY = {(1, 0, 1, 1): 3, (0, 1, 0, -4): 3, (0, 1, 0, 2): 3, (0, 0, 1, -3): 3, (0, 0, 0, 6): 3}


class Embedding:
    def __init__(self, m):
        self.m = m
        c, w = m.col, m.weak
        self.halves = [*c, *w]
        d2 = m.den**2
        root = {tuple((3 * x).tolist()) for x in self.halves}
        assert root <= set(map(tuple, m.roots.tolist())), "a half is not a gauge root"
        g = m.dot(np.array(self.halves), np.array(self.halves))
        want = np.zeros((6, 6), int) + 2 * np.eye(6, dtype=int)
        want[0, 1] = want[1, 0] = want[2, 3] = want[3, 2] = -1
        assert (g == d2 * want).all(), g
        self.a, self.b, self.w = c[0] + c[2], c[1] + c[3], w[0] + w[1]
        # Y over 6 den
        self.y = 6 * m.f - 2 * (2 * self.a + self.b) - 3 * self.w
        self.on_halves = [int(x) for x in m.dot(self.y, np.array(self.halves))]
        f = Fr(1, d2)
        self.levels = (Fr(int(m.dot(self.a, self.a)), 2 * d2),
                       Fr(int(m.dot(self.w, self.w)), 2 * d2),
                       2 * Fr(int(m.dot(self.y, self.y)), 36 * d2))
        c = m.dot(m.f, m.big)
        self.f_in = bool((c % d2 == 0).all()) and self.in_lattice(m.f)
        self.fv = f * int(m.dot(m.f, m.v))
        self.f2 = f * int(m.dot(m.f, m.f))

    def in_lattice(self, x):
        z = np.round(x / self.m.den @ sp.FORM @ self.m.dual.T).astype(int)
        return bool((z @ self.m.big == x).all())

    def label(self, p):
        """(l1, l2, 2T, 6Y) of p (over 3 den); b counts as first root, so Q is a triplet."""
        m, d2 = self.m, self.m.den**2
        z = [int(m.dot(p, x)) for x in (self.b, self.a, self.w)]
        assert all(x % (3 * d2) == 0 for x in z)
        y = Fr(int(m.dot(p, self.y)), 3 * d2)                   # 6 Y
        return (*[x // (3 * d2) for x in z], y)


def su3(l1, l2):
    """Weights of an SU(3) representation, from the Gelfand-Tsetlin patterns."""
    out = Counter()
    a, b = l1 + l2, l2
    for x in range(b, a + 1):
        for y in range(0, b + 1):
            for z in range(y, x + 1):
                n1, n2 = z, x + y - z
                n3 = a + b - x - y
                out[n1 - n2, n2 - n3] += 1
    return out


def decompose(w):
    """{label: number} -> {highest weight: number}; exact, asserts a true character."""
    w = Counter({k: v for k, v in w.items() if v})
    out = {}
    while w:
        t = max(w, key=lambda k: (k[0] + k[1], k[2], k))         # highest in the rho order
        n = w[t]
        assert n > 0 and min(t[:3]) >= 0, (t, n)
        out[t] = n
        for (x, y), c in su3(*t[:2]).items():
            for z in range(-t[2], t[2] + 1, 2):
                k = (x, y, z, t[3])
                w[k] -= n * c
                assert w[k] >= 0, k
                if not w[k]:
                    del w[k]
    return out


def bar(t):
    return (t[1], t[0], t[2], -t[3])


def net(c):
    return {t: n - c.get(bar(t), 0) for t, n in c.items() if n > c.get(bar(t), 0)}


def show(c):
    """Pairs and self-conjugate fields, by name."""
    out = {}
    for t, n in sorted(c.items()):
        if t == (0, 0, 0, 0):
            out["singlets"] = n
        elif bar(t) == t:
            out[NAMES.get(t, str(t))] = n
        elif t in NAMES or bar(t) not in NAMES and t > bar(t):
            k = min(n, c.get(bar(t), 0))
            if k:
                out[NAMES.get(t, str(tuple(map(str, t)))) + " pairs"] = k
    return out


class Fields:
    """All left-handed massless fields and the matrices of the 22 + roots generators."""

    def __init__(self, m):
        self.m = m
        ch = np.linalg.cholesky(m.gram.astype(float))
        self.frame = sp.FORM @ m.fb.T @ np.linalg.inv(ch).T / (3 * m.den)
        coord = sp.FORM @ m.dual.T / (3 * m.den)
        lab, half = [], Fr(1, 2)
        rs = set(map(tuple, m.roots.tolist()))
        for p, r, f, k, n in m.states:
            if f and r[0] == half and not (k == 0 and p in rs):
                lab += [(k, tuple(r), c, p) for c in range(n)]
        self.at = {x: i for i, x in enumerate(lab)}
        assert len(self.at) == len(lab)
        self.lab = lab
        self.ip = np.array([x[3] for x in lab])
        self.p = self.ip @ self.frame                           # charges, orthonormal
        self.rootp = m.roots @ self.frame
        low = np.tril(m.gram, -1)
        co = self.ip @ coord
        self.e = []
        for r in m.roots:
            a = np.round(r @ coord)
            ph = np.exp(1j * np.pi * (co @ (a @ low)))
            to = np.flatnonzero(np.abs(self.ip @ sp.FORM @ r + 9 * m.den**2) < 1)
            j = [self.at[(*lab[i][:3], tuple((self.ip[i] + r).tolist()))] for i in to]
            self.e.append(coo_matrix((ph[to], (j, to)), shape=(len(lab),) * 2).tocsr())
        self.index = {tuple(r.tolist()): i for i, r in enumerate(m.roots)}
        self.trace = self.p.sum(0)

    def algebra_error(self):
        """Every pair: [E_a, E_b] = 0, phase x E_(a+b), or phase x a.H for b = -a."""
        worst, r = 0., self.m.roots
        for i in range(len(r)):
            for j in range(i):
                c = self.e[i] @ self.e[j] - self.e[j] @ self.e[i]
                k = self.index.get(tuple((r[i] + r[j]).tolist()))
                if k is not None:
                    t = self.e[k].toarray()
                elif not (r[i] + r[j]).any():
                    t = np.diag(self.p @ self.rootp[i]).astype(complex)
                    d = self.e[i].conj().T - self.e[j] * self.phase(i, j)
                    worst = max(worst, abs(d).max())
                else:
                    t = np.zeros(c.shape)
                n = np.vdot(t, t).real
                z = np.vdot(t, c.toarray()) / n if n else 0
                if n:
                    worst = max(worst, abs(abs(z) - 1))
                worst = max(worst, np.abs(c.toarray() - z * t).max())
        return worst

    def phase(self, i, j):
        """E_i^+ = phase E_j for opposite roots."""
        a, b = self.e[i].conj().T.tocsr(), self.e[j]
        return b.multiply(a.conj()).sum().conjugate() / max(1, b.nnz)

    def singlets(self, emb):
        """Orthonormal basis of the fields killed by the whole Standard Model algebra."""
        idx = [self.index[tuple((3 * x).tolist())] for x in emb.halves]
        zero = np.array([i for i, x in enumerate(self.ip) if emb.label(x) == (0, 0, 0, 0)])
        gens = [self.e[idx[0]] + self.e[idx[2]], self.e[idx[1]] + self.e[idx[3]],
                self.e[idx[4]] + self.e[idx[5]]]
        gens += [g.conj().T.tocsr() for g in gens]
        mm = sum((g[:, zero].conj().T @ g[:, zero]).toarray() for g in gens)
        s, v = np.linalg.eigh(mm)
        assert not ((s > 1e-9) & (s < 1e-2)).any()
        out = np.zeros((len(self.p), int((s < 1e-9).sum())), complex)
        out[zero] = v[:, s < 1e-9]
        self.sm = gens
        return out

    def moments(self, v):
        """(22 Cartan components, complex component of each positive root)."""
        return self.p.T @ np.abs(v)**2, np.array([np.vdot(v, e @ v) for e in self.pos])

    def solve(self, b, seeds=20):
        """v = b c with sum |v|^2 p + T = 0 (kappa scaled to 1) and all root components 0."""
        g = np.random.default_rng(3).normal(size=22)
        self.pos = [e for e, r in zip(self.e, self.rootp, strict=True) if r @ g > 0]
        t, n = self.trace, b.shape[1]

        def res(c):
            v = b @ (c[:n] + 1j * c[n:])
            d, z = self.moments(v)
            return np.concatenate([d + t, z.real * 2**.5, z.imag * 2**.5]) / np.linalg.norm(t)

        def jac(c):
            v = b @ (c[:n] + 1j * c[n:])
            row = [2 * (self.p.T * v.conj()) @ b]               # d D = 2 Re(row dc)
            rr = np.real(row[0])
            top = np.hstack([rr, -np.imag(row[0])])
            x, y = [], []
            for e in self.pos:
                left, right = (e.conj().T @ v).conj() @ b, (e @ v)
                # <v|E dv> + <dv|E v>
                q = right @ b.conj()
                d = np.concatenate([left + q, 1j * left - 1j * q])
                x.append(d.real * 2**.5)
                y.append(d.imag * 2**.5)
            return np.vstack([top, x, y]) / np.linalg.norm(t)

        def f(c):
            r = res(c)
            return r @ r, 2 * r @ jac(c)
        self.jac = jac
        for seed in range(seeds):
            c = np.random.default_rng(seed).normal(size=2 * n) * .5
            a = minimize(f, c, jac=True, method="L-BFGS-B", options={"maxiter": 3000})
            if a.fun < 1e-6:
                a = least_squares(res, a.x, jac, xtol=1e-15, ftol=1e-15, gtol=1e-15)
                return a.x, float(np.abs(res(a.x)).max()), seed
        return a.x, float(np.abs(res(a.x)).max()), -1

    def unbroken(self, v):
        x = np.array([self.p[:, i] * v for i in range(22)] + [e @ v for e in self.e]).T
        s = np.linalg.svd(x, compute_uv=False)
        s = np.concatenate([s, np.zeros(max(0, x.shape[1] - len(s)))])
        k = int((s < 1e-7 * s[0]).sum())
        return k, float(s[-k - 1] / s[0]), float(s[-k] / s[0])


def check(name):
    m = sp.Model(name)
    tot = m.summary()
    em = Embedding(m)
    print(f"{name} | Y on the six half roots {em.on_halves} | levels", *map(str, em.levels),
          "| F in L'", em.f_in, "F.V", em.fv, "F^2", em.f2)
    w = Counter()
    for p, n in tot.items():
        w[em.label(p)] += n
    adj = Counter(em.label(r) for r in m.roots)
    adj[0, 0, 0, 0] += 22
    content, gauge = decompose(w), decompose(adj)
    q = {(t[3] + 3 * t[2] + 2 * (t[0] + 2 * t[1])) % 6 for t in w}      # 6 F.p mod 6, all weights
    print("  net", {NAMES.get(t, str(t)): n for t, n in net(content).items()}, "exactly three",
          net(content) == FAMILY, "| charge integral, massless", q == {0})
    print("  extras before breaking", show(content))
    eaten = Counter(gauge)
    for t in ((1, 1, 0, 0), (0, 0, 2, 0), (0, 0, 0, 0)):
        eaten[t] -= 1
    after = Counter(content)
    after.subtract(eaten)
    assert min(after.values()) >= 0
    after = {t: n for t, n in after.items() if n}
    print("  eaten by broken generators", {NAMES.get(t, str(tuple(map(str, t)))): n
                                           for t, n in sorted(eaten.items()) if n})
    print("  extras after it", show(after), "net unchanged", net(after) == FAMILY, flush=True)
    f = Fields(m)
    ty = float(sum(n * Fr(int(m.dot(np.array(p), em.y)), 18 * m.den**2) for p, n in tot.items()))
    b = f.singlets(em)
    com = gauge[0, 0, 0, 0]
    assert b.shape[1] == content[0, 0, 0, 0]
    print(f"  algebra error {f.algebra_error():.1e} | Tr Y {ty} | singlets {b.shape[1]}, commutant "
          f"of the Standard Model in G: dimension {com}")
    c, r, seed = f.solve(b)
    n = b.shape[1]
    v = b @ (c[:n] + 1j * c[n:])
    s = np.linalg.svd(f.jac(c), compute_uv=False)
    rank = int((s > 1e-7 * s[0]).sum())
    k, gap, below = f.unbroken(v)
    sm = max(np.abs(g @ v).max() for g in f.sm)
    print(f"  D-flat point: worst D (|T| = 1) {r:.1e}, seed {seed} | unbroken dimension {k}, "
          f"singular values {gap:.1e}, {below:.1e} | rank of dD {rank} (needs {com - 1}), "
          f"least kept {s[rank - 1] / s[0]:.1e} | Standard Model on v {sm:.1e}", flush=True)
    vev = [{"sector": x[0], "copy": x[2], "p": " ".join(str(Fr(int(t), 3 * m.den)) for t in x[3]),
            "v": [round(z.real, 12), round(z.imag, 12)]} for x, z in zip(f.lab, v, strict=True)
           if abs(z) > 1e-12]
    return {"model": name, "unbroken": k, "worst D": r, "vev": vev}


if __name__ == "__main__":
    OUT.write_text(json.dumps([check(x) for x in sys.argv[1:] or ["26:1055", "26:1059", "25:203"]],
                              indent=0))
