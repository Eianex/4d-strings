# ruff: noqa: E501, E741
r"""One vacuum of A7^2 D5^2 c 5 (k_Y = 14/3, SU(2) confining) with F = 0 (three and four fields), D = 0, ONE light Higgs pair and asked quark couplings  (task flavor-forces, step 2c)

Unknowns: neutral values v (units 1/sqrt(alpha')), light Higgs directions hu, hd, light d frame, left and right turns, and the up coupling, which is NOT asked.
Rule for the Higgs, fixed before the search: the doublets LP, L0 (12) and H2b, H0a, H2a (12) have the mass matrix M12 (every entry at its lowest order); one zero mode.  hd = its left null vector (it does not depend on the unknown
coefficient of the six-field column H2a), hu = its right null vector.  The leptons are the three copies of L1a, which have no mass term with three or four fields.
K = coefficient of the four-field terms over g: 2.235 g for |C| = 1 (own derivation: gamma functions, 1/sqrt(3) of the supercurrent, g_c = g sqrt(alpha') / 4 pi).
Every equation is a polynomial in the complex unknowns (class Poly) or a hermitian quadratic form; Levenberg-Marquardt and least-norm Newton steps.
"""
import itertools
import json
import pathlib
import sys

import numpy as np
from asym_planes2_strings import tensor
from flavor_forces_model import Model
from relations15_vacuum import UNIT, System, W

DATA = pathlib.Path(__file__).parents[1] / "data"
GAM = 24.32 * 2 / (4 * np.pi * 3**.5)                                  # 2.235


def string(kind="c5"):
    from flavor_forces_model import load
    f = DATA / "flavor_forces_strings.json"
    if not f.exists():
        out = {}
        for k, a in {"c5": ("A7^2D5^2 c", 5, 4.6667, "A1"), "c28": ("A5^4D4 c", 28, 3.6667, "A1+A1")}.items():
            m, r = load("/tmp/flavor-forces/scan2.json", *a)
            out[k] = {"case": a[0], "kind": a[1], "kY": a[2], "confining": a[3], "x": [np.round(v, 9).tolist() for v in json.loads(open("/tmp/flavor-forces/scan2.json").read())[a[0]][a[1]]["x"]], "w": r["w"]}
        f.write_text(json.dumps(out) + "\n")
    o = json.loads(f.read_text())[kind]
    return Model(o["case"], [np.array(v) for v in o["x"]], o["w"]), o


class Poly:
    """Polynomials: rows (equation, coefficient, variables); variable index -1 = the constant 1."""

    def __init__(self, n, width=6):
        self.n, self.w, self.rows, self.neq = n, width, [], 0

    def new(self, k):
        self.neq += k
        return np.arange(self.neq - k, self.neq)

    def add(self, eq, c, *var):
        self.rows.append((eq, c, [*var, *[self.n] * (self.w - len(var))]))

    def done(self):
        self.e = np.array([r[0] for r in self.rows])
        self.c = np.array([r[1] for r in self.rows], complex)
        self.v = np.array([r[2] for r in self.rows])
        return self

    def __call__(self, z, jac=True):
        y = np.append(z, 1.)[self.v]
        f = np.zeros(self.neq, complex)
        np.add.at(f, self.e, self.c * y.prod(1))
        if not jac:
            return f
        J = np.zeros((self.neq, self.n + 1), complex)
        for k in range(self.w):
            np.add.at(J, (self.e, self.v[:, k]), self.c * np.delete(y, k, 1).prod(1))
        return f, J[:, :self.n]


def pairing(m, a, b):
    """Invariant of two multiplets of conjugate representations: {(state of a, state of b): sign}."""
    (A, I), (B, J) = m.mult[a], m.mult[b]
    qa, qb = [m.state[A][i][2] for i in I], [m.state[B][j][2] for j in J]
    R = m.F.roots
    prs = [(i, j) for i, p in zip(I, qa, strict=True) for j, q in zip(J, qb, strict=True) if np.abs(R @ (p + q)).max() < 1e-6 and np.abs((p + q) @ (p + q) - min((x + y) @ (x + y) for x in qa for y in qb)) < 1e-6]
    at = {p: k for k, p in enumerate(prs)}
    eq = {}
    for r in range(len(R)):
        for (i, j), k in at.items():
            for src, (dst, e) in m.act[A][r].items():
                if dst == i:
                    eq.setdefault((r, src, j), []).append((k, e))
            for src, (dst, e) in m.act[B][r].items():
                if dst == j:
                    eq.setdefault((r, i, src), []).append((k, e))
    M = np.zeros((max(1, len(eq)), len(prs)))
    for z, v in enumerate(eq.values()):
        for k, e in v:
            M[z, k] += e
    s, vt = np.linalg.svd(M)[1:]
    null = vt[(s > 1e-9).sum():]
    assert len(null) == 1, (a, b, len(null), len(prs))
    x = null[0] / np.abs(null[0]).max()
    return {p: float(np.round(x[k], 9)) for p, k in at.items()}


def cubics():
    """Tensor of three planes and three points of one class: S(U) p(T) - p(U) S(T), S = sum of cubes, p = product (polarised)."""
    S, p = np.zeros((3, 3, 3)), np.zeros((3, 3, 3))
    for i in range(3):
        S[i, i, i] = 1
    for q in itertools.permutations(range(3)):
        p[q] = 1 / 6
    return np.einsum("ijk,abc->ijkabc", S, p) - np.einsum("ijk,abc->ijkabc", p, S)


def matter_terms(m, pattern, signs=None):
    """[(multiplets of the invariant, [(monomial, coefficient, tensor)])] with a sign for every invariant."""
    for name, K in m.all[pattern].items():
        s = 1 if signs is None else signs.get(name, 1)
        yield name, [(mon, s * c, tensor([m.state[a][i][0] for a, i in mon])) for mon, c in K]


class Fit:
    """c 5.  Blocks of unknowns: v (3 x neutral), hu (12: H2b 6, H0a 3, H2a 3), hd (12: LP 9, L0a 3), D (9 x 3), A (3 x 3), R (3 x 3), yu (1)."""

    UP = ("H2b", "H0a", "H2a")
    DOWN = ("LPa", "L0a")

    def __init__(self, m, g, ask, signs=None, seed=0, off=(), norm=None, light=None):
        self.norm = norm or {}
        self.m, self.g, self.K, self.ask = m, g, GAM * g, ask
        self.w = W(m.N, m.g, self.K, seed)
        self.S = System(self.w, m.g)
        self.nN = 3 * len(m.st["N"])
        self.block = {}
        n = 0
        for k, d in (("v", self.nN), ("hu", 12), ("hd", 12), ("D", 27), ("A", 9), ("R", 9), ("yu", 1)):
            self.block[k] = slice(n, n + d)
            n += d
        self.light = light                                             # size asked for the two smaller masses of the dt0a pairs
        if light is not None:
            self.block["X"], self.block["Z"] = slice(n, n + 6), slice(n + 6, n + 24)
            n += 24
        self.n = n
        self.pos = {}                                                  # (species, state) -> first index inside its block
        for blk, names in (("hu", self.UP), ("hd", self.DOWN), ("dcol", ("dPa",)), ("ucol", ("u1a",))):
            k = 0
            for a in names:
                sp, orb = m.mult[a]
                for i in orb:
                    self.pos[blk, sp, i] = k
                    k += 3
        self.signs = signs or {}
        self.free = np.ones(n, bool)
        for a in off:
            for i in m.mult[a][1]:
                self.free[3 * i:3 * i + 3] = False
        self.build()

    def z(self, k, i):
        return self.block[k].start + i

    def mass_higgs(self, P, left, right):
        """Adds M12 . hu (equations `left`, 12) and hd . M12 (equations `right`, 12)."""
        m = self.m

        def put(l, h, c, T, vs):
            """l, h = (species, state); T[l copy, h copy, v copies ...]"""
            i0, j0 = self.pos["hd", *l], self.pos["hu", *h]
            for ix in zip(*np.nonzero(T), strict=True):
                val = c * T[ix]
                V = [3 * s + a for s, a in zip(vs, ix[2:], strict=True)]
                P.add(left[i0 + ix[0]], val, self.z("hu", j0 + ix[1]), *V)
                P.add(right[j0 + ix[1]], val, self.z("hd", i0 + ix[0]), *V)
        self.M12 = []
        for _, K in matter_terms(m, ("L or H_d", "H_u"), self.signs):
            for mon, c, T in K:
                l = next(k for k, f in enumerate(mon) if f[0] == "L or H_d")
                h = next(k for k, f in enumerate(mon) if f[0] == "H_u")
                if ("hd", *mon[l]) not in self.pos or ("hu", *mon[h]) not in self.pos:
                    continue
                o = [k for k in range(len(mon)) if k not in (l, h)]
                put(mon[l], mon[h], c * (self.K if len(mon) == 4 else 1), np.transpose(T, [l, h, *o]), [mon[k][1] for k in o])
        # six fields: LP (NPa NPa) H2a N2c N2e, coefficient K^2 (assumed size; hd does not depend on it)
        T6 = cubics()                                                  # planes: LP, NPa, NPa; points: H2a, N2c, N2e
        T6 = np.transpose(T6, [0, 3, 1, 2, 4, 5])
        h, c2 = m.mult["H2a"][1][0], m.mult["N2c"][1][0]
        for (i, j), s in pairing(m, "NPa", "NPa").items():
            for (l, e), r in pairing(m, "LPa", "N2e").items():
                put(("L or H_d", l), ("H_u", h), s * r * self.K**2 / 2, T6, [i, j, c2, e])

    def yukawa(self, P, eq, pattern, blk, col, frame, ncol):
        """Q_q x_(col) h: adds Y . frame to the equations eq[q, k]."""
        m = self.m
        sp, hs = pattern[1], pattern[2]
        for _, K in matter_terms(m, pattern, self.signs):
            for mon, c, T in K:
                a = next(k for k, f in enumerate(mon) if f[0] == "Q")
                b = next(k for k, f in enumerate(mon) if f[0] == sp)
                h = next(k for k, f in enumerate(mon) if f[0] == hs)
                if (blk, *mon[h]) not in self.pos or (col, *mon[b]) not in self.pos:
                    continue
                o = [k for k in range(len(mon)) if k not in (a, b, h)]
                T = np.transpose(T, [a, b, h, *o])
                for ix in zip(*np.nonzero(T), strict=True):
                    V = [3 * mon[k][1] + z for k, z in zip(o, ix[3:], strict=True)]
                    for k in range(ncol):
                        P.add(eq[ix[0], k], c * T[ix] * (self.K if len(mon) == 4 else 1), self.z(frame, ncol * (self.pos[col, *mon[b]] + ix[1]) + k), self.z(blk, self.pos[blk, *mon[h]] + ix[2]), *V)

    def build(self):
        m = self.m
        P = self.P = Poly(self.n)
        left, right = P.new(12), P.new(12)
        self.mass_higgs(P, left, right)
        self.group = {"left": left, "right": right}
        # M_d D = 0
        n0 = P.neq
        dt = {a: 3 * k for k, a in enumerate(range(len(m.st["~d"])))}
        e = P.new(18).reshape(6, 3)
        for _, K in matter_terms(m, ("d", "~d"), self.signs):
            for mon, c, T in K:
                a = next(k for k, f in enumerate(mon) if f[0] == "d")
                b = next(k for k, f in enumerate(mon) if f[0] == "~d")
                o = [k for k in range(len(mon)) if k not in (a, b)]
                T = np.transpose(T, [b, a, *o])
                for ix in zip(*np.nonzero(T), strict=True):
                    V = [3 * mon[k][1] + z for k, z in zip(o, ix[2:], strict=True)]
                    for k in range(3):
                        P.add(e[dt[mon[b][1]] + ix[0], k], c * T[ix] * (self.K if len(mon) == 4 else 1), self.z("D", 3 * (self.pos["dcol", *mon[a]] + ix[1]) + k), *V)
        if self.light is not None:                                     # X^T M(dt0a) = light x Z
            q = P.new(18).reshape(2, 9)
            t0 = m.mult["dt0a"][1][0]
            for _, K in matter_terms(m, ("d", "~d"), self.signs):
                for mon, c, T in K:
                    a = next(k for k, f in enumerate(mon) if f[0] == "d")
                    b = next(k for k, f in enumerate(mon) if f[0] == "~d")
                    if mon[b][1] != t0:
                        continue
                    o = [k for k in range(len(mon)) if k not in (a, b)]
                    T = np.transpose(T, [b, a, *o])
                    for ix in zip(*np.nonzero(T), strict=True):
                        V = [3 * mon[k][1] + z for k, z in zip(o, ix[2:], strict=True)]
                        for k in range(2):
                            P.add(q[k, self.pos["dcol", *mon[a]] + ix[1]], c * T[ix] * (self.K if len(mon) == 4 else 1), self.z("X", 2 * ix[0] + k), *V)
            for k in range(2):
                for j in range(9):
                    P.add(q[k, j], -self.light, self.z("Z", 9 * k + j))
        q = P.new(9).reshape(3, 3)
        self.yukawa(P, q, ("Q", "d", "L or H_d"), "hd", "dcol", "D", 3)
        self.group |= {"Md": np.arange(n0, n0 + 18), "Yd": q.ravel()}
        a = self.ask
        V = a["V"] if "V" in a else ckm(*a["ckm"])                                             # rows t, c, u; columns b, s, d
        for i, j, k in itertools.product(range(3), repeat=3):
            P.add(q[i, k], -V[j, k] * a["down"][k], self.z("A", 3 * i + j))
        q = P.new(9).reshape(3, 3)
        self.yukawa(P, q, ("Q", "u", "H_u"), "hu", "ucol", "R", 3)
        self.group["Yu"] = q.ravel()
        for i in range(3):
            P.add(q[i, 0], -a["up"][0], self.z("A", 3 * i))
            P.add(q[i, 1], -a["up"][1], self.z("A", 3 * i + 1))
            P.add(q[i, 2], -1., self.z("A", 3 * i + 2), self.z("yu", 0))
        P.done()
        self.weight = np.ones(P.neq)

    def __call__(self, z):
        """(f, J): real equations and slopes in the 2 n real unknowns."""
        v = z[self.block["v"]].reshape(-1, 3)
        fv, Jv = self.S(v), self.S.slope(v)
        nv = self.nN
        JV = np.zeros((len(fv), 2 * self.n))
        JV[:, :nv], JV[:, self.n:self.n + nv] = Jv[:, :nv], Jv[:, nv:]
        p, J = self.P(z)
        p, J = p * self.weight, J * self.weight[:, None]
        f, Js = [fv, p.real, p.imag], [JV, np.hstack([J.real, -J.imag]), np.hstack([J.imag, J.real])]
        more = [] if self.light is None else [("X", (3, 2)), *[(("Z", a), (9, 1)) for a in range(2)]]
        for k, shape in (("hu", (12, 1)), ("hd", (12, 1)), ("D", (9, 3)), ("A", (3, 3)), ("R", (3, 3)), *more):
            if isinstance(k, tuple):                                   # one column of Z has length 1
                s0 = self.block["Z"].start + 9 * k[1]
                x = z[s0:s0 + 9]
                row = np.zeros(2 * self.n)
                row[s0:s0 + 9], row[self.n + s0:self.n + s0 + 9] = 2 * x.real, 2 * x.imag
                f.append([np.vdot(x, x).real - 1])
                Js.append(row[None])
                continue
            X = z[self.block[k]].reshape(shape)
            G = X.conj().T @ X - np.eye(shape[1])
            for a in range(shape[1]):
                for b in range(a, shape[1]):
                    # d G_ab = conj(dX_ia) X_ib + conj(X_ia) dX_ib
                    dr, di = np.zeros(self.n, complex), np.zeros(self.n, complex)
                    ia = self.block[k].start + shape[1] * np.arange(shape[0]) + a
                    ib = self.block[k].start + shape[1] * np.arange(shape[0]) + b
                    dr[ia] += X[:, b]
                    dr[ib] += X[:, a].conj()
                    di[ia] += -1j * X[:, b]
                    di[ib] += 1j * X[:, a].conj()
                    row = np.r_[dr, di]
                    f.append([G[a, b].real])
                    Js.append(row.real[None])
                    if a != b:
                        f.append([G[a, b].imag])
                        Js.append(row.imag[None])
        for a, r in self.norm.items():                                  # asked size of a multiplet
            i = np.ravel([[3 * j, 3 * j + 1, 3 * j + 2] for j in self.m.mult[a][1]])
            x = z[i]
            row = np.zeros(2 * self.n)
            row[i], row[self.n + i] = 2 * x.real, 2 * x.imag
            f.append([np.vdot(x, x).real - r**2])
            Js.append(row[None])
        f, J = np.concatenate(f), np.vstack(Js)
        J = J * np.r_[self.free, self.free]
        return f, J

    def start(self, seed, size=.5):
        r = np.random.default_rng(seed)
        z = r.normal(size=self.n) + 1j * r.normal(size=self.n)
        z[self.block["v"]] *= size / (2 * self.nN)**.5
        for k in ("hu", "hd"):
            z[self.block[k]] /= np.linalg.norm(z[self.block[k]])
        for k, s in (("D", (9, 3)), ("A", (3, 3)), ("R", (3, 3))):
            z[self.block[k]] = np.linalg.qr(z[self.block[k]].reshape(s))[0].ravel()
        z[self.block["yu"]] = 1e-5
        return z * self.free


def ckm(s12, s23, s13, d):
    """Order t, c, u by b, s, d."""
    c12, c23, c13 = (np.sqrt(1 - s**2) for s in (s12, s23, s13))
    e = np.exp(1j * d)
    V = np.array([[c12 * c13, s12 * c13, s13 / e], [-s12 * c23 - c12 * s23 * s13 * e, c12 * c23 - s12 * s23 * s13 * e, s23 * c13], [s12 * s23 - c12 * c23 * s13 * e, -c12 * s23 - s12 * c23 * s13 * e, c23 * c13]])
    return V[::-1, ::-1]


def solve(fit, z, steps=300, tol=1e-13, say=False):
    """Levenberg-Marquardt with equations scaled by one, then Newton steps of least norm."""
    f, J = fit(z)
    lam = 1e-2
    for k in range(steps):
        A, b = J @ J.T, f
        ok = False
        while lam < 1e9:
            d = -J.T @ np.linalg.solve(A + lam * np.eye(len(A)), b)
            n = z + d[:fit.n] + 1j * d[fit.n:]
            q = fit(n)
            if q[0] @ q[0] < f @ f:
                z, (f, J), lam, ok = n, q, max(lam / 6, 1e-14), True
                break
            lam *= 5
        if say and k % 25 == 0:
            print(k, np.abs(f).max(), lam, flush=True)
        if not ok or np.abs(f).max() < 1e-7:
            break
    for _ in range(12):
        if np.abs(f).max() < tol or np.abs(f).max() > 1e-3:
            break
        d = -np.linalg.lstsq(J, f, rcond=1e-11)[0]
        n = z + d[:fit.n] + 1j * d[fit.n:]
        q = fit(n)
        if np.abs(q[0]).max() >= np.abs(f).max():
            break
        z, (f, J) = n, q
    return z, float(np.abs(f).max())


ASK = {"up": (.25, .25 * .003), "down": (.25 * .012, .25 * .012 * .019, .25 * .012 * .019 * .05), "ckm": (.225, .044, .0037, 1.2)}

if __name__ == "__main__":
    m, o = string()
    F = Fit(m, 2.05, ASK)
    z = F.start(0)
    f, J = F(z)
    h = 1e-6
    d = np.random.default_rng(1).normal(size=2 * F.n)
    e = (F(z + h * (d[:F.n] + 1j * d[F.n:]))[0] - F(z - h * (d[:F.n] + 1j * d[F.n:]))[0]) / 2 / h
    print("equations", len(f), "real unknowns", 2 * F.n, "slope error", np.abs(e - J @ d).max(), UNIT)
    for s in range(int(sys.argv[1]), int(sys.argv[2])):
        z, r = solve(F, F.start(s), say=False)
        print(s, "residue", r, "up coupling / g", abs(z[F.block["yu"]][0]), "size of v", np.linalg.norm(z[F.block["v"]]), flush=True)
        if r < 1e-11:
            np.save(f"/tmp/flavor-forces/c5_{s}.npy", z)
