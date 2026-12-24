"""Independent massless spectra of the Z3 x Z6 orbifolds of task z3xz6 (task z3xz6-check).

Own code: nothing from z3xz6_index/engine/hit, from the engines of strings4d or from e6_z6i_*.
Only the definition is shared: N(E6^4) glued by the tetracode, blocks 0 <-> 1 exchanged, block 3
turned by the diagram automorphism (together: the involution nu), spacetime A2 = nodes 2 and 4 of
block 2 (case A) or 3 (case B), shifts h and s in root coordinates, right twist angles.

Method. A right rotation of finite order is an inner automorphism of the right E6 currents, so
commuting ones are shifts V of the right E6 lattice (chosen by `right_shifts`). The only rotation
left is nu, with eight signs -1. With W_n = n1 (h; V, r)_theta + n2 (s; V, r)_phi (Lorentzian:
left minus right) and L0 - Lbar0 of the state:
  sector n1 even, element m:  exp 2 pi i [W_m.(P - W_n/2)] times nu^m1, P in Lambda + W_n
  sector n1 odd,  m1 even:    exp 2 pi i [W_m.(P - W_n/2)],  P in I* + W_n, sqrt(2^8/det I) copies
  sector n1 odd,  m1 odd:     the same with m - n, times exp 2 pi i (L0 - Lbar0)
and the torsion exp 2 pi i t (n1 m2 - n2 m1). These are the modular images of the pairs (1; m) and
(1; nu m); the conditions for them to be well defined are asserted in `consistency`.
Run: python FILE definition | python FILE model CASE_ROW (A6, B10, A35)
"""

import itertools
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

U = 216  # left coordinates in units of 1/216 of a simple root
C = 2 * np.eye(6, dtype=np.int64)
for _i, _j in ((0, 2), (2, 3), (3, 4), (4, 5), (1, 3)):
    C[_i, _j] = C[_j, _i] = -1
OM = np.array([4, 3, 5, 6, 4, 2])  # 3 x fundamental weight of the 27
FLIP = np.eye(6, dtype=np.int64)[[5, 1, 4, 3, 2, 0]]
CODE = sorted(
    {
        tuple((a * np.array([1, 0, 1, 1]) + b * np.array([0, 1, 1, 2])) % 3)
        for a in range(3)
        for b in range(3)
    }
)
HERE = Path(__file__).parents[1]


def short(center, basis, gram, bound, tol=1e-7):
    """All center + z.basis (z integer rows) with norm <= bound; returns the z."""
    b = np.atleast_2d(np.array(basis, float))
    g = b @ gram @ b.T
    n = len(g)
    low = np.linalg.cholesky(g)
    # coordinates of the center on the basis (center lies in its span)
    t = np.linalg.solve(g, b @ gram @ np.array(center, float))
    out, z = [], np.zeros(n)

    def go(i, left):
        if i < 0:
            out.append(np.round(z).astype(np.int64))
            return
        # |v|^2 = sum_j (sum_{k>=j} (z+t)_k L_kj)^2
        off = sum((z[k] + t[k]) * low[k, i] for k in range(i + 1, n))
        r = np.sqrt(max(left, 0) + tol)
        lo = (-off - r) / low[i, i] - t[i]
        hi = (-off + r) / low[i, i] - t[i]
        for v in range(int(np.ceil(lo - 1e-9)), int(np.floor(hi + 1e-9)) + 1):
            z[i] = v
            x = (v + t[i]) * low[i, i] + off
            if x * x <= left + tol:
                go(i - 1, left - x * x)
        z[i] = 0

    go(n - 1, bound)
    return np.array(out, dtype=np.int64).reshape(-1, n)


def roots():
    z = short(np.zeros(6), np.eye(6), C, 2)
    return z[np.einsum("ni,ij,nj->n", z, C, z) == 2]


def minus(r, k, p):
    return [x - k * y for x, y in zip(r, p, strict=True)]


def row_basis(rows):
    """Integer row-echelon basis of the lattice spanned by integer rows."""
    m = [list(map(int, r)) for r in rows]
    out, col = [], 0
    while m and col < len(m[0]):
        while True:
            nz = sorted((r for r in m if r[col]), key=lambda r: abs(r[col]))
            if len(nz) < 2:
                break
            p = nz[0]
            m = [r if r is p or not r[col] else minus(r, r[col] // p[col], p) for r in m]
        if nz:
            out.append(nz[0])
            m = [r for r in m if r is not nz[0]]
        m = [r for r in m if any(r)]
        col += 1
    return np.array(out, dtype=object)


# ------------------------------------------------------------------ right side


def weights27():
    r, seen, todo = C, {tuple(OM)}, [OM]
    while todo:
        x = todo.pop()
        for i in range(6):
            y = x.copy()
            y[i] -= (x @ r[i]) // 1
            if tuple(y) not in seen:
                seen.add(tuple(y))
                todo.append(y)
    assert len(seen) == 27
    return np.array(sorted(seen))  # units 1/3


def invariant_dim(v, n):
    """Dimension of the algebra kept by the shift v/n (v in the root lattice)."""
    return 6 + int((((roots() @ C @ v) % n) == 0).sum())


def right_shifts(kind, lift=0):
    """[(order, V as Fractions, r)] of the right generators, from the dimension of the invariant
    algebra, the ground energy and (two generators) the joint spectrum on the 27."""
    rt = roots()
    if kind in ("Z3xZ3", "Z3"):  # "Z3": only the first of the two is used
        x = next(
            v
            for v in short(np.zeros(6), np.eye(6), C, 6)
            if v @ C @ v == 6 and invariant_dim(v, 3) == 24
        )
        w = weights27()
        pairs = []
        n4 = [v for v in short(np.zeros(6), np.eye(6), C, 4) if v @ C @ v == 4]
        for y in n4:
            if [invariant_dim(y + k * x, 3) for k in range(3)] != [30] * 3:
                continue
            c = Counter(map(tuple, (w @ C @ np.array([x, y]).T // 3 % 3).tolist()))
            if len(c) == 9 and set(c.values()) == {3}:
                pairs.append(y)
        # Three Weyl orbits: theta may be multiplied by a central element of E6 (the same as a shift
        # of h by the glue class). Orbit `lift` = 0 is the one kept by -1, which commutes with both
        # rotations: the lifts that treat p and -p alike. The other two are exchanged by -1.
        todo, orbits = [np.array(y) for y in pairs], []
        while todo:
            o = pair_orbit(x, todo[0])
            orbits.append((todo[0], o))
            todo = [y for y in todo if tuple(np.r_[x, y] % 3) not in o]
        own = [tuple(np.r_[-x, -y] % 3) in o for y, o in orbits]
        orbits = [orbits[own.index(True)]] + [z for z, k in zip(orbits, own, strict=False) if not k]
        y = orbits[lift][0]
        stat = {
            "commuting pairs with this x": len(pairs),
            "Weyl orbits": len(orbits),
            "kept by -1": sum(own),
            "(x,-y) in the same orbit": all(tuple(np.r_[x, -y] % 3) in o for y, o in orbits),
        }
        assert len(orbits) == 3 and sum(own) == 1 and stat["(x,-y) in the same orbit"]
        t = Fr(1, 3)
        return [
            (3, [Fr(int(a), 3) for a in x], [0, t, t, -2 * t]),
            (3, [Fr(int(a), 3) for a in y], [0, 0, t, -t]),
        ], stat
    # single order-6 twists: ground energy sum eta (1 - eta) / 2 and invariant dimensions of powers
    ang = {"Z6-I": (1, 1, -2), "Z6-II": (1, 2, -3)}[kind]
    en = sum(Fr(abs(a) * (6 - abs(a)), 72) for a in ang)  # = V^2/2, V = x/6
    dims = {"Z6-I": (12, 24, 38), "Z6-II": None}[kind]
    norm = int(72 * en)
    cand = [v for v in short(np.zeros(6), np.eye(6), C, norm) if v @ C @ v == norm]
    want = rotation_dims(ang)
    ok = [v for v in cand if [invariant_dim(k * v, 6) for k in (1, 2, 3)] == want]
    del dims, rt
    assert ok, (kind, norm, want)
    return [(6, [Fr(int(a), 6) for a in ok[0]], [0, *(Fr(a, 6) for a in ang)])], {"n": len(ok)}


def rotation_dims(ang):
    """Invariant dimension on the 78 of the Weyl elements used (orbits of roots + fixed Cartan)."""
    from strings4d import niemeier_e6 as ne

    w = np.array(ne.weyl_class({1: "C3C6C6", 2: "A5xA1"}[ang[1]]).tolist(), int)
    return [fixed_dim(np.linalg.matrix_power(w, k)) for k in (1, 2, 3)]


def fixed_dim(w):
    """dim of the invariants of the lift of w on E6: each root orbit of length d gives the d-th
    roots of a sign; the sign of the standard lift is (-1)^(a.w^(d/2) a) for even d, else +1."""
    left, dim = (
        {tuple(r) for r in roots()},
        round(6 - np.linalg.matrix_rank(w - np.eye(6), tol=1e-9)),
    )
    while left:
        a = np.array(next(iter(left)))
        orb, x = [], a
        while tuple(x) in left:
            left.discard(tuple(x))
            orb.append(x)
            x = x @ w
        d = len(orb)
        sign = 1 if d % 2 else (-1) ** int(a @ C @ orb[d // 2])
        dim += sign == 1
    return dim


def rotations():
    """The right twist and the exported phi as matrices of W(E6): order, commutator, angles on the
    three planes, supercharge, and the invariant dimensions that `right_shifts` asks for."""
    from strings4d import niemeier_e6 as ne

    phi = np.array(data()["phi for Z3"])
    th = np.linalg.matrix_power(np.array(ne.weyl_class("C3C6C6").tolist(), int), 2)
    one = np.eye(6, dtype=int)
    for m in (th, phi):
        assert (m @ C @ m.T == C).all() and (np.linalg.matrix_power(m, 3) == one).all()
        # in W(E6): trivial on E6*/E6 (Aut(E6) = W x -1)
        w = OM @ m - OM
        assert not (w % 3).any()
    assert (th @ phi == phi @ th).all()
    w, v = np.linalg.eig(th.astype(float).T)
    q = np.linalg.qr(v[:, np.abs(w - np.exp(2j * np.pi / 3)) < 1e-6])[0]
    ev = np.linalg.eigvals(np.linalg.pinv(q) @ phi.T @ q)
    return {
        "3 x angles of phi on the planes of theta": sorted(
            (np.round(np.angle(ev) * 3 / 2 / np.pi).astype(int) % 3).tolist()
        ),
        "invariant dimensions theta, phi, theta phi, theta^2 phi": [
            fixed_dim(x) for x in (th, phi, th @ phi, th @ th @ phi)
        ],
    }


def pair_orbit(x, y):
    """Orbit of (x, y) mod 3 under the Weyl group."""
    refl = [np.eye(6, dtype=int) - np.outer(C[:, i], np.eye(6, dtype=int)[i]) for i in range(6)]
    s = tuple(np.r_[x, y] % 3)
    seen, todo = {s}, [s]
    while todo:
        p = np.array(todo.pop())
        for r in refl:
            q = tuple(np.r_[p[:6] @ r, p[6:] @ r] % 3)
            if q not in seen:
                seen.add(q)
                todo.append(q)
    return seen


HELI = [r for r in itertools.product((-1, 0, 1), repeat=4) if sum(map(abs, r)) == 1] + [
    tuple(Fr(a, 2) for a in r)
    for r in itertools.product((-1, 1), repeat=4)
    if sum(a < 0 for a in r) % 2 == 0
]


# ------------------------------------------------------------------ left side


class Block:
    """One E6 block: lists of vectors of the cosets by (class c, class j of the A2 removed)."""

    def __init__(self, cut, flip, shift):
        self.gram = C.astype(float)
        k = np.eye(6, dtype=int)[[1, 3]]
        cut_p = np.eye(6) - (C @ k.T @ np.linalg.inv(k @ C @ k.T) @ k)
        self.p = np.eye(6)
        if cut:
            self.p = self.p @ cut_p
        if flip:
            self.p = self.p @ (np.eye(6) + FLIP) / 2
        self.cut, self.shift, self.k = cut, shift, k
        # sublattice: E6, or E6 vectors of A2-class 0 when an A2 is cut, projected
        gens = np.eye(6, dtype=int)
        if cut:
            gens = np.array(
                [v for v in itertools.product(range(-1, 2), repeat=6) if self.a2(np.array(v)) == 0]
                + (3 * gens).tolist()
            )
        q = np.round(gens @ self.p * 6).astype(int)
        self.basis = np.array(row_basis(q), float) / 6
        self.basis = reduce_basis(self.basis)
        assert len(self.basis) == np.linalg.matrix_rank(self.p)

    def a2(self, v3, scale=1):
        """Class in A2*/A2 of the A2 component of v (coordinates v3/scale)."""
        d = v3 @ C @ self.k.T  # Dynkin labels (integers for E6* vectors)
        return int(round((d[0] - d[1]) / scale)) % 3

    def vectors(self, c, bound):
        """{(vector in units 1/U as tuple, j)} of class c, shifted, norm <= bound."""
        out = []
        reps = {}
        for v in itertools.product(range(-1, 2), repeat=6) if self.cut else [(0,) * 6]:
            w = 3 * np.array(v) + c * OM
            reps.setdefault(self.a2(w, 3) if self.cut else 0, w)
        for j, w in reps.items():
            cen = (w / 3) @ self.p + self.shift / U
            z = short(cen, self.basis, self.gram, bound)
            if not len(z):
                continue
            x = (cen + z @ self.basis) * U
            y = np.round(x).astype(np.int64)
            assert np.abs(x - y).max() < 1e-5, np.abs(x - y).max()
            out += [(tuple(a), j) for a in y.tolist()]
        return out


def reduce_basis(b):
    """Pairwise (Gauss) reduction, enough for ranks <= 6."""
    b = b.copy()
    go = True
    while go:
        go = False
        for i in range(len(b)):
            for j in range(len(b)):
                if i != j:
                    m = round((b[i] @ C @ b[j]) / (b[j] @ C @ b[j]))
                    if m and (b[i] - m * b[j]) @ C @ (b[i] - m * b[j]) < b[i] @ C @ b[i] - 1e-9:
                        b[i] -= m * b[j]
                        go = True
    return b


def lattice(case):
    """(basis rows of Lambda_22 = projection of N(E6^4) off the A2, with class j; nu)."""
    at = 2 if case == "A" else 3
    k = np.zeros((2, 24), dtype=int)
    k[0, 6 * at + 1] = k[1, 6 * at + 3] = 1
    g = np.kron(np.eye(4, dtype=int), C)
    rows = [3 * np.eye(24, dtype=int)[i] for i in range(24)]
    rows += [np.concatenate([c * OM for c in w]) for w in CODE if any(w)]
    n = np.array(row_basis(rows), dtype=np.int64)  # units 1/3
    nu = np.zeros((24, 24), dtype=int)
    nu[:6, 6:12] = nu[6:12, :6] = nu[12:18, 12:18] = np.eye(6, dtype=int)
    nu[18:, 18:] = FLIP
    return n, g, k, nu


class Model:
    def __init__(self, case, gens, kappa=0, kind="Z3xZ3", swap=True, lift=0):
        """gens: [(order, h in units 1/216 (24), nu exponent)] matched with the right generators;
        right generators missing on the right (pure left) are allowed with V = r = 0."""
        self.case, self.kind = case, kind
        right, self.right_stat = right_shifts(kind, lift)
        if kind in ("Z6-I", "Z6-II") and len(gens) == 2:
            right = [*right, (3, [Fr(0)] * 6, [Fr(0)] * 4)]
        self.order = [g[0] for g in gens]
        self.nu1 = [g[2] for g in gens]
        self.h = np.array([g[1] for g in gens], dtype=np.int64)
        self.vr = np.array([[float(a) for a in x[1]] for x in right[: len(gens)]])
        self.vrf = [x[1] for x in right[: len(gens)]]
        self.r = np.array([[float(a) for a in x[2]] for x in right[: len(gens)]])
        self.rf = [[Fr(a) for a in x[2]] for x in right[: len(gens)]]
        self.g24 = np.kron(np.eye(4, dtype=np.int64), C)
        self.kappa = Fr(kappa)
        self.swap = swap
        self.consistency()

    def dot(self, a, b):
        """Lorentzian product of the generators a, b (exact)."""
        left = Fr(int(self.h[a] @ self.g24 @ self.h[b]), U * U)
        r = sum(
            x * int(C[i, j]) * y
            for i, x in enumerate(self.vrf[a])
            for j, y in enumerate(self.vrf[b])
        )
        return left - r - sum(x * y for x, y in zip(self.rf[a], self.rf[b], strict=False))

    def consistency(self):
        """Every condition for Z[n; m] to be well defined; fixes the torsion t up to kappa/3."""
        rep = {}
        n, g, k, nu = lattice(self.case)
        gn = n @ g @ n.T
        assert (gn % 9 == 0).all() and (np.diag(gn) % 18 == 0).all()
        det = round(np.linalg.det((gn // 9).astype(float)))
        rep["N(E6^4): even, det"] = det
        inv = np.linalg.inv(n.astype(float))
        t = n @ nu @ inv
        assert np.abs(t - np.round(t)).max() < 1e-9 and (nu @ nu == np.eye(24)).all()
        assert (nu @ g @ nu.T == g).all() and (k @ nu == k).all()
        rep["nu preserves N, fixes the A2"] = True
        x = np.einsum("ni,ij,nj->n", n @ nu, g, n) // 9
        rep["p.nu p even for all p"] = bool((x % 2 == 0).all())  # quadratic mod 2: p.nu p is a
        # quadratic form with even polar part 2 p.nu q, so the basis suffices
        assert rep["p.nu p even for all p"] and det == 1
        for h, o in zip(self.h, self.order, strict=False):
            assert (h @ nu == h).all() and not (h @ g @ k.T).any()
            y = o * h * 3 / U @ inv  # units 1/3
            assert np.abs(y - np.round(y)).max() < 1e-9, "order x shift not in N"
        for v, o in zip(self.vrf, self.order, strict=False):
            assert all((o * a).denominator == 1 for a in v)
        for r, o in zip(self.rf, self.order, strict=False):
            assert all((o * a).denominator == 1 for a in r)
            assert sum(o * a for a in r) % 2 == 0
        d = len(self.h)
        self.t = Fr(0)
        for a in range(d):
            x = self.order[a] * self.dot(a, a)
            assert x % 2 == 0, ("level matching", a, x)  # nu adds 8/16 - 1/2 = 0
            rep[f"N W^2 of generator {a}"] = str(x)
        if d == 2:
            x01 = self.dot(0, 1)
            rep["6 W0.W1"] = str(self.order[0] * x01)
            sol = [
                Fr(i, 72)
                for i in range(72)
                if (self.order[0] * (x01 / 2 - Fr(i, 72))).denominator == 1
                and (self.order[1] * (x01 / 2 + Fr(i, 72))).denominator == 1
            ]
            assert len(sol) == 3, ("no torsion makes it consistent", x01, sol)
            self.t = sol[int(self.kappa)]
            rep["torsions t"] = [str(s) for s in sol]
        # invariant lattice I of (22, 6): det and I* norms
        self.copies, rep["det I (22,6)"], rep["I* integral norms"] = self.fixed_lattice(n, g, k, nu)
        assert rep["I* integral norms"]
        self.report = rep

    def fixed_lattice(self, n, g, k, nu):
        """I = {p in Gamma_(22,6), nu p = p} from generators (p_L, p_R, class matched)."""
        kk = np.linalg.inv((k @ g @ k.T).astype(float))
        pr = np.eye(24) - g @ k.T @ kk @ k
        lab = (n @ g @ k.T) // 3
        j = (lab[:, 0] - lab[:, 1]) % 3
        left = np.round(n @ pr * 3).astype(int)  # units 1/9
        rows = [np.r_[a, 3 * c * OM] for a, c in zip(left, j, strict=False)]
        rows += [np.r_[np.zeros(24, int), 9 * e] for e in np.eye(6, dtype=int)]
        b = np.array(row_basis(rows), dtype=np.int64)
        assert len(b) == 28
        form = np.block([[g, np.zeros((24, 6), int)], [np.zeros((6, 24), int), -C]])
        gr = b @ form @ b.T
        assert (gr % 81 == 0).all() and (np.diag(gr) % 162 == 0).all()
        gr = gr // 81
        self.gamma = {"rank": len(b), "det": round(np.linalg.det(gr.astype(float)))}
        assert abs(self.gamma["det"]) == 1
        full = np.block(
            [[nu, np.zeros((24, 6), int)], [np.zeros((6, 24), int), np.eye(6, dtype=int)]]
        )
        two = b @ (full + np.eye(30, dtype=int))  # 2 x projection to the fixed space = 2 I*
        dual = np.array(row_basis(two), dtype=np.int64)  # basis of 2 I* in units 1/9
        gd = dual @ form @ dual.T  # 4 x 81 x gram of I*
        assert len(dual) == 20
        x = np.diag(gd)
        integral = (x % (4 * 81) == 0).all() and (2 * gd % (4 * 81) == 0).all()
        _, ld = np.linalg.slogdet(gd / (4 * 81.0))
        det = round(np.exp(-ld))
        copies = np.sqrt(2**8 / det)
        assert abs(copies - round(copies)) < 1e-6, (det, copies)
        return round(copies), det, bool(integral)

    # -------------------------------------------------------------- states

    def right_states(self, n):
        """[(class, P_R, r)] with P_R^2 + r^2 = 1; asserts that nothing is lighter."""
        v = np.array(n) @ self.vr
        rr = np.array(n) @ self.r
        out = []
        rl = []
        for x in HELI:
            y = np.array([float(a) for a in x])
            for e in self.r_shifts(y, rr):
                rl.append(e)
        rl = {tuple(np.round(e, 9)) for e in rl}
        lightest = 9.0
        for c in range(3):
            z = short(c * OM / 3 + v, np.eye(6), C.astype(float), 1.0)
            for p in z + c * OM / 3 + v:
                q = p @ C @ p
                for r in rl:
                    m = q + sum(a * a for a in r) - 1
                    lightest = min(lightest, m)
                    if abs(m) < 1e-7:
                        out.append((c, p, np.array(r)))
        assert lightest > -1e-7, ("right-moving energy below zero", n, lightest)
        return out

    @staticmethod
    def r_shifts(y, rr):
        """Vectors of the V or S coset of y shifted by rr with r^2 <= 1."""
        spin = abs(y[0]) == 0.5
        base = np.array([0.5] * 4 if spin else [0.0] * 4)
        rng = []
        for a, b in zip(base, rr, strict=False):
            lo, hi = int(np.floor(-1.001 - a - b)), int(np.ceil(1.001 - a - b))
            rng.append([a + b + i for i in range(lo, hi + 1) if abs(a + b + i) <= 1.0001])
        for e in itertools.product(*rng):
            if sum(a * a for a in e) > 1.0001:
                continue
            u = np.array(e) - rr
            s = round(u.sum())
            if (s % 2 == 0) if spin else (s % 2 == 1):
                yield np.array(e)

    def left_states(self, n):
        """(charged left states [(j, P)], norm) with P in units 1/U; sector odd: projected."""
        sh = np.array(n) @ self.h
        odd = sum(a * b for a, b in zip(n, self.nu1, strict=False)) % 2
        want = 1 if odd else 2  # P_L^2 of a massless state without oscillators
        at = 2 if self.case == "A" else 3
        out = set()
        if odd:
            # blocks 0 and 1: (y/2, y/2), y in E6 + (c0 + c1) w, norm y^2 / 2
            b01 = Block(False, False, 2 * sh[:6])
            y = {c: b01.vectors(c, 2 * want) for c in range(3)}
            y = {
                c: [(tuple(a), Fr(int(np.array(a) @ C @ np.array(a)), 2)) for a, _ in v]
                for c, v in y.items()
            }
        bl = [Block(at == i, odd and i == 3, sh[6 * i : 6 * i + 6]) for i in range(4)]
        vec = [
            {
                c: [(a, j, int(np.array(a) @ C @ np.array(a))) for a, j in bl[i].vectors(c, want)]
                for c in range(3)
            }
            for i in range(4)
        ]
        w = want * U * U
        for code in CODE:
            if odd:
                first = [
                    (tuple(t / 2 for t in a) * 2, float(m))
                    for a, m in y[(code[0] + code[1]) % 3]
                    if m <= w + 1
                ]
            else:
                first = [
                    (a + b, ma + mb)
                    for a, _, ma in vec[0][code[0]]
                    for b, _, mb in vec[1][code[1]]
                    if ma + mb <= w
                ]
            by = defaultdict(list)
            for a, m in first:
                by[round(2 * m)].append(a)
            for a, ja, ma in vec[2][code[2]]:
                for b, jb, mb in vec[3][code[3]]:
                    for f in by.get(2 * (w - ma - mb), ()):
                        out.add((ja if at == 2 else jb, f + a + b))
        zero = any(True for code in CODE for _ in [0] if self.has_zero(sh, odd, code, at))
        return sorted(out), zero

    def has_zero(self, sh, odd, code, at):
        """Is (0, class 0) in this coset?"""
        for i in range(4):
            if odd and i < 2:
                if i == 0:
                    v = Block(False, False, 2 * sh[:6]).vectors((code[0] + code[1]) % 3, 1e-6)
                    if not v:
                        return False
                continue
            v = Block(at == i, odd and i == 3, sh[6 * i : 6 * i + 6]).vectors(code[i], 1e-6)
            if not [1 for _, j in v if j == 0 or at != i]:
                return False
        return True

    def spectrum(self, detail=None):
        """{sector: Counter{(charge (14 dims, 24 coordinates x 2U), r): copies}} and the neutral
        ones, {sector: Counter{(kind, r): copies}}: kind "spacetime" or "Cartan"/"twisted"."""
        nu = lattice(self.case)[3]
        rng = [range(o) for o in self.order]
        size = int(np.prod(self.order))
        ms = list(itertools.product(*rng))
        charged, neutral = {}, {}
        for n in ms:
            odd = sum(a * b for a, b in zip(n, self.nu1, strict=False)) % 2
            right = self.right_states(n)
            left, zero = self.left_states(n)
            wn_l, wn_r, wn_h = (np.array(n) @ x for x in (self.h, self.vr, self.r))
            ch, ne = Counter(), Counter()
            pl = np.array([x[1] for x in left], float).reshape(-1, 24)
            jl = np.array([x[0] for x in left], int)
            mirror = pl @ nu
            fixed = np.abs(mirror - pl).max(1) < 1e-6 if len(pl) else np.zeros(0, bool)
            avg = np.round(pl + mirror).astype(np.int64)
            for c, pr, r in right:
                sel = np.flatnonzero(jl == (c if self.swap else -c % 3))
                states = [("ch", sel)] if len(sel) else []
                if zero and c == 0:
                    states.append(("0", None))
                for kind, idx in states:
                    p = pl[idx] if kind == "ch" else np.zeros((1, 24))
                    tot = {"even": 0, "odd": 0}
                    for m in ms:
                        mo = sum(a * b for a, b in zip(m, self.nu1, strict=False)) % 2
                        mm = np.array(m) - (np.array(n) if odd and mo else 0)
                        w_l, w_r, w_h = (mm @ x for x in (self.h, self.vr, self.r))
                        ph = (p - wn_l / 2) @ self.g24 @ w_l / U**2
                        ph = ph - (pr - wn_r / 2) @ C @ w_r - (r - wn_h / 2) @ w_h
                        if len(m) == 2:
                            ph = ph + float(self.t) * (n[0] * m[1] - n[1] * m[0])
                        # massless: L0 - Lbar0 = 0, so the T phase is 1
                        tot["odd" if mo else "even"] = (
                            tot["odd" if mo else "even"] + np.exp(2j * np.pi * ph) / size
                        )
                    if kind == "ch":
                        fx = fixed[idx]
                        num = tot["even"] + (tot["odd"] if odd else np.where(fx, tot["odd"], 0))
                        num = num * (self.copies if odd else 1)
                        assert np.abs(np.imag(num)).max() < 1e-7
                        num = np.real(num)
                        for i, x in zip(idx, num, strict=False):
                            if abs(x) > 1e-7:
                                ch[tuple(avg[i]), tuple(np.round(r, 6))] += x
                                if detail is not None:  # (sector, P_L x U, P_R, r, 1 or 1/2)
                                    detail.append(
                                        (n, pl[i].copy(), pr.copy(), r.copy(), round(x, 6))
                                    )
                    elif odd:  # eight oscillators of weight 1/2; nu = -1 is inside L0
                        x = (tot["even"] + tot["odd"])[0] * self.copies * 8
                        ne["twisted", tuple(np.round(r, 6))] += x.real
                        assert abs(x.imag) < 1e-7
                    else:
                        e, o = (
                            tot["even"][0],
                            np.array(tot["odd"]).ravel()[0] if any(self.nu1) else 0,
                        )
                        for name, a, b in (
                            ("spacetime", 2, 0),
                            ("Cartan", 14, 0),
                            ("nu-odd", 0, 8),
                        ):
                            x = (a + b) * e + (a - b) * o
                            assert abs(np.imag(x)) < 1e-7
                            ne[name, tuple(np.round(r, 6))] += np.real(x)
            for cc in (ch, ne):
                for key, x in cc.items():
                    assert abs(x - round(x)) < 1e-6 and x > -1e-6, (n, key, x)
            charged[n] = Counter({k: round(x) for k, x in ch.items() if round(x)})
            neutral[n] = Counter({k: round(x) for k, x in ne.items() if round(x)})
        return charged, neutral


def data():
    return json.loads((HERE / "data/z3xz6_check.json").read_text(encoding="utf8"))


def stored(name):
    """Definition (and the author's table) of A6, B10, A35."""
    return data()["definitions"][name]


def build(name, kappa, lift=0):
    r = stored(name)["row"]
    assert r["216 delta"] is None
    return Model(r["case"], [(6, r["216 h"], 1), (3, r["216 s"], 0)], kappa, lift=lift)


def summary(charged, neutral):
    vec = Counter()
    for n, c in charged.items():
        for (_, r), x in c.items():
            if r[0] == 1:
                vec[n] += x
    out = {
        "charged vectors by sector": dict(vec),
        "neutral vectors": {
            n: {k: x for (k, r), x in c.items() if r[0] == 1 and k != "spacetime"}
            for n, c in neutral.items()
            if any(r[0] == 1 for _, r in c)
        },
        "gravitini (helicity +3/2)": sum(
            x
            for c in neutral.values()
            for (k, r), x in c.items()
            if k == "spacetime" and r[0] == 0.5
        )
        / 2,
        "charged left-handed fermions": sum(
            x for c in charged.values() for (_, r), x in c.items() if r[0] == -0.5
        ),
        "charged right-handed": sum(
            x for c in charged.values() for (_, r), x in c.items() if r[0] == 0.5
        ),
        "charged scalars": sum(x for c in charged.values() for (_, r), x in c.items() if r[0] == 0),
        "neutral helicity -1/2, not spacetime": sum(
            x
            for c in neutral.values()
            for (k, r), x in c.items()
            if k != "spacetime" and r[0] == -0.5
        ),
    }
    return out


def main(mode, *arg):
    if mode == "definition":
        print("right rotations", rotations())
        for name in arg or ("A6", "B10", "A35"):
            m = build(name, 0)
            print(name, json.dumps({**m.report, **m.gamma, "copies": m.copies}, default=str))
            print("  right:", m.right_stat)
    elif mode == "model":
        import time

        for name in arg:
            for kap, lift in itertools.product(range(3), range(3)):
                t0 = time.time()
                m = build(name, kap, lift)
                s = summary(*m.spectrum())
                print(
                    name,
                    "torsion",
                    kap,
                    "lift",
                    lift,
                    s,
                    round(time.time() - t0, 1),
                    "s",
                    flush=True,
                )


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf8")
    main(*sys.argv[1:])
