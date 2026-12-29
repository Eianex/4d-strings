"""Index of the orbifold of the E6^3 A2^2 | A2^3 string by the third turn and three half turns.

Task four-planes.  Group G = <omega> x V4, twelve elements (i, a), i in 0..3, a in 0..2.
Right side, in the three planes: omega turns all of them by 1/3; e_i leaves plane i and gives half
a turn to the other two.  Left side, L = E6^3[111] + A2 + A2: omega is a shift s = (s0, s0, s1);
e1 = shift t = (t0, t0, t1) and -1 on both A2; e2 = exchange of the first two E6 with shift
(0, 0, u1) and -1 on the second A2; e3 = e1 e2.
trace(g, h) gives the left trace of h in the sector g times the constant right factor (odd spin
structure).  `links` compares the traces before and after S and T; `solve` finds the constants
eps(g, h) that make the 144 pairs one modular set.
"""

import itertools

import numpy as np

E6 = 2 * np.eye(6)
for _i, _j in ((0, 2), (2, 3), (3, 4), (4, 5), (1, 3)):
    E6[_i, _j] = E6[_j, _i] = -1
CHOL = np.linalg.cholesky(E6)  # rows: simple roots in an orthonormal frame
A2 = np.array([[2.0, -1.0], [-1.0, 2.0]])
G = [(i, a) for i in range(4) for a in range(3)]


def e(x):
    return np.exp(2j * np.pi * x)


def short(gram, w, top):
    """Vectors m + w, m integer, up to norm `top` (coordinates in the root basis)."""
    n = len(gram)
    low = np.linalg.cholesky(gram)
    tail, rest = np.zeros((1, 0)), np.array([float(top)])
    for k in range(n - 1, -1, -1):
        shift = tail @ low[k + 1 :, k]
        r = np.sqrt(np.maximum(rest, 0) + 1e-9)
        lo = np.ceil((-r - shift) / low[k, k] - w[k])
        many = np.maximum(np.floor((r - shift) / low[k, k] - w[k]) - lo + 1, 0).astype(int)
        at = np.repeat(np.arange(len(many)), many)
        step = np.arange(many.sum()) - np.repeat(np.cumsum(many) - many, many)
        x = lo[at] + step + w[k]
        rest = rest[at] - (x * low[k, k] + shift[at]) ** 2
        tail = np.column_stack([x, tail[at]])
    return tail


INV6, INV2 = np.linalg.inv(E6), np.linalg.inv(A2)
# class 1 = the 27 with highest weight omega_1; class 2 = its conjugate
REPS6 = [np.zeros(6), INV6[0], -INV6[0]]
REPS2 = [np.zeros(2), INV2[0], -INV2[0]]


def eta(tau):
    q = e(tau)
    return e(tau / 24) * np.prod([1 - q**n for n in range(1, 60)])


def swap_parts(i):
    return i in (2, 3), i in (1, 3), i in (1, 2)  # exchange, flip of A2, flip of A2'


def mul(g, h):
    return g[0] ^ h[0], (g[1] + h[1]) % 3


def shift_of(g, model):
    s0, s1, t0, t1, u1 = model
    i, a = g
    v0 = a * s0 + (t0 if i in (1, 3) else 0 * t0)
    v1 = a * s1 + (t1 if i in (1, 3) else 0) + (u1 if i in (2, 3) else 0)
    return v0, v1


HALVES = ((0, 0, 0), (0, 0.5, -0.5), (0.5, 0, -0.5), (0.5, 0.5, -1))


def turn(g, plane):
    """Right rotation of the plane (0, 1, 2) in units of a turn, lifted so that the three sum 0."""
    i, a = g
    return HALVES[i][plane] + a * (1, 1, -2)[plane] / 3


class Sums:
    def __init__(self, reps, gram, top):
        self.reps, self.gram, self.top, self.kept = reps, gram, top, {}

    def near(self, cl, shift, top):
        """Vectors y = x + shift, x in the class, up to a norm."""
        key = cl % 3, tuple(np.round(shift, 6)), top
        if key not in self.kept:
            self.kept[key] = short(self.gram, self.reps[cl % 3] + shift, top)
        return self.kept[key]

    def __call__(self, cl, tau, shift, z, scale=1.0, square=0.0):
        """sum over x of the class: q^(scale (x+shift)^2 / 2) e(z.(x+shift)) e(square x^2)."""
        y = self.near(cl, shift, self.top / min(scale, 1))
        x = y - shift
        n = np.einsum("ij,jk,ik->i", y, self.gram, y)
        n0 = np.einsum("ij,jk,ik->i", x, self.gram, x) if square else 0
        return np.sum(e(tau * scale * n / 2 + y @ self.gram @ z + square * n0))


S6, S2 = Sums(REPS6, E6, 7.01), Sums(REPS2, A2, 14.01)


def trace(g, h, model, tau, z0, z1):
    """Left trace of h in the sector g (charges z) times the right constants.  None if a right
    plane is left at rest by both."""
    if any(turn(g, p) % 1 == 0 and turn(h, p) % 1 == 0 for p in range(3)):
        return None
    (i, a), (j, b) = g, h
    si, fi2, fi3 = swap_parts(i)
    sj, fj2, fj3 = swap_parts(j)
    v0, v1 = shift_of(g, model)
    w0, w1 = shift_of(h, model)
    n3 = (b * a) % 3  # power of omega^a that gives omega^b (a = 1/a mod 3)
    out = e(-(2 * v0 @ E6 @ w0 + v1 @ E6 @ w1) / 2) / eta(tau) ** 8  # c block and two transverse
    y0, y1 = w0 + z0, w1 + z1
    # right factor of plane 1 together with the exchanged pair
    n2 = 1 if si and sj else 0
    n6 = next(n for n in range(6) if n % 2 == n2 and n % 3 == (n3 if a else 0))
    lat = 0
    if not si:
        same = a == 0  # right momentum of plane 1 must vanish
        for ca, cb in itertools.product(range(3), repeat=2):
            if (same or sj) and ca != cb:
                continue
            cc = -ca - cb
            sq = (n3 if a else 0) / 2
            c = S6(cc, tau, v1, y1, square=sq)
            if sj:
                lat += c * S6(ca, tau, v0, 2 * y0, scale=2, square=2 * sq)
            else:
                lat += c * S6(ca, tau, v0, y0, square=sq) * S6(cb, tau, v0, y0, square=sq)
        out *= lat / (eta(2 * tau) ** 6 if sj else eta(tau) ** 12)
    else:
        for c in range(3):
            lat += S6(-c, tau, v1, y1, square=n6 / 2) * S6(
                c, tau, 2 * v0, y0, scale=0.5, square=n6 / 4
            )
        out *= lat / eta((tau + n6) / 2) ** 6 * e(n6 / 8)
    if a == 0:
        out *= 2j * np.sin(np.pi * turn(h, 0)) if not si else (2 if b == 0 else -1)
    # planes 2 and 3
    q = e(tau)
    for plane, fi, fj in ((1, fi2, fj2), (2, fi3, fj3)):
        if not fi:
            if fj:
                out *= e(-tau / 12) * np.prod([(1 + q**n) ** -2 for n in range(1, 60)])
            else:
                sq = (n3 if a else 0) / 2
                zero = np.zeros(2)
                tot = sum(
                    S2(c, tau, zero, zero, square=sq) for c in ((0,) if a == 0 else (0, 1, 2))
                )
                out *= tot / eta(tau) ** 2
            if a == 0:
                out *= 2j * np.sin(np.pi * turn(h, plane))
        else:
            sign = -1 if fj else 1
            half = e(tau / 2)
            out *= (
                2
                * e(tau / 24)
                * np.prod([(1 - sign * half ** (2 * n - 1)) ** -2 for n in range(1, 60)])
            )
            if a == 0:
                out *= 2 if b == 0 else -1
    return out


def links(model, seed=1):
    """For each pair and each of S, T the number that relates the raw functions."""
    rng = np.random.default_rng(seed)
    # charges that commute with everything: any (z0, z0, z1)
    pts = [(0.07 + 1.03j, 0.05 * rng.normal(size=6), 0.05 * rng.normal(size=6)) for _ in range(2)]
    out, worst = {}, 0
    for g in G:
        for h in G:
            for name in "ST":
                r = []
                for tau, z0, z1 in pts:
                    if name == "T":
                        new = g, mul(h, g)
                        x = trace(g, h, model, tau + 1, z0, z1)
                        y = trace(*new, model, tau, z0, z1)
                    else:
                        new = h, (g[0], -g[1] % 3)
                        x = trace(g, h, model, -1 / tau, z0 / tau, z1 / tau)
                        y = trace(*new, model, tau, z0, z1)
                        if y is not None:
                            y = y * e((2 * z0 @ E6 @ z0 + z1 @ E6 @ z1) / (2 * tau)) / tau
                    if x is None or y is None:
                        assert x is None and y is None
                        break
                    r.append((x, y))
                if not r:
                    continue
                (x1, y1), (x2, y2) = r
                scale = max(abs(x1), abs(x2), abs(y1), abs(y2))
                if scale < 1e-9:
                    continue
                k = x1 / y1 if abs(y1) > 1e-9 else np.nan
                worst = max(worst, abs(x2 - k * y2) / scale)
                out[g, h, name] = new, k
    return out, worst


def massless(g, h, model, helicity=0):
    """Coefficient of q^0 of the trace, by charge: arrays (K, C, c), K the charge under the diagonal
    of the exchanged pair, C under the third E6 (root coordinates), c the complex coefficient.
    Neutral states built with unshifted oscillators are left out.
    helicity 0: index.  +1 or -1: number of fermions of that helicity (all pairs)."""
    (i, a), (j, b) = g, h
    si, fi2, fi3 = swap_parts(i)
    sj, fj2, fj3 = swap_parts(j)
    v0, v1 = shift_of(g, model)
    w0, w1 = shift_of(h, model)
    n3 = (b * a) % 3
    n2 = 1 if si and sj else 0
    n6 = next(n for n in range(6) if n % 2 == n2 and n % 3 == (n3 if a else 0))
    const = e(-(2 * v0 @ E6 @ w0 + v1 @ E6 @ w1) / 2)

    # right zero modes: planes that g leaves at rest
    rest = [p for p in range(3) if turn(g, p) % 1 == 0]
    if helicity == 0:
        for p in rest:
            const *= 2j * np.sin(np.pi * turn(h, p))
    elif len(rest) == 1:
        const *= e(helicity * turn(h, rest[0]) / 2)
    elif len(rest) == 0:
        const *= helicity  # the caller keeps the sign that is not negative
    else:  # gaugino and the three planes
        t = [turn(h, p) for p in range(3)]
        const *= 1 + sum(e(helicity * x) for x in t)
    if a == 0:
        for turned in (si, fi2, fi3):
            if turned:
                const *= 2 if b == 0 else -1
    if fi2:
        const *= 2
    if fi3:
        const *= 2
    # left energy: P^2/2 + extra = 1 - 1/16 per reversed real boson
    reversed_ = 6 * si + 2 * fi2 + 2 * fi3
    room = 2 - reversed_ / 8  # K^2/2 + C^2 + the rest
    # half oscillators
    half = 0
    if si:
        half += 6 * (-1) ** n6
    half += 2 * fi2 * (-1 if fj2 else 1) + 2 * fi3 * (-1 if fj3 else 1)
    # plane momenta (only their norm matters: they are not charges)
    planes = [(0.0, 1.0)]
    for fi, fj in ((fi2, fj2), (fi3, fj3)):
        if fi:
            continue
        if fj:
            new = [(0.0, 1.0)]
        else:
            new = []
            for c in (0,) if a == 0 else (0, 1, 2):
                y = S2.near(c, np.zeros(2), 2.0)
                n = np.einsum("ij,jk,ik->i", y, A2, y)
                for v in np.unique(np.round(n, 9)):
                    count = np.sum(abs(n - v) < 1e-6)
                    new.append((v, count * e((n3 if a else 0) * v / 2)))
        planes = [(x + u, p * r) for x, p in planes for u, r in new if x + u < 2.001]
    ks, cs, cf = [], [], []

    def add(kvec, cvec, cost, coef):
        for v, p in planes:
            left = room - cost - v
            for m, mult in ((0, 1), (1, half)):
                hit = abs(left - m) < 1e-5
                if mult and hit.any():
                    ks.append(kvec[hit])
                    cs.append(cvec[hit])
                    cf.append(coef[hit] * p * mult)

    def norm(y):
        return np.einsum("ij,jk,ik->i", y, E6, y)

    for cc in range(3):
        z = S6.near(cc, v1, 2.0)
        nz = norm(z)
        fz = e(z @ E6 @ w1)
        xz = norm(z - v1)
        if si:
            y = S6.near(-cc, 2 * v0, 4.0)
            ny = norm(y) / 2
            fy = e(y @ E6 @ w0 + n6 / 4 * norm(y - 2 * v0))
            u, w = np.nonzero(ny[:, None] + nz[None, :] < room + 1e-5)
            add(y[u], z[w], ny[u] + nz[w], fy[u] * fz[w] * e(n6 / 2 * xz[w]))
            continue
        for ca in range(3):
            cb = (-ca - cc) % 3
            if (a == 0 or sj) and ca != cb:
                continue
            sq = (n3 if a else 0) / 2
            ya = S6.near(ca, v0, 2.0)
            na, fa = norm(ya), e(ya @ E6 @ w0 + sq * norm(ya - v0))
            if sj:
                u, w = np.nonzero(2 * na[:, None] + nz[None, :] < room + 1e-5)
                add(2 * ya[u], z[w], 2 * na[u] + nz[w], fa[u] ** 2 * fz[w] * e(sq * xz[w]))
                continue
            yb = S6.near(cb, v0, 2.0)
            nb, fb = norm(yb), e(yb @ E6 @ w0 + sq * norm(yb - v0))
            u, t = np.nonzero(na[:, None] + nb[None, :] < room + 1e-5)
            kk, nn, ff = ya[u] + yb[t], na[u] + nb[t], fa[u] * fb[t]
            u, w = np.nonzero(nn[:, None] + nz[None, :] < room + 1e-5)
            add(kk[u], z[w], nn[u] + nz[w], ff[u] * fz[w] * e(sq * xz[w]))
    if not ks:
        return np.zeros((0, 6)), np.zeros((0, 6)), np.zeros(0, complex)
    return np.concatenate(ks), np.concatenate(cs), np.concatenate(cf) * const


def spectrum(g, eps, model, helicity=0):
    """Multiplicity of each charge in the sector g: {(K, C): number} (complex; must be integers)."""
    out = {}
    for h in G:
        if (g, h) not in eps:
            continue
        k, c, x = massless(g, h, model, helicity)
        keys = np.round(np.concatenate([k, c], axis=1), 4) + 0.0
        for key, v in zip(map(tuple, keys), x * eps[g, h] / 12, strict=True):
            out[key] = out.get(key, 0) + v
    return {k: v for k, v in out.items() if abs(v) > 1e-6}


def mismatch(g, h, name, model):
    """Phase that comes only from writing shifts of G as fixed representatives."""
    vg, vh = shift_of(g, model), shift_of(h, model)
    if name == "T":
        vn = shift_of(mul(h, g), model)
        lam, base = [vh[k] + vg[k] - vn[k] for k in (0, 1)], vg
    else:
        vn = shift_of((g[0], -g[1] % 3), model)
        lam, base = [-vg[k] - vn[k] for k in (0, 1)], vh
    return e((2 * base[0] @ E6 @ lam[0] + base[1] @ E6 @ lam[1]) / 2)


def rotation_links(model):
    """The part of `links` that depends only on the rotations (the same for every shift)."""
    link, worst = links(model)
    assert worst < 1e-4
    out = {}
    for (g, h, name), (new, k) in link.items():
        x = np.angle(k / mismatch(g, h, name, model)) / 2 / np.pi * 72
        assert abs(x - round(x)) < 0.02 and abs(abs(k) - 1) < 1e-3
        out[g, h, name] = new, round(x) % 72
    return out


def fast_phases(model, table):
    """`phases` without theta functions, from the table of rotation_links."""
    link = {
        (g, h, name): (new, e(n / 72) * mismatch(g, h, name, model))
        for (g, h, name), (new, n) in table.items()
    }
    return solve(link)


def solve(link, kappa=1):
    eps, orbit, bad = {}, {}, 0
    seeds = [((0, 0), h) for h in G] + [((1, 0), (2, 0)), ((1, 0), (2, 1))]
    for n, seed in enumerate(seeds):
        if seed in eps:
            continue
        eps[seed], orbit[seed], todo = 1, max(n - 11, 0), [seed]
        while todo:
            p = todo.pop()
            for name in "ST":
                if (*p, name) not in link:
                    continue
                new, k = link[*p, name]
                x = eps[p] * k / (kappa if name == "S" else 1)
                if new in eps:
                    bad = max(bad, abs(eps[new] - x))
                else:
                    eps[new], orbit[new] = x, orbit[p]
                    todo.append(new)
    return eps, orbit, bad
