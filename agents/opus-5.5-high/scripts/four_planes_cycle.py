"""Orbifold of the same string, E6^3 A2^2 | A2^3, by Z3 x Z3 with a cycle of the three E6.

Task four-planes, third construction.  Elements g = (i, a) = phi^i omega^a.
omega: right planes by (1, 1, -2)/3, left shift s = (s0, s0, s0; s2; s3).
phi:   right planes by (0, 1, -1)/3, left the cycle of the three E6, u = (u0, u0, u0; u2; u3).
Right plane 1 is glued to the class (1, -1, 0) of E6^3[111]; planes 2 and 3 are A2|A2.
phi, phi omega and phi omega^2 leave at rest the planes 1, 3 and 2: one each.
"""

import itertools

import numpy as np
from four_planes_engine import A2, E6, S2, S6, e, eta

G = [(i, a) for i in range(3) for a in range(3)]
ROOT3 = 3**0.5


def mul(g, h):
    return (g[0] + h[0]) % 3, (g[1] + h[1]) % 3


def inv(g):
    return -g[0] % 3, -g[1] % 3


def turn(g, plane):
    return (g[0] * (0, 1, -1)[plane] + g[1] * (1, 1, -2)[plane]) / 3


def right3(g, plane):
    """The same turn in thirds modulo 3."""
    return (g[0] * (0, 1, -1)[plane] + g[1]) % 3


def shift_of(g, model):
    (s0, s2, s3), (u0, u2, u3) = model
    i, a = g
    return i * u0 + a * s0, i * u2 + a * s2, i * u3 + a * s3


def dot(x, y):
    return 3 * x[0] @ E6 @ y[0] + x[1] @ A2 @ y[1] + x[2] @ A2 @ y[2]


def power(g, h, plane):
    """n with turn(h) = n turn(g) in that plane (0 if g does not turn it)."""
    r = right3(g, plane)
    return right3(h, plane) * r % 3 if r else 0


def pair(g, h):
    """(n, const): power of the cycle and number that multiplies the block E6^3 | plane 1."""
    i, j = g[0], h[0]
    rg, rh = right3(g, 0), right3(h, 0)
    const = 1
    if rg == 0:
        const = 2j * np.sin(np.pi * turn(h, 0))
    if i == 0:
        return 0, const
    n = j * i % 3
    if rg:
        const = 3 if (rh - n * rg) % 3 == 0 else ROOT3
    return n, const


def trace(g, h, model, tau, z):
    if any(right3(g, p) == 0 and right3(h, p) == 0 for p in range(3)):
        return None
    vg, vh = shift_of(g, model), shift_of(h, model)
    out = e(-dot(vg, vh) / 2) / eta(tau) ** 2
    n, const = pair(g, h)
    out *= const
    y0 = vh[0] + z[0]
    if g[0] == 0 and h[0] == 0:
        sq = power(g, h, 0) / 2
        s = [S6(c, tau, vg[0], y0, square=sq) for c in range(3)]
        if right3(g, 0) == 0:
            lat = sum(x**3 for x in s)
        else:
            lat = sum(s[a] * s[b] * s[(-a - b) % 3] for a in range(3) for b in range(3))
        out *= lat / eta(tau) ** 18
    elif g[0] == 0:
        lat = sum(S6(c, tau, vg[0], 3 * y0, scale=3) for c in range(3))
        out *= lat / eta(3 * tau) ** 6
    else:
        lat = S6(0, tau, 3 * vg[0], y0, scale=1 / 3, square=n / 6)
        out *= lat / eta((tau + n) / 3) ** 6 * e(n / 12)
    for p in (1, 2):
        if right3(g, p) == 0:
            cl, k = (0,), 2j * np.sin(np.pi * turn(h, p))
        else:
            cl, k = (0, 1, 2), 1
        sq = power(g, h, p) / 2
        lat = sum(S2(c, tau, vg[p], vh[p] + z[p], square=sq) for c in cl)
        out *= k * lat / eta(tau) ** 2
    return out


def links(model, seed=1):
    rng = np.random.default_rng(seed)
    pts = [
        (
            0.07 + 1.03j,
            (0.04 * rng.normal(size=6), 0.05 * rng.normal(size=2), 0.05 * rng.normal(size=2)),
        )
        for _ in range(2)
    ]
    out, worst = {}, 0
    for g, h, name in itertools.product(G, G, "ST"):
        r = []
        for tau, z in pts:
            if name == "T":
                new = g, mul(h, g)
                x, y = trace(g, h, model, tau + 1, z), trace(*new, model, tau, z)
            else:
                new = h, inv(g)
                x = trace(g, h, model, -1 / tau, tuple(w / tau for w in z))
                y = trace(*new, model, tau, z)
                if y is not None:
                    y *= e(dot(z, z) / (2 * tau)) / tau
            if x is not None:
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


def mismatch(g, h, name, model):
    vg, vh = shift_of(g, model), shift_of(h, model)
    if name == "T":
        vn = shift_of(mul(h, g), model)
        lam, base = [x + y - w for x, y, w in zip(vh, vg, vn, strict=True)], vg
    else:
        vn = shift_of(inv(g), model)
        lam, base = [-x - w for x, w in zip(vg, vn, strict=True)], vh
    return e(dot(base, lam) / 2)


def table(model):
    """Phases of S and T that come from the rotations only, in 72nds of a turn."""
    link, worst = links(model)
    assert worst < 1e-5
    out = {}
    for (g, h, name), (new, k) in link.items():
        x = np.angle(k / mismatch(g, h, name, model)) / 2 / np.pi * 72
        assert abs(x - round(x)) < 0.01 and abs(abs(k) - 1) < 1e-4
        out[g, h, name] = new, round(x) % 72
    return out


def phases(model, tab):
    """(eps, orbit, failure): eps(1, h) = 1; orbits 1 and 2 are the pairs that generate Z3 x Z3."""
    eps, orbit, bad = {}, {}, 0
    seeds = [((0, 0), h) for h in G] + [((1, 0), (0, 1)), ((1, 0), (0, 2))]
    for n, seed in enumerate(seeds):
        if seed in eps:
            continue
        eps[seed], orbit[seed], todo = 1, max(n - 8, 0), [seed]
        while todo:
            p = todo.pop()
            for name in "ST":
                if (*p, name) not in tab:
                    continue
                new, k = tab[*p, name]
                x = eps[p] * e(k / 72) * mismatch(*p, name, model)
                if new in eps:
                    bad = max(bad, abs(eps[new] - x))
                else:
                    eps[new], orbit[new] = x, orbit[p]
                    todo.append(new)
    return eps, orbit, bad


def norm(y, gram):
    return np.einsum("ij,jk,ik->i", y, gram, y)


def massless(g, h, model, helicity=0, cartan=False):
    """Charges (K, m2, m3) and coefficients at zero energy; K is the charge under the diagonal E6.
    helicity 0: index.  +1, -1: all fermions of that helicity (pairs with a plane at rest too).
    States made with a neutral oscillator are left out unless cartan is True."""
    vg, vh = shift_of(g, model), shift_of(h, model)
    n, const = pair(g, h)
    rest = [p for p in range(3) if right3(g, p) == 0]
    if rest and rest[0] == 0:  # pair() put the zero mode of plane 1 in const
        const = 1
    if helicity == 0:
        for p in rest:
            const = const * 2j * np.sin(np.pi * turn(h, p))
    elif len(rest) == 1:
        const = const * e(helicity * turn(h, rest[0]) / 2)
    elif len(rest) == 3:
        const = const * (1 + sum(e(helicity * turn(h, p)) for p in range(3)))
    else:
        const = const * helicity
    const = const * e(-dot(vg, vh) / 2)
    room = 2 / 3 if g[0] else 2.0
    ks, nk, ck = [], [], []
    if g[0]:
        y = S6.near(0, 3 * vg[0], 3 * room)
        ks, nk = [y], [norm(y, E6) / 3]
        ck = [e(y @ E6 @ vh[0] + n / 6 * norm(y - 3 * vg[0], E6))]
    elif h[0]:
        for c in range(3):
            y = S6.near(c, vg[0], room / 3)
            ks.append(3 * y)
            nk.append(3 * norm(y, E6))
            ck.append(e(3 * y @ E6 @ vh[0]))
    else:
        sq = power(g, h, 0) / 2
        part = []
        for c in range(3):
            y = S6.near(c, vg[0], room)
            part.append((y, norm(y, E6), e(y @ E6 @ vh[0] + sq * norm(y - vg[0], E6))))
        free = right3(g, 0) != 0
        for a, b in itertools.product(range(3), repeat=2):
            if not free and a != b:
                continue
            (ya, na, fa), (yb, nb, fb), (yc, nc, fc) = part[a], part[b], part[(-a - b) % 3]
            i, j = np.nonzero(na[:, None] + nb[None, :] < room + 1e-6)
            y, m, f = ya[i] + yb[j], na[i] + nb[j], fa[i] * fb[j]
            i, j = np.nonzero(m[:, None] + nc[None, :] < room + 1e-6)
            ks.append(y[i] + yc[j])
            nk.append(m[i] + nc[j])
            ck.append(f[i] * fc[j])
    k, m, f = np.concatenate(ks), np.concatenate(nk), np.concatenate(ck)
    for p in (1, 2):
        sq = power(g, h, p) / 2
        ys = [S2.near(c, vg[p], room) for c in ((0,) if right3(g, p) == 0 else (0, 1, 2))]
        y = np.concatenate(ys)
        ny, fy = norm(y, A2), e(y @ A2 @ vh[p] + sq * norm(y - vg[p], A2))
        i, j = np.nonzero(m[:, None] + ny[None, :] < room + 1e-6)
        k, m, f = np.concatenate([k[i], y[j]], axis=1), m[i] + ny[j], f[i] * fy[j]
    if cartan:  # neutral oscillators: 1/3 of a unit in the sectors with the cycle, 1 without shift
        zero = (m < 1e-6).nonzero()[0]
        if g[0]:
            count = 6 * e(n / 3)
        else:  # m = 0 in the sector of omega needs s = 0: the same 22 oscillators
            count = 4 + (0 if h[0] else 18)
        f = f.copy()
        f[zero] *= count
        m = m.copy()
        m[zero] = room
    hit = abs(m - room) < 1e-6
    return k[hit], f[hit] * const


def spectrum(g, eps, model, helicity=0):
    out = {}
    for h in G:
        if (g, h) not in eps:
            continue
        k, c = massless(g, h, model, helicity)
        for key, v in zip(map(tuple, np.round(k, 5) + 0.0), c * eps[g, h] / 9, strict=True):
            out[key] = out.get(key, 0) + v
    return {k: v for k, v in out.items() if abs(v) > 1e-6}


def full(g, eps, model, helicity):
    """Number of fermions of one helicity at each charge.  Massless states are invariant under g
    itself, so its powers count as the identity.  eps must carry the discrete torsion."""
    own = {(k * g[0] % 3, k * g[1] % 3) for k in range(3)}
    one_hand = all(right3(g, p) for p in range(3))
    # one plane at rest: its spin is opposite to the spin of spacetime, s0 = -s1
    sign = 1 if one_hand or g == (0, 0) else -1
    out = {}
    for h in G:
        if g == (0, 0):
            w, hh = 1, h
        elif h in own:
            if h != (0, 0):
                continue
            w, hh = 3 * (eps[g, h] if one_hand else 1), h
        else:
            w, hh = sign * eps[g, h], h
        k, c = massless(g, hh, model, sign * helicity, cartan=True)
        for key, v in zip(map(tuple, np.round(k, 5) + 0.0), c * w / 9, strict=True):
            out[key] = out.get(key, 0) + v
    out = {k: v for k, v in out.items() if abs(v) > 1e-6}
    if one_hand and out:  # one helicity only: the wrong sign means that this hand is empty
        signs = {np.sign(round(v.real)) for v in out.values()}
        assert len(signs) == 1, signs
        if signs == {-1}:
            return {}
    for v in out.values():
        assert abs(v - round(v.real)) < 1e-4 and round(v.real) > 0, (g, h, v)
    return {k: round(v.real) for k, v in out.items()}
