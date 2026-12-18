"""Independent verification of R220 (notes/core-h4.md): the rootless D = 4 model with trace -1.

Author: opus-5.5-high (2026-12-16). Note: notes/verify-h4.md (R265-R269).

Does not import strings4d.core_h4. The lattice is rebuilt from the three blocks with a glue map
found here by a separate backtracking search; every check is recomputed with exact integers.
The massless spectrum is recounted by a second method: numerical modular transformation
(mpmath, Dedekind eta reduced to the fundamental domain) of the single untwisted trace Z(0, 1),
instead of the symbolic S, T series of rootless_spectrum.

Conventions: integer Gram matrices, row vectors of coordinates, automorphisms x -> x A.
"""

from __future__ import annotations

from fractions import Fraction
from functools import cache
from math import gcd

import mpmath as mp
import numpy as np
import sympy as sp

from strings4d.k3_narain import integer_kernel
from strings4d.leech import _int_row_reduce

F = Fraction
N = 6

A2 = [[2, -1], [-1, 2]]
D4 = [[2, -1, 0, 0], [-1, 2, -1, -1], [0, -1, 2, 0], [0, -1, 0, 2]]
U2 = [[0, 2], [2, 0]]
R60 = [[1, 1], [-1, 0]]  # e1 -> e1 + e2, e2 -> -e1 (row convention): 60 degree rotation of A2


def _kron(a, b):
    return np.kron(np.array(a, dtype=object), np.array(b, dtype=object))


def _blockdiag(*ms):
    n = sum(np.array(m).shape[0] for m in ms)
    out = np.zeros((n, n), dtype=object)
    i = 0
    for m in ms:
        m = np.array(m, dtype=object)
        k = m.shape[0]
        out[i:i + k, i:i + k] = m
        i += k
    return out


def blocks() -> dict:
    """(Gram, g) for P1 = D4+U(2)^2 (g = 1), P2 = A2xD4 + A2(2) (g = -1),
    P6 = A2^3 + A2(-1)^2 (g = 60 degree rotation on each A2)."""
    p1 = _blockdiag(D4, U2, U2)
    p2 = _blockdiag(_kron(A2, D4), 2 * np.array(A2, dtype=object))
    a2 = np.array(A2, dtype=object)
    p6 = _blockdiag(a2, a2, a2, -a2, -a2)
    return {
        "P1": (p1, np.eye(8, dtype=int).astype(object)),
        "P2": (p2, -np.eye(10, dtype=int).astype(object)),
        "P6": (p6, _blockdiag(*([R60] * 5))),
    }


# ------------------------------------------------------------------ discriminant forms


def _inv(g):
    return sp.Matrix(g.tolist()).inv()


def disc_group(gram) -> list[tuple]:
    """All elements of L*/L as tuples of Fractions in [0,1) (coordinates in the L basis)."""
    gi = _inv(gram)
    n = gi.shape[0]
    gens = [tuple(F(int(gi[i, j].p), int(gi[i, j].q)) % 1 for j in range(n)) for i in range(n)]
    zero = tuple(F(0) for _ in range(n))
    seen = {zero}
    frontier = [zero]
    while frontier:
        new = []
        for x in frontier:
            for g in gens:
                y = tuple((a + b) % 1 for a, b in zip(x, g, strict=True))
                if y not in seen:
                    seen.add(y)
                    new.append(y)
        frontier = new
    return sorted(seen)


def _q(gram, x) -> F:
    n = len(x)
    return sum(x[i] * gram[i, j] * x[j] for i in range(n) for j in range(n)) % 2


def _b(gram, x, y) -> F:
    n = len(x)
    return sum(x[i] * gram[i, j] * y[j] for i in range(n) for j in range(n)) % 1


def _order(x) -> int:
    o = 1
    for a in x:
        o = o * a.denominator // gcd(o, a.denominator)
    return o


def _add(x, y, c=1):
    return tuple((a + c * b) % 1 for a, b in zip(x, y, strict=True))


def _span(basis, p):
    n = len(basis[0])
    out = {tuple(F(0) for _ in range(n))}
    for b in basis:
        out = {_add(x, b, c) for x in out for c in range(p)}
    return out


def p_basis(elems, p) -> list:
    """A basis of the elementary abelian p-part (all elements of order dividing p)."""
    part = [x for x in elems if _order(x) in (1, p)]
    basis: list = []
    span = {tuple(F(0) for _ in elems[0])}
    for x in part:
        if x not in span:
            basis.append(x)
            span = _span(basis, p)
    assert len(span) == len(part)
    return basis


def anti_isometry(gs, src_basis, gt, tgt_elems, p):
    """Backtracking: images of src_basis in the target p-part with q -> -q, b -> -b."""
    cands = [y for y in tgt_elems if _order(y) == p]
    qs = [(-_q(gs, x)) % 2 for x in src_basis]
    img: list = []

    def rec(i):
        if i == len(src_basis):
            return True
        for y in cands:
            if _q(gt, y) != qs[i]:
                continue
            if any(_b(gt, y, img[j]) != (-_b(gs, src_basis[i], src_basis[j])) % 1
                   for j in range(i)):
                continue
            img.append(y)
            if rec(i + 1):
                return True
            img.pop()
        return False

    assert rec(0)
    return img


@cache
def model() -> dict:
    """Gamma (basis rows in the 28 block coordinates P1|P2|P6), Gram, g and the block data."""
    bl = blocks()
    g1, r1 = bl["P1"]
    g2, r2 = bl["P2"]
    g6, r6 = bl["P6"]
    tgt_gram = _blockdiag(g1, g6)
    src = disc_group(g2)
    tgt = disc_group(tgt_gram)
    glue = []
    for p in (2, 3):
        sb = p_basis(src, p)
        img = anti_isometry(g2, sb, tgt_gram, [y for y in tgt if _order(y) in (1, p)], p)
        for x, y in zip(sb, img, strict=True):
            glue.append(tuple(y[:8]) + tuple(x) + tuple(y[8:]))  # P1 | P2 | P6
    rows = [list(r) for r in np.eye(28, dtype=int)] + [list(v) for v in glue]
    den = 6
    h, _, rk = _int_row_reduce([[int(F(a) * den) for a in r] for r in rows])
    basis = sp.Matrix(h[:rk]) / den
    G = sp.Matrix(_blockdiag(g1, g2, g6).tolist())
    A = sp.Matrix(_blockdiag(r1, r2, r6).tolist())
    gram = basis * G * basis.T
    g = basis * A * basis.inv()
    return {"basis": basis, "G": G, "A": A, "gram": gram, "g": g, "glue": glue}


# ------------------------------------------------------------------ lattice checks


def signature(gram: sp.Matrix) -> tuple[int, int]:
    ev = np.linalg.eigvalsh(np.array(gram.tolist(), dtype=float))
    return int((ev > 0).sum()), int((ev < 0).sum())


def lattice_checks() -> dict:
    m = model()
    gram, g = m["gram"], m["g"]
    x = sp.symbols("x")
    cp = sp.factor(g.charpoly(x).as_expr())
    return {
        "integral": all(v.is_integer for v in gram),
        "even": all(gram[i, i] % 2 == 0 for i in range(28)),
        "det": int(gram.det()),
        "signature": signature(gram),
        "g_integral": all(v.is_integer for v in g),
        "g_isometry": g * gram * g.T == gram,
        "g_order": min(k for k in range(1, 13) if g**k == sp.eye(28)),
        "charpoly": cp,
    }


def frame_from_cyclotomic(e: dict[int, int]) -> dict[int, int]:
    """prod_d (x^d - 1)^{m_d} from the exponents e_n of Phi_n (n | 6), by Moebius inversion."""
    divs = [1, 2, 3, 6]
    mu = {1: 1, 2: -1, 3: -1, 6: 1}
    return {d: sum(mu[n // d] * e[n] for n in divs if n % d == 0) for d in divs}


def left_frame() -> dict[int, int]:
    """Right 6-plane = negative 2-plane of P1 + A2(-1)^2 of P6: (x-1)^2 Phi6^2. Left = total
    minus right, plus the 2 transverse bosons."""
    tot = {1: 8, 2: 10, 3: 0, 6: 5}
    right = {1: 2, 2: 0, 3: 0, 6: 2}
    left = {n: tot[n] - right[n] + (2 if n == 1 else 0) for n in tot}
    return frame_from_cyclotomic(left)


def vacuum(frame: dict[int, int], k: int) -> F:
    return -F(1, 24) * sum(F(m * gcd(d, k) ** 2, d) for d, m in frame.items())


def fixed_lattice(k: int) -> sp.Matrix:
    """Gram of Gamma^{g^k} in an integral basis."""
    m = model()
    ker = integer_kernel(m["g"] ** k - sp.eye(28))
    return ker * m["gram"] * ker.T


def det_prime(k: int) -> int:
    """det(1 - g^k) on the complement of the fixed space, from the eigenvalue multiplicities."""
    mult = {0: 8, 3: 10, 1: 5, 5: 5}  # e^{2 pi i j/6}: j -> multiplicity (j=1,5 counted per value)
    val = mp.mpc(1)
    for j, mlt in mult.items():
        lam = mp.exp(2j * mp.pi * j * k / 6)
        if abs(lam - 1) > 1e-12:
            val *= (1 - lam) ** mlt
    return int(mp.nint(mp.re(val)))


def sector_checks() -> list[dict]:
    m = model()
    gram, g = m["gram"], m["g"]
    fr = left_frame()
    out = []
    for k in range(1, 6):
        n = N // gcd(N, k)
        gk = fixed_lattice(k)
        inv = gk.inv()
        r = inv.shape[0]
        mom_ok = all((n * inv[i, j]).is_integer for i in range(r) for j in range(r)) \
            and all((n * inv[i, i]) % 2 == 0 for i in range(r))
        e_l = vacuum(fr, k)
        spin_ok = True
        if n % 2 == 0:
            K = gram * (g ** (k * n // 2)).T
            spin_ok = all(K[i, i] % 2 == 0 for i in range(28)) and all(
                (K[i, j] + K[j, i]) % 2 == 0 for i in range(28) for j in range(i))
        dsq = F(det_prime(k), abs(int(gk.det())))
        out.append({"k": k, "order": n, "E_L": e_l, "vacuum_ok": (n * e_l).denominator == 1,
                    "momentum_ok": mom_ok, "spin_ok": spin_ok, "rank_fixed": gk.shape[0],
                    "det_fixed": int(gk.det()), "D_sq": dsq})
    return out


def short_vectors(gram: sp.Matrix, bound: float) -> list[tuple]:
    """All nonzero x with x G x^T <= bound (positive definite G), Fincke-Pohst."""
    G = np.array(gram.tolist(), dtype=float)
    n = G.shape[0]
    L = np.linalg.cholesky(G)  # G = L L^T; x G x^T = |x L|^2
    # enumerate in reversed order with upper-triangular Q from G = R^T R
    R = L.T
    out = []

    def rec(i, x, rest):
        if i < 0:
            if any(x):
                out.append(tuple(int(v) for v in x))
            return
        # coordinate i contributes (R[i,i] x_i + sum_{j>i} R[i,j] x_j)^2 ... use column form
        c = sum(R[i, j] * x[j] for j in range(i + 1, n))
        r = np.sqrt(max(rest, 0)) / abs(R[i, i])
        center = -c / R[i, i]
        for v in range(int(np.ceil(center - r - 1e-9)), int(np.floor(center + r + 1e-9)) + 1):
            x[i] = v
            t = (R[i, i] * v + c) ** 2
            if t <= rest + 1e-9:
                rec(i - 1, x, rest - t)
        x[i] = 0

    # x G x^T = |R x^T|^2 with R upper triangular: row i involves x_i..x_{n-1}
    rec(n - 1, [0] * n, bound)
    return out


def rigid_checks() -> dict:
    m = model()
    one = sp.eye(28)
    k2 = integer_kernel(m["g"] + one)
    k3 = integer_kernel(m["g"] ** 2 + m["g"] + one)
    g2 = k2 * m["gram"] * k2.T
    sv = short_vectors(g2, 4.0)
    norms = sorted({int(round(float((sp.Matrix([v]) * g2 * sp.Matrix(v))[0])) ) for v in sv})
    return {"rank_phi2": k2.shape[0], "det_phi2": int(g2.det()), "rank_phi3": k3.shape[0],
            "phi2_norms_le_4": norms,
            "phi2_roots": sum(1 for v in sv if (sp.Matrix([v]) * g2 * sp.Matrix(v))[0] == 2),
            "phi2_norm4": len(sv)}


def no_u_in_fixed() -> dict:
    """Discriminant-form proof that Gamma^g has no U summand: if Gamma^g = U + M, M has rank 6
    and M*/M = (Z2)^6, so M = N(2) with N unimodular of signature (5,1), hence odd, and some
    q(x) = n.n/2 would be a half-integer. All q of Gamma^g are integers mod 2."""
    gk = fixed_lattice(1)
    d = disc_group(gk)
    qs = {_q(gk, x) for x in d}
    return {"signature": signature(gk), "det": int(gk.det()), "order": len(d),
            "exponent": max(_order(x) for x in d), "q_values": sorted(qs),
            "no_U": len(d) == 64 and max(_order(x) for x in d) == 2
            and all(q.denominator == 1 for q in qs)}


# ------------------------------------------------------------------ R219


def phi6_det(model_name: str) -> dict:
    from strings4d.rootless_six_a import rotation_model
    from strings4d.rootless_spectrum import model_6d

    mm = model_6d() if model_name == "6d" else rotation_model()
    gm, r = mm["gram"], mm["g"]
    one = sp.eye(r.shape[0])
    k6 = integer_kernel(r**2 - r + one)
    g6 = k6 * gm * k6.T
    sig = signature(g6)
    # a symmetric T^4 point would put a unimodular Gamma^{4,4} inside the Phi6 part, of full rank
    return {"rank_phi6": k6.shape[0], "signature_phi6": sig, "det_phi6": int(g6.det()),
            "symmetric_t4_possible": abs(int(g6.det())) == 1}


# ------------------------------------------------------------------ spectrum: second method


def theta2_momenta() -> dict:
    """theta^2 sector at a generic point: left-only momenta are P2 + (3-part classes of P2*),
    massless at norm 4/3. Count them and the minimum."""
    g2, _ = blocks()["P2"]
    three = [x for x in disc_group(g2) if _order(x) == 3]
    rows = [[3 * int(v) for v in r] for r in np.eye(10, dtype=int)]
    rows += [[int(a * 3) for a in x] for x in three]
    h, _, rk = _int_row_reduce(rows)
    b = sp.Matrix(h[:rk]) / 3
    gg = b * sp.Matrix(g2.tolist()) * b.T
    sv = short_vectors(gg, 4 / 3 + 1e-6)
    norms = [(sp.Matrix([v]).T.T * gg * sp.Matrix(v))[0] for v in sv]
    return {"count_4_3": sum(1 for n in norms if n == F(4, 3)), "min": min(norms), "det": gg.det()}


# ---------------------------------------------------- twisted traces by modular transformation
#
# Z(k,l)(tau) = Tr_{theta^k}(g^l q^L0 qbar^Lbar0), Z(k,l)(gamma tau) = Z((k,l) gamma)(tau).
# Z(0,l) = (1/tau2) Theta_{P1} * Lf_l(tau) * conj(Rf_l(tau)), Gamma^{g^l} = P1 for l = 1, 3.
# The massless coefficient of Z((0,l) gamma) is rho_00 * [q^0 of (c tau+d)^4 Lf_l(gamma tau)]
# * conj[q^0 of (c tau+d)^2 Rf_l^{NS}(gamma tau)], with rho_00 read off from Theta_{D4}^3, which
# has the discriminant form of P1 and the same signature mod 8.

mp.mp.dps = 40
V = (F(0), F(1, 6), F(-1, 6), F(0))  # right twist on the 4 complex fermions (helicity first)


def eta(t):
    s = mp.mpc(0)
    n = 0
    while True:
        done = True
        for m in ([n] if n == 0 else [n, -n]):
            e = mp.mpf((6 * m - 1) ** 2) / 24
            term = (-1) ** m * mp.exp(2j * mp.pi * t * e)
            s += term
            if abs(term) > mp.mpf(10) ** (-mp.mp.dps - 5):
                done = False
        if done and n > 2:
            return s
        n += 1


def theta(al, be, t):
    s = mp.mpc(0)
    n = 0
    al, be = mp.mpf(al.numerator) / al.denominator, mp.mpf(be.numerator) / be.denominator
    while True:
        done = True
        for m in ([0] if n == 0 else [n, -n]):
            x = m + al
            term = mp.exp(1j * mp.pi * t * x * x + 2j * mp.pi * x * be)
            s += term
            if abs(term) > mp.mpf(10) ** (-mp.mp.dps - 5):
                done = False
        if done and n > 2:
            return s
        n += 1


def frame_power(l: int) -> dict[int, int]:  # noqa: E741
    """Left frame shape (24 bosons, transverse included) of g^l."""
    dims = {0: 8, 3: 10, 1: 3, 5: 3}  # left eigenvalue e^{2 pi i j/6}: real dims (3 + 3 for Phi6)
    phi = {1: 1, 2: 1, 3: 2, 6: 2}
    acc = {1: 0, 2: 0, 3: 0, 6: 0}
    for j, d in dims.items():
        acc[6 // gcd(6, j * l)] += d
    return frame_from_cyclotomic({o: acc[o] // phi[o] for o in acc})


def left_fn(l, t):  # noqa: E741
    val = mp.mpc(1)
    for d, m in frame_power(l).items():
        if m:
            val *= eta(d * t) ** (-m)
    return val


def right_fn(l, s, t):  # noqa: E741
    a, b = s
    c = {(F(0), F(0)): 1, (F(0), F(1, 2)): -1, (F(1, 2), F(0)): -1, (F(1, 2), F(1, 2)): 1}[s]
    et = eta(t)
    val = mp.mpf(c) / 2 * et ** (-4)
    for v in V[1:3]:
        be = l * v
        sin = mp.sin(mp.pi * be.numerator / be.denominator)
        val *= -2 * sin * et / theta(F(1, 2), F(1, 2) + be, t)
    for u in V:
        val *= theta(a, b + l * u, t) / et
    return val


def d4_cubed(t):
    return ((theta(F(0), F(0), t) ** 4 + theta(F(0), F(1, 2), t) ** 4) / 2) ** 3


def _gamma_for(l: int, k: int, l2: int):  # noqa: E741
    """gamma in SL2(Z) with (0, l) gamma = (k, l2) mod 6."""
    for cc in range(0, 7):
        for dd in range(-6, 7):
            if (l * cc - k) % 6 or (l * dd - l2) % 6:
                continue
            if gcd(cc, dd) != 1:
                continue
            for aa in range(-6, 7):
                if cc == 0:
                    if dd in (1, -1):
                        return (dd, 0, 0, dd)
                    continue
                if (aa * dd - 1) % cc == 0:
                    return (aa, (aa * dd - 1) // cc, cc, dd)
    raise ValueError


def sl2_word(gam) -> list:
    """gamma = product of ('T', n) and ('S',) factors (left to right), up to a sign."""
    a, b, c, d = gam
    word = []
    while c != 0:
        n = a // c
        word += [("T", n), ("S",)]
        a, b, c, d = c, d, -(a - n * c), -(b - n * d)  # S^{-1} T^{-n} M
    word.append(("T", b * a))  # a = d = +-1, M = +- T^{ab}
    return word


def spin_image(s, gam):
    """Right action of gamma on a spin structure (a, b) in {0, 1/2}^2: S: (b, a),
    T: (a, a + b + 1/2) (affine, from theta[al, be](tau + 1) ~ theta[al, al + be + 1/2])."""
    a, b = s
    for op in sl2_word(gam):
        if op[0] == "S":
            a, b = b, a
        else:
            for _ in range(abs(op[1])):
                b = (b + a + F(1, 2)) % 1 if op[1] > 0 else (b - a - F(1, 2)) % 1
    return (a % 1, b % 1)


def massless_trace(k: int, l2: int, base: int = 1, y: float = 1.0, m_pts: int = 96) -> complex:
    """Massless bosonic coefficient of Z(k, l2), obtained from Z(0, base) by gamma."""
    A, B, C, D = _gamma_for(base, k, l2)
    spins = [(F(0), F(0)), (F(0), F(1, 2)), (F(1, 2), F(0)), (F(1, 2), F(1, 2))]
    ns = [s for s in spins if spin_image(s, (A, B, C, D))[0] == 0]
    acc = [mp.mpc(0)] * 3
    period = 12
    for i in range(m_pts):
        t = mp.mpc(period * i / m_pts, y)
        w = (A * t + B) / (C * t + D)
        j = C * t + D
        acc[0] += j ** (-6) * d4_cubed(w)
        acc[1] += j**4 * left_fn(base, w)
        acc[2] += j**2 * sum(right_fn(base, s, w) for s in ns)
    a = [v / m_pts for v in acc]
    return complex(a[0] * a[1] * mp.conj(a[2])), [complex(v) for v in a]
