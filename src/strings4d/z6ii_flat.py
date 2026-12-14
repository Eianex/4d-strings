"""D- and F-flat directions for the Fayet-Iliopoulos term of the chiral Niemeier 6A + Z6-II models.

Author: opus-5.5-high (2026-12-08). Note: notes/z6ii-flat-directions.md. Builds on
strings4d.z6ii_spectrum (full left-handed spectrum with twist labels).

A direction is a set V of SU(2)-singlet left-handed chiral fields with vevs |phi_v|^2 = w_v > 0,
sum_v w_v q_v = -sign(Tr Q_A) G x_A (D-flat for every U(1) orthogonal to U(1)_A, and the FI term
of U(1)_A can be absorbed; SU(2) D-terms vanish since only singlets are used). Vertex directions
have linearly independent charges q_v.

F-flatness: F_psi = dW/dpsi at the vacuum is non-zero only through superpotential monomials
psi * prod_v phi_v^{n_v} with exactly one field psi without vev. Such a monomial needs
  (i)  gauge invariance under U(1)^6 (including U(1)_A, which W respects perturbatively) and the
       SU(2)'s: psi is a singlet and q_psi + sum n_v q_v = 0 (unique n, the q_v are independent);
  (ii) invariance under the Z6 quantum symmetry of the orbifold (the twisted sector number
       g^t -> e^{2 pi i t/6}, exact in any abelian orbifold CFT): t_psi + sum n_v t_v = 0 mod 6;
  (iii) degree >= 3 (sum n_v >= 2): massless fields have no bilinear terms.
Monomials made only of vev fields do not exist (independent charges, sum w q != 0).
If no psi passes (i)-(iii), the direction is F-flat to all orders in W for these selection rules.
Further string selection rules (H-momentum, fixed-point fibre rules) only remove couplings, so the
conclusion "F-flat" is robust, while "not protected" means a coupling is allowed by (i)-(iii)
and its coefficient was not computed.
"""

from __future__ import annotations

import itertools
from collections import Counter

import numpy as np
import sympy as sp

from strings4d.z6ii_spectrum import HALF, unbroken_su2


def left_handed_with_twist(sectors: dict[int, dict]) -> Counter:
    """{(q, twist t mod 6): number of left-handed chiral multiplets}. The helicity +1/2 states
    of g^-k have twist -k; the helicity -1/2 states of g^-k (k = 1, 2) are CPT images of
    left-handed states of g^k, twist +k, charge -q."""
    out: Counter = Counter()
    for k, counts in sectors.items():
        for (q, r), n in counts.items():
            if r[0] == HALF:
                out[tuple(q), (-k) % 6] += n
            elif k in (1, 2):
                out[tuple(-x for x in q), k % 6] += n
    return out


def _exact_solve(cols: list[tuple], rhs) -> list | None:
    """Unique exact solution of sum_i c_i cols[i] = rhs (cols independent), or None."""
    mat = sp.Matrix([list(c) for c in cols]).T
    try:
        sol, params = mat.gauss_jordan_solve(sp.Matrix(list(rhs)))
    except ValueError:
        return None
    assert not params
    return list(sol)


def vertex_directions(lh: Counter, su2, xa, g1, max_size: int = 6) -> list[dict]:
    """All vertex directions: independent singlet charges q_v with sum w_v q_v = target, w > 0.
    Returns [{q_v: w_v}] (exact)."""
    sing = sorted({q for (q, _), n in lh.items() if n > 0 and any(q)
                   and all((sp.Matrix([q]) * x)[0] == 0 for _, x in su2)}, key=str)
    tr = sum(n * (sp.Matrix([q]) * xa)[0] for (q, _), n in lh.items())
    target = -sp.sign(tr) * (g1 * xa)
    tf = np.array([float(x) for x in target])
    qf = np.array([[float(x) for x in q] for q in sing])
    out = []
    for size in range(1, max_size + 1):
        for idx in itertools.combinations(range(len(sing)), size):
            a = qf[list(idx)].T
            if np.linalg.matrix_rank(a, tol=1e-9) < size:
                continue
            w, *_ = np.linalg.lstsq(a, tf, rcond=None)
            if np.linalg.norm(a @ w - tf) > 1e-8 or min(w) <= 1e-9:
                continue
            sol = _exact_solve([sing[i] for i in idx], target)
            assert sol is not None and all(x > 0 for x in sol)
            out.append({sing[i]: s for i, s in zip(idx, sol, strict=True)})
    return out


def dangerous_monomials(direction: dict, twists: dict, lh: Counter, su2) -> list[tuple]:
    """[(q_psi, t_psi, n)] monomials psi * prod phi_v^{n_v} allowed by rules (i)-(iii) for the
    vev fields of charges q_v taken from the sectors twists[q_v]."""
    vs = list(direction)
    bad = []
    for (q, t), n in lh.items():
        if n <= 0 or not any(q) or any((sp.Matrix([q]) * x)[0] != 0 for _, x in su2):
            continue
        sol = _exact_solve(vs, [-x for x in q])
        if sol is None or not all(s.is_integer and s >= 0 for s in sol) or sum(sol) < 2:
            continue
        if (t + sum(int(s) * twists[v] for s, v in zip(sol, vs, strict=True))) % 6 == 0:
            bad.append((q, t, tuple(int(s) for s in sol)))
    return bad


def unbroken_u1s(direction: dict, su2, g1) -> list[sp.Matrix]:
    """x-vectors of the U(1)'s left unbroken (orthogonal to the SU(2) Cartans, q_v . x = 0)."""
    rows = [sp.Matrix([list(q)]) for q in direction] + [x.T * g1 for _, x in su2]
    return sp.Matrix.vstack(*rows).nullspace()


def chiral_under(lh: Counter, su2, u1s) -> bool:
    """Is the left-handed spectrum chiral under SU(2)^s x U(1)'s (u1s)? The SU(2) weights are
    symmetric, so chirality is an asymmetry of the multiset of (weights, U(1) charges) under
    overall negation."""
    if not u1s:
        return False
    c: Counter = Counter()
    for (q, _), n in lh.items():
        qv = sp.Matrix([q])
        key = tuple(int((qv * x)[0]) for _, x in su2) + tuple((qv * x)[0] for x in u1s)
        c[key] += n
    return any(c[k] != c.get(tuple(-y for y in k), 0) for k in c)


def scan(sectors: dict, m, a, xa, g1, max_size: int = 6) -> list[dict]:
    """Every vertex direction with: the F-flat twist assignments (rules (i)-(iii)), the number of
    unbroken U(1)'s and whether the spectrum stays chiral under the unbroken group."""
    su2 = unbroken_su2(m, a)
    lh = left_handed_with_twist(sectors)
    res = []
    for d in vertex_directions(lh, su2, xa, g1, max_size):
        opts = [sorted({t for (q, t), n in lh.items() if q == v and n > 0}) for v in d]
        flat = []
        for choice in itertools.product(*opts):
            tw = dict(zip(d, choice, strict=True))
            if not dangerous_monomials(d, tw, lh, su2):
                flat.append(choice)
        u1 = unbroken_u1s(d, su2, g1)
        res.append({"direction": d, "f_flat_twists": flat, "n_u1": len(u1),
                    "chiral": chiral_under(lh, su2, u1)})
    return res


# ------------------------------------------------------------------ R-symmetry (H-momentum) rule
#
# Right-only lattice symmetries: automorphisms R of N = A2 + D4 commuting with theta and trivial
# on N*/N extend by the identity on the left to symmetries of Gamma commuting with g. They form
# Z6 x Z3 = <rho_a> x <rho_b>, rho_a = theta on D4 (angles (1/6, 0, -1/2) on the three complex
# planes) and rho_b = theta on A2 (angles (0, 1/3, 0)).  On a massless state (p_R = 0, no right
# oscillators) such a rotation acts by exp(2 pi i r_B . phi) on the right H-momentum times its
# action on the twisted ground-state fibre.  It is a scalar on the g^k fibre when
# pi_k((R - 1) Gamma) lies in (1 - g^k) Gamma (pi_k = projection on the g^k-moving space), by Schur
# on the fibre (an irreducible module of the lattice Heisenberg group).  fibre_scalar() tests this:
#   rho_b (Z3, plane 2): scalar on the untwisted and g^3 sectors, not on g, g^2;
#   rho_a^2 (Z3, angles (1/3, 0, -1)): scalar on g, g^2 (and their conjugates), not on g^3.
# Scalars obey fusion (lambda_k = lambda^k with Sum k = 0 mod 6), so they drop out, and the rules
# for a superpotential monomial (bosonic H-momenta r_B, calibrated on U1 U2 U3: Sum r_B = (1,1,1)):
#   rule B (all fields in sectors t in {0, 3}):   Sum r_B[plane 2] = 1 mod 3;
#   rule A (no field in sector t = 3):           Sum (r_B[1]/3 - r_B[3]) = 1/3 mod 1.

RULE_B_SECTORS = (0, 3)


def right_symmetries():
    """All automorphisms of the D4 block of N that commute with theta and act trivially on
    D4*/D4, and the same for A2 (as lists of integer matrices in N coordinates)."""
    from strings4d.leech_plane import right_lattice

    gn, th = right_lattice()
    out = []
    for lo, hi in ((0, 2), (2, 6)):
        g, t = gn[lo:hi, lo:hi], th[lo:hi, lo:hi]
        n = hi - lo
        roots = [sp.Matrix([v]) for v in itertools.product(range(-2, 3), repeat=n)
                 if any(v) and (sp.Matrix([v]) * g * sp.Matrix(v))[0] == 2]
        gi = g.inv()
        auts = []
        for imgs in itertools.product(roots, repeat=n):
            r = sp.Matrix.vstack(*imgs)
            if r * t == t * r and r * g * r.T == g and all(x.is_integer for x in gi * r - gi):
                auts.append(r)
        out.append(auts)
    return out


def _row_lattice(rows: sp.Matrix) -> sp.Matrix:
    from strings4d.leech import _int_row_reduce

    h, _, r = _int_row_reduce(np.array(rows.tolist(), dtype=object))
    return sp.Matrix(h[:r])


def _index(h: sp.Matrix) -> int:
    from sympy.matrices.normalforms import smith_normal_form

    s = smith_normal_form(h, domain=sp.ZZ)
    return abs(int(sp.prod([s[i, i] for i in range(h.rows)])))


def fibre_scalar(m, right: sp.Matrix, k: int) -> bool:
    """Is pi_k((R - 1) Gamma) inside (1 - g^k) Gamma for R = 1 (left) + right (N coordinates)?
    Then R acts on the g^k twisted ground-state fibre as a scalar."""
    img = m.coords * sp.diag(sp.eye(24), right)
    r = img * m.form * m.coords.T * m.gram.inv()
    assert all(x.is_integer for x in r)
    gk = m.action_in_basis(k)
    n = 6 // sp.gcd(6, k)
    proj = sp.eye(28) - sum((gk ** i for i in range(n)), sp.zeros(28)) / n
    d = (r - sp.eye(28)) * proj
    if not all(x.is_integer for x in d):
        return False
    h = _row_lattice(sp.eye(28) - gk)
    h2 = _row_lattice(sp.Matrix.vstack(h, d))
    return h2.rows == h.rows and _index(h2) == _index(h)


def left_handed_with_r(sectors: dict[int, dict]) -> Counter:
    """{(q, t, r_B): n}: left-handed chiral multiplets with twist label t (as in
    left_handed_with_twist) and the internal bosonic H-momentum r_B = r_F[1:] + (1/2, 1/2, 1/2)
    of the scalar (the supercharge has weight (-1/2, 1/2, 1/2, 1/2)). Untwisted gauginos
    (r_B = (1, 1, 1)) are dropped."""
    out: Counter = Counter()
    for k, counts in sectors.items():
        for (q, r), n in counts.items():
            if r[0] == HALF:
                rf, qq, t = r, tuple(q), (-k) % 6
            elif k in (1, 2):
                rf, qq, t = tuple(-x for x in r), tuple(-x for x in q), k % 6
            else:
                continue
            rb = tuple(sp.Rational(x) + HALF for x in rf[1:])
            if t == 0 and rb == (1, 1, 1):
                continue
            out[qq, t, rb] += n
    return out


def r_rule_allows(fields: list[tuple[int, int, tuple]]) -> bool:
    """fields: [(power n, twist t, r_B)] of one monomial. False iff rule A or rule B applies and
    is violated (see the block comment above)."""
    ts = [t for n, t, _ in fields if n]
    if all(t in RULE_B_SECTORS for t in ts):
        if (sum(n * sp.Rational(r[1]) for n, _, r in fields) - 1) % 3 != 0:
            return False
    if 3 not in ts:
        tot = sum(n * (sp.Rational(r[0]) / 3 - sp.Rational(r[2])) for n, _, r in fields)
        if (tot - sp.Rational(1, 3)) % 1 != 0:
            return False
    return True


def dangerous_monomials_r(direction: dict, choice: dict, lh: Counter, su2) -> list[tuple]:
    """As dangerous_monomials, with lh = left_handed_with_r and choice[q_v] = (t_v, r_B,v); also
    imposes r_rule_allows. Returns [(q_psi, t_psi, r_psi, n)]."""
    vs = list(direction)
    bad = []
    for (q, t, rb), n in lh.items():
        if n <= 0 or not any(q) or any((sp.Matrix([q]) * x)[0] != 0 for _, x in su2):
            continue
        sol = _exact_solve(vs, [-x for x in q])
        if sol is None or not all(s.is_integer and s >= 0 for s in sol) or sum(sol) < 2:
            continue
        ns = [int(s) for s in sol]
        if (t + sum(c * choice[v][0] for c, v in zip(ns, vs, strict=True))) % 6:
            continue
        fields = [(1, t, rb)] + [(c, *choice[v]) for c, v in zip(ns, vs, strict=True)]
        if r_rule_allows(fields):
            bad.append((q, t, rb, tuple(ns)))
    return bad


def best_r_degree(direction: dict, lh: Counter, su2) -> tuple[int, tuple]:
    """Max over the sector choices of the vev fields of the lowest dangerous degree under
    gauge + Z6 + R rules (99 = none: F-flat to all orders). Returns (degree, best choice)."""
    d = list(direction)
    opts = [sorted({(t, rb) for (q, t, rb), n in lh.items() if q == v and n > 0}, key=str)
            for v in d]
    best = (-1, None)
    for ch in itertools.product(*opts):
        bad = dangerous_monomials_r(direction, dict(zip(d, ch, strict=True)), lh, su2)
        deg = min((1 + sum(b[3]) for b in bad), default=99)
        if deg > best[0]:
            best = (deg, ch)
    return best


# ------------------------------------------------------------------ light spectrum in a vacuum

def su2_multiplets(sectors: dict, su2) -> list[tuple]:
    """Left-handed chiral multiplets [(dim, q_mid, t, r_B)] of the single unbroken SU(2) (gauginos
    dropped). q_mid = q - (2 T3 / 2) * root charge, common to all components. The untwisted
    adjoints only appear through their charged components in `sectors`; their neutral Cartan
    component is added. Untwisted moduli neutral under U(1)^6 are not included."""
    from strings4d.z6ii_spectrum import decompose

    assert len(su2) == 1
    x = su2[0][1]
    lh = left_handed_with_r(sectors)
    roots = {tuple(q) for (q, r), n in sectors[0].items()
             if all(y == HALF for y in r) and (sp.Matrix([q]) * x)[0] == 2}
    assert len(roots) == 1
    rq = sp.Matrix([list(roots.pop())])
    groups: dict = {}
    for (q, t, rb), n in lh.items():
        w = int((sp.Matrix([q]) * x)[0])
        key = (tuple(sp.Matrix([q]) - sp.Rational(w, 2) * rq), t, rb)
        groups.setdefault(key, Counter())[(w,)] += n
    out = []
    for key, wts in groups.items():
        if key[1] == 0 and wts[(2,)] and not wts[(0,)]:
            wts[(0,)] += wts[(2,)]
        for dims, n in decompose(wts).items():
            assert n > 0
            out += [(dims[0], *key)] * n
    return out


def light_spectrum(mults: list[tuple], direction: dict, choice: dict, u1: sp.Matrix,
                   seed: int = 1) -> Counter:
    """Massless multiplets {(dim, Q = q.u1): n} along a vacuum: one multiplet per vev field is
    removed (eaten or flat), and W mass terms A B prod phi_v^{n_v} (sum n_v >= 1) are allowed by
    gauge, Z6 and rule B (rule A is not used: conservative). Masses are generic (random
    coefficients, antisymmetric for doublets). Allowed couplings with vanishing coefficients
    could only add massless states, so this is the minimal light spectrum."""
    vs = list(direction)
    pool = list(mults)
    for v in vs:
        pool.remove((1, tuple(v), *choice[v]))
    n = len(pool)
    rng = np.random.default_rng(seed)
    mass = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            a, b = pool[i], pool[j]
            if a[0] != b[0] or (i == j and a[0] == 2):
                continue
            sol = _exact_solve(vs, [-(p + q) for p, q in zip(a[1], b[1], strict=True)])
            if sol is None or not all(s.is_integer and s >= 0 for s in sol) or sum(sol) < 1:
                continue
            ns = [int(s) for s in sol]
            if (a[2] + b[2] + sum(c * choice[v][0] for c, v in zip(ns, vs, strict=True))) % 6:
                continue
            fields = [(1, a[2], a[3]), (1, b[2], b[3])] + [
                (c, *choice[v]) for c, v in zip(ns, vs, strict=True)]
            ts = [f[1] for f in fields if f[0]]
            if all(t in RULE_B_SECTORS for t in ts) and not r_rule_allows(fields):
                continue
            val = rng.normal()
            mass[i, j], mass[j, i] = val, (-val if a[0] == 2 else val)
    charge = [(sp.Matrix([p[1]]) * u1)[0] for p in pool]
    light: Counter = Counter()
    for d in (1, 2, 3):
        for y in sorted({charge[i] for i in range(n) if pool[i][0] == d}, key=float):
            iy = [i for i in range(n) if pool[i][0] == d and charge[i] == y]
            iz = [i for i in range(n) if pool[i][0] == d and charge[i] == -y]
            rk = np.linalg.matrix_rank(mass[np.ix_(iy, iz)], tol=1e-8) if iz else 0
            if len(iy) - rk:
                light[d, y] = len(iy) - rk
    return light
