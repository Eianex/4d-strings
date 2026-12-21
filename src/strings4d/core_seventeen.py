"""R375-: 6A x Z6-I at its D4 points in lattice + shift form: twisted-sector weights, anomalies,
chirality.

Author: opus-5.5-high (2026-12-16). Note: notes/core-17.md. Only the primes 2 and 3.

At the D4 points A and B of 6A x Z6-I (core_sixteen.B6_D4_POINTS) the left lattice Gamma_L has
roots and the twist sigma (the standard lift of g) acts on the left current algebra g_L. The 4D
gauge algebra is the fixed subalgebra g0 = g_L^sigma (rank 8 at A, 12 at B), larger in rank than
the fixed Cartan B1 (rank 6). To read the g0 weights of the twisted sectors we change frame:

1. h0 = a Cartan subalgebra of g0 containing B1; H' = the centralizer of h0 in g_L is a Cartan
   subalgebra of g_L, stable under sigma.
2. iota: H' -> H_L (the lattice Cartan), the identity on B1 and on the centre of g_L, matching
   the H'-roots with the lattice roots (B1 components and inner products). It is the restriction
   of an inner automorphism Ad(h)^-1 of g_L (h in the centralizer of B1), up to Weyl elements.
3. sigma' = h^-1 sigma h preserves H_L: sigma' = Phi-hat e(b . p), with Phi an isometry of Gamma
   (Phi = iota sigma iota^-1 on the left, g on the right planes), Phi-hat its standard lift and b
   a shift in the Phi-fixed space H^Phi = iota(h0). The orbifolds by sigma and sigma' are the
   same theory (h is a symmetry of the full Narain theory: the zero modes of the left currents).
4. b is read from the eigenvalues of sigma^m on the root spaces (m = orbit length), which are
   frame independent: e(m b . alpha) = lambda / (lift sign).

In the new frame a twisted state with momentum p has h0 weight pi(p) (projection on H^Phi).

Conventions as core_twelve: lattice vectors are rows, g acts by x -> x g.
"""

from __future__ import annotations

import itertools
import math
from collections import Counter
from fractions import Fraction
from functools import cache

import numpy as np
import sympy as sp

from strings4d import core_sixteen as c16

F = Fraction
KEY = (2, 2, 2, 2)
TOL = 1e-7


def _ad(vec: np.ndarray, ads) -> np.ndarray:
    return np.tensordot(vec, ads, axes=(0, 0))


def _null(m: np.ndarray, tol: float = 1e-8) -> np.ndarray:
    u, s, vh = np.linalg.svd(m)
    r = int(np.sum(s > tol * max(1.0, s[0])))
    return vh[r:].conj().T


@cache
def b1_in_gl(point: str, key: tuple = KEY) -> dict:
    """The B1 atom basis e_i as (Gamma rows, Cartan coordinates of g_L in the kl basis)."""
    mod = c16.instance(point)
    mb = mod.model_basis(key)
    n1 = mb["sizes"]["B1"]
    n = mb["basis"].shape[0]
    rows = []
    for i in range(n1):
        x = [0] * n
        x[i] = 1
        rows.append(x)
    e_gamma = sp.Matrix(rows) * mb["basis"].inv()  # B1 atom vectors, Gamma coordinates
    kl = mod.gepner_roots(key)["basis"]
    # e = c kl  (c rational)
    c = (e_gamma * kl.T) * (kl * kl.T).inv()
    assert c * kl == e_gamma
    return {"gamma": e_gamma, "cartan": np.array(c.tolist(), dtype=float)}


@cache
def lattice_components(point: str, key: tuple = KEY) -> list[int]:
    """Simple component index of every lattice root of Gamma_L (order of gepner_roots)."""
    mod = c16.instance(point)
    gm = np.array(mod.model_basis(key)["gram"].tolist(), dtype=np.int64)
    ra = np.array(mod.gepner_roots(key)["roots"], dtype=np.int64)
    ip = ra @ gm @ ra.T
    comp = [-1] * len(ra)
    c = 0
    for i in range(len(ra)):
        if comp[i] >= 0:
            continue
        stack = [i]
        comp[i] = c
        while stack:
            a = stack.pop()
            for j in np.nonzero(ip[a])[0]:
                if comp[j] < 0:
                    comp[j] = c
                    stack.append(int(j))
        c += 1
    return comp


@cache
def frame_data(point: str, key: tuple = KEY, seed: int = 5) -> dict:
    """Steps 1-2: h0 containing B1, the Cartan H' = C(h0), its roots and root vectors, and the
    sigma action. All numerical (exact algebra, tolerance TOL)."""
    mod = c16.instance(point)
    ca = mod.current_algebra(key)
    fs = mod.fixed_subalgebra(key)
    ads = np.array(fs["ads"])
    n, nh = ca["n"], ca["nh"]
    sig = ca["sigma"]
    q = fs["basis"]  # g0 (orthonormal columns)
    rng = np.random.default_rng(seed)
    b1 = b1_in_gl(point, key)["cartan"]  # rows: e_i in Cartan coordinates
    b1v = np.zeros((n, b1.shape[0]), dtype=complex)
    b1v[:nh, :] = b1.T
    # centralizer of B1 inside g0
    xb = b1v @ rng.normal(size=b1v.shape[1])
    m0 = np.linalg.lstsq(q, _ad(xb, ads) @ q, rcond=None)[0]
    cb = q @ _null(m0)
    # Cartan of that centralizer: centralizer of a generic element (B1 is central there)
    y = cb @ (rng.normal(size=cb.shape[1]) + 1j * rng.normal(size=cb.shape[1]))
    m1 = np.linalg.lstsq(cb, _ad(y, ads) @ cb, rcond=None)[0]
    h0 = cb @ _null(m1)
    h0, _ = np.linalg.qr(h0)
    r0 = h0.shape[1]
    # H' = centralizer of h0 in g_L
    x = h0 @ (rng.normal(size=r0) + 1j * rng.normal(size=r0))
    hp = _null(_ad(x, ads))
    assert hp.shape[1] == nh, hp.shape
    hp, _ = np.linalg.qr(hp)
    # roots of H': eigenvectors of ad(generic element of H')
    z = hp @ (rng.normal(size=nh) + 1j * rng.normal(size=nh))
    w, vecs = np.linalg.eig(_ad(z, ads))
    keep = np.abs(w) > 1e-6
    rv = vecs[:, keep]
    adh = [_ad(hp[:, i], ads) for i in range(nh)]
    alph = np.array([[np.vdot(rv[:, j], a @ rv[:, j]) / np.vdot(rv[:, j], rv[:, j])
                      for a in adh] for j in range(rv.shape[1])])
    nr = len(alph)
    neg = []
    for j in range(nr):
        d = np.linalg.norm(alph + alph[j], axis=1)
        neg.append(int(np.argmin(d)))
        assert d[neg[-1]] < 1e-6
    # coroots t_a = [E_a, E_-a] normalised by alpha(t) = 2, in hp coordinates
    cor = []
    for j in range(nr):
        t = _ad(rv[:, j], ads) @ rv[:, neg[j]]
        tc = np.linalg.lstsq(hp, t, rcond=None)[0]
        assert np.linalg.norm(hp @ tc - t) < 1e-6
        val = alph[j] @ tc
        cor.append(tc * 2 / val)
    cor = np.array(cor)
    pair = np.real_if_close(alph @ cor.T)  # <alpha_i, alpha_j^vee>
    pint = np.rint(pair.real).astype(int)
    assert np.abs(pair - pint).max() < 1e-6
    # B1 components alpha'(e_i): e_i in hp coordinates
    b1h = np.linalg.lstsq(hp, b1v, rcond=None)[0]
    assert np.linalg.norm(hp @ b1h - b1v) < 1e-6
    b1c = (alph @ b1h).real
    # sigma on root vectors: sigma E_j = c E_{perm j}
    perm, coef = [], []
    for j in range(nr):
        s = sig @ rv[:, j]
        ov = np.abs(rv.conj().T @ s) / np.linalg.norm(rv, axis=0)
        k = int(np.argmax(ov))
        cval = np.vdot(rv[:, k], s) / np.vdot(rv[:, k], rv[:, k])
        assert np.linalg.norm(s - cval * rv[:, k]) < 1e-6
        perm.append(k)
        coef.append(cval)
    # simple ideal of g_L containing each root vector (lattice root components)
    comp = lattice_components(point, key)
    ideal = []
    for j in range(nr):
        sup = np.abs(rv[nh:, j]) > 1e-6
        cs = {comp[i] for i in np.nonzero(sup)[0]}
        assert len(cs) == 1
        ideal.append(cs.pop())
    # sigma on H' (hp coordinates)
    sh = np.linalg.lstsq(hp, sig @ hp, rcond=None)[0]
    assert np.linalg.norm(hp @ sh - sig @ hp) < 1e-6
    return {"h0": h0, "r0": r0, "hp": hp, "rv": rv, "alpha": alph, "neg": neg, "coroot": cor,
            "pair": pint, "b1": b1c, "perm": perm, "coef": np.array(coef), "sigma_h": sh,
            "b1h": b1h, "ideal": ideal}


def _simple_roots(pair: np.ndarray, seed: int = 3) -> list[int]:
    """Indices of simple roots for a generic positivity (pair = Cartan integers)."""
    rng = np.random.default_rng(seed)
    f = pair @ rng.normal(size=pair.shape[0])
    pos = [i for i in range(len(f)) if f[i] > 0]
    posset = set(pos)
    # alpha positive and not a sum of two positive roots
    vec = {i: tuple(pair[i]) for i in pos}
    sums = set()
    for i, j in itertools.combinations(pos, 2):
        sums.add(tuple(a + b for a, b in zip(vec[i], vec[j], strict=True)))
    simple = [i for i in pos if vec[i] not in sums]
    assert all(i in posset for i in simple)
    return simple


@cache
def lattice_roots(point: str, key: tuple = KEY) -> dict:
    """Lattice roots of Gamma_L (Gamma coordinates), their B1 components and Gram."""
    mod = c16.instance(point)
    gm = mod.model_basis(key)["gram"]
    roots = mod.gepner_roots(key)["roots"]
    ra = np.array(roots, dtype=np.int64)
    gmi = np.array(gm.tolist(), dtype=np.int64)
    eg = np.array(b1_in_gl(point, key)["gamma"].tolist(), dtype=object)
    b1c = np.array((sp.Matrix(roots) * gm * sp.Matrix(eg.tolist()).T).tolist(), dtype=object)
    return {"roots": roots, "array": ra, "gram": gmi, "b1": b1c,
            "ip": ra @ gmi @ ra.T}


@cache
def iota_match(point: str, key: tuple = KEY) -> dict:
    """Step 2: a bijection H'-roots -> lattice roots preserving B1 components and Cartan
    integers, generated from a matching of simple roots (backtracking), checked on all roots."""
    fd = frame_data(point, key)
    lr = lattice_roots(point, key)
    pair, b1 = fd["pair"], fd["b1"]
    simple = _simple_roots(pair)
    # order simple roots by BFS along the Dynkin diagram
    order, seen = [], set()
    for s0 in simple:
        if s0 in seen:
            continue
        stack = [s0]
        seen.add(s0)
        while stack:
            a = stack.pop(0)
            order.append(a)
            for b in simple:
                if b not in seen and pair[a, b] != 0:
                    seen.add(b)
                    stack.append(b)
    lb1 = np.array([[float(x) for x in row] for row in lr["b1"]])
    ip = lr["ip"]
    lcomp = lattice_components(point, key)
    cands = [[j for j in range(len(lr["roots"])) if np.allclose(lb1[j], b1[i], atol=1e-6)
              and lcomp[j] == fd["ideal"][i]] for i in order]
    sol = []

    def full_map(assign):
        # express every H'-root in the simple roots (integer coefficients via Cartan integers)
        cm = pair[np.ix_(order, order)]
        coeffs = np.linalg.solve(cm.T.astype(float), pair[:, order].T.astype(float)).T
        ci = np.rint(coeffs).astype(int)
        assert np.abs(coeffs - ci).max() < 1e-6
        imgs = ci @ lr["array"][assign]
        idx = {tuple(r): i for i, r in enumerate(lr["roots"])}
        out = []
        for v in imgs:
            t = tuple(int(x) for x in v)
            if t not in idx:
                return None
            out.append(idx[t])
        return out

    def rec(i, assign):
        if i == len(order):
            m = full_map(assign)
            if m is not None and len(set(m)) == len(m):
                sol.append((list(assign), m))
                return True
            return False
        for j in cands[i]:
            if j in assign:
                continue
            if all(ip[j, assign[t]] == pair[order[i], order[t]] for t in range(i)):
                assign.append(j)
                if rec(i + 1, assign):
                    return True
                assign.pop()
        return False

    rec(0, [])
    assert sol, "no matching"
    assign, m = sol[0]
    return {"simple": order, "assign": assign, "map": m}


@cache
def shift_frame(point: str, key: tuple = KEY, flip: int = 0) -> dict:
    """Step 3: Phi (Gamma rows, x -> x Phi) = iota sigma iota^-1 on Gamma_L, g on the right
    planes; checks that Phi is an integral isometry of Gamma of order 6 and that the H'-root
    permutation of sigma is Phi on the matched lattice roots."""
    mod = c16.instance(point)
    mb = mod.model_basis(key)
    gm, g = mb["gram"], mb["g"]
    fd = frame_data(point, key)
    im = iota_match(point, key)
    lr = lattice_roots(point, key)
    gr = mod.gepner_roots(key)
    kl = gr["basis"]
    klf = np.array(kl.tolist(), dtype=float)
    nh = kl.shape[0]
    hp = fd["hp"]
    # centre of g_L in H' (hp coordinates) and in kl coordinates
    zc = _null(fd["alpha"])
    zv = (hp @ zc)[:nh]
    assert np.linalg.norm((hp @ zc)[nh:]) < 1e-6
    src = np.hstack([fd["coroot"][im["simple"]].T, zc])
    rootc = np.linalg.lstsq(klf.T, lr["array"].T.astype(float), rcond=None)[0]  # kl coords
    dst = np.hstack([rootc[:, im["assign"]], zv])
    jm0 = dst @ np.linalg.inv(src)  # hp coordinates -> kl coordinates
    pr = mod.gepner_planes(key)
    p = sp.Matrix.vstack(kl, pr)
    pinv = p.inv()
    # outer (diagram) ambiguity of iota: try delta = -1 on the span of each simple factor with
    # a diagram automorphism (-w0 is the diagram flip of A_n, n >= 2, and E6)
    glf = np.array(gr["gram"].tolist(), dtype=float)
    lcomp = lattice_components(point, key)
    flips = []
    for cidx in sorted(set(lcomp)):
        cols = rootc[:, [i for i, x in enumerate(lcomp) if x == cidx]]
        u, sv, _ = np.linalg.svd(cols)
        basis = u[:, :int(np.sum(sv > 1e-8))]
        if basis.shape[1] >= 2:
            proj = basis @ np.linalg.inv(basis.T @ glf @ basis) @ basis.T @ glf
            flips.append((cidx, np.eye(nh) - 2 * proj))
    found = []
    for choice in itertools.product([0, 1], repeat=len(flips)):
        dl = np.eye(nh)
        for bit, (_, dm) in zip(choice, flips, strict=True):
            if bit:
                dl = dm @ dl
        jm = dl @ jm0
        phil = jm @ fd["sigma_h"] @ np.linalg.inv(jm)
        mrow = phil.T
        if np.abs(mrow.imag).max() > 1e-6:
            continue
        mq = sp.Matrix(np.rint(mrow.real * 3600).astype(int).tolist()) / 3600
        if np.abs(np.array(mq.tolist(), dtype=float) - mrow.real).max() > 1e-6:
            continue
        phi = pinv * sp.Matrix.vstack(mq * kl, pr * g)
        if all(x.is_integer for x in phi):
            found.append((choice, jm, phi))
    assert found, "Phi not integral for any diagram choice"
    choice, jm, phi = found[flip]
    assert phi * gm * phi.T == gm
    assert phi**6 == sp.eye(phi.shape[0]) and phi**3 != sp.eye(phi.shape[0])
    ra = lr["array"]
    phin = np.array(phi.tolist(), dtype=np.int64)
    idx = {tuple(r): i for i, r in enumerate(lr["roots"])}
    flipped = {f[0] for bit, f in zip(choice, flips, strict=True) if bit}
    neg = {i: idx[tuple(-x for x in r)] for i, r in enumerate(lr["roots"])}
    m = [neg[i] if lcomp[i] in flipped else i for i in im["map"]]
    for j, k in enumerate(fd["perm"]):
        assert idx[tuple(int(x) for x in ra[m[j]] @ phin)] == m[k]
    return {"phi": phi, "jm": jm, "kl": kl, "planes": pr, "flips": [f[0] for f in flips],
            "choices": [f[0] for f in found], "choice": choice, "map": m}


@cache
def fixed_lattice(point: str, key: tuple = KEY) -> dict:
    """I_1 = Gamma^Phi (basis rows), its Gram and the projector on H^Phi (Gamma coordinates)."""
    from strings4d.lattice_lift import integer_kernel

    mod = c16.instance(point)
    gm = mod.model_basis(key)["gram"]
    phi = shift_frame(point, key)["phi"]
    n = phi.shape[0]
    i1 = integer_kernel(phi - sp.eye(n))
    gi = i1 * gm * i1.T
    return {"basis": i1, "gram": gi, "det": int(gi.det()), "rank": i1.shape[0]}


def _proj_fixed(point: str, v: sp.Matrix, key: tuple = KEY) -> sp.Matrix:
    """Coordinates c (rational) of pi(v) in the dual basis of I_1: pi(v) = c . dual, c = v.f_i."""
    mod = c16.instance(point)
    gm = mod.model_basis(key)["gram"]
    return v * gm * fixed_lattice(point, key)["basis"].T


@cache
def shift_vector(point: str, key: tuple = KEY, flip: int = 0, den: int = 6) -> dict:
    """Step 4: the character chi(f) = e(b . f) of the shift on I_1, from the root-orbit
    eigenvalues e(b . s_alpha) = lambda / (lift sign), s_alpha the Phi-orbit sum of the root.
    Returns the solutions beta (b . f_i in (1/den)Z mod 1) of the linear system mod 1."""
    from strings4d.lattice_lift import StandardLift

    mod = c16.instance(point)
    gm = mod.model_basis(key)["gram"]
    fd = frame_data(point, key)
    sf = shift_frame(point, key, flip)
    phi = sf["phi"]
    lift = StandardLift(phi, gm)
    lr = lattice_roots(point, key)
    m = sf["map"]
    fl = fixed_lattice(point, key)
    f = fl["basis"]
    phin = np.array(phi.tolist(), dtype=np.int64)
    rows, rhs = [], []
    for j in range(len(m)):
        orbit = [j]
        while fd["perm"][orbit[-1]] != j:
            orbit.append(fd["perm"][orbit[-1]])
        lam = np.prod(fd["coef"][orbit])
        a = lr["array"][m[j]]
        sgn = lift.power_sign(a, len(orbit))
        val = lam * (-1) ** sgn
        ph = (np.angle(val) / (2 * np.pi)) % 1
        r = round(ph * den) % den
        assert abs(val - np.exp(2j * np.pi * r / den)) < 1e-6, (val, ph)
        s = np.zeros_like(a)
        w = a.copy()
        for _ in orbit:
            s = s + w
            w = w @ phin
        # s = n . f (integer n)
        nvec = sp.Matrix([s.tolist()]) * f.T * (f * f.T).inv()
        assert all(x.is_integer for x in nvec)
        rows.append([int(x) for x in nvec])
        rhs.append(r)
    sols = _solve_mod(rows, rhs, den)
    return {"den": den, "solutions": sols, "n_eq": len(rows)}


def _solve_mod_p(rows: list[list[int]], rhs: list[int], p: int) -> tuple[list, list] | None:
    """Affine solution set of rows . x = rhs over F_p: (particular solution, kernel basis)."""
    m = [[x % p for x in row] + [v % p] for row, v in zip(rows, rhs, strict=True)]
    r = len(rows[0])
    piv, row = [], 0
    for col in range(r):
        hit = next((i for i in range(row, len(m)) if m[i][col]), None)
        if hit is None:
            continue
        m[row], m[hit] = m[hit], m[row]
        inv = pow(m[row][col], -1, p)
        m[row] = [x * inv % p for x in m[row]]
        for i in range(len(m)):
            if i != row and m[i][col]:
                f = m[i][col]
                m[i] = [(a - f * b) % p for a, b in zip(m[i], m[row], strict=True)]
        piv.append(col)
        row += 1
    if any(m[i][r] for i in range(row, len(m))):
        return None
    part = [0] * r
    for i, col in enumerate(piv):
        part[col] = m[i][r]
    free = [c for c in range(r) if c not in piv]
    ker = []
    for fcol in free:
        v = [0] * r
        v[fcol] = 1
        for i, col in enumerate(piv):
            v[col] = (-m[i][fcol]) % p
        ker.append(v)
    return part, ker


def _solve_mod(rows: list[list[int]], rhs: list[int], den: int) -> list[tuple[int, ...]]:
    """All x in (Z/den)^r with rows . x = rhs mod den, den = 6 (CRT over F_2 and F_3)."""
    assert den == 6
    r = len(rows[0])
    per = {}
    for p in (2, 3):
        res = _solve_mod_p(rows, [v * (den // p) // (den // p) for v in rhs], p)
        if res is None:
            return []
        part, ker = res
        sols = []
        for cs in itertools.product(range(p), repeat=len(ker)):
            sols.append(tuple((part[i] + sum(c * k[i] for c, k in zip(cs, ker, strict=True))) % p
                              for i in range(r)))
        per[p] = sols
    out = []
    for x2 in per[2]:
        for x3 in per[3]:
            out.append(tuple((3 * a + 4 * b) % 6 for a, b in zip(x2, x3, strict=True)))
    return out


# ------------------------------------------------------------ the shift and the new frame


@cache
def frame(point: str, key: tuple = KEY, which: tuple = (0, 0)) -> dict:
    """The new frame: Phi, I_1 (basis f, Gram), beta = (b . f_i) in (1/6)Z mod 1 (solution
    `which` of shift_vector), the left eigenphases of Phi on H_L, and the images in the new
    frame of the B1 basis vectors (old U(1)^6 charge operators)."""
    mod = c16.instance(point)
    mb = mod.model_basis(key)
    gm = mb["gram"]
    sf = shift_frame(point, key, which[0])
    fl = fixed_lattice(point, key)
    sv = shift_vector(point, key, which[0])
    beta = tuple(F(x, 6) for x in sv["solutions"][which[1]])
    kl = sf["kl"]
    phi = sf["phi"]
    # eigenphases of Phi on the left space H_L (kl rows span it)
    ml = (kl * phi) * kl.T * (kl * kl.T).inv()  # kl Phi = ml kl
    ev = np.linalg.eigvals(np.array(ml.tolist(), dtype=float))
    ts = sorted(_phase12(x) for x in ev)
    fd = frame_data(point, key)
    eb = []
    for i in range(fd["b1h"].shape[1]):
        cvec = sf["jm"] @ fd["b1h"][:, i]
        assert np.abs(cvec.imag).max() < 1e-6
        cq = sp.Matrix([[sp.Rational(round(x * 3600), 3600) for x in cvec.real]])
        eb.append(cq * kl)
    return {"phi": phi, "gram": gm, "f": fl["basis"], "fgram": fl["gram"], "beta": beta,
            "left_phases": ts, "r0": fl["rank"], "b1": sp.Matrix.vstack(*eb),
            "n_shift": len(sv["solutions"])}


def _phase12(x: complex) -> F:
    """t in (1/12)Z, 0 <= t < 1, with e(t) = x (checked)."""
    t = F(round(float(np.angle(x) / (2 * np.pi)) * 12) % 12, 12)
    assert abs(np.exp(2j * np.pi * float(t)) - x) < 1e-6, x
    return t


def left_bosons(fr: dict) -> tuple[int, list[F]]:
    """(number of untwisted real left bosons incl. the light cone, complex twisted bosons as
    phases th in (0, 1/2]) for the left eigenphases of Phi."""
    ts = Counter(fr["left_phases"])
    n1 = ts.pop(F(0), 0)
    out = []
    for t in sorted(ts):
        if t < F(1, 2):
            assert ts[t] == ts[1 - t]
            out += [t] * ts[t]
    half = ts.get(F(1, 2), 0)
    assert half % 2 == 0, "odd number of -1 eigenvalues"
    out += [F(1, 2)] * (half // 2)
    return 2 + n1, out


def vacuum_left(fr: dict, k: int) -> F:
    """Left vacuum energy of the Phi^k twisted sector (24 left bosons, light cone included)."""
    e0 = F(-2, 24)
    for t in fr["left_phases"]:
        s = (k * t) % 1
        e0 += F(-1, 24) + s * (1 - s) / 4
    return e0


def degeneracy(fr: dict, k: int) -> int:
    """NSV degeneracy sqrt(det'(1 - Phi^k) / det I_k) (core_nine.model_checks)."""
    from strings4d.lattice_lift import integer_kernel

    x = sp.Symbol("x")
    phi, gm = fr["phi"], fr["gram"]
    n = phi.shape[0]
    pk = phi**k
    ker = integer_kernel(pk - sp.eye(n))
    det_i = abs(int((ker * gm * ker.T).det())) if ker.shape[0] else 1
    p = sp.Poly(pk.charpoly(x).as_expr(), x)
    while p.eval(1) == 0:
        p = sp.Poly(sp.quo(p.as_expr(), x - 1), x)
    d2 = F(abs(int(p.eval(1))), det_i)
    r = math.isqrt(d2.numerator)
    assert d2.denominator == 1 and r * r == d2.numerator
    return r


def _beta_of(fr: dict, s) -> F:
    """b . s for s in I_1 (Gamma row coordinates)."""
    f = fr["f"]
    nvec = sp.Matrix([list(s)]) * f.T * (f * f.T).inv()
    assert all(x.is_integer for x in nvec)
    return sum((int(a) * b for a, b in zip(nvec, fr["beta"], strict=True)), F(0)) % 1


@cache
def sector_momenta(point: str, k: int, key: tuple = KEY, which: tuple = (0, 0)) -> list[tuple]:
    """Massless-candidate momenta of the theta^k sector in the new frame: P in I_k* + w_k with
    P_R = 0 and P^2/2 <= -E_0(k); e(w_k . a) = chi_k(a) e(b . (a + Phi a + ... + Phi^{k-1} a))
    for a in I_k (chi_k the power character of the standard lift). Returned as (P in Gamma
    coordinates as a tuple of Fractions, P^2/2, Phi-fixed?)."""
    from strings4d.lattice_lift import StandardLift, integer_kernel
    from strings4d.leech import short_vectors_exact

    fr = frame(point, key, which)
    phi, gm = fr["phi"], fr["gram"]
    n = phi.shape[0]
    pk = phi**k
    ik = integer_kernel(pk - sp.eye(n))
    gi = ik * gm * ik.T
    lift = StandardLift(phi, gm)
    phin = np.array(phi.tolist(), dtype=np.int64)
    theta = []
    for row in ik.tolist():
        a = np.array([int(x) for x in row], dtype=np.int64)
        s = np.zeros_like(a)
        w = a.copy()
        for _ in range(k):
            s = s + w
            w = w @ phin
        theta.append((F(lift.power_sign(a, k), 2) + _beta_of(fr, s.tolist())) % 1)
    gin = gi.inv()
    dual = gin * ik  # dual basis rows
    wk = sp.Matrix([[sp.Rational(t.numerator, t.denominator) for t in theta]]) * dual
    # majorant on I_k*: left part minus right part; right projector from the planes
    planes = shift_frame(point, key, which[0])["planes"]
    gp = planes * gm * planes.T
    mj = gm - 2 * gm * planes.T * gp.inv() * planes * gm  # majorant x_L^2 - x_R^2
    cmaj = dual * mj * dual.T
    cen = -(wk * mj * dual.T) * cmaj.inv()  # center in dual coordinates (P = c dual + wk)
    const = (wk * mj * wk.T)[0] - (cen * cmaj * cen.T)[0]
    e0 = vacuum_left(fr, k)
    bound = -2 * e0 - const
    out = []
    if bound < 0:
        return out
    for v in short_vectors_exact([[F(str(x)) for x in row] for row in cmaj.tolist()], bound,
                                 center=[F(str(x)) for x in cen]):
        p = sp.Matrix([list(v)]) * dual + wk
        if any(x != 0 for x in p * gm * planes.T):
            continue
        h = (p * gm * p.T)[0] / 2
        if h > -e0:
            continue
        pt = tuple(F(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in p)
        fixed = p * phi == p
        out.append((pt, F(int(sp.Rational(h).p), int(sp.Rational(h).q)), bool(fixed)))
    return out


def left_fock_new(fr: dict, k: int) -> dict:
    """Left Fock space of the theta^k sector in the new frame, by level (<= 1)."""
    from strings4d.core_twelve import fock_counts

    modes = [F(1), F(1)]  # light cone
    for t in fr["left_phases"]:
        s = (k * t) % 1
        modes.append(s if s else F(1))
    return fock_counts(modes, F(1))


@cache
def n0_new(point: str, k: int, key: tuple = KEY, which: tuple = (0, 0)) -> dict:
    """Signed direct count of the massless states of the theta^k sector by (P, r), as
    core_twelve.n0: D_k x left Fock x right states; R states count -1."""
    fr = frame(point, key, which)
    mod = c16.instance(point)
    d = degeneracy(fr, k)
    e0 = vacuum_left(fr, k)
    lf = left_fock_new(fr, k)
    rs = mod.right_states(k)
    out = {}
    for p, h, _ in sector_momenta(point, k, key, which):
        nl = lf.get(-e0 - h, 0)
        if not nl:
            continue
        for r, nr in rs.items():
            sgn = -1 if r[0].denominator == 2 else 1
            out[(p, r)] = sgn * d * nl * nr
    return out


# ---------------------------------------------- finite quadratic module with FFT Weil action


class FQM:
    """The discriminant form M*/M of an even lattice M (basis rows `basis` in Gamma coordinates,
    Gram `gram` integer), in Smith coordinates, with the S and T actions of the Weil
    representation (conventions of core_twelve.disc_factor: S_xy = e(-x.y)/sqrt(n), T_x =
    e(x^2/2)), S applied by an FFT."""

    def __init__(self, basis: sp.Matrix, gm: sp.Matrix):
        from sympy.matrices.normalforms import smith_normal_decomp

        self.basis, self.gm = basis, gm
        g = basis * gm * basis.T
        dmat, _, v = smith_normal_decomp(g)
        ds = [int(dmat[i, i]) for i in range(g.shape[0])]
        keep = [i for i, x in enumerate(ds) if abs(x) != 1]
        self.v = v
        self.keep = keep
        self.d = [abs(ds[i]) for i in keep]
        self.n = int(np.prod(self.d)) if self.d else 1
        vinv = v.inv()
        bm = vinv * g.inv() * vinv.T
        bm = bm.extract(keep, keep)
        # only x.y mod 1 and x^2 mod 2 matter: reduce off-diagonal entries mod 1, diagonal mod 2
        bm = sp.Matrix(bm.shape[0], bm.shape[1],
                       lambda i, j: bm[i, j] % 2 if i == j else bm[i, j] % 1)
        self.bm = bm
        s = len(keep)
        lmat = np.zeros((s, s), dtype=np.int64)
        for i in range(s):
            for j in range(s):
                x = bm[i, j] * self.d[j]
                assert x.is_integer
                lmat[i, j] = int(x) % self.d[j]
        grid = np.indices(self.d).reshape(s, -1).T  # all x, C order
        lx = (grid @ lmat) % np.array(self.d)
        self.perm = np.ravel_multi_index(lx.T, self.d)
        assert len(set(self.perm.tolist())) == self.n
        den = 1
        for x in bm:
            den = math.lcm(den, sp.Rational(x).q)
        bi = np.array([[int(x * den) for x in row] for row in bm.tolist()], dtype=np.int64)
        mod2 = 2 * den  # x^2 = (x bi x) / den, defined mod 2: keep x bi x mod 2 den
        qn = np.zeros(self.n, dtype=np.int64)
        for i in range(s):
            for j in range(s):
                qn = (qn + (grid[:, i] * grid[:, j] % mod2) * (bi[i, j] % mod2)) % mod2
        self.tphase = np.exp(2j * np.pi * qn / mod2)  # e(x^2 / 2)

    def index(self, p: sp.Matrix) -> int:
        """Flat index of the class of p in M* (Gamma coordinates, rational)."""
        c = p * self.gm * self.basis.T
        assert all(x.is_integer for x in c), "not in M*"
        cv = c * self.v
        x = [int(cv[i]) % d for i, d in zip(self.keep, self.d, strict=True)]
        return int(np.ravel_multi_index(x, self.d)) if self.d else 0

    def S(self, a: np.ndarray) -> np.ndarray:
        at = np.zeros(self.n, dtype=complex)
        at[self.perm] = a
        return np.fft.fftn(at.reshape(self.d)).reshape(-1) / math.sqrt(self.n)

    def T(self, a: np.ndarray, inverse: bool = False) -> np.ndarray:
        return a * (self.tphase.conj() if inverse else self.tphase)


# ---------------------------------------------------------- weight-resolved traces Z(k, l)


@cache
def trace_module(point: str, key: tuple = KEY, which: tuple = (0, 0)):
    """A private copy of core_twelve with the new-frame oscillator data (left eigenphases of
    Phi, NLF = 2 + rank I_1) and the Z6-I right data; its S/T act on everything but the lattice,
    which `words_trace` transforms with an FQM."""
    mod = c16._fresh_core_twelve()
    inst = c16.instance(point)
    fr = frame(point, key, which)
    nlf, lb = left_bosons(fr)
    mod.TWIST, mod.V, mod.RIGHT_BOSONS = inst.TWIST, inst.V, list(inst.RIGHT_BOSONS)
    mod.LEFT_BOSONS, mod.NLF = lb, nlf
    return mod


@cache
def shift_sublattice(point: str, key: tuple = KEY, which: tuple = (0, 0)) -> dict:
    """M = ker(chi_b) in I_1 (b integral on M), its FQM, and coset representatives of I_1/M
    with their b-phases."""
    from strings4d.lattice_lift import integer_kernel

    fr = frame(point, key, which)
    f, beta = fr["f"], fr["beta"]
    r = f.shape[0]
    col = sp.Matrix([int(6 * x) for x in beta] + [-6])
    ker = integer_kernel(col)  # rows (n, t): n . 6 beta = 6 t
    gens = ker[:, :r]
    from strings4d.leech import _int_row_reduce

    h, _, rank = _int_row_reduce(np.array([[int(x) for x in row] for row in gens.tolist()],
                                          dtype=object))
    mbasis = sp.Matrix(h[:rank]) * f
    assert rank == r
    order = max(x.denominator for x in beta) if any(beta) else 1
    # a vector of I_1 with beta = 1/order
    rep = None
    for i in range(r):
        if beta[i] % 1 and (beta[i] * order) % order != 0:
            for t in range(1, order):
                if (t * beta[i] * order) % order == 1:
                    rep = t * f.row(i)
                    break
        if rep is not None:
            break
    if order > 1:
        assert rep is not None
        # make sure: beta(rep) == 1/order exactly
        assert _beta_of(fr, [int(x) for x in rep]) == F(1, order)
    reps = [(sp.zeros(1, f.shape[1]) if rep is None else t * rep, F(t, order))
            for t in range(order)]
    return {"basis": mbasis, "fqm": FQM(mbasis, fr["gram"]), "reps": reps, "order": order}


@cache
def words_trace(point: str, k: int, l: int, which_word: int = 0, key: tuple = KEY,  # noqa: E741
                which: tuple = (0, 0)) -> dict:
    """Z(k, l), gcd(k, l, 6) = 1, at the Phi-fixed massless momenta P of the theta^k sector, by
    (P, r): from Z(0, start) by a word in S and T (core_twelve.words)."""
    mod = trace_module(point, key, which)
    ss = shift_sublattice(point, key, which)
    fq = ss["fqm"]
    st, w = mod.words()[(k % 6, l % 6)][which_word]
    a = np.zeros(fq.n, dtype=complex)
    for p, bt in ss["reps"]:
        a[fq.index(p)] += np.exp(2j * np.pi * float(st * bt))
    z = mod.untwisted(st, ())
    for ch in w:
        if ch == "S":
            z = mod.S(z, ())
            a = fq.S(a)
        else:
            inv = ch == "t"
            z = mod.T(z, (), inverse=inv)
            a = fq.T(a, inverse=inv)
    assert (z.k % 6, z.l % 6) == (k % 6, l % 6)
    ls = mod.left_series(z)
    rc = mod.right_coefficients(z)
    out = {}
    fixed_p = [(p, h) for p, h, fx in sector_momenta(point, k, key, which) if fx]
    for p, h in fixed_p:
        lc = ls.coeff(-h)
        if abs(lc) < 1e-12:
            continue
        amp = z.const * lc * a[fq.index(sp.Matrix([list(p)]))]
        if abs(amp) < 1e-12:
            continue
        for r, v in rc.items():
            val = amp * v
            if abs(val) > 1e-9:
                out[(p, r)] = out.get((p, r), 0) + val
    return out


def _close(a: dict, b: dict, tol: float = 1e-7) -> bool:
    return all(abs(a.get(x, 0) - b.get(x, 0)) < tol for x in set(a) | set(b))


@cache
def invariant_new(point: str, k: int, key: tuple = KEY, which: tuple = (0, 0)) -> dict:
    """Signed number of theta-invariant massless states of the theta^k sector (k = 1..5) by
    (P, r): Phi-fixed P by (1/6) sum_l Z(k, l) (words for gcd(k, l, 6) = 1, N0 otherwise);
    non-fixed P: N0 / (Phi-orbit length), summed over the orbit at the common weight pi(P)
    (keyed by the orbit's first momentum)."""
    n0 = n0_new(point, k, key, which)
    mom = {p: fx for p, _, fx in sector_momenta(point, k, key, which)}
    fr = frame(point, key, which)
    phi = fr["phi"]
    ls = [l for l in range(6) if math.gcd(math.gcd(k, l), 6) == 1]  # noqa: E741
    z = {l: words_trace(point, k, l, 0, key, which) for l in ls}  # noqa: E741
    out: dict = {}
    fixed_n0 = {x: v for x, v in n0.items() if mom[x[0]]}
    for l in ls:  # noqa: E741
        if (l + k) % 6 in z:
            assert _close(z[l], z[(l + k) % 6]), ("T relation", k, l)
    full = {l: z.get(l, fixed_n0) for l in range(6)}  # noqa: E741
    for x in set().union(*full.values()):
        val = sum(full[j].get(x, 0) for j in range(6)) / 6
        assert abs(val.imag) < 1e-7 and abs(val.real - round(val.real)) < 1e-7, (k, x, val)
        if round(val.real):
            out[x] = round(val.real)
    # non-fixed momenta: orbits
    seen = set()
    for (p, r), v in n0.items():
        if mom[p] or (p, r) in seen:
            continue
        orb = [p]
        pm = sp.Matrix([list(p)])
        while True:
            pm = pm * phi
            t = tuple(F(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in pm)
            if t == p:
                break
            orb.append(t)
        for t in orb:
            seen.add((t, r))
            assert n0.get((t, r)) == v
        out[(p, r)] = out.get((p, r), 0) + v
    return out


# ----------------------------------------------------------------- weights and the spectrum


def weight(fr: dict, p) -> tuple:
    """h0 weight of a momentum: coordinates (pi(P) . f_i) = P . f_i on the basis f of I_1."""
    pm = sp.Matrix([list(p)])
    w = pm * fr["gram"] * fr["f"].T
    return tuple(F(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in w)


def b1_charges(fr: dict, p) -> tuple:
    """The old U(1)^6 charges q_a = P . e_a (e_a: the B1 atom basis carried to the new frame)."""
    pm = sp.Matrix([list(p)])
    w = pm * fr["gram"] * fr["b1"].T
    return tuple(F(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in w)


@cache
def g0_roots(point: str, key: tuple = KEY, which: tuple = (0, 0)) -> dict:
    """g0 = g_L^sigma' in the new frame: Cartan H^Phi, and one root pi(alpha) for every Phi-orbit
    of lattice roots whose orbit eigenvalue is 1. Also the untwisted chiral weights: an orbit of
    length m and eigenvalue lambda gives the sigma'-eigenvalues mu with mu^m = lambda, each once
    at the weight pi(alpha); Cartan directions give weight 0 with the eigenvalues of Phi."""
    fd = frame_data(point, key)
    sf = shift_frame(point, key, which[0])
    fr = frame(point, key, which)
    lr = lattice_roots(point, key)
    m = sf["map"]
    roots = Counter()
    eig = Counter()  # (weight, e6 eigenvalue index j: e(j/6)) -> multiplicity
    done = set()
    for j in range(len(m)):
        if j in done:
            continue
        orbit = [j]
        while fd["perm"][orbit[-1]] != j:
            orbit.append(fd["perm"][orbit[-1]])
        done |= set(orbit)
        lam = np.prod(fd["coef"][orbit])
        a = lr["array"][m[j]]
        wt = weight(fr, a.tolist())
        # sigma'^m on e^alpha: lambda (frame independent); eigenvalues mu: mu^m = lambda
        ph = (np.angle(lam) / (2 * np.pi)) % 1
        mm = len(orbit)
        for t in range(mm):
            mu = (ph + t) / mm
            e12 = round(mu * 12) % 12
            assert abs(mu * 12 - round(mu * 12)) < 1e-6
            eig[(wt, F(e12, 12))] += 1
        if abs(lam - 1) < 1e-6:
            roots[wt] += 1
    for t in fr["left_phases"]:
        eig[(tuple(F(0) for _ in range(fr["r0"])), t)] += 1
    assert all(v == 1 for v in roots.values())
    return {"roots": sorted(roots), "eig": eig}


def ip(fr: dict, x, y) -> F:
    """Inner product of two weights given in f-coordinates (w = x G_f^-1 f)."""
    gi = fr["fgram"].inv()
    return (sp.Matrix([list(x)]) * gi * sp.Matrix([list(y)]).T)[0]


# ------------------------------------------ frame check: Z(0, 1) is the same in both frames


def _osc_series(phases: list[F], nmax: int) -> dict:
    """prod over eigenvalues e(t) and n >= 1 of 1 / (1 - e(t) q^n), coefficients up to q^nmax."""
    c = np.zeros(nmax + 1, dtype=complex)
    c[0] = 1
    for t in phases:
        lam = np.exp(2j * np.pi * float(t))
        for n in range(1, nmax + 1):
            for i in range(n, nmax + 1):  # multiply by 1/(1 - lam q^n)
                c[i] += lam * c[i - n]
    return c


def _theta_resolved(basis: sp.Matrix, gm: sp.Matrix, charge, phase, nmax: int) -> dict:
    """sum over p in the lattice (rows `basis`), p^2/2 <= nmax, of phase(p) q^{p^2/2} y^charge(p),
    as {(level, charge): complex}."""
    from strings4d.leech import lll_gram, short_vectors_exact

    g = basis * gm * basis.T
    t, red = lll_gram([[F(int(x)) for x in row] for row in g.tolist()])
    tb = sp.Matrix(t) * basis
    out: dict = {}
    for v in short_vectors_exact(red, 2 * nmax):
        p = sp.Matrix([list(v)]) * tb
        h = (p * gm * p.T)[0] / 2
        key = (int(h), charge(p))
        out[key] = out.get(key, 0) + phase(p)
    return out


def z01_check(point: str, key: tuple = KEY, which: tuple = (0, 0), nmax: int = 3) -> bool:
    """Tr_{H_0} sigma q^{L0} y^{B1 charge}, left movers, up to q^nmax: the old frame (g, standard
    lift, fixed lattice Gamma^g = B1) against the new frame (Phi-hat e(b.p), fixed lattice I_1,
    B1 charges through iota). Equal iff the shift (and the diagram choice) is right."""
    from strings4d.lattice_lift import integer_kernel

    mod = c16.instance(point)
    mb = mod.model_basis(key)
    gm, g = mb["gram"], mb["g"]
    fr = frame(point, key, which)
    kl = shift_frame(point, key, which[0])["kl"]
    eb_old = b1_in_gl(point, key)["gamma"]
    # old: eigenphases of g on H_L
    mo = (kl * g) * kl.T * (kl * kl.T).inv()
    ev = np.linalg.eigvals(np.array(mo.tolist(), dtype=float))
    ph_old = [_phase12(x) for x in ev]
    i_old = integer_kernel(g - sp.eye(g.shape[0]))
    # centre of g_L: lattice vectors orthogonal to the roots and to the right planes (inner
    # automorphisms fix it pointwise, so its charges are frame independent)
    roots = sp.Matrix(mod.gepner_roots(key)["roots"])
    zc = integer_kernel(gm * sp.Matrix.vstack(roots, mod.gepner_planes(key)).T)
    eo = sp.Matrix.vstack(eb_old, zc)
    en = sp.Matrix.vstack(fr["b1"], zc)

    def ch_old(p):
        return tuple(F(str(x)) for x in p * gm * eo.T)

    def ch_new(p):
        return tuple(F(str(x)) for x in p * gm * en.T)

    th_old = _theta_resolved(i_old, gm, ch_old, lambda p: 1, nmax)
    th_new = _theta_resolved(fr["f"], gm, ch_new,
                             lambda p: np.exp(2j * np.pi * float(_beta_of(fr, list(p)))), nmax)
    os_old = _osc_series(ph_old, nmax)
    os_new = _osc_series(fr["left_phases"], nmax)

    def combine(th, osc):
        out: dict = {}
        for (lev, chg), v in th.items():
            for n in range(nmax - lev + 1):
                out[(lev + n, chg)] = out.get((lev + n, chg), 0) + v * osc[n]
        return out

    a, b = combine(th_old, os_old), combine(th_new, os_new)
    return all(abs(a.get(x, 0) - b.get(x, 0)) < 1e-6 for x in set(a) | set(b))


# --------------------------------------------------------- g0 structure and irreps (exact)


@cache
def g0_structure(point: str, key: tuple = KEY, which: tuple = (0, 0)) -> dict:
    """Simple roots of g0 (f-coordinates), grouped into simple factors, the Cartan matrix of
    each factor, and a lattice basis of the centre (vectors of I_1 orthogonal to the roots)."""
    from strings4d.lattice_lift import integer_kernel

    fr = frame(point, key, which)
    roots = g0_roots(point, key, which)["roots"]
    gi = fr["fgram"].inv()
    rm = sp.Matrix([list(r) for r in roots])
    ipm = rm * gi * rm.T
    rng = np.random.default_rng(1)
    func = np.array([[float(x) for x in r] for r in roots]) @ rng.normal(size=fr["r0"])
    pos = [i for i in range(len(roots)) if func[i] > 0]
    sums = {tuple(a + b for a, b in zip(roots[i], roots[j], strict=True))
            for i, j in itertools.combinations(pos, 2)}
    simple = [i for i in pos if roots[i] not in sums]
    # factors: connected components of the simple roots
    comps, seen = [], set()
    for s0 in simple:
        if s0 in seen:
            continue
        comp, stack = [s0], [s0]
        seen.add(s0)
        while stack:
            a = stack.pop()
            for b in simple:
                if b not in seen and ipm[a, b] != 0:
                    seen.add(b)
                    comp.append(b)
                    stack.append(b)
        comps.append(comp)
    factors = []
    for comp in comps:
        sr = [roots[i] for i in comp]
        cart = sp.Matrix([[2 * ipm[a, b] / ipm[b, b] for b in comp] for a in comp])
        mine = [r for r in roots if _in_span(r, sr)]
        lmax = max(ipm[i, i] for i in comp)
        nlong = sum(1 for r in mine if ip(fr, r, r) == lmax)
        factors.append({"simple": sr, "cartan": cart, "rank": len(sr), "n_roots": len(mine),
                        "type": _cartan_type(cart, len(mine), nlong)})
    # centre: x in Z^r (vectors x.f of I_1) with (x.f) . root = 0, root in f coords: w = y G^-1 f
    # (x.f) . (y G^-1 f) = x . y
    cen = integer_kernel(rm.T) if rm.shape[0] else sp.eye(fr["r0"])
    return {"factors": factors, "centre": cen, "roots": roots, "simple": [roots[i] for i in
                                                                          simple]}


def _in_span(r, sr) -> bool:
    m = sp.Matrix([list(x) for x in sr])
    return sp.Matrix.vstack(m, sp.Matrix([list(r)])).rank() == m.rank()


def _cartan_type(cart: sp.Matrix, n_roots: int, n_long: int) -> str:
    """Name of a simple Lie algebra from its rank and number of roots (and root lengths)."""
    r = cart.shape[0]
    simply = cart == cart.T
    if simply:
        if n_roots == r * (r + 1):
            return f"su({r + 1})"
        if n_roots == 2 * r * (r - 1):
            return f"so({2 * r})"
        return {72: "e6", 126: "e7", 240: "e8"}[n_roots]
    if n_roots == 2 * r * r:
        return f"sp({2 * r})" if n_long == 2 * r else f"so({2 * r + 1})"
    return {(2, 12): "g2", (4, 48): "f4"}[(r, n_roots)]


def dynkin(fr: dict, factor: dict, w) -> tuple[int, ...]:
    """Dynkin labels 2 (w, a_i) / (a_i, a_i) of a weight (f-coordinates)."""
    out = []
    for a in factor["simple"]:
        x = 2 * ip(fr, w, a) / ip(fr, a, a)
        assert x.denominator == 1, "not an integral weight"
        out.append(int(x))
    return tuple(out)


@cache
def character(cart_key: tuple, norms: tuple, hw: tuple) -> Counter:
    """Weights (Dynkin labels) with multiplicities of the irrep of highest weight hw of the simple
    algebra with Cartan matrix cart_key (rows: simple roots in Dynkin labels) and simple-root
    norms `norms` (Freudenthal's formula)."""
    a = sp.Matrix(cart_key)
    r = a.shape[0]
    pm = sp.Matrix(r, r, lambda k, m: a[k, m] * sp.Rational(norms[m]) / 2)
    ainv = a.inv()
    qm = ainv * pm * ainv.T
    qf = [[F(str(qm[i, j])) for j in range(r)] for i in range(r)]

    def ipw(x, y):
        return sum(x[i] * qf[i][j] * y[j] for i in range(r) for j in range(r))

    simple = [tuple(int(a[i, j]) for j in range(r)) for i in range(r)]  # rows: alpha_i
    # positive roots in Dynkin labels, as combinations of simple roots (level by level)
    pos = {tuple(int(i == j) for j in range(r)): simple[i] for i in range(r)}
    frontier = dict(pos)
    while frontier:
        new = {}
        for coef, lab in frontier.items():
            for i in range(r):
                c2 = tuple(cc + int(j == i) for j, cc in enumerate(coef))
                if c2 in pos or c2 in new:
                    continue
                # alpha + alpha_i is a root iff the alpha_i-string through alpha allows it
                p = 0
                back = list(coef)
                while True:
                    back[i] -= 1
                    if tuple(back) in pos:
                        p += 1
                    else:
                        break
                qv = p - lab[i]
                if qv > 0:
                    new[c2] = tuple(x + y for x, y in zip(lab, simple[i], strict=True))
        pos.update(new)
        frontier = new
    posr = list(pos.values())
    rho = tuple([1] * r)
    lr = tuple(x + y for x, y in zip(hw, rho, strict=True))
    nlr = ipw(lr, lr)
    mult = {tuple(hw): 1}
    # weights by depth below hw
    levels = {tuple(hw): ()}
    queue = [(tuple(hw), (0,) * r)]
    depth_of = {tuple(hw): (0,) * r}
    order = [tuple(hw)]
    while queue:
        nxt = []
        for w, dep in queue:
            for i in range(r):
                w2 = tuple(x - y for x, y in zip(w, simple[i], strict=True))
                if w2 in depth_of:
                    continue
                dep2 = tuple(x + int(j == i) for j, x in enumerate(dep))
                depth_of[w2] = dep2
                nxt.append((w2, dep2))
        nxt.sort(key=lambda t: sum(t[1]))
        for w2, dep2 in nxt:
            mu = w2
            s = F(0)
            for al in posr:
                k = 1
                while True:
                    v = tuple(x + k * y for x, y in zip(mu, al, strict=True))
                    if v not in mult:
                        if sum(depth_of.get(v, (10**9,))) > sum(dep2):
                            break
                        break
                    s += mult[v] * ipw(v, al)
                    k += 1
            mr = tuple(x + y for x, y in zip(mu, rho, strict=True))
            den = nlr - ipw(mr, mr)
            m = 2 * s / den if den else F(0)
            assert m.denominator == 1
            if m > 0:
                mult[mu] = int(m)
                order.append(mu)
            else:
                depth_of.pop(w2)
        queue = [(w, d) for w, d in nxt if w in mult]
    del levels
    return Counter(mult)


def _labels(point: str, key: tuple, which: tuple, w) -> tuple:
    fr = frame(point, key, which)
    gs = g0_structure(point, key, which)
    lab = tuple(dynkin(fr, fa, w) for fa in gs["factors"])
    cen = tuple(sum((F(int(a)) * x for a, x in zip(row, w, strict=True)), F(0))
                for row in gs["centre"].tolist())
    return lab, cen


def decompose(point: str, weights: Counter, key: tuple = KEY, which: tuple = (0, 0)) -> Counter:
    """Irreps of g0 = (simple factors) + centre in a weight multiset (f-coordinates): Counter of
    ((Dynkin labels per factor), centre charges) -> multiplicity. Raises if not a character."""
    fr = frame(point, key, which)
    gs = g0_structure(point, key, which)
    facs = []
    for fa in gs["factors"]:
        ck = tuple(tuple(int(x) for x in row) for row in fa["cartan"].tolist())
        norms = tuple(str(ip(fr, a, a)) for a in fa["simple"])
        facs.append((ck, norms))
    cinvs = [sp.Matrix(ck).inv() for ck, _ in facs]
    groups: dict = {}
    for w, m in weights.items():
        lab, cen = _labels(point, key, which, w)
        groups.setdefault(cen, Counter())[lab] += m
    out = Counter()
    for cen, wt in groups.items():
        wt = Counter(wt)

        def height(lab):
            # sum of simple-root coordinates mu . cartan^-1: +1 for every simple root added
            return sum(sum(sp.Matrix([list(part)]) * inv) for part, inv in zip(lab, cinvs,
                                                                                 strict=True))

        while +wt:
            top = max((x for x, m in wt.items() if m > 0), key=height)
            assert all(all(v >= 0 for v in part) for part in top), "not dominant"
            mult = wt[top]
            out[(top, cen)] += mult
            chars = [character(ck, nm, part) for (ck, nm), part in zip(facs, top, strict=True)]
            for combo in itertools.product(*[list(ch.items()) for ch in chars]):
                lab = tuple(c[0] for c in combo)
                n = math.prod(c[1] for c in combo)
                wt[lab] -= n * mult
                assert wt[lab] >= 0, "not a g0 character"
            wt = +wt
    return out


V_Z6I = c16.V_Z6I


@cache
def left_fermions(point: str, key: tuple = KEY, which: tuple = (0, 0)) -> dict:
    """Left-handed Weyl fermions of the chiral multiplets, as h0 weights (f-coordinates), per
    sector: 0 = untwisted (left currents of sigma'-eigenvalue e(V_j), j = 1, 2, 3), k = 1..5
    twisted (R states with r_0 = -1/2 at weight pi(P), and the CPT images -pi(P) of the
    r_0 = +1/2 ones; the two lists must agree). Gauginos are not included."""
    fr = frame(point, key, which)
    eig = g0_roots(point, key, which)["eig"]
    out = {0: Counter()}
    for v in V_Z6I[1:]:
        t = v % 1
        for (w, e), n in eig.items():
            if e == t:
                out[0][w] += n
    for k in range(1, 6):
        minus, plus = Counter(), Counter()
        for (p, r), n in invariant_new(point, k, key, which).items():
            if r[0].denominator != 2:
                continue
            assert n < 0
            w = weight(fr, p)
            if r[0] < 0:
                minus[w] += -n
            else:
                plus[tuple(-x for x in w)] += -n
        out[k] = (minus, plus)
    # CPT: sector k minus list = sector 6-k plus list
    res = {0: out[0]}
    for k in range(1, 6):
        assert out[k][0] == out[6 - k][1], ("CPT", k)
        res[k] = out[k][0]
    return res


def self_conjugate(weights: Counter) -> bool:
    return all(weights[w] == weights[tuple(-x for x in w)] for w in weights)


def anomaly(point: str, weights: Counter, key: tuple = KEY, which: tuple = (0, 0)) -> dict:
    """c_i = Tr q_i, T_ijk = Tr q_i q_j q_k with q_i = w . f_i (generators f_i of I_1, kinetic
    metric M = f_i . f_j: level-one lattice normalization); Green-Schwarz with one axion needs
    T_ijk = (kappa/3)(c_i M_jk + c_j M_ik + c_k M_ij). Contains the non-abelian cubic, mixed and
    U(1) anomalies at once."""
    fr = frame(point, key, which)
    r = fr["r0"]
    mm = fr["fgram"]
    c = [sum((w[i] * n for w, n in weights.items()), F(0)) for i in range(r)]
    t = {}
    for i, j, k in itertools.combinations_with_replacement(range(r), 3):
        t[(i, j, k)] = sum((w[i] * w[j] * w[k] * n for w, n in weights.items()), F(0))
    kappas, ok = set(), True
    for (i, j, k), val in t.items():
        s = (c[i] * int(mm[j, k]) + c[j] * int(mm[i, k]) + c[k] * int(mm[i, j])) / 3
        if s == 0:
            ok = ok and val == 0
        else:
            kappas.add(val / s)
    if len(kappas) > 1:
        ok = False
    return {"trQ": c, "trQ_zero": all(x == 0 for x in c), "cubic_zero": all(v == 0 for v in
                                                                         t.values()),
            "factorizes": ok, "kappa": kappas.pop() if len(kappas) == 1 else None}


def b1_projection(point: str, weights: Counter, key: tuple = KEY, which: tuple = (0, 0)
                  ) -> Counter:
    """Old U(1)^6 charges (B1 atom basis) of a weight multiset: w . E_i, E_i = iota(e_i)."""
    fr = frame(point, key, which)
    f = fr["f"]
    n = fr["b1"] * f.T * (f * f.T).inv()  # E_i = n_i . f
    out = Counter()
    for w, m in weights.items():
        q = sp.Matrix([list(w)]) * n.T
        out[tuple(F(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in q)] += m
    return out


def old_frame_b1_fermions(point: str, key: tuple = KEY) -> Counter:
    """Left-handed twisted fermions at the point in the old frame, by U(1)^6 charge: generic
    traces (B1 momenta, with the rigid B2 momenta of Z6-I) plus the momenta massless only at
    the point (core_twelve.gepner_twisted_extra); r_0 = +1/2 states enter as CPT images."""
    mod = c16.instance(point)
    out = Counter()
    for k in range(1, 6):
        items = list(mod.invariant_states(k, key).items())
        if k in (2, 3, 4):
            items += list(mod.gepner_twisted_extra(k, key).items())
        for (xs, r), n in items:
            if r[0].denominator != 2:
                continue
            q = mod.charge_vector(xs, key)
            if r[0] < 0:
                out[q] += -n
            else:
                out[tuple(-x for x in q)] += -n
    for q in out:
        out[q] //= 2  # each fermion was counted from both CPT sides
    return out


def anomalous_direction(point: str, weights: Counter, key: tuple = KEY,
                        which: tuple = (0, 0)) -> dict:
    """The anomalous U(1): y_A = M^-1 c (f-basis coordinates of the generator h_A = y_A . f),
    whether it lies in the centre of g0 (orthogonal to every root), Tr Q_A, Tr Q_A^3 and its
    norm h_A . h_A (charges Q_A = w . h_A)."""
    fr = frame(point, key, which)
    an = anomaly(point, weights, key, which)
    c = sp.Matrix([an["trQ"]])
    y = c * fr["fgram"].inv()
    den = 1
    for x in y:
        den = math.lcm(den, sp.Rational(x).q)
    g = 0
    for x in y * den:
        g = math.gcd(g, int(x))
    y = y * den / (g or 1)
    roots = g0_roots(point, key, which)["roots"]
    in_centre = all(sum(F(str(a)) * b for a, b in zip(y, r, strict=True)) == 0 for r in roots)

    def q(w):
        return sum((F(str(a)) * b for a, b in zip(y, w, strict=True)), F(0))

    tr1 = sum((q(w) * n for w, n in weights.items()), F(0))
    tr3 = sum((q(w) ** 3 * n for w, n in weights.items()), F(0))
    norm = (y * fr["fgram"] * y.T)[0]
    return {"y": tuple(y), "in_centre": in_centre, "trQ": tr1, "trQ3": tr3,
            "norm": F(str(norm))}


def self_conjugate_after(point: str, weights: Counter, drop: str, key: tuple = KEY,
                         which: tuple = (0, 0)) -> bool:
    """Self-conjugacy of the spectrum restricted to a subalgebra: drop = 'anomalous' (the
    Cartan directions orthogonal, in the lattice metric, to the anomalous U(1): the gauge group
    left after the Green-Schwarz mass), or 'centre' (the semisimple part only)."""
    fr = frame(point, key, which)
    if drop == "centre":
        gs = g0_structure(point, key, which)

        def res(w):
            return tuple(dynkin(fr, fa, w) for fa in gs["factors"])
    else:
        y = sp.Matrix([list(anomalous_direction(point, weights, key, which)["y"])])
        from strings4d.lattice_lift import integer_kernel

        hyp = integer_kernel((y * fr["fgram"]).T)  # x with x M y^T = 0: generators x . f

        def res(w):
            return tuple(sum((int(a) * b for a, b in zip(row, w, strict=True)), F(0))
                         for row in hyp.tolist())
    out = Counter()
    for w, n in weights.items():
        out[res(w)] += n
    return all(out[x] == out[tuple(_neg(v) for v in x)] for x in out)


def _neg(v):
    return tuple(-a for a in v) if isinstance(v, tuple) else -v


# ------------------------------------------------------------------ census of the D4 points


@cache
def _b6_block(key: tuple = KEY):
    from strings4d.core_nine import assemble
    from strings4d.core_thirteen import Z6I_REALIZED

    gs, rs = assemble({"B6": Z6I_REALIZED[key][0]["B6"]})["B6"]
    gi = np.array(gs.tolist(), dtype=np.int64)
    ri = np.array(rs.tolist(), dtype=np.int64)
    # majorant: flip the sign of the negative-definite atoms
    maj = gi.copy()
    o = 0
    for blk in _atom_sizes(key):
        sub = gi[o:o + blk, o:o + blk]
        if np.all(np.linalg.eigvalsh(sub.astype(float)) < 0):
            maj[o:o + blk, o:o + blk] = -sub
        o += blk
    return gi, ri, maj


def _atom_sizes(key: tuple = KEY) -> list[int]:
    from strings4d.core_nine import atom
    from strings4d.core_thirteen import Z6I_REALIZED

    return [atom(n)[0].shape[0] for n in Z6I_REALIZED[key][0]["B6"]]


@cache
def d4_planes(maj_bound: int = 16, key: tuple = KEY) -> list[tuple]:
    """All g-stable D4(-1) planes span(u, ug, u', u'g) in the B6 block (atom coordinates), u and
    u' of norm -2 and majorant <= maj_bound (u.ug = -1: g rotates by 60 degrees; span g-stable
    since g^2 = g - 1 on B6; negative definite of det 4 = D4(-1), the only even lattice of rank
    4 and det 4); deduplicated by the row space. Returns one basis (4 rows) per plane."""
    from strings4d.leech import short_vectors

    gi, ri, maj = _b6_block(key)
    vs = np.array([v for v in short_vectors(maj.tolist(), maj_bound) if any(v)], dtype=np.int64)
    vs = vs[np.einsum("ij,jk,ik->i", vs, gi, vs) == -2]
    vg = vs @ ri
    vs = vs[np.einsum("ij,jk,ik->i", vs, gi, vg) == -1]  # rotation by 60 degrees
    vg = vs @ ri
    a = vs @ gi
    seen, out = set(), []
    for i in range(len(vs)):
        d1, d2 = a @ vs[i], a @ vg[i]
        ok = np.nonzero((np.abs(d1) <= 1) & (np.abs(d2) <= 1))[0]
        if not len(ok):
            continue
        rows = np.stack([np.broadcast_to(vs[i], (len(ok), 8)), np.broadcast_to(vg[i], (len(ok), 8)),
                         vs[ok], vg[ok]], axis=1)  # (m, 4, 8)
        grams = np.einsum("mik,kl,mjl->mij", rows, gi, rows)
        dets = np.rint(np.linalg.det(grams.astype(float))).astype(int)
        for m in np.nonzero(dets == 4)[0]:
            if not np.all(np.linalg.eigvalsh(grams[m].astype(float)) < 0):
                continue
            keyr = tuple(map(tuple, np.array(sp.Matrix(rows[m].tolist()).rref()[0].tolist(),
                                              dtype=object)))
            if keyr in seen:
                continue
            seen.add(keyr)
            out.append(tuple(map(tuple, rows[m].tolist())))
    return out


def plane_root_type(rows, key: tuple = KEY) -> dict:
    """Root system of Gamma_L at the point whose B6 right plane is the D4(-1) `rows` (with the
    A2(-1) of B3): sorted (number of roots, rank) components and det."""
    mod = c16._fresh_core_twelve()
    inst = c16.instance("generic")
    mod.TWIST, mod.RIGID, mod.V = inst.TWIST, inst.RIGID, inst.V
    mod.RIGHT_BOSONS = list(inst.RIGHT_BOSONS)
    mod._choice = inst._choice
    mb = mod.model_basis(key)
    n = mb["basis"].shape[0]
    _, uw = mod.a2_in_block("B3", key)
    rr = []
    for blk, vecs in (("B6", rows), ("B3", uw.tolist())):
        o = mb["offsets"][blk]
        for v in vecs:
            x = [0] * n
            for i, a in enumerate(v):
                x[o + i] = int(a)
            rr.append(x)
    planes = sp.Matrix(rr) * mb["basis"].inv()
    mod.gepner_planes = cache(lambda key=KEY: planes)
    gr = mod.gepner_roots(key)
    return {"det": gr["det"], "components": tuple(gr["components"])}


# ------------------------------------------------------------------------------ summaries


def frame_candidates(point: str, key: tuple = KEY, nmax: int = 3) -> list[tuple]:
    """All (diagram choice, shift solution) whose Z(0, 1) agrees with the old frame up to q^nmax
    (refined by the B1 and centre charges)."""
    sf = shift_frame(point, key)
    out = []
    for fl in range(len(sf["choices"])):
        for so in range(len(shift_vector(point, key, fl)["solutions"])):
            if z01_check(point, key, (fl, so), nmax):
                out.append((fl, so))
    return out


def point_report(point: str, key: tuple = KEY, which: tuple = (0, 0)) -> dict:
    """The numbers of R375-R377 at a D4 point in one frame."""
    gs = g0_structure(point, key, which)
    lf = left_fermions(point, key, which)
    tot = Counter()
    for v in lf.values():
        tot += v
    an = anomaly(point, tot, key, which)
    ad = anomalous_direction(point, tot, key, which)
    return {"factors": sorted(f["type"] for f in gs["factors"]), "u1": gs["centre"].shape[0],
            "counts": {k: sum(v.values()) for k, v in lf.items()},
            "self_conjugate": self_conjugate(tot),
            "self_conjugate_sectors": {k: self_conjugate(v) for k, v in lf.items()},
            "after_anomalous": self_conjugate_after(point, tot, "anomalous", key, which),
            "semisimple": self_conjugate_after(point, tot, "centre", key, which),
            "factorizes": an["factorizes"], "kappa": an["kappa"], "trQA": ad["trQ"],
            "trQA3": ad["trQ3"], "normA": ad["norm"], "A_in_centre": ad["in_centre"]}


def net_chiral(point: str, key: tuple = KEY, which: tuple = (0, 0)) -> Counter:
    """Net chiral content under the semisimple part (u(1) charges dropped): for every irrep R
    with complex su(n) parts, N(R) - N(Rbar) > 0, keyed by the dimensions per factor (in the
    order of g0_structure) and the Dynkin labels."""
    gs = g0_structure(point, key, which)
    fr = frame(point, key, which)
    lf = left_fermions(point, key, which)
    tot = Counter()
    for v in lf.values():
        tot += v
    dec = decompose(point, tot, key, which)
    semi = Counter()
    for (lab, _), m in dec.items():
        semi[lab] += m
    facs = []
    for fa in gs["factors"]:
        ck = tuple(tuple(int(x) for x in row) for row in fa["cartan"].tolist())
        facs.append((ck, tuple(str(ip(fr, a, a)) for a in fa["simple"]), fa["type"]))

    def conj(lab):
        out = []
        for (_, _, ty), part in zip(facs, lab, strict=True):
            out.append(tuple(reversed(part)) if ty.startswith("su(") and len(part) > 1 else part)
        return tuple(out)

    net = Counter()
    for lab, m in semi.items():
        if conj(lab) != lab:
            net[lab] += m
            net[conj(lab)] -= m
    out = Counter()
    for lab, v in net.items():
        if v > 0:
            dims = tuple(sum(character(ck, nm, part).values()) for (ck, nm, _), part in
                         zip(facs, lab, strict=True))
            out[(dims, lab)] = v
    return out


def _lll_int(g: np.ndarray, delta: float = 0.99) -> np.ndarray:
    """LLL on an integer positive-definite Gram (float Gram-Schmidt, exact integer updates).
    Returns the unimodular transform T (rows) with T g T^t reduced."""
    g = np.array(g, dtype=object)
    n = g.shape[0]
    t = np.eye(n, dtype=object)

    def gso(gm):
        lo = np.linalg.cholesky(gm.astype(float))
        d = np.diag(lo)
        return lo / d[None, :], d**2

    k = 1
    mu, bn = gso(g)
    while k < n:
        for j in range(k - 1, -1, -1):
            q = round(mu[k, j])
            if q:
                t[k] = t[k] - q * t[j]
                g[k, :] = g[k, :] - q * g[j, :]
                g[:, k] = g[:, k] - q * g[:, j]
                mu, bn = gso(g)
        if bn[k] >= (delta - mu[k, k - 1] ** 2) * bn[k - 1]:
            k += 1
        else:
            t[[k, k - 1]] = t[[k - 1, k]]
            g[[k, k - 1], :] = g[[k - 1, k], :]
            g[:, [k, k - 1]] = g[:, [k - 1, k]]
            mu, bn = gso(g)
            k = max(k - 1, 1)
    return t


@cache
def _census_base(key: tuple = KEY) -> dict:
    """K0 = Gamma ∩ A2(-1)^perp (the fixed A2 of B3), and the B6 block embedding."""
    from strings4d.lattice_lift import integer_kernel

    inst = c16.instance("generic")
    mb = inst.model_basis(key)
    n = mb["basis"].shape[0]
    _, uw = inst.a2_in_block("B3", key)
    o3 = mb["offsets"]["B3"]
    rr = []
    for v in uw.tolist():
        x = [0] * n
        for i, a in enumerate(v):
            x[o3 + i] = int(a)
        rr.append(x)
    a2 = sp.Matrix(rr) * mb["basis"].inv()
    gm = mb["gram"]
    k0 = integer_kernel(gm * a2.T)
    def obj(m):
        return np.array([[int(x) for x in row] for row in m.tolist()], dtype=object)

    binv = mb["basis"].inv()
    return {"k0": obj(k0), "gm": obj(gm), "binv": np.array(binv.tolist(), dtype=object),
            "o6": mb["offsets"]["B6"], "n": n}


def plane_root_type_fast(rows, key: tuple = KEY) -> tuple:
    """As plane_root_type, faster: Gamma_L = K0 ∩ D4^perp, integer LLL, float enumeration of the
    norm-2 vectors (exact integer Gram); returns the sorted (number of roots, rank) components."""
    from strings4d.lattice_lift import integer_kernel
    from strings4d.leech import short_vectors

    b = _census_base(key)
    n, o6 = b["n"], b["o6"]
    d4 = np.zeros((4, n), dtype=object)
    for i, v in enumerate(rows):
        for j, a in enumerate(v):
            d4[i, o6 + j] = int(a)
    d4g = np.array([[int(x) for x in row] for row in d4.dot(b["binv"])], dtype=object)
    cons = b["k0"].dot(b["gm"]).dot(d4g.T)
    kk = integer_kernel(sp.Matrix(cons.tolist()))
    basis = np.array(kk.tolist(), dtype=object).dot(b["k0"])
    basis = np.array([[int(x) for x in row] for row in basis], dtype=object)
    gl = basis.dot(b["gm"]).dot(basis.T)
    t = _lll_int(gl)
    red = t.dot(gl).dot(t.T)
    redi = red.astype(np.int64)
    vecs = np.array([v for v in short_vectors(red.astype(float).tolist(), 2.5) if any(v)],
                    dtype=np.int64)
    vecs = vecs[np.einsum("ij,jk,ik->i", vecs, redi, vecs) == 2]
    roots = list(vecs)
    ip_ = vecs @ redi @ vecs.T
    seen = [-1] * len(roots)
    comps = []
    for i in range(len(roots)):
        if seen[i] >= 0:
            continue
        st, cm = [i], [i]
        seen[i] = len(comps)
        while st:
            a = st.pop()
            for j in np.nonzero(ip_[a])[0]:
                if seen[j] < 0:
                    seen[j] = len(comps)
                    st.append(int(j))
                    cm.append(int(j))
        rk = np.linalg.matrix_rank(np.array([roots[x] for x in cm], dtype=float))
        comps.append((len(cm), int(rk)))
    return tuple(sorted(comps))


def conjugation_on_g0(point: str, key: tuple = KEY) -> dict:
    """The charge conjugation C = -1 on Gamma (h -> -h, e^a -> e^-a, an automorphism for the
    bimultiplicative cocycle, commuting with the standard lift since q(a) = q(-a)) restricted
    to g0: the dimension of the C-fixed part of every simple ideal of g0 (a split, Chevalley-type
    involution fixes (dim - rank)/2; for su(4) an outer involution fixes 6 or 10, an inner one
    7, 9 or 15) and the eigenvalues of C on the centre. C forces a self-conjugate spectrum only
    if it is Chevalley-type on every complex factor and -1 on the centre."""
    mod = c16.instance(point)
    ca = mod.current_algebra(key)
    ga = mod.gauge_algebra(key)
    fs = mod.fixed_subalgebra(key)
    n, nh, roots, idx = ca["n"], ca["nh"], ca["roots"], ca["idx"]
    tau = np.zeros((n, n), complex)
    tau[:nh, :nh] = -np.eye(nh)
    for a in roots:
        tau[nh + idx[tuple(-x for x in a)], nh + idx[a]] = 1
    assert np.abs(tau @ ca["sigma"] - ca["sigma"] @ tau).max() < 1e-9
    q, ads = fs["basis"], np.array(fs["ads"])
    rv = ga["rootvec"]
    ideals = []
    for comp in ga["comps"]:
        vecs = [rv[:, j] for j in comp]
        br = [_ad(rv[:, i], ads) @ rv[:, j] for i in comp for j in comp]
        u, s, _ = np.linalg.svd(np.array(vecs + br).T)
        ib = u[:, :int(np.sum(s > 1e-6))]
        ti = np.linalg.lstsq(ib, tau @ ib, rcond=None)[0]
        assert np.abs(ib @ ti - tau @ ib).max() < 1e-6
        w = np.linalg.eigvals(ti)
        ideals.append((ib.shape[1], len(comp), int(np.sum(np.abs(w - 1) < 1e-6))))
    adq = np.array([np.linalg.lstsq(q, _ad(q[:, i], ads) @ q, rcond=None)[0]
                    for i in range(q.shape[1])])
    cen = q @ _null(adq.reshape(q.shape[1], -1).T, 1e-6)
    tc = np.linalg.lstsq(cen, tau @ cen, rcond=None)[0]
    ev = sorted(int(round(x.real)) for x in np.linalg.eigvals(tc))
    return {"ideals": sorted(ideals), "centre": ev}


def census(step: int = 1, maj_bound: int = 16, key: tuple = KEY) -> Counter:
    """Root systems of Gamma_L over the D4 planes d4_planes(maj_bound)[::step]."""
    return Counter(plane_root_type_fast(p, key) for p in d4_planes(maj_bound, key)[::step])
