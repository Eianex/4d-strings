"""R800-: the last Z6-II level-1-colour classes and the A1 + D4 + E6 + E8 point (core-45).

Author: opus-5.5-high (2026-12-17). Note: notes/core-45.md. Only the primes 2 and 3.

Two repairs of the core-17 / core-32 machinery.

1. Complete shift enumeration (R800). core_seventeen.shift_vector solves the root equations
   e(b . s_alpha) = lambda / (lift sign) for beta_i = b . f_i in (1/6)Z mod 1 and the class builder
   tried the solutions in order, at most 40. Two facts make that search incomplete:
   * sigma' = Phi-hat e(b . p) must have order 6 on every lattice state, not only on the roots:
     Phi-hat^6 e^{ip} = (-1)^{chi_6(p)} e^{ip} (chi_6 the power character of the standard lift),
     so b . s_6(p) + chi_6(p) / 2 is an integer for every p in Gamma, with s_6(p) = sum_j p Phi^j
     in I_1. When chi_6 is non-trivial (the standard lift has order 12), b has denominator 12.
   * the root equations alone leave a large kernel (36 to > 648 candidates per diagram choice).
   `shift_candidates` solves the root equations AND the order-6 equations exactly mod 12 (Smith
   form over Z): the complete list of characters beta in (1/12 Z / Z)^r compatible with the
   root eigenvalues and with sigma'^6 = 1. Every diagram choice is enumerated. Each candidate
   is then tested with the core-32 checks (integral projections, t_A central, no cubic anomaly).
   `use_mod12` installs frame / shift_sublattice versions that accept denominator 12.

2. Exact rounding at the balanced point (R803). build_balanced_point read the chi-free float
   data with limit_denominator and a 1e-8 tolerance; at A1 + D4 + E6 + E8 the eigen-solver error
   is ~1e-7, so the assertion failed after the 12-minute computation. `snap` returns the simplest
   rational within a tolerance (continued fractions), and `exact_certificate` certifies the
   snapped data exactly: integer Cartan matrices of every factor and integer Dynkin labels
   q . K . root of every chiral weight on every simple root.
"""

from __future__ import annotations

import itertools
from fractions import Fraction
from functools import cache

import numpy as np
import sympy as sp

F = Fraction

# ------------------------------------------------------------------------- exact snapping


def snap(x, dmax: int = 100000, tol: float = 1e-5) -> Fraction:
    """The rational of smallest denominator (<= dmax) within tol of the real number x."""
    xr = float(np.real(x))
    assert abs(float(np.imag(x))) < tol, x
    for d in range(1, 1 + min(dmax, 1000)):
        n = round(xr * d)
        if abs(n / d - xr) < tol:
            return F(n, d)
    f = F(xr).limit_denominator(dmax)
    assert abs(float(f) - xr) < tol, x
    return f


def balanced_format(name: str, cw: dict, labs: dict, gf: list, g: np.ndarray) -> dict:
    """core_thirtytwo.build_balanced_point's output format from its float stage, with `snap`."""
    from strings4d import core_thirtytwo as m32
    from strings4d import core_trinification as tri

    w = np.array([mu for s in cw for mu in cw[s]], dtype=complex)
    rows: list[int] = []
    for i in range(len(w)):
        if np.linalg.matrix_rank(w[rows + [i]], tol=1e-6) > len(rows):
            rows.append(i)
    binv = np.linalg.inv(w[rows])
    kf = 2 * binv.T @ g @ binv
    q = tri.real_weights(cw)
    labs_all = [lb for s in labs for lb in labs[s]]
    out = {"name": name, "factors": [[f["type"], f["rank"]] for f in gf],
           "labels": [[list(x) for x in lb] for lb in labs_all],
           "sectors": [s for s in cw for _ in cw[s]],
           "q": [[str(snap(v, 1000)) for v in row] for row in q],
           "kform": [[str(snap(x)) for x in row] for row in kf],
           "roots": [[[str(snap(x)) for x in (np.array(a) @ binv)] for a in f["simple"]]
                     for f in gf]}
    out["anomaly"] = m32.balanced_anomalies(out)
    out["certificate"] = exact_certificate(out)
    return out


def exact_certificate(raw: dict) -> dict:
    """Exact checks of snapped balanced-point data: K symmetric and positive definite, every
    factor's Cartan matrix 2 (a_i, a_j) / (a_j, a_j) integral with diagonal 2, and every weight's
    Dynkin labels 2 (q, a_j) / (a_j, a_j) integral; (x, y) = 2 x K^-1 y as in bal_point."""
    k = sp.Matrix([[sp.Rational(x) for x in r] for r in raw["kform"]])
    assert k == k.T
    ki = k.inv()
    roots = [[sp.Matrix([[sp.Rational(x) for x in a]]) for a in rs] for rs in raw["roots"]]
    qs = [sp.Matrix([[sp.Rational(x) for x in r]]) for r in raw["q"]]

    def ip(x, y):
        return (2 * x * ki * y.T)[0]

    cartan_ok, labels_ok, bad = True, True, 0
    for rs in roots:
        for a, b in itertools.product(rs, rs):
            c = 2 * ip(a, b) / ip(b, b)
            cartan_ok &= c.is_integer and (a != b or c == 2)
    for qq in qs:
        for rs in roots:
            for a in rs:
                if not (2 * ip(qq, a) / ip(a, a)).is_integer:
                    labels_ok = False
                    bad += 1
    eig = np.linalg.eigvalsh(np.array(k.tolist(), dtype=float))
    return {"posdef": bool(eig.min() > 0), "cartan_integral": bool(cartan_ok),
            "labels_integral": bool(labels_ok), "bad_labels": bad, "states": len(qs)}


# ----------------------------------------------------------- complete shift enumeration mod 12


def _dedup(a: list, c: list, n: int) -> tuple | None:
    """Distinct equations (row mod n, rhs mod n); None if one row has two right-hand sides."""
    seen: dict = {}
    for row, ci in zip(a, c, strict=True):
        key = tuple(int(x) % n for x in row)
        if seen.setdefault(key, int(ci) % n) != int(ci) % n:
            return None
    if not seen:
        return [[0] * len(a[0])], [0]
    return [list(k) for k in seen], list(seen.values())


def _affine_mod_p(a: list, c: list, p: int) -> tuple | None:
    """(particular solution, kernel basis) of a . x = c over F_p (core_seventeen._solve_mod_p)."""
    from strings4d import core_seventeen as c17

    return c17._solve_mod_p([[int(x) % p for x in row] for row in a], [int(v) % p for v in c], p)


def _enum_mod_p(a: list, c: list, p: int) -> list:
    res = _affine_mod_p(a, c, p)
    if res is None:
        return []
    part, ker = res
    return [tuple((part[i] + sum(t * k[i] for t, k in zip(cs, ker, strict=True))) % p
                  for i in range(len(part)))
            for cs in itertools.product(range(p), repeat=len(ker))]


def _solve_mod4(a: list, c: list) -> list:
    """x mod 4 with a . x = c mod 4: x = x0 + 2 y, x0 mod 2, then a . y = (c - a . x0) / 2."""
    out = []
    an = np.array(a, dtype=np.int64)
    cn = np.array(c, dtype=np.int64)
    for x0 in _enum_mod_p(a, c, 2):
        d = (cn - an @ np.array(x0, dtype=np.int64)) % 4
        if np.any(d % 2):
            continue
        for y in _enum_mod_p(a, list(d // 2), 2):
            out.append(tuple((u + 2 * v) % 4 for u, v in zip(x0, y, strict=True)))
    return out


def _solve_mod(a: list, c: list, n: int) -> list:
    """All x in (Z/n)^r with a . x = c mod n, n = 12 (or 6): elimination over F_3 and lifting
    over F_2 to Z/4 (or F_2), glued by CRT."""
    assert n in (6, 12)
    dd = _dedup(a, c, n)
    if dd is None:
        return []
    a, c = dd
    x3 = _enum_mod_p(a, c, 3)
    if n == 12:
        x2 = _solve_mod4(a, c)
        e2, e3 = 9, 4            # 9 = 1 mod 4, 0 mod 3; 4 = 0 mod 4, 1 mod 3
    else:
        x2 = _enum_mod_p(a, c, 2)
        e2, e3 = 3, 4            # 3 = 1 mod 2, 0 mod 3; 4 = 0 mod 2, 1 mod 3
    return sorted({tuple((e2 * u + e3 * v) % n for u, v in zip(p2, p3, strict=True))
                   for p2 in x2 for p3 in x3})


def _count_mod(a: list, c: list, n: int) -> int:
    """Number of x in (Z/n)^r with a . x = c mod n, n = 6 (no enumeration: 2^k2 3^k3)."""
    assert n == 6
    dd = _dedup(a, c, n)
    if dd is None:
        return 0
    a, c = dd
    out = 1
    for p in (2, 3):
        res = _affine_mod_p(a, c, p)
        if res is None:
            return 0
        out *= p ** len(res[1])
    return out


@cache
def shift_system(point: str, flip: int, key: tuple = (2, 2, 2, 2)) -> dict:
    """Root equations (as core_seventeen.shift_vector, x = 12 beta) and the order-6 equations
    b . s_6(e_i) + chi_6(e_i) / 2 in Z on a basis e_i of Gamma."""
    from strings4d import core_seventeen as c17
    from strings4d import core_sixteen as c16
    from strings4d.lattice_lift import StandardLift

    FLIP[point] = flip
    gm = c16.instance(point).model_basis(key)["gram"]
    fd = c17.frame_data(point, key)
    sf = c17.shift_frame(point, key, flip)
    phi = sf["phi"]
    lift = StandardLift(phi, gm)
    lr = c17.lattice_roots(point, key)
    m = sf["map"]
    f = c17.fixed_lattice(point, key)["basis"]
    ff = (f * f.T).inv()
    phin = np.array(phi.tolist(), dtype=np.int64)

    def fcoords(s):
        nv = sp.Matrix([[int(x) for x in s]]) * f.T * ff
        assert all(x.is_integer for x in nv)
        return [int(x) for x in nv]

    rows, rhs = [], []
    for j in range(len(m)):
        orbit = [j]
        while fd["perm"][orbit[-1]] != j:
            orbit.append(fd["perm"][orbit[-1]])
        lam = np.prod(fd["coef"][orbit])
        a = lr["array"][m[j]]
        val = lam * (-1) ** lift.power_sign(a, len(orbit))
        r6 = round(((np.angle(val) / (2 * np.pi)) % 1) * 6) % 6
        assert abs(val - np.exp(2j * np.pi * r6 / 6)) < 1e-6
        s, w = np.zeros_like(a), a.copy()
        for _ in orbit:
            s, w = s + w, w @ phin
        rows.append(fcoords(s))
        rhs.append(2 * r6)
    n = phi.shape[0]
    chi6, o6 = [], []
    for i in range(n):
        e = np.array([int(i == j) for j in range(n)], dtype=np.int64)
        ch = lift.power_sign(e, 6)
        s, w = np.zeros_like(e), e.copy()
        for _ in range(6):
            s, w = s + w, w @ phin
        chi6.append(ch)
        o6.append(fcoords(s))
    return {"rows": rows, "rhs": rhs, "o6": o6, "chi6": chi6,
            "lift12": any(chi6), "rank": f.shape[0]}


@cache
def shift_candidates(point: str, flip: int, key: tuple = (2, 2, 2, 2)) -> dict:
    """Every x = 12 beta mod 12 solving the root equations and the order-6 equations; also the
    number of den-6 solutions of the root equations alone (core-17's list) for comparison."""
    FLIP[point] = flip
    sy = shift_system(point, flip, key)
    a = sy["rows"] + sy["o6"]
    c = sy["rhs"] + [(-6 * x) % 12 for x in sy["chi6"]]
    sols = _solve_mod(a, c, 12)
    n6 = _count_mod(sy["rows"], [x // 2 for x in sy["rhs"]], 6)   # core-17's list, counted
    return {"solutions": sols, "n_den6_roots_only": n6,
            "n_den6_order6": sum(1 for x in sols if all(t % 2 == 0 for t in x)),
            "lift12": sy["lift12"]}


_ORIG: dict = {}


def use_mod12() -> None:
    """Make core_seventeen read `which = (flip, i)` as the i-th shift_candidates solution
    (beta = x / 12); shift_sublattice accepts denominator 12."""
    from strings4d import core_seventeen as c17

    if "frame" in _ORIG:
        return
    _ORIG["frame"], _ORIG["shift_sublattice"] = c17.frame, c17.shift_sublattice

    @cache
    def frame(point, key=c17.KEY, which=(0, 0)):
        FLIP[point] = which[0]
        base = dict(_ORIG["frame"](point, key, (which[0], 0)))
        x = shift_candidates(point, which[0], key)["solutions"][which[1]]
        base["beta"] = tuple(F(t, 12) for t in x)
        return base

    @cache
    def shift_sublattice(point, key=c17.KEY, which=(0, 0)):
        from strings4d.lattice_lift import integer_kernel
        from strings4d.leech import _int_row_reduce

        fr = frame(point, key, which)
        f, beta = fr["f"], fr["beta"]
        r = f.shape[0]
        ker = integer_kernel(sp.Matrix([int(12 * x) for x in beta] + [-12]))
        h, _, rank = _int_row_reduce(np.array([[int(x) for x in row]
                                               for row in ker[:, :r].tolist()], dtype=object))
        assert rank == r
        mbasis = sp.Matrix(h[:rank]) * f
        order = max(x.denominator for x in beta) if any(beta) else 1
        rep = None
        if order > 1:   # a vector of I_1 with beta = 1/order (the beta_i generate (1/order)Z)
            for coeffs in itertools.product(range(order), repeat=r):
                if sum((c * b for c, b in zip(coeffs, beta, strict=True)), F(0)) % 1 \
                        == F(1, order):
                    rep = sum((c * f.row(i) for i, c in enumerate(coeffs)), sp.zeros(1, f.cols))
                    break
            assert rep is not None and c17._beta_of(fr, [int(x) for x in rep]) == F(1, order)
        reps = [(sp.zeros(1, f.shape[1]) if rep is None else t * rep, F(t, order))
                for t in range(order)]
        return {"basis": mbasis, "fqm": c17.FQM(mbasis, fr["gram"]), "reps": reps,
                "order": order}

    c17.frame, c17.shift_sublattice = frame, shift_sublattice


def candidate_checks(name: str, which: tuple, require_const0: bool = False) -> dict:
    """core_thirtytwo.build_class_point's checks on one (flip, mod-12 solution) frame, after the
    lattice level-matching test. require_const0: also demand c = 6 (w^2/2 + E_L) = 0 mod 1 in
    theta and theta^5 (= 6 E_R, the value of every frame with populated twisted sectors: R800).
    Returns the status and, when consistent, the frozen spectrum."""
    import json
    import tempfile
    from collections import Counter

    from strings4d import core_seventeen as c17
    from strings4d import core_thirtytwo as m32
    from strings4d import core_twenty as ct
    from strings4d import core_twentyseven as c27

    assert "frame" in _ORIG and "shift_frame" in _ORIG, "call use_all_automorphisms, use_mod12"
    x = shift_candidates(name, which[0])["solutions"][which[1]]
    assert c17.frame(name, c27.KEY, which)["beta"] == tuple(F(t, 12) for t in x)
    try:
        lm = {k: level_match(name, k, which) for k in (1, 5)}
    except AssertionError as e:
        return {"status": "frame-assert", "why": repr(e)[:160]}
    if not all(v["uniform"] for v in lm.values()):
        return {"status": "not-level-matched", "level": lm}
    if require_const0 and any(v["const"] != "0" for v in lm.values()):
        return {"status": "level-constant", "level": lm}
    try:
        empty = [k for k in (1, 2) if not c17.n0_new(name, k, c27.KEY, which)]
        chk = m32.frame_checks(name, which)
    except AssertionError as e:
        return {"status": "non-integer", "why": repr(e)[:160], "level": lm}
    if not chk["integer"]:
        return {"status": "non-integer", "level": lm}
    try:
        d = c27.build_point(name, which)
    except AssertionError as e:
        return {"status": "build-assert", "why": repr(e)[:160]}
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
        json.dump(d, fh)
    ct.use_data(fh.name)
    pb = ct.point_b()
    an = ct.anomalous()
    cub = m32._cubic_anomalies(pb, ct)
    chk.update(central=bool(an["central"]), norm=str(an["norm"]), level=lm,
               cubic_zero=all(x == 0 for x in cub), empty_sectors=empty,
               sectors=dict(Counter(str(t) for _, t, _ in pb["states"])))
    if not (chk["central"] and chk["cubic_zero"]):
        return {"status": "inconsistent", "checks": chk,
                "why": f"central={chk['central']} cubic_zero={chk['cubic_zero']}"}
    return {"status": "consistent", "checks": chk, "point": d}


# ------------------------------------------- c107: every diagram automorphism of g_L (R802)


def _diagram_automorphisms(cm: np.ndarray, limit: int = 5000) -> list:
    """Permutations p of the nodes with cm[p[i], p[j]] = cm[i, j] (backtracking)."""
    n = len(cm)
    out: list = []

    def rec(img):
        if len(out) >= limit:
            return
        i = len(img)
        if i == n:
            out.append(tuple(img))
            return
        for j in range(n):
            if j in img or cm[j, j] != cm[i, i]:
                continue
            if all(cm[j, img[t]] == cm[i, t] and cm[img[t], j] == cm[t, i] for t in range(i)):
                img.append(j)
                rec(img)
                img.pop()

    rec([])
    return out


@cache
def shift_frame_all(point: str, key: tuple = (2, 2, 2, 2), flip: int = 0) -> dict:
    """core_seventeen.shift_frame with the iota ambiguity enlarged from {-1 on each simple
    factor} to EVERY automorphism of the Dynkin diagram of g_L (D4 triality and the spinor swap
    of D_2n, and permutations of isomorphic factors, are not of the form -1 up to Weyl). Weyl
    elements are lattice automorphisms, so the integrality of Phi depends only on the outer
    class: this list is exhaustive for integrality."""
    from strings4d import core_seventeen as c17
    from strings4d import core_sixteen as c16

    mod = c16.instance(point)
    mb = mod.model_basis(key)
    gm, g = mb["gram"], mb["g"]
    fd = c17.frame_data(point, key)
    im = c17.iota_match(point, key)
    lr = c17.lattice_roots(point, key)
    gr = mod.gepner_roots(key)
    kl = gr["basis"]
    klf = np.array(kl.tolist(), dtype=float)
    nh = kl.shape[0]
    hp = fd["hp"]
    zc = c17._null(fd["alpha"])
    zv = (hp @ zc)[:nh]
    src = np.hstack([fd["coroot"][im["simple"]].T, zc])
    rootc = np.linalg.lstsq(klf.T, lr["array"].T.astype(float), rcond=None)[0]
    dst = np.hstack([rootc[:, im["assign"]], zv])
    jm0 = dst @ np.linalg.inv(src)
    pr = mod.gepner_planes(key)
    p = sp.Matrix.vstack(kl, pr)
    pinv = p.inv()
    glf = np.array(gr["gram"].tolist(), dtype=float)
    simple = list(im["assign"])
    cm = np.array([[int(lr["ip"][a, b]) for b in simple] for a in simple])
    rs = rootc[:, simple]
    proj = np.linalg.inv(rs.T @ glf @ rs) @ rs.T @ glf
    found = []
    for perm in _diagram_automorphisms(cm):
        dl = np.eye(nh) + (rs[:, list(perm)] - rs) @ proj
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
            found.append((perm, dl, jm, phi))
    assert found, "Phi not integral for any diagram automorphism"
    perm, dl, jm, phi = found[flip]
    assert phi * gm * phi.T == gm
    assert phi**6 == sp.eye(phi.shape[0]) and phi**3 != sp.eye(phi.shape[0])
    ra = lr["array"]
    phin = np.array(phi.tolist(), dtype=np.int64)
    idx = {tuple(r): i for i, r in enumerate(lr["roots"])}
    img = np.rint((dl @ rootc).T @ klf).astype(np.int64)     # delta(root) in Gamma coordinates
    m = [idx[tuple(int(x) for x in img[i])] for i in im["map"]]
    for j, k in enumerate(fd["perm"]):
        assert idx[tuple(int(x) for x in ra[m[j]] @ phin)] == m[k]
    return {"phi": phi, "jm": jm, "kl": kl, "planes": pr, "flips": [],
            "choices": [f[0] for f in found], "choice": perm, "map": m}


FLIP: dict = {}   # point -> the automorphism index in use (core-17 keeps one fixed lattice)


@cache
def _fixed_lattice_flip(point: str, key: tuple, flip: int) -> dict:
    from strings4d import core_seventeen as c17
    from strings4d import core_sixteen as c16
    from strings4d.lattice_lift import integer_kernel

    gm = c16.instance(point).model_basis(key)["gram"]
    phi = c17.shift_frame(point, key, flip)["phi"]
    i1 = integer_kernel(phi - sp.eye(phi.shape[0]))
    gi = i1 * gm * i1.T
    return {"basis": i1, "gram": gi, "det": int(gi.det()), "rank": i1.shape[0]}


def use_all_automorphisms() -> None:
    """Route core_seventeen.shift_frame through shift_frame_all, and make fixed_lattice follow
    the automorphism in use (FLIP[point]; a different outer class gives a different Phi and in
    general a different I_1, which core_seventeen.fixed_lattice, tied to flip 0, ignores)."""
    from strings4d import core_seventeen as c17

    if "shift_frame" in _ORIG:
        return
    _ORIG["shift_frame"], _ORIG["fixed_lattice"] = c17.shift_frame, c17.fixed_lattice
    c17.shift_frame = shift_frame_all

    def fixed_lattice(point, key=c17.KEY):
        return _fixed_lattice_flip(point, key, FLIP.get(point, 0))

    c17.fixed_lattice = fixed_lattice


# ------------------------------------------------------------ level matching on the lattice


def level_match(point: str, k: int, which: tuple, key: tuple = (2, 2, 2, 2)) -> dict:
    """T^6 on the whole theta^k sector (gcd(k, 6) = 1): its momenta are P in I_k* + w_k (Narain
    norm of Gamma), so 6 (L0 - L0bar) = 6 (P^2 / 2 + E_L - E_R + N_L - N_R) with N in (1/6)Z.
    Level matching needs q(P) = 6 P^2 / 2 mod 1 constant on the coset: 6 l.m in Z on I_k* and
    6 (w . l + l^2 / 2) in Z on a basis l of I_k*. Returns that test and the constant
    c = 6 (w^2 / 2 + E_L) mod 1, which must equal 6 E_R mod 1 (shift independent) in every
    level-matched frame of the same Phi."""
    from strings4d import core_seventeen as c17
    from strings4d.lattice_lift import StandardLift, integer_kernel

    fr = c17.frame(point, key, which)
    phi, gm = fr["phi"], fr["gram"]
    n = phi.shape[0]
    ik = integer_kernel(phi**k - sp.eye(n))
    gi = ik * gm * ik.T
    lift = StandardLift(phi, gm)
    phin = np.array(phi.tolist(), dtype=np.int64)
    theta = []
    for row in ik.tolist():
        a = np.array([int(x) for x in row], dtype=np.int64)
        s, w = np.zeros_like(a), a.copy()
        for _ in range(k):
            s, w = s + w, w @ phin
        theta.append((F(lift.power_sign(a, k), 2) + c17._beta_of(fr, s.tolist())) % 1)
    dual = gi.inv() * ik
    wk = sp.Matrix([[sp.Rational(t.numerator, t.denominator) for t in theta]]) * dual
    dg = dual * gm * dual.T
    wl = wk * gm * dual.T
    six = sp.Integer(6)
    pair_ok = all((six * dg[i, j]).is_integer for i in range(dg.rows) for j in range(dg.cols))
    lin_ok = all((six * (wl[0, i] + dg[i, i] / 2)).is_integer for i in range(dg.rows))
    const = (six * ((wk * gm * wk.T)[0] / 2 + sp.Rational(str(c17.vacuum_left(fr, k))))) % 1
    return {"uniform": bool(pair_ok and lin_ok), "pair": bool(pair_ok), "linear": bool(lin_ok),
            "const": str(const)}
