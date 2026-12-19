"""R520-: level-one colour in the Z6-II forms, string thresholds and running (core-26).

Author: opus-5.5-high (2026-12-16). Note: notes/core-26.md. Only the primes 2 and 3.

core-24 (R480-R483) found that the chiral su(3)_B of the balanced form 1^7 2^-5 3^-5 6^7 sits at
level 2 and gives alpha_s(M_Z) ~ 0.011, ten times too small. Here:

Part A (R520-R521): a census of rational right planes of the Z6-II forms (core_twelve models,
core_nine.REALIZED) beyond the Gepner point. The right six-plane is one g-stable negative plane in
each of B6 (g = zeta_6), B3 (g = omega) and B2 (g = -1). For each point we compute the root system
of Gamma_L = Gamma ∩ (right planes)^perp, the action of g on its simple components and, for
every g-orbit of components, the fixed subalgebra of sigma^m on one component (m the orbit
length) with the Dynkin index of each simple factor; the level of the factor in g0 is m times
that index. A "level-one colour" is an su(3) factor of g0 with level 1.

Conventions as core_twelve: lattice vectors are rows, g acts by x -> x g; sigma(e^a) =
(-1)^{q(a)} e^{a g} (standard lift), cocycle eps(a, b) = (-1)^{a U b}.
"""

from __future__ import annotations

import itertools
from collections import Counter
from fractions import Fraction
from functools import cache

import numpy as np
import sympy as sp

from strings4d import core_twelve as ct

F = Fraction
BALANCED = (7, -5, -5, 7)
TOL = 1e-7


# ------------------------------------------------------------------ the model and its blocks


@cache
def _gm(key: tuple) -> np.ndarray:
    return np.array([[int(x) for x in r] for r in ct.model_basis(key)["gram"].tolist()],
                    dtype=np.int64)


@cache
def _g(key: tuple) -> np.ndarray:
    return np.array([[int(x) for x in r] for r in ct.model_basis(key)["g"].tolist()],
                    dtype=np.int64)


@cache
def block(blk: str, key: tuple = BALANCED) -> dict:
    """Saturated block K = Gamma ∩ (blk)_Q of a Z6-II model: rows (Gamma coordinates), Gram, g
    (x -> x g in K coordinates) and an integer majorant (atom majorant, negative atoms
    flipped, times maj_den)."""
    from strings4d.core_nine import atom
    from strings4d.lattice_lift import integer_kernel

    mb = ct.model_basis(key)
    gm, basis, g = mb["gram"], mb["basis"], mb["g"]
    n = gm.shape[0]
    o, s = mb["offsets"][blk], mb["sizes"][blk]
    cols = [i for i in range(n) if not o <= i < o + s]
    sub = basis[:, cols]
    den = 1
    for v in sub:
        den = int(np.lcm(den, sp.Rational(v).q))
    kb = integer_kernel(sub * den)
    gram = kb * gm * kb.T
    img = kb * g
    gk = (img * gm * kb.T) * gram.inv()
    assert all(x.is_integer for x in gk) and gk * kb == img
    sizes = [atom(nm)[0].shape[0] for nm in ct._choice(key)[blk]]
    bg = mb["block_gram"][o:o + s, o:o + s]
    maj = sp.Matrix(bg)
    p = 0
    for sz in sizes:
        sb = bg[p:p + sz, p:p + sz]
        if all(e < 0 for e in sb.eigenvals()):
            maj[p:p + sz, p:p + sz] = -sb
        p += sz
    a = kb * basis[:, o:o + s]
    mk = a * maj * a.T
    mden = 1
    for v in mk:
        mden = int(np.lcm(mden, sp.Rational(v).q))
    return {"rows": np.array(kb.tolist(), dtype=np.int64),
            "gram": np.array(gram.tolist(), dtype=np.int64),
            "g": np.array(gk.tolist(), dtype=np.int64),
            "maj": np.array((mk * mden).tolist(), dtype=np.int64), "maj_den": mden,
            "det": int(gram.det())}


def _rowkey(rows: np.ndarray) -> tuple:
    return tuple(map(tuple, sp.Matrix(rows.tolist()).rref()[0].tolist()))


def _short(blk: str, key: tuple, maj_bound: int) -> np.ndarray:
    from strings4d.leech import short_vectors

    b = block(blk, key)
    vs = [v for v in short_vectors(b["maj"].tolist(), maj_bound * b["maj_den"]) if any(v)]
    return np.array(vs, dtype=np.int64).reshape(-1, b["gram"].shape[0])


@cache
def rotation_lines(blk: str, key: tuple = BALANCED, norms: tuple = (-2, -4, -6),
                   maj_bound: int = 12) -> list[tuple]:
    """g-stable negative 2-planes span(v, vg) of B6 (60 degrees) or B3 (120 degrees) with
    v^2 in norms and majorant(v) <= maj_bound; deduplicated. (v^2, rows in block coords)."""
    b = block(blk, key)
    gi, ri = b["gram"], b["g"]
    vs = _short(blk, key, maj_bound)
    if not len(vs):
        return []
    nn = np.einsum("ij,jk,ik->i", vs, gi, vs)
    vg = vs @ ri
    ng = np.einsum("ij,jk,ik->i", vs, gi, vg)
    want = nn if blk == "B6" else -nn  # 2 v.vg = v^2 (60 deg) or -v^2 (120 deg)
    out, seen = [], set()
    for i in np.nonzero(np.isin(nn, norms) & (2 * ng == want))[0]:
        rows = np.array([vs[i], vg[i]])
        kk = _rowkey(rows)
        if kk not in seen:
            seen.add(kk)
            out.append((int(nn[i]), tuple(map(tuple, rows.tolist()))))
    return sorted(out)


@cache
def b2_planes(key: tuple = BALANCED, norms: tuple = (-2, -4, -6), maj_bound: int = 12,
              max_ip: int = 3) -> list[tuple]:
    """Negative-definite 2-planes span(a, b) of B2 (g = -1: every plane is stable), a^2, b^2 in
    norms, |a.b| <= max_ip; deduplicated by row space. (det, rows in block coords)."""
    b = block("B2", key)
    gi = b["gram"]
    vs = _short("B2", key, maj_bound)
    nn = np.einsum("ij,jk,ik->i", vs, gi, vs)
    vs = vs[np.isin(nn, norms)]
    nn = np.einsum("ij,jk,ik->i", vs, gi, vs)
    ip = vs @ gi @ vs.T
    out, seen = [], set()
    for i, j in itertools.combinations(range(len(vs)), 2):
        if abs(ip[i, j]) > max_ip or nn[i] * nn[j] - ip[i, j] ** 2 <= 0:
            continue
        rows = np.array([vs[i], vs[j]])
        kk = _rowkey(rows)
        if kk not in seen:
            seen.add(kk)
            out.append((int(nn[i] * nn[j] - ip[i, j] ** 2), tuple(map(tuple, rows.tolist()))))
    return sorted(out)


@cache
def gepner_block_planes(key: tuple = BALANCED) -> dict:
    """The Gepner-point A2(-1) of each right block, in block coordinates."""
    gp = np.array(ct.gepner_planes(key).tolist(), dtype=object)
    out = {}
    for i, blk in enumerate(("B6", "B3", "B2")):
        rows = block(blk, key)["rows"].astype(object)
        x = gp[2 * i:2 * i + 2]
        sol = sp.Matrix(rows.tolist()).T.solve_least_squares(sp.Matrix(x.tolist()).T).T
        assert all(v.is_integer for v in sol)
        out[blk] = tuple(map(tuple, np.array(sol.tolist(), dtype=np.int64).tolist()))
    return out


def plane_rows(planes: dict, key: tuple = BALANCED) -> np.ndarray:
    """Gamma rows of the right six-plane from block-coordinate rows {B6, B3, B2}."""
    return np.vstack([np.array(planes[b], dtype=np.int64) @ block(b, key)["rows"]
                      for b in ("B6", "B3", "B2")])


# --------------------------------------------------------------------- Gamma_L and its roots


def left_roots(rows: np.ndarray, key: tuple = BALANCED) -> dict:
    """Roots of Gamma_L = Gamma ∩ rows^perp (Gamma coordinates), their simple components, det."""
    from strings4d.core_seventeen import _lll_int
    from strings4d.lattice_lift import integer_kernel
    from strings4d.leech import short_vectors

    gm = _gm(key).astype(object)
    kk = integer_kernel(sp.Matrix(gm.dot(rows.astype(object).T).tolist()))
    basis = np.array(kk.tolist(), dtype=object)
    gl = basis.dot(gm).dot(basis.T)
    t = _lll_int(gl)
    red = t.dot(gl).dot(t.T)
    tb = t.dot(basis)
    det = int(sp.Matrix(red.tolist()).det())
    vecs = np.array([v for v in short_vectors(red.astype(float).tolist(), 2.5) if any(v)],
                    dtype=np.int64).reshape(-1, red.shape[0])
    redi = red.astype(np.int64)
    if len(vecs):
        vecs = vecs[np.einsum("ij,jk,ik->i", vecs, redi, vecs) == 2]
    roots = (vecs.astype(object).dot(tb)).astype(np.int64) if len(vecs) else vecs
    comp = _components(roots, _gm(key))
    return {"roots": roots, "comp": comp, "det": det, "basis": tb.astype(np.int64)}


def _components(roots: np.ndarray, gm: np.ndarray) -> list[int]:
    if not len(roots):
        return []
    ip = roots @ gm @ roots.T
    comp = [-1] * len(roots)
    c = 0
    for i in range(len(roots)):
        if comp[i] >= 0:
            continue
        st = [i]
        comp[i] = c
        while st:
            a = st.pop()
            for j in np.nonzero(ip[a])[0]:
                if comp[j] < 0:
                    comp[j] = c
                    st.append(int(j))
        c += 1
    return comp


def _ade(nr: int, r: int) -> str:
    if nr == r * (r + 1):
        return f"A{r}"
    if r >= 4 and nr == 2 * r * (r - 1):
        return f"D{r}"
    return {72: "E6", 126: "E7", 240: "E8"}[nr]


def root_name(lr: dict) -> str:
    comp = lr["comp"]
    if not comp:
        return "-"
    out = []
    for c in sorted(set(comp)):
        idx = [i for i, x in enumerate(comp) if x == c]
        r = np.linalg.matrix_rank(lr["roots"][idx].astype(float))
        out.append(_ade(len(idx), int(r)))
    cnt = Counter(out)
    return " + ".join(f"{k}^{v}" if v > 1 else k for k, v in sorted(cnt.items()))


# ----------------------------------------------------- g0 factor by factor, with its levels


def _orbits(lr: dict, key: tuple) -> list[list[int]]:
    """g-orbits of the simple components of Gamma_L (lists of component labels)."""
    roots, comp = lr["roots"], lr["comp"]
    if not comp:
        return []
    idx = {tuple(a): i for i, a in enumerate(roots.tolist())}
    img = roots @ _g(key)
    perm = {}
    for i, a in enumerate(img.tolist()):
        perm.setdefault(comp[i], comp[idx[tuple(a)]])
    seen, out = set(), []
    for c in sorted(set(comp)):
        if c in seen:
            continue
        orb, x = [c], perm[c]
        while x != c:
            orb.append(x)
            x = perm[x]
        seen |= set(orb)
        out.append(orb)
    return out


def component_fixed(lr: dict, c: int, m: int, key: tuple = BALANCED, seed: int = 7) -> list:
    """Simple factors of the fixed subalgebra of sigma^m on the simple ideal of component c
    (g^m maps c to itself), with the Dynkin index of each factor in that ideal:
    [(type, index), ...] and the number of fixed abelian directions."""
    from strings4d.lattice_lift import StandardLift

    gm = _gm(key)
    g = _g(key)
    allr = lr["roots"]
    ids = [i for i, x in enumerate(lr["comp"]) if x == c]
    roots = allr[ids]
    nr = len(roots)
    idx = {tuple(a): i for i, a in enumerate(roots.tolist())}
    # Cartan basis: r independent roots
    bas = []
    for a in roots:
        if np.linalg.matrix_rank(np.array(bas + [a], dtype=float)) > len(bas):
            bas.append(a)
    bas = np.array(bas, dtype=np.int64)
    r = len(bas)
    gb = (bas @ gm @ bas.T).astype(float)
    coords = np.linalg.solve(gb, (bas @ gm @ roots.T).astype(float)).T  # root in basis coords
    n = r + nr
    u = np.triu(gm, 1) + np.diag(np.diag(gm) // 2)
    ad = np.zeros((n, n, n))
    hdot = (bas @ gm @ roots.T).astype(float)  # [h_i, e^a] = (b_i . a) e^a
    for i in range(r):
        for j in range(nr):
            ad[i, r + j, r + j] = hdot[i, j]
    sums = roots[:, None, :] + roots[None, :, :]
    for j in range(nr):
        for i in range(r):
            ad[r + j, r + j, i] = -hdot[i, j]
        epsrow = (-1) ** ((roots[j] @ u @ roots.T) % 2)
        for k in range(nr):
            s = tuple(sums[j, k].tolist())
            if s in idx:
                ad[r + j, r + idx[s], r + k] = epsrow[k]
            elif not any(s):
                ad[r + j, :r, r + k] = epsrow[k] * coords[j]
    # sigma^m
    lift = StandardLift(sp.Matrix(g.tolist()), sp.Matrix(gm.tolist()))
    sig = np.zeros((n, n))
    gmb = bas @ np.linalg.matrix_power(g, m)
    sig[:r, :r] = np.linalg.solve(gb, (bas @ gm @ gmb.T).astype(float))
    for j, a in enumerate(roots):
        sgn, x = 0, a
        for _ in range(m):
            sgn += lift.q(x)
            x = x @ g
        sig[r + idx[tuple(x.tolist())], r + j] = (-1) ** sgn
    fix = _null(sig - np.eye(n))
    dim = fix.shape[1]
    rng = np.random.default_rng(seed)
    x = fix @ rng.normal(size=dim)
    adx = np.tensordot(x, ad, axes=(0, 0))
    m0 = np.linalg.lstsq(fix, adx @ fix, rcond=None)[0]
    w, v = np.linalg.eig(m0)
    cart = fix @ v[:, np.abs(w) < TOL]
    rootv = fix @ v[:, np.abs(w) >= TOL]
    adc = [np.tensordot(cart[:, i], ad, axes=(0, 0)) for i in range(cart.shape[1])]
    alphas = np.array([[np.vdot(y, a @ y) / np.vdot(y, y) for a in adc] for y in rootv.T])
    hc = nr / r
    comps = _alpha_components(alphas)
    out = []
    for cm in comps:
        lvs = []
        for j in cm:
            neg = int(np.argmin(np.linalg.norm(alphas + alphas[j], axis=1)))
            h = np.tensordot(rootv[:, j], ad, axes=(0, 0)) @ rootv[:, neg]
            hcf = np.linalg.lstsq(cart, h, rcond=None)[0]
            h = h * 2 / (alphas[j] @ hcf)
            ah = np.tensordot(h, ad, axes=(0, 0))
            lvs.append((np.trace(ah @ ah) / (2 * hc)).real / 2)
        lv = min(lvs)
        nlong = sum(1 for z in lvs if abs(z - lv) < 1e-5)
        rank = int(np.linalg.matrix_rank(alphas[cm], tol=1e-6))
        out.append((_g0_type(len(cm), rank, nlong), round(lv, 4)))
    u1 = cart.shape[1] - sum(_rank_of(t) for t, _ in out)
    return sorted(out), u1


def _rank_of(t: str) -> int:
    import re

    nm, num = re.match(r"([a-z]+)\(?(\d+)\)?", t).groups()
    num = int(num)
    return {"su": num - 1, "sp": num // 2, "so": num // 2}.get(nm, num)


def _null(m: np.ndarray) -> np.ndarray:
    _, s, vt = np.linalg.svd(m)
    return vt[np.sum(s > 1e-8):].conj().T


def _alpha_components(alphas: np.ndarray) -> list[list[int]]:
    nroot = len(alphas)

    def isroot(vec):
        return np.min(np.linalg.norm(alphas - vec, axis=1)) < 1e-6

    seen, comps = set(), []
    for i in range(nroot):
        if i in seen:
            continue
        st, cm = [i], {i}
        while st:
            a = st.pop()
            for j in range(nroot):
                if j not in cm and (np.linalg.norm(alphas[a] + alphas[j]) < 1e-6
                                    or isroot(alphas[a] + alphas[j])):
                    cm.add(j)
                    st.append(j)
        seen |= cm
        comps.append(sorted(cm))
    return comps


def _g0_type(nroots: int, rank: int, nlong: int) -> str:
    if nroots == rank * (rank + 1) and nlong == nroots:
        return f"su({rank + 1})"
    if nroots == 2 * rank * rank:
        if rank == 2:
            return "sp(4)"
        return f"sp({2 * rank})" if nlong == 2 * rank else f"so({2 * rank + 1})"
    if nroots == 2 * rank * (rank - 1):
        return f"so({2 * rank})"
    return {(72, 6): "e6", (126, 7): "e7", (240, 8): "e8", (12, 2): "g2", (48, 4): "f4"}[
        (nroots, rank)]


def g0_levels(lr: dict, key: tuple = BALANCED) -> dict:
    """g0 simple factors with levels (orbit length x Dynkin index), from the root system."""
    out, per = [], []
    for orb in _orbits(lr, key):
        m = len(orb)
        fs, u1 = component_fixed(lr, orb[0], m, key)
        fac = [(t, round(m * lv, 4)) for t, lv in fs]
        out += fac
        per.append((m, fac, u1))
    return {"factors": sorted(out), "orbits": per}


# ------------------------------------------------------------------------------- the census


def orbit_signature(lr: dict, key: tuple = BALANCED) -> tuple:
    """(root-system name, sorted (component type, orbit length)) -- a cheap class label."""
    roots, comp = lr["roots"], lr["comp"]
    sig = []
    for orb in _orbits(lr, key):
        idx = [i for i, x in enumerate(comp) if x == orb[0]]
        r = np.linalg.matrix_rank(roots[idx].astype(float))
        sig.append((_ade(len(idx), int(r)), len(orb)))
    return root_name(lr), tuple(sorted(sig))


def has_level_one_su3(g0: dict) -> bool:
    return any(t == "su(3)" and abs(lv - 1) < 1e-4 for t, lv in g0["factors"])


def scan_points(points, key: tuple = BALANCED, classes: dict | None = None) -> dict:
    """Census over points {B6, B3, B2: block rows}: class signature -> {count, rep, g0}."""
    classes = {} if classes is None else classes
    for pl in points:
        lr = left_roots(plane_rows(pl, key), key)
        sig = orbit_signature(lr, key)
        if sig not in classes:
            classes[sig] = {"count": 0, "rep": pl, "det": lr["det"], "g0": g0_levels(lr, key)}
        classes[sig]["count"] += 1
    return classes


def one_block_points(blk: str, key: tuple = BALANCED, **kw) -> list[dict]:
    """Points where only the plane of one block moves (the others at the Gepner A2(-1))."""
    base = gepner_block_planes(key)
    cands = b2_planes(key, **kw) if blk == "B2" else rotation_lines(blk, key, **kw)
    return [{**base, blk: rows} for _, rows in cands]


# ------------------------------------------- the spectrum at a new point (Kac frame, core-14)

POINTS: dict[str, dict] = {}


# away from the Gepner point the h-root vectors of conjugation_character are found to ~1e-7
TOL_PATCH = (("assert np.linalg.norm(vv - c * rv[:, jj]) < 1e-8",
              "assert np.linalg.norm(vv - c * rv[:, jj]) < 1e-5"),)


def _fresh(name: str, patches: tuple = ()):
    """A private copy of a module (own caches), optionally with textual source patches."""
    import importlib.util
    import types

    spec = importlib.util.find_spec(name)
    src = spec.loader.get_source(name)
    for a, b in patches:
        assert a in src
        src = src.replace(a, b)
    mod = types.ModuleType(name)
    mod.__file__ = spec.origin
    exec(compile(src, spec.origin, "exec"), mod.__dict__)
    return mod


@cache
def point_modules(point: str, key: tuple = BALANCED) -> tuple:
    """Private copies of core_twelve and core_fourteen whose 'Gepner planes' are the right
    planes of POINTS[point] ({B6, B3, B2: block rows}); the shift chi is recomputed there
    (core_fourteen.conjugation_character). Returns (ct, c14)."""
    rows = plane_rows(POINTS[point], key)
    m12 = _fresh("strings4d.core_twelve")
    m12.gepner_planes = cache(lambda key=key: sp.Matrix(rows.tolist()))
    m14 = _fresh("strings4d.core_fourteen", TOL_PATCH)
    m14.ct = m12
    m14.CHI = {}
    return m12, m14


# ------------------------------------------------ Part B: N = 2 sectors and DKL thresholds
#
# The Z6-II twist v = (1/6, 1/3, -1/2) has two N = 2 subgroups: G_3 = <g^2> (Z3, fixes the B2
# plane) and G_2 = <g^3> (Z2, fixes the B3 plane). The N = 2 beta coefficient of a factor a of
# g0 in the orbifold by G_i (Dixon-Kaplunovsky-Louis) is
#   untwisted: -2 T(g_L^{sigma^d = 1}) + T(chiral partners): for G_3, + T(g_w) + T(g_w^2);
#              for G_2, + 2 T(g_{-1});
#   twisted:   theta^2 + theta^4 (G_3): 2 Tr_{T_2}(H^2)/4; theta^3 (G_2): Tr_{T_3}(H^2)/4,
# with T(R) = Tr_R(H^2)/4 for the coroot H of a long root (T(fundamental of su(n)) = 1/2).
# sigma^k acts on the ground states of its own twisted sector by a scalar, so all of T_k
# survives the G_i projection (with the right-moving partner of the fixed plane).


def _coroots(key: tuple = BALANCED) -> dict:
    """Coroot H (alpha(H) = 2, a long root) of every simple factor of g0 at the Gepner point
    (core_twelve gauge_algebra order), as a vector of the current algebra."""
    ga = ct.gauge_algebra(key)
    ads = np.array(ct.fixed_subalgebra(key)["ads"])
    al, rv, cart = ga["alphas"], ga["rootvec"], ga["cartan"]
    out = {}
    for n_, comp in enumerate(ga["comps"]):
        best = None
        for j in comp:
            neg = int(np.argmin(np.linalg.norm(al + al[j], axis=1)))
            h = np.tensordot(rv[:, j], ads, axes=(0, 0)) @ rv[:, neg]
            hc = np.linalg.lstsq(cart, h, rcond=None)[0]
            h = h * 2 / (al[j] @ hc)
            nrm = np.linalg.norm(h)
            if best is None or nrm < best[0] - 1e-9:
                best = (nrm, h)
        out[n_] = best[1]
    return out


def factor_names(key: tuple = BALANCED) -> dict:
    """Names of the su(3) and su(2) factors used in core-21/24: 'su3_A', 'su3_B' (core_twentyone
    _su3_simple) and 'su2_7' (the su(2) of the untwisted (3bar, 2) with su(3)_B)."""
    from strings4d import core_twentyone as c21

    ga = ct.gauge_algebra(key)
    nh = ct.current_algebra(key)["nh"]
    names = {}
    for n_, comp in enumerate(ga["comps"]):
        if len(comp) == 6:
            supp = int(np.sum(np.max(np.abs(ga["rootvec"][nh:, comp]), axis=1) > 1e-8))
            names[n_] = "su3_A" if supp == 12 else "su3_B"
    bif = c21.bifundamentals_chi_free(key, theta=False)["untwisted"]
    b = next(i for i, v in names.items() if v == "su3_B")
    for (_, fx, _, fy) in bif:
        if fx == b:
            names[fy] = "su2_7"
    return names


@cache
def n2_betas(key: tuple = BALANCED) -> dict:
    """N = 2 beta coefficients b_a^{N=2, G_i} (i = 3: <g^2>, fixed B2 plane; i = 2: <g^3>,
    fixed B3 plane) of every simple factor of g0 at the Gepner point, split into untwisted and
    twisted parts. Exact rationals (floating point traces rounded to 1/4)."""
    from strings4d import core_twentyone as c21

    ca = ct.current_algebra(key)
    ads = np.array(ct.fixed_subalgebra(key)["ads"])
    sig = ca["sigma"]
    w, v = np.linalg.eig(sig)
    vi = np.linalg.inv(v)
    tw = {k: c21.twisted_ground(k, key) for k in (2, 3)}
    names = factor_names(key)
    out = {}
    for n_, h in _coroots(key).items():
        adh = np.tensordot(h, ads, axes=(0, 0))
        diag = np.einsum("ij,jk,ki->i", vi, adh @ adh, v).real / 4  # T per sigma eigenvector

        def t_of(pred, diag=diag):
            return F(round(4 * float(np.sum(diag[[pred(x) for x in w]])))) / 4
        t1_3 = t_of(lambda x: abs(x ** 2 - 1) < 1e-6)
        tw_3 = t_of(lambda x: abs(x ** 2 - np.exp(2j * np.pi / 3)) < 1e-6)
        tw2_3 = t_of(lambda x: abs(x ** 2 - np.exp(-2j * np.pi / 3)) < 1e-6)
        tp_2 = t_of(lambda x: abs(x ** 3 - 1) < 1e-6)
        tm_2 = t_of(lambda x: abs(x ** 3 + 1) < 1e-6)
        zt = {k: tw[k].zero_mode(h) for k in (2, 3)}
        tt = {k: F(round(float(np.trace(zt[k] @ zt[k]).real))) / 4 for k in (2, 3)}
        u3, u2 = -2 * t1_3 + tw_3 + tw2_3, -2 * tp_2 + 2 * tm_2
        out[names.get(n_, f"f{n_}")] = {
            "G3": {"untwisted": u3, "twisted": 2 * tt[2], "b": u3 + 2 * tt[2]},
            "G2": {"untwisted": u2, "twisted": tt[3], "b": u2 + tt[3]},
            "T_gL": t1_3 + tw_3 + tw2_3}
    return out


RHO = complex(-0.5, 3 ** 0.5 / 2)
SECTOR_WEIGHT = {"G3": F(1, 2), "G2": F(1, 3)}  # |G_i| / |G|


def eta(tau: complex, nmax: int = 400) -> complex:
    q = np.exp(2j * np.pi * tau)
    n = np.arange(1, nmax + 1)
    return np.exp(2j * np.pi * tau / 24) * np.prod(1 - q ** n)


def dkl_log(t: complex, u: complex = RHO) -> float:
    """log(Im T |eta(T)|^4 Im U |eta(U)|^4) of a (2, 2) torus (DKL)."""
    return float(np.log(t.imag * abs(eta(t)) ** 4) + np.log(u.imag * abs(eta(u)) ** 4))


def thresholds(betas: dict, t3: complex = RHO, u3: complex = RHO, t2: complex = RHO) -> dict:
    """Moduli-dependent DKL thresholds Delta_a = - sum_i (|G_i|/|G|) b_a^i log(...), with the
    fixed planes approximated by (2, 2) tori: G3 fixes the B2 plane (moduli T = t3, U = u3),
    G2 fixes the B3 plane (omega-symmetric: U = rho, T = t2). Wilson-line moduli (the left
    parts B1 + B2, B1 + B3 of the fixed lattices) are frozen. Universal constants dropped."""
    l3, l2 = dkl_log(t3, u3), dkl_log(t2, RHO)
    return {a: -float(SECTOR_WEIGHT["G3"] * v["G3"]["b"]) * l3
            - float(SECTOR_WEIGHT["G2"] * v["G2"]["b"]) * l2 for a, v in betas.items()}


# ----------------------------------------------------------- Part C: running with thresholds


def run_to_mz_thr(alpha_str_inv: float, levels: tuple, content: list, susy: bool,
                  deltas: tuple = (0.0, 0.0, 0.0), m_susy: float = 1.0e3,
                  two_loop: bool = True) -> np.ndarray:
    """core_twentyfour.run_to_mz with string thresholds: alpha_a^-1(M_s) = k_a alpha_str^-1 +
    Delta_a / 4 pi (a = Y, 2, 3; alpha_1 = 3/5 alpha_Y so Delta_1 = 3/5 Delta_Y)."""
    from strings4d import core_twentyfour as c24

    k3, k2, ky = levels
    dy, d2, d3 = deltas
    ms = np.sqrt(4 * np.pi / alpha_str_inv) * c24.KAPLUNOVSKY
    a = np.array([0.6 * (ky * alpha_str_inv + dy / (4 * np.pi)),
                  k2 * alpha_str_inv + d2 / (4 * np.pi), k3 * alpha_str_inv + d3 / (4 * np.pi)])
    t = np.log(ms)
    if susy and m_susy < ms:
        b, bb = c24.betas(chiral=content)
        a = c24._run(a, t, np.log(m_susy), b, bb, two_loop)
        a = a + c24._CG / (12 * np.pi)
        t = np.log(m_susy)
    b, bb = c24.betas(fermions=content, scalars=c24.HIGGS)
    return c24._run(a, t, np.log(c24.M_Z), b, bb, two_loop)


def predict_thr(levels: tuple, content: list, susy: bool, deltas: tuple = (0.0, 0.0, 0.0),
                two_loop: bool = True) -> dict:
    """core_twentyfour.predict with thresholds (alpha_str from alpha_em(M_Z))."""
    from strings4d import core_twentyfour as c24

    def g(ai):
        a = run_to_mz_thr(ai, levels, content, susy, deltas, two_loop=two_loop)
        return 5 / 3 * a[0] + a[1] - c24.ALPHA_EM_INV_MZ, a

    grid = np.geomspace(400.0, 1.0, 200)
    prev, lo, hi = None, None, None
    for ai in grid:
        v, _ = g(ai)
        if not np.isfinite(v):
            prev = None
            continue
        if prev is not None and (v < 0) != (prev[1] < 0):
            lo, hi = prev[0], ai
            break
        prev = (ai, v)
    if lo is None:
        return {"sin2": float("nan"), "alpha_s": float("nan"), "alpha_str_inv": float("nan")}
    vlo = g(lo)[0]
    for _ in range(60):
        mid = (lo + hi) / 2
        v, _ = g(mid)
        if np.isfinite(v) and (v < 0) == (vlo < 0):
            lo, vlo = mid, v
        else:
            hi = mid
    _, a = g(lo)
    aem = 5 / 3 * a[0] + a[1]
    return {"sin2": float(a[1] / aem),
            "alpha_s": float(1 / a[2]) if np.isfinite(a[2]) and a[2] > 0 else float("nan"),
            "alpha_str_inv": float(lo)}


def needed_delta32(content: list, susy: bool, k3: int = 2, k2: int = 1) -> float:
    """Delta_3 - (k3/k2) Delta_2 that the data ask for at M_s: 4 pi (A_3 - k3/k2 A_2), A_a the
    measured alpha_a^-1 run up to the Kaplunovsky scale with `content` (core_twentyfour)."""
    from strings4d import core_twentyfour as c24

    nl = c24.needed_levels(content, susy)
    a2 = nl["alpha2_inv"]
    return float(4 * np.pi * a2 * (nl["k3"] - k3 / k2))


# ------------------------------- chi-free spectrum at a point (core-21 machinery, R430-R431)
#
# The theta^k ground spaces T_k and the action of sigma on them depend only on (Gamma, g), not
# on the point; only the zero modes of the currents (the gauge charges) do. So the helicity
# classes chosen at the Gepner point (R431: theta^2 class of 39 states = left-handed, its
# 42-state class = right-handed (CPT of theta^4); theta^3: the 42-state class that cancels the
# su(3)_B anomaly) are the same classes at every point.


@cache
def point_c21(point: str, key: tuple = BALANCED):
    """A private core_twentyone (and core_twelve) at POINTS[point] ('gepner' = the module
    itself)."""
    from strings4d import core_twentyone as c21

    if point == "gepner":
        return c21
    rows = plane_rows(POINTS[point], key)
    m12 = _fresh("strings4d.core_twelve")
    m12.gepner_planes = cache(lambda key=key: sp.Matrix(rows.tolist()))
    m21 = _fresh("strings4d.core_twentyone")
    m21.ct = m12
    return m21


def _ground_weights(c21m, k: int, key: tuple) -> dict:
    """h0 weights of the theta^k ground states, by sigma class j (j = 0..5)."""
    ct_ = c21m.ct
    t = c21m.twisted_ground(k, key)
    sig = t.sigma_hat()
    cart = ct_.gauge_algebra(key)["cartan"]
    zc = [t.zero_mode(cart[:, i]) for i in range(cart.shape[1])]
    rng = np.random.default_rng(7)
    gen = sum((rng.normal() + 1j * rng.normal()) * z for z in zc) + 10 * np.pi * sig
    w, v = np.linalg.eig(gen)
    vi = np.linalg.inv(v)
    out: dict = {}
    for i in range(len(w)):
        mu = np.array([vi[i] @ z @ v[:, i] for z in zc])
        ev = vi[i] @ sig @ v[:, i]
        j = int(round((np.angle(ev) / (2 * np.pi)) * 6)) % 6
        assert abs(ev - np.exp(2j * np.pi * j / 6)) < 1e-6
        out.setdefault(j, []).append(mu)
    return out


# gepner_classes(BALANCED), stored (recomputed by the slow test, ~3 min)
CLASSES = {BALANCED: {"theta2_L": 2, "theta2_R": 5, "theta3_L": 3}}


@cache
def gepner_classes(key: tuple = BALANCED) -> dict:
    """The sigma classes of T_2 (39: left-handed, 42: right-handed) and of T_3 (the 42-class
    whose su(3)_B triplets cancel the anomaly: net +2 triplets, R431), fixed at Gepner."""
    from strings4d import core_twentyone as c21

    g2 = c21.ground_su3(2, key)
    g3 = c21.ground_su3(3, key)
    l2 = next(j for j, v in g2.items() if v["count"] == 39)
    r2 = next(j for j, v in g2.items() if v["count"] == 42)
    l3 = [j for j, v in g3.items() if v["count"] == 42 and v["B"]["net3"] == 2]
    assert len(l3) == 1, g3
    return {"theta2_L": l2, "theta2_R": r2, "theta3_L": l3[0]}


def chiral_weights(point: str, key: tuple = BALANCED) -> dict:
    """Left-handed Weyl fermions (chiral multiplets) as h0 weights, by sector, chi-free:
    untwisted E_1 + E_2 + E_3, theta (78, Lepowsky), theta^2 (39-class) + theta^4 (minus the
    weights of the theta^2 42-class), theta^3 (the L 42-class)."""
    c21m = point_c21(point, key)
    cl = CLASSES[key] if key in CLASSES else gepner_classes(key)
    un = c21m.untwisted_h0_weights(key)
    g2 = _ground_weights(c21m, 2, key)
    g3 = _ground_weights(c21m, 3, key)
    return {"untwisted": [mu for j in (1, 2, 3) for mu in un[j]],
            "theta": list(c21m.theta_weights(key)),
            "theta2": g2[cl["theta2_L"]], "theta4": [-mu for mu in g2[cl["theta2_R"]]],
            "theta3": g3[cl["theta3_L"]]}


def factor_irreps(point: str, key: tuple = BALANCED) -> dict:
    """Per sector and in total: the irreps of every simple factor of g0 (Dynkin labels, via
    highest-weight peeling) and the net chiral index N(R) - N(Rbar) of each factor."""
    c21m = point_c21(point, key)
    gf = c21m.g0_factors(key)["factors"]
    cw = chiral_weights(point, key)
    labs = {s: [c21m.labels(mu, key) for mu in ws] for s, ws in cw.items()}
    out = {"factors": [(f["type"], f["rank"]) for f in gf], "sectors": {}, "net": {}}
    tot = {i: Counter() for i in range(len(gf))}
    for s, ls in labs.items():
        per = {}
        for i, f in enumerate(gf):
            dec = _peel(Counter(lb[i] for lb in ls), f["cartan"])
            per[i] = dict(dec)
            tot[i] += dec
        out["sectors"][s] = per
    for i in range(len(gf)):
        net = Counter()
        for hw, m in tot[i].items():
            net[hw] += m
            net[tuple(reversed(hw))] -= m  # conjugate (A_n: reversed labels)
        out["net"][i] = {hw: m for hw, m in net.items() if m > 0}
    out["labels"] = labs
    return out


def _peel(wts: Counter, cm) -> Counter:
    from strings4d import core_twentyone as c21

    wts = Counter({k: v for k, v in wts.items() if v})
    dec = Counter()
    cm = np.array(cm)
    while wts:
        top = max(wts, key=lambda t: (sum(t), t))
        m = wts[top]
        dec[top] += m
        for w_, mw in c21._freudenthal(cm, top).items():
            wts[w_] -= m * mw
        wts = Counter({k: v for k, v in wts.items() if v})
        assert all(v > 0 for v in wts.values()), "peeling failed"
    return dec


def data_at(content: list, susy: bool, ms: float, m_susy: float = 1.0e3,
            two_loop: bool = True) -> np.ndarray:
    """Measured (alpha_Y^-1 in Y normalisation, alpha_2^-1, alpha_3^-1) run up to ms."""
    from strings4d import core_twentyfour as c24

    aem = 1 / c24.ALPHA_EM_INV_MZ
    a = np.array([0.6 * (1 - c24.SIN2_MZ) / aem, c24.SIN2_MZ / aem, 1 / c24.ALPHA_S_MZ])
    t = np.log(c24.M_Z)
    if susy and m_susy < ms:
        b, bb = c24.betas(fermions=content, scalars=c24.HIGGS)
        a = c24._run(a, t, np.log(m_susy), b, bb, two_loop) - c24._CG / (12 * np.pi)
        t = np.log(m_susy)
        b, bb = c24.betas(chiral=content)
    else:
        b, bb = c24.betas(fermions=content, scalars=c24.HIGGS)
    a = c24._run(a, t, np.log(ms), b, bb, two_loop)
    return np.array([a[0] / 0.6, a[1], a[2]])


def l3_of_t2(t2: float) -> float:
    return dkl_log(complex(0, t2), RHO)


def rescue(content: list, susy: bool, betas: dict, k3: int = 2, k2: int = 1,
           ky: F | None = None, b3: str = "su3_B", b2: str = "su2_7") -> dict:
    """Can the moduli-dependent DKL thresholds rescue level k3? Solve, at the Kaplunovsky scale
    (iterated), A_2 = a + Delta_2/4pi and A_3 = k3 a + Delta_3/4pi for (a = alpha_str^-1, T_2 of
    the B2 plane; U = rho, B3 plane at the Gepner point), A_a the data run up with `content`.
    Delta_3 - k3 Delta_2 depends only on the B2-plane moduli when b3^{G2} = k3 b2^{G2}.
    Returns T_2, alpha_str^-1, M_s and the hypercharge threshold Delta_Y the data then need
    (and b_Y^{G3} if Delta_Y came only from the G3 sector)."""
    from strings4d import core_twentyfour as c24

    ky = F(4, 3) if ky is None else ky
    w3, w2 = float(SECTOR_WEIGHT["G3"]), float(SECTOR_WEIGHT["G2"])
    c3 = w3 * float(betas[b3]["G3"]["b"] - k3 * betas[b2]["G3"]["b"])
    c2 = w2 * float(betas[b3]["G2"]["b"] - k3 * betas[b2]["G2"]["b"])
    l2 = dkl_log(RHO, RHO)
    ms = 4e17
    out = {}
    for _ in range(40):
        ay, a2, a3 = data_at(content, susy, ms)
        need = 4 * np.pi * (a3 - k3 / k2 * a2)  # = Delta_3 - k3 Delta_2 = -c3 L3 - c2 L2
        l3 = -(need + c2 * l2) / c3 if c3 else float("nan")
        lo, hi = 1.0, 400.0  # L is T -> -1/T symmetric: T_2 >= 1
        if not (l3_of_t2(hi) < l3 < l3_of_t2(lo)) and not (l3_of_t2(lo) < l3 < l3_of_t2(hi)):
            return {"need": need, "c3": c3, "c2": c2, "t2": float("nan")}
        for _ in range(80):
            mid = (lo + hi) / 2
            if (l3_of_t2(mid) - l3) * (l3_of_t2(lo) - l3) > 0:
                lo = mid
            else:
                hi = mid
        t2 = lo
        d = thresholds(betas, t3=complex(0, t2))
        a = (a2 - d[b2] / (4 * np.pi)) / k2
        if a <= 0:
            return {"need": need, "t2": t2, "alpha_str_inv": a}
        new = np.sqrt(4 * np.pi / a) * c24.KAPLUNOVSKY
        out = {"need": float(need), "t2": float(t2), "alpha_str_inv": float(a), "m_s": float(new),
               "delta_3": d[b3], "delta_2": d[b2],
               "delta_y_needed": float(4 * np.pi * (ay - float(ky) * a)),
               "b_y_g3_needed": float(4 * np.pi * (ay - float(ky) * a) / (-w3 * l3_of_t2(t2))),
               "m_kk": float(new / np.sqrt(t2))}
        if abs(new - ms) < 1e-6 * ms:
            break
        ms = new
    return out


def invariant_form(c21m, key: tuple = BALANCED):
    """B(x, y) on g_L (current basis) normalised to the lattice metric (roots of length 2):
    on each simple ideal c, Killing_c / (2 h_c); on the centre (Cartan directions orthogonal to
    every root) the lattice metric. Used for k_Y = B(Y, Y) with Y(Q) fixed (k = 2|y|^2)."""
    ct_ = c21m.ct
    ca = ct_.current_algebra(key)
    ads = np.array(ct_.fixed_subalgebra(key)["ads"])
    nh, rootc, glf = ca["nh"], ca["rootc"], ca["gram_l"]
    roots = np.array(ca["roots"], dtype=np.int64)
    gm = np.array([[int(x) for x in r] for r in ct_.model_basis(key)["gram"].tolist()])
    comp = _components(roots, gm)
    proj = []
    allc = []
    for cc in sorted(set(comp)):
        idx = [i for i, x in enumerate(comp) if x == cc]
        cols = rootc[idx].T
        u, sv, _ = np.linalg.svd(cols)
        bas = u[:, :int(np.sum(sv > 1e-8))]
        allc.append(bas)
        pc = bas @ np.linalg.inv(bas.T @ glf @ bas) @ bas.T @ glf
        proj.append((idx, pc, len(idx) / bas.shape[1]))
    if allc:
        rb = np.hstack(allc)
        pr = rb @ np.linalg.pinv(rb.T @ glf @ rb) @ rb.T @ glf
    else:
        pr = np.zeros((nh, nh))
    pz = np.eye(nh) - pr  # central projector (lattice-orthogonal)

    def bform(x, y=None):
        y = x if y is None else y
        tot = 0.0 + 0.0j
        for idx, pc, hc in proj:
            xs, ys = np.zeros_like(x), np.zeros_like(y)
            xs[:nh], ys[:nh] = pc @ x[:nh], pc @ y[:nh]
            for i in idx:
                xs[nh + i], ys[nh + i] = x[nh + i], y[nh + i]
            ax = np.tensordot(xs, ads, axes=(0, 0))
            ay = np.tensordot(ys, ads, axes=(0, 0))
            tot += np.trace(ax @ ay) / (2 * hc)
        tot += (pz @ x[:nh]) @ glf @ (pz @ y[:nh])
        return tot
    return bform


def multi_peel(labs: list, facs: tuple, c21m, key: tuple = BALANCED) -> Counter:
    """Irreps of the product of the simple factors `facs` (indices of g0_factors) in a list of
    weight labels (one per state)."""
    from strings4d import core_twentyone as c21

    gf = c21m.g0_factors(key)["factors"]
    wts = Counter(tuple(lb[f] for f in facs) for lb in labs)
    fw: dict = {}
    dec = Counter()
    while wts:
        top = max(wts, key=lambda t: (sum(sum(x) for x in t), t))
        m = wts[top]
        dec[top] += m
        parts = []
        for f, hw in zip(facs, top, strict=True):
            if (f, hw) not in fw:
                fw[(f, hw)] = c21._freudenthal(np.array(gf[f]["cartan"]), hw)
            parts.append(list(fw[(f, hw)].items()))
        for combo in itertools.product(*parts):
            w_ = tuple(x for x, _ in combo)
            mult = int(np.prod([y for _, y in combo]))
            wts[w_] -= m * mult
        wts = Counter({k: v for k, v in wts.items() if v})
        assert all(v > 0 for v in wts.values()), "peeling failed"
    return dec


def net_of(dec: Counter) -> dict:
    """N(R) - N(Rbar) (conjugate: reversed Dynkin labels of every factor), positive part."""
    net = Counter()
    for hw, m in dec.items():
        net[hw] += m
        net[tuple(tuple(reversed(x)) for x in hw)] -= m
    return {k: v for k, v in net.items() if v > 0}


# ------------------------------------------------------- u(1) charges and hypercharge search


SECTOR_OF = {"untwisted": 0, "theta": 1, "theta2": 2, "theta3": 3, "theta4": 4}


def charge_table(cw: dict, labs: dict, alphas: np.ndarray, tol: float = 1e-6) -> dict:
    """Real u(1) charges of every chiral state: the centre z of g0 (h0 directions killed by
    every root of g0), in a basis where the charges are real (the charges of the first
    independent states are unit vectors). Returns states [(sector, labels, q)], the basis z
    (h0 coordinates) and the anomalous functional L(z) = Tr q."""
    sts = []
    for s, ws in cw.items():
        for i, mu in enumerate(ws):
            sec = SECTOR_OF[s]
            sts.append((s, sec, labs[s][i], mu))
    z = _null(alphas.astype(complex)) if len(alphas) else np.eye(sts[0][3].shape[0])
    qc = np.array([mu @ z for _, _, _, mu in sts])
    rows = []
    for i in range(len(qc)):
        if np.linalg.matrix_rank(qc[rows + [i]], tol=tol) > len(rows):
            rows.append(i)
        if len(rows) == z.shape[1]:
            break
    zr = z @ np.linalg.inv(qc[rows])
    q = np.array([mu @ zr for _, _, _, mu in sts])
    assert np.max(np.abs(q.imag)) < 1e-6
    q = q.real
    return {"states": [(s, sec, lb, q[i]) for i, (s, sec, lb, _) in enumerate(sts)],
            "z": zr, "L": q.sum(axis=0)}
