"""R540-: 6A x Z6-II at its rational points -- census, su(4) at level one, families.

Author: opus-5.5-high (2026-12-16). Note: notes/core-27.md. Only the primes 2 and 3.

core-17/22/25 (R375-R379, R440-R445, R500-R506) built the "lattice + shift" frame and the census
of enhanced points for 6A x Z6-I. Here the same machinery runs for 6A x Z6-II (R302, the model of
core_twelve): v = (1/6, 1/3, -1/2), B1 = (6, 0) rigid, B2 = (4, 2) with the 1/2 plane (g = -1),
B3 = (8, 2) with the 1/3 plane (g = omega), B6 = (4, 2) with the 1/6 plane (g = zeta6).

The minimal generalisation:

* `instance_ii(point)`: a private copy of core_twelve (natively Z6-II) whose right six-plane is a
  registered set of rows (`II_PLANES`); `core_sixteen.instance` is wrapped so that every point
  whose name starts with "II" is served by it. Everything in core_seventeen / core_twentytwo that
  goes through `c16.instance(point)` then works unchanged for Z6-II.
* `core_seventeen.left_fermions` read the untwisted fermion angles from the Z6-I vector; it is
  replaced by the same function reading them from the instance (identical for Z6-I).
* The census: rational right planes are a line A2(-k) = span(u, ug) in B6 (g rotates by 60
  degrees: u . ug = u^2 / 2), a line A2(-k) = span(v, vg) in B3 (120 degrees: v . vg = -v^2 / 2),
  and any negative-definite rank-2 sublattice of B2 (g = -1 there, every plane is stable).

Conventions as core_twelve: lattice vectors are rows, g acts by x -> x g.
"""

from __future__ import annotations

import itertools
from collections import Counter
from fractions import Fraction
from functools import cache

import numpy as np
import sympy as sp

from strings4d import core_seventeen as c17
from strings4d import core_sixteen as c16

KEY = (2, 2, 2, 2)
F = Fraction

# ----------------------------------------------------------- the Z6-II point instances

II_PLANES: dict[str, sp.Matrix] = {}


@cache
def instance_ii(point: str = "II-generic"):
    """A private copy of core_twelve (6A x Z6-II) at a point: 'II-generic' (planes = all of
    B2 + B3 + B6, so Gamma_L is the rigid B1-lattice), 'II-gepner' (three A2(-1), R318) or a name
    registered in II_PLANES."""
    mod = c16._fresh_core_twelve()
    assert mod.TWIST == "Z6II" and mod.RIGID == ("B1",)
    if point == "II-generic":
        mod.gepner_planes = cache(lambda key=KEY: _block_rows(mod, ("B2", "B3", "B6"), key))
    elif point != "II-gepner":
        rows = II_PLANES[point]
        mod.gepner_planes = cache(lambda key=KEY: rows)
    return mod


_ORIG_INSTANCE = c16.instance


def _instance(point: str = "generic"):
    if point.startswith("II"):
        return instance_ii(point)
    return _ORIG_INSTANCE(point)


if not getattr(c16.instance, "_z6ii", False):
    _instance._z6ii = True
    c16.instance = _instance


def _block_rows(mod, blocks: tuple, key: tuple = KEY) -> sp.Matrix:
    mb = mod.model_basis(key)
    n = mb["basis"].shape[0]
    rows = []
    for b in blocks:
        o, s = mb["offsets"][b], mb["sizes"][b]
        for i in range(s):
            x = [0] * n
            x[o + i] = 1
            rows.append(x)
    return sp.Matrix(rows) * mb["basis"].inv()


@cache
def _left_fermions(point: str, key: tuple = KEY, which: tuple = (0, 0)) -> dict:
    """core_seventeen.left_fermions with the untwisted fermion angles of the point's twist."""
    vv = c16.instance(point).V
    fr = c17.frame(point, key, which)
    eig = c17.g0_roots(point, key, which)["eig"]
    out = {0: Counter()}
    for v in vv[1:]:
        t = v % 1
        for (w, e), n in eig.items():
            if e == t:
                out[0][w] += n
    for k in range(1, 6):
        minus, plus = Counter(), Counter()
        for (p, r), n in c17.invariant_new(point, k, key, which).items():
            if r[0].denominator != 2:
                continue
            assert n < 0
            w = c17.weight(fr, p)
            if r[0] < 0:
                minus[w] += -n
            else:
                plus[tuple(-x for x in w)] += -n
        out[k] = (minus, plus)
    res = {0: out[0]}
    for k in range(1, 6):
        assert out[k][0] == out[6 - k][1], ("CPT", k)
        res[k] = out[k][0]
    return res


c17.left_fermions = _left_fermions


# ------------------------------------------------------------------ saturated right blocks


@cache
def block(blk: str, key: tuple = KEY) -> dict:
    """The saturated block lattice K = Gamma ∩ (blk)_Q of 6A x Z6-II: basis rows (Gamma
    coordinates), Gram, g (x -> x g in K coordinates) and an integer majorant (atom majorant with
    the negative atoms flipped), as core_twentytwo.block."""
    from strings4d.core_nine import REALIZED, atom
    from strings4d.lattice_lift import integer_kernel

    inst = instance_ii("II-generic")
    mb = inst.model_basis(key)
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
    sizes = [atom(nm)[0].shape[0] for nm in REALIZED[("Z6II", 4)][key][blk]]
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
    return {"rows": kb, "gram": np.array(gram.tolist(), dtype=np.int64),
            "g": np.array(gk.tolist(), dtype=np.int64),
            "maj": np.array((mk * mden).tolist(), dtype=np.int64), "maj_den": mden,
            "det": int(gram.det()), "atom_det": int(bg.det())}


def _rowkey(rows: np.ndarray) -> tuple:
    return tuple(map(tuple, sp.Matrix(rows.tolist()).rref()[0].tolist()))


def _short(blk: str, maj_bound: int, key: tuple = KEY) -> np.ndarray:
    from strings4d.leech import short_vectors

    b = block(blk, key)
    return np.array([v for v in short_vectors(b["maj"].tolist(), maj_bound * b["maj_den"])
                     if any(v)], dtype=np.int64)


@cache
def rotation_lines(blk: str, kmax: int = 3, maj_bound: int = 12, key: tuple = KEY) -> list:
    """A2(-k) lines span(u, ug) in the saturated B6 (u . ug = u^2 / 2) or B3 (u . ug = -u^2 / 2),
    k <= kmax, majorant(u) <= maj_bound; deduplicated by the row space. (k, rows)."""
    b = block(blk, key)
    gi, ri = b["gram"], b["g"]
    vs = _short(blk, maj_bound, key)
    nn = np.einsum("ij,jk,ik->i", vs, gi, vs)
    vg = vs @ ri
    ng = np.einsum("ij,jk,ik->i", vs, gi, vg)
    sgn = 1 if blk == "B6" else -1
    out, seen = [], set()
    for i in np.nonzero((nn < 0) & (nn >= -2 * kmax) & (2 * ng == sgn * nn))[0]:
        rows = np.array([vs[i], vg[i]])
        kk = _rowkey(rows)
        if kk in seen:
            continue
        seen.add(kk)
        out.append((int(-nn[i] // 2), tuple(map(tuple, rows.tolist()))))
    return sorted(out)


@cache
def b2_planes(norms: tuple = (-2, -4), maj_bound: int = 12, key: tuple = KEY) -> list:
    """Negative-definite rank-2 planes span(a, b) of the saturated B2 (g = -1: all are stable),
    a^2, b^2 in norms, majorant <= maj_bound; deduplicated by the rational row space.
    (det of span(a, b), rows)."""
    b = block("B2", key)
    gi = b["gram"]
    vs = _short("B2", maj_bound, key)
    nn = np.einsum("ij,jk,ik->i", vs, gi, vs)
    vs = vs[np.isin(nn, norms)]
    # one vector per +- pair
    keep, seen1 = [], set()
    for v in vs:
        t = tuple(v)
        if tuple(-v) in seen1:
            continue
        seen1.add(t)
        keep.append(v)
    vs = np.array(keep, dtype=np.int64)
    gm = vs @ gi @ vs.T
    out, seen = [], set()
    for i in range(len(vs)):
        for j in range(i + 1, len(vs)):
            a, c, d = gm[i, i], gm[j, j], gm[i, j]
            if a * c - d * d <= 0:
                continue
            rows = np.array([vs[i], vs[j]])
            kk = _rowkey(rows)
            if kk in seen:
                continue
            seen.add(kk)
            out.append((int(a * c - d * d), tuple(map(tuple, rows.tolist()))))
    return out


def plane_rows(b6: tuple, b3: tuple, b2: tuple, key: tuple = KEY) -> sp.Matrix:
    """Gamma-coordinate rows of the right six-plane: B6, B3, B2 rows (block coordinates)."""
    return sp.Matrix.vstack(*[sp.Matrix(list(r)) * block(b, key)["rows"]
                              for b, r in (("B6", b6), ("B3", b3), ("B2", b2))])


def gepner_triple(key: tuple = KEY) -> tuple:
    """The Gepner point (three A2(-1) atoms, core_twelve.gepner_planes) in block coordinates."""
    inst = instance_ii("II-gepner")
    pr = inst.gepner_planes(key)
    out = []
    for i, b in enumerate(("B6", "B3", "B2")):
        rows = block(b, key)["rows"]
        sub = pr[2 * i:2 * i + 2, :]
        c = sub * rows.T * (rows * rows.T).inv()
        assert all(x.is_integer for x in c) and c * rows == sub
        out.append(tuple(tuple(int(x) for x in row) for row in c.tolist()))
    return tuple(out)


@cache
def _gm_obj(key: tuple = KEY) -> np.ndarray:
    gm = instance_ii("II-generic").model_basis(key)["gram"]
    return np.array([[int(x) for x in row] for row in gm.tolist()], dtype=object)


@cache
def _kernel(rows: tuple, key: tuple = KEY) -> np.ndarray:
    """Integer basis of Gamma ∩ span(rows)^perp (rows in Gamma coordinates)."""
    from strings4d.lattice_lift import integer_kernel

    gm = _gm_obj(key)
    r = np.array([list(x) for x in rows], dtype=object)
    return np.array(integer_kernel(sp.Matrix(gm.dot(r.T).tolist())).tolist(), dtype=object)


def _grows(blk: str, rows: tuple, key: tuple = KEY) -> tuple:
    m = sp.Matrix(list(rows)) * block(blk, key)["rows"]
    return tuple(tuple(int(x) for x in row) for row in m.tolist())


def root_type(b6: tuple, b3: tuple, b2: tuple, key: tuple = KEY) -> tuple:
    """Sorted (number of roots, rank) components of the root system of Gamma_L, and det."""
    from strings4d.core_seventeen import _lll_int
    from strings4d.lattice_lift import integer_kernel
    from strings4d.leech import short_vectors

    gm = _gm_obj(key)
    k0 = _kernel(_grows("B6", b6, key) + _grows("B3", b3, key), key)
    r2 = np.array([list(x) for x in _grows("B2", b2, key)], dtype=object)
    cons = k0.dot(gm).dot(r2.T)
    kk = integer_kernel(sp.Matrix(cons.tolist()))
    basis = np.array(kk.tolist(), dtype=object).dot(k0)
    gl = basis.dot(gm).dot(basis.T)
    t = _lll_int(gl)
    red = t.dot(gl).dot(t.T)
    redi = red.astype(np.int64)
    det = int(sp.Matrix(red.tolist()).det())
    vecs = np.array([v for v in short_vectors(red.astype(float).tolist(), 2.5) if any(v)],
                    dtype=np.int64)
    if not len(vecs):
        return (), det
    vecs = vecs[np.einsum("ij,jk,ik->i", vecs, redi, vecs) == 2]
    ip_ = vecs @ redi @ vecs.T
    seen = [-1] * len(vecs)
    comps = []
    for i in range(len(vecs)):
        if seen[i] >= 0:
            continue
        st, cm = [i], [i]
        seen[i] = len(comps)
        while st:
            x = st.pop()
            for j in np.nonzero(ip_[x])[0]:
                if seen[j] < 0:
                    seen[j] = len(comps)
                    st.append(int(j))
                    cm.append(int(j))
        rk = np.linalg.matrix_rank(vecs[cm].astype(float))
        comps.append((len(cm), int(rk)))
    return tuple(sorted(comps)), det


def register(name: str, b6: tuple, b3: tuple, b2: tuple, key: tuple = KEY) -> str:
    """Register a Z6-II point (name must start with 'II')."""
    assert name.startswith("II")
    II_PLANES[name] = plane_rows(b6, b3, b2, key)
    return name


# ------------------------------------------------ block signatures (fast census reduction)


def _blk(blk: str, twist: str = "II", key: tuple = KEY) -> dict:
    """Saturated block of 6A x Z6-II (this module) or 6A x Z6-I (core_twentytwo.block)."""
    if twist == "II":
        return block(blk, key)
    from strings4d import core_twentytwo as c22

    return c22.block(blk, key)


@cache
def _block_hnf(blk: str, twist: str = "II", key: tuple = KEY) -> tuple:
    """Row echelon basis (with pivots) of Z^s G (G = Gram of the saturated block): K_b inside
    K_b* in the coordinates m = y G."""
    from strings4d.leech import _int_row_reduce

    g = _blk(blk, twist, key)["gram"]
    h, _, rank = _int_row_reduce(g.tolist())
    rows = [list(map(int, r)) for r in h[:rank]]
    piv = [next(i for i, x in enumerate(r) if x) for r in rows]
    for r, c in zip(rows, piv, strict=True):
        if r[c] < 0:
            r[:] = [-x for x in r]
    return tuple(map(tuple, rows)), tuple(piv)


def glue_label(blk: str, m, twist: str = "II", key: tuple = KEY) -> tuple:
    """Canonical representative of y = m G^-1 in K_b* / K_b."""
    rows, piv = _block_hnf(blk, twist, key)
    m = [int(x) for x in m]
    for r, c in zip(rows, piv, strict=True):
        q = m[c] // r[c]
        if q:
            m = [a - q * b for a, b in zip(m, r, strict=True)]
    return tuple(m)


def block_signature(blk: str, rows: tuple, bound: F | None = None, twist: str = "II",
                    key: tuple = KEY) -> tuple:
    """The vectors y of K_b* orthogonal to the block's right plane (rows, K_b coordinates) with
    0 < y^2 <= bound, as a sorted tuple of ((glue label, y^2), count). Two planes with the same
    signature in every block give the same short-vector data of Gamma_L glue class by glue
    class (hence the same number of roots); we take one representative per class."""
    from strings4d.lattice_lift import integer_kernel
    from strings4d.leech import short_vectors

    bound = F(2) if bound is None else bound
    g = sp.Matrix(_blk(blk, twist, key)["gram"].tolist())
    gin = g.inv()
    p = sp.Matrix(list(rows))
    mb = integer_kernel(p.T)  # m with m . p_i = 0: y = m G^-1 is orthogonal to the plane
    gy = mb * gin * mb.T
    den = 1
    for x in gy:
        den = int(np.lcm(den, sp.Rational(x).q))
    gyi = np.array((gy * den).tolist(), dtype=np.int64)
    from strings4d.core_seventeen import _lll_int

    t = _lll_int(gyi.astype(object))
    red = t.dot(gyi.astype(object)).dot(t.T)
    out = Counter()
    for v in short_vectors(np.array(red, dtype=float).tolist(), float(bound * den) + 1e-6):
        if not any(v):
            continue
        z = np.array(v, dtype=object).dot(t)
        nrm = F(int(z.dot(gyi.astype(object)).dot(z)), den)
        if nrm > bound:
            continue
        m = np.array(z, dtype=object).dot(np.array(mb.tolist(), dtype=object))
        out[(glue_label(blk, m, twist, key), nrm)] += 1
    return tuple(sorted(out.items()))


@cache
def signature_classes(blk: str, items: tuple, twist: str = "II", key: tuple = KEY) -> dict:
    """items = ((tag, rows), ...): signature -> list of rows."""
    out: dict = {}
    for _, rows in items:
        out.setdefault(block_signature(blk, rows, twist=twist, key=key), []).append(rows)
    return out


# ------------------------------------------------- frames, frozen spectra and the PS index


def level_matched_frames(point: str, key: tuple = KEY, first_only: bool = True) -> list:
    """Frame candidates (diagram choice, shift solution) of core_seventeen whose theta and
    theta^2 sectors are both non-empty (level matching; the wrong shift leaves them empty)."""
    sf = c17.shift_frame(point, key)
    out = []
    for fl in range(len(sf["choices"])):
        for so in range(len(c17.shift_vector(point, key, fl)["solutions"])):
            if all(c17.n0_new(point, k, key, (fl, so)) for k in (1, 2)):
                out.append((fl, so))
                if first_only:
                    return out
    return out


def build_point(point: str, which: tuple, key: tuple = KEY) -> dict:
    """core_twentytwo.build_point with the untwisted fermion angles of the point's twist:
    frame Gram, g0 roots, factors and chiral states (weight, sector, r_B), JSON-ready."""
    half = F(1, 2)
    vv = c16.instance(point).V
    fr = c17.frame(point, key, which)
    gs = c17.g0_structure(point, key, which)
    g0r = c17.g0_roots(point, key, which)
    states = []
    for j, v in enumerate(vv[1:]):
        rb = tuple(F(int(i == j)) for i in range(3))
        for (wt, e), n in sorted(g0r["eig"].items()):
            if e == v % 1:
                states += [(wt, 0, rb)] * n
    for k in range(1, 6):
        for (p, r), n in sorted(c17.invariant_new(point, k, key, which).items()):
            if r[0].denominator == 2 and r[0] < 0:
                states += [(c17.weight(fr, p), k, tuple(x + half for x in r[1:]))] * (-n)

    def s(v):
        return [str(F(str(x))) for x in v]

    return {"point": point, "which": list(which),
            "fgram": [s(row) for row in fr["fgram"].tolist()],
            "roots": [s(r) for r in g0r["roots"]],
            "factors": [{"type": f["type"], "simple": [s(a) for a in f["simple"]]}
                        for f in gs["factors"]],
            "states": [[s(w), t, s(rb)] for w, t, rb in states]}


def ps_index(ns: dict) -> list:
    """Pati-Salam index from core_twentytwo.net_semisimple for EVERY su(4) factor and every
    ordered pair (su(2)_L, su(2)_R) of su(2) factors, both su(4) orientations:
    n_L = N(4,2,1) - N(4b,2,1), n_R = N(4b,1,2) - N(4,1,2) (other factors summed by dimension).
    Returns rows (i4, iL, iR, orientation, levels, n_L, n_R)."""
    from strings4d import core_twentytwo as c22
    from strings4d.core_seventeen import character

    types, levels, facs = ns["types"], ns["levels"], ns["facs"]
    s2 = [i for i, t in enumerate(types) if t == "su(2)"]
    out = []
    for i4 in [i for i, t in enumerate(types) if t == "su(4)"]:
        ck4, nm4 = facs[i4][0], facs[i4][1]
        four = next(lab for lab in itertools.product(range(2), repeat=3)
                    if sum(lab) == 1 and sum(character(ck4, nm4, lab).values()) == 4)
        fourb = c22._conj_hw(ck4, nm4, four)
        for il, ir in itertools.permutations(s2, 2):
            signed = Counter()
            for (dims, lab), m in ns["net"].items():
                rest = 1
                for i, d in enumerate(dims):
                    if i not in (i4, il, ir):
                        rest *= d
                signed[(lab[i4], dims[il], dims[ir])] += m * rest
                signed[(c22._conj_hw(ck4, nm4, lab[i4]), dims[il], dims[ir])] -= m * rest
            for name, f, fb in (("4", four, fourb), ("4b", fourb, four)):
                out.append((i4, il, ir, name, (levels[i4], levels[il], levels[ir]),
                            signed[(f, 2, 1)], signed[(fb, 1, 2)]))
    return out


# ------------------------------------------------ g0 and levels, one component orbit at a time


def _component_algebra(roots: np.ndarray, gm: np.ndarray, u: np.ndarray) -> dict:
    """Current algebra of one simple component of g_L: Cartan = span of its roots (basis of
    independent roots), root vectors e^a, Frenkel-Kac cocycle eps(a, b) = (-1)^{a U b}."""
    basis = []
    for r in roots:
        cand = basis + [r]
        if np.linalg.matrix_rank(np.array(cand, dtype=float)) == len(cand):
            basis.append(r)
    bm = np.array(basis, dtype=float)
    nh = len(basis)
    rootc = np.linalg.lstsq(bm.T, roots.T.astype(float), rcond=None)[0].T
    glf = bm @ gm.astype(float) @ bm.T
    idx = {tuple(int(x) for x in a): i for i, a in enumerate(roots)}
    n = nh + len(roots)
    ads = []
    for i in range(nh):
        m = np.zeros((n, n))
        for j in range(len(roots)):
            m[nh + j, nh + j] = glf[i] @ rootc[j]
        ads.append(m)
    for j, a in enumerate(roots):
        m = np.zeros((n, n))
        for i in range(nh):
            m[nh + j, i] = -(glf[i] @ rootc[j])
        for k, b in enumerate(roots):
            s = tuple(int(x) for x in a + b)
            e = (-1) ** int(a @ u @ b % 2)
            if s in idx:
                m[nh + idx[s], nh + k] = e
            elif not any(s):
                m[:nh, nh + k] = e * rootc[j]
        ads.append(m)
    return {"basis": np.array(basis, dtype=np.int64), "nh": nh, "rootc": rootc, "idx": idx,
            "ads": np.array(ads), "n": n}


def _ad_of(x: np.ndarray, ads: np.ndarray) -> np.ndarray:
    return np.tensordot(x, ads, axes=(0, 0))


def _fixed_of_component(roots: np.ndarray, gm: np.ndarray, g: np.ndarray, m: int,
                        seed: int = 7) -> dict:
    """g0 piece of a sigma-orbit of m copies of a simple component (roots of one copy): the
    fixed algebra of sigma^m on that copy, its simple factors with levels (Dynkin index of the
    factor in the component, normalised invariant form B = Killing / (2 h), h = roots / rank;
    times m for the diagonal embedding), its rank, and the fixed Cartan directions of g^m."""
    from strings4d.lattice_lift import StandardLift

    gmi = np.array(gm, dtype=np.int64)
    u = np.triu(gmi, 1) + np.diag(np.diag(gmi) // 2)
    ca = _component_algebra(roots, gmi, u)
    nh, n, ads, idx = ca["nh"], ca["n"], ca["ads"], ca["idx"]
    lift = StandardLift(sp.Matrix(g.tolist()), sp.Matrix(gm.tolist()))
    gmat = np.linalg.matrix_power(g.astype(np.int64), m)
    bm = ca["basis"].astype(float)
    th = np.linalg.lstsq(bm.T, (ca["basis"] @ gmat).T.astype(float), rcond=None)[0]  # columns
    tau = np.zeros((n, n))
    tau[:nh, :nh] = th
    for j, a in enumerate(roots):
        s, w = 0, a.copy()
        for _ in range(m):
            s += lift.q(tuple(int(x) for x in w))
            w = w @ g
        tau[nh + idx[tuple(int(x) for x in w)], nh + j] = (-1) ** (s % 2)
    fixed_cartan = int(np.sum(np.abs(np.linalg.eigvals(th) - 1) < 1e-8))
    w_, vecs = np.linalg.eig(tau)
    q, _ = np.linalg.qr(vecs[:, np.abs(w_ - 1) < 1e-8])
    dim = q.shape[1]
    rng = np.random.default_rng(seed)
    if dim == 0:
        return {"dim": 0, "rank": 0, "factors": [], "fixed_cartan": fixed_cartan}
    x = q @ (rng.normal(size=dim) + 1j * rng.normal(size=dim))
    m0 = np.linalg.lstsq(q, _ad_of(x, ads) @ q, rcond=None)[0]
    ev, v = np.linalg.eig(m0)
    cart = q @ v[:, np.abs(ev) < 1e-7]
    cart, _ = np.linalg.qr(cart)
    rank = cart.shape[1]
    rootvec = q @ v[:, np.abs(ev) >= 1e-7]
    adc = [_ad_of(cart[:, i], ads) for i in range(rank)]
    alphas = np.array([[np.vdot(y, a @ y) / np.vdot(y, y) for a in adc]
                       for y in rootvec.T]) if rootvec.shape[1] else np.zeros((0, rank))
    nr = len(alphas)

    def find(vec):
        if not nr:
            return None
        d = np.linalg.norm(alphas - vec, axis=1)
        i = int(np.argmin(d))
        return i if d[i] < 1e-6 else None

    comps, seen = [], set()
    for i in range(nr):
        if i in seen:
            continue
        st, cm = [i], {i}
        while st:
            a = st.pop()
            for b in range(nr):
                if b not in cm and (np.linalg.norm(alphas[a] + alphas[b]) < 1e-6
                                    or find(alphas[a] + alphas[b]) is not None):
                    cm.add(b)
                    st.append(b)
        seen |= cm
        comps.append(sorted(cm))
    hc = len(roots) / nh

    def bform(h):
        ah = _ad_of(h, ads)
        return np.trace(ah @ ah).real / (2 * hc)

    from strings4d.core_twentytwo import _g0_type

    facs = []
    for cm in comps:
        lvs = []
        for j in cm:
            neg = find(-alphas[j])
            h = _ad_of(rootvec[:, j], ads) @ rootvec[:, neg]
            hcoord = np.linalg.lstsq(cart, h, rcond=None)[0]
            h = h * 2 / (alphas[j] @ hcoord)
            lvs.append(bform(h) / 2)
        lv = min(lvs)
        nlong = sum(1 for z in lvs if abs(z - lv) < 1e-6)
        rk = int(np.linalg.matrix_rank(alphas[cm], tol=1e-6))
        facs.append((_g0_type(len(cm), rk, nlong), round(lv * m, 4)))
    return {"dim": dim, "rank": rank, "factors": facs, "fixed_cartan": fixed_cartan}


def g0_fast(point: str, key: tuple = KEY) -> dict:
    """g0 = g_L^sigma at a point with the level of every simple factor, computed one sigma-orbit
    of simple components of g_L at a time (much smaller matrices than core_twentytwo.g0_levels,
    which it reproduces). u(1)s: rank g0 minus the semisimple rank; the fixed part of the centre
    of g_L is dim H_L^g (= rank B1 = 6) minus the fixed Cartan of the orbits."""
    mod = c16.instance(point)
    mb = mod.model_basis(key)
    gm = np.array(mb["gram"].tolist(), dtype=np.int64)
    g = np.array(mb["g"].tolist(), dtype=np.int64)
    roots = np.array(mod.gepner_roots(key)["roots"], dtype=np.int64)
    rig = mb["sizes"]["B1"]  # H_L^g: g = 1 only on B1 (both twists)
    if not len(roots):
        return {"factors": [], "u1": rig, "dim": rig, "rank": rig}
    comp = c17.lattice_components(point, key)
    ridx = {tuple(r): i for i, r in enumerate(roots.tolist())}
    img = {c: comp[ridx[tuple((roots[comp.index(c)] @ g).tolist())]] for c in set(comp)}
    seen, facs, rank, dim, fixed = set(), [], 0, 0, 0
    for c in sorted(set(comp)):
        if c in seen:
            continue
        orb = [c]
        while img[orb[-1]] != c:
            orb.append(img[orb[-1]])
        seen |= set(orb)
        rc = roots[[i for i, x in enumerate(comp) if x == c]]
        fo = _fixed_of_component(rc, gm, g, len(orb))
        facs += fo["factors"]
        rank += fo["rank"]
        dim += fo["dim"]
        fixed += fo["fixed_cartan"]
    centre = rig - fixed
    ss = sum(_rank_of(t) for t, _ in facs)
    return {"factors": sorted(facs), "u1": rank + centre - ss, "dim": dim + centre,
            "rank": rank + centre}


def _rank_of(t: str) -> int:
    import re

    if t in ("e6", "e7", "e8", "g2", "f4"):
        return {"e6": 6, "e7": 7, "e8": 8, "g2": 2, "f4": 4}[t]
    n = int(re.findall(r"\d+", t)[0])
    if t.startswith("su"):
        return n - 1
    return n // 2


# ------------------------------------- traces with one real boson twisted by -1 (new frame)
#
# In the lattice + shift frame Phi may have an odd number of -1 eigenvalues on the left Cartan
# (an outer twist of D_odd gives one). core_seventeen pairs -1 directions into complex bosons
# and stops otherwise. A real boson with characteristics (alpha, beta) in {0, 1/2}^2 has
# partition function R = sqrt(eta / theta[1/2 + alpha, 1/2 + beta]) (the square of R is the
# complex boson factor of core_twelve). We carry R next to the complex bosons; the constant
# picked up under S (tau -> -1/tau) and T (tau -> tau +- 1) is fixed numerically at the
# S-fixed point tau = i: c_new = c_old R_old(tau') / R_new(i), tau' = i (S) or i +- 1 (T). The
# initial constant matches R to the oscillator trace q^{-1/24} prod (1 + q^n)^{-1} (g acting
# as -1 on one untwisted real boson). The machinery's own checks (T relations, integer
# invariant counts, CPT between theta^k and theta^{6-k}) and Green-Schwarz then test it.


def _sqrt_series(s):
    """Square root of a truncated series (principal root of the leading coefficient)."""
    import cmath

    from strings4d.rootless_spectrum import Series

    h0 = s.lead()
    c0 = s.t[h0]
    rcut = s.cut - h0
    r = Series({h - h0: c / c0 for h, c in s.t.items() if h != h0}, rcut)
    out = {F(0): 1.0 + 0j}
    term = Series({F(0): 1}, rcut)
    coef, m = 1.0, 0
    while term.t:
        m += 1
        coef *= (0.5 - (m - 1)) / m
        term = term * r
        for h, c in term.t.items():
            out[h] = out.get(h, 0) + coef * c
    root = cmath.sqrt(c0)
    return Series({h + h0 / 2: root * c for h, c in out.items()}, rcut + h0 / 2)


@cache
def real_boson_series(al: F, be: F, cut: F) -> object:
    from strings4d.rootless_spectrum import Series, eta_series, theta_series

    th = theta_series(F(1, 2) + al, F(1, 2) + be, cut + 3)
    s = eta_series(cut + 3) * th.inverse()
    r = _sqrt_series(s)
    return Series(r.t, cut)


def _evaluate(series, tau: complex) -> complex:
    import cmath

    return sum(c * cmath.exp(2j * cmath.pi * float(h) * tau) for h, c in series.t.items())


def _rb_value(al: F, be: F, tau: complex) -> complex:
    return _evaluate(real_boson_series(al, be, F(6)), tau)


def _untwisted_real_target(tau: complex) -> complex:
    """q^{-1/24} prod_n (1 + q^n)^{-1} at tau."""
    import cmath

    q = cmath.exp(2j * cmath.pi * tau)
    val = cmath.exp(2j * cmath.pi * tau * (-1 / 24))
    for n in range(1, 60):
        val /= 1 + q**n
    return val


def _left_bosons(fr: dict) -> tuple[int, list, int]:
    """core_seventeen.left_bosons, allowing an odd number of -1 eigenvalues: (untwisted real
    left bosons incl. light cone, complex twisted bosons, number of real -1 bosons (0 or 1))."""
    ts = Counter(fr["left_phases"])
    n1 = ts.pop(F(0), 0)
    out = []
    for t in sorted(ts):
        if t < F(1, 2):
            assert ts[t] == ts[1 - t]
            out += [t] * ts[t]
    half = ts.get(F(1, 2), 0)
    out += [F(1, 2)] * (half // 2)
    return 2 + n1, out, half % 2


@cache
def _trace_module(point: str, key: tuple = KEY, which: tuple = (0, 0)):
    """core_seventeen.trace_module with real -1 bosons (see above)."""
    mod = c16._fresh_core_twelve()
    inst = c16.instance(point)
    fr = c17.frame(point, key, which)
    nlf, lb, nreal = _left_bosons(fr)
    mod.TWIST, mod.V, mod.RIGHT_BOSONS = inst.TWIST, inst.V, list(inst.RIGHT_BOSONS)
    mod.LEFT_BOSONS, mod.NLF = lb, nlf
    if not nreal:
        return mod
    o_unt, o_s, o_t, o_ls = mod.untwisted, mod.S, mod.T, mod.left_series
    i_ = 1j

    def untwisted(l, gks):  # noqa: E741
        z = o_unt(l, gks)
        b = (F(l) / 2) % 1
        assert b == F(1, 2), "real -1 boson: only odd l are used"
        z.lreal = [(F(0), b)]
        z.const *= _untwisted_real_target(i_) / _rb_value(F(0), b, i_)
        return z

    def S(z, gks):  # noqa: N802
        z2 = o_s(z, gks)
        new = []
        for al, be in z.lreal:
            nb = (be, -al - 1)
            z2.const *= _rb_value(al, be, i_) / _rb_value(*nb, i_)
            new.append(nb)
        z2.lreal = new
        return z2

    def T(z, gks, inverse=False):  # noqa: N802
        z2 = o_t(z, gks, inverse)
        sgn = -1 if inverse else 1
        new = []
        for al, be in z.lreal:
            nb = (al, be + al + 1) if sgn > 0 else (al, be - al - 1)
            z2.const *= _rb_value(al, be, i_ + sgn) / _rb_value(*nb, i_)
            new.append(nb)
        z2.lreal = new
        return z2

    def left_series(z, cut=None):
        cut = F(1) if cut is None else cut
        s = o_ls(z, cut)
        for al, be in getattr(z, "lreal", []):
            s = s * real_boson_series(al, be, cut + 2)
        from strings4d.rootless_spectrum import Series

        return Series(s.t, cut)

    mod.untwisted, mod.S, mod.T, mod.left_series = untwisted, S, T, left_series
    return mod


c17.trace_module = _trace_module


# ------------------------------------------ frozen points: Pati-Salam -> Standard Model index

GEPNER_DATA = __import__("pathlib").Path(__file__).with_name("core_twentyseven_point_gepner.json")
PS_DATA = GEPNER_DATA.with_name("core_twentyseven_point_ps.json")
PS2_DATA = GEPNER_DATA.with_name("core_twentyseven_point_ps2.json")
PS3_DATA = GEPNER_DATA.with_name("core_twentyseven_point_ps3.json")
SM_FAMILY = {"Q": ((1, 0), 2, F(1, 6)), "u": ((0, 1), 1, F(-2, 3)), "d": ((0, 1), 1, F(1, 3)),
             "L": ((0, 0), 2, F(-1, 2)), "e": ((0, 0), 1, F(1))}


def load(path) -> None:
    """Point core_twenty / core_twentytwo / core_twentyfive at a frozen spectrum."""
    from strings4d import core_twentyfive as c25

    c25.load_point(path)


def _ct():
    from strings4d import core_twentytwo as c22

    return c22._ct()


def ps_vectors(i4: int, il: int, ir: int, a3_index: int = 0, sgn: int = 1) -> dict:
    """Weight-space vectors of a Pati-Salam -> SM embedding at the loaded point: su(3)_c = the
    a3_index-th A2 inside the su(4) factor i4, su(2)_L = factor il, T3_R from factor ir,
    B - L the su(4) Cartan direction orthogonal to su(3) (normalised to 1/3 on quarks and -1 on
    the lepton, sign sgn), Y = T3_R + (B - L)/2, k_Y = 2 |Y|^2 (lattice metric)."""
    from strings4d import core_twentytwo as c22

    c = _ct()
    facs = c.point_b()["factors"]
    fr = c.factor_roots()
    a3 = [s for s in c22.su3_embeddings() if s[2] == i4][a3_index]
    su4 = list(fr[i4])
    gi = c.point_b()["gi"]
    span = sp.Matrix([[sp.Rational(str(x)) for x in r] for r in su4]).T
    cons = sp.Matrix([[sp.Rational(str(x)) for x in r] for r in (a3[0][0], a3[1][0])]) * gi * span
    v = span * cons.nullspace()[0]
    bl = tuple(F(str(x)) for x in v)
    vals = sorted({c.ip(w, bl) for w in c.fermion_weights()} - {0}, key=abs)
    # B - L on a fundamental: three quarks at x and the lepton at -3x; normalise x -> 1/3
    x = vals[0]
    bl = tuple(sgn * y / (3 * x) for y in bl)
    a_l, a_r = facs[il]["simple"][0], facs[ir]["simple"][0]
    t3r = tuple(y / c.ip(a_r, a_r) for y in a_r)
    yv = tuple(a + b / 2 for a, b in zip(t3r, bl, strict=True))
    return {"Y": yv, "BL": bl, "T3R": t3r, "su3": (a3[0][0], a3[1][0]), "su2L": a_l,
            "su2R": a_r, "k_Y": 2 * c.ip(yv, yv)}


def sm_index(vec: dict, weights: Counter | None = None) -> dict:
    """True SM index N(R) - N(Rbar) under su(3)_c x su(2)_L x u(1)_Y alone (R501), read both
    ways (family or CP-conjugate family): counts, families = max(min c, min -c), other net
    irreps."""
    from strings4d import core_twentytwo as c22

    c = _ct()
    fw = c.fermion_weights() if weights is None else weights
    a, b = vec["su3"]
    al = vec["su2L"]
    groups: dict = {}
    for w, mlt in fw.items():
        p = int(2 * c.ip(w, a) / c.ip(a, a))
        q = int(2 * c.ip(w, b) / c.ip(b, b))
        t2 = int(2 * c.ip(w, al) / c.ip(al, al))
        groups.setdefault((c.ip(w, vec["Y"]),), Counter())[((p, q), t2)] += mlt
    net = Counter()
    for ((p, q), n, (y,)), mlt in c22._su3_hw_peel(groups).items():
        k = ((p, q), n + 1, y)
        cj = ((q, p), n + 1, -y)
        if cj != k:
            net[k] += mlt
            net[cj] -= mlt
    counts = {f: net[v] for f, v in SM_FAMILY.items()}
    fam = max(min(counts.values()), min(-x for x in counts.values()))
    other = {k: v for k, v in (+net).items() if k not in SM_FAMILY.values()
             and (k[0][::-1], k[1], -k[2]) not in SM_FAMILY.values()}
    return {"counts": counts, "families": fam, "other": other}


def ps_sm_scan(i4: int, il: int, ir: int) -> list:
    """sm_index for every A2 in su(4) and both signs of B - L: (a3_index, sgn, counts, k_Y)."""
    from strings4d import core_twentytwo as c22

    n3 = len([s for s in c22.su3_embeddings() if s[2] == i4])
    out = []
    for a3i in range(n3):
        for sgn in (1, -1):
            v = ps_vectors(i4, il, ir, a3i, sgn)
            r = sm_index(v)
            out.append((a3i, sgn, r["counts"], r["families"], v["k_Y"]))
    return out


def full_singlets() -> list:
    """Weight classes that are singlets of every simple factor of g0."""
    c = _ct()
    nf = len(c.point_b()["factors"])
    return [i for i in range(len(c.classes())) if c.singlet_of(i, tuple(range(nf)))]


def sm_singlets(vec: dict) -> list:
    """Weight classes that are SM singlets for the embedding vec: Y = 0, orthogonal to the
    su(3)_c and su(2)_L roots, no state of the same class at mu +- alpha."""
    c = _ct()
    cl = c.classes()
    present = {s for s, _ in cl}
    a, b = vec["su3"]
    ab = tuple(x + y for x, y in zip(a, b, strict=True))
    roots = []
    for r in (a, b, ab, vec["su2L"]):
        roots += [r, tuple(-x for x in r)]
    out = []
    for i, ((w, t, rb), _) in enumerate(cl):
        if c.ip(w, vec["Y"]) or any(c.ip(w, r) for r in roots):
            continue
        if any((tuple(x + y for x, y in zip(w, r, strict=True)), t, rb) in present
               for r in roots):
            continue
        out.append(i)
    return out


def ps_breaking_search(vec: dict, seeds: range = range(30), dmax: int = 5) -> list:
    """core_twentyfive.ps_breaking_search for the embedding vec: D-flat vertices over SM-singlet
    weight states with at least one B - L != 0 vev; flat degree, all-orders LP bound, the
    unbroken algebra and whether Y survives (Y orthogonal to every vev: automatic here)."""
    from strings4d import core_twentyfive as c25

    c = _ct()
    cl = c.classes()
    cands = sm_singlets(vec)
    force = [i for i in cands if c.ip(cl[i][0][0], vec["BL"])]
    out, seen = [], set()
    for seed in seeds:
        pool = list(cands)
        rng = np.random.default_rng(2000 + seed)
        s_ = None
        for _ in range(80):
            s_ = c25.lp_vertex_forced(pool, [i for i in force if i in pool], seed)
            if s_ is None:
                break
            bad = c.conflicts(s_)
            if not bad:
                break
            drop = bad[rng.integers(len(bad))][rng.integers(2)]
            pool = [i for i in pool if i != drop]
        if s_ is None or c.conflicts(s_) or tuple(s_) in seen:
            continue
        seen.add(tuple(s_))
        w = c.exact_weights(s_)
        if w is None:
            continue
        ub = c.unbroken(s_)
        out.append({"S": s_, "w": w, "flat": c.flat_degree(s_, dmax), "dim": ub["dim"],
                    "types": ub["types"], "u1": ub["u1"],
                    "BL_vevs": [i for i in s_ if c.ip(cl[i][0][0], vec["BL"])]})
    out.sort(key=lambda r: (-r["flat"], len(r["S"]), -r["dim"]))
    return out
