"""R440-: 6A x Z6-I beyond the D4 points -- a search for su(4) at level one (Pati-Salam).

Author: opus-5.5-high (2026-12-16). Note: notes/core-22.md. Only the primes 2 and 3.

core-17 (R375-R378) studied the two D4 points A and B of 6A x Z6-I: the right six-plane is a
g-stable D4(-1) in the block B6 (the two 1/6 planes) plus the A2(-1) atom of B3 (the -1/3
plane). At B the gauge algebra keeps su(4) at level 2, whose net chiral content has zero
Pati-Salam families (core-20, R423). Here we enlarge the family of rational points:

* B6 planes: span(u, ug, u', u'g) with u^2, u'^2 in {-2, -4}, u . ug = u^2 / 2 (g rotates by
  60 degrees), negative definite of any determinant (not only D4(-1));
* B3 lines: span(v, vg) = A2(-k), v^2 = -2k, v . vg = k (g rotates by 120 degrees), k <= 3;

all inside the saturated blocks Gamma ∩ (block)_Q. For every point we compute the root system
of Gamma_L = Gamma ∩ (right six-plane)^perp, and for one representative of each root-system class
the gauge algebra g0 = g_L^sigma with the level of each simple factor (the Dynkin index of the
factor in g_L, from the normalised invariant form of g_L, frame independent). The chiral
content at a new point reuses core_seventeen (lattice + shift frame) through a custom point name.

Conventions as core_twelve: lattice vectors are rows, g acts by x -> x g.
"""

from __future__ import annotations

import itertools
from collections import Counter
from fractions import Fraction
from functools import cache
from pathlib import Path

import numpy as np
import sympy as sp

from strings4d import core_sixteen as c16

KEY = (2, 2, 2, 2)
F = Fraction

# custom points: name -> Gamma-coordinate rows of the right six-plane (B6 rows, then B3 rows)
CUSTOM: dict[str, sp.Matrix] = {}
_ORIG_ENHANCED = c16._enhanced_planes


def _enhanced_planes(mod, point: str, key: tuple = KEY) -> sp.Matrix:
    if point in CUSTOM:
        return CUSTOM[point]
    return _ORIG_ENHANCED(mod, point, key)


c16._enhanced_planes = _enhanced_planes


# ------------------------------------------------------------------ saturated right blocks


@cache
def block(blk: str, key: tuple = KEY) -> dict:
    """The saturated block lattice K = Gamma ∩ (blk)_Q: basis rows (Gamma coordinates), Gram, g
    (x -> x g in K coordinates) and an integer majorant (the atom majorant with the negative
    atoms flipped, rescaled to integers)."""
    from strings4d.core_nine import atom
    from strings4d.core_thirteen import Z6I_REALIZED
    from strings4d.lattice_lift import integer_kernel

    inst = c16.instance("generic")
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
    # majorant in atom coordinates
    sizes = [atom(nm)[0].shape[0] for nm in Z6I_REALIZED[key][0][blk]]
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


@cache
def b3_lines(kmax: int = 3, maj_bound: int = 12, key: tuple = KEY) -> list[tuple]:
    """All A2(-k) lines span(v, vg) in the saturated B3 (k <= kmax, majorant(v) <= maj_bound,
    in units where the negative atom has majorant -v^2), deduplicated; (k, rows)."""
    from strings4d.leech import short_vectors

    b = block("B3", key)
    gi, ri, maj = b["gram"], b["g"], b["maj"]
    vs = np.array([v for v in short_vectors(maj.tolist(), maj_bound * b["maj_den"]) if any(v)],
                  dtype=np.int64)
    nn = np.einsum("ij,jk,ik->i", vs, gi, vs)
    vg = vs @ ri
    ng = np.einsum("ij,jk,ik->i", vs, gi, vg)
    out, seen = [], set()
    for i in np.nonzero((nn < 0) & (nn >= -2 * kmax) & (2 * ng == -nn))[0]:
        rows = np.array([vs[i], vg[i]])
        kk = _rowkey(rows)
        if kk in seen:
            continue
        seen.add(kk)
        out.append((int(-nn[i] // 2), tuple(map(tuple, rows.tolist()))))
    return sorted(out)


@cache
def b6_planes(norms: tuple = (-2, -4), maj_bound: int = 12, key: tuple = KEY,
              max_ip: int = 2) -> list[tuple]:
    """g-stable negative-definite rank-4 planes span(u, ug, u', u'g) in the saturated B6 with
    u^2, u'^2 in norms, u . ug = u^2 / 2, |u . u'|, |u . u'g| <= max_ip, majorant <= maj_bound;
    deduplicated by the row space. Returns (det, rows)."""
    from strings4d.leech import short_vectors

    b = block("B6", key)
    gi, ri, maj = b["gram"], b["g"], b["maj"]
    vs = np.array([v for v in short_vectors(maj.tolist(), maj_bound * b["maj_den"]) if any(v)],
                  dtype=np.int64)
    nn = np.einsum("ij,jk,ik->i", vs, gi, vs)
    vg = vs @ ri
    ng = np.einsum("ij,jk,ik->i", vs, gi, vg)
    sel = np.isin(nn, norms) & (2 * ng == nn)
    vs, vg = vs[sel], vg[sel]
    a = vs @ gi
    seen, out = set(), []
    m8 = vs.shape[1]
    for i in range(len(vs)):
        d1, d2 = a @ vs[i], a @ vg[i]
        ok = np.nonzero((np.abs(d1) <= max_ip) & (np.abs(d2) <= max_ip))[0]
        ok = ok[ok > i]
        if not len(ok):
            continue
        rows = np.stack([np.broadcast_to(vs[i], (len(ok), m8)),
                         np.broadcast_to(vg[i], (len(ok), m8)), vs[ok], vg[ok]], axis=1)
        grams = np.einsum("mik,kl,mjl->mij", rows, gi, rows)
        ev = np.linalg.eigvalsh(grams.astype(float))
        for m in np.nonzero(np.all(ev < -1e-9, axis=1))[0]:
            kk = _rowkey(rows[m])
            if kk in seen:
                continue
            seen.add(kk)
            det = int(round(np.linalg.det(grams[m].astype(float))))
            out.append((det, tuple(map(tuple, rows[m].tolist()))))
    return out


def plane_rows(b6: tuple, b3: tuple, key: tuple = KEY) -> sp.Matrix:
    """Gamma-coordinate rows of the right six-plane (B6 rows then B3 rows, block coordinates)."""
    r6 = sp.Matrix(list(b6)) * block("B6", key)["rows"]
    r3 = sp.Matrix(list(b3)) * block("B3", key)["rows"]
    return sp.Matrix.vstack(r6, r3)


@cache
def _gm_obj(key: tuple = KEY) -> np.ndarray:
    gm = c16.instance("generic").model_basis(key)["gram"]
    return np.array([[int(x) for x in row] for row in gm.tolist()], dtype=object)


@cache
def _b3_kernel(b3: tuple, key: tuple = KEY) -> np.ndarray:
    from strings4d.lattice_lift import integer_kernel

    gm = _gm_obj(key)
    r3 = np.array((sp.Matrix(list(b3)) * block("B3", key)["rows"]).tolist(), dtype=object)
    k0 = integer_kernel(sp.Matrix(gm.dot(r3.T).tolist()))
    return np.array(k0.tolist(), dtype=object)


def root_type(b6: tuple, b3: tuple, key: tuple = KEY) -> tuple:
    """Sorted (number of roots, rank) components of the root system of Gamma_L, and det."""
    from strings4d.core_seventeen import _lll_int
    from strings4d.lattice_lift import integer_kernel
    from strings4d.leech import short_vectors

    gm = _gm_obj(key)
    k0 = _b3_kernel(b3, key)
    r6 = np.array((sp.Matrix(list(b6)) * block("B6", key)["rows"]).tolist(), dtype=object)
    cons = k0.dot(gm).dot(r6.T)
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


def root_name(comps: tuple) -> str:
    """ADE name of a simply-laced root system from (number of roots, rank) components."""
    out = []
    for nr, r in comps:
        if nr == r * (r + 1):
            out.append(f"A{r}")
        elif r >= 4 and nr == 2 * r * (r - 1):
            out.append(f"D{r}")
        else:
            out.append({(72, 6): "E6", (126, 7): "E7", (240, 8): "E8"}[(nr, r)])
    c = Counter(out)
    return " + ".join(f"{k}^{v}" if v > 1 else k for k, v in sorted(c.items()))


# ------------------------------------------------------------ gauge algebra and its levels


def register(name: str, b6: tuple, b3: tuple, key: tuple = KEY) -> str:
    CUSTOM[name] = plane_rows(b6, b3, key)
    return name


def g0_levels(point: str, key: tuple = KEY) -> dict:
    """g0 = g_L^sigma at a point: simple factors (type, rank) with their level (Dynkin index in
    g_L), and the number of u(1). The level of a factor is B(h, h) / 2 for the coroot h of its
    long roots, B the invariant form of g_L normalised to the lattice metric (on each simple
    ideal c of g_L, B = Killing_c / (2 h_c), h_c = roots / rank)."""
    mod = c16.instance(point)
    ca = mod.current_algebra(key)
    ga = mod.gauge_algebra(key)
    fs = mod.fixed_subalgebra(key)
    ads = np.array(fs["ads"])
    nh = ca["nh"]
    gr = mod.gepner_roots(key)
    from strings4d.core_seventeen import lattice_components

    comp = lattice_components(point, key)
    roots = np.array(gr["roots"], dtype=float)
    rootc = ca["rootc"]  # kl coordinates of the roots
    glf = ca["gram_l"]
    ideals = sorted(set(comp))
    # projectors on each simple ideal: Cartan part = span of its roots (lattice metric)
    proj = []
    for c in ideals:
        idx = [i for i, x in enumerate(comp) if x == c]
        cols = rootc[idx].T
        u, sv, _ = np.linalg.svd(cols)
        bas = u[:, :int(np.sum(sv > 1e-8))]
        pc = bas @ np.linalg.inv(bas.T @ glf @ bas) @ bas.T @ glf
        hc = len(idx) / bas.shape[1]
        proj.append((idx, pc, hc))
    del roots

    def bform(x):
        tot = 0.0
        for idx, pc, hc in proj:
            y = np.zeros_like(x)
            y[:nh] = pc @ x[:nh]
            for i in idx:
                y[nh + i] = x[nh + i]
            ay = np.tensordot(y, ads, axes=(0, 0))
            tot += np.trace(ay @ ay).real / (2 * hc)
        return tot

    alphas, rv, comps = ga["alphas"], ga["rootvec"], ga["comps"]
    cart = ga["cartan"]
    out = []
    for cm in comps:
        lvs = []
        for j in cm:
            neg = int(np.argmin(np.linalg.norm(alphas + alphas[j], axis=1)))
            h = np.tensordot(rv[:, j], ads, axes=(0, 0)) @ rv[:, neg]
            hc = np.linalg.lstsq(cart, h, rcond=None)[0]
            h = h * 2 / (alphas[j] @ hc)
            lvs.append(bform(h).real / 2)
        lv = min(lvs)
        nlong = sum(1 for x in lvs if abs(x - lv) < 1e-6)
        rank = int(np.linalg.matrix_rank(alphas[cm], tol=1e-6))
        out.append((_g0_type(len(cm), rank, nlong), round(lv, 4)))
    return {"factors": sorted(out), "u1": ga["u1"], "dim": ga["dim"], "rank": ga["rank"]}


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


def scan(b6_list, b3_list, key: tuple = KEY) -> dict:
    """Root-system classes over the points (b6, b3): class -> (count, first representative)."""
    out: dict = {}
    for (_, b6), (_, b3) in itertools.product(b6_list, b3_list):
        rt = root_type(b6, b3, key)
        if rt not in out:
            out[rt] = [0, (b6, b3)]
        out[rt][0] += 1
    return out


def to_block(blk: str, atom_rows, key: tuple = KEY) -> tuple:
    """Block-atom coordinate rows (as in core_sixteen) -> saturated block (K) coordinates."""
    inst = c16.instance("generic")
    mb = inst.model_basis(key)
    n = mb["basis"].shape[0]
    o = mb["offsets"][blk]
    rows = []
    for v in atom_rows:
        x = [0] * n
        for i, a in enumerate(v):
            x[o + i] = int(a)
        rows.append(x)
    gam = sp.Matrix(rows) * mb["basis"].inv()
    kb = block(blk, key)["rows"]
    c = gam * kb.T * (kb * kb.T).inv()
    assert c * kb == gam and all(x.is_integer for x in c)
    return tuple(tuple(int(x) for x in row) for row in c.tolist())


@cache
def atom_b3(key: tuple = KEY) -> tuple:
    """The A2(-1) atom line of B3 used at the points A and B (K coordinates)."""
    _, uw = c16.instance("generic").a2_in_block("B3", key)
    return to_block("B3", uw.tolist(), key)


def d4_point(name: str, key: tuple = KEY) -> tuple:
    return to_block("B6", c16.B6_D4_POINTS[name], key)


# ------------------------------------------- point B: every Standard-Model embedding (R44x)
#
# The net chiral content is an index of the unbroken group: under a subgroup H of g0 it is the
# branching of the g0 net content (a vector-like pair R + Rbar branches into a vector-like
# pair). So the number of Standard-Model families in ANY vacuum of point B whose unbroken group
# contains su(3)_c x su(2)_L x u(1)_Y (embedded in g0, Y orthogonal to the anomalous t_A) is
# the SM index of the point-B spectrum for that embedding. We scan all embeddings with su(3)_c
# spanned by roots of g0 (or the diagonal of two such) and su(2)_L a root sl2 or the diagonal
# of two orthogonal root sl2's commuting with su(3)_c.


def _ct():
    from strings4d import core_twenty as ct

    return ct


def _fip(x, y):
    return _ct().ip(x, y)


@cache
def g0_roots_b() -> tuple:
    return _ct().point_b()["roots"]


def _is_root(v) -> bool:
    return tuple(v) in set(g0_roots_b())


def su3_embeddings() -> list:
    """su(3) subalgebras of g0 given by two 'simple coroot functionals': pairs (a, b) of roots
    of equal norm with 2 a.b / a.a = -1 (an A2 of roots), deduplicated by the root set
    {+-a, +-b, +-(a+b)}; plus diagonals of two such A2 in different simple factors of g0."""
    ct = _ct()
    roots = g0_roots_b()
    fr = ct.factor_roots()
    fac = {r: i for i, rs in enumerate(fr) for r in rs}
    seen, out = set(), []
    for a, b in itertools.combinations(roots, 2):
        if _fip(a, a) != _fip(b, b) or 2 * _fip(a, b) != -_fip(a, a):
            continue
        ab = tuple(x + y for x, y in zip(a, b, strict=True))
        key = frozenset([a, b, ab, ct._neg(a), ct._neg(b), ct._neg(ab)])
        if key in seen:
            continue
        seen.add(key)
        out.append(((a,), (b,), fac[a]))
    diag = []
    for (a1, b1, f1), (a2, b2, f2) in itertools.combinations(out, 2):
        if f1 != f2:
            diag.append((a1 + a2, b1 + b2, -1))
    return out + diag


def _label(w, coroot: tuple) -> F:
    """sum over the roots r in `coroot` (mutually orthogonal, a diagonal) of 2 w.r / r.r."""
    return sum((2 * _fip(w, r) / _fip(r, r) for r in coroot), F(0))


def su2_embeddings(su3: tuple) -> list:
    """Root sl2's commuting with su(3) (roots orthogonal to its roots, with r +- s not a root
    for s in su(3)), and diagonals of two orthogonal such roots in different g0 factors."""
    ct = _ct()
    a3, b3, _ = su3
    s3 = list(a3) + list(b3)
    fr = ct.factor_roots()
    fac = {r: i for i, rs in enumerate(fr) for r in rs}
    cands, seen = [], set()
    for r in g0_roots_b():
        if any(_fip(r, s) != 0 for s in s3):
            continue
        if any(_is_root(tuple(x + y for x, y in zip(r, s, strict=True))) for s in s3):
            continue
        if ct._neg(r) in seen:
            continue
        seen.add(r)
        cands.append((r,))
    out = list(cands)
    for (r1,), (r2,) in itertools.combinations(cands, 2):
        if fac[r1[0] if isinstance(r1[0], tuple) else r1] != fac[r2] and _fip(r1, r2) == 0:
            out.append((r1, r2))
    return out


def _commutant(su3: tuple, su2: tuple) -> list:
    """Basis of the Cartan directions orthogonal to su(3), su(2)_L and t_A (lattice metric)."""
    ct = _ct()
    pb = ct.point_b()
    rows = [list(r) for r in su3[0] + su3[1] + su2] + [list(ct.anomalous()["t_A"])]
    m = sp.Matrix([[sp.Rational(str(x)) for x in r] for r in rows]) * pb["gi"]
    return [tuple(F(str(x)) for x in v) for v in m.nullspace()]


def _su3_hw_peel(groups: dict) -> Counter:
    """groups: (charges) -> Counter of (su3 labels (p, q), su2 label n) weights. Returns Counter
    ((p, q), n, charges) of irreps."""
    out = Counter()
    for q, wt in groups.items():
        wt = +wt
        while wt:
            top = max(wt, key=lambda x: (x[0][0] + x[0][1], x[0][0], x[1]))
            (p, qq), n = top
            assert p >= 0 and qq >= 0 and n >= 0, "not dominant"
            mult = wt[top]
            out[((p, qq), n, q)] += mult
            ch = c16.su3_character(p, qq)
            for lab3, m3 in ch.items():
                for t in range(-n, n + 1, 2):
                    wt[(tuple(lab3), t)] -= m3 * mult
                    assert wt[(tuple(lab3), t)] >= 0, "not a character"
            wt = +wt
    return out


@cache
def _weights_obj() -> tuple:
    fw = _ct().fermion_weights()
    ks = list(fw)
    return np.array(ks, dtype=object), [fw[k] for k in ks]


def sm_net(su3: tuple, su2: tuple) -> dict:
    """Net chiral content of point B under su(3) x su(2) x (commutant Cartan): Counter keyed by
    (su3 Dynkin labels, su2 dimension, commutant charge vector), positive multiplicities."""
    ct = _ct()
    a3, b3, _ = su3
    z = _commutant(su3, su2)
    ws, ms = _weights_obj()
    gi = np.array(ct._gi_frac(), dtype=object)

    def coroot(rs):
        return sum((np.array(r, dtype=object) * (2 / _fip(r, r)) for r in rs),
                   np.zeros(len(rs[0]), dtype=object))

    dirs = [coroot(a3), coroot(b3), coroot(su2)] + [np.array(x, dtype=object) for x in z]
    vals = ws.dot(gi).dot(np.array(dirs, dtype=object).T)
    groups: dict = {}
    for row, m in zip(vals, ms, strict=True):
        lab = ((int(row[0]), int(row[1])), int(row[2]))
        groups.setdefault(tuple(row[3:]), Counter())[lab] += m
    dec = _su3_hw_peel(groups)
    net = Counter()
    for ((p, qq), n, q), m in dec.items():
        conj = ((qq, p), n, tuple(-x for x in q))
        if conj == ((p, qq), n, q):
            continue
        net[((p, qq), n + 1, q)] += m
        net[((qq, p), n + 1, tuple(-x for x in q))] -= m
    return {"net": +net, "commutant": z}


SM_FAMILY = {"Q": ((1, 0), 2, F(1, 6)), "u": ((0, 1), 1, F(-2, 3)), "d": ((0, 1), 1, F(1, 3)),
             "L": ((0, 0), 2, F(-1, 2)), "e": ((0, 0), 1, F(1))}


def family_bound(net: Counter) -> int:
    """Upper bound on SM families for ANY hypercharge: min(P(3,2), P(3b,1) // 2, P(1,2),
    P(1,1)), P = total positive net multiplicity over charge classes of that su3 x su2 type,
    maximised over the two orientations of su(3) (a family or its conjugate)."""
    best = 0
    for flip in (False, True):
        def pos(lab, n, net=net, flip=flip):
            lab = (lab[1], lab[0]) if flip else lab
            return sum(m for (l3, dn, _), m in net.items() if l3 == lab and dn == n)
        b = min(pos((1, 0), 2), pos((0, 1), 1) // 2, pos((0, 0), 2), pos((0, 0), 1))
        best = max(best, b)
    return best


def vev_equations(su3: tuple, su2: tuple, vacuum: tuple | None = None) -> tuple:
    """Y(vev) = 0 for every vev of a point-B vacuum (default core_twenty.VACUUM_B), in the
    commutant coordinates of sm_net."""
    ct = _ct()
    vac = ct.VACUUM_B if vacuum is None else vacuum
    z = _commutant(su3, su2)
    cl = ct.classes()
    return tuple((tuple(_fip(cl[i][0][0], x) for x in z), F(0))
                 for i in ct.vacuum_indices(vac))


def sm_scan(depth: int = 1, vacuum: bool = True) -> dict:
    """All (su3, su2_L) embeddings at point B: Counter of (family bound, max families found),
    and the embeddings with families."""
    hist, good = Counter(), []
    for s3 in su3_embeddings():
        for s2 in su2_embeddings(s3):
            r = sm_net(s3, s2)
            b = family_bound(r["net"])
            ex = vev_equations(s3, s2) if vacuum else ()
            k = max_families(r["net"], depth=depth, extra=ex)["k"] if b else 0
            hist[(b, k)] += 1
            if k:
                good.append((s3, s2, k))
    return {"hist": hist, "nonzero": good}


def _targets(flip: bool) -> dict:
    out = {}
    for k, (l3, n, y) in SM_FAMILY.items():
        out[k] = ((l3[1], l3[0]), n, -y) if flip else (l3, n, y)
    return out


def _counts(net: Counter, tg: dict, y: tuple) -> dict:
    out = {}
    for k, (l3, n, t) in tg.items():
        out[k] = sum(m for (a, b, q), m in net.items() if a == l3 and b == n
                     and sum((u * v for u, v in zip(q, y, strict=True)), F(0)) == t)
    return out


def _solve(eqs: list, dim: int):
    """Affine solution set {y0 + span(null)} of y . q = t for (q, t) in eqs, or None (exact
    Gauss-Jordan over the rationals)."""
    rows = [[F(x) for x in q] + [F(t)] for q, t in eqs]
    piv, r = [], 0
    for col in range(dim):
        p = next((i for i in range(r, len(rows)) if rows[i][col]), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        inv = 1 / rows[r][col]
        rows[r] = [x * inv for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][col]:
                f = rows[i][col]
                rows[i] = [x - f * y for x, y in zip(rows[i], rows[r], strict=True)]
        piv.append(col)
        r += 1
    if any(row[dim] for row in rows[r:]):
        return None
    y0 = [F(0)] * dim
    for i, col in enumerate(piv):
        y0[col] = rows[i][dim]
    null = []
    for free in (c for c in range(dim) if c not in piv):
        v = [F(0)] * dim
        v[free] = F(1)
        for i, col in enumerate(piv):
            v[col] = -rows[i][free]
        null.append(tuple(v))
    return y0, null


class _Done(Exception):
    pass


def max_families(net: Counter, seed: int = 0, depth: int = 2, extra: tuple = (),
                 cap: int | None = None, seconds: float | None = None) -> dict:
    """Largest k = min(n_Q, n_u, n_d, n_L, n_e) over hypercharges y (Y = y . charges), both su(3)
    orientations. Exhaustive over the choice of one positive class per SM field (a family needs
    one), evaluated at a generic point of the solution space, then refined up to `depth` extra
    coincidences for the fields that still fail. `extra`: further linear conditions (q, t) on y
    (e.g. Y(vev) = 0)."""
    rng = np.random.default_rng(seed)
    dim = len(next(iter(net))[2]) if net else 0
    import time

    best = {"k": 0, "cap": family_bound(net) if cap is None else cap, "complete": True,
            "deadline": None if seconds is None else time.monotonic() + seconds}
    try:
        for flip in (False, True):
            _orient(net, flip, dim, rng, depth, extra, best)
    except _Done:
        pass
    return best


def _orient(net: Counter, flip: bool, dim: int, rng, depth: int, extra: tuple,
            best: dict) -> None:
    """max_families for one su(3) orientation (updates best in place)."""
    import time

    tg = _targets(flip)
    pos = {k: [q for (a, b, q), m in net.items() if a == l3 and b == n and m > 0]
           for k, (l3, n, _) in tg.items()}
    if not all(pos.values()):
        return
    names = sorted(tg, key=lambda f: len(pos[f]))

    def generic(sol):
        y0, null = sol
        c = [F(int(x)) for x in rng.integers(-997, 997, size=len(null))]
        return tuple(y0[i] + sum((cj * v[i] for cj, v in zip(c, null, strict=True)), F(0))
                     for i in range(dim))

    def rec(eqs, d):
        sol = _solve(eqs, dim)
        if sol is None:
            return
        y = generic(sol)
        cnt = _counts(net, tg, y)
        k = min(cnt.values())
        if k > best["k"]:
            best.update(k=k, counts=cnt, y=y, flip=flip)
            if k >= best["cap"]:
                raise _Done
        if d == 0:
            return
        for f, v in cnt.items():
            if v < 1:
                for q in pos[f]:
                    e = (q, tg[f][2])
                    if e not in eqs:
                        rec(eqs + [e], d - 1)

    def grow(i, eqs, used):
        if best["deadline"] is not None and time.monotonic() > best["deadline"]:
            best["complete"] = False
            raise _Done
        if _solve(eqs, dim) is None:
            return
        if i == len(names):
            rec(eqs, depth)
            return
        f = names[i]
        for q in pos[f]:
            if (f == "d" and q == used.get("u")) or (f == "u" and q == used.get("d")):
                continue
            grow(i + 1, eqs + [(q, tg[f][2])], {**used, f: q})

    grow(0, list(extra), {})


def _sm_roots(su3: tuple, su2: tuple) -> list:
    """Roots of g0 inside su(3)_c x su(2)_L (for diagonals: the component roots)."""
    a3, b3, _ = su3
    out = []
    for a, b in zip(a3, b3, strict=True):
        ab = tuple(x + y for x, y in zip(a, b, strict=True))
        out += [a, b, ab]
    out += list(su2)
    return out + [tuple(-x for x in r) for r in out]


def realizable(su3: tuple, su2: tuple) -> bool:
    """A diagonal su(3) or su(2) is an unbroken subgroup only if some massless state is charged
    under both factors (a vev of single-weight states leaves a regular subalgebra: it cannot lock
    two factors). True for non-diagonal embeddings; for diagonals, checks such a state exists."""
    ct = _ct()
    fr = ct.factor_roots()
    fac = {r: i for i, rs in enumerate(fr) for r in rs}
    pairs = []
    if su3[2] < 0:
        pairs.append((fac[su3[0][0]], fac[su3[0][1]]))
    if len(su2) == 2:
        pairs.append((fac[su2[0]], fac[su2[1]]))
    for f1, f2 in pairs:
        ok = False
        for (w, _, _), _ in ct.classes():
            if any(_fip(w, a) for a in fr[f1]) and any(_fip(w, a) for a in fr[f2]):
                ok = True
                break
        if not ok:
            return False
    return True


def sm_singlet_states(su3: tuple, su2: tuple) -> list:
    """Classes whose weight states leave su(3)_c x su(2)_L unbroken: orthogonal to its roots and
    no state of the same (t, r_B) class at mu + alpha for any of its roots alpha."""
    ct = _ct()
    cl = ct.classes()
    present = {s for s, _ in cl}
    rs = _sm_roots(su3, su2)
    out = []
    for i, ((w, t, rb), _) in enumerate(cl):
        if any(_fip(w, a) for a in rs):
            continue
        if any((tuple(x + y for x, y in zip(w, a, strict=True)), t, rb) in present for a in rs):
            continue
        out.append(i)
    return out


def sm_vacuum_search(su3: tuple, su2: tuple, seeds: range = range(30), depth: int = 0) -> dict:
    """D-flat LP vertices over the su(3)_c x su(2)_L-singlet states (root conflicts removed as in
    core_twenty.search); for each, the most SM families with Y(vev) = 0. Best first."""
    ct = _ct()
    cands = sm_singlet_states(su3, su2)
    net = sm_net(su3, su2)["net"]
    z = _commutant(su3, su2)
    cl = ct.classes()
    out, seen = [], set()
    for seed in seeds:
        pool = list(cands)
        rng = np.random.default_rng(2000 + seed)
        S = None
        for _ in range(60):
            S = ct.lp_vertex(pool, seed)
            if S is None:
                break
            bad = ct.conflicts(S)
            if not bad:
                break
            drop = bad[rng.integers(len(bad))][rng.integers(2)]
            pool = [i for i in pool if i != drop]
        if S is None or ct.conflicts(S) or tuple(S) in seen:
            continue
        seen.add(tuple(S))
        if ct.exact_weights(S) is None:
            continue
        ex = tuple((tuple(_fip(cl[i][0][0], x) for x in z), F(0)) for i in S)
        r = max_families(net, depth=depth, extra=ex)
        out.append({"S": S, "k": r["k"], "fam": r})
    out.sort(key=lambda r: -r["k"])
    return {"n_cands": len(cands), "vertices": out}


@cache
def _cone_data() -> tuple:
    ct = _ct()
    gi = np.linalg.cholesky(ct._gi_float())
    mus = np.array([[float(x) for x in s[0]] for s, _ in ct.classes()])
    ta = np.array([float(x) for x in ct.anomalous()["t_A"]])
    return mus @ gi, ta @ gi


def _lp_feasible(states: list) -> bool:
    """-t_A in the cone of the weights of `states` (non-negative least squares, residual 0)."""
    from scipy.optimize import nnls

    if not states:
        return False
    mus, ta = _cone_data()
    _, res = nnls(mus[list(states)].T, -ta)
    return res < 1e-7 * (1 + np.linalg.norm(ta))


def flat_search(net: Counter, qs: dict, tg: dict, base: list, dim: int,
                max_nodes: int = 200000, stop_first: bool = False) -> dict:
    """Exhaustive search, inside the hypercharge space A = {y : base equations}, for a flat F
    (A cut by hyperplanes Y(mu_s) = 0) on which the D-flat cone condition holds with the states
    neutral on F. Pruning: the states that are neutral or non-constant on F bound every
    sub-flat. Floating point on the flats (tolerance 1e-9); a D-feasible flat is re-solved
    exactly. Returns the D-feasible flats found (with the SM counts at a generic point of F)
    and the number of nodes visited."""
    sol = _solve(base, dim)
    if sol is None:
        return {"found": [], "nodes": 0}
    idx = list(qs)
    qm = np.array([[float(x) for x in qs[i]] for i in idx])
    y0 = np.array([float(x) for x in sol[0]])
    nb = np.array([[float(x) for x in v] for v in sol[1]]).T.reshape(dim, len(sol[1]))
    found, seen = [], set()
    nodes = 0
    rng = np.random.default_rng(1)
    tol = 1e-9

    def rec(p0, nm, added, last):
        nonlocal nodes
        # canonical key: the point of the flat closest to the origin + the projector
        if nm.shape[1]:
            pr = nm @ np.linalg.pinv(nm)
            p0c = p0 - pr @ p0
        else:
            pr = np.zeros((dim, dim))
            p0c = p0
        key = tuple(np.round(np.concatenate([p0c, pr.ravel()]), 7))
        if key in seen:
            return
        seen.add(key)
        nodes += 1
        if stop_first and found:
            return
        if nodes > max_nodes:
            raise RuntimeError("node budget exceeded")
        a0 = qm @ p0
        lin = qm @ nm if nm.shape[1] else np.zeros((len(idx), 0))
        nonc = np.abs(lin).max(axis=1) > tol if nm.shape[1] else np.zeros(len(idx), bool)
        neutral = [idx[k] for k in range(len(idx)) if not nonc[k] and abs(a0[k]) < tol]
        open_ = [idx[k] for k in range(len(idx)) if nonc[k]]
        if not _lp_feasible(neutral + open_):
            return
        if _lp_feasible(neutral):
            eqs = list(base) + [(qs[i], F(0)) for i in added]
            ex = _solve(eqs, dim)
            if ex is None:
                return
            c = [F(int(x)) for x in rng.integers(-997, 997, size=len(ex[1]))]
            y = tuple(ex[0][i] + sum((cj * v[i] for cj, v in zip(c, ex[1], strict=True)), F(0))
                      for i in range(dim))
            neutral_ex = [i for i in qs if sum((u * v for u, v in zip(qs[i], y, strict=True)),
                                               F(0)) == 0]
            found.append({"added": added, "neutral": neutral_ex,
                          "counts": _counts(net, tg, y), "y": y,
                          "exact_feasible": _lp_feasible(neutral_ex)})
            return
        hyps = set()
        for k in range(len(idx)):
            if not nonc[k] or idx[k] <= last:
                continue
            v = lin[k]
            j = int(np.argmax(np.abs(v)))
            h = tuple(np.round(np.concatenate([v / v[j], [a0[k] / v[j]]]), 7))
            if h in hyps:
                continue
            hyps.add(h)
            # restrict: y = p0 + nm c with v . c = -a0
            c0 = -a0[k] * v / (v @ v)
            u, sv, vh = np.linalg.svd(v.reshape(1, -1))
            nn = vh[1:].T
            rec(p0 + nm @ c0, nm @ nn, added + [idx[k]], idx[k])

    rec(y0, nb, [], -1)
    return {"found": found, "nodes": nodes}


def flat_search_inputs(su3: tuple, su2: tuple) -> tuple:
    """(net, qs, dim) for flat_search: the SM net content, the commutant charges of the
    su(3)_c x su(2)_L-singlet candidate states, the commutant dimension."""
    ct = _ct()
    net = sm_net(su3, su2)["net"]
    z = _commutant(su3, su2)
    cl = ct.classes()
    qs = {i: tuple(_fip(cl[i][0][0], x) for x in z) for i in sm_singlet_states(su3, su2)}
    return net, qs, len(z)


def sm_vacuum_exhaustive(su3: tuple, su2: tuple, max_nodes: int = 200000) -> dict:
    """For every family assignment (one positive class per SM field, both orientations), the
    exhaustive flat_search for a D-flat vacuum of su(3)_c x su(2)_L-singlet states that leaves Y
    unbroken. Returns the largest min(n) found at a D-feasible flat, and statistics."""
    ct = _ct()
    net = sm_net(su3, su2)["net"]
    z = _commutant(su3, su2)
    cl = ct.classes()
    qs = {i: tuple(_fip(cl[i][0][0], x) for x in z) for i in sm_singlet_states(su3, su2)}
    dim = len(z)
    best, n_spaces, n_nodes, n_found = 0, 0, 0, 0
    spaces = set()
    for flip in (False, True):
        tg = _targets(flip)
        pos = {k: [q for (a, b, q), m in net.items() if a == l3 and b == n and m > 0]
               for k, (l3, n, _) in tg.items()}
        if not all(pos.values()):
            continue
        for combo in itertools.product(*pos.values()):
            if combo[1] == combo[2]:
                continue
            base = [(q, tg[k][2]) for k, q in zip(tg, combo, strict=True)]
            sol = _solve(base, dim)
            if sol is None:
                continue
            skey = (flip, tuple(sol[0]), tuple(sol[1]))
            if skey in spaces:
                continue
            spaces.add(skey)
            n_spaces += 1
            r = flat_search(net, qs, tg, base, dim, max_nodes)
            n_nodes += r["nodes"]
            n_found += len(r["found"])
            for f in r["found"]:
                best = max(best, min(f["counts"].values()))
    return {"best": best, "spaces": n_spaces, "nodes": n_nodes, "d_flat_flats": n_found}


# --------------------------------------------- the chiral content at a new point (R441-)


def _conj_hw(ck: tuple, nm: tuple, lab: tuple) -> tuple:
    """Highest weight of the conjugate irrep: minus the lowest weight (the antidominant weight
    of the character); independent of the order of the simple roots."""
    from strings4d.core_seventeen import character

    a = sp.Matrix(ck)
    r = a.shape[0]
    pm = sp.Matrix(r, r, lambda k, m: a[k, m] * sp.Rational(nm[m]) / 2)
    ainv = a.inv()
    qm = ainv * pm * ainv.T

    def norm(w):
        v = sp.Matrix([list(w)])
        return (v * qm * v.T)[0]

    n0 = norm(lab)
    low = [w for w in character(ck, nm, lab) if all(x <= 0 for x in w) and norm(w) == n0]
    assert len(low) == 1
    return tuple(-x for x in low[0])


def net_semisimple(point: str, which: tuple, key: tuple = KEY) -> dict:
    """Net chiral content at a point (core_seventeen frame `which`) under the semisimple part of
    g0, with a conjugation that does not assume the order of the simple roots. Returns the
    factor types, levels (2 / |long root|^2), and Counter {(dims, labels): N(R) - N(Rbar) > 0}."""
    from strings4d import core_seventeen as c17

    gs = c17.g0_structure(point, key, which)
    fr = c17.frame(point, key, which)
    lf = c17.left_fermions(point, key, which)
    tot = Counter()
    for v in lf.values():
        tot += v
    dec = c17.decompose(point, tot, key, which)
    semi = Counter()
    for (lab, _), m in dec.items():
        semi[lab] += m
    facs = []
    for fa in gs["factors"]:
        ck = tuple(tuple(int(x) for x in row) for row in fa["cartan"].tolist())
        nm = tuple(str(c17.ip(fr, a, a)) for a in fa["simple"])
        lv = F(2) / max(F(x) for x in nm)
        facs.append((ck, nm, fa["type"], lv))

    def conj(lab):
        return tuple(_conj_hw(ck, nm, p) for (ck, nm, _, _), p in zip(facs, lab, strict=True))

    net = Counter()
    for lab, m in semi.items():
        cl = conj(lab)
        if cl != lab:
            net[lab] += m
            net[cl] -= m
    out = Counter()
    for lab, v in net.items():
        if v > 0:
            dims = tuple(sum(c17.character(ck, nm, p).values()) for (ck, nm, _, _), p in
                         zip(facs, lab, strict=True))
            out[(dims, lab)] = v
    return {"types": [f[2] for f in facs], "levels": [f[3] for f in facs], "net": out,
            "facs": facs, "counts": {k: sum(v.values()) for k, v in lf.items()}}


def pati_salam_new(ns: dict) -> dict:
    """Pati-Salam reading of net_semisimple: su(4) x su(2)_L x su(2)_R for every ordered pair of
    su(2) factors of g0, all other factors summed by dimension; in both su(4) orientations
    (which fundamental is called 4), n_L = N(4,2,1) - N(4b,2,1) and n_R = N(4b,1,2) - N(4,1,2).
    A Standard-Model family is (4,2,1) + (4b,1,2): n_L = n_R > 0 in one orientation."""
    from strings4d.core_seventeen import character

    types, levels, facs = ns["types"], ns["levels"], ns["facs"]
    i4 = types.index("su(4)")
    ck4, nm4 = facs[i4][0], facs[i4][1]
    s2 = [i for i, t in enumerate(types) if t == "su(2)"]
    four = next(lab[i4] for (dims, lab) in ns["net"] if dims[i4] == 4)
    fourb = _conj_hw(ck4, nm4, four)
    assert sum(character(ck4, nm4, four).values()) == 4
    out = []
    for il, ir in itertools.permutations(s2, 2):
        signed = Counter()
        for (dims, lab), m in ns["net"].items():
            rest = 1
            for i, d in enumerate(dims):
                if i not in (i4, il, ir):
                    rest *= d
            signed[(lab[i4], dims[il], dims[ir])] += m * rest
            signed[(_conj_hw(ck4, nm4, lab[i4]), dims[il], dims[ir])] -= m * rest
        for name, f, fb in (("4", four, fourb), ("4b", fourb, four)):
            n_l = signed[(f, 2, 1)]
            n_r = signed[(fb, 1, 2)]
            out.append({"L": (il, str(levels[il])), "R": (ir, str(levels[ir])),
                        "orientation": name, "n_L": n_l, "n_R": n_r})
    fam = max((min(r["n_L"], r["n_R"]) for r in out), default=0)
    return {"pairs": out, "families": max(fam, 0), "level_su4": levels[i4]}


# ------------------------------------------------- frozen spectrum of a point (core_twenty)


def build_point(point: str, which: tuple, key: tuple = KEY) -> dict:
    """core_twenty.build_point_b for any registered point: frame Gram, roots, factors and the
    chiral states (weight, sector, r_B), JSON-ready; core_twenty.use_data reads it."""
    from strings4d import core_seventeen as c

    half = F(1, 2)
    fr = c.frame(point, key, which)
    gs = c.g0_structure(point, key, which)
    g0r = c.g0_roots(point, key, which)
    states = []
    for j, v in enumerate(c.V_Z6I[1:]):
        rb = tuple(F(int(i == j)) for i in range(3))
        for (wt, e), n in sorted(g0r["eig"].items()):
            if e == v % 1:
                states += [(wt, 0, rb)] * n
    for k in range(1, 6):
        for (p, r), n in sorted(c.invariant_new(point, k, key, which).items()):
            if r[0].denominator == 2 and r[0] < 0:
                states += [(c.weight(fr, p), k, tuple(x + half for x in r[1:]))] * (-n)

    def s(v):
        return [str(F(str(x))) for x in v]

    return {"which": list(which),
            "fgram": [s(row) for row in fr["fgram"].tolist()],
            "roots": [s(r) for r in g0r["roots"]],
            "factors": [{"type": f["type"], "simple": [s(a) for a in f["simple"]]}
                        for f in gs["factors"]],
            "states": [[s(w), t, s(rb)] for w, t, rb in states]}


E7_DATA = Path(__file__).with_name("core_twentytwo_point_e7.json")


def use_point(path=None) -> None:
    """Point the SM-embedding machinery (and core_twenty) at a frozen spectrum: None = point B
    (core_twenty's default), or a JSON from build_point (E7_DATA: the su(4)_1 point)."""
    ct = _ct()
    ct.use_data(ct.Path(__file__).with_name("core_twenty_point_b.json") if path is None
                else path)
    for f in (g0_roots_b, _weights_obj, _cone_data):
        f.cache_clear()


def _factor_cartan(f: dict) -> tuple:
    """(Cartan matrix rows, simple-root norms as strings, level) of a frozen g0 factor."""
    sr = f["simple"]
    ck = tuple(tuple(int(2 * _fip(a, b) / _fip(b, b)) for b in sr) for a in sr)
    nm = tuple(str(_fip(a, a)) for a in sr)
    return ck, nm, F(2) / max(_fip(a, a) for a in sr)


def ps_index_frozen() -> dict:
    """Pati-Salam index on the frozen spectrum (use_point): su(4) x su(2)_L x su(2)_R for every
    ordered pair of su(2) factors, other factors and u(1)s summed; n_L, n_R in both su(4)
    orientations as pati_salam_new. Weight-level peeling with exact characters."""
    from strings4d.core_seventeen import character

    ct = _ct()
    facs = ct.point_b()["factors"]
    types = [f["type"] for f in facs]
    i4 = types.index("su(4)")
    ck4, nm4, lv4 = _factor_cartan(facs[i4])
    s2 = [i for i, t in enumerate(types) if t == "su(2)"]
    fw = ct.fermion_weights()
    fund = next(lab for lab in itertools.product(range(2), repeat=3)
                if sum(lab) == 1 and sum(character(ck4, nm4, lab).values()) == 4)
    fundb = _conj_hw(ck4, nm4, fund)
    out = []
    for il, ir in itertools.permutations(s2, 2):
        aL, aR = facs[il]["simple"][0], facs[ir]["simple"][0]
        wt = Counter()
        for w, m in fw.items():
            l4 = tuple(int(2 * _fip(w, a) / _fip(a, a)) for a in facs[i4]["simple"])
            wt[(l4, int(2 * _fip(w, aL) / _fip(aL, aL)), int(2 * _fip(w, aR) / _fip(aR, aR)))] += m
        irr = Counter()
        wt = +wt

        def height(x):
            return (sum(x[0]), x[1], x[2])

        while wt:
            top = max(wt, key=height)
            l4, nl, nr = top
            assert min(l4) >= 0 and nl >= 0 and nr >= 0
            mult = wt[top]
            irr[top] += mult
            for w4, m4 in character(ck4, nm4, l4).items():
                for tl in range(-nl, nl + 1, 2):
                    for tr in range(-nr, nr + 1, 2):
                        wt[(w4, tl, tr)] -= m4 * mult
            wt = +wt
            assert all(v >= 0 for v in wt.values())
        signed = Counter()
        for (l4, nl, nr), m in irr.items():
            signed[(l4, nl + 1, nr + 1)] += m
            signed[(_conj_hw(ck4, nm4, l4), nl + 1, nr + 1)] -= m
        for name, f, fb in (("4", fund, fundb), ("4b", fundb, fund)):
            out.append({"L": (il, str(_factor_cartan(facs[il])[2])),
                        "R": (ir, str(_factor_cartan(facs[ir])[2])), "orientation": name,
                        "n_L": signed[(f, 2, 1)], "n_R": signed[(fb, 1, 2)]})
    fam = max((min(r["n_L"], r["n_R"]) for r in out), default=0)
    return {"pairs": out, "families": max(fam, 0), "level_su4": lv4}


def ps_hypercharge_counts(i_l: int, i_r: int) -> dict:
    """Frozen spectrum (use_point): su(3)_c in su(4) (4 -> 3 + 1), su(2)_L = factor i_l, and the
    Pati-Salam hypercharge Y = T3_R + (B - L) / 2 (T3_R in factor i_r, B - L the su(4) Cartan
    element commuting with su(3), 1/3 on the quarks and -1 on the lepton of the 4). Y lies in the
    semisimple Cartan, so every vacuum of full g0-singlets leaves it unbroken. Returns the SM
    counts n_Q, ..., n_e in both su(3) orientations (and both B - L signs), and the hypercharge
    level k_Y = 2 |Y|^2 (lattice metric; 5/3 for level-one Pati-Salam)."""
    ct = _ct()
    facs = ct.point_b()["factors"]
    fr = ct.factor_roots()
    su4 = list(fr[[f["type"] for f in facs].index("su(4)")])
    a3 = next(s for s in su3_embeddings() if s[2] == [f["type"] for f in facs].index("su(4)"))
    s2 = (facs[i_l]["simple"][0],)
    a_r = facs[i_r]["simple"][0]
    s3r = [a3[0][0], a3[1][0]]
    gi = ct.point_b()["gi"]
    # B - L: in the span of the su(4) roots, orthogonal to the su(3) roots
    span = sp.Matrix([[sp.Rational(str(x)) for x in r] for r in su4[:]]).T
    cons = sp.Matrix([[sp.Rational(str(x)) for x in r] for r in s3r]) * gi * span
    ns = cons.nullspace()
    v = span * ns[0]
    bl = tuple(F(str(x)) for x in v)
    # normalise on the fundamental weights present: values must be {1/3 (x3), -1}
    fw = ct.fermion_weights()
    vals = sorted({_fip(w, bl) for w in fw if any(_fip(w, a) for a in su4)}, key=abs)
    scale = None
    for x in vals:
        if x:
            for target in (F(1, 3), F(-1)):
                sc = target / x
                if all((_fip(w, bl) * sc) * 3 == int((_fip(w, bl) * sc) * 3) for w in fw):
                    scale = sc
                    break
        if scale:
            break
    out = {}
    yv0 = tuple(a_r[i] / _fip(a_r, a_r) + scale * bl[i] / 2 for i in range(len(bl)))
    out["k_Y"] = 2 * _fip(yv0, yv0)
    z = _commutant(a3, s2)
    net = sm_net(a3, s2)["net"]
    zm = sp.Matrix([[sp.Rational(str(x)) for x in zz] for zz in z]) * gi
    for sgn in (1, -1):
        yv = [sp.Rational(str(a_r[i] / _fip(a_r, a_r) + sgn * scale * bl[i] / 2))
              for i in range(len(bl))]
        # y with sum_i y_i ip(w, z_i) = ip(w, yv) for all w: solve z G y = G yv on the span
        target = (sp.Matrix([yv]) * gi).T
        sol = (zm * zm.T).solve(zm * target)
        y = tuple(F(str(x)) for x in sol)
        for flip in (False, True):
            out[(sgn, flip)] = _counts(net, _targets(flip), y)
    return out
