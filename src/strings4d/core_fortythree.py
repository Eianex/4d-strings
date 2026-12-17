"""R780-R784: the confined-charge window (R730) on the spectator Wilson-line models (core-43).

Author: opus-5.5-high (2026-12-17). Note: notes/core-43.md. Only the primes 2 and 3.

core-41 (R763/R764) found that the 13 spectator character lines of D4 + E8^2 with a^2 = 0 (mod 3)
admit consistent Z6-II Wilson-line models (19683 per line) and sampled 52 of them (4 per line):
their g0 takes five forms (types A, B, B', C, C'). Types B and B' carry a level-1 su(3) and a
level-1 su(2), in different simple factors, so with quantised charges k_Y >= 17/3 (R720). Here:

  1. the full chi-free massless chiral spectrum of sampled models, including the Wilson-line
     (A-twisted) states: the neighbour lattice Gamma' already contains them, so the core-21
     machinery (untwisted E_1..E_3, the theta Lepowsky module, theta^2/theta^4 and theta^3 ground
     states) is run on Gamma' (`spectrum`). The Gamma' basis of core-41 has coefficients up to
     2e10 in Gamma coordinates, which overflows int64 in the twisted-module cocycles; we LLL-reduce
     it first (`reduce_basis`; with it the theta relations hold to 1e-8, without it they fail);
  2. anomaly checks (`anomaly_checks`): the cubic anomaly of every non-abelian factor and the
     universal Green-Schwarz form of the whole cubic tensor, Tr(xyz) = c sym[(t.x) B(y, z)] with
     t = sum of all weights (the anomalous direction) and B the invariant form;
  3. the R730 filter (`r730_filter`): a hidden centre class with h_c = 1/12 or 1/24 (mod 1) must
     exist for k_Y = 4/3 or 3/2 with confined fractional charges;
  4. for completeness, the exact confined three-family search of core-38 with every hidden glue
     class (`confined_scan_b`), including the commutant su(2)' of su(2)_L inside sp(4)_1.
"""

from __future__ import annotations

import itertools
import json
import math
from fractions import Fraction
from functools import cache
from pathlib import Path

import numpy as np
import sympy as sp

from strings4d import core_fortyone as c41
from strings4d import core_thirtyeight as c38
from strings4d import core_twentysix as c26

F = Fraction
K = c26.BALANCED
HERE = Path(__file__).resolve().parents[2]
DATA = HERE / "tests" / "data" / "core43.json"
SECT = {"untwisted": 0, "theta": 1, "theta2": 2, "theta3": 3, "theta4": 4}


# ------------------------------------------------------------------------ the models


def line_of(key: str) -> tuple[int, tuple]:
    """'3:(0, 0, 1, ...)' -> (3, (0, 0, 1, ...))."""
    p, f = key.split(":")
    return int(p), tuple(int(x) for x in f.strip("()").split(","))


@cache
def stable_groups(key: str) -> tuple:
    p, f = line_of(key)
    fs = c41.full_scan(p, f)
    vb = c41.full_space(p, f)["basis"]
    return tuple((np.array(x["U"], dtype=np.int64) @ vb, tuple(x["anti"])) for x in fs["stable"])


def sample_index(key: str, j: int, per_line: int = 4) -> int:
    """Index in the sorted list of stable groups of the j-th R764 sample (as core41_wilson)."""
    n = len(stable_groups(key))
    picks = sorted({int(i * (n - 1) / max(1, per_line - 1)) for i in range(per_line)})
    return picks[j]


def reduce_basis(nb: dict, perm: np.ndarray | None = None) -> dict:
    """The same neighbour lattice with an LLL-reduced basis (coefficients in Gamma coordinates
    reduced as integer vectors den * b; perm: optional column order used for the reduction, which
    changes the reduced basis but not the lattice): small Gram and g entries."""
    from sympy import ZZ
    from sympy.polys.matrices import DomainMatrix

    b = nb["basis"]
    den = 1
    for x in b.flat:
        den = math.lcm(den, F(x).denominator)
    n = b.shape[1]
    perm = np.arange(n) if perm is None else np.asarray(perm)
    rows = [[ZZ(int(F(r[j]) * den)) for j in perm] for r in b]
    red = DomainMatrix(rows, (len(rows), n), ZZ).lll().to_Matrix().tolist()
    inv = np.argsort(perm)
    nbas = np.array([[F(int(r[j]), den) for j in inv] for r in red], dtype=object)
    pt = c41.point()
    gram = nbas.dot(pt["gm"].astype(object)).dot(nbas.T)
    bi = np.array(sp.Matrix(nbas.tolist()).inv().tolist(), dtype=object)
    gg = nbas.dot(pt["g"].astype(object)).dot(bi)
    out = {**nb, "basis": nbas, "binv": bi, "gram": gram, "g": gg}
    assert abs(sp.Matrix(nbas.tolist()).det()) == abs(sp.Matrix(b.tolist()).det())
    return out


def smith_size(nb: dict) -> dict:
    """Largest integers the twisted-module code (core_twentyone.lattice_data and TwistedGround
    for theta^2, theta^3, with `snf`) stores in int64 for this basis. 'quad': the adapted bases
    and S (they enter quadratic cocycle products such as basis P basis^T: must stay below
    ~1e8); 'lin': T and the inverse basis (only linear uses: coordinates)."""
    from strings4d.lattice_lift import integer_kernel

    gm = sp.Matrix([[int(x) for x in r] for r in nb["gram"]])
    g = sp.Matrix([[int(x) for x in r] for r in nb["g"]])
    n = gm.shape[0]
    quad = lin = 0

    def mx(m):
        return max(abs(int(x)) for x in m)

    for k in (1, 2, 3):
        gk = g**k
        ifix = integer_kernel(gk - sp.eye(n))
        kk = integer_kernel(gm * ifix.T)
        mk = (gk - sp.eye(n)) * kk.T * (kk * kk.T).inv()
        _, s, t = snf(mk)
        kp = t.inv() * kk
        quad, lin = max(quad, mx(kp), mx(s)), max(lin, mx(t))
        if k == 1:
            _, _, t0 = snf(kk)
            basis = kp.col_join(t0.inv()[kk.shape[0]:, :])
            quad, lin = max(quad, mx(basis)), max(lin, mx(basis.inv()))
    return {"quad": quad, "lin": lin}


def model(key: str, idx: int) -> dict:
    """Neighbour lattice of stable group idx of line key, LLL-reduced, with its consistency
    (core_fortyone.consistency) and the size of its twisted-module integers (`smith_size`)."""
    p, _ = line_of(key)
    ub, anti = stable_groups(key)[idx]
    nb = reduce_basis(next(x for x in c41.neighbours(ub, p) if x["anti"] == anti))
    size = smith_size(nb)
    assert size["quad"] < 10**6 and size["lin"] < 10**12, size
    cs = c41.consistency(nb)
    assert cs["ok"], cs
    return {**nb, "smith_size": size}


# ------------------------------------------------------------------------ the spectrum


def _ground_weights(m21, k: int) -> dict:
    return c26._ground_weights(m21, k, K)


def invariant_matrix(m) -> np.ndarray:
    """B(cart_i, cart_j) for the Cartan basis of g0: core_twentysix.invariant_form evaluated in
    one batch per simple ideal (one tensordot per ideal instead of two per pair; the same
    formula: Killing_c / (2 h_c) on each ideal, the lattice metric on the centre)."""
    ct_ = m.ct
    ca = ct_.current_algebra(K)
    ads = np.array(ct_.fixed_subalgebra(K)["ads"])
    nh, rootc, glf = ca["nh"], ca["rootc"], ca["gram_l"]
    roots = np.array(ca["roots"], dtype=np.int64)
    gm = np.array([[int(x) for x in r] for r in ct_.model_basis(K)["gram"].tolist()])
    comp = c26._components(roots, gm)
    cart = ct_.gauge_algebra(K)["cartan"]
    r = cart.shape[1]
    out = np.zeros((r, r), dtype=complex)
    allc = []
    for cc in sorted(set(comp)):
        idx = [i for i, x in enumerate(comp) if x == cc]
        cols = rootc[idx].T
        u, sv, _ = np.linalg.svd(cols)
        bas = u[:, :int(np.sum(sv > 1e-8))]
        allc.append(bas)
        pc = bas @ np.linalg.inv(bas.T @ glf @ bas) @ bas.T @ glf
        hc = len(idx) / bas.shape[1]
        xs = np.zeros_like(cart)
        xs[:nh] = pc @ cart[:nh]
        for i in idx:
            xs[nh + i] = cart[nh + i]
        ax = np.tensordot(xs.T, ads, axes=(1, 0))            # (r, d, d)
        out += np.einsum("iab,jba->ij", ax, ax) / (2 * hc)
    if allc:
        rb = np.hstack(allc)
        pr = rb @ np.linalg.pinv(rb.T @ glf @ rb) @ rb.T @ glf
    else:
        pr = np.zeros((nh, nh))
    pz = (np.eye(nh) - pr) @ cart[:nh]
    return out + pz.T @ glf @ pz


SNF_PATCH = (("from sympy.matrices.normalforms import smith_normal_decomp",
              "from strings4d.core_fortythree import snf as smith_normal_decomp"),)


def modules(nb: dict, tag: str = "") -> dict:
    """core_fortyone.modules with core_twentyone using `snf` (small Smith transforms) instead of
    sympy's smith_normal_decomp, whose transforms overflow int64 on some neighbour lattices."""
    mods = c41.modules(nb, tag)
    m21 = c26._fresh("strings4d.core_twentyone", SNF_PATCH)
    m21.ct = mods["ct"]
    return {**mods, "c21": m21}


def sector_weights(nb: dict, tag: str = "") -> dict:
    """h0 weights of every candidate chiral state, by sector and sigma class: untwisted E_1..E_3,
    the 78 theta states, the theta^2 and theta^3 ground states by sigma eigenvalue class j
    (j = 0..5), plus the private modules (for labels and the invariant form) and the theta
    relation residuals (core_twentyone.Twisted.check_relations)."""
    mods = modules(nb, tag)
    m = mods["c21"]
    rel = m.twisted(K).check_relations()
    un = m.untwisted_h0_weights(K)
    return {"m": m, "B": invariant_matrix(m), "untwisted": [mu for j in (1, 2, 3) for mu in un[j]],
            "theta": list(m.theta_weights(K)), "g2": _ground_weights(m, 2),
            "g3": _ground_weights(m, 3),
            "theta_relations": {"sigma_err": rel["sigma_relation_err"],
                                "cocycle_err": rel["cocycle_err"]}}


def chiral(sw: dict, classes: tuple) -> dict:
    """Chiral weights for the class choice (theta2_L, theta2_R, theta3_L); the Gepner choice is
    (2, 5, 3) (core_twentysix.CLASSES)."""
    l2, r2, l3 = classes
    return {"untwisted": sw["untwisted"], "theta": sw["theta"], "theta2": sw["g2"].get(l2, []),
            "theta4": [-mu for mu in sw["g2"].get(r2, [])], "theta3": sw["g3"].get(l3, [])}


def raw_of(sw: dict, classes: tuple, tag: str = "") -> dict:
    """The chi-free chiral spectrum for a class choice in the format of core_thirtytwo
    .build_balanced_point (labels, sectors, q, kform, roots, factors)."""
    from strings4d import core_trinification as tri

    m = sw["m"]
    cw = chiral(sw, classes)
    labs = {s: [m.labels(mu, K) for mu in ws] for s, ws in cw.items()}
    gf = m.g0_factors(K)["factors"]
    w = np.array([mu for s in cw for mu in cw[s]], dtype=complex)
    rows: list[int] = []
    for i in range(len(w)):
        if np.linalg.matrix_rank(w[rows + [i]], tol=1e-6) > len(rows):
            rows.append(i)
    binv = np.linalg.inv(w[rows])
    g = sw["B"]
    kf = 2 * binv.T @ g @ binv

    def fr(x, d=100000):
        f = F(float(np.real(x))).limit_denominator(d)
        assert abs(float(f) - np.real(x)) < 1e-7 and abs(np.imag(x)) < 1e-7
        return str(f)

    q = tri.real_weights(cw)
    return {"name": tag, "classes": list(classes),
            "factors": [[f["type"], f["rank"]] for f in gf],
            "labels": [[list(x) for x in lb] for s in labs for lb in labs[s]],
            "sectors": [s for s in cw for _ in cw[s]],
            "q": [[fr(v, 1000) for v in row] for row in q],
            "kform": [[fr(x) for x in row] for row in kf],
            "roots": [[[fr(x) for x in (np.array(a) @ binv)] for a in f["simple"]] for f in gf],
            "class_counts": {str(k): {str(j): len(v) for j, v in sorted(sw[f"g{k}"].items())}
                             for k in (2, 3)},
            "theta_relations": sw["theta_relations"], "rank": int(g.shape[0])}


def quick_anomaly(sw: dict, classes: tuple, trials: int = 4, seed: int = 5) -> dict:
    """Universal Green-Schwarz form of the cubic tensor for a class choice, on the complex h0
    weights: Tr(xyz) = c sym[(t.x) B(y, z)] for Cartan elements x, y, z (coefficients on
    gauge_algebra cartan), t.x = Tr x, B the invariant form normalised to the lattice metric
    (core_twentysix.invariant_form). Returns the relative residual and c; the gravitational
    anomaly matches the mixed one iff c = 1/12 ((1/k) Tr Q_A T^2 = c (Tr Q_A) / 2 against
    Tr Q_A / 24). A cheap screen over the class choices (6: which theta^2 class is
    left-handed, times the 3 theta^3 classes)."""
    w = np.array([mu for ws in chiral(sw, classes).values() for mu in ws], dtype=complex)
    g = sw["B"]
    t = w.sum(axis=0)
    rng = np.random.default_rng(seed)
    lhs, rhs = [], []
    for _ in range(trials):
        x, y, z = rng.normal(size=(3, w.shape[1]))
        lhs.append(np.sum((w @ x) * (w @ y) * (w @ z)))
        rhs.append((t @ x) * (y @ g @ z) + (t @ y) * (x @ g @ z) + (t @ z) * (x @ g @ y))
    lhs, rhs = np.array(lhs), np.array(rhs)
    if np.max(np.abs(rhs)) < 1e-9:
        return {"res": float(np.max(np.abs(lhs))), "c": 0.0, "t": 0.0}
    c = np.vdot(rhs, lhs) / np.vdot(rhs, rhs).real
    return {"res": float(np.max(np.abs(lhs - c * rhs)) / max(1.0, float(np.max(np.abs(lhs))))),
            "c": complex(c), "t": float(np.linalg.norm(t))}


# ------------------------------------------------------------------------ anomalies


def _arrays(raw: dict) -> tuple:
    q = np.array([[float(F(x)) for x in r] for r in raw["q"]])
    kf = np.array([[float(F(x)) for x in r] for r in raw["kform"]])
    return q, kf


def anomaly_checks(raw: dict, trials: int = 6, seed: int = 3) -> dict:
    """(a) Tr h^3 = 0 for generic Cartan elements of every non-abelian factor of rank >= 2
    (core_thirtytwo.balanced_anomalies); (b) universal Green-Schwarz form of the whole cubic
    tensor: for random X, Y, Z in the real weight coordinates of raw (charge q . X),
    Tr(XYZ) = c [(t.X) B(Y,Z) + (t.Y) B(X,Z) + (t.Z) B(X,Y)], t = sum of the weights
    (Tr X = t . X), B(X, X') = X . kform . X' / 2 the invariant form normalised to the lattice
    metric; c fitted, residual relative to the size of the tensor; (c) the gravitational
    anomaly agrees with the mixed ones iff c = 1/12 ((1/k_a) Tr Q_A T_a^2 = c Tr Q_A / 2 against
    Tr Q_A / 24, Tr_fund T^2 = 1/2, k = 2 B(T, T))."""
    q, kf = _arrays(raw)
    bf = kf / 2
    n = q.shape[1]
    t = q.sum(axis=0)
    rng = np.random.default_rng(seed)
    cub = [x for x in c38_free_cubic(raw) if x is not None]
    lhs, rhs = [], []
    for _ in range(trials):
        x, y, z = rng.normal(size=(3, n))
        lhs.append(float(np.sum((q @ x) * (q @ y) * (q @ z))))
        rhs.append(float((t @ x) * (y @ bf @ z) + (t @ y) * (x @ bf @ z) + (t @ z) * (x @ bf @ y)))
    lhs, rhs = np.array(lhs), np.array(rhs)
    tnorm = float(np.linalg.norm(t))
    if tnorm < 1e-9:
        c, res = 0.0, float(np.max(np.abs(lhs)))
    else:
        c = float(lhs @ rhs / (rhs @ rhs))
        res = float(np.max(np.abs(lhs - c * rhs)) / max(1.0, float(np.max(np.abs(lhs)))))
    out = {"cubic_nonabelian": cub, "cubic_zero": all(abs(x) < 1e-6 for x in cub),
           "t_norm": tnorm, "gs_c": c, "gs_residual": res,
           "gs_ok": res < 1e-6 and abs(c - 1 / 12) < 1e-6}
    if tnorm > 1e-9:
        a = np.linalg.solve(bf, t)                     # the anomalous generator: B(a, X) = t . X
        out["tr_qa"] = float(np.sum(q @ a))
        out["b_aa"] = float(a @ bf @ a)
    return out


def c38_free_cubic(raw: dict) -> list:
    from strings4d import core_thirtytwo as c32

    return c32.balanced_anomalies(raw)


# ------------------------------------------------------------------------ R730 filter


def factor_kind(typ: str, rank: int, level: float) -> str:
    """g0 factor -> group name for core_thirtyeight.classes ('BCFG2:8' is sp(4))."""
    if typ.startswith("A"):
        return f"su({rank + 1})"
    if typ.startswith("D"):
        return f"so({2 * rank})"
    if typ.startswith("E"):
        return typ
    if typ.startswith("BCFG"):
        nroots = int(typ.split(":")[1])
        if rank == 2 and nroots == 8:
            return "sp(4)"
        if rank == 2 and nroots == 12:
            return "G2"
        raise ValueError(typ)
    if typ == "su(2)":
        return "su(2)"
    return typ


def hidden_options(g0: list, colour: int, weak: tuple) -> list:
    """Hidden factors (level, name, centre weights) once colour = level-1 su(3) factor `colour`
    and su(2)_L = a level-1 su(2) (weak = (factor, kind): kind 'factor' for an su(2)_1 factor,
    'sp4-long' for a long root of sp(4)_1, whose commutant there is another su(2)_1)."""
    out = []
    for i, (name, lv) in enumerate(g0):
        lv = F(lv).limit_denominator(12)
        if i == colour:
            continue
        if i == weak[0]:
            if weak[1] == "sp4-long":
                out.append(("su(2)'", F(1), [h for _, h in c38.classes("su(2)", 1)]))
            continue
        if name == "G2":
            out.append((name, lv, [F(0)]))
            continue
        out.append((name, lv, [h for _, h in c38.classes(name, int(lv))]))
    return out


def r730_filter(g0: list) -> dict:
    """Every (colour, su(2)_L) choice of level 1 in different factors and every combination of
    hidden centre classes: the set of h_c mod 1, and whether 1/12 or 1/24 occurs (k_Y = 4/3 or
    3/2 with confined charges, R730/R731). g0 = [(name, level)] with names su(n), sp(4), ..."""
    emb = []
    for ic, (nc, lc) in enumerate(g0):
        if nc != "su(3)" or abs(float(lc) - 1) > 1e-9:
            continue
        for iw, (nw, lw) in enumerate(g0):
            if iw == ic or abs(float(lw) - 1) > 1e-9:
                continue
            if nw == "su(2)":
                emb.append((ic, (iw, "factor")))
            elif nw == "sp(4)":
                emb.append((ic, (iw, "sp4-long")))
    rows = []
    for ic, w in emb:
        hid = hidden_options(g0, ic, w)
        hs = sorted({sum(c, F(0)) % 1 for c in itertools.product(*[h for _, _, h in hid])})
        win = {F(1, 12): F(4, 3), F(1, 24): F(3, 2)}
        rows.append({"colour": ic, "weak": list(w), "hidden": [[n, str(lv)] for n, lv, _ in hid],
                     "h_mod1": [str(h) for h in hs],
                     "window": [str(win[h]) for h in hs if h in win],
                     "pass": any(h in win for h in hs)})
    return {"embeddings": rows, "pass": any(r["pass"] for r in rows)}


def g0_names(raw_g0: list) -> list:
    """core-41 g0 rows [['su(3)', 1.0], ...] -> [(name, Fraction level)]."""
    return [(n, F(lv).limit_denominator(12)) for n, lv in raw_g0]


def to_json(x):
    return c41.to_json(x)


def load() -> dict:
    return json.loads(DATA.read_text())


# ------------------------------------------------- confined three-family search (core-38 style)


def _ip(raw: dict, a: list, b: list) -> F:
    """Invariant product of two weight vectors of raw (2 a . kform^-1 . b, roots of norm 2 for
    level 1)."""
    ki = sp.Matrix([[sp.Rational(str(v)) for v in r] for r in raw["kform"]]).inv()
    va = sp.Matrix([sp.Rational(str(x)) for x in a])
    vb = sp.Matrix([sp.Rational(str(x)) for x in b])
    return F(str(2 * (va.T * ki * vb)[0, 0]))


def cartan(raw: dict, f: int) -> tuple:
    """Cartan matrix of factor f in the stored order of its simple roots (not always a chain:
    the su(6) of core-32 is stored as 3 - 2 - 0 - 1 - 4)."""
    ki = np.linalg.inv(np.array([[float(F(x)) for x in r] for r in raw["kform"]]))
    rs = [np.array([float(F(x)) for x in a]) for a in raw["roots"][f]]
    return tuple(tuple(int(round(2 * (a @ ki @ b) / (b @ ki @ b))) for b in rs) for a in rs)


def sp4_roles(raw: dict, f: int) -> dict:
    """For an sp(4) factor f of raw: index of its long simple root, of its short one, and the
    long root r' = 2 short + long orthogonal to the long simple root (the commutant su(2)')."""
    rs = raw["roots"][f]
    n0, n1 = _ip(raw, rs[0], rs[0]), _ip(raw, rs[1], rs[1])
    il, ish = (0, 1) if n0 > n1 else (1, 0)
    rp = [str(2 * F(a) + F(b)) for a, b in zip(rs[ish], rs[il], strict=True)]
    assert _ip(raw, rp, rs[il]) == 0 and _ip(raw, rp, rp) == _ip(raw, rs[il], rs[il])
    return {"long": il, "short": ish, "rprime": rp}


def hidden_chars(raw: dict, colour_f: int, weak: tuple) -> list:
    """Hidden centre characters once colour = factor colour_f and su(2)_L = weak ((f, 'factor')
    or (f, 'sp4-long')): [(label, h, fn(labels) -> phase mod 1, roots kept unbroken)], one per
    non-trivial centre class of every other factor (h from core_thirtyeight.factor_data: e.g.
    su(3)_2 triality, h = 2/3; su(2)_2, h = 1/2; su(2)_4, h = 1), plus, for su(2)_L inside
    sp(4)_1, the commutant su(2)'_1 (doublet label a_s + a_l, h = 1/4)."""
    weak_f, kind = weak
    fd = c38.factor_data(raw)
    out = []
    for f, (typ, _rank) in enumerate(raw["factors"]):
        if f in (colour_f, weak_f):
            continue
        lv = fd[f]["level"]
        for _row, (node, h) in sorted(fd[f]["classes"].items(), key=lambda kv: kv[1][1]):
            coef = fd[f]["ainv"][node]
            out.append((f"{typ}[{f}]{lv}:{node}", h,
                        (lambda lb, f=f, coef=coef: sum((F(a) * x for a, x in
                                                         zip(lb[f], coef, strict=True)), F(0))),
                        [list(r) for r in raw["roots"][f]]))
    if kind != "sp4-long":
        return out
    ro = sp4_roles(raw, weak_f)
    il, ish = ro["long"], ro["short"]
    out.append((f"su(2)'[{weak_f}]", F(1, 4),
                (lambda lb, f=weak_f: F(lb[f][ish] + lb[f][il], 2)), [ro["rprime"]]))
    return out


def confined_point_x(raw: dict, colour: tuple, weak: tuple, chars: list, conj: bool):
    """core_thirtyeight.confined_point with arbitrary hidden centre characters: chars =
    [(label, h, fn, keep_roots)]; chi(state) = sum fn(labels) mod 1; the keep_roots stay
    unbroken (Y orthogonal). Returns (pt, chi)."""
    from strings4d import core_thirty as c30

    kq = [[F(x) for x in r] for r in raw["kform"]]
    labs = [tuple(tuple(x) for x in lb) for lb in raw["labels"]]
    qs = [tuple(F(x) for x in r) for r in raw["q"]]
    fc, ic = colour
    fw, iw = weak
    roots = [[F(x) for x in raw["roots"][fc][ic]], [F(x) for x in raw["roots"][fc][ic + 1]],
             [F(x) for x in raw["roots"][fw][iw]]]
    ws, chis = [], []
    for lb, qq, s in zip(labs, qs, raw["sectors"], strict=True):
        ws.append((qq, (lb[fc][ic], lb[fc][ic + 1]), lb[fw][iw], SECT.get(s, s)))
        chis.append(c38._frac(sum((fn(lb) for _, _, fn, _ in chars), F(0))))
    ta = tuple(sum((r[j] for r in qs), F(0)) for j in range(len(qs[0])))
    pt = c30._reduce(f"{raw['name']}[glue {[c[0] for c in chars]}]", ws, kq, roots, ta,
                     [True] * len(ws), True, {"states": len(ws)})
    basis = c30.nullspace(roots, len(kq))

    def red(w):
        return tuple(c30._dot(w, b) for b in basis)

    for _, _, _, keep in chars:
        for a in keep:
            pt.fixed.append(red([F(x) for x in a]))
    bychi: dict = {}
    for (w, _, _, _), ch in zip(ws, chis, strict=True):
        if bychi.setdefault(red(w), ch) != ch:
            raise AssertionError("hidden class not constant on a reduced row")
    chi = [bychi[r] for _, _, r, _ in pt.mults]
    if conj:
        pt = c30.conjugate(pt)
        chi = [c38._frac(-c) for c in chi]
    return pt, chi


def glue_sets(raw: dict, colour_f: int, weak: tuple) -> list:
    """All products of hidden centre classes, at most one non-trivial class per hidden factor
    (both triality classes of an su(3) kept), with the total simple-current weight h_c."""
    chars = hidden_chars(raw, colour_f, weak)
    byf: dict = {}
    for c in chars:
        byf.setdefault(c[0].split(":")[0], []).append(c)
    out = []
    for combo in itertools.product(*[[None, *v] for v in byf.values()]):
        sel = [c for c in combo if c is not None]
        out.append((sel, sum((c[1] for c in sel), F(0))))
    return out


def confined_scan(raw: dict, colour_f: int, weak: tuple, cap: float = 1.7,
                  window_only: bool = False) -> list:
    """Exact 3-family k_Y floor below cap with charges quantised modulo each hidden glue class
    (core_thirtyeight.confined_floor), both readings (direct and CP-conjugate). window_only:
    only the classes whose R730 minimum k_min(h_c) is 4/3 or 3/2."""
    iw = sp4_roles(raw, weak[0])["long"] if weak[1] == "sp4-long" else 0
    out = []
    for sel, h in glue_sets(raw, colour_f, weak):
        if window_only and c38.kmin(h) not in (F(4, 3), F(3, 2)):
            continue
        for conj in (False, True):
            pt, chi = confined_point_x(raw, (colour_f, 0), (weak[0], iw), sel, conj)
            r = c38.confined_floor(pt, chi, 3, cap)
            out.append({"glue": [c[0] for c in sel], "h": str(h), "kmin": str(c38.kmin(h)),
                        "conj": conj, "exact": None if r["exact"] is None else str(r["exact"]),
                        "index": r.get("index"), "admissible": r["admissible"],
                        "lattice_points": r["lattice_points"]})
    return out


# --------------------------------------------------------------- content under the SM subgroup

A1 = ((2,),)
A2 = ((2, -1), (-1, 2))


def sub_labels(raw: dict, colour_f: int, weak: tuple) -> tuple:
    """Per state, labels under the simply-laced subgroup su(3)_c x su(2)_L [x su(2)'] x (the
    other factors, simply laced). weak = (f, 'factor') for an su(2)_1 factor, or (f, 'sp4-long')
    for the long simple root of sp(4)_1, whose labels (a_s, a_l) give su(2)_L: a_l and the
    commutant su(2)': a_s + a_l. Returns (names, cartans, labels)."""
    wf, kind = weak
    fd = c38.factor_data(raw)
    names, cms, idx = ["su(3)_c", "su(2)_L"], [A2, A1], []
    if kind == "sp4-long":
        ro = sp4_roles(raw, wf)
        il, ish = ro["long"], ro["short"]
        names.append("su(2)'")
        cms.append(A1)
    for f, (typ, rank) in enumerate(raw["factors"]):
        if f in (colour_f, wf):
            continue
        if not typ.startswith("A"):
            raise ValueError(typ)
        names.append(f"su({rank + 1})_{fd[f]['level']}")
        cms.append(cartan(raw, f))
        idx.append(f)
    labs = []
    for lb in raw["labels"]:
        row = [tuple(lb[colour_f])]
        if kind == "sp4-long":
            row += [(lb[wf][il],), (lb[wf][ish] + lb[wf][il],)]
        else:
            row += [tuple(lb[wf])]
        row += [tuple(lb[f]) for f in idx]
        labs.append(tuple(row))
    return names, cms, labs


def sm_embeddings(raw: dict) -> list:
    """(colour factor, weak) choices of level 1 in different factors: colour = an A2 factor of
    level 1; su(2)_L = an A1 factor of level 1 or the long simple root of an sp(4)_1."""
    fd = c38.factor_data(raw)
    out = []
    for fc, (tc, _rc) in enumerate(raw["factors"]):
        if not (tc == "A2" and fd[fc]["level"] == 1):
            continue
        for fw, (tw, _rw) in enumerate(raw["factors"]):
            if fw == fc or fd[fw]["level"] != 1:
                continue
            if tw == "A1":
                out.append((fc, (fw, "factor")))
            elif tw.startswith("BCFG") and tw.endswith(":8"):
                out.append((fc, (fw, "sp4-long")))
    return out


def sm_content(raw: dict) -> list:
    """For every level-1 (colour, su(2)_L) choice: the irreps under su(3)_c x su(2)_L x ...,
    the number of (3, 2) and (3bar, 2) multiplets (any hidden representation) and the net
    chiral (3, 2) index (the number of quark-doublet families allowed before hypercharge)."""
    out = []
    for fc, weak in sm_embeddings(raw):
        names, cms, labs = sub_labels(raw, fc, weak)
        dec = peel(labs, cms)
        n32 = sum(m * _hdim(hw[2:], cms[2:])
                  for hw, m in dec.items() if hw[0] == (1, 0) and hw[1] == (1,))
        n3b2 = sum(m * _hdim(hw[2:], cms[2:])
                   for hw, m in dec.items() if hw[0] == (0, 1) and hw[1] == (1,))
        ntrip = sum(m * _hdim(hw[1:], cms[1:]) for hw, m in dec.items()
                    if hw[0] in ((1, 0), (0, 1)))
        out.append({"colour": fc, "weak": list(weak), "names": names,
                    "n_3_2": n32, "n_3bar_2": n3b2, "net_3_2": n32 - n3b2,
                    "colour_triplets": ntrip,
                    "irreps": sorted([[[list(x) for x in hw], m] for hw, m in dec.items()])})
    return out


def _hdim(hws: tuple, cms: list) -> int:
    from strings4d import core_twentyone as c21

    return int(np.prod([sum(c21._freudenthal(np.array(cm), h).values())
                        for h, cm in zip(hws, cms, strict=True)]))


def peel(labs: list, cms: list) -> dict:
    """Irreps (highest weights) of a product of simply-laced factors in a multiset of labels."""
    from collections import Counter

    from strings4d import core_twentyone as c21

    wts = Counter(labs)
    fw: dict = {}
    dec: Counter = Counter()
    # height of a weight = sum of its simple-root coefficients (C^-1 rows): a weight of maximal
    # height is dominant, so it is the highest weight of an irrep (the sum of Dynkin labels is
    # not monotone for rank >= 3 and can pick a non-dominant weight)
    hts = [np.linalg.inv(np.array(cm, dtype=float)).sum(axis=1) for cm in cms]

    def height(t):
        return sum(float(np.dot(h, x)) for h, x in zip(hts, t, strict=True))

    while wts:
        top = max(wts, key=lambda t: (round(height(t), 9), t))
        m = wts[top]
        dec[top] += m
        parts = []
        for f, hw in enumerate(top):
            if (f, hw) not in fw:
                fw[(f, hw)] = c21._freudenthal(np.array(cms[f]), hw)
            parts.append(list(fw[(f, hw)].items()))
        for combo in itertools.product(*parts):
            w_ = tuple(x for x, _ in combo)
            wts[w_] -= m * int(np.prod([y for _, y in combo]))
        wts = Counter({k: v for k, v in wts.items() if v})
        assert all(v > 0 for v in wts.values()), "peeling failed"
    return dict(dec)


def net_content(dec: dict) -> dict:
    """N(R) - N(Rbar), positive part (conjugate = reversed labels in every factor)."""
    from collections import Counter

    net: Counter = Counter()
    for hw, m in dec.items():
        net[hw] += m
        net[tuple(tuple(reversed(x)) for x in hw)] -= m
    return {k: v for k, v in net.items() if v > 0}


def dims(hw: tuple, cms: list) -> tuple:
    from strings4d import core_twentyone as c21

    return tuple(sum(c21._freudenthal(np.array(cm), h).values()) for h, cm in zip(hw, cms,
                                                                                 strict=True))


# ------------------------------------------------- a Smith decomposition with small transforms


def _rdiv(a: int, b: int) -> int:
    """A nearest-integer quotient a / b (b != 0)."""
    q = (2 * a + abs(b)) // (2 * abs(b))
    return q if b > 0 else -q


def _lll_rows(rows: list) -> tuple:
    """LLL of integer rows: (reduced rows, unimodular U with reduced = U rows)."""
    from sympy import ZZ
    from sympy.polys.matrices import DomainMatrix

    if len(rows) <= 1:
        return [list(r) for r in rows], [[int(i == j) for j in range(len(rows))]
                                          for i in range(len(rows))]
    dm = DomainMatrix([[ZZ(int(x)) for x in r] for r in rows], (len(rows), len(rows[0])), ZZ)
    red, u = dm.lll_transform()
    return ([[int(x) for x in r] for r in red.to_Matrix().tolist()],
            [[int(x) for x in r] for r in u.to_Matrix().tolist()])


def _size_reduce(x: list, basis: list) -> tuple:
    """x - c.basis with integer c rounding the least-squares coefficients (Babai, twice)."""
    if not basis:
        return list(x), [0] * 0
    b = np.array(basis, dtype=float)
    cs = np.zeros(len(basis), dtype=object)
    xv = np.array(x, dtype=object)
    for _ in range(2):
        c = np.rint(np.linalg.lstsq(b.T, xv.astype(float), rcond=None)[0]).astype(np.int64)
        xv = xv - np.array(c, dtype=object).dot(np.array(basis, dtype=object))
        cs = cs + np.array(c, dtype=object)
    return [int(v) for v in xv], [int(v) for v in cs]


def snf(a, domain=None) -> tuple:
    """Smith normal form D = S A T with small transforms: `_snf_raw`, then (full column rank)
    the adapted basis P = T^-1 is LLL-reduced block by block (rows with equal d_i; a row may
    take integer multiples of earlier rows, whose d_j divides d_i), T' = T U^-1,
    S'_top = (D U D^-1) S_top, the relation rows S_bottom are LLL-reduced and S'_top is size
    reduced against them. Same D."""
    d, s, t = _snf_raw(a)
    r, c = d.shape
    dd = [int(d[i, i]) for i in range(min(r, c))]
    if r < c or any(x == 0 for x in dd):
        return d, s, t
    am = sp.Matrix(a)
    pm = [[int(x) for x in row] for row in t.inv().tolist()]
    u = [[0] * c for _ in range(c)]
    new_p: list = [None] * c
    for val in sorted(set(dd), key=lambda v: (dd.index(v), v)):
        idx = [i for i in range(c) if dd[i] == val]
        earlier = [j for j in range(c) if new_p[j] is not None and val % dd[j] == 0]
        red, ub = _lll_rows([pm[i] for i in idx])
        for k, i in enumerate(idx):
            row, cf = _size_reduce(red[k], [new_p[j] for j in earlier])
            new_p[i] = row
            for k2, i2 in enumerate(idx):
                u[i][i2] += ub[k][k2]
            for jj, j in enumerate(earlier):     # new_p[j] = sum_m u[j][m] pm[m]
                for m in range(c):
                    u[i][m] -= cf[jj] * u[j][m]
    um = sp.Matrix(u)
    assert um * sp.Matrix(pm) == sp.Matrix(new_p) and abs(um.det()) == 1
    t2 = t * um.inv()
    v = sp.Matrix(c, c, lambda i, j: sp.Integer(dd[i] * u[i][j]) / dd[j])
    assert all(x.is_integer for x in v)
    top = v * s[:c, :]
    bot, _ = _lll_rows(s[c:, :].tolist()) if r > c else ([], None)
    top_rows = [_size_reduce([int(x) for x in top.row(i)], bot)[0] for i in range(c)]
    s2 = sp.Matrix(top_rows + bot) if bot else sp.Matrix(top_rows)
    assert s2 * am * t2 == d and abs(s2.det()) == 1
    return d, s2, t2


def _snf_raw(a) -> tuple:
    """Smith normal form D = S A T (sympy Matrices, the convention of sympy's
    smith_normal_decomp), by elimination with the smallest pivot and nearest-integer quotients,
    which keeps S and T small (sympy's transforms reach 1e64 on some Wilson-line lattices)."""
    m = [[int(x) for x in row] for row in sp.Matrix(a).tolist()]
    r, c = len(m), len(m[0])
    s = [[int(i == j) for j in range(r)] for i in range(r)]
    t = [[int(i == j) for j in range(c)] for i in range(c)]

    def rowop(i, j, q):            # row_i -= q row_j
        if q:
            m[i] = [x - q * y for x, y in zip(m[i], m[j], strict=True)]
            s[i] = [x - q * y for x, y in zip(s[i], s[j], strict=True)]

    def colop(i, j, q):            # col_i -= q col_j
        if q:
            for row in m:
                row[i] -= q * row[j]
            for row in t:
                row[i] -= q * row[j]

    for k in range(min(r, c)):
        while True:
            nz = [(abs(m[i][j]), i, j) for i in range(k, r) for j in range(k, c) if m[i][j]]
            if not nz:
                break
            _, i, j = min(nz)
            m[k], m[i] = m[i], m[k]
            s[k], s[i] = s[i], s[k]
            for row in m:
                row[k], row[j] = row[j], row[k]
            for row in t:
                row[k], row[j] = row[j], row[k]
            p = m[k][k]
            clean = True
            for i2 in range(k + 1, r):
                rowop(i2, k, _rdiv(m[i2][k], p))
                clean &= m[i2][k] == 0
            for j2 in range(k + 1, c):
                colop(j2, k, _rdiv(m[k][j2], p))
                clean &= m[k][j2] == 0
            if not clean:
                continue
            bad = next((i2 for i2 in range(k + 1, r) for j2 in range(k + 1, c)
                        if m[i2][j2] % p), None)
            if bad is None:
                break
            m[k] = [x + y for x, y in zip(m[k], m[bad], strict=True)]
            s[k] = [x + y for x, y in zip(s[k], s[bad], strict=True)]
        if k < min(r, c) and m[k][k] < 0:
            m[k] = [-x for x in m[k]]
            s[k] = [-x for x in s[k]]
    d, sm, tm = sp.Matrix(m), sp.Matrix(s), sp.Matrix(t)
    assert sm * sp.Matrix(a) * tm == d
    return d, sm, tm


def irreps_summary(raw: dict) -> list | None:
    """When every g0 factor is of type A: the irreps of the full g0 (peeled over all factors) as
    a sorted list [[dims, multiplicity]] (dims in the stored factor order), and the same with
    each dims tuple sorted (independent of the factor order). None otherwise."""
    from collections import Counter

    if not all(t.startswith("A") for t, _ in raw["factors"]):
        return None
    cms = [cartan(raw, f) for f in range(len(raw["factors"]))]
    labs = [tuple(tuple(x) for x in lb) for lb in raw["labels"]]
    dec = peel(labs, cms)
    tot: Counter = Counter()
    for hw, m in dec.items():
        tot[tuple(sorted(dims(hw, cms)))] += m
    return sorted([list(k), v] for k, v in tot.items())
