"""R710-R715: geometric breaking of the su(6)_1 of the four k_Y = 5/3 points (core-32, R621) by
discrete Wilson lines / gauge shifts of order 2 and 3 and by continuous moduli of the lattice.

Author: opus-5.5-high (2026-12-17). Note: notes/core-36.md. Only the primes 2 and 3.

The points are those of the balanced form 1^7 2^-5 3^-5 6^7 with B3 = A2(-2)
(core_trinification.E8_B3) and B2 = core_thirtytwo.E8_B2[name]. Their Gamma_L contains an E8
root lattice; E8 is unimodular, so Gamma = E8 + E8^perp splits and sigma acts on the E8 by a
Weyl element whose standard lift is an inner automorphism of e8. Everything that can break the
su(6)_1 (it lives inside that E8) is then an e8 question:

* R710 (structure): sigma-hat on the e8 has the traces of the order-6 Kac automorphism with
  labels s_2 = s_7 = 1 (Bourbaki), fixed algebra su(3) + su(6) + u(1); the fixed sublattice I of
  Gamma is orthogonal to every root (lattice shifts in I commute with all of g0); the E8 roots
  have no component in the B2 block.
* R711 (continuous moduli): every untwisted eigenspace E_1, E_2, E_3 (and every twisted state)
  carries only minuscule su(6) representations (Dynkin labels in {-1, 0, 1}); the only
  zero-weight untwisted states are two full g0 singlets. Hence R622 covers every modulus,
  vector-like ones included: a SM- and Y-preserving modulus keeps SU(5). Cross-check on the
  lattice: a B3 deformation never keeps an su(3) of the E8.
* R712 (gauge shifts): sigma-hat -> sigma-hat exp(2 pi i delta), delta in (1/6) E8 / E8 in the
  shift frame (all 6^8 classes): no shift keeps SU(3)_c x SU(2)_L of the su(6) with a gauge
  algebra free of Y-charged roots (Kac: the fixed algebra su(3) + su(2) + su(5) + u(1) needs
  order 7).
* R713 (Wilson lines = lattice shifts): every sigma-stable group A of order-2 or order-3 lattice
  shifts acting on the E8 (80 and 528 subgroups): the untwisted gauge algebra Fix(sigma-hat) ∩
  Fix(A) never contains a level-1 su(3) and a level-1 su(2).

Conventions: lattice vectors are rows, sigma a = a g (core_twelve); E8 frames as in Bourbaki.
"""

from __future__ import annotations

import itertools
import json
from collections import Counter
from functools import cache
from pathlib import Path

import numpy as np
import sympy as sp

from strings4d import core_twentysix as c26

K = c26.BALANCED
HERE = Path(__file__).resolve().parents[2]
DATA = HERE / "tests" / "data" / "core36.json"
POINTS = ("D4+E7+E8", "A2+D4+E6+E8", "A2^2+D4+E6+E8", "D4+E8^2")
KAC_SU6 = (0, 1, 0, 0, 0, 0, 1, 0)   # s_1..s_8 of the su(3) + su(6) + u(1) class
TOL = 1e-7


# ------------------------------------------------------------------ the points and their E8


def planes(name: str) -> dict:
    from strings4d import core_thirtytwo as c32
    from strings4d import core_trinification as tri

    return {**c26.gepner_block_planes(K), "B3": tri.E8_B3, "B2": c32.E8_B2[name]}


@cache
def left_roots(name: str) -> dict:
    return c26.left_roots(c26.plane_rows(planes(name), K), K)


def e8_components(name: str) -> list[np.ndarray]:
    """The E8 components of Gamma_L (roots, Gamma coordinates)."""
    lr = left_roots(name)
    comp = np.array(lr["comp"])
    return [lr["roots"][comp == cc] for cc in sorted(set(lr["comp"]))
            if int(np.sum(comp == cc)) == 240]


def simple_system(roots: np.ndarray, gm: np.ndarray, seed: int = 1) -> np.ndarray:
    f = roots @ gm @ np.random.default_rng(seed).normal(size=gm.shape[0])
    pos = roots[f > 0]
    ps = {tuple(a) for a in pos.tolist()}
    return np.array([a for a in pos if not any(tuple(a - b) in ps for b in pos)])


def e8_data(roots: np.ndarray) -> dict:
    """Simple roots, root coordinates and the sigma matrix T (coords(a g) = coords(a) T)."""
    gm, g = c26._gm(K), c26._g(K)
    simp = simple_system(roots, gm)
    assert len(simp) == 8
    g8 = (simp @ gm @ simp.T).astype(float)
    coords = np.rint(np.linalg.solve(g8, (simp @ gm @ roots.T).astype(float))).T.astype(int)
    assert np.all(coords @ simp == roots)
    t = np.rint(np.linalg.solve(g8, (simp @ gm @ (simp @ g).T).astype(float)).T).astype(int)
    assert np.all(t @ simp == simp @ g)
    return {"roots": roots, "simp": simp, "coords": coords, "T": t}


def sigma_traces(roots: np.ndarray) -> list[int]:
    """Tr(sigma-hat^k) on the e8 (Heisenberg part + roots with the standard-lift signs)."""
    from strings4d.lattice_lift import StandardLift

    gm, g = c26._gm(K), c26._g(K)
    d = e8_data(roots)
    lift = StandardLift(sp.Matrix(g.tolist()), sp.Matrix(gm.tolist()))
    out = []
    for k in range(1, 6):
        th = int(np.trace(np.linalg.matrix_power(d["T"], k)))
        tr = 0
        for a in roots:
            x, s = a.copy(), 0
            for _ in range(k):
                s += lift.q(x)
                x = x @ g
            if np.array_equal(x, a):
                tr += (-1) ** s
        out.append(th + tr)
    return out


def block_root_counts(name: str) -> dict:
    """Number of roots of each simple component of Gamma_L with a nonzero component in each
    block (B1, B2, B3, B6)."""
    from strings4d import core_twelve as ct

    mb = ct.model_basis(K)
    basis = np.array(mb["basis"].tolist(), dtype=object)
    lr = left_roots(name)
    blk = lr["roots"].astype(object).dot(basis)
    comp = np.array(lr["comp"])
    out = {}
    for cc in sorted(set(lr["comp"])):
        nm = c26._ade(int(np.sum(comp == cc)),
                      int(np.linalg.matrix_rank(lr["roots"][comp == cc].astype(float))))
        row = {}
        for b in ("B1", "B2", "B3", "B6"):
            o, s = mb["offsets"][b], mb["sizes"][b]
            row[b] = int(sum(1 for r in blk[comp == cc][:, o:o + s] if any(x != 0 for x in r)))
        out.setdefault(nm, []).append(row)
    return out


def fixed_space_pairing(name: str) -> int:
    """max |alpha . I| over the E8 roots alpha of Gamma_L and the fixed sublattice I of sigma
    (at A2^2+D4+E6+E8 the A2 roots do pair with I; the E8 never does)."""
    from strings4d.lattice_lift import integer_kernel

    gm, g = c26._gm(K), c26._g(K)
    n = gm.shape[0]
    i_ = np.array(integer_kernel(sp.Matrix((g - np.eye(n, dtype=np.int64)).tolist())).tolist(),
                  dtype=np.int64)
    e8 = np.vstack(e8_components(name))
    return int(np.abs(e8 @ gm @ i_.T).max())


# ------------------------------------------------------------ the E8 in the shift (Kac) frame

_H = 0.5
BOURBAKI = np.array([[_H, -_H, -_H, -_H, -_H, -_H, -_H, _H], [1, 1, 0, 0, 0, 0, 0, 0],
                     [-1, 1, 0, 0, 0, 0, 0, 0], [0, -1, 1, 0, 0, 0, 0, 0],
                     [0, 0, -1, 1, 0, 0, 0, 0], [0, 0, 0, -1, 1, 0, 0, 0],
                     [0, 0, 0, 0, -1, 1, 0, 0], [0, 0, 0, 0, 0, -1, 1, 0]])
MARKS = (2, 3, 4, 6, 5, 4, 3, 2)


@cache
def e8_frame() -> tuple:
    """(roots in R^8, simple roots, fundamental weights) of E8 = D8 + spinor class."""
    rs = []
    for i, j in itertools.combinations(range(8), 2):
        for si in (1, -1):
            for sj in (1, -1):
                v = np.zeros(8)
                v[i], v[j] = si, sj
                rs.append(v)
    for s in itertools.product((_H, -_H), repeat=8):
        if sum(1 for x in s if x < 0) % 2 == 0:
            rs.append(np.array(s))
    roots = np.array(rs)
    w = np.linalg.inv(BOURBAKI @ BOURBAKI.T) @ BOURBAKI
    return roots, BOURBAKI, w


def kac_traces(labels: tuple) -> list[int]:
    """Tr(exp(2 pi i k x)) on e8 for the Kac shift x = sum_i s_i w_i / 6, labels = (s_1..s_8)."""
    roots, _, w = e8_frame()
    x = np.array(labels) @ w / 6
    return [int(round(8 + float(np.sum(np.cos(2 * np.pi * k * roots @ x))))) for k in range(1, 6)]


def kac_match(traces: list[int]) -> list[tuple]:
    """All Kac labels (s_0; s_1..s_8) with sum a_i s_i = 6 whose shift has these traces."""
    out = []
    for s in _bounded(MARKS, 6):
        t = sum(a * b for a, b in zip(MARKS, s, strict=True))
        if kac_traces(s) == list(traces):
            out.append((6 - t, *s))
    return out


def _components(rs: np.ndarray) -> list[int]:
    ip = np.rint(rs @ rs.T).astype(int)
    lab = [-1] * len(rs)
    cc = 0
    for i in range(len(rs)):
        if lab[i] >= 0:
            continue
        st, lab[i] = [i], cc
        while st:
            a = st.pop()
            for j in np.nonzero(ip[a])[0]:
                if lab[j] < 0:
                    lab[j] = cc
                    st.append(int(j))
        cc += 1
    return lab


def _chain(simple: np.ndarray) -> np.ndarray:
    ip = np.rint(simple @ simple.T)
    m = len(simple)
    ends = [i for i in range(m) if sum(1 for j in range(m) if j != i and ip[i, j] == -1) == 1]
    ch = [ends[0]]
    while len(ch) < m:
        ch.append(next(j for j in range(m) if j not in ch and ip[ch[-1], j] == -1))
    return simple[ch]


def su6_in_shift_frame(labels: tuple = (0, 1, 0, 0, 0, 0, 1, 0)) -> dict:
    """x, the su(6) chain beta_1..beta_5 (weak, leptoquark, colour, colour, colour-6th) and the
    SU(5) hypercharge Y = diag(1/2, 1/2, -1/3, -1/3, -1/3, 0) as a vector of R^8."""
    roots, _, w = e8_frame()
    x = np.array(labels) @ w / 6
    fixed = roots[np.rint(6 * roots @ x).astype(int) % 6 == 0]
    lab = np.array(_components(fixed))
    a5 = next(fixed[lab == cc] for cc in set(lab) if np.sum(lab == cc) == 30)
    gen = np.arange(1, 9) * 0.0137 + np.array([0.3, 0.1, 0.7, 0.2, 0.9, 0.4, 0.6, 0.5])
    pos = a5[a5 @ gen > 0]
    simple = np.array([r for r in pos if not any(np.allclose(r - a, b) for a in pos for b in pos)])
    beta = _chain(simple)
    tg = np.array([0, 5 / 6, 0, 0, -1 / 3])
    y = np.linalg.solve(beta @ beta.T, tg) @ beta
    return {"x": x, "beta": beta, "Y": y, "kY": float(2 * y @ y)}


def shift_scan(labels: tuple = (0, 1, 0, 0, 0, 0, 1, 0), chunk: int = 200000,
               orders: tuple = (1, 2, 3, 6)) -> dict:
    """All delta = D/6, D = sum c_i alpha_i, c in Z_6^8 (every element of order 1, 2, 3, 6 of
    the E8 torus, mod E8): how many keep the SM roots of the su(6) (weak beta_1, colour
    beta_3, beta_4) unbroken, and how many of those have no Y-charged root in the new fixed
    algebra (rho . (x + delta) in Z). Also the level-matching count 3((x+delta)^2 - x^2) in Z."""
    roots, simple, _ = e8_frame()
    d = su6_in_shift_frame(labels)
    x, y = d["x"], d["Y"]
    x6 = np.rint(6 * roots @ x).astype(int)
    m = np.rint(roots @ simple.T).astype(int)
    ry = np.abs(roots @ y) > 1e-9
    sm = [int(np.argmin(np.linalg.norm(roots - v, axis=1))) for v in d["beta"][[0, 2, 3]]]
    cnt = Counter()
    if set(orders) <= {1, 2}:
        res = (0, 3)
    elif set(orders) <= {1, 3}:
        res = (0, 2, 4)
    else:
        res = tuple(range(6))
    grid = np.array(list(itertools.product(res, repeat=8)), dtype=np.int64)
    order = np.where((grid % 3 == 0).all(1), 2, np.where((grid % 2 == 0).all(1), 3, 6))
    order[~grid.any(1)] = 1
    for st in range(0, len(grid), chunk):
        cc, oo = grid[st:st + chunk], order[st:st + chunk]
        keep = np.isin(oo, orders)
        v = (x6[:, None] + m @ cc.T) % 6 == 0
        ok = v[sm].all(0) & keep
        clean = ~(v & ry[:, None]).any(0)
        dd = cc @ simple
        lm = np.rint(2 * dd @ (6 * x) + np.einsum("ij,ij->i", dd, dd)).astype(int) % 12 == 0
        cnt["scanned"] += int(keep.sum())
        cnt["sm_kept"] += int(ok.sum())
        cnt["sm_kept_level_matched"] += int((ok & lm).sum())
        cnt["sm_kept_Y_clean"] += int((ok & clean).sum())
    return dict(cnt)


def kac_fixed_types(max_order: int = 6) -> dict:
    """Fixed algebras (components of the extended diagram minus the nodes with s_i > 0, and the
    number of u(1)) of every inner automorphism of e8 whose order divides 6."""
    ext = np.vstack([-(np.array(MARKS) @ BOURBAKI), BOURBAKI])   # alpha_0 = -highest root
    marks = (1, *MARKS)
    out = {}
    for s in _bounded(marks, 6):
        t = sum(a * b for a, b in zip(marks, s, strict=True))
        if t not in (1, 2, 3, 6):
            continue
        keep = [i for i in range(9) if s[i] == 0]
        nodes = ext[keep]
        lab = _components(nodes) if len(nodes) else []
        typ = []
        for cc in sorted(set(lab)):
            sub = nodes[np.array(lab) == cc]
            nr = len(sub)
            typ.append(_dynkin(np.rint(sub @ sub.T).astype(int), nr))
        out[s] = (t, tuple(sorted(typ)), sum(1 for v in s if v) - 1)
    return out


def _bounded(marks: tuple, total: int) -> list[tuple]:
    """All (s_0, s_1, ...) >= 0 with sum marks_i s_i <= total."""
    if not marks:
        return [()]
    out = []
    for v in range(total // marks[0] + 1):
        out += [(v, *rest) for rest in _bounded(marks[1:], total - v * marks[0])]
    return out


def _dynkin(cm: np.ndarray, r: int) -> str:
    deg = (cm < 0).sum(1)
    if r <= 2 or deg.max() <= 2:
        return f"A{r}"
    branch = int(np.argmax(deg))
    legs = []
    for nb in np.nonzero(cm[branch] < 0)[0]:
        ln, prev, cur = 1, branch, int(nb)
        while True:
            nxt = [int(j) for j in np.nonzero(cm[cur] < 0)[0] if j != prev]
            if not nxt:
                break
            prev, cur = cur, nxt[0]
            ln += 1
        legs.append(ln)
    legs = sorted(legs)
    if legs[:2] == [1, 1]:
        return f"D{r}"
    return f"E{r}"


def y_clean_sm_kac(types: dict) -> list:
    """Kac classes (order | 6) whose fixed algebra has separate A2 and A1 components and a u(1)
    (the only shape that can hold SU(3)_c x SU(2)_L x U(1)_Y with Y central)."""
    out = []
    for s, (t, typ, nu1) in types.items():
        if "A2" in typ and "A1" in typ and nu1 >= 1:
            out.append((s, t, typ, nu1))
    return out


# ------------------------------------------ Wilson lines: sigma-stable groups of lattice shifts


def e8_algebra(roots: np.ndarray) -> dict:
    """e8 in the lattice frame (Frenkel-Kac cocycle of core_twelve), sigma-hat (standard lift),
    g0 ∩ e8 (basis fix), a Cartan and its root vectors."""
    from strings4d.lattice_lift import StandardLift

    gm, g = c26._gm(K), c26._g(K)
    d = e8_data(roots)
    simp, coords = d["simp"], d["coords"]
    idx = {tuple(a): i for i, a in enumerate(roots.tolist())}
    nr, r = len(roots), 8
    n = r + nr
    u = np.triu(gm, 1) + np.diag(np.diag(gm) // 2)
    gb = (simp @ gm @ simp.T).astype(float)
    hdot = (simp @ gm @ roots.T).astype(float)
    hc = np.linalg.solve(gb, hdot).T
    ad = np.zeros((n, n, n))
    for j in range(nr):
        ad[:r, r + j, r + j] = hdot[:, j]
        ad[r + j, r + j, :r] = -hdot[:, j]
    sums = roots[:, None, :] + roots[None, :, :]
    for j in range(nr):
        eps = (-1) ** ((roots[j] @ u @ roots.T) % 2)
        for k in range(nr):
            s = tuple(sums[j, k].tolist())
            if s in idx:
                ad[r + j, r + idx[s], r + k] = eps[k]
            elif not any(s):
                ad[r + j, :r, r + k] = eps[k] * hc[j]
    lift = StandardLift(sp.Matrix(g.tolist()), sp.Matrix(gm.tolist()))
    sig = np.zeros((n, n))
    sig[:r, :r] = np.linalg.solve(gb, (simp @ gm @ (simp @ g).T).astype(float))
    for j, a in enumerate(roots):
        sig[r + idx[tuple((a @ g).tolist())], r + j] = (-1) ** lift.q(a)
    fix = _null(sig - np.eye(n))
    return {"ad": ad, "sig": sig, "fix": fix, "coords": coords, "T": d["T"], "n": n}


def _null(m: np.ndarray) -> np.ndarray:
    _, s, vt = np.linalg.svd(m)
    return vt[np.sum(s > 1e-8):].conj().T


def joint_fixed(alg: dict, mask: np.ndarray) -> np.ndarray:
    """Fix(sigma-hat) ∩ (Heisenberg + span e^alpha, alpha in mask): the untwisted gauge algebra
    inside the e8 after a shift group whose characters kill exactly the roots outside mask."""
    n, r, fix = alg["n"], 8, alg["fix"]
    allowed = np.zeros((n, r + int(mask.sum())))
    allowed[:r, :r] = np.eye(r)
    for k, i in enumerate(np.nonzero(mask)[0]):
        allowed[r + i, r + k] = 1
    ns = _null(np.hstack([fix, -allowed]))
    return fix @ ns[:fix.shape[1]]


def algebra_type(alg: dict, j: np.ndarray, seed: int = 9) -> dict:
    """dim, rank, simple components (number of roots, level = 2 / |root|^2 in the e8 form)."""
    ad = alg["ad"]
    if j.shape[1] == 0:
        return {"dim": 0, "rank": 0, "comps": []}
    q, _ = np.linalg.qr(j)
    x = q @ np.random.default_rng(seed).normal(size=q.shape[1])
    m0 = np.linalg.lstsq(q, np.tensordot(x, ad, axes=(0, 0)) @ q, rcond=None)[0]
    w, v = np.linalg.eig(m0)
    ca, rv = q @ v[:, np.abs(w) < TOL], q @ v[:, np.abs(w) >= TOL]
    adc = [np.tensordot(ca[:, i], ad, axes=(0, 0)) for i in range(ca.shape[1])]
    out = {"dim": int(q.shape[1]), "rank": int(ca.shape[1]), "comps": []}
    if rv.shape[1] == 0:
        return out
    al = np.array([[np.vdot(y, a @ y) / np.vdot(y, y) for a in adc] for y in rv.T])
    kil = np.array([[np.trace(a @ b) for b in adc] for a in adc]) / 60   # e8: Killing = 60 (,)
    ki = np.linalg.pinv(kil)
    nrt = len(al)

    def isroot(vv):
        return np.min(np.linalg.norm(al - vv, axis=1)) < 1e-6

    seen = set()
    for i in range(nrt):
        if i in seen:
            continue
        st, cm = [i], {i}
        while st:
            b = st.pop()
            for k in range(nrt):
                if k not in cm and (np.linalg.norm(al[b] + al[k]) < 1e-6 or isroot(al[b] + al[k])):
                    cm.add(k)
                    st.append(k)
        seen |= cm
        lens = [float(np.real(al[k] @ ki @ al[k])) for k in cm]
        out["comps"].append((len(cm), round(2 / max(lens), 3)))
    out["comps"].sort()
    return out


def _rref(m, p: int) -> tuple:
    m = np.array(m, dtype=np.int64).reshape(-1, 8) % p
    r = 0
    for col in range(8):
        h = next((i for i in range(r, len(m)) if m[i, col]), None)
        if h is None:
            continue
        m[[r, h]] = m[[h, r]]
        m[r] = (m[r] * pow(int(m[r, col]), -1, p)) % p
        for i in range(len(m)):
            if i != r and m[i, col]:
                m[i] = (m[i] - m[i, col] * m[r]) % p
        r += 1
        if r == len(m):
            break
    return tuple(map(tuple, m[:r].tolist()))


def stable_subspaces(t: np.ndarray, p: int) -> list:
    """All nonzero subspaces W of F_p^8 (characters alpha -> coords(alpha) . f mod p of the E8
    root lattice) with T W = W (sigma-stable), as RREF bases."""
    cyc = set()
    for v in itertools.product(range(p), repeat=8):
        if not any(v):
            continue
        x, gens = np.array(v), []
        for _ in range(6):
            gens.append(x)
            x = (t @ x) % p
        cyc.add(_rref(gens, p))
    subs, frontier = set(cyc), set(cyc)
    while frontier:
        nf = set()
        for a in frontier:
            for b in cyc:
                cc = _rref(list(a) + list(b), p)
                if len(cc) > len(a) and cc not in subs:
                    subs.add(cc)
                    nf.add(cc)
        frontier = nf
    return sorted(subs, key=lambda w: (len(w), w))


def wilson_scan(alg: dict, p: int) -> list[dict]:
    """For every sigma-stable shift group (W of stable_subspaces): roots kept and the type of
    Fix(sigma-hat) ∩ Fix(A) in the e8."""
    out = []
    for w in stable_subspaces(alg["T"], p):
        mask = np.all((alg["coords"] @ np.array(w).T) % p == 0, axis=1)
        out.append({"W": [list(r) for r in w], "kept": int(mask.sum()),
                    **algebra_type(alg, joint_fixed(alg, mask))})
    return out


def cyclic_subspaces(t: np.ndarray, p: int) -> list:
    """The sigma-stable subspaces generated by one vector (every stable W contains one)."""
    cyc = set()
    for v in itertools.product(range(p), repeat=8):
        if not any(v):
            continue
        x, gens = np.array(v), []
        for _ in range(6):
            gens.append(x)
            x = (t @ x) % p
        cyc.add(_rref(gens, p))
    return sorted(cyc, key=lambda w: (len(w), w))


def wilson_scan_cyclic(alg: dict, p: int) -> list[dict]:
    """wilson_scan restricted to the cyclic W. Since Fix(A) shrinks when W grows, a property of
    the gauge algebra that passes to subalgebras' supersets (contains_su3_su2_level1) fails for
    every W once it fails for every cyclic W."""
    out = []
    for w in cyclic_subspaces(alg["T"], p):
        mask = np.all((alg["coords"] @ np.array(w).T) % p == 0, axis=1)
        out.append({"W": [list(r) for r in w], "kept": int(mask.sum()),
                    **algebra_type(alg, joint_fixed(alg, mask))})
    return out


def contains_su3_su2_level1(t: dict) -> bool:
    """Generous test: can the algebra contain commuting su(3)_1 + su(2)_1? True if a level-1
    component with >= 6 roots (A2 or larger) and another level-1 component exist, or a level-1
    component of rank >= 4 that is not A3-like small (>= 20 roots: A4, D5, ...)."""
    l1 = [n for n, lv in t["comps"] if abs(lv - 1) < 1e-3]
    big = [n for n in l1 if n >= 6]
    if any(n >= 20 for n in l1):
        return True
    return bool(big) and len(l1) >= 2


def wilson_search(alg: dict, p: int, max_nodes: int = 20000) -> dict:
    """Exhaustive pruned search over all sigma-stable W: start from the cyclic W and add cyclic
    subspaces, keeping only nodes whose gauge algebra may still contain commuting su(3)_1 +
    su(2)_1 (contains_su3_su2_level1; adding to W only shrinks Fix(A), so a node that fails
    has no descendant that passes). Returns the visited count and the W where the exact test
    has_level1_su3_su2 holds."""
    cyc = cyclic_subspaces(alg["T"], p)
    seen, hits, frontier, visited = set(), [], list(cyc), 0
    cache_: dict = {}
    while frontier and visited < max_nodes:
        nxt = []
        for w in frontier:
            if w in seen:
                continue
            seen.add(w)
            visited += 1
            mask = np.all((alg["coords"] @ np.array(w).T) % p == 0, axis=1)
            mk = mask.tobytes()
            if mk not in cache_:
                cache_[mk] = algebra_type(alg, joint_fixed(alg, mask))
            ty = cache_[mk]
            if not contains_su3_su2_level1(ty):
                continue
            if has_level1_su3_su2(ty):
                hits.append({"W": [list(r) for r in w], "kept": int(mask.sum()), **ty})
            for cc in cyc:
                u = _rref(list(w) + list(cc), p)
                if len(u) > len(w) and u not in seen:
                    nxt.append(u)
        frontier = nxt
    return {"visited": visited, "algebras": len(cache_), "complete": not frontier, "hits": hits}


def has_level1_su3_su2(t: dict) -> bool:
    comps = t["comps"]
    return any(n == 6 and abs(lv - 1) < 1e-3 for n, lv in comps) and \
        any(n == 2 and abs(lv - 1) < 1e-3 for n, lv in comps)


# --------------------------------------------------- continuous moduli: the B3 and B6 planes


def plane_deformations(name: str, roots: np.ndarray, alg: dict, blk: str = "B3",
                       limit: int | None = None) -> dict:
    """Moving the right plane of blk keeps the roots whose left blk-projection is hermitian-
    orthogonal to the deformation direction w. B3: the left part is C^2, so the kept roots are
    those with zero projection or a projection complex-proportional to a fixed one (exact).
    Returns the kept-root count and the e8 gauge algebra for every such choice, and for a
    generic deformation."""
    from strings4d import core_twelve as ct

    mb = ct.model_basis(K)
    basis = np.array(mb["basis"].tolist(), dtype=float)
    bg = np.array(mb["block_gram"].tolist(), dtype=float)
    bgm = np.array(mb["block_g"].tolist(), dtype=float)
    o, s = mb["offsets"][blk], mb["sizes"][blk]
    gb, gg = bg[o:o + s, o:o + s], bgm[o:o + s, o:o + s]
    rows = np.array(planes(name)[blk], dtype=float)
    pmat = rows @ gb @ rows.T
    xx = (roots @ basis)[:, o:o + s]
    lft = xx - (xx @ gb @ rows.T) @ np.linalg.solve(pmat, rows)
    nz = np.linalg.norm(lft, axis=1) > 1e-9
    jm = (gg - gg @ gg) / np.sqrt(3) if blk == "B3" else (gg + gg @ gg) / np.sqrt(3)

    def h(a, b):
        return a @ gb @ b + 1j * (a @ gb @ (b @ jm))

    res, seen = Counter(), set()
    for i0 in np.nonzero(nz)[0]:
        a = lft[i0]
        mask = np.array([(not nz[j]) or abs(abs(h(a, lft[j])) ** 2
                                           - h(a, a).real * h(lft[j], lft[j]).real) < 1e-6
                         for j in range(len(roots))])
        key = tuple(np.nonzero(mask)[0])
        if key in seen:
            continue
        seen.add(key)
        t = algebra_type(alg, joint_fixed(alg, mask))
        res[(int(mask.sum()), t["dim"], t["rank"], tuple(t["comps"]))] += 1
        if limit and len(seen) >= limit:
            break
    gen = algebra_type(alg, joint_fixed(alg, ~nz))
    return {"generic": (int((~nz).sum()), gen["dim"], gen["rank"], gen["comps"]),
            "lines": sorted(res.items())}


# ------------------------------------------------------- R711 from the stored spectra (fast)


def su6_label_bound(raw: dict) -> list[int]:
    """max |Dynkin label| of every A5 factor over all stored states (1 => minuscule or trivial)."""
    labs = raw["labels"]
    return [max(abs(x) for lb in labs for x in lb[f]) for f, ft in enumerate(raw["factors"])
            if ft[0] == "A5"]


def zero_weight_untwisted(raw: dict) -> dict:
    """Untwisted states with zero weight (all charges zero) and whether they are g0 singlets."""
    qs = raw["q12"] if "q12" in raw else raw["q"]
    z = [i for i, (s, q) in enumerate(zip(raw["sectors"], qs, strict=True))
         if s == "untwisted" and not any(float(sp.Rational(str(v))) for v in q)]
    return {"count": len(z), "singlets": sum(1 for i in z
                                             if not any(any(f) for f in raw["labels"][i]))}


def load() -> dict:
    return json.loads(DATA.read_text())
