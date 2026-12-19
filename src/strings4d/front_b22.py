"""Front B-22: why the rootless lattice? A census of Z6-I models with exactly three copies.

Author: opus-5.5-high (2026-12-17). Note: notes/front-b-22.md (R1440-). Issue #606.
Builds on front_b18 (R1423: a Z6-II right twist is forced on Leech), front_b19 (R1435-R1437: Z6-I
models on N(E6^4) with D_1 = 12 or 6), front_a7 (6A-shaped Weyl elements) and niemeier_glue
(the 23 Niemeier lattices with roots).

1. D_1 for Z6-I. In a Z6-I model the spacetime plane is K = N ∩ F = A2 (two fixed roots), the right
   lattice is E6, and I = Gamma^theta = K' := N^w ∩ F^perp. With D_L^2 = 1296 / det N^w and
   i = [N^w : K + K'] in {1, 3} (the glue N^w/(K + K') embeds in A2*/A2 = Z3),
       D_1^2 = 3888 / det K' = 9 D_L^2 / i^2,   so   D_1 = 3 D_L / i.
   D_1 = 3 exactly iff D_L = i: either D_L = i = 1 or D_L = i = 3.
2. D_L of a Weyl element is the product of the nonzero elementary divisors of (w - 1) on N
   (D_L^2 = [N_w : (1 - w) N], N_w the coinvariant lattice). For a Weyl element of R = sum Q_j,
       det N^w = prod_j det(Q_j^{w_j}) / |G_w|^2,
   G_w = {c in glue code : every coset Q_j + c_j has a w_j-fixed vector}.
3. Census. For every Niemeier lattice with roots, every component X that can hold a fixed A2
   (host: w_X in W(A2^perp), Steinberg), and every product of per-component Weyl classes with
   w^6 = 1 and total charpoly Phi1^8 Phi2^4 Phi3^4 Phi6^2 (the 6A frame shape), compute D_L, i and
   D_1. Scope: inner automorphisms (Weyl elements, no diagram automorphisms or permutations of
   components).

Conventions: root coordinates, block Cartan form, row vectors, x -> x w (as niemeier_glue).
Exact integer arithmetic (Python ints, sympy only for small checks).
"""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import cache
from math import isqrt

import numpy as np
import sympy as sp

from strings4d.leech import _int_row_reduce
from strings4d.niemeier_glue import GLUE, _class_weight, code
from strings4d.rigid_wilson_lines import cartan

FRAME_6A = (8, 4, 4, 2)          # multiplicities of Phi1, Phi2, Phi3, Phi6 for 1^2 2^2 3^2 6^2
DET_PRIME_6A = 1296              # 2^2 3^2 6^2: det'(1 - w) of the 6A shape
DET_PRIME_Z6I = 3                # det(1 - theta_R) for Z6-I (Phi3 Phi6^2) on E6
DET_PRIME_Z6II = 12              # Z6-II (Phi2^2 Phi3 Phi6) on A2 + D4


# ================================================================ integer linear algebra

def _mat(m) -> list[list[int]]:
    return [[int(x) for x in row] for row in (m.tolist() if hasattr(m, "tolist") else m)]


def _mul(a, b):
    bt = list(zip(*b, strict=True))
    return [[sum(x * y for x, y in zip(r, c, strict=True)) for c in bt] for r in a]


def _eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def _minus_eye(a):
    return [[x - (i == j) for j, x in enumerate(r)] for i, r in enumerate(a)]


def _power(a, k):
    out = _eye(len(a))
    for _ in range(k):
        out = _mul(out, a)
    return out


def _rank_q(a) -> int:
    return int(sp.Matrix(a).rank())


def _rank(a) -> int:
    _, _, r = _int_row_reduce(a)
    return r


def cyclotomic_mults(w) -> tuple[int, int, int, int] | None:
    """(m1, m2, m3, m6) with charpoly Phi1^m1 Phi2^m2 Phi3^m3 Phi6^m6, or None if w^6 != 1."""
    n = len(w)
    if _power(w, 6) != _eye(n):
        return None
    f1 = n - _rank(_minus_eye(w))
    f2 = n - _rank(_minus_eye(_power(w, 2)))
    f3 = n - _rank(_minus_eye(_power(w, 3)))
    m1, m2 = f1, f2 - f1
    m3 = (f3 - f1) // 2
    m6 = (n - m1 - m2 - 2 * m3) // 2
    return (m1, m2, m3, m6)


def left_kernel(a) -> list[list[int]]:
    """Saturated integer basis of {x : x a = 0}."""
    _, u, r = _int_row_reduce(a)
    return [list(row) for row in u[r:]]


def in_row_span(h, r, v) -> list[int] | None:
    """Coefficients c with c . h[:r] = v (h in echelon form from _int_row_reduce), or None."""
    v = list(v)
    coef = [0] * r
    for i in range(r):
        row = h[i]
        piv = next(j for j, x in enumerate(row) if x)
        if v[piv] % row[piv]:
            return None
        q = v[piv] // row[piv]
        coef[i] = q
        v = [a - q * b for a, b in zip(v, row, strict=True)]
    return coef if not any(v) else None


def elementary_divisor_product(a) -> int:
    """Product of the nonzero elementary divisors of the integer matrix a."""
    from sympy.matrices.normalforms import smith_normal_form
    d = smith_normal_form(sp.Matrix(a), domain=sp.ZZ)
    out = 1
    for i in range(min(d.shape)):
        if d[i, i] != 0:
            out *= abs(int(d[i, i]))
    return out


# ================================================================ Weyl elements of one component

def reflection(c, r) -> list[list[int]]:
    """Root-coordinate matrix of s_r: x -> x - (x . r) r, form c (rows = images)."""
    n = len(c)
    cr = [sum(c[i][j] * r[j] for j in range(n)) for i in range(n)]
    return [[int(i == j) - cr[i] * r[j] for j in range(n)] for i in range(n)]


def positive_roots(kind: str, n: int) -> list[tuple[int, ...]]:
    c = _mat(cartan(kind, n))
    simple = [tuple(int(i == j) for j in range(n)) for i in range(n)]
    roots, front = set(simple), list(simple)
    while front:
        nxt = []
        for r in front:
            for i in range(n):
                p = sum(c[i][j] * r[j] for j in range(n))      # alpha_i . r
                s = tuple(x - p * (j == i) for j, x in enumerate(r))
                if any(x < 0 for x in s) or s in roots:
                    continue
                roots.add(s)
                nxt.append(s)
        front = nxt
    return sorted(roots)


def host_a2(kind: str, n: int) -> tuple[int, int]:
    """Two adjacent simple nodes spanning the standard A2 of the component."""
    return (0, 2) if kind == "E" else (0, 1)


def a2_perp_roots(kind: str, n: int) -> list[tuple[int, ...]]:
    c = _mat(cartan(kind, n))
    a, b = host_a2(kind, n)
    return [r for r in positive_roots(kind, n)
            if sum(c[a][j] * r[j] for j in range(n)) == 0
            and sum(c[b][j] * r[j] for j in range(n)) == 0]


def generate_group(gens: list[list[list[int]]], n: int, limit: int = 200000) -> list[tuple]:
    """All elements (as flat tuples) of the group generated by gens (BFS)."""
    e = tuple(x for row in _eye(n) for x in row)
    seen, front = {e}, [e]
    ga = [np.array(g, dtype=np.int64) for g in gens]
    while front:
        arr = np.array(front, dtype=np.int64).reshape(-1, n, n)
        nxt = []
        for g in ga:
            for m in (arr @ g).reshape(len(front), -1):
                t = tuple(int(x) for x in m)
                if t not in seen:
                    seen.add(t)
                    nxt.append(t)
        front = nxt
        assert len(seen) <= limit
    return sorted(seen)


def _perm_classes(m: int) -> list[list[int]]:
    """Partitions of m into parts 1, 2, 3, 6."""
    out = []
    for a6 in range(m // 6 + 1):
        for a3 in range((m - 6 * a6) // 3 + 1):
            for a2 in range((m - 6 * a6 - 3 * a3) // 2 + 1):
                a1 = m - 6 * a6 - 3 * a3 - 2 * a2
                out.append([6] * a6 + [3] * a3 + [2] * a2 + [1] * a1)
    return out


def _signed_classes(m: int) -> list[list[int]]:
    """Signed cycle types on m coordinates: positive parts 1, 2, 3, 6 and negative parts -1, -3,
    an even number of negative parts (W(D_m)); w^6 = 1 forbids negative 2- and 6-cycles."""
    out = []
    for neg3 in range(m // 3 + 1):
        for neg1 in range(m - 3 * neg3 + 1):
            if (neg1 + neg3) % 2:
                continue
            rest = m - 3 * neg3 - neg1
            for p in _perm_classes(rest):
                out.append(p + [-3] * neg3 + [-1] * neg1)
    return out


def _cycles_to_perm(parts: list[int], dim: int, start: int = 0):
    perm, signs = list(range(dim)), [1] * dim
    pos = start
    for p in parts:
        k = abs(p)
        idx = list(range(pos, pos + k))
        for a, b in zip(idx, idx[1:] + idx[:1], strict=True):
            perm[a] = b
        if p < 0:
            signs[idx[0]] = -1
        pos += k
    return perm, signs


def ad_element(kind: str, n: int, parts: list[int], start: int = 0, flip: bool = False):
    from strings4d.niemeier_completion import weyl_from_signed_permutation
    dim = n + 1 if kind == "A" else n
    perm, signs = _cycles_to_perm(parts, dim, start)
    m = weyl_from_signed_permutation(kind, n, perm, signs)
    if flip:                                  # conjugate by the outer sign change of e_{dim-1}
        s = [1] * dim
        s[dim - 1] = -1
        f = sp.diag(*s)
        from strings4d.niemeier_completion import simple_roots_orthonormal
        so = simple_roots_orthonormal(kind, n)
        p = sp.zeros(dim, dim)
        for i, j in enumerate(perm):
            p[i, j] = signs[i]
        q = f * p * f
        m = so * q * so.T * (so * so.T).inv()
    return _mat(m)


@dataclass(frozen=True)
class ClassData:
    mults: tuple[int, int, int, int]
    det_fixed: int                       # det of Q^w (the fixed sublattice of the root lattice)
    cosets: tuple[int, ...]              # glue labels c with (Q + c)^w nonempty
    t_root: bool                         # host only: some x in Q^w has t(x) != 0 mod 3
    t_cosets: tuple[tuple[int, int], ...]   # host only: (label, t(rep) mod 3)
    label: str
    matrix: tuple = ()                   # a representative (rows = images), root coordinates


def _glue_labels(kind: str, n: int) -> list[int]:
    if kind == "A":
        return list(range(n + 1))
    if kind == "D":
        return [0, 1, 2, 3]
    return {6: [0, 1, 2], 7: [0, 1], 8: [0]}[n]


def class_data(kind: str, n: int, w, host: bool, label: str) -> ClassData | None:
    mults = cyclotomic_mults(w)
    if mults is None:
        return None
    c = _mat(cartan(kind, n))
    a = _minus_eye(w)
    ker = left_kernel(a)
    if ker:
        g = _mul(_mul(ker, c), [list(r) for r in zip(*ker, strict=True)])
        det_fixed = int(sp.Matrix(g).det())
    else:
        det_fixed = 1
    h, _, r = _int_row_reduce(a)
    cos, tco = [], []
    ha, hb = host_a2(kind, n)

    def tval(x):            # (x . a1 - x . a2) mod 3 for the host A2 simple roots
        xa = sum(x[j] * c[j][ha] for j in range(n))
        xb = sum(x[j] * c[j][hb] for j in range(n))
        return (xa - xb) % 3

    for lab in _glue_labels(kind, n):
        lam = [sp.Rational(x) for x in _class_weight(kind, n, lab)]
        v = [-sum(lam[i] * a[i][j] for i in range(n)) for j in range(n)]
        assert all(x.is_integer for x in v)
        coef = in_row_span(h, r, [int(x) for x in v])
        if coef is None:
            continue
        cos.append(lab)
        if host:
            _, u, _ = _int_row_reduce(a)
            q = [sum(coef[i] * u[i][j] for i in range(r)) for j in range(n)]
            x = [lam[j] + q[j] for j in range(n)]
            assert all(sum(x[i] * a[i][j] for i in range(n)) == 0 for j in range(n))
            tv = sum(x[j] * c[j][ha] for j in range(n)) - sum(x[j] * c[j][hb] for j in range(n))
            assert sp.Rational(tv).is_integer
            tco.append((lab, int(tv) % 3))
    t_root = host and any(tval(x) for x in ker)
    lab = f"{label}{list(mults)}" if kind == "E" else label
    return ClassData(mults, det_fixed, tuple(cos), bool(t_root), tuple(tco), lab,
                     tuple(tuple(r) for r in w))


def _dedupe(datas):
    out = {}
    for d in datas:
        if d is None:
            continue
        key = (d.mults, d.det_fixed, d.cosets, d.t_root, d.t_cosets)
        out.setdefault(key, d)
    return list(out.values())


def _fits(m) -> bool:
    return all(a <= b for a, b in zip(m, FRAME_6A, strict=True))


@cache
def component_classes(kind: str, n: int, host: bool) -> tuple[ClassData, ...]:
    """Distinct ClassData of Weyl elements of one component with w^6 = 1 fitting in the 6A
    budget; host: w fixes the standard A2 pointwise (w in W(A2^perp), Steinberg)."""
    datas = []
    if kind in ("A", "D") and not (kind == "D" and host):
        dim = n + 1 if kind == "A" else n
        start = 3 if host else 0
        m = dim - start
        types = _perm_classes(m) if kind == "A" else _signed_classes(m)
        for parts in types:
            if host:
                parts = [1, 1, 1] + parts
            flips = [False, True] if kind == "D" and all(p > 0 and p % 2 == 0 for p in parts) \
                else [False]
            for fl in flips:
                w = ad_element(kind, n, parts, 0, fl)
                datas.append(class_data(kind, n, w, host, f"{kind}{n}:{parts}{'*' if fl else ''}"))
    elif kind == "D" and host:
        m = n - 3
        for parts in _signed_classes(m):
            full = [1, 1, 1] + parts
            flips = [False, True] if m and all(p > 0 and p % 2 == 0 for p in parts) else [False]
            for fl in flips:
                w = ad_element(kind, n, full, 0, fl)
                datas.append(class_data(kind, n, w, host, f"D{n}:{full}{'*' if fl else ''}"))
    elif kind == "E" and n in (7, 8) and not host:
        datas = [class_data(kind, n, w, False, f"E{n}") for w in big_e_representatives(n)]
    else:
        c = _mat(cartan(kind, n))
        roots = a2_perp_roots(kind, n) if host else \
            [tuple(int(i == j) for j in range(n)) for i in range(n)]
        gens = [reflection(c, r) for r in roots] or [_eye(n)]
        for t in generate_group(gens, n, limit=3_000_000):
            w = [list(t[i * n:(i + 1) * n]) for i in range(n)]
            m = cyclotomic_mults(w)
            if m is None or not _fits(m):
                continue
            datas.append(class_data(kind, n, w, host, f"{kind}{n}"))
    return tuple(d for d in _dedupe(datas) if _fits(d.mults) and (not host or d.mults[0] >= 2))


def _cheap_key(w: np.ndarray) -> tuple:
    """Conjugacy invariants used to bucket elements before the exact ClassData: the ranks of
    w^k - 1 over Q, F2 and F3."""
    n = w.shape[0]
    out = []
    for k in (1, 2, 3):
        a = np.linalg.matrix_power(w, k) - np.eye(n, dtype=np.int64)
        out.append(int(np.linalg.matrix_rank(a.astype(float))))
        for p in (2, 3):
            out.append(_rank_mod_p(a % p, p))
    return tuple(out)


def _rank_mod_p(a: np.ndarray, p: int) -> int:
    a = a.copy() % p
    r = 0
    rows, cols = a.shape
    for c in range(cols):
        piv = next((i for i in range(r, rows) if a[i, c]), None)
        if piv is None:
            continue
        a[[r, piv]] = a[[piv, r]]
        inv = pow(int(a[r, c]), -1, p)
        a[r] = (a[r] * inv) % p
        for i in range(rows):
            if i != r and a[i, c]:
                a[i] = (a[i] - a[i, c] * a[r]) % p
        r += 1
    return r


def _bucket_reps(elements, n: int, per_key: int = 3) -> list[np.ndarray]:
    """Up to per_key elements with w^6 = 1 for each _cheap_key bucket."""
    buckets: dict = defaultdict(list)
    eye = np.eye(n, dtype=np.int64)
    for t in elements:
        w = np.array(t, dtype=np.int64).reshape(n, n)
        if not np.array_equal(np.linalg.matrix_power(w, 6), eye):
            continue
        key = _cheap_key(w)
        if len(buckets[key]) < per_key:
            buckets[key].append(w)
    return [w for ws in buckets.values() for w in ws]


def _maximal_parabolics(n: int) -> list[list[int]]:
    """Node sets E_n minus one node (Bourbaki labels, 0-based)."""
    return [[i for i in range(n) if i != k] for k in range(n)]


def _random_elements(n: int, count: int, seed: int) -> list[tuple]:
    """count random elements of W(E_n): products of 4 n^2 or 4 n^2 + 1 simple reflections."""
    rng = np.random.default_rng(seed)
    c = _mat(cartan("E", n))
    gens = np.array([reflection(c, tuple(int(i == j) for j in range(n))) for i in range(n)],
                    dtype=np.int64)
    out = []
    batch = 2000
    for _ in range(count // batch):
        w = np.broadcast_to(np.eye(n, dtype=np.int64), (batch, n, n)).copy()
        for _ in range(4 * n * n):
            w = w @ gens[rng.integers(0, n, size=batch)]
        odd = rng.integers(0, 2, size=batch).astype(bool)      # both parities (det = -1 too)
        w[odd] = w[odd] @ gens[rng.integers(0, n, size=int(odd.sum()))]
        out.extend(tuple(int(x) for x in m.ravel()) for m in w)
    return out


@cache
def big_e_representatives(n: int, samples: int = 60000, seed: int = 22) -> tuple:
    """Representatives (root coordinates) of the elements of W(E7) or W(E8) with w^6 = 1, by
    cheap-invariant buckets. Every non-elliptic element is conjugate into a maximal standard
    parabolic W(J) (Steinberg: it fixes a vector, which can be made dominant), so the maximal
    parabolics are enumerated in full except E7 and D7 in E8 (their proper parabolics are
    contained in the other maximal ones, and W(D7) has no elliptic element of order dividing 6,
    a sum of 7 into negative cycles 1 and 3 has an odd number of parts); the elliptic elements of
    E7 inside E8 and of E_n itself are found by random sampling (seeded)."""
    c = _mat(cartan("E", n))
    simple = [reflection(c, tuple(int(i == j) for j in range(n))) for i in range(n)]
    pools = []
    for nodes in _maximal_parabolics(n):
        if n == 8 and nodes in ([0, 1, 2, 3, 4, 5, 6], [1, 2, 3, 4, 5, 6, 7]):
            continue                       # E7 (sampled below) and D7 (no new classes)
        pools.append(generate_group([simple[i] for i in nodes], n, limit=200000))
    pools.append(_random_elements(n, samples, seed))
    if n == 8:                             # elliptic elements of the parabolic W(E7) of E8
        sub = _random_elements_parabolic(8, list(range(7)), samples, seed + 1)
        pools.append(sub)
    reps = []
    for pool in pools:
        reps.extend(_bucket_reps(pool, n))
    return tuple(_mat(w) for w in reps)


def _random_elements_parabolic(n: int, nodes: list[int], count: int, seed: int) -> list[tuple]:
    rng = np.random.default_rng(seed)
    c = _mat(cartan("E", n))
    gens = np.array([reflection(c, tuple(int(i == j) for j in range(n))) for i in nodes],
                    dtype=np.int64)
    out = []
    batch = 2000
    k = len(nodes)
    for _ in range(count // batch):
        w = np.broadcast_to(np.eye(n, dtype=np.int64), (batch, n, n)).copy()
        for _ in range(4 * k * k):
            w = w @ gens[rng.integers(0, k, size=batch)]
        odd = rng.integers(0, 2, size=batch).astype(bool)
        w[odd] = w[odd] @ gens[rng.integers(0, k, size=int(odd.sum()))]
        out.extend(tuple(int(x) for x in m.ravel()) for m in w)
    return out


# ================================================================ census over a Niemeier lattice

@dataclass(frozen=True)
class Hit:
    lattice: str
    host: int
    classes: tuple[str, ...]
    matrices: tuple
    det_fixed: int
    d_l: int
    i: int
    d1: int


def _code_tuples(name: str) -> list[tuple[int, ...]]:
    return sorted(code(name))


def census(name: str, max_hits: int = 10**6) -> list[Hit]:
    """Every (host component, product of classes) of the 6A shape on N(name) with a fixed A2,
    with D_L, i and D_1 = 3 D_L / i for the Z6-I model on that A2."""
    comps = GLUE[name][0]
    words = _code_tuples(name)
    out = []
    hosts = [j for j, (k, n) in enumerate(comps)
             if not (k == "A" and n < 2) and not (k == "D" and n < 3)]
    for hj in hosts:
        lists = [component_classes(k, n, j == hj) for j, (k, n) in enumerate(comps)]
        if any(not x for x in lists):
            continue
        order = sorted(range(len(comps)), key=lambda j: len(lists[j]))

        def rec(pos, acc, chosen, order=order, lists=lists, hj=hj):
            if len(out) >= max_hits:
                return
            if pos == len(order):
                if acc != FRAME_6A:
                    return
                out.append(_evaluate(name, comps, words, hj, chosen))
                return
            j = order[pos]
            for d in lists[j]:
                nxt = tuple(a + b for a, b in zip(acc, d.mults, strict=True))
                if _fits(nxt):
                    chosen[j] = d
                    rec(pos + 1, nxt, chosen, order, lists, hj)
            chosen.pop(j, None)

        rec(0, (0, 0, 0, 0), {})
    return out


def _evaluate(name, comps, words, hj, chosen) -> Hit:
    ds = [chosen[j] for j in range(len(comps))]
    gw = [c for c in words if all(c[j] in ds[j].cosets for j in range(len(comps)))]
    prod = 1
    for d in ds:
        prod *= d.det_fixed
    det = sp.Rational(prod, len(gw) ** 2)
    dl2 = sp.Rational(DET_PRIME_6A) / det
    assert dl2.is_integer and isqrt(int(dl2)) ** 2 == int(dl2), (name, dl2)
    dl = isqrt(int(dl2))
    th = dict(ds[hj].t_cosets)
    i = 3 if ds[hj].t_root or any(th.get(c[hj], 0) not in (0,) for c in gw) else 1
    d1 = sp.Rational(3 * dl, i)
    return Hit(name, hj, tuple(d.label for d in ds), tuple(d.matrix for d in ds), int(det), dl, i,
               int(d1))


def hit_element(h: Hit) -> sp.Matrix:
    return sp.diag(*[sp.Matrix(m) for m in h.matrices])


def hit_plane(h: Hit) -> tuple[sp.Matrix, sp.Matrix]:
    """Root-coordinate rows (u, v) of the fixed A2 of the host component (u . v = -1)."""
    comps = GLUE[h.lattice][0]
    off = sum(n for _, n in comps[:h.host])
    kind, n = comps[h.host]
    a, b = host_a2(kind, n)
    u, v = sp.zeros(1, 24), sp.zeros(1, 24)
    u[off + a], v[off + b] = 1, 1
    return u, v


def hit_model(h: Hit):
    """The Z6-I model of a census hit: GeneralGluedModel with right lattice E6 and C3C6C6."""
    from strings4d.front_b19 import GeneralGluedModel, z6i_twist
    from strings4d.niemeier_e6 import E6_CARTAN
    from strings4d.niemeier_glue import niemeier
    basis, form = niemeier(h.lattice)
    u, v = hit_plane(h)
    return GeneralGluedModel(basis, form, hit_element(h), u, v, E6_CARTAN, z6i_twist())


def d1_profile(name: str) -> Counter:
    return Counter((h.d_l, h.i, h.d1) for h in census(name))


__all__ = ["ClassData", "Hit", "census", "component_classes", "cyclotomic_mults", "d1_profile",
           "elementary_divisor_product"]


# ================================================================ the theta^2 sector of Z6-I

def sector_momenta(m, a, k: int) -> list[tuple[tuple, object]]:
    """[(I-charge, p^2)] for every massless left momentum p of sector k = 2, 3 (p in P_k + k h,
    p_R = 0, p^2 / 2 <= -E_L(k)), with multiplicity (front_b19.sector_charges keeps the set)."""
    import numpy as _np

    from strings4d import z6ii_chirality as zc
    from strings4d.front_b19 import LEFT_VACUUM
    f = m.form
    d = m.coords.cols - m.gn.rows
    b1, _ = zc.invariant_basis(m, 1)
    h = sp.Matrix([a]) * b1 / 6
    b, _ = zc.invariant_basis(m, k)
    lb = b.copy()
    lb[:, d:] = sp.zeros(b.rows, m.gn.rows)
    den = sp.ilcm(*[sp.Rational(x).q for x in lb])
    hh, _, r = _int_row_reduce(
        _np.array([[int(x * den) for x in row] for row in lb.tolist()], dtype=object))
    lb = sp.Matrix(hh[:r]) / den
    p = (lb * f * lb.T).inv() * lb
    gp = p * f * p.T
    cen = (k * h) * f * p.T * gp.inv()
    return [(tuple((c * p) * f * b1.T), nn)
            for c, nn in zc.shifted_vectors(gp, cen, -2 * LEFT_VACUUM[k])]


def net_chirality_theta2(m, a) -> dict[tuple, int]:
    """Net number of left-handed Weyl fermions of each unpaired 1/6-sector charge q, counting the
    1/6 sector (D_1 per charge, helicity -1/2) and the theta^2 sector of Z6-I (helicity -1/2 only,
    D_2 states per theta-orbit of momenta). In the theta^2 sector theta^2 acts trivially on
    level-matched states, so a theta-orbit {p, theta p} of length 2 (p = -q + y, y in the Phi2
    eigenspace of w, theta y = -y) gives exactly D_2 invariant states; y = 0 is not massless
    (it needs N_L = 1/6, and the theta^2-twisted oscillators are in Z/3). A theta^2 state of
    charge -q counts -1 for q (its CPT partner is right-handed with charge q). Sectors 0 and 3
    carry none of these charges (checked by front_b19.protected_chirality's sector split)."""
    from strings4d import z6ii_chirality as zc
    from strings4d.front_b19 import nsv
    d1, d2 = int(nsv(m, 1)), int(nsv(m, 2))
    ch = zc.g_sector_charges(m, a)
    s = set(ch)
    unp = [c for c in ch if tuple(-t for t in c) not in s]
    mom = Counter(c for c, _ in sector_momenta(m, a, 2))
    out = {}
    for q in unp:
        neg = tuple(-t for t in q)
        n_same, n_opp = mom.get(q, 0), mom.get(neg, 0)
        assert n_same % 2 == 0 and n_opp % 2 == 0      # y != 0: momenta come in pairs +-y
        out[q] = d1 + d2 * (n_same - n_opp) // 2
    return out


# ================================================================ candidate selection principles

def fixed_lattice(name: str, w: sp.Matrix) -> tuple[sp.Matrix, sp.Matrix]:
    """(basis rows in root coordinates, Gram) of N^w for the Niemeier lattice `name`."""
    from strings4d.niemeier_glue import niemeier
    b, form = niemeier(name)
    gram = b * form * b.T
    coef = b * w * form * b.T * gram.inv()
    assert all(x.is_integer for x in coef), "w does not preserve N"
    _, u, r = _int_row_reduce(_mat(coef - sp.eye(24)))
    f = sp.Matrix(u[r:]) * b
    return f, f * form * f.T


def theta_counts(gram: sp.Matrix, bound: int) -> dict:
    """{norm: number of vectors} for norms <= bound (exact, rational Gram allowed)."""
    from fractions import Fraction

    from strings4d.leech import short_vectors
    gq = [[Fraction(str(x)) for x in r] for r in gram.tolist()]
    out: Counter = Counter()
    for v in short_vectors(gq, bound + 0.5):
        nn = (sp.Matrix([v]) * gram * sp.Matrix(v))[0]
        if nn <= bound:
            out[nn] += 1
    return dict(sorted(out.items()))


def a2_tensor_d4_gram() -> sp.Matrix:
    a2 = sp.Matrix([[2, -1], [-1, 2]])
    return sp.Matrix(np.kron(np.array(a2.tolist(), dtype=object),
                             np.array(cartan("D", 4).tolist(), dtype=object)))


def d4_six_element(placement=(0, 0, 1, 1, 1, 1)) -> sp.Matrix:
    """6A-shaped Weyl element of N(D4^6): D4 Coxeter (signed type [-3, -1]) where placement is 0,
    the Coxeter element of an A2 in D4 (type [3, 1]) where it is 1 (front_a7, R1501)."""
    blocks = [sp.Matrix(ad_element("D", 4, [-3, -1] if p == 0 else [3, 1])) for p in placement]
    return sp.diag(*blocks)


def automorphism_orders() -> dict[str, tuple[int, int]]:
    """{lattice: (|O(N)|, |O(N)/W(R)|)} for the 23 Niemeier lattices with roots (SPLAG Table
    16.1 via niemeier_glue.G_ORDER) and Leech (|Co0| = 2^22 3^9 5^4 7^2 11 13 23, W = 1)."""
    from strings4d.niemeier_glue import G_ORDER, weyl_order
    out = {}
    for name, (comps, _) in GLUE.items():
        w = 1
        for k, n in comps:
            w *= weyl_order(k, n)
        out[name] = (w * G_ORDER[name], G_ORDER[name])
    co0 = 2**22 * 3**9 * 5**4 * 7**2 * 11 * 13 * 23
    out["Leech"] = (co0, co0)
    return out


def root_orbits_in_l(name: str, w: sp.Matrix, ku: sp.Matrix, kv: sp.Matrix) -> Counter:
    """{orbit length: number of w-orbits} of the roots of N orthogonal to F = span(ku, kv).
    An orbit of length 6 always gives one theta-invariant massless gauge boson in the untwisted
    sector (theta^6 = 1 on it, H1), whatever the shift; shorter orbits can be projected."""
    form = sp.diag(*[cartan(k, n) for k, n in GLUE[name][0]])
    roots, off = [], 0
    for k, n in GLUE[name][0]:
        for r in positive_roots(k, n):
            v = [0] * 24
            v[off:off + n] = r
            roots.append(tuple(v))
            roots.append(tuple(-x for x in v))
        off += n
    fm = np.array(_mat(form), dtype=object)
    kk = np.array(_mat(sp.Matrix.vstack(ku, kv)), dtype=object)
    wm = np.array(_mat(w), dtype=object)
    inl = {r for r in roots if not any(np.array(r, dtype=object) @ fm @ kk.T)}
    seen, out = set(), Counter()
    for r in inl:
        if r in seen:
            continue
        orb, x = [], np.array(r, dtype=object)
        while tuple(x) not in orb:
            orb.append(tuple(x))
            x = x @ wm
        seen.update(orb)
        out[len(orb)] += 1
    return out


def z6i_model_from_blocks(name: str, blocks, host: int):
    """Z6-I model on N(name) for a block-diagonal Weyl element (one root-coordinate block per
    component) whose host block fixes the standard A2 of that component."""
    from strings4d.front_b19 import GeneralGluedModel, z6i_twist
    from strings4d.niemeier_e6 import E6_CARTAN
    from strings4d.niemeier_glue import niemeier
    h = Hit(name, host, (), tuple(tuple(tuple(int(x) for x in r) for r in sp.Matrix(b).tolist())
                                  for b in blocks), 0, 0, 0, 0)
    basis, form = niemeier(name)
    u, v = hit_plane(h)
    return GeneralGluedModel(basis, form, hit_element(h), u, v, E6_CARTAN, z6i_twist())


def e6_host_class(mults: tuple[int, int, int, int]) -> sp.Matrix:
    """An element of W(A2^perp) = W(A2 + A2) in E6 fixing the standard A2 with the given mults."""
    d = next(c for c in component_classes("E", 6, True) if c.mults == mults)
    return sp.Matrix(d.matrix)


def d_l_from_smith(name: str, w: sp.Matrix) -> int:
    """D_L = sqrt(product of the nonzero elementary divisors of w - 1 on N)."""
    from strings4d.niemeier_glue import niemeier
    b, form = niemeier(name)
    coef = b * w * b.inv()
    p = elementary_divisor_product(_mat(coef - sp.eye(24)))
    assert isqrt(p) ** 2 == p
    return isqrt(p)


def small_even_binary_forms(max_det: int) -> list[tuple[int, int, int]]:
    """Reduced positive even binary forms [[A, B], [B, C]] (0 <= 2B <= A <= C, A, C even) with
    det = AC - B^2 <= max_det. Reduced means A is the minimum, so the form is rootless iff A >= 4,
    and then det >= A^2 - A^2/4 = 3A^2/4 >= 12."""
    out = []
    for a in range(2, 2 * max_det + 1, 2):
        for b in range(0, a // 2 + 1):
            for c in range(a, 2 * max_det + 2, 2):
                if a * c - b * b <= max_det:
                    out.append((a, b, c))
    return out
