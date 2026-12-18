"""Front A-15: where can complete GUT families live? SU(5), SO(10), E6 and Pati-Salam in the
6A-shaped Niemeier models.

Author: opus-5.5-high (2026-12-18). Note: notes/front-a-15.md (R1540-...). Issue #605.

Setting as in front_a9 / front_a12: N a Niemeier lattice, w a 6A-shaped Weyl element, F a plane
of N^w (A2(2) for Z6-II on the right, an A2 root plane for Z6-I), L = N ∩ F^perp, shift frame
V = V_K + mu with mu = a.K'/6. The unbroken gauge roots are the roots alpha of L with alpha.V in Z,
and a massless state of any sector is a norm-2 vector x (front_a9.ShiftEngine.spectrum).

Pieces:

* ``dynkin_simple_roots`` / ``irrep_counts``: the multiplet content of a sector under one simple
  factor of the unbroken group. Every massless charged state has x^2 = 2, so its weight under a
  simple factor has norm <= 2; the only irreducible representations all of whose weights can be
  massless are the minuscule ones (one Weyl orbit) and the adjoint. A net count per dominant
  weight divided by the orbit size gives the net number of multiplets.
* ``su5_families`` / ``so10_families``: net SU(5) (10, 5bar) and SO(10) 16 numbers from the
  multiplets of an SU(n+1) or SO(2n) factor (branching of the fundamental exterior powers and
  of the spinors).
* ``gauge_profile``: {gauge group: number of lifts} over the lifts of an engine (vectorised).
* ``gut_scan``: for every distinct unbroken root set of an engine, its GUT-type factors and, on
  one lift per root set, the net multiplets of every sector under them.
* ``joint_counts`` / ``ps_families``: multiplets under products of factors; the Pati-Salam index.
* ``z6ii_gut_rows`` (R1545, scripts/front_a15_census.py): the census of the lattices with E
  blocks, Z6-II planes with 3 | D_1 and H1, with the exact GUT families of one lift per group.
  ``gut_engine`` / ``so10_engine``: the SO(10) and E6 examples of the census.
* ``e_census_rows`` / ``plane_gut_bound`` / ``max_group_over_lifts``: gauge groups over every mu
  in K'/6 (no admissibility condition), for A2(2) and A2 root planes: an upper bound valid for
  either right side (not run in full).
"""

from __future__ import annotations

import itertools
from collections import Counter
from math import comb

import numpy as np

from strings4d import front_a9 as a9

SCALE = a9.SCALE


# ================================================================ group theory


def _key(r: np.ndarray) -> tuple:
    return tuple(int(t) for t in np.rint(np.asarray(r) * 2))


def dynkin_simple_roots(rs: np.ndarray) -> tuple[str, np.ndarray]:
    """(type, simple roots in Bourbaki order) of a simple simply-laced root system (all its roots
    as rows). A_n: a chain from one end (which end is a convention: it fixes which of a
    conjugate pair is called 'bar'); D_n: chain 1..n-2 then the fork n-1, n; E_n: Bourbaki
    (1-3-4-5-..-n chain, 2 on 4)."""
    typ = a9.component_type(rs)
    t = np.random.default_rng(20261218).normal(size=rs.shape[1])
    pos = rs[rs @ t > 0]
    assert len(pos) * 2 == len(rs) and np.min(np.abs(rs @ t)) > 1e-6
    keys = {_key(r) for r in pos}
    simp = [r for r in pos if not any(_key(r - s) in keys for s in pos)]
    simp = np.array(sorted(simp, key=_key))
    c = np.rint(simp @ simp.T).astype(int)
    n = len(simp)
    assert n == int(typ[1:]), (typ, n)
    adj = {i: [j for j in range(n) if j != i and c[i, j] == -1] for i in range(n)}
    if typ[0] == "A":
        if n == 1:
            return typ, simp
        ends = [i for i in range(n) if len(adj[i]) == 1]
        order, prev = [min(ends)], -1
        while len(order) < n:
            nxt = [j for j in adj[order[-1]] if j != prev][0]
            prev = order[-1]
            order.append(nxt)
        return typ, simp[order]
    fork = [i for i in range(n) if len(adj[i]) == 3]
    if not fork:                                       # D_n with n = ... cannot happen (n >= 4)
        raise ValueError(typ)
    fk = fork[0]
    arms = []
    for j in adj[fk]:
        arm, prev = [j], fk
        while len(adj[arm[-1]]) == 2:
            nxt = [k for k in adj[arm[-1]] if k != prev][0]
            prev = arm[-1]
            arm.append(nxt)
        arms.append(arm)
    arms.sort(key=len)
    if typ[0] == "D":
        a, b, long_ = arms
        order = list(reversed(long_)) + [fk] + [a[0], b[0]]
        return typ, simp[order]
    one, two, long_ = arms                             # E_n: lengths 1, 2, n - 4
    order = [two[1], one[0], two[0], fk] + long_
    return typ, simp[order]


def _dominant(lab: np.ndarray, c: np.ndarray) -> tuple:
    lab = lab.copy()
    while True:
        neg = np.nonzero(lab < 0)[0]
        if len(neg) == 0:
            return tuple(int(x) for x in lab)
        i = neg[0]
        lab = lab - lab[i] * c[i]


_ORBIT: dict = {}


def orbit_size(lab: tuple, c: np.ndarray) -> int:
    key = (lab, c.tobytes())
    if key not in _ORBIT:
        seen, st = {lab}, [lab]
        while st:
            v = st.pop()
            for i, x in enumerate(v):
                if x:
                    m = tuple(int(y) for y in np.array(v) - x * c[i])
                    if m not in seen:
                        seen.add(m)
                        st.append(m)
        _ORBIT[key] = len(seen)
    return _ORBIT[key]


def irrep_name(typ: str, lab: tuple) -> str:
    """Name of the irreducible representation with highest weight `lab` (Bourbaki order) when
    it is minuscule or the adjoint; 'w' + labels otherwise."""
    n = len(lab)
    nz = [i for i, x in enumerate(lab) if x]
    if typ[0] == "A":
        if len(nz) == 1 and lab[nz[0]] == 1:
            k = nz[0] + 1
            d = comb(n + 1, k)
            return f"{d}" + ("b" if 2 * k > n + 1 else "")
        if n > 1 and nz == [0, n - 1] and lab[0] == lab[-1] == 1:
            return "adj"
        if n == 1 and lab == (2,):
            return "adj"
    if typ[0] == "D":
        if lab == tuple([1] + [0] * (n - 1)):
            return "v"
        if lab == tuple([0] * (n - 2) + [1, 0]):
            return "s"
        if lab == tuple([0] * (n - 1) + [1]):
            return "c"
        if lab == tuple([0, 1] + [0] * (n - 2)):
            return "adj"
    if typ == "E6":
        return {(1, 0, 0, 0, 0, 0): "27", (0, 0, 0, 0, 0, 1): "27b",
                (0, 1, 0, 0, 0, 0): "adj"}.get(lab, "w" + "".join(map(str, lab)))
    if typ == "E7":
        return {(0, 0, 0, 0, 0, 0, 1): "56", (1, 0, 0, 0, 0, 0, 0): "adj"}.get(
            lab, "w" + "".join(map(str, lab)))
    if typ == "E8":
        return {(0, 0, 0, 0, 0, 0, 0, 1): "adj"}.get(lab, "w" + "".join(map(str, lab)))
    return "w" + "".join(map(str, lab))


def irrep_counts(states: Counter, rs: np.ndarray) -> tuple[str, Counter, int]:
    """(type, Counter {irrep name: net multiplets}, net zero-weight states) of the states
    {label (ortho x SCALE): net} under the simple factor with roots rs. Multiplets are net counts
    of a Weyl orbit divided by its size (exact for minuscule irreps, which are one orbit; for the
    adjoint the zero weights are not separated and go to the zero count)."""
    typ, simp = dynkin_simple_roots(rs)
    c = np.rint(simp @ simp.T).astype(int)
    per: Counter = Counter()
    zero = 0
    for lab, n in states.items():
        x = np.asarray(lab, dtype=float) / SCALE
        p = x @ simp.T
        pi = np.rint(p).astype(int)
        assert np.allclose(p, pi, atol=1e-6)
        d = _dominant(pi, c)
        if not any(d):
            zero += n
        else:
            per[d] += n
    out: Counter = Counter()
    for d, n in per.items():
        o = orbit_size(d, c)
        assert n % o == 0, (typ, d, n, o)
        if n:
            out[irrep_name(typ, d)] += n // o
    return typ, out, zero


def su5_families(typ: str, counts: Counter) -> tuple[int, int]:
    """(net 10, net 5bar) of SU(5) inside SU(n+1) (n >= 4), from the net numbers of the
    exterior powers Lambda^k: Lambda^k(n+1) = sum_j Lambda^j(5) x Lambda^(k-j)(n-4)."""
    n = int(typ[1:])
    m = n - 4

    def cb(a: int, b: int) -> int:
        return comb(a, b) if 0 <= b <= a else 0
    ten = fivebar = 0
    for k in range(1, n + 1):
        name = f"{comb(n + 1, k)}" + ("b" if 2 * k > n + 1 else "")
        nk = counts.get(name, 0)
        ten += nk * (cb(m, k - 2) - cb(m, k - 3))
        fivebar += nk * (cb(m, k - 4) - cb(m, k - 1))
    return ten, fivebar


def so10_families(typ: str, counts: Counter) -> int:
    """Net 16 of SO(10) inside SO(2n): #s - #c for n = 5; 0 for n >= 6, where
    s -> (16, s') + (16b, c') and c -> (16, c') + (16b, s') with dim s' = dim c' are vector-like
    under SO(10)."""
    n = int(typ[1:])
    return counts.get("s", 0) - counts.get("c", 0) if n == 5 else 0


def gut_type(typ: str) -> list[str]:
    """The GUT groups that fit inside a simple factor: SU(5) in A_n (n >= 4), SO(10) in D_n
    (n >= 5), E6 in E6/E7/E8 (and SO(10), SU(5) in them)."""
    k, n = typ[0], int(typ[1:])
    out = []
    if k == "A" and n >= 4:
        out.append("SU5")
    if k == "D" and n >= 5:
        out += ["SO10", "SU5"]
    if k == "E":
        out += ["E6", "SO10", "SU5"]
    return out


# ================================================================ scans over lifts


def unbroken_masks(e: a9.ShiftEngine, lifts: np.ndarray) -> np.ndarray:
    """Boolean (roots x lifts): alpha.V integral."""
    v = e.vk_o[None, :] + np.asarray(lifts, dtype=float) @ e.kb_o / 6
    x = e.roots @ v.T
    return np.abs(x - np.rint(x)) < 1e-9


def gauge_profile(e: a9.ShiftEngine, lifts=None) -> dict:
    """{gauge group (sorted (type, multiplicity)): (number of lifts, one lift)}."""
    lifts = e.admissible if lifts is None else np.asarray(lifts)
    m = unbroken_masks(e, lifts)
    seen: dict = {}
    out: dict = {}
    for j in range(m.shape[1]):
        k = m[:, j].tobytes()
        if k not in seen:
            seen[k] = tuple(sorted(a9.gauge_group(e.roots[m[:, j]]).items()))
        g = seen[k]
        n, a = out.get(g, (0, lifts[j]))
        out[g] = (n + 1, a)
    return out


def distinct_root_sets(e: a9.ShiftEngine, lifts=None) -> list[tuple[np.ndarray, int]]:
    """[(one lift, number of lifts)] per distinct unbroken root set (first lift in the
    admissible order, which is lexicographic)."""
    lifts = e.admissible if lifts is None else np.asarray(lifts)
    m = unbroken_masks(e, lifts)
    seen: dict = {}
    for j in range(m.shape[1]):
        k = m[:, j].tobytes()
        if k in seen:
            seen[k][1] += 1
        else:
            seen[k] = [lifts[j], 1]
    return [(a, n) for a, n in seen.values()]


def sector_content(e: a9.ShiftEngine, a) -> dict:
    """For one lift: gauge group, net state numbers per sector, and for every simple factor of
    rank >= 3 the net multiplets per sector (irrep_counts)."""
    s = e.spectrum(tuple(int(x) for x in a))
    out = {"group": tuple(sorted(a9.gauge_group(s.roots).items())),
           "states": {k: sum(v.values()) for k, v in s.net.items()}, "factors": []}
    for c in a9.components(s.roots):
        typ = a9.component_type(c)
        if int(typ[1:]) < 3:
            continue
        per = {k: irrep_counts(s.net[k], c)[1] for k in s.net}
        out["factors"].append((typ, per))
    return out


def gut_families(content: dict) -> list[dict]:
    """GUT family numbers per factor and sector from sector_content: SU(5) (10, 5bar) for A_n,
    SO(10) 16 for D_5 (and the spinor numbers for larger D_n), E6 27 for E6."""
    out = []
    for typ, per in content["factors"]:
        row = {"type": typ}
        for k, cnt in per.items():
            if typ[0] == "A" and int(typ[1:]) >= 4:
                row[k] = su5_families(typ, cnt)
            elif typ[0] == "D" and int(typ[1:]) >= 5:
                row[k] = (cnt.get("s", 0), cnt.get("c", 0))
            elif typ == "E6":
                row[k] = cnt.get("27", 0) - cnt.get("27b", 0)
        if len(row) > 1:
            out.append(row)
    return out


def max_group_over_lifts(e: a9.ShiftEngine) -> dict:
    """{gauge group: number of mu in K'/6} over all 6^6 mu (no admissibility condition)."""
    allmu = np.array(list(itertools.product(range(6), repeat=6)), dtype=np.int64)
    return {g: n for g, (n, _) in gauge_profile(e, allmu).items()}


# ================================================================ R1542: census of the E lattices


class GaugeEngine:
    """The part of front_a12.GenericEngine that the gauge group needs (roots of L, V_K, K'),
    for any plane F of N^w (A2(2) or an A2 root plane)."""

    def __init__(self, name: str, w, ku, kw, vk_root):
        from strings4d import front_a7 as a7
        from strings4d import front_a12 as a12
        self.name = name
        r2o = a9._f(a12.r2o_matrix(name))
        self.kb, self.gk = a7.kprime(name, w, ku, kw)
        self.roots = a12.roots_perp_any(name, ku, kw)
        self.kb_o = a9._f(self.kb) @ r2o
        self.vk_o = a9._f(vk_root)[0] @ r2o
        gi = np.array(self.gk.tolist(), dtype=np.int64)
        aa = np.array(list(itertools.product(range(6), repeat=6)), dtype=np.int64)
        self.all_mu = aa
        self.admissible = aa[np.einsum("ij,ij->i", aa @ gi, aa) % 12 == 0]


def root_planes(name: str, w) -> list[tuple]:
    """One root basis (u, v), u.v = -1, of every A2 root plane of N^w (root coordinates)."""
    import sympy as sp

    from strings4d import front_a7 as a7
    from strings4d.leech import short_vectors
    f, gf = a7.fixed_sublattice(name, w)
    gi = np.array(gf.tolist(), dtype=np.int64)
    vs = np.array([v for v in short_vectors(a7._to_frac(gf), 2.5) if any(v)], dtype=np.int64)
    if len(vs) == 0:
        return []
    n2 = vs[np.einsum("ij,jk,ik->i", vs, gi, vs) == 2]
    ip = n2 @ gi @ n2.T
    seen, out = set(), []
    for i, j in zip(*np.nonzero(ip == -1), strict=True):
        if i >= j:
            continue
        u, v = n2[i], n2[j]
        key = frozenset(tuple(int(t) for t in s * x) for x in (u, v, u + v) for s in (1, -1))
        if key in seen:
            continue
        seen.add(key)
        out.append((sp.Matrix([u.tolist()]) * f, sp.Matrix([v.tolist()]) * f))
    return out


def gut_factors(group: tuple) -> tuple:
    """The factors of a gauge group (sorted (type, mult)) that contain SU(5), SO(10) or E6."""
    return tuple((t, m) for t, m in group if gut_type(t))


def plane_gut_bound(ge: GaugeEngine) -> dict:
    """Over all mu (6^6) and over the Z6-II-admissible ones: {gauge group with a GUT factor:
    number of mu}, and the largest factor rank seen."""
    out = {}
    for tag, lifts in (("all", ge.all_mu), ("adm", ge.admissible)):
        prof = gauge_profile(ge, lifts)
        out[tag] = {g: n for g, (n, _) in prof.items() if gut_factors(g)}
        out[tag + "_max_rank"] = max((int(t[1:]) for g in prof for t, _ in g), default=0)
    return out


CENSUS_LATTICES = ("E8^3", "D16E8", "A17E7", "D10E7^2", "A11D7E6", "E6^4")


def e_census_rows(names=CENSUS_LATTICES, reps=None):
    """Yield one dict per (lattice, element, plane kind, plane type): det K', number of planes
    of the type, D_1 (Z6-II, from det K'), the GUT-containing gauge groups over all mu and over
    the admissible mu, and the largest factor rank. Elements whose V_K is not of Coxeter type
    are skipped."""
    import sympy as sp

    from strings4d import front_a12 as a12
    reps = reps or a12.e_reps_default()
    for name in names:
        for combo in a12.six_a_combinations(name, reps):
            labels = [list(map(str, x[0])) for x in combo]
            vk = a12.combo_kostant(combo)
            if vk is None:
                continue
            w = sp.diag(*[x[1] for x in combo])
            kinds = {"A2(2)": [(d, p) for d, ps in a12.plane_classes_fast(name, w).items()
                               for p in ps],
                     "A2": [(None, p) for p in root_planes(name, w)]}
            for kind, planes in kinds.items():
                types: dict = {}
                for d, (u, v) in planes:
                    k = (d, a12._plane_type(name, u, v))
                    types.setdefault(k, [(u, v), 0])
                    types[k][1] += 1
                for _key, ((u, v), cnt) in types.items():
                    ge = GaugeEngine(name, w, u, v, vk)
                    det = int(abs(ge.gk.det()))
                    b = plane_gut_bound(ge)
                    d1 = h1 = None
                    if kind == "A2(2)":
                        r = (15552 / det) ** 0.5
                        d1 = round(r) if abs(r - round(r)) < 1e-9 else None
                        if b["adm"] and d1 is not None and d1 % 3 == 0:
                            h1 = bool(a12._h1(name, u, v, w))
                    yield {"d1": d1, "h1": h1, "lattice": name, "labels": labels,
                           "kind": kind, "det": det, "planes": cnt,
                           "gut": sorted([[list(map(list, g)), n] for g, n in b["all"].items()]),
                           "gut_adm": sorted([[list(map(list, g)), n]
                                              for g, n in b["adm"].items()]),
                           "max_rank": b["all_max_rank"]}


def joint_counts(states: Counter, factors: list[np.ndarray]) -> Counter:
    """Net multiplets of the states under a product of simple factors (roots of each): the
    states are grouped by their tuple of dominant weights, and each group is divided by the
    product of the orbit sizes (exact when every non-trivial weight is minuscule). Keys are
    tuples of irrep names ('1' for a zero weight)."""
    data = []
    for rs in factors:
        typ, simp = dynkin_simple_roots(rs)
        data.append((typ, simp, np.rint(simp @ simp.T).astype(int)))
    per: Counter = Counter()
    for lab, n in states.items():
        x = np.asarray(lab, dtype=float) / SCALE
        key = []
        for _, simp, c in data:
            d = _dominant(np.rint(x @ simp.T).astype(int), c)
            key.append(d)
        per[tuple(key)] += n
    out: Counter = Counter()
    for key, n in per.items():
        size = 1
        names = []
        for d, (typ, _, c) in zip(key, data, strict=True):
            if any(d):
                size *= orbit_size(d, c)
                names.append(irrep_name(typ, d))
            else:
                names.append("1")
        if n:
            assert n % size == 0, (names, n, size)
            out[tuple(names)] += n // size
    return Counter({k: v for k, v in out.items() if v})


def ps_families(net: dict, roots: np.ndarray) -> dict:
    """Pati-Salam index for every SU(4) factor and ordered pair of SU(2) factors (L, R) of the
    unbroken roots: summed over the sectors, (net (4,2,1) - (4b,2,1), net (4b,1,2) - (4,1,2)).
    A PS family is (4,2,1) + (4b,1,2): n families need (n, n) up to an overall conjugation."""
    comps = a9.components(roots)
    types = [a9.component_type(c) for c in comps]
    out = {}
    for i, t in enumerate(types):
        if t != "A3":
            continue
        ones = [j for j, s in enumerate(types) if s == "A1"]
        for jl, jr in itertools.permutations(ones, 2):
            tot = Counter()
            for st in net.values():
                tot.update(joint_counts(st, [comps[i], comps[jl], comps[jr]]))
            left = tot[("4", "2", "1")] - tot[("4b", "2", "1")]
            right = tot[("4b", "1", "2")] - tot[("4", "1", "2")]
            out[(i, jl, jr)] = (left, right)
    return out


def family_totals(content: dict) -> list[tuple]:
    """[(factor type, net GUT families summed over the sectors, per-sector values)] from
    sector_content: SU(5) (10, 5bar) for A_n (n >= 4), SO(10) 16 for D5 (for D_n, n >= 6, the
    net spinor number #s - #c of SO(2n), which is vector-like under SO(10)), E6 27."""
    out = []
    for row in gut_families(content):
        per = {k: v for k, v in row.items() if k != "type"}
        if row["type"][0] == "A":
            tot = (sum(v[0] for v in per.values()), sum(v[1] for v in per.values()))
        elif row["type"][0] == "D":          # D5: net 16; D_n (n >= 6): net s - c of SO(2n)
            tot = sum(v[0] - v[1] for v in per.values())
        else:
            tot = sum(per.values())
        out.append((row["type"], tot, per))
    return out


def z6ii_gut_rows(names=CENSUS_LATTICES, reps=None, log=None, progress=None):
    """R1545. For every element of six_a_combinations with V_K of Coxeter type and every
    A2(2) plane type (det K', per-component norms) with D_1 = sqrt(15552 / det K') a multiple of
    3 and H1: the gauge groups over the admissible lifts and, for every group with a GUT factor,
    the exact spectrum of one lift (GenericEngine) and its net GUT families per factor."""
    import sympy as sp

    from strings4d import front_a12 as a12
    reps = reps or a12.e_reps_default()
    for name in names:
        combos = a12.six_a_combinations(name, reps)
        for i, combo in enumerate(combos):
            labels = [[str(t) for t in x[0] if not str(t).startswith("#")] for x in combo]
            vk = a12.combo_kostant(combo)
            if progress:
                progress(name, i, len(combos), labels, vk is not None)
            if vk is None:
                continue
            w = sp.diag(*[x[1] for x in combo])
            for det, planes in sorted(a12.plane_classes_fast(name, w).items()):
                r = (15552 / det) ** 0.5
                if abs(r - round(r)) > 1e-9 or round(r) % 3:
                    continue
                types: dict = {}
                for u, v in planes:
                    types.setdefault(a12._plane_type(name, u, v), (u, v))
                for (u, v) in types.values():
                    row = {"lattice": name, "labels": labels, "det": det, "d1": round(r)}
                    row["h1"] = bool(a12._h1(name, u, v, w))
                    if row["h1"]:
                        ge = GaugeEngine(name, w, u, v, vk)
                        prof = gauge_profile(ge)
                        row["groups"] = [[list(map(list, gr)), n] for gr, (n, _) in prof.items()]
                        fam = []
                        gut = {gr: a for gr, (_, a) in prof.items() if gut_factors(gr)}
                        if gut:
                            e = a12.GenericEngine(name, w, u, v, vk)
                            for gr, a in gut.items():
                                c = sector_content(e, a)
                                fam.append([list(map(list, gr)), [int(x) for x in a],
                                            c["states"],
                                            [[t, tot, {str(k): v for k, v in per.items()}]
                                             for t, tot, per in family_totals(c)]])
                        row["gut"] = fam
                    if log:
                        log(row)
                    yield row


def e8_element(pieces) -> tuple:
    """(w, V_K) of N(E8^3) with the given Coxeter pieces per E8 (front_a12.e_element)."""
    import sympy as sp

    from strings4d import front_a12 as a12
    blocks, vks = [], []
    for kinds in pieces:
        m, v = a12.e_element(8, kinds)
        blocks.append(m)
        vks.append(v)
    return sp.diag(*blocks), sp.Matrix.hstack(*vks)


SO10_ELEMENT = (("A2", "A2", "A2", "A2"), ("D4",), ("D4",))
E6_ELEMENT = (("A2", "D4"), ("A2", "D4"), ("A2", "A2"))


def gut_engine(pieces, det: int, factor: tuple):
    """(GenericEngine, GaugeEngine, lift) on N(E8^3) with the given Coxeter pieces: the first
    plane type (sorted) of the det K' class on which H1 holds and some admissible lift keeps the
    gauge factor `factor` (e.g. ("D5", 1)); the lift is the first such one."""
    from strings4d import front_a12 as a12
    name = "E8^3"
    w, vk = e8_element(pieces)
    types: dict = {}
    for u, v in a12.plane_classes_fast(name, w)[det]:
        types.setdefault(a12._plane_type(name, u, v), (u, v))
    for key in sorted(types, key=str):
        u, v = types[key]
        ge = GaugeEngine(name, w, u, v, vk)
        prof = gauge_profile(ge)
        hit = [gr for gr in prof if factor in gr]
        if hit and a12._h1(name, u, v, w):
            return a12.GenericEngine(name, w, u, v, vk), ge, prof[hit[0]][1]
    raise ValueError("no such plane")


def so10_engine():
    """The R1545 SO(10) example: N(E8^3) with 4A2 | D4 | D4, det K' = 12 (D_1 = 36)."""
    e, ge, _ = gut_engine(SO10_ELEMENT, 12, ("D5", 1))
    return e, ge
