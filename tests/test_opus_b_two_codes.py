"""R5021-R5023: the glue codes of the two constructions (four A2(2) planes over F4, four E6 blocks
over F3). Exhaustive and exact; a few seconds."""

import itertools

from strings4d import front_a29

F3 = range(3)


def _wt(v):
    return sum(1 for x in v if x)


def ternary_codes_dim2():
    codes = set()
    vecs = list(itertools.product(F3, repeat=4))
    for a in vecs:
        for b in vecs:
            span = frozenset(
                tuple((i * x + j * y) % 3 for x, y in zip(a, b, strict=True))
                for i in F3
                for j in F3
            )
            if len(span) == 9:
                codes.add(span)
    return codes


def signed_perm_count(code):
    count = 0
    for pi in itertools.permutations(range(4)):
        for eps in itertools.product((1, 2), repeat=4):
            img = frozenset(tuple((eps[i] * w[pi.index(i)]) % 3 for i in range(4)) for w in code)
            count += img == code
    return count


def test_r5021_every_unimodular_e6_glue_is_a_democratic_tetracode():
    codes = ternary_codes_dim2()
    assert len(codes) == 130
    iso = [c for c in codes if all(_wt(w) % 3 == 0 for w in c)]
    assert len(iso) == 8
    for c in iso:
        assert all(_wt(w) == 3 for w in c if any(w))
        assert [sum(1 for w in c if w[p] == 0) for p in range(4)] == [3, 3, 3, 3]
        assert signed_perm_count(c) == 48
    assert frozenset(front_a29.tetracode()) in iso


def test_r5022_cycle_signs_match_front_a29():
    code = front_a29.tetracode()
    pi = [1, 2, 0, 3]
    target = [
        e
        for e in itertools.product((1, 2), repeat=4)
        if all(tuple((e[i] * w[pi.index(i)]) % 3 for i in range(4)) in code for w in code)
    ]
    assert target == [(1, 2, 1, 2), (2, 1, 2, 1)]
    source = [tuple(1 if e[pi[j]] == 1 else -1 for j in range(4)) for e in target]
    assert sorted(source) == sorted(front_a29.glue_signs())


def test_r5023_binary_versus_ternary_democracy():
    """Over F4 (A2(2) pieces) 13 isotropic contact patterns, 1 democratic (R5000); over F3
    (E6 pieces) all 8 isotropic codes are democratic (R5021). The words missing a given piece: 1 (F4
    repetition) versus 3 (F3 tetracode), the latter a Z/3 diagonal of the other three blocks."""
    pats = [p for p in itertools.product((0, 1), repeat=3) if list(p).count(0) != 2]
    iso = []
    for ps in itertools.product(pats, repeat=3):
        weights = [1 + sum(p[j] for p in ps) for j in range(3)]
        if all(w % 2 == 0 for w in weights):
            iso.append(weights)
    assert len(iso) == 13
    assert sum(1 for w in iso if w == [4, 4, 4]) == 1
    code = front_a29.tetracode()
    miss4 = sorted(w for w in code if w[3] == 0)
    assert miss4 == [(0, 0, 0, 0), (1, 1, 2, 0), (2, 2, 1, 0)]

import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402
from sympy.matrices.normalforms import hermite_normal_form  # noqa: E402

A2 = sp.Matrix([[2, -1], [-1, 2]])
G0 = sp.diag(*([2 * A2] * 4))  # A2(2)^4: the four planes
HALF = [(sp.Rational(1, 2), 0), (0, sp.Rational(1, 2)), (sp.Rational(1, 2), sp.Rational(1, 2))]
THIRD = (sp.Rational(2, 3), sp.Rational(1, 3))  # order-3 class of A2(2)*


def glued_basis(two_adic: bool, three_adic: bool) -> sp.Matrix:
    gens = [list(sp.eye(8)[:, i]) for i in range(8)]
    if two_adic:  # repetition code over F4 (R2084)
        gens += [list(x) * 4 for x in HALF]
    if three_adic:  # the A29 tetracode, generators (1, 0, 1, 2) and (0, 1, 1, 1)
        for w in [(1, 0, 1, 2), (0, 1, 1, 1)]:
            v = []
            for c in w:
                s = 0 if c == 0 else (1 if c == 1 else -1)
                v += [s * THIRD[0], s * THIRD[1]]
            gens.append(v)
    m = sp.Matrix([[sp.Integer(6 * x) for x in g] for g in gens]).T
    return hermite_normal_form(m) / 6


def roots(basis: sp.Matrix) -> list:
    """Norm-2 vectors, block by block (an A2(2) block has norm 4(a^2 - ab + b^2))."""
    inv = np.array(basis.inv().tolist(), dtype=float)
    blocks = [(i / 6, j / 6) for i in range(-12, 13) for j in range(-12, 13)]
    blocks = [(b, 4 * (b[0] ** 2 - b[0] * b[1] + b[1] ** 2)) for b in blocks]
    blocks = [b for b in blocks if b[1] <= 2 + 1e-9]
    out = []
    for combo in itertools.product(blocks, repeat=4):
        if abs(sum(b[1] for b in combo) - 2) > 1e-9:
            continue
        x = np.array([c for b in combo for c in b[0]])
        y = inv @ x
        if np.allclose(y, np.round(y), atol=1e-7):
            out.append(x)
    return out


def test_r5023_two_primes_glue_the_four_planes():
    """2-adic glue only: A2 x D4 (det 1296, rootless; construction 1). 3-adic glue only (the A29
    tetracode): half of it is even unimodular, so it is E8(2) (det 256, rootless). Both: det 16 with
    48 roots in two orthogonal 24-root components, i.e. D4 + D4."""
    g = {}
    for key in [(True, False), (False, True), (True, True)]:
        b = glued_basis(*key)
        g[key] = b.T * G0 * b
        assert all(x.is_integer for x in g[key]) and all(g[key][i, i] % 2 == 0 for i in range(8))
    assert g[(True, False)].det() == 1296
    half = g[(False, True)] / 2
    assert half.det() == 1 and all(x.is_integer for x in half)
    assert all(half[i, i] % 2 == 0 for i in range(8))
    assert g[(True, True)].det() == 16
    assert roots(glued_basis(True, False)) == []
    assert roots(glued_basis(False, True)) == []
    r = roots(glued_basis(True, True))
    assert len(r) == 48
    g0 = np.array(G0.tolist(), dtype=float)
    rr = np.array(r)
    gram = rr @ g0 @ rr.T
    comp, seen = [], set()
    for i in range(len(r)):
        if i in seen:
            continue
        stack, c = [i], {i}
        while stack:
            k = stack.pop()
            for j in np.nonzero(np.abs(gram[k]) > 1e-9)[0]:
                if j not in c:
                    c.add(int(j))
                    stack.append(int(j))
        seen |= c
        comp.append(len(c))
    assert sorted(comp) == [24, 24]


def test_r5025_a29_fixed_lattice_is_not_the_democratic_one():
    """For both A29 elements (inner, outer) S = N^w has det 1296 like Leech / N(D4^6), but it has
    roots (A3: 12, D4: 24), so S is not A2 x D4 (R2084) and the four-plane democracy fails: the
    spacetime plane K = A2(2) has a complement of det 432 / 972, i.e. D1 = 6 / 4, not 3."""
    import numpy as np
    import sympy as sp

    from strings4d import front_a29 as fa29
    from strings4d import front_b43 as fb
    from strings4d.leech import _int_row_reduce
    from strings4d.niemeier_completion import GluedModelNiemeier

    expected = {"inner": (12, 432, 6), "outer": (24, 972, 4)}
    for case, (n_roots, det_c, d1) in expected.items():
        elem, ku, kw, _ = fa29.cycle_element(case)
        m = GluedModelNiemeier("E6^4", ku, kw, elem)
        s, gs = fb.fixed_lattice(m)
        _, f, _ = fb.ambient(m)
        assert gs.det() == 1296
        assert len(fb._vecs_of_norm(gs, 2)) == n_roots
        k = sp.Matrix.vstack(m.ku, m.kw)
        assert k * f * k.T == sp.Matrix([[4, -2], [-2, 4]])
        a = s * f * k.T
        den = sp.ilcm(*[sp.Rational(x).q for x in a])
        mm = np.array([[int(x * den) for x in a.row(i)] for i in range(a.rows)], dtype=object)
        _, u, rk = _int_row_reduce(mm)
        comp = sp.Matrix(u[rk:]) * s
        gc = comp * f * comp.T
        assert gc.det() == det_c
        assert sp.sqrt(sp.Rational(15552, det_c)) == d1


def test_r5026_three_adic_glue_in_the_five_d1_three_models():
    """Only N(A2^12) with D_L = 3 has 3-adic glue among the four planes (index 12 = 4 x 3: two words
    of order 3, six of order 6), and it is the non-democratic mixed type with 12 roots; the other
    four (Leech, N(D4^6), M24, N(A2^12) D_L = 1) have index 4, purely 2-adic."""
    from collections import Counter

    from strings4d import front_b41 as f41
    from strings4d import front_b43 as fb

    seen = {}
    for name, m in f41.models().items():
        g = fb.model_glue(m)
        orders = Counter(max(c.denominator for c in w) for w in g["words"])
        seen[name] = (g["det_S"], g["index"], g["type"], g["roots_S"], dict(orders))
    for name in ("Leech", "N(D4^6)", "M24 on N(A1^24)", "N(A2^12) D_L = 1"):
        det_s, index, _, _, orders = seen[name]
        assert (det_s, index, orders) == (1296, 4, {1: 1, 2: 3})
    assert seen["N(A2^12) D_L = 3"] == (144, 12, "mixed", 12, {1: 1, 2: 3, 3: 2, 6: 6})


def _e6_d1_three_model(shape):
    """First 6A element of N(E6^4) with the given block-permutation shape, det S = 1296 and a
    D_1 = 3 plane with H1 (front_b39 machinery), as a glued model."""
    from strings4d import front_b37 as f37
    from strings4d import front_b39 as f39
    from strings4d.niemeier_completion import GluedModelNiemeier

    for sig, diag in f39.code_automorphisms("E6^4"):
        if tuple(f37.cycle_shape(list(sig))) != shape:
            continue
        for w, _ in f39.six_a_elements("E6^4", sig, diag):
            det_s, _, good = f39.d1_three_h1_planes("E6^4", w)
            if det_s == 1296 and good:
                return GluedModelNiemeier("E6^4", *good[0], w)
    raise AssertionError("no element found")


def test_r5029_r5030_e6_fourth_d1_three_models():
    """R5029: N(E6^4) (tetracode glue) has Z6-II D_1 = 3 models with H1 that are consistent (N = 1,
    anomaly-free, no tachyons, 8 chiral cosets, 27 family charges with net 3); their fixed lattice
    is the one-line type (12 roots, D_1 = 3, 12, 12, 3 over the planes), not the democratic one.
    R5030: with a transposition of two blocks, the 18 charged massless vectors (charge norm 2/3)
    move the family charges: 54 moves, 9 orbits of 3 (the families are not gauge singlets)."""
    import sympy as sp

    from strings4d import front_b25 as f25
    from strings4d import front_b39 as f39
    from strings4d import front_b43 as fb

    for shape, (n_vec, n_roots, root_norm, moves) in {
        (1, 1, 1, 1): (34, 12, sp.Integer(1), 0),
        (1, 1, 2): (32, 18, sp.Rational(2, 3), 54),
    }.items():
        m = _e6_d1_three_model(shape)
        assert m.g_cubed_even()
        _, gs = fb.fixed_lattice(m)
        assert gs.det() == 1296 and len(fb._vecs_of_norm(gs, 2)) == 12
        g = fb.model_glue(m)
        assert g["type"] == "one-line"
        assert sorted(fb.d1_with_plane(g["words"], p) for p in range(4)) == [3, 3, 12, 12]
        shifts = f25.chiral_shifts(m)
        assert len(shifts) == 8
        r = f39.readout(m, next(iter(shifts.values())))
        assert r["anomaly_free"] and r["tachyons"] == 0 and r["susy"] == 1
        assert r["vectors"] == {0: n_vec}
        assert sorted(r["net"].values()).count(3) == 27
        gi = r["gram"].inv()
        roots = [sp.Matrix([list(c)]) for c in r["roots"]]
        assert len(roots) == n_roots
        assert all((c * gi * c.T)[0] == root_norm for c in roots)
        fam = {tuple(sp.Matrix([list(q)])) for q, k in r["net"].items() if k == 3}
        got = sum(1 for c in roots for q in fam if tuple(sp.Matrix([list(q)]) + c) in fam)
        assert got == moves


def test_r5029_scan_data():
    """Recorded output of scripts/opus_b_e6_scan.py (R5029)."""
    import json
    from pathlib import Path

    data = json.loads((Path(__file__).parent / "data" / "opus_b_e6_scan.json").read_text())
    assert data["code_automorphisms"] == {
        "(1, 1, 1, 1)": 2, "(1, 1, 2)": 12, "(1, 3)": 16, "(2, 2)": 6, "(4,)": 12}
    assert data["elements_without_3_cycle"] == {"(1, 1, 1, 1)": 534, "(1, 1, 2)": 48}
    d1 = data["d1_three_h1"]
    assert sum(d1.values()) == 96
    assert all(k.split("|")[3] in ("one-line", "mixed") and int(k.split("|")[2]) > 0 for k in d1)
    assert {k.split("|")[0] for k in d1} == {"(1, 1, 1, 1)", "(1, 1, 2)"}


def test_r5031_three_su3_act_on_the_families():
    """R5031: in the N(E6^4) transposition model the 18 family-moving roots split into three sets of
    six, each an A2 root system (norm 2/3, mutual products +-1/3, +-2/3: angles 60/120/180 degrees,
    level 3), all supported on the same two lines of I; each SU(3) acts on three of the nine family
    orbits as triplets: 27 = 3 SU(3) x 3 triplets x 3 charges."""
    from collections import Counter, defaultdict

    import sympy as sp

    from strings4d import front_b25 as f25
    from strings4d import front_b39 as f39

    m = _e6_d1_three_model((1, 1, 2))
    r = f39.readout(m, next(iter(f25.chiral_shifts(m).values())))
    gi = r["gram"].inv()
    roots = [sp.Matrix([list(c)]) for c in r["roots"]]
    fam = [tuple(sp.Matrix([list(q)])) for q, k in r["net"].items() if k == 3]
    famset = set(fam)
    orbit_of, orbits = {}, []
    for q in fam:
        if q in orbit_of:
            continue
        orb, stack = {q}, [q]
        while stack:
            x = stack.pop()
            for c in roots:
                y = tuple(sp.Matrix([list(x)]) + c)
                if y in famset and y not in orb:
                    orb.add(y)
                    stack.append(y)
        for y in orb:
            orbit_of[y] = len(orbits)
        orbits.append(orb)
    acting = defaultdict(set)
    for i, c in enumerate(roots):
        for q in fam:
            if tuple(sp.Matrix([list(q)]) + c) in famset:
                acting[orbit_of[q]].add(i)
    assert len(orbits) == 9 and all(len(o) == 3 for o in orbits)
    sets = Counter(frozenset(v) for v in acting.values())
    assert sorted(len(k) for k in sets) == [6, 6, 6] and sorted(sets.values()) == [3, 3, 3]
    for k in sets:
        sub = [roots[i] for i in k]
        prods = Counter((a * gi * b.T)[0] for a in sub for b in sub)
        assert prods == Counter({sp.Rational(2, 3): 6, sp.Rational(-2, 3): 6,
                                 sp.Rational(1, 3): 12, sp.Rational(-1, 3): 12})
        assert sp.Matrix.vstack(*sub).rank() == 2
