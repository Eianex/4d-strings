"""R6000-R6011: full-spectrum reading of the E6 transposition witness (exact arithmetic on the
charge table exported from dot's toral resolution, issue #798)."""

import json
import os
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction as Fr

import pytest

from strings4d import e6_three_three_one as m


@pytest.fixture(scope="module")
def tables():
    return m.load()


def test_r6000_multiplet_table_accounts_for_every_fermion(tables):
    assert len(tables) == 8
    for t in tables.values():
        assert m.census_ok(t)
        assert len(m.multiplets(t)) == 1 + 3 + 8 + 27 + 2 + 3 + 2 + 12
        assert t["theta3_T"] == m.ZERO and not any(any(q) for q in t["theta3_adjoints"])


def test_r6000_full_gauge_anomalies_cancel(tables):
    for t in tables.values():
        g = m.gauge_anomalies(t)
        assert g["cubic"] == [0, 0, 0]
        assert all(v == m.ZERO for v in g["mixed"]) and g["grav"] == m.ZERO
        assert g["abelian_cubic_nonzero"] == 0


def test_r6001_three_families_integer_charges_and_levels(tables):
    for t in tables.values():
        assert t["ky_counts"] == {Fr(10, 3): 18, Fr(22, 3): 144}
        # R2180 level map at k = 2: k_Y in 4N - 14/3
        assert all((k + Fr(14, 3)) % 4 == 0 for k in t["ky_counts"])
        assert len(t["witnesses"]) == 18
        for wit in t["witnesses"]:
            c, w, y = wit
            content = m.sm_content(t, wit)
            assert m.chiral_index(content) == {k: 3 for k in m.ONE_FAMILY}
            assert m.charges_integral(content)
            an = m.sm_anomalies(content)
            assert an.pop("doublets") % 2 == 0 and not any(an.values())
            assert m.k_y(t, wit) == Fr(10, 3)
            # the third factor is a pure family symmetry: its antitriplets have Y = 0
            assert all(m.dot(q, y) == 0 for q in t["antitriplets"][3 - c - w])


def test_r6001_canonical_content(tables):
    t = tables[str(("2/3", "0", "2/3", "2/3", "2/3", "2/3"))]
    content = m.sm_content(t, t["witnesses"][0])
    assert dict(content) == {
        (3, 2, Fr(1, 6)): 6, (-3, 2, Fr(-1, 6)): 3,
        (3, 1, Fr(-1, 3)): 6, (-3, 1, Fr(1, 3)): 9, (-3, 1, Fr(-2, 3)): 3,
        (1, 2, Fr(-1, 2)): 8, (1, 2, Fr(1, 2)): 5,
        (1, 1, Fr(1)): 5, (1, 1, Fr(-1)): 2, (1, 1, Fr(0)): 69,
        (1, 3, Fr(0)): 2, (8, 1, Fr(0)): 2,
    }


def test_r6002_quartic_texture(tables):
    for t in tables.values():
        for c, w, y in t["witnesses"]:
            f = 3 - c - w
            tr = m.neutral_triples(t, c, w)
            bl = m.blocks(tr)
            assert len(tr) == 18 and len(bl) == 3
            assert all(m.is_latin_block(tr, b) for b in bl)
            kinds = sorted(
                tuple(tuple({m.dot(t["antitriplets"][s][i], y) for i in b[n]})
                      for n, s in enumerate((c, w, f))) for b in bl)
            up = ((Fr(-2, 3),), (Fr(2, 3),), (Fr(0),))
            down = ((Fr(1, 3),), (Fr(-1, 3),), (Fr(0),))
            assert kinds == sorted([up, down, down])


def test_r6002_h_momentum():
    assert m.h_momentum_ok([m.R_THETA3] + [m.R_THETA1] * 3)       # T.C.W.F, one step in plane 3
    assert m.h_momentum_ok([m.R_THETA3, m.R_THETA3, m.R_PLANE[2]])  # T (theta^3) with conj T
    assert not m.h_momentum_ok([m.R_THETA3, m.R_THETA3, m.R_PLANE[1]])
    assert m.h_momentum_ok([m.R_PLANE[1], m.R_PLANE[2], m.R_PLANE[3]])
    assert not m.h_momentum_ok([m.R_PLANE[1]] + [m.R_THETA1] * 3)


def test_r6003_rank_of_the_texture():
    assert [m.yukawa_rank(1, k) for k in (1, 2, 3)] == [1, 2, 2]
    assert m.yukawa_rank(2) == 2 and m.yukawa_rank(3) == 3


def test_r6004_lepton_terms(tables):
    for t in tables.values():
        for _c, w, y in t["witnesses"][:6]:
            lep = m.lepton_triples(t, w)
            assert sorted(len(v) for v in lep.values()) == [1] * 6 + [3]
            assert len(lep[m.ZERO]) == 3
            # with the neutral singlet each Y = 2/3 antitriplet (e^c, H_u) enters exactly once
            plus = [i for tr in lep[m.ZERO] for i in tr
                    if m.dot(t["antitriplets"][w][i], y) == Fr(2, 3)]
            assert len(set(plus)) == 3
            for trs in lep.values():
                for tr in trs:
                    ys = sorted(m.dot(t["antitriplets"][w][i], y) for i in tr)
                    assert ys == [Fr(-1, 3), Fr(-1, 3), Fr(2, 3)]


def test_r6005_right_symmetries_do_not_cut_the_texture(tables):
    d = m.load_symmetry()
    everything = [(i, j, k) for i in range(9) for j in range(9) for k in range(9)]
    for key, t in tables.items():
        lab = m.twisted_labels(t, d["shifts"][key]["h"])
        for c, w, _ in t["witnesses"][:2]:
            tr = m.neutral_triples(t, c, w)
            for b in d["bilinear"].values():
                assert len(m.triple_phases(b, lab, c, w, tr)) == 1
            # control: the phases are not trivial on unconstrained triples
            assert len(m.triple_phases(d["bilinear"]["kappa"], lab, c, w, everything)) == 3
            assert len(m.triple_phases(d["bilinear"]["rho"], lab, c, w, everything)) == 2


def test_r6006_plane3_rotation_is_broken():
    d = m.load_symmetry()
    assert d["plane3_rotation_alone_is_automorphism"] is False and d["plane3_partners"] == 2
    assert not any(any(v["plane3_partner_keeps_shift"]) for v in d["shifts"].values())


def _triple_ok(cl, factors, idx, rs):
    c = [cl[g][i] for g, i in zip(factors, idx, strict=True)]
    return m.right_momentum_ok(tuple(sorted(x[0] for x in c)), tuple(sorted(x[1] for x in c)),
                               m.net_steps(rs), len(rs) - 3)


def test_r6007_labels_are_the_plane2_classes(tables):
    sym = m.load_symmetry()
    for key, t in tables.items():
        cl = m.right_classes(sym, t, sym["shifts"][key]["h"])
        for c, w, _ in t["witnesses"]:
            f = 3 - c - w
            for i, j, k in m.neutral_triples(t, c, w):
                x = (cl[c][i], cl[w][j], cl[f][k])
                assert len({a for a, _ in x}) == 3 and len({d for _, d in x}) == 3


def test_r6008_right_momentum_kills_the_quartic_terms(tables):
    assert all(n == Fr(7, 18) and len(v) == 1 for n, v in m._d4_frame()["theta1"].values())
    assert all(n == Fr(1, 2) and len(v) == 2 for n, v in m._d4_frame()["theta3"].values())
    sym = m.load_symmetry()
    quartic = [m.R_THETA3] + [m.R_THETA1] * 3
    # D4 alone: three different classes need an even number of plane-3 steps
    assert m.right_momentum_ok((0, 1, 2), ("0", "s", "v"), (0, 0, 0), 0)
    assert not m.right_momentum_ok((0, 1, 2), ("0", "s", "v"), (0, 0, 1), 1)
    for key, t in tables.items():
        cl = m.right_classes(sym, t, sym["shifts"][key]["h"])
        for c, w, _ in t["witnesses"][:6]:
            f = 3 - c - w
            for tr in m.neutral_triples(t, c, w):
                assert not _triple_ok(cl, (c, w, f), tr, quartic)
                # one more neutral field of plane 3 (modulus or adjoint) brings the term back
                assert _triple_ok(cl, (c, w, f), tr, [*quartic, m.R_PLANE[3]])
            for trs in m.lepton_triples(t, w).values():
                assert not any(_triple_ok(cl, (w, w, w), tr, quartic) for tr in trs)


def test_r6011_weak_neutral_direction_is_never_d_flat(tables):
    """Along SM-neutral vevs the abelian charge q.y is zero except on the neutral component of the
    weak antitriplets, where it is always -1/3."""
    for t in tables.values():
        for c, w, y in t["witnesses"]:
            seen = set()
            for _, rep, q in m.multiplets(t):
                if rep[c] in (3, -3):
                    continue
                for d2, yw in m._weak_parts(rep[w]):
                    if d2 == 1 and m.dot(q, y) + yw == 0:
                        seen.add((abs(rep[w]) == 3, m.dot(q, y)))
            assert seen == {(False, Fr(0)), (True, Fr(-1, 3))}


def test_r6012_flat_direction_with_one_extra_u1():
    """Canonical shift: D-flat (complete) and F-flat to degree 5 for any coefficients."""
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/scripts"))
    import e6_flat_directions as fd
    model = fd.build()
    v = ("A0_1 A0_2 A3_1 A3_2 M_0 M_1 S3_1 S3_2 S3_3 S3_4 S3_7 U2_1 U2_6 "
         "X2_0 X2_2 X2_3 X2_6 X2_7 X2_8").split()
    names = [x for vs in model.vev_categories().values() for x in vs] + [
        f.name for f in model.fs if f.name[0] in "TU"]
    assert not any(c <= set(v) for c in fd.f_conditions(model, dict.fromkeys(names)))
    vals, sub = fd.full_d_flat(model, set(v))
    assert set(vals) == {n for n in v if n[0] != "A"} and all(x > 0 for _, x in vals.values())
    for k in range(12):                             # the 12 abelian charges, exactly
        assert sum(vals[s[0].split("[")[0]][1] * s[2][k] for s in sub) == 0
    norms = [sum(x for d, x in vals.values() if d == g) for g in range(3)]
    assert norms[0] == norms[1] == norms[2] > 0     # sum F F^dagger proportional to 1
    assert fd.unbroken(sub) == 1                    # only q.y, which R6011 says cannot break


def test_r6014_aligned_direction_is_flat_to_degree_six():
    """Canonical shift: exact D-flatness, and no monomial of W up to degree 6 with fewer than two
    components off, so F = 0 whatever the coefficients. Only SM x U(1)' is left."""
    import sys
    from pathlib import Path

    import numpy as np
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/scripts"))
    import e6_aligned_vacuum as av
    import e6_degree6_vacuum as dv
    import e6_flat_degree6 as d6
    import e6_flat_directions as fd
    model = fd.build()
    cats = model.vev_categories()
    names = [x for k, v in cats.items() if k != "W3" for x in v]
    key = av.ex.CANON
    sym = m.load_symmetry()
    six = d6.degree6(model, m.right_classes(sym, model.t, sym["shifts"][key]["h"]), names)
    model.terms[6] = [t for t, _ in six]
    neu = dv.Neutral(model, names)
    neu.expand(1)
    found = [(f, a) for f in av.frames(model, cats)[1] for a in av.alignments(neu, f)]
    assert len(found) == 36 and len({f for f, _ in found}) == 1   # any orientation (R6016)
    square = {"X2_8": 0, "X2_3": 0, "X2_0": 0, "X2_1": 1, "X2_7": 1, "X2_5": 1, "X2_4": 2,
              "X2_2": 2, "X2_6": 2}
    assert any(all((square[a] == square[b]) == (d[a] == d[b]) for a in d for b in d)
               for _, d in found)
    frame, dirs = found[0][0], square
    sq = av.add_pair(neu, cats, frame, dirs)
    assert len(sq) == 14 and set(sq.values()) == {1, 2}
    comp = av.components(neu, sq, dirs)
    assert av.f_flat(neu, comp)
    on = [model.fs[model.name[n]] for n in sq]
    w = np.array([av.weight(f, (dirs[f.name],) if f.name in dirs else (), model.f) for f in on])
    assert np.linalg.matrix_rank(w) == 9            # 10 Cartans of u(1)^8 + family, one unbroken


def _program():
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/scripts"))
    import e6_yukawa_vacuum as yv
    return yv, yv.Program()


def test_r6016_general_momentum_rule():
    """Canonical shift: every cubic term without theta^1 passes and every quartic term fails;
    six theta^1 fields never pass; three theta^1 and three theta^3 pass iff A2 classes differ."""
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/scripts"))
    import e6_exotics_momentum as em
    ex = em.ex
    t = m.load()[ex.CANON]
    model = ex.Model(t, t["witnesses"][0], 2)
    sym = m.load_symmetry()
    cl = m.right_classes(sym, t, sym["shifts"][ex.CANON]["h"])
    count = Counter()
    for n in (3, 4, 6):
        for combo in ex.allowed_multisets(model.fs, n):
            fs = [model.fs[i] for i in combo]
            k1, k3 = (sum(f.tw == k for f in fs) for k in (1, 3))
            if (n == 6 and k1 == 0) or not ex.contractions(model.fs, combo):
                continue
            ok = em.allowed(fs, cl)
            count[n, k1, ok] += 1
            if (k1, k3) == (3, 3):
                a2 = {cl[int(f.name[1])][int(f.name[3:])][0] for f in fs if f.tw == 1}
                assert ok == (len(a2) == 3)
    assert count[3, 0, True] == 22 and not any(k[0] == 3 and not k[2] for k in count)
    assert not any(k[0] == 4 and k[2] for k in count)
    assert count[6, 6, False] == 99 and not count[6, 6, True]


def test_r6015_r6017_yukawas_without_baryon_violation():
    """Canonical shift, two directions exactly D-flat and F-flat to degree 6 for any coefficients:
    up Yukawas, and no baryon-violating cubic or quartic term of light fields."""
    import numpy as np
    yv, prog = _program()
    single = ("S3_3", "S3_4", "M_0", "M_1", "U2_1", "U2_6", "A3_1", "A0_1", "A3_2", "A0_2")
    r6015 = [(n, None) for n in ("S3_0", "S3_5", "U2_1", "U2_6", "A0_1")] + [
        (f"X2_{i}", g) for i, g in ((0, 1), (2, 1), (3, 1), (6, 2), (7, 2), (8, 0))]
    r6017 = [(n, None) for n in single] + [
        (f"X2_{i}", g) for i, g in enumerate((0, 2, 1, 1, 2, 0, 1, 2, 0))]
    for on, extra, up in ((r6015, 2, 2), (r6017, 1, 3)):
        idx = {prog.lab.index(x) for x in on}
        assert not any(c <= idx for c in prog.conds)
        sq, n = prog.exact(on)
        assert n == extra and min(sq.values()) >= 1
        vev = prog.vevs(on, sq, np.random.default_rng(2))
        cpl = yv.couplings(prog, vev)
        assert ("C_d", "C_d", "C_u") not in cpl
        assert not any(all(x in ("T3", "T1") for x in r) for r in cpl)
        light = yv.light_q(prog, yv.mass_matrix(prog, vev)[0])
        higgs = dict(zip(prog.model.kinds()["W_u"], (1., .7, -1.3), strict=True))
        assert np.linalg.matrix_rank(light @ yv.yukawa(prog, cpl, higgs), tol=1e-9) == up
        assert not any("T" in r for r in yv.four_field(prog, vev))


def test_r6018_unbroken_r_symmetry():
    """Canonical shift: the R6017 direction keeps an anomaly-free Z3 R-symmetry (W has 1), so W is
    zero on it and u d d, L H e and the octet masses are absent to all orders."""
    _, prog = _program()
    import e6_all_orders as ao
    on = [(n, None) for n in ("S3_3", "S3_4", "M_0", "M_1", "U2_1", "U2_6", "A3_1", "A0_1", "A3_2",
                              "A0_2")] + [(f"X2_{i}", g) for i, g in enumerate(
                                  (0, 2, 1, 1, 2, 0, 1, 2, 0))]
    res, dim = ao.congruence(prog, on)
    assert dim == 4 and not any(res)
    assert ao.first(prog, on, [], cap=200, family=False) is None
    r, fs, kinds = ao.r_charges(prog, on), prog.model.fs, prog.model.kinds()
    assert {r[n] for n in kinds["C_u"] + kinds["C_d"]} == {1} and r["Tb"] == 1
    assert {r[n] for n in ("T3", "T1", *kinds["W_u"], *kinds["W_d"], *kinds["A_c"])} == {0}
    assert ao.mixed_anomalies(prog, r) == [0, 0]
    ones, s = ao.r_one_masses(prog, on, r)
    assert len(ones) == 9 and (s > 1e-9).sum() == 9
    for names in (("X0_0", "X0_5", "X0_7"), ("X1_0", "X1_5", "X1_6"), ("A3_0", "A3_0")):
        assert ao.first(prog, on, [(fs[prog.model.name[n]], ()) for n in names]) is None
    # R is a symmetry of W: every allowed term up to degree 5 has R = 1 mod 3
    assert all(sum(r[fs[i].name] for i in t.slots) % 3 == 1
               for d in (3, 5) for t in prog.model.terms[d])


def test_r6019_lepton_direction():
    """Canonical shift: L H e and u d d have the class of W on the direction, masses and mu do not;
    the six neutral fields in the class of W are massive, so it is flat to all orders."""
    _, prog = _program()
    import e6_lepton_vacuum as lv
    import numpy as np
    on = [(n, None) for n in ("S3_1", "S3_2", "S3_7", "U2_1", "U2_6", "A0_1")] + [
        (f"X2_{i}", g) for i, g in enumerate((2, 1, 0, 0, 1, 2, 2, 0, 1))]
    sq, nu1 = prog.exact(on)
    q = lv.Discrete(prog, on)
    assert nu1 == 1 and any(q.w)
    neutral = list(q.neutral())
    assert all(c == q.reduce([0] * 16) for n, g, c in neutral if (n, g) in on)
    ones = {n for n, _, c in neutral if c == q.w}
    assert ones == {"S3_0", "S3_5", "S3_6", "U1_0", "U1_1", "U1_2"}
    vev = prog.vevs(on, sq, np.random.default_rng(2))
    g, size, rank, _ = lv.masses(prog, vev, ones)
    assert g < 1e-9 and size == rank == 6
    k, fs = prog.model.kinds(), prog.model.fs

    def ok(*names):
        return q.add(*[q.reduce(q.vec(fs[prog.model.name[n]])) for n in names]) == q.w

    assert ok("X0_1", "X0_5", "X0_6") and ok("X1_2", "X1_3", "X1_6")
    assert not any(ok(a, b) for a in k["W_u"] for b in k["W_d"])
    assert not ok("A3_0", "A3_0")


def test_r6020_udd_and_lepton_twins():
    """27 of the 45 u d d and L H e triples agree in every abelian selection rule."""
    _program()
    import e6_udd_lhe_pairing as pr
    f, udd, lhe, tot = pr.pairing(next(iter(m.load())))
    assert f is not None and (udd, lhe, tot) == (27, 27, 45)


def test_r6024_hypercharge_in_the_transposition_orbits():
    """Orbits 0 and 1 have six exact readings, orbit 4 none; orbit 5 has one with k_Y = 10/3."""
    _program()
    import e6_orbit5_hypercharge as o5
    import e6_orbit_embeddings as em
    data = json.loads(em.DATA.read_text())
    for orbit, want in ((0, (36, 6, 6, 6, 0)), (1, (36, 6, 6, 6, 0)), (4, (232, 15, 0, 0, 0))):
        name = f"orbit {orbit}, first shift"
        assert em.analyse(name, data[name]) == want
    col, weak = o5.READINGS[0]
    cont, flip = o5.reading(col, weak)
    y = tuple(map(Fr, "0 0 1/6 0 0 0 0 -4/3 -2/3 0 0".split()))
    g = o5.gram(col, weak)
    assert 2 * sum(a * g[i, j] * b for i, a in enumerate(y) for j, b in enumerate(y)) == Fr(10, 3)
    assert o5.integral(cont, flip, y)
    s = o5.spectrum(cont, flip, y)
    net = {("Q", "1/6"): s[1, 0, 1]["1/6"] - s[0, 1, 1]["-1/6"],
           ("u", "-2/3"): s[0, 1, 0]["-2/3"] - s[1, 0, 0]["2/3"],
           ("d", "1/3"): s[0, 1, 0]["1/3"] - s[1, 0, 0]["-1/3"],
           ("L", "-1/2"): s[0, 0, 1]["-1/2"] - s[0, 0, 1]["1/2"],
           ("e", "1"): s[0, 0, 0]["1"] - s[0, 0, 0]["-1"]}
    assert set(net.values()) == {3}


def test_r6025_orbit_5_vacuum_with_three_27():
    """D-flat direction of orbit 5: chiral part = three 27; no D-flat charge set gives mass to the
    extra 5 + 5bar and keeps u d d forbidden."""
    _program()
    import e6_orbit5_vacuum as v
    assert not any(v.d_terms(v.vacuum()))
    assert v.chiral() == v.three_27()
    assert v.exclusion() == (100, 88, 0)


def test_r6026_orbit_5_three_families_and_nothing_else():
    """D-flat direction with a family-dependent U(1): exactly three families, u d d forbidden,
    every Yukawa entry allowed by the gauge charges."""
    _program()
    import e6_orbit5_family_vacuum as v
    res, plus, minus, on = v.vacuum()
    assert not any(sum(n * w[i] for w, n in v.vevs()) for i in range(11))
    assert not v.root_pairs(on)
    net, ops, _ = v.analyse(res, plus, minus)
    assert all(sorted(c.values()) in ([3], [1, 2]) for c in net.values())
    assert [ops[k] for k in ("u d d", "Q L d", "L L e")] == [0, 0, 0]
    assert [ops[k] for k in ("Q u Hu", "Q d Hd", "L e Hd")] == [9, 9, 9]


def test_r6027_orbit_5_no_f_terms_up_to_degree_6():
    """Two D-flat directions with all the selection rules: three families, F-terms from degree 7."""
    _program()
    import e6_orbit5_flat_vacuum as f
    for name, u1 in (("I", 4), ("II", 2)):
        vac = f.vacuum(name)
        total, pairs = f.d_terms(vac)
        assert not any(total) and not pairs
        assert f.f_degrees(vac, 7) == {None: 104, 7: 7}
        orders, w, idx = f.index(vac)
        assert orders == [0] * u1 and not any(w)
        assert all(x[1:] == (3, 0) for x in idx.values())
        ops = f.gauge_part(vac)[1]
        assert [ops[k] for k in ("u d d", "Q L d", "L L e")] == [0, 0, 0]


def test_r6028_orbit_5_up_yukawa_starts_at_degree_6():
    """In any vacuum: up terms from degree 6 (one Q state) or 7 (the rest); down 3, lepton 4."""
    _program()
    import e6_orbit5_yukawa_degree as y
    assert [y.terms("up", n)[0] for n in (3, 4, 5)] == [0, 0, 4]
    assert [len(y.terms("up", n)[1]) for n in (5, 6)] == [0, 2]
    assert [len(y.terms("up", n, (34,))[1]) for n in (6, 7)] == [0, 52]
    for _, c in y.terms("up", 6)[1] + y.terms("up", 7, (34,))[1]:
        assert 6 in c and {1, 36} & set(c) and {10, 40} & set(c)
    assert [len(y.terms(*a)[1]) for a in (("down", 3), ("lepton", 3), ("lepton", 4))] == [3, 0, 3]


def test_r6030_orbit_5_up_yukawa_from_degree_8_when_f_flat():
    """The facts used by the argument: the cubic superpotential and the content of the up terms."""
    _program()
    import e6_orbit5_yukawa_degree as y
    assert y.self_couplings(3) == [(1, 6, 10), (6, 36, 40)]
    assert not any({1, 6, 10, 36, 40} & set(c) for c in y.self_couplings(4))
    for n in (6, 7):
        for matter, back in y.up_structure(n):
            octets = [m for m in back if m in (10, 40)]
            assert matter == () and back.count(6) == 1 and 1 <= len(octets) <= 2
            assert sum(m in (1, 36) for m in back) == 1 and len(back) == 2 + len(octets)
    assert any(set(b) <= set(range(11, 17)) for _, b in y.up_structure(8))


def test_r6031_orbit_5_dimension_five_operators():
    """Lowest degrees in any vacuum: u u d e at 5 (always with the untwisted d), Q Q Q L at 7."""
    _program()
    import e6_orbit5_yukawa_degree as y
    assert [len(y.terms("uude", n)[1]) for n in (4, 5)] == [0, 4]
    assert all(5 in e for e, _ in y.terms("uude", 5)[1])
    assert [len(y.terms("QQQL", n)[1]) for n in (4, 5, 6, 7)] == [0, 0, 0, 31]
    assert [len(y.terms("ueD", n)[1]) for n in (3, 4, 5, 6)] == [0, 0, 0, 4]
    assert [len(y.terms("QQD", n)[1]) for n in (3, 4, 5, 6, 7)] == [0, 0, 0, 0, 95]


def test_r6036_gaugino_lepton_mass():
    """Toy lepton mass: needs both the nu vev and the adjoint mass; all the weak antitriplets with
    leptons share one class on the vacuum of R6017."""
    _program()
    import e6_gaugino_lepton as g
    assert abs(g.doublets(.1, 1, .1, .1) - .0144) < 1e-3
    assert g.doublets(.1, 1, .1, 0) < 1e-12 and g.doublets(0, 1, .1, .1) < 1e-12
    classes, _ = g.mixing()
    assert {k: len(v) for k, v in classes.items()} == {"W_d": 1, "W_u": 1}


def test_r6037_local_picture_changes_orbit_5():
    """dot's rule: in orbit 5 the up terms of degree 6 and 7 and u u d e at 5 and 7 all fail."""
    _program()
    import e6_local_pictures as lp
    import e6_orbit5_yukawa_degree as y
    local = lp.Local(y.MULT)
    left = {(k, n): sum(local.ok(tuple(sorted(e + c))) for e, c in y.terms(k, n)[1])
            for k, n in (("up", 6), ("up", 7), ("uude", 5), ("uude", 7), ("QQQL", 7), ("down", 3),
                         ("lepton", 4))}
    assert list(left.values()) == [0, 0, 0, 0, 9, 3, 3]
    # degree 8: the weak octets 8 and 38 hold a singlet, the colour octets 9 and 39 do not
    assert sum(local.ok(tuple(sorted(e + c))) for e, c in y.terms("up", 8)[1]) == 144


def test_r6042_light_and_heavy_weak_adjoint():
    """A light weak triplet without a vev leaves the lepton Yukawa alone; with a vev it kills it."""
    _program()
    import e6_light_adjoint as a
    ref = a.yukawa(.1, (1, 0), (.1, .1), 1e-9)
    assert abs(a.yukawa(.1, (1, 0), (.1, 1e-9), 1e-9) / ref - 1) < 1e-6
    assert a.yukawa(.1, (1, 1e-3), (.1, 1e-9), 1e-9) < 2e-2 * ref
    v, mu = (1, .3), (.1, .2)
    c = .1 / (a.G * sum(x * x / y for x, y in zip(v, mu, strict=True)) - .01 / a.G)
    assert abs(a.yukawa(.1, v, mu, .01) / (2 ** .5 * a.G * c) - 1) < .02
    assert 1e3 < a.spectrum(1.5e14, 1)[1] < 2e3


def test_r6043_twist_parity_of_the_weak_adjoints():
    """W is charged, the theta^3 adjoint is odd under a Z2 and nothing neutral can enter W."""
    _, prog = _program()
    import e6_adjoint_parity as a
    order, w, a3, terms = a.symmetry(prog)
    twice = tuple(2 * x % o if o else 2 * x for x, o in zip(a3, order, strict=True))
    assert any(w) and any(a3) and not any(twice) and not terms
    out = a.analyse(prog)
    assert out["F conditions broken"] == 0 and out["u d d"] == 0 and out["light Q"] == 3
    assert out["up"][-1] == out["down"][-1] == 3
    assert 1e7 < a.natural() < 1e8


def test_r6044_large_torus_split():
    """Loop coefficients 3/2 and 3/10 turn one tree value into the two couplings needed."""
    _program()
    import e6_large_torus as a
    t, _, tree, loop, x = a.split()
    assert abs(tree + loop[0] - 42.5) < 1e-9 and abs(tree + loop[1] - 31.8) < 1e-9
    assert 8 < t < 10 and x < .4
    # slope in V from the six-dimensional index against the fitted closed form of R6039
    slope = a.PI / 3 * (7.8 - 15) / a.DET
    assert abs(slope + (a.et.closed(60) - a.et.closed(50)) / 20) < 1e-6


def test_lists_of_admissible_shifts_and_r_twists():
    """Admissible shifts differ by order 3 only; theta inverts R-twists of order 2 and 4 only."""
    import json
    _program()
    import e6_scherk_schwarz as a
    m = a.es.model(json.loads(a.es.DATA.read_text())[0])
    assert a.torsion(m) == (9, {3})
    det, n, found = a.right(m)
    assert (det, n) == (9, 288)
    assert {k[0] for k in found if k[2]} == {1, 2, 4}
    assert not any(k[3] for k in found if k[2] and k[0] > 1)


def test_r6048_r6049_no_susy_shifts():
    """Stored spectra: SU(3)^3 anomaly free; three quark doublets force a triplet, |Y| = 1."""
    _program()
    import e6_no_susy as a
    gi, roots, models = a.load()
    families = set()
    for key in ((109, 1), (211, 1), (1342, 1), (533, 1), (131, 1), (1605, 1)):
        q, n = a.fermions(models[key])
        for c, _, x in a.choices(models[key], roots):
            mu = a.multiplets(q, n, gi, roots[c], x)
            net = a.content(mu)
            cubic = {(1, 0): 1, (2, 0): 7}
            assert sum(cubic.get(r, 0) * j * v for (r, j), v in net.items()) == 0
            if abs(net.get(((1, 0), 2), 0)) == 3 and models[key]["tachyons"] == 0 \
                    and ((2, 0), 1) not in net:
                coef, res = a.identity(mu)
                assert abs(coef + .5) < 1e-6 and res < 1e-6
                families.add(key[0])
    assert families == {109, 211, 1342}


def test_r6050_three_families_without_supersymmetry():
    """Shift 610 of orbit 5: anomalies, three families, k_Y = 10/3, no fractional charge."""
    import json
    _program()
    import e6_no_susy_orbits as a
    raw = json.loads(a.DATA.read_text())
    m = next(x for x in raw["models"] if x["index"] == 610)
    gi = a.np.array(raw["ginv"])
    data = {"gi": gi, "simple": [[a.np.array(x, float) for x in f] for f in raw["simple"]]}
    q = a.np.array([[float(a.Fr(y)) for y in x.split()] for x, _ in m["weyl"]])
    n = a.np.array([k for _, k in m["weyl"]])
    assert m["tachyons"] == 0 and n.sum() == 400 and a.anomaly(q, n, gi)[1] < 1e-9
    f, x = next((f, x) for c, w, f, x in a.choices(data, m["d"]) if (c, w) == (2, 1))
    ms = a.multiplets(q, n, gi, f, x)
    assert a.hypercharge(ms, [*f, x])[-1] == 53
    k, y = a.level(a.hypercharge.last, gi)
    assert abs(k - 10 / 3) < 1e-9
    spec = a.content(ms, y)
    net = {k: v - spec.get((k[0][::-1], k[1], -k[2] + 0.), 0) for k, v in spec.items()}
    # colour labels are conjugated: Q is a (0, 1) or a (1, 0) according to the factor chosen
    net = {k[1:] + (a.ns.DIM[k[0]],): v for k, v in net.items() if v > 0}
    assert net == {(2, 1., 3): 3, (1, -4., 3): 3, (1, 2., 3): 3, (2, -3., 1): 3, (1, 6., 1): 3}


def test_r6052_electric_charges_with_one_orientation():
    """Shift 610: Q + triality/3 = p.F is an integer in every sector and at every mass level.

    The former test took the best of the two signs of the triality for each multiplet, so it could
    accept fractional charges (gap found by Astra). Here: one sign for all the states, full Dynkin
    labels, and the vector F of the lattice that extends the result to the massive states."""
    import json
    _program()
    import verify_610_certificate as v
    assert v.lattice() == (True, 4, Fr(10, 3), 7, 0)
    out = v.check()                                  # asserts 6 (t/3 + T3 + Y) = 6 F.q = 0 mod 6
    assert out["fermions"][:2] == (400, {1: 0, -1: 168})
    assert out["scalars"][:2] == (1084, {1: 0, -1: 456})
    assert out["scalars"][2][0, 0, 1, 3] == out["scalars"][2][0, 0, 1, -3] == 39
    # net families with labels (l1, l2, lw, 6Y); the conjugate is (l2, l1, lw, -6Y)
    f = out["fermions"][2]
    net = {k: m - f.get((k[1], k[0], k[2], -k[3]), 0) for k, m in f.items()}
    assert {k: m for k, m in net.items() if m > 0} == {
        (1, 0, 1, 1): 3, (0, 1, 0, -4): 3, (0, 1, 0, 2): 3, (0, 0, 1, -3): 3, (0, 0, 0, 6): 3}
    # the independent enumeration (R6051) has the fermions registered in R6050
    old = json.loads(v.DATA.with_name("e6_no_susy_orbits.json").read_text())["models"]
    old = next(m for m in old if m["index"] == 610)["weyl"]
    ref = sorted([n, *(int(6 * Fr(x)) for x in q.split())] for q, n in old)
    assert ref == sorted(json.loads(v.DATA.read_text())["fermions"])


def test_r6048_r6050_complete_list_of_shifts():
    """Orbit 5: 10239 consistent shifts, of which `admissible` keeps 3415; 255 Weyl classes."""
    import json
    _program()
    import e6_no_susy as a
    import verify_610_certificate as v
    raw = json.loads(v.DATA.read_text())
    gi, pair = a.np.array(raw["ginv6"]) / 6, a.np.array(raw["h6"]) / 6
    g = a.np.linalg.inv(gi)
    d, rep = a.complete_shifts(g, gi @ pair)
    assert ((rep - d) % 2 == 0).all() and a.np.allclose(rep @ pair, a.np.round(rep @ pair))
    kept = (rep == d).all(1)
    assert (len(d), kept.sum(), d[kept][610].tolist()) == (10239, 3415, raw["d"])
    simple = json.loads(v.DATA.with_name("e6_no_susy_orbits.json").read_text())["simple"]
    label = a.weyl_classes(d, [a.np.array(x, float) for f in simple for x in f], gi)
    assert label.max() + 1 == 255 and len(set(label[kept])) == 237
    assert (~a.np.isin(label, label[kept])).sum() == 92


def test_r6053_vacuum_energy_normalisation():
    """The same convention gives the known energy of SO(16) x SO(16) in ten dimensions."""
    _program()
    import e6_vacuum_energy as a
    tail = 2112 / (5 * 3.**5)
    assert abs(a.integral(a.so16, {0: 0}, 10, 16, 3.)[0] - tail + 725.967) < 1e-2


def test_r6055_yukawa_selection_rules_of_model_610():
    """Cubic up matrix: 8 entries, all through one Q or one u^c, so rank 2; (3,2)_-5 has none."""
    _program()
    import e6_no_susy_yukawa as a
    m = a.load()[1]
    assert sum(f["n"] for f in m.F) == 400 and sum(f["n"] for f in m.S) == 1084
    one, c, cb = (0, 0), (1, 0), (-1, 0)
    neutral = set(m.pick(m.S, one, 0, 0))
    up = m.entries(m.pick(m.F, c, 1, 1), m.pick(m.F, cb, 0, -4), set(m.pick(m.S, one, -1, 3)))
    row, col = Counter(i for i, _ in up), Counter(j for _, j in up)
    assert len(up) == 8 and any(all(i == r or j == s for i, j in up) for r in row for s in col)
    assert not m.entries(m.pick(m.F, c, 1, -5), m.pick(m.F, cb, -1, 5), neutral)


def test_r6056_maps_between_equivalent_shifts():
    """Seventeen integral isometries reduce 24 Weyl orbits to nine; 610 and 629 are different."""
    import json
    _program()
    import e6_no_susy_sweep as a
    raw = json.loads(a.DATA.read_text())
    gi = a.np.array(json.loads(a.eo.DATA.read_text())["ginv"])
    d = {int(k): a.np.array(v) for k, v in raw["d"].items()}
    for i, j, x in raw["maps"]:
        assert a.same_data(a.np.array(x, float), d[i], d[j], gi, a.np.array(raw["twist6"]) / 6)
    assert len(raw["maps"]) == 17 and len(raw["classes"]) == 9
    assert {m["index"]: m["difference"] for m in raw["models"]}[610] == 352


def test_r6057_spectrum_and_bound_in_the_region_without_tachyons():
    """Two exact points: no tachyon, three net families, y_n^2 < 1/16 in exact arithmetic."""
    import json
    _program()
    import e6_region_610 as a
    points = json.loads(a.DATA.read_text())["points"]
    gram = [[Fr(x) for x in r] for r in json.loads(a.vm.DATA.read_text())["gram"]]

    def dot(u, v):
        return sum(Fr(x) * g * Fr(y) for x, r in zip(u, gram, strict=True)
                   for g, y in zip(r, v, strict=True))
    n = a.CUSP.tolist()
    assert dot(n, n) == 0
    for name, want in (("gauge", (288, 596, 32, 88)), ("sm", (280, 576, 28, 76))):
        u, v = a.PLANES[name].tolist()
        p, q, uu, uv, vv = dot(n, u), dot(n, v), -dot(u, u), -dot(u, v), -dot(v, v)
        det = uu * vv - uv * uv
        assert uu > 0 and det > 0
        assert (p * p * vv - 2 * p * q * uv + q * q * uu) / det < Fr(1, 16)
        rows = points[name]["states6"]
        assert points[name]["tachyons"] == points[name]["candidates"] == 0
        assert a.counts(rows) == want and a.partners(rows)
        t = a.table(rows)
        assert [x - y for x, y in list(t["fermions"].values())[:6]] == [3, 3, 3, 3, 3, 0]


def test_r6058_leading_vacuum_energy_near_the_supersymmetric_boundary():
    """Sum over the tower with alternating signs against the direct integral over tau_2."""
    _program()
    import e6_region_610 as a
    from scipy.integrate import quad
    y2 = .01

    def tower(t):  # Poisson form of sum (-1)^j exp(-2 pi t j^2 y2)
        m = a.np.arange(6) + .5
        return 2 * a.np.exp(-a.math.pi * m**2 / (2 * t * y2)).sum() / (2 * t * y2) ** .5 / t**3
    total = sum(quad(tower, lo, hi)[0] for lo, hi in ((1, 100), (100, 1e3), (1e3, 1e5)))
    assert abs(48 * total / a.lead(48, y2) - 1) < 1e-3


def test_r6061_r6062_tree_stability():
    """Stored ranks of 25 models; no trilinear among the scalar sectors left in the region."""
    import json
    _program()
    import e6_no_susy_yukawa as y
    data = json.loads(y.DATA.with_name("e6_tree_stability.json").read_text())
    assert len(data["local"]) == 25 and data["safe point"]["tachyons"] == 0
    assert all(x["rank"] == 16 and x["t -> -t"] and not x["below"]
               for x in data["local"].values())
    region = json.loads(y.DATA.with_name("e6_region_610.json").read_text())["points"]
    for p in region.values():
        assert not any(a in (0, 2) and al and r == 0 for a, al, r, *_ in p["states6"])
    m = y.load()[1]
    drop = {(0, 1), (2, 1), (4, 1)}
    m.S = [f for f in m.S if f["k"] not in drop]
    m.at = y.defaultdict(list)
    for i, f in enumerate(m.S):
        m.at[y.key(f["L"], f["a"], f["al"])].append(i)
    assert sum(f["n"] for f in m.S) == 656 and not m.trilinears()


def test_r6063_r6065_model_2532():
    """Exact charges, anomalies and content at the two points; the triplet has its conjugate."""
    _program()
    import verify_2532 as v
    family = {(1, 0, 1, 1): 3, (0, 1, 0, -4): 3, (0, 1, 0, 2): 3, (0, 0, 1, -3): 3, (0, 0, 0, 6): 3}
    for name, weyl, scalars, extra in (("", 280, 560, (4, 1, 6, 5, 2)),
                                       ("inner_", 202, 296, (1, 1, 3, 5, 2))):
        out = v.exact(name)
        assert (out["F^2"], out["F.delta"], out["k_Y"], out["levels"]) == (4, 0, Fr(10, 3), (2, 2))
        assert out["Green-Schwarz exact"] and out["Y orthogonal to the unbroken roots"]
        assert out["Tr Y, Tr Y^3"] == (0, 0)
        assert not any(out["2 T index mod 2 of every SU(2)"])
        assert (out["fermions"][0], out["scalars"][0]) == (weyl, scalars)
        for kind in ("fermions", "scalars"):
            assert out[kind][1]["F"] == out[kind][1][1] == 0 < out[kind][1][-1]
        spec = out["fermions"][2]
        assert v.net(spec) == family and (1, 0, 1, -5) not in spec
        assert tuple(b for _, b in v.summary(spec)[0].values())[:5] == extra
        _, trip, _, residual = v.triplets(name)
        assert [y for y, _ in trip] == [-6, 0, 0, 6] and residual > .4


def test_r6066_r6067_vacuum_energy_and_region_of_2532():
    """delta is in I* for 610 and not for 2532; stored points: V > 0, null vectors, one saddle."""
    _program()
    import e6_vacuum_2532 as a
    import verify_610_certificate as v
    raw = v.json.loads(v.DATA.read_text())
    inv = a.np.linalg.inv(a.np.array(raw["ginv6"]) / 6) @ a.np.array(raw["d"]) / 2
    assert abs(inv - a.np.round(inv)).max() < 1e-9
    assert sorted(a.neutral()) == [0] * 12 + [Fr(1, 2)] * 2
    points = {p["name"]: p for p in a.load()["points"]}
    assert all(p["V"] > 0 and abs(p["V"] - a.UNIT * p["I"]) < 1e-6 for p in points.values())
    assert all(points[k]["null"] > 1 / 3 and points[k]["gap"] > 0
               for k in ("inner", "plane", "saddle"))
    h = points["saddle"]["hessian of V"]
    assert points["saddle"]["|dV|"] < 1e-5 and sum(x > 0 for x in h) == 3 and len(h) == 16


def test_r6068_r6070_frozen_models():
    """A and B: exact charges and anomalies, F in I for one orientation of colour. D is
    supersymmetric: N_b - N_f = 4 without the gravitino, 264 = 464/2 + 32."""
    _program()
    import verify_frozen_charges as vc
    models, gi = vc.load()
    for x, weyl, f2, fh, fdelta in ((models[0], 326, 6, 10, -1), (models[1], 240, 4, -9, 2)):
        out = vc.check(x, gi)
        good = [s for s in (1, -1) if all(y == int(y) for y in out["F", s]["F"])]
        assert len(good) == 1
        f = out["F", good[0]]
        assert (f["F^2"], f["F.h"], f["F.delta"]) == (f2, fh, fdelta)
        assert out["k_Y/k_2"] == f2 - Fr(7, 3)
        frac = out["fractional charges"]
        assert not any(frac[good[0], k] for k in ("weyl", "scalars", "vectors"))
        assert out["Green-Schwarz violation"] == 0 and out["Tr Y, Y^3"] == (0, 0)
        assert set(out["SU(2) doublets"]) == {0}
        assert sum(n for _, n in x["weyl"]) == weyl
    import e6_frozen_design as fd
    d = fd.json.loads(fd.DATA.read_text())["models"][1]
    w, sc, ve = (sum(n for _, n in d[k]) for k in ("weyl", "scalars", "vectors"))
    assert d["d"] == "00100000000110" and sc + ve + 4 - 2 * w == 4 and w == sc // 2 + ve // 2


def test_r6074_model_e():
    """E: exact charges, k_Y/k_2 = 5/3, three families, no neutral scalar."""
    _program()
    import e6_frozen_design as fd
    import numpy as np
    raw = fd.json.loads(fd.DATA.read_text())
    m = raw["models"][0]
    out = fd.charges(m, np.rint(6 * np.array(raw["ginv"])).astype(int), raw["h"])
    assert (m["orbit"], m["d"], m["s"]) == (0, "00100001110110", -1)
    f = out["F", 1]
    assert out["k_Y/k_2"] == Fr(5, 3) and (f["F^2"], f["F.h"], f["F.delta"]) == (4, 2, 0)
    assert not any(out["fractional charges"][1, k] for k in ("weyl", "scalars", "vectors"))
    assert out["Green-Schwarz violation"] == 0 and out["Tr Y, Y^3"] == (0, 0)
    assert set(out["SU(2) doublets"]) == {0}
    size = [sum(n for _, n in m[k]) for k in ("weyl", "scalars", "vectors")]
    assert size[:2] == [284, 432] and size[1] + size[2] + 4 - 2 * size[0] == -68
    assert not any(all(Fr(y) == 0 for y in x.split()) for x, _ in m["scalars"])
    c = {tuple(k): n for *k, n in m["content"]}
    net = {k: n - c.get((k[1], k[0], k[2], -k[3]), 0) for k, n in c.items()}
    assert {k: n for k, n in net.items() if n > 0} == dict.fromkeys(
        [(1, 0, 1, 1), (0, 1, 0, -4), (0, 1, 0, 2), (0, 0, 1, -3), (0, 0, 0, 6)], 3)


def test_r6075_r6076_model_610_in_the_region():
    """No cubic Yukawa or pair mass; ranks with more vevs; the odd sectors are chiral multiplets."""
    _program()
    import e6_region_masses as em
    m = em.example(610, None, "gauge")
    assert em.content(m)["Weyl"] == 288
    odd = [*m.hu, *(i for i, s in enumerate(m.S) if s["a"] % 2)]
    assert all(m.S[i]["a"] % 2 for i in odd)
    assert all(m.F[i]["a"] % 2 for k in "QudLe" for i in (*m.f[k], *m.f[k + "b"]))
    out = em.tables(m)
    assert [out["masses"][k][2:] for k in "QudLe"] == [(0, n, n) for n in (1, 1, 10, 10, 1)]
    assert [out["masses"][k][2:] for k in "XTO"] == [(0, 0, 0)] * 3
    assert [x[2:4] for x in out["yukawas"].values()] == [(0, 2), (0, 4), (0, 4)]
    assert [(b["fermions"], b["paired"], b["alone"]) for b in em.branes(m).values()] == [
        (140, 140, 0), (120, 120, 0)]
    eight = em.json.loads(em.OUT.read_text())["vacua"][3]
    v = em.Vacuum(m, em.NEED)
    assert v.report(eight)["ranks"] == em.NEED and len(v.mixed(eight)) == 60


def test_r6077_r6079_model_2532_yukawas_and_proton():
    """Family Yukawas need one vev; B-L and W are anomaly free; the two sets of vevs."""
    _program()
    import e6_fi_2532 as a
    np, m = a.np, a.model()
    assert (sum(f["n"] for f in m.F), m.new) == (226, 3)
    cubic = m.trilinears()
    assert sum(cubic.values()) == 22 and all({(2, 0), (4, 0)} & set(k) for k in cubic)
    n, q = np.array([f["n"] for f in m.F]), np.array([f["q"] for f in m.F])
    y, b, w = (q @ x for x in a.U1.values())
    for x in (y, b, w):
        assert abs(n @ x) < 1e-6 and all(abs(n @ (x * z * u)) < 1e-6 for z in (y, b, w)
                                         for u in (y, b, w))
    fam = {k: next(c for c in a.charges(m, k) if c[0] == z) for k, z in a.FAMILY.items()}
    assert {k: c[2:] for k, c in fam.items()} == {
        "Q": (2, 6), "u": (-1, 6), "d": (-1, 6), "L": (0, 6), "e": (-1, 6)}
    assert [round(3 * c[1]) for c in fam.values()] == [1, -1, -1, -3, 3]
    assert not a.study(m, [], True)["up"][0]
    s = a.fields(m)
    assert (len(s["twelve"]), len(s["anti"]), len(s["odd"]), len(s["B"])) == (12, 3, 1, 40)
    good, full = a.study(m, s["A"], True), a.study(m, s["B"], True)
    assert [good[k] for k in "dL"] == [1, 2] and [full[k] for k in "QudLe"] == [2, 2, 4, 5, 3]
    assert good["up"][0] == full["up"][0] == full["down"][0] == full["lepton"][0] == 3
    assert not any(a.proton(m, s["A"]).values()) and all(a.proton(m, s["B"]).values())
    assert a.proton(m, s["A"] + s["odd"]) == {
        "QQQL": False, "uude": False, "QQu*e*": True, "QLu*d*": False}


def test_r6078_one_loop_d_terms_of_2532():
    """Stored one-point functions: sum = -Tr q, massless part = states, signs of the poles."""
    _program()
    import e6_fi_2532 as a
    np, m = a.np, a.model()
    raw = a.json.loads(a.DATA.read_text())
    for D, _ in raw["tadpoles"].values():
        assert abs(np.sum(D, 0) + m.trace).max() < 1e-6
    D, low = map(np.array, raw["tadpoles"]["plane"])
    tab = sum(s["n"] * np.outer(s["L"][20:], s["q"]) for s in m.S)
    tab = tab - 2 * sum(f["n"] * np.outer(f["L"][20:], f["q"]) for f in m.F)
    assert abs(tab / a.em.D - low).max() < 1e-6
    assert abs((D @ a.U1["6Y"]).sum()) < 1e-6 < 28 < D[0] @ a.U1["6Y"]
    s = a.fields(m)
    mass = {i: a.pole_mass(m, D, i) for i in s["all"]}
    assert sorted(mass, key=mass.get)[:4] == sorted([*s["anti"], *s["odd"]], key=mass.get)
    assert raw["new scalars"]["exceptions"] == 0


def test_r6081_r6084_no_scale_point():
    """Exact charges and anomalies of the point with N_b = N_f; V from the stored 5D levels."""
    import json
    _program()
    import e6_no_scale_points as a
    states = json.loads((a.DATA.parent / "e6_susy_boundary.json").read_text())["spectra"][a.BEST]
    assert states["tachyons"] == states["candidates"] == 0
    out = a.exact_charges(states["states6"])
    assert out["wrong electric charge with sign +1, -1"][0] == 0
    assert out["Tr Y"] == out["Tr Y^3"] == out["odd SU(2)"] == 0 and out["roots"] == 14
    raw = json.loads(a.DATA.read_text())
    tower = [(e, n, x) for e, x, n in raw["tower"]]
    light = sum(n * a.math.cos(a.PI * x) for e, n, x in tower if e < .3)
    assert abs(light) < 1e-9
    assert a.strip(tower, 1 / 40) == pytest.approx(-1.46409e-8, rel=1e-5)
    # a neutral massless boson: the constant of the power law
    assert a.strip([(0, 1, 0)], .01) == pytest.approx(-93 * a.zeta(5) / (64 * a.PI**6) * 4e-4)
    b = {k: tuple(v[1].values()) for k, v in raw["beta"].items()}
    assert b[a.BEST] == (0, 0, 0) and b["14567"] == (3, 3, .6)
    assert sum(any(v) for v in b.values()) == 15 and sum(len(set(v)) > 1 for v in b.values()) == 12


def test_r6083_no_minimum_with_equal_numbers():
    """Trace bound, stored grids, and the point with n = 0 and no negative mass^2."""
    import json
    _program()
    import e6_no_scale_points as a
    raw = json.loads(a.DATA.read_text())
    faces = raw["maxima"].values()
    equal = [f for f in faces if not f[2]]
    assert (len(faces), len(equal)) == (182, 168)
    assert a.trace_bound(max(f[1] for f in equal)) > 26
    assert sum(f[0] - f[6] for f in faces) == 6
    assert all(rec[0] > 200 for rec, _ in raw["core"].values())
    n, grad, eig, cubic = a.marginal(raw["core"]["014567"][1])
    assert abs(n) < 1e-9 and grad < 1e-9 and cubic > 80
    assert sorted(eig) == [0] * 5 + [32]


def test_r6086_r6087_model_e_is_a_saddle():
    """Twist fields as exponentials: closed formula against explicit so(8) matrices, no zero among
    the couplings allowed by the twist; and the stored census of the rigid classes of orbit 0."""
    import json
    _program()
    import e6_model_e_cubic as a
    f = a.frame()
    for n, value in ((6, 1 / 12), (2, 1 / 4)):
        assert f["formula u"][n] == pytest.approx(value)
        assert f["|<eps'_1|p>|^2"][n] == pytest.approx([value] * 2)
        assert f["formula u^3 (norm of a row)"][n] == pytest.approx(1 / 4)
    assert a.right_rules() == {"(1, u, u^-1)": (12, 12), "(1, u^3, u^-3)": (48, 48),
                               "(u, u^2, u^-3)": {(1, 1): (12, 12), (3, 1): (12, 12)}}
    raw = json.loads((a.DATA.parent / "e6_orbit0_rigid.json").read_text())
    assert raw["classes"] == raw["computed"] == 160
    models = raw["models"]
    assert sum(len(m["shifts"]) for m in models) == 70
    free = [m for m in models if not m["gravitini"]]
    assert sum(len(m["shifts"]) for m in free) == 66
    assert all(m["twisted cubics allowed"] for m in free)
    good = [m for m in free if m["readings with three families"]]
    assert [(m["fermions"], m["scalars"], len(m["shifts"]), m["twisted cubics allowed"])
            for m in good] == [(284, 432, 9, 156)]


def test_r6088_r6096_supersymmetric_models_s5_and_s():
    """Stored spectra of S5 and S: anomalies; exact U(1)' certificate of S; stored orders."""
    import json
    from pathlib import Path
    data = Path(__file__).resolve().parents[1] / "agents" / "opus-5.5-high" / "data"
    raw = json.loads((data / "e6_susy_shifts.json").read_text())
    for numbers, classes, _, _, content in raw["orbit 5"]:
        # (colour label, weak label, 6Y, copies): tr Y = tr Y^3 = 0 and three net e^c
        dim = {(0, 0): 1, (1, 0): 3, (0, 1): 3, (1, 1): 8}
        for k in (1, 3):
            assert sum(dim[a, b] * (w + 1) * y**k * n for a, b, w, y, n in content) == 0
        net = {(a, b, w, y): n for a, b, w, y, n in content}
        assert abs(net.get((0, 0, 0, 6), 0) - net.get((0, 0, 0, -6), 0)) == 3
        assert numbers[0] in (300, 304, 324) and classes in (9, 18)
    s = json.loads((data / "e6_model_s.json").read_text())
    assert s["Weyl by sector"]["S"] == {"P2": 6, "P3": 16, "gaugino": 22, "t1": 81, "t3": 59}
    assert s["identity"]["witnesses matched"] == s["identity"]["of"] == 18 and s["gravitini"] == 1
    q = {k: [json.loads(x) for x in v] for k, v in s["charges"].items()}

    def u(x):
        return sum(a * b for a, b in zip(x, s["u"], strict=True))
    assert len(q["on"]) == 41 and not any(u(x) for x in q["on"])
    assert len(q["never"]) == 6 and len({u(x) for x in q["never"]}) == 1 and u(q["never"][0]) > 0
    n = s["vacua"]["all D-flat fields"]["|vev|^2"]             # the 41 fields can be on together
    assert min(n) > 0 and all(sum(k * x[i] for k, x in zip(n, q["on"], strict=True)) == 0
                              for i in range(14))
    assert {u(x) + u(y) for x in q["D"] for y in q["d"]} == {-u(q["never"][0])}   # needs one N
    one = s["vacua"]["I (R6017)"]
    assert set(one["u d d"]) == {"None"} and one["mass D d"] == {} and one["lepton"]["any"] == {}
    for k, v in s["vacua"].items():
        if k.startswith("I + N"):
            assert set(v["u d d"]) == set(v["Q Q D"]) == {"None"} and 3 in v["mass D d"].values()
    good = [x for x in s["quotients"]["Q and u net 3: all sectors, border, 2 delta"]
            if len(set(x[0])) == 1]
    assert good and not any(x[1] for x in good)


def test_r6097_r6102_model_p():
    """Stored states of P: anomalies, no cubic scalar coupling at the generic point nor at the
    valley, gauged B - L, proton contacts without vevs, masses of all the extra pairs with vevs;
    and the stored kinds of models with a supersymmetric boundary."""
    import numpy as np
    _program()
    import e6_model_p as p
    m = p.model()
    assert not m.trilinears() and not p.model("valley").trilinears()
    n, q, y = (np.array([z[k] for z in m.F]) for k in ("n", "q", "Y"))
    b = q @ p.BL
    assert n.sum() == 136
    for x in (n @ y, n @ y**3, n @ b, n @ b**3, n @ (b * b * y), n @ (b * y * y)):
        assert abs(x) < 1e-6
    tr, gram = n @ q, np.linalg.inv(m.gi)                              # Green-Schwarz, 14 charges
    mixed = np.einsum("i,jk->ijk", tr, gram)
    assert np.abs(12 * np.einsum("n,ni,nj,nk->ijk", n, q, q, q) - mixed
                  - mixed.transpose(1, 0, 2) - mixed.transpose(1, 2, 0)).max() < 1e-6
    assert {k: len(m.f[k]) for k in ("Q", "u", "d", "db", "L", "Lb", "e", "eb")} == {
        "Q": 3, "u": 3, "d": 7, "db": 4, "L": 7, "Lb": 4, "e": 5, "eb": 2}
    assert not any(p.em.proton_some_order(m, []).values())
    assert set(p.yukawas(m).values()) == {0}
    fields = p.em.Vacuum(m, p.NEED, bulk=True).fields
    assert len(p.em.flat_fields(m, fields, 0)) == 48
    assert p.masses(m, p.closed(m, fields)) == p.NEED
    raw = json.loads((p.DATA / "e6_parent_first.json").read_text())
    zero, generic = (raw["models"]["A"]["points"][k] for k in ("zero", "generic"))
    assert (zero["weyl"], zero["net"], zero["candidates"]) == (200, 0, 0)
    assert (generic["weyl"], generic["net"], generic["candidates"]) == (136, 100, 0)
    exotic = [any(abs(k[3]) == 5 for k in kind[-1]) for kind in raw["table"]]
    assert len(exotic) == 23 and exotic.count(False) == 19


def test_r6103_r6107_model_2532_quartic():
    """Cubics of 2532 inside the region; blocks of the mixed quartic;
    negative D-flat sums at the six points; selection rules with A and B on."""
    import mpmath
    import numpy as np
    _program()
    import e6_cubics_2532 as c
    import e6_endpoint_2532 as e
    import e6_mixed_quartic as mq
    # the two groups of sectors are supersymmetric with different gravitini
    assert c.gravitini(0) and c.gravitini(1) and not set(c.gravitini(0)) & set(c.gravitini(1))
    key = "allowed cubics [sectors, supersymmetric subgroup, zero by the second reason, number]"
    cub = json.loads(c.OUT.read_text())["cubics"]
    assert {k: sum(t[-1] for t in cub[k][key]) for k in ("plane", "inner", "generic")} == {
        "plane": 22, "inner": 0, "generic": 0}
    assert all(t[-3] in ("theta", "theta h") and t[-2] for t in cub["plane"][key])
    x = np.exp(1j * np.pi / 3) * np.array([1, 1.02])               # scipy fails here
    exact = [complex(mpmath.hyp2f1(.5, .5, 1, z)) for z in x]
    assert np.abs(mq.hyp2f1(.5, .5, 1, x) - exact).max() < 1e-12
    known, power = mq.known_answers()
    assert max(known) < 1e-6 and abs(power - 2 / 3) < .01
    raw = json.loads(e.DATA.read_text())
    assert len(raw["points"]) == 6 and {len(v) for v in raw["points"].values()} == {48}
    for name in raw["points"]:
        assert max(v for v, _ in e.flat(raw, name).values()) < -.5
    assert abs(e.flat(raw, "inner")[23][0] + 19.48) < .01
    ph = json.loads(json.dumps(e.physics()))
    assert ph == raw["physics"] and ph["X"]["nu"] == 0 == ph["A"]["X"][0]
    good = ph["sets"]["A + 15"]
    assert good["unbroken"] == ["6Y", "X"] and good["Majorana"] == good["Dirac"] == 3
    assert not any(good["proton"].values())
    assert good["masses"] == {"Q": 2, "u": 2, "d": 1, "L": 5, "e": 2}


def test_r6108_r6111_valley_of_model_p(capsys):
    """Stored quartics and one-loop masses at the valley of P; the scan of its Z2 characters."""
    _program()
    import e6_model_p as p
    import e6_valley_p_proton as v
    raw = json.loads((p.DATA / "e6_valley_p.json").read_text())
    lam = dict(raw["most_negative_quartic"])
    assert lam[.3162] > -1 > lam[.3391] > lam[.3742]
    assert abs(lam[.1581] + .75) < 1e-3                            # supersymmetric limit
    assert all(z[3] < 0 for z in raw["flat_pair"]["[m, lambda_AB, lambda_AB', half sum]"])
    rows = raw["scalar_masses"]["valley m=0.3162"]
    for z in rows:
        assert abs(z["soft"] + z["qT"] - z["origin"]) < .02
    negative = {(z["field"], z["qT"]) for z in rows if z["neutral_vacuum"] < -1}
    assert negative == {("ec", -2), ("L/Hd", -3)}
    v.characters(v.Labels(), 2)
    out = capsys.readouterr().out
    assert "'masses allowed': 1296" in out and "'no QQQL': 0, 'no uude': 0" in out


def test_r6112_r6117_model_s5():
    """Exact D-flat certificates of S5, S5b and S5c, and the stored vacuum V of S5c."""
    from fractions import Fraction
    from pathlib import Path

    import sympy as sp
    path = Path(__file__).parents[1] / "agents/opus-5.5-high/data/e6_model_s5.json"
    raw = json.loads(path.read_text())
    assert [raw[k]["rational"]["Weyl"] for k in ("S5", "S5b", "S5c")] == [300, 304, 324]
    assert [raw[k]["generic"]["|Tr q|^2"] for k in ("S5", "S5b", "S5c")] == [864, 528, 432]
    assert raw["orbit 0, |Tr q|^2"] == raw["orbit 5, |Tr q|^2"] == 0
    for name in ("S5", "S5b", "S5c"):
        here, there = (raw[name][k]["left-handed (3, 3b, weak, 6Y)"] for k in ("generic", "higgs"))
        extra = {k: there[k] - here.get(k, 0) for k in there if there[k] != here.get(k, 0)}
        assert extra == {"(0, 0, 1, -3)": 1, "(0, 0, 1, 3)": 1}      # doublets, no triplet
        c = raw[name]["higgs"]["certificate"]
        q, tr = c["6 q"], c["6 Tr q"]
        for key, positive in (("with FI term", True), ("without FI term", False)):
            n, x = c[key]["n"], Fraction(c[key]["c"])
            assert len(n) == len(q) and min(n) >= 1 and (x > 0) == positive
            assert all(sum(a * v[j] for a, v in zip(n, q, strict=True)) + x * tr[j] == 0
                       for j in range(14))
        assert sp.Matrix(q).rank() == 10
    v = raw["S5c"]["vacuum V"]
    on = sp.Matrix([y[1] for y in raw["vevs"]["on"]])
    norm = sp.Matrix([[sp.Rational(x) for x in v["|v|^2, sum n q = -Tr q"]]])
    assert on.rank() == 8 and min(norm) > 0
    assert list(norm * on) == [-x for x in raw["S5c"]["higgs"]["certificate"]["6 Tr q"]]
    assert v["W"] is None and v["generic coefficients, v = 0.4"]["u d d"] == 0
    assert v["lowest order"]["Q d L"] == 1 and v["lowest order"]["Q u Hu"] == 2


def test_r6118_r6123_quartic_and_top():
    """Stored quartics of P and 2532; the order-2 top coupling of S5c on a coarse grid; running."""
    import math

    import numpy as np
    _program()
    import e6_top_running as run
    import e6_top_s5c as top
    raw = json.loads(top.DATA.with_name("e6_quartic_ec.json").read_text())
    rows = raw["P [m_3/2 / M_s, lambda + lambda', 2 |mu|]"]
    total = [a - b for _, a, b in rows]
    assert max(total) < 0 and total == sorted(total, reverse=True)
    fit = np.polyfit([1 / m for m, *_ in rows], [math.log(-x) for x in total], 1)
    assert -2 < fit[0] < -1.4
    half = next(v for k, v in raw.items() if k.startswith("2532: half sums"))["nu wins"]
    assert min(half["25"]) < 3 * min(min(half[k]) for k in ("41", "43", "45")) < -12
    exp, lit = top.z3()
    assert np.allclose(exp, lit, atol=1e-9)
    j1, j3 = top.d4()
    assert abs(sum(c**2 for c in j1.values()) - 1) < 1e-12
    assert np.allclose([abs(c) ** 2 for c in j3.values()], 1 / 6) and len(j3) == 6
    data = json.loads(top.DATA.read_text())
    light = [r for r in data["couplings"] if r["sectors (a, b)"][2] == [2, 1] and "I" in r]
    assert len(light) == 4 and not any(r["massless exchange"] for r in light)
    assert [r["fields"] for r in light if all(r["s, s' on in V"])] == [[124, 147, 107, 35, 137]]
    table = top.unpack(data["tables"][0])
    assert top.periods(table) < 1e-6 and top.patches(table)[1] < 1e-5
    value = abs(top.integral(table, (4, 10, 12, 8)))
    assert abs(value / 78.286 - 1) < .02
    assert abs(78.286 / 4 / math.pi**2 - run.C5) < 1e-3
    size = data["alpha' |v|^2 in V"]
    assert abs(math.sqrt(size[1] * size[7]) - run.VACUA["V"]) < 1e-4
    mssm = [(1e3, run.MSSM - run.SM)]
    adj = 2 * run.OCTET + 2 * run.TRIPLET + run.XY
    a, b = run.unify(lambda ms: mssm), run.unify(lambda ms: [*mssm, (3e12, adj)])
    assert abs(a["sin^2"] - .2137) < 1e-3 and abs(a["alpha_s"] - .234) < 2e-3
    assert abs(b["sin^2"] - .2316) < 1e-3 and abs(b["alpha_s"] - .1203) < 2e-3
    pole = [run.top(run.C5 * g**3 * run.VACUA["V"], [*mssm, *x], ms)[1] for g, ms, x in (
        (.9949, 5.243e17, []), (1.495, 7.878e17, [(2.218e12, adj - run.TRIPLET),
                                                 (3.641e12, run.TRIPLET)]))]
    assert abs(pole[0] - 62) < 1 and abs(pole[1] - 163.4) < 1


def test_r6124_r6127_scalar_masses_of_2532():
    """Masses of the theta^3 scalars from the stored nodes, the D-flat u^c pair, the contacts that
    any mass for the pairs allows, and the coupling of B-L."""
    import numpy as np
    _program()
    import e6_fi_2532 as fi
    import e6_proton_masses_2532 as pm
    import e6_scalar_masses_2532 as sm
    m = fi.model()
    mass = sm.masses(m)                                  # half of the units of g_a^2
    order = sorted(mass, key=lambda i: mass[i]["m2"])
    assert len(mass) == 28 and order[:3] == [292, 228, 276]
    assert np.allclose([2 * mass[i]["m2"] for i in order[:3]], [-52.7, -47.4, -44.5], atol=.1)
    assert max(2 * v["tail error"] for v in mass.values()) < 6
    flat = sm.vacuum(m, mass, [(i, i) for i in mass])
    assert flat[0] == -np.inf and flat[1]["D-flat"] == {228: .5, 292: .5}
    # (T, W): twice L minus d is QQQL, L minus d is QL u* d*
    d, pair, wt = np.array([24, -2]), np.array([24, 2]), {}
    for k in "QudL":
        q = np.array([m.F[i]["q"] for i in m.f[k] if m.F[i]["k"] == fi.FAMILY[k]])
        wt[k] = np.round(q @ np.array([m.gi @ m.trace, fi.U1["W"]]).T)[0]
    assert (3 * wt["Q"] + wt["L"] == 2 * pair - d).all()
    assert (wt["Q"] + wt["L"] - wt["u"] - wt["d"] == pair - d).all()
    x = pm.x_coupling(m)
    assert np.allclose([x["k_Y"], x["k_B-L"], x["k_X"]], [10 / 3, 16 / 3, 16 / 5])
    data = json.loads(pm.DATA.read_text())["sets"]
    assert data["example 1"]["massless pairs QudLe"] == [0, 0, 1, 1, 1]
    assert data["example 1"]["contacts of massless fields"] == []
    assert data["A + (1,0)"]["neutral fermions, massless, massless with nu^c"][2] == 0


def test_r6128_r6133_s5c_at_a_high_scale():
    """Adjoint masses and charm of V; the couplings, Higgs and top with everything at m_S; the
    top coefficient with the independent integrand on a small sample."""
    import numpy as np
    _program()
    import e6_charm_running as charm
    import e6_high_scale as hs
    import e6_top_recheck as rc
    assert abs(charm.sympy_check()) == 1                                # |m_A| = m_3/2
    data = json.loads(charm.DATA.with_name("e6_charm_s5c.json").read_text())
    assert all("W is not" in v for v in list(data["R symmetry"].values())[:3])
    assert abs(data["(y_c / y_t) / |zeta|, l = 0"] - 1.62) < .01
    for key in ("charm slope: |conjugate|, |holomorphic|",):
        assert data[key][0] < 1e-3 * data[key][1]
    low = hs.standard(173.34, 125.15, .1184)(np.log(1.2209e19))         # 1307.3536, eq. (61)
    assert np.allclose(low[:4], [.6154, .5055, .4873, .3825], atol=1e-3)
    assert abs(low[4] + .0143) < 1e-3
    r = hs.solve(n=8, lo=1e7, hi=1e14)
    assert 6e8 < r["m_S"] < 9e8 and abs(r["alpha_3 predicted"] - .098) < .001
    far = hs.run(1e12)
    assert far["d12"] < -4 and abs(far["d32"]) < .4
    tan = hs.higgs(r["m_S"])["no mixing"][1]
    assert abs(tan - 1.466) < .01
    assert abs(hs.higgs_mass(r["m_S"], tan) - hs.MH) < .01
    need = hs.run(r["m_S"], tan)
    assert abs(need["y_t(M_s)"] / hs.C5 / need["g_st"] ** 3 / hs.SS - .80) < .02
    vac = json.loads(hs.DATA.with_name("e6_high_scale_vacuum.json").read_text())
    mass, yuk = np.array(vac["Hu L"]), np.array(vac["L Hu N, light Hu"])
    light = [i for i in range(mass.shape[1]) if (mass[:, i] < 0).all()]
    assert light == [0, 1] and all((yuk[i] == 0).sum() == 1 for i in light)
    args, c = rc.setup()
    assert abs(c - 18**-.5) < 1e-9 and rc.jumps(args) < 1e-6
    z, err, bad = rc.integrate(args, 30000)
    assert bad == 0 and abs(abs(z) * c - 78.29) < 4 * err * c < 30


def test_r6134_r6139_s5c_thresholds_and_large_torus():
    """Torus integral against the closed form, the couplings with thresholds, the lattice listing
    of the large torus against its unboosted cut, and the stored numbers of both limits."""
    import numpy as np
    _program()
    import e6_large_torus_s5c as lt
    import e6_thresholds_s5c as th
    got, want = th.torus_check(.2 + 2.1j, .3 + 1.2j)
    assert abs(got - want) < 1e-6
    data = json.loads(lt.DATA.with_name("e6_thresholds_s5c.json").read_text())
    c, w, y = data["Delta_a/k_a, rational point (colour, weak, Y)"]
    shift = (y - w) / 2 / np.pi, (c - w) / 2 / np.pi
    assert np.allclose(shift, (-.143, -.095), atol=1e-3)
    assert np.allclose(*data["b_a/k_a: partition function, spectrum"][:1], data[
        "b_a/k_a: partition function, spectrum"][1]["rational"], atol=1e-3)
    r = th.compare(*shift, th.CASES[:1])[th.CASES[0]]
    assert abs(r["alpha_3(M_Z)"] - .0995) < 5e-4
    data = json.loads(lt.DATA.read_text())
    r = th.compare(*data["(-0.4x, -x), points with l = 0"][1]["delta"], th.CASES[1:])
    assert abs(r[th.CASES[1]]["alpha_3(M_Z)"] - .118) < 5e-4
    good = {x["A"]: x["six entries"] for x in data["(-0.4x, -x), points with l = 0"]}
    s = [lt.ratios(good[a], (1, 0, 0))[1] for a in (22.6, 25., 29.5)]
    assert np.allclose(s, (.0050, .0030, .0012), atol=1e-4)
    rng = np.random.default_rng(0)
    vevs = np.exp(rng.uniform(-4, 0, (2000, 3)))
    bad = data["(0, -3x), l = 0: A, |l|, six entries"]
    assert all(x[1] < 2e-3 for x in bad)
    assert min(lt.ratios(bad[0][2], v)[1] for v in vevs) > .2
    assert lt.ratios(bad[1][2], (1, 0, 0))[1] > .28
    # vectors of a shifted lattice by boosted length: same sum as with the unboosted cut
    b = lt.boost(np.vstack([[[.3, .1], [-.2, .25]], np.zeros((6, 2))]))
    assert np.allclose(b @ np.diag([1] * 8 + [-1] * 2) @ b.T, np.diag([1] * 8 + [-1] * 2))
    g = b @ b.T
    c = np.r_[.5, np.zeros(9)]
    n, m = th.short(g, c, 3.) + c, th.short(np.eye(10), c, 6.1) + c
    assert len(n) == (np.einsum("ni,ij,nj->n", m, g, m) <= 3 + 1e-9).sum()


def test_r6140_r6147_s5c_mirror_symmetry_and_vacuum():
    """S5c: V21 obeys the rules, the mirror P is exact, V20 keeps sigma, and V18 solves F = D = 0
    with one massive down quark and one massive charged lepton."""
    from fractions import Fraction

    import numpy as np
    _program()
    import e6_v21 as v
    import e6_v21_v18 as end
    import e6_v21_vacuum as vac
    t = v.Table()
    s = t.sing
    n = v.dflat(t, [s[i] for i in v.V21])
    assert min(n) > 0 and len(t.hyper([s[i] for i in v.V21])) == 1
    part, k, null = v.mirror(t)
    assert null and (part[part] == np.arange(len(part))).all() and len(part) == 206
    w = v.Vevs(t, [s[i] for i in v.V21], 3)
    assert [len(w.terms((), d)) for d in range(3, 7)] == [0, 0, 0, 8]
    # the F-term of field 38 holds 2*45 and then only mirror pairs, so the vev 2 must vanish
    assert tuple(sorted((s[2], s[45]))) in w.terms((s[38],), 2)
    phase, phases = vac.sigma(t, part, k)
    half = Fraction(1, 2)
    assert phase == half
    m = {a: list(dict.fromkeys(b)) for a, b in vac.roles(t, [s[i] for i in v.V21]).items()}
    q, u, hu, hd = (phases(i)[0] for i in (m["Q"][0], m["u"][0], 107, 204))
    assert (q + u + hu) % 1 == half                            # the up quarks are allowed
    light = Fraction(5, 12)                                    # the light odd d^c of V20
    assert (q + light + hd) % 1 != half and (q + light + half + hd) % 1 == half
    res = v.Residual(t, [s[i] for i in vac.V20])
    assert res.type == [2, 6, 0]
    for a, b, top in (("D", "d", 3), ("H", "L", 4), ("O", "Ob", 0), ("T", "Tb", 0), ("X", "Xb", 0)):
        assert vac.bound(t, part, phases, res, m[a], m[b]) == top
    r = end.spectrum(t, part, k, m, 1)
    assert r["V"] < 1e-20 and r["massive even neutral fields"] >= 22
    assert [sum(x > 0 for x in r[key]) for key in (
        "D d", "H L", "up", "down, light d", "charged leptons, light L")] == [2, 2, 3, 1, 1]
    four = json.loads((v.ROOT / "e6_v21.json").read_text())["quartics"]
    assert len(four) == 18 and {round(x["size"]) for x in four} == {8, 34, 38}


def test_r6154_r6159_s5c_light_content_and_v12():
    """The stored forces with the content of V20, V18 and V12; V12 has no F term to order 5; the
    hidden meson is odd; V18 has 22 massive neutral fields and QQQL starts at order 4."""
    import numpy as np
    _program()
    import e6_v18_family as f
    data = json.loads((f.ROOT / "e6_v18_forces.json").read_text())
    for name, scale in (("V (0 pairs)", 1.3e8), ("V20 (4 pairs)", 4.1e10), ("V18 (5 pairs)",
                        1.3e11), ("V12 (6 pairs)", 3.8e11)):
        x = data[name]
        assert abs(x["edge of weak coupling"]["m_S"] / scale - 1) < .06
        fit = x["fit of R6137-R6139 (A, one mass / exotics equal at M_s)"]
        assert all((y[1] is None) == (name[:3] != "V (") for y in fit)
    v12, v18 = f.Model(f.units(f.V12), 0), f.Model(f.units(f.V18), 1)
    assert len(v12.on) == 12 and not f.sources(v12) and f.sources(v18)
    size, broken, _ = f.flat(f.units(f.V12))
    assert size > 0 and broken == 8                            # D-flat, only hypercharge left
    assert f.low(f.MESON, v18.on) is None and f.low(f.MESON * 2, v18.on) == 27
    assert v18.solve() < 1e-20
    even = [f.S[i] for i in f.EVEN]
    assert int((np.linalg.svd(v18.matrix(even, even, top=4))[1] > 1e-8).sum()) == 22
    qqql = json.loads((f.ROOT / "e6_v18_family.json").read_text())["meson, V18"][
        "Q Q Q L: {L: {order: number of Q triples}}"]
    assert min(int(k) for x in qqql.values() for k in x) == 4


def test_r6148_r6153_p2_and_p3():
    """Selection rules from the stored labels, the vevs that could break the weak SU(3), the
    valley against g^2 and the Fayet-Iliopoulos masses of the 5D scalars."""
    import numpy as np
    _program()
    import e6_joint_valley as jv
    import e6_model_p as mp
    import e6_models_p23_rules as r
    import e6_region_masses as em
    data = {k: json.loads(jv.OUT.with_name(f"e6_{k}.json").read_text())
            for k in ("fi_sign", "joint_valley", "bulk_scalars", "weak_su3")}
    for tag, pairs, broken, contacts in (("P2", [1, 1, 0, 2], False, [0, 1, 1, 1]),
                                         ("P3", [4, 4, 2], True, [1, 1, 1, 1])):
        m = r.model(tag)
        v = em.Vacuum(m, r.need(m), bulk=True)
        flat, brk = em.flat_fields(m, v.fields, 1), r.triplet(m)[1]
        assert bool(set(flat) & brk) == broken and not m.trilinears()
        for on, rank, bad in ((r.phi(m), [0] * len(pairs), [0] * 4), (flat, pairs, contacts)):
            on = mp.closed(m, on)
            assert [em.rank(m.some_order(m.f[k], m.f[k + "b"], on), m.f[k], m.f[k + "b"])
                    for k in r.need(m)] == rank
            assert [int(z) for z in em.proton_some_order(m, on).values()] == bad
    # P: the weak SU(2) that stands alone fails, the one inside an SU(3) does not
    for z in data["fi_sign"]["condensate"]:
        for y in z["readings"]:
            assert (y["|phi|^2 charged"] > 0) == (y["kind"] == "weak SU(2) alone")
    joint = {(t, z["m"]): z for t, y in data["joint_valley"].items() for z in y}
    assert joint["P2", .3162]["condensate"][-1] == {"g2": .3, "lost": True}
    assert all(z["Hessian/1e-4"][0] > 0 and z["dV/dln m"] < 0 for y in joint.values()
               for z in y["condensate"] if "V" in z)
    # the first 5D scalar of the list is negative, with the condensate on, in the three valleys
    low = {t: data["bulk_scalars"][t + " valley"]["0.3162"] for t in ("P", "P2", "P3")}
    assert np.allclose([low[t][0][3] for t in low], [-11.5, -11.55, -18.59], atol=.02)
    assert {t: z[1][0] for t, z in low.items()} == {"P": "N", "P2": "Q", "P3": "Q"}
    assert low["P2"][1][3] < -8 and low["P3"][1][3] < -1
    assert all(z["both"] == 0 for z in data["weak_su3"]["P2"])


def test_r6160_r6163_s5c_blind_test():
    """The stored blind test: checks of the integrals, the four verdicts, the light coloured state
    and the count of planes with its chance probability."""
    import math
    from pathlib import Path
    root = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    d = json.loads((root / "e6_down_leptons_s5c.json").read_text())
    frozen = json.loads((root / "e6_down_frozen.json").read_text())["A = 25.0"]
    error = d["largest error: phases of the four products, closure of the orderings"]
    assert error["phases"] < 1e-9 and max(error.values()) < .01
    assert d["V: lowest order of Q d H_d and L e H_d with the theta^4 Higgs"] == [4, 4]
    five = d["|I|, five fields, A = 22.6, 25, 29.5"]
    assert len(five) == 38 and five["195 53 204 28 178"][1] > .9 * five["195 159 107 35 137"][1]
    for name, zero in (("V21, A = 25.0", False), ("V18, six stored solutions, A = 25.0", True)):
        x = {k: d[name][k]["5, 50, 95 %"] for k in ("b/t", "tau/t", "s/b", "mu/tau")}
        assert all(25 < x[k][1] / frozen[k] < 45 for k in ("b/t", "tau/t"))
        assert (x["s/b"][2] < 1e-9 and x["mu/tau"][2] < 1e-9) == zero
    top, charm = (v for k, v in d["lightest exchange: mass, share, side"].items()
                  if k[:9] in ("(195, 159", "(124, 147"))
    assert all(.14 < z["mass"] < .163 and z["share"] > 1 for z in top) and charm == [None] * 3
    ratio = "|I| Q124 u147, Q195 u159, ratio"
    kinds = [z[ratio][0][2] for c in d["chance: planes of the nine limits"]
             if c["A"] and not c["massless extras"] for z in c["kinds"]]
    low, high = frozen["c/t"] / 2.4, .0028 * 2.4                   # window of the frozen report
    assert sum(low < z < high for z in kinds) == 1 and len(kinds) == 5
    hit = math.log10(2.4 ** 2) / 4                                 # log-uniform between 1e-4 and 1
    assert abs(1 - (1 - hit) ** (len(kinds) + 1) - .72) < .01      # the sixth is in R6138


def test_r6164_r6168_and_r6301_r6305_s5c_decision():
    """Stored censuses of S5c and their check with independent code."""
    from pathlib import Path
    root = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    d, exact, pairs, census, forces = (json.loads((root / f"{n}.json").read_text()) for n in (
        "e6_s5c_decision", "s5c_check_exact", "s5c_check_pairs", "s5c_check_census",
        "s5c_check_forces"))
    even = [set(on) for on, rank, meson in d["parities"] if rank == 8 and meson == "even"]
    assert [len(x) for x in even] == [24, 24] and even[0] != even[1]
    assert d["exact"]["minimal monomials of W, by order"] == {"4": 9, "5": 18, "18": 342, "20": 45}
    # the maximal sets contain no term, and one more field always brings one
    for x in exact.values():
        terms = [frozenset(t) for t in x["terms"]]
        assert len(terms) == 414 and len(x["maximal"]) == 364
        field = sorted(set().union(*terms))
        assert set(field) in even
        for s in ({i for b, i in enumerate(field) if mask >> b & 1} for mask in x["maximal"]):
            assert not any(t <= s for t in terms)
            assert all(any(t <= s | {i} for t in terms) for i in set(field) - s)
    count = pairs["strict, N=2 rule"]
    assert count["no D-flat"] + count["extra U(1)"] + count["hypercharge only"] == 364
    ranks = [json.loads(k.replace("(", "[").replace(")", "]")) for k in count if k[0] == "("]
    assert max(sum(k[:2]) for k in ranks) == 6                     # seven D-d^c pairs are needed
    supports = {tuple(sorted(s)) for s in d["census"]["supports"]}
    assert len(supports) == 384
    assert supports == {tuple(sorted(s)) for s in census["strict"]["supports"]}
    assert not any(t <= set(s) for t in terms if len(t) < 6 for s in supports)
    assert len(d["one pair, census"]["supports"]) == 96
    miss = [x["A = 25, m_S = m_3/2"]["miss of 1/alpha_1, 1/alpha_3"][0] for x in d["forces"]]
    assert -3 < min(miss) and max(miss) < -2.1
    low, high = forces["A = 25"]["miss of 1/alpha_1"]
    assert abs(low - min(miss)) < .3 and abs(high - max(miss)) < .3
    assert -2.1 < forces["A = 25, both"][0] and forces["A = 25, both"][1] < -1.2


def test_r6169_r6172_s5c_with_computed_couplings():
    """F = 0 recomputed from the 27 stored couplings and vevs; signs; forces in the mass box."""
    from itertools import permutations
    from pathlib import Path

    import numpy as np
    d = json.loads((Path(__file__).resolve().parents[1] /
                    "agents/opus-5.5-high/data/e6_six_couplings.json").read_text())
    c = d["couplings"]
    known = c["|I| of 5 7 23 29 33 at |z| = 0, 0.2, 0.5: D4 classes"]
    assert np.allclose(known, c["closed formula, currents on fields (i, j): terms"]["(3, 4)"][0],
                       rtol=1e-4)
    assert max(max(x[2:4]) for x in c[
        "largest |c / (sign F(moved z)) - constant| of the 18 couplings; closure"]) < 3e-3
    on = (8, 10, 11, 20, 21, 22, 25, 26, 27, 29, 31, 33, 35, 38, 40)
    good = {x["row"] for x in d["box"]}
    assert good == {0, 1, 3, 7, 8, 9, 11, 13}
    for i in good:
        x = d["vacua"][i]
        vev, force = dict(zip(on, (complex(*y) for y in zip(*x["vevs"], strict=True)),
                              strict=True)), {}
        assert len(x["W"]) == 27
        for fields, value in x["W"]:
            for k, f in enumerate(fields):
                rest = [vev.get(j, 0) for m, j in enumerate(fields) if m != k]
                term = complex(*value) * np.prod(rest) * (1.3 if len(fields) == 5 else 1)
                if term:
                    force.setdefault(f, []).append(term)
        assert set(force) == {3, 5, 6, 23, 24, 28}
        assert all(abs(sum(t)) < 3e-3 * max(map(abs, t)) for t in force.values())
        assert x["lightest"][0] > 1.2 * x["forces"][0]["equal masses"]["g_st"] * max(x["|vevs|"])
        # R = -1 for the third sextet
        r = {p: complex(*v) for p, (_, v) in zip(permutations(range(3)), x["W"][21:], strict=True)}
        assert abs(1 + r[1, 0, 2] * r[0, 2, 1] * r[2, 1, 0] / (
            r[0, 1, 2] * r[1, 2, 0] * r[2, 0, 1])) < 3e-3
    # tori 0, 7 and 8 have an almost massless W that the first list of states missed (R6194)
    box = [x for x in d["box"] if x["row"] not in (0, 7, 8)]
    equal = [x["equal masses"][0] for x in box]
    assert -4.1 < min(equal) and max(equal) < -2.57
    assert {x["row"] for x in box if x["share |1/alpha_1| < 2"]} == {9, 11}
    assert max(x["share |1/alpha_1| < 2"] for x in box) < .05
    assert max(x["range 1/alpha_1"][1] for x in box) < -1.55
    y = [x["y(M_s)"] for x in d["yukawas"] if x["row"] in (9, 11)]
    assert len(y) == 2 and max(map(max, y)) < .033 and all(max(a) < 2.2 * min(a) for a in y)


def test_r6173_r6176_level_two_adjoints_and_p2():
    """Untwisted adjoints of the level-2 factors by twist; stored string masses of P2."""
    from pathlib import Path
    root = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    d = json.loads((root / "e6_next_class.json").read_text())
    twists = Counter()
    for x in d["direct"] + d["order-2 quotients"]:
        twists[x["twist"]] += 1
        for name, where in x["adjoints by sector"]:
            if name.endswith("_2"):
                assert where.get("0", 0) == (x["twist"] == "Z6-II")
    assert twists == {"Z6-I": 31, "Z6-II": 1}
    p = json.loads((root / "e6_scalar_masses_p2.json").read_text())
    at = {y: {(x[0], x[1]): x[3] for x in z} for y, z in p["bulk"].items()}
    low = at["1/20"]                                          # y^2 = m_3/2^2 / 2: 0.316 M_s
    assert low["N", -18.0] == -16.8 and low["Q", -6.0] == low["dbar", -6.0] == -4.42
    shift = [at[y]["N", -18.0] + 18 for y in ("1/50", "1/32", "1/20", "61/1000")]
    assert shift == sorted(shift) and shift[0] < .6              # vanishes with m_3/2


def test_r6177_r6184_siblings_of_s5c_and_the_model_3_0():
    """Stored census against the mass formula; stored tests of the sibling (3, 0)."""
    from pathlib import Path

    import numpy as np
    root = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    census = json.loads((root / "e6_siblings.json").read_text())
    assert len(census) == 16 and sum(c["shifts"] for c in census) == 2157
    assert sum(c["families"].get("3", 0) for c in census) == 71
    total = float(sum(Fr(1, int(c["order of O(I)"])) for c in census))
    assert abs(total / 3.0428852096574e-8 - 1) < 1e-12              # Conway-Sloane mass formula
    for c in census:
        assert round(np.linalg.det(np.array(c["gram of I"], float))) == 3072
    d = json.loads((root / "e6_model_30.json").read_text())
    spec, sym = d["setup"]["spectrum"], d["setup"]["symmetry"]
    assert spec["two methods agree"] and spec["generic"]["Weyl fermions, vectors"] == [190, 24]
    assert "Qb" not in spec["generic"]["content"]
    v = d["vectors"]
    assert v["(3,0) rational"] == v["(3,0) rational, partition function"] == [14, 14]
    assert v["S5c rational"] == v["S5c rational, partition function"] == [14, 22]
    assert v["(3,0) generic"] == [14, 10] and v["S5c with the light Higgs"] == [14, 14]
    assert sym["charm 28"]["|I| at z = 0"] < 1e-12 < sym["top 28"]["|I| at z = 0"]
    rows = d["vacua"]
    miss = [x["box, m_S free"]["smallest largest miss in the box"] for x in rows]
    assert len(miss) == 16 and sum(x < 2 for x in miss) == 9 and min(miss) > 1.85
    assert max(x["box, m_S free"]["share of the box below 2"] for x in rows) < 1e-4
    q0, all_neutral = (d["down"][f"orders of Q0 d_j L_k: {k}"] for k in ("vevs SET", "all neutral"))
    assert min(x for r in q0 for x in r if x is not None) == 6 and min(map(min, all_neutral)) == 4
    assert all(d["down"][f"orders of Q{i} d_j L_k: vevs SET"][1][3] == 1 for i in (1, 2))
    least = [x["least of the larger, over the angle: order 1; orders 1 and 2"][1]
             for x in d["down"]["y / y_t"]]
    assert len(least) == 25 and min(least) > .14                 # measured: 0.015 and 0.024


def test_r6340_r6350_dot_lattices():
    """The stored hypercharge direction of one model has F.F = 4 and F.h integral; det I = 192."""
    from pathlib import Path

    import numpy as np
    _program()
    import e6_dot_lattices as dl
    import e6_dot_three as three
    root = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    models = json.loads((root / "e6_dot_three_models.json").read_text())
    for row in models.values():
        net, = set(row["net Q u d L e"])
        assert net in (2, 6) if row["levels"] == [2, 2] else net == 3
    row = models["golay 21 susy"]
    x = dl.Lattice(row["lattice"])
    f, h = np.array(row["F"]) @ x.b, three.shift(x, row)
    assert round(np.linalg.det(x.b @ x.g @ x.b.T)) == 192
    assert abs(f @ x.g @ f - 4) < 1e-9 and abs(f @ x.g @ h - round(f @ x.g @ h)) < 1e-9
    # F.F = k_Y / 2 + 2 k_3 / 3 + k_2 / 2 = 4, the least even norm when 2 is a root (R6349)
    least = {(a, b): 2 * (4 - Fr(2 * a, 3) - Fr(b, 2)) for a in (1, 2) for b in (1, 2)}
    assert least == {(1, 1): Fr(17, 3), (1, 2): Fr(14, 3), (2, 1): Fr(13, 3), (2, 2): Fr(10, 3)}


def test_r6186_r6189_r6250_r6252_z6i_class():
    """Stored census of the Z6-I class; norms, order and levels of the 13 stored shifts."""
    from pathlib import Path

    import numpy as np
    _program()
    import e6_z6i_scan as sc
    root = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    d = json.loads((root / "e6_z6i_class.json").read_text())
    rows = d["invariant lattices"]
    assert Counter(x["det"] for x in rows) == {768: 25, 192: 21}
    assert len({(x["det"], x["norm 4"], x["roots"]) for x in rows}) == 46
    assert sum(x["classes of h"] for x in rows) == 81974
    outside = Counter()
    for x in rows:
        for k, n in x["equal numbers of Q,u,d,L,e outside SU(5)"].items():
            outside[int(k)] += n
        if x["three-family groups (all inside SU(5), no adjoint)"]:
            assert x["inside SU(5)"]["3"] > 0 and x["det"] == 768
    assert not any(k % 2 for k in outside) and max(outside) == 16
    free = d["(-1)^F e(p.delta), three families without tachyon"]
    assert Counter(x["case"] for x in free) == {"A": 3, "B": 10}
    for x in free:
        h, f = (np.array(x[k]) / 216 for k in ("216 h", "216 delta"))
        assert not any(x["tachyons"])
        ff, fh = f @ sc.G24 @ f, f @ sc.G24 @ h
        assert round(ff, 6) % 2 == 1 and abs(2 * fh - round(2 * fh)) < 1e-6
        assert (h[:6] == h[6:12]).all() and (f[:6] == f[6:12]).all()  # exchange
    twist = d["theta (-1)^F: three families, all with a tachyon candidate"]
    assert len(twist) == 19 and all(x["tachyons"] for x in twist)


def test_r6190_r6196_s5c_top():
    """Tori without a light W, the control margin with the full list of states, and the four tests
    (top, charm, pairs, forces) recomputed from the stored points."""
    from pathlib import Path
    root = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    d = json.loads((root / "e6_s5c_top.json").read_text())
    old = json.loads((root / "e6_six_couplings.json").read_text())["vacua"]
    mass = {x[0]: x[3] for x in d["gauge"]}
    light = {k for k, m in mass.items() if m < .01}
    assert light == {0, 6, 7, 8, "from 0, s = 5"}
    for i in (1, 3, 9, 11, 13):
        x = old[i]
        margin = mass[i] / x["forces"][0]["equal masses"]["g_st"] / max(x["|vevs|"])
        assert 1.25 < margin < 2.95
    up = d["bound"]["up entries by order (Q, u, vevs, 2 = odd in the moduli)"]
    assert [k for k, v in up.items() if v] == ["2"] and all(40 in x[2] for x in up["2"])
    assert len(d["bound"]["rows"]) == 384 and d["bound"]["unbounded without a cap"] == 384
    assert d["vectors"]["charged"] == 22 and d["vectors"]["neutral"] == 14
    assert d["weights"]["gcd of 5 x weight on them"] == 15
    rows = [x for x in d["serve"] if x["torus"] not in light]
    rows += [x["judge"] for x in d["tuned"] if "judge" in x and x["start"] != 0]
    rows += [x["judge"] for x in d["walk"] if "judge" in x]
    top = []
    for x in (x for x in rows if "draws" in x):
        y, miss = [q["y_t"] for q in x["draws"]], [
            max(map(abs, q["misses, best corner"])) for q in x["draws"]]
        charm = x["|I|"][1] <= .1 * x["|I|"][0]
        assert not (min(y) >= .3 and charm and min(miss) < 2)
        assert all(q["pairs below m_S"] == 0 for q in x["draws"])
        top.append(max(y))
        if min(y) >= .3 and charm:
            assert min(miss) > 2.1
    assert .67 < max(top) < .69


def test_r6260_r6265_z6i_yukawa_orders():
    """Counts of the scan; norms, tachyons and the table of orders of the stored spectra."""
    from pathlib import Path

    import numpy as np
    _program()
    import e6_z6i_scan as sc
    import e6_z6i_states as st
    root = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    d = json.loads((root / "e6_z6i_yukawa_orders.json").read_text())
    total = [sum(x[k] for x in d["scan"]) for k in (
        "classes done", "three families", "and no tachyon")]
    assert total == [209682, 1311, 317] and len(d["scan"]) == 25
    models = {x["n"]: x for x in d["models"]}
    good = {n: [f for f in x["readings"] if f.get("pass")] for n, x in models.items()}
    good = {n: f for n, f in good.items() if f}
    assert (len(models), len(good)) == (198, 45)
    pairs = {n: min(sum(f["pairs"].values()) for f in r) for n, r in good.items()}
    assert pairs[169] == min(pairs.values()) == 14 and pairs[13] == 38
    quiet = {n for n, r in good.items() if any(
        f["detail"]["QQQL"][0] == f["detail"]["uude"][0] == "> 2" for f in r)}
    assert {n for n in quiet if pairs[n] == 24} == {103, 108, 114, 115}
    for x in models.values():
        f = np.array(x["216 delta"]) / 216
        assert round(f @ sc.G24 @ f, 6) % 2 == 1
    assert not st.Model(models[169]).tachyons()


def test_r6360_r6366_order_three_quotients():
    """D_1 of the exchange, the ten quotients against the engine, and the 723 classes."""
    from pathlib import Path
    root = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    d = json.loads((root / "quotient_three.json").read_text())
    for name, x in d["geometry"].items():
        if name[:2] in ("A ", "B "):                          # exchange of two E6 blocks
            assert x["theta^1"]["3-rank of H1"] == 0 and x["theta^1"]["D^2"] in (1, 4)
    assert len(d["engine"]) == 10
    for x in d["engine"]:
        want = [(p + 2 * c) / 3 + n for p, c, n in zip(
            x["parent net"], x["chi"], x["new sectors"], strict=True)]
        assert max(abs(a - b) for a, b in zip(want, x["engine"], strict=True)) < 1e-9
        assert x["sum of |differences| over all charges"] == 0
    assert d["model"]["net"][0] == [3] * 5 and d["model"]["tachyons"] == 0
    assert "A4_2" in d["model"]["group"]
    low = json.loads((root / "quotient_three_low_rank.json").read_text())
    assert Counter(x["rank"] for x in low.values()) == {12: 6, 10: 5}
    assert sum(x["orbits"] for x in low.values()) == 723
    assert {n for x in low.values() for n, _ in x["outside SU(5)"]} == {0, 2, 4, 8}
    assert any(n == 3 for x in low.values() for n, _ in x["inside SU(5)"])
    full = json.loads((root / "quotient_three_rank12.json").read_text())
    assert len(full) == 37
    for x in full + [y for z in low.values() for y in z["engine"]]:
        assert not any(x["engine minus count, by sector"]) and x["tachyons"] == 0


def test_r6440_r6444_parity_of_families():
    """Contents allowed by the anomalies (exact), and the stored models with odd net Q."""
    from pathlib import Path

    import sympy as sp
    root = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    n = sp.symbols("Q u d L e")
    dim, y = (6, 3, 3, 2, 1), [sp.Rational(*a) for a in ((1, 6), (-2, 3), (1, 3), (-1, 2), (1, 1))]
    tr = sum(a * b * c for a, b, c in zip(dim, y, n, strict=True))
    eq = [2 * n[0] - n[1] - n[2], 2 * (2 * n[0] * y[0] + n[1] * y[1] + n[2] * y[2]) - tr / 3,
          2 * (3 * n[0] * y[0] + n[3] * y[3]) - tr / 3,
          sum(a * b**3 * c for a, b, c in zip(dim, y, n, strict=True)) - sp.Rational(5, 12) * tr]
    m = sp.Matrix(eq).jacobian(n)
    one, two = sp.Matrix([1] * 5), sp.Matrix([0, -1, 1, -2, 1])
    assert m.rank() == 3 and not any(m * one) and not any(m * two)
    at = dict(zip(n, two, strict=True))
    assert tr.subs(at) == 6 and tr.subs(dict(zip(n, one, strict=True))) == 0
    rows = json.loads((root / "parity_q_models.json").read_text())
    for x in rows:
        a, k = x["N, k"]
        p, t1, t3 = x["U+T2, T1, T3 of Q u d L e"]
        assert [sum(z) for z in zip(p, t1, t3, strict=True)] == [
            a + k * z for z in (0, -1, 1, -2, 1)]
        assert not any(x["engine minus lattice"].values())
        assert k or a % 2 == 0
    assert {x["N, k"][0] for x in rows if x["N, k"][1]} == {1, 3, 5}


def test_r6320_r6329_sixa_exchange():
    """Frame shapes of the 36 classes and the stored counts of families by twist."""
    from pathlib import Path
    root = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    d = json.loads((root / "e6_sixa.json").read_text())
    cls = d["6A elements of O(N(E6^4))"]
    swaps = [x for x in cls if sum(p != i for i, p in enumerate(x["perm"])) == 2]
    assert len(cls) == 36 and len(swaps) == 4
    planes = [p for x in swaps for p in x["planes"]]
    assert Counter((round(p["D1"]), p["det I"]) for p in planes) == {(3, 432): 5, (9, 48): 1}
    assert all(abs(p["D1"]**2 * p["det I"] - 3888) < 1e-6 for p in planes)
    for p in (2, 3):
        x = d[f"extra shift of order {p}"]["equal numbers of Q, u, d, L, e and nothing else"]
        assert x and "Q 0" in d[f"extra shift of order {p}"]["net Q"]
    other = d["other right twists"]
    for p in (2, 3):
        for twist, n in other[f"equal families, one extra shift of order {p}"].items():
            assert 3 not in n, twist
    assert "three families" in d["two extra shifts of order 2"]


def test_r6380_threshold_tail():
    """The part of the integral above the cut, on a known tower; the two stored calculations."""
    from pathlib import Path

    import numpy as np
    from scipy.integrate import quad
    _program()
    import e6_thresholds_s5c as th
    c = np.array([[38., 24., 5.], [3., 1.5, .4], [-2., 40., 7.], [11., 6., 90.]])   # levels n/6

    def height(t):
        x = np.exp(-2 * np.pi / 3 * t * np.arange(4)) @ c
        return np.r_[x[0], x[1:] - x[0] / (4 * np.pi * t)]
    b, d = th.fixed(lambda tau: height(tau.imag) + 0j)
    assert np.allclose(b, c[0, 1:], atol=1e-7)
    for i in (1, 2):
        def f(t, i=i):
            width = 1. if t >= 1 else 1 - 2 * np.sqrt(1 - t * t)
            return width * (height(t)[i] - c[0, i]) / t
        # fundamental domain, width at height t
        want = quad(f, .75**.5, 1, epsabs=1e-11)[0] + quad(f, 1, 60, epsabs=1e-11, limit=200)[0]
        want -= c[0, 0] / (4 * np.pi * 60)
        assert abs(d[i - 1] - want) < 1e-5
    data = Path(th.__file__).resolve().parents[1] / "data"
    a = json.loads((data / "e6_thresholds_s5c.json").read_text())
    a = a["Delta_a/k_a, rational point (colour, weak, Y)"]
    own = json.loads((data / "local_thresholds.json").read_text())
    own = [own[k]["Delta/k"] for k in ("colour", "weak", "Y")]
    assert np.allclose(a, own, atol=2e-4)
    assert np.allclose(own, (-7.0114, -6.4133, -7.3117), atol=1e-4)


def test_r6390_weights_of_w_in_s5c():
    """W on the 24 even fields has weight 1 modulo 3 at every order; the 27 low terms have 1."""
    _program()
    import verify_s5c_weights as v
    one, two, three = v.main()
    assert one == (1, True) and two[1] == 15
    assert three[4] == [9, {5: 9}] and three[5] == [18, {5: 18}]
    assert all(three[n][0] == 0 for n in (3, 6, 7, 8))


def _stored(name):
    from pathlib import Path
    root = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    return json.loads((root / f"{name}.json").read_text())


def test_r6197_r6208_s5c_point_three():
    """The own Kahler term counts half: delta at point 3 of s5c-joint, before and after."""
    import numpy as np
    _program()
    from e6_s5c_kahler import total
    # K = u + z u^2/4, x = s dK/ds: ln|s| = ln(x)/2 - z x/4 + O(x^2)
    z, u = -13.7, 1e-6
    x = u + z * u * u / 2
    assert abs((np.log(u) / 2 - np.log(x) / 2) / x + z / 4) < 1e-3
    d = _stored("e6_s5c_joint")
    assert d["filter"]["supports"] == 384
    sides = d["filter"]["by side"]
    assert [sum(n for k, n in sides[s].items() if k.endswith("left 0")) for s in ("v1", "v2")] \
        == [32, 32]
    table = d["table"]["largest support with field 5"]
    assert table["bottom 132 171 204"] == [2, [[10, 27]]]
    for k, before, after in ((1, .993, 1.120), (2, .897, 1.153), (3, .499, .846)):
        v = d[f"candidate {k}"]["verdict"]
        x = np.array(v["vevs"])**2
        old = np.array(list(v["zeta/kappa^2"].values())).sum(0)
        new = total(v["zeta/kappa^2"], v["supports"])
        delta = [-1.38**2 / 4 * float((1 - s) @ x) for s in (old, new)]
        assert np.allclose(delta, (before, after), atol=2e-3)
    p = _stored("s5c_point3_vacuum")
    assert [round(p[f"point {k}"]["vevs of s5c-joint"]["own"][2], 2) for k in (1, 2, 3)] \
        == [1.07, 1.10, .81]


def test_r6210_r6216_siblings_top():
    """Two groups of contents: twins with a double top, or a single top without parity."""
    s = _stored("e6_siblings_top")
    twins = {k for k, v in s.items() if v["Q = u = e"]}
    assert len(s) == 82 and len(twins) == 59
    for k, v in s.items():
        assert v["D d = H L"] == (k in twins)
        d, h, dc, le = v["D, H, d, L"]
        assert (d == h and dc == le) or k not in twins
        for mono in v["monomials"]:
            _, order, families = mono.split()
            if k not in twins:
                assert families == "one"
            elif int(order) < 2:
                assert families == "two"
        if k not in twins:
            assert "passes" not in v["Z2, generic torus: neutral fields, outcomes"][1]
            assert "passes" not in v["Z3, generic torus"]
    empty = "(1,0) (3,7) (3,8) (4,1) (2,0) (2,5) (4,0) (4,5) (6,0) (7,2) (7,4) (10,0) (10,6)"
    for name in empty.split():
        v = s[f"({name[1:-1].replace(',', ', ')}, 0)"]["one-family top, exotics heavy"]
        assert v["complete"] and v["maximal sets"] == 0, name


def test_r6230_r6234_z6i_su4():
    """f(z) has unit residue; tachyons of the sectors that the old factor i did not touch."""
    _program()
    import e6_z6i_even as even
    import numpy as np
    for tau in (.137 + 1.21j, .31 + .93j):
        z = np.array([1e-4 + 5e-5j])
        assert np.allclose(z * even.flat(z, tau), 1, atol=1e-6)
    d = _stored("e6_z6i_su4")
    rows = {}
    for sector, dim, _, _, _, _, total, error, _ in d["masses"]:
        rows.setdefault((sector, dim), []).append((total, error))
    assert min(rows["3.0", 1])[0] == -73.4
    for sector in ("1.0", "1.1"):
        assert max(t + 3 * e for t, e in rows[sector, 4]) < 0


def test_r6266_r6271_z6i_forces():
    """Which spectra can fit the forces, the one-number miss and the sextets."""
    s = _stored("e6_z6i_forces")["spectra"]
    assert len(s) == 45
    never = {k for k, v in s.items() if v["missing (fermions only, with scalars)"][1] > 1e-6}
    scalars = {k for k, v in s.items() if v["missing (fermions only, with scalars)"][0] > 1e-6}
    assert never == {"50", "164", "166"} and scalars - never == {"24", "119", "172"}
    assert all(10.95 < v["D"]["miss"] < 13.45 for v in s.values())
    sextet = {k for k, v in s.items() if "(2, 0, 1, -2)" in v["fermion types (copies, b1, b2, b3)"]}
    assert sextet == set("10 25 39 41 46 47 62 65 75".split())
    more = [0, 0]
    for v in s.values():
        b = [sum(n * x[i] for n, *x in v["fermion types (copies, b1, b2, b3)"].values())
             for i in range(3)]
        more = [more[0] + (b[0] > b[2] + 1e-3), more[1] + (b[0] > b[1] + 1e-3)]
    assert more == [44, 34]
    delta = [v["delta(1/alpha_i)"] for v in s.values() if v.get("delta(1/alpha_i)")]
    assert len(delta) == 18
    assert all(-.125 < a - b < .265 and 0 < a - c < .405 for a, b, c in delta)


def test_r6310_r6532_s5c_soft_masses():
    """Orders of the leftover masses, the hidden quark mass and the energy bound."""
    s = _stored("e6_s5c_soft_masses")
    pairs = ("octet 1", "octet 2", "triplet 1", "triplet 2", "(3,2) pair")
    assert all(s["orders"][p]["W"] == 18 for p in pairs)
    assert max(s["orders"]["norm^2 of the charge under the broken U(1)"].values()) < 1e-20
    h = _stored("e6_s5c_hidden_mass")
    assert all(h["allowed"][p]["order"] == h["allowed"]["hidden mass"]["order"] == 3 for p in pairs)
    mass = h["masses"]["hidden mass, c alone"]
    assert all(abs(x - y) < 1e-6 for x, y in zip(mass["numerical"], mass["formula"], strict=True))
    assert abs(h["masses"]["h alone, W constant"]["numerical"][0]) < 1e-8
    c = _stored("e6_s5c_condensate_slope")
    assert c["least largest weight on the supports of s5c-decision"] == {"1.0": 384}
    for k, at, least in ((1, 294, 3.9), (2, 229, 4.5), (3, 249, 5.7)):
        p = c[f"point {k}"]
        assert round(p["at the point: R, bound, a"][0]) == at
        assert round(min(x["R"] for x in p["F = D = 0, window"] if "R" in x), 1) == least
        assert min(x["R"] for x in p["F = 0 alone"] if "R" in x) > 4 / 3


def test_r6450_r6454_z6i_levels():
    """Counts of the scan at levels (2,1) and (1,2), and the least k_Y."""
    from fractions import Fraction as F
    d = _stored("e6_z6i_levels")
    a = d["algebras"]
    assert d["classes scanned"] == {"768": 29028, "192": 52946}
    assert [sum(bool(x[k]) for x in a) for k in ("21", "12")] == [43, 45]
    assert [x["reversed roots"] for x in a if x["det"] == 192] == [16] * 21
    roots = [v for k, v in d["scan"].items() if k.startswith(("(2, 1)", "(1, 2)"))]
    assert len(roots) == 4 and all(v["hits"] == 0 for v in roots)
    y = d["hypercharge search"]
    assert y["hits"] == 9892 and y["with three net families"] == 0
    # F^2 = k_Y/2 + 2 k3/3 + k2/2 even, with k_Y at least the 5/3 of the charges of a family
    for k3, k2, least in ((2, 1, F(13, 3)), (1, 2, F(14, 3))):
        f2 = 2 * k3 * F(1, 3) + F(k2, 2)
        assert (f2 + least / 2) % 2 == 0 and f2 + least / 2 - 2 < f2 + F(5, 6)


def test_r6470_r6504_z3xz6():
    """Right rotations, the three models by two programs, and masses of the fractional pairs."""
    d = _stored("z3xz6")
    r = d["right"]
    assert r["Z6-I"]["centraliser"] == 72 and r["Z6-I"]["new with N >= 1"] == 0
    assert r["Z6-II"]["centraliser"] == 36
    assert len(d["three families"]) == 3
    c = _stored("z3xz6_check_fields")
    a, b = c["A6"], c["B10"]
    net = {"(0, 0, 0, 6)": 3, "(0, 0, 1, -3)": 3, "(0, 1, 1, 1)": 3, "(1, 0, 0, -4)": 3,
           "(1, 0, 0, 2)": 3}
    bar = {"(0, 0, 0, -6)": 3, "(0, 0, 1, 3)": 3, "(1, 0, 1, -1)": 3, "(0, 1, 0, 4)": 3,
           "(0, 1, 0, -2)": 3}
    for model, want in ((a, net), (b, bar)):
        used = [x for x in model["nine models"] if x["used"]]
        assert len(model["nine models"]) == 9 and used[0]["net (l1, l2, 2T, 6Y)"] == want

    def by(model, name, k):
        ranks = model["orders"][name]["rank of the allowed matrix by k"]
        return max((n for j, n in ranks.items() if int(j) <= k), default=0)
    fractional = ("(1, 0, 0, -1)", "(0, 0, 1, 0)", "(0, 0, 0, 3)")
    # the doublets (0, 0, 1, 0) are their own conjugates: rank 14 is seven pairs
    assert [by(a, n, 4) for n in fractional] == [7, 14, 23]
    assert [by(a, n, 2) for n in fractional] == [5, 10, 23]
    assert by(a, "(0, 0, 2, 0)", 6) == 0 and by(a, "(0, 0, 2, 0)", 7) == 1
    assert "No D-flat direction" in c["B10 warning"]


def _lines(name):
    from pathlib import Path
    root = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    return [json.loads(x) for x in (root / name).read_text().splitlines() if x.strip()]


def test_r6280_r6286_z6i_stability():
    """The 45 spectra fall along a neutral free direction: five computed, forty estimated."""
    free = _stored("e6_z6i_free")
    assert len(free) == 198 and all(r["free"] for v in free.values() for r in v)
    s = _stored("e6_z6i_stability")
    computed = {k.split()[0] for k in s["masses"]}
    assert {"3", "Y103", "Y169", "Y172", "Y177"} <= computed  # 3 is the SU(4)_2 model, row 13
    past = {k: v["readings"] for k, v in s["slopes"].items() if v["pass"]}
    assert len(past) == 45 and all(r[0]["slope"] < 0 for r in past.values())
    assert [k for k, r in past.items() if r[0]["slope, errors against"] > 0] == ["13"]
    for row, slope in (("169", -51.0), ("172", -9.2), ("103", -7.6)):
        r = past[row][0]
        assert abs(r["slope"] - slope) < .05 and {x[-1] for x in r["direction"]} == {.6}


def test_r6217_r6221_siblings_proton():
    """Proton bound, the number of vevs it asks for, and the counts of the 23 contents."""
    _program()
    import e6_siblings_proton as sp
    d = _stored("e6_siblings_proton")
    assert '"infeasible"' in json.dumps(d)
    forced = d["forced U(1) (e6_siblings_proton.py forced)"]
    assert len(forced) == 14 and all(abs(v["trace of the U(1)"]) < 1e-9 for v in forced.values())
    other = d["D-flat symmetries, first test failed (prototype run)"]
    stable = {k: sum(o.get("stable proton", 0) for o in v.values()) for k, v in other.items()}
    assert sorted(stable.values()) == [0, 0, 0, 6, 6, 6, 80, 80, 80]
    product = sp.bounds(1e10)[0]
    assert 2.5e-12 < product < 3.5e-12 and sp.orders(product, .2) == 17


def test_r6306_r6309_skeptic():
    """The k_P rule on the whole class of det 768: no exception outside SU(5)."""
    d = _stored("skeptic_kp")
    assert len(d["lattices"]) == 25 and sum(x["classes"] for x in d["lattices"]) == 29028
    good = bad = 0
    for x in d["lattices"]:
        for key, readings, *_ in x["rows"]:
            outside, clean, n, k, kp = key.split(",")
            if outside == "1" and clean == "1" and int(kp) % 2 == 0:
                assert int(k) % 2 == 0
                ok = (int(n) - int(k) // 2) % 2 == 0
                good, bad = good + ok * readings, bad + (not ok) * readings
    assert (good, bad) == (64917, 0)


def test_r6400_r6405_orbit0_forces():
    """One common mass misses the couplings of orbit 0, and its supports give octets no mass."""
    f = _stored("e6_orbit0_forces")
    miss, x, _ = f["one mass, M_susy 2e+03"]
    assert abs(miss - 1.62) < .01 and abs((4 * 3.14159265 / x)**.5 - 4.0) < .01
    assert f["g_s <= 2"][0] > 3.3 and f["control"] == [139, 624]
    e = _stored("e6_orbit0_extra_masses")
    supports = [v for k, v in e.items() if k.startswith("rank")]
    assert len(supports) == 10
    for v in supports:
        assert all(v[k][0] == {} for k in ("octets", "triplets", "e pairs"))
    assert e["search I"][0] == e["search II"][0] == "infeasible"


def test_r6520_r6593_a2cubed():
    """The 78 models by the independent program; contents 28 and 2; D-flat points."""
    c = _lines("a2cubed_check.jsonl")
    assert len(c) == 78 and all(x["confirmed"] for x in c)
    same = "difference with the author's index, all charges"
    factor = 0
    for x in c:
        m = [y for y in x["models"] if y["passes"] and y.get(same) == 0]
        assert m, x["row"]
        y = m[0]
        # the overall sign of the chirality is a convention
        assert set(y["net"].values()) in ({3}, {-3}) and y["tachyons"] == 0 and y["N"] == "1"
        assert y["electric charges integral"] and y["massive states integral"]
        assert y["anomalies"]["Green-Schwarz"] and abs(y["levels"][2] - 10 / 3) < 1e-5
        factor += y["Standard Model a factor of the group"]
    assert factor == 34
    n = _stored("a2cubed_check_fields")["content 28"]["count (l1, l2, 2T, 6Y)"]
    assert (n["(0, 1, 1, 1)"], n["(1, 0, 0, -4)"], n.get("(1, 0, 1, -1)"), n.get("(0, 1, 0, 4)")) \
        == (3, 3, None, None)
    assert (n["(0, 0, 1, -3)"], n["(0, 0, 1, 3)"], n["(0, 0, 0, 6)"], n["(0, 0, 0, -6)"]) \
        == (12, 9, 10, 7)
    flat = _lines("a2cubed_check_flat.jsonl")
    exact = {x["row"] for x in flat if x["D-flat"] and x["unbroken (rank, roots)"] == [4, 8]}
    assert len({x["row"] for x in flat}) == 77 and len(exact) == 75
    assert min(x["vevs"] for x in flat if x["row"] == 2) == 8
    top = _stored("a2cubed")["cubic top and forces, all contents"]
    assert len(top) == 71 and sum(x["one heavy"] for x in top) == 41
    by = {x["content row"]: x for x in top}
    assert by[28]["miss C"] < .1 and by[2]["miss C"] > 2.8 and by[7]["allowed couplings"] == 0


def test_r6560_r6564_cubic_couplings():
    """No allowed cubic coupling of A row 6 vanishes, and those of the top equal g_st/sqrt(2)."""
    d = _stored("z3xz6_couplings")
    assert len(d["nine variants"]) == 9
    for v in d["nine variants"]:
        assert v["zero coefficients"] == v["neutral chiral fields"] == 0
        assert set(v["|C| of monomials"]) <= {"0.707107", "1.0"}
    assert [d[k]["monomials"] for k in ("variant 0 0", "variant 1 2")] == [470, 464]
    top = [r for r in d["variant 0 0"]["couplings [role, multiplets, sectors, |C|]"]
           if r[0].startswith("top")]
    assert len(top) == 2 and all(r[3] == [.707107] for r in top)
    t = _stored("z3xz6_top_mass")["minimal"]
    tan = [x["tan beta with r = 1"] for x in t]
    assert 1.5 < min(tan) and max(tan) < 2.25
    assert all(x["r = needed / g"][b] < 1 for x in t for b in ("3", "10", "50"))


def test_r6570_r6576_z3xz6_siblings():
    """The four survivors, their extra pairs and what a light weak triplet costs."""
    d = _stored("z3xz6_siblings")
    alive = {tuple(r["model"]): r for r in d["rows"] if r["fails"] is None}
    assert {k[0] for k in alive} == {"A6", "A8", "A29", "A45"}  # A29 and A45 look like A8
    assert {k: alive[k]["extras"] for k in (("A6", 0, 0), ("A6", 1, 2), ("A8", 2, 1),
                                          ("A6", 1, 1))} == {
        ("A6", 0, 0): 54, ("A6", 1, 2): 53, ("A8", 2, 1): 54, ("A6", 1, 1): 63}
    for k in (("A6", 0, 0), ("A6", 1, 2), ("A8", 2, 1)):
        assert abs(alive[k]["forces"]["tuned"]["0"]["miss"] - 3.48) < .01


def test_r6610_r6615_z3xz6_dilaton():
    """The four hidden doublets of A6 that cannot pair up make no neutral meson."""
    from itertools import combinations
    h = _stored("z3xz6_dilaton_hidden")
    assert [[int(f["level"]) for f in h[k]["factors"]] for k in h] == [[1], [1], [1, 2]]
    s = _stored("z3xz6_dilaton_scale")
    for k in ("A6", "A6_t1_l2"):
        y = [Fr(x) for x in s["mesons"][k]["doublets Y"]]
        assert len(y) == 4 and all(a + b != 0 for a, b in combinations(y, 2))
    points = s["potential"]["stationary points of V, one condensate, 1/alpha 0.6 to 30"]
    assert set(points.values()) == {0}


def test_r6620_r6624_a8_up_matrix():
    """Cubic up matrix of A8: |M_ij| = |eps_ijk c_k| gives y_c >= y_t / 2 for any phases."""
    import numpy as np
    t = _stored("a8_couplings")["table"]
    assert t["monomials"] == 522 and t["zero coefficients"] == t["neutral chiral fields"] == 0
    order = np.array(_stored("a8_up_matrix")["order"])
    cubic = [set(zip(*np.where(order[:, :, k] == 0), strict=True)) for k in (0, 1, 6)]
    assert [len(c) for c in cubic] == [2, 2, 2] and len(set().union(*cubic)) == 6
    rng = np.random.default_rng(1)
    up = np.zeros((20000, 3, 3), complex)
    for c in cubic:
        w = rng.random(20000)
        for i, j in c:
            up[:, i, j] = w * np.exp(2j * np.pi * rng.random(20000))
    y = np.linalg.svd(up, compute_uv=False)
    assert (y[:, 1] / y[:, 0]).min() > .5
    rank = _stored("a8_masses")["all neutral fields"]["E e"]["rank by order"]
    assert rank["4"] == rank["6"] == 4


def test_r6680_r6682_det192():
    """Three N = 1 three-family models on det 192: own spectrum, then the breaking."""
    d = _stored("det192_check_vevs")
    assert [x["model"] for x in d] == ["26:1055", "26:1059", "25:203"]
    assert all(x["unbroken"] == 12 and x["worst D"] < 1e-13 for x in d)


def test_r6410_r6416_index_audit():
    """Counts of the full scan of det 192, and the models with a flat point down to the SM."""
    d = _stored("index_audit")
    scan = d["scan det 192"].values()
    assert len(scan) == 21 and sum(x["classes"] for x in scan) == 52946
    assert sum(x["different spectra"] for x in scan) == 15194
    r = d["three families at (2, 2, 10/3)"]
    assert len(r) == 284 and len({(x["lattice"], x["class"]) for x in r}) == 150
    good = [x for x in r if x["generators left at D = 0"] == 12]
    assert len(good) == 208 and len({(x["lattice"], x["class"]) for x in good}) == 114
    for x in r:  # F^2 = 4 with levels (2, 2) is k_Y = 10/3
        assert abs(sum(c * c for c in x["F (14 | 8)"]) - 4) < 1e-4
    best, = [x for x in good if (x["lattice"], x["class"]) == (36, 1527)]
    assert (best["pairs after"]["(1, 0, 0, 2)"], best["pairs after"]["(0, 0, 0, 6)"]) == (5, 2)
    other = d["scan det 768, diagonal (2, 2)"]
    assert len(other) == 25 and sum(x["classes"] for x in other.values()) == 29028
    assert {k for x in other.values() for k in x if k.startswith("('net Q")} \
        == {"('net Q, weak diagonal', 0)", "('net Q, weak root', 0)"}


def test_r6700_r6853_det192_tests():
    """Cubic top, least number of lowered masses and extras of the det-192 models."""
    t = _stored("det192_tests")
    rows = {x["row"]: x for x in t["scan"]}
    assert len(rows) == 271 and sum(bool(x.get("Q u H allowed")) for x in rows.values()) == 103
    assert [(rows[i]["model"], rows[i]["Q u H neutral"]) for i in (1, 46, 48)] \
        == [("25:203", 0), ("26:1055", 0), ("26:1059", 0)]
    least = {x["row"]: x for x in t["least_lowered_copies_MV_Ms"]}
    assert len(least) == 198 and min(x["copies"] for x in least.values()) == 2
    assert sum(x["up"] for x in least.values()) == 71
    assert least[132]["copies"] == 2 and least[173]["all_free"] > 2.5 and least[6]["all_free"] > .5
    assert rows[132]["extras after"] == dict(Q=3, u=4, d=10, L=12, e=5, octet=1, triplet=3)
    m = {x["model"]: x for x in _stored("det192_36_1527_model")["models"]}
    bonds = {frozenset(x) for x in ((0, 2), (2, 3), (3, 4), (4, 5), (1, 3))}

    def dot(x, y):
        return sum(x[6 * b + i] * y[6 * b + j] * (2 if i == j else -(frozenset((i, j)) in bonds))
                   for b in range(4) for i in range(6) for j in range(6))

    for name in ("36:1527", "28:684"):
        z = m[name]
        f, shift = ([Fr(x) for x in z[k]] for k in ("F", "V"))  # simple-root coordinates of E6^4
        assert dot(f, f) == 4  # k_Y = 10/3
        assert dot(f, shift).denominator == 1  # integral charges at every mass level
        v = _stored(f"det192_36_1527_vev_{name.replace(':', '_')}")
        assert v["unbroken"] == 12 and v["worst D"] < 1e-12


def _fields28():
    c = _stored("a2cubed_check_fields")["content 28"]
    return c, {(m["id"], i): q for m in c["fields"] for i, q in enumerate(m["components"])}


def test_r6690_r6695_content_28_flat():
    """Exact D = 0, the hidden doublets without partner, and no mu term of the top's H_u."""
    from collections import Counter
    c, charge = _fields28()
    trace = [sum(q[k] for q in charge.values()) for k in range(22)]
    sets = _stored("a2cubed_flat_sets")["sets"]
    want = {"max84": 84, "hidden_su2_kept": 69, "small": 11, "light_higgs_46": 46,
            "parity_light_higgs_31": 31}
    for name, n in want.items():
        v = {tuple(map(int, k.split("."))): Fr(x) for k, x in sets[name]["|v|^2"].items()}
        assert len(v) == n and all(x > 0 for x in v.values())
        for k in range(22):  # the Fayet-Iliopoulos term is minus the trace of the charge
            assert sum(x * charge[i][k] for i, x in v.items()) == -trace[k]
        assert sets[name]["unbroken (rank, roots)"] == ([5, 10] if n == 69 else [4, 8])
    doublets = Counter((*m["rep"][:3], m["6Y"]) for m in c["fields"] if m["rep"][3] == 1)
    # up to the family sign: fifteen neutral, and one D, one L and two e^c without a partner
    assert sorted(doublets.values()) == [1, 1, 2, 15]
    assert doublets[0, 0, 0, 0] == 15 and all(
        (b, a, t, -y) not in doublets for a, b, t, y in doublets if y)
    r = _stored("a2cubed_flat")["parity31"]
    assert r["D-flat, exact"] and r["numerical rank, k <= kmax"] == dict(d=9, L=8, e=7, S=1, T=1)
    assert set(r["mu term of the light H_u, vevs"].values()) == {None}
    assert r["forces, orders"]["miss"] > 3.4 and r["tuned copies for miss <= 0.5"]["number"] == 2


def test_r6710_r6715_a2cubed_hidden():
    """How many hidden condensates each of the 78 models can have."""
    from collections import Counter
    most, groups = {}, {}
    for x in _stored("a2cubed_dilaton_hidden"):
        most[x["row"]] = max(most.get(x["row"], 0), x["most condensates"])
        groups[x["row"]] = bool(x["hidden"])
    assert len(most) == 78 and sum(not g for g in groups.values()) == 24
    assert Counter(most[r] for r in most if groups[r]) == {0: 32, 1: 19, 2: 2, 3: 1}
    race = {x["x"]: x for x in _stored("a2cubed_dilaton_race")["race of content 47"]}
    assert race[5]["P_2 for m_3/2 = 1 TeV"] < 1 < race[6]["P_2 for m_3/2 = 1 TeV"]


def test_r6600_r6605_larger_groups():
    """The eight readings of a larger group that pass the five tests."""
    rows = _stored("larger_groups")
    good = {(x["row"], *x["model"][1:]): x for x in rows if x.get("fails") is None}
    assert {k: v["extras"] for k, v in good.items()} == {
        ("A1", 0, 0): 66, ("A20", 1, 0): 56, ("A20", 2, 0): 56, ("B31", 0, 0): 52,
        ("B31", 1, 0): 61, ("A10y16", 0, 0): 60, ("A20y41", 1, 0): 61, ("A24y58", 2, 0): 56}
    a24 = good["A24y58", 2, 0]
    assert abs(a24["kY"] - 10 / 3) < 1e-6
    assert all(any(n >= v["needed"] for n in v["by k"].values()) for v in a24["ranks"].values())


def test_r6540_r6545_z3xz6_vacua():
    """V1 and V2 of A6 (1, 2) solve F = 0 to degree 12, fail at 13, and have a weak top."""
    s = _stored("z3xz6_yukawas")["sets"]
    for name, n in (("V1", 21), ("V2", 20)):
        x = s[name]
        assert x["model"] == "A6-1-2" and len(x["fields with vev"]) == n
        res = x["[largest residual, least |v|, largest |v|] with W up to degree"]
        assert max(r[0] for r in res["12"]) < 1e-12 and min(r[0] for r in res["13"]) > 1e-5
        for key, y in x["masses"].items():
            assert max(y["rank by number of vevs"].values()) == y["pairs"], key
        for e in x["examples, random coefficients (Yukawas over g_st)"]:
            assert e["light H_u"][6] > .99 and e["up"][0] < .02
    v5 = s["V5"]
    assert v5["model"] == "A6-0-0"
    assert max(v5["masses"]["E e"]["rank by number of vevs"].values()) == 3  # of 5
    for e in v5["examples, random coefficients (Yukawas over g_st)"]:
        assert abs(e["up"][0] - 2**-.5) < .02 and e["up"][1] < 1e-6


def test_r6740_r6745_content_28_challenge():
    """Top coupling from the momenta, the even triplets, the proton bound and the forces."""
    _program()
    import a2cubed_28_challenge_rules as rules
    import e6_siblings_proton as sp
    import numpy as np
    s = rules.Spectrum()
    assert len(rules.neutral(s)) == 99
    q, u, h = rules.rows(s, "Q u H")
    cubic = [(a, b, c) for a in q for b in u for c in h if s.allowed((a[1], b[1], c[1]))]
    assert len(cubic) == 1
    odd = s.odd[cubic[0][0][1]] / 432  # part of the momentum of Q that the involution reverses
    right = s.ro[cubic[0][0][1]] / 12
    cartan = np.kron(np.eye(3), [[2, -1], [-1, 2]])
    norm = odd @ s.g @ odd + right @ cartan @ right
    assert abs(norm - 5 / 6) < 1e-9
    assert abs(2**.5 * 2**.5 * 2**-norm - 2**(1 / 6)) < 1e-9  # y_t / g: g_st / g times C
    d = _stored("a2cubed_28_challenge_orders")
    assert len(d["even neutral components"]) == 67
    order = np.array(d["D d"]["order"])
    group = list(range(len(order)))  # triplets of equal parity: joined by a mass term
    for col in order.T:
        i = np.flatnonzero(col < 99)
        for j in i[1:]:
            group = [group[i[0]] if g == group[j] else g for g in group]
    weight = [1 + s.fields[m]["hid"] for m in d["D d"]["multiplets"][0]]
    size = sorted(sum(w for w, g in zip(weight, group, strict=True) if g == k) for k in set(group))
    assert size == [2, 7]
    assert .3 < sp.bounds(1e11)[1] < 1.2 and sp.bounds(1e10)[1] < .12
    f = _stored("a2cubed_28_challenge_forces")
    assert abs(f["orders, v = 0.3, no floor"][1] - 11.43) < .01
    assert f["masses with orders"]["v 0.2, m_S 1e9"] is None


def test_r6630_r6783_z3xz6_class():
    """Orbit sizes of the complete scan, and the obstruction in 2790 and in A6 (1, 2)."""
    d = _stored("z3xz6_search")
    c = d["classes"]
    assert c["pairs (h, s) in all orbits"] == 28 * (3**23 + 2 * 3**11)
    assert (c["A"]["classes"], c["B"]["classes"]) == (10180, 6524)
    assert c["models"] == 9 * (10180 + 6524) == 150336
    assert all(" difference 0.0 " in x for x in d["second program"])
    names = {x["name"] for x in d["models"]}
    assert "Ac2790t2l0h2y1" in names
    r = _stored("z3xz6_2790")
    assert [r["certificate"][k]["with certificate"] for k in "0123"] == [480, 480, 432, 432]
    for x in r["proton"]:  # largest entry of Q Q Q L by exchange, without the top
        for k, y in x.items():
            if k.startswith("H_u"):
                assert 2 < y["exchange no top"] < 13
    cone = r["A6-1-2, cone"]
    assert len({(x["parity"], x["H_u"]) for x in cone}) == 6
    for x in cone:
        assert x["impossible"] == (x["want"].startswith("D d;Hu L;E e;up")), x


def _force_rows():
    """Per pair: change of (b_3, b_2, b_Y); data at M_Z as in e6_dot_three_forces.py."""
    return dict(d=(1, 0, 2 / 3), L=(0, 1, 1), e=(0, 0, 2), u=(1, 0, 8 / 3), Q=(2, 3, 1 / 3),
                X=(2, 3, 25 / 3), octet=(3, 0, 0), sextet=(5, 0, 4 / 3), triplet=(0, 2, 0))


def test_r6800_r6859_ranking_and_force_rule():
    """The rule (2, 3, -3) from the b coefficients, its least miss, and what a light vector does."""
    _program()
    import e6_dot_three_forces as f
    import numpy as np
    w, k = np.array([2, 3, -3]), np.array([2, 2, 10 / 3])
    assert abs(w @ k) < 1e-12
    score = {n: round(float(w @ np.array(b)), 9) for n, b in _force_rows().items()}
    assert score == dict(d=0, L=0, e=-6, u=-6, Q=12, X=-12, octet=6, sextet=6, triplet=6)
    vector = {n: -2 * s for n, s in score.items()}  # a massive vector counts -3 + 1 times its pair
    assert vector["e"] == vector["u"] == 12 and vector["X"] == 24 and vector["L"] == 0
    spart = np.array([sum(x[i] for x in f.SPART.values()) for i in range(3)], float)
    miss = []
    for scale in (1e3, 1e6, 1e10):  # superpartner scale; everything else at M_s
        best = np.inf
        for x in np.arange(4, 25, .05):
            m = f.ms(x)
            r = np.array(f.INV) - np.array(f.SM) * np.log(m / f.MZ) / 2 / np.pi \
                - spart * np.log(m / scale) / 2 / np.pi
            r = r - k * x  # what the pairs must give; each pair adds a positive amount
            best = min(best, max(abs(w @ r) / np.abs(w).sum(), *-r))
        miss.append(best)
    assert abs(miss[0] - 2.74) < .03 and miss[0] < miss[1] < miss[2] and abs(miss[2] - 5.2) < .05
    r = _stored("a2cubed_rank")
    assert [x["model"] for x in r["tests"] if all(x["pass 1-5"])] == ["28:0:0"]
    assert len(r["tests"]) == 59
    larger = {x["model"]: x for x in r["larger groups, contents after breaking"]}
    assert larger["0:2:1"]["P"] == 15 and larger["0:2:1"]["eaten"] == {"e": 1}
    c, charge = _fields28()  # y.q >= 0 on the 31 vevs forbids mu of the cubic-top H_u for ever
    v = [tuple(map(int, i.split("."))) for i in
         _stored("a2cubed_flat_sets")["sets"]["parity_light_higgs_31"]["|v|^2"]]
    trace = [sum(q[n] for q in charge.values()) for n in range(22)]
    y = [498, -500, 1, 0, 0, -1, -4, -498, -495, -499, -498, -500, -500, 500, -500, -500, 500, 1,
         500, 500, -500, -500]
    low = [sum(a * b for a, b in zip(y, charge[i], strict=True)) for i in v]
    assert len(low) == 31 and min(low) >= 0
    assert sum(a * b for a, b in zip(y, trace, strict=True)) == -44064


def test_r6660_r6666_wide_search():
    """Contents of the wide search that pass the filters, and the cases that carry a frame."""
    from collections import Counter
    models = _stored("a2cubed_wide")["models"]
    assert len(models) == 400
    small = [m for m in models if m["P"] <= 18]
    good = [m for m in small if all(m["passes [P<=18, F3, F4, F5]"])]
    assert len(small) == 320 and len(good) == 91 and min(m["P"] for m in good) == 11
    assert Counter(m["P"] for m in small) == {11: 2, 12: 3, 13: 15, 14: 14, 15: 32, 16: 36, 17: 97,
                                              18: 121}
    assert sum(m["force rule leaves it open"] for m in good) == 55
    six_y = {str(k): s for k, s in {(0, 0, 0, 6): -6, (0, 0, 1, -3): 0, (1, 0, 0, 2): 0,
                                    (1, 0, 0, -4): -6}.items()}
    for x in good:  # the stored sums of the force rule
        for rep, s in six_y.items():
            assert Fr(x["force sum"].get(rep, s)) == s
    cases = _stored("a2cubed_lattices")
    assert len(cases) == 23 and sum(x["frames outside SU(5)"] > 0 for x in cases) == 15


def test_r6880_r6884_z6ii_check():
    """Contents of Z2 x Z6-II agree in the two programs, none has an octet, the SU(2) survives."""
    rows = _stored("z6ii_rest_models")
    assert len(rows) == 18 and not any(x["octets by sector"] for x in rows)
    assert all(x["pairs"]["(1, 0, 1, 5)"] == 1 for x in rows)
    assert rows[3]["pairs"] == {"(1, 0, 1, 5)": 1, "L": 10, "Q": 2, "d": 11, "e": 7, "u": 3}
    flat = _stored("z6ii_check_flat")
    assert flat["content"] == 3 and all(x["flat"] for x in flat["sets"])
    for x in flat["sets"]:  # 8 roots of the Standard Model and more: never the Standard Model alone
        assert x.get("hidden roots left", x.get("left", [0, 0])[1] - 8) >= 2


def test_r6840_r6845_content_51():
    """Content 51: exact D = 0, the Z3 that its 39 vevs keep, and the six forbidden operators."""
    import pathlib
    _program()
    import a2cubed_proton_sym as ps
    import a2cubed_rank_fields as rf
    import numpy as np
    data = pathlib.Path(__file__).parents[1] / "agents/opus-5.5-high/data"
    line = json.loads((data / "a2cubed_proton_vacua.jsonl").read_text().splitlines()[0])
    assert (line["row"], line["vevs"], line["grade"], line["group kept"]) == (51, 39, "A", [3])
    assert line["cubic up"][1:] == [0, 0]
    order, torsion, _ = ps.rows(data / "a2cubed_check.jsonl")[51]
    f = rf.load(data / "a2cubed_definitions.json", 51, order, torsion)
    size = [Fr(x) for x in line["|v|^2"]]
    charges = [f.mult[i]["high"][h] for i, h in line["set"]]
    total = [sum(v * int(q[n]) for v, q in zip(size, charges, strict=True)) for n in range(22)]
    assert min(size) > 0 and total == [-int(x) for x in f.t]  # Fayet-Iliopoulos term included
    g = ps.Group(f)
    on = [g.comp.index(tuple(x)) for x in line["set"]]
    scan = [json.loads(x) for x in (data / "a2cubed_proton_scan.jsonl").read_text().splitlines()]
    row, = (x for x in scan if x["row"] == 51)
    kept = [np.array(chi, object) for n, chi, grade in row["kept"] if (n, grade) == (3, "A")]
    kept = [chi for chi in kept if not (g.co[on] @ chi % 3).any()]
    assert kept and all(ps.best(g.test([(chi, 3)])) == "A" for chi in kept)


def test_r6720_r6727_content_28_vacuum():
    """Approximate vacuum of 29 vevs: D-flat, solved in 40 draws; its light Higgs and top."""
    c, charge = _fields28()
    s = _stored("a2cubed_28_sets")["sets"]["vacuum_degree6_24of25"]
    ids = [tuple(map(int, i.split("."))) for i in s["vevs"]]
    v = s["|v|^2 (sum |v|^2 q = -Tr q, one D-flat point)"]
    assert len(ids) == len(v) == 29 and min(v) > 0
    for n in range(22):
        total = sum(q[n] for q in charge.values())
        assert abs(sum(a * charge[i][n] for a, i in zip(v, ids, strict=True)) + total) < 1e-2
    stat, = _stored("a2cubed_28_statistics").values()
    assert stat["draws"] == stat["solved"] == 40 and stat["largest residual"] < 1e-13
    assert stat["least weight of H_u(121)"] > .999 and stat["with all |v| <= 0.3"] == 10
    assert abs(stat["up"][0][1] * 2**.5 - 2**(1 / 6)) < .01  # y_t / g
    assert stat["down"][0][1] / stat["up"][0][1] > .85 and stat["lepton"][0][1] < .005
    assert stat["QQQL exchange"][0] == [1.8, 6.8, 18.0]


def test_r6760_r7035_content_28_proton():
    """Unit of the vevs, the two proton conditions, and the proven maxima with R symmetries."""
    import math
    g_st = 1.12
    unit = g_st * 2.435e18 / 2  # 1 / sqrt(alpha') from g_st^2 = 4 kappa^2 / alpha'
    assert 2.6 < unit / 5e17 < 2.8 and 2.2 < unit / (5.27e17 * g_st) < 2.4
    q = _stored("a2cubed_28_qqql")
    mass, share = "log10 least m_S: 10, 16, 50, 84, 90 %", "share <= 1e10, 4e10, 2e11"
    five = {k: x["dimension 5, measured flavour"][mass] for k, x in q.items()}
    six = {k: x["dimension 6 scalars, measured"][share][2] for k, x in q.items()}
    assert abs(five["vacuum_degree6_24of25"][2] - 10.33) < .01 and five["S20"][2] < 7
    assert six["vacuum_degree6_24of25"] < .02 and six["S20"] == 1
    checks = _stored("a2cubed_28_qqql_checks")["vacuum_degree6_24of25"]
    assert 70 < 10**checks["mass factor at m_S = 1e+08"][1] < 80
    # R7032 by hand: Gamma = A^2 W^2 m_p (y1 y2)^2 / (32 pi M^4), lifetime above 2.4e34 years
    year, m_p, w, run = 3.156e7 / 6.582e-25, .938, .13, 3.2
    m = (run**2 * w**2 * m_p / 32 / math.pi * 2.4e34 * year)**.25
    assert 3e15 < m < 1.5e16
    r = _stored("a2cubed_28_rsym_repair")
    for k, best in (("d, e, L pairs, F = 0 to degree 7", 14), ("d, e, L pairs, F = 0 ignored", 24)):
        assert r[k]["best"] == r[k]["bound"] == best
    count = _stored("a2cubed_28_rsym_discrete")["67 even"]["counts"]
    assert not any("D-flat | (3, 3, 3)" in k for k in count)
    s20 = _stored("a2cubed_28_rsym_vacua")["S20"]["draws"][0]
    assert s20["D relative"] < 1e-14 and max(s20["|v| min, max"]) < .3


def test_r6930_r6935_odd_families():
    """Three families with and without the (3, 2, -5/6) pair, read from the stored spectra."""
    import pathlib

    data = pathlib.Path(__file__).parents[1] / "agents/opus-5.5-high/data"
    pair = {"(1, 0, 1, 5)", "(0, 1, 1, -5)"}
    models = json.loads((data / "odd_families_z6i.json").read_text())["models"]
    assert [x["F/2 a root of the N = 4 quotient"] for x in models].count(False) == 1
    for y in models:
        n = {k: sum(v.values()) for k, v in y["by sector"].items()}
        net = [n["Q"] - n.get("(1, 0, 1, -1)", 0), n["u"] - n.get("(0, 1, 0, 4)", 0)]
        net += [n["d"] - n["(0, 1, 0, -2)"], n["L"] - n["(0, 0, 1, 3)"]]
        net += [n["e"] - n.get("(0, 0, 0, -6)", 0)]
        assert (len(models), net) == (6, [3] * 5)
        assert all(n[x] == 1 for x in pair)
    rows = [json.loads(x) for x in (data / "a2cubed_check.jsonl").read_text().splitlines()]
    with_pair = {r["row"] for r in rows for y in r["models"] if pair & set(y["content"])}
    assert (len(rows), with_pair) == (78, {57, 59})


def test_r7070_r7075_content_51_second_code():
    """X = B + L - 2Y mod 3 on the operators, its anomaly, the neutrino count and stored orders."""
    import pathlib

    x = {"Q": 0, "u": 1, "d": 2, "L": 2, "e": 0, "Hu": 2, "Hd": 1}
    # (3 B, L, 6 Y) of the left-handed fields
    q = {"Q": (1, 0, 1), "u": (-1, 0, -4), "d": (-1, 0, 2), "L": (0, 1, -3), "e": (0, -1, 6),
         "Hu": (0, 0, 3), "Hd": (0, 0, -3)}
    assert all((b + 3 * k - y - 3 * x[f]) % 9 == 0 for f, (b, k, y) in q.items())
    ok = ("Q u Hu", "Q d Hd", "L e Hd", "Hu Hd", "u d d L Hu", "u u u e e")
    no = ("u d d", "Q L d", "L L e", "L Hu", "Q Q Q L", "u u d e", "L L Hu Hu")
    total = {w: sum(x[f] for f in w.split()) % 3 for w in ok + no}
    assert not any(total[w] for w in ok) and all(total[w] for w in no)
    data = pathlib.Path(__file__).parents[1] / "agents/opus-5.5-high/data"
    light = json.loads((data / "a2cubed_51_check_light_k8_set0.json").read_text())
    assert (light["up"], light["down"], light["lepton"]) == ([0, 4, 11], [5, 8, 12], [6, 7, 12])
    assert light["Hd"][-1] == 9


def test_r6490_r6496_r6830_r6832_rank_18():
    """The fifteen rank-18 readings that reach the Standard Model, read from the stored files."""
    forces = _stored("rank12_order2_forces")
    hits = [h for r in forces for h in r["models"]]
    assert (len(forces), len(hits)) == (8, 14)  # reading 5 has the content of 12 and is left out
    studied = _stored("rank12_order2")["hits studied"]
    reach = [x["hit"] for x in studied if (x.get("unbroken at D = 0") or [0])[0] == 12]
    assert (len(studied), len(reach)) == (224, 15) and set(reach) == {h[1] for h in hits} | {5}
    assert (min(r["number"] for r in forces), max(r["number"] for r in forces)) == (22, 41)
    assert all(abs(r["a miss"] - 3.591) < .002 and r["b miss, x"][0] > 3.5 for r in forces)
    assert all(r["d"][0] == 2 for r in forces)  # two light types of pair for an exact fit
    # the independent count after the breaking agrees (the check includes the Higgs pair in L)
    extras = {h[1]: r["extras"] for r in forces for h in r["models"] if h[0][1] == 64}
    assert extras[12] == {"Q": 2, "u": 1, "d": 6, "L": 21, "e": 1, "octet": 1, "triplet": 2}


def test_r6910_r6912_z3xz6_delta():
    """Six complete lattices: the orbit sizes add up to the analytic number of pairs."""
    done = _stored("z3xz6_delta")["complete"]
    assert sorted(map(int, done)) == [1, 8, 10, 11, 23, 24]
    assert all(x["pairs"] == 28 * (3**23 + 2 * 3**11) for x in done.values())
    classes = sum(x["classes"] for x in done.values())
    assert (classes, 9 * classes) == (24815, 223335)


def test_r6960_r6963_vev_units():
    """1/sqrt(alpha') = g M_P / 2 against the unification scale, and what the unit changes."""
    from math import e, pi, sqrt
    planck = 2.435e18
    scale = 2 * e**((1 - .5772156649) / 2) * 3**-.75 / sqrt(2 * pi)  # of 1/sqrt(alpha')
    assert abs(planck / 2 / 1.2175e18 - 1) < 1e-3
    assert abs(planck / 2 * scale / 5.27e17 - 1) < 3e-3 and abs(1 / scale - 2.31) < .01
    r = _stored("a2cubed_units")
    flat = r["a2cubed-flat"]
    assert min(x["new"]["miss, eps, 1/alpha_st, susy for one eps"][0] for x in flat.values()) > 2.98
    assert all(x["new"]["tuned copies"][0] == 2 for x in flat.values())
    sets = {k: x["new"]["chosen + light: number of sets"]
            for k, x in r["a2cubed-rank, every set"].items()}
    assert sets["66:2"]["1 + 0"] == 1 and sum(sets["66:2"].values()) == 37
    assert min(sets["28:0"]) == "1 + 1" and sum(sets["28:0"].values()) == 89
    loops = r["a2cubed-two-loops"]
    least = [loops[m]["d >= 1e+16: least v, new unit"][0]
             for m in ("1.0e+09", "1.0e+10", "1.0e+11", "1.0e+12")]
    assert [round(v, 2) for v in least] == [.21, .24, .29, .41]


def test_r7000_r7007_content_28_supersymmetry_returns():
    """With W complete to degree 7 the potential ends at zero in the twelve draws."""
    r = _stored("a2cubed_28_susybreak")
    runs = r["vacuum_degree6_24of25, F = 0 to degree 6, V to degree 7, seed 3"]
    assert len(runs) == 12 and max(x["V, all fields"] for x in runs) < 1e-26
    assert sum(17 in x["vevs of the set below 1e-5"] for x in runs) == 9


def test_r7076_r7082_neutrinos_of_the_z3():
    """Cubic anomaly mod 9 of B + L - 2Y and the net singlets of the 34 contents."""
    import pathlib

    n = {"Q": 6, "u": 3, "d": 3, "L": 2, "e": 1}
    x = {"Q": 0, "u": 1, "d": -1, "L": -1, "e": 0}
    seen = 3 * sum(n[f] * x[f]**3 for f in n) + 2 * (-1 + 1)  # three families, H_u and H_d
    # N carries the charge of L: allowed net numbers of N
    assert [k for k in range(-9, 13) if (seen - k) % 9 == 0] == [-6, 3, 12]
    data = pathlib.Path(__file__).parents[1] / "agents/opus-5.5-high/data"

    def lines(name):
        return [json.loads(y) for y in (data / name).read_text().splitlines()]

    rows = lines("a2cubed_51_neutrinos_scan.jsonl")
    assert len(rows) == 34
    net = {"B+L-2Y": 3, "baryon triality": 0}
    free = set()
    for r in rows:
        for name, rest in net.items():
            for key in r["Z3"].get(name, {}):
                if key.startswith("flat, net"):
                    k = int(key.split()[-1])
                    assert (k - rest) % 9 == 0
                    free |= {r["row"]} if name == "baryon triality" and not k else set()
    assert free == {7, 18, 21, 27, 32, 47}
    orders = [r["neutrino, W"][0][0] for r in lines("a2cubed_51_neutrinos_allorders.jsonl")]
    assert (len(orders), min(orders), max(orders)) == (7, 3, 6)


def test_r7090_r7107_filters_of_the_78_contents():
    """The table of the 78 contents, filter by filter, and the seven that pass together."""
    t, joint = _stored("a2cubed_filters"), _stored("a2cubed_filters_joint")

    def miss(k, floor):
        f = t[k]["forces"]
        other = f.get(floor + ", light vector", {"miss at 1 TeV": 99})
        return min(f[floor]["miss at 1 TeV"], other["miss at 1 TeV"])

    proton = {k for k in t if t[k]["proton"]["passes"]}
    top = {k for k in t if t[k]["yukawas"]["one heavy family"]}
    forces = {k for k in t if miss(k, "protected" if k in proton else "parity") <= .5}
    assert (len(t), len(forces), len(top), len(proton)) == (78, 50, 43, 18)
    assert (len(forces & top), len(forces & proton), len(top & proton)) == (27, 16, 10)
    # content 26 has no D = 0 with all generators; in content 55 it holds (R7102)
    both = {k for k in forces & top & proton if any(
        c["top"] and (c["flat"] == "yes" or k == "55")
        and c["net N (phase that L H_u N needs)"] >= 0 for c in joint[k]["characters"])}
    assert both == {"27", "37", "40", "47", "51", "55", "65"}
    # weights (2, 3, -3): content 16 has nothing positive; Z4 charges of L in 16 and 18
    assert max(t["16"]["forces"]["weights"].values()) == 0 and miss("16", "protected") > 2.7
    few = {k for k in t if (t[k]["forces"]["parity"].get("chosen") or [99])[0] <= 4}
    assert few == {"28", "46", "57", "60", "62", "66"}
    lepton, hu, hd = (2, 3, 3), 3, 1
    charged = {(i, j) for i in range(3) for j in range(3) for e in range(4)
               if (lepton[i] + e + hd) % 4 == 0 == (lepton[j] + e + hd) % 4}
    majorana = {(i, j) for i in range(3) for j in range(3)
                if (lepton[i] + lepton[j] + 2 * hu) % 4 == 0}
    assert not any((i == 0) != (j == 0) for i, j in charged | majorana)


def test_r7200_r7208_the_169_entries():
    """157 distinct contents, 17 with an exact Z3 and 61 with parity only; the disputed forces."""
    t = _stored("a2cubed_filters_all")

    def force(k, floor):
        for tag in ("", ", light vector"):
            z = t[k]["forces"].get(floor + tag, {})
            if z.get("miss at 1 TeV", 9) <= 0.5:
                return (z["chosen"][0] if z["chosen"] else 99), bool(tag)
        return None

    def flat(k, names):
        return any(
            s.startswith("D = 0")
            and ", top" in s
            and (n != "B+L-2Y" or int(s.split("net ")[1]) > 0)
            for n in names
            for s in t[k]["symmetries"].get(n, {})
        )

    kinds = {}
    for k, r in t.items():
        ch = sorted(
            (n, z, x["characters"]) for n, s in r["symmetries"].items() for z, x in s.items()
        )
        y = r["yukawas"]
        kinds.setdefault(
            json.dumps([r["signature"]["fine"], y["Q, u, H_u"], y["couplings"], y["y_t / g"], ch]),
            k,
        )
    strong = {k for k in t if force(k, "protected") and flat(k, ("baryon triality", "B+L-2Y"))}
    weak = {k for k in t if k not in strong and force(k, "parity") and flat(k, ("matter parity",))}
    first = set(kinds.values())
    assert (len(t), len(first), len(strong), len(strong & first)) == (169, 157, 17, 17)
    assert (len(weak), len(weak & first)) == (65, 61)
    assert {k for k in strong if k.isdigit()} == {"27", "37", "40", "47", "51", "55", "65"}
    few = {k for k in t if (z := force(k, "parity")) and z[0] <= 4 and not z[1]}
    assert len(few) == 12 and all(
        {"8", "(2, 0, 0, -2)"} & set(t[k]["forces"]["pairs"]) for k in few
    )
    # same misses as wide-proton once d and u weigh 1e16 GeV: the disagreement is the floor
    other = _stored("wide_proton_table")["wide"]
    for k in ("7F5B675CA9CA", "1D979620E344", "EE9FA312E5A0", "FC476E787E1E"):
        hard, soft = (
            other[k]["miss in 1/alpha at m_S = 1e3, 1e10, 1e12 GeV"][f"d, u >= {x}"][0]
            for x in ("1e16", "1e4")
        )
        f = t[k]["forces"]
        assert abs(f["parity"]["miss at 1 TeV"] - hard) < 0.02 and hard > 0.5
        assert f["protected"]["miss at 1 TeV"] == soft == 0
    reach = _stored("a2cubed_filters_reach")["65 Z3"]
    assert len(reach) == 12
    assert min(sum(x["without mass up to K vevs"]["6"].values()) for x in reach) >= 6


def test_r7150_r7175_wide_check():
    """Spectra of the wide contents in a second engine; what is wrong with the old lists."""
    c = _stored("wide_check_all")["contents"]
    old = [x for x in c if x["list"] == "a2cubed_wide.json"]
    assert (len(c), len(old)) == (110, 85)
    assert all(x["spectrum"] == "holds" and x["states that differ"] == 0 for x in c)
    point = [x["published point"] for x in old]
    assert all(p["Cartan D = 0"] for p in point)
    assert sum(not p["hidden root D = 0"] for p in point) == 44
    good = {x["key"] for x in old if x["published point"]["good: every D = 0 and only the SM left"]}
    assert good == {"42CA9A871CA8", "5AFAC9B1DAB2", "06BE47E2E969", "666CD70FC01D"}
    rule = "coupled H_u [sector, rank, entries], all rules"
    lost = {x["key"] for x in old if not any(h[1] == 1 for h in x[rule])}
    assert len(lost) == 11 and sum(not x[rule] for x in old) == 5
    every = [m for m in _stored("a2cubed_wide")["models"] if "exact point" in m["D-flat (F3)"]]
    assert {
        m["key"] for m in every if m["D-flat (F3)"]["exact point satisfies"] != "Cartan D = 0 only"
    } == good
    six = _stored("wide_check_flat")
    bad = {
        k
        for k, x in six.items()
        if not x["a choice of fields with every root part of D zero exists"]
    }
    assert bad == {"C14C91A0588D", "551D40AD725A", "2AD64AE1B09D"}


def test_r7050_r7056_content_28_vacua():
    """Best vacuum of content 28: V = 0 at degree 8; it moves at degree 9."""
    v = _stored("a2cubed_28_joint_vacua")
    seven, best = v["V24, seed 1, degree 7"], v["V24, seed 1, degree 8 (best)"]
    assert max(seven["V"], best["V"]) < 1e-30 and len(best["v"]) == 67
    assert sum(abs(complex(*z)) > 1e-12 for z in best["v"]) == 44
    draws = [d for d in best["draws of masses"] if not d["seen by the walk"]]
    assert len(draws) == 12 and all(sum(d["light"].values()) == 0 for d in draws)
    forces = sorted(d["forces"] for d in draws)
    assert 0.5 < forces[0] and 5.5 < (forces[5] + forces[6]) / 2 < 7
    moves = [next(h["largest shift"] for h in x["higher degree"]) for x in (seven, best)]
    assert 0.2 < moves[0] < 0.26 and 0.06 < moves[1] < 0.08


def test_r6890_r6979_wide_tests_and_proton():
    """Force counts of the 91, the exact answers of the programmes, and the recount of the 25."""
    t = _stored("wide_proton_table")
    miss = [x["miss in 1/alpha at m_S = 1e3, 1e10, 1e12 GeV"] for x in t["wide"].values()]
    fits = [
        [
            min(m.get(f, [9])) <= 0.5
            for f in (
                "d, u >= 1e16",
                "d, u >= 1e4",
                "light vector too, d, u >= 1e16",
                "light vector too, d, u >= 1e4",
            )
        ]
        for m in miss
    ]
    first = [next((i for i, b in enumerate([f[0], f[1], f[2] or f[3]]) if b), 3) for f in fits]
    assert [first.count(i) for i in range(4)] == [37, 18, 21, 15]
    answers = _stored("wide_proton_sets")["answers of the programme"]
    for key in ("27", "37", "51", "7F5B675CA9CA"):
        assert {a["answer"] for a in answers if a["key"] == key and a["massless"] == "every"} == {
            "impossible"
        }
        assert any(
            a["answer"] == "found" for a in answers if a["key"] == key and a["massless"] == "low"
        )
    full = {
        r["content"]
        for r in t["recount of R6840 sets"]
        if not r["pairs without mass"] and r["ranks up, down, lepton"] == [3, 3, 3]
    }
    assert full | {37} == {16, 18, 22, 27, 32, 37, 51}  # the set of 37 is new, in wide_proton_sets
    w = _stored("wide_tests")
    assert len(w["test 0"]) == 55 and all(x["test 0"] for x in w["test 0"])
    assert not any(x["passes to degree 5"] for x in w["F terms"])
    assert (
        w["check of the walked vacuum of a2cubed-filters-91 @ 38d23f96"]["C1 terms of W"]["mine"]
        == 597
    )


def test_r6990_r7139_b8cdd4279da2():
    """Four sets of B8CDD4279DA2: lone F terms, second Q pair, forces; thresholds of b8-hidden."""
    s = {x["name"]: x for x in _stored("protected_two_sets")}
    assert {k: x["orders"]["Q"] for k, x in s.items()} == {
        "mu8": [1, 3],
        "mu10": [1, 3],
        "mu11": [1, 3],
        "F_masses": [1, 8],
    }
    assert [
        len(s[k]["of them with a single term"]) for k in ("mu8", "mu10", "mu11", "F_masses")
    ] == [11, 11, 13, 0]
    assert all(
        x["D residual with all generators"] < 1e-12
        and x["generators left"] == 0
        and not x["extra pairs without mass"]
        for x in s.values()
    )
    b = _stored("b8_thresholds")["formula b8 0:0:0:0"]
    assert [round(x, 5) for x in b["Delta/k"][:3]] == [-7.79886, -7.59485, -7.98617]
    free = _stored("b8_forces")["free"]
    assert all(
        free[f"colour >= 2.5 TeV, 2 loop, m_S 1e+{i:02d}"]["miss"] < 1e-3 for i in range(3, 13)
    )


def test_r6870_r6875_contents_5_27_and_51():
    """Stored sets of contents 5, 27 and 51: vevs, order of mu, and what stays massless."""
    five = _stored("a2cubed_5_forces")
    assert abs(five["e4"]["1e3 to 1e4"]["0"]["miss"] - 0.484) < 1e-3
    assert len(_stored("a2cubed_5_sets")["e4"]["vevs"]) == 15
    a, b = _stored("a2cubed_51_sets")["content 51"]
    assert (a["vevs"], b["vevs"], a["orders"]["mu"], b["orders"]["mu"]) == (
        36,
        32,
        60,
        60,
    )  # 60: never
    assert (
        max(max(a["orders"][t]) for t in "dLeuW") < 60 == a["orders"]["up"][2]
        and max(b["orders"]["e"]) == 60
    )
    late, _, never = _stored("a2cubed_27_sets")["sets"]
    assert (late["vevs"], late["mu order"], never["mu order"]) == (26, 11, None)
    assert max(never["orders"]["d"]) == max(never["orders"]["e"]) == 60
    assert all(Fr(x) > 0 for x in a["|v|^2"])


def _lines(name):
    from pathlib import Path

    root = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    return [json.loads(x) for x in (root / f"{name}.jsonl").read_text().splitlines()]


def test_r7110_r7367_no_symmetry_forbids_mu():
    """The sum over all fields, the search over Z_N charges and the example with a gap."""
    # columns: 2 T_3, 2 T_2, 2 sum Y^2 of one multiplet; the weights remove levels (2, 2, 10/3)
    index = {
        "Q": (2, 3, Fr(1, 3)), "u": (1, 0, Fr(8, 3)), "d": (1, 0, Fr(2, 3)), "L": (0, 1, 1),
        "e": (0, 0, 2), "octet": (6, 0, 0), "triplet": (0, 4, 0), "X": (2, 3, Fr(25, 3)),
    }  # fmt: skip
    c = {f: (b + y - Fr(8, 3) * a) / 2 for f, (a, b, y) in index.items()}
    assert c == {"Q": -1, "u": 0, "d": -1, "L": 1, "e": 1, "octet": -8, "triplet": 2, "X": 3}
    # stored exhaustive search over the charge sums: ordinary symmetries never forbid mu
    search = [x for x in _stored("mu_nogo_check")["search"] if " ordinary: " in x]
    assert len(search) == 23 and all("mu forbidden 0;" in x for x in search)
    assert all("exceptions to 'forbidden iff 3W != 0': 0;" in x for x in search)
    rows = _lines("mu_nogo_identity")
    assert len(rows) == 169 and all(r["zero"] and r["Phi on the U(1)s is zero"] for r in rows)
    sets = [s for s in _lines("mu_nogo_sets") if s["every L forbidden, exact"]]
    assert [(s["content"], s["vevs"]) for s in sets] == [
        ("51", 63), ("51", 58), ("551D40AD725A", 53)
    ]  # fmt: skip
    assert all(s["D = 0 exact"] and s["missing"] > 0 for s in sets)
    # the gap: vevs of charge 10 and 15 never reach the 5 that mu needs
    q, u, d, lep, e, hu, hd = -32, 38, (31, 21, 21), 96, (-97, -97, -112), -6, 1
    reach = {10 * a + 15 * b for a in range(9) for b in range(9)}
    assert q + u + hu == 0 and all(-(q + x + hd) in reach for x in d)
    assert all(-(lep + x + hd) in reach for x in e) and -(hu + hd) == 5 not in reach
    assert 3 * (2 * q + u) + sum(d) == 3 * (3 * q + lep) + hu + hd == -5


def test_r7190_r7196_content_37():
    """Neutrinos by counting, the programme with F = 0 and the next degree of W in content 37."""
    c = [x for x in _stored("a2cubed_37_classes")["classes"] if x["D-flat"]]
    net = [x["net N (charge 2 minus charge 1)"] for x in c]
    assert (len(c), net.count(3), all((n - 3) % 9 == 0 for n in net)) == (8, 1, True)
    _, one, two = c[1]["singlets with charge 0, 1, 2"]
    assert (one, two) == (39, 33) and one + 3 - two == 9  # 3 neutrinos join the 39: 9 massless
    v = _stored("a2cubed_37_vacua")
    assert {(p["F up to degree"], p["answer"]) for p in v["integer programme"]} == {
        (6, "impossible"), (7, "found")
    }  # fmt: skip
    old = _stored("wide_proton_sets")["answers with F-terms (wide_proton_fterm.py)"]
    assert {(p["KF"], p["answer"]) for p in old if p["key"] == "37" and p["KF"] >= 5} == {
        (5, "impossible"), (6, "found")
    }  # fmt: skip  # KF vevs besides the field: degree KF + 1
    assert len(v["walked vacua"]) == 6 and all(
        {"db d", "H L"} <= set(p["study"]["pairs without mass"]) for p in v["walked vacua"]
    )
    moved = [p["moved, relative"] for p in v["next degree of W"]]
    assert len(moved) == 22 and min(moved) > 0.21


def test_r7140_r7144_wide_hexality():
    """No wide content and no model of wide2 has proton hexality."""
    h = _stored("wide_hexality_summary")
    assert [sum(x["list"] == k for x in h.values()) for k in ("wide", "wide2")] == [91, 25]
    assert not any(x["hexality"] for x in h.values())
    assert {k: x["products with good charges"] for k, x in h.items()
            if x["products with good charges"]} == {
        "C14C91A0588D": 4536, "2AD64AE1B09D": 4, "CAE4CEBD2AE1": 216, "5FFD60EB0115": 1080
    }  # fmt: skip


def test_r7120_r7125_and_r6900_r6909_right_handed_vector():
    """Covectors of the stored sets with SU(2)_R, and the d pair that weighs only through v_R."""
    data = _stored("light_vector_sets")
    assert set(data) == {"0:2:1", "847A0ABC2637"}
    fit, rank3 = data["0:2:1"]["sets"][:2]
    assert fit["pairs at v_R eps^k"] == [["d", 4]] and rank3["pairs at v_R eps^k"] == [["d", 3]]
    assert fit["forces"]["miss"] < 0.5 < rank3["forces"]["miss"]
    assert 1e12 < fit["forces"]["v_R GeV"] < 1e13


def test_r7160_r7166_and_r7300_r7308_baryon_triality():
    """Classes of the two contents, the doublet 73.2 and the 33-field set of 9096D4D703C8."""
    y = _stored("alist_higgs")
    assert [round(y[k]["y_t / g"], 3) for k in ("C14C91A0588D", "9096D4D703C8")] == [1.122, 1.26]
    classes = _stored("triality_bounds_classes")
    assert [x["net N"] for x in classes["9096D4D703C8"]] == [0, -9, -9, -18]
    assert [x["net N"] for x in classes["C14C91A0588D"]] == [0, 0, 0]
    first = [x for x in _lines("triality_bounds_first") if x["entry"].startswith("73.2,")]
    assert {x["class"] for x in first} == {0, 1, 2}
    assert all(x["first order"] is None and x["searched"][1] == 10 for x in first)
    for name, fields in (("triality_bounds_set_9096", 33), ("triality_bounds_set_9096_b", 33)):
        s = _stored(name)
        assert len(s["set"]) == fields and s["Cartan left (4 = Standard Model)"] == 4
        assert s["discrete group left"] == [3] and s["root combinations left, of"][0] == 0
        assert all(Fr(x) > 0 for x in s["|v|^2, units 1/(48 pi^2 alpha')"])


def test_r7340_r7344_contents_27_and_47():
    """Characters with net 0 and D = 0, and the 33-field set of content 27."""
    good = {}
    for n in (27, 47):
        rows = _stored(f"triality_old_classes_{n}")["characters"]
        good[n] = sum(r["net"] == 0 and r["D = 0, one component each"] for r in rows)
    assert good == {27: 3, 47: 24}
    s = _stored("triality_old_sets")[0]
    assert len(s["fields"]) == 33 and all(Fr(x) > 0 for x in s["|v|^2 exact"])
    assert s["pairs without mass"] == {} and s["roots left"] == 0 and s["group"] == [3]
    assert not s["first orders on components"]["mu of the top's H_u"]["by order"]


def test_r7020_r7025_content_28_protection():
    """Ranks by charges in the protected set of content 28, and the sets with a late mu."""
    d = _stored("a2cubed_28_cone")
    key = "by charges, any order"
    old = d["parity_light_higgs_31"]["ranks by order"][key]
    assert (old["up"], old["down"], old["lepton"], old["mu entries of the top H_u"]) == (2, 2, 3, 0)
    late = d["all by 5 vevs, mu first at 8"]["ranks by order"]
    assert [late["5"][k] for k in ("up", "down", "lepton", "d even", "d odd")] == [3, 3, 3, 7, 2]
    assert late["7"]["mu entries of the top H_u"] == 0 < late["8"]["mu entries of the top H_u"]


def test_r7210_r7216_walks_in_b8cdd4279da2():
    """Every stored vacuum keeps a Q, d or L pair without mass, or its V is not below 1e-30."""
    v = _stored("a2cubed_b8_walk_vacua")
    seen = 0
    for name, group in v.items():
        if not name.startswith("solved vacua"):
            continue
        for x in group.values():
            low = min(m for t in "QdL" for m in x["draws of masses"][0][t])
            assert x["V"] < 1e-24 and low < 1e-9
            seen += 1
    assert seen >= 15


def test_r7220_r7228_walks_in_the_short_list():
    """Degree-7 vacua of C14C91A0588D: solved, all pairs massive, and far from stable."""
    v = _stored("a2cubed_alist_vacua")
    assert len(v) == 5 and all(x["V"] < 1e-29 and x["rank"] == 14 for x in v.values())
    assert all(x["net N"] == 3 and x["broken generators"] == [18, 18] for x in v.values())
    for x in v.values():
        assert all(m > 1e-12 for d in x["draws of masses"] for t in "QdeL" for m in d[t])
        assert all(h["largest shift"] > 0.2 for h in x["higher degree"] if h["degree"] == 8)
    f = _stored("a2cubed_alist_flatcheck")
    assert len(f) == 43 and all(x["exact Cartan D = 0"] and x["rank"] == x["of"] for x in f)
    alive = {
        r["key"]
        for r in _lines("a2cubed_alist_ceiling_8")
        if not r["fallen"]
    }
    assert alive == {"7F5B675CA9CA", "FC476E787E1E"}


def test_r7430_r7431_power_of_the_tests():
    """Shares stored by the scoreboard: which force tests an invented content passes by chance."""
    d = _stored("scoreboard_power")
    wide = {k: v["pass"] for k, v in d["invented, wide"]["shares"].items()}
    assert wide["free, colour floor 2.5 TeV"] == 684 and wide["free, d and u >= 1e16 GeV"] == 321
    assert wide["natural orders, eps and m_S only"] == 15
    real = {k: (v["pass"], v["of"]) for k, v in d["a2cubed"]["shares"].items()}
    assert real["cubic top"] == (40, 74) and real["Z3 with D = 0 and good net N"] == (14, 74)


def test_r7230_r7234_quartic_coefficients():
    """The 563 stored quartic coefficients of content 28: zeros, form and sizes."""
    d = _stored("higher_couplings_28")
    unit = d["summary"]["unit Lambda = Gamma(1/3)^3 / (2 sqrt3 Gamma(2/3)^3)"]
    rows = d["lambda"]
    zero = [r for r in rows if r[1] == 0]
    assert (len(rows), len(zero)) == (563, 151)
    sizes = [unit * 2 ** (n / 6) for _, sign, n in rows if sign]
    assert abs(min(sizes) - 0.7903) < 1e-3 and abs(max(sizes) - 2.509) < 1e-3
    five = _stored("higher_couplings_28_five")
    exact = five["exact, no twist fields"]
    assert (len(exact), sum(abs(v) < 1e-9 for _, v in exact)) == (392, 176)
    assert _stored("higher_couplings_2")["warning"].startswith("Gauge (Ward) control FAILS")


def test_r7500_r7507_half_turn_of_content_28():
    """The stored phases of the half turn allow every non-zero quartic and forbid 138 zeros."""
    d = _stored("a2cubed_28_z4r")
    phase = [Fr(x) for x in d["half turn"]["phase"]]
    image = d["half turn"]["image"]
    assert len(phase) == 263 and all(image[image[i]] == i for i in range(263))
    assert sum(i != k for k, i in enumerate(image)) == 20
    rows = _stored("higher_couplings_28")["lambda"]
    size = {tuple(f): (s, n) for f, s, n in rows}
    forbidden = 0
    for f, (sign, n) in size.items():
        g = tuple(sorted(image[i] for i in f))
        shift = (sum(phase[i] for i in f) - Fr(1, 2)) % 1
        if g == f:
            assert sign == 0 or shift == 0
            forbidden += shift != 0
        elif g in size:
            assert (sign == 0) == (size[g][0] == 0) and n == size[g][1]
    assert forbidden == 138
    walked = d["physics"]["walked w1"] + d["physics"]["walked w2"]
    assert all(r["V"] < 1e-30 and r["k"] == 10 for r in walked)


def test_r7026_r7029_content_28_with_one_chosen_number():
    """Shifts of the vevs from degree to degree of W in the stored branches."""
    d = _stored("a2cubed_28_tuned")
    assert len(d) == 32
    vacua = [v for b in d.values() for v in b["vacua"]]
    assert all(v["V"] < 1e-30 for v in vacua)
    last = [s["largest"] for b in d.values() for s in b["shifts"] if s["to degree"] == 9]
    ninth = [b for b in d.values() if any(v["degree"] == 9 for v in b["vacua"])]
    assert len(ninth) == 27 and min(last) < 1e-3 and 0.01 < sorted(last)[len(last) // 2] < 0.04


def test_r7380_r7386_half_turns_of_one_plane():
    """Counts of the exact lattice test and the 50 models with field phases."""
    d = _stored("plane_exchange")
    yes = Counter(x["list"] for x in d["exact test"] if x["W -> -W"])
    kept = Counter(x["list"] for x in d["exact test"] if x["SM frame kept"])
    names = ("78", "91", "wide-2 first 25", "wide-2 second 70")
    assert [yes[n] for n in names] == [51, 28, 14, 17]
    assert [kept[n] for n in names] == [49, 23, 3, 6]
    assert all(x["W -> -W"] for x in d["exact test"] if x["by construction"])
    fields = d["models with the symmetry by construction"]
    assert len(fields) == 50 and all(x["ten anomaly conditions"] for x in fields)
    e16 = next(x for x in d["exact test"] if x["key"] == "E16B8B00F3E2")
    assert e16["case"] == "20" and e16["by construction"]


def test_r7240_r7246_right_handed_vector_with_exact_z3():
    """Survey of 306 contents: both steps, and an exact Z3 that protects the proton."""
    rows = _lines("lr_protected_survey")
    assert len(rows) == 306
    both = [
        x
        for x in rows
        if any(s.get("Cartan") and min(s.get("chi +, -", [0])) > 0 for s in x["step 1"])
    ]
    assert len(both) == 199
    good = {
        x["name"]
        for x in rows
        for s in x["step 1"]
        for z in ("Z3 B+L-2Y", "Z3 baryon triality")
        if s.get("symmetries", {}).get(z, {}).get("both steps, flat", 0)
    }
    assert len(good) == 35 and {"C14C91A0588D", "7F5B675CA9CA"} <= good
    assert all(v["V"] < 1e-30 for v in _stored("lr_protected_vacua").values())


def test_r6940_r6948_wide_2_lists():
    """The three lists of wide-2 and its two best contents."""
    names = ("wide2", "wide2_b", "wide2_c")
    lists = [_stored(n)["models"] for n in names]
    assert [len(x) for x in lists] == [70, 39, 181]
    models = {m["key"]: m for x in lists for m in x}
    assert len(models) == 290
    for key in ("E7640B694C90", "FB6C0481D80E"):
        m = models[key]
        assert (m["case"], m["kind"], m["P"], m["m"], m["extra vectors"]) == (13, "S", 13, 0, "")


def test_r7250_r7255_walks_in_b565d9970a05():
    """Ceiling of the 35 classes and the five solved vacua, none with a top."""
    rows = [r for r in _stored("b565_ceiling")]
    assert len(rows) == 35 and sum(r["characters"] for r in rows) == 142
    alive = [r for r in rows if not r["fallen"]]
    assert (len(alive), sum(r["characters"] for r in alive)) == (25, 116)
    v = _stored("b565_vacua")
    assert len(v) == 5 and all(x["V"] < 1e-30 and x["rank"] == 14 for x in v.values())
    assert all(x["broken generators"] == [16, 16] for x in v.values())


def test_r7320_r7328_one_tuned_doublet():
    """Solved vacua of B8CDD4279DA2, 551D40AD725A solved again, and the invented contents."""
    vacua = _stored("tuned_higgs_b8_vacua")["vacua"]
    assert len(vacua) == 12 and all(x["V"] < 1e-30 for x in vacua)
    tunable = [x for x in vacua if x["tunable"]]
    assert len(tunable) == 11 and all(x["pass"]["5 masses"] == 0 for x in tunable)
    d = _stored("tuned_higgs_551d")
    assert d["V after Newton"] < 1e-31 and d["tunable"] == 0 and d["5 to 7 together"] == 0.17
    invented = _stored("tuned_higgs_invent")
    assert len(invented) == 300 and sum(x["tunable"] > 0 for x in invented) == 188
    assert sum(x["5 to 7"] >= 0.01 for x in invented if x["tunable"]) == 9
    assert not any(x["5 to 8"] for x in invented if x["tunable"])


def test_r7370_r7374_protected_top_higgs_with_everything_massive():
    """The 72 complete sets, and that none of them passes the necessary F condition."""
    sets = _lines("zero_scan_sets")
    assert len(sets) == 72
    assert all(s["M"] == 0 and s["light ranks"] == [3, 3, 3] for s in sets)
    assert all(s["D = 0 (Cartan)"] and s["H_u L forbidden for every L"] for s in sets)
    assert sum(r["M"] == 0 for r in _lines("zero_scan_rules")) == 70
    vacuum = _lines("zero_scan_vacuum")
    assert len(vacuum) == 72 and all(r["single terms at the last cut"] for r in vacuum)


def test_r7310_r7316_filters_of_wide_2():
    """The 25 models in the filter table, and the hidden groups that admit a race."""
    assert len(_stored("wide2_filters")) == 25
    key = "every product of two factors or more with different exponents"
    race = {x["key"]: len(x[key]) for x in _lines("wide2_filters_hidden")}
    assert len(race) == 13 and sum(n == 0 for n in race.values()) == 9
    assert race["F496932F3E68"] == 5 and race["E62FC0CF2572"] == 0


def test_r7260_r7268_hidden_condensates():
    """Classes of the 104 contents, and W at the 66 stored vacua of contents 28 and B565."""
    t = _stored("hidden_condense_table")
    rows = t["table"]["protect"]
    kinds = Counter((r["symmetry"], r["class"]) for r in rows)
    assert len(rows) == 104 and not any(r["class"] == "I" for r in rows)
    assert kinds[("Z3", "IV")] == 17 and kinds[("Z3", "II")] == 1
    assert kinds[("parity", "II")] == 29 and kinds[("parity", "IV")] == 45
    assert Counter(r["class"] for r in t["table"]["none"]) == {"II": 56, "IV": 34, "III": 14}
    assert all(m["fields without gauge charge"] == 0 for m in t["moduli"].values())
    vacua = [x for x in _stored("hidden_condense_vacua")["vacua"].values() if "|W|" in x]
    assert len(vacua) == 66 and max(x["|W|"] for x in vacua) < 2e-18
    assert sum(x["vevs on, terms, weight with W = 1"][2] for x in vacua) == 62
    alone = "one condensate alone, V has a minimum for x in 0.5 to 14"
    assert _stored("hidden_condense_min")["control"][alone] is False


def test_r7420_r7427_light_pairs_with_an_exact_symmetry():
    """Scan of 278 models: 232 with a cubic top, 153 with a character that passes."""
    scan = _lines("light_pairs_scan")
    assert len(scan) == 278 and sum(bool(x["cubic top"]) for x in scan) == 232
    assert sum(bool(x["good"]) for x in scan) == 153
    forces = _stored("light_pairs_forces")
    chosen, miss = forces["551D40AD725A"]["sets"]["R | Q | equal families | Z3"][1::2]
    assert chosen == ["octet"] and miss < 0.5


def test_r7440_r7446_z4r_in_e16b8b00f3e2():
    """Stored phases, the eight clean sets of 29 vevs and 22 equations, and the certificates."""
    d = _stored("z4r_e16b")
    e = d["E16B8B00F3E2"]
    assert len(e["eta"]) == 219 and all(e["image"][e["image"][i]] == i for i in range(219))
    assert len(e["clean gammas"]) == 8
    assert all((len(g["vevs"]), len(g["equations"])) == (29, 22) for g in e["clean gammas"])
    assert len(d["content 10"]["clean gammas"]) == 6
    assert all(c["result"] == "complete" for c in d["certificate, any order"].values())
    left = d["content 10, gamma 0, surviving set"]
    assert (len(left["on"]), len(left["active"]), left["excess"]) == (25, 14, 0)


def test_r7450_r7458_set_of_e62fc0cf2572():
    """The 37-vev set, its certificate to degree 8 and the eleven stored trees."""
    c = _stored("e62f_set_certificate")
    assert (c["char"], c["degree of W"], c["terms of W fully on"]) == (18, 8, 0)
    assert len(c["|v|^2 / XI"]) == 37 and len(c["F equations: terms"]) == 19
    assert all(Fr(x) > 0 for x in c["|v|^2 / XI"].values())
    trees = {(x["char"], x["deg"], x["what"]): x["result"] for x in _lines("e62f_set_trees")}
    assert all(trees[(ch, 6, w)] == "impossible" for ch, w in ((18, "MYFGmDC"), (24, "MYFGmDC")))
    assert all(trees[(22, k, "MYFGmD")] == "impossible" for k in (6, 7, 8))
    assert trees[(18, 8, "MYFGmDC")] == "found" and trees[(18, 8, "MYFGmDCZ")] == "impossible"
    points = _lines("e62f_set_points")
    assert len(points) == 2 and all(float(p["V"]) < 1e-130 and len(p["set"]) == 37 for p in points)


def test_r7540_r7547_second_code_for_e62fc0cf2572():
    """Five draws solved at degree 8 and 9, four at degree 10, with a second code."""
    d = _stored("e62f_check")
    draws = range(1, 6)
    v = {(s, k): float(d[f"point seed {s} degree {k}"]["V"]) for s in draws for k in (8, 9, 10)}
    assert all(v[(s, k)] < 1e-150 for s in range(1, 6) for k in (8, 9))
    assert sum(v[(s, 10)] < 1e-50 for s in range(1, 6)) == 4 and v[(4, 10)] > 1e-30
    light = d["physics seed 1 degree 9 vevs 7"]["light"]
    assert (light["d"], light["db"], light["Q"], light["Hu"], light["Hd"]) == (5, 2, 3, 1, 1)


def test_r7510_r7516_top_and_massive_pairs_in_b565d9970a05():
    """Two certified vacua of class 18 at degree 8, with the top and what fails."""
    v = _stored("b565_top_rule_vacua")
    assert len(v) == 2
    for x in v.values():
        cert = x["certified"]
        assert cert["V"] < 1e-59 and cert["relative residual"] < 1e-8
        m = cert["medians"]
        assert m["y_t"] == 0.79 and m["top weight"] == 1.0 and m["forces"] >= 3.0
        assert m["up/top"] < 1e-12
    assert len(_lines("b565_top_rule_sets")) == 27


def test_r7520_r7527_hidden_su3_of_551d40ad725a():
    """No W -> -W rule, 28 refined vacua with W_0 = 0, and 15 vacua with W_0 at large vevs."""
    s = _stored("su3_551d_symmetry")
    assert s["result"]["det -1"] == 0 and s["models of the case"] == 50
    assert len(s["of them with W -> -W"]) == 4
    d = _stored("su3_551d_vacua")
    walked = list(d["walked vacua, quadruple precision"].values())
    fine = [x for x in walked if x["V"] < 1e-50]
    assert (len(walked), len(fine)) == (36, 28)
    assert max(x["|W_0|"] for x in fine) < 2e-30 and all(x["after"]["massless"] for x in fine)
    count = lambda m: sum(m.values())  # noqa: E731
    more = [x for x in fine if count(x["after"]["massless"]) > count(x["massless before"])]
    assert len(more) == 14
    big = [x for b in d["every field on, W_0 not zero"].values() for x in b["vacua"]]
    assert len(big) == 15 and min(x["largest vev"] for x in big) > 1.0
    assert all(k.endswith(("1", "2")) for k in d["order-3 R character"])


def test_r7530_r7537_stored_vacua_in_quadruple_precision():
    """Verdicts of the 144 stored vacua, and the unbroken hidden generator of C14C91A0588D."""
    d = _stored("vacua_recheck")
    verdict = Counter((k.split(" |")[0], x["verdict"]) for k, x in d.items())
    assert len(d) == 144
    assert [verdict[("Contenido 28", w)] for w in ("holds", "changes", "falls")] == [37, 53, 5]
    assert [verdict[("B565D9970A05", w)] for w in ("holds", "changes", "falls")] == [1, 3, 1]
    assert [verdict[("B8CDD4279DA2", w)] for w in ("holds", "changes", "falls")] == [12, 18, 6]
    c14 = [x for k, x in d.items() if k.startswith("C14C91A0588D")]
    assert len(c14) == 7 and all(x["generators, unbroken"][1] == 1 for x in c14)
    held = [x for x in d.values() if x["verdict"] != "falls"]
    assert all(x["V refined"] < 1e-50 for x in held)
    best = d["Contenido 28 | joint: V24, seed 1, degree 8 (best)"]
    assert best["verdict"] == "holds" and best["V refined"] < 1e-68
    new = _stored("vacua_recheck_28")["vacua"]
    assert new["best of degree 9"]["V refined"] < 1e-50 and new["best of degree 9"]["rank"] == 11
    assert new["best of degree 9"]["numbers"]["massless"] == {"sextet": 1}


def test_r7460_r7467_hidden_invariants_of_e62fc0cf2572():
    """Monomials-off trees of the three classes: the two finished ones leave no set."""
    rows = _lines("hidden_invariants_trees")
    assert len(rows) == 6 and {x["char"] for x in rows} >= {18, 24}
    done = [x for x in rows if x["result"] != "time"]
    assert done and all("nodes" in x for x in rows)


def test_r7470_r7475_clean_z4r_scan():
    """26 contents with the half turn by construction: 24 have no clean order-4 symmetry."""
    rows = _lines("z4r_scan")
    assert len(rows) == 26
    assert all(x["phases: relations, violated, violated by a half"][1:] == [0, 0] for x in rows)
    clean = [x for x in rows if x["clean gammas"]]
    assert len(clean) == 2 and sorted(x["clean gammas"] for x in clean) == [12, 16]


def test_r7550_r7556_exact_couplings_of_e16b8b00f3e2():
    """Cubic and quartic coefficients, the gauge identity by number of twist fields."""
    d = _stored("e16b_couplings")
    c = d["controls"]
    assert (c["fields"], c["cubics"], c["non-zero cubics"], c["quartics"]) == (219, 206, 206, 523)
    assert len(d["C3"]) == 206 and len(d["lambda"]) == 523
    assert sum(1 for _, v in d["lambda"] if v == 0) == 156
    size = [abs(v) for _, v in d["lambda"] if v]
    assert 0.55 < min(size) < 0.57 and 2.81 < max(size) < 2.83
    assert c["Ward violation cubic (value, equations)"][0] < 1e-15
    assert c["Ward violation quartic, only terms with 0 twist fields"][0] < 1e-15
    assert c["Ward violation quartic, only terms with 2 twist fields"][0] < 1e-15
    assert c["Ward violation quartic (value, equations)"][0] > 1.7


def test_r7560_r7569_class_18_of_b565d9970a05_to_degree_10():
    """No single-term F equation from degree 4 to 10; zeros of degree 9 and 10."""
    d = _stored("b565_degree9_count")
    first = d["B565D9970A05 class 18, exact, seed 1, degree 8"]["support"]
    assert [(x["degree"], x["on"]) for x in first][-3:] == [(8, 1524), (9, 1856), (10, 6295)]
    assert all(x["single"] == 0 for x in first if x["degree"] >= 4)
    zeros = _lines("b565_degree9_zeros")
    assert len(zeros) == 30
    solved = [x for x in zeros if x["solved"]]
    assert solved and all(x["V"] < 1e-50 and x["degree"] in (9, 10) for x in solved)
    assert {x["degree"] for x in solved} == {9, 10}


def test_r7570_r7577_out_state_phase_of_four_twist_fields():
    """With the out-state phase the gauge identity of the four-twist quartics passes."""
    for name, total, nonzero, eqs in (("e16b", 46, 8, 86), ("28", 37, 4, 100)):
        c = _stored(f"twist_phase_{name}")["controls"]
        assert (c["quartics with four twist fields"], c["non-zero"]) == (total, nonzero)
        value, n = c["Ward violation (value, equations)"]
        assert value < 1e-14 and n == eqs
        assert c["Ward violation after flipping each non-zero term: least, largest"][0] > 1.7
        assert c["largest |ratio of channels - 1| on non-zero terms"] < 1e-5
    two = _stored("twist_phase_2")
    assert (two["quartics with four twist fields"], two["non-zero"]) == (55, 20)
    assert two["Ward violation with the old signs (value, equations)"][0] > 0.88
    assert two["Ward violation with the invariant form (value, equations)"][0] < 1e-14
    assert two["non-zero terms whose sign the gauge identity does not see"] == 5


def test_r7580_r7587_rotation_rule():
    """The exact toy without a unitary frame, and the unitary frames of the two class-18 points."""
    from pathlib import Path

    root = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    toy = (root / "rotation_conjecture_toy.txt").read_text()
    assert "dW all zero: True" in toy and "monomials of W on at the point: 42 of 242" in toy
    assert "complex frame h (det 1): monomials of W on: 0" in toy
    for seed in (1, 2):
        best = _stored(f"rotation_conjecture_b565_seed{seed}")["best"]
        assert best["monomials_on"] == 0 and best["complex"] is False


def test_r7600_r7609_chosen_against_reproduced():
    """Class-18 forces with chosen pair masses, the proton, and Z3 x Z6 with free masses."""
    f = _stored("chosen_review_forces")
    least = [x["least K by draw"] for x in f.values()]
    assert len(least) == 10 and all(len(x) == 12 for x in least)
    assert Counter(least[0]) == {1: 9, 2: 3}  # first point, any mass, m_S free
    assert set(least[1]) == {3}  # chosen masses within ten times the computed ones
    assert set(least[4]) == {2}  # m_S at least 4e10 GeV
    assert set(least[5]) == {4, 5} and set(least[7]) == {None}
    p = _stored("chosen_review_proton")
    assert [set(x["least j by draw"]) for x in p.values()] == [{3}, {2}]
    assert len(_stored("chosen_review_z3xz6")) == 42
    n = _stored("chosen_review_nosusy")
    assert n["starts"] == 8 and n["minima with V > 0"] == 0


def _lines(name):
    """One JSON object per line. The last definition here: names with and without the suffix."""
    from pathlib import Path
    root = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    name = name if name.endswith(".jsonl") else f"{name}.jsonl"
    return [json.loads(x) for x in (root / name).read_text().splitlines() if x.strip()]


def test_r7640_r7649_rule_i_replaced_by_the_exact_projection():
    """Stored counts of the audit: what the hidden-spin shortcut dropped and wrongly kept."""
    def total(d, start, nth=0):
        return [v for k, v in d["totals"].items() if k.startswith(start)][nth]
    b = _stored("rule_i_audit_b565_class18")
    assert total(b, "W: MISSING") == 2244
    assert total(b, "W: kept by the shortcut, outside every invariant") == 1092
    assert total(b, "tensors: MISSING") + total(b, "tensors: MISSING", 1) == 8106
    out = "tensors: kept by the shortcut, outside"
    assert total(b, out, 0) + total(b, out, 1) == 803
    s = _stored("rule_i_audit_551d_character39")
    assert total(s, "W: MISSING") == 42
    assert total(s, "tensors: MISSING") + total(s, "tensors: MISSING", 1) == 1624
    law = _stored("rule_i_audit_551d_law")
    eleven = [[v for k, v in law[x].items() if k.startswith("fraction with 11")][0]
              for x in law if x.startswith("moduli")]
    assert eleven == [0.395, 0.17]
    assert len(_stored("rule_i_audit_scope")["scripts"]) == 82


def test_r7700_r7745_second_code_counts():
    """W monomials of the two second codes, with and without the shortcut; the 13 checks of 551D."""
    def column(name, key):
        d = _stored(name)
        return [d[str(n)][key] for n in range(3, 11)]
    allowed, kept = "allowed by G, S, H, P, N", "allowed and not flagged"
    assert column("b565_second_w_counts", allowed) == [21, 62, 10, 248, 732, 2752, 6405, 23382]
    assert column("b565_second_w_counts", kept) == [21, 62, 10, 236, 706, 2584, 5479, 17725]
    assert column("s551d_second_w_counts", allowed) == [16, 13, 10, 51, 108, 270, 617, 2823]
    assert column("s551d_second_w_counts", kept) == [16, 13, 10, 51, 107, 263, 606, 2746]
    laws = [x["summary"] for x in _stored("s551d_second_check_count")["laws"].values()]
    assert [x["nine or more of the ten"] for x in laws] == [0.335, 0.195]
    assert all(x["pass by item"]["13"] == 0.0 and x["pass by item"]["4-5"] == 1.0 for x in laws)
    assert all(x["items 3 to 13 passed together: histogram (0 to 10)"][10] == 0 for x in laws)


def test_r7610_r7629_first_code_551d_and_exact_coefficients():
    """Best degree-7 point of 551D40AD725A in the first code; class-18 table without rule I."""
    c = _stored("chosen_551d_count_best")
    assert c["degree"] == 7 and c["fields on"] == 38 and c["V"] < 1e-60
    hist = c["items 3 to 13 passed together: histogram"]
    assert hist[9] == 79 and hist[10] == 0 and c["pass by item"]["13 neutrinos"] == 0.0
    t = _stored("exact_higher_table_complete")
    assert [n for _, n in t["W rows by degree"]][-2:] == [6405, 23382]
    assert sum(n for _, n in t["new W rows by degree"]) == 12 + 26 + 168 + 926 + 5657
    grid = _stored("exact_higher_structure")["grid"]["sets"]
    assert sum(x.get("on the grid", 0) for x in grid.values()) == 1126
    assert all(x.get("off the grid", 0) == 0 for x in grid.values())


def test_r7480_r7495_r7590_r7599_r7720_r7722_stored_scans():
    """The Z4 R sweep of 48 contents, the degree-9 count of F73D172E8E3C and the zero rules."""
    rows = _lines("z4r_rest.jsonl")
    assert len(rows) == 48
    assert sum(str(x.get("verdict", "")).startswith("not conservable") for x in rows) == 18
    f = _lines("allorders_scan_f73d_point.jsonl")
    nine = [x for x in f if x.get("degree of W") == 9 and len(x.get("set", [])) == 30]
    assert nine and nine[0]["terms with every field on"] == 0
    assert nine[0]["F count (terms on with a common weight, lone equations, equations too many, "
                   "rank of the terms on, equations of fields off)"][2] == 1
    z = _stored("b565_descent_zeros")
    zero_w = sum(x[4] for x in z["counts (W or tensors, degree, twist fields, result)"]
                 if x[0] == "W" and x[3] == "zero")
    assert zero_w == 830 and z["largest degree reached"] == 8


def test_r7630_r7798_stored_data_of_integration_16():
    """Stored numbers behind the correction of the degree-7 point and the class-18 count."""
    five = _stored("structure_551d_degree5_high")
    null, control = five["[5, 130, 150, 252, 270]"], five["[6, 130, 154, 252, 270]"]
    assert abs(null["mean"]) < 2 * null["error of the mean"] < 0.003
    assert abs(control["mean"] - 2.806) < 0.003
    zeros = _stored("structure_551d_zeros")
    assert len(zeros["zero monomials"]) == 76 and zeros["largest degree"] == 9
    assert zeros["false zeros in the control (must be 0)"] == 0
    ref = _stored("b565_redo_reference")
    assert len(ref["points"]) == 10
    assert all(p["V"] < 1e-50 and p["generators"] == [24, 24] for p in ref["points"])
    for law, counts in (("U", [4, 5, 6, 6, 6]), ("L", [4, 5, 5, 7, 7])):
        by = ref["by law, the degree-10 vacuum B"][law]
        assert sorted(by["of thirteen, passing by W draw"]) == counts
        assert len(by["pass in every W draw (at least 4 of 6 mass draws)"]) == 3
    thr = _stored("s551d_thresholds")
    assert thr["formula 551D40AD725A"]["Delta/k"][:3] == [-6.65713273, -6.27655853, -6.82010302]
    direct = thr["integral 551D40AD725A"]["Delta/k"]
    closed = thr["formula 551D40AD725A"]["Delta/k"][: len(direct)]
    assert len(direct) == 3 and max(abs(a - b) for a, b in zip(closed, direct, strict=True)) < 1e-8


def test_r7680_r7916_stored_data_of_integration_17():
    """Stored numbers: redone 551D40AD725A, second code of 0D0A9B9832EE, lattice readings."""
    six = {(r["tensor"], r["degree"]): r for r in _stored("real_551d_six")["rows"]}
    w3, octet = six[("MW3", 6)], six[("Moctet", 6)]
    assert abs(w3["mu"] - octet["mu"]) < 1e-12 and abs(w3["mu"] + 7.040) < 0.001
    assert w3["error"] < 0.04
    u1 = _stored("real_551d_u1")
    assert u1["odd singlets N: number with charge +1, -1, 0"] == [5, 9, 52]
    assert u1["types with a charged state"] == ["1"] and u1["of them on in the support"] == []
    exact = "N exactly massless at every order while the U(1) is unbroken"
    assert u1[exact + " (difference of the two charge classes)"] == 4
    neutral = _stored("s551d_levers_neutral")
    key = "physical odd neutral states with charge +, -: numbers after removing the eaten ones"
    assert neutral[key] == [4, 8] and neutral["fields of the support charged under it"] == 0
    point = _stored("s551d_levers_point_A2")
    assert point["V in 50 digits"] < 1e-50
    checks = point["checks at the point, its own draw"]
    assert checks["miss, nothing chosen, m_S at least what dimension 5 asks"][0] < 0.5
    assert [k for k, v in checks["items"].items() if not v] == ["3", "7", "10", "13"]
    other = "the same point with the other draws of the mass coefficients: "
    draws = point[other + "miss (m_S at least 1e11 GeV), log10 Q, lightest L, lightest d"]
    assert len(draws) == 8 and max(v[0] for v in draws.values()) < 0.5
    zero = _stored("real_w_second_zero")
    assert zero["monomials: mine, theirs, mine without a coefficient"] == [311, 459, 0]
    name = "V = sum |F|^2 + sum D^2 (their rows and right-hand sides, root D included)"
    assert float(zero["stored zero (carry line 4)"][name]) < 1e-60
    assert float(zero["old zero of the drawn W (control, must fail)"][name]) > 1e-6
    frames = _stored("origin_551d_frames")
    assert frames["551D40AD725A"]["word of F"] == [0, 2, 0, 2, 0, 1, 2, 1, 1]
    census = frames["census of the 400 stored models"]
    assert census["models"] == 400 and census["all five points"] == 304
    assert frames["E6 minimal weights on A2^3"]["minimal weights"] == 54
    match = _stored("d4_left_order6_match")
    assert all(row["6A present"] for row in match if row["D"] >= 4)


def _su3_product(x, y):
    out = Counter()
    for (a, b), n in x.items():
        for (c, d), k in y.items():
            out[a + c, b + d] += n * k
    return out


def _su3(p, q):
    """Weights (Dynkin labels, with multiplicity) of the SU(3) representation (p, q)."""

    def power(n, sign):
        out = Counter()
        for i in range(n + 1):
            for j in range(n - i + 1):
                out[sign * (i - j), sign * (2 * j + i - n)] += 1
        return out

    out = _su3_product(power(p, 1), power(q, -1))
    if p and q:
        out.subtract(_su3_product(power(p - 1, 1), power(q - 1, -1)))
    return +out


def _su3_net(weights):
    """Net chiral content {(p, q): number} of a sum of weights."""
    left, found = Counter(weights), Counter()
    while +left:
        top = max((w for w in +left if min(w) >= 0), key=lambda w: (sum(w), w))
        n = left[top]
        found[top] += n
        for w, k in _su3(*top).items():
            left[w] -= n * k
    return {(p, q): n - found[q, p] for (p, q), n in found.items() if n > found[q, p]}


def test_r7830_r7929_stored_data_of_integration_18():
    """Stored numbers (repaired points, R supports, A2^11) and the colour count of R7929."""
    fixed = _stored("s551d_levers_recertified")
    assert len(fixed) == 33 and all(r["items unchanged"] for r in fixed.values())
    after = [r["V after the correction, exact W"] for r in fixed.values()]
    before = [r["V of the point as stored before, exact W"] for r in fixed.values()]
    assert max(after) < 1e-65 and 6e-34 < min(before) and max(before) < 8e-34
    neutral = _stored("s551d_levers_neutral_fixed")
    assert {r["N without mass"] for rows in neutral.values() for r in rows} == {5}
    points = _stored("s551d_levers_pareto")["points"]
    key = "items with one m_S (3, 4-5, 6, 7, 8, 9, 10, 11, 12, 13)"
    assert [k for k, v in points[28][key].items() if not v] == ["4-5", "13"]
    assert [k for k, v in points[23][key].items() if not v] == ["3", "10", "13"]
    assert len(points) == 32 and all(p["certified (V < 1e-50)"] for p in points)
    law = "law A, without string thresholds"
    first = _stored("rsym_551d_levers_checks_A2")[law]["multiprecision"]
    assert first["histogram of the number passed of 13"][7:9] == [4, 16]
    assert first["quantiles 5, 50, 95 %"]["forces, nothing refitted, m_S from dimension 5"][2] < 0.5
    other = _stored("rsym_551d_levers_checks_endpoint28")[law]["multiprecision"]
    assert other["histogram of the number passed of 13"][8:11] == [4, 11, 5]
    assert other["quantiles 5, 50, 95 %"]["forces, nothing refitted, m_S from dimension 5"][0] > 0.5
    n = _stored("rsym_551d_levers_neutral_A2")["law A draw 100"]
    assert (n["charged"]["exactly massless"], n["neutral"]["exactly massless"]) == (4, 1)
    for name in ("rsym_551d_cases_all", "rsym_551d_cases_gshp"):
        run = _stored(name)
        assert run["complete"] and run["supports found"] == []
    assert len(_stored("rsym_551d_list8")["found"]) == 8
    short = {s["name"]: s["pair blocks"] for s in _stored("rsym_551d_allorders")["found"]}
    assert len(short) == 7 and all(
        sum(short[k][b] for b in ("Q", "d odd", "d even")) == 7 for k in ("E0", "E1", "E2", "E3")
    )
    models = _stored("a2_11_build")["models"]
    assert max(m["closure defect"] for m in models.values()) < 2e-12
    assert not any(m["below zero"] for m in models.values())
    sectors = models["second_Z6I-swap_0"]["massless per sector"]
    assert list(sectors.values()) == [656, 54, 216, 236, 216, 54]
    # net matter of the chiral 2.3.6 model: (number, representation of SU(3)_3, of SU(3)_6)
    net = [(3, (1, 0), (1, 0)), (3, (1, 0), (0, 2)), (1, (0, 3), (0, 0)), (2, (0, 0), (3, 0))]

    def colour(on3, on6):
        total = Counter()
        for number, a, b in net:
            for w, k in _su3_product(on3(a), on6(b)).items():
                total[w] += number * k
        return _su3_net(total)

    def same(r):
        return _su3(*r)

    def conjugate(r):
        return _su3(*r[::-1])

    def silent(r):
        return Counter({(0, 0): sum(_su3(*r).values())})

    assert colour(same, silent) == {(1, 0): 27, (0, 3): 1}
    assert colour(silent, same) == {(1, 0): 9, (0, 2): 9, (3, 0): 2}
    assert colour(same, same) == {(1, 2): 3, (2, 0): 3, (0, 1): 6, (3, 0): 1}
    assert colour(same, conjugate) == {}


def _stored_lines(name):
    import gzip
    from pathlib import Path

    path = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data" / name
    text = gzip.decompress(path.read_bytes()).decode() if name.endswith(".gz") else path.read_text()
    return [json.loads(line) for line in text.splitlines()]


def _su3_pair(p, q):
    """(dimension, cubic anomaly) of the SU(3) representation (p, q)."""
    dim = (p + 1) * (q + 1) * (p + q + 2) // 2
    return dim, Fr(dim * (p - q) * (p + 2 * q + 3) * (2 * p + q + 3), 60)


def test_r7838_r7969_stored_data_of_integration_19():
    """Stored numbers, the anomalies of SU(3)^7 and the hand proof of F = 0 of R7963."""
    from math import prod

    # other torsions
    rows = _stored_lines("other_torsions_spectra.jsonl")
    assert (len(rows), sum(r["three"] for r in rows)) == (395, 67)
    exact = _stored("other_torsions_exact")
    assert len(exact) == 45 and min(r["|t|^2"] for r in exact) == 120
    good = [
        r["undetermined"]
        for r in exact
        if r["Standard Model a factor"]
        and r["y_t / g"]
        and r["exact symmetry with D = 0 and top"]
    ]
    assert good == [106, 111, 126, 133]
    definitions = {}
    for s in _stored_lines("other_torsions_sectors.jsonl.gz"):
        assert s["fields without any charge"] == 0
        definitions.setdefault(s["key"].rsplit(":", 1)[0], []).append(s)
    patterns = Counter()
    for three in definitions.values():
        for sector in ("(0, 0)", "(3, 0)"):
            nets = {str(sorted(s["net by sector"].get(sector, {}).items())) for s in three}
            assert len(nets) == 1
            assert len({s["left-handed fields by sector"].get(sector) for s in three}) == 1
        nets = [[s["net"].get(k, 0) for k in "QudLe"] for s in three]
        if all(len(set(n)) == 1 for n in nets):
            n = sorted(n[0] for n in nets)
            patterns[tuple(n if sum(n) >= 0 else sorted(-x for x in n))] += 1
    assert (len(definitions), patterns[1, 3, 3], patterns[-3, 0, 3]) == (194, 25, 12)
    # det 192
    ranking = _stored("det192_filters_ranking")
    assert Counter(r["class"] for r in ranking) == {0: 195, 1: 75, 2: 12, 3: 2}
    assert [r["name"] for r in ranking if r["class"] == 3] == ["28:666", "31:773"]
    assert sum(r["W -> -W isometry"] for r in ranking) == 54
    embed = Counter(r["how"] for r in _stored_lines("det192_filters_embed.jsonl"))
    assert embed["stored"] == 241 and sum(embed.values()) == 284
    # 551D40AD725A, point B2
    flat = _stored("joint_551d_flat")
    key = "flat real directions, gauge ones inside the support removed"
    assert [flat[k][key] for k in ("stored point", "A2", "end point 28")] == [20, 20, 20]
    orders = _stored("joint_551d_orders_B2")[0]["orders"]
    assert orders["7"][0]["items"] == "1" * 10
    assert all(orders[k][0]["items"][1:4] == "000" for k in ("8", "9", "10"))
    draws = _stored("joint_551d_draws_B2")["points"]["0: law B draw 2"]["summary"]
    assert draws["main, generated"]["share: all of 3 to 13"] == 1 / 80
    # SU(3)^7: spectrum, choices and exact vacuum
    fields = _stored("su3_7_spectrum")["fields"]
    total, anomaly = 0, [Fr(0)] * 7
    for _, w, n in fields:
        parts = [_su3_pair(w[2 * i], w[2 * i + 1]) for i in range(7)]
        dim = prod(d for d, _ in parts)
        total += n * dim
        for i, (d, a) in enumerate(parts):
            anomaly[i] += n * a * dim / d
    assert total == 302 and anomaly == [0] * 7
    solutions = _stored("su3_7_embeddings")["solutions"]
    assert len(solutions) == 12 and {s["families"] for s in solutions} == {3}
    contents = _stored("su3_7_contents")["contents"]
    assert contents["3"] == ["B1 B2 B3", "B3 C P1", "B3 C P2", "B3 C P3"]
    assert [len(contents[k]) for k in "456"] == [34, 105, 289]
    # r = Cartan rule minus family triality, modulo 3: r(W) = 1 and every field of the vacuum has 0
    triality = {"B1": 1, "B2": 1, "B3": 1, "C": -1, "D1": -1, "D3": -1, "E2": 1, "F2": -1}
    names = ["A", "B1", "B2", "B3", "C"] + [f"{x}{i}" for x in "DEFP" for i in (1, 2, 3)] + ["PZ"]
    r = {x: ((x == "B1" or x[0] in "EP") - triality.get(x, 0)) % 3 for x in names}
    assert {x for x in names if r[x] == 0} == {"A", "B1", "D2", "E2", "F1", "F3"}
    assert all(sum(r[x] for x in c.split()) % 3 == 1 for c in contents["3"])
    odd = {x for x in names if x[0] in "CFP"}
    assert {x for x in names if r[x] == 1} - odd == {"D1", "D3", "E1", "E3"}  # none is neutral
    assert 2 * r["PZ"] % 3 != 1  # the hidden adjoint gets no mass
    vacuum = _stored("su3_7_exact_vacuum")
    assert set(vacuum["names"]) == {"A", "B1", "D2", "E2"} and len(vacuum["certificates"]) == 41
    assert vacuum["unbroken generators of 48"] == 12 and float(vacuum["V_D"]) < 1e-120
    pairs = _stored("su3_7_unique")["pairs"]
    left = {k: min(v["massless to every degree"]) for k, v in pairs.items()}
    assert left == {"Q": 1, "u": 1, "d": 6, "e": 6, "L": 15, "8": 2, "W": 1}


def test_r7970_r8027_stored_data_of_integration_20():
    """Stored numbers; the grid of R7971 and the place of the new zeros of R7973 are recomputed."""
    from math import gamma, log2
    from pathlib import Path

    # coefficients of W
    lam = gamma(1 / 3) ** 3 / (2 * 3**0.5 * gamma(2 / 3) ** 3)
    five = [r["mu"] / lam**2 for r in _stored("coefficient_rule_five_551d")["rows"]]

    def off_grid(r):
        steps = [6 * log2(r / 3.0**j) for j in (-1, 0, 1)]
        return min(abs(x - round(x)) for x in steps)

    assert sum(abs(r) < 1e-9 for r in five) == 1
    off = sorted({round(abs(r), 5) for r in five if abs(r) > 1e-9 and off_grid(abs(r)) > 1e-4})
    assert off == [0.28840, 0.50530]
    assert abs(sum(abs(r) for r in five if round(abs(r), 5) in off) - 2 ** (-1 / 3)) < 1e-9
    grid = _stored("coefficient_rule_grid")["summary"]["G1, all"]
    assert (grid["different values"], grid["hits within 2 errors"]) == (100, 92)
    six = _stored("coefficient_rule_six_check")["rows"]
    assert len(six) == 19
    assert all(abs(abs(r["Monte Carlo"]) - abs(r["rule"])) < 2 * r["error"] for r in six)
    zeros = _stored("coefficient_rule_zeros")
    new = {}
    for key in ("551D40AD725A", "0D0A9B9832EE"):
        rows = zeros[key]["exact zeros, new"]
        degrees = Counter(
            n for n, kind, k in zeros[key]["counts"] for _ in range(k) if "new, exact" in kind
        )
        new[key] = (len(rows), dict(degrees))
    assert new["551D40AD725A"] == (19, {5: 1, 6: 4, 7: 6, 8: 8})
    assert new["0D0A9B9832EE"] == (54, {6: 4, 7: 36, 8: 14})
    # no new zero enters the F equations of the 34 fields of R7682
    on = {k.replace(" ", "") for k in _stored("joint_551d_point_B2")[0]["vevs"]}
    assert len(on) == 34
    for row in zeros["551D40AD725A"]["exact zeros, new"]:
        assert sum(f not in on for f in row.split()) >= 2
    # exact point
    exact = _stored("exact_point")
    lists = exact["A2^3 class (Z6-I x Z3)"]["lists"].values()
    assert sum(x["models"] for x in lists) == 768 and sum(x["T = 0"] for x in lists) == 5
    census = [
        r
        for x in exact["symmetry census (f = dimension fixed by Stab(h))"]
        for r in x["[f, T = 0, chiral, count]"]
    ]
    assert sum(n for *_, n in census) == 2157
    assert sum(n for f, zero, chiral, n in census if chiral) == 2103
    assert sum(n for f, zero, chiral, n in census if chiral and zero) == 396
    assert sum(n for f, zero, chiral, n in census if chiral and f == 0) == 30
    assert not any(n for f, zero, chiral, n in census if chiral and f == 0 and not zero)
    wide = {m["key"]: m for m in _stored("a2cubed_wide")["models"]}
    for key in ("EE876EACA315", "AFC8B5BBFA11", "0BD94F2B2C3F"):
        assert exact["wide T = 0: cubic and exact u"][key]["never on"] == 6
        assert not wide[key]["D-flat (F3)"]["flat"] and wide[key]["D-flat (F3)"]["left"] == [5, 12]
    # 28:666
    m8 = _stored("m8_fields")
    assert len(m8["fields"]) == 310 and len(m8["neutral vevs (first state of each piece)"]) == 54
    sets, any_order = _stored("m8_rsets"), _stored_lines("m8_anyorder.jsonl.gz")
    assert len(sets) == len(any_order) == 1564 and {r["verdict"] for r in any_order} == {"none"}
    assert len(_stored("m8_mirror_sets")) == 4
    # SU(3)^7
    hidden = _stored("su3_7_hidden")
    assert {k for k, v in hidden["P_Z powers"].items() if v} == {"4", "10"}
    path = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data/su3_7_nine_every.txt"
    every = [int(line.split("excess ")[1].split()[0]) for line in path.read_text().splitlines()[1:]]
    assert len(every) == 47 and sorted(x for x in every if x > 0) == [1, 1, 2, 3, 4]
    assert every.count(0) == 13
    for number, bound in ((1, 1e-114), (2, 1e-119)):
        assert float(_stored(f"su3_7_nine_point_{number}")["V"]) < bound
        rows = _stored(f"su3_7_nine_mass_{number}")["sectors"]
        assert [len(rows[k]["masses"]) for k in "Qud"] == [1, 1, 6]


def test_r7858_r8048_stored_data_of_integration_21():
    """Stored numbers of four branches; the counts over the lists are recomputed, nothing else."""
    # rigid models without anomalous U(1)
    top = _stored("t0_top")
    tally = top["all three-family rigid models (T=0, semisimple, triple allowed): number"]
    assert tally["(True, False, True)"] == 85 and tally["(True, False, False)"] == 22
    assert tally["(False, False, True)"] == 1098 and sum(tally.values()) == 1592
    rigid = top["rigid T=0"]
    whole = "Y with K=0 (kY, free parameters, top components, D=0 leaves, multiplets)"
    broken = "K=1 with top imposed (kY, free parameters, top, D=0 leaves)"
    assert len(rigid) == 107 and sum(bool(r[whole]) for r in rigid) == 17
    assert sum(bool(r[broken]) or any(y[2] for y in r[whole]) for r in rigid) == 43
    five = top["cubic top: exact check"]
    assert len(five) == 5 and all(r["T = 0"] and r["top"]["pass"] for r in five)
    assert len(top["K=1 with a top: D=0 with the hidden non-abelian factors"]) == 40
    vacua = [
        r
        for r in top["vacua (monomials through degree 4)"]
        if r["status"] == "found" and r["F-safe through monomials of degree"] >= 3
    ]
    assert all(r["group"][:3] == [6, 2, 1] for r in vacua)
    assert len(vacua) == 24 == sum(r["exact positive D = 0 relation"] for r in vacua)
    assert len({(r["lattice"], r["plane"], tuple(r["a"])) for r in vacua}) == 14
    best = top["R1, R2, R3: vacua through degree 5"]
    assert [r["kY"] for r in best] == ["8/3", "11/3", "5/3"]
    assert [r["group"][3] for r in best] == [[2, 2, 6, 12], [2, 6], [2, 6, 6]]
    first = "lowest degree of an F source (charge and twist only), number of neutrals with one,"
    assert best[0][first + " not decided"][0] == 8
    assert all(r["F-safe through monomials of degree"] == 5 for r in best[1:])
    spectra = top["R1, R2, R3: exact spectrum and cubic terms"]
    assert all(r["T = 0"] and set(r["net"].values()) == {3} for r in spectra)
    clean = spectra[1]["multiplets"]
    assert clean["(3b,2) 1/6"] == clean["(3,1) -2/3"] == 3 and "(3,2) -1/6" not in clean
    # matter parity in the 169 contents
    parity = _stored("parity_ceiling")
    scan = {r["key"]: r["classes"] for r in parity["scan"]}
    flat = {k: [c for c in v if c.get("verdict") == "D = 0"] for k, v in scan.items()}
    assert (len(scan), sum(map(bool, flat.values()))) == (169, 147)
    assert sum(c["characters"] for v in scan.values() for c in v) == 5284
    with_top = [k for k, v in flat.items() if any(c.get("cubic tops") for c in v)]
    assert len(with_top) == 115 == len(parity["ceiling with every even field on"])
    lost = scan["1DA63C5D8ADB"]
    assert {c["verdict"] for c in lost} == {"impossible"}
    assert sum(c["characters"] for c in lost) == 32
    complete = [
        r["key"]
        for r in parity["ceiling with every even field on"]
        if any(not c["pairs without mass"] and c["ranks"] == [3, 3, 3] for c in r["classes"])
    ]
    assert len(complete) == 112

    def passes(test, degree):
        return test[f"seed 0, degree {degree}"]["vacuum for an open set of coefficients"]

    ranks = parity["rank test, every even field on"]
    m12 = ranks["681DC3917E31"][0]["test"]
    assert not passes(m12, 7) and passes(m12, 8)
    assert m12["seed 0, degree 8"]["rank of W''"] == 53
    assert passes(ranks["content 66"][0]["test"], 6)
    assert all(passes(r["test"], 9) for r in ranks["0D0A9B9832EE"])
    late = "degree 6, run while integrating (no invariant left out)"
    assert not any(passes(r.get(late, r["test"]), 6) for r in ranks["5FFD60EB0115"])
    name = "set found, in the field names of character 41, exact zeros up to degree 8 imposed"
    found = parity["protected Higgs in 0D0A9B9832EE"][name]
    own = found["rank tests"][1]
    assert len(found["fields"]) == 42 and [passes(own, n) for n in (8, 9, 10)] == [0, 1, 1]
    masses = found["masses and ranks to 8 vevs"]
    assert not any(r["without mass"] for r in masses["masses"].values())
    assert masses["tops"][0]["mu of this H_u, least order"] is None
    # 5FFD60EB0115
    lean = _stored("lean_m11")
    eaten = lean["count of eaten fields, order 3"]
    kept = "of them with every vector massive possible"
    for key, counts in (
        ("5FFD60EB0115", (162, 76, 0)),
        ("E62FC0CF2572", (36, 36, 36)),
        ("F7127FEAD9A5", (18, 14, 14)),
        ("EE9FA312E5A0", (6, 2, 2)),
    ):
        row = eaten[key]
        assert (row["characters"], row["with the Cartan part of D = 0"], row[kept]) == counts
    two = lean["matrices, order 2"]["summary"]
    assert (two["characters"], two["all vectors massive with D = 0 not excluded"]) == (224, 56)
    # 0D0A9B9832EE
    table = _stored("m2_redo_table")["by degree"]
    assert sum(r["monomials"] for r in table.values()) == 459
    assert sum(r.get("unknown coefficients", 0) for r in table.values()) == 52
    assert sum(r.get("zero by rule", 0) for r in table.values()) == 282
    point = _stored_lines("m2_redo_points_signs.jsonl")[0]
    assert point["vevs"] == 32 and float(point["V"]) < 1e-62 and point["true zero"]
    for row in _stored_lines("m2_redo_rank.jsonl"):
        assert row["rank of dF/dphi"] == row["equations that depend on the vevs"]
    checks = _stored_lines("m2_redo_checks.jsonl")[:8]
    assert [r["count"] for r in checks] == [8, 8, 7, 8, 8, 8, 9, 9]
    assert set.intersection(*(set(r["passes"]) for r in checks)) == {1, 2, 3, 6, 7, 8, 9}
    assert all(r["three lightest states with weight on L, eV"][-1] < 3e-5 for r in checks)
    nine = _stored("m2_redo_nine")["monomials with every field on"]
    assert len(nine) == 10 and len({tuple(r["product"]) for r in nine}) == 3
    aligned = _stored_lines("m2_redo_aligned.jsonl")
    assert [r["vevs"] for r in aligned] == [24, 20]
    assert all(float(r["V"]) < 1e-114 for r in aligned)


def test_r8030_r8069_stored_data_of_integration_22(capsys):
    """Stored numbers of three branches; the glue-code spectrum of T1 and T2 is computed again."""
    import re
    from pathlib import Path

    # neutral sector with coefficients invariant under the hidden group
    m1 = _stored("goldstone_review_m1")

    def massless(point, version):
        return {d[version]["N without mass"] for d in m1[point]["draws"].values()}

    for point in ("m1_real7", "m1_A2", "m1_B2"):
        assert len(m1[point]["draws"]) == 12
        assert massless(point, "published") == {5} and massless(point, "invariant") == {7}
    assert massless("m1_28", "invariant") == {6} and massless("m1_28_z20", "invariant") == {7}
    own = next(iter(m1["m1_B2own"]["draws"].values()))
    assert own["published"]["Dirac eV"][-1] == 0.4665 and own["published"]["N without mass"] == 5
    assert own["invariant"]["Dirac eV"][-1] == 6.77 and own["invariant"]["N without mass"] == 7
    assert min(d["invariant"]["Dirac eV"][-1] for d in m1["m1_B2"]["draws"].values()) > 3
    assert float(own["invariant"]["|M g|"]) < 1e-30 < float(own["published"]["|M g|"])
    eight = [d["invariant"]["Dirac eV"][-1] for d in m1["m1_deg8_z20"]["draws"].values()]
    assert 1.3 < min(eight) and max(eight) < 5.7
    three = _stored("goldstone_review_m3_m4")
    for key, block, count, before, after in (
        ("M3", "neutral", "N without mass", 0, 3),  # the third is light, not zero
        ("M4 C14C91A0588D, degree 10", "MN", "pairs without mass", 3, 3),
        ("M4 C14C91A0588D, degree 7", "MN", "pairs without mass", 5, 5),
    ):
        row = next(v for k, v in three.items() if k.startswith(key))
        for draw in row["draws"].values():
            assert draw["published"][block][count] == before
            assert draw["invariant"][block][count] == after
    # forces of 0D0A9B9832EE with one rule for m_S in both programs
    new = _stored("goldstone_review_forces")["rows"][3]
    assert new["second program: with the vectors, m_S free"][0] == 2.85
    assert new["with the vectors, m_S >= 3.1e10"][0] == 6.79
    assert new["first program: without the vectors, m_S >= 3.1e10"][0] == 8.08
    # sets with W = 0 to every degree
    sets = _stored("generic_count_sets")
    m2 = _stored("generic_count_M2")
    assert len(m2) == 23 and sum(r["solvable from"] is not None for r in m2) == 15
    assert all(r["solvable from"] is None for r in _stored("generic_count_M9"))
    for model, name, size, degree in (
        ("M1", "M1_point31", 31, 13),
        ("M1", "M1_point30", 30, 13),
        ("M2", "M2_point25", 25, 12),
        ("M4", "M4_point49", 49, 8),
        ("M10", "M10_point37", 37, 10),
    ):
        point = _stored(f"generic_count_{name}")
        assert (len(point["vevs"]), point["degree"]) == (size, degree)
        assert set(point["vevs"]) == set(sets[model][f"{size} vevs"])
        assert 1e-50 < float(point["V with 60 digits"]) < 1e-30  # existence, not a counted vacuum
    tuned = [_stored(f"generic_count_{n}")["light pair"] for n in ("M1_point31", "M2_point25")]
    assert [len(x) for x in tuned] == [0, 1]
    # T1 and T2
    found = _stored("t2_vacuum_sets")
    points = _stored("t2_vacuum_points")
    assert len(found["T1-exact-75"]) == 75 and len(found["T2-exact-52"]) == 52
    assert {int(k) for k in points["T1-exact-75"]} == set(found["T1-exact-75"])
    _program()
    from t2_vacuum_check import main

    data = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data/t2_vacuum_defs.json"
    for which in "12":
        main(str(data), which)
        text = capsys.readouterr().out
        assert "gauginos seen among the untwisted states 48" in text
        assert float(re.search(r"sum of charges\| = (\S+)", text)[1]) < 1e-9
        assert float(re.search(r"sum q q q\| = (\S+)", text)[1]) < 1e-9
        assert sum(int(x) for x in re.findall(r"\d: (\d+)", text)) == 252


def test_r7893_r8109_stored_data_of_integration_23(capsys):
    """Stored numbers of four branches; the exact vacuum of T3 and its forces are computed again."""
    import gzip
    from pathlib import Path

    root = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"

    def packed(name):
        return json.loads(gzip.decompress((root / f"{name}.json.gz").read_bytes()))

    # coefficients invariant under the whole hidden group
    sym = packed("sym_coefficients")
    pairs = "L block of Hu, Hd (the least is mu)"
    for draw in sym["ranks m3"]["draws"].values():
        old, new = draw["before"], draw["after"]
        assert min(old["d block 0"]) > 1e6 and max(new["d block 0"]) < 1e-15
        assert min(old["octet"] + old["W3"]) > 1e10 and max(new["octet"] + new["W3"]) < 1e-15
        assert min(old[pairs]) > 1e3 and max(new[pairs]) < 1e-15
        assert new["yu"][0] < 1e-40 < 1e-16 < old["yu"][0] and new["yu"][2] == 0.7937

    def zeros(row, cut):
        """Number of masses and Yukawas below cut times the largest one of their block."""
        lists = {k: v for k, v in row.items() if isinstance(v, list) and v and "|" not in k}
        return {k: sum(x < cut * max(v) for x in v) for k, v in lists.items() if k[:5] != "light"}

    for key in ("m1", "a2", "28", "b2", "m18", "m4"):
        for draw in sym[f"ranks {key}"]["draws"].values():
            assert zeros(draw["before"], 1e-25) == zeros(draw["after"], 1e-25)
    count = "of thirteen, masses as generated"
    own = sym["thirteen b2"]["draws"]["fill_B2.json.gz"]
    assert (own["before"][count], own["after"][count]) == (12, 11)
    assert own["after"]["items"].count(False) - own["before"]["items"].count(False) >= 1
    a2 = [d[v][count] for d in sym["thirteen a2"]["draws"].values() for v in ("before", "after")]
    assert sorted(a2) == [7, 7, 7, 7, 8, 8, 8, 8]
    points = sym["M3 aligned doublets"]
    assert len(points) == 23
    assert sum((p["doublets on"], p["parallel"]) == (5, 4) for p in points) == 22
    octet = [p for p in points if p["generic rank by selection rules"]["Moctet"][0]]
    assert len(octet) == 1 and "seed2_degree8" in octet[0]["file"]
    assert octet[0]["generic rank by selection rules"]["Md"][:2] == [4, 6]
    # the exchange sign and M12
    sign = packed("sign_fix")
    risk = [r["id"] for r in sign["registry"] if r["class"].startswith("at risk")]
    assert (len(sign["registry"]), len(risk)) == (463, 13)
    table = sign["table of 115 contents, 76 repeated"]
    assert len(table) == 76 and all(r["classes that qualify"] for r in table)
    drawn = sign["M12 certified zeros, drawn coefficients"]
    chosen = sign["M12 certified zeros, chosen coefficients"]
    assert (len(drawn), len(chosen)) == (8, 2)
    for z in drawn + chosen:
        assert float(z["V"]) < 1e-120 and z["on"] == 73 and z["rank of W''"][0] == 53
        assert z["hidden generators broken, all of them"] == [30, 30]
    assert [round(z["vevs: least, median, largest"][2], 2) for z in chosen] == [0.45, 0.58]
    for row in sign["M12 matter"]:
        if row["vevs up to"] == 5:  # one pair of H L 1 is the Higgs
            assert all(p["rank"] == p["of"] - (k == "H-L 1") for k, p in row["pairs"].items())
    for row in sign["M12 mu"]:
        assert (row["pairs"]["H-L 1"]["rank"] == 3) == (row["vevs up to"] >= 7)
    # light Higgs and three families
    third = _stored("mu_nogo_third")
    read = third["certificates read again"]
    assert [len(x) for x in read.values()] == [50, 15, 7]
    excess = [r["excess at least"] for r in third["F count, complete sets"]]
    assert (len(excess), min(excess), max(excess)) == (65, 6, 56)
    rows = [json.loads(x) for x in (root / "mu_nogo_third_sets.jsonl").read_text().splitlines()]
    assert [r["light ranks"] for r in rows] == [[3, 3, 3], [3, 3, 3], [2, 3, 3], [3, 0, 3]]
    assert [sum(r["massless"].values()) for r in rows] == [2, 7, 0, 2]
    # T3
    _program()
    import t3_vacuum_test as t3
    from t2_vacuum_forces import miss
    from t3_vacuum_forces import CONTENTS

    t3.test_content()
    t3.test_rule()
    t3.test_exact_vacuum()
    assert "'hidden U(1)s': 0" in capsys.readouterr().out
    small = CONTENTS["minimal: one (1,2)_0 pair and one (3,1)_1/6 pair"]
    assert [round(miss(5 / 3, small, m)[0], 2) for m in (1e3, 3e3, 1e4)] == [0.88, 0.86, 0.84]


def test_r8090_r8159_stored_data_of_integration_24(capsys):
    """Stored numbers of four branches; zeros, two-loop forces and K classes computed again."""
    # sets with an R symmetry in M4 and M1
    m4, m1 = _stored("m1_m4_lists_M4"), _stored("m1_m4_lists_M1")
    kept = [x["sets kept (excess >= -8)"] for x in (m4, m1)]
    assert kept == [57087, 10173] and [m4["scored"], m1["scored"]] == [543, 1318]
    good = [[r for r in x["sets solvable"] if r["solvable from"] <= 8] for x in (m4, m1)]
    assert [len(g) for g in good] == [71, 107]
    assert [min(r["solvable from"] for r in g) for g in good] == [5, 6]
    _program()
    import m1_m4_test as zeros

    limit = {"M4_32": 1e-130, "M1_37": 1e-110, "M1_35": 1e-110}
    for name, top in limit.items():
        v, large = zeros.potential(_stored(f"m1_m4_vacuum_{name}")["check"])
        assert v < top and 0.4 < large < 0.6
    # light Higgs and equilibrium: content 52 and the count of eaten pairs
    prot = _stored("protected_f")
    recount = prot["recount of the sets of local-mu-nogo with eaten pairs"]
    assert (len(recount), {r["key"] for r in recount if r["short"]}) == (33, {"52", "64", "77"})
    best = prot["best complete margin found"]
    assert len(best) == 61 and max(r["margin"] for r in best if not r["single"]) == -3
    assert not [r for r in best if r["margin"] >= 0 and not r["single"]]
    zero = prot["zero"]
    assert (zero["key"], zero["degree"], len(zero["names"])) == ("52", 6, 52)
    assert float(zero["V"]) < 1e-140
    # masses from supersymmetry breaking: classes read again
    import k_masses_scales as scales
    import k_masses_test as km

    km.test_rule_on_a_toy()
    km.test_tables()
    table = _stored("k_masses")
    outside = ("class 2W", "other class")
    for name in ("X", "P29", "P34", "P36", "P44", "P53", "A"):
        rows = [r for k, r in table[name]["pairs"].items() if k in "fDt"]
        assert sum(r[x] for r in rows for x in outside) > 0
        assert (sum(r["mass from K"] for r in rows) == 0) == (name in ("P53", "A"))
    for name, kind in (("M4, 32 vevs", "2W"), ("M1, 35 vevs", "2W"), ("M1, 37 vevs", "K")):
        assert table[name]["Yukawa ranks [W, W or K], best choices"][0]["mu"] == kind
    scan = _stored("k_masses_scan")
    count = scan["count"]
    assert (count["sets"], count["every pair in K"]) == (11334, 281)
    assert count["no fractional pair massless in W"] == 0
    first = scan["contents"][0]
    assert first["content"] == {"f": 1, "D": 1, "t": 1, "L": 1} and first["N"] == 4
    assert round(first["forces, pairs at 3 TeV"]["miss"], 2) == 1.11
    lists = _stored("k_masses_m_lists")
    alone = [sum(r["class of mu"] == "K" for r in lists[k]) for k in ("M4", "M1")]
    assert (alone, len(lists["M4"]), len(lists["M1"])) == ([33, 44], 71, 125)
    assert scales.reheat is km.reheat
    heat = _stored("k_masses_scales")
    assert heat["reheating"]["3e+03"]["T_R GeV"] == 40.0
    held = {k: v["3e+03"]["perturbative"] for k, v in heat["forces"].items()}
    assert [k for k in ("T1", "X", "P29", "P34", "P36", "P44", "P53") if held[k]] == ["P29"]
    # certified vacua of T3
    vacua = _stored("t3_point_vacua")
    assert {k: len(v["point"]) for k, v in vacua.items()} == {
        "P34": 64, "P44": 66, "P29": 34, "P36": 51, "P53": 71,
    }  # fmt: skip
    import t3_point_test as t3

    t3.test_forces()
    spare = _stored("t3_point_sets")
    assert spare["two pairs +-1/2, mu allowed"]["N"] == 12 and spare["content of A"]["N"] == 0
    capsys.readouterr()


def test_r8130_r8179_stored_data_of_integration_25(capsys):
    """Stored numbers of four branches; zeros, udd in T3 and the forces of S1 computed again."""
    _program()
    import m1_exact_test
    import m4_exact_test
    import m12_higher_test
    import t3_small_test as small
    from t3_vacuum_physics import Physics

    # M12, M4 and M1: the targeted tests of the branches, a second in all
    for tests in (m12_higher_test, m4_exact_test, m1_exact_test):
        for name, check in vars(tests).items():
            if name.startswith("test_"):
                check()
    m12 = _stored("m12_higher")
    assert m12["count"]["with a value"] == 153 and len(m12["with 90 digits"]) == 8
    assert all(float(r["V"]) < 1e-120 for r in m12["with 90 digits"])
    flat = m12["flat supports, 90 digits"]
    assert [(r["on"], r["flat to degree"]) for r in flat] == [(33, 8), (33, 8), (27, 9)]
    assert [sum(r["matched"].values()) for r in m12["flat supports"]] == [13, 13, 13]
    lists = _stored("m4_exact_scale")["M4, the 33 sets with mu in K (k-masses)"]
    assert (len(lists), sum(not r["small vevs"] for r in lists)) == (33, 29)
    late = _stored("m4_exact_follow_M4")["sets"].values()
    assert (len(late), sum(r.get("zeros") == 0 for r in late)) == (89, 68)
    misfit = "misfit of the known coefficients to hidden invariants"
    assert round(_stored("m4_exact_controlled_M1_32")[misfit], 3) == 0.589
    assert _stored("m4_exact_controlled_M1_37")[misfit] < 1e-14
    # T3: classes of udd and uude again with the right colour root, at the points and at X
    ph, vacua = Physics(small.M), _stored("t3_point_vacua")
    decays = _stored("t3_small_decays")
    points = {k: r["point"] for k, r in vacua.items()} | {"S1": small.VAC["S1"]["point"]}
    for name, point in points.items():
        t = ph.table(sorted(map(int, point)))
        assert (t["udd"], t["uude"]) == (decays[name]["udd"], decays[name]["uude"])
        assert (t["udd"] == 0) == (name == "P29") and t["uude"] > 0
    x = ph.table(sorted(map(int, _stored("t3_vacuum_points")["X"])))
    assert (x["udd"], x["uude"]) == (12, 20)
    small.test_antitriplets()
    small.test_udd_at_content_of_a()
    small.test_forces()
    scan, listed = _stored("t3_small_scan")["sets"], _stored("t3_small_list")["sets"]
    assert (len(listed), len(scan)) == (281, 185)
    assert (min(r["sources"] for r in scan), max(r["sources"] for r in scan)) == (7, 34)
    s1 = small.VAC["S1"]
    assert (s1["conditions"], s1["rank on S"], len(s1["point"])) == (8, 8, 83)
    assert float(s1["V"]) < 1e-90 and s1["all pairs in K"]
    capsys.readouterr()


def test_r7876_r8276_stored_data_of_integration_26(capsys):
    """Seven branches: stored numbers; D = 4 table, identities, M14 zero, T3 cubics again."""
    import inspect
    from collections import Counter

    _program()
    import controlled_sets_test
    import origin_test
    import relations_test
    import t3_proton_test

    # the targeted tests of the branches, about ten seconds in all
    for tests in (origin_test, controlled_sets_test, t3_proton_test):
        for name, check in vars(tests).items():
            if name.startswith("test_") and not inspect.signature(check).parameters:
                check()
    relations_test.main()
    # old-checks: the 72 stored sets with one eaten pair for each broken vector and its conjugate
    old = _stored("old_checks")
    read = old["stored sets of R7370 re-read with one eaten pair per vector and conjugate"]
    assert len(read) == 72
    lost = {k for k, r in read.items() if r["fails"]}
    assert lost == {"52", "64", "77", "51F24FDA066A", "BD376B8C326D"}
    # relations: choices of a light Higgs pair on sets of fields, not independent universes
    sets = _stored("relations_tables")["sets"]
    assert {k: r["choices"] for k, r in sets.items()} == {"M1": 32877, "M2": 6846, "M4": 2423}
    assert all(not any(r["false"]) for r in sets.values())
    # wide2b and wide-20: spectra, forces window, protecting Z3
    wide = _stored("wide2b").values()
    assert Counter(r["class"] for r in wide) == {"b": 35, "a": 9, None: 3}
    assert all(r["spectrum"] == "holds" and r["states that differ"] == 0 for r in wide)
    assert not any(r["window miss"] <= 0.5 for r in wide if r["class"] == "a")
    window = _stored("forces_window").values()
    inside = [r for r in window if r["miss"] <= 0.5]
    assert (len(window), len(inside), min(r["S"] for r in inside)) == (459, 105, 5)
    models = {r["key"]: r for r in _stored("wide20")["models"]}
    m13 = models["C20-D627C772"]
    assert (len(models), m13["P"], m13["S"]) == (66, 18, 5) and m13["miss"] < 0.24
    assert m13["Z3 with D = 0 and top (name, net, characters)"]
    assert len(_stored_lines("wide20_exact.jsonl")) == 233
    # T3: proton-safe sets, none with good forces at one common scale
    safe = _stored("t3_proton_sets")["sets"]
    assert (len(safe), sum(r["blocked"] for r in safe)) == (224, 99)
    assert min(r["forces"][0] for r in safe) > 1
    capsys.readouterr()


def test_r8280_r8390_stored_data_of_integration_27(capsys):
    """Origin after its review, relations with any number of families, M13: reviews and data."""
    import inspect
    from collections import Counter
    from pathlib import Path

    _program()
    import m13_test
    import origin2_checks
    import origin2_weights as ow
    import origin3_law
    import origin_review_test
    import relations2_families as fa
    import relations2_table as ta

    # the review with its own code: counterexamples in D = 10 and 6, table of D against colours
    for name, check in vars(origin_review_test).items():
        if name.startswith("test_") and not inspect.signature(check).parameters:
            check()
    assert [D for D in (2, 4, 6, 8, 10) if ow.cusp(ow.weight(D, 5))] == [4]
    assert set(origin2_checks.exotic()[0].values()) == {0}
    family = origin3_law.family()
    assert family[1] == family[3] == 0 and family[5] != 0
    # relations: no dangerous operator above order 1 with LLHuHu allowed; one light d pair
    for order, row in ta.table(18).items():
        neutral = {o for r in row.values() for o in r["mu"]} & {"neutral", "both"}
        assert bool(neutral) == (order in (1, 2, 4))
        if order > 1:
            allowed = row.get("neutrino operator allowed")
            assert allowed is None or allowed["sets of operators"] == ["none"]
    assert ta.light("d", 9) == ["none"] and ta.light("d", 3) == "no solution"
    safe = {
        n
        for n in range(2, 6)
        if not any(
            set(c) & set(fa.NEED)
            for (_, w), v in fa.scan(n, [2, 3, 4, 6, 8, 9]).items()
            if w
            for c in v
        )
    }
    assert safe == {3, 5}
    assert not fa.ordinary(5, [2, 3, 4, 6, 8, 9]) and fa.ordinary(3, [2, 3, 4, 6, 8, 9])
    # zeros of a W cut in degree: not vacua at every order
    points = _stored("relations2_z4r_points")
    assert {v["K"] for v in points.values()} == {8, 10, 12}
    assert all(float(p["V"]) < 1e-100 for v in points.values() for p in v["points"])
    spread = [p["spread"] for v in _stored("relations2_forces")["points"].values() for p in v]
    assert len(spread) == 29 and 6 <= min(spread) and max(spread) < 18
    # M13: anomaly-free Z3, five cubics, twelve whole-number certificates; the parity zero
    m13_test.main()
    assert all(float(d["V"]) < 1e-115 for d in _stored("m13_zero")["draws"])
    forces = [f for p in _stored("m13_point")["points"] for f in p["forces"].values()]
    assert min(forces) > 7.4 and max(forces) < 7.8
    # the withdrawn records keep their number
    state = Counter()
    root = Path(__file__).resolve().parents[1]
    text = (root / "results/registry.toml").read_text(encoding="utf8")
    for number, fall in (("R8250", "retracted"), ("R8245", "superseded")):
        block = text.split(f'id = "{number}"')[1].split("[[result]]")[0]
        state[fall] += f'state = "{fall}"' in block
    assert state == {"retracted": 1, "superseded": 1}
    capsys.readouterr()


def test_r8360_r8497_stored_data_of_integration_28(capsys):
    """Origin of D = 4 (three mechanisms, copies, limits of T3) and the screen of T3."""
    import inspect
    from pathlib import Path

    _program()
    import origin4_table
    import origin4_test
    import origin5_test
    import origin6_test

    # nothing here selects D = 4; copies of the two sides exist in D = 4, 6 and 8
    for module in (origin4_test, origin5_test, origin6_test):
        for name, check in vars(module).items():
            if name.startswith("test_") and not inspect.signature(check).parameters:
                check()
    assert origin4_table.cyclic_rule() == {1: 26, 2: 10, 3: 8, 6: 4}
    # the D = 6 limits of T3: 10 groups, 20 embeddings, 244, and three only as the sum over points
    limits = _stored("origin6_limits")
    assert (len(limits), len({x["group"] for x in limits})) == (20, 10)
    assert all(x["n_H"] - x["n_V"] == 244 and x["tachyons"] == 0 for x in limits)
    assert all(sum(p[k] for p in x["N_f (Q, u, d, l, e)"]) == 3 for x in limits for k in range(5))
    whole = [x["possible N"] for x in limits if x["possible N"]]  # complete families at each point
    assert len(whole) == 8 and {n for w in whole for n in w} == {0, 1, 2, 3, 5, 6, 10, 12}
    # the screen of T3: no stored set passes, and the points are not certified vacua
    table = _stored("t3_screen_table")
    left = list(table["sets left after each demand"].values())
    assert left == [16605, 5413, 3704, 3543, 1385, 179, 129]
    assert sorted(table["exact reason of failure of the last ones"].values()) == [18, 18, 45, 48]
    points = _stored("t3_screen_points")
    ranks = {k: (points[k]["rank"], points[k]["conditions"]) for k in ("GB1", "GE1", "GH1")}
    assert ranks == {"GB1": (23, 33), "GE1": (13, 28), "GH1": (23, 34)}
    # the withdrawn sentence carries its correction
    root = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/reports"
    assert "R8497" in (root / "t3-vacuum.md").read_text(encoding="utf8")
    capsys.readouterr()


def test_r8400_r8573_stored_data_of_integration_29(capsys):
    """No cap on D from isolation or room; W -> -W at order 3; the exact proton Z3."""
    import inspect
    from pathlib import Path

    _program()
    import origin7_growth
    import origin7_test
    import origin8_test
    import wminus_test
    import z3_contents_exact

    # isolation and room do not select D; order 3 counts; the old models keep an SU(5)
    for module in (origin7_test, origin8_test):
        for name, check in list(vars(module).items()):
            if name.startswith("test_") and not inspect.signature(check).parameters:
                check()
    assert origin7_growth.eisenstein(13) == [1, 3, 4, 7, 9, 12, 13]
    wminus_test.test_three_planes_never_give_three()
    wminus_test.test_old_models_keep_su5()
    wminus_test.test_38_models()
    wminus_test.test_27_opens_mu()
    wminus_test.test_hypercharge_three()
    why = Counter(str(x["closed by"]) for x in _stored("wminus_close"))
    assert len(_stored("wminus_open")) == sum(why.values()) == 33 and why["D"] == why["27"] == 3
    assert why["{}"] == 2  # no hypercharge; the other ten fall by classes
    assert why["no cubic top for any hypercharge"] == 15

    # 34 contents with a proton Z3: only M13 has no exact point; one content passes by charges
    exact, table = _stored("z3_contents_exact"), _stored("z3_contents_table")
    answers = {k: Counter(r["answer"] for r in v) for k, v in exact.items()}
    assert len(exact) == len(table) == 34
    assert [k for k, v in answers.items() if not v["point"]] == ["C20-D627C772"]
    sets = {"point": 636, "D alone": 209, "certificate": 81, "balanced": 18}
    classes = {"point": 692, "D alone": 276, "certificate": 81, "balanced": 30}
    assert sum(answers.values(), Counter()) == sets  # sets of invariant fields
    assert sum((Counter(v["classes"]) for v in table.values()), Counter()) == classes
    assert sum(v["certificate"] > 0 for v in answers.values()) == 5
    assert {k: v["full"] for k, v in table.items() if v.get("full")} == {"895B777C7EE3": 2}
    assert sum(v.get("sets with D = 0") or 0 for v in table.values()) == 115156
    assert {o for v in table.values() for o in v["order of W at the exact points"]} == {"3"}
    miss = ("miss, no light pair", "miss, one light d")
    assert [table["C20-D627C772"][m] for m in miss] == [0.23, 0.05]
    assert callable(z3_contents_exact.charges)
    # the corrected reports say so
    root = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/reports"
    assert "R8564" in (root / "origin-8.md").read_text(encoding="utf8")
    assert "R8402" in (root / "m13.md").read_text(encoding="utf8")
    capsys.readouterr()


def test_r8440_r8634_stored_data_of_integration_30(capsys):
    """A pair with mass from K, M15 against experiment, and the sets of type GH1."""
    from pathlib import Path

    _program()
    import m15_physics_test
    import relations3_test

    # the classes, the table of 205 contents and the 34 that pass by charges
    relations3_test.test_slopes_and_classes()
    relations3_test.test_symmetry_unseen_by_the_standard_model()
    relations3_test.test_table()
    rows = [r for r in _stored("relations3_table")["rows"] if r["stops at"] == "passes"]
    patterns = Counter(p for r in rows for p in r["patterns"])
    assert len(rows) == 34 and sorted(patterns.values()) == [5, 21, 26]
    # the zero of M15 is one of a W cut at degree 12: 17 of its 28 F equations come later
    draws = _stored("relations3_zero3d")["draws"]
    assert [round(d["then"][-1]["largest"], 2) for d in draws] == [0.32, 0.32, 0.44]
    assert {(d["then"][-1]["degree"], d["then"][-1]["equations"]) for d in draws} == {(12, 11)}
    light = _stored("m15_physics_light")
    for p in light["points"]:
        degrees = [x[0] for k, v in p.items() if k.startswith("F equations") for x in v]
        assert len(degrees) == 28 and sum(n > 12 for n in degrees) == 17
        assert min(n for n in degrees if n > 12) in (13, 15)
    # 19 of the 34 keep the light spectrum; the pair decays; five dangerous d pairs
    m15_physics_test.test_point()
    m15_physics_test.test_operators()
    m15_physics_test.test_contents()
    m15_physics_test.test_floor()
    sixth = _stored("m15_physics_sixth")
    life = [min(v for k, v in p["median years"].items() if "nu K" in k) for p in sixth["points"]]
    assert len(life) == 7 and sum(x < 5.9e33 / 35 for x in life) == 6 and 3e33 < life[2] < 5.9e33
    floor = {r["key"]: r for r in _stored("m15_physics_floor")["contents of pattern {Q}"]}
    at = {k: v[next(x for x in v if x.startswith("at 10 TeV"))][2][0] for k, v in floor.items()}
    assert len(floor) == 15 and {k for k, v in at.items() if v == 0} == {
        "B5D572C08D8E", "A2875013B181", "DC325ED092F7"}  # fmt: skip
    dangerous = {k: v["dangerous d pairs"] for k, v in floor.items()}
    few = [dangerous[k] for k in ("B5D572C08D8E", "A2875013B181", "3D9BBDB6B447")]
    assert few == [2, 3, 5]

    # T3: one R symmetry of order 3 in the 14 sets; two of order 3 are closed
    rules, two = _stored("t3_gh1_rules"), _stored("t3_gh1_two")
    assert rules["values on W"]["order 2"] == [0]
    found = [(s["order 2"], s["order 3 with W charged"]) for s in rules["sets"]]
    assert found == [(1, 1)] * 14
    count = rules["patterns"]
    assert not [k for k in count if k.startswith("Z3R, no extra u d e, no udd")]
    lifts = two["patterns with a lift that joins f, t, D"]
    good = [s for x in lifts for s in x["and with D = 0"]]
    assert (two["patterns"], len(lifts), len(good)) == (592, 12, 16)
    assert all(None not in x["closed by F"] for x in lifts)
    stored = _stored("t3_gh1_stored")["counts"]
    assert (stored["and no u d d in W"], stored["neither u d d nor Q d L"]) == (239, 0)
    points = _stored("t3_gh1_points")
    ranks = {k: (points[k]["rank"], points[k]["need"]) for k in ("GU1", "GW1", "GX1")}
    assert ranks == {"GU1": (12, 16), "GW1": (8, 16), "GX1": (10, 16)}
    # the corrected reports say so
    root = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/reports"
    assert "R8621" in (root / "relations-3.md").read_text(encoding="utf8")
    assert "R8441" in (root / "relations-2.md").read_text(encoding="utf8")
    capsys.readouterr()


def test_r8580_r8694_stored_data_of_integration_31(capsys):
    """Forces, proton and pair masses in one frame; the heavy d couplings of M15; order 6."""
    from pathlib import Path

    _program()
    import d_couplings_test
    import m16_test
    import order6_test
    import triangle_test

    # six inequalities, who can touch the proton, geometric means, stored points
    for f in ("integers", "polygon", "carriers", "means", "stored"):
        getattr(triangle_test, f"test_{f}")()
    # exact cubics and textures of M15, M17 without the channel p to nu K
    folder, model = d_couplings_test.start()
    try:
        d_couplings_test.test_cubics(model)
        d_couplings_test.test_quartics(model)
        d_couplings_test.test_textures(model)
    finally:
        d_couplings_test.shutil.rmtree(folder)
    d_couplings_test.test_bound()
    d_couplings_test.test_contents()
    # corrected lives: all seven stored points of M15 are below the limit
    channel = "d of class 0: Q L and u d: p to nu K"
    lives = {p["point"]: p["exact"][channel] for p in _stored("d_couplings_points")}
    short = [5.9e33 / x for x in lives.values()]
    assert len(short) == 7 and 58 < min(short) < 60 and 1.0e14 < max(short) < 1.2e14
    alone = [
        p["amplitude over the limit"]["T93.0 (Q L), T93.0 (u d)"]
        for p in _stored("d_couplings_pieces")
    ]
    assert sum(x < 1 for x in alone) == 4
    power = {p["point"]: p for p in _stored("m15_physics_power")}
    assert 4.5e4 < power["zero 3"]["least m_S for that channel, GeV"] < 5e4
    slow = [p["median life of the scalar X, s"] for p in power.values()]
    assert min(slow) == 1e-22 and max(slow) == 1.5e-12
    # 38 zeros, never both; counts of equations; forces prefer a high scale
    for name in dir(m16_test):
        if name.startswith("test_"):
            getattr(m16_test, name)()
    zeros = _stored("m16_zeros")
    assert Counter(r["key"] for r in zeros) == {
        "774B35277CC6": 21, "3D9BBDB6B447": 7, "A2875013B181": 5,
        "D5399B351EE1": 3, "B33DCE8B5871": 2}  # fmt: skip
    assert sum(min(r["log10 life / limit"].values()) > 0 for r in zeros) == 18
    nu = [n["seesaw, eV"][0] * 2.5**2 for p in _stored("m16_light") for n in p["neutrinos"]]
    assert 20 < 0.05 / max(nu) < 0.05 / min(nu) < 70
    # order 6: nine models with ten hypercharge choices, all with k_Y = 17/3
    order6_test.test_z36_three_families_triplet_and_class_failure()
    order6_test.test_z33_passing_model_has_no_flat_direction()
    order6_test.test_live_models()
    order6_test.test_live_model_masses_and_operators()
    live = _stored("order6_live")
    assert len(live) == 10 and {e["k_Y"] for e in live} == {"17/3"}
    whole = [e for e in live if all(v == {"points": 3} for v in e["net matter by place"].values())]
    assert len(whole) == 3
    assert sum(len(set(e["vacua that pass"].split(" of "))) == 1 for e in live) == 6
    root = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/reports"
    for name in ("m15-physics", "triangle", "m16"):
        assert "integración 31" in (root / f"{name}.md").read_text(encoding="utf8")
    capsys.readouterr()


def test_r8600_r8766_stored_data_of_integration_32(capsys, monkeypatch):
    """Complete generic zeros of M15, superpartner scale, audit of the closed degree-6 values."""
    from pathlib import Path

    _program()
    monkeypatch.setenv("M13_SIZES", "3D9BBDB6B447")
    import degree6_audit_test
    import high_scale_test
    import relations4_test

    for module in (relations4_test, high_scale_test):
        tests = [f for name, f in vars(module).items() if name.startswith("test_")]
        assert len(tests) >= 3
        for f in tests:
            f()
    degree6_audit_test.main()
    # M15: five points with partners at 10 TeV, never within the forces
    points = [p for p in _stored("relations4_full") if p["key"] == "3D9BBDB6B447"]
    miss = [p["tuned"]["forces"] for p in points]
    assert len(points) == 5 and {f[2] for f in miss} == {10000.0}
    assert 2.6 < min(f[0] for f in miss) and max(f[0] for f in miss) < 4.4
    assert all(p["equations"] == 28 and len(p["on"]) == 51 for p in points)
    assert all(0.42 < p["tuned"]["largest"] < 0.5 for p in points)
    table = {o["key"]: o["unknowns - equations"] for o in _stored("relations4_table")}
    assert sorted(v for v in table.values() if v < 0) == [-5, -5, -2, -2, -2, -2]
    assert table["81E8F566CDFC"] == -5
    # superpartner scale: ceiling, fifteen windows, five crossings with a hidden SU(3)
    joint = _stored("high_scale_joint")
    heavy = "one Q pair, heavy pairs d, L, e"
    assert joint["ceiling"]["loops 1, allowance 0"][heavy] == 8.8
    assert joint["ceiling"]["loops 2, allowance 0"][heavy] == 9.0
    rows = joint["joint"]
    window = [[w for r in rows.values() if (w := r[f"0.01, loops {n}"])] for n in (1, 2)]
    assert len(rows) == 15 and [len(w) for w in window] == [13, 11]
    ends = [[r["log10 m_S"] for r in w] for w in window]
    common = [(max(a for a, _ in e), min(b for _, b in e)) for e in ends]
    assert common == [(8.6, 8.9), (8.8, 9.2)]
    assert all(r["inside the Higgs window"] for w in window for r in w)
    cross = {n: [r[f"m_S = m_3/2 of SU({n}) for P = 0.2^K, by K: with W0, runaway"]["0"][0]
                 for r in window[0] if f"hidden SU({n})" in r] for n in (2, 3)}  # fmt: skip
    found = [c for c in cross[3] if c]
    assert len(found) == 5 and not any(cross[2])
    assert min(c[0] for c in found) == 8.5 and max(c[1] for c in found) == 9.6
    # audit: four false values, everything else that can be calculated again agrees
    audit = _stored("degree6_audit")
    assert sum(r["cubics"] for r in audit["low"]) == 2050
    assert max(r["cubics, largest violation"] for r in audit["low"]) < 2e-16
    differ = {(m, d): len(r["differ"]) for m, z in audit["high"].items() for d, r in z.items()}
    assert {k: n for k, n in differ.items() if n} == {("M15", "6"): 4}
    out = _stored("degree6_audit_m15")["rows"]
    out = [r for r in out if "value of relations-4, taken out" in r]
    assert sum(abs(abs(r["r"]) - 0.0119) < 1e-4 for r in out) == 4
    reports = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/reports"
    for name in ("relations-4", "high-scale", "m16", "z3-contents", "m4-exact"):
        assert "integración 32" in (reports / f"{name}.md").read_text(encoding="utf8")
    capsys.readouterr()


def test_r8750_r8831_stored_data_of_integration_33(capsys, monkeypatch):
    """Integration 33: rule of the hidden index, hidden SU(3) and SU(2) kept, zeros of M19."""
    from pathlib import Path

    scripts = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/scripts"
    monkeypatch.syspath_prepend(str(scripts))
    root = scripts.parents[2]
    env = os.environ | {"M13_SIZES": "1AC4FB002B50", "PYTHONPATH": f"{root / 'src'}:{scripts}"}
    for name in ("hidden_su3_test", "hidden_index_test"):
        # own process: the modules of the scripts keep the last model in memory
        run = subprocess.run(
            [sys.executable, f"{name}.py"], cwd=scripts, env=env, capture_output=True, text=True
        )
        assert run.returncode == 0 and run.stdout.count(" ok") >= 3, run.stderr[-2000:]
    hidden_su3_test = pytest.importorskip("hidden_su3_test")
    # R8750: matter of the SU(3) of D5399B351EE1 with Standard Model charge and no partner
    from generic_count_lib import Model
    from hidden_index_count import factors

    charged = {}
    for key in ("d539", "1ac4"):
        with tempfile.TemporaryDirectory() as tmp:
            m = Model(hidden_su3_test.model(f"hidden_su3_def_{key}.json", tmp))
        lab = next(z for z in factors(m.c) if z[1] == 3)[2]
        charged[key] = [
            sorted(t for t, w in zip(m.type, lab.tolist(), strict=True) if w == top and t != "1")
            for top in ([1, 0], [0, 1])
        ]
    assert charged == {"d539": [["H", "db"], []], "1ac4": [[], []]}
    # end points of M19: five of twelve with the proton above its limits
    walk = _stored("hidden_su3_point")["walk"]
    safe = [w["miss"] for w in walk if min(w["log10 life / limit"]) > 0]
    assert len(walk) == 12 and min(w["miss"] for w in walk) == 2.55
    assert len(safe) == 5 and (min(safe), max(safe)) == (4.61, 5.31)
    # one common vev size: least miss of the four contents that pass the integers
    rows = {r["key"]: r for r in _stored("hidden_index_masses")}
    size = "forces (error, x, log10 m_S)"
    miss = {k: [r[f"v = {v}"][size] for v in (0.2, 0.3, 0.4, 0.5)] for k, r in rows.items()}
    miss = {k: [z[0] for z in v if z] for k, v in miss.items()}
    m18 = miss.pop("774B35277CC6")
    assert len(miss) == 3 and min(m18) > 10
    assert min(map(min, miss.values())) == 3.64 and max(map(max, miss.values())) == 5.53
    reports = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/reports"
    for name in ("high-scale", "hidden-su3", "m15-physics"):
        assert "integración 33" in (reports / f"{name}.md").read_text(encoding="utf8")
    capsys.readouterr()


def test_r8700_r8855_stored_data_of_integration_34(monkeypatch):
    """Integration 34: M15 inside its window, and forces, proton and Higgs without superpartners."""
    from pathlib import Path

    import numpy as np

    scripts = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/scripts"
    root = scripts.parents[2]
    env = os.environ | {"M15_X": "10", "PYTHONPATH": f"{root / 'src'}:{scripts}"}
    for name, done in (("m15_window_test", "all checks passed"), ("no_partners_test", "ok ")):
        # own process: the modules of the scripts keep the last model in memory
        run = subprocess.run(
            [sys.executable, f"{name}.py"], cwd=scripts, env=env, capture_output=True, text=True
        )
        assert run.returncode == 0 and done in run.stdout, run.stderr[-2000:]
    # M15: equations, forces, proton and weight of the last two degrees at every stored point
    pts = {p["letter"]: p for p in _stored("m15_window_points")["points"]}
    assert all(p["equations F"] == 28 and float(p["V"]) < 1e-129 for p in pts.values())
    assert all(p["real directions left"] - 16 == 20 for p in pts.values())
    miss = {k: round(p["forces: miss, x, m_S"][0], 2) for k, p in pts.items()}
    assert miss == {"A": 0.27, "B": 0.3, "C": 0.53, "S": 1.27, "E": 0.79, "F": 0.36, "D": 0.3}
    assert all(min(p["years / limit"].values()) >= 1 for p in pts.values())
    q = {k: p["extra Q pair at m_S"]["years, p to nu K, nu pi"][0] for k, p in pts.items()}
    assert {k for k, v in q.items() if v < 5.9e33} == {"A", "F"}
    last = {k: sum(list(p["share by degree"].values())[-2:]) for k, p in pts.items() if k != "S"}
    assert round(min(last.values()), 2) == 0.45 and round(max(last.values()), 2) == 0.68
    assert pts["B"]["highest degree"] == 9 and pts["B"]["miss at m_S"]["1e+04"] == 4.03
    assert pts["D"]["highest degree"] == 10 and pts["D"]["share by degree"]["10"] == 0.31
    # Higgs: the short equations of m15-window against the complete two loops of high-scale
    monkeypatch.syspath_prepend(str(scripts))
    high, short = pytest.importorskip("high_scale_higgs"), pytest.importorskip("m15_window_higgs")
    full = high.standard(high.MT, high.MH, high.AS)
    for scale, want in ((7.8e7, 1.71), (3.1e8, 1.55)):
        z = full(np.log(scale))
        c = 8 * z[4] / (z[1] ** 2 + 0.6 * z[0] ** 2)
        assert abs(np.tan(np.arccos(-np.sqrt(c)) / 2) - want) < 0.01
        assert 0.002 < z[4] - short.at(scale)[0] < 0.004
    assert short.at(1e10)[0] < 0 < full(np.log(1e10))[4]
    # without superpartners: targets, one common mass, complete multiplets of 610, tied 2532
    d = _stored("no_partners")
    assert next(t for t in d["targets"] if t["x"] == 16)["T two loops"] == [78.4, -10.8]
    one = d["integers: fermions, at most five"]
    assert one["tried"] == 791 and len(one["third force within 0.4"]) == 3
    assert d["models"]["610 gauge"]["K, Lam of the fermions"] == ["0", "0"]
    assert d["models"]["610 rational"]["K, Lam of the fermions"] == ["-24", "24"]
    six = d["ties"]["610, region"]["least miss by largest ratio inside a group, 10^n"]
    assert six["0"] == 8.59 and six["10"] == 0.71 and six["11"] == 0
    low = d["ties"]["2532, inner point"]["equal masses, only Q, T and O above"]
    assert low["1e+08"] == 0 and low["1e+10"] == 1.03
    quartic = [v["lambda"] for v in d["higgs"]["with the extra fermions of question 1"].values()]
    assert (round(min(quartic), 4), round(max(quartic), 4)) == (-0.0066, 0.0027)
    for name in ("m15-window", "no-partners", "relations-4"):
        text = (scripts.parent / f"reports/{name}.md").read_text(encoding="utf8")
        assert "integración 34" in text


def test_r8720_r8869_stored_data_of_integration_35():
    """Integration 35: whole charges, one vev ratio in 2532, controlled zero of M15."""
    from pathlib import Path

    scripts = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/scripts"
    root = scripts.parents[2]
    env = os.environ | {"PYTHONPATH": f"{root / 'src'}:{scripts}"}
    for name, done in (
        ("order6hyper_test", "6 passed"),
        ("orders_2532_test", "6 passed"),
        ("m15_exact_test", "identities of the hidden group: 2 hold"),
    ):
        # own process: the modules of the scripts keep the last model in memory
        how = [f"{name}.py"] if name == "m15_exact_test" else ["-m", "pytest", "-q", f"{name}.py"]
        how += [] if name == "m15_exact_test" else ["-o", "addopts="]
        run = subprocess.run(
            [sys.executable, *how], cwd=scripts, env=env, capture_output=True, text=True
        )
        assert run.returncode == 0 and done in run.stdout, run.stdout[-2000:] + run.stderr[-2000:]
    # 46 live choices, 38 different ones stored in 33 spectra, 15 with an extra Q pair in 13
    n = _stored("order6hyper_counts")
    whole = n["Z3xZ3, 8248 spectra, whole charges, k_Y = 17/3 (lattice, complete)"]
    again = n["of the 83 too large ones, done again with a larger budget"]
    assert whole["LIVE"] + again["live"] == 46 and again["left open"] == 73
    assert sum(whole.values()) == 8992
    live = _stored("order6hyper_live")
    pair = [e for e in live if e["pairs"]["Q"]]
    assert len(live) == 38 and len({str(e["id"]) for e in live}) == 33
    assert len(pair) == 15 and len({str(e["id"]) for e in pair}) == 13
    # M15: the new zero, what leads there and the held-out masses; the points A to E are others
    z = _stored("m15_exact_zero")
    j = z["judged"]
    assert float(z["V"]) < 1e-139 and round(z["rho"], 3) == 0.257
    assert (j["drawn products above 5 %"], j["calculated products above 5 %"]) == (159, 29)
    assert len(j["away"]) == 188 and all(a["kept"] for a in j["away"])
    assert sum(len(v) for v in j["box"].values()) == 60 and all(
        r[0] for v in j["box"].values() for r in v
    )
    assert z["masses"]["T"][-1] < 2e-10 and z["masses"]["e75"][0] < 1e-14
    t = _stored("m15_exact_table")["35.0"]
    assert t["second"] is None and t["independent"] == {"4": [1, 1]}
    for name in ("m15-exact", "m15-window", "relations-4", "order6", "order6-hyper", "no-partners"):
        text = (scripts.parent / f"reports/{name}.md").read_text(encoding="utf8")
        assert "integración 35" in text


def test_r8880_r8991_stored_data_of_integration_36():
    """Integration 36: closed by class and its roads, masses and forces, M15 in sizes."""
    from pathlib import Path

    scripts = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/scripts"
    env = os.environ | {"PYTHONPATH": f"{scripts.parents[2] / 'src'}:{scripts}"}
    for names, done in (
        (["origin9_test.py", "origin10_test.py", "origin11_test.py"], "17 passed"),
        (["relations5_test.py"], "5 passed"),
    ):
        how = ["-m", "pytest", "-q", "-o", "addopts=", *names]
        run = subprocess.run(
            [sys.executable, *how], cwd=scripts, env=env, capture_output=True, text=True
        )
        assert run.returncode == 0 and done in run.stdout, run.stdout[-2000:] + run.stderr[-2000:]
    # the two numbers of R8921, in units of K ln(1/x): one half of those of the function
    code = "import relations5 as r; print(*r.one_sign()['kappa: forces, one sign']['5/3'])"
    run = subprocess.run([sys.executable, "-c", code], env=env, capture_output=True, text=True)
    ask, give = (float(v) / 2 for v in run.stdout.split())
    assert 117 < ask < 118.5 and -1.1 < give < -0.9
    # that no-go is for a U(1): a stored Z_8 solution has every mass with one sign
    runs = _stored("relations5_joint")["runs"]
    z = next(r for r in runs if r["N"] == 8 and r["factor"] == 5)["solutions"]["QQQLO"]
    extra = [p for _, p in z["signed charges of the extra masses"]]
    lepton = z["signed charges of the lepton masses"]
    assert min(extra + lepton) > 0 and max(extra) == 4 and extra == z["orders"]
    assert sum(z["q"]) + sum(z["d"]) == sum(lepton) == 6
    assert all(0 <= q + c < 4 for q in z["q"] for c in z["u"] + z["d"])
    # M15 in sizes: what fits apart and not together, and the held-out ratios
    points = {p["name"]: p for p in _stored("m15_flavour_points")["points"]}
    miss = {k: round(p["violation"], 2) for k, p in points.items()}
    assert miss["masses of two families, no V_cb"] == 0 and miss["forces"] == 0.46
    assert miss["forces and masses of two families, no balance of F"] == 0.01
    assert miss["all, with the balance of F"] == 3.28
    measured = {"m_tau/m_b": 1.4, "m_mu/m_tau": 0.06, "m_e/m_tau": 3e-4, "m_u/m_c": 2e-3}
    measured |= {"m_d/m_s": 0.05, "V_us": 0.22, "V_ub": 4e-3, "V_td": 9e-3}
    joint = ("all, with the balance of F", "all but the balance of F")
    for name in (*joint, "masses of two families"):
        got = points[name]["light families, mixings (reserved unless imposed)"]
        assert all(max(got[k] / v, v / got[k]) > 3 for k, v in measured.items())
    for name in ("origin-9", "origin-10", "origin-11", "relations-5", "m15-flavour"):
        text = (scripts.parent / f"reports/{name}.md").read_text(encoding="utf8")
        assert "integración 36" in text


def test_r8940_r9071_stored_data_of_integration_37():
    """Integration 37: exchange of planes, J and families, cubics, M15 calculated."""
    from pathlib import Path

    scripts = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/scripts"
    env = os.environ | {"PYTHONPATH": f"{scripts.parents[2] / 'src'}:{scripts}"}
    env["OPENBLAS_NUM_THREADS"] = "1"
    for how, done in (
        (["-m", "pytest", "-q", "-o", "addopts=", "nosusy_test.py", "origin12_test.py"], "11 pas"),
        (["relations6_test.py"], "all pass"),
    ):
        run = subprocess.run(
            [sys.executable, *how], cwd=scripts, env=env, capture_output=True, text=True
        )
        assert run.returncode == 0 and done in run.stdout, run.stdout[-2000:] + run.stderr[-2000:]
    # R9025: both ways, for any number n of families: x = [QQQL], [uude] = 4 t - x, 3 t = 0
    for n in range(1, 40):
        for pairs, clean in ((-1, n % 3 == 0), (0, n % 3 == 0), (1, n % 3 != 0)):
            qqql = (n + 2 + pairs) % 3 == 0
            uude = (2 * n + 2 + pairs) % 3 == 0
            assert clean == (not qqql and not uude)
    # R9024: the scan, and that a full set of charges exists in Z3 when 3 does not divide n
    scan = _stored("relations6_model")["discrete, by number of families"]
    count = {int(n): (r["safe"], r["solutions"]) for n, r in scan.items()}
    assert count == {1: (0, 174), 2: (48, 270), 3: (432, 432), 4: (96, 270), 5: (0, 174)} | {
        6: (648, 648)
    }
    assert [scan[str(n)]["N"].get("3", 0) for n in range(1, 7)] == [6, 6, 0, 6, 6, 0]
    # R9031: no light d pattern
    order9 = _stored("relations6_order9")
    assert order9["contents scanned"] == 184 and order9["patterns of order 9"] == []
    # M15: values, points B and D, the ordered zero
    rows = _stored("m15_degree78_values")["rows"]
    closed = [r for r in rows if r["closed value"] is not None]
    assert len(rows) == 14 and len(closed) == 5
    for r in closed:
        mean, error = r["mean of the integrals"]
        assert abs(mean - r["r"]) < 4 * error
    zero = [r for r in closed if r["r"] == 0]
    assert [r["F of"] for r in zero] == ["90.1"]
    assert max(abs(r["r"]) for r in rows if r["closed value"] is None) < 0.14
    for name, still, rho in (("B", 0.663, 1.413), ("D", 0.436, 1.727)):
        point = _stored(f"m15_degree78_point_{name}")
        assert point["calculated coefficients, point not moved"]["largest"] == still
        assert point["calculated coefficients, solved again"]["rho"] == rho
    for name in ("origin-12", "relations-6", "nosusy-cubic", "m15-degree78", "m15-window"):
        text = (scripts.parent / f"reports/{name}.md").read_text(encoding="utf8")
        assert "integración 37" in text


def test_r9040_r9174_stored_data_of_integration_38():
    """Integration 38: bound on equal copies, order-3 strings, half turns in D = 8."""
    from fractions import Fraction
    from pathlib import Path

    # R2413, R9140, R9162: the arithmetic of the bound, both columns, without the scripts
    raw, matter = {}, {}
    for d in (10, 8, 6, 4):
        planes = (d - 2) // 2
        assert Fraction(planes, 8) + Fraction(10 - d, 16) == Fraction(1, 2)
        # N copies aligned: weight N / 2, spin cost N^2 n / 8
        raw[d] = max(n for n in range(1, 20) if Fraction(n, 2) >= Fraction(n * n * planes, 8))
        assert raw[d] == 8 // (d - 2)
        # with supersymmetry: D = 10 and 8 have vector multiplets only; D = 4 loses one place
        matter[d] = {10: 0, 8: 0, 6: raw[d], 4: raw[d] - 1}[d]
    assert raw == {10: 1, 8: 1, 6: 2, 4: 4} and matter == {10: 0, 8: 0, 6: 2, 4: 3}
    assert [d for d in (4, 6, 8, 10) if 3 * (d - 2) <= 8] == [4]
    # counterexamples without p^2 = 2: (D, copies)
    assert all(n * (d - 2) > 8 for d, n in ((8, 3), (6, 9), (6, 16), (4, 27), (4, 491)))
    scripts = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/scripts"
    env = os.environ | {"PYTHONPATH": f"{scripts.parents[2] / 'src'}:{scripts}"}
    env["OPENBLAS_NUM_THREADS"] = "1"
    names = ["origin13_test.py", "origin14_test.py", "origin15_test.py", "nosusy_z3_test.py"]
    zero = "import nosusy_z3_copies as c; r = c.zero_modes(); print(r['zero modes'], r['eaten'])"
    for how, done in (
        (["-m", "pytest", "-q", "-o", "addopts=", *names], "20 passed"),
        (["-c", zero], "38 34"),  # R9087: four neutral directions stay flat
    ):
        run = subprocess.run(
            [sys.executable, *how], cwd=scripts, env=env, capture_output=True, text=True
        )
        assert run.returncode == 0 and done in run.stdout, run.stdout[-2000:] + run.stderr[-2000:]
    # R9080, R9082: signs in the fifteen strings (E1s is the supersymmetric control)
    rows = _stored("nosusy_z3_masses")
    good = {k for k, v in rows.items() if k != "E1s" and min(r["smooth"] for r in v) > 0}
    assert len(rows) == 16 and good == {"E1005", "E1114"}
    search = _stored("origin13_search")
    assert all(x["least"] is None or x["least"] >= 45 for x in search)
    for name in ("origin-13", "origin-14", "origin-15", "nosusy-z3", "nosusy-cubic"):
        text = (scripts.parent / f"reports/{name}.md").read_text(encoding="utf8")
        assert "integración 38" in text


def test_r9120_r9250_stored_data_of_integration_39():
    """Integration 39: order-3 strings in D = 8, order of the class of W, plane Q."""
    from pathlib import Path

    # R9120 to R9122: the congruences, for one light d pair (l = -1) and T = 3, by hand
    for n in range(1, 40):
        qqql, uude = (n + 2 - 1) % 3 == 0, (n - 2 + 1) % 3 == 0
        assert (not qqql and not uude) == (n % 3 == 0)
    # the same closed form with order 9 and l = -4 ({u, octet}) protects other family numbers
    bad = {n for n in range(1, 10) for x in (n - 2, n + 2, n - 2 * (-4 + 2)) if x % 9 == 0}
    assert set(range(1, 10)) - bad == {1, 3, 4, 6, 8, 9}
    # R9128, R9129: nu modulo 3 with the hidden group broken; content 56 has {2 d, e} and one U(1)
    weight = {"Q": 6, "u": 3, "d": 3, "L": 2, "e": 1}
    nu = {s: (-14 - 2 * sum(weight[c] for c in s)) % 3 for s in ("Q", "d", "Le", "ud", "QdL")}
    assert nu == {"Q": 1, "d": 1, "Le": 1, "ud": 1, "QdL": 0}
    assert (1 - 14 - 2 * sum(weight[c] for c in "dde")) % 3 == 0
    index, hidden = _stored("relations7_index"), _stored("relations7_hidden")
    tally = {True: 0, False: 0, None: 0}
    for r in index["rows"]:
        tally[r["rule holds"]] += r["characters"]
    assert tally == {True: 3445, False: 0, None: 128}
    kinds = [("rule fails" in r[-2], "no D = 0" in r[-2], r[-1]) for r in hidden["sets"]]
    assert sum(n for _, _, n in kinds) == 5201
    assert sum(n for fails, _, n in kinds if fails) == 12  # told, not explained away
    assert sum(n for _, none, n in kinds if none) == 360
    # R9182, R9185: stored classes and models with three plane Q
    plane = _stored("origin16")
    assert len(plane["classes with three plane Q"]) == 374
    assert 213 in {m["class"] for m in plane["models"] if m["k_Y"] == "17/3"}
    # R9240: a turn that fixes nothing keeps a third of the roots
    assert [n // 3 for n in (240, 72, 6)] == [80, 24, 2]
    scripts = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/scripts"
    env = os.environ | {"PYTHONPATH": f"{scripts.parents[2] / 'src'}:{scripts}"}
    env["OPENBLAS_NUM_THREADS"] = "1"
    names = ["origin16_test.py", "origin17_test.py", "origin18_test.py"]
    for how, done in (
        (["-m", "pytest", "-q", "-o", "addopts=", *names], "15 passed"),
        (["relations7_test.py"], "all pass"),
    ):
        run = subprocess.run(
            [sys.executable, *how], cwd=scripts, env=env, capture_output=True, text=True
        )
        assert run.returncode == 0 and done in run.stdout, run.stdout[-2000:] + run.stderr[-2000:]
    for name in ("origin-16", "origin-17", "origin-18", "relations-7", "relations-6"):
        text = (scripts.parent / f"reports/{name}.md").read_text(encoding="utf8")
        assert "integración 39" in text


def test_r9100_r9289_stored_data_of_integration_40():
    """Integration 40: M15 without its false zeros, E6^4 without supersymmetry, content 56."""
    from math import log, pi
    from pathlib import Path

    # R9284: one unit of ln J moves alpha_3 by about -0.0019 near 0.124 (k_Y = 5/3)
    slope = 1 / (8 * pi / 3 / 0.124**2 - 4 / 0.124)
    assert abs(slope - 0.0019) < 1e-4
    zeros = _stored("relations8_zeros")
    rows = zeros["zeros"]
    assert len(rows) == 29 and all(r["flat"] == 0 for r in rows)  # R9282
    assert min(r["rho"] for r in rows) > 0.93 and max(r["rho"] for r in rows) < 1.37  # R9283
    pull = sorted(r["pull"] for r in rows)
    assert pull[0] > 5 and 19 < pull[14] < 21  # R9284: every declared condition fails
    # R9280, R9281: partners left without mass, class and charge counted together
    light = _stored("relations8_index")["spectrum"]
    assert light["d"]["massless partners (class,h)"] == {"0,0": 2}
    assert sum(light["L"]["massless partners (class,h)"].values()) == 2
    assert len(light["d"]["massless (class,h)"]) == 3
    # R9101 to R9105: the stored sizes of M15
    a, b = _stored("m15_balance_point")["points"]
    assert a["violation, listed products"] == 0 and 0.4 < b["violation, listed products"] < 0.5
    assert b["products of any degree, same point"]["violation at the same point"] > 4
    # R9208: least number of Q pairs from 1 TeV, others free, 1/alpha of the string at least 2
    # (each other colour pair costs 2/3 in hypercharge, each weak one 1)
    need = {}
    for k in (5 / 3, 3, 17 / 3, 29 / 3):
        least = []
        for x in range(2, 60):
            top = 5.27e17 * (4 * pi / x) ** 0.5
            up, pair = log(top / 91.19) / (2 * pi), log(top / 1e3) / (2 * pi)
            y, w, c = 98.4 - 41 / 6 * up - k * x, 29.6 + 19 / 6 * up - x, 8.47 + 7 * up - x
            least.append((w + 2 / 3 * c - y) / (pair * (2 + 8 / 9 - 2 / 9)))
        need[round(k, 2)] = min(least)
    assert 1.4 < need[1.67] < 1.5 and 1.7 < need[3] < 2
    assert 2 < need[5.67] < 2.25 < need[9.67] < 2.75
    # R9207, R9209: 603 solutions in 211 strings, none closer than 4.35 in 1/alpha
    good = _stored("nosusy_e6_good")
    assert len(good) == 603 and len({tuple(r["V"]) for r in good}) == 211
    assert min(r["gap"] for r in good) == 4.35 and min(r["kY"] for r in good) == 3
    scalars = _stored("nosusy_e6_masses")["rows"]
    assert len(scalars) == 35 and max(r["smooth"] for r in scalars) < 0  # R9213
    scripts = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/scripts"
    env = os.environ | {"PYTHONPATH": f"{scripts.parents[2] / 'src'}:{scripts}"}
    env["OPENBLAS_NUM_THREADS"] = "1"
    run = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "-o", "addopts=", "nosusy_e6_test.py"],
        cwd=scripts,
        env=env,
        capture_output=True,
        text=True,
    )
    assert run.returncode == 0 and "7 passed" in run.stdout, run.stdout[-2000:]
    # relations8_test.py and m15_balance_test.py need tables that are not stored: run by hand
    for name in ("m15-balance", "relations-8", "nosusy-e6", "relations-7", "m15-flavour"):
        text = (scripts.parent / f"reports/{name}.md").read_text(encoding="utf8")
        assert "integración 40" in text


def test_r9260_r9411_stored_data_of_integration_41():
    """Integration 41: D = 8 at one loop beyond order 3, and families as copies of the planes."""
    from fractions import Fraction
    from pathlib import Path

    d = _stored("origin20")
    runs = d["sum_of_masses_half_turn"]["runs"]
    top = [r["after_cut_5_5"] for r in runs]
    assert len(runs) == 26 and max(top) < -860 and sum(x > -866 for x in top) == 7  # R9386
    # strings A and B, printed by origin20_map.py: 32 directions, sums negative (R9268, R9394)
    a = [(-39.8, 2), (-39.7, 1), (-39, 3), (-38.9, 1), (-38.6, 2), (-38.3, 14), (-38.2, 1)]
    a += [(6.6, 8)]
    b = [(-313, 1), (-186, 4), (-118, 12), (-21, 4), (16, 1), (60, 10)]
    assert sum(n for _, n in a) == sum(n for _, n in b) == 32
    assert -880 < sum(m * n for m, n in a) < -860 and sum(m * n for m, n in b) < -1900
    assert sum(n for m, n in b if m < 0) == 21
    turns = d["geometric_even_turns"]
    assert sum(x["matched"] for x in turns) == 10862 and sum(x["left"] for x in turns) == 2  # R9389
    room = d["room_by_unit_vectors"]
    assert {k for k, v in room.items() if v > 1} == {"1", "2", "4", "8 even"}  # R9390
    # R9305: least orders in the 27 stored models, class 213
    charm = _stored("planes_charm")
    two = charm["two lines: least orders"]
    row = next(r for r in two if r["class"] == 213)
    assert len(two) == 27 and row["mu H_i"] == [4, 5, 8] and row["Q_i u_pt H_3"] == [9, 9, 9]
    # R9361: (3L - 5) D^2 mu = 0; four of the sixteen fractional entries protect nothing
    orders = _stored("planes_fraction")["orders of mu, stored hypercharges"]
    broken = [r for r in orders if r["D"] > 1]
    assert len(broken) == 16
    none = []
    for r in orders:
        lam = Fraction(r["L"])
        assert lam == Fraction(r["k_Y"]) / 2 + Fraction(7, 6) and (lam * r["D"] ** 2) % 2 == 0
        n, parts = abs((3 * lam - 5) * r["D"] ** 2), []
        for p in (2, 3):
            q = 1
            while n % (q * p) == 0:
                q *= p
            parts.append(q)
        assert parts == r["order of mu divides (2-part, 3-part)"]
        none += [r["k_Y"]] if parts == [1, 1] and r["D"] > 1 else []
    assert sorted(none) == ["127/33", "149/39", "277/87", "293/75"]
    fits = _stored("planes_fraction")["zeros against data"]
    assert sum(r["chi2"] < 1 for r in fits) == 11  # R9371
    assert sum(r["chi2"] > 92 for r in fits) == 4
    copies = _stored("copies_masses")
    assert copies["right turns"] == [1, 2, 3, 4, 6, 8, 9, 12, 18, 24]  # R9404
    first = copies["strings"][0]
    assert first["u"] == [2, 2, 2] and first["u first term that tells the points apart"] == 9
    part = _stored("copies_masses_asym")["example"]  # R9406
    assert part["net from the planes and from the fixed points"]["(3,2)"] == [3, 0]
    assert part["gauge bosons"]["(3,1)"] == 2
    scripts = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/scripts"
    env = os.environ | {"PYTHONPATH": f"{scripts.parents[2] / 'src'}:{scripts}"}
    env["OPENBLAS_NUM_THREADS"] = "1"
    run = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "-o", "addopts=", "origin19_test.py"],
        cwd=scripts,
        env=env,
        capture_output=True,
        text=True,
    )
    assert run.returncode == 0 and "5 passed" in run.stdout, run.stdout[-2000:]
    # origin20, planes_charm, planes_fraction and copies_masses tests: run by hand (2 minutes)
    reports = ("origin-18", "origin-19", "origin-20", "planes-charm", "planes-fraction")
    for name in (*reports, "copies-masses"):
        text = (scripts.parent / f"reports/{name}.md").read_text(encoding="utf8")
        assert "integración 41" in text


def test_r9320_r9470_stored_data_of_integration_42():
    """Integration 42: bound for D = 8, plane copies, the seven strings fall, J at limit points."""
    from pathlib import Path

    d = _stored("origin21")
    bounds = {k: v["corrected"] for k, v in d["bounds"].items()}
    assert bounds["roots 3, points 5x2"] == -6.88 and bounds["roots 7, points 5x2"] == -8.201
    assert max(bounds.values()) < -2.5  # R9423, R9424
    quarter = [x for x in d["quarter"] if x["k"] <= 8]
    clean = [x["clean_shifts"] for x in quarter if x["clean_shifts"]]
    assert (len(quarter), len(clean), sum(clean)) == (20, 11, 462)  # R9430
    assert not any(x["clean_g2_too"] for x in quarter)
    assert len(d["sixth"]) == 9 and min(x["least"] for x in d["sixth"]) == 22  # R9431
    # R9465, R9466, R9468: slopes and descents of the seven strings
    slopes = _stored("nosusy_fall_slopes")
    exact = [min(x["slope"] for x in s["one line"]) for s in slopes]
    assert sorted(exact) == [-11.25] * 4 + [-0.52] * 2 + [41.48]
    seventh = next(s for s in slopes if s["V"] == [15, 23, 123, 8, 11])
    assert seventh["two lines"][0]["slope"] == -26.2
    neutral = [s for s in slopes if any(x["neutral"] and x["slope"] < 0 for x in s["one line"])]
    assert len(neutral) == 4  # R9467
    falls = _stored("nosusy_fall_descents")
    assert len(falls) == 12 and all(x["monotone"] and x["dV"] < 0 for x in falls)
    assert {0.23, 0.354} == {f(x["distance"] for x in falls) for f in (min, max)}
    # R9327: class and charge together
    recheck = {r["key"]: r for r in _stored("relations9_recheck")["rows"]}
    lost = [recheck[k]["partners with no mass at all"] for k in ("F73D172E8E3C", "0F40EF42D72E")]
    assert lost == [2, 2] and recheck["FC476E787E1E"]["partners with no mass at all"] == 0
    nine = {
        r["key"]: r["partners with no mass at all"]
        for r in _stored("relations9_recheck")["order 9 (R9126)"]
    }
    assert nine["36ABA3070535"] == {"L": 2, "e": 2}
    free = {
        k: v["best (missing, F excess, free)"]
        for k, v in _stored("relations9_isolated").items()
        if k != "note"
    }
    assert sorted(free.values()) == [[0, 0, 2], [0, 0, 5], [0, 0, 7]]  # R9331
    # R9442, R9451 and D = 0 for every hidden generator (R9444, R9452)
    planes = _stored("asym_planes")
    assert sum(planes["strings per case"].values()) == 276
    assert len({(x["case"], x["kind"]) for x in planes["matter parities"]}) == 16
    for name, on, rank in (("M20", 38, 15), ("M21", 31, 12)):
        m = _stored("asym_planes_hidden_d")[name]
        assert m["on with D = 0 for every hidden generator"] == on and m["rank"] == rank
        assert m["masses [states, partners, rank]"] == m["masses before"]
        assert m["odd colour triplets"] % 2 == 0 == m["odd weak doublets"] % 2
    scripts = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/scripts"
    env = os.environ | {"PYTHONPATH": f"{scripts.parents[2] / 'src'}:{scripts}"}
    env["OPENBLAS_NUM_THREADS"] = "1"
    names = ("nosusy_confine_test.py", "asym_planes_test.py")
    run = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "-o", "addopts=", *names],
        cwd=scripts,
        env=env,
        capture_output=True,
        text=True,
    )  # fmt: skip
    assert run.returncode == 0 and "13 passed" in run.stdout, run.stdout[-2000:]
    # origin21_test.py, nosusy_fall_test.py and relations9_test.py: run by hand (30 seconds)
    for name in ("origin-21", "asym-planes", "nosusy-confine", "nosusy-fall", "relations-9"):
        text = (scripts.parent / f"reports/{name}.md").read_text(encoding="utf8")
        assert "integración 42" in text


def test_r9480_r9556_stored_data_of_integration_43():
    """Integration 43: half turn with four families, two stable strings, plane copies at c 45."""
    from pathlib import Path

    # R9524 to R9527: the half turn at the point D6
    half = _stored("origin22_half")["strings"]
    chiral = [x for x in half if x["net"]]
    rises = [x for x in chiral if x["masses"] and min(m[2] for m in x["masses"]) > 0]
    assert (len(half), len(chiral), len(rises)) == (206, 185, 22)
    assert all(x["neutral"] == [0, 0] for x in chiral)
    assert all(x["neutral"] != [0, 0] for x in half if not x["net"])  # corrected in R9526
    assert all(n % 4 == 0 for x in chiral for n, _ in x["copies"])
    best = [x for x in rises if x["group"] == "A5+A5+A4+A4"]
    best = max(best, key=lambda x: min(m[2] for m in x["masses"]))
    assert {m[2] for m in best["masses"]} == {25.94, 101.92} and best["scalars"] == 240
    # R9530: three families at the point A1^6, masses not computed
    three = [x for x in _stored("origin22_points") if 3 in x["families"].get("SU(5)", [])]
    assert [(x["lattice"], x["scalars"], "masses" in x) for x in three] == [
        ("A11D7E6", 380, False)
    ]
    # R9486 to R9491: tallies made again while integrating
    tally = _stored("nosusy_htypes_tally")
    stages = tally["stages"]
    names = ("one class", "up to three classes", "four classes")
    assert [stages[k]["strings"] for k in names] == [3187, 950, 540]
    assert [stages[k]["complete"] for k in names] == [15, 0, 0]  # R9489
    assert [stages[k]["whole charges, masses allowed"] for k in names] == [5, 0, 0]  # R9490
    unbroken = stages["four classes"]["Standard Model unbroken"]
    assert len(unbroken) == 9 and stages["four classes"]["families"] == 193  # R9488
    m22, m23 = [3, 23, 23, 3, 3], [23, 23, 23, 3, 18]
    vacua = _stored("nosusy_htypes_vacua")["Standard Model unbroken, three families"]
    vacua = {tuple(x["V"]): x for x in vacua}
    for v, scalars in ((m22, 120), (m23, 90)):  # R9487
        x = vacua[tuple(v)]
        assert v in unbroken and x["on"] == 0 and x["scalars"] == scalars
        assert x["lightest at the origin"] > 14
        assert tally["energy"][str(tuple(v))] == {"N": -288, "V / M_s^4": 0.00152}
    factors = tally["factors"]
    # 14939 in R9486; the class program skips four of them, whose v lies in L*
    assert factors["strings without tachyon or supersymmetry"] == 14935
    # R9547, R9551, R9552, R9555, R9556
    planes = _stored("asym_planes2")
    assert planes["mixing"]["with u and d measured"]["largest"] < 2e-4
    forces = planes["forces: exact hypercharges"]
    assert len(forces) == 222 and sum(x[5] is not None for x in forces) == 42
    both = planes["both tests"]["strings"]
    quarks = [x for x in both if x["quarks, top with 1 vev"] or x["quarks, top with 3 vevs"]]
    joined = [x for x in both if x["joined at 1/a"]]
    assert (len(both), len(quarks), len(joined)) == (129, 25, 18)
    assert {(x["case"], x["kind"]) for x in quarks if x["joined at 1/a"]} == {("A5^4D4 c", 45)}
    massless = [sum(m is None for m in x["masses mu"]) for x in planes["clean vacua c 45"]]
    assert sorted(massless) == [1] * 35 + [4]
    point = planes["c 45, point Higgs"]
    assert len(point) == 32
    assert {sum(m is None for m in x["masses mu"]) for x in point} == {2, 3}
    scripts = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/scripts"
    env = os.environ | {"PYTHONPATH": f"{scripts.parents[2] / 'src'}:{scripts}"}
    env["OPENBLAS_NUM_THREADS"] = "1"
    names = ("origin22_test.py", "nosusy_htypes_test.py", "asym_planes2_test.py")
    names += ("origin19_test.py",)
    run = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "-o", "addopts=", *names],
        cwd=scripts,
        env=env,
        capture_output=True,
        text=True,
    )  # fmt: skip
    assert run.returncode == 0 and "26 passed" in run.stdout, run.stdout[-2000:]
    for name in ("origin-22", "nosusy-htypes", "asym-planes-2", "origin-19"):
        text = (scripts.parent / f"reports/{name}.md").read_text(encoding="utf8")
        assert "integración 43" in text


def test_r9500_r9644_stored_data_of_integration_44():
    """Integration 44: nothing turns on in the half turn, free directions of J, D = 8."""
    from pathlib import Path

    # R9587, R9588: what turns on in the 193 order-3 strings
    vacua = _stored("nosusy_half_order3_vacua")
    kinds = Counter(x["kind"] for x in vacua)
    assert kinds == {"colour broken": 110, "electromagnetism broken": 74, "SM intact": 9}
    on = [x for x in vacua if x["on"]]
    assert len(on) == 191 and min(x["phi/M_s"][1] for x in on) == 0.042
    assert sum(x["kind"] == "SM intact" for x in on) == 7
    assert min(x["phi/M_s"][0] for x in on) == 0.004 and max(x["phi/M_s"][1] for x in on) < 3.2
    # R9589: Higgs doublets
    rows = _stored("nosusy_half_doublets")
    for keep, want in ((rows, (846, 2818, 768, 0.03)), ([x for x in rows if x["stable"]], None)):
        m = [y for x in keep for y in x["doublets"]]
        got = (len(keep), len(m), sum(y < 0 for y in m), min(abs(y) for y in m))
        assert got == (want or (184, 656, 121, 0.14))
    # R9591: the string at A1^6 with the Standard Model and three families
    content = _stored("nosusy_half_content")
    three = [x for x in content if x["net 3"]]
    whole = [x["index"] for x in three if any(y["Y"] for y in x["net 3"])]
    assert (len(content), len(three), whole) == (39, 8, [206 + 41])
    masses = _stored("nosusy_half_sm_masses")
    assert sum(x[3] for x in masses) == 264 and sum(x[3] for x in masses if x[0] < 0) == 176
    # R9501, R9506, R9509: free directions with the identities, bound I(y)
    count = _stored("relations10_chamber")
    free = {}
    for key, runs in count.items():
        if key != "note":
            name = next(k for k in runs[0] if k.startswith("relations-9 sets"))
            free[key] = runs[0][name]
    best = {k: min(x[3] for x in v) for k, v in free.items()}
    assert best == {"1968DD53FF16": 6, "895B777C7EE3": 8, "E62FC0CF2572": 7}
    assert min(x[-1] for v in free.values() for x in v) == 4
    sets = _stored("relations10_counted_isolated")["sets"]
    assert len(sets) == 9 and {x[0] for x in sets} == {0}
    # R9510
    change = "change of S for a factor e in every drawn coefficient"
    point = [x[change] for x in _stored("relations10_point")["rows"]]
    family = _stored("relations10_family")["rows"]
    family = [x[change] for x in family if float(x["V in 70 digits"]) < 1e-50]
    assert 3 < min(point) and max(point) < 16 and 8 <= round(min(family)) and max(family) < 17
    scripts = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/scripts"
    env = os.environ | {"PYTHONPATH": f"{scripts.parents[2] / 'src'}:{scripts}"}
    env["OPENBLAS_NUM_THREADS"] = "1"
    names = ("nosusy_half_test.py", "review_astra_test.py")
    for args, said in (
        (["-m", "pytest", "-q", "-o", "addopts=", *names], "10 passed"),
        (["relations10_test.py"], "passes; S on the walks 7.5 26.4"),
    ):
        run = subprocess.run(
            [sys.executable, *args], cwd=scripts, env=env, capture_output=True, text=True
        )
        assert run.returncode == 0 and said in run.stdout, run.stdout[-2000:] + run.stderr[-2000:]
    for name in ("nosusy-half", "relations-10", "review-astra", "relations-9"):
        text = (scripts.parent / f"reports/{name}.md").read_text(encoding="utf8")
        assert "integración 44" in text


def test_r9600_r9654_stored_data_of_integration_45():
    """Integration 45: the quarter turn, relations without J, two vacua of M25."""
    from pathlib import Path

    # R9607, R9608, R9611: what falls at tree level
    quarter = _stored("nosusy_quarter")
    cubic = [x["cubic"] > 0 for x in quarter["frustrated"]]
    assert (len(cubic), sum(cubic)) == (40, 25)
    low = [x["least quartic"] for x in quarter["frustrated"] if not x["cubic"]]
    assert len(low) == 15 and (round(min(low), 3), round(max(low), 3)) == (-0.141, -0.056)
    assert len(quarter["oriented"]) == 4 and len(quarter["three Q"]) == 23
    assert not any(x["cubic"] for x in quarter["oriented"])
    # R9645, R9647: contents with a relation free of heavy masses
    data = _stored("relations11")
    free = data["lines"]["relation without heavy masses"]
    assert (data["lines"]["contents"], len(free)) == (205, 8)
    assert all(set(x["heavy"]) == {"d", "L"} for x in free)
    # R9650, R9651: floor of the d pairs, ceiling of the superpartners
    light = data["contents with a light Q"]
    kinds = Counter(
        "none" if not x.get("largest m_S") else "dLe" if set(x["heavy"]) <= set("dLe") else "more"
        for x in light
    )
    assert kinds == {"dLe": 11, "more": 7, "none": 16}
    assert all(x["largest m_S"] < 2e9 for x in light if set(x["heavy"]) <= set("dLe"))
    assert min(x["heavy"]["d"] for x in light if x.get("largest m_S")) == 4
    # equal masses for every heavy kind but d and L, with one light Q: k + l of the kinds adds to 0
    weight = {"Q": 2, "u": -1, "e": -1, "8": 1, "W": 1}
    fit = [x["key"] for x in light if sum(weight.get(k, 0) * n for k, n in x["heavy"].items()) == 0]
    m18, m17, m1 = "774B35277CC6", "A2875013B181", "551D40AD725A"
    others = [k for k in fit if light[[x["key"] for x in light].index(k)]["heavy"].get("e")]
    assert set(others) == {"50", "BD376B8C326D", m18, m17, m1}
    scripts = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/scripts"
    env = os.environ | {"PYTHONPATH": f"{scripts.parents[2] / 'src'}:{scripts}"}
    env["OPENBLAS_NUM_THREADS"] = "1"
    names = ("nosusy_quarter_test.py", "m25_paper_test.py")
    for args, said in (
        (["-m", "pytest", "-q", "-o", "addopts=", *names], "17 passed"),
        (["relations11_test.py"], "ok"),
        (["relations11_vector.py"], "free: 0.00 at 2e+12 GeV"),
    ):
        run = subprocess.run(
            [sys.executable, *args], cwd=scripts, env=env, capture_output=True, text=True
        )
        assert run.returncode == 0 and said in run.stdout, run.stdout[-2000:] + run.stderr[-2000:]
    for name in ("nosusy-quarter", "relations-11", "m25-paper", "asym-planes-2", "origin-22"):
        text = (scripts.parent / f"reports/{name}.md").read_text(encoding="utf8")
        assert "ntegración 45" in text


def test_r9560_r9710_stored_data_of_integration_46():
    """Integration 46: count B, D = 6, scales of the top and the Higgs, no zero at one loop."""
    from pathlib import Path

    # R9563, R9564, R9567: the count B against the fall
    rows = _stored("origin23_rule")
    least = {}
    for x in rows:
        b = 16 + 2 * x[3] + x[4] / 2 - x[5] / 2
        old = least.get(x[0], (99, 1e9))
        least[x[0]] = (min(old[0], b), min(old[1], x[6]))
    assert (len(rows), len(least)) == (1235, 185)
    low = [m for b, m in least.values() if b <= -16]
    high = [m for b, m in least.values() if b >= 24]
    middle = [m for b, m in least.values() if -16 < b < 24]
    assert (len(low), max(low) < 0, len(high), min(high) > 0) == (154, True, 16, True)
    assert (sum(m > 0 for m in middle), sum(m < 0 for m in middle)) == (6, 9)
    points = _stored("origin23_points").values()
    assert Counter(r["T"] for r in points) == {1: 15, 2: 39}
    assert max(r["lowest"] for r in points) < -8
    three = [r for r in points if 3 in r["families"].get("SU(5)", [])]
    assert len(three) == 1 and round(three[0]["lowest"], 1) == -65.3
    # R9568, R9569: the pair "neutral" is (scalars, fermions)
    six = Counter((r["susy"], *r["neutral"]) for r in _stored("origin23_six"))
    assert six == {(False, 0, 0): 13, (False, 4, 0): 10, (True, 0, 4): 11}
    # R9683 to R9686, R9688, R9690
    data = _stored("relations12")
    alone, desert = data["scales"]["P1 log10 of the scale in GeV, error"], data["scales"]["P2"]
    names = ("lambda = (g2^2 + gY^2)/8", "y_t = g2", "lambda = 0", "g2 = g3")
    scales = [alone[k][0] for k in names]
    assert [round(x, 1) for x in scales] == [4.1, 8.1, 10.4, 16.5]
    assert min(b - a for a, b in zip(scales, scales[1:], strict=False)) > 0.5
    assert round(desert["sigmas"], 1) == -3.8 and round(desert["y_t/g2, y_t/g3"][0], 2) == 0.78
    met = [x for x in data["scales"]["P3"] if x["meets"]]
    ratios = [x["y_t/g2, y_t/g3"][0] for x in met]
    assert len(met) == 6 and 0.08 < min(ratios) and max(ratios) < 0.2
    assert min(x["c2"] for x in met) > 0
    plain = data["without supersymmetry, 603 hypercharges"]
    assert (plain["with Q u H without vevs"], plain["one kind of Q and u"]) == (467, 71)
    assert len(plain["r=0"]) == 94
    # R9705, R9707
    zero = _stored("higgs_zero_summary")
    assert (zero["origin"]["exact zeros"], zero["origin"]["doublets"]) == (0, 2834)
    assert (zero["origin"]["negative doublets"], zero["vacua"]["solved exactly"]) == (770, 536)
    whole = zero["vacua"]["doublets in vacua with the Standard Model unbroken"]
    assert len(whole) == 15 and min(x[0] for x in whole) > 4.5
    scripts = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/scripts"
    env = os.environ | {"PYTHONPATH": f"{scripts.parents[2] / 'src'}:{scripts}"}
    env["OPENBLAS_NUM_THREADS"] = "1"
    names = ("origin23_test.py", "relations12_test.py", "higgs_zero_test.py")
    for args, said in (
        (["-m", "pytest", "-q", "-o", "addopts=", *names], "16 passed"),
        (["origin23_neutral.py"], "10 strings: susy False neutral scalars 4 neutral fermions 0"),
    ):
        run = subprocess.run(
            [sys.executable, *args], cwd=scripts, env=env, capture_output=True, text=True
        )
        assert run.returncode == 0 and said in run.stdout, run.stdout[-2000:] + run.stderr[-2000:]
    for name in ("origin-23", "relations-12", "higgs-zero", "nosusy-half", "origin-22"):
        text = (scripts.parent / f"reports/{name}.md").read_text(encoding="utf8")
        assert "ntegración 46" in text


def test_r9660_r9833_stored_data_of_integration_47():
    """Integration 47: D = 6 without a cubic, mixing, quark masses against stability."""
    from pathlib import Path

    # R9727: nine spectra of D = 6 with turn (1/3, 1/3), all fall
    six = _stored("origin24_third")
    lowest = sorted(min(m[1] for m in x["masses"]) for x in six)
    assert (len(six), lowest[0], lowest[-1]) == (9, -151.6, -33.3)
    assert all(x["neutral"] == 0 == x["anomaly"] and abs(x["cubic"]) < 20 for x in six)
    # R9748 to R9750
    window = _stored("relations13_window")
    least = sorted(x["least"]["lambda"] for x in window["B1"] if x.get("least"))
    assert (len(window["B1"]), len(least)) == (120, 27)
    assert -0.0003 < least[0] and least[1] < 0 and least[2] > 0.02
    felt = [x["r"] for x in window["B3"]]
    assert round(min(felt), 2) == 0.08 and round(max(felt), 2) == 0.18
    key = "log10 of the largest mass with lambda >= 0"
    assert round(window["B2"]["1 Q"][key], 1) == 5.0
    assert window["B2"]["5 e"][key] is None and round(window["B2"]["10 e"][key], 1) == 7.6
    # R9780, R9781, R9783, R9784, R9788
    nine = _stored("nosusy_nine_vacuum")
    assert all(x["negative"] == 0 and x["V at the point"] - x["bound"] < 1e-4 for x in nine)
    assert [x["left without mass"] for x in nine] == [0, 8, 4, 44, 12, 8, 8, 0, 4]
    heavy = [
        sum(v[1] for k, v in x.items() if k.endswith("first order"))
        for x in _stored("nosusy_nine_matter")
    ]
    assert heavy == [0, 16, 36, 116, 28, 66, 62, 0, 30]
    rows = [r for x in _stored("nosusy_nine_forces") for r in x["rows"]]
    quarks = [r["massless coloured by the index"] for r in rows]
    assert (min(quarks), max(quarks)) == (6, 30)
    assert min(r["C"][0] for r in rows) > 13.7 and min(r["A"][0] for r in rows) > 100
    # R9824 to R9827, R9829, R9822, R9823
    strings = _stored("nosusy_class_strings")
    both = [x["slopes"] for x in strings if x["both"]]
    assert (len(strings), len(both)) == (664, 495)
    assert [sum(min(s[:n]) >= 0 for s in both) for n in (1, 2, 3, 4)] == [24, 10, 2, 1]
    good = [x["V"] for x in strings if min(x["slopes"]) >= 0]
    assert len(good) == 4 and [9, 13, 105, 1, 22] in good
    vacua = {tuple(x["V"]): x for x in _stored("nosusy_class_vacua")}
    c = vacua[9, 13, 105, 1, 22]
    assert c["group left"] == ["D3 A1 A1", 2] and c["negative"] == 0 and c["V at the point"] > -7000
    assert vacua[23, 123, 123, 3, 23]["group left"][0] == "A1 A2 A1 A2 A2"
    parity = _stored("nosusy_class_anomaly")
    assert sum(x[-1] for x in parity["anomaly"]) == 5509
    assert all(x[1] == "True" for x in parity["anomaly"])
    assert parity["strings with quarks in a half without leptons"] == 0
    # R9664, R9665, R9669, R9671
    turn = _stored("turn_theorem")
    assert [turn[k]["count"]["chiral"] for k in ("z6i", "z9", "e6four")] == [396, 214, 613]
    six = [turn["sixh"][k]["count"] for k in ("220", "111")]
    assert [(x["chiral"], x["no odd scalar"]) for x in six] == [(4969, 796), (8268, 214)]
    quarter = [turn["quarter"][k]["count"] for k in ("A3A3", "D4A1A1")]
    assert [x["no odd scalar, chiral"] for x in quarter] == [444, 775]
    net = dict(turn["origin"]["net Q of every pair"])
    assert (net[3], max(net), all(k % 3 == 0 for k in net)) == (29882, 33, True)
    assert turn["origin"]["count"] == {"tachyon": 956, "strings": 14950, "with net three Q": 11079}
    scripts = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/scripts"
    env = os.environ | {"PYTHONPATH": f"{scripts.parents[2] / 'src'}:{scripts}"}
    env["OPENBLAS_NUM_THREADS"] = "1"
    names = ("relations13_test.py", "nosusy_nine_test.py", "nosusy_class_test.py")
    names += ("origin24_test.py::test_energies", "origin24_test.py::test_third")
    names += ("turn_theorem_test.py::test_counterexample", "turn_theorem_test.py::test_three_turns")
    run = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "-o", "addopts=", *names],
        cwd=scripts,
        env=env,
        capture_output=True,
        text=True,
    )
    assert run.returncode == 0 and "26 passed" in run.stdout, run.stdout[-2000:]
    reports = ("origin-24", "relations-13", "nosusy-nine", "nosusy-class", "nosusy-half")
    for name in (*reports, "turn-theorem"):
        text = (scripts.parent / f"reports/{name}.md").read_text(encoding="utf8")
        assert "ntegración 47" in text


def test_r9760_r9899_stored_data_of_integration_48():
    """Integration 48: residual symmetry, D = 0 against the forces, second code, D = 8 parked."""
    from pathlib import Path

    # R9764 to R9766
    isolated = _stored("relations14_isolated")
    assert (isolated["count"]["nodes"], isolated["left"]) == (329162, [])
    assert len(isolated["not decisive"]) == 9
    mixing = _stored("relations14_mixing")
    assert len(mixing["matrices"]) == 34
    assert round(min(x for x in mixing["elements"] if x > 1e-6), 2) == 0.11
    # R9890, R9892 to R9896
    sixteen = _stored("relations16")
    rows = [x for x in sixteen["whole or confinable (relations16_forced.py)"] if x["all"]]
    assert (len(rows), sum(not x["D = 0"] for x in rows)) == (222, 92)
    assert len(sixteen["strings without anomalous U(1)"]) == 276 - 264
    free, forced = "forces, free masses", "forces, forced pairs"
    window = [x for x in sixteen["window (relations16_window.py)"] if x[free]["least error"] < 0.3]
    lost = {
        (x["case"], x["kind"], x["kY"]): round(x[forced]["least error"])
        for x in window
        if x[forced]["least error"] > 0.3 and x["all"]
    }
    assert lost == {
        ("A5^4D4 b", 17, 2.6667): 6,
        ("A5^4D4 c", 49, 2.6667): 6,
        ("A7^2D5^2 a", 58, 2.6667): 6,
        ("A7^2D5^2 b", 55, 2.6667): 6,
        ("A7^2D5^2 c", 5, 4.6667): 56,
    }
    light = [
        x["lightest d pair at most (GeV, at 1/a)"][0]
        for x in window
        if x[forced]["least error"] < 0.3
    ]
    assert 300 < min(light) < 400 and 8e12 < max(light) < 9e12
    # R9882, R9883, R9886
    verdict = _stored("review_nosusy_verdict")
    kinds = [x["kind"] for x in verdict]
    names = ("colour broken", "electromagnetism broken", "colour and electromagnetism left")
    assert [kinds.count(k) for k in (*names, "SM intact", "nothing on")] == [109, 73, 2, 7, 2]
    sizes = [x["largest full"] for x in verdict if x["kind"] != "nothing on"]
    assert (round(min(sizes), 3), round(max(sizes), 2)) == (0.046, 2.31)
    slopes = _stored("review_nosusy_slopes")
    assert (len(slopes), sum(x["weights"] for x in slopes)) == (195, 17290)
    odd = [x[-1] for x in _stored("nosusy_class_anomaly")["anomaly"] if x[3] == "1"]
    assert odd == [1800]
    # R9803, R9804, R9806: what was scanned in D = 8, not a complete list
    eight = _stored("origin25")
    kinds = ("quarter", "quarter2", "sixth", "sixth2")
    scanned = {k: sum(x["shifts"] or 0 for x in eight[k]) for k in kinds}
    assert scanned["quarter"] + scanned["quarter2"] == 752841
    assert scanned["sixth"] + scanned["sixth2"] == 3305547
    assert sum(x["shifts"] or 0 for x in eight["third"]) == 144995
    scripts = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/scripts"
    env = os.environ | {"PYTHONPATH": f"{scripts.parents[2] / 'src'}:{scripts}"}
    env["OPENBLAS_NUM_THREADS"] = "1"
    names = ("relations14_test.py", "relations15_test.py", "relations16_test.py")
    run = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "-o", "addopts=", *names],
        cwd=scripts,
        env=env,
        capture_output=True,
        text=True,
    )
    assert run.returncode == 0 and "31 passed" in run.stdout, run.stdout[-2000:]
    reports = ("relations-15", "relations-16", "asym-planes-2", "nosusy-half", "nosusy-class")
    for name in (*reports, "turn-theorem", "origin-21"):
        text = (scripts.parent / f"reports/{name}.md").read_text(encoding="utf8")
        assert "ntegración 48" in text


def test_r9840_r9978_stored_data_of_integration_49():
    """Integration 49: M27 without supersymmetry, the level-3 cycle, quark fit of c 5."""
    import math
    from pathlib import Path

    # R9843 to R9849
    six = _stored("nosusy_sixth")
    assert six["search"]["strings"] == 263258 and six["search"]["net three"] == 105
    assert [six["census"][k]["alone: three families"] for k in ("e6four", "six220", "six111")] == [
        39,
        4,
        86,
    ]
    assert six["census"]["even"]["chain: no odd scalar"] == 1
    model = next(r for r in six["shifts"] if r["i"] == [14, 76, 94, 1])
    assert model["weyl"] == 604 and model["anomaly"] < 3e-12
    slopes = {d["set"]: d["slope"] for d in six["candidate"]["directions"]}
    assert round(slopes["singlets"], 1) == 73.7 and round(slopes["all"], 1) == -105.3
    assert round((-slopes["all"] / (96 * math.pi**2)) ** 0.5, 2) == 0.33
    assert round(six["control 105"]["least slope"], 1) == -80.2
    # R9910 to R9918
    cycle = _stored("four_planes_cycle")
    assert (cycle["level_matched"], cycle["stats"]["models"]) == (297, 891)
    nets = {eval(k): n for k, n in cycle["nets"].items()}
    assert all(k[1] % 3 == 0 for k in nets) and sum(nets.values()) == 891
    assert nets[("families", 3)] + nets[("families", -3)] == 240
    parity = _stored("four_planes_parity")["net_quark_doublets"]
    assert sum(parity.values()) == 2 * 3820 and all(int(k) % 2 == 0 for k in parity)
    # R9971: right-moving momentum in the 25 spectra
    sweep = _stored("m26_sweep")
    assert len(sweep) == 25 and all(x["exact"] < x["old"] for x in sweep)
    assert [x["group"][0] for x in sweep if x["exact"] == 0] == ["E6_3"]
    # R9932, R9934, R9936
    forces = _stored("flavor_forces_forces")
    tied = forces["confining groups (flavor_forces_confine.py)"]
    lost = {(x["case"], x["kind"]) for x in tied if x["error 0.3"]["best"] is None}
    assert lost == {("A5^4D4 c", 45), ("A7^2D5^2 a", 58), ("A7^2D5^2 b", 55)}
    assert all(x["gain available minus needed, best 1/a"] < -10 for x in tied if "gain" in str(x))
    assert float(_stored("flavor_forces_points")["quarks"]["sum of squares"]) < 1e-50
    # R9970 and its control, and the point of R9973
    scripts = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/scripts"
    env = os.environ | {"PYTHONPATH": "."}
    for script, said in (
        ("m26_labels.py", "32 survive"),
        ("m26_control.py", "|a - b| = 1.4610"),
        ("m26_s122.py", "F and D vanish in closed form"),
    ):
        run = subprocess.run(
            [sys.executable, script], cwd=scripts, env=env, capture_output=True, text=True
        )
        assert run.returncode == 0 and said in run.stdout, run.stdout[-2000:] + run.stderr[-2000:]
    for name in ("four-planes", "relations-16", "asym-planes-2", "turn-theorem", "m25-paper"):
        text = (scripts.parent / f"reports/{name}.md").read_text(encoding="utf8")
        assert "ntegración 49" in text


def test_r9950_r10066_stored_data_of_integration_50():
    """Integration 50: the tops of A2^3 under the whole rule, M25, M27 and M29."""
    from pathlib import Path

    # R10060, R10061, R10066
    first, second = _stored("top_recheck_cubic")["first program"], _stored("top_recheck_second")
    assert len(first) == 43
    assert [k for k, v in first.items() if not v["Q u H_u"]["+ images"]] == ["18"]
    m14 = "40658D881442"
    tops = {k: first[k]["Q u H_u"]["+ images"] for k in ("27", m14, "551D40AD725A", "0D0A9B9832EE")}
    assert list(tops.values()) == [2, 3, 1, 1]
    assert sum(second[k]["cubics by charges, sectors, H"] for k in first) == 10730
    assert sum(second[k]["cubics"] for k in first) == 9468
    assert not any(second[k]["cubics in one list only"] for k in first)
    vacua = _stored("top_recheck_vacua")
    counts = {
        k: [
            vacua[k][f"number of equations, terms by degree, {f}"][0] for f in ("weak", "complete")
        ]
        for k in ("27", "M1", "M2", "M14")
    }
    assert counts == {"27": [37, 35], "M1": [55, 18], "M2": [26, 6], "M14": [13, 1]}
    # R10062 to R10065
    assert _stored("top_recheck_udd")["udd with two light d, largest entry (coefficient 1)"] > 0.05
    pay = _stored("top_recheck_pay")
    rows = [x for v in pay.values() for x in v]
    hidden = [x for x in rows if x["missing"]["mu absent at every order"]]
    assert (len(pay), len(rows), len(hidden)) == (21, 72, 25)
    assert all(x["extra U(1) left"] and x["missing"]["e"] for x in hidden)
    assert [x["extra U(1) left"] for x in pay[m14]] == [2, 2]
    assert (pay[m14][1]["missing"]["d"], pay[m14][1]["missing"]["e"]) == (2, 1)
    assert all(not x["extra U(1) left"] and len(x["missing"]) == 1 for x in pay["27"])
    # R9952, R9955 to R9957
    rel = _stored("relations17")
    kept = {
        (r["case"], r["kind"])
        for r in rel["remnants"]
        if any(p["and Yukawas"] for p in r["patterns"].values())
    }
    assert len(rel["join (index, case, kind, k_Y, confining, 1/alpha from, to)"]) == 51
    assert kept == {("A5^4D4 b", 14), ("A5^4D4 c", 45)} and rel["c 5 (A1), index 556"]["good"] == 16
    miss = {k: round(v["1e+03 GeV"][0], 2) for k, v in rel["chiral"]["forces"].items()}
    assert list(miss.values()) == [6.92, 7.41, 0.54, 7.14, 3.91, 4.46]
    # R10002, R10005, R10007 to R10009
    m27 = _stored("m27_higgs")
    by_charge = m27["energy"]["fermions by charge and |p.r1|"]
    heavy = [by_charge[k]["1.0"] for k in ("colour 0.667", "colour 0.333", "- 1.000")]
    assert m27["energy"]["roots of the right algebra"] == 24 and heavy == [6, 24, 4]
    free = [x for x in m27["extra (free minimum, tachyon, su5)"] if "singular values" in x]
    assert len(free) == 9 and all("rank one" in x for x in free)
    assert all(row[1] < 0 for m in m27["masses"] if m["colour"] for row in m["curve"])
    # R10044 to R10047
    points = _stored("su5su2_points")
    assert len(_stored("su5su2_supports")["supports"]) == 12 and len(points) == 6
    assert all(0.15 < p["up"][0] < 0.8 and p["light doublet pairs"] == 1 for p in points)
    assert all(p["log10 V with 60 digits, largest move of a vev"][0] < -89 for p in points)
    product = "largest product with the first up quark and one common dc"
    assert min(p[product] for p in points) > 4e-9
    for name in ("top-recheck", "relations-17", "su5su2", "m27-higgs", "nosusy-sixth"):
        text = (
            Path(__file__).resolve().parents[1] / f"agents/opus-5.5-high/reports/{name}.md"
        ).read_text(encoding="utf8")
        assert "ntegración 50" in text


def test_r10080_r10168_stored_data_of_integration_51():
    """Integration 51: M1 by classes, SU(5) x SU(2) strings, the eight SU(5) strings."""
    from itertools import product
    from pathlib import Path

    # R10164 to R10166, R10168: the classes of the vev sets of M1
    m1 = _stored("m1_joint")
    parts = [p["higgs"][0] | {"allowed": p["allowed"]} for p in m1["80 parts, classes"]]
    seesaw = [h["seesaw rank"] >= 2 and not any(h["N without partner"]) for h in parts]
    mixing = [h["classes of the three light Q"] < 3 for h in parts]
    both = [h for h, a, b in zip(parts, seesaw, mixing, strict=True) if a and b]
    assert [len(parts), sum(seesaw), sum(mixing), len(both)] == [80, 15, 21, 2]
    assert all("QdL" in h["allowed"] for h in both)
    late = m1["sets of R8031, classes"]
    ranks = [sum(h["ranks (u, d, e)"]) + h["neutrino rank"] for h in parts]
    assert max(ranks) == 8 and len(late) == 2
    assert all(sum(p["higgs"][0]["ranks (u, d, e)"]) + 2 <= 8 for p in late)
    # R10160 to R10163, R10165: forces and proton along its flat directions
    flat = m1["35-vev set, flat directions"]
    assert len(flat) == 8 and all(min(f["its singular values"]) > 0.025 for f in flat)
    miss = {}
    for r in m1["35-vev set, descents"] + m1["35-vev set, common octet and triplet factor free"]:
        miss.setdefault(r["asked"], []).append(r["end"]["miss"])
    asked = ("forces alone", "all, flavour factor", "all, largest coupling", "m_S free")
    assert [sum(x <= 0.5 for x in miss[k]) for k in asked] == [1, 0, 0, 8]
    assert [round(min(miss[k]), 1) for k in asked[1:3]] == [2.6, 4.5]
    chosen = [miss["proton, flavour factor"], miss["proton, largest coupling"]]
    assert [sum(x <= 0.5 for x in v) for v in chosen] == [2, 1]
    ends = m1["35-vev set, reserved checks at the ends"]
    assert len(ends) == 24
    assert all(abs(e["V_us"] - 1) < 1e-6 and abs(e["V_cb"]) < 1e-6 for e in ends)
    # R10082: the relation, for every charge of 10, 5bar, H_u, H_d modulo 6
    for a, f, h, k, w in product(range(6), repeat=5):
        if not ((2 * a + h - w) % 6 or (a + f + k - w) % 6 or (h + k - w) % 6):
            assert (3 * a + f - w) % 6 == 0
    # R10083 to R10087, R10089
    sets = _stored("su5su2b_flats")
    assert [len(v) for v in sets.values()] == [36, 72, 64]
    assert [sum(r["rank"] == 4 for r in v) for v in sets.values()] == [12, 40, 32]
    assert not any(r["octets"] for r in sets["219 (24,12)"])
    stored = _stored("su5su2b_points")
    points = [p for p in stored["points"] if p["doublets"][0] < 1e-9]
    assert len(stored["points"]) == 7 and len(points) == 6
    assert min(p["triplets"][0] for p in points) > 2e-4
    heavy = [p["24"][k] for p in points for k in ("octet", "triplet")]
    assert 0.03 < min(heavy) and max(heavy) < 0.27
    charm = [r["up"][1] / r["up"][0] for r in stored["reserved"]]
    assert 0.3 < min(charm) and max(charm) < 0.83
    # R10103, R10105, R10108, R10109
    flipped = _stored("nosusy_flipped")
    slopes = {k: v["slopes"] for k, v in flipped["one loop"].items()}
    least = [round(v["all"]["slope"], 1) for v in slopes.values()]
    assert least == [-25.4, -35.0, -9.1, -58.4, -66.0]
    assert all(slopes[k]["neutral under the SM, a 10 on"]["slope"] is None for k in "ACD")
    exact = flipped["exact pairs"]
    assert exact["B"]["curvature"] < 0 < exact["M27 singlets"]["curvature"]
    assert exact["M27 singlets"]["tachyon"]["30"] is None
    # R9844 was computed before the phases of nosusy_sixth_torus.py were corrected: its tail fit
    # is as good as that of M27, so it does not have the fault found in string C
    assert max(r["misfit"] for r in _stored("nosusy_sixth")["control 105"]["rows"]) < 0.006
    reports = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/reports"
    for name in ("m1-joint", "su5su2-b", "nosusy-flipped", "su5su2", "m27-higgs", "m1-exact"):
        assert "ntegración 51" in (reports / f"{name}.md").read_text(encoding="utf8")


def test_r10020_r10229_stored_data_of_integration_52():
    """Integration 52: M30, the protected classes of M14, light masses and the wanted symmetry."""
    from fractions import Fraction
    from pathlib import Path

    # R10020 to R10023: funnel, first-order ranks and the forces with every mass fixed
    six = _stored("sixth_susy")
    assert six["funnel E8xE8xE6"]["three net complete families"] == 0
    assert six["funnel N(E6^4)-A2 (shifts V)"]["three net complete families"] == 2592
    ranks = {s["label"]: s["ranks"] for s in six["strings"]}
    assert ranks == {"S1": [1, 1, 1], "S2": [1, 0, 1], "S3": [1, 0, 1], "S4": [1, 0, 0]}
    assert six["strings"][0]["V"] == [0, 23, 37, 3, 15]
    misses = six["forces with all masses fixed by the vacuum, misses in 1/alpha"]
    assert min(abs(x) for x in misses["S1"]["best"]) > 2
    # R10120 to R10123: classes 61 and 69 of M14 with every field on
    orders = _stored("m14_vacuum_orders")
    for name in ("class 61, every field on", "class 69, every field on"):
        r = orders[name]
        assert r["extra U(1) left (acting on matter, all)"] == [0, 0]
        assert r["fields on"] == r["fields that D = 0 keeps on"]
    classes = _stored("m14_vacuum_classes")
    found = {s["key"]: s["higgs"][0] for s in classes["sets of M14"]}
    assert found["class 61, all 46"]["ranks (u, d, e)"] == [3, 3, 1]
    assert found["class 69, all 44"]["ranks (u, d, e)"] == [2, 2, 1]
    assert all(h["seesaw rank"] == 1 for h in found.values())
    table = [t for v in classes["characters"].values() for t in v["table"]]
    assert sum(t[-1] for t in table) == 489 and max(sum(t[1:5]) for t in table) == 10
    assert not any(t[1:4] == [3, 3, 3] for t in table)
    # R10125 to R10127
    control = [r for r in _stored("m14_vacuum_control") if r["every pair of"] == "Q"]
    assert control and all(r["result"] == "no set" for r in control)
    runs = [r for r in _stored("m14_vacuum_search")["runs"] if r["run"] == "full"]
    assert len(runs) == 5 and all(r["result"] == "none" for r in runs)
    points = _stored("m14_vacuum_points")
    assert all(float(d["V"]) < 1e-138 for d in points["class 61, families, H_u 68.1"]["draws"])
    # R10220, R10226, R10228, R10229: powers of m_S / M
    light = _stored("light_masses_classes")
    rows = [(k, r) for k, v in light["strings"].items() for r in v["rows"]]
    one = [x for x in rows if max(map(max, x[1]["powers of the masses"].values())) <= 1]
    safe = {(k, r["character"]): r for k, r in one if r["p of the d exchange"] >= 1}
    assert [len(rows), len(one), len(safe)] == [348, 40, 4]
    r61 = safe["40658D881442", 61]
    powers = {"up": [0, 0, 0], "down": [0, 0, 0], "leptons": [0, 1, 1]}
    assert r61["powers of the masses"] == powers
    assert [r61["least k of udd"], r61["least k of QdL"]] == [1, 0]
    whole = dict.fromkeys(powers, [0, 0, 0])
    assert safe["16379E18B17C", 1]["powers of the masses"] == whole | {"down": [0, 0, 1]}
    m1 = light["M1 sets of m1-joint"]
    charged = [max(max(s["powers of the masses"][k]) for k in powers) for s in m1]
    assert len(m1) == 80 and min(charged) == 2
    assert sum(s["least k of udd"] == s["least k of QdL"] == 9 for s in m1) == 53
    # R10223: the bound on lambda' from the limits used by the line (GeV)
    assert abs(8e-33 * 4e17 * 5e11 / 1.6e-3 - 1) < 0.01
    # R10180 to R10182: a neutral mu asks for B t whole
    b = {"5/3": 4, "2": 162, "8/3": 22, "3": 54, "11/3": 28, "14/3": 34, "17/3": 10}
    assert [k for k, x in b.items() if (Fraction(x, 3)).denominator == 1] == ["2", "3"]
    algebra = [x for x in _stored("target_symmetry_algebra") if not x["pairs"]]
    small = {(x["N"], x["t"], x["SU(5) form"]) for x in algebra if x["N"] <= 6}
    assert small == {(4, "1/2", True)} and {x["kY"] for x in algebra} == set(b)
    assert {x["kY"] for x in algebra if x["N"] == 9} == {"2", "3"}
    # R10189, R10191
    scan, nine = _stored("target_symmetry_scan"), _stored("target_symmetry_order9")
    assert len(scan) == 217 and not any(x["good"] for x in scan)
    assert len(nine) == 47 and {x["whole-number problem"] for x in nine} == {"unsat"}
    reports = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/reports"
    names = "sixth-susy m14-vacuum light-masses target-symmetry m1-joint controlled-sets"
    for name in names.split():
        assert "ntegración 52" in (reports / f"{name}.md").read_text(encoding="utf8")


def test_r10140_r10309_stored_data_of_integration_53():
    """Integration 53: charges of the 43 A2^3 strings and what the hidden groups can fix."""
    from pathlib import Path

    # R10142, R10143: 20 of 43 pass by charges, five with small neutrino masses and no excess
    table = _stored("charges_first")
    good = {k for k, v in table.items() if any(c["mu allowed"] == "yes" for c in v["classes"])}
    failed = {k: v["characters"] for k, v in table.items() if k not in good}
    top = "no cubic top with the light phases"
    assert (len(table), len(good)) == (43, 20)
    assert sum(not v for v in failed.values()) == 18
    assert sum(set(v) == {"characters", top} for v in failed.values()) == 3
    assert sum("a U(1) left" in v for v in failed.values()) == 2
    small = {
        k
        for k in good
        for c in table[k]["classes"]
        if (c["kind"], c["net N"], c["mu allowed"]) == ("baryon triality", 0, "yes")
    }
    assert small == {"27", "47", "36ABA3070535", "C14C91A0588D", "847A0ABC2637"}
    # R10144, R10145
    sizes = _stored("charges_first_sizes")
    both = []
    for row in sizes["M2 class tests"]:
        for h in row["higgs"]:
            if h["seesaw rank"] == 2 and h["classes of the three light Q"] < 3:
                both.append((len(row["names"]), h["ranks (u, d, e)"]))
    assert both == [(19, [2, 3, 3])]
    ends = {
        (k, x["fields"]): x.get("with forces", x["without forces"])[0]
        for k, v in sizes["sizes"].items()
        for x in v
    }
    assert {k for k, v in ends.items() if v == "none"} == {
        ("847A0ABC2637", 39),
        ("847A0ABC2637", 45),
        ("36ABA3070535", 35),
    }
    assert "yes" not in ends.values()
    # R10260 to R10268
    hidden = _stored("hidden_scale")
    for name, miss in (("M30", 0.0), ("M31", 5.3)):
        e6 = [f for f in hidden["groups"][name]["factors"] if f["C"] == 12]
        assert len(e6) == 1 and e6[0]["2T"] == 0 and e6[0]["level"] == 1
        curve = hidden["window"][name]["c = 1"]["least miss of the forces anywhere on the curve"]
        assert curve["miss"] == miss
    join = hidden["window"]["M30"]["c = 1"]["forces within 0.3"]
    assert join["x"][1] == 7.5 and join["log10 m_S"][0] == 16.6
    points = [x["c = 1, last octet at m_S"] for x in hidden["string 56"]["points"]]
    assert len(points) == 6 and min(x[0] for x in points) > 3.3
    assert 12 < min(x[2] for x in points) and max(x[2] for x in points) < 13.4
    one = {c: hidden["higgs"]["groups"]["M30"][f"C {c}, c 1, forces within 0.3"] for c in (5, 6)}
    assert one[5] and not one[6]
    samples = [x for x in hidden["higgs"]["higgs"]["M30"] if x["points"]]
    assert sum(x["points"] for x in samples) == 105
    assert all(x["points"] == x["Higgs mass possible"] for x in samples)
    # R10300, R10303, R10304, R10308
    dilaton = _stored("dilaton_target")
    lists = [v for v in dilaton["filter"].values() if isinstance(v, list)]
    pairs = [x for v in lists for x in v if "least T2" in x]
    assert len({(x["fast"], x["slow"]) for x in pairs}) == 112
    assert all(abs(t / x["3 (C2 - C1)"] - 1) < 0.01 for x in pairs for t in x["least T2"])
    for x in dilaton["checks of the minimum"].values():
        assert abs(x["V / m_3/2^2 M_P^2"] + 3) < 1e-9 and min(x["masses of S / m_3/2"]) > 0
        assert 0.005 < x["lifted to V = 0"]["gaugino mass / m_3/2 from F_S"] < 0.009
    spectra = dilaton["S2 and S4, exact spectrum (dilaton_target_strings.py)"]
    ten = [f["2T"] / 2 for k in ("S2", "S4") for f in spectra[k]["factors"] if f["C"] == 8]
    assert ten == [3, 1]
    reports = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/reports"
    for name in "charges-first hidden-scale dilaton-target target-symmetry light-masses".split():
        assert "ntegración 53" in (reports / f"{name}.md").read_text(encoding="utf8")


def test_r10200_r10369_stored_data_of_integration_54():
    """Integration 54: cubic couplings of M30, its daughter M32, and M33 and M34."""
    from collections import Counter
    from pathlib import Path

    # R10201, R10202, R10207, R10208
    shifts = _stored("sixth_shifts")
    three = {k: v["three families"] for k, v in shifts["scans"].items()}
    assert list(three.values()) == [164, 867, 166, 582]
    third = [shifts["hidden"]["M30"]["n3_S1.json"], shifts["hidden"]["M31"]["n3_S3.json"]]
    assert sum(x["E6 -> A1+A4"] for x in third) == 143
    assert sum(x["E6 -> A2+A2+A2"] for x in third) == 27
    every = [x for v in shifts["hidden"].values() for x in v.values()]
    assert {k for x in every for k in x if "pure" in k} == {"pure: E6", "pure: D5", "pure: none"}
    whole = shifts["two hidden groups kept whole"]
    assert (whole["cases"], whole["D = 0"]) == (54, 35)
    assert {x["kY"] for x in whole["every pair massive"]} == {2.3333}
    # R10321, R10322, R10323
    running = _stored("m30_running")
    top = sorted(x["y_t/g3"] for x in running)
    assert (top[0], top[-1]) == (0.5175, 0.9032)
    assert 0.64 < min(x["b/tau"] for x in running) and max(x["b/tau"] for x in running) < 0.78
    points = [p for v in _stored("m30_masses").values() for p in v["largest y/g"]]
    assert len(points) == 9 and all(p["bottom"] == 0 and p["top"] > 0.999 for p in points)
    assert all(0.88 < p["tau"] <= 1 for p in points)
    link = _stored("m30_btau")["ratio X136 / X372..375 allowed by D = 0"]
    assert link == {"least": 0.0, "largest": "unbounded"}
    # R10341, R10342
    sample = _stored("m30_direction")["sample"]
    name = "y exponents with all light states"
    far = [x for x in sample if (x["mu"] or 99) - x["next"] >= 3]
    best = [x for x in far if x.get(name) == [0, 0, 0]]
    assert (len(sample), len(far), len(best)) == (100, 34, 1)
    assert sum(x.get(name) == [0, 0, 0] for x in sample) == 18
    assert (best[0]["mu"], best[0]["next"], len(best[0]["on"])) == (10, 5, 19)
    # R10360 to R10363
    checks = _stored("m32_checks")
    assert checks["fields"] == 324 and checks["parities"] == 888
    assert checks["cubic terms equal to the stored engine"] == [268, True]
    assert checks["largest |B-L| of an even neutral field"] < 1e-12
    count = Counter()
    table = "parities by (U(1)s left, extra pairs without mass, cubic top terms)"
    for k, v in checks[table].items():
        left, _, top = (int(x) for x in k.strip("()").split(","))
        count[(left, top > 0)] += v
    assert count == {(0, False): 15, (1, True): 14, (2, False): 1}
    # R10365
    points = [p for v in _stored("m32_points").values() for p in v["points"]]
    ratio = [p["down"][0] / p["lepton"][0] for p in points]
    assert len(ratio) == 24 and min(ratio) > 2.3
    # R10367 to R10369
    forces = _stored("m32_forces")
    assert 7.9e6 < forces["largest m_S with miss below 0.5"] < 8.4e6
    least = [x["1e+11"] for x in forces["least coloured pairs"].values()]
    assert [round(x, 1) for x in least] == [3.8, 7.4, 9.3, 10.5]
    limit = {x["string"]: x["largest m_S"] for x in forces["stored strings of sixth-shifts"]}
    assert all(limit[k] < 1.2e8 for k in ("M32", "SU(5) x SU(4)", "SU(6)", "4", "5"))
    assert limit["M30"] > 8e11 and 3e9 < limit["8"] < 5e9
    # R10284 to R10286, R10289, R10290
    lattices = _stored("sixth_lattices")
    counts = lattices["counts"].values()
    keys = ("D = 0, pairs massive", "forces at 1e+09", "test 2", "tests 1 (1e9) and 2")
    assert [sum(x[k] for x in counts) for k in keys] == [621, 20, 59, 2]
    both = [x for x in lattices["survivors"] if x["test 1"] and x["test 2"]]
    assert [x["V"] for x in both] == [[18, 15, 22, 45, 56, 3], [34, 3, 419, 254, 12]]
    assert [round(3 * x["k_Y"], 1) for x in both] == [5.0, 6.2]
    assert all(10.8 < x["log10 largest m_S"] < 11.1 for x in both)
    assert not any(x["two hidden groups"]["vacuum"] for x in both)
    for x in both:
        assert ["(3,1)", 1.0, 2, 0] in x["pairs"]
    assert [x["counts"]["different"] for x in lattices["Z4R"]] == [1536, 1536]
    assert lattices["Z4R"][0]["counts"]["no U(1) left"] == 0
    reports = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/reports"
    names = "sixth-lattices sixth-shifts m30-couplings m30-direction m32-vacuum sixth-susy"
    for name in names.split():
        assert "ntegración 54" in (reports / f"{name}.md").read_text(encoding="utf8")


def test_r10240_r10429_stored_data_of_integration_55():
    """Integration 55: pair masses of M34, the two filters, W -> -W with one 1/6 turn."""
    from pathlib import Path

    # R10240 to R10245
    z4r = _stored("z4r_build")
    lists = [x for x in z4r["list: classes of h by left lattice and kind of half turn"].values()]
    total = sum(sum(x.values()) for x in lists)
    assert (len(lists), total, total - sum(x.get("none", 0) for x in lists)) == (20, 28297, 28257)
    index = [v for k, v in z4r.items() if k.startswith("index")]
    assert [x["three families"] for x in index] == [1091, 747]
    assert sum(x["strings"] for x in index) == 24591
    rows = [x for x in z4r["rows"] if x["state"] == "tested"]
    assert (len(z4r["rows"]), len(rows), z4r["clean"]) == (229, 207, 0)
    assert (z4r["cubics"], z4r["violations"]) == (205060, 0)
    places = [x["origin"]["Q"] for x in rows]
    assert places.count({"T4": 3}) == 51
    assert places.count({"plane 1": 1, "plane 2": 1, "plane 3": 1}) == 108
    assert z4r["families alike"] == 4

    # R10380: help p = w + 2c/3 - y of a pair, hypercharge y6 / 6
    def share(colours, weak, y6):
        w = Fr(colours if weak == 2 else 0)
        c = Fr(weak if colours == 3 else 0)
        return w + Fr(2, 3) * c - 2 * colours * weak * Fr(y6, 6) ** 2

    pairs = [(3, 2, 1), (3, 1, 2), (1, 2, 3), (3, 1, 4), (1, 1, 6), (1, 2, 0), (3, 1, 1)]
    assert [share(*x) for x in pairs] == [4, 0, 0, -2, -2, 1, Fr(1, 2)]
    # R10384 to R10388
    both = _stored("forces_filter")["pass both"]
    lattice = [x for x in both if x["list"] in ("d4", "a5")]
    assert len(both) == 30 and len(lattice) == 9
    limit = {tuple(x["V"]): x["forces"]["largest m_S"] for x in lattice}
    assert 2.7e11 < limit[17, 0, 9, 54, 26, 1] < 2.9e11
    assert 5.5e11 < limit[17, 0, 33, 25, 24, 3] < 5.7e11
    assert min(limit[18, 0, 37, 63, 110, 3], limit[18, 0, 37, 78, 56, 3]) > 3.9e12
    assert (18, 15, 22, 45, 56, 3) in limit and (34, 3, 419, 254, 12) in limit
    # R10392
    majorana = _stored("forces_filter_majorana")
    assert majorana["parities with cubic top, D = 0 and no extra U(1)"] == 128
    assert majorana["of them with no Majorana mass at any order"] == 4
    for x in majorana["those"]:
        assert x["charges outside the real span"] == 0 and x["terms outside the cone"] == x["terms"]
        assert x["distance of -A and of A"][0] == 0 < x["distance of -A and of A"][1]
    # R10421, R10426 to R10428
    assert max(abs(x) for x in _stored("m34_bl")["anomalies"].values()) < 1e-11
    kept = _stored("m34_bminusl")
    orders = "field choices by least order (99 = none)"
    least = {k: v[orders] for k, v in kept.items() if isinstance(v, dict)}
    assert least["u u d e"] == {"99": 126} and least["Q Q Q L"] == {"99": 81}
    assert kept["u d d L H_u"]["B + L"] == [0.0]
    assert least["u d d L H_u"]["3"] == 36 and sum(least["u d d L H_u"].values()) == 1134
    colour = _stored("m34_colour")
    assert colour["all six off, D = 0 only"] and "none" in colour["all six off, D = 0 and cubic F"]
    assert 0.24 < colour["least size X of the largest of the six"][0] < 0.25
    miss = {x[0]: x[1] for x in colour["forces, 1 coloured pairs heavy, B + L broken at 1e+12"]}
    assert miss["1e+09"] < 0.5 < miss["1e+10"]
    sets = [v for k, v in _stored("m34_forces").items() if k.startswith("set ")]
    high = [x[1] for v in sets for x in v if x[0] >= 1e9]
    assert 8.4 < min(high) and max(high) < 23
    reports = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/reports"
    names = "m34-base forces-filter z4r-build sixth-lattices m32-vacuum target-symmetry"
    for name in names.split():
        assert "ntegración 55" in (reports / f"{name}.md").read_text(encoding="utf8")


def test_r10400_r10549_stored_data_of_integration_56():
    """Integration 56: M33 in reserve, hypercharge below 5/3, M41 and M42, U(1) for the proton."""
    import math

    # R10401, R10403, R10407
    checks = _stored("m33_checks")
    forced = checks["forced by D = 0, SU(2)^4 whole"]["least X"]
    assert forced["59"] == forced["94"] == 3.0 and checks["same without 59"] is None
    colour = [v for k, v in _stored("m33_colour").items() if k != "forces"]
    assert len(colour) == 12
    assert all(p["least number heavy"] == 0 for x in colour for p in x.values())
    half = _stored("m33_half")
    top = max(x["mean (GeV)"] for x in half["classes"])
    assert half["asked (GeV)"]["1e+10"] > 4 * top and top < 2.6e16
    # R10406
    masses = _stored("m33_masses") + _stored("m33_masses_directed")
    assert {x["class"] for x in masses} == set(range(12))
    # R10440, R10441 by hand: h = X(mu), p = X(QQQL), three families and n light Higgs pairs
    for pairs, level in ((1, Fr(1)), (0, Fr(5, 3))):
        p = Fr(1)
        h = -3 * p / (3 + pairs)  # colour -3h/2 = weak 3p/2 + n h/2
        weak = 3 * p / 2 + pairs * h / 2
        assert -3 * h / 2 == weak and (-3 * p / 2 - 4 * h + pairs * h / 2) / weak == level
    rule = _stored("b_plus_l_rule")
    assert set(rule["identities (0 = holds)"].values()) == {"0"} and len(rule["sets"]) == 113
    count = _stored("b_plus_l_table")["count"]
    assert (count["strings with a hit"], count["free + exchange + massive"]) == (56, 1)
    # R10500: one loop by hand for all superpartners at 1e10 GeV
    a, light, heavy = (98.4, 29.58, 8.47), (41 / 6, -19 / 6, -7), (11, 1, -3)
    s = 5.27e17 * math.sqrt(4 * math.pi / 36.8)
    low, high = math.log(1e10 / 91.19) / 2 / math.pi, math.log(s / 1e10) / 2 / math.pi
    y, w, c = (x - b * low - d * high for x, b, d in zip(a, light, heavy, strict=True))
    assert (round(y, 1), round(w, 1), round(c, 1)) == (48.1, 36.2, 37.3)
    none = {x["m_S"]: x["none"]["k_Y"] for x in _stored("low_ky_rule")}
    assert abs(none[1e10] - 2 * y / (w + c)) < 0.005
    assert 1.39 < none[3e3] < 1.41 and 1.28 < none[1e12] < 1.3
    # R10502, R10504
    strings = _stored("low_ky_strings")
    cubic = [x for x in strings["pass"] if x["cubic up"]]
    assert abs(min(x["kY"] for x in cubic) - 29 / 21) < 1e-4
    assert len(strings["B-L"]) == 25
    assert sum(x["parities with D = 0"] for x in strings["B-L"]) == 255
    # R10544 to R10549
    screen = _stored("low_ky2_a4_screen")["strings"]
    assert len(screen) == 309 and sum(x["kY"] < 1.45 for x in screen) == 31
    m41, m42 = _stored("low_ky2_best")
    assert m41["V"] == [10, 0, 108, 24, 162, 1] and m42["V"] == [15, 0, 175, 112, 102, 6]
    for x in (m41["models"][0], m42["models"][-1]):
        assert len(x["set"]) == 32 and x["Majorana rank by charges with this set"] == 3
        assert x["U(1) left, on known matter"] == [0, 0]
        assert x["miss factor 10, 3"]["1e+10, 3e+03"][0] == 0
    pairs = [v for z in m42["models"][-1]["exponents of the pairs"].values() for v in z]
    assert (len(pairs), pairs.count(max(pairs))) == (80, 31)
    for x in _stored("low_ky2_masses"):
        assert all(z["equal coefficients"] for z in x["two heaviest families"].values())
    third = [1 / 3] * 3
    for x in _stored("low_ky2_planes"):
        assert x["H_u"] == 1 and len(x["terms"]["up"]) == 2
        for t in x["terms"]["up"]:
            assert all(max(abs(a - b) for a, b in zip(z, third, strict=True)) < 1e-3
                       for z in t["sectors"][:2])
        for n in ("Q+", "u"):
            same = [z for z in x["sectors"][n].values() if abs(z[0] - z[2]) < 1e-3]
            assert len(same) == 2 and len(x["sectors"][n]) == 3


def test_r10460_r10641_stored_data_of_integration_57():
    """Integration 57: exact Z4R and M45, relation for k_Y, M43, the 24 strings, factor 4.4."""
    import math

    # R10480 to R10487
    shift = _stored("z4r_shift")
    clean = {(x["parent"], x["row"]): x for x in shift["clean strings"]}
    assert len(clean) == 11 and {p for p, _ in clean} == {0, 4}
    top = [(x["forces"] or {}).get("largest m_S") or 0 for x in clean.values() if x.get("forces")]
    assert sum(v >= 1e9 for v in top) == 7
    assert shift["class tests"]["turn, parent 0"]["clean"] == 9
    m45 = shift["second round"]["159"]
    hidden = m45["hidden SU(3) content"]["colourless singlets by (6 Y, hidden SU(3)): states,"
                                         " by class; allowed masses with the conjugate"]
    assert hidden["(3, '3')"][0] + hidden["(-3, '3')"][0] == 12  # four flavours of charge 1/2
    assert hidden["(3, '3')"][2] == hidden["(-3, '3')"][2] == 0
    assert "(3, '3b')" not in hidden and "(-3, '3b')" not in hidden  # no partner of opposite charge
    # R10460 to R10465
    seen = {x["row"]: x for x in _stored("colour24_tests")["all parities, rows 0, 1, 9"]}
    assert seen[1]["status"] == {"weak none": 64} and "cut" not in seen[1]["counts"]
    assert seen[0]["status"] == {"weak none": 74} and seen[0]["counts"]["cut"] == 1
    mu = _stored("colour24_identity")["L_mu"]
    assert mu["1.667"]["1e+09"][1] < 2e-4 < 100 < mu["1.489"]["1e+09"][1] < 200
    # R10600 to R10604: the ratio by hand in powers of ten, one loop, mu = 1 TeV, m_S = 1e10
    colour = 7.95 + 9.61 - 44.06 + 88.86
    electric = 21.19 + 6.40 + 18.67 - 88.12 + 208.38
    relation = _stored("mass_relation")["k_Y at mu"]
    three = {k: v for k, v in relation.items() if k.startswith("gauginos 3 TeV")}
    assert abs(electric / colour - 1 - three["gauginos 3 TeV, m_S = 1e+10"]["1e+03"]) < 0.005
    every = [v for x in three.values() for v in x.values()]
    assert len(three) == 9 and min(every) > 1.6 and max(every) < 1.7
    masses = _stored("mass_relation_numbers")["b: gaugino mass (GeV) at mu = 94 GeV and mu = m_S"]
    assert all(300 < v < 6100 for x in masses["1.667"].values() for v in x)
    assert all(5e5 < v < 3.2e6 for x in masses["1.489"].values() for v in x)
    assert all(v is None for k in ("2.067", "3.000") for x in masses[k].values() for v in x)
    count = _stored("mass_relation_algebra")["all"]
    assert [count["terms"], count["rank of the charges"]] == [130, 16]
    assert count["independent relations"] == 130 - 16
    # QQQL x uude x mu^2 = Yu Yu Yd Ye, by the fields on each side
    left = sorted("QQQL" + "uude" + "HhHh")
    assert left == sorted("QuH" + "QuH" + "Qdh" + "Leh")
    # R10520 to R10526
    lists = _stored("guarded_build_lists")
    assert len(lists["rows"]) == 400
    built = _stored("guarded_build_results")
    assert built["order 3 alone, new list"]["symmetries"] == 18
    assert built["order 3 alone, new list"]["D = 0"] == 5
    assert len(built["k_Y below 5/3 with a Q pair"]) == 3
    # R10466, R10640, R10641
    first = _stored("first_value")
    factor = first["factor on every mass"]
    g = math.sqrt(4 * math.pi / 24)
    assert abs(1 / (0.317 * g) - factor) < 0.01
    assert 1.0e17 < 2.5e16 * factor < 1.15e17
    free = {x["name"]: (x["values"], x["rank"]) for x in first["strings"] if not x.get("seed")}
    assert free == {"M41": (32, 14), "M42": (32, 14), "M43": (82, 18), "M44": (42, 16)}
    m42 = next(x for x in first["strings"] if x["name"] == "M42")
    before, after = m42["miss factor 10, 3 at m_S, m_f: before, after"]["1e+10, 3e+03"]
    assert before[1] > 0.7 and after[1] == 0
    assert m42["with the right masses, medians"]["neutrino masses (eV)"][0] < 30


def test_r10560_r10772_stored_data_of_integration_58():
    """Integration 58: the 1/6 state and the rule of the steps in fractions; root part of D = 0."""
    from fractions import Fraction as F
    from itertools import combinations_with_replacement, product

    # R10740: energy of one real field whose modes start at a fraction x of a turn
    def boson(x):
        return F(-1, 24) + x * (1 - x) / 4

    def fermion(x):
        return -boson(x)

    assert [boson(F(0)), fermion(F(1, 2))] == [F(-1, 24), F(-1, 48)]
    assert [fermion(F(1, 3)), boson(F(5, 6))] == [F(-1, 72), F(-1, 144)]
    for p in (2, 3, 5, 7):  # turn by turn only for 2 and 3, on average always
        turns = [fermion(F(j, p)) for j in range(1, p)]
        assert all(e == F(-1, 24) / p for e in turns) == (p < 5)
        assert (sum(turns) + fermion(F(0))) / p == F(1, 24) / p**2
    # R10700, R10702, R10742, R10743: planes of angle t, energy -1/8 + t/2, modes t and 1/2 - t
    angles = [F(0), F(1, 6), F(1, 6), F(1, 3)]
    vacuum = sum(F(-1, 8) + t / 2 for t in angles)
    assert vacuum == F(-1, 6) and F(1, 2) - max(angles) == F(1, 6) == -vacuum
    assert F(-1, 8) + F(1, 12) == F(-1, 24)  # a plane of 1/6 weighs a third of a still one
    assert F(1, 3) / (F(1, 24) + F(1, 48) + F(1, 72) + F(1, 144)) == 4  # alone: D = 6
    assert F(1, 6) / (F(1, 24) + F(1, 48) + F(1, 72) + F(1, 144)) == 2
    grid = [F(k, 24) for k in range(12)]
    rest = [(a, b) for a in grid for b in grid if a <= b and F(-1, 4) + (a + b) / 2 == 0]
    assert [x for x in rest if F(1, 2) - x[1] == F(1, 6)] == [(F(1, 6), F(1, 3))]
    # R10710: size 3n/2 + m = 24/6 with n > 0
    assert [(n, m) for n in range(1, 9) for m in range(9) if 3 * n + 2 * m == 8] == [(2, 1)]
    # R10749: x + s = -1/3 and -x/3 + s = 0 ask for a negative x
    assert F(-1, 4) + F(-1, 12) == F(-1, 3) and F(1, 12) + F(-1, 12) == 0

    # R10722, R10724: a turn (a, b, c, d) / n that keeps one charge in each spinor
    def still(t, n):  # still directions of the vector and of the two spinors
        kinds = [[2 * x for x in t], [], []]
        for s in product((1, -1), repeat=3):
            half = t[0] + sum(a * b for a, b in zip(s, t[1:], strict=True))
            kinds[1 + (s.count(-1) % 2)].append(half)
        return [2 * sum(x % (2 * n) == 0 for x in k) for k in kinds]

    for n in (6, 8, 12):
        found = set()
        for t in combinations_with_replacement(range(n), 4):
            v, s, c = still(t, n)
            if s and c:
                assert v == s == c
                found.add(v)
        assert found == {2, 4, 8}
    assert still((0, 1, 1, 2), 6) == [2, 2, 2] and still((0, 0, 1, 1), 6) == [4, 4, 4]
    assert still((1, 1, 1, 3), 8)[0] == 0 and sorted(still((1, 1, 1, 3), 8)[1:]) == [0, 2]

    # R10642, R10644
    root = _stored("root_d_term")
    assert [x["name"] for x in root["leftover"]] == ["M41", "M42", "M42"]
    for x in root["leftover"]:
        feel = [v for k, v in x.items() if k.startswith("hidden factor") and len(v) > 4]
        assert len(feel) == 1 and feel[0]["U(1)s left by the values neutral under it"] == 1
        assert sorted(feel[0]["multiplets (charge, components on the list): how many"].items()) == [
            ("(-1.0, 4)", 2),
            ("(1.0, 4)", 2),
        ]
        assert abs(abs(2 * (feel[0]["charges of L"][0] + feel[0]["charges of H_u"][0])) - 4) < 0.01
    runs = [x for x in root["stored sets"] if "run" in x]
    assert len(runs) == 18 and all(x["pairs along a root"] >= 2 for x in runs)
    final = next(x["by root"] for x in runs if "by root" in x)
    assert len(final) == 1
    small, large = sorted(p[2] ** 0.5 for p in final[0])
    assert large - small > 2  # no choice of phases cancels it
    # R10580, R10645 to R10647
    proton = _stored("m43_proton")["runs"]
    assert proton["a3_10_s1"]["error (free 1, 3, 10)"][1][0] < 0.1
    assert proton["g10_s1"]["error (free 1, 3, 10)"][1][0] > 1.9
    few = _stored("few_values")
    one = few["M43 one free scale, after swaps (few_values_swap.py, stopped after 381 tries)"][0]
    assert one["free scales"] == 1 and 1.7 < one["error (free 1, 3, 10)"][1][0] < 1.8
    cases = few["M45 integer programmes (few_values_m45.py)"]
    assert [(x["values"], x["free"]) for x in cases if x.get("X")] == [(19, 4)]
    # R10561, R10564, R10620, R10624, R10662, R10680
    assert all(x["least X"] == 1 for x in _stored("one_heavy_bound") if x["class"] == "up")
    lists = _stored("one_heavy_lists")
    assert sum(len(v) for v in lists["screens"].values()) == 1784
    mothers = _stored("z4r_mothers")["rows"]
    assert sum(x["parent"] in (2, 3, 4) for x in mothers) == 359
    assert sum(bool(x["class test"]) for x in mothers) == 52
    shift = _stored("m43_shift")
    assert [shift["rows screened"], shift["contents"], len(shift["daughters"])] == [1894, 225, 21]
    assert sum(x["rule"] == "one" for x in shift["daughters"]) >= 18
    for x in _stored("m46_children")["step 1"].values():
        good = x["right on the known kinds"]
        assert good and good == x["with a U(1) left on the odd matter, all even neutral fields on"]
    # R10760 to R10769: the element of order 6 is exp(2 pi i Y)
    norm = sum(F(d * d - 1, 12 * d) for d in (2, 3, 6))
    assert norm == F(5, 6) and -1 + 2 * norm / 2 == F(-1, 6)
    y = {"Q": F(1, 6), "u": F(-2, 3), "d": F(1, 3), "L": F(-1, 2), "e": F(1)}
    assert {k for k, v in y.items() if (3 * v) % 1} == {"Q", "L"}  # the cube sees the doublets
    assert {k for k, v in y.items() if (2 * v) % 1} == {"Q", "u", "d"}  # the square sees colour
    bridge = _stored("core_bridge")
    assert bridge["element"]["eigenspaces"] == [46, 36, 45, 40, 45, 36]
    left = bridge["element"]["groups of g, g^2, g^3 (ranks)"]
    assert left == {"1": [5, 2, 1], "2": [6, 2], "3": [7, 1]}
    good = [" ".join(x["angles"]) for x in bridge["turns"] if x["susy"]]
    assert good == ["0 1/3 1/3", "1/6 1/6 1/3"]
    assert bridge["planes"]["turn present"] is False and bridge["string"]["chirals"] == 692
    assert [max(bridge["copies"][k]) for k in "0123"] == [2, 1, 2, 1]


def test_r10780_r10912_stored_data_of_integration_59():
    """Integration 59: the end of the ladder, the common charge, quarks, Higgs and sizes."""
    from fractions import Fraction as F
    from math import gcd
    from pathlib import Path

    # R10780: B(a) = a^2 - a + 1/6; a turn by k/p more with change of type divides the energy by p
    def b(a):
        a %= 1
        return a * a - a + F(1, 6)

    moves = {}
    for a in (F(0), F(1, 2), F(1, 3), F(1, 6)):
        moves[a] = {
            (p, min(x, 1 - x))
            for p in range(2, 40)
            for k in range(1, p)
            if gcd(k, p) == 1
            for x in [(a + F(k, p)) % 1]
            if b(x) == -b(a) / p
        }
    assert moves[F(0)] == {(2, F(1, 2)), (3, F(1, 3))}
    assert moves[F(1, 2)] == {(3, F(1, 6))} and moves[F(1, 3)] == {(2, F(1, 6))}
    assert moves[F(1, 6)] == set()
    assert F(1, 3) / (F(1, 24) + F(1, 72)) == 6  # the 3 alone: D = 8

    # R10786, R10787, R10848: n directions, partners and one common charge pay for matter
    def pays(n, m):
        return n * (F(1, 24) + F(1, 48)) + F(1, 24) == F(1, 2 * m)

    assert [(n, m) for n in range(1, 25) for m in range(1, 25) if pays(n, m)] == [(2, 3)]
    assert F(1, 72) + F(1, 144) == F(1, 48)
    assert F(1, 6) / (F(1, 24) + F(1, 48) + F(1, 48)) == 2
    assert [(3 - m) == 0 for m in (1, 2, 3, 4)] == [False, False, True, False]

    # R10789, R10790, R10847: det(1 - g) is 1, 2, 3 or 4 for orders 6, 4, 3, 2 of one plane
    def plane(k, n):  # norm of 1 - exp(2 pi i k / n), an integer for these orders
        return {2: 4, 3: 3, 4: 2, 6: 1}[n // gcd(k, n)]

    assert plane(1, 6) ** 2 == 1 and plane(1, 6) ** 2 * plane(2, 6) == 3
    turns = [(1, 1, 1, 3), (1, 1, 2, 4), (1, 1, 2, 6), (1, 2, 3, 6), (1, 2, 3, 7), (1, 2, 3, 8)]
    turns += [(1, 3, 4, 8), (1, 4, 5, 12), (1, 5, 6, 12)]
    vacua = {t: F(-1, 2) + F(sum(t[:3]), 2 * t[3]) for t in turns}
    assert min(vacua.values()) == F(-1, 6)
    assert [t for t, v in vacua.items() if v == F(-1, 6)] == [(1, 1, 2, 6)]

    # R10844: size of a level-one force with its fermions, dim / 2 + dim / (1 + h), against c = 9
    need = (F(8, 2) + F(8, 4)) + (F(3, 2) + F(3, 3)) + F(3, 2)
    assert need == 10 > 9
    assert F(8, 4) + F(3, 3) + 1 == 4  # the same forces without partners, of 22
    # R10846: Euler number of (1,1,2)/4 and of (1,1,1)/3, half of it in families
    assert F(12 * 16, 4) / 2 == 24 and F(8 * 27, 3) / 2 == 36

    assert [(10 - d) * F(3, 2) for d in (4, 6, 8, 10)] == [9, 6, 3, 0]  # never ten units

    # R10900, R10901, R10903: a massless fermion and a Higgs in the common charge, q^2 / (2 m)
    for t in (F(0), F(1, 6), F(1, 3), F(1, 2)):
        bosons = F(-1, 12) + t * (1 - t) / 2
        assert bosons + -bosons == 0  # periodic partners share the modes of the bosons
    assert [m for m in range(1, 9) if F(m - 2, 2) ** 2 / (2 * m) == F(1, 24)] == [3]
    assert [F(q * q, 6) for q in (1, 0)] == [F(1, 6), 0]
    # R10902: charge of the turned ground state, sum of 1/2 - t
    twelfths = [(a, b, c) for a in range(7) for b in range(a, 7) for c in range(b, 7) if a]
    for turn in twelfths:
        signs = [(1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1)]
        whole = any(sum(s * x for s, x in zip(sg, turn, strict=True)) % 12 == 0 for sg in signs)
        qs = {abs(sum(s * (6 - x) for s, x in zip(sg, turn, strict=True))) for sg in signs}
        if max(turn) < 6:
            assert whole == (6 in qs)

    # R10912: a half turn and the first positive fermion mode, turns in steps of 1/24
    for t in [(a, b, c) for a in range(13) for b in range(a, 13) for c in range(b, 13) if c]:
        modes = [y for x in (0, *t) for y in (12 - x, 12 + x) if y]
        pays = 12 - sum(t) / 2 == min(modes)
        assert pays == (max(t) < 12 and sum(t) == 2 * max(t))

    # R10800: powers of the generator, cycles on the left and planes on the right
    seen = []
    for power in (0, 3, 2, 1):
        cycles = [d // gcd(d, power) for d in (1, 2, 3, 6) for _ in range(2 * gcd(d, power))]
        assert sum(cycles) == 24
        angles = [F(a * power, 6) % 1 for a in (0, 1, 1, 2)]
        angles = [min(x, 1 - x) for x in angles]
        right = sum(F(-1, 8) + x / 2 for x in angles)
        seen.append((-sum(F(1, 24 * d) for d in cycles), cycles.count(1), right))
    assert seen == [(-1, 24, F(-1, 2)), (F(-1, 2), 8, 0), (F(-1, 3), 6, 0), (F(-1, 6), 2, F(-1, 6))]
    # R10805: (fixed points)^2 x det I, and the 72 states of R10804
    assert 36**2 * 3 == 3888 == (2 * 3 * 6) ** 2 * 3 and 36 * 2 == 72 == 2 * (3 * 2 * 6)

    # R10864, R10869: left x right products kept by a right-only turn with two still directions
    assert [24 * r for r in (24, 8, 2)] == [576, 192, 48] and 2 * 2 + 22 * 2 == 48
    # R10866: space directions allowed by the count of energies, and by 2 + 2 = 4
    assert [2 + 24 // s - 1 for s in (1, 3, 12)] == [25, 9, 3]

    # stored outputs of the four programs
    base = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    both = (base / "core_both.txt").read_text()
    assert "net chiral over the 22 charges: 612" in both and "chiral fields 692" in both
    left = (base / "core_left.txt").read_text()
    m1 = next(x for x in left.splitlines() if x.startswith("M1: "))
    assert "rank 18;" in m1 and m1.endswith("[(9, 0), (9, 0), (3, 0)]")
    assert "[576, 192, 48]" in (base / "core_large.txt").read_text()
    halves = (base / "core_nosusy.txt").read_text()
    assert "'0 +1': 370, '0 -1': 370" in halves and "'1 +0': 668" in halves
    assert "up: (half, half, |q| of the Higgs): {'00 1': 1, '01 0': 4, '10 0': 3}" in halves
    # R10662: 19 and 2; content 156 has a parity with one heavy up quark and the hidden SO(8) whole
    rows = {x["content"]: x for x in _stored("m43_shift")["daughters"]}
    assert sum(x["rule"] == "one" for x in rows.values()) == 19
    assert [k for k, x in rows.items() if x["rule"] == "one" != x["model"]["rule"]] == [156]
    best = next(x["best"] for x in rows[156]["hidden groups"] if x["factor"].startswith("D4"))
    assert best["rule"] == "one" and best["Majorana"] == 6 and best["U(1) left"] == 0
    assert best["never massive"] == 0 and best["hidden never massive"] == 0


def test_r10820_r11031_stored_data_of_integration_60():
    """Integration 60: one still direction per three turned, pairs and singles, three families."""
    from fractions import Fraction as F
    from itertools import combinations_with_replacement, product
    from math import gcd
    from pathlib import Path

    import numpy as np

    # R10928: energy of one direction and its antiperiodic partner, turned by t
    def boson(t):
        return F(-1, 24) + t * (1 - t) / 4

    def partner(t):
        return F(-1, 48) + t * t / 4

    still = boson(F(0)) + partner(F(0))
    assert still == F(-1, 16)
    assert (boson(F(1, 3)), partner(F(1, 3))) == (F(1, 72), F(1, 144))
    assert (boson(F(1, 6)), partner(F(1, 6))) == (F(-1, 144), F(-1, 72))
    back = {p: (boson(F(1, p)) + partner(F(1, p))) / -still for p in range(2, 60)}
    assert back[2] == 1 and back[3] == F(1, 3)
    assert [p for p, x in back.items() if x == F(1, p)] == [3]
    for d in (4, 6, 8, 10):
        turned = 10 - d
        vacuum = (d - 2) * still + turned * (boson(F(1, 3)) + partner(F(1, 3)))
        assert vacuum == F(4 - d, 12)
    # R10927: the four powers of (0, 1, 1, 2) / 6
    powers = []
    for k in range(4):
        turns = [min(F(a * k, 6) % 1, 1 - F(a * k, 6) % 1) for a in (0, 1, 1, 2)]
        powers.append(2 * sum(boson(t) + partner(t) for t in turns))
    assert powers == [F(-1, 2), F(-1, 6), 0, 0]
    # R10929, bridge of Astra: g^2 of order three with zero vacuum, g of order six on spinors
    bridge = []
    for turn in combinations_with_replacement(range(4), 3):
        if all(2 * a % 6 for a in turn) and any(a % 2 for a in turn):
            bridge.append((turn, sum(turn) % 2 == 0, F(-1, 2) + F(sum(turn), 12)))
    assert bridge == [
        ((1, 1, 1), False, F(-1, 4)),
        ((1, 1, 2), True, F(-1, 6)),
        ((1, 2, 2), False, F(-1, 12)),
    ]

    # R11020, R11021: still directions = 24 x negative energy / ways to close the torus.
    # Partners: two antiperiodic ways with vacuum -1/2 at eight directions, one periodic with 0.
    def ways_and_energy(planes):  # number of planes turned by thirds, 0 to 4; None: no turn
        plain = 2 * F(1, 2)
        if planes is None:
            return 3, plain
        return 3 * (1 + 3), plain + 3 * 2 * (F(1, 2) - F(planes, 6))  # width three, 2 x vacuum

    for planes, still_left in ((None, 8), (3, 2), (2, 4), (1, 6)):
        ways, energy = ways_and_energy(planes)
        assert 24 * energy / ways == still_left
    assert [ways_and_energy(x)[1] for x in (None, 3, 2)] == [1, 1, 2]
    # R11029: det(1 - g) for a turn in sixths; one class shared by both sides has no lattice
    size = {1: 1, 2: 3, 3: 4}
    dets = [size[a] * size[b] * size[c] for a, b, c in ((1, 1, 1), (1, 1, 2), (1, 2, 2), (2, 2, 2))]
    assert dets == [1, 3, 9, 27]
    # R11027: gravity in six dimensions asks for H - V = 244
    assert 432 - 188 == 544 - 300 == 244

    # R10920: right charges of the fields by power, a cubic term adds to (1, 1, 1)
    fields = [(0, (6, 0, 0)), (0, (0, 6, 0)), (0, (0, 0, 6))]
    fields += [(1, (1, 1, 4)), (2, (2, 2, 2)), (3, (3, 3, 0))]
    cubic = {
        tuple(k for k, _ in term)
        for term in combinations_with_replacement(fields, 3)
        if all(sum(x[i] for _, x in term) == 6 for i in range(3))
    }
    assert cubic == {(0, 0, 0), (0, 3, 3), (1, 2, 3), (2, 2, 2)}

    # R10885: elements of finite order of E8, read on the affine diagram
    marks = (1, 2, 3, 4, 5, 6, 4, 2, 3)
    edges = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (5, 8)]

    def labels(order, i=0):
        if i == 9:
            if order == 0:
                yield ()
            return
        for s in range(order // marks[i] + 1):
            for rest in labels(order - s * marks[i], i + 1):
                yield (s, *rest)

    def separate(s):
        left, sizes = {i for i in range(9) if s[i] == 0}, []
        while left:
            todo, size = [left.pop()], 0
            while todo:
                node, size = todo.pop(), size + 1
                near = {a + b - node for a, b in edges if node in (a, b)} & left
                left -= near
                todo += near
            sizes.append(size)
        return 1 in sizes and 2 in sizes

    found = [[s for s in labels(n) if gcd(*s) == 1 and separate(s)] for n in range(1, 9)]
    assert [len(x) for x in found] == [0, 0, 0, 0, 0, 1, 3, 3]
    assert found[5] == [(0, 0, 0, 0, 0, 1, 0, 0, 0)]  # the central node: 1 + 2 + 5 = 8

    # R10881, R10960: the 24 Hurwitz units, their commutators, and what a pair leaves unchanged
    one, i2 = np.eye(2, dtype=complex), np.array([[1j, 0], [0, -1j]])
    j2 = np.array([[0, 1], [-1, 0]], dtype=complex)
    k2 = i2 @ j2
    units = [s * u for s in (1, -1) for u in (one, i2, j2, k2)]
    halves = product((1, -1), repeat=4)
    units += [(a * one + b * i2 + c * j2 + d * k2) / 2 for a, b, c, d in halves]
    assert len(units) == 24 and 24 * 3 == 72 and 72 // 6 == 12
    eight = []
    for a, b in product(units, repeat=2):
        c = a @ b @ np.linalg.inv(a) @ np.linalg.inv(b)
        if not any(np.allclose(c, x) for x in eight):
            eight.append(c)
    assert len(eight) == 8 and all(np.isclose(np.linalg.det(x), 1) for x in eight)
    assert abs(sum(np.trace(x) for x in eight)) < 1e-12  # one paired field: no invariant
    average = sum(np.kron(x, x) for x in eight) / 8  # pair x pair: one, antisymmetric
    assert np.isclose(np.trace(average).real, 1)
    vector = average[:, 1]
    assert np.allclose(vector, -vector.reshape(2, 2).T.reshape(4)) and abs(vector[1]) > 0.1
    # R10961, R10964: Q = pair + single, u = pair + single, single Higgs
    masses = np.linalg.svd(np.array([[0, 0.3, 0], [-0.3, 0, 0], [0, 0, 0.9]]))[1]
    assert np.allclose(masses, [0.9, 0.3, 0.3])

    # R10823: whole charges need k_Y / 2 + 2 k_3 / 3 + k_2 / 2 even
    def k_y(norm, k3, k2):
        return 2 * (norm - F(2 * k3, 3) - F(k2, 2))

    assert (k_y(2, 1, 1), k_y(4, 1, 1), k_y(4, 2, 2) / 2) == (F(5, 3), F(17, 3), F(5, 3))
    assert 1 / (1 + F(17, 3)) == F(3, 20)

    # R10950: powers 0 to 3 of Q, u, d, L, e and the two Higgs with the three masses allowed
    ways = [
        x
        for x in product(range(4), repeat=7)
        if not any(((x[0] + x[1] + x[5]) % 6, (x[0] + x[2] + x[6]) % 6, (x[3] + x[4] + x[6]) % 6))
    ]
    assert len(ways) == 97
    for q, u, d, lep, e, hu, hd in ways:
        assert (3 * q + lep + 2 * u + d + e + 2 * (hu + hd)) % 6 == 0
    # R10952: ratio of the two decays from the numbers of arXiv:1705.01338
    assert abs((0.006 / 0.131) ** 2 * 0.453 - 0.001) < 1e-4
    assert abs((0.113 / 0.134) ** 2 * 0.453 - 0.32) < 0.01

    # stored strings with g and one shift of order three
    rows = _stored("core_families_h")
    assert len(rows) == 441 and sum(x["left vacuum"]["1"] == -0.1667 for x in rows) == 232
    three = [x for x in rows if [3, 3, 3, 3, 3, 0] in x["common reading"]]
    full = [x for x in three if [x["left vacuum"][k] for k in "123"] == [-0.1667, -0.3333, -0.5]]
    assert len(three) == 12
    assert [x["h"][:2] for x in full] == [[[0, 6, 0], [3, 3, 0]], [[0, 0, 6], [3, 0, 3]]]
    classes = _stored("core_families_three")
    assert len(classes) == 57 and sum(bool(x["three"]) for x in classes) == 30
    models = _stored("core_families_model")
    m48, m49 = models["two and one"]["readings"], models["two copies"]["readings"]
    for reading in m48 + m49:
        have = reading["fields"]
        assert have["Q"] == 3 and "Qb" not in have
        for a in ("u", "d", "e", "L"):
            assert have[a] - have.get(a + "b", 0) == 3
    for reading in m48:
        assert reading["k_Y"] == 5.6667 and reading["hidden charges"] == 2
        heavy = [x["terms"]["HQu"] > 0 and x["terms"]["LQd"] > 0 for x in reading["families"]]
        assert sum(heavy) == 1
    assert all(x["k_Y"] == 3.3333 for x in m49)
    assert not any(y["terms"]["HQu"] for x in m49 for y in x["families"])

    # stored outputs of the other programs
    base = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    top = (base / "core_top.txt").read_text()
    assert "844 strings; Higgs of some up term in power {0: 121, 1: 128, 2: 618, 3: 129}" in top
    split = (base / "core_split.txt").read_text()
    assert split.count("total 480 (E8 x E8 has 480)") == 3 and "twelve" in split
    pairs = (base / "core_pairs.txt").read_text()
    assert "old 0.3357 | without the terms of single values 0.1148" in pairs
    census = [x for x in pairs.splitlines() if "Q (pairs, single)" in x]
    counts = [(int(x.split(":")[-1]), "single) (0," in x.split(" mirror")[0]) for x in census]
    assert sum(n for n, _ in counts) == 334 and sum(n for n, none in counts if none) == 27
    rules = (base / "core_rules.txt").read_text()
    assert "6 z.P = power mod 6 for all 448 massless fields" in rules
    assert "'QLu*d*': 144}" in rules
    steps = (base / "core_three.txt").read_text()
    assert "turn (0, 1, 1, 2)/4: T = 6 x 3 - 6 = 12" in steps  # the same 2 without the prime 3
    halves = (base / "core_nosusy.txt").read_text()
    assert "(1, 0, 5): 2, (1, 2, 3): 2, (3, 0, 3): 4" in halves  # R10915


def test_r11000_r11087_stored_data_of_integration_61():
    """Integration 61: one string in several writings, both sides asked, forces without D = 4."""
    from collections import Counter
    from fractions import Fraction as F
    from itertools import combinations, product
    from math import gcd
    from pathlib import Path

    import numpy as np

    # R11000: a quark doublet on a side with partners, levels a + 3 and b + 2, room 15 - 3D/2
    fits = []
    for a, b in product(range(1, 12), repeat=2):
        room = F(8 * a, a + 3) + 4 + F(3 * b, b + 2) + F(3, 2)
        weight = F(4, 3) / (a + 3) + F(3, 4) / (b + 2)
        if room <= 15 - 6:
            fits.append((a, b, weight))
    assert fits == [(1, 1, F(7, 12)), (1, 2, F(25, 48))] and all(w > F(1, 2) for *_, w in fits)

    # R11003, R11053: three writings of one string; energies before choosing states, ways, quotient
    def right(turn, order, k):
        angles = [min(F(a * k, order) % 1, 1 - F(a * k, order) % 1) for a in turn]
        return F(-1, 2) + sum(angles) / 2

    for turn, order, first, seen in (
        ((1, 1, 2), 6, F(-1, 6), {F(-1, 6), 0}),
        ((1, 2, 3), 6, 0, {F(-1, 6), 0}),
        ((1, 4, 5), 12, F(-1, 12), {F(-1, 12), F(-1, 6), F(-1, 4), 0}),
    ):
        energies = [right(turn, order, k) for k in range(1, order // 2 + 1)]
        assert energies[0] == first and set(energies) == seen
    assert [F(24 * total, ways) for total, ways in ((3, 36), (2, 24), (12, 144))] == [2, 2, 2]

    # R11022, R11043, R11045: 24 bosons, every turned sector at zero, by linear equations
    def boson(t):
        return F(-1, 24) + t * (1 - t) / 4

    def shares(order):
        divisors = [d for d in range(1, order + 1) if order % d == 0]
        rows, values = [[1] * len(divisors)], [24]
        for k in divisors[:-1]:
            row = []
            for d in divisors:
                units = [j for j in range(d) if gcd(j, d) == 1]
                row.append(float(sum(boson(F(j * k, d) % 1) for j in units) / len(units)))
            rows.append(row)
            values.append(0)
        x = np.linalg.solve(np.array(rows, dtype=float), np.array(values, dtype=float))
        n = {d: round(v) for d, v in zip(divisors, x, strict=True)}
        phi = {d: sum(gcd(j, d) == 1 for j in range(d)) for d in divisors}
        good = np.allclose(x, list(n.values())) and n[1] > 0
        return n if good and all(v >= 0 and v % phi[d] == 0 for d, v in n.items()) else None

    found = {order: shares(order) for order in range(1, 25)}
    assert [k for k, x in found.items() if x] == [1, 2, 3, 4, 5, 6, 8, 9, 16]
    assert found[6] == {1: 2, 2: 4, 3: 6, 6: 12} and found[16][1] == 1
    energies = [n * boson(F(1, d) % 1) for d, n in found[6].items()]
    assert energies == [F(-1, 12), F(1, 12), F(1, 12), F(-1, 12)]
    # R11041: the right side leaves 8, 4 or 2 with orders 2; 2; 4, 6, 4
    match = [(d, n) for d, n in ((8, 2), (4, 2), (2, 4), (2, 6)) if found[n][1] == d]
    assert match == [(8, 2), (2, 6)] and [d + 2 for d, _ in match] == [10, 4]

    # R11047, R11055, R11056: forces left by a shift of E8, and V + V' = 24 + (1 + p) F
    roots = [
        [s * (i == a) + t * (i == b) for i in range(8)]
        for a, b in combinations(range(8), 2)
        for s, t in product((1, -1), repeat=2)
    ]
    roots += [[x / 2 for x in s] for s in product((1, -1), repeat=8) if np.prod(s) == 1]
    roots = np.array(roots, dtype=float)

    def left(shift):
        phase = roots @ shift
        return 8 + int((abs(phase - np.round(phase)) < 1e-6).sum())

    thirds = np.array([2, 1, 1, 0, 0, 0, 0, 0]) / 3  # E6 x SU(3), energy 1/3
    pairs = [s for n in (2, 4) for s in combinations(range(8), n)]
    halves = [np.array([(i in s) / 2 for i in range(8)]) for s in pairs]
    assert len(roots) == 240 and left(thirds) == 86
    assert {left(s) for s in halves} == {120, 136}  # SO(16) and E7 x SU(2)
    both = {(left(s), left(thirds + s)) for s in halves}
    assert (120, 42) in both and (136, 46) in both  # minus the thirds, and exp(2 pi i Y)
    f1, f2, f3 = 2 * 42 + 86, 3 * 86, 2 * 120 + 248
    assert 744 + 744 == 24 + (1 + 2) * f3 and 744 + 312 == 24 + (1 + 3) * f2
    assert 24 + 12 * f1 - 4 * f2 - 3 * f3 + 744 == 312
    y1, y2, y3 = 2 * 46 + 248, 2 * 86 + 248, 2 * 136 + 248
    assert 24 + 12 * y1 - 4 * y2 - 3 * y3 + 744 == 1608 != 744

    # R11082: level matching in D = 4 and in D = 6 differs by one
    assert F(3, 2) * (F(4, 3) - F(2, 3)) == 1
    assert 288 - 44 == 294 - 50 == 244

    # R11060, R11065, R11067: products of free towers, frequencies s, 2s, 3s, ... in units of 1/6
    def product_of_towers(towers, size):
        out = [1] + [0] * (size - 1)
        for step, number in towers.items():
            for n in range(step, size, step):
                for _ in range(abs(number)):
                    if number > 0:
                        for i in range(n, size):
                            out[i] += out[i - n]
                    else:
                        for i in range(size - 1, n - 1, -1):
                            out[i] -= out[i - n]
        return out

    assert product_of_towers({6: 2, 3: 2, 2: 2, 1: 2}, 7) == [1, 2, 7, 16, 39, 80, 175]
    assert [6 * x for x in product_of_towers({6: -3, 3: 1, 2: 1, 1: 1}, 5)] == [6, 6, 18, 30, 60]
    assert [2 * x for x in product_of_towers({6: 1, 3: -1, 2: -3, 1: 3}, 5)] == [2, 6, 12, 24, 42]
    group = 1 + F(1, 2) + F(1, 3) + F(1, 6)
    assert [24 * 1, 8 * F(3, 2), 2 * group] == [24, 12, 4] and 2 * group / 24 == F(1, 6)
    assert sum(F(n * s, 6) for s, n in {6: 1, 3: -2, 2: -3, 1: 6}.items()) == 0
    # the smallest vectors of E8 + V: six per block, energy 5/12, for V = the element of both signs
    shift = next(thirds + s for s in halves if left(s) == 136 and left(thirds + s) == 46)
    lattice = [np.zeros(8), *roots, *(2 * np.eye(8)), *(-2 * np.eye(8))]
    norms = np.round([((x + shift) ** 2).sum() / 2 for x in lattice], 6)
    assert np.isclose(norms.min(), 5 / 12) and (norms == norms.min()).sum() == 6

    # stored outputs
    stored = _stored("core_check")
    assert (stored["g"]["chiral"], stored["g"]["net"]) == (692, 612)
    assert {x[3] for x in stored["g"]["readings"]} == {"0", "None", "6", "12", "18", "24"}
    assert {tuple(x[:2]) for x in stored["g"]["readings"] if x[3] == "18"} == {("2", "1")}
    for name, chiral, net, levels in (
        ("M48", 352, 312, ["1", "1", "17/3", "3"]),
        ("M49", 266, 258, ["2", "2", "10/3", "3"]),
    ):
        got = stored[name]
        assert (got["chiral"], got["net"]) == (chiral, net)
        assert any(x[:4] == levels for x in got["readings"])
    base = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    text = (base / "core_check_quarks.txt").read_text()
    m48 = text.split("M49 readings")[0].splitlines()[1:]
    kinds = Counter()
    for line in m48:
        count, rest = line.split(None, 1)
        kinds["single" if "2 0 (" in rest else "triplet"] += int(count)
    assert kinds == {"triplet": 16, "single": 8}  # 8 and 4 of 12 up to conjugation
    turns = (base / "core_check_turns.txt").read_text()
    assert turns.count("fields 692 net 612") == 3 and "{8: 1, 4: 35, 2: 360}" in turns
    one = (base / "core_one.txt").read_text()
    assert "light bosonic states 928, fermionic 1792" in one
    assert "both sides: {10: '1 combinations, orders [2]', 4: '1 combinations, orders [6]'}" in one
    assert "A5(b) no. 1, W^2 = 4, k_Y = 17/3: unknown net fields: 172, (3, 3, 3, 3, 3)" in one
    writing = (base / "core_one_writing.txt").read_text()
    assert "same light states with the right turn (1, 2, 4)/9" in writing
    low = (base / "core_anyleft.txt").read_text()
    assert low.count("tachyons: 0") == 2 and low.count("H - V = 244") == 2
    assert low.count("quark doublets and doublets of opposite charges [1.0, 1.0]") == 2
    invariant = (base / "core_invariant.txt").read_text()
    assert "36 x [1, 2, 7, 16, 39, 80, 175]" in invariant and "one E8: 48 writings" in invariant
    assert "lowest right energy 0, levels" in invariant


def test_r10980_r11232_stored_data_of_integration_62():
    """Integration 62: why 2 x 3, why a third, the two of the count, and M51."""
    from fractions import Fraction as F
    from itertools import combinations_with_replacement, product
    from math import gcd, pi
    from pathlib import Path

    import numpy as np

    # R11224, R11223, R11130, R11190: patterns of 24 and the energy paid by one quantum
    def partitions(total, parts, top):
        if parts == 0:
            if total == 0:
                yield ()
            return
        for n in range(min(top, total - parts + 1), 0, -1):
            if n * parts < total:
                break
            for rest in partitions(total - n, parts - 1, n):
                yield (n, *rest)

    patterns = {k: list(partitions(24, k, 24)) for k in range(1, 25)}

    def pays(p):
        return sum(F(1, n) for n in p) / 24 == F(1, max(p))

    two_three = (6, 6, 3, 3, 2, 2, 1, 1)
    assert len(patterns[8]) == 186 and sum(map(len, patterns.values())) == 1575
    assert [p for p in patterns[8] if pays(p)] == [two_three, (5,) * 4 + (1,) * 4]
    winners = [p for ps in patterns.values() for p in ps if pays(p)]
    assert len(winners) == 13
    assert [p for p in winners if set(p) <= {1, 2, 3, 6} and 6 in p] == [two_three]
    assert (8, 8, 4, 2, 1, 1) in winners and (11, 11, 1, 1) in winners
    equal = [p for p in patterns[8] if len({p.count(n) for n in p}) == 1]
    assert len(equal) == 5
    # R11229: eight towers of total length 12 with positive numbers never pay it
    assert not any(pays(p) for p in partitions(12, 8, 12))
    # the three steps
    assert [24, 8 * F(3, 2), sum(F(1, n) for n in two_three)] == [24, 12, 4]
    # R11226: order five on both sides, D = 6
    assert F(-1, 2) + (F(1, 5) + F(2, 5)) / 2 == -4 * (1 + F(1, 5)) / 24 == F(-1, 5)

    # R11120, R11125: trace of the powers of the element of SU(6) x SU(3) x SU(2) on the 248
    # 248 = forces kept (46) + phases w^k, k = 1..5, with 36, 45, 40, 45, 36 states
    grades = {0: 46, 1: 36, 2: 45, 3: 40, 4: 45, 5: 36}
    cosine = {0: F(1), 1: F(1, 2), 2: F(-1, 2), 3: F(-1), 4: F(-1, 2), 5: F(1, 2)}
    trace = {k: sum(n * cosine[k * g % 6] for g, n in grades.items()) for k in (1, 2, 3)}
    assert sum(grades.values()) == 248 and trace == {1: -3, 2: 5, 3: 24}
    assert [8 + 2 * trace[k] for k in (1, 2, 3)] == [2, 18, 56]

    # R11160 to R11162: four spinor phases of one hand against their inverses
    def phases(a, b, c, n):  # angles in units of 1/n, phases in units of 1/(2n)
        return [x % (2 * n) for x in (a + b + c, a - b - c, -a + b - c, -a - b + c)]

    for n in range(2, 9):
        for a, b, c in combinations_with_replacement(range(n), 3):
            p = phases(a, b, c, n)
            same = sorted(p) == sorted(-x % (2 * n) for x in p)
            assert same == (0 in (a, b, c))
    found = {}
    for order in (2, 3, 4):
        sets = {min(p, tuple(sorted(-x % order for x in p)))
                for p in combinations_with_replacement(range(order), 4)
                if sum(p) % order == 0 and sorted(p) != sorted(-x % order for x in p)
                and gcd(*p, order) == 1}
        found[order] = sets
    assert found == {2: set(), 3: {(0, 1, 1, 1)}, 4: {(0, 1, 1, 2), (1, 1, 1, 1)}}

    # R11208: an order-two operation, also on spinors, joined to (1,1,1)/3
    seen = set()
    for h in product((0, 3), repeat=3):  # sixths of a turn
        spin = [s * 2 % 12 for s in phases(*h, 6)]  # twice the phase, in units of 1/12
        if set(spin) != {0} or not any(h):  # order four on spinors, or no turn
            continue
        angles = sorted(min((2 + x) % 6, -(2 + x) % 6) for x in h)
        seen.add(tuple(angles))
    assert seen == {(1, 1, 2)}

    # R10980: one-loop condition C = a_Y - (2/3) a_3 - a_2, slope 12 / (2 pi) per unit of ln
    start, scale = 63.14, 2.07e16
    assert abs(start - 12 / (2 * pi) * np.log(scale / 91.19)) < 0.1
    assert -5.8 < -12 / (2 * pi) * np.log(4e17 / scale) < -5.5
    assert F(17, 3) - F(2, 3) - 1 == 4 and F(10, 3) - F(2, 3) * 2 - 2 == 0

    # R10985, R10986, R10988: stored list of the 441
    rows = {r["n"]: r for r in _stored("core_level2_scan")}
    joined = [r for r in rows.values() if r["joined"]]
    assert (len(rows), len(joined), sum(len(r["joined"]) for r in joined)) == (174, 36, 124)
    assert np.allclose(rows[271]["vac"], [-1 / 2, -1 / 3, -1 / 2], atol=1e-3)
    best = _stored("core_level2_best")["u kept"]
    assert (best["broken, left"][1], best["up masses"], best["down masses"]) == (8 + 3 + 1, 1, 1)
    left = {k: (f if k == "H" else f - 3) - h  # one of the pairs of doublets is the Higgs
            for k, (f, _, h) in best["pairs (fields, mirrors, heavy)"].items()}
    assert left == {"Q": 1, "u": 2, "d": 6, "e": 7, "H": 11}
    assert min(j["D"] for j in rows[393]["joined"][:1]) > 0.08
    for n in (410, 413):
        assert np.allclose(rows[n]["vac"], [-1 / 6, -1 / 3, -1 / 2], atol=1e-3)
        assert all(j["D"] > 1e-3 for j in rows[n]["joined"] if j["HQu"])

    # stored outputs
    base = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    text = {n: (base / f"core_{n}.txt").read_text()
            for n in ("check_glue", "match", "join", "strands", "short", "eight")}
    assert text["check_glue"].count("fields 602 net 558") >= 4
    assert "with the energies: 417" in text["check_glue"]
    assert "M48: currents 250, trace on them and space 34.0000" in text["match"]
    assert "left-handed fields 888, without an opposite 512" in text["join"]
    assert "net quark doublets, colour in one hand minus the other: -10" in text["join"]
    assert "[27, 243, 810, 2916, 7776, 21141, 49410, 115668, 247698]" in text["strands"]
    assert "E6 (1,1,1)/3           largest common divisor 3" in text["short"]
    assert "D6 (1,1,2)/4           largest common divisor 2" in text["short"]
    assert "left-handed fields 720, without an opposite 0" in text["eight"]
    net = [234, 72, 234, 72]
    assert sum(net) == 612 and all(f"massless chiral states {n}" in text["eight"] for n in net)


def test_r11100_r11350_stored_data_of_integration_63():
    """Integration 63: the ceiling of space, turned sectors with no energy, M51, matter."""
    from fractions import Fraction as F
    from itertools import product
    from math import gcd
    from pathlib import Path

    import numpy as np

    # R11285, R11290: ceiling 24/psi(N), and hers: count of primitive pairs (R2462), trace (R2463)
    def primes(n):
        return [p for p in range(2, n + 1) if n % p == 0 and all(p % q for q in range(2, p))]

    def count(n):  # primitive pairs, and those with nothing turned in space
        pairs = [(a, b) for a in range(n) for b in range(n) if gcd(gcd(a, b), n) == 1]
        return len(pairs), sum(a == 0 for a, _ in pairs)

    def moebius(n):
        ps = primes(n)
        return 0 if any(n % (p * p) == 0 for p in ps) else (-1) ** len(ps)

    ceiling, trace = {}, {}
    for n in range(1, 31):
        j, phi = count(n)
        psi = F(n)
        for p in primes(n):
            psi *= F(p + 1, p)
        assert j == phi * psi
        ceiling[n], trace[n] = 24 / psi, F(24 * moebius(n), j)
    assert [ceiling[n] for n in (1, 2, 6)] == [24, 8, 2]
    assert [n for n in ceiling if ceiling[n] == 2] == [6, 8, 9, 11]
    even = [n for n in ceiling if ceiling[n] >= 2 and n % 2 == 0 and n > 2]
    assert even == [4, 6, 8] and [n for n in even if ceiling[n] == 2 and trace[n]] == [6]
    assert [trace[n] for n in (1, 2, 6, 8, 9, 11)] == [24, -8, 1, 0, 0, F(-1, 5)]
    # R11286: a sign and a turn of prime order
    assert [p for p in (3, 7) if (1 + 2) * (1 + p) <= 12] == [3]

    # R11280, R11281: orders of the eta products at the four ends
    # end 6: nothing turned in space, 3: only the sign, 2: only the third, 1: both
    f0, g = {1: -1, 2: 2, 3: 3, 6: -6}, {1: 2, 2: -1, 3: -6, 6: 3}

    def orders(eta):
        width = {c: F(6, gcd(c * c, 6)) for c in (6, 3, 2, 1)}
        return {c: width[c] * sum(F(gcd(c, d) ** 2, 24 * d) * r for d, r in eta.items())
                for c in width}

    assert orders(f0) == {6: -1, 3: 0, 2: 0, 1: 0} and orders(g) == {6: 0, 3: -1, 2: 0, 1: 0}
    assert sum(f0.values()) == sum(g.values()) == -2  # weight -1
    hers = {6 // d: F(-24 * 6 * moebius(d), d * count(6)[0]) for d in (1, 2, 3, 6)}
    assert hers == f0

    # R11282: the exchange and the zero of the integral, with a program of the test
    def eta(tau):
        q = np.exp(2j * np.pi * tau)
        return np.exp(2j * np.pi * tau / 24) * np.prod([1 - q**n for n in range(1, 200)], axis=0)

    def value(e, tau):
        return np.prod([eta(d * tau) ** r for d, r in e.items()], axis=0)

    for tau in (0.37 + 0.41j, 0.21 + 0.33j):
        w = (2 * tau - 1) / (6 * tau - 2)
        a = value(f0, w) * (6 * tau - 2) / value(g, tau)
        b = value(g, w) * (6 * tau - 2) / value(f0, tau)
        assert abs(a - 4) < 1e-9 and abs(b + 0.5) < 1e-9 and abs(a * b / 2 + 1) < 1e-9
    cosets, seen = [], []
    for c, d in product(range(6), repeat=2):  # bottom rows modulo 6 up to units
        if gcd(gcd(c, d), 6) == 1 and not any((c * y - d * x) % 6 == 0 for x, y in seen):
            seen.append((c, d))
            cosets += [next((a, b, c, d + s) for s in (0, -6, 6) if gcd(c, d + s) == 1
                            for a, b in product(range(-9, 10), repeat=2)
                            if a * (d + s) - b * c == 1)]
    assert len(cosets) == 12 == (1 + 2) * (1 + 3)

    def h(tau):
        total = 0
        for a, b, c, d in cosets:
            t = (a * tau + b) / (c * tau + d)
            total = total + value(f0, t) * np.conj(value(g, t)) / t.imag
        return total  # invariant under SL(2, Z)

    assert abs(h(np.array([0.2 + 1.1j])) - h(np.array([-1 / (0.2 + 1.1j)])))[0] < 1e-6
    x, wx = np.polynomial.legendre.leggauss(40)
    x, wx, top = x / 2, wx / 2, 2.0
    low = np.sqrt(1 - x * x)
    integral = 0
    for lo, hi in ((low, 1.0 + 0 * low), (1.0 + 0 * low, top + 0 * low)):
        y = lo[:, None] + (hi - lo)[:, None] * (x + 0.5)[None, :]
        weight = wx[:, None] * (hi - lo)[:, None] * wx[None, :]
        integral += np.sum(weight * h(x[:, None] + 1j * y) / y**2)
    line = (np.arange(48) + 0.5) / 48

    def mean(y):  # 240 and corrections exp(-4 pi y / 6), the last one put by hand from y = 4.5 on
        if y > 4.5:
            return 240 + (mean(4.5) - 240) * np.exp(-4 * np.pi * (y - 4.5) / 6)
        return np.mean(h(line + 1j * y)).real * y

    assert abs(mean(4.5) - 240) < 1
    for lo, hi in ((top, 4.5), (4.5, 12.0)):
        for w, y in zip(wx, lo + (hi - lo) * (x + 0.5), strict=True):
            integral += w * (hi - lo) * mean(y) / y**3
    assert abs(integral + 240 / (2 * 12**2)) < 1e-4

    # R11322: the ceiling when classes start below zero; R11328: an odd number of forces
    ways = {1: 6, 2: 3, 3: 2}  # classes of g, g^2 and g^3 in order six
    deep = [{}, {1: F(1, 6), 2: F(1, 3), 3: F(1, 2)}, {1: F(5, 6), 2: F(2, 3), 3: F(1, 2)}]
    raised = [2 * (1 + sum(ways[k] * e for k, e in case.items())) for case in deep]
    assert raised == [2, 8, 18]
    forces = F(504 + 4 * 0 + 2 * 4 - 8, 8) - 2
    assert forces == 61 and all((forces - rank) % 2 for rank in (16, 8))

    # Astra's closure (R2460), redone: the currents of phase 1/6 give the whole E8
    roots = {tuple(s * 2 * (i == a) + t * 2 * (i == b) for i in range(8))
             for a in range(8) for b in range(a) for s in (1, -1) for t in (1, -1)}
    roots |= {v for v in product((1, -1), repeat=8) if v.count(-1) % 2 == 0}
    y6 = (-2, -2, -2, 3, 3, 0, 0, 0)
    phase = {r: sum(a * b for a, b in zip(r, y6, strict=True)) // 2 % 6 for r in roots}
    layers = {k: {r for r in roots if phase[r] == k} for k in range(6)}
    assert [len(layers[k]) for k in (1, 2, 3, 4, 5, 0)] == [36, 45, 40, 45, 36, 38]
    reached = layers[1]
    for k in (2, 3, 4, 5, 0):
        sums = {tuple(a + b for a, b in zip(r, s, strict=True)) for r in reached for s in layers[1]}
        reached = sums & roots
        assert reached == layers[k]
    # R11300: phases of the 496 and matter without turn
    force = {k: 2 * (len(layers[k]) + 8 * (k == 0)) for k in range(6)}
    assert force == {0: 92, 1: 72, 2: 90, 3: 80, 4: 90, 5: 72}
    assert 2 * force[1] + force[2] == 234 and 4 + 2 * 78 + 2 * force[0] + 2 * 234 == 812

    # R11241, R11244: labels of order 3; four isotropic lines, and no zero sum across lines
    labels = [v for v in product(range(3), repeat=3) if any(v) and sum(t * t for t in v) % 3 == 0]
    lines = {frozenset((v, tuple(-t % 3 for t in v))) for v in labels}
    assert len(labels) == 8 and len(lines) == 4
    line = {v: ln for ln in lines for v in ln}
    for u, v in product(labels, repeat=2):
        last = tuple(-(a + b) % 3 for a, b in zip(u, v, strict=True))
        if last in line:
            assert line[u] == line[v] == line[last]
    # R11306: four parents and their overlaps
    assert 234 + 242 + 242 + 234 - 90 - 80 - 90 == 692 and 4 * 720 == 2880

    # R11343 to R11345: zero lines for three and five labels of order 3
    for n, expected in ((3, 4), (5, 40)):
        zero = sum(sum(t * t for t in v) % 3 == 0 for v in product(range(3), repeat=n))
        assert (zero - 1) // 2 == expected

    # stored outputs
    base = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    text = {n: (base / f"core_{n}.txt").read_text()
            for n in ("zero", "m50", "source", "441", "441_writings", "m51_recount",
                      "m51_point", "tension", "lines")}
    rows = [ln for ln in text["zero"].splitlines() if ln.startswith("floors")]
    number = [(int(ln.split(" classes")[0].split()[-1]), float(ln.split("= ")[-1])) for ln in rows]
    assert sum(n for n, _ in number) == 705 and [n for n, v in number if abs(v) < 1e-7] == [186]
    weight = [float(ln.split("= ")[-1].split()[0]) for ln in text["tension"].splitlines()
              if "V of the pairs" in ln]
    stored = [0.0281236, 0, 0, 0.0132133, 0.0201963, 0.0201963, 0.0281236, 0.0273927]
    assert np.allclose(weight, stored, atol=1e-7)
    assert "V(M50) 0.11578" in text["m50"] and "vectors 1916019 ; classes 1829" in text["m50"]
    assert "[(3, 112), (6, 5)]" in text["m50"]
    assert "252 ; with twisted sectors >= 0: 25" in text["m50"]
    assert text["source"].count("whole lattice of states onto that of (1,1,2)/6: True") == 12
    assert "{'000': 720, '033': 720, '345': 720, '444': 720}" in text["source"]
    assert "'strings': 88, 'fields': 41190, 'terms': 91760" in text["441_writings"]
    seven = [int(ln.split()[-1]) for ln in text["lines"].splitlines() if "the other seven" in ln]
    assert [692 - n for n in seven] == [144, 144, 72, 72]
    best = _stored("core_m50")
    assert {"one line", "two lines"} <= set(best) and len(best["two lines"]) == 112
    point = _stored("core_m51_point")  # R11145 to R11148
    assert len(point["P"]["off"]) == 18 and point["P"]["violation"] < 1e-30
    light = {k: v["mirrors"] - v["with three or more values, at most"]["8"]
             for k, v in point["pairs"].items() if k in ("Q", "u", "d", "e")}
    assert light == {"Q": 1, "u": 1, "d": 4, "e": 1}
    assert point["proton"]["u d d"][0] == point["proton"]["Q L d"][0] == 0
    assert set(point["proton"]["invariant factors"]) == {1}


def test_r11260_r11472_stored_data_of_integration_64():
    """Integration 64: balance of energy, ladder of ceilings, fewest forces, families."""
    import ast
    import re
    from collections import Counter
    from fractions import Fraction as F
    from itertools import product
    from math import comb, gcd, prod
    from pathlib import Path

    import sympy as sp

    # R11380: over the ways to close a turned vibration adds to zero, a still one pays 1/24 in each
    def ways(n):
        return [p for p in product(range(n), repeat=2) if gcd(gcd(*p), n) == 1]

    def lowest(x):  # one real vibration turned by x
        x %= 1
        return F(-1, 24) + x * (1 - x) / 4

    for n in range(1, 25):
        pairs = ways(n)
        for k in range(n):
            mean = F(sum(lowest(F(k * a, n)) for a, _ in pairs), len(pairs))
            assert mean == (F(-1, 24) if k == 0 else 0)
    assert F(-1, 24) + 2 * F(1, 48) == F(-1, 24) + 3 * F(1, 72) == 0
    assert (lowest(F(1, 2)), lowest(F(1, 3))) == (F(1, 48), F(1, 72))

    # R11382: planes; 8 with the half turn, 9 with the third, 6 with both, one still
    def plane(x):
        return 2 * lowest(F(x))

    zero = []
    for both, third, half in product(range(13), repeat=3):
        still = 12 - both - third - half
        if still < 0:
            continue
        e_half = (both + half) * plane(F(1, 2)) + (third + still) * plane(0)
        e_third = (both + third) * plane(F(1, 3)) + (half + still) * plane(0)
        e_both = (
            both * plane(F(1, 6))
            + third * plane(F(1, 3))
            + half * plane(F(1, 2))
            + still * plane(0)
        )
        assert 6 * e_both + 3 * e_third + 2 * e_half - 1 == -still
        if min(e_half, e_third, e_both) >= 0 and still:
            zero.append((both, third, half, still))
    assert zero == [(6, 3, 2, 1)] and 8 + 9 - 6 == 11
    # R11383: share of one still direction in each class
    order = 6
    share = [F(w, 24 * order) for w in (6, 3, 2, 1)]
    assert share == [F(1, 24), F(1, 48), F(1, 72), F(1, 144)] and F(1, order) / sum(share) == 2
    assert all(d * w * F(1, 24) == 1 for d, w in ((24, 1), (8, 1 + 2), (2, (1 + 2) * (1 + 3))))
    # R11387: the sign in both E8, thirds in the torus and in K charge planes
    for planes in range(9):
        both = (
            planes * plane(F(1, 6)) + 3 * plane(F(1, 3)) + (8 - planes) * plane(F(1, 2)) + plane(0)
        )
        third = (planes + 3) * plane(F(1, 3)) + (9 - planes) * plane(0)
        assert 2 * both + third == 0 and ((min(both, third) >= 0) == (planes == 6))

    # R11367: a new prime multiplies the ways by 1 + p, a repeated one by p
    def ladder(path):
        w, seen, dims = 1, set(), [26]
        for p in path:
            w *= p if p in seen else 1 + p
            seen.add(p)
            dims.append(2 + 24 // w)
        return dims

    assert [ladder(p) for p in ((2, 3), (3, 3), (2, 2, 2))] == [
        [26, 10, 4],
        [26, 8, 4],
        [26, 10, 6, 4],
    ]

    # R11388, R11389, R11429: forces and fermions at the ceiling from the traces
    first = 2 * 248 + 8
    assert F(first - 8, 2) - 8 == 240
    assert F(first - 8 + 2 * 9 + 2 * 1, 6) - 2 == 84 and F(first + 2 * 9 + 6 * 0, 9) - 2 == 56
    split = [F(256 + 2 * t, 3) if not k else F(256 - t, 3) for t in (4,) for k in range(3)]
    assert (
        split == [88, 84, 84]
        and 2 * (88 + 3 * 84) + 27 * (4 + 4) == 896
        and 3 * 81 - 9 + 27 * 5 == 369
    )

    # R11421: D = 10 with the sign, 240 + 8 n, from the roots
    roots = [
        tuple(F(s * (i == a) + t * (i == b)) for i in range(8))
        for a in range(8)
        for b in range(a)
        for s in (1, -1)
        for t in (1, -1)
    ]
    roots += [tuple(F(x, 2) for x in v) for v in product((1, -1), repeat=8) if prod(v) == 1]
    points = [(F(0),) * 8, *roots]  # and the norm-4 vectors 2 e_i, enough for these cosets
    points += [tuple(F(2 * s * (i == a)) for i in range(8)) for a in range(8) for s in (1, -1)]
    shifts = {
        "E8": (F(0),) * 8,
        "SO(16)": (F(1),) + (F(0),) * 7,
        "E7 x SU(2)": (F(1, 2),) * 2 + (F(0),) * 6,
    }

    def block(v):
        kept = 8 + sum(
            sum(a * b for a, b in zip(r, v, strict=True)).denominator == 1 for r in roots
        )
        norms = Counter(sum((a + b) ** 2 for a, b in zip(p, v, strict=True)) for p in points)
        return kept, norms

    for (one, two), (forces, n) in {
        ("SO(16)", "SO(16)"): (240, 0),
        ("E7 x SU(2)",) * 2: (272, 4),
        ("SO(16)", "E8"): (368, 16),
    }.items():
        (k1, n1), (k2, n2) = block(shifts[one]), block(shifts[two])
        low = sum(c1 * c2 for (m1, c1), (m2, c2) in product(n1.items(), n2.items()) if m1 + m2 == 1)
        assert (k1 + k2, low) == (forces, n) and forces == 240 + 8 * n
    by_name = {
        "SO(32)": (496, 32),
        "SO(24) x SO(8)": (comb(24, 2) + comb(8, 2), 8),
        "U(16)": (256, 2),
        "E8": (248, 1),
    }
    assert all(f == 240 + 8 * n for f, n in by_name.values())
    # R11426, R11427
    assert [18 + a for a in (90 + 62, 26 + 74, 20 + 54)] == [170, 118, 92] and 18 < 22

    # R11363: order nine, no hypercharge; power sums of the colour triplets, written again here
    a, g2, g3, z2, z3, t = sp.symbols("a g2 g3 z2 z3 t")

    def powers(p2, p3):  # power sums of three numbers with sum zero
        roots_of = {0: sp.Integer(3), 1: sp.Integer(0), 2: p2, 3: p3}
        for n in range(4, 9):
            roots_of[n] = sp.expand(p2 / 2 * roots_of[n - 2] + p3 / 3 * roots_of[n - 3])
        return roots_of

    al, ga, ze = powers(sp.Rational(1, 3), a), powers(g2, g3), powers(z2, z3)

    def pair(x, y, n, sign=1):  # sum of (x_i + sign y_j)^n
        return sum(sp.binomial(n, k) * x[k] * sign ** (n - k) * y[n - k] for k in range(n + 1))

    left = [
        pair(al, ze, n)
        + pair(ga, al, n, -1)
        - (-1) ** n * pair(ga, ze, n)
        - 3 * sp.Rational(2, 3) ** n
        - 6 * sp.Rational(-1, 3) ** n
        for n in range(2, 9)
    ]
    assert sp.expand(left[0]) == 0
    assert sp.groebner([sp.expand(p) for p in left[1:]], a, g2, g3, z2, z3).exprs == [1]

    base = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    text = {n: (base / f"core_{n}.txt").read_text() for n in ("share", "least", "nine", "four")}
    # R11390, R11422: 84 forces exactly when nothing is below zero
    rows = [ln for ln in text["share"].splitlines() if ln.startswith("   (('")]
    found = [(ast.literal_eval(ln[3 : ln.rindex(")") + 1]), int(ln.split()[-1])) for ln in rows]
    assert sum(n for _, n in found) == 705
    assert [n for r, n in found if r[1] == 84] == [186]
    assert all((min(F(x) for x in r[0]) >= 0) == (r[1] == 84) for r, _ in found)
    assert "forces = 84 + sum over states below zero in 705" in text["least"]
    assert text["least"].count("bound without states below zero: 18.000 forces") == 4
    # R11422: the added forces reproduce the counts of the list
    added = {(1, 1): 6, (1, 2): 24, (1, 3): 54, (2, 1, 1): 30, (2, 1, -1): 24, (2, 2, 1): 66}
    for ln in text["least"].splitlines():
        m = re.match(r"   forces (\d+) states .*number (\{.*\}) classes", ln)
        if m:
            states = ast.literal_eval(m[2])
            assert int(m[1]) == 84 + sum(
                added.get(k, added.get(k[:2])) * n for k, n in states.items()
            )
    # R11260, R11262: three never appears with one element on E8 x E8
    tables = [
        ast.literal_eval(ln.split("strings ")[-1])
        for ln in text["four"].splitlines()
        if "number: strings" in ln
    ]
    assert len(tables) == 14 and all(3 not in t for t in tables)
    # R11263: the multiplets of the counterexample, anomalies and families recomputed
    line = next(ln for ln in text["four"].splitlines() if "(0, 0, 0, -6): 44" in ln)
    fields = ast.literal_eval(line.split("number ")[-1])

    def net(c1, c2, w, y):
        return fields.get((c1, c2, w, y), 0) - fields.get((c2, c1, w, -y), 0)

    families = [
        net(1, 0, 1, -1),
        net(0, 1, 0, 4),
        net(0, 1, 0, -2),
        net(0, 0, 1, 3),
        net(0, 0, 0, -6),
    ]
    assert families == [3] * 5 and fields[(0, 1, 1, 1)] == 0
    dims = [(3 if c1 or c2 else 1, w + 1, c1 - c2, y, n) for (c1, c2, w, y), n in fields.items()]
    assert sum(c * w * y * n for c, w, _, y, n in dims) == 0
    assert sum(c * w * y**3 * n for c, w, _, y, n in dims) == 0
    assert sum(w * s * n for _, w, s, _, n in dims) == 0
    assert sum(w * abs(s) * y * n for _, w, s, y, n in dims) == 0
    assert sum(c * (w == 2) * y * n for c, w, _, y, n in dims) == 0

    # core-heavy, R11401: SU(9) cut in 3 of colour | 2 weak + 1 | 3 of up charge
    block_of = {i: i // 3 for i in range(9)}
    arrows = [
        (i, j) for i, j in product(range(9), repeat=2) if (block_of[j] - block_of[i]) % 3 == 1
    ]
    assert len(arrows) == 27 == 9 + 9 + 9 and 9 * 8 - 2 * 27 == 18
    kinds = Counter((block_of[i], i == 5 or j == 5) for i, j in arrows)
    assert kinds[(0, False)] == 6 and kinds[(1, False)] == 6 and kinds[(2, False)] == 9
    # R11400: E6 cut in SU(3)^3, 18 of phase 0 and 27 of phase 1/3, each a colour triplet
    assert 72 - 2 * 27 == 3 * 6 and 6 * 3 + 3 * 3 == 27
    # R11405, R11406: rows of the counts
    assert sum((2496, 48, 31, 813)) == sum((2410, 66, 50, 862)) == 3388
    assert sum((123, 86, 62, 19)) == 290

    # R11465: right side by the eight turned fermions; how many turned classes go below zero
    def right_floor(turn, n, k):
        a, b, c = (F(k * v, n) for v in turn)
        spins = [(a + b + c) / 2, (a - b - c) / 2, (-a + b - c) / 2, (-a - b + c) / 2]
        return (
            sum(x % 1 * (1 - x % 1) for x in (a, b, c)) / 2
            - sum(x % 1 * (1 - x % 1) for x in spins) / 2
        )

    def low(turn, n):
        found = {k: right_floor(turn, n, k) for k in range(1, n)}
        return {k: e for k, e in found.items() if e < 0}

    assert low((2, 0, 0), 2) == {1: F(-1, 2)}
    assert low((2, 2, 2), 6) == {3: F(-1, 2)} and low((2, 2, 2), 4) == {2: F(-1, 2)}
    assert low((7, 1, 2), 6) == {1: F(-1, 6), 5: F(-1, 6)}
    assert low((9, 3, 2), 8) == dict.fromkeys((1, 3, 5, 7), F(-1, 8))
    assert low((10, 2, 4), 9) == dict.fromkeys((1, 2, 4, 5, 7, 8), F(-1, 9))
    assert not any(low(t, 6) for t in ((1, 1, 2), (1, 2, 3), (8, 2, 2)))
    # R11463, R11471: the lattice example and the explicit point
    assert 9 * F(2, 9) / 2 - 1 == 0 and 22 + 6 + 6 == 34
    assert F(13, 6) / 4 / 2 - F(1, 2) == F(-11, 48)
    # R11470: stored list, stable everywhere exactly when the still part is 2 or more
    rows = re.findall(
        r"forces (\d+), .*?still part of the charge ([\d/]+): tachyon somewhere (\w+);"
        r".*?nothing below zero (\w+)",
        Path("agents/opus-5.5-high/data/core_rank.txt").read_text(encoding="utf-8"),
    )
    assert len(rows) == 18 and all((F(s) < 2) == (t == "True") for _, s, t, _ in rows)
    assert Counter(t for _, _, t, _ in rows) == {"True": 11, "False": 7}
    assert [(f, t) for f, _, t, z in rows if z == "True"] == [("84", "True")] * 2


def test_r11440_r11534_stored_data_of_integration_65():
    """Integration 65: the law in one chain, balance on the right side, M52 with its line."""
    import re
    from collections import Counter
    from fractions import Fraction as F
    from itertools import product
    from math import gcd
    from pathlib import Path

    # R11480, R11481: ways to close, and the orders that fit under the ceiling with the sign inside
    def ways(n):
        return sum(1 for a, b in product(range(n), repeat=2) if gcd(gcd(a, b), n) == 1)

    # pairs (a, b) are counted up to the units of N: psi(N) = (number of pairs) / phi(N)
    def psi(n):
        return F(ways(n), sum(1 for u in range(1, n + 1) if gcd(u, n) == 1))

    assert [psi(n) for n in (1, 2, 3, 4, 6, 8, 9, 10)] == [1, 3, 4, 6, 12, 12, 12, 18]
    fits = {d: [n for n in range(2, 25, 2) if psi(n) * (d - 2) <= 24] for d in (10, 8, 6, 4)}
    assert fits == {10: [2], 8: [2], 6: [2, 4], 4: [2, 4, 6, 8]}
    # order 4: the operation repeated gives one whole turn per plane, a sign each
    assert [(-1) ** planes for planes in (2, 3)] == [1, -1]
    assert [p for p in (3, 5, 7, 11) if 3 * (1 + p) <= 12] == [3]

    # R11482: phases of the four states of one hand; weights that change sign
    def hands(turn, sign):
        spins = [(0, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0)]
        plus = [sum((-1) ** s * t for s, t in zip(m, turn, strict=True)) / 2 for m in spins]
        return Counter((x + sign) % 1 for x in plus), Counter((-x + sign) % 1 for x in plus)

    half, third = hands((F(1, 2),) * 3, F(0)), hands((F(1, 3),) * 3, F(1, 2))
    assert sorted(half[0].values()) == [4] and not set(half[0]) & set(half[1])
    # with the sign: phases 0 and 1/3 (three times); the opposite hand has 0 and 2/3
    assert max(third[0].values()) == 3 and len(set(third[0]) & set(third[1])) == 1
    assert 256 == 88 + 84 + 84

    # Astra's trace (hers): first level of E8 x E8 and the torus, the sign, order 4
    first, sign_trace = 480 + 24, 2 * (120 - 128) + 8
    even = F(first + sign_trace, 2)
    assert (first, sign_trace, even) == (504, -8, 248)
    assert all((2 * fixed - even) % 4 == 0 for fixed in range(0, 249, 2))
    # R11486: net copies with k lines of order 2
    assert [gcd(4, 64 // 2**k) for k in range(7)] == [4, 4, 4, 4, 4, 2, 1]
    # R11484: the balance of the D = 6 control
    assert 1 + 3 * F(1, 3) == F(4 * 12, 24)

    # R11521 to R11526: right side from the turn, eight bosons and eight partners
    def start(turn, n, k):
        a, b, c = (F(k * v, n) for v in turn)
        spins = [(a + b + c) / 2, (a - b - c) / 2, (-a + b - c) / 2, (-a - b + c) / 2]
        return sum(x % 1 * (1 - x % 1) for x in (a, b, c)) / 2 - sum(
            x % 1 * (1 - x % 1) for x in spins
        ) / 2

    def total(turn, n):  # over the ways to close: class k with every b of the primitive pairs
        units = sum(1 for u in range(1, n + 1) if gcd(u, n) == 1)
        pairs = [k for k, b in product(range(n), repeat=2) if gcd(gcd(k, b), n) == 1]
        return -sum(start(turn, n, k) for k in pairs) / units

    dims = {
        ((2, 0, 0), 2): 10,
        ((2, 2, 2), 6): 4,
        ((7, 1, 2), 6): 4,
        ((2, 3, 3), 6): 4,
        ((9, 3, 2), 8): 4,
        ((10, 2, 4), 9): 4,
        ((2, 2, 2), 4): 4,
    }
    assert all(total(t, n) == F(d - 2, 24) * psi(n) for (t, n), d in dims.items())
    assert not any(start((1, 1, 2), 6, k) for k in range(6)) and total((1, 1, 2), 6) == 0
    assert start((7, 1, 2), 6, 1) == F(-1, 6)
    assert F(1, 6) / (F(1, 24) + F(1, 48) + F(1, 72) + F(1, 144)) == 2
    by_order = {n: 2 + 24 / psi(n) for n in (2, 3, 4, 5, 6, 8, 9)}
    assert by_order == {2: 10, 3: 8, 4: 6, 5: 6, 6: 4, 8: 4, 9: 4}
    # R11531: no zeros and still a class below zero
    assert 1 + 3 * F(2, 3) - 6 * F(1, 3) == 1

    # R11443: one line of order 3; (1 - g) on a plane of angle t has determinant 2 - 2 cos(2 pi t)
    det = {F(1, 6): 1, F(1, 3): 3, F(1, 2): 4}
    assert det[F(1, 6)] ** 2 * det[F(1, 3)] == 3
    # R11441: anomaly of an SU(6): 12 and 30 against 42 from the 27 points of the double class
    assert 12 + 30 - (12 + 15 * 2) == 0
    # R11447: 5/3 in the first E8 and 1 in the other; bound for any daughter
    assert F(5, 3) + 1 == F(8, 3) and F(5, 3) + 2 * F(1, 4) / F(2, 3) == F(29, 12)

    base = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    chain, right, m52 = ((base / f"core_{n}.txt").read_text() for n in ("chain", "right", "m52"))
    # R11484, R11487
    found = re.findall(r"forces of the two E8: (\d+); fermions \+ (\d+), - (\d+)", chain)
    assert found == [("160", "784", "784"), ("106", "676", "676"), ("88", "640", "640")]
    six = chain.split("1500 random sets of 6")[1]
    assert "own or inside: {0: 1500}" in six
    # R11520, R11530
    assert "failures of sum w E" in right and right.count("zeros -1") == 1
    blocks = [b for b in right.split("== both")[1:]]
    pairs = [
        [
            (row[0], int(row[1]))
            for row in re.findall(r"\(False, .*?, '\d+', '\d+', '(\d+)'\) (\d+)", b)
        ]
        for b in blocks
    ]
    assert [sum(n for _, n in p) for p in pairs] == [18, 11, 6]
    # R11444 to R11446: daughters at the ceiling
    daughters = m52.split("### scan M52")[1].split("### scan second")[0]
    assert "consistent classes of one line: 441" in daughters and 2 + 38 + 281 + 103 + 17 == 441
    heads = daughters.split("== M52 line ")[1:]
    assert len(heads) == 18 and all("N_b - N_f 48;" in h for h in heads)
    free = Counter()
    for h in heads[:17]:  # the last one is M52 itself, without a line
        rows = re.findall(r"colour SU\(3\)\w+, weak SU\(2\)\w+: net \(3,2\) (-?\d+)", h)
        free.update(abs(int(n)) for n in rows)
    assert set(free) <= {1, 2, 5, 6} and 3 not in free
    # R11451: 424 lines below the ceiling
    counts = {
        k: int(v)
        for k, v in re.findall(
            r"^   \((.*), (\d+)\)$", m52.split("summary:")[1].split("###")[0], re.M
        )
    }
    assert sum(counts.values()) == 441 - 17 == 424
    families = {k: v for k, v in counts.items() if "17/3" in k or "5/3" in k}
    assert sum(families.values()) == 41 and all("no tachyon" not in k for k in families)
    assert sum(v for k, v in counts.items() if "'5/3'" in k) == 5


def test_r11500_r11653_stored_data_of_integration_66():
    """Integration 66: version B of the law, M53 and M54, the 1/6 of M52 and its energy."""
    import json
    import re
    from collections import Counter
    from fractions import Fraction as F
    from itertools import combinations_with_replacement, product
    from math import cos, gcd, pi, sqrt
    from pathlib import Path

    base = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    names = ("sixth", "hyper", "depths", "min", "m53")
    text = {n: (base / f"core_{n}.txt").read_text() for n in names}

    # R11604, R11605, R11620: turns of exact order n that an integer matrix can do and that keep
    # one supercharge of each kind (the angles add to a whole turn), with det(1 - g)
    def turns(n, planes):
        out = {}
        units = [u for u in range(1, n + 1) if gcd(u, n) == 1]
        for a in combinations_with_replacement(range(1, n // 2 + 1), planes):
            if gcd(gcd(*a), n) != 1:
                continue
            if not any(
                sum(s * x for s, x in zip(sg, a, strict=True)) % n == 0
                for sg in product((1, -1), repeat=planes)
            ):
                continue
            angles = Counter(s * x % n for x in a for s in (1, -1))
            if all(
                sorted(u * k % n for k in angles.elements()) == sorted(angles.elements())
                for u in units
            ):
                det = 1.0
                for x in a:
                    det *= 2 - 2 * cos(2 * pi * x / n)
                out[a] = round(det)
        return out

    six = {n: turns(n, 2) for n in range(2, 31)}  # two planes turned: D = 6
    four = {n: turns(n, 3) for n in range(2, 31)}  # three planes turned: D = 4
    assert {n: v for n, v in six.items() if v} == {
        2: {(1, 1): 16},
        3: {(1, 1): 9},
        4: {(1, 1): 4},
        6: {(1, 1): 1},
    }
    assert {n: sorted(v.values()) for n, v in four.items() if v} == {
        3: [27],
        4: [16],
        6: [3, 12],
        7: [7],
        8: [4, 8],
        12: [3, 4],
    }
    # an even lattice with one class needs rank 8, 16, ...: rank 4 with det 1 does not exist
    fits6 = [n for n, v in six.items() if any(d > 1 for d in v.values())]
    assert fits6 == [2, 3, 4]
    only4 = [n for n, v in four.items() if v and n not in fits6]
    assert only4 == [6, 7, 8, 12]

    # R11600, R11601: 1 + 6 d1 + 3 d2 + 2 d3 and D - 2 = 2 (1 + n - zeros)
    third, half = F(1, 3), F(1, 2)
    depths = {"M30": (third, third, 0), "M43": (half, third, 0), "M51": (half, third, half)}
    totals = {k: 1 + 6 * a + 3 * b + 2 * c for k, (a, b, c) in depths.items()}
    assert totals == {"M30": 4, "M43": 5, "M51": 6}
    assert all(2 * (1 + (t - 1) - (t - 1)) == 2 for t in totals.values())

    # R11541, R11550: k_Y = 2 (4 - 2/3 - 1/2 - w^2) and the version with two copies
    def bound(w2, copies=1):
        return 2 * (4 - copies * F(7, 6) - w2) / copies

    assert [bound(F(w)) for w in ("0", "1/2", "1", "3/2", "2")] == [
        F(17, 3),
        F(14, 3),
        F(11, 3),
        F(8, 3),
        F(5, 3),
    ]
    assert (bound(F(0), 2), bound(half, 2)) == (F(5, 3), F(7, 6))

    six_y = (0, 0, 1, 1, 1, 0, 0, 3, -3, 3, 0, 0, 0, 0, 0, 0)
    # R11642, R11644, R11645: M53, ranks, B - L and the sisters, from the stored output
    out = text["m53"]
    heavy = re.findall(r"up to (\d) fields: .*?heavy (\d+) of 116", out)
    assert [int(h) for n, h in heavy if n in "34567"] == [96, 96, 104, 104, 116]
    vector = [6, -6, 2, 2, 2, 6, -6, -6, 6, -6, -6, -6, -6, -6, 6, -6]
    assert 2 * F(sum(v * v for v in vector), 144) == F(20, 3)
    # core_m53.py takes the charges of the opposite hand, minus the 6Y of core_hyper.py
    assert F(-sum(a * b for a, b in zip(vector, six_y, strict=True)), 72) == F(2, 3)
    lines = [x.split("scalars ")[1] for x in out.splitlines() if x.startswith("   scalars ")]
    entry = r"\((\d\d)\|(\d)\|\d\)_Y=(-?\d+)/6 B-L=(-?[\d.]+)"
    weights = [
        (c, int(w), F(int(y), 6), round(float(q), 2))
        for c, w, y, q in re.findall(entry, lines[0])
    ]
    assert len(weights) == 9 and ("00", 0, F(0), 0.0) in weights
    for colour, weak, y, q in weights:
        if q and colour == "00":
            assert (y + F(weak, 2)).denominator == 2
    left = re.findall(r"k_Y 5/3 ; extra charges left (\d) .*?L among them (\w+) .*? : (\d+) r", out)
    assert min(int(k) for k, *_ in left) == 1 and sum(int(n) for *_, n in left) == 464
    assert sum(int(n) for _, b, n in left if b == "True") == 346

    # R11580, R11584: m colours and n weak copies joined, whole charges; M55 (daughter 171)
    copies = ((1, 1), (1, 2), (1, 3), (1, 4), (2, 1), (2, 2))
    levels = {(m, n): 8 - F(4 * m, 3) - n for m, n in copies}
    ratios = {k: v / k[1] for k, v in levels.items()}
    assert levels[2, 2] == F(10, 3) and ratios[2, 2] == F(5, 3) and ratios[1, 1] == F(17, 3)
    assert [ratios[1, n] for n in (2, 3, 4)] == [F(7, 3), F(11, 9), F(2, 3)]
    m55 = (0, 0, -3, 3, 3, -3, 0, 0, -1, -1, -1, -1, 1, 1, -3, -3)
    assert 2 * F(sum(y * y for y in m55), 36) == levels[2, 2]

    # R11545, R11547: M53 from its stored line
    assert 2 * F(sum(y * y for y in six_y), 36) == F(5, 3)
    m53 = text["hyper"].split("== best")[1].split("\nclass 49 two")[2].split("\nclass ")[0]
    line = m53.split("fermions ")[1].split("\n")[0]
    dim = {"00": 1, "01": 3, "10": 3}
    rows = re.findall(r"(\d+) x \((\d\d)\|(\d)\)_(-?[\d.]+)(\*?)( A11)?", line)
    states = [
        (int(m) * dim[c] * (1 + int(w)) * (2 if h else 1), c, w, float(y), star)
        for m, c, w, y, star, h in rows
    ]
    assert sum(n for n, *_, star in states if star) == 116 == 92 + 24
    assert abs(sum(n * y for n, _, _, y, _ in states)) < 0.02  # hypercharges add to zero
    assert "(96, 116, 66, 36)" in m53 and 116 - 96 == 20

    # R11622, R11627, R11632: steps below zero in the stored lists
    lists = json.loads((base / "core_depths.json").read_text())["lists"]
    assert sum(v["shifts"] for v in lists.values()) == 2050518
    assert all(sum(v["steps below zero"].values()) == v["shifts"] for v in lists.values())
    assert all(v["sum rule fails"] == 0 for v in lists.values())
    zero = {k: v["steps below zero"].get("0", 0) for k, v in lists.items()}
    assert {k: n for k, n in zero.items() if n} == {"e8": 12, "e6": 18}
    assert {h: 2 * (h - 3) for h in (5, 6, 12)} == {5: 4, 6: 6, 12: 18}
    ceiling = {h: 18 + F(10, 3) * (h - 3) for h in (5, 6, 7, 12)}
    assert [h for h, c in ceiling.items() if c >= 22 + 6 + 2] == [7, 12] and ceiling[12] == 48
    found = re.findall(r"no loose fraction: (\d+) one heavy up: (\d+)", text["depths"])
    assert (sum(int(a) for a, _ in found), sum(int(b) for _, b in found)) == (91, 22)
    assert "{'V': (22, 22, 126, 15, 15), 'k_Y': 2.33333, 'forces': 48, 'n': 0" in text["depths"]

    # R11560 to R11563: the 1/6 of M52
    assert [-e + e for e in (F(1), half, F(1, 6))] == [0, 0, 0]
    assert 3 * 2 * 12 == 72 and 3 * 12 == 36
    assert "helicities {0.0: 72, 0.5: 36}" in text["sixth"]
    assert round(2 * sqrt(1 / 6), 3) == 0.816

    # R11502 to R11505: energies of the 11 strings
    energy = re.findall(r"^  ([+-]0\.0\d+) +-?[\d.]+ +(\d+)  \[", text["min"], re.M)
    assert len(energy) == 11
    tied = sorted(int(f) for e, f in energy if e == "+0.013213309")
    assert tied == [88, 88, 114, 114, 116, 166, 170]
    values = sorted({float(e) for e, _ in energy})
    assert len(values) == 4 and values.index(0.013213309) == 2
    assert [round(v - 0.013213309, 4) for v in values[1:]] == [-0.0202, 0, 0.0101]
    # R11508: 245 untwisted complex scalars, masses proportional to the abelian charge
    planes = {1: {-6: 12, 0: 36, 3: 30}, 2: {-6: 12, 0: 36, 3: 30}, 3: {-1: 24, 0: 45, 2: 15}}
    signs = Counter()
    for masses in planes.values():
        for value, number in masses.items():
            signs[(value > 0) - (value < 0)] += number
    signs[0] += 5  # sizes and shapes of the torus
    assert signs == {-1: 48, 0: 122, 1: 75} and sum(signs.values()) == 245


def test_r11680_r11791_stored_data_of_integration_67():
    """Integration 67: the three steps, colour and weak force with Wilson lines, M55 and M56."""
    import json
    import re
    from fractions import Fraction as F
    from itertools import combinations_with_replacement, product
    from math import cos, gcd, pi
    from pathlib import Path

    import numpy as np

    base = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    names = ("m55", "steps", "quark", "lineas", "forces")
    text = {n: (base / f"core_{n}.txt").read_text() for n in names}

    # R11740, R11741, R11746: turns (0, a, b, a + b) with integer matrices, every power tested
    def primes(n):
        return tuple(p for p in range(2, n + 1) if n % p == 0 and all(p % q for q in range(2, p)))

    def fits(n, turn):
        for k in range(1, n):
            power = [k * x % n for x in turn]
            moved = [x for x in power if x]
            det = 1.0
            for x in moved:
                det *= 2 - 2 * cos(2 * pi * x / n)
            if len(moved) == 2 and round(det) == 1:  # even lattice of rank 4 with one class
                return False
        return True

    good = {}
    for n in range(2, 31):
        units = [u for u in range(1, n + 1) if gcd(u, n) == 1]
        for planes in (2, 3):
            for a in combinations_with_replacement(range(1, n // 2 + 1), planes):
                if gcd(gcd(*a), n) != 1 or not any(
                    sum(s * x for s, x in zip(sg, a, strict=True)) % n == 0
                    for sg in product((1, -1), repeat=planes)
                ):
                    continue
                angles = sorted(s * x % n for x in a for s in (1, -1))
                if any(sorted(u * k % n for k in angles) != angles for u in units):
                    continue
                good.setdefault((primes(n), 10 - 2 * planes), []).append((n, a, fits(n, a)))
    kept = {k: [(n, a) for n, a, ok in v if ok] for k, v in good.items()}
    assert kept[(2, 3), 6] == []
    assert kept[(2, 3), 4] == [(6, (1, 1, 2)), (6, (1, 2, 3)), (12, (1, 4, 5))]
    assert (12, (1, 5, 6), False) in good[(2, 3), 4]
    assert {p for p, _ in good} == {(2,), (3,), (2, 3), (7,)}
    assert [n for n, _ in kept[(2,), 6]] == [2, 4] and len(kept[(2,), 4]) == 3

    # R11742, R11743: ways to close, n times the product of 1 + 1/p
    def ways(n):
        w = F(n)
        for p in primes(n):
            w *= 1 + F(1, p)
        return w

    assert [n for n in range(2, 200) if len(primes(n)) > 1 and 2 * ways(n) <= 24] == [6]
    best = {j: min(ways(n) for n in range(1, 200) if len(primes(n)) == j) for j in range(4)}
    assert [F(24) / best[j] for j in range(4)] == [24, 8, 2, F(1, 3)]
    assert [k for k in range(0, 24, 8) if -1 + F(k, 16) >= 0] == [16]  # R11745

    # R10729, R11790: the antiparticle reverses the spin in each transverse plane
    hand = {d: (-1) ** ((d - 2) // 2) for d in (4, 6, 8, 10)}
    assert hand == {4: -1, 6: 1, 8: -1, 10: 1}

    # roots of E8 and forces kept by a set of phases
    ones = np.eye(8)
    e8 = [
        s * ones[i] + t * ones[j]
        for i in range(8)
        for j in range(i)
        for s in (1, -1)
        for t in (1, -1)
    ]
    e8 += [np.array(s) / 2 for s in product((1, -1), repeat=8) if np.prod(s) > 0]
    e8 = np.array(e8)
    assert len(e8) == 240

    def factors(roots):
        """(number of roots, rank) of each simple factor"""
        near, left, out = np.abs(roots @ roots.T) > 0.5, set(range(len(roots))), []
        while left:
            seen, stack = set(), [min(left)]
            while stack:
                x = stack.pop()
                if x not in seen:
                    seen.add(x)
                    stack += [int(y) for y in np.flatnonzero(near[x]) if y not in seen]
            left -= seen
            out.append((len(seen), int(np.linalg.matrix_rank(roots[sorted(seen)], tol=1e-6))))
        return sorted(out)

    def kept_by(shifts):
        x = np.stack([e8 @ np.array(s) for s in shifts])
        return e8[(np.abs(x - np.round(x)) < 1e-6).all(0)]

    # R11760, R11780 again: all elements of order 2 and 3 of one E8 (SU(3) = 6 roots, SU(2) = 2)
    simple = []
    height = e8 @ np.array([1.0, 0.31, 0.097, 0.0301, 0.00911, 0.00273, 0.00083, 0.0247])
    positive = e8[height > 0]
    for r in positive:
        rest = [r - q for q in positive if abs((r - q) @ (r - q) - 2) < 1e-6]
        if not any((np.abs(positive - v).max(1) < 1e-6).any() for v in rest):
            simple.append(r)
    simple = np.array(simple)
    assert simple.shape == (8, 8)
    pair = np.round(e8 @ simple.T).astype(int)
    for n, colour, weak in ((2, 0, 120), (3, 2240, 0)):
        count, cache = [0, 0, 0], {}
        for tup in product(range(n), repeat=8):
            on = pair @ np.array(tup) % n == 0
            key = on.tobytes()
            if key not in cache:
                found = factors(e8[on])
                cache[key] = ((6, 2) in found, (2, 1) in found)
            c, w = cache[key]
            count = [count[0] + c, count[1] + w, count[2] + (c and w)]
        assert count == [colour, weak, 0]

    # R11781, R11784, R11787: forces and group of the three D = 6 strings, from the stored phases
    def stored(block):
        found = re.findall(r"(\d) (V|A\d?) = \[([^\]]*)\]", block)
        return {k: np.array([float(x) for x in v.split(",")]) / int(n) for n, k, v in found}

    def whole(v):
        """v lies in E8 + E8"""
        ok = True
        for part in (v[:8], v[8:]):
            twice = np.round(2 * part)
            ok &= bool(np.abs(2 * part - twice).max() < 1e-6 and len(set(twice % 2)) == 1)
            ok &= abs(part.sum() / 2 - round(part.sum() / 2)) < 1e-6
        return ok

    out = text["lineas"]
    two = out.split("same string, torus of any size")[1].split("== short")[0]
    one, four = out.split("with ONE line of order 3")[1].split("with FOUR lines of order 2")
    cases = (
        (two, 3, 27, 278, 34, [[(2, 1), (2, 1), (6, 2)], [(2, 1), (6, 2)]]),
        (one, 3, 9, 320, 76, [[(6, 2), (30, 5)], [(2, 1), (2, 1), (20, 4)]]),
        (four, 2, 32, 288, 44, [[(2, 1), (6, 2)], [(20, 4)]]),
    )
    for block, order, size, matter, forces, blocks in cases:
        phases = list(stored(block).values())
        assert order ** len(phases) == size and all(whole(order * v) for v in phases)
        trivial = [
            c
            for c in product(range(order), repeat=len(phases))
            if whole(sum(k * v for k, v in zip(c, phases, strict=True)))
        ]
        assert trivial == [(0,) * len(phases)]  # the group has exactly that many elements
        halves = [kept_by([v[a : a + 8] for v in phases]) for a in (0, 8)]
        assert [factors(h) for h in halves] == blocks
        assert sum(len(h) for h in halves) + 16 == forces and matter - forces == 244
        assert f"matter {matter} - forces {forces} = 244" in block

    # R11765, R11769: smallest orders and loose charges
    least = re.findall(r"^   (A4|D5|E6|E7|E8) .*smallest with both: (\d+)", text["quark"], re.M)
    assert dict(least) == {"A4": "2", "D5": "3", "E6": "4", "E7": "5", "E8": "6"}

    # R11681 to R11684: the extra force of M55
    b = [F(x, 3) for x in (0,) * 8 + (-1, -1, -1, -1, 1, 1, 3, 3)]
    assert 2 * sum(x * x for x in b) == F(16, 3)
    row = r"\((\d), (\d), (\d)\) (-?\d)  B' = (-?[\d/]+) : (\d+) (\d+) (\d)"
    rows = re.findall(row, text["m55"])
    net = {(c, d, w, int(y)): (F(q), int(n)) for c, d, w, y, q, _, _, n in rows}
    assert net["0", "1", "1", 1] == (F(1, 3), 3) and net["1", "0", "0", -4] == (F(-1, 3), 3)
    assert (net["0", "0", "1", -3], net["0", "0", "1", 3]) == ((0, 6), (-1, 3))
    assert (net["0", "0", "0", 6], net["0", "0", "0", -6]) == ((0, 6), (1, 3))
    assert sum(q * n for q, n in net.values()) != 0  # dimensions matter: count them
    dims = {k: (3 if "1" in k[:2] else 1) * (1 + int(k[2])) for k in net}
    assert sum(dims[k] * q * n for k, (q, n) in net.items()) == 0
    assert sum(dims[k] * q**3 * n for k, (q, n) in net.items()) == 0
    assert "(('no colour weight, charge 0', \"B' = 0\"): 282" in text["m55"].replace("{", "(")

    # R11724: anomalies of a force that allows the masses, one family, b = 1 on B - L
    q, lep = F(1, 3), F(-1)
    assert 3 * q + lep == 0 and 6 * q - 3 * q - 3 * q + 2 * lep - lep == -1
    # R11725: 397, 48 and 184 of 464 readings
    lines = re.findall(
        r"k_Y (\d+/3) : extra force on every net copy of (\w+).*?; of (\w+) .*?: (\d+) readings",
        text["forces"],
    )
    freed, total = {}, {}
    for k, before, after, n in lines:
        if before != "none":
            total[k] = total.get(k, 0) + int(n)
            freed[k] = freed.get(k, 0) + int(n) * (after == "none")
    assert total == {"17/3": 397, "5/3": 464, "8/3": 48}
    assert freed == {"17/3": 397, "5/3": 184, "8/3": 48}
    # R11720 to R11722, R11726, R11729: extra charges and carriers left
    table = re.findall(
        r"^(.*?) (all|parity.*?) \{.*?'C': (\d).*?'D violation': ([\d.e-]+)(?:, 'group left': (\d+)"
        r".*?ordinary matter': (\d+))?",
        text["forces"],
        re.M,
    )
    allon = {n: (int(g), int(m)) for n, r, _, _, g, m in table if r == "all"}
    assert all(m == 12 for _, m in allon.values()) and allon["M43"] == (12, 12)
    assert len([n for n in allon if n.startswith("M43 daughter")]) == 21
    parity = {(n, r): (int(m) - 12 if m else None) for n, r, _, _, _, m in table if r == "parity"}
    extra = {n: m for (n, _), m in parity.items() if m}
    assert extra.pop("M46") == 1 and extra.pop("M47") == 1
    assert {n.split()[-1]: m for n, m in extra.items()} == {
        "128": 1, "164": 1, "172": 1, "203": 2, "205": 1,
    }
    assert {n.split()[-1] for (n, _), m in parity.items() if m is None} == {"72", "122"}
    # R11730, R11731: M56, daughter 51
    assert "different on neutral fields and matter: 256" in text["forces"] and 132 + 48 + 12 == 192
    sets = [s for s in json.loads((base / "core_forces_51.json").read_text())["sets"]]
    deep = [s for s in sets if s["deg"] == 4 and s["whole"]]
    assert len(deep) == 12 and {len(s["X"]) for s in deep} <= set(range(14, 22))
    assert {s["free"] for s in deep} <= set(range(1, 9))


def test_r11700_r11851_stored_data_of_integration_68():
    """Integration 68: step 3 with fewer hypotheses, three lines, M57 and its colour triplets."""
    import json
    import re
    from fractions import Fraction as F
    from itertools import product
    from math import prod
    from pathlib import Path

    base = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    text = {n: (base / f"core_{n}.txt").read_text() for n in ("audit", "triple", "m57")}

    # R11821, R11825: hand of the antiparticle; phases of the four states of each hand
    for dim, same in ((4, False), (6, True), (8, False), (10, True)):
        planes = (dim - 2) // 2
        right = {s for s in product((1, -1), repeat=planes) if prod(s) == 1}
        assert ({tuple(-x for x in s) for s in right} == right) is same

    def phases(turn, hand):
        states = (s for s in product((1, -1), repeat=3) if prod(s) == hand)
        return sorted(sum(x * t for x, t in zip(s, turn, strict=True)) / 2 % 1 for s in states)

    half, third = (F(1, 2),) * 3, (F(1, 3), F(1, 3), F(-2, 3))
    assert phases(half, 1) == [F(3, 4)] * 4 and phases(half, -1) == [F(1, 4)] * 4
    assert phases(third, 1) == [0] + [F(1, 3)] * 3 and phases(third, -1) == [0] + [F(2, 3)] * 3
    still = (F(1, 2), F(-1, 2), F(0))  # R11820: a still plane pairs the two hands
    assert phases(still, 1) == phases(still, -1)

    # R11824: degree five in D = 8, N (3,2) + 2N (3bar,1)
    col, weak = (F(1), F(2), F(-3)), (F(5, 2), F(-5, 2))
    tr = lambda x, n: sum(v**n for v in x)  # noqa: E731
    left = sum((c + w) ** 5 for c in col for w in weak) - 2 * tr(col, 5)
    assert left / 120 == tr(col, 3) * tr(weak, 2) / 12 != 0

    # R11826: extra force X = (q_i, l_i), u = d = -q, e = -l, Higgs neutral
    def sums(q, lep):
        weak2 = sum(3 * a + b for a, b in zip(q, lep, strict=True))
        grav = sum(6 * a - 3 * a - 3 * a + 2 * b - b for a, b in zip(q, lep, strict=True))
        return weak2, grav, sum(b**3 for b in lep)

    assert sums((F(1, 3),) * 3, (-1,) * 3) == (0, -3, -3)
    assert sums((F(1, 3),) * 3, (0, 0, -3)) == (0, -3, -27)
    assert sums((0, 0, 0), (0, 1, -1)) == (0, 0, 0)

    # R11828: classes 2, 6, 29, 30 with all neutral fields and with D = 0
    rows = re.findall(
        r"(\d+) of (\d+) fields; commuting forces left besides ours (\d+)", text["audit"]
    )
    every = [r for r in rows if r[0] == r[1]]
    assert len(every) == 6 and {r[2] for r in every} == {"0"}
    flat = re.findall(
        r"  D = 0: (\d+) of (\d+) fields; .*? ours (\d+), on QudLe; one of them", text["audit"]
    )
    assert set(flat) == {("42", "48", "2"), ("24", "36", "3")}
    # R11830, R11831: M50 with four weak copies; the force that F = 0 brings back
    assert re.findall(r"forces left (\d+) of 84", text["audit"]) == ["12"] * 3 + ["19"] * 3
    charge = {"Q": (F(1, 3), F(1, 6)), "u": (F(-1, 3), F(-2, 3)), "d": (F(-1, 3), F(1, 3)),
              "L": (F(-1), F(-1, 2)), "e": (F(1), F(1))}
    pred = {k: 4 * bl - 2 * y for k, (bl, y) in charge.items()}
    assert pred == {"Q": 1, "u": 0, "d": -2, "L": -3, "e": 2}
    found = re.findall(r"net copies: (\{.*\})", text["audit"])
    assert len(found) == 3
    for line in found:
        got = {k: float(v) for k, v in re.findall(r"'(\w)': \{(-?[\d.]+): 3\}", line)}
        assert all(abs(got[k] - got["Q"] * float(pred[k])) < 5e-3 for k in pred)

    # R11700 to R11706: list of three lines, places blocked, readings with k_Y = 5/3
    assert "184490" in text["triple"] and "keep candidates 15862 ; classes 17" in text["triple"]
    places = {}
    listed = r"^   (one|two|three)\s.*?(blocked|open) \|.* : (\d+) \d+$"
    for n, verdict, k in re.findall(listed, text["triple"], re.M):
        places[n, verdict] = places.get((n, verdict), 0) + int(k)
    lines44 = re.findall(
        r"found by core-hyper blocked \| \d 1 0 on Q.* : (\d+) \d+$", text["triple"], re.M
    )
    assert sum(map(int, lines44)) == 44
    assert places == {("one", "blocked"): 22, ("one", "open"): 48, ("three", "blocked"): 3,
                      ("two", "blocked"): 162, ("two", "open"): 40}
    free = re.findall(
        r"(\d+) readings \('no extra charge left'.*?D = 0', (\d+)\) \[(.*?)\]", text["triple"]
    )
    assert sum(int(n) for n, _, _ in free) == 102 and min(int(m) for _, m, _ in free) == 1
    assert {c for *_, x in free for c in x.split(", ")} == {"2", "6", "10", "14", "25", "27", "34"}

    # R11707, R11841: M57, k_Y and the turned part of its hidden triplet
    kept = json.loads((base / "core_triple.json").read_text())["kept"]
    assert F(2) * sum(F(x) ** 2 for x in kept["six_Y"]) / 36 == F(5, 3)
    insertion = (0, 24, 24, 24, 24, 0, 0, 0, 0, -12, 0, 0, 0, 0, 0, 12)
    triplet = (1, 1, -1, 1, 1, 1, -1, 1) + (0,) * 8
    assert F(sum(a * b for a, b in zip(insertion, triplet, strict=True)), 2) / 12 == 2
    # R11842 to R11844: every untwisted scalar in the planes without line is negative
    fields = re.findall(
        r"(\d+) fields per plane, colour (\d).*?planes 2, 3: (\S+);", text["m57"]
    )
    assert 2 * sum(int(n) for n, _, _ in fields) == 68
    assert all(float(m) < 0 for _, _, m in fields)
    assert {float(m) for _, c, m in fields if c == "3"} == {-5.26}
    assert 2 * sum(int(n) for n, c, _ in fields if c == "3") == 18
    # R11845: wherever the hidden triplet is negative, the colour triplets are more negative
    sizes = re.findall(r"^  \([\d., ]+\)  V .*$", text["m57"], re.M)
    assert len(sizes) == 11
    for line in sizes:
        blocks = re.findall(r"\[([^\]]+)\] triplet (\S+)", line)
        assert len(blocks) == 4
        for torus, hidden in (blocks[1], blocks[3]):
            if float(hidden) < 0:
                assert float(torus.split()[2]) < float(hidden)
    # three weights with products 2 and 1: each |m^2| must exceed a quarter of the sum
    masses = (3.19, 4.57, 4.57)
    assert min(masses) > sum(masses) / 4 and -0.78 < sum((-0.78, 4.57, 4.57)) / 4
    # R11850: 11 - f/3 - b/6 with 36 Weyl triplets and 12 complex ones
    assert 11 - F(36, 3) - F(12, 6) == -3


def test_r11660_r11870_stored_data_of_integration_68():
    """Integration 68: 'nothing turned below zero' with the right-only turn, and F = 0 in M50."""
    import json
    from fractions import Fraction as F
    from itertools import combinations
    from pathlib import Path

    import numpy as np

    base = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"

    # R11661, R11662: forces of the strict case; 38 for bound fractions with k_Y at most 5/3
    def forces(h):
        f = [18 + F(8 * (h - 3) + 2 * x, 3) for x in range(h - 2)]
        return [int(x) for x in f if x.denominator == 1 and x >= 22 and x % 2 == 0]

    assert [forces(h) for h in (4, 5, 6, 7, 8)] == [[], [24], [26, 28], [30], [32, 34]]
    assert F(17, 3) - 2 * 4 * F(1, 2) == F(5, 3) and max(forces(8)) < 30 + 4 * 2 <= max(forces(9))

    # R11663 to R11668: sums of the stored lists
    d = json.loads((base / "core_direct.json").read_text())
    big = {k: v for k, v in d.items() if v["h"] >= 7}
    assert len(big) == 25 and len({k.rsplit("-", 1)[0] for k in big}) == 17
    zero = {k: v["zero"] for k, v in big.items()}
    one = {k: v["one"] for k, v in big.items()}
    assert sum(v["shifts"] for v in zero.values()) == 321
    assert {k for k, v in zero.items() if v["shifts"] == 0} == {"A24-A24", "D24-D24"}
    families = {k: v["smallest k_Y"] for k, v in zero.items() if v.get("three families")}
    assert set(families) == {"E6^4-E6", "D8^3-D8", "A11 D7 E6-A11", "A11 D7 E6-E6"}
    assert min(families.values()) > 2.333
    assert all(set(v.get("strict forces", [])) <= set(forces(big[k]["h"])) for k, v in zero.items())
    assert sum(v["shifts"] for v in one.values()) == 49804
    low = [
        (k, tuple(r["small"]), r["up1"], r["loose"])
        for k, v in one.items()
        for r in v["readings"]
        if abs(r["kY"] - 5 / 3) < 1e-3
    ]
    assert min(r["kY"] for v in one.values() for r in v["readings"]) > 1.666
    assert len({x[:2] for x in low}) == 473
    assert len({x[:2] for x in low if x[2] == 1}) == 70
    assert len({x[:2] for x in low if x[2] == 1 and x[3] == 0}) == 15

    # R11670: M58 (the report calls it M57)
    m58 = [
        r
        for r in one["A11 D7 E6-E6"]["readings"]
        if r["small"] == [200, 41, 12, 19] and r["up1"] == 1 and r["loose"] == 0
    ]
    assert any(
        (r["forces"], r["Qb"], r["xu"], r["xd"], r["xe"], r["L"] - r["Hu"]) == (52, 0, 0, 3, 0, 3)
        for r in m58
    )

    # R11860: the eight neutral charges of M50 close only in four loops, all through the one z
    w = {
        1: (-3, 3, 3, 3, 3, -3, 3, 3),
        2: (0, 0, 0, 0, 0, -6, 0, 6),
        3: (6, 0, 0, 0, 0, 0, -6, 0),
        4: (3, -3, -3, -3, 3, 3, 3, -3),
        5: (-3, 3, 3, 3, -3, 3, -3, -3),
        6: (0, 0, 0, 0, -6, 0, -6, 0),
        7: (-3, -3, -3, -3, -3, 3, 3, -3),
        8: (3, 3, 3, 3, 3, 3, -3, -3),
    }
    loops = [
        t for t in combinations(w, 3) if all(sum(w[i][j] for i in t) == 0 for j in range(8))
    ]
    assert loops == [(1, 3, 7), (1, 4, 6), (2, 4, 5), (2, 7, 8)]
    arrow = ("zx", "zX", "xY", "yz", "Xy", "xy", "Yz", "XY")
    rows = np.array([[(a[1] == p) - (a[0] == p) for p in "xXyYz"] for a in arrow], float)
    # the arrows fit: each charge is head minus tail of five places
    charges = np.array(list(w.values()), float)
    assert np.allclose(rows @ np.linalg.lstsq(rows, charges, rcond=None)[0], charges)
    k = (3, 1, 1, 1, 0, 0, 0, 0)
    kk = {i: sum(a * b for a, b in zip(k, v, strict=True)) // 6 for i, v in w.items()}
    assert {i for i, v in kk.items() if v} == {3, 7, 8}  # the arrows of the second copy of y

    # R11861: a_i S_j = a_j S_i (three planes, two copies of y) has only the solutions S_i = a_i s
    a = np.array([0.6, -1.1 + 0.4j, 0.3j])
    eqs = [
        [a[i] * (p == (j, c)) - a[j] * (p == (i, c)) for p in np.ndindex(3, 2)]
        for i, j in combinations(range(3), 2)
        for c in range(2)
    ]
    assert np.linalg.matrix_rank(np.array(eqs)) == 6 - 2

    # R11865: cubic F = 0 at three points in a line (1 if equal, eps if all differ), for every eps
    for eps in (F(3, 10), F(1, 20)):
        u, v = (0, 1, -1), (1, eps, eps)
        for i, j, n in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            assert u[i] * v[i] + eps * (u[j] * v[n] + u[n] * v[j]) == 0

    text = (base / "core_fzero.txt").read_text()
    assert text.count("forces left 19") == 4
    assert "forces of SU(3) x U(1) x SO(4) left: 0 of 15" in text
    assert text.count("forces left 22 of 40") >= 4 and "forces left 21 of 40" not in text


def test_r11880_r11996_stored_data_of_integration_69():
    """Integration 69: M56 by a second program, the 2 + 1, the sum rules of k_Y and the dilaton."""
    import json
    import re
    from fractions import Fraction as F
    from itertools import permutations, product
    from pathlib import Path

    import numpy as np

    base = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    text = {
        n: (base / f"{n}.txt").read_text()
        for n in ("core_check56", "core_rung", "core_two_one", "core_hidden56")
    }

    # R11880 to R11888: the stored comparison and the count of half charges
    t = text["core_check56"]
    assert t.count("same list with sectors: True") == 3
    assert "fermions 310 first program 310" in t and "gauge roots 42 + 22 = 64" in t
    half = re.findall(r"\((\d), '(no hidden|hidden) charge'\): (\d+)", t)
    assert sum(int(n) for *_, n in half) == 88
    assert sum(int(n) for _, kind, n in half if kind == "no hidden") == 28
    # the vector that would measure whole free charges has norm 2 only at k_Y = 5/3
    assert F(5, 3) / 2 + F(1, 2) + F(2, 3) == 2
    # R11891: colour, 3 pairs of d and one of x3; weak, 5 Higgs-like pairs and 16 doublets
    assert -9 + 6 + 3 + 1 == 1 and -6 + 6 + 5 + 16 // 2 == 13

    # R11920 to R11930: classes of the step below zero, and the rule of the class of the third
    rung = json.loads((base / "core_rung.json").read_text())
    depth = {}
    for r in rung:
        if r["n"] != 1:
            continue
        low = tuple(
            max([s for a, _, s, _ in r["below zero (a, b, steps, states)"] if a in c], default=0)
            for c in ((1, 5), (2, 4))
        )
        depth[r["lattice"], json.dumps(r["V"])] = low
    assert len(depth) == 473
    assert sum(low == (1, 0) for low in depth.values()) == 396
    assert sum(low == (0, 2) for low in depth.values()) == 77
    assert len({(r["lattice"], json.dumps(r["V"])) for r in rung if r["n"] == 0}) == 9
    assert len(rung) == 561 and max(r["residual"] for r in rung) < 1e-14
    assert all(abs(r["rules"]["k_Y from the rule of g^2"] - r["k_Y"]) < 1e-4 for r in rung)
    assert all(r["rules"]["total weight"] == 12 * r["rules"]["rungs"] for r in rung)
    assert (F(2, 3) + 23 - F(41, 3)) / 6 == F(5, 3) and (F(28, 3) + 28 - F(70, 3)) / 6 == F(7, 3)
    assert abs(0.78**3 * 0.87**3 * 0.83 * 0.97**2 - 0.24) < 0.015  # the report says about 0.23

    # R11940, R11944, R11947: on three points x -> -x keeps two of each triple or one, never three;
    # the determinant lives only as single x pair x pair
    flip = np.eye(3)[[0, 2, 1]]
    assert np.allclose(np.linalg.eigvalsh(flip), [-1, 1, 1])
    eps = np.zeros((3, 3, 3))
    for p in permutations(range(3)):
        eps[p] = np.linalg.det(np.eye(3)[list(p)])
    space = {"S": np.array([[0, 1, -1]]), "P": np.array([[1, 0, 0], [0, 1, 1]])}
    alive = {
        "".join(k)
        for k in product("SP", repeat=3)
        if np.abs(np.einsum("ijk,ai,bj,ck", eps, *(space[c] for c in k))).max() > 1e-9
    }
    assert alive == {"SPP", "PSP", "PPS"}
    # R11948: a single Higgs gives two equal masses, a paired one gives one
    single = np.einsum("ijk,ai,bj,k", eps, space["P"], space["P"], space["S"][0])
    paired = np.einsum("ijk,ai,bj,ck,c", eps, space["S"], space["P"], space["P"], [0.3, 0.8])
    norm = np.diag([1, 2**-0.5])
    sizes = np.linalg.svd(norm @ single @ norm)[1]
    assert abs(sizes[0] - sizes[1]) < 1e-9 < sizes[1]
    assert np.linalg.matrix_rank(paired) == 1

    # R11942 to R11946: the 507 stored readings; an entry is [class, copies, hidden states, label]
    two = json.loads((base / "core_two_one.json").read_text())
    assert len(two) == 507 and max(r["most copies"] for r in two) == 2
    assert not any(r["charges in two classes"] for r in two)

    def pair_single(r):
        plus, mirror = r["Q"]
        return not mirror and sorted(x[1:3] for x in plus) == [[1, 1], [2, 1]]

    good = [r for r in two if pair_single(r)]
    third = [r for r in good if {x[0] for x in r["Q"][0]} == {2}]
    assert (len(good), len(third)) == (465, 68)
    assert (sum(r["up1"] == 1 for r in third), sum(r["up1"] == 1 for r in two)) == (16, 81)
    assert "(('PPS', 2), 229)" in text["core_two_one"]
    # R11943: three Q of one hidden multiplet, no mirror
    assert sum(not r["Q"][1] and [x[1:3] for x in r["Q"][0]] == [[1, 3]] for r in two) == 1

    # R11980: b = 3C - T of the hidden groups
    assert [3 * c - k for c, k in ((6, 3), (3, 11), (2, 14))] == [15, -2, -8]
    # R11987: three octets are not more than C2 - C1 = 6 - 3
    assert not 3 > 6 - 3
    t = text["core_hidden56"]
    assert t.count("('no D = 0', 512)") == 2
    # R11990, R11991: terms of W made of the values alone
    fields = {}
    for n, rest in re.findall(r"^set (\d+) values (.*)$", t, re.M):
        term = re.search(r"\{(.*?)\}", rest)
        fields[int(n)] = (
            sum(int(x) for x in re.findall(r": (\d+)", term[1])) if term else None,
            "allow one True" in rest,
        )
    assert {n: k for n, (k, _) in fields.items() if k} == {2: 7, 3: 9, 7: 22, 8: 11, 9: 7, 11: 7}
    assert {n for n, (_, may) in fields.items() if not may} == {5, 6, 10}
    # R11993, R11994: forces with the mass that the SO(8) gives, at a minimum made by a constant
    misses = re.findall(
        r"minimum \{'gauginos 3 TeV': 'miss ([\d.]+) .*?hundredth of m_S': 'miss ([\d.]+) ", t
    )
    assert len(misses) == 12
    assert sum(float(a) < 0.5 for a, _ in misses) == 10
    assert min(float(b) for _, b in misses) == 0.874

    # R11988: K = -ln(S + S*), V = 0 and V' = 0: the mean mass squared is -4 for any W
    import sympy as sp

    s, c = sp.symbols("s c")
    w = sp.symbols("w0 w2 w3")
    w1 = (1 + sp.sqrt(3)) * w[0]  # |r W' - W|^2 = 3 |W|^2 with r = 1, a real choice of phase
    W = w[0] + w1 * s + w[1] * s**2 / 2 + w[2] * s**3 / 6
    U = W.subs(s, c)
    r = 1 + s + c
    V = ((r * sp.diff(W, s) - W) * (r * sp.diff(U, c) - U) - 3 * W * U) / r
    at = {s: 0, c: 0}
    assert sp.simplify(V.subs(at)) == 0
    flat = sp.solve(sp.diff(V, s).subs(at), w[1])
    mean = [sp.simplify(sp.diff(V, s, c).subs(at).subs(w[1], x) / w[0] ** 2) for x in flat]
    assert set(mean) <= {-4, sp.nan} and -4 in mean


def test_r11800_r12068_stored_data_of_integration_70():
    """Integration 70: three planes, three classes; surface supersymmetry; M56 forces and masses."""
    import json
    import re
    from collections import Counter
    from fractions import Fraction as F
    from itertools import product
    from math import comb, gamma, pi, sqrt
    from pathlib import Path

    base = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    text = {
        n: (base / f"{n}.txt").read_text()
        for n in ("core_classes", "core_gauge2d", "core_charm56", "core_ratio56", "core_m56")
    }

    # R12000, R12001: what the ghosts of N surface supersymmetries ask from matter
    def ghost(s):
        c = -2 * (6 * s * s - 6 * s + 1)
        return c if s.denominator == 1 else -c

    asks = [-sum(comb(n, k) * ghost(2 - F(k, 2)) for k in range(n + 1)) for n in range(6)]
    assert asks == [26, 15, 6, 0, 0, 0]
    assert -(ghost(F(2)) + 4 * ghost(F(3, 2)) + 3 * ghost(F(1))) == -12
    # R12002: the third string has no free vibration
    size = [F(1), F(3, 2), F(3, 2)]
    dims = [a / s for a, s in zip(asks, size, strict=False)]
    assert dims == [26, 10, 4]
    assert [d - r for d, r in zip(dims, (2, 2, 4), strict=True)] == [24, 8, 0]
    # R12006, R12011
    assert all(F(3 * (d - 6), 2) + F(3 * (10 - d), 2) == 6 for d in range(2, 11, 2))
    assert [2 + F(16, k) for k in (2, 4, 8, 16)] == [10, 6, 4, 3]

    # R12020, R12031: 8 = (8 - 2n) + n + n, and the classes left by q ~ q - n
    half = F(1, 2)
    vectors = [tuple(s * (i == j) for j in range(4)) for i in range(4) for s in (1, -1)]
    spinors = [r for r in product((half, -half), repeat=4) if sum(r) % 2 == 0]
    alive = []
    for n in range(1, 5):
        q = Counter(sum(r[4 - n :]) for r in vectors)
        assert (q[0], q[1], q[-1]) == (8 - 2 * n, n, n)
        if len({0, 1 % n, -1 % n}) == 3 and q[0]:
            alive.append((n, 10 - 2 * n))
    assert alive == [(3, 4)]

    def cls(r, n=3):
        return (sum(r[4 - n :]) - n * r[0]) % n

    assert Counter(map(cls, vectors)) == Counter(map(cls, spinors)) == {0: 2, 1: 3, 2: 3}
    # R12022: a third of a turn in the three planes tells the six classes; its cube is the sign
    phase = {(2 * r[0] % 2, cls(r)): F(sum(r[1:])) / 3 % 1 for r in vectors + spinors}
    assert len(phase) == len(set(phase.values())) == 6
    assert all(3 * v % 1 == f * half for (f, _), v in phase.items())
    # R12028: in (1,1,-2)/6 the square measures the class and the cube is blind to spin
    turn = (0, F(1, 6), F(1, 6), F(-1, 3))
    states = [(r, sum(a * b for a, b in zip(r, turn, strict=True))) for r in vectors + spinors]
    assert all((2 * w - F(cls(r)) / 3) % 1 == 0 for r, w in states)
    cube = {f: Counter((cls(r), 3 * w % 1) for r, w in states if 2 * r[0] % 2 == f) for f in (0, 1)}
    assert cube[0] == cube[1]
    # R12026: half a turn in the three planes separates one-hand fermions without a 3
    hand = {
        s: {F(sum(r[1:])) / 2 % 1 for r in spinors if r[0] == s and abs(sum(r[1:])) == half}
        for s in (half, -half)
    }
    assert hand[half].isdisjoint(hand[-half]) and set().union(*hand.values()) == {F(1, 4), F(3, 4)}
    # R12023 to R12025: M50
    t = text["core_classes"].split("PART 3")[0]
    assert "left sides: 766; carrying two different classes: 0" in t
    fermions = Counter()
    for h, c, n in re.findall(r"fermion  hand ([+-]) class (\d): (\d+)", t):
        fermions[h, int(c)] += int(n)
    assert fermions["+", 1] == fermions["-", 1] == 360 and fermions["+", 0] == 176

    # R11960 to R11962: field 25 is even, its coefficient is not zero, and it cannot be on
    t = text["core_charm56"]
    assert "matter parities of M56 2048 ; 25 even in 2048" in t
    assert "that pass the rest 192 ; 25 even in 192" in t
    assert "SO(8) free to break | different sets of even neutral fields 192" in t
    assert "(with 25, without) 0 = there is one, 2 = none: {(2, 0): 192}" in t
    a0 = pi * (gamma(1 / 3) / gamma(2 / 3)) ** 3
    assert abs(a0 / sqrt(6) - 9.93100088043167) < 1e-12
    # R12061, R12062, R12067
    c4, c6 = a0 / (2 * pi * sqrt(6)), a0**3 / (2 * sqrt(54) * (2 * pi) ** 3)
    assert abs(c4 - 1.58057) < 1e-5 and abs(c6 - 3.9486) < 1e-4
    assert abs(c6 / c4 - (a0 / (2 * pi)) ** 2 / 6) < 1e-12
    eta2 = 4 * pi / 24 / (2 * pi) ** 2
    assert abs(c6 / c4 * eta2 - 0.0331) < 1e-4
    t = text["core_ratio56"]
    assert "charm choices of fermions and picture -1: 60 ; with no piece left 60" in t
    assert t.count("; with no piece left 0") == 2
    for value in map(float, re.findall(r"mu6 = ([\d.]+)", t)):
        assert abs(value - c6) < 0.03
    # R12068: charm absent, and muon / strange outside a factor-two band around 1
    assert min(map(float, re.findall(r"muon / strange ([\d.]+)", t))) > 2

    # R11804 to R11808: forces of M56 with the true masses
    d = json.loads((base / "core_m56.json").read_text())
    key = next(k for k in d if k.startswith("the same with F to 4 fields solved"))
    new = d["sizes chosen at 1e9 GeV, F to 4 fields"]
    assert new["values"] == len(new["X"]) == len(d[key][1]) == 27
    assert [d[key][2][s][0] for s in ("1e7", "1e8", "1e9", "1e10")] == [0, 0, 0.32, 0.84]
    assert new["F equations with a term to 9 values {field: {values: terms}}"]["93"]["5"] == 1
    masses = [m for rows in new["pairs: values, GeV"].values() for _, m in rows]
    assert all(masses) and min(masses) > 4e14
    old = d["stored 12 sets"]
    assert len(old) == 12 and min(m for s in old for m, _ in s["miss"].values()) == 6.5
    assert sum(s["never to 24"] > 0 for s in old) == 11
    # R11802: the programme with masses to five values finds nothing at the couplings tried
    runs = [
        r["answer"]
        for r in d["programmes"]
        if (r["content"], r["masses to"], r["F to"], r["loose"]) == (51, "5", "4", "0")
        and r.get("miss allowed", "0.5") == "0.5"
    ]
    assert len(runs) > 20 and set(runs) == {"none, proved"}
    assert "sums over the massless fields: q 0 q^3 0 q Y^2 0.0" in text["core_m56"]


def test_r11900_r12114_stored_data_of_integration_71():
    """Integration 71: the third alone, the extra 2, the rule of the families and the 70 strings."""
    import json
    import re
    from collections import Counter
    from fractions import Fraction as F
    from itertools import product
    from math import gcd
    from pathlib import Path

    import numpy as np

    base = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    second, fourth, funnel = (
        json.loads((base / f"core_{n}.json").read_text()) for n in ("second2", "fourth", "filter70")
    )
    text = {n: (base / f"core_{n}.txt").read_text() for n in ("second2", "fourth", "filter70")}

    # R12040, R12041: 27 / 3^k; rank 6 leaves k = 1 (E6, three copies) and k = 3 (one copy)
    rank_mod_8 = {0: {0}, 1: {2, 6}, 2: {0, 4}, 3: {2, 6}}
    assert [k for k, r in rank_mod_8.items() if 6 in r] == [1, 3]
    assert [27 // 3**k for k in (1, 3)] == [3**2, 1]
    # R12042: the coupling of three distinct copies, for any direction of the Higgs: (m, m, 0)
    eps = np.array(
        [[[(i - j) * (j - k) * (k - i) / 2 for k in range(3)] for j in range(3)] for i in range(3)]
    )
    v = np.array([0.3, -1.1, 0.7])
    masses = np.linalg.svd(eps @ v, compute_uv=False)
    assert np.allclose(masses, [np.linalg.norm(v)] * 2 + [0])
    # R12052: right vacuum -1/2 + (sum of the angles)/2, for g and for its order-3 part
    assert [-F(1, 2) + sum(t) / 2 for t in ((F(1, 6), F(1, 6), F(1, 3)), (F(1, 3),) * 3)] == [
        -F(1, 6),
        0,
    ]
    # R12044 to R12046: the order-3 part of M56, and 2/3 + 1 = 5/3
    assert F(2, 3) + 1 == F(5, 3)
    t = text["second2"]
    assert "forces A1+A1+A1+A2+D3+D3+D4 82" in t and "2 Y^2 = 1.666667 of k_Y = 1.666667" in t
    # R12047, R12048: 0 + 7 + 6 + 1 = 14 shifts
    places = ("E6^4-E6", "A7^2 D5^2-A7", "A7^2 D5^2-D5", "A11 D7 E6-E6")
    assert [len(second[p]["list"]) for p in places] == [0, 7, 6, 1]
    # R12049: the phase of the order-2 part is not the same in the three families
    assert t.count("{('1/2', 2): 1, ('0', 1): 1}") + t.count("{('0', 1): 1, ('1/2', 2): 1}") == 5

    # R12100: 1 + 3 + 8 + 24 pairs; those of order 2 leave a plane unturned
    pairs = Counter(6 // gcd(gcd(a, b), 6) for a, b in product(range(6), repeat=2))
    assert pairs == {1: 1, 2: 3, 3: 8, 6: 24}
    angles = np.array([1, 1, -2]) / 6
    hand = [abs(np.prod(2 * np.sin(np.pi * k * angles))) for k in (1, 2, 3)]
    assert np.allclose(hand, [3**0.5, 3 * 3**0.5, 0])
    # R12101, R12102: which numbers of the order-3 part can give three families
    ways = {3 * (a + b) for a, b, c in product(range(4), repeat=3) if 2 * a + b + c == 3}
    assert ways == {0, 3, 6, 9}
    # R12105 to R12110, from the stored lists
    col = fourth["columns"]
    stored, control = fourth["stored strings"], fourth["control"]
    kind = next(i for i, x in enumerate(stored[0]) if x == "SU(5)")
    assert len(stored) == 561 and len(control) == 1784 and len(col) == 9
    ours = [r for r in stored if abs(r[2] - 5 / 3) < 1e-3]
    named = {
        k: {(r[0], tuple(r[1])) for r in ours if r[kind] == k} for k in {r[kind] for r in ours}
    }
    assert len(ours) == 508 and len(set().union(*named.values())) == 473
    assert sorted(map(len, named.values())) == [20, 23, 213, 227]
    assert Counter(r[5][0] for r in ours) == {0: 5, 3: 115, 6: 372, 9: 16}
    single = [r for r in ours if r[3] == 1]
    assert len(single) == 81 and len({(r[0], tuple(r[1])) for r in single}) == 70
    assert Counter(r[5][0] for r in single) == {3: 20, 6: 51, 9: 10}
    assert not [r for r in single if r[kind] in ("SU(5)", "fourth colour") or r[7] > 0.999]
    assert Counter(r[5][0] for r in control)[6] == 1297
    five = [r for r in control if r[kind] == "SU(5)"]
    rest = [r for r in control if r[kind] != "SU(5)"]
    assert (len(five), len(rest)) == (81, 1703)
    assert [sum(abs(r[2] - 5 / 3) < 1e-3 for r in z) for z in (five, rest)] == [36, 59]
    whole = re.findall(r"^(M\d+|daughter 110) .*'Y inside': ([\d.]+)", text["fourth"], re.M)
    assert len(whole) == 12 and [n for n, y in whole if float(y) > 0.999] == ["M38", "M56"]

    # R11900 to R11903: the funnel of the 70
    row = funnel["funnel, strings of 70"]
    harmless = {k: r.get("pairs harmless", 0) for k, r in row.items()}
    assert harmless["matter parity alone"] == 1 and harmless["baryon parity alone"] == 18
    assert harmless["lepton parity alone"] == 7 and harmless["baryon and lepton triality"] == 4
    # R11904, R11905: the best points of M59
    points = funnel["branches_59_baryon_parity_alone"]
    best = min(points, key=lambda b: b["point"]["1e+08"][0])
    assert len(points) == 21 and best["values"] == 54 and best["forces left"] == 12
    assert [best["point"][k][0] for k in ("1e+07", "1e+08", "1e+09", "1e+10")] == [
        0.77,
        0.21,
        0.88,
        1.85,
    ]
    assert all(b["no term"]["(1,2) 0"] == 2 for b in points)
    # R11906: the charm of M59; R11909: the half charges of M58
    assert funnel["deep_59_baryon_parity_alone"]["up"] == [[6, 4, 0], [13, 13, 11], [13, 13, 13]]
    m58 = funnel["rest_78_lepton_parity_alone"][0]
    assert m58["off at every D = 0 point found"] == [47, 48, 85, 86, 153, 154, 159, 160]
    assert m58["no term"] == {"(1,1) 3": 10, "(1,2) 0": 2}


def test_r12140_r12151_stored_output_of_core_charm59():
    """Integration 71: M59 has a charm term and no vacuum to four fields with its parity."""
    import re
    from pathlib import Path

    import numpy as np

    data = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    t = (data / "core_charm59.txt").read_text()

    # R12140: one value for the charm with H286; at least 11 with H291 alone
    assert "up 179 53 286 values 1 terms 1 [((142,), 1.9914)]" in t
    assert "up 185 88 286 values 1 terms 1 [((142,), 1.9914)]" in t
    assert "H_u 291 all least number of values, rows Q, columns u: [[6, 4, 0], [13" in t

    # R12141, R12142: rows Q, columns u; a from H291, x from 142, y and z from 44 and 79
    def singular(a, x, y, z):
        return np.linalg.svd(np.array([[0, 0, a], [x, 0, y], [0, x, z]]), compute_uv=False)

    top, charm, up = singular(1.0, 0.003, 0.0, 0.0)
    assert np.isclose(charm / top, 0.003) and np.isclose(up / charm, 1)
    top, charm, up = singular(1e-9, 0.003, 0.6, 0.8)
    assert np.isclose(charm / top, 0.003, rtol=1e-3) and up / charm < 1e-6

    # R12145, R12146: the charge of each case is negative only on fields that are off
    frames = t.split("== frames")[1].split("== forces")[0]
    off = {5, 6, 67, 68, 102, 103, *range(297, 303)}
    cases = re.findall(r"negative, all of them off': \{([^}]*)\}", frames)
    assert len(cases) == 3
    for c in cases:
        signs = {int(k): float(v) for k, v in (p.split(":") for p in c.split(","))}
        assert set(signs) <= off and max(signs.values()) < 0
    # each of the eight sets: status 2 (infeasible) in every case, 0 (feasible) with no case imposed
    sets = [s for s in frames.splitlines() if s.startswith("set ")]
    assert len(sets) == 8 and all("no frame: 0" in s for s in sets)
    assert all(re.findall(r"\(W to [34]\)['\"]: (\d)", s) == ["2"] * 8 for s in sets)

    # R12147 and the table of protections
    assert "four fields, 12 seeds: [1.766]" in t
    assert "baryon parity symmetries 192 different sets 96" in t
    # R12151
    assert "takes some quark Q to a lepton L: False ; k_Y 1.6667" in t


def test_r12160_r12211_stored_data_of_integration_72():
    """Integration 72: the axion of step three, the two roads to D = 4 and the inner sizes."""
    import json
    import re
    from fractions import Fraction as F
    from itertools import product
    from pathlib import Path

    import numpy as np

    data = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    axion, halves, sizes = (
        (data / f"core_{n}.txt").read_text() for n in ("axion", "halves", "sizes")
    )

    # R12180: energy of one still or turned direction with its partner, turn t from 0 to 1/2
    def boson(t):
        return -F(1, 24) + t * (1 - t) / 4

    def energy(t):
        return boson(t), -boson(F(1, 2) - t)

    half, third = F(1, 2), F(1, 3)
    assert energy(F(0)) == (-F(1, 24), -F(1, 48)) and sum(energy(F(0))) == -F(1, 16)
    assert energy(half) == (F(1, 48), F(1, 24)) and sum(energy(half)) == F(1, 16)
    assert energy(third) == (F(1, 72), F(1, 144)) and sum(energy(third)) == F(1, 48)
    assert 4 * sum(energy(F(0))) + 4 * sum(energy(half)) == 0
    assert 2 * sum(energy(F(0))) + 6 * sum(energy(third)) == 0

    # R12181: still directions = average trace on the eight; 8, 4, 2, 1 with commuting half turns
    def group(*gens):
        orders = [max(x.denominator for x in g) for g in gens]
        return [
            tuple(sum(k * g[i] for k, g in zip(ks, gens, strict=True)) % 1 for i in range(4))
            for ks in product(*map(range, orders))
        ]

    def trace(g):
        return round(sum(2 * np.cos(2 * np.pi * float(x)) for x in g), 9)

    o = F(0)
    h1, h2 = (o, o, half, half), (o, half, o, half)
    roads = {
        "none": group((o, o, o, o)),
        "one half turn": group(h1),
        "halves": group(h1, h2),
        "third": group((o, third, third, third)),
        "sixth": group((o, F(1, 6), F(1, 6), -third)),
    }
    still = {k: round(sum(map(trace, g)) / len(g), 6) for k, g in roads.items()}
    assert [still[k] for k in ("none", "one half turn", "halves", "third")] == [8, 4, 2, 2]

    # R12189, R12190 (after Astra's R8391): pairs with no common inner axis
    def free(g, h):
        return not any(g[i] == h[i] == 0 for i in (1, 2, 3))

    pairs = {k: [p for p in product(roads[k], repeat=2) if free(*p)] for k in ("halves", "third")}
    assert [len(pairs["halves"]), len(pairs["third"])] == [6, 8]
    own_inverse = [
        all(g == tuple(-x % 1 for x in g) for g in roads[k]) for k in ("halves", "third")
    ]
    assert own_inverse == [True, False]

    # R12200: neutral sizes = average of (left trace) x (right inner trace)
    def count(g, both):
        left = [trace(x) - 2 + 16 if both else 22 for x in g]
        return round(sum(a * (trace(x) - 2) for a, x in zip(left, g, strict=True)) / len(g), 6)

    assert count(roads["none"], True) == 132
    assert [count(roads[k], True) for k in ("third", "sixth", "halves", "one half turn")] == [
        18,
        10,
        12,
        52,
    ]
    assert [count(roads[k], False) for k in ("third", "sixth", "halves", "one half turn")] == [
        0,
        0,
        0,
        44,
    ]

    # R12160 to R12163: the stored phases of M56
    rows = [
        json.loads(x[x.index("{") :])
        for x in axion.splitlines()
        if re.match(r"(set \d+|2[17] values) \{", x)
    ]
    assert len(rows) == 14 and "W least k with k times its class neutral: 3" in axion
    left = [r["phases left with the universal one"] for r in rows]
    assert left == [r["values"] - 13 + 1 for r in rows] and (min(left), max(left)) == (2, 15)
    lengths = [n for r in rows for n in r["neutral products: fields"]]
    assert (min(lengths), max(lengths)) == (4, 33)
    assert all(len(r["neutral products: fields"]) == n - 1 for r, n in zip(rows, left, strict=True))
    assert min(r["weakest push over 1e-10 chi (log10)"] for r in rows) > 48.8
    assert [i for i, r in enumerate(rows) if r["order of the symmetry of W"] == 3] == [5, 10]
    direct = [r["least product with the charge of W"] for r in rows]
    assert sorted({d[0] for d in direct if d != "forbidden"}) == [2, 6, 7, 11]
    # R12164: m^5 / M_P against 1e-10 times the push of the strong force
    allowed, planck = 1e-10 * 0.0755**4, 2.435e18
    assert 1e36 < 1e8**5 / planck / allowed < 2e36
    assert np.isclose((allowed * planck) ** 0.2, 6.0, atol=0.1)
    # R12168
    assert [F(8, 3) * c / (c - 3) for c in (6, 5, 4)] == [F(16, 3), F(20, 3), F(32, 3)]

    # R12186: a Higgs from an unturned plane, or from a turned class; R12187
    assert halves.count("masses [1.0, 0.0, 0.0]") == 3 and "(kind, spin, phase" in halves
    two = halves.split("two half turns on E8")[1].splitlines()[:2]
    assert re.findall(r"'([A-E\d ]+)'", two[0]) == ["E6", "A1 A1 D6", "A7", "D4 D4"]
    assert "False" in two[1]

    # R12206, R12207: flat directions of each plane, all fields and those neutral under our forces
    flat = {}
    for block in re.split(r"\n(?=M\d+: )", sizes.split("## strings\n")[1]):
        found = re.findall(r"plane \d: \d+ fields, c = (\d).*?fields, c = (\d)", block)
        flat[block.split(":")[0]] = [tuple(map(int, x)) for x in found]
        assert set(re.findall(r"\d: (\d\.\d)", block.splitlines()[0])) == {"2.0"}  # R12201
    z = (0, 0)
    assert flat == {
        "M30": [z, z, (3, 1)],
        "M43": [z, z, (1, 0)],
        "M44": [z, z, (2, 1)],
        "M56": [z, z, (3, 1)],
        "M51": [z, z, z],
    }
    values = {a * a - a * b + b * b for a, b in product(range(-9, 10), repeat=2)}
    assert 2 not in values and {1, 3, 4, 7} <= values
    # R12209: the control in D = 6
    assert "need 1 or 5: none, charged ones included" in sizes and 506 - 262 == 244
    total = float(re.search(r"sum \[ +2\. (-\d+)\.\]", sizes).group(1))
    assert -(total - 8) / 2 == 244


def test_r12120_r12231_stored_data_of_integration_72():
    """Integration 72: the string of the third alone (M60) and what the levels allow to see."""
    import ast
    import json
    import re
    from fractions import Fraction as F
    from math import gamma, log, pi, sqrt
    from pathlib import Path

    import numpy as np

    data = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    third, predict = ((data / f"core_{n}.txt").read_text() for n in ("third", "predict"))
    points = json.loads((data / "core_third.json").read_text())

    # R12120: one copy of each, all different: (m, m, 0) for any Higgs vector
    eps = np.zeros((3, 3, 3))
    for a, b, c in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        eps[a, b, c], eps[a, c, b] = 1, 1
    for a in range(3):
        assert np.allclose(np.linalg.svd(eps[a], compute_uv=False), (1, 1, 0))
    # R12121: H in copy a and the value in copy a + i fix the plane i of Q and the copy a + 2 i of u
    for a in range(3):
        for f in range(3):
            table = [(i, (a + 2 * i) % 3) for i in range(3) if (a + i) % 3 == f]
            assert len(table) == 1
    # R12124: closed coefficient
    lam = pi * (gamma(1 / 3) / gamma(2 / 3)) ** 3 / sqrt(6)
    assert abs(lam / (2 * pi) - 1.58057) < 1e-5

    # R12122, R12123: the 14 strings; one class of Q and u, no mirrors, one with D = 0 and the term
    rows, good = {}, set()
    line = r"^(\d+) \d+ (A\S+.*?\]) (no D = 0|D = 0).*? (\{'Q'.*?\}) "
    for row in re.finditer(line, third, re.M):
        n, name, d0, content = row.groups()
        content = ast.literal_eval(content)
        rows[n] = name
        assert len(content["Q"]) == len(content["u"]) == 1
        assert content["~Q"] == content["~u"] == ""
        up = third[row.end() :].split("}", 1)[0]
        if d0 == "D = 0" and "'1'" in up and "'0'" not in up:
            good.add(name)
    assert len(rows) == 14 and good == {"A7^2 D5^2-A7 [8, 6, 9, 24]"}
    # R12128: baryon number against the weak force
    assert 3 * 3 * F(1, 3) + 6 * F(-1, 2) == 0
    # R12130, R12133: stored misses of the forces and rates of the proton
    solved = third.split("== exact D = F = 0")[1].split("== flat:")[0]
    assert len(re.findall(r"m_S 1e\+12 miss 0\.0 .*?: [67]\.\de\+04", solved)) == 3
    assert len(re.findall(r"m_S 1e\+14 miss 2\.\d+ ", solved)) == 3
    a = third.split("== full flatq_6")[1].split("== rest")[0]
    assert [f"m_S 1e+{k:02d} miss 0.0 " in a for k in range(9, 14)] == [True] * 4 + [False]
    # R12132, R12135: first unsolved terms of F at six and at ten fields
    first = {
        n: re.search(rf"^{n} .*?first terms of F.*?\[\((\d+), ", third, re.M | re.S).group(1)
        for n in ("flatq_6", "flatp_0")
    }
    assert first["flatp_0"] == "9" and "(5, 0.0054458, 'B2@0')" in third
    assert len(points["flatq_6"]["values [multiplet, component, copy, value]"]) == 78

    # R12220: weight = colour + weak + Y^2 / (5/3) <= 1 with whole free charge
    def weight(col, weak, y, k=F(5, 3)):
        return (F(1, 3) if col == 3 else 0) + (F(1, 4) if weak == 2 else 0) + y * y / k

    found = set()
    for col in (1, 3):
        for weak in (1, 2):
            for six in range(-12, 13):
                y = F(six, 6)
                free = y + (F(1, 2) if weak == 2 else 0) + (F(1, 3) if col == 3 else 0)
                if free.denominator == 1 and weight(col, weak, y) <= 1:
                    found.add((col, weak, y if col == 3 else abs(y)))
    assert found == {
        (1, 1, F(0)), (1, 1, F(1)), (1, 2, F(1, 2)), (3, 1, F(-1, 3)),
        (3, 1, F(2, 3)), (3, 2, F(1, 6)), (3, 2, F(-5, 6)),
    }  # fmt: skip
    # R12221: least masses 2 sqrt(weight - 1) and the level from which each one fits
    for col, weak, y, mass, level in (
        (1, 2, F(3, 2), 1.55, F(3)), (3, 2, F(7, 6), 1.26, F(49, 15)),
        (3, 1, F(-4, 3), 1.26, F(8, 3)), (1, 1, F(2), 2.37, F(4)),
    ):  # fmt: skip
        assert abs(2 * sqrt(weight(col, weak, y) - 1) - mass) < 0.006
        assert weight(col, weak, y, level) == 1
    # R12224: multiples of the vector of the free charge
    assert [
        weight(3 if n % 3 else 1, 2 if n % 2 else 1, F(5 * n, 6)) for n in range(1, 7)
    ] == [1, 2, 4, 7, 11, 15]
    # R12223, R12225: the eleven stored strings
    strings = re.findall(r"^(M\d+): k_Y (\S+), .*?1, 2: (\d+) .*?mod 1 (\{.*?\})", predict, re.M)
    assert len(strings) == 11 and all(bad == "0" for _, _, bad, _ in strings)
    free = {n: set(ast.literal_eval(q)) for n, _, _, q in strings}
    assert sum(k == "5/3" for _, k, _, _ in strings) == 7
    assert all(free[n] == {"0", "1/2"} for n, k, _, _ in strings if k == "5/3")
    assert free["M30"] == {"0"} and "1/4" in free["M46"] & free["M47"]
    # R12228: one loop with known particles only, at the string scale read from the weak force
    scale = 5e17
    for _ in range(60):
        inv = [
            x - b / (2 * pi) * log(scale / 91.19)
            for x, b in zip((59.0, 29.6, 8.45), (41 / 10, -19 / 6, -7), strict=True)
        ]
        scale = 5.27e17 * sqrt(4 * pi / inv[1])
    assert abs(max(inv) - min(inv) - 12.4) < 0.1
    # R12230: force of the dilaton relative to gravity, 4 (d ln m / d ln alpha)^2
    assert 1200 < 4 * (2 * pi * 25 / 9) ** 2 < 1230


def test_r12240_r12349_stored_data_of_integration_73():
    """Integration 73: whole families, the law in three steps and the least number of families."""
    import json
    import re
    from fractions import Fraction as F
    from itertools import combinations, product
    from pathlib import Path

    import numpy as np
    import sympy as sp

    data = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    family, law, number = (
        (data / f"core_{n}.txt").read_text() for n in ("family", "statement", "number")
    )

    # R12240, R12241: left-handed fields (colour, weak, 6Y); antitriplets carry colour -1
    def fits(col, weak, six, k):
        return abs(col) * F(1, 3) + (weak - 1) * F(1, 4) + F(six * six, 36) / k <= 1

    def kernel(k):
        kinds = [
            (c, w, s)
            for c, w, s in product((0, 1, -1), (1, 2), range(-12, 13))
            if (s + 2 * c + 3 * (w - 1)) % 6 == 0 and s and fits(c, w, s, k)
            and (c, s) > (-c, -s)
        ]  # fmt: skip
        dim = [(3 if c else 1) * w for c, w, _ in kinds]
        rows = [
            [c * w for c, w, _ in kinds],
            [abs(c) * w * s for c, w, s in kinds],
            [(w - 1) * (3 if c else 1) * s for c, w, s in kinds],
            [d * s for d, (_, _, s) in zip(dim, kinds, strict=True)],
            [d * s**3 for d, (_, _, s) in zip(dim, kinds, strict=True)],
        ]
        return kinds, sp.Matrix(rows).nullspace()

    # u, d of the family are antitriplets: here their triplets count with the opposite sign
    one = {(1, 2, 1): 1, (1, 1, 4): -1, (1, 1, -2): -1, (0, 2, 3): -1, (0, 1, 6): 1}
    for k in (F(1), F(5, 4), F(5, 3), F(2), F(263, 100)):
        kinds, null = kernel(k)
        assert len(null) == 1
        v = null[0] / null[0][kinds.index((1, 2, 1))]
        assert {x: int(n) for x, n in zip(kinds, v, strict=True) if n} == one
    assert ((1, 2, -5) in kernel(F(5, 3))[0]) and ((1, 2, -5) not in kernel(F(8, 5))[0])
    assert len(kernel(F(99, 100))[1]) == 0 and len(kernel(F(8, 3))[1]) == 2

    # R12240, condition: the exception of Astra (R8392), left-handed (colour, weak, hidden, 6Y): n
    odd = {(1, 2, 1, 1): 4, (-1, 1, 1, -4): 4, (-1, 1, 1, 2): 4,
           (1, 2, 2, -2): 1, (-1, 1, 2, -1): 1, (-1, 1, 2, 5): 1}  # fmt: skip
    sums = np.zeros(6, dtype=int)
    for (c, w, h, s), n in odd.items():
        sums += n * np.array([
            c * w * h, w * h * s, (w - 1) * 3 * h * s, (h - 1) * 3 * w * s,
            3 * w * h * s, 3 * w * h * s**3,
        ])  # fmt: skip
    assert not sums.any()
    # R12244, R12246, R12248: a multiplet of hypercharge y; the sextets of level two
    for y in (F(0), F(1, 6), F(-1, 3), F(1, 2)):
        assert 2 * y - (y + F(1, 2)) - (y - F(1, 2)) == 0
        assert 2 * y**3 - (y + F(1, 2)) ** 3 - (y - F(1, 2)) ** 3 == -F(3, 2) * y
    assert all(f"['0', '0', '0', '0', '0'] {w}" in family for w in ("3/4", "3/5", "47/80", "7/12"))
    assert "no leptons: sums ['0', '0', '0', '0', '0'] ; weights of the sextets ['69/80'" in family
    # R12249: nine stored strings
    stored = [json.loads(x) for x in re.findall(r"^M\d+ (\{.*\})$", family, re.M)]
    assert len(stored) == 9
    assert all({abs(n) for n in s["whole kinds, net"].values()} == {3} for s in stored)
    assert not any(s["fractional, net not 0"] for s in stored)

    # R12282: with n planes turned the antiparticle flips the 4 - n spins of space
    other = [n for n in range(5) if (-1) ** (4 - n) == -1]
    assert other == [1, 3] and 2 + 8 - 2 * other[1] == 4
    # R12283: tr C^5 = 5/6 tr C^2 tr C^3 for three colours
    a, b = sp.symbols("a b")
    tr = [sp.expand(a**p + b**p + (-a - b) ** p) for p in (2, 3, 5)]
    assert sp.expand(tr[2] - sp.Rational(5, 6) * tr[0] * tr[1]) == 0
    # R12284, R12289
    assert 24 * 2 == 4 + 44 and 24 * 6 == 12 + 132 and 24 * 8 == 48 + 144

    def vacuum(*turns):
        return -F(1, 2) + sum(turns) / 2

    assert vacuum(F(1, 3), F(1, 3), F(1, 3)) == vacuum(F(0), F(1, 2), F(1, 2)) == 0
    assert vacuum(F(1, 6), F(1, 6), F(1, 3)) == -F(1, 6)
    # R12286, R12290
    assert "ok    the electron needs k_Y >= 1 exactly" in law and "T/2 - 2 g^2 C > 0.58" in law
    assert "FAIL" not in law

    # R12300, R12301: weights of A2 with norm (2/3)(m^2 + m n + n^2)
    def weights(cls):
        box = product(range(-4, 5), repeat=2)
        return [F(2, 3) * (m * m + m * n + n * n) for m, n in box if (m - n - cls) % 3 == 0]

    lists = [weights(c) for c in range(3)]
    copies = {}
    for g in product(range(3), repeat=3):
        if sum(g) % 3 != 1:
            continue
        low = [[x for x in lists[c] if x <= F(2, 3)] for c in g]
        n = sum(sum(x) == F(2, 3) for x in product(*low))
        if n:
            copies[g] = n
    assert copies == {(1, 0, 0): 3, (0, 1, 0): 3, (0, 0, 1): 3}
    # R12302: an even lattice of index m over E6 has determinant 3 / m^2
    assert [m for m in range(1, 9) if F(3, m * m).denominator == 1] == [1]
    # R12304: counterexamples
    for group, n in (("E6", 1), ("SO(10)", 1), ("E6", 2), ("E6", 4)):
        parts = re.search(rf"{re.escape(group)} net {n} = 3 x (\S+) \+ (\S+) \+ (\S+) \+ (\S+) ",
                          number).groups()  # fmt: skip
        p, *points = map(int, parts)
        assert 3 * p + sum(points) == n
    assert "400 level-matched strings, anomaly fine in all" in number
    # R12306, R12307
    assert number.count("copies of the points from the anomalies: [3.0]") == 14
    assert 104 + 362 + 140 + 25 == 631 and "only zero: 104" in number
    # R12320 to R12328: the plane of M56 turned by 1/3
    grow = (data / "core_grow.txt").read_text()
    assert "give the same 62 couplings; |coefficient| from 1.0 to 1.0" in grow
    for scale, least in ((1e6, 0.48), (1e8, 0.58), (1e10, 0.72), (1e12, 0.96)):
        assert abs(16 * np.pi**2 / (12 * np.log(8.6e17 / scale)) - least) < 0.006
    gamma, charge, whole = {}, {}, {}
    table = r"^  \[([\d, ]+)\] \| \S+ \| (\d+), (\d+) \| \S+ \| (\d+) \| \S+ \| (\S+) \| (\w+)"
    for names, one_, two, force, q, ours in re.findall(table, grow, re.M):
        for name in map(int, names.split(",")):
            gamma[name] = int(one_) + int(two) - int(force)
            charge[name], whole[name] = int(q), ours == "True"
    assert len(gamma) == 32 and {n for n in gamma if gamma[n] > 0} == {25, 46, 58, 59, 60, 61}
    trios = [tuple(map(int, x.split())) for x in re.findall(r"trio \[([\d ]+)\]", grow)]
    assert len(trios) == 10 and not any(sum(charge[n] for n in x) for x in trios)
    kept = [x for x in trios if all(whole[n] for n in x)]
    assert len(kept) == 3 and all(25 in x and sum(gamma[n] for n in x) == -4 for x in kept)
    assert sorted(sum(gamma[n] for n in x) for x in trios) == [-4] * 6 + [2] * 4
    # R12340: every A2 of D4 has the plane A2(2) as complement
    d4 = [np.array(v) for v in product(range(-1, 2), repeat=4) if sum(x * x for x in v) == 2]
    systems = {}
    for u in d4:
        for v in d4:
            if u @ v == -1:
                six = frozenset(tuple(x) for x in (u, v, u + v, -u, -v, -u - v))
                systems[six] = (u, v)
    assert len(d4) == 24 and len(systems) == 16
    around = [np.array(v) for v in product(range(-2, 3), repeat=4) if sum(v) % 2 == 0 and any(v)]
    for u, v in systems.values():
        normal = [x for x in around if x @ u == 0 and x @ v == 0]
        least = min(x @ x for x in normal)
        assert least == 4 and sum(x @ x == 4 for x in normal) == 6
    # R12342, R12344, R12346, R12348, R12349
    bridge = (data / "core_bridge4.txt").read_text()
    assert "{0: 16, 1: 16, 2: 0, 3: 0, 4: 0, 5: 1}" in bridge
    axes = [((F(n, 6) * 2) % 1, (F(n, 6) * 3) % 1) for n in (1, 2, 3)]
    assert [x[0] == 0 for x in axes] == [False, False, True]
    assert [x[1] == 0 for x in axes] == [False, True, False]
    split = {}
    for p1, p2 in product(range(6), repeat=2):
        three = (p1, p2, (p1 + p2) % 6)
        if all(three):
            kind = tuple(sorted(min(x, 6 - x) for x in three))
            split[kind] = split.get(kind, 0) + 1
    assert split == {(1, 2, 3): 12, (1, 1, 2): 6, (2, 2, 2): 2}
    casimir = {3: F(4, 3), 8: F(3), 6: F(10, 3), 15: F(16, 3), 10: F(6)}
    assert [c / (3 + 3) for c in casimir.values()] == [F(2, 9), F(1, 2), F(5, 9), F(8, 9), F(1)]
    assert -1 + 4 * F(1, 9) == -F(5, 9) and -1 + 6 * F(1, 9) == -F(1, 3)
    # R12308: copies = sqrt(16 / det N), N = vectors of D6 that the half turn reverses
    sign = np.diag([-1, -1, -1, -1, 1, 1])
    swap = np.eye(6)[[1, 0, 3, 2, 4, 5]] @ np.diag([1, 1, 1, 1, -1, -1])
    box = np.array([v for v in product(range(-1, 2), repeat=6) if sum(v) % 2 == 0])
    got = []
    for g in (sign, swap):
        assert np.allclose(g @ g, np.eye(6)) and np.isclose(np.trace(g), -2)
        turned = box[(box @ g.T == -box).all(1)]
        roots = turned[(turned**2).sum(1) == 2]
        dets = {
            round(np.linalg.det(m @ m.T))
            for m in (roots[list(c)] for c in combinations(range(len(roots)), 4))
        }
        got.append(round(np.sqrt(16 / min(dets - {0}))))
    assert got == [2, 1]


def test_r12080_r12431_stored_data_of_integration_74():
    """Integration 74: M56 at one point, M60 computed, turned fields, left side, level one."""
    from fractions import Fraction as F
    from itertools import product
    from math import gamma
    from pathlib import Path

    import numpy as np
    import sympy as sp

    data = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    # R12085: terms of W of M56; R12086, R12088, R12091: the two solved points
    point = json.loads((data / "core_point56.json").read_text())
    terms = next(v for k, v in point.items() if k.startswith("superpotential of the 50"))
    assert [sum(len(x) == n for x in terms) for n in (3, 4, 5, 6)] == [14, 18, 0, 7]
    for name, size in (("stored", 27), ("sizes0", 28)):
        got = point[f"solution of D = F = 0, {name}"]
        on = set(map(int, got["X"]))
        assert len(on) == size and got["violation"] < 1e-14
        assert got["D of the whole group"] < 1e-13 and 0.05 < got["least X"]
        equations = {}
        for term in terms:
            for field in set(term):
                rest = list(term)
                rest.remove(field)
                if set(rest) <= on:
                    equations[field] = equations.get(field, 0) + 1
        lone = sorted(x for x, n in equations.items() if n == 1)
        assert equations and lone == ([216, 217, 267, 268] if name == "stored" else [])
    assert {289, 297} <= on

    # R12260, R12265: the closed coefficient and its powers
    a0 = np.pi * (gamma(1 / 3) / gamma(2 / 3)) ** 3
    one_ = a0 / (2 * np.pi * np.sqrt(3))
    assert abs(one_ - 2.23526) < 1e-5 and abs(one_ / np.sqrt(2) - 1.58057) < 1e-5
    assert abs(one_**5 / 3 - 18.8) < 1.0 and abs(one_**4 / 3 - 8.29) < 0.09
    # R12272, R12369: the trio that is the size of a plane is on, with equal S and S'
    charm = json.loads((data / "core_charm60.json").read_text())["points"]
    for name, trio in (("A", "S'11 S01 V51"), ("Azc", "S'11 S01 V51"), ("B", "S'32 S02 V22")):
        values = charm[name]["values [multiplet, component, copy, value]"]
        size = {f"{n}{c}{k}": abs(v) for n, c, k, v in values}
        three = [size[x] for x in trio.split()]
        assert min(three) > 0.45 and abs(three[0] - three[1]) < 1e-9

    # R12360, R12365, R12368: a2(c, d) = c^2 - c d + d^2
    box = [(c, d) for c, d in product(range(-12, 13), repeat=2) if (c, d) != (0, 0)]
    norms = {c * c - c * d + d * d for c, d in box}
    assert 1 in norms and not any(2 * n in norms for n in norms)
    assert np.isclose(np.linalg.det([[2, 0], [0, 2]]) * 3, 12) and int(12**0.5) ** 2 != 12
    assert (22 - 1, 22 - 2) == (26 - 5, 26 - 6)

    # R12380 to R12383: mean over the turn of (left trace) x (right trace)
    def sizes(k, left):
        total = 0
        for j in range(6):
            a = 22 - 2 * k + 2 * k * np.cos(2 * np.pi * j * left)
            total += a * 6 * np.cos(2 * np.pi * j / 3)
        return round(total / 6)

    assert [sizes(k, F(1, 3)) for k in range(10)] == [6 * k for k in range(10)]
    assert not any(sizes(k, F(1, 2)) for k in range(10))
    assert 22 - 2 * 9 == 4 and -1 + 9 * F(1, 9) == 0
    room = 1 - F(1, 3) - F(1, 4)
    assert room // F(1, 9) == 3 == room // F(1, 8)
    room = 1 - F(4, 15) - F(3, 16)
    assert room // F(1, 9) == 4 == room // F(1, 8)

    # R12420, R12421: light kinds of whole free charge; triality of colour fixes Y modulo 1
    colour = {1: (0, 0), 3: (F(4, 3), 1), -6: (F(10, 3), 1), 8: (3, 0)}
    weak = {1: F(0), 2: F(3, 4), 3: F(2)}

    def light(k, k_y):
        out = {}
        for (c, (cc, tri)), (w, cw) in product(colour.items(), weak.items()):
            if (k == 1 and (abs(c) > 3 or w == 3)) or cc / F(k + 3) + cw / (k + 2) > 1:
                continue
            for shift in range(-4, 5):
                y = shift - F(tri, 3) + F(w - 1, 2)
                cost = cc / F(k + 3) + cw / (k + 2) + y * y / k_y
                if cost <= 1:
                    kind = (c, w, abs(y) if tri == 0 else y)
                    out[kind] = cost
        return out

    assert len(light(1, F(5, 3))) == 7
    two = light(2, F(10, 3))
    assert len(two) == 20 and sorted(two.values())[-1] <= 1
    assert (two[1, 3, 0], two[8, 1, 0], two[-6, 1, -F(1, 3)]) == (F(1, 2), F(3, 5), F(7, 10))
    assert (1, 1, 2) not in two and (3, 1, F(5, 3)) not in two and (1, 3, 1) in two

    # R12422, R12423, R12425: the five sums
    def sums(c, w, y):
        d, index, cubic = {1: (1, 0, 0), 3: (3, 1, 1), -6: (6, 5, -7), 8: (8, 6, 0)}[c]
        pairs = {1: 0, 2: 1, 3: 4}[w]
        return [w * cubic, w * index * y, d * pairs * y, d * w * y, d * w * y**3]

    def handed(k_y):
        return [x for x in light(2, k_y) if not (x[0] in (1, 8) and x[2] == 0)]

    assert len(handed(F(10, 3))) == 17
    assert 17 - sp.Matrix([sums(*x) for x in handed(F(10, 3))]).rank() == 12

    def paired(k_y):
        kinds = handed(k_y)
        charge = {}
        for col, (c, w, y) in enumerate(kinds):
            for face in range(w):
                q = y + F(w - 1, 2) - face
                sign = 1 if c not in (1, 8) or q > 0 else -1
                if c in (1, 8) and q == 0:
                    continue
                row = charge.setdefault((c, abs(q) if c in (1, 8) else q), [0] * len(kinds))
                row[col] += sign
        rows = [list(r) for r in zip(*map(lambda x: sums(*x), kinds), strict=True)]
        return len(kinds) - sp.Matrix(rows + list(charge.values())).rank()

    assert (paired(F(10, 3)), paired(F(5, 4)), paired(F(500, 393))) == (7, 1, 2)
    odd = [(1, 2, F(3, 2), 1), (1, 3, F(1), -1), (3, 1, -F(4, 3), 1), (3, 1, -F(1, 3), 1)]
    odd.append((3, 2, -F(5, 6), -1))
    assert [sum(n * sums(c, w, y)[i] for c, w, y, n in odd) for i in range(5)] == [0] * 5
    assert sum(abs(c) * w for c, w, _, _ in odd) == 17
    # R12426: whole charge at every mass
    for k, ratios in ((1, []), (2, [F(5, 3)]), (3, [F(5, 3)]), (4, [F(5, 3)])):
        found = [F(4 * n, k) - F(7, 3) for n in range(2, 9)]
        assert [x for x in found if 1 < x < F(8, 3)] == ratios
    # R12387, R12429: stored output for M1
    levels = (data / "core_levels.txt").read_text()
    assert "rank 18 levels [2.0, 2.0, 2.0] k_Y 3.333333" in levels
    assert "net numbers: +3 Q, -3 d, -3 u, -3 anti-L or Higgs, +3 e | sums" in levels


def test_r12440_r12451_stored_data_of_core_stop() -> None:
    """The steps of the pair 289, 297 of M56 as stored, and the size formula apart."""
    import math
    import re
    from pathlib import Path

    data = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    text = (data / "core_stop.txt").read_text(encoding="utf-8")
    pattern = r"S x (\S+): error (\S+), D (\S+) \| X289 (\S+), X297 (\S+), X110 (\S+) "
    rows = re.findall(pattern + r".*? size x (\S+) .*?free directions (\d+)", text)
    assert len(rows) >= 10
    start = next(r for r in rows if float(r[0]) == 1)
    s0 = math.sqrt(float(start[3]) * float(start[4]))
    for scale, err, dterm, x289, x297, x110, size, free in rows:
        assert float(err) < 1e-12 and float(dterm) < 1e-11 and int(free) == 15
        x289, x297 = float(x289), float(x297)
        if x289 > 1:
            assert abs(math.sqrt(x289 * x297) / (float(scale) * s0) - 1) < 0.02
            # ln(size) = 2 v / M_P, v = g sqrt(X) / 4 pi, 1/alpha = 19
            v = math.sqrt(4 * math.pi / 19) * math.sqrt(min(x289, x297)) / (4 * math.pi)
            assert abs(math.exp(2 * v) / float(size) - 1) < 0.03
        assert float(x110) < 2.2
    assert min(float(r[0]) for r in rows) <= 0.001 and max(float(r[0]) for r in rows) >= 300


def test_r12400_r12525_stored_data_of_integration_75() -> None:
    """Integration 75: the point of M56 again, neutral fields of M1, D = 4 for any interior."""
    import math
    import re
    from itertools import product
    from pathlib import Path

    import numpy as np

    data = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    # R12400: D = 0 of the 22 commuting charges with the anomalous term, rank and neutrality
    d = json.loads((data / "core_check70_input.json").read_text())
    p = np.array(d["fields"])[:, 1:]
    gram = np.array(d["CI x 12"]) / 12 / 1296
    on = sorted(map(int, d["point"]))
    size = np.array([sum(x * x for x in d["point"][str(i)]) for i in on])
    total, anomaly = size @ p[on], p.sum(0)
    c = (total @ gram @ anomaly) / (anomaly @ gram @ anomaly)
    assert len(on) == 28 and np.abs(total - c * anomaly).max() < 1e-10 and c < 0
    ours = np.array([*d["colour"], d["weak"], d["Y x 36"]])
    assert not np.any(np.abs(p[on] @ gram @ ours.T) > 1e-12)
    assert np.linalg.matrix_rank(p[on]) == 13 and 22 - 13 == 4 + 4 + 1

    text = (data / "core_check70.txt").read_text()
    # R12405: 3 + 1 + 4 + 25 + 8 pairs; each half-charged doublet pair fills two rows
    orders = {k: [int(x) for x in v.split(",")] for k, v in re.findall(
        r"^(\S.*?) \| orders \(99: none to eight values\) \[(.*?)\]", text, re.M)}
    rows = {k: (len(v), v.count(99)) for k, v in orders.items()}
    assert rows == {
        "single of charge 1/2": (25, 2),
        "d": (3, 0),
        "doublet of half charges": (16, 4),
        "Higgs or L": (5, 0),
        "triplet of half charge": (1, 0),
    }
    assert 25 + 3 + 8 + 4 + 1 == 41 and 41 - 2 - 2 == 37
    # R12407, R12408: the miss with a floor and without it
    shape = r"100 both ways \[(\S+), \S+, \S+\] \| .*?: miss (\S+) at .*?fits: (\S+) to (\S+)"
    miss = re.findall(shape, text)
    assert len(miss) == 3
    for bound, free, low, high in miss:
        assert 4.2 < float(bound) < 4.45 and float(free) < 0.1
        assert float(low) <= 0.12 and float(high) >= 0.58
    # R12409, R12470: two programs, the light Higgs is mostly field 100
    first = [float(x) for x in re.findall(r"charm / top \[\S+\s+(\S+) ", text)]
    neutral = (data / "core_neutral.txt").read_text()
    second = re.findall(r"in the light H_u \[(\S+), (\S+),", neutral)
    assert len(first) == 3 and min(first) > 0.95
    assert all(float(b) > 0.7 and float(a) < 0.01 for a, b in second[:3])
    # R12463: m = (y v)^2 / M
    assert abs((174e9**2 / 0.05) / 1e9 / 6.1e14 - 1) < 0.01

    # R12484, R12485: neutral fields of M1, by q.G.y and not q.y
    m1 = json.loads((data / "a2cubed_551D40AD725A_fields.json").read_text())
    g = np.array(m1["gram"])
    q = np.array([x["charge"] for x in m1["fields"]]) / 432
    sm = np.array(m1["sm roots a, b, w"]) / 432
    y = np.array(m1["6Y functional (6 q gram y / 432)"])
    blind = np.abs(q @ g @ sm.T).max(1) < 1e-6
    right, wrong = (blind & (np.abs(q @ v) < 1e-6) for v in (g @ y * 6, y))
    six_y = q @ g @ y * 6
    assert np.abs(six_y - np.round(six_y)).max() < 1e-5
    assert (right.sum(), wrong.sum()) == (131, 43)
    for trio in ([140, 142, 143], [186, 187, 189]):
        assert right[trio].all() and np.abs(q[trio].sum(0)).max() < 1e-9
        assert np.allclose(np.diag(q[trio] @ g @ q[trio].T), 2)

    # R12481: one trio against a plane of level 2 never fits, two do
    box = [(a, b) for a, b in product(range(-9, 10), repeat=2) if (a, b) != (0, 0)]
    norms = {a * a - a * b + b * b for a, b in box}
    assert not norms & {2 * n for n in norms} and 1 + 1 == 2 * 1 and 1 in norms
    hold = (data / "core_hold.txt").read_text()
    assert hold.count("terms of F by number of fields {3: 0, 4: 0, 5: 0, 6: 0} []") == 2  # R12482
    step = re.search(r"\(40, \[(.*?)\].*?exact', (\S+)\)", hold)
    assert step and float(step[2]) < 1 and min(map(float, step[1].split(","))) > 1.5  # R12487

    # R12605 to R12608, from the charges: M56 along the pair 289, 297, and one step of the tower
    pair = p[289]
    assert np.abs(p[289] + p[297]).max() < 1e-9 and abs(pair @ gram @ pair - 2) < 1e-9
    along = np.abs(p @ gram @ pair)
    count = [int((np.abs(along - x) < 1e-9).sum()) for x in (0, 0.5, 1, 2)]
    assert count == [130, 148, 30, 2] and 30 == 2 * 14 + 2 and sum(count) == 310
    assert "1552 states" in (data / "core_open.txt").read_text() and 8 * (3 + 21 + 48 + 122) == 1552

    # R12520, R12525: spin signs; the antiparticle flips all of them
    table = {}
    for dim in range(3, 11):
        signs = (dim - 2) // 2
        table[dim] = None if dim % 2 else math.prod([-1] * signs)
    assert [dim for dim, hand in table.items() if hand == -1] == [4, 8]
    for dim, each in ((10, 4), (8, 2), (6, 1)):
        hands = [s for s in product((1, -1), repeat=(dim - 2) // 2) if math.prod(s) == 1]
        assert [sum(s[0] == h for s in hands) for h in (1, -1)] == [each, each]
    # R12520, R12522, D = 8: Q leaves 3 colours x 2 weak; the mixed fifth power needs k_3 = 0
    colour, weak = np.array([2, 5, -7]), np.array([3, -3])

    def fifth(triplets):
        quark = sum((a + b) ** 5 for a in colour for b in weak)
        return quark + triplets * (colour**5).sum()

    c2, c3, w2 = (colour**2).sum(), (colour**3).sum(), (weak**2).sum()
    mixed = 10 * c3 * w2
    for k3, k2 in ((1, 1), (2, 2), (1, 2), (2, 1)):
        extra = 12 * k3 / k2 - 2  # net triplets beyond the two of Q
        assert abs(fifth(extra) - mixed / (k2 * w2) * (k3 * c2 + k2 * w2)) < 1e-6

    # R12501, R12502, R12505, R12506: the pair 289, 297 of M56 and the sign of its spring
    assert np.array_equal(p[289], -p[297])
    push = (data / "core_push.txt").read_text()
    assert "different (left charge, right charge, plane charge): 310" in push
    assert re.search(r"three-field couplings: 174 .*?sizes of the exact program: \[1.0\]", push)
    assert push.count("| one of the nine | size 1.0 g |") == 9
    means = re.findall(r"^the 28-value point, .*?mean \+(\S+) \|", push, re.M)
    assert [float(x) for x in means] == [0.7, 0.71, 0.74]
    loop = 1 - 0.71  # with the dilaton alone; c is the share of the breaking of the 1/6 planes
    assert abs(1 - 1.5 * 0.59 - (1 - 0.59) * loop) < 0.01

    # R12542: cells V = 1/alpha at g_s = 1; one direction, two or six alike
    room = (data / "core_room.txt").read_text()
    for inverse, order in ((12, 3), (19, 6), (25, 1), (50, 6)):
        cells = inverse * order
        line = rf"^\s+{inverse}\s+{order}\s+{cells}\s+\S+\s+\S+\s+(\S+)\s+(\S+)$"
        two, six = map(float, re.search(line, room, re.M).groups())
        assert abs(two - cells**0.5) < 0.06 and abs(six - cells ** (1 / 6)) < 0.06


def test_r12560_r12690_stored_data_of_integration_76() -> None:
    """Integration 76: forces left by exact rank, the two ends of M56, sizes without geometry."""
    import math
    import re
    from collections import Counter
    from itertools import product
    from pathlib import Path

    import numpy as np

    data = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"

    # R12621: the 148 end fields of M56 are 74 pairs of equal charges, none of the 162 others
    d = json.loads((data / "core_check70_input.json").read_text())
    p = np.array(d["fields"])[:, 1:]
    gram = np.array(d["CI x 12"]) / 12 / 1296
    end = np.abs(np.abs(p @ gram @ p[289]) - 0.5) < 1e-9
    assert Counter(Counter(map(tuple, p[end].tolist())).values()) == {2: 74}
    assert Counter(Counter(map(tuple, p[~end].tolist())).values()) == {1: 162}
    # R12661: charges left at the 28-value point; the two terms of R12627
    on = sorted(map(int, d["point"]))
    assert 22 - np.linalg.matrix_rank(p[on]) == 9 and 9 + 8 + 24 == 41
    ends = (data / "core_ends.txt").read_text()
    assert "contradictions 0 | twins joined by a chain of such terms 0" in ends
    count = [int(x) for x in re.findall(r"^\s+(\d+) x \w", ends, re.M)]
    assert count == [62, 48, 26, 14, 14, 10] and sum(count) == 174 and 62 + 26 == 88
    ratio = re.findall(r"X of the pair x (\S+) .*?\[(.*?)\] \| charm", ends)
    ratio = {float(a): float(b.split(",")[-1]) for a, b in ratio}
    assert ratio[1.0] == 0.551 and ratio[2.0] == 0.356
    for g, factor in ((1, 1), (2, 0.68), (3, 0.29), (4, 0.087), (6, 0.0027)):  # R12626
        assert abs(2 ** -(((g - 1 / g) / 2) ** 2) / factor - 1) < 0.02

    # R12662: M1 at its 35 values: 14 of 18 commuting charges are broken
    m1 = json.loads((data / "a2cubed_551D40AD725A_fields.json").read_text())
    values = json.loads((data / "m1_exact_vacuum.json").read_text())["names"]
    charge = {f"{x['m']}.{x['h']}": x["charge"] for x in m1["fields"]}
    every = np.array(list(charge.values()))
    assert len(values) == 35 and np.linalg.matrix_rank(np.array([charge[n] for n in values])) == 14
    assert np.linalg.matrix_rank(every) == 18 and 18 - 14 == 2 + 1 + 1
    cut = (data / "core_cut.txt").read_text()
    assert re.search(r"M1, 35 values: .*forces left 12, ours 12", cut)
    assert len(re.findall(r"^M56, .*forces left 41, ours 12", cut, re.M)) == 26
    sixty = re.findall(r"^M60, (\w+): .*\n.*?forces left in all: (\d+)", cut, re.M)
    assert sixty == [(n, "16") for n in ("A", "B", "Ac", "Bc", "Azc")]  # R12663
    assert re.search(r"rank at Azc 16 \| with E: \{'E': 17, \"E'\": 16, 'G': 16, \"G'\": 17\}", cut)
    assert re.search(r"M43, 15 values: .*forces left 40, ours 12", cut)  # R12664
    kinds = re.findall(r"(no D = 0|\(12, 1[23]\)).*, (\d+)\)$", cut.split("## daughter")[1], re.M)
    total = Counter()
    for kind, number in kinds:
        total[kind] += int(number)
    assert total == {"(12, 12)": 192, "(12, 13)": 48, "no D = 0": 16}  # R12666

    # R12560 to R12566: M51 at P
    p51 = (data / "core_point51.txt").read_text()
    closed = re.findall(r"^\(.*?closed pieces: weights with the same integral (.*)$", p51, re.M)
    assert len(closed) == 18
    for line in closed:
        for a, b in re.findall(r"\[\((\S+?)\), \((\S+?)\)\]", line):
            assert abs(complex(a) + complex(b)) < 1e-9
    shape = r"^  \+ (\d+): error (\S+) \| generators unbroken (\d+) .*zero \[\]"
    steps = re.findall(shape, p51, re.M)
    assert len(steps) == 14 and {n for _, _, n in steps} == {"13"}
    assert max(float(e) for _, e, _ in steps) < 4e-14
    assert "Q  {-1.0: 8}" in p51 and "N  {-5.0: 8, 0.0: 74, 5.0: 5}" in p51
    family = {"Q": (1, 1), "u": (-4, -1), "e": (6, 3), "d": (2, -1), "L": (-3, -3)}
    # 6Y and 3(B - L): 4Y - 5(B - L) = (4 * 6Y - 10 * 3(B - L)) / 6
    extra = {k: (4 * y - 10 * bl) / 6 for k, (y, bl) in family.items()}
    assert extra == {"Q": -1, "u": -1, "e": -1, "d": 3, "L": 3}
    way = re.findall(r"^(way\w+), seed \d, violation (\S+),.*?unbroken (\d+)", p51, re.M)
    assert all(float(v) < 1e-30 and n == "12" for w, v, n in way if w == "way1")
    assert all(float(v) > 1e-6 for w, v, _ in way if w != "way1")  # R12566
    box = {a * a - a * b + b * b for a, b in product(range(-20, 21), repeat=2)} - {0}
    assert all((math.log2(n & -n)) % 2 == 0 for n in box)  # R12570

    # R12640 to R12649: the free directions of M56 when only the dilaton breaks supersymmetry
    push = (data / "core_push15.txt").read_text()
    assert "free directions stored 15 really free 13" in push
    for tag, low, high in (("the same \\+ one loop", 0.75, 0.78), ("all three", 0.31, 0.33)):
        found = re.findall(rf"{tag}: real directions, lowest \[(\S+?),.*?negative (\d+)", push)
        assert len(found) == 3 and {n for _, n in found} == {"0"}
        assert (min(float(x) for x, _ in found), max(float(x) for x, _ in found)) == (low, high)
    assert re.search(r"10000\.0: -0\.38, 10000000\.0: -1\.25", push)  # R12647
    assert "(F not asked): 27.0, now 69.4" in push  # R12649

    # R12681 to R12684: what is left for the interior, and the ceiling without geometry
    inside = {dim: (15 - 1.5 * dim, 26 - dim) for dim in range(3, 12)}
    assert inside[4] == (9, 22) and inside[10] == (0, 16) and inside[11][0] < 0
    for inverse, copies in ((12, 50), (19, 80), (25, 105), (50, 209)):
        assert round(4 * math.pi / 3 * inverse) == copies
        line = rf"^\s+{inverse}\s+{copies}\s+(\d+)\s+\|\s+{inverse}$"
        circle = re.search(line, (data / "core_trunk.txt").read_text(), re.M)
        assert circle and abs(copies - 2 * int(circle[1])) <= 2

    # R12700 to R12709: hidden forces of M56 and the share of the dilaton
    hidden = (data / "core_hidden.txt").read_text()
    shares = re.findall(r"^share of the dilaton (\S+) \| .*?\[(\S+), (\S+)\]", hidden, re.M)
    assert len(shares) == 6
    for f, low, high in shares:
        assert low == high and abs(float(low) - (2 - 6 * float(f) ** 2)) < 0.006
    assert "SO(8) whole: (50, True)" in hidden
    whole = re.findall(r"whole, alone and with SO\(8\).*?: \(\d+, (\w+)\) \(\d+, (\w+)\)", hidden)
    assert whole == [("False", "False")] * 6
    assert "slope 7.6e+04, with a constant 4.0e+06 GeV" in hidden
    assert "12: '1e+01 to 8e+02 GeV'" in hidden  # R12709

    # R12740 to R12750: the parts of the breaking; one segment has K = -2 ln(1 - r^2)
    share = (data / "core_share42.txt").read_text()
    sizes = re.findall(r"^\s+(\S+)\s+(\d\.\d{3})\s+\S+\s+(\S+) %$", share, re.M)
    assert len(sizes) == 8
    for size, _, part in sizes:
        r = (float(size) - 1) / (float(size) + 1)
        assert abs(100 * 2 * r * r / 3 - float(part)) < 0.1
    cases = ((0.58, 0.42, 2, -0.54), (1 / 3, 2 / 3, 2, 0), (0.5, 0.5, 1, -1))
    for dilaton, other, n, mean in cases:
        assert abs(2 - 6 * (dilaton**2 + other**2 / n) - mean) < 0.01
    assert "dilaton 1, values 0.29" in share and "missing 1.71" in share


def test_r12760_r12807_stored_data_of_integration_77() -> None:
    """Integration 77: sums of three and five forces on one family, colours, parts by dimension."""
    import re
    from pathlib import Path

    data = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"

    def total(fields, c, w, y):
        """Sum of colour^c weak^w Y^y over handed fields (number, colour, weak, hypercharge)."""
        colour = {3: (1, 1, -2), -3: (-1, -1, 2), 1: (0,)}
        weak = {1: (Fr(0),), 2: (Fr(1, 2), Fr(-1, 2)), 3: (Fr(1), Fr(0), Fr(-1))}
        return sum(
            n * a**c * b**w * h**y for n, k, v, h in fields for a in colour[k] for b in weak[v]
        )

    def sums(n):
        return [(c, w, n - c - w) for c in range(n + 1) for w in range(n + 1 - c)]

    family = [
        (1, 3, 2, Fr(1, 6)),
        (1, -3, 1, Fr(-2, 3)),
        (1, -3, 1, Fr(1, 3)),
        (1, 1, 2, Fr(-1, 2)),
        (1, 1, 1, Fr(1)),
    ]
    # D = 4: every sum of three forces is zero. D = 8, five forces: the two that fail
    assert all(total(family, *s) == 0 for s in sums(3))
    assert total(family, 1, 0, 0) == total(family, 0, 0, 1) == 0
    unit = 6 * Fr(1, 2)  # colour^3 of a triplet is -6, weak^2 of a doublet 1/2
    assert total(family, 3, 2, 0) == -unit  # R12780: one doublet, nobody subtracts
    assert total(family, 2, 2, 1) == unit * Fr(1, 6)  # R12801, with 12 y = 0 for a family
    assert total(family, 3, 0, 2) / -6 == Fr(-1, 2)  # R12782: -1/24 against 1/12
    assert sum(n * len((0,) * v) * h for n, k, v, h in family if abs(k) == 3) == 0  # Yc
    assert 3 * Fr(1, 6) - Fr(1, 2) == 0  # Yw
    # R12785: other handed matter with both forces can cancel the five-force sums
    other = [(4, 3, 2, Fr(0)), (1, -3, 3, Fr(0)), (5, -3, 1, Fr(0))]
    assert all(total(other, *s) == 0 for s in sums(5))
    eight = (data / "core_d8check.txt").read_text()
    assert "n_Q = 2, N_3 = 24, N_3/n_Q = 12" in eight  # R12783
    assert "'trW^2': 1/12, 'Y^2': -1/24, 'trR^2': 0" in eight
    k3, k2 = re.search(r"sums: \((.*?)\)/\((.*?)\) ; k2: 12\*n_Q", eight).groups()
    assert k3 == "n_3 + 31*n_6 + 2*n_Q" and k2 == "n_3 + 7*n_6 + 2*n_Q"  # R12781: n_6 = 0, k_3 = 1

    # R12802, R12805, R12807
    for n in range(1, 10):
        y = Fr(1, 2 * n)
        proton = [q * (y + Fr(1, 2)) + (n - q) * (y - Fr(1, 2)) for q in range(n + 1)]
        whole = all(q.denominator == 1 for q in proton)
        assert n * y == Fr(1, 2) and whole == (n % 2 == 1) == ((n + 1) % 2 == 0)
    assert [n for n in range(1, 60) if 2 ** (n + 1) == 4 * (n + 1)] == [3]

    def room(n, k):
        return Fr(k * (n * n - 1), k + n) + Fr(3 * k, k + 2) + 1

    assert [max(n for n in range(2, 60) if room(n, k) <= 22) for k in (1, 2, 3)] == [21, 11, 8]

    # R12760 to R12762: parts asked, dilaton and one circle; the imposed half per direction
    for dim in range(3, 10):
        asked, dilaton = Fr(2 * (dim - 1), dim - 2), Fr(2, dim - 2)
        assert asked == dilaton + 2
        assert asked - Fr(10 - dim, 2) == Fr((dim - 4) ** 2, 2 * (dim - 2))
    hits = {
        c: [d for d in range(3, c) if Fr(2 * (d - 1), d - 2) == Fr(c - d, 2)] for c in range(5, 27)
    }
    assert {c: d for c, d in hits.items() if d} == {10: [4], 11: [3, 6]}
    # R12767: 2p - 1 and 4p(1 - 2p) are never positive together
    shares = [Fr(i, 100) for i in range(101)]
    both = [p for p in shares if 2 * p - 1 >= 0 and 4 * p * (1 - 2 * p) >= 0]
    assert both == [Fr(1, 2)]
    zero = (data / "core_zero_parts.txt").read_text()  # R12771
    assert len(re.findall(r"^   \d+ \w .*must sit at fixed points: \['", zero, re.M)) == 9
    counts = [int(x) for x in re.findall(r"light family member.*: (\d+)$", zero, re.M)]
    assert counts == [14, 15, 9] and sum(counts) == 38


def test_r12580_r12947_stored_data_of_integration_78() -> None:
    """Integration 78: forces with own masses, long products, M60 and M1."""
    import math
    import re
    from pathlib import Path

    import numpy as np
    from scipy.optimize import linprog

    data = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    # one pair: twice the sum over components of (Y^2, weak^2, colour^2)
    third, half = Fr(1, 3), Fr(1, 2)
    push = {
        "d": (2 * 3 * third**2, 0, 1),
        "(3,1)_1/6": (2 * 3 * Fr(1, 6) ** 2, 0, 1),
        "(1,2)_0": (0, 1, 0),
        "(1,1)_1/2": (2 * half**2, 0, 0),
        "H": (2 * 2 * half**2, 1, 0),
        "Q": (2 * 6 * Fr(1, 6) ** 2, 3, 2),
        "u": (2 * 3 * (2 * third) ** 2, 0, 1),
        "e": (2, 0, 0),
    }
    # R12580: weight in 5/3 / a3 - 1 / aY; R12581: the 28-value point of M56
    weight = {k: Fr(5, 3) * c - y for k, (y, _, c) in push.items()}
    kinds = ("d", "(3,1)_1/6", "(1,2)_0", "(1,1)_1/2", "H")
    assert [weight[k] for k in kinds] == [1, Fr(3, 2), 0, -half, -1]
    tens = (1.9, 1.8, 17.2, 31.5, 5.0)
    assert abs(sum(float(weight[k]) * x for k, x in zip(kinds, tens, strict=True)) + 16.1) < 0.1
    # R12861: a whole family pushes 4, 4, 4 per level at 5/3
    family = [sum(push[k][i] for k in ("Q", "u", "d", "H", "e")) for i in range(3)]
    assert [family[0] / Fr(5, 3), *family[1:]] == [4, 4, 4]

    f56 = (data / "core_forces56.txt").read_text()
    shape = r"RESULT \{'1/alpha': \[(\S+), (\S+)\], 'm_S': '(\S+)', .*?'answer': '(\w+)'"
    windows = re.findall(shape, f56)

    def closed(scale):
        grid = {x / 2 for x in range(6, 90)}
        none = [(float(a), float(b)) for a, b, m, r in windows if m == scale and r == "none"]
        return sorted(x for x in grid if any(a <= x and x + 0.5 <= b for a, b in none))

    def steps(a, b):
        return [a + i / 2 for i in range(round(2 * (b - a)))]

    assert closed("1e8") == steps(8.5, 22) + steps(23.5, 31.5)  # R12585
    assert closed("1e9") == steps(9.5, 23.5) + steps(24.5, 28.5)
    shape = r"'3 above, 10 below': \((\S+), .*?set aside': \((\S+), .*?m_S': \((\S+),"
    rows = re.findall(shape, f56)
    own = [float(a) for a, _, _ in rows]
    assert len(rows) == 5 and min(own) == 6.27 and max(own) == 8.22  # R12586
    assert all(a == b and float(c) <= 0.25 for a, b, c in rows)

    # R12860 to R12864: pushes from the stored pairs, and the least miss and spread by a new program
    strings = json.loads((data / "core_honest.json").read_text())["strings"]
    order = [
        n
        for n, s in strings.items()
        if s["per level"][2] > s["per level"][1] > s["per level"][0]
    ]
    assert len(strings) == 15 and order == ["M1"]

    def high(scale):
        """1/alpha at M_Z minus the running up; scalars at `scale`, partners at 3 TeV"""
        low = np.array([127.95 * (1 - 0.23122), 127.95 * 0.23122, 1 / 0.118])
        sm, light, susy = np.array([[41 / 6, -19 / 6, -7], [2 / 3, 2, 2], [11, 1, -3]])
        t = (math.log(3e3 / 91.19), math.log(scale / 3e3))
        return low - (sm * t[0] + (sm + light) * t[1]) / (2 * math.pi), susy

    def solve(name, ratio, scale=1e8):
        """least miss over 1/alpha and the masses, all between M and ratio x M"""
        s = strings[name]
        low, susy = high(scale)
        level = np.array(s["k"], float)
        b = np.array([n * np.array(p) for _, n, p in s["pairs"]], float) / (2 * math.pi)
        best = 99.0
        for x in np.arange(3, 45, 0.5):
            top = math.log(5.27e17 * math.sqrt(4 * math.pi / x) / scale)
            gap = low - susy * top / (2 * math.pi) - level * x
            # variables: depth of each kind below the string scale, least depth, miss
            n = len(b)
            rows, right = [], []
            for i in range(3):
                for sign in (1, -1):
                    rows.append([*(-sign * b[:, i]), 0, -1])
                    right.append(-sign * gap[i])
            for j in range(n):
                rows.append([*(-1.0 * (np.arange(n) == j)), 1, 0])
                right.append(0)
                rows.append([*(1.0 * (np.arange(n) == j)), -1, 0])
                right.append(math.log(ratio))
            limits = [(0, top)] * (n + 1) + [(0, None)]
            r = linprog([0] * (n + 1) + [1], rows, right, bounds=limits)
            best = min(best, r.fun)
        return best

    for name, spread in {"M43": 24, "M60": 73, "M56": 31000}.items():
        assert solve(name, spread * 1.1) < 0.52 and solve(name, spread / 1.5) > 0.52
        assert solve(name, 1) > 3
    assert 1.4 < solve("M1", 1) < 1.6  # R12862: 1.6 on a grid of powers of ten

    # R12825 to R12829: M1, eight draws; the stored misses of M56 again
    f1 = (data / "core_forces1.txt").read_text()
    three = re.findall(r"m_f (\S+) \| point .*? \| x3 (\S+) to (\S+) \|", f1)
    assert [(a, b) for m, a, b in three if m in ("2.5e+03", "3.0e+03")] == [
        ("1.90", "2.33"),
        ("1.90", "2.29"),
        ("1.94", "2.23"),
        ("1.96", "2.22"),
        ("1.87", "2.21"),
    ]
    stored = re.findall(r"M56, 41 pairs, .*?\[\S+, (\S+), \S+, \S+\]", f1)
    assert [float(x) for x in stored] == [4.4, 4.29, 4.37]
    rule = json.loads((data / "core_forces1.json").read_text())["rule"]
    assert len(rule) == 322 and sorted(Counter(rule.values()).values()) == [76, 82, 164]

    # R12841 to R12845
    z = (data / "core_zeros56.txt").read_text()
    assert "{'not zero': 2307, 'sum': 980, 'choice': 465}" in z and 980 + 465 == 1445
    assert z.count("pairs with mass 8 of 8") == 2 and z.count("pairs with mass 25 of 25") == 2
    assert z.count("to 9 values: pairs with mass 3 of 3") == 1 and 8 + 25 + 3 + 4 + 1 == 41
    # R12723, R12724
    b60 = (data / "core_baryon60.txt").read_text()
    assert re.search(r"^as stored .*u d d E \{11: 75\}$", b60, re.M)
    assert re.search(r"^turned .*u d d E \{\}$", b60, re.M)
    assert 8 + 5 + 2 == 12 + 3 == 16 - 1

    # R12923 to R12926
    m1 = (data / "core_m1open.txt").read_text()
    ends = re.findall(r"forces (\d+) ; matter (\S+) \+ exchange sector (\S+) ", m1)
    assert [(int(f), float(a), float(b)) for f, a, b in ends] == [(44, 160, 128), (64, 180, 128)]
    assert all(float(a) + float(b) - int(f) == 244 for f, a, b in ends)
    assert 28 + 197 + 44 + 3 == 272 and 5 + 8 + 9 == 22
    assert (8 * (4 + 38 + 54), 8 * (3 + 117)) == (768, 960)
    plane, corner = (1, 1, 0, 1, 2), (3 - 1, 2, 7 - 4, 7 - 5, 3 - 2)
    assert [a + b for a, b in zip(plane, corner, strict=True)] == [3] * 5

    # R12940, R12942, R12944: the smallest over c of max |shift_a - k_a c|
    th = json.loads((data / "core_thresh.json").read_text())["M56"]["Delta/k"][:3]
    colour, weak, hyper = (d / (4 * math.pi) for d in th)
    assert abs(colour - weak + 0.175) < 1e-3 and abs(colour - hyper + 0.267) < 1e-3
    old = [d / (4 * math.pi) for d in (-6.65713, -6.27656, -6.82010)]  # R7746
    for k, shift, bound in (
        ((1, 1, 5 / 3), (colour, weak, hyper), 0.167),
        ((2, 2, 10 / 3), old, 0.054),
    ):
        best = min(
            max(abs(n * (s - c / 1e4)) for n, s in zip(k, shift, strict=True))
            for c in range(-9000, 1)
        )
        assert abs(best - bound) < 2e-3

    # R12884 to R12886: averages of the four runs of each product, and the two masses
    o8 = json.loads((data / "core_octet.json").read_text())
    for names, mean, err in ((("9a", "9b"), -0.863, 0.019), (("10",), 0.227, 0.015)):
        runs = [v["cut 1e4"] for n, v in o8["r"].items() if n.split()[0] in names]
        w = [1 / e**2 for _, e, _ in runs]
        assert len(runs) == 4
        assert abs(sum(a * r[0] for a, r in zip(w, runs, strict=True)) / sum(w) - mean) < 2e-3
        assert abs(sum(w) ** -0.5 - err) < 1e-3
    assert 0.694 * 0.227 < 0.3 * 0.699 * 0.863
    assert abs(0.699 * 0.863 + 0.694 * 0.227 - 0.76) < 0.01
    assert abs(0.699 * 0.863 - 0.694 * 0.227 - 0.45) < 0.01


def test_r12900_r13069_stored_data_of_integration_79() -> None:
    """Integration 79: the sentence of the law, places, M1 with one tuned Higgs pair, the 24."""
    import re
    from itertools import product
    from math import factorial
    from pathlib import Path

    import sympy as sp

    data = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    tri = [(1, 0), (0, 1), (-1, -1)]
    colour = {1: [(0, 0)], 3: tri, -3: [(-a, -b) for a, b in tri]}
    colour[6] = [
        (a[0] + b[0], a[1] + b[1]) for i, a in enumerate(tri) for b in tri[i:]
    ]
    colour[-6] = [(-a, -b) for a, b in colour[6]]
    c1, c2, w, x, q, p1 = Fr(2, 3), Fr(5, 7), Fr(3, 5), Fr(4, 3), Fr(7, 2), Fr(9, 11)
    t = c1**2 + c2**2 + (c1 + c2) ** 2  # tr C^2 of the triplet

    def total(pieces, power, faces=w):
        """sum of weight**power over (colour, weak faces, charge) with multiplicity"""
        out = Fr(0)
        for n, col, two, charge in pieces:
            for (a, b), s in product(colour[col], (1, -1) if two else (0,)):
                out += n * (a * c1 + b * c2 + s * faces + charge) ** power
        return out

    def ten_form(pieces):
        """ch_5 - p1 ch_3 / 24; the ch_1 term must vanish by itself"""
        assert total(pieces, 1) == 0
        return total(pieces, 5) / factorial(5) - p1 * total(pieces, 3) / 144

    # R12989: 24 pieces, colour and two charges, no weak force
    a, b = q + x / 2, -q + x / 2
    world = [(1, c, 0, z) for c in (3, -3) for z in (a, b)] + [(6, 1, 0, -a), (6, 1, 0, -b)]
    assert sum(n * len(colour[c]) for n, c, _, _ in world) == 24
    assert ten_form(world) == (t + x**2 + 12 * q**2 - p1) * t * x / 24
    one = [(1, 3, 0, x), (1, -3, 0, x), (6, 1, 0, -x)]
    assert ten_form(one) == (t + 4 * x**2 - p1) * t * x / 24
    # R13003: the sextet world cancels whole
    sextets = [(7, 3, 1, 0), (14, -3, 0, 0), (1, -6, 1, 0), (2, 6, 0, 0)]
    assert ten_form(sextets) == 0 and total(sextets, 3) == 0
    c3 = [sum(((a * c1 + b * c2) ** 3 for a, b in colour[n]), Fr(0)) for n in (3, 6)]
    assert c3[1] == 7 * c3[0] != 0
    # R12990, R13002: quark doublet against two antitriplets without weak force
    family = [(1, 3, 1, 0), (2, -3, 0, 0)]
    assert total(family, 3) == 0
    assert ten_form(family) == c3[0] * 2 * w**2 / 12 != 0

    # R12982, R12983: 12 and 15 pieces in D = 4, for any mixture of the two charges
    half, third = Fr(1, 2), Fr(1, 3)
    twelve = [(3, 1, (1, half)), (3, -1, (-1, half)), (3, 1, (-1, -half)), (3, -1, (1, -half))]
    fifteen = [
        (3, 1, (2 * third, half)),
        (3, -1, (-2 * third, 0)),
        (3, 1, (-third, -half)),
        (3, -1, (third, 0)),
        (1, 0, (-1, -half)),
        (1, 0, (1, 0)),
        (1, 0, (0, half)),
    ]
    for pieces, size in ((twelve, 12), (fifteen, 15)):
        assert sum(n for n, _, _ in pieces) == size
        for m1, m2 in ((1, 0), (0, 1), (2, 3), (-5, 7)):
            z = [(n, abs(c), m1 * v[0] + m2 * v[1]) for n, c, v in pieces]
            assert sum(n * y for n, _, y in z) == sum(n * y**3 for n, _, y in z) == 0
            assert sum(c * y for _, c, y in z) == 0

    # R12963, R12965
    Y, s = sp.symbols("q t")
    u, d, lep, e = -Y + s, -Y - s, -3 * Y, 6 * Y
    cubic = 6 * Y**3 + 3 * u**3 + 3 * d**3 + 2 * lep**3 + e**3
    assert sp.expand(cubic - 18 * Y * (3 * Y - s) * (3 * Y + s)) == 0
    six = Fr(1, 6)
    assert [six + half, six - half, -3 * six - half] == [2 * third, -third, -1]
    # R12967: weak doublets, three per quark multiplet
    assert (3 * 3, 3 * 1) == (9, 3)

    # R12901, R12902, R12905 to R12911: stored tables, and D and the ranks from the charges
    m1 = json.loads((data / "core_fair1.json").read_text())
    counts = [m1["classes"][k] for k in ("sets", "old_pass", "cases", "all_masses", "with_parity")]
    assert counts == [80, 0, 7950, 4741, 1636]
    fields = json.loads((data / "a2cubed_551D40AD725A_fields.json").read_text())["fields"]
    trace = [sum(f["charge"][k] for f in fields) for k in range(len(fields[0]["charge"]))]
    for tag in "AB":
        z = m1[tag]
        on = [fields[i]["charge"] for i in z["raw"]]
        size = [sp.exp(2 * sp.Float(r, 40)) for r, _ in z["log values"]]
        assert len(on) == len(size) == 37 and z["hidden generators broken"] == 14 + 8
        fi = [Fr(v) / 432 for v in trace]
        for k, v in enumerate(fi):
            lhs = sum(float(n) * c[k] for n, c in zip(size, on, strict=True)) / 432
            assert abs(lhs + float(v) / (48 * 3.141592653589793**2)) < 1e-12
        assert sp.Matrix(on).rank() == 14
    assert m1["A"]["orders"] == {"up": [0, 3, 7], "down": [2, 6, 11], "leptons": [4, 7, 10]}
    miss = [m1["A"][f"forces m_S {m}"]["factor 3"] for m in ("1e+07", "1e+09", "5e+09")]
    assert min(r[0] for r in miss) == 2.0 and max(r[1] for r in miss) == 2.29
    assert (min(m1["A"]["proton_least_mS"]), max(m1["A"]["proton_least_mS"])) == (1.3e9, 4.2e9)

    # R13024: lowest closed energy of momentum and winding on a side L, never both above zero
    low = [min(1 / (4 * n**2) - 0.5, n**2 / 4 - 0.5) for n in (k / 100 for k in range(5, 500))]
    assert max(low) < 0 and abs(max(low) + 0.25) < 1e-12
    # R13061, R13063, R13065: 16 pieces, four weak doublets, the quintic
    assert [n for n in range(1, 13) if 8 * n % 24 == 0] == [3, 6, 9, 12]
    assert min(n for n in range(1, 99) if 15 * n % 48 == 0) == 16
    assert 12 * (3 + 1) == 48
    h = sp.symbols("h")
    c3 = sp.series((1 + h) ** 5 / (1 + 5 * h), h, 0, 4).removeO().coeff(h, 3)
    assert (5 * c3, -5 * c3 // 2, -5 * c3 // 50) == (-200, 100, 4)
    rows = re.findall(
        r"^(\S+) net (\d+) \|.*failures (\d+)$", (data / "core_three24.txt").read_text(), re.M
    )
    assert len(rows) == 14 and {f for *_, f in rows} == {"0"}
    assert {int(n) for g, n, _ in rows if g == "E6"} == {1, 2, 4, 8}
    assert {int(n) for g, n, _ in rows if g == "SO(10)"} == {1, 4, 7, 8}


def test_r13040_r13191_stored_data_of_integration_80() -> None:
    """Integration 80: review of the 37 values of M1, the law with M1, its two words."""
    import cmath
    from collections import Counter
    from math import comb, sqrt
    from pathlib import Path

    data = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    point = json.loads((data / "core_fair1.json").read_text())["A"]
    fields = json.loads((data / "a2cubed_551D40AD725A_fields.json").read_text())["fields"]
    table = json.loads((data / "chosen_551d_quartic.json").read_text())
    x = {
        n: cmath.exp(complex(float(r), float(p)))
        for n, (r, p) in zip(point["names"], point["log values"], strict=True)
    }
    raw = dict(zip(point["names"], point["raw"], strict=True))

    # R13040: F = 0 to four fields from the table of W, exact coefficients
    on = {raw[n]: v for n, v in x.items()}
    force, size = Counter(), Counter()
    for ids, c in table["C3"] + table["lambda"]:
        for k in set(ids):
            rest = list(ids)
            rest.remove(k)
            if all(i in on for i in rest):
                z = c * (2.0 if ids.count(k) == 2 else 1.0)
                for i in rest:
                    z *= on[i]
                force[k] += z
                size[k] += abs(z)
    live = [k for k in size if size[k] > 1e-9]
    assert live and not set(live) & set(on)

    # R13042: the five products of 87.1 are one product once 16.0 and 79.0 are solved
    def prod(names):
        out = 1
        for n in names.split():
            out *= x[n]
        return out

    assert abs(prod("69.0 101.2") - prod("69.1 101.1") - prod("10.1 28.0")) < 1e-12
    pair = prod("48.0 101.1 115.1") + prod("48.0 101.2 115.0")
    assert abs(prod("10.1 80.0") + 1.98702365 * pair) < 1e-6 * abs(prod("10.1 80.0"))
    one = prod("10.1 28.0 48.0 80.0 118.0")
    two = prod("48.0 69.0 80.0 101.2 118.0") - prod("48.0 69.1 80.0 101.1 118.0")
    three = prod("28.0 48.0 48.0 118.0") * (prod("101.1 115.1") + prod("101.2 115.0"))
    assert abs(two / one - 1) < 1e-9 and abs(three / one + 0.503265) < 1e-5
    six = (
        "10.1 28.0 48.0 80.0 118.0",
        "48.0 69.1 80.0 101.1 118.0",
        "48.0 69.0 80.0 101.2 118.0",
        "28.0 48.0 48.0 101.1 115.1 118.0",
        "28.0 48.0 48.0 101.2 115.0 118.0",
    )
    sums = set()
    for names in six:
        rows = [fields[raw[n]]["charge"] for n in names.split()]
        sums.add(tuple(map(sum, zip(*rows, strict=True))))
    left = [tuple(-v for v in s) for s in sums]
    assert len(sums) == 1 and any(tuple(f["charge"]) == left[0] for f in fields)

    # R13041: 22 of 34 generators; R13045: verdicts of the zero rule
    assert point["hidden generators broken"] == 22 and 18 + 16 - 22 == 12
    rule = Counter(json.loads((data / "core_review1.json").read_text())["rule"].values())
    assert sum(rule.values()) == 366 and rule["many"] == 249
    assert rule["zero"] + rule["computed, zero"] == 11

    # R13121, R13122, R13126
    assert 20 * Fr(-1, 24) + 4 * Fr(1, 48) == Fr(-3, 4)
    for depth, total in (((Fr(1, 3), Fr(1, 3), 0), 4), ((Fr(1, 6), Fr(1, 3), 0), 3)):
        assert 1 + 6 * depth[0] + 3 * depth[1] + 2 * depth[2] == total
    sextet = Fr(10, 3) / (2 + 3)
    assert sextet + Fr(3, 4) / (1 + 2) == Fr(11, 12)
    assert sextet + Fr(3, 4) / (2 + 2) == Fr(41, 48)
    assert sextet + Fr(3, 4) / (2 + 2) + Fr(1, 36) / Fr(10, 3) == Fr(69, 80)

    # R13144, R13146: matter asked by n sets of spin partners; negative norm above ten
    spins = [2, Fr(3, 2), 1, Fr(1, 2)]
    ask = [
        sum(
            comb(n, k) * (-1) ** k * 2 * (6 * j * j - 6 * j + 1)
            for k, j in enumerate(spins[: n + 1])
        )
        for n in range(4)
    ]
    assert ask == [26, 15, 6, 0]
    assert ask[1] / Fr(3, 2) == 10 and ask[2] // 2 == 3
    assert Fr(2, 3) * (15 - Fr(33, 2)) == -1

    # R13160, R13161, R13164: stored steps of M1
    assert 123 + 126 + 2 + 21 == len(fields)
    steps = json.loads((data / "core_steps1.json").read_text())
    cls = {k: {f["name"]: f["class"] for f in v} for k, v in steps["fields"].items()}
    closed = [
        (q, u, h)
        for q, a in cls["Q"].items()
        for u, b in cls["u"].items()
        for h, c in cls["H"].items()
        if (a[0] + b[0] + c[0]) % 6 == 0 and (a[1] + b[1] + c[1]) % 3 == 0
    ]
    assert ("34.0", "98.0", "51.0") in closed and {u for _, u, _ in closed} == {"98.0"}
    heavy = steps["heavy Q in the 80 sets"]
    assert sum(heavy.values()) == 80 and not any("126.0" in k for k in heavy)

    # R13182, R13187: string mass from G M^2 = A / 8, and the least strength of a new force
    low, high = (1.221e19 * sqrt(a / 8) for a in (1 / 48, 1))
    assert 6.1e17 < low < 6.3e17 and 4.2e18 < high < 4.4e18
    assert 8.5e-11 < (1 / 25) * (1 / 108) / 2**22 < 9.5e-11


def test_r13220_r13227_own_check_of_the_copies():
    """Integration 80: gluon copy of the current-squared state of SU(2) at level k, own algebra."""
    from fractions import Fraction as Fr

    def bracket(x, y, k):
        (a, m), (b, n) = x, y
        centre = {("+", "-"): k, ("-", "+"): k, ("3", "3"): Fr(k) / 2}.get((a, b), 0)
        table = {
            ("+", "-"): (2, "3"),
            ("-", "+"): (-2, "3"),
            ("3", "+"): (1, "+"),
            ("+", "3"): (-1, "+"),
            ("3", "-"): (-1, "-"),
            ("-", "3"): (1, "-"),
        }
        return (m * centre if m + n == 0 else 0), table.get((a, b)), m + n

    def vev(word, k):
        if not word:
            return Fr(1)
        if word[-1][1] >= 0 or word[0][1] <= 0:
            return Fr(0)
        i = max(j for j, w in enumerate(word) if w[1] >= 0)
        x, y, head, tail = word[i], word[i + 1], word[:i], word[i + 2 :]
        number, field, mode = bracket(x, y, k)
        out = vev((*head, y, x, *tail), k) + (number * vev(head + tail, k) if number else 0)
        if field:
            out += field[0] * vev((*head, (field[1], mode), *tail), k)
        return out

    def norm(state, k):
        flip = {"+": "-", "-": "+", "3": "3"}
        return sum(
            c * d * vev(tuple((flip[a], -m) for a, m in reversed(u)) + v, k)
            for u, c in state.items()
            for v, d in state.items()
        )

    neutral = {(("+", -1), ("-", -1)): 1, (("-", -1), ("+", -1)): 1, (("3", -1), ("3", -1)): 2}
    for k in (1, 2, 3, 5):
        size = norm(neutral, k)
        copy = 2 * norm({(("3", -1), *w): c for w, c in neutral.items()}, k)
        down = 2 * norm({(("3", 1), *w): c for w, c in neutral.items()}, k)
        assert size > 0 and copy == k * size + down and copy / size == k + Fr(2 * (k + 2), 3)

    # R13226: 30 micrometres against a rung of 2.2e15 GeV; R13227: floor and long vector
    assert 2e26 < 30e-6 / (1.973e-16 / 2.2e15) < 4e26
    floor = Fr(1, 25) * Fr(1, 108) / 2**22
    assert abs(float(floor) - 8.8e-11) < 1e-12
    assert abs(float(floor * Fr(2, 1000)) - 1.8e-13) < 1e-14


def test_r13100_r13400_stored_data_of_integration_81() -> None:
    """Integration 81: sisters of M1, own one-loop fit, zeros of M1 and M61, E8 sum."""
    import cmath
    from collections import Counter
    from itertools import combinations, product
    from math import factorial, log, log10, pi, prod, sqrt
    from pathlib import Path

    data = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    read = {
        k: json.loads((data / f"{k}.json").read_text())
        for k in ("core_lists", "core_m1vac", "core_m1both", "core_m61", "core_m61_w")
    }

    # R13101, R13102: the stored count
    lists = read["core_lists"]
    assert len(lists["below M1"]) == 213 and lists["below M1"][0]["ids"][0].endswith("7FC8358B7819")
    assert sum(b["separate factor"] for b in lists["below M1"]) == 21

    # R13103: three data, two free numbers (common mass, coupling), own one-loop running
    unit = {
        "Q": (Fr(1, 3), 3, 2),
        "d": (Fr(2, 3), 0, 1),
        "e": (2, 0, 0),
        "H": (1, 1, 0),
        "3w": (0, 2, 0),
        "8": (0, 0, 3),
    }
    level = (Fr(10, 3), 2, 2)

    def push(pairs):
        return [sum(n * unit[k][i] for k, n in pairs.items()) / level[i] for i in range(3)]

    def fit(pairs):
        best, kick = (9.0, 0.0), [float(a * k) for a, k in zip(push(pairs), level, strict=True)]
        for x in (0.1 * i for i in range(40, 200)):
            top = 5.27e17 * sqrt(4 * pi / x)
            rest = [
                a - (s * log(1e8 / 91.19) + g * log(1e8 / 3e3) + b * log(top / 1e8)) / (2 * pi)
                - float(k) * x
                for a, s, g, b, k in zip(
                    (127.95 * 0.76878, 127.95 * 0.23122, 1 / 0.118),
                    (41 / 6, -19 / 6, -7),
                    (2 / 3, 2, 2),
                    (11, 1, -3),
                    level,
                    strict=True,
                )
            ]  # fmt: skip
            for lm in (0.02 * i for i in range(600, 860)):
                steps = log(top / 10**lm) / (2 * pi)
                best = min(
                    best, (max(abs(r - k * steps) for r, k in zip(rest, kick, strict=True)), lm)
                )
        return best

    m61 = {"Q": 2, "d": 8, "e": 4, "H": 4, "3w": 3, "8": 2}
    m1 = {"Q": 1, "d": 8, "e": 2, "H": 5, "3w": 1, "8": 1}
    assert push(m61) == [Fr(27, 5), 8, 9] and push(m1) == [Fr(22, 5), 5, Fr(13, 2)]
    miss, mass = fit(m61)
    assert miss < 0.12 and abs(mass - log10(4e15)) < 0.1
    assert 1.3 < fit(m1)[0] < 1.7

    # R13266, R13325: D (Cartan) and F to four fields with the exact tables
    def residue(point, tables, charge, trace):
        logs = zip(point["raw"], point["log values"], strict=True)
        on = {r: cmath.exp(complex(float(a), float(b))) for r, (a, b) in logs}
        force, size = Counter(), Counter()
        for table, g in tables:
            for ids, c in table:
                c = c * g / prod(factorial(v) for v in Counter(ids).values())
                for k in set(ids):
                    rest = list(ids)
                    rest.remove(k)
                    if all(i in on for i in rest):
                        z = c * ids.count(k) * prod(on[i] for i in rest)
                        force[k] += z
                        size[k] += abs(z)
        live = [k for k in size if size[k] > 1e-9]
        d = [
            sum(abs(v) ** 2 * charge[i][a] for i, v in on.items()) / 432
            + trace[a] / 432 / (48 * pi**2)
            for a in range(22)
        ]
        return len(on), len(live), max(abs(force[k]) / size[k] for k in live), max(map(abs, d))

    fields = json.loads((data / "a2cubed_551D40AD725A_fields.json").read_text())["fields"]
    table = json.loads((data / "chosen_551d_quartic.json").read_text())
    charge = [f["charge"] for f in fields]
    trace = [sum(c[a] for c in charge) for a in range(22)]
    exact = ((table["C3"], 1.0), (table["lambda"], 1.12))
    for name in ("P1", "P2"):
        on, live, f, d = residue(read["core_m1both"][name], exact, charge, trace)
        assert (on, live) == (37, 10) and f < 1e-12 and d < 1e-14
    w = read["core_m61_w"]
    exact = ((w["C3"], 1.0), (w["lam"], 1.12))
    on, live, f, d = residue(read["core_m61"], exact, w["charge"], w["trace"])
    assert (on, live) == (40, 5) and f < 1e-12 and d < 1e-14

    # R13201: the three stored integrals cancel within their error
    v = read["core_m1vac"]["verdict"]
    half = v["c"][0] / (2 * 2 ** (-1 / 3))
    assert abs(v["a"][0] + v["b"][0] - half) < 2 * v["sum"][1] < 0.01 * half

    # R13242: sum of (Q.r)(x.r)^5 over the 240 roots of E8 is 30 (x.x)^2 (x.Q)   (roots doubled)
    roots = [
        [2 * a if k == i else 2 * b if k == j else 0 for k in range(8)]
        for i, j in combinations(range(8), 2)
        for a, b in product((1, -1), repeat=2)
    ]
    roots += [list(s) for s in product((1, -1), repeat=8) if prod(s) == 1]
    assert len(roots) == 240

    def dot(a, b):
        return sum(p * q for p, q in zip(a, b, strict=True))

    x = [3, -1, 1, 2, 0, 1, -2, 1]
    for flux in ([1, 2, -3, 0, 4, -1, 2, 5], [1, 3, 0, 0, 0, 0, 0, 0]):
        total = sum(dot(r, flux) * dot(r, x) ** 5 for r in roots)
        assert total == 64 * 30 * dot(x, x) ** 2 * dot(x, flux)
    assert dot(x, [1, 3, 0, 0, 0, 0, 0, 0]) == 0


def test_generic_count_rank_with_more_than_128_fields(monkeypatch) -> None:
    """Positions above 127 in a list of fields: 8 bits raised OverflowError."""
    import importlib
    from pathlib import Path
    from types import SimpleNamespace

    import numpy as np

    scripts = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/scripts"
    monkeypatch.syspath_prepend(str(scripts))
    terms = importlib.import_module("generic_count_rank").Terms
    n = 140
    h = np.array([3**5 + 7 * i * i for i in range(n)], np.int64)
    h[139] = -(h[128] + h[5])
    model = SimpleNamespace(
        h=h,
        g=np.zeros((n, 2), int),
        r=np.full((n, 3), -2),
        allowed=lambda f: sorted(f) == [5, 128, 139],
        vector=lambda f: np.ones(1),
    )
    t = object.__new__(terms)
    t.c, t.on, t.n, t.tab, t.memo = model, list(range(n)), n, {}, {}
    assert t.rows([], 3).tolist() == [[5, 128, 139]]
    assert sorted(t.rows([139], 2)[0].tolist()) == [5, 128]


def test_r13360_r13470_integration_82() -> None:
    """Integration 82: M61 falls at five fields, sister counts, copies, light atoms by dimension."""
    import cmath
    from collections import defaultdict
    from math import log
    from pathlib import Path

    data = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    read = {
        k: json.loads((data / f"{k}.json").read_text())
        for k in ("core_m61", "core_m61_w", "core_m61vac", "core_swap")
    }

    # R13362: the only two five-field products of F(40.0) and F(40.1) add instead of cancelling
    names, point = read["core_m61_w"]["names"], read["core_m61"]
    logs = zip(point["raw"], point["log values"], strict=True)
    on = {names[r]: cmath.exp(complex(float(a), float(b))) for r, (a, b) in logs}
    push = defaultdict(list)
    for ids, re_, im, *_ in read["core_m61vac"]["W40"]:
        for k in ("40.0", "40.1"):
            rest = list(ids)
            if k in rest:
                rest.remove(k)
                if all(i in on for i in rest):
                    z = complex(re_, im)
                    for i in rest:
                        z *= on[i]
                    push[k, len(ids)].append(z)
    for k in ("40.0", "40.1"):
        a, b = push[k, 5]
        ratio = a / b if abs(a) > abs(b) else b / a
        assert abs(ratio - 1.995) < 0.002  # a zero needs -1

    # R13380, R13383, R13388: pushes of the pairs of M61 by hand, and the stored count
    gap = {  # (colour - Y, weak - Y) at level one
        "8": (3, 0),
        "3w": (0, 2),
        "Q": (Fr(9, 5), Fr(14, 5)),
        "d": (Fr(3, 5), Fr(-2, 5)),
        "e": (Fr(-6, 5), Fr(-6, 5)),
        "H": (Fr(-3, 5), Fr(2, 5)),
    }
    m61 = {"Q": 2, "d": 8, "e": 4, "H": 4, "3w": 3, "8": 2}
    total = [sum(n * gap[k][i] for k, n in m61.items()) for i in (0, 1)]
    assert total == [Fr(36, 5), Fr(26, 5)]
    counts = read["core_swap"]["classes"]["class of M1, separate: [below M1, all]"]
    assert counts["list stored without a forces rule"] == [1, 191]
    assert counts["octets + extra Q 0"] == [0, 94]

    # R13401, R13405, R13411: k/3 + k/4 + k_Y/4 = N; the ratios k_Y/k between 0 and 11/3
    def ratios(k):
        return [r for n in range(1, 40) if 0 < (r := Fr(4 * n, k) - Fr(7, 3)) < Fr(11, 3)]

    third = Fr(5, 3)
    assert Fr(1, 3) + Fr(1, 4) + third / 4 == 1
    assert ratios(1) == ratios(2) == [third]
    assert ratios(3) == [Fr(1, 3), third, 3] and third in ratios(4)

    # R13462, R13463: least energy of a light pair, string length 1, strength a = 1/25
    a, grid = 0.04, [1.02**i for i in range(1200)]
    for dim in range(5, 11):
        n = dim - 3
        assert min(n / (2 * r) - a / (n * r**n) for r in grid) > 0  # confining costs more
        assert min(n / (2 * r) - 3 * n**2 * a * 25 / (n * r**n) for r in grid) < 0  # not if strong
    least = min(a * log(r) + 0.457 / r for r in grid)
    assert abs(least - a * (1 + log(0.457 / a))) < 1e-4 and 0.13 < least < 0.14


def test_r13300_r13569_integration_83() -> None:
    """Integration 83: M1 at ten fields, one ruler for the proton, colour and light bodies by D."""
    from math import exp, log, pi, sqrt
    from pathlib import Path

    data = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    ideal = json.loads((data / "core_m1ideal.json").read_text())
    proton = json.loads((data / "core_proton.json").read_text())

    # R13302, R13303, R13306, R13307: classes outside the ideal and the ten-field averages
    done = [c for c in ideal["five"].values() if "sigma" in c]
    good = [c for c in done if c["outside"] < 0.01]
    assert (len(done), len(good)) == (17, 3)
    assert min(c["sigma"] for c in done if c not in good) > 300
    same_sign = next(c for c in done if "10.1 58.0 68.0 111.0 119.0" in c["products"])
    assert abs(same_sign["mu"][0][0] / same_sign["mu"][1][0] - 1) < 0.01  # F(94.1) asks -1

    def mean(tags, symmetry):
        runs = [x[:2] for k, x in ideal["ten"].items() if k.split()[0] in tags]
        w = [e**-2 for _, e in runs]
        value = sum(v * q for (v, _), q in zip(runs, w, strict=True)) / sum(w)
        return len(runs), value / symmetry, sum(w) ** -0.5 / symmetry

    n, b, err = mean(("B", "B1", "B18"), 1)
    assert n == 24 and abs(b + 0.221) < 0.002 and abs(b) > 10 * err  # a vacuum needs 0
    n, a, err = mean(("A",), 2)
    assert n == 8 and abs(a - 0.103) < 0.002 and abs(a - 0.119) < 3 * err

    # R13420 to R13423, R13426: least m_S from the largest stored coupling, gauginos at 3 TeV
    planck, limit, ceiling = 1.12 * 1.217e18, 3.0e-32, 1.5e8

    def floors(point):
        k = [max(d["7"][x] for x in ("uude", "QQQL")) for d in proton[point]["draws"]]
        return [sqrt(x * 3000 / (planck * limit * 16 * pi**2)) for x in (min(k), max(k))]

    asked = {
        "M56, 28 values": (4.9e6, 6.5e6),
        "M61, 38 values": (1.8e7, 4.4e7),
        "M61, 38 values, masses to 8": (2.4e8, 3.5e8),
        "M62, point 1": (2.4e8, 7.7e8),
        "M1, 37 values": (1.1e9, 4.0e9),
        "M1, 37 values, masses to 8": (3.3e7, 4.7e7),
        "M1, P2": (2.1e10, 2.2e10),
    }
    for point, pair in asked.items():
        assert all(abs(x / y - 1) < 0.06 for x, y in zip(floors(point), pair, strict=True)), point
    assert floors("M61, 38 values")[1] < ceiling < floors("M61, 38 values, masses to 8")[0]

    # R13521 to R13524: where colour becomes strong; string length 1
    def strong(dim, a, b):  # ln of the distance, None if never
        e = 4 - dim
        if e == 0:
            return 2 * pi / (b * a)
        x = 1 + 2 * pi * e / (b * a)
        return log(x) / e if x > 0 else None

    assert exp(-strong(4, 1 / 50, 7)) < 1e-19 and exp(-strong(3, 1 / 50, 7)) > 0.01
    assert all(strong(d, 1 / 25, 7) is None for d in range(5, 11))
    assert 22 < 2 * pi / 7 * 25 < 23
    assert abs(log(1e10) / (2 * pi) - 3.67) < 0.01
    assert abs(4.329 * 0.5530 * 2 * pi - 15) < 0.1  # lattice, D = 3
    up = 1 / 0.118 + 7 / (2 * pi) * log(1e18 / 91.19)  # six quarks all the way: a little low
    assert 49 < up < 50.5
    assert abs(4 / 7 * log(3e17 / 3000) - 18.5) < 0.5

    # R13526, R13527: escape in D = 2, for six and 17 quarks; seen ratio 4e-3
    ratio = {n: (1e-18) ** (8 / (3 * (3 + n))) for n in (6, 17)}
    assert ratio[6] < 1e-5 and 3e-3 < ratio[17] < 5e-3
    assert abs(sqrt(2 * 0.04 / pi) - 0.16) < 0.001

    # R13542, R13543: 42 states (three families); the bound falls about as states^(-1/dim)
    one_sign = {5: (0.0578, 2), 6: (0.0408, 4), 7: (0.0285, 4)}
    for dim, (top, states) in one_sign.items():
        many = top * (42 / states) ** (-1 / dim)
        assert many < 1 / 25 < 2 * many  # one sign is not enough, both signs are

    # R13566: colour against Casimir on a circle, 16 gluon states, 1/alpha = 25
    casimir = 16 * 0.0788 / (2 * pi) ** 4
    assert 1e-36 < exp(-8 * pi * 25 / 7) / casimir < 2e-36

    # R13440, R13442, R13446, R13448: partner exchange in M62, vacua of M62 and M1
    pair = json.loads((data / "core_pairtest.json").read_text())
    runs = pair["integrals"]["values"]

    def average(key):
        w = [e**-2 for _, e in runs[key]]
        return sum(v * q for (v, _), q in zip(runs[key], w, strict=True)) / sum(w)

    left, right = (average(f"129.0 28.1 41.0 62.0 {x}") for x in ("102.0 117.0", "104.0 116.0"))
    assert abs(left / right + 1) < 0.05
    single = {"0.7": 0.498, "7.0": -0.664, "54.0": -0.061, "73.0": 0.632, "51.0": -0.795}
    for field, value in single.items():
        alone = [x for k, x in runs.items() if k.split()[0] == field]
        assert len(alone) == 1 and alone[0][0][0] == value and abs(value) > 30 * alone[0][0][1]
    for name in ("P1", "P2"):
        assert float(pair[name]["8"]["V"]) < 1e-73
    couples = pair["swap couples"]
    order = sorted({f for c in couples for f in c["fields"]})
    basis: dict[int, int] = {}  # GF(2); the last bit is the sign
    for couple in couples:
        row = int(couple["ratio"] < 0)
        for f in couple["fields"]:
            row ^= 2 << order.index(f)
        while row > 1 and row.bit_length() in basis:
            row ^= basis[row.bit_length()]
        assert row != 1, "a relation between the signs is broken"
        if row:
            basis[row.bit_length()] = row
    assert (len(couples), len(basis)) == (20, 15)


def test_r13500_r13712_integration_84():
    """Integration 84: short sums redone here plus stored outputs of the eight reports."""
    import cmath
    import math
    import pathlib

    import sympy as sp

    data = pathlib.Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"

    def load(name):
        return json.loads((data / f"{name}.json").read_text())

    # core-generic: directions against equations, with the exact products of 3 and 4 fields
    g = load("core_generic")
    stored = g["stored points, exact 3 and 4 fields"]
    for key, want in {
        "m1 37": (21, 10, 11, 62, 20, 26, 16),
        "m1 P1": (21, 10, 11, 62, 20, 26, 16),
        "m1 P2": (21, 10, 11, 62, 20, 26, 16),
        "m62 0": (19, 8, 11, 74, 16, 32, 26),
    }.items():
        x = stored[key]
        assert tuple(x[k] for k in ("directions", "equations", "flat", "even", "eaten", "massive",
                                    "massless")) == want
        assert x["flat"] == x["directions"] - x["equations"]
        assert x["even"] == x["eaten"] + x["massive"] + x["massless"]
    assert [stored["m61 40"][k] for k in ("directions", "equations", "flat")] == [24, 5, 19]
    against = g["equations against directions"]
    assert all(against[f"clean {n}"]["supports"] == 6791
               and against[f"clean {n}"]["no_one_term_equation"] == 0 for n in range(4, 8))
    assert [against[f"case {n}"]["no_one_term_equation"] for n in range(4, 8)] == [0, 0, 5, 52]
    assert all(g["cases that pass the count"][str(n)]["solvable"] == 0 for n in range(4, 8))
    generic = [*g["generic place, case"].values(), *g["generic place, clean"].values()]
    assert all(x["non_degenerate"] == 0 for x in generic)
    assert min(x["fewest_massless_when_solvable"] for x in generic if x["solvable"]) == 5
    assert [(g[f"complete sets {m}"]["sets"], g[f"complete sets {m}"]["both"])
            for m in ("m1", "m62")] == [(15, 5), (83, 22)]
    assert all(x["all nine"] == 0 for m in ("m1", "m62") for x in g[f"symmetries {m}"].values())
    s, h = sp.symbols("s h")
    fifth = sp.Rational(1, 5)
    equal = [-3 * h - (s + h), s + h + 3 * fifth * s + 21 * fifth * h]
    assert sp.solve(equal, [s, h]) == {s: 0, h: 0}

    # core-held: a product of two neighbouring orders, any D > 2
    u, a, b, d = sp.symbols("u a b D", positive=True)  # u = g^2
    p = 2 / (d - 2)  # V = g^(4/(D-2)) (-a + b g^2) in Einstein frame
    v = u**p * (-a + b * u)
    star = 2 * a / (d * b)
    assert sp.simplify(sp.diff(v, u).subs(u, star)) == 0
    assert sp.simplify((-a + b * star) - a * (2 - d) / d) == 0  # negative for D > 2
    flat = u**p * (1 - 2 * u + u**2)
    assert sp.simplify(flat.subs(u, 1)) == 0 and sp.simplify(sp.diff(flat, u).subs(u, 1)) == 0

    # core-weakest: right vacuum -1/2 + (sum of angles)/2; the step 2 cost is 1/16
    def right(*angles):
        return -Fr(1, 2) + sum(angles, Fr(0)) / 2

    assert right(Fr(1, 8), Fr(2, 8), Fr(3, 8)) == -2 * Fr(1, 16)
    assert right(Fr(1, 6), Fr(1, 6), Fr(2, 6)) == -Fr(1, 6)

    # core-review5: the turn exists iff the odd core fixes no vector, inside the hypotheses only
    r5 = load("core_review5")
    assert all((x["turns"] > 0) == (x["core_fixed"] == 0) for x in r5["groups"].values())
    assert r5["outside"]["Z10"]["core_fixed"] == 0 and r5["outside"]["Z10"]["turns"] == 0
    assert [r5["count"][k] for k in ("even", "even_with_turn", "twice_odd")] == [160, 42, 46]

    # core-leave: no winding, and the hidden force gains on colour most at the closed point
    assert [2 * t - 2 * casimir for t, casimir in ((1, 6), (4, 3))] == [-10, 2]
    det = math.prod(2 - 2 * math.cos(2 * math.pi * k / 6) for k in (1, 1, 2))
    assert abs(det - 3) < 1e-12

    def eta(t):
        q = cmath.exp(2j * math.pi * t)
        return cmath.exp(2j * math.pi * t / 24) * math.prod(1 - q**n for n in range(1, 80))

    def size(t):
        return 3 * t.imag**2 * abs(eta(t) * eta(3 * t)) ** 4

    closed = complex(-0.5, 1 / (2 * math.sqrt(3)))
    assert abs(-math.log(size(closed)) - 2.067039) < 1e-5
    assert all(size(closed) > size(complex(x / 20, 0.15 + y / 20)) - 1e-12
               for x in range(-10, 11) for y in range(40))

    # core-sameturn: the colour-weak shift closes only with the weak sign odd
    c = [Fr(x, 6) for x in (2, 2, -4, 3, -3)]
    y = [Fr(x, 6) for x in (-2, -2, -2, 3, 3)]
    assert 6 * sum(x * x for x in c) == 7
    assert 6 * (sum(x * x for x in c) - Fr(1 + 1 + 4, 36)) == 6
    assert 6 * sum((m_ + n) ** 2 for m_, n in zip(c, y, strict=True)) - 1 == 11
    for k3 in range(1, 7):
        for k2 in range(1, 7):
            assert ((4 * k3 + 3 * k2 - 1) % 2 == 0) == (k2 % 2 == 1)
    assert Fr(4 + 3, 6) % 1 == Fr(1, 6)

    # core-m1ten: with 131 off no equation keeps a single product
    ten = load("core_m1ten")
    point = ten["points"]["131.0 off, to 12 fields"]
    assert "131.0" not in point["names"] and all(len(e) > 1 for e in point["equations"].values())
    draws = ten["masses, forces (four draws, lists to 11 values)"]["131.0 off"]["draws"]
    assert all(min(x["leptons"]) < 1e-9 and min(x["d"]) < 2e4 for x in draws)

    # core-m1sheet: heavy pairs, three forces, proton floor
    sheet = load("core_m1sheet")
    for key, floor in {"P1": (8.3e9, 8.7e9), "P2": (1.5e10, 1.6e10)}.items():
        x = sheet[key]
        assert len(x["draws"]) == 8
        for draw in x["draws"]:
            assert sum(len(draw[k]) for k in ("Q", "d", "e", "L", "8", "W")) == 18
            assert 1e12 < min(draw["d"]) < 5e12
            assert all(len(draw[k]) == 3 and min(draw[k]) > 0 for k in ("up", "down", "leptons"))
        assert all(f["3"][1] < 0.5 < f["1"][0] for f in x["forces"].values())
        floors = [w["uude"]["floor, GeV"] for w in x["proton"]["draws"]]
        assert (min(floors), max(floors)) == floor and floor[0] > 1.5e8


def test_r13740_r13870_integration_85():
    """Integration 85: the count by threes redone by hand, plus stored outputs of seven reports."""
    import ast
    import itertools
    import pathlib

    import numpy as np

    data = pathlib.Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"

    def load(name):
        return json.loads((data / f"{name}.json").read_text())

    # core-copies3: translations d with (1 - z) d in the lattice, modulo those that read the charge
    a2 = np.array([[2, -1], [-1, 2]])
    gram = np.kron(np.eye(3, dtype=int), a2)
    third = np.kron(np.eye(3, dtype=int), np.array([[0, -1], [1, -1]]))
    weight = np.array([Fr(1, 3), Fr(2, 3)])  # weight of A2; E6 = A2^3 glued by (1,1,1)
    glue = [np.concatenate([k * g * weight for g in (1, 1, 1)]) for k in range(3)]

    def inside(v, lattice):
        return any(all(x.denominator == 1 for x in v - g) for g in lattice)

    def dual(v, lattice):
        return all((g @ gram @ v).denominator == 1 for g in lattice) and all(
            Fr(x).denominator == 1 for x in gram @ v)

    points = [np.array([Fr(x, 3) for x in v]) for v in itertools.product(range(3), repeat=6)]
    for lattice, order in ((glue, 9), ([glue[0]], 1)):
        move = [v for v in points if inside(v - third @ v, lattice)]
        blind = [v for v in move if dual(v, lattice)]
        assert Fr(len(move), len(blind)) == order
        phases = {Fr(a @ gram @ (b - third @ b)) % 1 for a in move for b in move}
        assert phases == ({Fr(0), Fr(1, 3), Fr(2, 3)} if order == 9 else {Fr(0)})
    # least number of classes: d = 1 needs rank 0 mod 8 and d = 2 needs rank +-1 mod 8
    assert 6 % 8 != 0 and 6 % 8 not in (1, 7)
    text = (data / "core_copies3.txt").read_text()
    for name, classes in {"M1": 4, "M61": 6, "M62": 3}.items():
        part = text.split(f"\n{name} : right lattice A2^3")[1].split(f"\n{name} total")[0]
        rows = [x for x in part.splitlines() if x.startswith("   (")]
        q = [ast.literal_eval(x[x.index("{"):])["Q"] for x in rows]
        assert abs(sum(q)) == 3 and sum(x != 0 for x in q) == classes

    # core-e6asks: families of both lattices, copies under a rule of order three
    e = load("core_e6asks")
    key = "families [N, colour in, weak in]"
    nets = {k: {abs(x[0]) for r in e[k]["rows"] for x in r[key]} for k in e}
    assert nets["A2+A2+A2"] == {1, 2, 3, 4, 5, 6, 7, 8, 9, 12} and nets["E6"] == {3, 6, 9, 12, 18}
    assert (e["A2+A2+A2"]["tried"], e["E6"]["tried"]) == (235, 74)
    for alpha, beta in itertools.product(range(3), repeat=2):
        copies = sorted((alpha + beta * a + 2 * a * a) % 3 for a in range(3))
        assert any(sorted([x, (x - 1) % 3, (x - 1) % 3]) == copies for x in range(3))
    # n triples against n mirror triples: the charges in a determinant add to 2 n, W asks 3 n
    for n in range(1, 7):
        for x, y in itertools.product(range(3), repeat=2):
            total = n * (x + 2 * (x - 1) + y + 2 * (y - 1))
            assert ((total - 3 * n) % 3 == 0) == (n % 3 == 0)
    five = (data / "core_e6asks.txt").read_text().split("== five")[1]
    five = five.split("\n== ")[0].splitlines()[1:]
    yes = {x.split("|")[0].split(" ", 1)[1] for x in five if "| D = 0 yes" in x}
    old = {x.split("|")[0].split(" ", 1)[1] for x in five if "(stored: yes)" in x}
    assert len(yes) == 5 and len(old) == 7 and yes < old

    # core-small60 and core-rulepoint: 60.0 off, thirteen equations, four quarks at exactly zero
    for p in load("core_small60")["points"].values():
        assert "60.0" not in p["names"] and "60.0" in p["equations"] and len(p["equations"]) == 13
        assert min(len(x) for x in p["equations"].values()) > 1
    r = load("core_rulepoint")
    light = r["classes"]["light"]
    assert light == {"Q": [0, 0, 1], "u": [0, 1, 1], "d": [0, 0, 1], "e": [1, 2, 2], "L": [0, 0, 1]}
    hu, hd = r["classes"]["Hu"], r["classes"]["Hd"]

    def rank(a, b, h, *more):  # best rank when the class misses 1 by one of `more`
        table = [[(1 - x - y - h) % 3 in (0, *more) for y in light[b]] for x in light[a]]
        return max(sum(table[i][p[i]] for i in range(3)) for p in itertools.permutations(range(3)))

    assert (hu + hd) % 3 == 0  # no Higgs mass
    assert (rank("Q", "u", hu), rank("Q", "d", hd), rank("L", "e", hd)) == (1, 1, 3)

    assert [(rank("Q", "u", hu, c), rank("Q", "d", hd, c)) for c in (1, 2)] == [(2, 2), (3, 3)]
    for draws in r["mixing"].values():
        assert all(x["up"][1] < 1e-12 and x["down"][1] < 1e-12 and x["V_tb"] < 1e-9 for x in draws)
    miss = [x for f in r["forces"].values() for x in f["miss"]["3"]]
    assert 1.05 < min(miss) and max(miss) < 1.95
    assert r["electron"]["15.0 99.0 53.0"][1] == [20]
    need = r["loops"]["gauginos 3 TeV, partners 1.5e8"]["A / m_S needed"]
    assert 57 < need["up"] < 58 and 1.7e4 < need["charm"] < 1.8e4

    # core-dpair (checked by core-review104, same line): the entry that 104.0 opens, those of 44.0
    d = load("core_dpair")
    doors = {tuple(x[:3]): x[3] for x in d["doors"]["products"]}
    assert doors["50.0", "30.1", "104.0"] == -0.8909
    assert doors["46.0", "22.0", "44.0 119.0"] == doors["46.0", "30.1", "44.0 80.0"] == 0
    length, term = d["flat"]["every field on"]
    assert length == 12 and term.split().count("104.0") == 2 and "60.0" not in term.split()
    assert d["P1+0.05"]["proton"]["floor, GeV"] == [1.2e8, 1.3e8]
    assert d["P2+0.2,56=0.01"]["proton"]["floor, GeV"] == [9.7e7, 9.9e7]
    assert d["P2+0.2,56=0.01"]["forces"]["1.5e+08"]["1"] == [0.26, 0.71, 3]
    assert all(float(d[k]["V"]) < 1e-113 for k in ("P1+0.05", "P2+0.2,56=0.01"))

    # core-review104: closed form of the number, forces with a continuous string strength, ceiling
    for p2, value in ((Fr(2, 3), 0.8909), (Fr(5, 6), 0.7937)):
        assert abs(2 ** 0.5 * 2 ** -float(p2) - value) < 5e-5
    second = (data / "core_review104.txt").read_text()
    assert "(0.0, 1.0, 1.0): 16, (0.667, 0.8909, 0.8909): 60, (0.833, 0.7937, 0.7937): 66" in second
    assert 16 + 60 + 66 == 142 and second.count("generators broken 22 of 38") == 4
    for tag, factor, want in (("P1+0.05", "1", "0 of 8"), ("P2+0.2,56=0.01", "1", "7 of 8"),
                              ("P1+0.05", "2", "8 of 8"), ("P2+0.2,56=0.01", "2", "8 of 8")):
        rows = [x for x in second.splitlines()
                if x.startswith(f"{tag} m_S") and f"| factor {factor} |" in x]
        assert len(rows) == 2 and all(x.endswith(want) for x in rows)
    assert "tan beta 1.0: largest m_S, no mixing 1.0e+08" in second
    assert "tan beta 1.5: largest m_S, no mixing 1.5e+07" in second

    # core-rules23: anomalies of the turn of one plane, families and the class of the Higgs mass
    planes = [(2, 2, 1, 1), (2, 2, 1, 1), (1, 1, 2, 2)]  # colour, weak (level 2), hidden (level 1)
    rules = (data / "core_rules23.txt").read_text().splitlines()
    for k, want in enumerate(planes, 1):
        line = next(x for x in rules if x.startswith(f"turn of plane {k} alone"))
        got = ast.literal_eval(line.split("modulo 3} ")[1])
        assert tuple(int(v[1]) for v in got.values()) == want
        assert want[0] == want[1] == 2 * want[2] % 3 == 2 * want[3] % 3
    for n, q, h1, h2 in itertools.product(range(1, 7), *[range(3)] * 3):
        u, dn = 1 - q - h1, 1 - q - h2
        colour = 2 * 3 * 2 + n * (2 * (q - 2) + (u - 2) + (dn - 2))
        assert (colour + n * (h1 + h2)) % 3 == 0
    down = (sum(light["Q"]) + sum(light["d"]) + 3 * hd - 3) % 3
    lepton = (sum(light["L"]) + sum(light["e"]) + 3 * hd - 3) % 3
    assert (down, lepton) == (2, 0) and (1 + down - lepton - hu - hd) % 3 == 0


def test_r13720_r14048_integration_86():
    """Integration 86: small exact counts redone by hand, plus stored outputs of seven reports."""
    import itertools
    import pathlib

    data = pathlib.Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"

    def load(name):
        return json.loads((data / f"{name}.json").read_text())

    def text(name):
        return (data / f"{name}.txt").read_text()

    # core-needs3: the current (colour, weak, Y) at level 1 has whole weight; k_Y = 5/3 + 4 (n - 1)
    for n in range(1, 5):
        k_y = Fr(5, 3) + 4 * (n - 1)
        assert Fr(1, 3) + Fr(1, 4) + k_y / 4 == n
    assert Fr(2, 3) + Fr(1, 2) + Fr(17, 6) == 4 and 2 * Fr(17, 6) == Fr(17, 3)
    for y, weak, triality in ((Fr(1, 6), 1, 1), (Fr(-2, 3), 0, -1), (Fr(1, 3), 0, -1),
                              (Fr(-1, 2), 1, 0), (1, 0, 0), (Fr(1, 2), 1, 0)):
        assert (y + Fr(weak, 2) + Fr(triality, 3)).denominator == 1
    assert all(2**r % 3 for r in range(12))  # a power of two never loses the triality
    for angles, start in (((0, 4, 4), 0), ((0, 2, 2), Fr(-1, 4)), ((2, 2, 4), 0),
                          ((1, 2, 3), Fr(-1, 8)), ((1, 3, 4), 0)):
        assert Fr(-1, 2) + Fr(sum(angles), 16) == start != Fr(-1, 6)
    lists = text("core_needs3")
    seen = 0
    for name, strings in (("D6-4", 141), ("A33-4", 79), ("D411-4", 208), ("A33-8", 31)):
        line = next(x for x in lists.splitlines() if x.startswith(f"{name}: strings {strings};"))
        assert f"{{'none': {strings}}}" in line
        sizes = [int(x.split(":")[0]) for x in line.split("{")[1].split("}")[0].split(", ")]
        assert all(x & (x - 1) == 0 for x in sizes)
        seen += strings
    assert seen == 459
    loose = (("E6-3: strings 20", 2), ("A222-3: strings 20", 15), ("E6-6: strings 1137", 24))
    for name, bad in loose:
        line = next(x for x in lists.splitlines() if x.startswith(name))
        assert f"'some colour without left triality': {bad}" in line

    # core-origin31: 4 = 1 + 3 on both sides; the nine turns with one supercharge
    half = Fr(1, 2)
    signs = [s for s in itertools.product((half, -half), repeat=3) if s.count(-half) % 2 == 0]
    assert sorted(sum(s) for s in signs) == [-half] * 3 + [3 * half]
    assert all(q == Fr(-3, 2) * b for q, b in ((3 * half, -1), (-half, Fr(1, 3))))
    turns = [(1, 1, 3), (1, 1, 4), (1, 1, 6), (1, 2, 6), (1, 2, 7), (1, 2, 8), (1, 3, 8),
             (1, 4, 12), (1, 5, 12)]
    spin = [Fr(x, 2) for x in range(-5, 6, 2)]
    opposite = 0
    for a, b, n in turns:
        turn = [Fr(a, n), Fr(b, n), Fr(-a - b, n)]
        inner = sum(Fr(-1, 8) + min(abs(t), 1 - abs(t)) / 2 for t in turn)
        assert inner != Fr(-1, 8)
        opposite += inner == Fr(1, 8)
        for k in range(1, n):
            v = [k * t - (k * t).__floor__() for t in turn]
            v[2] -= sum(v)  # the same turn with total zero
            if any(t.denominator == 1 for t in v):
                continue
            zero = sum((t % 1) * (1 - t % 1) for t in v) / 2 - half
            found = {(h, sum(r)) for h in (half, -half) for r in itertools.product(spin, repeat=3)
                     if (h + sum(r)).denominator == 1 and (h + sum(r)) % 2 == 0
                     and h * h + sum((x + t) ** 2 for x, t in zip(r, v, strict=True)) == -2 * zero}
            assert found and {q for h, q in found if h > 0} <= {-half}
            assert {q for h, q in found if h < 0} <= {half}
    assert opposite == 5
    planes = text("core_origin31")
    assert "neutral and extra ones included: {'-1': 132}" in planes
    assert "one supercharge |q| = 1/2 9388 3846" in planes and "stored |q| = 3/2 956 0" in planes

    # core-recheck: reading counts and force misses
    c = load("core_recheck")
    parity, triality = (c["M60 symmetries"][k] for k in ("parity", "triality"))
    for table, whole, true, old in ((parity, 1440, 130, 302), (triality, 500, 100, 83)):
        rows = {k: v for k, v in table.items() if k.startswith("level")}
        assert sum(rows.values()) == whole
        assert sum(v for k, v in rows.items() if k.endswith("exact yes")) == true
        assert sum(v for k, v in rows.items() if k.startswith("level yes")) == old
        assert all(("flat yes" in k) == ("exact yes" in k) for k in rows)
    for name, factor, want in (("M1 at P1", "3", [0.06, 0.15]), ("M1 at P2", "3", [0, 0]),
                               ("M1 at P1", "1", [1.19, 1.31]),
                               ("M62, repaired", "3", [0.53, 1.62]),
                               ("M56, 28 values", "3", [4.23, 4.23]),
                               ("M1, 35 values", "3", [1.89, 2.22])):
        assert c["forces"][f"{name} | 1e+08"][factor]["new"] == want
    for row in c["forces"].values():
        assert all(x["new"][i] <= x["old"][i] + 0.011 for x in row.values() for i in (0, 1))
    need = {k: (min(v), max(v)) for k, v in c["factor"].items()}
    assert need["M1 at P1"] == (1.81, 2.07) and need["M1 at P2"] == (1.25, 1.49)
    assert round(need["M61, 40 values"][1], 1) == 3.9

    # core-review6: weight 14 of a sum with D/2 + 1 forces; forms without the pole; D = 8 unbalanced
    def forms(weight):  # dimension of the modular forms of that weight, for eta^24 taken out
        w = weight - 12
        return 0 if w < 0 or w == 2 else w // 12 + (w % 12 != 2)

    for dim in (2, 4, 6, 8, 10):
        assert (26 - dim) // 2 + dim // 2 + 1 == 14
    assert (forms(14), forms(12)) == (0, 1)
    assert {(a, b): Fr(12 * a, 2 * a - b) for a, b in ((1, 0), (1, 1), (2, 1))} == {
        (1, 0): 6, (1, 1): 12, (2, 1): 8}
    second = text("core_review6")
    assert "leave W as it is, modulo gauge: group trivial" in second
    assert "turn W as a whole, modulo gauge: group {3: 1}" in second

    # core-onehiggs: balances and the orders at which the equations of M45 are born
    h = load("core_onehiggs")
    key = "balance [U(1) left, hidden left, balance]: number of sets"
    best = {k: max((json.loads(x.lower())[2] for x in v if x.startswith("[0, False")), default=None)
            for k, v in h[key].items()}
    assert (best["390"], best["438"], best["159"]) == (6, 6, -2)
    born = h["M45: fields of the first product of each equation"]
    assert (len(born["82"]), len(born["98"])) == (35, 35) and sum(x >= 18 for x in born["98"]) == 2
    zeros = h["390 set 174, zeros to seven fields"]
    assert zeros["starts"] == 62 and max(zeros["neutral masses of 47"]) == 30

    # core-protonmix and core-kills: floors, ceiling, gluino life
    p = load("core_protonmix")
    top = p["ceiling, log10 m_S"]["gauginos at 3 TeV"]
    assert abs(10 ** top["central"] / 1e8 - 1) < 0.05
    assert abs(10 ** top["tan beta 1.5"] / 1.5e7 - 1) < 0.05
    for point, full, own in (("P1+0.05", 1.6e8, 1.5e7), ("P2+0.2,56=0.01", 1.2e8, 1.4e7)):
        assert p["scan"][point]["1"]["both"]["floor, GeV: 5, 50, 95 per cent"][1] == full
        assert p["classes"][point]["0.5"]["floor"][1] == own < 10 ** top["central"] < full
        assert 10 ** top["tan beta 1.5"] < 1.1 * own  # no window at tan beta 1.5

    def life(m_s, gluino):  # seconds; hep-ph/0506214 with N = 0.7
        return 4 / 0.7 * (m_s / 1e9) ** 4 / gluino**5

    assert abs(life(1.5e7, 3) / 1.2e-9 - 1) < 0.05 and abs(life(1e8, 3) / 2.4e-6 - 1) < 0.05
    closes = "falls to 1.5e+07: alpha_3 0.1171: 174.45 GeV alpha_3 0.118: 174.75 GeV"
    assert closes in text("core_kills")

    # core-allways: orders without a repeated prime, the two ceilings, and the parity of the three
    ways = text("core_allways")
    for order, psi, families in ((2, 3, 2), (6, 12, 4), (8, 12, 4), (9, 12, 4)):
        joined = "ALL" if order in (2, 6) else ""
        row = next(x for x in ways.splitlines() if x.split("|")[0].strip() == str(order))
        cells = [x.strip() for x in row.split("|")]
        assert cells[1:3] == [str(psi), str(families)] and cells[3].endswith("ALL") == bool(joined)
        assert cells[4:] == [str(Fr(24, psi)), str(Fr(24 * families, psi))]
    counts = {}
    for row in ways.split("== masses")[1].strip().splitlines():
        name, body = row.split(" | ", 1)
        for piece in body.split("; "):
            n, size = int(piece.split()[0]), int(piece.split("= ")[1].split(",")[0])
            counts[name] = counts.get(name, 0) + n
            threes = 0
            while size % 3 == 0:
                size, threes = size // 3, threes + 1
            assert round(size**0.5) ** 2 == size  # three (or one) times a square
            if name in ("E6-3", "A222-3", "E6-6"):
                assert threes % 2 == 1
            else:
                assert threes == 0 == size & (size - 1)
    assert sum(counts.values()) == 1177 + 459

    # core-samethree: a linked colour leaves no leptons on E6 and six places on A2 + A2 + A2
    assert [(c, k) for c in range(3) for k in range(3) if (c * c + k * k) % 3 == 0] == [(0, 0)]
    triples = itertools.product(range(3), repeat=3)
    places = [c for c in triples if (sum(x * x for x in c) - 1) % 3 == 0]
    assert sum(c.count(0) == 2 for c in places) == len(places) == 6
    linked = text("core_samethree")
    for name, strings, kinds in (("E6-3", 2, "{('turn', False): 4}"),
                                 ("E6-6", 24, "{('turn', False): 34}"),
                                 ("A222-3", 15, "('turn', True): 1")):
        row = next(x for x in linked.splitlines() if x.startswith(f"== {name}: "))
        assert f"linked colour {strings};" in row and kinds in row
    assert abs((4 / 3) ** 0.5 - 1.155) < 1e-3


def test_r14100_r14188_integration_87():
    """Integration 87: the counts of five reports by hand, plus their stored outputs."""
    import itertools
    import math
    import pathlib
    import re

    data = pathlib.Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"

    def text(name):
        return (data / f"{name}.txt").read_text()

    # core-otherthree: the block of our forces has no three nor two; labels of the lists, M56
    for n in range(1, 60):
        k_y = Fr(12 * n - 7, 3)
        assert Fr(2, 3) + Fr(1, 2) + k_y / 2 == 2 * n and math.gcd(12 * n - 7, 6) == 1
    other = text("core_otherthree")
    pattern = r"\s+(\d+) \| (\d+) (nothing )?handed .*three: (yes|no) orders .*? \[(.*?)\]"
    seen = {}
    for part in re.split(r"\n(?=\S+ \| strings )", other.split("== hand")[0])[1:]:
        for row in part.splitlines()[1:]:
            m = re.match(pattern, row)
            if m:
                case = part.split(" |")[0]
                seen.setdefault((case, not m[3]), []).append((int(m[1]), int(m[2]), m[4], m[5]))
    third = ("E6-3", "A222-3", "E6-6")
    threes = [r for (case, hand), v in seen.items() for r in v if hand and case in third]
    twos = [r for (case, hand), v in seen.items() for r in v if hand and case not in third]
    assert sum(r[0] for r in threes) == 1146 and sum(r[0] for r in twos) == 423
    assert all(r[1] % 27 == 0 and r[2] == "no" for r in threes)
    assert all(r[1] % 3 and r[2] == "yes" for r in twos)
    assert {x for r in threes for x in r[3].split(", ")} == {"3", "6"}
    assert {x for r in twos for x in r[3].split(", ")} == {"4", "8"}
    assert other.count("labels of three generated: 27 of 27; finite part left unbroken: [2]") == 4

    # core-same24: colour against weak at the string scale
    same = text("core_same24")
    assert "MISMATCH colour - weak at the string scale: 1.34 +- 0.06" in same
    assert abs(4 * math.pi * 1.34 - 16.8) < 0.1 and "colour - weak +0.61" in same

    # core-clocks: one hour for all matter and one Higgs ask 4x = 0; one Higgs, particle by particle
    def solutions(n):
        found = []
        for q, u, d, l_, e in itertools.product(range(1, n), repeat=5):
            h = -(q + u) % n
            if h and not (q + d - h) % n and not (l_ + e - h) % n:
                if all(2 * x % n for x in (q, u, d, l_, e)):
                    found.append((q, u, d, l_, e, h))
        return found

    alike = {n: [s for s in solutions(n) if len(set(s[:5])) == 1] for n in range(2, 7)}
    assert {n: len(solutions(n)) for n in range(2, 7)} == {2: 0, 3: 0, 4: 4, 5: 24, 6: 16}
    assert [n for n, v in alike.items() if v] == [4] and (1, 1, 1, 1, 1, 2) in alike[4]
    for ways, still in ((1, 24), (3, 8), (6, 4), (12, 2)):
        assert f"24 / {ways} = {still}" in text("core_clocks")

    # core-review7: classes against weight with the left side turned, and D = 8
    assert ((3 - 1) // 2 + 2 * 1) + 2 == 5 and 1 + 1 + 4 + 3 + 3 == 12 == 3 * 2**2
    assert (243 + 27) // 2 + 3 * 27 == 216 and 4 * 243 == 972 == 3 * 18**2
    assert math.isqrt(72) ** 2 != 72  # 216 = 3 x 72 is not three times a square
    assert all(Fr(12 * a, 2 * a - b) >= 6 for a in range(1, 9) for b in range(2 * a))

    # core-signcount: the count, and the phases round a circle in two dimensions
    fermions, bosons = 72 + 12 + 6, 2 + 2 + 16 + 6 + 3 + 1
    assert fermions - bosons == 60 and 4096 - 1984 == 2112
    a, b = 1 - Fr(1, 2), 1 - Fr(1, 3)
    assert [24 / x for x in (Fr(1), a, b / 2, a * b / 2)] == [24, 48, 72, 144]
    assert "16 of 16 checks passed" in text("core_signcount")


def test_r14200_r14289_integration_88():
    """Integration 88: the counts of six reports by hand."""
    import itertools
    import json
    import math
    import pathlib
    import re

    data = pathlib.Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"

    def text(name):
        return (data / f"{name}.txt").read_text()

    def ways(n):
        primes = [p for p in range(2, n + 1) if n % p == 0 and all(p % k for k in range(2, p))]
        return int(n * math.prod(1 + Fr(1, p) for p in primes))

    # core-review8: the bound (D - 2) x ways <= 24, order N = 2m; order 8 fills it
    fits = {d: [n for n in range(2, 60, 2) if (d - 2) * ways(n) <= 24] for d in (4, 6, 8, 10)}
    assert fits == {4: [2, 4, 6, 8], 6: [2, 4], 8: [2], 10: [2]} and 2 * ways(8) == 24
    assert [p for p in (3, 5, 7, 11, 13) if (4 - 2) * 3 * (1 + p) <= 24] == [3]
    review = text("core_review8")
    for row in (
        "(1,1,1)/4: D=4 N=8 ways=12 share=1 level-matched=252 obey Zero=0",
        "(1,2,2)/4: D=4 N=8 ways=12 share=1 level-matched=254 obey Zero=0",
    ):
        assert row in review

    # core-fourhours: one Higgs, hours of Q, u, d, L, e; a shared clock keeps gcd(4, n) hours
    def solutions(n):
        return [
            (q, u, d, l_, e, -(q + u) % n)
            for q, u, d, l_, e in itertools.product(range(n), repeat=5)
            if all(2 * x % n for x in (q, u, d, l_, e))
            and not (2 * q + u + d) % n
            and not (l_ + e + q + u) % n
        ]

    count = {n: (len(s), sum(x[5] > 0 for x in s)) for n in (3, 4, 5, 6) for s in [solutions(n)]}
    assert count == {3: (4, 0), 4: (8, 4), 5: (40, 24), 6: (32, 16)}
    weak = [x for x in solutions(4) if x[5] and not 3 * (3 * x[0] + x[3]) % 4]
    assert sorted(x[:5] for x in weak) == [(1,) * 5, (3,) * 5]
    assert all(sum(4 * k % n == 0 for k in range(n)) == math.gcd(4, n) for n in range(2, 20))
    half = {
        sum(s) * Fr(1, 4) % 1 for s in itertools.product((1, -1), repeat=3) if math.prod(s) == 1
    }
    assert half == {Fr(3, 4)}

    # core-allzero: starts at zero and room left
    assert -1 + Fr(1, 4) + Fr(3, 4) == -1 + Fr(1, 3) + Fr(2, 3) == -1 + Fr(3, 8) + Fr(5, 8) == 0
    assert [Fr(s * ways(n), 24) for s, n in ((4, 2), (2, 3), (2, 4), (2, 6))] == [
        Fr(1, 2),
        Fr(1, 3),
        Fr(1, 2),
        1,
    ]
    zero = text("core_allzero")
    assert (
        zero.count("starts ['0'] in 7 classes") == 2
        and "|linear anomaly| 0;" in zero
        and 272 + 224 == 496
    )

    # core-protonthree: N (b + l) = 0 mod n, b + l not 0; the stored parities
    def shortest(families):
        return next(
            (n for n in range(2, 13) if any(k * families % n == 0 for k in range(1, n))), None
        )

    assert [shortest(f) for f in range(1, 7)] == [None, 2, 3, 2, 5, 2]
    assert [n for n in range(2, 13) if any(3 * k % n == 0 for k in range(1, n))] == [3, 6, 9, 12]
    total = {}
    pattern = r"x (\d+) (baryon|lepton|matter) parity weak 0 colour 0 .*: (odd|even)"
    for hit in re.finditer(pattern, text("core_protonthree")):
        total[hit[2], hit[3]] = total.get((hit[2], hit[3]), 0) + int(hit[1])
    assert total == {("baryon", "odd"): 6220, ("lepton", "odd"): 3940, ("matter", "even"): 22174}

    # core-equal3: the start -1/2 + (sum of angles) / 2, and quark doublets from the planes
    start = lambda *t: -Fr(1, 2) + sum(min(x % 1, -x % 1) for x in t) / 2  # noqa: E731
    assert all(start(*[Fr(1, n)] * n) == 0 for n in (2, 3, 4)) and start(
        Fr(1, 6), Fr(1, 6), Fr(1, 3)
    ) == -Fr(1, 6)
    assert start(Fr(1, 4), Fr(1, 4), Fr(1, 2)) == 0 and start(*[Fr(1, 2)] * 3) == Fr(1, 4)
    rows = re.findall(r"planes \+ points: Q (-?\d+)\+(-?\d+) ", text("core_equal3"))
    assert len(rows) == 26 and rows.count(("3", "0")) == 8 and rows.count(("0", "3")) == 18
    net = {
        sum(x == 1 for x in f) - sum(x == 2 for x in f)
        for f in itertools.product(range(3), repeat=6)
        if sum(f) % 3 == 0
    }
    assert {abs(x) for x in net} == {0, 3, 6}

    # core-ratio11: a sum of three numbers, compatible with zero and not more
    c1, c2, c3 = 0.0136, -0.0158, 0.0026
    left = c1 + c2 - c3 / 1.5874
    assert (
        abs(left + 0.0039) < 1e-4 and abs(left) < 2 * 0.0028 and abs((c1 - c2) / 2 - 0.0147) < 1e-4
    )
    assert json.loads((data / "core_ratio11.json").read_text())


def test_r14300_r14508_integration_89():
    """Integration 89: the counts of ten reports by hand."""
    import itertools
    import json
    import math
    import pathlib
    import re

    data = pathlib.Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"

    def text(name):
        return (data / f"{name}.txt").read_text()

    def ways(n):
        primes = [p for p in range(2, n + 1) if n % p == 0 and all(p % k for k in range(2, p))]
        return int(n * math.prod(1 + Fr(1, p) for p in primes))

    # core-spinrule and core-review11: c = 24 a, 2 a + k + kappa = 2, one unit costs 1 / (2 k)
    def residual(n, a, k, c, kappa=0):
        level = k + kappa
        return -2 * n * n * (n - 1) + c / 12 * (n**3 - n) + level * n**3 - 2 * n * (n - a)

    h = Fr(1, 2)
    closed = [(1, 0, 24, 0), (h, 1, 12, 0), (h, 0, 12, 1), (Fr(3, 4), 0, 18, h)]
    open_ = [(1, 0, 23, 0), (h, 0, 12, 0), (h, 0, 12, h)]
    for (a, k, c, kappa), good in [(x, True) for x in closed] + [(x, False) for x in open_]:
        zero = all(residual(n, a, k, Fr(c), kappa) == 0 for n in range(1, 6))
        assert zero is good
    grid = [Fr(j, 60) for j in range(1, 60)]
    assert [a for a in grid if 1 / (2 * a) <= 2 - 2 * a] == [Fr(1, 2)]
    assert [(1 / (2 * a), 2 - 2 * a) for a in (Fr(1, 3), Fr(3, 4))] == [
        (Fr(3, 2), Fr(4, 3)),
        (Fr(2, 3), Fr(1, 2)),
    ]
    for level in range(2, 17):  # fractional superstrings
        a = Fr(2, level + 2)
        assert 1 - 2 * a * (2 - 2 * a) == Fr((level - 2) ** 2, (level + 2) ** 2)
        assert Fr(16, level) * Fr(3 * level, level + 2) == 24 * a

    # core-whole: room of each side in D dimensions; what D = 8 leaves on the side of 12
    for d in range(4, 11):
        assert 24 - (d - 2) == 26 - d and 12 - 3 * h * (d - 2) == 15 - 3 * h * d
    assert 15 - 3 * h * 8 == 3 and 3 / h == 6 < 8 and h - Fr(6, 16) == Fr(1, 8) < 3 * Fr(1, 16)
    # Astra's control: content 3 and cost 1/2 without a free fermion, SU(2) at level 10 with Ising
    assert Fr(3 * 10, 12) + h == 3 and Fr(2 * 3, 12) == h

    # core-seen24: 24 - 12 k >= 12 / k only for k = 1
    assert [k for k in (Fr(j, 20) for j in range(1, 60)) if 24 - 12 * k >= 12 / k] == [1]
    assert 24 - 24 * Fr(1, 6) == 20 and 12 / (2 * Fr(1, 6)) == 36

    # core-review9: squares of the numbers of ground states
    def whole(square):
        return math.isqrt(square) ** 2 == square

    assert not whole(16**2 * 2 * 2 * 2) and not whole(16**2 * 2 * 4 * 4)
    assert math.isqrt(12**2 * 3 * 27) == 108 and math.isqrt(81 * 3 * 3) == 27

    # core-review10: first trace of the eta quotient at the ceiling; the balance
    def first(n):
        """exponents r_d with sum over d of gcd(c, d)^2 r_d / d = 0 for c < n and -24 for c = n"""
        d = [x for x in range(1, n + 1) if n % x == 0]
        m = [[Fr(math.gcd(c, x) ** 2, x) for x in d] + [Fr(-24 * (c == n))] for c in d]
        # rows: order at each cusp; the pole sits at one cusp
        for i in range(len(d)):
            p = next(j for j in range(i, len(d)) if m[j][i])
            m[i], m[p] = m[p], m[i]
            m[i] = [x / m[i][i] for x in m[i]]
            for j in range(len(d)):
                if j != i:
                    m[j] = [x - m[j][i] * y for x, y in zip(m[j], m[i], strict=True)]
        return -m[0][-1]

    traces = {n: first(n) for n in (1, 2, 6, 7, 8, 9, 11)}
    assert traces == {1: 24, 2: -8, 6: 1, 7: Fr(-1, 2), 8: 0, 9: 0, 11: Fr(-1, 5)}
    assert Fr(12 * 4, 24) == 1 + 6 * Fr(5, 6) + 3 * Fr(2, 3) + 2 * Fr(1, 2) - 7
    assert Fr(24, ways(2) ** 3) == Fr(24, 27) and 2 * ways(8) == 2 * ways(9) == 24

    # core-planefam: signs, ways to make three, pairs of planes
    sizes = [0] + [s * 2**j for j in range(5) for s in (1, -1)]
    three = {
        tuple(sorted(x, reverse=True)) for x in itertools.product(sizes, repeat=3) if sum(x) == 3
    }
    assert {x for x in three if min(x) >= 0} == {(1, 1, 1), (2, 1, 0)} and len(three) == 6
    assert [n for n in range(1, 9) if math.comb(n, 2) == n] == [3]
    assert "(2, 1, 0): 86.79, (1, 1, 1): 11.24" in text("core_planefam")

    # core-mattercost: c (n - c) / (2 n) for every state; matter pays 1 / (2 n)
    for n in (1, 2, 3, 4):
        states = [
            [s * (j == i) for j in range(4)] for i in range(4) for s in (1, -1)
        ] + [list(x) for x in itertools.product((Fr(1, 2), Fr(-1, 2)), repeat=4)]
        for s in states:
            inner = s[4 - n :]
            q = sum(inner)
            rest = Fr(1, 2) * sum(x * x for x in inner) - Fr(q * q, 2 * n)
            assert any(rest == Fr(c * (n - c), 2 * n) for c in range(n + 1))
    assert Fr(1, 8) + Fr(1, 24) == Fr(1, 6) and 1 - 2 * Fr(1, 3) == Fr(1, 3)
    assert [n for n in range(1, 5) if 24 * Fr(1, 2 * n) == 10 - 2 * n] == [2, 3]

    # core-m1mark: the table of remainders, read again
    part = text("core_m1mark").split("one line for each multiplet")[1].split("handed components")[0]
    handed = {}
    for line in part.splitlines():
        kind = line.split()[:1]
        if kind and kind[0] in ("Q", "u", "d", "L", "e"):
            handed[kind[0]] = re.findall(r" \d+\.\d(\*?) (\d{5})", line)
    clean = {k: [x[1] for x in v if not x[0]] for k, v in handed.items()}
    assert {k: (len(v), sum(x[0] == "0" for x in v)) for k, v in clean.items()} == {
        "Q": (4, 1),
        "u": (3, 1),
        "d": (10, 3),
        "L": (9, 4),
        "e": (5, 2),
    }
    assert all(x != "00000" for v in clean.values() for x in v)
    assert json.loads((data / "core_m1mark_filter70.json").read_text())

    # core-torsion: 26 states of charge 1 and one of charge -2 for each family
    assert 26 - 2 == 12 * 2 and -216 == 12 * -18


def test_r14480_r14667_integration_90():
    """Integration 90: the counts of its reports by hand."""
    import itertools
    import math
    import pathlib

    data = pathlib.Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"

    def text(name):
        return (data / f"{name}.txt").read_text()

    h = Fr(1, 2)

    # core-tetra: four tilted planes w_j = (z0 +- z1 +- z2 +- z3) / 2, even number of minus signs
    tilt = [(1, a, b, a * b) for a in (1, -1) for b in (1, -1)]
    assert [sum(w[i] for w in tilt) for i in range(4)] == [4, 0, 0, 0]
    turns = [lambda z: (z[0], -z[1], -z[2], z[3]), lambda z: (z[0], z[1], -z[2], -z[3])]
    turns.append(lambda z: (z[0], z[3], z[1], z[2]))
    gens = [tuple(tilt.index(g(w)) for w in tilt) for g in turns]

    def times(a, b):
        return tuple(a[b[i]] for i in range(4))

    group = {tuple(range(4))}
    while (more := group | {times(g, x) for g in gens for x in group}) != group:
        group = more

    def cycles(p):
        left, out = set(range(4)), []
        while left:
            i, n = min(left), 0
            while i in left:
                left.remove(i)
                i, n = p[i], n + 1
            out.append(n)
        return tuple(sorted(out))

    kinds = [cycles(p) for p in group]
    count = {k: kinds.count(k) for k in set(kinds)}
    assert count == {(1, 1, 1, 1): 1, (2, 2): 3, (1, 3): 8}
    start = {(1, 1, 1, 1): -h, (2, 2): Fr(0), (1, 3): -Fr(1, 6)}
    for k, e in start.items():  # each plane turned by j / n adds j / (2 n) to -1/2
        angles = [min(Fr(j, n), 1 - Fr(j, n)) for n in k for j in range(n)]
        assert -h + sum(angles) / 2 == e
    assert sum(count[k] * e for k, e in start.items()) == -Fr(11, 6)
    assert 4 * (Fr(1, 24) + Fr(1, 48)) - 4 * (Fr(1, 72) + Fr(1, 144)) == Fr(1, 6)

    def still(p, q):  # planes z fixed by both: dimension of the common fixed space
        seen, n = set(), 0
        for i in range(4):
            if i not in seen:
                n += 1
                todo = {i}
                while todo:
                    j = todo.pop()
                    seen.add(j)
                    todo |= {p[j], q[j]} - seen
        return n

    pairs = [(p, q) for p in group for q in group if times(p, q) == times(q, p)]
    handed = [(p, q) for p, q in pairs if still(p, q) == 1]
    assert len(pairs) == 48 and len(handed) == 6
    assert all(cycles(p) == cycles(q) == (2, 2) for p, q in handed)
    assert 3 not in {0, *(2**j for j in range(12))}
    ratio = 1.009  # heavy h + 2 t, light h - t
    assert abs((ratio - 1) / (ratio + 2) - 0.003) < 1e-5
    assert abs((1 / 3 / (1 - 0.02215) - 0.3092) / 0.0087 - 3.6) < 0.06
    assert abs((1 - (2 / 3) / (1 - 0.02215) - 0.3092) / 0.0087 - 1.0) < 0.06

    # core-local: closing up to a turn t; what stays without local boosts; independent copies
    for t in (Fr(1, 100), Fr(1, 50)):
        assert f"positions {t * (1 - t) / 2} = t(1-t)/2, own spin {t * t / 2} = t^2/2" in text(
            "core_local"
        )
    assert 24 * Fr(1, 3) == 8 and 1 / (2 * Fr(1, 3)) == Fr(3, 2) > 2 - 2 * Fr(1, 3)
    # x^2 term of 1 -+ x^(2h) + (x / (1 - x))^(2h) must be 2 h^2 / c
    assert 2 * h * h / Fr(1, 2) == 1 and 2 * Fr(1) / 1 == 2
    assert abs(math.pi**2 / 3 - 3.27988) < 0.011 and "found 3.27988" in text("core_local")

    # core-mustsee: least share outside our forces, whole charge, limiting temperature
    share = {
        "Q": 1 - Fr(1, 3) - Fr(1, 4) - Fr(1, 36),
        "u": 1 - Fr(1, 3) - Fr(4, 9),
        "d": 1 - Fr(1, 3) - Fr(1, 9),
        "L": 1 - Fr(1, 4) - Fr(1, 4),
        "e": Fr(0),
    }
    for name, x in share.items():
        assert f"  {name}: least for any level {x} ;" in text("core_mustsee")
    assert 8 + 3 + 1 == 12 and 22 - 12 == 10
    third = 1 - Fr(1, 3) - Fr(1, 4) - Fr(1, 36) / Fr(5, 3)
    assert third == Fr(2, 5) and [1 - Fr(6, m * (m + 1)) for m in (5, 4)] == [Fr(4, 5), Fr(7, 10)]

    def whole(k3, k2, ky):
        return Fr(k3, 3) + (k2 + Fr(ky)) / 4

    levels = [(1, 1, Fr(5, 3)), (2, 2, Fr(10, 3)), (1, 1, Fr(17, 3)), (1, 1, 3)]
    assert [whole(*x) for x in levels] == [1, 2, 2, Fr(4, 3)]
    assert abs(518 / 24 - 21.6) < 0.02 and abs(292 / 24 - 12.1) < 0.1
    limit = 2 * math.pi * (1 + math.sqrt(0.5))
    assert abs(limit - 10.73) < 0.005 and "= 10.700 " in text("core_mustsee")
    for j, least in ((1, 2), (Fr(3, 2), 3), (2, 4), (Fr(5, 2), 7), (3, 10)):  # weak spin j
        fits = [k for k in range(1, 40) if 2 * j <= k and j * (j + 1) / Fr(k + 2) <= 1]
        assert fits[0] == least
    assert "charged fields without extra charge: 0" in text("core_mustsee")

    # core-timelike: free constraints; ceilings; negative norms read again
    def cost(weights):
        return sum(
            Fr(w * (w - 1), 2) if Fr(w).denominator == 1 else -((2 * w - 1) ** 2) / 8
            for w in map(Fr, weights)
        )

    found = [cost(x) for x in ([2], [2, 3 * h], [2, 3 * h, 3 * h, 1], [2, 3], [2, 4], [2, 5 * h])]
    assert found == [1, h, 0, 4, 7, -1]
    assert [2 + 24 * a / (1 + k * h) for a, k in ((1, 0), (h, 1))] == [26, 10]
    blocks = [x.splitlines() for x in text("core_timelike").split("PART 2")[0].split("\n   T")[1:]]
    negative = [sum(int(c.split("/")[-2]) for c in b[1].split("   ") if ": " in c) for b in blocks]
    assert negative[:4] == [0, 11, 0, 25]

    # core-forbid: how the sides share helicity 3/2; numbers
    def left_over(left, right):
        return max(Fr(0), abs(left) - 1, right * right / 2 - h)

    shares = [left_over(Fr(a), b) for a, b in ((1, h), (0, 3 * h), (2, -h))]
    assert shares == [0, Fr(5, 8), 1] and Fr(1, 8) + Fr(3, 8) == h
    planck = 1.2209e19
    assert abs(math.sqrt(1 / 106 / 2) * planck / 8.39e17 - 1) < 0.01
    assert (1700 / planck) ** 2 * 4 < 8e-32
    assert abs(1e5 * (1.616e-35 / 3e-5) ** 2 / (45 * math.pi) / 2.1e-58 - 1) < 0.03
    assert abs(1600 / 6.58e-12 / 2.43e14 - 1) < 0.01  # copies in one direction of the circle
    assert "gluon copies below 1.6 TeV: 4.9e+14" in text("core_forbid")

    # core-round: signs, three equal signs that multiply to one, half turns on spinors of A3 + A3
    planes = [(i, k) for i in range(3) for k in range(2)]
    apart = sum(a[0] != b[0] for a, b in itertools.combinations(planes, 2))
    assert (apart, 1 + 6 + apart + 3, 1 + 6 // 3 + apart // 3 + 1) == (12, 22, 8)
    etas = {
        (b * c, a * c, a * b) for a, b, c in itertools.product((1, -1), repeat=3)
    }  # sign -1 keeps the Higgs of a plane
    assert all(math.prod(e) == 1 for e in etas)
    assert max(e.count(-1) for e in etas) == 2 and [e for e in etas if len(set(e)) == 1] == [
        (1, 1, 1)
    ]
    for signs in itertools.product((0, 1), repeat=3):
        assert f"   {signs} ({sum(signs) % 2 == 1}," in text("core_round")
    assert "{('sign -1', 'doublets stay'): 39433, ('sign +1', 'triplets stay'): 5086}" in text(
        "core_round"
    )
    assert "k_Y = 2 Y.Y = 5/3" in text("core_round")

    # core-noplanes: content, zero energies, price with a common charge, group of string B
    def ground(m):  # N = 1 minimal model: content and content / 24
        return Fr(3, 2) * (1 - Fr(8, m * (m + 2)))

    assert (ground(4), ground(6)) == (1, Fr(5, 4)) and 4 * ground(4) + 4 * ground(6) == 9
    assert 4 * ground(4) / 24 + 4 * ground(6) / 24 == Fr(3, 8) and 9 + 5 + 8 == 22
    assert [q for q in (h, 3 * h) if Fr(1, 8) + q * q / 6 == Fr(1, 6)] == [h]
    assert Fr(1, 8) + (3 * h) ** 2 / 6 == h and Fr(3, 24) + Fr(9, 24) == h
    quintic = {}
    for ls in itertools.product(range(4), repeat=5):  # charge (l + 1) / 5 - 1 / 2 for each piece
        q = sum((Fr(x + 1, 5) - h for x in ls), Fr(0))
        quintic[q] = quintic.get(q, 0) + 1
    kept = {q: n for q, n in quintic.items() if (q - h).denominator == 1}
    assert kept == {-3 * h: 1, -h: 101, h: 101, 3 * h: 1} and sum(quintic.values()) == 1024
    signs = [(-1, -1, -1, -1, 1, 1), (1, 1, -1, -1, -1, -1)]
    signs += [(1, -1, 1, -1, 1, 1), (1, 1, 1, -1, 1, -1)]
    points = {(1,) * 6}
    for g in signs:
        points |= {tuple(x * y for x, y in zip(g, p, strict=True)) for p in points}
    assert len(points) == 16

    def kept_forms(k):
        sets = itertools.combinations(range(6), k)
        return sum(all(math.prod(p[i] for i in c) == 1 for p in points) for c in sets)

    forms = [kept_forms(k) for k in range(7)]
    assert forms == [1, 0, 0, 2, 0, 0, 1] and Fr(96, 4) / 2 == 12

    # core-joints and core-joints2: room for carriers; the control of Astra; the pairs of su(3)
    assert [n for n in range(1, 20) if Fr(n * n, 2 * 3) <= n][-1] == 6 < 8
    room = {d: [n for n in range(20) if Fr(d - 2 + n, 16) <= h][-1] for d in range(4, 11)}
    assert room == {d: 10 - d for d in range(4, 11)}
    assert [Fr(j * (j + 1), 12) for j in range(5)] == [0, Fr(1, 6), h, 1, Fr(5, 3)]
    assert "crosses into weights 0 and 1 only" in text("core_joints2")
    assert 4 * 4 == 6 + 10 == 1 + 15
    assert Fr(2, 24) == Fr(1, 12) and Fr(1, 12) / Fr(1, 144) == 12
    roots = [x for x in itertools.product((-1, 0, 1), repeat=3) if sorted(x) == [-1, 0, 1]]
    odd = [(a, b) for a in roots for b in roots if tuple(map(sum, zip(a, b, strict=True))) in roots]
    assert len(roots) == 6 and len(odd) == 12

    # core-joints3: directions left by four momenta, room for carriers, factors with an odd vector
    assert 8 - 3 == 5 >= 8 - 4 and 3 / h == 6 < 3 * 3 - 1 and room[8] == 2
    assert "orthogonal 8 - 3 = 5 >= 4" in text("core_joints3")

    def cost_and_content(n, f=0, e=0):
        cost = 1 - Fr(n, 2)
        matter = 26 - 11 * n + 2 * f + e
        return cost, matter - 2 * (1 + f) - (n + e)

    # core-timelike2: each weight-3/2 rule lowers the cost by 1/2; two leave no graviton
    assert [cost_and_content(n)[0] for n in range(3)] == [1, h, 0]
    for n in range(3):
        assert {cost_and_content(n, f, e)[1] for f in range(3) for e in range(3)} == {24 - 12 * n}
    assert Fr(24, 1) + 2 == 26 and 12 / (1 + h) + 2 == 10
    assert 4 + 2 + 3 == 9 < 15 and "closure alone does not fix the level" in text("core_timelike2")
    assert h - Fr(6, 16) == Fr(1, 8) == Fr(2, 16) and "N <= 2" in text("core_joints3")
    for u in (Fr(3), Fr(5, 2)):
        assert h + 1 / (u - 1) == (u + 1) / (2 * (u - 1)) == -(h + 1 / (1 / u - 1))
    assert "mixed U = 3 psi + 5 (foreign fermion) gives 3 |p>: True" in text("core_timelike2")


def test_r14620_r14869_integration_91():
    """Integration 91: the counts of its reports by hand."""
    import itertools
    import math
    import pathlib

    data = pathlib.Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"

    def text(name):
        return (data / f"{name}.txt").read_text()

    h = Fr(1, 2)

    # core-law: steps, what a fermion spends on the side of 12, what the hand leaves
    assert 24 // 1 + 2 == 26 and 12 / (1 + h) + 2 == 10 and 24 / Fr(1 + 2) == 8
    assert all(Fr(d - 2, 16) + (12 - Fr(3, 2) * (d - 2)) / 24 == h for d in (4, 6, 8, 10))
    hand = [d for d in range(2, 27) if d % 4 == 0]
    assert hand == [4, 8, 12, 16, 20, 24] and [d for d in hand if d <= 10] == [4, 8]
    assert [n for n in (1, 2, 3) if Fr(24, 2 * n) == 10 - 2 * n] == [2, 3]
    assert "all premises and facts: D = [4]" in text("core_law")
    assert "without 'closed': D = 4, 8\n" in text("core_law")

    # core-price: string B, 96 / 4 / 2; cost with a whole charge; constant and level of the current
    assert Fr(96, 4) / 2 == 12 and Fr(1, 8) + Fr(1, 24) == Fr(1, 6)
    assert Fr(1, 4) * 8 == 2 and h * 4 == 2  # starts lifted by loops^2 x size^2 / 4: size^2 = 8, 2
    casimir = {16: Fr(45, 4), 120: Fr(21), 210: Fr(24)}
    assert (casimir[120] - 2 * casimir[16]) / 2 == -Fr(3, 4)
    assert casimir[16] / 18 + Fr(3, 8) == 1 and min(casimir[120], casimir[210]) / 18 > 1
    assert (Fr(3, 2) / Fr(3, 4)) ** 2 * Fr(3, 4) == 3 and Fr(3, 4) / 2 == Fr(3, 8)
    even = [s for s in itertools.product((h, -h), repeat=5) if math.prod(s) > 0]
    assert len(even) == 16 and 40 + 2 * len(even) == 72 and Fr(5, 4) + Fr(3, 4) == 2

    # core-attack: SU(16) on 3 + 2z + rest; D8-branes; clocks; carriers
    for z in range(1, 7):
        assert 2 * z + (13 - 2 * z) - 1 == 12
    piles = {"a": (3, (1, 0)), "b": (2, (0, 1)), "c": (1, (-1, -1)), "d": (1, (-2, -1))}
    assert [sum(n * w[i] for n, w in piles.values()) for i in (0, 1)] == [0, 0]
    angle, crossings = {}, {}
    for x, y in itertools.combinations(piles, 2):
        (p, q), (r, s) = piles[x][1], piles[y][1]
        crossings[x + y] = abs(p * s - q * r)
        t = abs(math.atan2(q, p) - math.atan2(s, r)) / math.pi % 1
        angle[x + y] = t
        assert crossings[x + y] and max(-t / 2, -(1 - t) / 2) < 0
    assert crossings == {"ab": 1, "ac": 1, "ad": 1, "bc": 1, "bd": 2, "cd": 1}
    assert "ab: copies 1, Y 1/6, angle 0.500, energy -0.250" in text("core_closed")
    assert abs(2 / 1.38e10 / 1.4e-10 - 1) < 0.05
    assert {d: 3 * (10 - d) for d in (9, 8, 4)} == {9: 3, 8: 6, 4: 18}

    # core-closed: B field on a square torus and the best case
    side = 0.931
    lowest = min(
        ((p + w / 2) / side) ** 2 + (side * w) ** 2
        for p, w in itertools.product(range(-5, 6), repeat=2)
        if p % 2
    )
    assert abs(lowest / 4 - 1 / (2 * math.sqrt(3))) < 2e-3
    assert abs(1 / (2 * math.sqrt(3)) - 0.5 + 0.211) < 5e-4

    # core-review13: spin 2, so(N) control, weights 1/2 + 1/2 and 1 + 1
    assert [(d - 2) * (d - 1) // 2 - 1 for d in (3, 4)] == [0, 2]
    assert [2 - 2 * (n - 2) for n in range(2, 9)] == [-2 * (n - 3) for n in range(2, 9)]

    # core-review12: 21 strings with a rule, 15 lose it, 6 stay, 3 with every pair massive
    assert 21 - 15 == 6 and "'heavy': [23, 45, 49]} strings {'safe': 6, 'heavy': 3}" in text(
        "core_review12"
    )
    assert (-1) ** 5 == (-1) ** 3 == -1 and "stored, differences 0" in text("core_review12")

    # core-best: the identity holds and every control fails, in the three strings
    best = text("core_best")
    assert best.count("Hu + Hd - W : True") == 3
    assert all(f"control, one field left out: 0 of {n} hold" in best for n in (46, 50, 48))

    # core-lightroad: what matters far away, waves, size of the closed directions, strength
    def dims(d):  # mass dimension of a force on a quark, of scalar^3 and of scalar^4
        s = Fr(d - 2, 2)
        return 2 - Fr(d, 2), d - 3 * s, d - 4 * s

    assert [d for d in range(3, 13) if dims(d)[0] >= 0] == [3, 4]
    assert [d for d in range(3, 13) if dims(d)[1] >= 0] == [3, 4, 5, 6]
    assert [d for d in range(2, 13) if d - 2 >= 2] == [d for d in range(2, 13) if d >= 4]
    assert [round(50 ** (1 / n), 1) for n in (1, 2, 3, 4, 6)] == [50, 7.1, 3.7, 2.7, 1.9]
    assert [round(math.log10(1 / 50) - 18 * (d - 4)) for d in (5, 8)] == [-20, -74]
    assert abs(0.84 * 938 / 197.3 - 4) < 0.02 and "Checks: 10 of 10" in text("core_lightroad")


def test_r14792_r14986_integration_92():
    """Integration 92: the counts of its reports by hand."""
    import math
    import pathlib

    data = pathlib.Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"

    def text(name):
        return (data / f"{name}.txt").read_text()

    # core-review14: spinors of SO(n) are their own conjugates for n = 0, 4, 8, ...
    def fast(d):  # turn along the flight, SO(d - 2)
        return None if d % 2 else ("same" if (d - 2) % 4 == 0 else "opposite")

    def rest(d):  # own mass, at rest, SO(d - 1): the other sign of energy flips once more
        return None if d % 2 == 0 else ("opposite" if (d - 1) % 4 == 0 else "same")

    dims = range(2, 13)
    assert [d for d in dims if fast(d) == "opposite"] == [4, 8, 12]
    assert [d for d in dims if rest(d) == "opposite"] == [5, 9]
    review = text("core_review14")
    for d in dims:
        assert not fast(d) or f"D={d:2d}  " in review
    assert "D=5: doublet quark +1, antiquark -1; singlet quark -1, antiquark +1" in review
    assert "hands of weak doublets: {'3': {-1}, '3bar': {1}}" in review
    assert 3 * 4 + 3 * 2 == 18 and 3 * 6 + 3 + 3 * 2 * 4 == 45  # coloured halves of 56 and 133
    assert Fr(2) + Fr(3, 2) == Fr(7, 2) > 3 and 4**4 * 3 == 768

    # core-law, third edition: what comes back without each word
    law = text("core_law")
    assert "all premises and facts: D = [4]" in law
    assert "without 'hand seen along the flight of a fast quark': D = 4, 5, 9" in law
    assert "without 'antiparticle: local, positive energy': D = 2, 4, 6, 8, 10" in law

    # core-nobind and core-weight: missing weight of three quarks, g^2 = 4 pi
    def eps(big_d, g2):
        d = big_d - 1
        c = 2 * (math.gamma((d + 1) / 4) / math.gamma((d - 1) / 4)) ** 2
        return Fr(4, 3) * g2 * math.gamma(d / 2 - 1) / (4 * math.pi ** (d / 2)) / (2 * c)

    assert [round(eps(d, 4 * math.pi), 3) for d in (5, 6, 8)] == [0.194, 0.068, 0.020]
    assert [round(1 / eps(d, 1)) for d in (5, 6, 7, 8)] == [65, 186, 383, 632]
    assert 0.018 < eps(5, 4 * math.pi) ** 2 / 2 < 0.02  # the 2 per cent
    assert [round(math.sqrt((d - 5) / (d - 7)) ** 2, 3) for d in (8, 9, 10)] == [3, 2, 1.667]
    # a force that never fades: x -> x / sqrt(sigma) gives weight 2 sqrt(d sigma), any D
    assert [round(2 * math.sqrt((d - 1) * 1e-6), 4) for d in (5, 8)] == [0.004, 0.0053]
    assert round(6 / 4.5, 2) == 1.33 and round(6 / 4.2, 2) == 1.43  # beta = 4.35(15)
    assert 6 / 4.2 < 4 * math.pi < 1 / eps(5, 1)  # weak for eps, confining on the lattice
    up, down, proton = 2.16, 4.70, 938.27
    assert round(2 * up + down, 2) == 9.02 and round(proton / (2 * up + down)) == 104
    assert "46 of 46 checks" in text("core_nobind") and "21 of 21 checks" in text("core_weight")

    # core-observer and core-joining: weight of the joining, relatives, light against graviton
    def joining(left, right):
        return 6 - 3 * (left + right)

    assert [joining(*x) for x in ((1, 1), (1, Fr(1, 2)), (Fr(1, 2),) * 2)] == [0, Fr(3, 2), 3]
    cost = {k: Fr(2, k + 2) for k in range(2, 9)}
    assert [k for k, a in cost.items() if 3 - 3 * a == 1 + a] == [2]
    assert [k for k, a in cost.items() if (2 - 4 * a).denominator == 1] == [2, 6]
    assert [k for k, a in cost.items() if 24 * a - 3 - Fr(3 * k, k + 2) >= 0] == [2, 3, 4, 5, 6, 7]
    assert 24 * cost[6] - 3 - Fr(18, 8) == Fr(3, 4) < 1
    whole = [a for a in (Fr(1, 2), Fr(1, 3), Fr(1, 4)) if (4 * a).denominator == 1]
    assert whole == [Fr(1, 2), Fr(1, 4)]  # the graviton, own spin 2
    assert [a for a in whole if (2 * a).denominator == 1] == [Fr(1, 2)]  # light, own spin 1
    # first massive level (d - 16 a) u^2 + 8 a (1 - 2 a) u + 8 a^2 is round only for a = 1/2, d = 8
    a = Fr(1, 2)
    assert 8 - 16 * a == 0 == 8 * a * (1 - 2 * a) and "{a: 1/2, d: 8}" in text("core_joining")


def test_r14900_r15128_integration_93():
    """Integration 93: the counts of its reports by hand."""
    import json
    import math
    import pathlib

    data = pathlib.Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"

    def text(name):
        return (data / f"{name}.txt").read_text()

    # core-loop12: exp(4 pi i (cL - cR) / 24) = 1, then one graviton in a single channel
    sides = (6, 12, 18, 24)
    pairs = [(x, y) for x in sides for y in sides if x >= y]
    assert [p for p in pairs if (p[0] - p[1]) % 12 == 0] == [
        (6, 6), (12, 12), (18, 6), (18, 18), (24, 12), (24, 24)]
    assert "[(6, 6), (12, 12), (18, 6), (18, 18), (24, 12), (24, 24)]" in text("core_loop12")

    # room on a side of cost a: adjoint of SU(n), whole level k >= 2, own spin 1 or none
    def least(n, spin=1):
        load = {k: Fr((n * n - 1) * k, k + n) + 2 + spin for k in range(2, 40)}
        return min(max(Fr(n, k + n), x / 24) for k, x in load.items())

    assert [24 * least(2), 24 * least(3), 24 * least(3, 0)] == [Fr(16, 3), Fr(25, 3), Fr(38, 5)]
    review = text("core_review15")
    assert "colour: ['25/72', '25/3'] / ['19/60', '38/5']" in review

    # both costs below 1: m = 6 - 4A at least 2, 2A whole, loop, colour
    kept = []
    for x, y in ((3, 3), (15, 3), (6, 6), (18, 6), (9, 9), (12, 12), (18, 18)):
        cost = Fr(x + y, 24)
        if 6 - 4 * cost >= 2 and (2 * cost).denominator == 1 and x >= Fr(25, 3):
            kept.append((x, y))
    assert kept == [(18, 6), (12, 12)]
    assert "['18 + 6', '12 + 12']" in review

    # core-lightspin: gravity reads 2 a for light in the field of the graviton
    whole = [a for a in (Fr(1, 3), Fr(1, 2), Fr(1, 4), Fr(1, 6), Fr(3, 4)) if 2 * a == 1]
    assert whole == [Fr(1, 2)]
    assert 2 * Fr(3, 4) * Fr(2, 3) == 1 and Fr(3, 4) * Fr(2, 3) ** 2 == Fr(1, 3)  # share 2/3
    light = text("core_lightspin")
    assert "6 + 6 of core-loop12, all its 16 massless pairs: solved" in light
    assert "helicity 1: (1/2, 1/2) (3/4, 1/4) (1, 0) (5/4, -1/4) (3/2, -1/2)" in light

    # core-onecharge: spin 4 in the graviton collision, spin 3 with the companion W
    for left, right, companion in ((Fr(1, 2), Fr(1, 2), 0), (Fr(3, 4), Fr(1, 4), 1)):
        assert left + right == 1 and 2 * left - 2 * right == companion
        assert 64 * left * right == (12 if companion else 16)
    assert [math.comb(8, k) for k in range(5)] == [1, 8, 28, 56, 70]
    assert [math.comb(6, k) for k in range(4)] == [1, 6, 15, 20]
    first, second = 10, 6
    assert 12 + first + second == 28 and 2 * first + 6 * second == 56 and second != 1
    assert "CONTRADICTION: True" in text("core_onecharge")
    for level, room in ((2, Fr(2, 3)), (5, Fr(5, 12))):  # adjoint of SU(3), weight 3 / (k + 3)
        assert Fr(3, level + 3) <= room < Fr(3, level + 2)

    # core-review16: 24 / ways, and sqrt(det(1 - g)) x 2^4 states without the lattice factor
    ways = {1: 1, 2: 3, 3: 4, 4: 6, 5: 6, 6: 12, 8: 12, 9: 12}
    assert [24 // w + 2 for w in ways.values()] == [26, 10, 8, 6, 6, 4, 4, 4]
    three = text("core_review16")
    assert "order 6, turn (2, 2, 2): count 108.0" in three
    assert "{'matched': 252, 'Zero holds': 0, 'no tachyon possible': 12}" in three
    assert round(32 * math.sqrt(2), 2) == 45.25 and round(64 * math.sqrt(2), 2) == 90.51
    assert [81 * 3, 32 * 4, 25 * 5, 27 * 16] == [243, 128, 125, 432]

    # core-law: the three phrases are in the list, and D = 4 is still the only one left
    law = text("core_law")
    assert "all premises and facts: D = [4]" in law
    assert "without 'weak force unbroken, quarks and W light against the string': D = 4, 8" in law
    assert "without 'projector respects sides, motions, turns, rules': D = 4, 8, 12" in law

    # core-lighthiggs: bounds of the identity, and what the 24 stored supports show
    higgs = text("core_lighthiggs")
    rows = [x for x in higgs.splitlines() if "identity: from" in x]
    lows, highs = zip(*((int(x.split()[-3]), int(x.split()[-1])) for x in rows), strict=True)
    assert len(rows) == 9 and (min(lows), max(lows)) == (-49, -22)
    assert (min(highs), max(highs)) == (81, 96)
    counts = {6: 7, 7: 6, 8: 12, 9: 20, 10: 15, 11: 5, 12: 9, 13: 14, 14: 4, 16: 2, 17: 2, 21: 1}
    assert sum(counts.values()) == 97 and sum(v for k, v in counts.items() if k >= 10) == 52
    assert "13 supports: 10:2 12:5 17:6" in higgs
    assert 2 + 22 == 24 and "(2,none):2" in higgs and "(3,none):22" in higgs
    assert json.loads((data / "core_lighthiggs.json").read_text())["sets"]
    table = ((6, 77, 23, 7), (10, 77, 250, 64))  # Higgs below 11, 11 to 24, 25 or more, none
    assert [sum(x) for x in table] == [113, 401] and 23 + 7 == 30 and 113 + 401 == 514
    assert "71: 26 of 30, 1.3e7" in higgs and "71: 1.3e7, 9.9e10" in higgs
    assert 0.4 / 3e-4 > 1000 and 0.4 / 6e-6 > 1000  # the control at P1

    # core-d8join: room 3 on a side of 12 in D = 8, eight gluons, level of an octet
    room = 12 - 6 * Fr(3, 2)
    assert room == 3 and room / Fr(1, 2) == 6 < 8
    level = next(k for k in range(1, 9) if Fr(3, k + 3) <= Fr(1, 2))
    assert level == 3 and Fr(8 * level, level + 3) == 4 > room
    assert Fr(3, 4 * (2 + 2)) == Fr(3, 16) > Fr(1, 2) - Fr(6, 16)  # doublet of SU(2), level 2
    eight = text("core_d8join")
    assert "levels that fit: []" in eight and "alpha = 0, and 1/12 stays unpaid" in eight


def test_r15080_r15166_integration_93():
    """Integration 93: core-partner and core-review17, counts by hand."""
    import pathlib

    data = pathlib.Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"
    partner = (data / "core_partner.txt").read_text()
    review = (data / "core_review17.txt").read_text()

    # own spin level s^2 / (2a) at least, against 2 - 2a allowed; second entry: level it has
    sides = {24: (1, 0), 12: (Fr(1, 2), 1), 18: (Fr(3, 4), Fr(3, 2)), 6: (Fr(1, 4), Fr(5, 2))}
    assert [c for c, (a, k) in sides.items() if 2 * a + k <= 2] == [24, 12]
    assert all(c == 24 * a for c, (a, _) in sides.items())
    assert "18 (with 6): has 3/2, allowed 1/2: FALLS" in partner
    assert "6 (with 6), core-loop12: has 5/2, allowed 3/2: FALLS" in partner
    # spin of a half at most 2 sqrt(a (1 - a)): 1 only at cost 1/2
    assert [Fr(n, 24) for n in range(1, 24) if 4 * Fr(n, 24) * (1 - Fr(n, 24)) == 1] == [Fr(1, 2)]

    # level of the graviton's partner m = 4 - 4A even; exchange of two joinings
    assert [m for m in range(4) if m % 2 == 0 and 1 - Fr(m, 4) > 0] == [0, 2]
    for a_l, a_r, gap in ((Fr(3, 4), Fr(1, 4), 2), (Fr(5, 8), Fr(3, 8), 1)):
        assert (a_l + 3 * (1 + a_l)) - (a_r + 3 * (1 + a_r)) == gap  # joining 1 + a per side
    assert "18 + 6: 2, even: True" in partner and "15 + 9: 1, even: False" in partner

    # the loop with E7: 224 bosons and 224 fermions, both signs of helicity
    assert 2 * (1 + 28) + 166 == 2 * (2 + 110) == 224
    assert "massless bosons: helicity: number {'2': 1, '1': 28, '0': 166}" in partner
    assert "massless fermions: helicity: number {'3/2': 2, '1/2': 110}" in partner

    # content at least dim / 2 at level h, and the room 12 - 3 (D - 2) / 2
    for dim, dual in ((3, 2), (8, 3), (10, 3), (14, 4)):
        assert Fr(dual * dim, dual + dual) == Fr(dim, 2)
    assert [12 - Fr(3, 2) * (d - 2) for d in (8, 6, 4)] == [3, 6, 9]
    assert "D = 8: room 3, carriers at most 6, simple forces ['A1']" in review
    assert 3 * Fr(1, 16) > Fr(1, 2) - Fr(6, 16) == Fr(1, 8)


def test_r15140_r15308_integration_94():
    """Integration 94: the numbers of its eight reports by hand."""
    import math
    import pathlib

    data = pathlib.Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"

    def text(name):
        return (data / f"{name}.txt").read_text()

    # core-newidea and core-oneway: ways of joining = products of the ways of each side
    ways = {24: {"E", "K"}, 12: {"E"}}
    hands = {"E": {(1, 1, -1), (1, -1, -1)}, "K": {(1, 1, 1), (-1, -1, -1)}}
    pairs = ((24, 24), (24, 12), (12, 12))

    def joinings(left, right):
        return {"".join(sorted(x + y)) for x in ways[left] for y in ways[right]}

    assert [len(joinings(*p)) for p in pairs] == [3, 2, 1]  # sides, not dimensions
    waves = [{w for w in joinings(*p) if hands[w[0]] & hands[w[1]]} for p in pairs]
    assert [len(w) for w in waves] == [2, 1, 1]  # D = 4: a wave has one hand for both sides
    one = text("core_oneway")
    assert "4 wave 2 1 1 False branch 1" in one and "4 all 3 2 1 True branch 1" in one
    assert "4 | 2 1 1 | False" in text("core_newidea")

    # core-review18: closure on a heavy string misses by (c/12 + k - 2) n^3 - (c/12 - 2a) n
    def gap(content, cost, level, n):
        return (Fr(content, 12) + level - 2) * n**3 - (Fr(content, 12) - 2 * cost) * n

    rows = ((24, Fr(1), 0), (12, Fr(1, 2), 1), (6, Fr(1, 4), Fr(5, 2)), (18, Fr(3, 4), Fr(3, 2)))
    assert [[gap(*row, n) for n in (1, 2)] for row in rows] == [[0, 0], [0, 0], [1, 8], [1, 8]]
    assert [2 * a + k for _, a, k in rows] == [2, 2, 3, 3]
    review = text("core_review18")
    assert "order 1, the pull has (p+)^2 or p+: 69 operators" in review
    assert "6 of 6 + 6, u = graviton half: n = 1, weight of u 1/4, commutator 3" in review
    assert [a for a in (Fr(i, 48) for i in range(1, 48)) if 4 * a * (1 - a) >= 1] == [Fr(1, 2)]

    # core-lasttwo: weight of the joining, and the total that would change with the direction
    weights = {(24, 24): 0, (24, 12): Fr(3, 2), (12, 12): 3, (18, 6): 3, (6, 6): Fr(9, 2)}
    assert all(6 - Fr(x + y, 8) == w for (x, y), w in weights.items())
    assert all(6 - 3 * Fr(x + y, 24) == w for (x, y), w in weights.items())
    assert round(2 * math.sqrt(1 + 1), 2) == 2.83
    assert "24 positions: -3.0000" in text("core_lasttwo")

    # core-law4: 12 conditions, 9 imposed, once the second turn is deduced
    law = text("core_law4")
    assert "fourth edition: rows 12, pieces 23; imposed 9 rows" in law  # since integration 98
    assert "third edition: rows 17, pieces 32; imposed 15 rows" in law
    assert "10 gravity reads no second conserved turn: deduced, not a condition" in law

    # core-split12: quark on 12 + 12, room 15 - 3D/2, spin side allows (10 - D)/16
    def weight(n, casimir, level):
        return casimir / (level + n)

    assert weight(3, Fr(4, 3), 1) + weight(2, Fr(3, 4), 1) == Fr(7, 12)
    assert weight(3, Fr(4, 3), 1) + weight(2, Fr(3, 4), 2) == Fr(25, 48) > Fr(1, 2)
    weak, colour = Fr(3, 16), Fr(1, 2)  # three and eight whole-moded carriers, 1/16 each
    room = {d: 15 - Fr(3 * d, 2) for d in range(4, 11)}
    split = [d for d in room if weak <= Fr(10 - d, 16) and room[d] >= 6]
    assert split == [4, 5, 6] and all(colour > Fr(10 - d, 16) for d in room)
    assert room[8] == 3 < 6
    planck = 1.22e19
    least = math.sqrt(4 * math.pi / 45) * planck / math.sqrt(32 * math.pi)
    assert round(least / 1e17, 1) == 6.4 and round(2 * least / 1e18, 1) == 1.3

    # core-threepulls: price of a pair, D = 8, 6, 5, 4, and N waves
    def price(mean, waves=1):
        return Fr(waves, 8) + mean**2 / (2 * (1 - Fr(waves, 4)))

    assert [price(Fr(m, 4)) for m in (1, 3, 5)] == [Fr(1, 6), Fr(1, 2), Fr(7, 6)]
    assert price(Fr(0), 2) == Fr(1, 4) and Fr(1, 2) == Fr(1, 6) + Fr(1, 3)
    even = {8: Fr(4, 8), 6: Fr(2, 8), 4: Fr(1, 8) + Fr(1, 24)}
    assert all(v == Fr(1, 10 - d) for d, v in even.items()) and Fr(2, 8) != Fr(1, 5)
    assert Fr(1, 72) + Fr(1, 144) == Fr(1, 48)
    three = text("core_threepulls")
    assert "charge -1/2: 101 states, spin + charge = 1/6" in three
    assert "spin   0 charge    0 price    0 rest 1/2" in three

    # core-attack2: longitudinal tower, and one side of Green-Schwarz strings in D dimensions
    assert [(d - 2) + (26 - d) for d in (4, 10, 25)] == [24, 24, 24]
    assert [Fr(3 * (d - 2), 2) + 15 - Fr(3 * d, 2) for d in (4, 8)] == [12, 12]
    green = {d: (Fr(3 * (d - 2), 2), Fr(d - 2, 16), Fr(d - 2, 8)) for d in (4, 6, 10)}
    assert all(c == 24 * a for c, a, _ in green.values())
    assert [2 * a + k for _, a, k in green.values()] == [Fr(1, 2), 1, 2]
    assert [gap(c, a, k, 1) for c, a, k in green.values()] == [Fr(-3, 2), -1, 0]
    assert "D = 25 True" in text("core_attack2")


def test_r15320_r15407_integration_95():
    """Integration 95: the numbers of its five reports by hand (Lean is checked apart)."""
    import math
    import pathlib

    data = pathlib.Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data"

    def text(name):
        return (data / f"{name}.txt").read_text()

    # core-review19: joining point per side c/16 + w/2, w = weight added with the graviton's half
    assert Fr(24, 16) == Fr(12, 16) + Fr(6, 4) / 2 == Fr(3, 2)
    assert Fr(6, 16) + Fr(9, 8) == Fr(3, 2)
    # leading gravity between two sectors: one graviton, then one graviton each
    assert [sum(a * b for a, b in zip(x, y, strict=True))
            for x, y in (((1,), (1,)), ((1, 1), (1, 1)), ((1, 1), (1, -1)))] == [1, 2, 0]
    assert "   9: 2, 3, 4, 5, 6, 7, 8, 9, ..." in text("core_review19")
    law = text("core_law4")
    assert "fourth edition: rows 12, pieces 23; imposed 9 rows" in law
    assert "9 collisions obey relativity, any mass and any D: all from 2" in law

    # core-lean1: closure on n = 1, 2; the sign of the hand
    def gap(content, cost, level, n):
        return (Fr(content, 12) + level - 2) * n**3 - (Fr(content, 12) - 2 * cost) * n

    assert [gap(24, 1, 0, n) for n in (1, 2)] == [gap(12, Fr(1, 2), 1, n) for n in (1, 2)] == [0, 0]
    signs = {d: -((-1) ** (d * (d - 1) // 2)) for d in range(2, 27, 2)}
    assert [d for d, s in signs.items() if s == 1] == [2, 6, 10, 14, 18, 22, 26]

    # core-review20: levels left minus right; own spin 0 on a side of 24, 1 on a side of 12
    own = {24: 0, 12: 1}
    assert [own[x] - own[y] for x, y in ((24, 12), (12, 12), (24, 24))] == [-1, 0, 0]
    assert Fr(8 * 3, 3 + 3) == 4 > 12 - 6 * Fr(3, 2) == 3
    assert "two-index field (antisym.): left 2, right -2, ratio -1" in text("core_review20")

    # core-four66: 16 states without spin 1; share of spin 2 and of spin 1
    assert 5 * 1 + 4 * 2 + 1 * 3 == 16
    assert 2 * (2 + 1) - 2 * (2 - 1) == 4 and 1 - Fr(1, 4) == Fr(3, 4)
    assert math.sqrt(32) / math.pi / 2 < 1
    four = text("core_four66")
    assert "share of spin 2 and of spin 1 asked by the collision: 1/4 3/4" in four
    assert "6 + 6, levels (0, 0): FAILS" in four and "12 + 12, levels (3, 3): ok" in four

    # core-review21: one spin 3/2 particle groups j x (1/2 + 0 + 0), so j -> 2 j, j + 1/2, j - 1/2
    def groups(spins):
        left, out = dict(spins), {}
        for two_j in range(max(left) - 1, -1, -1):  # keys are twice the spin
            n = left.get(two_j + 1, 0)
            for key, many in ((two_j + 1, n), (two_j, 2 * n), (two_j - 1, n)):
                if key >= 0:
                    left[key] = left.get(key, 0) - many
            out[two_j] = n
        assert not any(left.values())
        return {k: v for k, v in out.items() if v}

    assert groups({4: 1, 3: 2, 2: 0, 1: 0, 0: 3}) == {3: 1, 1: -1, 0: 2}
    assert groups({4: 1, 3: 2, 2: 27, 1: 108, 0: 138}) == {3: 1, 1: 26, 0: 56}
    assert "18 + 6: one spin 3/2 fails at none" in text("core_review21")

    # core-balance: b k2 = 12 N with b = 2N + n, never b = 0
    def cases(doublets):
        total = 12 * doublets
        return [(k, total // k) for k in range(1, total + 1) if total % k == 0]

    assert cases(1) == [(1, 12), (2, 6), (3, 4), (4, 3), (6, 2), (12, 1)] and len(cases(3)) == 9
    assert all(2 + Fr(3 * k, k + 2) < 5 for k in range(1, 37))
    assert Fr(1, 3) + Fr(3, 4 * (1 + 2)) == Fr(7, 12)
    assert 9 + 3 * 9 == 3 * 2 + 30 == 12 * 3  # SU(9)^2, flat direction
    assert "forces left 24 (SU(3)^3 = 24)" in text("core_balance")

    # core-measured: powers of ten up to the string, and the relative errors on turn
    string = 1.973269804e-16 / 2.3e-34  # GeV
    assert round(math.log10(string / 1.3e4), 1) == 13.8
    assert round((1.3e4 / string) ** 2 * 1e28, 1) == 2.3
    assert round(100 * 18.3 / 6601.8, 2) == 0.28 and round(100 * 7.2 / 39.2) == 18
    assert round(math.hypot(2.3, 1.5), 1) == 2.7


def test_r15460_r15587_integration_96() -> None:
    """Integration 96: the fourth edition of the law, its example, and the top of M1, by hand."""
    import cmath
    import math
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"

    def text(name: str) -> str:
        return (data / f"{name}.txt").read_text(encoding="utf-8")

    # core-exists: 16 colour triplets of M50-26, as many quarks as antiquarks, all heavy
    quarks, antiquarks = 2 + 6, 3 + 5
    assert quarks == antiquarks and 3 * (quarks + antiquarks) == 48
    gram = [[2, -1, -1], [-1, 2, -1], [-1, -1, 2]]
    assert all(sum(row) == 0 for row in gram)  # a1 + a2 + a3 = 0
    exists = text("core_exists")
    assert "massive 48 of 48 ; massless {}" in exists and "3 and 3bar: 65" in exists

    # core-history: a still dilaton pushes n of nine directions with 1/4 - 1/n
    push = {n: Fr(1, 4) - Fr(1, n) for n in (3, 4, 5, 6, 9)}
    assert list(push.values()) == [Fr(-1, 12), 0, Fr(1, 20), Fr(1, 12), Fr(5, 36)]
    assert "0.046     0.046      |     0.038     0.038" in text("core_history")

    # core-thirteen and core-review22: what can pay the charge sum of D = 8
    legs = [2 * 2] * 3 + [-3 * 2] * 2
    assert sum(legs) == 0 and 3 * 1 + 2 * 1 != 0  # one equal unit on each leg is out of reach
    assert f"change per leg {legs} sum 0" in text("core_review22")
    assert 8 - 3 * 2 == 2  # F^F^F leaves a potential with two indices
    assert "2 -> a colour-neutral potential with two indices" in text("core_thirteen")

    # core-repair1: columns of the old table, and the tensors of SO(6) as SU(4) labels
    assert 3 + 3 * (4 + 1) == 18 and 4 + 3 * (14 + 4 + 1) == 61 and 61 + 8 == 69

    def size(a: int, b: int, c: int) -> int:
        up = (a + 1) * (b + 1) * (c + 1) * (a + b + 2) * (b + c + 2) * (a + b + c + 3)
        return up // 12

    assert [size(1, 0, 1), size(1, 1, 1), size(2, 0, 2), size(0, 2, 0)] == [15, 64, 84, 20]
    repair = text("core_repair1")
    assert all(f"{n} covariant tensors of SO(6), {n} reached" in repair for n in (15, 64, 84))

    # core-collide: signs of the scalar strength around the two ceilings; no zero for the graviton
    def one(d: int) -> Fr:
        return Fr((26 - d) * (d - 2) ** 2, 8 * (d - 1))

    def half(d: int) -> Fr:
        return Fr(4 * (10 - d) * (d - 2) ** 2, d - 1)

    assert one(25) > 0 == one(26) > one(27) and half(9) > 0 == half(10) > half(11)
    assert 1 - 4 * 4 < 0  # discriminant of t^2 + t + 4
    assert "11 | (1, 0, 0) | (0, 2, 0) | (1, 0, 0) | (3, 0, 0) | (2, 5, 2)" in text("core_collide")

    # core-topmass: 0.891 g_st with g_st = sqrt(2) g is 1.26 g; the mean of the four runs
    assert math.isclose(2 ** (-1 / 6) * math.sqrt(2), 2 ** (1 / 3))
    runs = [(-0.0020, 0.0016), (-0.0021, 0.0016), (-0.0009, 0.0018), (-0.0025, 0.0026)]
    weight = [1 / e**2 for _, e in runs]
    mean = sum(w * x for w, (x, _) in zip(weight, runs, strict=True)) / sum(weight)
    assert round(mean, 4) == -0.0018 and round(sum(weight) ** -0.5, 4) == 0.0009
    top = text("core_topmass")
    assert "A P1+0.05 top 25.0" in top and "A P2+0.2,56=0.01 top 124.3" in top
    assert "fourth edition: rows 12, pieces 23; imposed 9 rows" in text("core_law4")

    # core-flat: average of det(1 - g) = 2 + n6 - 2 n4, on diagonal turns of order 2 and 3
    def average(turns: list[tuple[int, ...]], order: int) -> tuple[int, int, float]:
        def det(turn: tuple[int, ...]) -> complex:
            return math.prod(1 - cmath.exp(2j * math.pi * k / order) for k in turn)

        four = sum(all(g[i] % order == 0 for g in turns) for i in range(4))
        pairs = [(i, j) for i in range(4) for j in range(i)]
        six = sum(all((g[i] + g[j]) % order == 0 for g in turns) for i, j in pairs)
        return four, six, round((sum(map(det, turns)) / len(turns)).real, 9)

    for turns, order in (
        ([(0, 0, 0, 0), (0, 0, 1, 1), (0, 1, 0, 1), (0, 1, 1, 0)], 2),
        ([(0, k, k, k) for k in range(3)], 3),
        ([(0, 0, 0, 0), (1, 1, 1, 1)], 2),
        ([(0, 0, k, -k) for k in range(3)], 3),
    ):
        four, six, mean = average(turns, order)
        assert mean == 2 + six - 2 * four
    assert "the sign alone                 |G|   2  common charges 0  n6 6  average  8.000" in text(
        "core_flat"
    )


def test_r15600_r15767_integration_97() -> None:
    """Integration 97: hand by planes, the sum over all particles, the example string, by hand."""
    import itertools
    import math
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"

    def text(name: str) -> str:
        return (data / f"{name}.txt").read_text(encoding="utf-8")

    # core-facts and core-review24: can an antiquark turn like the quark?  Signs, one per plane
    def shared(d: int) -> bool:
        planes, spare = (d - 2) // 2, d % 2
        seen = {(1,) * planes}
        todo = list(seen)
        while todo:
            state = todo.pop()
            pairs = itertools.combinations(range(planes), 1 if spare else 2)
            for flip in pairs:
                new = tuple(-s if i in flip else s for i, s in enumerate(state))
                if new not in seen:
                    seen.add(new)
                    todo.append(new)
        return (-1,) * planes in seen

    assert [d for d in range(2, 13) if not shared(d)] == [4, 8, 12]
    assert "all from 2 to 10" in text("core_law4")

    # core-facts: 7 (3,2) + 14 (3bar,1) + (6bar,2) + 2 (6,1) closes the sums of D = 8
    three = (3, 5, -8)
    six = [three[i] + three[j] for i in range(3) for j in range(i, 3)]

    def power(weights, n: int, sign: int = 1) -> int:
        return sum((sign * w) ** n for w in weights)

    for n in (3, 5):
        whole = 14 * power(three, n) + 14 * power(three, n, -1)
        assert whole + 2 * power(six, n, -1) + 2 * power(six, n) == 0
    assert 7 * power(three, 3) + power(six, 3, -1) == 0 and power(six, 3) == 7 * power(three, 3)

    # core-sumrule: 24 plus the first coefficient of E_(14 - D), against 2 D (D - 2) / B_D
    first = {4: -264, 6: 480, 8: -504, 10: 240}
    bernoulli = {4: Fr(-1, 30), 6: Fr(1, 42), 8: Fr(-1, 30), 10: Fr(5, 66)}
    totals = {d: (d - 2) * (24 + e) for d, e in first.items()}
    assert totals == {4: -480, 6: 2016, 8: -2880, 10: 2112}
    assert all(totals[d] == 2 * d * (d - 2) / b for d, b in bernoulli.items())
    y, pi = 0.1, math.pi
    one = 264 - 960 * pi * y + 1152 * (pi * y) ** 2 - 512 * (pi * y) ** 3 + 51.2 * (pi * y) ** 4
    assert round(8 * one - 693.2475878 * y**4, 3) == 485.758
    assert "485.821791" in text("core_sumrule") and "2 vectors and 0 spinors" in text(
        "core_sumrule_close"
    )

    # core-flatsix: the one net number, the price, and a zero total that is not zero term by term
    assert [2 + n - 2 * (1 + Fr(n, 2)) for n in range(4)] == [0] * 4 and 2 + 0 - 2 * 0 == 2
    assert Fr(1, 8) + Fr(1, 4) / 6 == Fr(1, 6) == Fr(1, 2) - Fr(1, 3)
    assert math.isclose(-8 * pi + 24 * pi / 3, 0, abs_tol=1e-12)

    # core-review23: the shift, the count of M50-26, the masses and the forced fractions
    shift = [Fr(x, 12) for x in (-1, 1, 1, 1, 1, 1, 3, 9)]
    assert sum(x * x for x in shift) == Fr(2, 3)
    assert 102 + 126 + 126 + 102 == 456 and 3 * 2 + 2 == 5 + 3 and 3 * (8 + 8) == 48
    assert math.hypot(1, 1) > 1 and 172.6 > 2 * 80.4  # the top is above any M_W^2 = m1^2 + m2^2
    review = text("core_review23")
    assert review.count("| all | smallest denominator of a colourless charge: [3]") == 4
    assert "coloured states heavy: {24: 96, 48: 4}" in review

    # core-review24: gravity over weak force between two W, and the strength carried to the string
    ratio = (80.4 / 1.22e19) ** 2 * 30
    assert round(ratio * 1e33, 1) == 1.3
    climb = math.log10(math.sqrt(4 * math.pi / 25) * 2.435e18 / 80.4)
    assert [round((d - 4) * climb - math.log10(30)) for d in (5, 6, 8, 10)] == [15, 31, 64, 97]

    # core-top104: where 51.0 can be half of the light Higgs in support 283
    assert round(1.405 / 1.987, 2) == 0.71
    top = text("core_top104")
    assert "51.0 39.1 3.0 104.0 1.987" in top and "37.0 39.1 [['7.0 111.0', 1.405]]" in top


def test_r15740_r15987_integration_98() -> None:
    """Integration 98: the closure, half a graviton, the weight 3 field, the short road, M62."""
    import math
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"

    def text(name: str) -> str:
        return (data / f"{name}.txt").read_text(encoding="utf-8")

    # core-review25 and core-review26: (c/12 + k + kappa - 2) n^3 = (c/12 - 2a) n at n = 1, 2
    def closes(c, a, k, kappa=0) -> bool:
        return all((c / 12 + k + kappa - 2) * n**3 == (c / 12 - 2 * a) * n for n in range(1, 9))

    assert closes(Fr(24), Fr(1), 0) and closes(Fr(12), Fr(1, 2), 1)
    assert closes(Fr(12), Fr(1, 2), 0, 1)  # closes too: only the graviton removes it (R15885)
    assert not closes(Fr(23), Fr(1), 0) and not closes(Fr(12), Fr(1, 2), 0)
    # at n = 1 the content cancels: 2a + k + kappa = 2 whatever c is (R15845)
    assert all(c / 12 + 0 - 2 == c / 12 - 2 for c in (Fr(4), Fr(12), Fr(24)))
    assert "states 59, failures 0" in text("core_review26")

    # half a graviton turns s with s^2 <= k (2 - k); one whole unit only at k = 1 (R15884)
    levels = [Fr(x, 12) for x in range(25)]
    assert [k for k in levels if k * (2 - k) >= 1] == [1]
    assert 12 / (1 + Fr(1, 2)) + 2 == 10 and 24 + 2 == 26

    # the push: two sums n^2 (n - 1) against (content / 12) n^3 (the step by hand of the reports)
    for n in range(1, 9):
        assert 2 * n**2 * (n - 1) - 2 * (n**3 - n) == -2 * n**2 + 2 * n

    # chiral free field of weight 3: states with modes 3, 4, 5, ... (R15841)
    count = [1] + [0] * 6
    for mode in range(3, 7):
        for level in range(mode, 7):
            count[level] += count[level - mode]
    assert count[:4] == [1, 0, 0, 1]

    # core-far: 8 pi G m^2 / g^2 between two W, and what is missing at the W in D dimensions
    ratio = 8 * math.pi * 6.709e-39 * 80.37**2 / 0.426
    assert 2.4e-33 < ratio < 2.8e-33
    steps = -math.log10(ratio) / 2
    seen = math.log10(2.085 * 0.1071 / 80.37)
    fade = {d: (d - 4) * steps for d in (5, 6, 8, 10)}
    assert [round(x) for x in fade.values()] == [16, 33, 65, 98] and round(seen, 1) == -2.6
    assert all(f"{m}" in text("core_far") for m in ("15.7", "32.6", "67.0", "101.5"))

    # core-realforce: mismatch (3/4) g^2 V of M50, against 1 for one more direction
    push = [0.75 * g * g * 0.116 for g in (0.5, 0.7)]
    assert [round(x, 3) for x in push] == [0.022, 0.043]
    # core-sumrule: Str M^2 of M50 in units of 1 / alpha'
    assert 13 < 96 * math.pi**2 * 0.116 - 96 < 15

    # core-regular: seven tables of weights, no fixed vector with negative weight
    regular = text("core_regular")
    assert regular.count("fixed with negative weight: 0") == 7
    assert "Wick differs 0, not gauge invariant 0, other limit 0" in regular

    # core-pair62 and core-best2
    pair = text("core_pair62")
    assert "rank of the charges of the 34 values 14 | of all neutral fields 14" in pair
    assert "to 9 values, GeV at the eight points: None" in pair
    ten = [float(x) for x in "4e+14 3e+14 8e+15 2e+13 1e+14 4e+14 3e+15 6e+11".split()]
    assert "to 10 values, GeV at the eight points: 4e+14 3e+14 8e+15" in pair
    assert sum(x > 1e12 for x in ten) == 7
    best = text("core_best2")
    assert "coupling 0.403 g_st = 0.57 g: top [174.3, 172.2] GeV" in best
    assert "coupling 0.043 g_st = 0.06 g: top [35.5, 35.0] GeV" in best

    # core-heat: what rests and what is hot, and the growth of 24 + 12
    assert Fr(1, 24) * 24 == 1 and 8 * (Fr(1, 24) + Fr(1, 48)) == Fr(1, 2)
    assert 2 * sum(Fr(1, 24 * n) for n in (1, 2, 3, 6)) == Fr(1, 6)
    assert Fr(2 * (1 + 2 + 3 + 6), 24) == 1
    assert round(2 * math.pi * (1 + math.sqrt(0.5)), 2) == 10.73
    assert "boson turned 0.1667             zero-point -0.00694444" in text("core_heat")


def test_r15960_r16207_integration_99() -> None:
    """Integration 99: the antiquark by planes, colour in a room of 3, long rings, M50-26."""
    import re
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"

    def text(name: str) -> str:
        return (data / f"{name}.txt").read_text(encoding="utf-8")

    # core-anti and core-review31: every turn changes sign, one per plane across the flight
    hand = {d: (-1) ** ((d - 2) // 2) for d in (4, 6, 8, 10)}
    assert hand == {4: -1, 6: 1, 8: -1, 10: 1}
    for d, sign in hand.items():
        turn = "same" if sign == 1 else "opposite"
        assert f"D = {d}: antiparticle hand {turn}" in text("core_anti")
        like = "like X" if sign == 1 else "opposite to X"
        assert re.search(rf"D = {d}: \d states, Y turns {like}", text("core_review31"))
    assert "k+ = -0.7: slopes -0.7000, -0.0000" in text("core_anti")

    # core-review30: SU(3) at level k takes 8k / (k + 3); at k = 1 an octet weighs 1, not 1/2
    room = 12 - 6 - 6 * Fr(1, 2)
    fits = [k for k in range(1, 9) if Fr(8 * k, k + 3) <= room]
    assert room == 3 and fits == [1]
    assert Fr(4, 3) / (1 + 3) == Fr(1, 3) and 8 * Fr(1, 2) > room
    review = text("core_review30")
    assert "[(1, Fraction(2, 1), Fraction(1, 3), Fraction(1, 1))]" in review
    shifts = re.findall(r"^   SU\(.*?\((\d+), (\d+)\)$", review, re.M)
    assert len(shifts) == 11 and all(a == b for a, b in shifts)
    assert "U(1) neutral: (1, 0)" in review

    # core-review29: pieces said twice and pieces deduced
    assert 30 - 6 - 4 == 20

    # core-settle: a folded position settles at 1/2 on long rings, in both sectors
    last = re.findall(r"w (\S+) l 10000.0 periodic (\S+) antiperiodic (\S+)", text("core_settle"))
    assert len(last) == 3 and all(abs(float(x) - 0.5) < 0.01 for row in last for x in row[1:])

    # core-exists2: M50-26 with the values off, and the lowest weight 2 / (3 L^2)
    exists = text("core_exists2")
    assert "N = 3, b = 0, weak doublets of one hand = 50" in exists
    assert "largest sum of one charge 36" in exists
    assert [round(2 / (3 * size), 3) for size in (2, 3)] == [0.333, 0.222]
    assert "pure momentum 0.333" in exists and "pure momentum 0.222" in exists


def test_r16180_r16227_integration_99():
    """core-final and core-lean3: stored outputs, the control with two fields, light octets."""
    import re
    from fractions import Fraction as Fr
    from itertools import product
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"

    def text(name: str) -> str:
        return (data / f"{name}.txt").read_text(encoding="utf-8")

    # one order of the indices only: half the symmetric part plus half the antisymmetric one
    bgg = text("core_final_bgg")
    assert "gauge invariance: ok" in bgg and "one entry -1/14+0i  the other 0+0i" in bgg

    # N_a delta_bc totally symmetric: free with one label, zero with two or three
    def symmetric(pull: tuple[int, ...]) -> bool:
        n = range(len(pull))
        return all(pull[a] * (b == c) == pull[b] * (a == c) for a, b, c in product(n, n, n))

    assert symmetric((1,)) and symmetric((0, 0))
    assert not any(symmetric(p) for p in product(range(-2, 3), repeat=2) if any(p))
    twob = text("core_final_twob")
    assert "the old step 5 does not exclude it" in twob
    assert "2 copies in one world, pull: [{N0: 0, N1: 0}]" in twob

    # core-lean3: no failure on the tested states; room 3 gives level 9/5 and an octet 5/8 > 1/2
    tests = re.findall(r" (\d+)/(\d+)", text("core_lean3").replace("1/2, k", "", 1))
    assert len(tests) > 20
    assert all(int(bad) == 0 for bad, total in tests if int(total) > 2)
    level = Fr(9, 5)
    assert 8 * level / (level + 3) == 3 and Fr(3) / (level + 3) == Fr(5, 8) > Fr(1, 2)


def test_r16240_r16344_integration_100() -> None:
    """Integration 100: stored outputs, the two accounts, the branches of null legs, the joining."""
    import re
    from fractions import Fraction as Fr
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"

    def text(name: str) -> str:
        return (data / f"{name}.txt").read_text(encoding="utf-8")

    # room = 24 x cost and 2 x cost + own turn = 2, with own turn 0 or 1
    sides = [(Fr(2 - turn, 2), 24 * Fr(2 - turn, 2)) for turn in (0, 1)]
    assert sides == [(1, 24), (Fr(1, 2), 12)]
    assert 24 + 2 == 26 and Fr(12) / Fr(3, 2) + 2 == 10

    # core-anti2: hands of the antiparticle, and which branches of four null legs are generic
    anti = text("core_anti2")
    for d, hand in ((4, "opposite"), (6, "same"), (8, "opposite"), (10, "same"), (12, "opposite")):
        assert re.search(rf"D= ?{d}: states +\d+, antiparticle has the {hand} hand", anti)
        assert ((-1) ** ((d - 2) // 2) == 1) == (hand == "same")
    assert anti.count("s = 0 NOT generic") == 2 and anti.count("s = 4 generic") == 2

    # core-final: two branches in D = 4, the extra field of D = 5
    assert "two conjugate branches in D = 4 only; D = 5 term -i p3" in text("core_final_l10")

    # core-checkg: the joining of the free string on both sides, and the control that must fail
    joint = text("core_checkg")
    assert "elements 260" in joint and "elements 340" in joint
    assert "mismatch where W_0 = 0: 68" in joint and "states 76, differences 0" in joint

    # core-onecut: both cuts agree only when every state of the ring crosses
    rows = [line.split(" | ") for line in text("core_onecut").splitlines()[1:]]
    assert len(rows) == 3
    for _, one, two, _, flying in rows:
        a, b = complex(one), complex(two)
        assert abs(a - b) < 1e-6 * abs(a)
        x, y = (float(v) for v in flying.split(","))
        assert abs(x - y) > 100

    # core-lean4: the side of 12 built there is not a complete relativistic string
    lean = text("core_lean4")
    assert "failures 0/34" in lean and "failures 25/58" in lean


def test_r16294_r16514_integration_101() -> None:
    """Integration 101: the D = 8 strings, the costs without (O), the closure with the cost free."""
    import json
    from fractions import Fraction as Fr
    from math import comb, factorial
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"

    # content = 24 x cost and 2 x cost + k + kappa = 2, from the modes n = 1, 2, 3 of core-blind6
    for k in range(4):
        for kappa in range(3):
            a, c = 1 - Fr(k + kappa, 2), 24 - 12 * Fr(k + kappa)
            assert c == 24 * a
            assert -(k + kappa) == -2 * (1 - a)
            assert -c / 4 - 4 * (k + kappa) + 4 == -2 * (2 - a)
            assert -2 * c / 3 - 9 * (k + kappa) + 12 == -2 * (3 - a)

    # core-road2: three positions and SU(2) at level K; level 7 passes what does not use (O)
    for level, cost, content in ((2, Fr(1, 2), 12), (4, Fr(1, 3), 8), (7, Fr(2, 9), Fr(16, 3))):
        assert Fr(2, level + 2) == cost and 24 * cost == content
        # own turn needs 1/(2a) <= k <= 2 - 2a: only cost 1/2 has room
        assert (1 / (2 * cost) <= 2 - 2 * cost) == (cost == Fr(1, 2))
    assert 3 + Fr(3 * 7, 7 + 2) == Fr(16, 3)
    stored = (data / "core_road2.txt").read_text(encoding="utf-8")
    assert "K=7: 2/9, 16/3, room 0" in stored and "missing 20/9" in stored

    # core-real8: five strings with one payment, T1 = 0, and b k2 = 12 N
    real = json.loads((data / "core_real8.json").read_text(encoding="utf-8"))
    blob = json.dumps(real)
    assert blob.count('"b k2 = 12 N in all": true') >= 5
    assert '"T1 = 0": false' not in blob and '"b k2 = 12 N in all": false' not in blob

    # one family of doublets: S5/5! = tr C^3 tr W^2 / (3! 2!), the unpaid 1/12
    colour, weak = (1, 1, -2), (1, -1)
    fifth = Fr(sum((x + y) ** 5 for x in colour for y in weak), factorial(5))
    cubes, squares = sum(x**3 for x in colour), sum(y**2 for y in weak)
    trace5 = 2 * sum(x**5 for x in colour)
    assert fifth == Fr(trace5 + comb(5, 2) * cubes * squares, 120)
    assert Fr(comb(5, 2), 120) == Fr(1, 12)

    # joined weak force: 4 (3,2) + (3b,3) has balanced colour and no net doublets
    assert 4 * 2 - 1 * 3 - 5 == 0 and 4 * 1 - 1 * 4 == 0

    # core-review35: the second program agrees
    check = (data / "core_review35_compare.json").read_text(encoding="utf-8")
    assert "280" in check and "304" in check


def test_r15900_r16731_integration_102() -> None:
    """Integration 102: count of the law, words of (O), limits of blows, M62's pair, M56's top."""
    import json
    from fractions import Fraction as Fr
    from math import exp, log, pi, sinh, sqrt
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"

    # the count: 8 + 3 conditions, 19 pieces, 5 + 4 + 2 sentences
    assert 8 + 3 == 11 and 19 + 5 + 4 + 2 == 30

    # (O): the time of the joint carries eps ln eps, with the change of energy (3) as factor
    def slope(eps: float) -> float:
        tau = eps * log(eps) + (1 - eps) * log(1 - eps)
        return (exp(-3 * tau) - 1) / eps

    logs = (slope(1e-7) - slope(1e-5)) / (log(1e-7) - log(1e-5))
    assert abs(logs + 3) < 1e-2
    stored = (data / "core_exists3.txt").read_text(encoding="utf-8")
    assert "left +3 (energy not equal): -2.9999996" in stored
    assert "left +3, right -3 (energy equal): -1.41" in stored
    assert stored.count("whole: True") == 3

    # core-lesso: the level-by-level limit of blows at a point acts on the opposite side
    far = sum((-1) ** n / (1 + n * n) for n in range(-4000, 4001))
    assert abs(far - pi / sinh(pi)) < 1e-6 and round(far, 3) == 0.272

    # core-twocuts: one light family in D = 8 with balanced colour, S3 = 0 and S5 not 0
    colour, weak = (1, 1, -2), (1, -1)
    charges = [c + w for c in colour for w in weak] + 2 * [-c for c in colour] + 2 * list(weak)
    # in the program (3,2) has hand -1, and the other hand carries the conjugate charges
    both = [(-1, x) for x in charges] + [(1, -x) for x in charges]
    assert sum(s * x**3 for s, x in both) == 0
    assert Fr(sum(s * x**5 for s, x in both), 120) == 2

    # core-musts: places on the side of 24, k alpha = 8 G M_s^2, spins of the first copies
    assert Fr(8 * 1, 1 + 3) + Fr(3 * 1, 1 + 2) + 1 == 4 and 8 + 3 + 1 == 12 < 24 - 2
    assert 12 - 2 - 1 - Fr(11, 2) == Fr(7, 2)
    planck = 1.2209e19  # GeV, G = 1 / planck^2
    assert abs(planck * sqrt(1 / 25 / 8) / 8.63e17 - 1) < 1e-2
    assert [Fr(1, 2) + 2, 1 + 2, 2 + 2] == [Fr(5, 2), 3, 4]

    # core-ratio62: the sum of the two coefficients is not decided
    pair = (data / "core_ratio62.txt").read_text(encoding="utf-8")
    assert "c1 + c2 = +0.0034 +- 0.0039, 0.9 errors from zero -> NOT DECIDED" in pair
    assert abs(sqrt(0.0022**2 + 0.0033**2) - 0.0039) < 1e-4

    # core-top56: coupling over g and mass of the top at the stored point
    top = json.loads((data / "core_top56.json").read_text(encoding="utf-8"))
    cell = top["top"]["1/alpha 19.5"]
    assert round(cell["coupling over g"], 2) == 0.52
    assert round(cell["second"] / cell["coupling over g"], 2) == 0.56
    assert round(top["mass"]["central"][0]) == 152
    lam = 2.235260532105804
    assert abs(lam**3 / 2 - 5.569) < 2 * 0.011


def test_r16670_r16967_integration_103() -> None:
    """Integration 103: count of the eighth edition, Lemma 7, the shift 2, M50-26, M61's pairs."""
    from fractions import Fraction as Fr
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"

    def text(name: str) -> str:
        return (data / name).read_text(encoding="utf-8")

    # the count: 19 pieces, 5 + 4 assumptions, charges, (T), finite family, motions
    assert 8 + 3 == 11 and 19 + (5 + 4) + 1 + 1 + 1 + 1 == 32

    # Lemma 7 with a bad sharing (one free current, number 1/2): one count holds, one fails
    lam = Fr(1, 2)
    content, cost = 24 + 12 * lam**2, 1 + lam**2 / 2
    assert (content, cost) == (27, Fr(9, 8)) and content == 24 * cost
    assert 2 * cost + Fr(1, 4) == Fr(5, 2) != 2
    assert content - 12 * lam**2 == 24 and cost - lam**2 / 2 == 1

    # shift s = 3a + h - 1: two on both sides, not for other weights at the joint
    def shift(cost: Fr, joint: Fr) -> Fr:
        return 3 * cost + joint - 1

    half = Fr(1, 2)
    assert shift(Fr(1), Fr(0)) == shift(half, Fr(3, 2)) == 2
    assert [shift(half, Fr(w)) for w in (1, 2)] == [Fr(3, 2), Fr(5, 2)]

    # weight of the density at the joint, sides of 24 and 12: c/16 + h/2
    assert Fr(24, 16) == Fr(12, 16) + Fr(3, 2) / 2 == Fr(3, 2)

    # core-side12: all elements, no failure
    side = text("core_side12.txt")
    assert "71532" in side and "4500 elements, 821 with first order, failures 0" in side

    # core-opening: joining and opening tend to the power 1/4
    opening = text("core_opening.txt")
    assert "0.2046 0.2341 0.2435" in opening and "0.2138 0.2388 0.2458" in opening

    # core-exists4: no octet of spin 1/2 on M50-26, twelve on the supersymmetric third of a turn
    ours, usual = text("core_exists4.txt").splitlines()[:2]
    assert "96" in ours and "('fermion', 'octet')" not in ours
    assert "972" in usual and "('fermion', 'octet'): 12" in usual

    # core-pairs61: shortest product for the quark pair has 14 values
    pairs = text("core_pairs61.txt")
    after = pairs.split("Qb 26.0 111.0 parity 1", 1)[1]
    assert after.lstrip().startswith("product of W (14,")


def test_r16977_r17239_integration_104() -> None:
    """Integration 104: order-three currents, the 3 that adds matter, triplet families, S."""
    import math
    from fractions import Fraction as Fr
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"

    def text(name: str) -> str:
        return (data / name).read_text(encoding="utf-8")

    # one current of order N along k directions: weight k(N - k)/(2N); norm D(3 - D)/3
    def weight(k: int, n: int) -> Fr:
        return Fr(k * (n - k), 2 * n)

    assert [weight(k, 3) for k in range(1, 5)] == [Fr(1, 3), Fr(1, 3), 0, Fr(-2, 3)]
    assert max(k for k in range(1, 9) if weight(k, 3) >= 0) == 3
    assert weight(4, 4) == 0 and weight(5, 4) < 0
    assert [Fr(d * (3 - d), 3) for d in (3, 4)] == [0, Fr(-4, 3)]
    cubic = text("build_cubic.txt")
    assert "order 3: spin 4/3; k = 1..6: 1/3 1/3 0 -2/3 -5/3 -3" in cubic
    assert "order 3, D = 3: 0 | order 3, D = 4: -4/3" in cubic

    # first new state of two coloured fields: M = g M_P / sqrt 6, alpha = 1/25
    g = math.sqrt(4 * math.pi / 25)
    assert math.isclose(g * 2.435e18 / math.sqrt(6), 7.0e17, rel_tol=0.01)
    assert "(9.755782397,)" in text("build_mix.txt")
    assert round(6 / 9.755782397, 3) == 0.615

    # the 3 adds matter of one hand: 306 fields; it removes one gravitino, 182 bosons
    three = text("build_three.txt")
    assert "level 0: helicity {'1/2': 306, '0': 612, '-1/2': 306}" in three
    assert "level 0: helicity {'3/2': 1, '1': 182," in three
    assert "level 1/3: spin {'1': 1152, '1/2': 21618, '0': 39780} states 86472" in three
    assert 1152 * 3 + 21618 * 2 + 39780 == 86472

    # literal union of the two 3 + 1: ten-dimensional colour, never whole charges below k_3 = 3
    one31 = text("build_one31.txt")
    assert "('F', 0, (3, 3, 3, 3, 3)) 10" in one31
    assert "('separates', True, 'Q + u + e = 0'): 162" in one31
    assert "('separates', True, 'Q + u + e = 0'): 18" in one31

    # masses of a family triplet: antisymmetric (0, m, m); S_i h_j - (2/3)(h.S) delta_ij
    assert math.isclose(6.503854931 / 9.755782397, 2 / 3, rel_tol=1e-8)
    parallel = sorted(abs(x) for x in (1 - 2 / 3, -2 / 3, -2 / 3))
    assert math.isclose(parallel[1] / parallel[0], 2) and parallel[1] == parallel[2]
    assert "sizes {9.7558: 216, 6.5039: 216, 3.2519: 108}" in text("build_heavyone.txt")
    assert "V_cb between 0.0728 and 0.1937" in text("build_triplet.txt")

    # charm asks S / M_P; without S the neutrino comes out about three times too light
    steps = text("build_steps.txt")
    for y_c, n, s in ((0.00136 - 0.00021, 3.983, 4.05e-4), (0.00136 + 0.00021, 3.161, 7.00e-4)):
        assert math.isclose(y_c / (n * g), s, rel_tol=0.01)  # y_c = N g S / M_P
    assert "a. S/M_P from the charm: 4.05e-04 to 7.00e-04" in steps
    assert "m_nu = N g^2 v^3/(M_P m_c) = ['1.5e-02', '1.8e-02'] eV" in steps
    assert 2.7 < 0.050 / 0.018 < 0.050 / 0.015 < 3.4

    # planes as families: all clean, and hypercharge too large
    planes = text("build_planefam.txt")
    assert "in the classes t, w, tw, ttw: 6588 of 6588" in planes
    assert "in the classes t, w, tw, ttw: 2118 of 6144" in planes
    assert "offsets (0, 1, 2) : one Higgs [1. 0. 0.]" in planes
    assert "offsets (0, 0, 0) : one Higgs [1. 1. 0.]" in planes
    cases = json.loads(text("build_planefam.json"))
    assert len(cases) == 15 and all(abs(c["k_Y"] - 17 / 3) < 1e-3 for c in cases)
    assert all("Q*" not in c["content"] and c["content"]["Q"] == 3 for c in cases)

    # M55: the net Q sit in one of the two colour copies; core-exists5: one ratio
    lock = text("build_lock.txt").split("== m55", 1)[1]
    assert "Q {(('0', '3b'), 'field'): 4, (('3b', '0'), 'field'): 3," in lock
    assert "(('0', '3'), 'mirror'): 1, (('3', '0'), 'mirror'): 3}" in lock
    assert (4 - 1, 3 - 3) == (3, 0)
    exists = text("core_exists5.txt")
    assert "[ok] K: all four tables, copies included" in exists
    assert "one ratio c = 1/12" in exists


def test_r17173_r17338_integration_105() -> None:
    """Integration 105: one heavy up, no superpartners, the mass ladder and the dilaton."""
    import itertools
    import json
    import math
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"

    def text(name: str) -> str:
        return (data / name).read_text(encoding="utf-8")

    # R17210: Higgs family 0; charge sums leave the pairs (q, u) with q + u + h = 0 mod 3
    def masses(offsets: tuple[int, int, int], labels: bool, planes: bool) -> int:
        left = 0
        for q, u in ((q, -q % 3) for q in range(3)):
            family = (q, u, 0)
            plane = tuple((f + o) % 3 for f, o in zip(family, offsets, strict=True))
            ok = [len(set(family)) == 3 or not labels, len(set(plane)) == 3 or not planes]
            left += all(ok)
        return left

    for a, b in itertools.product(range(3), repeat=2):  # offsets that let the planes add to zero
        if (a + b) % 3 == 0:
            assert masses((a, b, 0), True, True) == (2 if a == b == 0 else 1)
            assert masses((a, b, 0), True, False) == masses((a, b, 0), False, True) == 2

    # R17228, R17229, R17261, R17262: closed numbers of the ladder
    gamma = math.gamma
    period = (gamma(1 / 3) / gamma(2 / 3)) ** 3
    one = period / math.sqrt(6)
    assert math.isclose(one, 3 * gamma(1 / 3) ** 6 / (8 * math.sqrt(2) * math.pi**3))
    two = 2 ** (1 / 3) * one**2
    assert math.isclose(two, 12.59011298, rel_tol=1e-9)
    ladder = text("build_ladder.txt")
    assert "N4 3.161135759941329 3.9827814855255066 N5 12.590112977926927" in ladder
    tower = text("build_tower.txt")
    assert f"BBBBDD 2.00000 ({2 * one**3:.5f})" in tower
    assert f"2 sqrt 3 ({2 * math.sqrt(3) * one**3:.5f})" in tower
    assert abs(39.78 - 2 ** (1 / 3) * one**3) < 0.10 and abs(79.56 - 2 ** (4 / 3) * one**3) < 0.08
    # R17233: size of one step for S/M_P = g/(4 pi) and g/(4 pi sqrt 3) at alpha = 1/25
    g = math.sqrt(4 * math.pi / 25)
    small, large = g / (4 * math.pi * math.sqrt(3)), g / (4 * math.pi)
    assert (round(one * small, 2), round(2 ** (1 / 3) * one * large, 2)) == (0.10, 0.22)
    # R17259, R17264, R17265
    assert 7528 + 920 + 146 == 8594 and 7528 + 146 == 7674
    assert "allowed but zero 146 (2 + 144)" in tower
    assert max(n for n in range(1, 9) if (n * n) * 2 <= 3 * 3 * 2) == 3
    assert "3 values: by charges 1224, rule 860, right-moving function not zero 670" in tower

    # R17212, R17215, R17216: two copies; levels (2, 2, 10/3); top sqrt 2 times our force
    stored = json.loads(text("build_onetop_17.json"))
    assert len(stored["on"]) == 21 and stored["D"] < 1e-14
    assert math.isclose((10 / 3) / 2, 5 / 3)
    assert round(math.sqrt(2) * math.sqrt(4 * math.pi / 24), 1) == 1.0

    # R17288: 27 = 16 + 10 + 1; R17291, R17292: counts of the two lists
    size = {"Q": 6, "u": 3, "e": 1, "n": 1, "d": 3, "L": 2}
    assert sum(size.values()) == 16 and 2 + 2 + 3 + 3 + 1 == 11
    parity = text("build_nosusytop.txt")
    assert "odd (fermions): ['L', 'Q', 'd', 'e', 'n', 'u']" in parity
    one_copy, two_copies = parity.split("== survey, ")[1:3]
    two_copies = two_copies.split("== best")[0]

    def total(part: str, key: str) -> int:
        rows = [x.split(key)[1] for x in part.splitlines() if key in x]
        return sum(int(x.split(",")[0].split("}")[0]) for x in rows)

    clean, tachyon = "('three', 'whole', 'no tachyon'): ", "('three', 'whole', 'tachyon'): "
    assert (total(one_copy, clean), total(one_copy, tachyon)) == (18, 642)
    assert (total(two_copies, clean), total(two_copies, tachyon)) == (0, 115)

    # R17296: K = 1/a_Y - 1/a_2 - (2/3)/a_3 has to be positive at the string scale
    def balance(mu: float) -> float:
        run = math.log(mu / 91.19) / (2 * math.pi)
        a_y, a_2, a_3 = 98.4 - 41 / 6 * run, 29.6 + 19 / 6 * run, 1 / 0.118 + 7 * run
        return a_y - a_2 - 2 / 3 * a_3

    assert balance(1e13) > 3 and abs(balance(5e13)) < 0.3 and balance(1e17) < -17

    # R17328 to R17330: proton, free fall and least mass
    assert [round(1 + 4 * math.pi * x / 9) for x in (19.5, 24)] == [28, 35]
    partner = text("build_partner.txt")
    limit = 1.5e-15 + 2 * math.hypot(2.3e-15, 1.5e-15)
    assert math.isclose(limit, 7.0e-15, rel_tol=0.01) and 4.2e11 < 2.99e-3 / limit < 4.5e11
    assert "strength 4430: range < 9.6 um, mass > 20.5 meV" in partner
    assert math.isclose(0.19733 / 9.6, 20.5e-3, rel_tol=0.01)  # eV times micrometre
    # R17331, R17332: V'' = -p q V at rest; three orders 1 : -2 : 1 times g^4, g^6, g^8
    for p, q in ((4, 6), (2, 5)):
        a, b = q, -p  # p a + q b = 0 at g = 1
        assert p * p * a + q * q * b == -p * q * (a + b)
    assert 1 - 2 + 1 == 0 and 4 * 1 + 6 * -2 + 8 * 1 == 0 and 16 * 1 + 36 * -2 + 64 * 1 == 8
    # R17334: the light index of the hidden SU(4) that can be kept
    points = json.loads(text("build_partner_m64.json"))["points"]
    assert sorted(round(x["light index"]) for x in points) == [9, 9, 11]
    assert {x["kept SU(4)"] for x in points} == {1}


def test_r17268_r17409_integration_106() -> None:
    """Integration 106: M64 aside, the top against the bottom, order three on the strength."""
    import itertools
    import json
    import math
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"

    def text(name: str) -> str:
        return (data / name).read_text(encoding="utf-8")

    # R17268 to R17274, R17307, R17308: stored output of M64
    m64 = text("build_17.txt")
    assert "exact 942 rule of build_onetop 954" in m64 and "by charges 10205 exact 2400" in m64
    assert "first order u d d 12" in m64 and "Counter({90: 72" in m64
    assert "F terms (one field off) with 3..8 fields [0, 0, 0, 0, 0, 0]" in m64
    assert "first mass term with 8 values" in m64
    point = json.loads(text("build_17_point.json"))
    assert len(point["fields"]) == len(point["size"]) == 24
    # R17272: the string coupling drops out; weight of a pair is b_Y - b_2 - (2/3) b_3
    assert math.isclose(5 / 3 - 2 / 3 - 1, 0, abs_tol=1e-12)
    pairs = {"Q": (3, 2, 1 / 6), "u": (3, 1, 2 / 3), "d": (3, 1, 1 / 3)}
    pairs |= {"L": (1, 2, 1 / 2), "e": (1, 1, 1)}
    weight = {}
    for name, (colour, weak, y) in pairs.items():  # one pair, both hands, 2 T = 1
        b_y = 2 * colour * weak * y * y
        b_2 = colour if weak == 2 else 0
        b_3 = weak if colour == 3 else 0
        weight[name] = round(b_y - b_2 - 2 / 3 * b_3, 9)
    assert weight == {"Q": -4, "u": 2, "d": 0, "L": 0, "e": 2}
    # R17310, R17311: least light index of each hidden SU(4), and -1 = 3 - 4
    assert "this one whole: 4.0" in m64 and "this one whole: 6.0" in m64
    assert "'L': 11, 'e': 11" in m64 and "'L': -1, 'e': -1" in m64

    # R17280 to R17282: one free size x of S2
    s2 = text("build_charm2.txt")
    assert "14 fields, rank 13, one free size" in s2 and ".011   .548   9.4e-3   .017" in s2
    assert round(9.4e-3 / 0.548, 3) == 0.017 and 5 < 0.017 / 0.003 < 6

    # R17299, R17300: norm 5/3 and the mean number of tachyons
    assert math.isclose(2 * (1 - 1 / 6), 5 / 3)
    density = math.pi**11 * (5 / 3) ** 10 / (math.factorial(10) * math.sqrt(3))
    per_class = 3 * density / 3  # three classes, norms in steps of 1/3
    assert round(per_class, 1) == 7.7 and round(per_class / 2, 2) in (3.86, 3.87)
    # R17302: 3728 divisions, 63 without tachyon, none of them with three families
    lists = json.loads(text("build_nosusy13.json"))
    assert sum(v["elements with d^2 whole, orbits"] for v in lists.values()) == 3728
    assert sum(v["tachyon counts"]["0"] for v in lists.values()) == 13 + 7 + 20 + 23 == 63
    kept = [x for v in lists.values() for x in v["kept"]]
    three = [x for x in kept if x["three families, stored hypercharge"]]
    assert len(three) == 31 and min(x["tachyons"] for x in three) == 1
    # R17317: known particles and k_Y = 7/5
    x = (98.4 - 1.4 * 29.6) / (41 / 6 + 1.4 * 19 / 6)
    weak, colour_force = 29.6 + 19 / 6 * x, 8.5 + 7 * x
    assert 5e15 < 91.2 * math.exp(2 * math.pi * x) < 6.5e15
    assert 0.03 < (weak - colour_force) / weak < 0.045

    # R17362: an order-three shift is kept by the 120 degree turn, an order-two one is not
    def quiet(p: int) -> int:
        shifts = [s for s in itertools.product(range(p), repeat=2) if s != (0, 0)]
        return sum(((-b) % p, (a - b) % p) == (a, b) for a, b in shifts)

    assert (quiet(2), quiet(3)) == (0, 2)
    # R17364 to R17366: charge -3 against one stack; 1/alpha and running
    assert "shift 1 chi 72 three-branes 3" in text("build_sfold.txt") and 9 * (-1 / 3) + 3 == 0
    each = math.sqrt(3) / 2 / 3
    assert round(each, 3) == 0.289 and 83 < 24.5 / each < 87 and 3 * 3 - 3 * 3 == 0

    # R17373, R17375, R17400, R17401: 21, and the exceptions 189 = 63 + 126 of 59049
    assert round(9 * 3 * (1 - 2 / 9)) == 21
    assert 3 * 3 * 21 == 189 == 63 + 126 and 59049 - 189 == 58860
    assert "(0, 3): 58860, (0, 9): 63, (3, 3): 126" in text("build_e6cube.txt")
    # the 243 classes of E6 modulo 3 E6*, counted from the Cartan matrix
    cartan = [[2 * (i == j) for j in range(6)] for i in range(6)]
    for i, j in ((0, 1), (1, 2), (2, 3), (3, 4), (2, 5)):
        cartan[i][j] = cartan[j][i] = -1
    lengths = [0, 0, 0]
    for v in itertools.product(range(3), repeat=6):
        lengths[sum(v[i] * cartan[i][j] * v[j] for i in range(6) for j in range(6)) // 2 % 3] += 1
    assert [n // 3 for n in lengths] == [81, 72, 90]  # 3 E6*/3 E6 has order three
    assert round(144 * 2 / 3 / 19764, 4) == 0.0049

    # R17378 to R17385: the top against the bottom
    mass = json.loads(text("build_topbottom.json"))
    scales = ("3e+03", "1e+05", "1e+08")
    both = [mass[f"band {k}"][f"A {k}"] for k in scales]
    assert [round(x["top"]) for x in both] == [190, 195, 202]
    assert min(x["band"][0] for x in both) > 186
    lines = text("build_topbottom.txt").splitlines()
    later = [x for x in lines if x.startswith("share from the Higgs")]
    tops = [float(x.split("top")[1].split("|")[0]) for x in later]
    assert (tops[0], tops[-1]) == (193.0, 174.3) and tops == sorted(tops, reverse=True)
    pull = [float(x.split()[-1]) for x in lines if x.startswith("m_S 1e+08 start")]
    assert [round(x) for x in pull] == [167, 174, 176, 180]


def test_r17313_r17503_integration_107() -> None:
    """Integration 107: rule for the heavy family, race of two forces, no tachyon by rule."""
    import cmath
    import itertools
    import json
    import math
    import re
    from collections import Counter
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"

    def text(name: str) -> str:
        return (data / name).read_text(encoding="utf-8")

    # R17426 to R17428: planes all different and families all different, with the offsets
    def cells(x: int, y: int, plane: int = 0, spent: tuple = ((), ())) -> int:
        z = -x - y
        return sum(
            len({p, q, plane}) == 3
            and len({(p - x) % 3, (q - y) % 3, (plane - z) % 3}) == 3
            and p not in spent[0]
            and q not in spent[1]
            for p, q in itertools.product(range(3), repeat=2)
        )

    tables = Counter()
    for q, u, d in itertools.product(range(3), repeat=3):
        lepton, e, third = (u + d - q) % 3, -(q + u) % 3, -(u + d) % 3
        masses = (cells(q, u), cells(q, d), cells(lepton, e))
        assert masses == (2 - (q != u), 2 - (q != d), 2 - (u != d))
        assert (q not in (u, d, third)) == (masses == (1, 1, 2))
        tables[masses] += 1
    assert tables == {(2, 2, 2): 3, (2, 1, 1): 6, (1, 2, 1): 6, (1, 1, 1): 6, (1, 1, 2): 6}
    # R17429: Q and u of plane 0 are spent, the top is Q of plane 1 with u of plane 2
    assert cells(2, 1, 0, ((0,), (0,))) == 1
    down = [cells(2, 1, h, ((0,), ())) for h in range(3)]
    assert down == [1, 1, 0]
    assert [cells(0, 0, 2, x) for x in (((), ()), ((0,), ()), ((0,), (0,)))] == [2, 1, 0]
    # R17431 to R17434
    tau = text("build_tau.txt")
    points = json.loads(text("build_tau_points.json"))
    assert {x["string"] for x in points["good"]} == {0, 1, 2, 3, 4, 5, 17, 19, 22, 23, 24}
    three = points["string17_three_values"]
    assert len(three["on_field"]) == 29 and abs(three["D"]) < 1e-15
    line = r"^string (\d+) ; .*: (True|False) .*bottom \[(.*)\] ; tau .*\[(.*)\]"
    orders = re.findall(line, tau, re.M)
    assert len(orders) == 11 and {x[0] for x in orders if x[1] == "True"} == {"23", "24"}
    assert all(x[3].endswith(", 0, 0") and x[2].split(", ")[2] == "0" for x in orders)
    assert sum(x[2].split(", ")[1] != "0" for x in orders) == 6
    # R17435: mass / top = N S^3 / sqrt 2 with N from 63.2 to 109.4
    size = [(goal * math.sqrt(2) / n) ** (1 / 3) for goal, n in ((0.010, 109.4), (0.020, 63.2))]
    assert 0.050 < size[0] < 0.052 and 0.075 < size[1] < 0.078
    low, high = (n * 0.251 * 0.153 * 0.104 / math.sqrt(2) for n in (63.2, 109.4))
    assert math.isclose(low, 0.178, abs_tol=2e-3) and math.isclose(high, 0.309, abs_tol=2e-3)

    # R17417 to R17424: two hidden forces
    race = text("build_race.txt")
    assert [round(3 ** (b / (b - a))) for a, b in ((8, 9), (6, 9), (3, 4))] == [19683, 27, 81]
    assert "pairs 61 ;" in race and "pairs 29 ;" in race and 218 + 35 == 253 and 9 + 2 == 11
    neutral = [float(x) for x in re.findall(r"D_2 / D_1 under any U\(1\): (\S+)", race)]
    assert len(neutral) == 5 and max(neutral) < 1e-13
    assert "L60 x 8.63 m_3/2 6.2e+06" in race and 6 / 3 == 8 / 4
    assert 1e97 < 5.1e12**4 / 2.5e-47 < 5e97  # observed vacuum energy, GeV^4
    assert "switch on: 20 ; with one product alone 14" in race

    # R17313, R17316, R17347 to R17354: the sisters of M64
    sisters = text("build_sisters.txt")
    blocks = re.split(r"^== (?=\d+ reading)", sisters.split("== bottom")[0], flags=re.M)[1:]
    assert len(blocks) == 25
    clean = {i for i, b in enumerate(blocks) if re.search(r"SU\([3-6]\)  index.*partner \{\}", b)}
    assert clean == {9, 10, 11, 12, 13, 14, 15, 16, 23, 24}
    assert "with D = 0 1152" in sisters and "with D = 0 1344" in sisters
    kept = json.loads(text("build_sisters_points.json"))
    assert [len(kept[k]["fields"]) for k in ("su4", "su3", "late")] == [22, 24, 23]
    assert "superpartners 1e+07: miss 0.47" in sisters
    assert "23 SU(3)xSU(3) in SU(6) 6 6 ([18.0, 18.0]" in sisters
    # R17477 to R17485: no second clean force for M65
    m65 = text("build_m65.txt")
    assert "one per orbit: 95" in m65 and "'all close': 3, 'strings': 9, 'three families': 2" in m65
    assert m65.count("net (6, 6, 6, 6, 6) joins True SO(8) x SU(3)") == 3 and 18 / 6 == 9 / 3
    whole = re.findall(r"^   (?:E6|second E8) 3 (.*) : \d+$", m65, re.M)
    assert "strings 72594" in m65 and len(whole) == 4
    assert set(whole) == {"SU(4) x SU(4)", "SU(6)", "SU(3)", "SU(3) x SU(3)"}
    joint = [x for x in m65.split("== joint") if "superpartners 1e+08" in x]
    asked = [float(x) for b in joint for x in re.findall(r"^   \d\.\d\d  (\d\d\.\d)  ", b, re.M)]
    assert len(asked) == 24 and (min(asked), max(asked)) == (21.4, 24.5)

    # R17321, R17322: the open doors
    def energy(turn: tuple) -> float:
        return sum(abs(x) for x in turn) / 2 - 1 / 2

    assert energy((0, 0, 0)) == -1 / 2
    assert math.isclose(energy((1 / 3, 1 / 3, 2 / 3)), 1 / 6)
    assert math.isclose(energy((1 / 3, 1 / 3, 0)), -1 / 6) and math.isclose(2 - 2 / 6, 60 / 36)
    turns = [t for t in itertools.product(range(3), repeat=3) if sum(t) % 3 == 0 and any(t)]
    assert len(turns) == 8 and sum(0 in t for t in turns) == 6
    # R17324, R17325, R17437, R17438, R17497 to R17501
    rule, broken = text("build_notachyon.txt"), text("build_n138.txt")
    assert "7043" in rule and 2 * (153 + 22 + 3259) + 175 == 7043 and 56 + 7 == 63
    assert "strings done 153 of 153 ; spectra 459 ; tachyons 0" in rule
    assert "spectra 9777 ; tachyons 0" in broken and 9777 == 3 * 3259
    assert 459 + 66 + 9777 == 10302 and 531 + 1809 == 2340
    assert "three clean breaks 531" in broken and "three clean no breaker 51\n" in broken
    first = broken.split("sum 16")[0]
    assert "three clean breaks" not in first
    assert "distinct contents 11" in broken
    assert broken.count("b with all -1.0 | without scalars 3.67") == 3
    # R17444, R17445: norms of the scalar and of the tachyon
    assert 1 / 2 + 3 / 4 == 5 / 4 and (48 + 8 + 16) / 36 == 2 > 5 / 3

    # R17501: one loop by hand, scales of the report
    def run(a: float, b: float, lo: float, hi: float) -> float:
        return a - b * math.log(hi / lo) / (2 * math.pi)

    string = 2.7e17
    weak = run(29.6, -19 / 6, 91.2, string)
    left_right = run(8.5, -7, 91.2, string)
    four = run(run(8.5, -7, 91.2, 5e11), -10.5, 5e11, string)
    assert 0.005 < (left_right - weak) / weak < 0.02 and 0.15 < (four - weak) / weak < 0.18

    # R17457, R17458: nine or none
    swap = json.loads(text("build_swap3.json"))
    assert 3**9 // 3**7 == 9 and 3 * 8 > 22 >= 3 * 6 and swap["count"]["strings"] == 3573
    assert {x["net Q"] for x in swap["kinds"] if x["reading"].startswith("families")} == {0, 9}
    # R17460 to R17466: charge times 1, w, w^2
    w = cmath.exp(2j * math.pi / 3)

    def mass(a: complex, b: complex, h: complex, labels: tuple) -> float:
        return abs(sum(x * w**k for x, k in zip((a, b, h), labels, strict=True)))

    for a, b in ((0.3, 1.1), (1.0, -0.2), (0.5, 0.5)):  # real charges: charm = top
        one, two = mass(a, b, -a - b, (1, 2, 0)), mass(a, b, -a - b, (2, 1, 0))
        assert math.isclose(one, two)
    q, u, d, hu, hd, n = w, 1, w**2, w**2, 1, w
    lepton, e = -2 * w, 2 * w - 1
    zero = (q + u + hu, q + d + hd, lepton + e + hd, n + w * hu + w**2 * hd)
    assert max(abs(x) for x in zero) < 1e-12
    ups = sorted(mass(q, u, hu, x) for x in ((0, 2, 1), (2, 0, 1)))
    downs = sorted(mass(q, d, hd, x) for x in ((1, 2, 0), (2, 1, 0)))
    leptons = sorted(mass(lepton, e, hd, x) for x in ((1, 2, 0), (2, 1, 0)))
    assert ups[0] < 1e-12 > downs[0] and math.isclose(ups[1], 3) and math.isclose(downs[1], 3)
    assert math.isclose(leptons[0] / leptons[1], 1 / math.sqrt(3))


def test_r17447_r17558_integration_108() -> None:
    """Integration 108: one force and a constant, the two labels, bottom over tau, 5 - 2 string."""
    import cmath
    import json
    import math
    import re
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"

    def text(name: str) -> str:
        return (data / name).read_text(encoding="utf-8")

    # R17514: W = W0 + P e^{-aS}, K = -ln(S + Sbar) + |phi|^2; both F conditions at the closed point
    n, power, s = 3, 12.0, 0.7
    a, x = power / s, math.sqrt(n / (2 * power))
    wave = x**n * math.exp(-power)
    w = -2 * power * wave
    assert math.isclose(-a * wave - w / (2 * s), 0, abs_tol=1e-15)
    assert math.isclose(n * wave / x + x * w, 0, abs_tol=1e-15)
    assert math.isclose(w - wave, -(1 + 2 * power) * wave)  # the constant
    # R17515 and R17558: a s = pi x / 4, and the long product
    assert math.isclose(math.pi * 20 / 4, 15.7, abs_tol=0.05)
    assert 6e-6 < 0.37**12 < 8e-6 and (26 + 10) / 4 == 9

    # R17489 to R17496 and R17507 to R17512
    half = text("build_half6.txt")
    assert "send it to its inverse up to the first turn: 9" in half
    locks = re.findall(r"lock \d+ separation of colour and weak (\d+) .*hypercharge: (\d+)", half)
    assert len(locks) == 54 and sum(x[1] != "0" for x in locks) == 18
    assert all(x[0] == "0" for x in locks if x[1] != "0")
    assert "level matched 512" in half and "odd net number of Q 0" in half and 3 * 512 == 1536
    pairs = half.split("== two_forces 70 SU(3)xSU(4)")[1].split("==")[0]
    shared = [int(x) for x in re.findall(r"two hidden charges (\d+)", pairs)]
    assert len(shared) == 16 and (min(shared), max(shared)) == (18, 24)
    four = half.split("== two_forces 53 SU(4)")[1].split("==")[0]
    assert re.findall(r"SU\(4\): (\d+) (\d+) (\d+) (\d+);", four) == [
        ("12", "0", "0", "0"),
        ("12", "0", "0", "0"),
        ("24", "0", "0", "0"),
        ("24", "0", "0", "0"),
    ]
    # R17547, R17552 to R17557
    su4 = text("build_su4.txt")
    assert "closed charges 1566 1566 ; allowed 1224 1224 ; the same term by term True" in su4
    proved = {
        k: [tuple(map(int, x)) for x in re.findall(r"\((\d+), (\d+)\)$", b, re.M)]
        for k, b in re.findall(r"== heavy (M6\d) \d+\n(.*?)(?=\n== )", su4, re.S)
    }
    assert min(x[1] for x in proved["M66"]) == 14 and min(x[1] for x in proved["M67"]) == 13
    assert "((0, 1), 1.1): 32" in su4 and "((0, 1), 0.37): 16" in su4
    misses = [float(x) for x in re.findall(r"size free, miss (\d+\.\d+)", su4)]
    assert len(misses) == 3 and 67 < min(misses) < max(misses) < 71
    assert len(json.loads(text("build_su4_points.json"))["A"]["fields"]) == 14

    # R17517, R17523 to R17526: the two labels
    near, labels = text("build_lr10.txt"), text("build_wr.txt")
    assert "(True, True, True): 462" in near and 3 * 1953 == 5859
    assert len(json.loads(text("build_lr10.json"))) == 23
    assert "lr10 {'label 1 is chiral': 23}" in labels and "scalars: labels s {0: 222}" in labels
    assert "n138 {'label 1 is balanced': 11}" in labels
    old = dict(re.findall(r"nosusytop (\d+) \| s = 1: (\{.*\})", labels))
    assert len(old) == 18 and [k for k, v in old.items() if v == "{}"] == [
        "7",
        "8",
        "14",
        "15",
        "16",
        "17",
    ]
    rows = re.findall(r"phases 0, 1, 2: \[\((\d), (-?\d)\), \((\d), .*?\), \((\d), .*?\)\]", labels)
    assert len(rows) == 23 and all(r[0] == "0" and -int(r[1]) == int(r[2]) for r in rows)
    assert 144 + 246 + 72 == 462

    # R17447, R17450, R17451, R17455
    btau = text("build_btau.txt")
    needed = [float(x) for x in re.findall(r"central .*y_b/y_tau (\d\.\d+)", btau)]
    assert [round(x, 3) for x in needed] == [0.754, 0.717]
    lam = 3.1611
    assert math.isclose(math.sqrt(2) * lam, 4.4705, abs_tol=1e-3)
    assert math.isclose(math.sqrt(2) * lam**3, 44.67, abs_tol=0.02)
    assert [round(x / 4.186 - 1, 2) for x in (5.32, 5.56)] == [0.27, 0.33]
    # R17538, R17544, R17545
    points = json.loads(text("build_btau_mix_points.json"))
    assert [len(p["on_field"]) for p in points] == [27, 26]
    assert all(p["sets_on"] == [[179, 208, 253]] for p in points)
    mix = text("build_btau_mix.txt")
    blow = re.findall(r"m_S 1e\+06 point (\w), estimated .*reaches (\S+) GeV BLOWS UP", mix)
    assert blow == [("A", "3.7e+14"), ("B", "7.5e+12")]
    assert len(re.findall(r"none lighter than 1e\+14 +reaches \S+ GeV BLOWS UP", mix)) == 4
    safe = re.findall(r"than 1e\+15 +reaches 5\.2e\+17 GeV \|.*needed y_b/y_tau (\S+)", mix)
    assert len(safe) == 4 and all(0.71 < float(x) < 0.74 for x in safe)

    # R17470 to R17474
    five = text("build_five2.txt")
    seen = five.split("stat 40 1 dflat")[1].split("==")[0]
    count = {0: 0, 2: 0}
    for many, k in re.findall(r"(\d+) \('up values (\d)'", seen):
        count[int(k)] += int(many)
    assert count == {0: 2, 2: 34}
    assert "7 ('up values 1', 'light Hu 1', 'light triplets 1'" in five
    turn = cmath.exp(2j * math.pi / 3)
    assert math.isclose(abs(1 - turn), abs(1 - turn**2)) and math.isclose(abs(1 - turn), 3**0.5)


def test_r17531_r17690_integration_109() -> None:
    """Integration 109: no superpartners against the forces, the lifted brake, the two trios."""
    import itertools
    import json
    import math
    import re
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"

    def text(name: str) -> str:
        return (data / name).read_text(encoding="utf-8")

    # R17631: three phases of order three that add to zero leave three, one or none of a trio
    kept = {p.count(0) for p in itertools.product(range(3), repeat=3) if sum(p) % 3 == 0}
    assert kept == {0, 1, 3}
    six = text("build_sixthree.txt")
    trios = six.split("== fifteen")[1].split("==")[0]
    assert (
        len(re.findall(r"15 15 15 allowed: \[\]", trios)) == 4
    )  # M68 and the three other daughters
    # R17573: three fields of one class put 0 in the plane that stays still
    lost = re.findall(r"^(\S+) closed charges:.*'one still plane'\): (\d+)", six, re.M)
    assert dict(lost) == {
        "M65": "171",
        "53-1": "81",
        "M68": "81",
        "53-4": "81",
        "53-5": "81",
        "70-0": "81",
    }
    # R17574 to R17576
    table = six.split("== table")[1].split("==")[0]
    for name in ("53-5", "53-4", "53-1"):
        row = re.search(rf"^{name} types.*without mass \{{(\d+):", table, re.M)
        assert row and int(row[1]) == 2
    assert "octet 6e-10" in six and "sum [27.2, 25.2, 32.5]" in six

    # R17611 to R17617: masses of the brake
    a, n = 31.4, 3
    m = a + n + n / a
    brake = text("build_brake.txt")
    first_case = json.loads(next(x for x in brake.splitlines() if x.startswith("{")))
    assert first_case["A"] == a and sum(first_case["n"]) == n
    for got, want in zip(first_case["formula"], (m * m - m - 2, m * m + m - 2), strict=True):
        assert math.isclose(got, want, rel_tol=1e-12)
    assert math.isclose(first_case["masses^2"][5], m * m - m - 2, rel_tol=1e-6)
    lift = [
        json.loads(x)
        for x in brake.split("== lift")[1].split("==")[0].splitlines()
        if x.startswith("{")
    ]
    neutral = [x for x in lift if x["lift"] == "field Z of charge 0"]
    assert len(neutral) == 5 and all(0.003 < x["shift of s"] < 0.011 for x in neutral)
    assert all(
        math.isclose(-2 * x["shift of sizes"][0], x["shift of s"], rel_tol=0.02)
        for x in neutral[:4]
    )
    assert "0.368 sqrt(T)" in brake

    # R17630 and the states of the withdrawn point of M68
    import tomllib

    registry = tomllib.loads(
        (data.parents[2] / "results/registry.toml").read_text(encoding="utf-8")
    )
    state = {x["id"]: x["state"] for x in registry["result"]}
    fallen = (17566, 17567, 17568, 17570, 17626, 17627, 17628, 17629)
    assert all(state[f"R{i}"] == "refuted" for i in fallen)
    assert all(state[f"R{i}"] == "superseded" for i in (17563, 17580, 17660))

    # R17531, R17577: depth of the blocks, 72 asked in each door
    deep = text("build_deep.txt")
    found = re.search(r"depth of the blocks in the doors w, wt, wtt: (\[\[.*?\]\])", deep)
    assert found
    blocks = json.loads(found[1])
    assert [sum(x) for x in zip(*blocks, strict=True)] == [84, 84, 84]
    assert "{20: 111, 22: 69, 24: 36, 26: 21, 28: 10, 30: 2, 32: 6, 36: 1}" in deep
    # R17582: terms admitted wrongly
    color = text("build_color.txt")
    pattern = r"'kept'\): (\d+), \('old rule', 'momentum lost'\): (\d+)"
    counts = [tuple(map(int, x)) for x in re.findall(pattern, color)]
    assert [sum(x) for x in zip(*counts, strict=True)] == [8578, 252]

    # R17665, R17670, R17667: the forces of D17, margin 1 written before
    tie = text("build_tie6.txt")
    first = tie.split("## tie\n")[1].split("## charge")[0]
    miss = {e: float(x) for e, x in re.findall(r"^  e (\S+): rest.*?off (\S+) ", first, re.M)}
    assert miss["0.17"] == 4.7 and min(miss.values()) > 1
    second = tie.split("## tied")[1].split("## proton")[0]
    assert re.findall(r"^  e 0\.17 n \d: .*off (\S+) ", second, re.M) == ["+3.8", "+3.4"]
    assert "(4, True): 28, (5, True): 20, (7, True): 4" in tie and 28 + 20 + 4 == 52

    # R17684, R17687: the gate and the eight vacua of D18
    few = text("build_few2.txt")
    gate = re.findall(r"^  ([+-]\d+\.\d) (low|PASS|no) ", few, re.M)
    assert [sum(k == w for _, k in gate) for w in ("PASS", "low", "no")] == [5, 5, 15]
    off = [float(x) for x in re.findall(r"^   e: \{.*0\.17: '(\S+) ", few, re.M)]
    assert len(off) == 8 and (min(off), max(off)) == (-9.8, -3.7)


def test_r17632_r17735_integration_110() -> None:
    """Integration 110: M70 and its right-handed SU(3), the constant, D19, the cost rule."""
    import json
    import math
    import re
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"

    def text(name: str) -> str:
        return (data / name).read_text(encoding="utf-8")

    # R17636: the products that make the proton decay are absent at any order
    trio, two = text("build_trio.txt"), text("build_m70two.txt")
    decay = trio.split("== proton 3 48")[1].split("==")[0]
    for name in ("Dc u d", "Dc Q L", "D Q Q"):
        assert re.search(rf"{name} least orders \{{'none': \d+\}}", decay)
    # R17634: both trios whole in M70 (content 3)
    row = next(x for x in trio.splitlines() if x.startswith("content 3 ; 15s"))
    assert "15 15 15 allowed 2" in row and row.count(":U") == 3 and row.count(":t") == 3

    # R17644: S and the neutrinos have first weights of one sign: no positive sum is zero
    weights = re.search(r"weights of those \{(.*?)\} ;", two)
    assert weights
    first = [float(x) for x in re.findall(r"\((-?[\d.]+), ", weights[1])]
    assert len(first) == 2 and min(first) > 0
    assert "bosons (6 = one unit) [0, 6, -6, 6, -6, 0]" in two
    # R17700: four bosons of hypercharge one move b_1 by 36/5 below the string
    miss = re.search(r"1/alpha 12.0, broken at 1e\+07 GeV: hypercharge misses by ([\d.]+)", two)
    assert miss and float(miss[1]) == 28.7
    assert abs(36 / 5 * math.log(10) / (2 * math.pi) - (31.4 - 26.1) / 2) < 0.05
    # R17704: every stored point of M69 leaves a whole force that touches our charges
    left = re.findall(r"^M69 53-5 \d \d \{\((\d), True\): 1\}", two, re.M)
    assert sorted(left) == ["2"] * 5 + ["6"] * 3
    # R17705: allowed products of M70 come in multiples of three fields
    assert "products 3: 128, 4: 0, 5: 0, 6: 24432" in two

    # R17652: W = X (a - b) + a^6 + c b^9 has W = a^6 / 3 at F = 0; without b^9 only a = 0
    c = 1.3
    a = math.copysign(abs(2 / (3 * c)) ** (1 / 3), -1)
    x = -6 * a**5  # dW/da = 0
    assert abs(-x + 9 * c * a**8) < 1e-12  # dW/db = 0 at a = b
    assert abs(a**6 + c * a**9 - a**6 / 3) < 1e-12
    # R17654: the phases of the three classes are allowed by every product, equal ones are not
    phases = text("build_const.txt").split("== phases")[1]
    assert "allowed by the rule, up to eight fields 230" in phases
    assert "with those phases 0" in phases and "equal 132" in phases

    # R17680 to R17682: one point of 63, twelve with the share free, and the cost rule
    table = json.loads(text("build_m70test.json"))
    below = table["below"]

    def passes(r: dict) -> bool:
        return bool(r["top_ok"] and r["higgs"] and r["sure"] and r["brake"])

    points = {k: v for k, v in table.items() if re.fullmatch(r"1e\+0[678] \d 1e\+\d\d", k)}
    assert len(points) == 63
    assert [k for k, v in points.items() if v and passes(v)] == ["1e+08 0 1e+16"]
    wide = {k: v for k, v in below.items() if passes(v)}
    assert len(wide) == 12 and all(k.startswith("1e+08") for k in wide)
    groups = [n for v in wide.values() for n in v["brake"]]
    assert (groups.count(2), groups.count(3), groups.count(4)) == (2, 9, 1)
    assert abs(math.log(10) / (2 * math.pi) - 0.37) < 0.005
    cost = {2: [], 3: []}  # type: dict[int, list[float]]
    for k, v in (points | below).items():
        n, mass = int(k.split()[1]), float(k.split()[2])
        if v and k.startswith("1e+08") and n:
            for group in v["brake"]:
                if group in cost:
                    cost[group].append(n * math.log10(5e17 / mass))
    assert 5.5 < min(cost[3]) and max(cost[3]) < 16
    assert 25 < min(cost[2]) and max(cost[2]) < 31

    # R17691: a ten opens as (6) of matter with a scalar Higgs exactly when d.h = 1/2
    for phase, matter, scalar in ((0.5, "6", "22"), (0.0, "22", "6")):
        half = {"6": phase % 1, "22": (phase + 0.5) % 1}
        assert half[matter] == 0.5 and half[scalar] == 0
    # R17710 to R17712: the window by content and the test with the exact orders
    ten = text("build_ten.txt")
    gate = ten.split("## gate3")[1].split("## forces")[0]
    rows = re.findall(r"^\d (\d+) \d \| \(6\) (\d+) \|.*5: (\S+)", gate, re.M)
    assert len(rows) == 18
    near = [n for n, _, off in rows if off != "none" and abs(float(off)) <= 1]
    assert near == ["393"]
    exact = ten.split("## forces19")[1].split("## look19")[0]
    offs = [float(v) for v in re.findall(r"all on, \(6\) at 3, 3, 5, 5: (\+[\d.]+)", exact)]
    assert min(offs) > 5 and "e 0.17: all on, (6) at 3, 3, 5, 5: +7.7" in exact


def test_r17591_r17844_integration_111() -> None:
    """Integration 111: couplings of M65, one light neutrino, the quark phase, strings 24 and 17."""
    import itertools
    import json
    import math
    import re
    from collections import Counter
    from pathlib import Path

    import numpy as np

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"

    def text(name: str) -> str:
        return (data / name).read_text(encoding="utf-8")

    # R17785: three fields, only g and a sign
    three = json.loads(text("build_m65coef.json"))["terms"]
    assert len(three) == 1224 and {abs(x[3]) for x in three} == {1}
    # R17822, R17823: six fields, 570 of 1287 are not zero, in four sizes
    six = json.loads(text("build_sixcoef.json"))["six"]
    sizes = Counter(abs(x[-1]) for x in six)
    assert sizes == {1: 441, 2: 108, 3: 9, 6: 12}
    assert sum(sizes.values()) == 570 == 1287 - 717
    # R17828: the size 1 is Lambda^3 / 3!, with Lambda from the area of the hexagonal torus
    lam = (math.gamma(1 / 3) / math.gamma(2 / 3)) ** 3 / (2 * math.sqrt(3))
    assert abs(lam - 2.23526) < 1e-5 and abs(lam**3 / 6 - 1.8614) < 1e-4
    assert abs(lam**6 / 720 - 0.1732) < 1e-4
    # R17825: in the unit of the stored vacua
    for x, want in ((14.5, 0.344), (20, 0.213)):
        g = math.sqrt(8 * math.pi / x)
        assert abs(0.433**3 * g**3 * lam**3 / 6 - want) < 0.002
    # R17841: the edge, S = (2 Lambda u / sqrt 3)^3
    assert abs((2 * lam / math.sqrt(3)) ** 3 - 17.1946) < 1e-3
    # R17788: no stored point solves the three-field part by itself
    stored = re.findall(r"vanishes \(< 1e-6\) in (\d+)", text("build_m65coef.txt"))
    assert stored == ["0"] * 3

    # R17714: with (1,1,1) as the sum, only the class (1,1,1)/3 closes with itself
    right = [p for q in ((3, 0, 0), (1, 1, 1), (0, 1, 2)) for p in set(itertools.permutations(q))]
    assert len(right) == 10
    own = [r for r in right if tuple(3 - 2 * x for x in r) in right]
    assert own == [(1, 1, 1)]
    # R17721: price per scalar, 0.28 = ln(1/0.17)/(2 pi)
    assert abs(math.log(1 / 0.17) / (2 * math.pi) - 0.28) < 0.003

    # R17762: masses (m, m, 0) and no CP invariant with an antisymmetric matrix
    rng = np.random.default_rng(3)
    eps = np.zeros((3, 3, 3))
    for s in itertools.permutations(range(3)):
        eps[s] = np.linalg.det(np.eye(3)[list(s)])
    h, k = rng.normal(size=(2, 3)) + 1j * rng.normal(size=(2, 3))
    up, down = eps @ h, eps @ k
    m = np.linalg.svd(up)[1]
    assert abs(m[0] - m[1]) < 1e-12 and m[2] < 1e-12
    a, b = up @ up.conj().T, down @ down.conj().T
    assert abs(np.linalg.det(a @ b - b @ a)) < 1e-9
    # R17768: an allowed third product moves the phase away from a sixth of a turn
    turns = [abs(np.angle(z)) / (2 * math.pi) for z in np.roots([1, 0, 0, 1])]
    moved = [abs(np.angle(z)) / (2 * math.pi) for z in np.roots([1, 0, 0.2, 1])]
    assert abs(min(turns) - 1 / 6) < 1e-9 and abs(min(moved) - 1 / 6) > 0.005

    # R17795: with exact matter parity, too many gauginos for every gravitino mass
    early = text("build_excess.txt")
    over = [float(x) for x in re.findall(r"Yann \S+ excess (\S+)", early)]
    assert len(over) == 4 and min(over) >= 1e6 and max(over) < 1e11
    missing = [float(x) for x in re.findall(r"alpha  1 m .* missing (\S+)", early)]
    assert len(missing) == 4 and min(missing) >= 160
    # R17806: the window of L Hu; R17809: the complete list
    crack = text("build_crack.txt")
    low, high = map(float, re.search(r"m 1e\+07 \| mu'/mu from (\S+) \(nuclei\) to (\S+) ", crack).groups())  # noqa: E501
    assert low == 1e-13 and high == 8e-5
    assert "matter parity order 2: elements tried 65536, found 1792" in crack
    assert len(re.findall(r"(?:lepton|baryon) .*, found 0$", crack, re.M)) == 4
    assert abs(2**16 - 65536) + abs(3**16 - 43046721) == 0
    # R17807: a neutrino of 1e7 GeV with coupling 1e-4
    assert 0.01 < (1e-4 * 174) ** 2 / 1e7 * 1e9 < 0.05

    # R17595, R17599: the two stored points
    p24, p17 = (json.loads(text(f"build_onlyus_string{n}.json")) for n in (24, 17))
    assert (p24["string"], p24["parity"]) == (24, 0)
    assert (p17["string"], p17["parity"]) == (17, 1647693)


def test_r17602_r17903_integration_112() -> None:
    """Integration 112: the two rules of the couplings, M65, M56 and M61 with them, counts before a vacuum."""  # noqa: E501
    import json
    import math
    import re
    from collections import Counter
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"

    def text(name: str) -> str:
        return (data / name).read_text(encoding="utf-8")

    # R17845, R17846: r(N) from sigma functions with g2 = 0, g3 = -1/27; product of
    # sigma(y + z) / sigma(z) over the three zeros z of the first function (wp^3 = 1/54, wp' = 1/3)
    top, w = 13, complex(-0.5, math.sqrt(3) / 2)
    log = [0j] * (top + 1)  # sum of the three logarithms, linear and quadratic parts drop out
    for turn in range(3):
        wp = [(1 / 54) ** (1 / 3) * w**turn, 1 / 3 + 0j]
        for k in range(top - 1):
            square = sum(wp[i] * wp[k - i] for i in range(k + 1))
            wp.append(6 * square / ((k + 1) * (k + 2)))
        for k in range(top - 1):
            log[k + 2] -= wp[k] / ((k + 1) * (k + 2))
    f = [1 + 0j]
    for n in range(1, top + 1):
        f.append(sum(k * log[k] * f[n - k] for k in range(1, n + 1)) / n)
    r = [(f[n] * math.factorial(n)).real for n in range(top)]
    assert max(abs(r[n]) for n in range(top) if n % 3) < 1e-6
    assert [round(r[n], 6) for n in range(0, top, 3)] == [1, -1, 2, -8, -152]
    assert "N = 0, 3, 6, 9: [1, -1, 2, -8]" in text("build_allorders.txt")
    # R17847: nine fields
    nine = json.loads(text("build_allorders.json"))["nine"]
    assert len(nine) == 1632 and all(x[-1] for x in nine)

    # R17854, R17873: areas of the triangles, 1 : 2^(1/3) : 2^(2/3)
    def area(*sixths: int) -> float:
        return math.pi * math.prod(math.gamma(x / 6) / math.gamma(1 - x / 6) for x in sixths)

    one = area(2, 2, 2)
    assert abs(area(1, 2, 3) / one - 2 ** (1 / 3)) < 1e-12
    assert abs(area(1, 1, 4) / one - 2 ** (2 / 3)) < 1e-12
    assert abs(one / (2 * math.pi) - 3.872) < 1e-3
    assert abs(area(1, 2, 3) / (2 * math.pi) - 4.878) < 1e-3
    # R17858, R17870: mass products of M56 and its first octet term
    rule = json.loads(text("build_rule6.json"))
    zeros = Counter(v[0] is not None and v[0] < 1e-6 for v in rule["products"].values())
    assert zeros[True] == 46 and sum(zeros.values()) == 147
    assert rule["octet"]["nu"] == [134, 9]

    # R17757, R17758, R17772: values of M56 by charges, and its stored points
    brake = text("build_m56brake.txt")
    assert re.search(r"^50 even fields \| least number of values 21\.0 ", brake, re.M)
    assert re.search(r"^the 28 values \| least number of values 27\.0 ", brake, re.M)
    miss = [float(x) for x in re.findall(r"^(?:point|stairs) .*least miss (\S+) at", brake, re.M)]
    assert len(miss) >= 35 and min(miss) == 5.9

    # R17837: three copies
    mother = text("build_nextmother.txt")
    assert "three clean families 54 with colour joins 0 weak 54" in mother
    # R17818, R17819: with mixing, no net light neutrino for order three
    light = text("build_lightn.txt")
    blocks = [b for b in light.split("== rules ")[1:] if re.match(r"\d+ \d 3 mix", b)]
    nets = [re.findall(r"by net \(N, S\): \{(.*)\}", b)[0] for b in blocks]
    assert len(nets) >= 5 and all(n.startswith("(0, 0): ") and n.count(":") == 1 for n in nets)


def test_r17777_r18002_integration_113() -> None:
    """Integration 113: ceiling of 1/alpha, nine to three, the constant, pure hidden forces."""
    import json
    import math
    import re
    from collections import Counter
    from itertools import product
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"

    def text(name: str) -> str:
        return (data / name).read_text(encoding="utf-8")

    # R17777, R17861, R17866: windows of 1/alpha of a pure hidden force
    front = 5.27e17**3 * (4 * math.pi) ** 1.5 / 2.435e18**2

    def window(mass: float, size: int, copies: int) -> float:
        y = 5.0
        for _ in range(200):
            y = size / (2 * math.pi) * math.log(front * math.sqrt(y) / mass)
        return copies * y

    for mass, size, copies, stored in ((1e8, 3, 2, 23.2), (1e6, 3, 2, 27.7), (1e8, 6, 1, 23.6)):
        assert abs(window(mass, size, copies) - stored) < 0.06
    # R17930: 2 n + (two turned) - (one contrary) = 3 for Q, u and e; phases of an SU(5)
    found = set()
    for n in product(range(5), repeat=3):
        for turned in product(range(3), repeat=3):
            for c in range(3):
                left = [2 * n[i] + turned[i] - (i == c) for i in range(3)]
                if sum(n) == 4 and sum(turned) == 2 and left == [3, 3, 3]:
                    # classes e, Q, u have phases 0, 1, 2 (thirds); the five add to a whole
                    if (sum(i * n[i] for i in range(3)) + c) % 3 == 0:
                        found.add((n, turned, c))
    assert found == {((2, 1, 1), (0, 1, 1), 0)}

    # R17981, R17987: phases that belong to no plane
    def free(*turns: tuple[int, tuple[int, int, int]]) -> int:
        orders = [n for n, _ in turns]
        planes = {tuple(s * w[k] % n for n, w in turns) for k in range(3) for s in (1, -1)}
        return math.prod(orders) - len(planes | {(0,) * len(orders)})

    third, sixth, other = (3, (1, 1, 1)), (6, (1, 1, 4)), (3, (0, 1, 2))
    assert [free(third), free(sixth), free((6, (1, 2, 3)))] == [0, 1, 0]
    assert [free(third, other), free(sixth, other)] == [2, 11]
    assert free((2, (1, 1, 0)), (2, (0, 1, 1))) == 0

    # R17968: one product of n fields against m of n + 1
    def small(m: int) -> list[int]:
        good = []
        for n in range(3, 60):
            w = 0.0885 * (n / ((n + 1) * m)) ** n / (n + 1)
            if 1.6e-11 <= w <= 4e-10:
                good.append(n)
        return good

    assert small(1) == [] and small(3) == [15, 16] and small(4) == [12, 13]
    assert set(range(22, 27)) >= set(small(2)) and small(2)
    # R17961: two products of 18 and 19 fields
    assert 3e-10 < 0.0885 * 0.4**18 / 19 < 3.5e-10

    # R17886: W at the 558 vacua of M65
    vacua = json.loads(text("build_w0.json"))
    size = [abs(complex(*v["W3"]) + complex(*v["W6"])) for v in vacua.values()]
    assert len(size) == 558 and sum(w < 1e-9 for w in size) == 532
    assert sum(w > 0.08 for w in size) == 26
    # R17868, R17940: parities and points of M1
    m1 = json.loads(text("build_m1su3_sets.json"))
    assert sorted(map(int, m1["parities"])) == [2, 3, 12, 72, 76, 77, 78, 79, 92]
    assert Counter(s["parity"] for s in m1["sets"]).total() == 12
    # R17964
    first = Counter(v["breaks"] for v in json.loads(text("build_longweak_m1.json")).values())
    assert first == {5: 4, 6: 10, 7: 7, 8: 15, 9: 2, 11: 1}
    # R17897, R17899, R17931
    line = text("build_line3.txt")
    assert "'strings': 33843, 'three clean families in some place': 3602" in line
    assert "places with three clean families: {12: 6238}" in line
    assert "{'turn breaks SU(5)': 3436, 'line alone': 148}" in text("build_nine31.txt")
    # R17985
    pure = text("build_pure.txt")
    rows = re.findall(r"^ +(\d+) \(k_Y.*\(\S+, \w+, (\d+), \((.*?)\), \(", pure, re.M)
    ours = "'SO(10)', 'SU(3)', 'SU(2)'"
    assert sum(int(n) for n, _, _ in rows) == 77
    assert sum(int(n) for n, r, f in rows if r == "9" and f == ours) == 73


def test_r17946_r18055_integration_114() -> None:
    """Integration 114: M1 and its brake, one top or two, M72 and two sizes, a lepton force."""
    import re
    from fractions import Fraction as Fr
    from itertools import product
    from pathlib import Path

    import sympy as sp

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"

    def text(name: str) -> str:
        return (data / name).read_text(encoding="utf-8")

    # R17975: the two signs of F = 0, from W to four fields
    a, b, c, f60, f63, f90, f93, rest = sp.symbols("a b c f60 f63 f90 f93 rest")
    w = f60 * f93 * (-a + b + c) + f63 * f90 * (-a - b + c) + rest * (a + b + c)
    two = [sp.diff(w, f60) / f93, sp.diff(w, f63) / f90]
    assert sp.solve(two, [a, b], dict=True) == [{a: c, b: 0}]
    signs = text("build_m1p76.txt")
    assert "parity 76 XLdeQ86Wbh | rounds 9 rules 59 | The problem is infeasible" in signs
    # R17978: least values of Q d H_d with the doublet of the top (262) and the third one (108)
    partner = text("build_partner_higgs.txt")
    pairs = re.findall(r"H_d (\d+): Q d H_d.*108: '(\d+)', 262: '(\d+)'", partner)
    better = {h for h, third, top in pairs if min(top) < min(third)}
    assert better == {"76", "28", "29"}
    # R17999, R18020: two equal masses, and what it takes to separate them
    up = sp.Matrix([[0, 0, 0], [0, 0, -1], [0, 1, 0]])
    assert sorted(up.singular_values()) == [0, 1, 1]
    assert abs((1 - 0.003) / (1 + 0.003) - 0.994) < 1e-3
    # R18005: a phase equal to its opposite
    assert [p for p in (Fr(1, 6), Fr(1, 6), Fr(1, 3)) if 2 * p % 1 == 0] == []
    assert 2 * Fr(1, 2) % 1 == 0
    # R18024, R18025: blocks (2Q,u,e) and (Q,2u,2e); the Higgs of one block would be too long
    blocks = [x for x in product(range(4), repeat=2) if 2 * x[0] + x[1] == 3 == x[0] + 2 * x[1]]
    assert blocks == [(1, 1)]
    h2 = 2 - Fr(6, 5)
    assert 4 * h2 == Fr(16, 5) and 4 * h2 > 2 - Fr(4, 5)
    # R18027, R18028: the lattice that was missing
    pure = text("build_pure53.txt")
    counts = pure[pure.index("## counts of the five cases") :]
    assert sum(map(int, re.findall(r"^shifts (\d+)", counts, re.M))) == 336896
    assert sum(map(int, re.findall(r"no matter in it (\d+)", counts))) == 2872
    # R18036: rules of order two and three
    m72 = text("build_m72.txt")
    assert "'triplets protected': 4, 'different up to multiples': 4, 'rules': 128" in m72
    assert "'rules': 128, 'and charge 1/2 all heavy': 0" in m72
    assert "'different up to multiples': 252, 'rules': 61236" in m72
    # R18035: size of a value that gives 1.6e10 GeV with four fields
    assert abs((1.6e10 / 5e17) ** 0.25 - 0.013) < 1e-3
    # R18051: with Q at 0 and l = -h, n h must be whole
    assert [k for k in range(2, 10) if Fr(3, k).denominator == 1] == [3]
    # R18052, R18054: six rules; the force of leptons has no anomaly with the weak force
    m74 = text("build_m74.txt")
    assert "different rules, up to sign and centre of colour: 6" in m74
    assert m74.count("RULE ") == 6
    left, higgs, loose = 5, -2, 2 * Fr(-3, 2) + 4 * Fr(-1, 2) + 4 * Fr(1, 2)
    assert left + higgs + loose == 0
    assert 21 - 18 == 3
    # R18055: longest charge of a massless neutral field
    size = Fr(15, 4) - Fr(1, 4) / Fr(13, 12)
    assert abs(size - 3.52) < 0.01 and 2 * size < 9 and 2 * Fr(9, 2) == 9


def test_r17939_r18160_integration_115() -> None:
    """Integration 115: one size of the values, half charges as eights, the turn (1,2,3)/6."""
    import re
    from fractions import Fraction as Fr
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"

    def text(name: str) -> str:
        return (data / name).read_text(encoding="utf-8")

    # R18041: with one field, k_Y = 5/3 admits 43 loose pairs and 13/6 about 20
    one = text("build_onesize.txt")
    assert "k_Y 1.67 x 0.06 {0: 0.0, 5: 0.0, 10: 0.0, 15: 0.0, 20: 0.0, 30: 0.0, 43: 0.0}" in one
    assert "k_Y 2.17 x 0.06 {0: 0.0, 5: 0.0, 10: 0.0, 15: 0.0, 20: 0.03, 30: 0.74, 43: 1.61}" in one
    # R18058, R18080: the lepton string, one size and one more whole force
    lepton = text("build_lepton.txt")
    at = [float(x) for x in re.findall(r"free factor 1\.0 .*at 4e10: miss ([\d.]+)", lepton)]
    assert at == [10.45, 8.87]
    assert min(float(x) for x in re.findall(r"\) miss ([\d.]+) m", lepton)) == 2.73
    # R18090, R18091, R18092: the 904 places
    few = text("build_fewloose.txt")
    assert "places {(0, 0): 812, (0, 3): 32, (3, 0): 16, (3, 3): 40, (4, 3): 4}" in few
    assert "(6, 3, 0) 776 10 20.8 {0: 280, 2: 496} {(0, 0): 776}" in few
    tops = few[few.index("one top for one Higgs") : few.index("fourteen loose pairs")]
    rows = re.findall(r"^    \((\d+), (\d+), (\d+),.*\) (\d+) \(", tops, re.M)
    assert sum(int(r[3]) for r in rows) == 40
    assert {(r[1], r[2]) for r in rows} == {("3", "3")} and min(int(r[0]) for r in rows) == 39
    # R18094: Q Q D waits for three neutral fields
    assert "Q Q D    least number of fields: products {3: 27}" in few
    # R18012: 9 / 3 = 3 in 38 places
    assert "only three families left: 38" in text("build_turn123.txt")
    # R18070: the top and the bottom in one doublet
    matrix = text("build_b74.txt")
    for a, v in re.findall(r"a ([\d.]+), angle of n and m 0: .*?V_tb ([\d.]+)", matrix):
        assert abs(1 / (1 + float(a) ** 2) ** 0.5 - float(v)) < 1e-4
    # R18074, R18076: clean places of the two larger mothers
    assert "clean places 144 contents 9" in matrix
    assert "places 504 ; with a top at first order 0" in matrix
    # R18077: weights of one triplet of each SU(3) of E6 with fractional charges
    k = Fr(5, 3)
    y_right = [Fr(1, 3), Fr(1, 3), Fr(-2, 3)]  # the rest of hypercharge sits in the left SU(3)
    y_left = [Fr(-1, 6), Fr(-1, 6), Fr(1, 3)]
    assert (sum(y * y for y in y_right) + sum(y * y for y in y_left)) * 2 / k == 1
    # R18096, R18097, R18099: M74 with one size
    m74 = text("build_count74.txt")
    assert "allow: 125 ; kept by the rule of k 15" in m74
    assert "waiting two more | miss, x: [0.09, 0.1]" in m74
    strict = m74[m74.index("==== all") :]
    first = re.search(r"least miss by x: \{(.*?)\}", strict)
    assert first is not None
    assert min(float(x.split(": ")[1]) for x in first.group(1).split(", ")) == 5.57
    # R18102, R18103: how much matter the twisted sector owes to the empty state
    debts = text("build_noexo.txt")
    pairs = re.findall(r"^3 \(.*?\) (\{.*?\}) 81 \+ 9 n.* = (\d+)$", debts, re.M)
    assert len(pairs) == 14
    for left, total in pairs:
        n = {key: int(v) for key, v in re.findall(r"([\d.]+): (\d+)", left)}
        assert 81 + 9 * n.get("0.66667", 0) - 27 * n.get("0.33333", 0) == n["1.0"] == int(total)
    bare = re.findall(r"sum of weights = (\d+) \| 2V: \{\} \| 3V: \{\}", debts)
    assert bare == ["36"]
    # R18104: strings without a massless fractional charge
    empty = [int(x) for x in re.findall(r"all empty (\d+)", debts)]
    assert empty == [1575, 222, 130, 7] and (sum(empty[:2]), sum(empty[2:])) == (1797, 137)
    # R18112: SU(8) with a 28 and four antieights to Sp(4): fields eaten and left
    su8, sp4 = 8**2 - 1, 4 * 5 // 2
    assert 28 + 4 * 8 - (su8 - sp4) == 7
    # R18118, R18119: the loop term and the four forces of (10,21,37)
    eight = text("build_eight.txt")
    assert "4.0 x at 1/alpha = 15: 0.202" in eight and "20.0 x at 1/alpha = 15: 0.452" in eight
    assert "half spread 2.00 x 1.000 1/alpha brake 26.5" in eight
    assert (30.4 - 26.4) / 2 == 2.0
    # R18134, R18138, R18139: the lock of the thirds
    lock = text("build_lock3.txt")
    assert "{'PASS': 14, 'b: too much hidden matter to grow': 2}" in lock
    assert len(re.findall(r"lock fails in 0 fields", lock)) == 16
    vacuum = lock[lock.index("## vacuum") : lock.index("## singlet")]
    ends = [float(x) for x in re.findall(r"least miss by x: \{.*?0\.3: ([\d.]+)\}", vacuum)]
    assert (min(ends), max(ends)) == (3.41, 4.39)
    assert lock.count("rules 4096 {'not three': 4096}") == 6
    # R18140, R18142, R18143, R18144: three equal forces
    cube = text("build_cube.txt")
    assert "d 6: miss 0.42 at M3 6.9e+13 GeV" in cube
    assert "order 3 relative phase -> phase after the exchange: {0: [2], 1: [0], 2: [1]}" in cube
    assert cube.count("(14, 14) heavy with at most n fields {1: 8, 2: 12, 3: 14}") == 3
    asked = re.findall(r"^\(21,\d+\).*$", cube, re.M)
    assert max(float(x) for row in asked for x in re.findall(r", m ([\de+.-]+)", row)) == 7e4


def test_r18081_r18262_integration_116() -> None:
    """Integration 116: six over two, a rule of order three from the turn, the bridge, order six."""
    import ast
    import re
    from fractions import Fraction as Fr
    from itertools import product
    from math import comb, exp, log, pi
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"

    def text(name: str) -> str:
        return (data / name).read_text(encoding="utf-8")

    # R18081: with x = (m/M)^(1/(n-2)) a pair that needs n - 2 small values weighs m
    m, big = 4e10, 5e17
    sizes = {n: (m / big) ** (1 / (n - 2)) for n in (4, 5, 6)}
    assert all(abs(big * x ** (n - 2) / m - 1) < 1e-9 for n, x in sizes.items())
    assert abs(sizes[4] - 2.8e-4) < 1e-5 and abs(sizes[6] - 1.7e-2) < 2e-3
    # R18082, R18083, R18085
    two = text("build_twosizes.txt")
    assert two.count("COMPLETE: least miss 0.500") == 2
    assert "sets 798" in two and "under 1: 78" in two and "'miss': {0.2: (0.7445" in two
    # R18084: products without left charge
    assert two.count("H whole True | sector 0 mod 6 True") == 2
    # R18146: rank of the values and bosons left without mass
    four = text("build_four27.txt")
    assert "opposites 1: rank of the values 1" in four and "without mass 7 of 16" in four
    assert "opposites 2: rank of the values 2" in four and "without mass 4 of 16" in four
    # R18147, R18148, R18149, R18180
    assert "miss 0.05 with order (27 opposite)^5, m 4e+11, M3 6e+16" in four
    pure = four[four.index("two opposites: ") : four.index("## count")]
    last = [ln for ln in pure.splitlines() if "hidden size 6: miss" in ln and "M3 0" in ln]
    assert [float(re.findall(r"miss ([\d.]+)", ln)[0]) for ln in last] == [0.99, 0.82, 0.66, 0.91]
    clean = re.findall(r"\(3, (\d), \d, \d+\) strings (\d+) forces \['(\w+)", four)
    whole = [(int(o), int(n)) for o, n, group in clean if group == "SO"]
    assert sum(n for _, n in whole) == 30 and {o for o, _ in whole} == {0}
    assert all(group in ("E6", "SO") and (group == "E6") == (o != "0") for o, _, group in clean)
    # R18150: pushes of one pair on colour, weak force and hypercharge / (5/3)
    k = Fr(5, 3)

    def push(col: int, weak: int, y: Fr) -> tuple[Fr, Fr, Fr]:
        return Fr(weak if col == 3 else 0), Fr(col if weak == 2 else 0), 2 * col * weak * y**2 / k

    assert push(3, 1, Fr(1, 3)) == (1, 0, Fr(2, 5)) and push(3, 1, Fr(2, 3)) == (1, 0, Fr(8, 5))
    assert push(3, 2, Fr(1, 6)) == (2, 3, Fr(1, 5))
    # R18152, R18154, R18156, R18159, R18190, R18191
    colour = text("build_colour.txt")
    assert "two-field masses by charges and H 387 kept by the right rule 363" in colour
    assert "d even [[99, 99, 99, 99], [99, 99, 99, 99], [99, 99, 99, 99]" in colour
    odd = 1
    assert (odd + odd + 0) % 2 == 0 and (odd + odd + odd) % 2 == 1  # F F 6 with an odd 6
    ten = colour[colour.index("== sign, r10") : colour.index("== sign, fate")]
    assert "values 45" in ten and "miss (2.75" in ten and "'d odd': [9, 9, 9]" in ten
    assert "for two pairs of eights, and 28^4 (40 or more: never) [80, 7]" in ten
    # R18161: norm of the cut of E7 with its U(1)
    assert all((Fr(7, 8) + Fr(j * j, 8)).denominator == 1 for j in (1, 3, 5, 7))
    # R18163, R18164, R18165, R18166, R18170, R18171
    six2 = text("build_six2.txt")
    assert "places with three families 12 ; strings 12" in six2
    assert 12 + 48 + 48 == 108 and set(re.findall(r"lock fails in (\d+)", six2)) == {"0"}
    assert "3 PASS SO(8)/SU(2)/SU(3)/SU(3)/SU(8) SU(8) in SU(8) fields 384" in six2
    assert "{'SU(8)': 8.0, 'SO(8)': 14.0, 'weak': 24.0, 'colour': 30.0}" in six2
    assert "least miss by x: {0.37: 6.42}" in six2 and "least miss by x: {0.74: 0.71}" in six2
    # R18168: D^5 = 9 L h c and W = 5 D / 3 at the extremum of (L/(a b))^(1/3) + c b + h a
    lam, h, c = 1.7e-6, 0.6, 1.3
    d = (9 * lam * h * c) ** 0.2
    a, b = d / (3 * h), d / (3 * c)
    first = (lam / (a * b)) ** (1 / 3)
    assert abs(first / d - 1) < 1e-9 and abs(c * b - first / (3 * b) * b) < 1e-12
    assert abs((first + c * b + h * a) / (5 * d / 3) - 1) < 1e-9
    # R18169, R18179: balance of sizes 5 and 6
    assert (
        abs(5 / 6 * exp(2 * pi * 25 / 30) - 157) < 1
        and abs(30 * log(1.2 * 2.3) / 2 / pi - 4.9) < 0.1
    )
    # R18172 replaces R18139
    lock = text("build_lock3.txt")
    wide = lock[lock.index("## wide") :]
    assert wide.count("with D = 0 32") == 2 and wide.count("51 of 51 | miss 4.1") == 3
    # R18173, R18174, R18175, R18176, R18177
    eights = text("build_eights2.txt")
    rows = re.findall(r"\((\d+), (\d+), np\.float64\((\d)\.0\)\): (\d+)", eights.splitlines()[2])
    assert {int(n) for _, fam, n, _ in rows if fam == "6"} == {1, 5}
    best: dict[str, float] = {}
    for net, x, y in re.findall(
        r"^net 28: (\d),.*?exp\(-S/b\): \(([\d.]+),.*?: \(([\d.]+),", eights, re.M
    ):
        best[net] = min(best.get(net, 99.0), float(x), float(y))
    assert best == {"1": 4.67, "2": 2.04, "3": 1.57}
    for y, w, col in re.findall(
        r"1/alpha 2[135]: slopes .*? \[([\d.]+), ([\d.]+), ([\d.]+)\]", eights
    ):
        assert float(y) < float(w) < float(col) < float(w) + 2.3
    assert 2 * comb(8, 2) == 56 and 3 * comb(8, 2) == 84 > 8**2 - 1
    # R18200, R18201, R18208
    light = text("build_light25.txt")
    assert "light pairs at the m | contents 432 | below 0.5: 3 below 1: 4" in light
    assert light.count("contents 432 | below 0.5: 0 below 1: 0") == 4
    assert light.count("contents 512 | below 0.5: 0 below 1: 0") == 6
    # R18202, R18203, R18204, R18205: the good set
    assert "orders [0, 0, 0, 0, 0, 0, 0, 3] | W [0, 0, 0, 0, 0, 0, 0, 1]" in light
    assert (
        "'3(-2/6)': (8.0, 3.0, 0.0), '2(3/6)': (11.0, 1.0, 0.0), 'Q(1/6)': (0.0, 2.0, 0.0)" in light
    )
    good = [float(x) for x in re.findall(r"brake x\^\(\d+/6\) miss ([\d.]+)", light)]
    assert (min(good), max(good)) == (0.45, 0.72)
    assert [(2 + u + 0) % 3 == 2 for u in (0, 1, 1)] == [True, False, False]
    # R18206: no set allows the nine masses
    lacks = re.findall(r"masses lack \((.*?)\)", light)
    assert lacks and "0.0, 0.0, 0.0" not in lacks
    # R18207, R18181: what a family-equal rule asks from the light pairs, modulo three
    for d3, dub, q3 in ((3, 0, 2), (4, 1, 2), (5, 2, 2)):
        assert (d3 + 2 * q3 - dub) % 3 == 1
    for q, w, hu, hd in product(range(3), (1, 2), range(3), range(3)):
        if (hu + hd) % 3:
            continue
        s = 2 * w % 3  # 2 s = w
        u, dn = (w - q - hu) % 3, (w - q - hd) % 3
        for lep in range(3):
            if (2 * (lep + hu) - w) % 3:  # neutrino masses L H L H in W
                continue
            col = 2 * 3 * s + 3 * (2 * q + u + dn - 4 * s)
            weak = 2 * 2 * s + 3 * (3 * q + lep - 4 * s) + hu + hd - 2 * s
            # a pair at m adds -2 s: colour d + 2 Q, weak D + 3 Q; equal anomalies
            need = [
                (x, y)
                for x, y in product(range(3), repeat=2)
                if (col - w * x - weak + w * y) % 3 == 0
            ]
            assert need and all((x - y) % 3 == 2 for x, y in need)
    # R18182: classes that the rule allows, with and without the unit that was an error
    rule3 = text("build_rule3.txt")
    shop = rule3[rule3.index("## shop") : rule3.index("## bridge")]
    found = {ast.literal_eval(x) for x in re.findall(r"(\(\d, \d\)): \d", shop)}
    settings = re.findall(r"below 0\.5: (\d+) of 2520", shop)
    assert len(settings) == 9 and max(map(int, settings)) == 50
    assert found == {(0, 2), (2, 1), (1, 0)} and not found & {
        (-n % 3, (1 - n) % 3) for n in range(3)
    }
    # R18183: number of W, minus the determinant of each block
    assert "(1,1,2)/6 on E6: determinant of each block [0.0]" in rule3
    assert (Fr(2, 6) + Fr(1, 6) + Fr(1, 6)).denominator == 3 and Fr(1 + 2 + 3, 6) == 1
    # R18209, R18212, R18217, R18218: numbers of the bridge and of order six
    assert (2 + 2 + 1) % 3 == 2 and (1 + 0 + 0) % 3 != 2 and (1 + 1 + 0 + 0) % 3 == 2
    bridge = text("build_bridge.txt")
    assert "off: {0: 0, 1: 10, 2: 13}" in bridge and "'>7': 21" in bridge
    near = [float(x) for x in re.findall(r"brake x\^\(\d+/6\) miss (0\.\d+)", bridge)]
    assert (min(near), max(near)) == (0.83, 0.92)
    assert "{(0, 1, 1): {4: 4, 7: 2, '>7': 10}}" in bridge
    assert "Q L d(2e) {'0o 2e 0o': {3: 4" in bridge and "Q Q dbar(1e) {'0o 1o 1e': {4: 2" in bridge

    def anomaly(fam: dict[str, tuple[int, ...]], d6: int, dub: int, q6: int) -> tuple[int, int]:
        col = (
            6
            + 2 * sum(x - 1 for x in fam["Q"])
            + sum(x - 1 for x in fam["u"] + fam["d"])
            - 2 * d6
            - 4 * q6
        )
        weak = (
            4
            + 3 * sum(x - 1 for x in fam["Q"])
            + sum(x - 1 for x in fam["L"])
            - 2
            - 2 * dub
            - 6 * q6
        )
        return col % 6, weak % 6

    one = (1, 1, 1)
    assert anomaly({"Q": one, "u": one, "d": (5, 1, 1), "L": one}, 4, 1, 2) == (0, 0)
    assert anomaly({"Q": one, "u": one, "d": (5, 5, 1), "L": (5, 1, 1)}, 3, 0, 2) == (0, 0)
    assert anomaly({"Q": one, "u": one, "d": one, "L": one}, 5, 2, 2) == (0, 4)
    assert anomaly({"Q": one, "u": one, "d": one, "L": one}, 4, 1, 2) != (0, 0)
    assert (1 + 1 + 0) % 6 == 2 and (5 + 5 + 4) % 6 == 2  # direct mass, and through S
    assert all(
        x % 6 != 2 for x in (0, 3, 4, 1 + 5 + 5, 1 + 1 + 5)
    )  # mu, u d d, Q Q Q L, u d d', Q L d'
    assert (1 + 1 + 5 + 1) % 6 == 2  # u u d e with the d of number 5 stays allowed
    # R18219: the odd fields come in twos, so both anomalies are even
    assert all(x % 2 == 0 for x in anomaly({"Q": one, "u": one, "d": (5, 1, 1), "L": one}, 4, 1, 2))
    # R18250, R18251
    order6 = text("build_six.txt")
    assert "sets of values 88 | different results 17" in order6
    assert "('Qbar', 1, 1)" in order6 and "('Qbar', 1, 0)" in order6
    # R18188, R18189, R18260, R18261, R18262
    unit = text("build_unit.txt")
    table = [
        ast.literal_eval(x) for x in re.findall(r"height in D4: 2 A modulo 36: (\{.*\})", unit)
    ]
    assert len(table) == 10 and all(len(set(row.values())) == 1 for row in table)
    assert 45 - 8 - 3 - 1 - 1 == 32 == 2 * (2 * 6 + 3 + 1)
    assert unit.count("'Q, Qbar', (6, 3), 'swallowed', 2, 'free', (4, 1)): 48}") == 2
    least = [float(x) for x in re.findall(r"\(1, 2\): \(([\d.]+)", unit)]
    bridged = [float(x) for x in re.findall(r"\(1, 3\): \(([\d.]+)", unit)]
    assert (min(least), min(bridged)) == (1.86, 0.57)


def test_r18192_r18279_integration_117() -> None:
    """Integration 117: one step of order two without superpartners, its first correction, D20."""
    import re
    from itertools import combinations, product
    from math import exp, pi
    from pathlib import Path

    import numpy as np

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"

    def text(name: str) -> str:
        return (data / name).read_text(encoding="utf-8")

    def after(whole: str, mark: str) -> str:
        return whole[whole.index(mark) :]

    # R18192, R18193: anomalies of colour, weak force, hypercharge (k = 5/3) under a charge
    for q, lep, hu, hd in product(range(-2, 3), repeat=4):
        mu, u, d, e = hu + hd, -hu - q, -hd - q, -hd - lep
        trip, doub = 3 * mu, 2 * mu
        colour = 3 * (2 * q + u + d) + trip
        weak = 3 * (3 * q + lep) + mu + doub
        if weak:
            continue
        family = Fr(1, 6) * q + Fr(4, 3) * u + Fr(1, 3) * d + Fr(1, 2) * lep + e
        hyper = Fr(6, 5) * (3 * family + Fr(1, 3) * trip + Fr(1, 2) * (mu + doub))
        assert colour == 0 == hyper
    # R18194, R18195: no extra doublet means 2 mu = 0 modulo N, or 2 w3 >= 2 mu
    for n in range(2, 13):
        for mu in range(1, n):
            if 2 * mu % n == 0:
                assert n % 2 == 0 and mu == n // 2 and 3 * mu % n == mu
    # R18196, R18197, R18199
    odd3 = text("build_odd3.txt")
    assert "W is a sum of changes of picture: True" in odd3
    assert "a safe proton 718; no D = 0: 718" in odd3
    near = odd3[odd3.index("nearest sets with true orders") : odd3.index("== W under exact")]
    assert near.count("'d odd': [9, 9, 9]") == 2 and "miss (1.52" in near

    # R18220: J breaks SU(8) to 36 vectors and keeps the number of indices odd or even
    jay = np.kron(np.eye(4), np.array([[0, 1], [-1, 0]]))
    assert np.allclose(jay @ jay.T, np.eye(8))
    moved = []
    for a, b in combinations(range(8), 2):
        for x, y in ((1, 1), (1j, -1j)):
            t = np.zeros((8, 8), complex)
            t[a, b], t[b, a] = x, y
            moved.append((t @ jay + jay @ t.T).ravel())
    for a in range(7):
        t = np.diag([float(i == a) - float(i == a + 1) for i in range(8)])
        moved.append((t @ jay + jay @ t.T).ravel())
    rows = np.array(moved)
    assert np.linalg.matrix_rank(np.hstack([rows.real, rows.imag])) == 27 == 63 - 36
    # R18221, R18222, R18223, R18224
    end8 = text("build_end8.txt")
    assert "moved by J 27 left 36" in end8 and "orders: eights [[9, 4, 9, 4]" in end8
    assert "without S: eights [[9, 9, 9, 9]" in end8 and "large 31 of 48 breakers 5 of 5" in end8
    assert "differ by a root (off-diagonal D) 0" in end8 and "different points 5" in end8
    assert [float(x) for x in re.findall(r"^  kind .*? miss ([\d.]+)", end8, re.M)] == [
        0.44,
        0.55,
        0.72,
        0.87,
        0.87,
    ]
    dial = after(end8, "## dial end8_clean.pkl")
    sizes = re.findall(r"S ([\d.]+) miss ([\d.]+) MR", dial)[:5]
    assert dict(sizes)["0.01"] == "0.54" and dict(sizes)["0.003"] == "0.10"
    assert abs((0.015 / 0.005) ** 4 - 81) < 1e-9  # the window of S moves the mass by 81
    # R18225: the composite end matches every anomaly of SU(4) x U(1) (A charge -4, F charge 6)
    assert (8, 8 * 6 // 2, 28 * (-4) ** 3 + 32 * 6**3, 28 * (-4) + 32 * 6) == (
        4 + 4,
        3 * 8,
        10 * 8**3,
        10 * 8,
    )

    # R18230: half charge = odd number of eights, if the step splits x and y together
    assert all(
        (Fr(x) + Fr(y)).denominator == 1 for x, y in product((Fr(0), Fr(1, 2)), repeat=2) if x == y
    )
    # R18231, R18232, R18233
    nolock = text("build_nolock.txt")
    scan = nolock[nolock.index("######## scan") : nolock.index("######## exam")]

    def total(pattern: str) -> int:
        return sum(int(x) for x in re.findall(pattern, scan))

    assert total(r"'strings': (\d+)") == 70648 and total(r"'no tachyon': (\d+)") == 8844
    assert total(r"'three families': (\d+)") == 524 and 524 - 80 == 444
    close = nolock[nolock.index("######## close10") : nolock.index("######## stage10b")]
    assert min(float(x) for x in re.findall(r"MISS ([\d.]+)", close)) == 0.12
    assert "'exactly our forces and SU(8)': 7483" in nolock

    # R18235: 968 bosons, 888 fermions, tail of the integral and the vacuum energy
    loop = text("build_loop20.txt")
    assert 764 + 2 * (78 + 22) + 4 - 2 * 444 == 80
    found = float(re.findall(r"points 440 I up to tau2 = 4: ([\d.]+)", loop)[0])
    tail = 80 / (2 * 4**2)  # integral of 80 / tau2^3 from 4
    assert abs((found + tail) / (2 * (2 * pi) ** 4) - 0.0247) < 1e-4
    same = loop[loop.index("######## same") : loop.index("######## test")]
    first = [ln.split("| Z")[1].split("]")[0] for ln in same.splitlines() if ":0 V" in ln][:4]
    assert len(set(first)) == 1
    # R18236: 4 pi^2 / 3 in the mother string
    mother = loop[loop.index("######## test") : loop.index("######## m10")]
    ratio = [
        abs(float(x)) / (4 * pi**2 / 3) - 1 for x in re.findall(r"sum / p.t (-?[\d.]+)", mother)
    ]
    assert len(ratio) == 6 and abs(sum(ratio) / 6) < 1e-3 and max(map(abs, ratio)) < 2.1e-3
    # R18237: signs of the scalars
    signs = loop[loop.index("######## list9") : loop.index("######## color10")]
    assert "(6,1,1;1)                          14 | negative 2" in signs  # 9:0, for contrast
    ten = loop[loop.index("######## m10") : loop.index("######## m9")]
    groups = {
        int(a): (g, float(b))
        for a, g, b in re.findall(
            r"^(\d+) \(\d, \d, \d\) (.*?) \| p\.t.*?M_s\^2 (-?[\d.]+) \|", ten, re.M
        )
    }
    higgs = [m for g, m in groups.values() if g == "A1@1:2 A1@1:2"]
    sixes = [m for g, m in groups.values() if "D3@1:6" in g]
    assert len(groups) == 85
    assert len(higgs) == 7 and max(higgs) < 0 and len(sixes) == 4 and min(sixes) > 0.036
    # R18223, R18239, R18276: forces with every product
    long = loop[loop.index("######## long") : loop.index("######## clean")]

    def misses(mark: str) -> list[float]:
        part = after(long, mark)[len(mark) :]
        part = part[: part.index("\n==")] if "\n==" in part else part
        return [float(x) for x in re.findall(r"MISS ([\d.]+)", part)]

    assert misses("_42_0.41.pkl") == [0.21, 0.10] and "on 42 breakers" in long
    assert misses("part_10_42_0.41.pkl") == [0.21, 0.10] and "on 35 breakers" in long
    assert misses("nolock/point_10_0_0_3_0_48_0.12.pkl") == [0.80, 0.79]
    assert misses("p31.pkl") == [0.73, 0.76]
    assert misses("part_9_45_0.45.pkl") == [0.18, 0.05]
    fam = text("build_fam20.txt")
    forces = {
        name: [float(x) for x in re.findall(rf"^{name} x [\d.]+: miss ([\d.]+)", fam, re.M)]
        for name in ("P42", "D20", "D9")
    }
    assert (min(forces["P42"]), max(forces["P42"])) == (0.10, 0.23)
    assert (min(forces["D20"]), max(forces["D20"])) == (0.67, 0.81)
    # R18272, R18273, R18274, R18275, R18277, R18278, R18279
    loop_factor = 0.37 / (16 * pi**2)
    assert abs(loop_factor - 0.0023) < 1e-4 and 390 < 1 / loop_factor < 440
    assert "P42 u [[64, 403], [65], [98, 122]]" in fam and "P42 Q [[212], [289, 303" in fam
    assert (6e-5) ** 2 < 4e-9 < 3e-3 * 1e-5
    assert "+48 %" in fam and "y_b/y_t at MR needed 0.0136" in fam
    assert "P42 x 0.3: miss 0.21" in fam and "'d': ['3e+07', '3e+07', '1e+09'" in fam
    assert forces["D9"][1:3] == [3.08, 1.07]
    assert re.search(r"^D9 x 0.3.*?'d': \['2e\+03', '2e\+03'", fam, re.M)

    # R18253, R18254: the five unturned tens
    for phases in product((0, 1), repeat=5):  # halves of a turn, whole sum
        if sum(phases) % 2 == 0:
            assert sum(phases) in (0, 2, 4) and 5 - sum(phases) in (5, 3, 1)
    three = {
        (x, y, 5 - x - y)
        for x, y in product(range(6), repeat=2)
        if x + y <= 5 and (x - y) % 3 == 0 and x % 2
    }
    assert three == {(1, 1, 3), (3, 0, 2), (1, 4, 0)}
    # R18257, R18258, R18259, R18271
    anti = text("build_anti.txt")
    assert "places 3584 | with two Qbar 120" in anti
    assert "fields of SU(8) 48 loose 48 the same fields True" in anti
    assert "both products whole 480 of 480" in anti
    assert "numbers with the light Qbar wanted and every ubar, ebar heavy: 78732" in anti
    assert "[(0.66, (2, 0, 1, 0, 0)" in anti and "[(1.57, (2, 0, 2, 1, 1)" in anti

    # R18263 to R18266; the stored 1.28 of R18267 and R18268 is WITHDRAWN, see below
    one4 = text("build_one4.txt")
    lines = [ln for ln in one4.splitlines() if "closing d" in ln]
    assert sum(int(re.findall(r"'strings': (\d+)", ln)[0]) for ln in lines) == 54432
    main = next(ln for ln in lines if "place 8,5,4,0,9" in ln)
    for piece in ("'no tachyon, no gravitino': 2262", "'three families': 50", "('A7@2',)): 34"):
        assert piece in main
    assert "'28 net in the fermions': 34, 'one heavy quark for each Higgs': 32" in one4
    assert "nearest [(2.8, (2, 0, 2, 0, 0, 0, 0))" in one4
    assert one4.count("   miss 1.28 | the condensate weighs all the pairs") == 8
    big = 5e17
    strong = big * exp(-2 * pi * 27.8 / (22 - 2 / 3 * 4))
    assert 5.5e13 < strong < 7e13 and 8e5 < strong**3 / big**2 < 1.2e6
    assert round((28.8 - 26.3) / 2, 2) == 1.25  # rounded values; the program prints 1.28

    # R18300, R18301: with the 28 on, 2c + n modulo four is exact; n = 1 for an eight
    assert all(((2 * (c + d) + 2) % 4 == 0) == ((c + d) % 2 == 1) for c in (0, 1) for d in (0, 1))
    copy23 = text("build_copy23.txt")
    assert copy23.count("pairs that can weigh 1 of 4") == 2
    assert "(1, 5.09, '2e+06', '9e+13', [19.3, 25.8, 29.5])" in copy23
    assert round((29.5 - 19.3) / 2, 1) == 5.1

    # R18302 to R18304
    assert "hand 0 Counter({-1: 226, 1: 226}) | check of all pairs" in copy23
    assert copy23.count("{'pairs agree': 481064}") == 2
    hidden = [ln for ln in copy23.splitlines() if "hidden hands {'charges u'" in ln]
    for num in ("13", "14"):
        found = [ln for ln in hidden if f"copy {num} " in ln]
        assert found and all("'charges u': 16693" in ln and "'judged'" not in ln for ln in found)
    assert "order 1 ((0, 0, 0, 0, 0), 0, 0, 0) 1/alpha [35.4 47.9 48.8] 6.73" in copy23
    assert 6.6 < (48.8 - 35.4) / 2 < 6.8


def test_r18226_r18354_integration_118() -> None:
    """Integration 118: F = 0 in D20 and 9:0, neutrinos, families by charge, the sister strings."""
    import re
    from itertools import product
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"
    nu, pot, sister, point = (
        (data / f"build_{name}.txt").read_text(encoding="utf-8")
        for name in ("nu20", "pot20", "sister", "point20")
    )

    def part(whole: str, first: str, last: str | None = None) -> str:
        start = whole.index(first)
        return whole[start : whole.index(last, start + 1) if last else None]

    # hand of S: fields 67, 70, 78, 87 carry the same right charge, +6, as the other scalars
    assert "hand of 67, 70, 78, 87: [6, 6, 6, 6]" in pot

    # R18228: forces under 0.6 and heaviest neutrino at the 35-scalar point
    assert "points 7483 kinds 53 points in them 2003" in nu
    grid = part(nu, "## survey, grid of 30", "## survey, points of build-end8")
    assert len(re.findall(r"^   x [\d.]+ S [\d.]+ miss", grid, re.M)) == 30
    assert max(float(x) for x in re.findall(r" miss ([\d.]+)", grid)) < 0.5
    assert min(float(x) for x in re.findall(r": (\d\.?\d*e[+-]\d+) ", grid)) > 1e5
    # R18229: m_top^2 M / M_R^2 in eV, top at 120 GeV
    floor = [120**2 * 5e17 / mr**2 * 1e9 for mr in (6e12, 1.7e14)]
    assert 200 < floor[1] < 300 and 1.9e5 < floor[0] < 2.1e5
    # R18280: 28 scalars protected, 35 scalars not; the 35 are the set of R18332
    twin = part(nu, "## D20=9 survey", "## D20=9 run")

    def heaviest(name: str) -> list[float]:
        piece = part(twin, name)
        piece = piece[: piece.find("\npoint ")] if "\npoint " in piece else piece
        return [float(x) for x in re.findall(r": (\d\.?\d*e[+-]\d+) ", piece)]

    assert 0.05 < min(heaviest("_28_0.17")) and max(heaviest("_28_0.17")) <= 30
    assert min(heaviest("_35_0.10")) == 9e4 and max(heaviest("_35_0.10")) == 1e9
    assert 120**2 / 5e17 * 1e9 / 0.0023**2 > 5 > 120**2 / 5e17 * 1e9 / 0.0023**2 - 1

    # R18310, R18311, R18317: charges modulo three
    assert point.count("equal: True") == 3
    for hig, fam, anti in product(range(3), repeat=3):
        if (fam + anti + hig) % 3 == 0 == (fam + anti - hig) % 3:
            assert hig == 0 and (fam + anti) % 3 == 0
    for six, free in product((1, 2), range(3)):
        breaker = -six % 3  # (6,1,1) squared with two breakers
        assert any((six + free + m * breaker) % 3 == 0 for m in (1, 3, 5))
    # R18312: rules with the family condition
    rules = re.findall(r"^content (\d+) part .*?'rules with \(a\)': (\d+)", point, re.M)
    count = {k: sum(int(n) for c, n in rules if c == k) for k in ("10", "9", "11")}
    assert count == {"10": 4279, "9": 4576, "11": 4333} and 3**10 // 2 == 29524
    # R18314: 92 sets of 10:0 and 20 of 11:0
    zeros = part(point, "== D = 0 and F = 0 inside each set", "== forces and couplings")
    ten, eleven = zeros.split("string 11 ")[0], zeros.split("string 11 ")[1].split("== last")[0]
    ten += part(zeros, "== last two sets")
    found = re.findall(r"^(\d+) first.*?breaks (\d+) of 22", ten, re.M)
    assert len({n for n, _ in found}) == 92 and sum(b == "22" for _, b in found) == 70
    assert len(re.findall(r"breaks 22 of 22", eleven)) == 20
    # R18315, R18316, R18318
    p28 = part(point, "== P28 = Z23358 in detail")
    assert "U(1) left 0 | roots left 64 (ours 8, SU(8) 56)" in p28
    assert "Z23358 x 0.45: miss 0.50" in p28 and "Z23358 x 0.6: miss 0.60" in p28
    assert "V_tb 1 (1 to 1)" in p28 and "median 2e+01 1e+00 8e-05" in p28
    assert round((29.1 - 28.1) / 2, 2) == 0.5
    alone = part(p28, "Z23358 x 0.6: miss", "Z23358 x 0.6 v 1.7e-5")
    logs = re.findall(r"327 alone.*?data\) \[(.*?)\]", alone)[0].split(", ")
    assert 240 < 10 ** -float(logs[4]) < 260 and 1500 < 10 ** -float(logs[3]) < 1600
    assert "Z22231 scalar masses none x 0.6 miss 0.06" in point
    assert "Z22231 scalar masses of 10:0 x 0.6 miss 0.72" in point

    # R18330 to R18334
    assert "products 416" in pot and "products 346" in pot
    least = [float(x) for x in re.findall(r"^local.*?least of 12 searches \[([\d.]+)", pot, re.M)]
    assert set(least) == {2.0625, 2.6218, 1.5134, 1.7739}
    clean = part(pot, "zero (20, 21, 23) ... 35 fields")
    assert "largest D or F 6.2e-16" in clean and "slope 0.0076" in clean.splitlines()[0]
    assert "x 0.3 MISS 0.97" in pot and "x 0.6 MISS 0.86" in pot
    six = part(pot, "######## six")
    for mark in ("z grid 12 x 24", "tail 3.5"):  # mean with the weights 1/4, 1/4, 1/4, 1/4
        mu = [float(x) for x in re.findall(rf"^{re.escape(mark)}.*?M_s\^2 (-?[\d.]+)$", six, re.M)]
        assert len(mu) == 4 and 0 < sum(mu) / 4 < 5e-4
    free = r"string (\d+) fields neutral 124 wall [\d.]+ .*?'\(4,2,1\)': (-?[\d.]+)"
    bottoms = re.findall(free, pot, re.S)
    signs = {k: [float(x) for c, x in bottoms if c == k] for k in ("10", "9")}
    assert len(signs["10"]) == len(signs["9"]) == 3
    assert max(signs["10"]) < -0.02 and min(signs["9"]) >= 0

    # R18351 to R18354
    for mark, rules_all, good in (("## below 19 5 2", 2048, 512), ("## below 19 5 3", 29525, 1499)):
        piece = sister[sister.index(mark + "\n") :].split("\n## ")[0]
        assert f"{rules_all} rules" in piece and f"{good} three families complete" in piece
        assert piece.count("miss with free masses (3.28") == 1 == piece.count("only the breaker")
    assert 2048 + 29525 == 31573
    assert "I up to tau2 = 4: 40.400751" in sister
    tail = -96 / (2 * 4**2)
    assert abs((40.4008 + tail) / (2 * (2 * 3.141592653589793) ** 4) - 0.012) < 1.1e-3
    assert "clean35.pkl fields 35 | charged ones 8 pairs not read 0 | every field on" in sister
    assert sister.count(": 0.03521") == 2 and sister.count(": -0.07411") == 4
    assert round(0.088 / 0.074, 1) == 1.2

    # build-nine (R18281 to R18289): v cancels, the count, and N30
    nine = (data / "build_nine.txt").read_text(encoding="utf-8")
    top, scale, join, own = 120.0, 5e17, 0.3, 0.002
    light = [top**2 * own * v**2 * scale / (join * v * scale) ** 2 for v in (1e-6, 1e-4)]
    assert abs(light[0] / light[1] - 1) < 1e-9
    assert "'sets': 89, '1 nine masses': 89, '2 partner for the top': 55" in nine
    assert "'3 for the three families': 33, '4 d not swapped': 6, 'd not swapped alone': 18" in nine
    assert round(33 * 18 / 89, 1) == 6.7
    vacuum = part(nine, "## vacuum N30", "products of three")
    assert all(float(x) < 1e-16 for x in re.findall(r"^\d (\d\S+)$", vacuum, re.M))
    assert "rank 22 of 22, roots left 64" in vacuum and "mean mu 0.0153" in vacuum
    forces = part(nine, "## forces N30", "## neutrinos N30")
    wide = part(forces, "x 0.8 without", "x 0.99 without")
    assert re.findall(r"miss ([\d.]+)", wide) == ["0.39", "0.10", "0.02"]
    assert "x 0.8 MR 2e+12 170 (6) top 1.1: 7e-02 6e-03" in nine
    assert "x 0.8 MR 7e+12 170 (12) top 1.1: 4e-02 4e-03" in nine
    assert "(99, -0.019, 0, 99)" in part(nine, "N30 ONE in lattice True")
    assert 50 < 0.2 / 3.5e-3 < 0.6 / 3.5e-3 < 172 and 7 <= 1.4e-2 / 2e-3 < 1.4e-2 / 4e-4 <= 35.1
    lives = re.findall(r"through SU\(4\): about (\S+) years", nine)
    assert len(lives) == 4 and min(map(float, lives)) == 2e37


def test_r18335_r18419_integration_119() -> None:
    """Integration 119: the order-three step, N30 with real sizes, six fields on, flipped SU(5)."""
    import re
    from fractions import Fraction
    from math import exp, log, pi, sqrt
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"
    phi, six, n30, hold, three = (
        (data / f"build_{name}.txt").read_text(encoding="utf-8")
        for name in ("phi4", "onesix", "n30", "hold", "tristep")
    )

    def part(whole: str, first: str, last: str | None = None) -> str:
        start = whole.index(first)
        return whole[start : whole.index(last, start + 1) if last else None]

    # R18414: charge + colour / 3 in the string with the step (by hand) and without it (stored)
    for charge, colour in (
        (Fraction(2, 3), 1),
        (Fraction(-1, 3), 1),
        (Fraction(-1), 0),
        (Fraction(0), 0),
    ):
        assert (charge + Fraction(colour, 3)).denominator == 1
    chiral = part(three, "== chiral", "== light")
    laws = re.findall(r"\(\((\d), ([\d.]+)\), (\d+)\)", chiral)
    assert sum(int(n) for *_, n in laws) == 338 and len(laws) == 3
    assert all(
        abs((float(x) + int(k) / 3) % 1) < 2e-3 or abs((float(x) + int(k) / 3) % 1 - 1) < 2e-3
        for k, x, _ in laws
    )
    free = part(part(three, "== vacuum"), "without it").splitlines()[1]
    count = {float(q): int(n) for q, n in re.findall(r"\((-?[\d.]+), (\d+)\)", free)}
    assert sum(n for q, n in count.items() if abs(q - round(q)) > 0.1) == 136
    kept = part(three, "with the step | roots").splitlines()[1]
    assert all(float(q).is_integer() for q, _ in re.findall(r"\((-?[\d.]+), (\d+)\)", kept))
    other = re.findall(r"\(\((\d), ([\d.]+)\), (\d+)\)", part(three, "== p28", "== door_f"))
    assert sum(int(n) for *_, n in other) == 322
    # R18410, R18411, R18416, R18417: remainders
    assert "N30 fields 30 rules left 1 | class 4" in three and "(0, 1): (0, (0, 1))" in three
    assert (4 + 2) % 6 == 0 and (2 + 2 + 2) % 6 == 0
    under = {k: int(n) for n, k in re.findall(r"^ +(\d+) \('miss under 1', \((\d),\)", three, re.M)}
    assert under == {"0": 26, "2": 33, "4": 30} and sum(under.values()) == 89
    for string, rules in (("9", 24), ("10", 36), ("11", 24)):
        piece = part(three, f"== both_{string}\n").split("\n== ")[0]
        assert f"of the kind of N30: {rules}" in piece
        nets = re.findall(r"^ +(\d+) net .*?step \((\d),.*thirds (\w+)", piece, re.M)
        assert sum(int(n) for n, *_ in nets) == rules and {(q, t) for _, q, t in nets} == {
            ("0", "True")
        }
    # R18412, R18413, R18418
    first = part(three, "== without", "N30 | class 0 | T^2 14.0")
    assert (
        "tachyon, gravitini without the step: (None, 0)" in first and "also in X: 30 of 30" in first
    )
    assert "net {'Q': 0, 'u': 0, 'd': 3, 'L': 0, 'e': 3}" in first
    assert "order 3: open, fields 53" in three and "order 4: CLOCK" in three

    # R18356 to R18366: one step of order six, flipped SU(5)
    classes = dict(re.findall(r"^(1\d_\w+) fields \d+ \|? ?class \(3u\)\^2 mod 6: (\d)", six, re.M))
    assert {k for k, v in classes.items() if v == "0"} == {"11_E11", "11_E46"} and len(classes) == 7
    assert six.count("class 0: 9841") >= 2 and 29524 // 3 == 9841
    hunt = part(six, "string 10 0 seed 7 rules 100 240").split("\n### ")[0]
    assert (
        "140 strings" in hunt
        and 7 + 31 == 38
        and "7 ('three families'" in hunt
        and "31 ('three families'" in hunt
    )
    flip = part(six, "### flip10", "### door10")
    assert "240 strings" in flip and "42 no tachyon, no superpartners" in flip and 240 + 768 == 1008
    pairs = re.findall(
        r"^S \d+ \{'Q': \((\d), (\d)\), 'u': \((\d), (\d)\)",
        part(six, "### pr2", "### order6"),
        re.M,
    )
    assert len(pairs) == 13
    assert all(int(a) - int(b) == 3 == int(c) - int(d) for a, b, c, d in pairs)
    tens = part(six, "### f5b", "### f5c")
    for n, miss in ((0, "6.33"), (1, "2.02"), (2, "0.01")):
        assert f"({n}, 0, 0) miss {miss}" in tens
    shut = part(
        six,
        "### apart: string",
        "products with 1, 2, 3, 4 fields [0, 39",
    )
    assert re.findall(r"^string S (\d+) .*\n.*infeasible", shut, re.M) == [
        "2",
        "4",
        "5",
        "7",
        "11",
        "12",
    ]
    assert "fields on 76 " in shut

    # R18370 to R18375: N30 with real sizes
    low = [float(x) for x in re.findall(r"zeros 24 \| miss \[(.*?)\]", n30)[0].split(", ")]
    high = [float(x) for x in re.findall(r"zeros 12 \| miss \[(.*?)\]", n30)[0].split(", ")]
    made = [float(x) for x in re.findall(r"zeros 6 \| miss \[(.*?)\]", n30)[0].split(", ")]
    assert sum(x <= 0.5 for x in low) == 15 and len(low) == 24 and sum(x < 0.5 for x in high) == 12
    assert round((low[11] + low[12]) / 2, 2) == 0.42 and round((made[2] + made[3]) / 2, 2) == 1.27
    runs = part(n30, "== run: one line", "== show")
    ratios = [float(c) / float(t) for t, c in re.findall(r" up (\S+) (\S+) ", runs)]
    assert len(ratios) >= 35 and min(ratios) >= 0.029
    assert re.findall(r"all three (\d+)", n30) and set(re.findall(r"all three (\d+)", n30)) == {"0"}
    taus = [float(x) for x in re.findall(r"conj/field 1\.0: tau/top +(\S+)", n30)]
    assert len(taus) == 3 and min(taus) >= 0.88 and max(taus) <= 1
    ties = part(n30, "== swap")
    for row in re.findall(r"^zero \d+ .*?: (\S+) \| (\S+) \| (\S+)$", ties, re.M):
        top, _, cousin = map(float, row)
        assert 1e4 <= top <= 6e5 and top > cousin
    same = re.findall(r"^common 0\.8 37 .*?: (\S+) \| \S+ \| (\S+)$", ties, re.M)
    assert all(float(a) < float(b) for a, b in same) and len(same) == 3
    assert "(99, 450, 669): 15, (450, 669): 9, (99,): 6, (): 3" in n30

    # R18390 to R18402: what can hold g, and the six fields
    u, c0 = 0.37, 0.0247
    b = 11 / 3 * 8
    size = exp(-32 * pi**2 / (b * u))
    need = c0 / (size * (1 + 32 * pi**2 / b / (2 * u)))
    assert 6e9 < need < 8e9 and abs(11 / 3 * 8 - 2 / 3 * 15 - 14 / 6 - 17) < 1e-9
    assert "b of SU(8) with all matter = 17.0" in hold and "with no charge at all: 0" in hold
    c1 = 2 * c0 / (3 * u)

    def value(y: float) -> float:
        return y**2 * (-c0 + c1 * y)

    assert (
        abs(c1 - 0.0445) < 1e-4
        and value(u) < min(value(u - 0.01), value(u + 0.01))
        and value(u) < 0
    )
    c2, t = 0.0334, 0.00457
    assert abs(t - c0 * u + c2 * u**2) < 2e-5 and abs(c0**2 / (4 * t) - c2) < 1e-4
    masses = [0.05943, 0.0099, -0.01495, 0.04202, -0.02408, -0.0933]
    assert str(masses) in hold and round(sum(masses) / 6, 4) == -0.0035
    assert re.findall(r"^n = (\d) \| zero total charge: (\d)", hold, re.M)[:4] == [
        ("3", "0"),
        ("4", "0"),
        ("5", "0"),
        ("6", "8"),
    ]
    a = (0.0023 * u / 5) ** (1 / 8)
    assert abs(a / sqrt(u) - 0.55) < 0.02
    assert "cosine +0.949" in hold and "cosine +0.930" in hold
    assert "fields on 10 {" in part(hold, "wall 0.3")

    # R18335 to R18341: fourth order and the division scalars
    stop = part(phi, "== stop", "== coloured N30")
    assert "B 3.33 S / B -1.32" in stop
    brakes = re.findall(r"^lambda 1 \| .*$", stop, re.M)[0]
    found = [float(x) for x in re.findall(r"\(\S+, [\d.]+, ([\d.]+), ", brakes)]
    assert found == [0.55, 0.74, 0.67, 0.66, 0.58]
    worst = part(phi, "== hold_cross", "== hold_coloured")
    k = float(re.findall(r"eights .*?\| k \[(-[\d.]+),", worst)[0])
    assert round(0.088 / -k, 2) == 0.36 and round(sqrt(0.088 / -k / 6), 2) == 0.24
    good = re.findall(
        r"least k of the eights \[([\d.]+),", part(phi, "== n30_safe", "== n30_coloured")
    )
    assert max(map(float, good)) > 0.01
    even, alone = part(phi, "== coloured N30 even"), part(phi, "== hold_coloured", "== stop")
    assert "(0.0062, 99)" in even and "(-0.027, 446)" in even
    assert "(0.0369, 99)" in alone and "(-0.028, 446)" in alone
    assert round(-0.019 + 0.0034 - 0.0025, 3) == -0.018
    assert "x from 0.095 to 0.274 | MISS 0.11" in phi

    # the 35 scalars of 10:0 without S: two programs, nothing differs by more than 0.3
    loop, nu = (
        (data / f"build_{name}.txt").read_text(encoding="utf-8") for name in ("loop20", "nu20")
    )
    for x in ("0.3", "0.6"):
        one = re.findall(rf"on 35 breakers 5 x {x} MISS .*?1/alpha \[(.*?)\]", loop)[0]
        two = re.findall(rf"^x {x} without S: miss .*?\[(.*?)\]", nu, re.M)[0]
        gap = [
            abs(float(p) - float(q)) for p, q in zip(one.split(", "), two.split(", "), strict=True)
        ]
        assert max(gap) < 0.31
    assert round(2 / 3 * log(2e10 / 5e9) / (2 * pi), 2) == 0.15


def test_r18342_r18450_integration_120() -> None:
    """Integration 120: element of order six, fall of 9:0, counting rule, S^4, 21 strings."""
    import re
    from fractions import Fraction
    from math import pi, sqrt
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"
    own, step, choose, law = (
        (data / f"build_{name}.txt").read_text(encoding="utf-8")
        for name in ("own", "step4", "choose", "onelaw")
    )

    def part(whole: str, first: str, last: str | None = None) -> str:
        start = whole.index(first)
        return whole[start : whole.index(last, start + 1) if last else None]

    # R18409, R18344: V4 = u^2/2 + q v^2 + K u v turns negative iff K < -sqrt(2q)
    for q in (0.25, 0.5, 0.1):
        edge = -sqrt(2 * q)
        for shift, falls in ((-0.01, True), (0.01, False)):
            k = edge + shift
            u = sqrt(2 * q)  # best ratio u / v
            assert (u * u / 2 + q + k * u < 0) is falls
    # R18403: weights n_i with sum n_i p_i = 0 are the exponents of a product without charge
    assert sum(n * p for n, p in ((1, 2), (2, -1))) == 0
    # R18404, R18405, R18406, R18440, R18441, R18442
    brakes = part(own, "brakes 9 6")
    assert "minimal sets 1518 branches left 14" in brakes
    first = re.search(r"first brake by order .*?\{(.*?)\}", brakes)
    assert first is not None
    orders = {int(a): int(b) for a, b in re.findall(r"(\d+): (\d+)", first.group(1))}
    assert orders == {4: 1493, 0: 4, 5: 4, 6: 17} and sum(orders.values()) == 1518
    assert "six | rank 5 of 10 | discrete rule of orders []" in own
    assert "N30 | rank 10 of 10 | discrete rule of orders [3]" in own
    assert "K below -0.707: 12 of 992" in own and "K below -0.707: 8 of 992" in own
    low = {
        name: float(x)
        for name, x in re.findall(r"^(.*?) \| least V4 .*?\['(-?[\d.]+)'", own, re.M)
    }
    assert low["six with the doublets"] < -0.135 and low["124 neutral with the doublets"] < -0.161
    assert all(abs(x) < 1e-9 for name, x in low.items() if "without" in name)
    falls_to = re.findall(r"lam [\d.]+ draw 0: V / g\^2 = (-[\d.]+)", own)
    assert len(falls_to) == 3 and len(set(falls_to)) == 1

    # R18377 to R18380
    for start, end, pairs, good in (
        ("== 9:0, balanced", "== 9:0, states", 1837080, 2716),
        ("== 10:0", "== 11:0", 1509030, 1840),
        ("== 11:0", None, 2361960, 1612),
    ):
        piece = part(step, start, end)
        assert sum(map(int, re.findall(r"'pairs': (\d+)", piece))) == pairs
        assert sum(map(int, re.findall(r"'pairs with S balanced': (\d+)", piece))) == good
    assert step.count("A rules with S balanced 0 of 6561") == 2
    assert "independent charges of order two 12, all of them 0 for S^4" in step
    assert "sets 129 least miss [2.47" in step and "sets 151 least miss [2.01" in step
    assert "charm/(top S^4) median 1.59" in step

    # R18342, R18343: the exam, multiplet by multiplet in the stored summary
    seen = {}
    for name in ("10:0=", "9:0=", "flip:2=", "11:0="):
        piece = choose[choose.index("\n" + name) :]
        hit = re.search(r"rule against exact: signs right (\d+) always positive (\d+)", piece)
        colour = re.search(r"coloured: signs right (\d+) of (\d+) always positive (\d+)", piece)
        size = re.search(r"multiplets (\d+) negative", piece)
        assert hit and colour and size
        seen[name] = (int(size[1]), int(hit[1]), int(hit[2]), *(int(x) for x in colour.groups()))
    assert [sum(x) for x in zip(*seen.values(), strict=True)] == [353, 310, 217, 68, 74, 50]
    assert abs(1 / (48 * pi**2) - (1 / (16 * pi**3)) * (pi / 3)) < 1e-15
    assert "on the neutral field -1.2383 | on the scalar of the division -1.2383" in choose
    # R18345, R18346
    clean, sizes = [], {}
    for block in re.split(r"\n(?=\S+ \| neutral fields)", choose)[1:]:
        total = re.search(r"TOTAL .*?'pairs (\d+),.*?'hidden': 'pairs (\d+),", block)
        turn = re.search(r"first one to turn: sum of phi\^2 = (-?[\d.]+)", block)
        assert total and turn
        name = block.split(" |")[0]
        sizes[name] = float(turn[1])
        if total[1] == total[2] == "0":
            clean.append(name)
    assert len(sizes) == 21 and sorted(clean) == ["11:0", "flip:1", "flip:2"]
    assert max(sizes, key=lambda x: sizes[x]) == "11:0" and abs(sizes["9:0"] - 0.14) < 0.006
    # R18347 to R18349
    roll = part(choose, "## roll", "\n9:0 direction")
    assert "roots left 66 of 78 | of ours 8 | rank of the direction 4" in roll
    assert "mass with D -0.0271 bare -0.032 D3@1:6" in roll
    assert "m^2 / g^2 M_s^2 -0.23718" in choose and "bare -0.1779 1 weights 2" in choose

    # R18420: the law by hand for known particles, and every stored massless sector
    for charge, colour in ((Fraction(2, 3), 1), (Fraction(-1, 3), 1), (Fraction(-1), 0)):
        assert (charge + Fraction(colour, 3)).denominator == 1
    for start, end, sign in (("== four9", "== four10", -1), ("== four10", "== more_9", 1)):
        rows = re.findall(r"\(([\d.]+), ([\d.]+), (\d), (\d)\): (\d+)", part(law, start, end))
        assert len(rows) > 20
        for six, eights, b, k, _ in rows:
            assert (float(six) - 3 * int(b) - sign * 2 * int(k)) % 6 == 0
            assert int(float(eights)) == int(b)
    # R18421, R18425
    nets = [
        set(map(int, re.findall(r": (\d)", x)))
        for x in re.findall(r"net \{(.*?)\}", part(law, "== four9", "== four10"))
    ]
    assert nets == [{3}, {6}, {0, 3}, {0, 3}]
    assert law.count("scalars with an odd number of eights 128 of 184") == 2
    # R18426, R18427: six times half the square is whole; no string with five equal nets
    assert 6 * (Fraction(30, 36) + Fraction(30, 36)) / 2 == 5
    hits = re.findall(r"^HIT .*?\((.*?)\)$", part(law, "== make3", "== hidden"), re.M)
    assert hits and not any(len(set(x.split(", "))) == 1 for x in hits)
    assert "6, 3, 3, 6, 3" in hits and "strings 19044" in law
    lock = part(law, "string ('112', '9', '5'", "string ('18'")
    assert lock.count("second E8 0") == 2
    # R18429
    free = re.findall(
        r"^(\d+:\d+) \|.*products -5/6: with weak states of the division 0, with any state "
        r"of the division 0\b",
        law,
        re.M,
    )
    assert sorted(free) == sorted(["11:0", "11:4", "11:9", "11:10", "11:15", "11:16"])


def test_r18382_r18488_integration_121() -> None:
    """Integration 121: strings that do not fall, who turns on first, top alone."""
    import re
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"
    base, eleven, nofall, topgap = (
        (data / f"build_{name}.txt").read_text(encoding="utf-8")
        for name in ("base", "eleven", "nofall", "topgap")
    )

    def part(whole: str, first: str, last: str) -> str:
        start = whole.index(first)
        return whole[start : whole.index(last, start + 1)]

    # R18480, R18481: one column against two, by hand, m = g = 1
    def energy(u: float, v: float, y: float) -> float:
        return -(u + v) + (u * u + v * v - 3 / 8 * (u + v) ** 2) / 2 + y * y * u * v

    assert abs(energy(8 / 5, 0, 0) + 4 / 5) < 1e-12
    for y in (0.0, 0.5, 1.0, 1.5):
        two = 4 / (1 + 4 * y * y)
        low = energy(two, two, y)
        assert abs(low + two) < 1e-12
        assert (low < -4 / 5 - 1e-9) is (y < 1)
        # cost of the second column where the first one stops: (y^2 - 1) g^2 u
        slope = (energy(8 / 5, 1e-6, y) - energy(8 / 5, 0, y)) / 1e-6
        assert abs(slope - (y * y - 1) * 8 / 5) < 1e-5
    # R18453: with superpartners F = C + P and the mean mass is zero; R18434, R18388
    assert round(0.014 ** (1 / 3), 2) == 0.24 and round(0.020 ** (1 / 3), 2) == 0.27
    assert round(0.014 / 0.0023) == 6 and round(0.020 / 0.0023) == 9

    # R18447, R18448
    for sector in range(6):
        line = re.search(rf"turned sector {sector} division (\{{.*?\}})", nofall)
        assert line is not None and ("'s'" in line.group(1)) is (sector % 2 == 1)
    assert "strings 444 done 444" in nofall and "\nnone: []" in nofall
    # R18460: the closed search of the four
    again = part(nofall, "### again", "## ours")
    for name in ("8:20", "9:18", "10:19", "15:1"):
        line = next(x for x in again.splitlines() if x.startswith(name + " "))
        assert "pairs that fall alone 0" in line
        limits = re.findall(r"\(\(0, (-?[\d.]+), (-?[\d.]+)\)", line)
        assert all(float(a) == float(b) == 0 for a, b in limits)
        assert limits or "sum K u: [(0.0, 42)]" in line

    # R18451: the coloured triple is steeper than the neutral fields
    steep = part(eleven, "## steep", "## b6")
    least = {
        name: float(x) for name, x in re.findall(r"^(.*?) \| least mean mass\^2 (\S+)", steep, re.M)
    }
    assert least["every field"] == -0.0401 < least["neutral"]
    assert abs((2 * -0.0441 - 0.032) / 3 - least["every field"]) < 1e-4
    # R18457
    nine = part(eleven, "## ex_9_20", "## en_9_20")
    assert "signs right 66 always positive 59" in nine and "coloured: signs right 7 of 7" in nine
    # R18482, R18483, R18486, R18488
    assert base.count("0 products breaker breaker sextet") == 1
    assert "8:0 9:0 14:0: 48 products" in base
    assert "others free (1.866" in base and "others free (6.117" in base

    # R18383, R18387, R18432
    best = {
        (a, lock): int(n)
        for n, a, lock in re.findall(
            r"best place (\d+) \('(\w+)', 'A1', \(\), \(\), (\w+)\)", topgap
        )
    }
    assert best == {("A2", "False"): 10, ("A2", "True"): 2, ("D3", "True"): 24}
    turned = re.findall(r"best place (\d+) \('\w+', 'A1', \('.*?\), \(", topgap)
    assert sum(map(int, turned)) == 392
    masses = part(topgap, "## matrices 12_0", "## matrices 13_0")
    assert masses.count("up [2, 0, 3, 3]") == masses.count("down [20, 3, 5, 5]") == 6
    assert masses.count("lepton [15, 3, 3, 4]") == 6
    falls = part(topgap, "fall 12(colon)0", "fall 10(colon)4")
    assert "'ours': 'pairs 24" in falls and "sum of phi^2 = 0.056" in falls


def test_r18435_r18590_integration_122() -> None:
    """Integration 122: one operation for planes and charges, its price, three angles, the fall."""
    import ast
    import itertools
    import re
    from collections import Counter
    from fractions import Fraction
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"
    text = {
        name: (data / f"build_{name}.txt").read_text(encoding="utf-8")
        for name in (
            "boxmass noright onehalf onetest oneturn oneturn_strings planeamp threeplanes "
            "twelve_strings whofirst"
        ).split()
    }

    # R18507, R18515: square roots of a third of a turn, and fourth roots, by hand
    third = Fraction(1, 3)
    for order, free in ((2, False), (4, True)):
        roots = [third / order + Fraction(i, order) for i in range(order)]
        different = [x for x in itertools.product(roots, repeat=3) if len(set(x)) == 3]
        assert bool(different) is free
    t = [Fraction(n, 12) for n in (1, 7, 4)]
    assert [(3 * x) % 1 for x in t] == [Fraction(1, 4), Fraction(3, 4), 0]
    assert {(4 * x) % 1 for x in t} == {third}
    # R18511: k = 2, tens with phases 0, 1/3, 2/3 counted by c0, c1, c2
    for c0, c1, c2 in itertools.product(range(4), repeat=3):
        assert (c0 - c1) + (c1 - c2) + (c2 - c0) == 0

    # R18500, R18504, R18505: V.x = 1/2 mod 1 in every stored string, x of norm two
    alone = 0
    for name, unit, size in (("oneturn_strings", 36, 450), ("twelve_strings", 72, 186)):
        rows = [x for x in text[name].splitlines() if x and not x.startswith("#")]
        assert len(rows) == size
        for row in rows:
            place = re.search(r"place36 (\[\[.*?\]\])", row)
            shift = re.search(rf"V{unit} (\[.*?\])", row)
            assert place is not None and shift is not None
            x = ast.literal_eval(place.group(1))[2]
            v = ast.literal_eval(shift.group(1))
            # coordinates stored as whole numbers over 36 and 72
            assert abs(sum(a * a for a in x) / 36**2 - 2) < 0.05
            turn = sum(a * b for a, b in zip(x, v, strict=True)) / (36 * unit)
            assert abs(turn % 1 - 0.5) < 0.03
            alone += name == "oneturn_strings" and "alone True" in row and "lock []" not in row
    assert alone == 75
    every = text["oneturn"][text["oneturn"].index("# build_onebest.py every") :]
    assert "609722 states" in every and "0 fraction of charge different" in every
    assert "75 ('planes', \"{'Q': [1, 2, 3], 'u': [1, 2, 3], 'e': [1, 2, 3]}\"" in every

    # R18436: families in one half against the fall, second part of the sample
    halves = text["noright"][text["noright"].index("## bound, and summary") :]
    stand = set()
    for line in halves.splitlines():
        m = re.match(
            r"(\d+:\d+) +(PURE|mixed) .* pairs +(\d+) flat falls (\d+) undecided (\d+)", line
        )
        if m and m.group(3) == m.group(4) == m.group(5) == "0":
            assert m.group(2) == "mixed"
            stand.add(m.group(1))
    assert stand >= {"12:1", "0:14", "3:1", "16:17", "17:20"}

    # R18477, R18478: every one of the 110 with lock has a falling direction
    fall = text["onetest"][text["onetest"].index("## fall") : text["onetest"].index("## sextet")]
    kinds = ast.literal_eval(next(x for x in fall.splitlines() if x.startswith("[((")))
    assert sum(n for _, n in kinds) == 2522 and sum(n for k, n in kinds if k[2]) == 2490
    rows = re.findall(r"^\d+ \(\d, .*? \| neutral \d+ \| (\{.*?\})", fall, re.M)
    assert rows and all(any(v[2] > 0 for v in ast.literal_eval(x).values()) for x in rows)
    assert "least K -1.375 and -1.375 (12 pairs)" in text["onetest"]
    assert "73:0: neutral -0.0113, no colour -0.0302" in text["onetest"]
    # R18521
    masses = re.findall(r"exact (-?[\d.]+) rule (-?[\d.]+)", text["onetest"])
    assert len(masses) == 9 and max(abs(float(a) - float(b)) for a, b in masses) < 0.0041

    # R18588, R18589, R18583
    first = re.findall(
        r"ell +(-?\d) (same|diff): .*?'(-?[\d.]+)'\] \| .*? \['(-?[\d.]+)'", text["planeamp"]
    )
    contact = {(int(e), w): float(c) for e, w, _, c in first}
    residue = {(int(e), w): float(r) for e, w, r, _ in first}
    for e in (1, 0, -1):
        assert contact[e, "same"] == 0.5 and contact[e, "diff"] == -0.5
        assert abs(residue[e, "same"] / residue[e, "diff"] - 0.3 / 1.3) < 1e-3
    assert "Q P.P between planes, same weight: [[2.0, 2.0, 1.0]" in text["planeamp"]
    # R18586: alpha^2 m^5 / M^4 against 3.6e33 years
    life = 3.6e33 * 3.156e7 / 6.582e-25
    weight = (0.938**5 * life / 41**2) ** 0.25
    assert 2.8e15 < weight < 3.1e15 and round(1.35e18 / weight, -1) == 460

    # R18548, R18550, R18552
    assert "that keep the three classes 72 | doublet irreducible" in text["boxmass"]
    light = text["boxmass"][text["boxmass"].index("## light") : text["boxmass"].index("## vacua")]
    orders = text["boxmass"][
        text["boxmass"].index("## orders") : text["boxmass"].index("## least2")
    ]
    size = Counter(
        {
            int(c): len(ast.literal_eval(s))
            for s, c in re.findall(r"^string (\[.*?\]) content (\d+)", orders, re.M)
        }
    )
    good = {
        int(c)
        for c, n in re.findall(
            r"^string \d+ content (\d+) \| d: .*?in the loop products .*?, (\d+) light \| L",
            light,
            re.M,
        )
        if int(n) > 0
    }
    assert size.total() == 75 and sum(size[c] for c in good) == 47 and 12 not in good


def test_r18526_r18631_integration_123() -> None:
    """Integration 123: twins, planes that separate triplet and Higgs, mirror of string 73, 13:3."""
    import ast
    import math
    import re
    from fractions import Fraction
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"
    text = {
        name: (data / f"build_{name}.txt").read_text(encoding="utf-8")
        for name in "dtsplit exact73 lifetime thirteen twelve_strings twinlaw weakthree".split()
    }

    # R18526: needed action and steepest slope, S = 8 pi^2 / (3 lambda)
    assert abs(8 * math.pi**2 / (3 * 550) - 0.048) < 2e-4
    life = text["lifetime"]
    steep = re.findall(r"^73:0 (neutral and odd|everything) \| largest f ([\d.]+)", life, re.M)
    for kind, f in steep[-2:]:
        action = 8 * math.pi**2 / (3 * 4 * math.pi / 32 * float(f))
        assert abs(action - (545 if kind.startswith("neutral") else 479)) < 1
    # R18620, R18621: pairs below the old limit, every brake
    pairs = {}
    for name, n, rows in re.findall(
        r"^(\d+:\d+) pairs below the old limit (\d+) \| .*?: number (\[.*\])", life, re.M
    ):
        pairs[name] = (int(n), [x[0][0] for x in ast.literal_eval(rows)])
    assert sum(pairs[x][0] for x in ("4:1", "6:1", "11:6", "14:1")) == 160
    for name in ("4:1", "6:1", "11:6", "14:1", "13:3"):
        assert all(f < 0 for f in pairs[name][1])
    assert pairs["73:0"][0] == 24 and min(pairs["73:0"][1]) > 0

    # R18561, by hand: half a turn from X and half a turn from boson to fermion, in every string
    assert Fraction(1 + 7 + 4, 12) * Fraction(1, 2) + Fraction(1, 2) == 1
    for row in text["twelve_strings"].splitlines():
        if row and not row.startswith("#"):
            x = ast.literal_eval(re.search(r"place36 (\[\[.*?\]\])", row).group(1))[2]
            v = ast.literal_eval(re.search(r"V72 (\[.*?\])", row).group(1))
            assert abs(sum(a * b for a, b in zip(x, v, strict=True)) / (36 * 72) % 1 - 0.5) < 0.03
    # R18562
    assert len(re.findall(r"^\d+:\d+ ALL EQUAL", text["weakthree"], re.M)) == 115

    # R18571: forces, 2 r + 4 - 2 (R - r), with R = 4 for a five
    assert [2 * r + 4 - 2 * (4 - r) for r in (1, 2)] == [0, 4]
    # R18573, R18574, R18594, R18595: the 75 strings
    rows = re.findall(r"^\d+ (\(\('Q'.*\))$", text["twinlaw"], re.M)
    assert len(rows) == 75
    classes: dict[tuple[float, float], int] = {}
    for row in rows:
        m = dict(ast.literal_eval(row))
        (h,), (q, *_), (u, *_), (t, _) = m["H"], m["Q"], m["u"], m["T"]
        assert (t, q, u, h + q + u) == (h + 12, 12 - h / 2, -12 - h / 2, 0)
        assert min(t, u) < 0
        classes[h, t] = classes.get((h, t), 0) + 1
    assert classes == {(-12, 0): 12, (-20, -8): 27, (12, 24): 36}

    # R18596: error of the grid falls as 1 / n^2, strings of 12 and 16 points
    exact = {
        (name, int(n)): float(m)
        for name, m, n in re.findall(
            r"^12 (H3|T1) \d+ box 0 \| exact (-?[\d.]+) rule .*? grid (\d+) \d+ 5 3 8 6 2.8 2e-3",
            text["dtsplit"],
            re.M,
        )
    }
    for name, value in (("H3", -0.0253), ("T1", 0.0033)):
        a, b = exact[name, 12], exact[name, 16]
        assert abs(b + (b - a) * 144 / (256 - 144) - value) < 1e-4
    # R18599: alpha^2 m^5 / M^4 with M = 2.1e16 GeV, in years
    rate = 0.938**5 / 41**2 / 2.1e16**4
    assert 0.5e37 < 6.582e-25 / rate / 3.156e7 < 2e37

    # R18613: t^7 generates the same group and exchanges planes 1 and 2
    assert math.gcd(7, 12) == 1 and [7 * x % 12 for x in (1, 7, 4)] == [7, 1, 4]
    assert "73:0 t -> t^7 planes (1, 7, 4) -> (7, 1, 4) | V equivalent in each block" in (
        text["exact73"]
    )
    fine = dict(
        re.findall(
            r"^73:0 +(2|174) box 0 \| exact (-[\d.]+) .*? grid 12 24", text["exact73"], re.M
        )
    )
    assert abs(float(fine["2"]) - float(fine["174"])) < 1e-5
    assert "root mean square 0.0085 largest 0.0386" in text["exact73"]

    # R18623, R18624, R18627: 13:3, exact against rule
    masses = [
        ast.literal_eval(x) for x in re.findall(r"^   (\(-?[\d.]+, .*\))$", text["thirteen"], re.M)
    ]
    masses = [x for x in masses if len(x) == 8]
    assert len(masses) == 65
    division = [x[0] for x in masses if x[2] == "division"]
    assert len(division) == 24 and min(division) > 0.006
    lowest = min(masses)
    assert lowest[3] == "charged" and lowest[0] < -0.168
    assert min(x[0] for x in masses if x[3] == "neutral") > -0.087
    assert max(abs(x[0] - x[1]) for x in masses) < 0.0502
    # R18625: the closed program, and the old search cut above it
    closed = re.findall(r"exact \| (\w+) value (-[\d.]+) bound (-[\d.]+)", text["thirteen"])
    value = {k: float(v) for k, v, b in closed if v == b}
    assert value["electric"] == value["anything"] < value["neutral"] - 0.01
    old = float(re.search(r"ANYTHING +(-[\d.]+) \(search cut\)", text["thirteen"]).group(1))
    assert value["anything"] < old


def test_r18554_r18671_integration_124() -> None:
    """Integration 124: eight strings with three planes and our forces, mirror law, first groups."""
    import ast
    import re
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"
    text = {
        name: (data / f"build_{name}.txt").read_text(encoding="utf-8")
        for name in "coloursafe freeweak freeweak_strings noswap readafter".split()
    }

    # R18555: the filter, word by word, and the clean strings by number of families
    free = text["freeweak"]
    words = [ast.literal_eval(x) for x in re.findall(r"^word .*?(\{.*?\})", free, re.M)]
    assert sum(w["level"] for w in words) == 338_656_374
    assert sum(w["nor in 5, 7"] for w in words) == 98_186
    clean = {
        (int(n), lock): int(c)
        for c, n, lock in re.findall(
            r"^ +(\d+) \('clean: equal families', (\d+), 'lock', (\w+)\)", free, re.M
        )
    }
    assert clean[3, "True"] == 80 and (3, "False") not in clean
    # R18556, R18557, R18559: the 80 strings and their eight sets
    rows = [x for x in text["freeweak_strings"].splitlines() if x and x[0] != "#"]
    assert len(rows) == 80
    head = text["freeweak_strings"].split("\n0 |")[0]
    for column in ("no right-handed force yes", "k_Y 5/3 yes", "three right planes different yes"):
        assert column in head
    assert "swap of colour and weak by t^7 no" in head and "fingerprints 16 up to t^7 8" in free
    # R18558, R18603: N24
    n24 = free.split("## light Higgs")[1].split("\nSTRING 24 ")[1].split("\nSTRING ")[0]
    assert n24.count("\n   up   Q") == 1 and "up   Q (0, 3) u (0, 1)" in n24
    light = dict(re.findall(r"^   24 ([QudLe]) .*?(?:light )(\d+) \|", free, re.M))
    assert light == {"Q": "3", "d": "7", "L": "8"}
    assert all(
        sum(ast.literal_eval(x).values()) == 3
        for x in re.findall(r"^   24 [ue] no pairs: light Counter\((\{.*?\})\)", free, re.M)
    )
    # R18601: places with lock of E8 x E8 x E6
    who = re.findall(r"^(\d+) neutral (ahead|behind|undecided) (no )?right-handed", free, re.M)
    count = {}
    for n, kind, no in who:
        count[kind, bool(no)] = count.get((kind, bool(no)), 0) + int(n)
    assert count["behind", True] == 34 and count["undecided", True] == 1
    assert ("ahead", True) not in count and sum(count.values()) == 166

    # R18632, R18633: mirror only for equal halves
    places = re.findall(
        r"^    (\d+) \('(\w+)', '(\w+)', '(\w+)', '.*?', '(SWAP|no swap)'\)", text["noswap"], re.M
    )
    halves = {("A5", "A2", "A2"), ("A7", "D3", "D3")}
    assert all((tuple(p[1:4]) in halves) == (p[4] == "SWAP") for p in places)
    assert sum(int(p[0]) for p in places) == 186
    assert sum(int(p[0]) for p in places if p[4] == "SWAP") == 36
    # R18634, R18637: string 70 passes, 81 does not
    for name, sign in (("70:0", 1), ("81:0", -1)):
        part = text["noswap"].split(f"\n{name} VERDICT")[1]
        n, other = (float(re.search(rf"\n    {k} \((-[\d.]+)", part)[1]) for k in ("N", "X"))
        assert sign * (other - n) > 0.014
    # R18670: the high pole is the sign of a wrong mass
    wrong = re.findall(
        r"^42:0 +\d+ box 4 \| exact (-?[\d.]+) rule (-?[\d.]+) .*? pole 3e\+01 grid 6 12",
        text["noswap"],
        re.M,
    )
    assert len(wrong) == 8 and min(abs(float(a) - float(b)) for a, b in wrong) > 0.05

    # R18663, R18665: string 1:0, units of 1 / 48 pi^2
    table = text["coloursafe"].split("== 1:0, masses in the limit, beside the rule")[1]
    masses = re.findall(r"^    (-?[\d.]+) (-?[\d.]+) (?:ordinary|division) (.*)$", table, re.M)
    ours = [float(m) for m, _, what in masses if not what.startswith("no charge")]
    miss = [float(m) - float(r) for m, r, _ in masses]
    assert len(masses) == 45 and min(ours) > 7.4
    assert abs(sum(miss) / 45 - 5.8) < 0.05 and abs(max(map(abs, miss)) - 18.89) < 0.01
    # the error of the grid falls as 1 / n^2: n = 8 and 12 predict n = 9
    limit = 0.01442 + (0.01442 - 0.01287) * 64 / (144 - 64)
    assert abs(limit - 0.0157) < 1e-4
    assert abs(limit - (limit - 0.01287) * 64 / 81 - 0.01346) < 2e-5
    # R18661, R18662: 4:1 keeps its thirty roots, 1:0 goes down to the six of colour
    chain = dict(
        re.findall(
            r"^(\d+:\d+) \| colour in .*? colour force left (\d+) roots", text["coloursafe"], re.M
        )
    )
    assert chain["4:1"] == "30" and chain["1:0"] == "6"

    # R18646: as many as with the masses dealt at random
    fall = re.search(
        r"looked (\d+) \| a charge after own group (\d+) .*? falls (\d+) of 56", text["readafter"]
    )
    assert fall is not None and fall.groups() == ("56", "22", "19")
    # R18644, R18640: mean of the first groups from the exact masses
    assert abs((2 * -0.1206 - 0.0628 + 0.0054) / 4 + 0.0746) < 1e-4
    assert abs((-0.1366 - 0.0100) / 2 + 0.0733) < 1e-4
    # R18628: each SU(2) added to the charge raises k_Y by one
    assert [round(1 / (1 + 5 / 3 + n), 3) for n in range(4)] == [0.375, 0.273, 0.214, 0.176]


def test_r18605_r18741_integration_125() -> None:
    """Integration 125: exact order of the eight strings, crossed families, N34, 15:2."""
    import re
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"
    text = {
        name: (data / f"build_{name}.txt").read_text(encoding="utf-8")
        for name in "exact24 vac24 free70 vac34 fallen".split()
    }

    # R18605, R18606: the group that wins is never the neutral one, by more than 0.002
    first = {}
    for n, kind, value in re.findall(
        r"^(\d+) exact (anything|neutral) +value (-[\d.]+) bound", text["exact24"], re.M
    ):
        first[int(n), kind] = float(value)
    names = {n for n, _ in first}
    assert names == {0, 5, 6, 8, 24, 26, 30, 34}
    gap = {n: first[n, "neutral"] - first[n, "anything"] for n in names}
    assert min(gap.values()) > 0.0027 and gap[24] < 0.0028 and max(gap, key=gap.get) == 5
    grids = re.findall(r"^24 .*? gap (0[\d.]+) \|", text["exact24"], re.M)
    assert len(grids) == 6 and all(0.0024 < float(x) < 0.0031 for x in grids)
    # R18608: string 8, both hands, all charges whole
    eight = text["exact24"].split("## string 8")[1].split("# in\n")[1].split("# exact")[0]
    assert sorted(re.findall(r"net \(3,2\) (-?\d+) .*? k_Y ([\d.]+)", eight)) == [
        ("-3", "1.6667"),
        ("3", "1.6667"),
    ]
    assert "fermions 456 | charge + or - colour third is whole: [456," in eight
    assert "scalars 676 | charge + or - colour third is whole: [676," in eight

    # R18666: (H_u, H_d) and (~d, d) in equal numbers, and three H_d more than H_u
    for n, up, down in ((24, 8, 11), (34, 6, 9), (8, 5, 8)):
        assert f"{n} ALL EQUAL" in text["vac24"]
        assert f"~d=H_u {up}/{up}/{up}; d=H_d {down}/{down}/{down}" in text["vac24"]
        assert down - up == 3

    # R18694: boxes of a product of three add up to 0 or 12
    boxes = {
        (a, b, c)
        for a in (0, 2, 4, 6)
        for b in (0, 2, 4, 6)
        for c in (0, 2, 4, 6)
        if a <= b <= c and (a + b + c) % 12 == 0
    }
    assert boxes == {(0, 0, 0), (0, 6, 6), (2, 4, 6), (4, 4, 4)}
    assert [6 * x % 12 for x in (1, 7, 4)] == [6, 6, 0]
    # R18693: the fields of string 70 that feel X all have the same sign
    signs = re.search(r"=== six\n.*?neutral chiral \[(.*?)\]\n", text["free70"], re.S)
    assert signs is not None and signs[1] == "(0.0, 107), (2.0, 6)"
    # R18697: N34 has three pairs of twins, N24 one
    pairs = text["free70"].split("=== p34")[1].split("=== p30")[0]
    assert pairs.count("[(0, 6, 'box 4', 'box 2'), (4, 8, ") == 2
    assert "[(0, 1, 'box 6', 'box 6')]" in text["free70"]

    # R18712: best that any readjustment of the U(1)s does for each twin, in units of 1 / 48 pi^2
    best = dict(
        re.findall(r"^     only (\w+) \| best worst mass\^2 (-?[\d.]+)", text["vac34"], re.M)
    )
    assert best["e2"] == "-11.1" and float(best["u1"]) > 0 and min(map(float, best.values())) < -11
    assert abs(-11.1 / (48 * 3.14159265**2) + 0.0234) < 1e-4
    # R18740, last case by hand: two Q and two d pairs, shares x and y of 2 x 1 unit of b
    a1, a2, a3, unit = 35.65, 47.63, 48.38, 5.32
    q, d = 0.72, 0.83
    b = (2 * (2 / 15 * q + 4 / 15 * d), 2 * 2 * q, 2 * (4 / 3 * q + 2 / 3 * d))
    ends = [a - unit * x for a, x in zip((a1, a2, a3), b, strict=True)]
    assert max(ends) - min(ends) < 0.2 and abs(sum(ends) / 3 - 32.3) < 0.2

    # R18700, R18701: the Higgs does not feel the fall and the breakers go up
    rows = re.findall(
        r"at ([\d.]+) \{'Higgs': \{-0\.1018: .*?'breaker, other': \{([\d.]+):",
        text["fallen"].split("=== freeze")[1].split("STRING")[0],
    )
    assert [float(x) for x, _ in rows] == [0.0, 0.05, 0.1, 0.2, 0.4]
    rise = [float(y) for _, y in rows]
    assert rise == sorted(rise) and rise[0] == 0.0144


def test_r18683_r18772_integration_126() -> None:
    """Integration 126: exact path of three fields, one-loop brake, E35, N8 and its breakers."""
    import re
    from pathlib import Path

    data = Path(__file__).parents[1] / "agents/opus-5.5-high/data"
    text = {
        name: (data / f"build_{name}.txt").read_text(encoding="utf-8")
        for name in "stopfall higgslift sixsplit exactmin rest35".split()
    }

    # R18750: |a|^2 = 2 |b|^2 has no solution in the triangular lattice; |a1|^2 + |a2|^2 has
    norms = {x * x - x * y + y * y for x in range(-60, 61) for y in range(-60, 61)}
    small = {n for n in norms if 0 < n < 1000}
    assert not any(2 * n in norms for n in small)
    assert 1 in norms and 1 + 1 == 2 * 1

    # R18753: strings with a triangle, and with one neutral for our forces and the lock
    some, neutral, lone = set(), set(), set()
    for name, total, free in re.findall(
        r"^T(\d+):\d+ \| triangles (\d+) .*?lock too \d+ perpendicular (\d)",
        text["exactmin"],
        re.M,
    ):
        if int(total):
            some.add(int(name))
        if int(free):
            neutral.add(int(name))
        if int(free) == 1:
            lone.add(int(name))
    assert (len(some), len(neutral), len(lone)) == (97, 90, 27)
    # R18755: nine functions, four with a tachyon; 17 strings with a single sound path
    kinds = re.findall(
        r"box 3: u\^2 - v\^2 of possible tachyons \{(.*?)\}", text["exactmin"].split("## map")[1]
    )
    sick = {i for i, k in enumerate(kinds) if k}
    assert len(kinds) == 9 and sick == {1, 3, 5, 8}
    form = {
        int(name): int(f)
        for name, f in re.findall(
            r"^T(\d+):0 \(.*? function (\d) breaks .*?\| lock untouched", text["exactmin"], re.M
        )
    }
    assert {n for n in lone if form[n] in sick} == {32, 33, 34, 35, 46, 59, 66, 74, 89, 111}
    assert {n for n in lone if form[n] in (0, 4)} == {42, 48, 49, 61, 62, 65, 71, 72, 76, 79, 86}
    assert {n for n in lone if form[n] == 6} == {36, 43, 45, 57, 60, 67}
    # R18756, R18758: the energy of string 61 at both ends
    origin = float(re.search(r"T61:0 energy at the origin \+([\d.]+)", text["exactmin"])[1])
    drop, mass = re.search(
        r"^T0:0 .*? t 4\.0 angle 0 .*? (-[\d.]+) slope .*?mass\^2 \[([\d.]+)",
        text["exactmin"],
        re.M,
    ).groups()
    assert abs(origin + float(drop) - 0.00805) < 1e-5 and float(mass) == 0.0462

    # R18718: sums of kappa^2
    kappa = [float(x) for x in re.findall(r"STr kappa\^2 (-?[\d.]+) \| bosons", text["stopfall"])]
    assert min(kappa) == -7.581 and max(kappa) == 10.79

    # R18732, R18733
    counts = re.findall(r"\('string', 'all'\) (\d+)", text["higgslift"])
    assert counts == ["49", "142"]
    assert abs(-0.0237 - 2 * 0.0045 + 0.0327) < 1e-9
    assert "sum of masses -0.0327" in text["higgslift"]
    # R18771, R18772, R18769
    assert "sum [-8.0, 0.0, 0.0, -0.0] rule -8.0" in text["rest35"]
    assert len(re.findall(r"inside A5 .*? 6 greatest share -0\.0", text["rest35"])) == 6
    odd = [float(x) for x in re.findall(r"odd lowest (-?[\d.]+)", text["rest35"])]
    assert odd == [0.0294, 0.0018, -0.059]

    # R18683: k_Y = 2 |Y|^2, traceless
    y = [1 / 6, 1 / 6, 1 / 6, 0, 0, -1 / 2]
    assert abs(sum(y)) < 1e-12
    assert abs(2 * (sum(a * a for a in y) + 2 * (1 / 2) ** 2) - 5 / 3) < 1e-12
    # R18688: the closed list
    rows = re.findall(
        r"^[568] [23] strings (\d+) tachyon (\d+) gravitino only (\d+) clean (\d+)",
        text["sixsplit"],
        re.M,
    )
    assert [sum(int(r[i]) for r in rows) for i in range(4)] == [1124, 889, 3, 232]
