"""R294-R295: the plane-3 threshold of the P2 vacuum is universal at all mass levels (Sturm
bounds) and the colour <-> weak exchange is a lattice automorphism (opus-5.5-high, 2026-12-16;
astra's line #130). Note: notes/r255-sturm.md. Module: strings4d.r255_sturm. About 4-5 min."""

from fractions import Fraction as F

import numpy as np

import strings4d.r255_sturm as T


def _setup():
    from strings4d.hidden_shift_scan import shift_coordinates
    from strings4d.r235_constant import plane3_lattice
    from test_astra_line9 import P2
    from test_astra_line12 import _p2
    from test_copy0_shift_scan import total_shift
    from test_three_family_shift import model
    d, _, _ = _p2()
    a = shift_coordinates(model(), total_shift(*P2))
    lat = plane3_lattice(d["m"], a)
    forms = np.zeros((3, 30))
    forms[0, :24] = d["facs"][d["weak"]].pos[0].astype(float) / 6
    forms[1, :24] = d["facs"][d["colour"]].pos[0].astype(float) / 6
    forms[2, :24] = [float(t) for t in d["y"]]
    bds = T.block_data(lat, forms)
    c1 = lat["untwisted"][1]
    deltas = [tuple(F(int(x.p), int(x.q)) for x in c1[j]) for j in (1, 2, 3)]
    return lat, bds, deltas


def _norm(bd, lin):
    gi = np.linalg.inv(bd["G"].astype(float))
    v = np.array([float(x) for x in lin])
    return v @ gi @ v


def test_sturm_and_automorphism():
    """R294: per coset of Lambda/M the untwisted (1, g^2) series with Q_c^2 - Q_w^2 or
    Q_w^2/4 - Q_Y^2/k_Y is a product of E6 theta series with character; the needed identities
    (A) theta_1[0, Q_c^2 - Q_w^2] = 0 (weight 5, level 3, Sturm 5/3), (B) theta_3[d3] = 0
    (weight 3, level 9, Sturm 9), (C) theta_1[d1] = theta_1[d1, Y] = 0, (D) theta_j[0, Y] = 0,
    (E) the weight-11 class-0 identity for w - Y (level 9, Sturm 33) hold exactly up to their
    Sturm bounds, hence at all orders. R295: a block-diagonal automorphism (1, s1, s2, s3, 1) of
    Lambda preserves e(2 pi i W.p) and sends Q_c^2 - Q_w^2 to minus itself; s1 is an involution
    of E6 outside W(E6) (-1 times a Weyl element)."""
    lat, bds, d = _setup()
    b1, b2, b3 = bds
    z = (F(0),) * 6
    assert [T.kernel_level(b["G"], b["a"]) for b in bds] == [3, 9, 9]
    # harmonic insertions
    assert abs(_norm(b1, b1["lins"]["c"]) - _norm(b1, b1["lins"]["w"])) < 1e-12
    ny = sum(_norm(b, b["lins"]["Y"]) for b in bds)
    assert abs(_norm(b1, b1["lins"]["w"]) / 4 - ny / float(T.KY)) < 1e-12
    assert T.sturm_bound(5, 3) == F(5, 3) and T.sturm_bound(3, 9) == 9
    assert T.sturm_bound(4, 9) == 12 and T.sturm_bound(11, 9) == 33
    assert T.series(b1, z, 3, "cc-ww") == {}                                   # (A)
    assert T.series(b1, z, 3, "1") != {}
    assert T.series(b3, d[2], 10, "1") == {}                                   # (B)
    assert T.series(b1, d[0], 2, "1") == {} and T.series(b1, d[0], 2, "Y") == {}  # (C)
    assert T.series(b1, z, 2, "Y") == {}                                       # (D)
    assert T.series(b2, z, 13, "Y") == {} and T.series(b3, z, 13, "Y") == {}
    q = 33                                                                     # (E)
    cap = 18 * q
    th = {(b["j"], s): T.series(b, z, q, s) for b in bds for s in ("1", "Y", "YY")}
    th[(1, "ww")] = T.series(b1, z, q, "ww")

    def p3(x, y, w):
        return T._prod(T._prod(th[x], th[y], cap), th[w], cap)
    one = [(1, "1"), (2, "1"), (3, "1")]

    def sub(i, s):
        out = list(one)
        out[i] = (i + 1, s)
        return out
    yy = T._add(*[p3(*sub(i, "YY")) for i in range(3)])
    cross = []
    for i in range(3):
        for k in range(i + 1, 3):
            t = list(one)
            t[i], t[k] = (i + 1, "Y"), (k + 1, "Y")
            cross.append(p3(*t))
    lhs = T._times(p3((1, "ww"), (2, "1"), (3, "1")), F(1, 4))
    rhs = T._times(T._add(yy, T._times(T._add(*cross), 2)), 1 / T.KY)
    assert lhs and lhs[18] == (F(-3, 2), 0, 0, 0, 0, 0)
    assert T._add(lhs, T._times(rhs, -1)) == {}
    # R295: the automorphisms
    gs = [T.aut_group(b["G"]) for b in bds]
    assert all(len(g) == 103680 for g in gs)
    cw = T.colour_weak_symmetries(b1, gs[0])
    assert len(cw) == 24
    weyl = {x.tobytes() for x in gs[0][:51840]}
    assert not any(s.tobytes() in weyl for s in cw)
    assert len(T.phase_symmetries(b3, d[2], gs[2])) == 384
    s1, s2, s3, eps = T.global_colour_weak_symmetry(bds, d, gs[0], gs[1:])
    assert eps == -1 and (s1 @ s1 == np.eye(6, dtype=np.int64)).all()
    for s, b in zip((s1, s2, s3), bds, strict=True):
        assert (s @ b["G"] @ s.T == b["G"]).all()
