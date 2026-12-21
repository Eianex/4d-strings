"""R200-: F-flat vacua to higher degree at P2 (astra's line #130), opus-5.5-high (2026-12-16).

The vacua in tests/data/astra_line10_vacua.json were found with strings4d.vacuum_search
(scripts/astra_line10_vacua.py). Here they are re-checked with the exact functions of
strings4d.exotic_masses, independently of the search code: D-flatness with the stored integer
weights, no two vevs in one multiplet of a broken group, no rule-passing F-source up to the stated
degree (exotic_masses.f_sources), and (slow) the generic ranks of every mass matrix up to degree 8.
The search code itself is checked against exotic_masses: same invariant monomials, same
rule verdicts. Note: notes/astra-line10.md.
"""

import json
import os
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from test_astra_line9 import P2, _script, p2

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "tests" / "data" / "astra_line10_vacua.json"
VACUA = json.loads(DATA.read_text())

_K: dict = {}


def kept():
    """Fields of SO(8) x SU(2)_s x SU(3) at P2, the 123 vev candidates and their ids."""
    if not _K:
        import strings4d.exotic_masses as E
        d = p2()
        kf = [d["facs"][i] for i in (0, 1, 2)]
        fs = E.fields_of(d["sec"], d["m"], kf, d["y"])
        cand = [f for f in fs if f.nonabelian_singlet() and f.y == 0]
        _K.update(fs=fs, kf=kf, cand=cand, ids=[d["v"].field_id(f) for f in cand])
    return _K


def vevs(name):
    k = kept()
    return [k["cand"][k["ids"].index(x)] for x in VACUA[name]["vevs"]]


def test_finder_monomials_match_vevtable():
    """vacuum_search.Finder finds the same rule-passing invariant monomials among the 123
    candidates as exotic_masses.VevTable (degrees 3-6: 89, 54, 1226, 2474, the R175 counts)."""
    import strings4d.exotic_masses as E
    import strings4d.vacuum_search as V
    k = kept()
    cand = k["cand"]
    assert len(cand) == 123
    fd = V.Finder(cand)
    mono = V.invariant_monomials(fd, 6)
    assert Counter(len(m) for m in mono) == {3: 89, 4: 54, 5: 1226, 6: 2474}
    tab = E.VevTable(cand, 6)
    zero = tuple(Fraction(0) for _ in range(24))
    ref = {ms for ms in tab.find(zero, 2, 6) if E.rules_ok(E._parts([], ms, cand)) == "pass"}
    assert ref == set(mono)


def test_finder_rules_match_rules_ok():
    """Finder.rules gives the verdict of exotic_masses.rules_ok on every multiset completing
    a few mass terms X Xbar (up to four vevs), and finds exactly VevTable's multisets."""
    import strings4d.exotic_masses as E
    import strings4d.vacuum_search as V
    d = p2()
    k = kept()
    fs, cand = k["fs"], k["cand"]
    fd = V.Finder(cand)
    tab = E.VevTable(cand, 4)
    classes = E.mass_classes(fs, k["kf"], 2, 1)
    checked = 0
    for _, xs, xbs in classes:
        for i, j in list(zip(xs, xbs, strict=False))[:3]:
            if i == j:
                continue
            ext = [fs[i], fs[j]]
            tgt = tuple(-(a + b) for a, b in zip(fs[i].u1, fs[j].u1, strict=True))
            for n in range(1, 5):
                rows = fd.find_k(-fd.key(fs[i].u1) - fd.key(fs[j].u1), n)
                assert {tuple(r) for r in rows.tolist()} == set(tab.find(tgt, n, n))
                ok = fd.rules(ext, rows)
                ref = [E.rules_ok(E._parts(ext, tuple(r), cand)) == "pass" for r in rows.tolist()]
                assert ok.tolist() == ref
                checked += len(rows)
    assert checked > 100
    assert d["colour"] == 2


P2_VACUA = sorted(k for k, v in VACUA.items() if v["point"] == [list(x) for x in P2])


@pytest.mark.parametrize("name", P2_VACUA)
def test_vacuum_flat(name):
    """R200/R201: each stored P2 vacuum is exactly D-flat (positive integer |vev|^2 cancelling
    the FI term of the anomalous U(1)), conflict free, and has no rule-passing F-source up to its
    degree d0 (mssm4: 4; frac6, qlift6, mssm6: 6; frac7: 7; frac8: 8)."""
    import strings4d.exotic_masses as E
    d = p2()
    rec = VACUA[name]
    assert rec["point"] == [list(x) for x in P2] and rec["weak"] == "s"
    S = vevs(name)
    w = rec["weights"]
    assert len(w) == len(S) + 1 and all(x > 0 for x in w)
    for j in range(24):
        assert sum(wi * f.u1[j] for wi, f in zip(w, S, strict=False)) + w[-1] * d["an"][j] == 0
    assert E.conflict_free(S, [d["facs"][i] for i in (3, 4, 5, 6)])
    assert E.f_sources(kept()["fs"], S, rec["d0"]) == []


EXPECTED = {  # (rank, n, nbar) per class, in exotic_masses.mass_classes order
    "frac6": [(72, 72, 72), (0, 3, 0), (9, 9, 12), (8, 8, 8), (0, 3, 0), (5, 8, 5),
              (32, 32, 32), (1, 4, 1)],
    "frac7": [(72, 72, 72), (0, 3, 0), (9, 9, 12), (8, 8, 8), (0, 3, 0), (4, 8, 5),
              (32, 32, 32), (1, 4, 1)],
    "qlift6": [(72, 72, 72), (0, 3, 0), (9, 9, 12), (8, 8, 8), (0, 3, 0), (4, 8, 5),
               (32, 32, 32), (1, 4, 1)],
    "mssm4": [(72, 72, 72), (0, 3, 0), (9, 9, 12), (8, 8, 8), (0, 3, 0), (4, 8, 5),
              (32, 32, 32), (1, 4, 1)],
    "mssm6": [(72, 72, 72), (0, 3, 0), (8, 9, 12), (8, 8, 8), (0, 3, 0), (4, 8, 5),
              (32, 32, 32), (1, 4, 1)],
    "frac8": [(72, 72, 72), (0, 3, 0), (6, 9, 12), (8, 8, 8), (0, 3, 0), (2, 8, 5),
              (32, 32, 32), (0, 4, 1)],
}


@pytest.mark.skipif(not SLOW, reason="mass matrices up to degree 8, ~1.5 min per vacuum")
@pytest.mark.parametrize("name", sorted(EXPECTED))
def test_vacuum_masses(name):
    """R200/R201: generic ranks up to degree 8 (exotic_masses.mass_rank). Every fractionally
    charged pair is massive (72 + 8 + 32 = 112) in every stored vacuum; the extra quark doublet
    pair (last class) is massive too. The (1,2)_0 class is self-conjugate: its rank is also
    checked as twice a maximum matching of the general graph (antisymmetric mass matrix)."""
    import networkx as nx

    import strings4d.exotic_masses as E
    k = kept()
    fs = k["fs"]
    S = vevs(name)
    tab = E.VevTable(S, 6)
    got = []
    for _, xs, xbs in E.mass_classes(fs, k["kf"], 2, 1):
        r, nx_, nxb, al = E.mass_rank(fs, xs, xbs, S, 8, xs is xbs, tab)
        got.append((r, nx_, nxb))
        if xs is xbs:
            g = nx.Graph()
            g.add_nodes_from(xs)
            for a in xs:
                for b in xs:
                    if a < b and E.mass_rank(fs, [a], [b], S, 8, False, tab)[0]:
                        g.add_edge(a, b)
            assert 2 * len(nx.max_weight_matching(g, maxcardinality=True)) == r
    assert got == EXPECTED[name]


@pytest.mark.skipif(not SLOW, reason="Yukawa couplings up to degree 9, about 1 min each")
@pytest.mark.parametrize("name", ["mssm4", "mssm6"])
def test_mssm_light_higgs_and_top(name):
    """R201: in the mssm vacua exactly one H_u (sector g^4) has no mass term up to degree 8;
    it couples to the top at degree 4 (Q from g^3, which has no mass term with the Qbar)."""
    import strings4d.exotic_masses as E
    v = _script()
    k = kept()
    fs, kf = k["fs"], k["kf"]
    S = vevs(name)
    tab = E.VevTable(S, 6)
    hu, hd = v.of_kind(fs, kf, 2, 1, "Hu"), v.of_kind(fs, kf, 2, 1, "L")
    light = [h for h in hu if all(E.coupling_degree([x, h], kf, S, tab, 8, 2) is None for x in hd)]
    assert len(light) == 1 and light[0].t == 4
    q, u = v.of_kind(fs, kf, 2, 1, "Q"), v.of_kind(fs, kf, 2, 1, "u")
    qb = [f for f in fs if kf[2].labels(f.hw) == (1, 0) and kf[1].labels(f.hw)[0] == 1
          and f.y == Fraction(-1, 6)]
    lq = [x for x in q if all(E.coupling_degree([x, y], kf, S, tab, 8, 2) is None for y in qb)]
    assert [x.t for x in lq] == [0, 3]
    degs = [E.coupling_degree([a, b, light[0]], kf, S, E.VevTable(S, 6), 9, 2)
            for a in lq for b in u]
    assert min(x for x in degs if x is not None) == 4


def test_fi_scale_and_charges():
    """R203: Tr Q_A = a.a = 5184 at P2 (|a| = 72), the normalized anomalous charges of the vev
    candidates lie in {-5/6, -2/3, -1/2, 0, 1/6, 1/3, 1/2}; the vevs that give the degree-4 top
    coupling have charge +1/6, so the FI term does not fix their size: in the mssm4 vacuum every
    |vev|^2 / lambda ranges from 0 to infinity over the D-flat cone."""
    import strings4d.vacuum_search as V
    from strings4d.three_family_point import dot
    d = p2()
    an = d["an"]
    assert dot(an, an) == 5184
    assert sum(f.n * int(np.prod(f.dims)) * dot(f.u1, an) for f in d["fa"]) == 5184
    qs = Counter(dot(f.u1, an) / 72 for f in kept()["cand"])
    assert set(qs) == {Fraction(x, 6) for x in (-5, -4, -3, 0, 1, 2, 3)}
    rg = V.fi_vev_ranges(vevs("mssm4"), an, 5184.0)
    assert all(lo <= 1e-9 and hi is None for lo, hi in rg)
    assert abs(V.vev_over_mp(1.0, 5184, 5184) - (0.5 / (192 * np.pi ** 2)) ** 0.5) < 1e-12


K53 = [("002001", "010011", "s"), ("002001", "111000", "t"), ("010011", "002001", "s"),
       ("010011", "100020", "t"), ("100020", "101011", "t"), ("100020", "111000", "s"),
       ("101011", "002001", "t"), ("101011", "120001", "s"), ("111000", "100020", "s"),
       ("111000", "120001", "t"), ("120001", "010011", "t"), ("120001", "101011", "s")]


@pytest.mark.skipif(not SLOW, reason="12 full spectra, about 10 min")
def test_k53_twelve_points_same_content():
    """R202: at the 12 k_Y = 5/3 points with copy 0 unshifted the massless spectrum has the
    same content in every invariant checked: the multiplets of the whole unbroken group by
    (twist sector, dimension, multiplicity), the SM-charged fractional ones by dimension, the
    mass classes of the kept group, the 123 vev candidates, and Tr Q_A = a.a = 5184."""
    import strings4d.exotic_masses as E
    from strings4d.three_family_point import dot
    v = _script()
    sig = set()
    for y2, y3, weak in K53:
        pt = ((0, 0, 0, 0), tuple(int(c) for c in y2), tuple(int(c) for c in y3))
        m, sec, facs, colour, wk, other, hidden, y, an = v.setup(pt, weak)
        fa = E.fields_of(sec, m, facs, y)
        kept_ = [i for i in range(len(facs)) if i not in [other] + hidden or
                 (i in hidden and len(facs[i].pos) == 12)]
        kf = [facs[i] for i in kept_]
        fs = E.fields_of(sec, m, kf, y)
        c, w = kept_.index(colour), kept_.index(wk)
        cls = tuple(sorted((str(k[1]), len(xs), len(xbs), E.fractional(fs[xs[0]], kf, c, w))
                           for k, xs, xbs in E.mass_classes(fs, kf, c, w)))
        frac = Counter(int(np.prod(f.dims)) for f in fa
                       if E.sm_charged(f, colour, wk) and E.fractional(f, facs, colour, wk))
        sig.add((tuple(sorted(Counter((f.t, int(np.prod(f.dims)), f.n) for f in fa).items())),
                 tuple(sorted(frac.items())), cls,
                 sum(1 for f in fs if f.nonabelian_singlet() and f.y == 0), dot(an, an)))
    assert len(sig) == 1


OTHER = sorted(k for k, v in VACUA.items() if v["point"] != [list(x) for x in P2])


@pytest.mark.skipif(not SLOW, reason="spectrum of another point and its mass matrices, ~3 min")
@pytest.mark.parametrize("name", OTHER)
def test_other_point_vacuum(name):
    """R202: vacua at two other k_Y = 5/3 points (other weak SU(2) / other hidden SU(2)
    position): exactly D-flat, conflict free, no F-source up to degree d0, and every
    fractionally charged pair massive up to degree 8 (generic rank)."""
    import strings4d.exotic_masses as E
    v = _script()
    rec = VACUA[name]
    pt = tuple(tuple(x) for x in rec["point"])
    m, sec, facs, colour, wk, other, hidden, y, an = v.setup(pt, rec["weak"])
    keep = [i for i in range(len(facs)) if i not in [other] + hidden
            or (i in hidden and len(facs[i].pos) == 12)]
    kf = [facs[i] for i in keep]
    fs = E.fields_of(sec, m, kf, y)
    cand = [f for f in fs if f.nonabelian_singlet() and f.y == 0]
    ids = [v.field_id(f) for f in cand]
    S = [cand[ids.index(x)] for x in rec["vevs"]]
    w = rec["weights"]
    assert all(x > 0 for x in w)
    for j in range(24):
        assert sum(wi * f.u1[j] for wi, f in zip(w, S, strict=False)) + w[-1] * an[j] == 0
    assert E.conflict_free(S, [facs[i] for i in range(len(facs)) if i not in keep])
    assert E.f_sources(fs, S, rec["d0"]) == []
    mr = v.mass_report(fs, kf, keep.index(colour), keep.index(wk), S, 8)
    assert sum(x["rank"] for x in mr if x["fractional"]) == 112
    assert all(x["full"] for x in mr if x["fractional"])
