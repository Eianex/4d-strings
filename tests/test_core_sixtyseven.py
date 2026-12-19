"""core-67 (R1020-R1026): the 3-3-1 / SU(4)_c vev route in the 60 index-3 V* models (< 20 s)."""

import json
import random
from collections import Counter
from fractions import Fraction as Fr

from strings4d import core_sixtyseven as m

DATA = json.loads((m.c61.ROOT / "tests" / "data" / "core67.json").read_text())


def _synthetic(seed: int = 1):
    """Three SM families with random charge vectors fixed by a0 . e = Y, a vector-like pair, and
    a chiral pair of exotic triplets that cancels only at a0."""
    rng = random.Random(seed)
    a0 = (Fr(1, 6), Fr(-1, 2), Fr(1, 3), Fr(0))

    def vec(y):
        while True:
            e = [Fr(rng.randint(-3, 3), rng.choice([1, 2, 3])) for _ in range(3)]
            if sum(x * z for x, z in zip(e, a0[:3], strict=True)) == y:
                return tuple(e + [Fr(rng.randint(-2, 2))])
    mu = []
    for c, d, y in (("3", 2, Fr(1, 6)), ("3b", 1, Fr(-2, 3)), ("3b", 1, Fr(1, 3)),
                    ("1", 2, Fr(-1, 2)), ("1", 1, Fr(1))):
        mu += [(c, d, vec(y), 1) for _ in range(3)]
    e1, e2 = vec(Fr(1, 3)), vec(Fr(1, 3))
    mu += [("3", 1, e1, 1), ("3b", 1, tuple(-x for x in e2), 1)]
    return a0, mu


def test_r1021_solver_positive_control():
    """The exact partition solver recovers a0 on a synthetic three-family spectrum, and the
    exact family check accepts a0."""
    a0, mu = _synthetic()
    items = m.net_items(mu)
    sols = m.stage_solutions(items, m.Affine(4), 1)
    assert sols and any(all(m._dot(r, a0) == rhs for _, r, rhs in af.piv) for af in sols)
    assert m.exact_families(mu, a0)["fam"] == 3


def test_r1020_routes():
    """The 60 models: 3-3-1 in the 32 SU(3)^2 models, SU(4)_c in the 28 SU(4) models."""
    c = Counter()
    for r in DATA["scan"]:
        for e in r["embeddings"]:
            c[(r["group"], e["route"])] += 1
    assert c == Counter({("A4+A2+A2+A1+U1^7", "331"): 34, ("A4+A2+A2+A1+U1^7", "commuting"): 17,
                         ("A5+A2+A2+U1^7", "331"): 30, ("A4+A3+A1+A1+U1^7", "su4c"): 11,
                         ("A5+A3+A1+U1^7", "su4c"): 17})


def test_r1021_scan_summary():
    """No 3-3-1 hypercharge (any normalisation) gives exactly three families; the SU(4)_c route
    does in the 17 SU(6) x SU(4) x SU(2) models (30 hypercharges with k_Y <= 6 each)."""
    hits = Counter()
    for r in DATA["scan"]:
        for e in r["embeddings"]:
            hits[(r["group"], e["route"], e["hits"])] += 1
    assert hits[("A5+A3+A1+U1^7", "su4c", 30)] == 17
    assert all(n == 0 for (g, rt, n) in hits if rt != "su4c" or g != "A5+A3+A1+U1^7")


def test_r1021_recompute_one_331_and_one_su4c():
    """Recompute: a 3-3-1 embedding of model 0 has no solution at the partition stages; model 32
    (SU(4)_c) has the lowest k_Y = 8/3 with Y = (B - L)/2 + T_R-like."""
    g, mod = m.models()[0]
    e = next(x for x in m.embeddings(mod) if m.route(x) == "331")
    assert m.solve(mod, e, Fr(4), anomaly_free=False)["subspaces"] == 0
    g, mod = m.models()[32]
    (e,) = m.embeddings(mod)
    r = m.solve(mod, e, Fr(3), anomaly_free=True)
    assert [str(h["k_Y"]) for h in r["hits"]] == ["8/3", "8/3", "49/18", "49/18", "49/18",
                                                  "49/18", "26/9", "26/9", "26/9", "26/9"]
    assert r["hits"][0]["y"][11:15] == (Fr(1, 6),) * 3 + (Fr(-1, 2),)


def test_r1022_vacuum_summary():
    """Stored --vacuum run: a D-flat breaking vacuum in all 92 embeddings of the vev route
    (64 3-3-1, 28 SU(4)_c), F-flat to degree 6 in 82 of them."""
    rows = [e for r in DATA["vacuum"] for e in r["embeddings"]]
    assert len(rows) == 92
    assert all(e["dflat"]["feasible"] and e["dflat"]["fi_flat"] for e in rows)
    assert sum(1 for e in rows if e["fterms"] == 0) == 82


def test_r1023_r1024_candidates():
    """Stored --candidates run: the 17 models agree; only k_Y = 14/3 has a Y-preserving vacuum
    (hidden SU(6) broken); there exactly three light Q and a cubic top Yukawa."""
    sigs = set()
    for r in DATA["candidates"]:
        (e,) = r["embeddings"]
        ok = {(v["k_Y"], v["hidden_kept"], v["hidden_broken"]) for v in e["vacua"]}
        assert ok == {(k, False, k == "14/3") for k in
                      ("8/3", "49/18", "26/9", "19/6", "32/9", "73/18", "14/3", "97/18")}
        (v,) = [v for v in e["vacua"] if "support" in v]
        assert v["f_terms"] == 0 and v["top_cubic"]["lowest"] == 3
        assert v["mass_all"]["3,2,1/6"]["light"] == 3
        assert v["mass_all"]["1,2,1/2"]["light"] == 5
        sigs.add(json.dumps(v["mass_all"], sort_keys=True))
    assert len(DATA["candidates"]) == 17 and len(sigs) == 1


def test_r1021_any_normalisation():
    """Stored --anyy run on the 43 models without lattice hits: every stage including (1, 1),
    no positive-dimensional solution and no exact three-family point (any normalisation)."""
    rows = [(r["group"], e) for r in DATA["any_y"] for e in r["embeddings"]]
    assert len(DATA["any_y"]) == 43 and len(rows) == 75
    assert all(e["exact"] == 0 and e["positive_dim"] == 0 for _, e in rows)
