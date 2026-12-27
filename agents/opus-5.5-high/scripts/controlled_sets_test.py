# ruff: noqa: E501
"""Checks on the stored results of the task controlled-sets, from the data alone (no label file, no scipy): pytest agents/opus-5.5-high/scripts/controlled_sets_test.py"""

import json
from pathlib import Path

import mpmath as mp

DATA = Path(__file__).resolve().parents[1] / "data"


def test_zero_at_every_degree():
    """The exported zero: D of the hidden U(1) and of the rotations, and the only F there is, in 60 digits from whole-number charges and the stored terms."""
    d = json.loads((DATA / "controlled_sets_exact_check.json").read_text())
    mp.mp.dps = 70
    z = [mp.mpc(*map(mp.mpf, a)) for a in d["log vevs (then log of the unknowns of the null vector)"]]
    x = [mp.exp(a) for a in z]
    u, v = int(d["charges (rows) times"]), mp.mpf(0)
    for q, t in zip(d["charges"], d["D: sum |v|^2 charge = -trace / (48 pi^2 times)"], strict=True):
        a, b = (t.split("/") + ["1"])[:2]
        v += (mp.fsum(c * abs(y) ** 2 for c, y in zip(q, x, strict=True)) / u + mp.mpf(a) / int(b) / (48 * mp.pi**2) / u) ** 2
    for e in d["raising operators on the vevs"]:
        v += abs(mp.fsum(c * mp.conj(x[i]) * x[j] for i, j, c in e)) ** 2
    f = {}
    for r, e, c, _ in d["terms of F (equation, exponents, coefficient)"]:
        f[r] = f.get(r, 0) + mp.mpc(*map(mp.mpf, c)) * mp.exp(mp.fsum(k * z[i] for i, k in e))
    assert len(f) == 1 and v + sum(abs(a) ** 2 for a in f.values()) < mp.mpf(10) ** -100
    assert max(abs(a) for a in x) < 0.3


def test_no_other_equation():
    """Every other neutral field: no term by charge classes, by a whole-number certificate checked here again, or (two of them) by the integer programme."""
    d = json.loads((DATA / "controlled_sets_exact_facts.json").read_text())
    n = 0
    for v in d["certificates"].values():
        a, b, w, eq = v["A"], v["b"], v["l"], v["equalities"]
        assert all(sum(x * r[i] for x, r in zip(w, a, strict=True)) >= 0 for i in range(len(a[0])))
        assert sum(x * y for x, y in zip(w, b, strict=True)) < 0 and min(w[eq:]) >= 0
        n += 1
    assert n == 19 and sum(v.startswith("integer programme: never") for v in d["proofs"].values()) == 2


def test_forces_table():
    """Counts quoted in the report: with three or more Q pairs almost every content can join the couplings, with none almost none."""
    d = json.loads((DATA / "controlled_sets_forces.json").read_text())["contents"]
    n = {}
    for v in d.values():
        n.setdefault(min(v["pairs"].get("Q", 0), 3), []).append(v["miss at best m_S"] <= 0.5)
    print({k: (sum(v), len(v)) for k, v in sorted(n.items())})
    assert sum(n[3]) / len(n[3]) > 0.9 and sum(n[0]) / len(n[0]) < 0.02
    assert d["40658D881442"]["miss at best m_S"] <= 0.01


def test_identity_forbids_all_pairs_in_w():
    """With mu from K and the three determinants allowed, (1 + nL + ne - nQ - nd) mod 3 = 0 for the pairs with mass from K: never zero pairs; only two characters keep the proton."""
    d = json.loads((DATA / "controlled_sets_joint.json").read_text())
    n = 0
    for v in d.values():
        assert set(v["(1 + nL + ne - nQ - nd) mod 3"]) <= {"0"} and "none" not in v["pairs from K when the three matrices are full"]
        n += sum(v["(1 + nL + ne - nQ - nd) mod 3"].values())
    assert n == 490 and {g["class"] for v in d.values() for g in v["good"]} == {61, 69}
