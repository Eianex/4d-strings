# ruff: noqa: E501
"""Targeted test of task t3-small (kept here, not in tests/, by the rules of the delegated work).  Run: python FILE   (under two minutes)."""

import json

import k_masses as km
import mpmath as mp
import numpy as np
from t2_vacuum import Model
from t3_point_exact import Base, Equations, Stab
from t3_point_fine import fine
from t3_small_decays import fewest
from t3_small_forces import CASES, forces
from t3_small_list import in_k
from t3_vacuum_physics import Physics

M = Model(km.DATA / "t3_vacuum_table.json.gz")
VAC = json.loads((km.DATA / "t3_small_vacua.json").read_text())
LIGHT = {"f": 4, "D": 4, "t": 4, "d": 2, "L": 1}
WANT = {"S1": (LIGHT, 8), "S2": (LIGHT, 14), "S3": ({"f": 12, "D": 8, "t": 8, "u": 1, "d": 3, "e": 1, "L": 1}, 5)}


def test_vacua():
    """W zero on the set to every order, V < 1e-50 with all D and all F, as many independent conditions as rank, hidden group broken except the pure SU(3), every pair in K."""
    stab, ph = Stab(M), Physics(M)
    for name, (c, need) in WANT.items():
        base, v = Base(M), VAC[name]
        for mono, x in v["extra"]:
            base.t.add([tuple(u) for u in mono], np.array(x))
        on = [int(i) for i in v["point"]]
        z = np.array([complex(float(a), float(b)) for a, b in v["point"].values()])
        p, r = fine(base, on, z)
        full = sorted(v["S"])
        e = Equations(base, full, M.generates_w(full)[1])
        s, _, _ = e.state(np.array([complex(p.get(i, 0)) for i in full]))
        g, t, (ok, got) = stab(on, z), ph.table(on), in_k(M, on)
        print(name, "V", r["V"], "conditions", s["need"], "rank", s["rank"], f"smallest {s['smallest']:.2f}", "left", g["left"], got, "up", t["up"], "udd", t["udd"], flush=True)
        assert not M.generates_w(full)[0] and mp.mpf(r["V"]) < 1e-50 and s["need"] == s["rank"] == need
        assert (g["left"], g["U(1)"]) == (0, 0) and ok and got == c and t["udd"] > 0


def test_antitriplets():
    """Second weight of an antitriplet: highest minus rb, not ra (the error that made udd and uude vanish)."""
    ph = Physics(M)
    d = M.v[ph.light([int(i) for i in VAC["S1"]["point"]])["d"][0]]
    assert tuple(ph.sub(d, ph.rb)) in ph.ix and tuple(ph.sub(d, ph.ra)) not in ph.ix


def test_udd_at_content_of_a():
    """The registered statement that udd vanishes in the classes of minimal content is false: there is a term with 6 vevs."""
    s, ph = json.loads((km.DATA / "t3_point_sets.json").read_text())["content of A"]["S"], Physics(M)
    lt = ph.light(s)
    n = [fewest(M, s, [x + y + z for x, y, z in zip(M.v[u], ph.sub(M.v[a], ph.rb), ph.sub(M.v[b], ph.th), strict=True)]) for u in set(lt["u"]) for i, a in enumerate(lt["d"]) for b in lt["d"][i + 1 :]]
    assert ph.table(s)["udd"] == 1 and min(x for x in n if x is not None) == 6


def test_forces():
    x = CASES["S1, S2"]
    one, two = forces([(5e13, x)]), forces([(4e12, {**x, "t": 0}), (5e13, {"t": 4})])
    print(f"S1: pairs at 5e13 GeV miss {one[0]:.2f}; triplets at 5e13 and the rest at 4e12 {two[0]:.2f}")
    assert forces([(3e3, x)]) is None and abs(one[0] - 0.42) < 0.03 and two[0] < 0.1


if __name__ == "__main__":
    test_antitriplets()
    test_udd_at_content_of_a()
    test_forces()
    test_vacua()
    print("ok")
