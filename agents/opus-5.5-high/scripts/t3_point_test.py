# ruff: noqa: E501
"""Targeted test of task t3-point-a (kept here, not in tests/, by the rules of the delegated work).  Run: python FILE   (about two minutes)."""

import json
from pathlib import Path

import mpmath as mp
import numpy as np
from t2_vacuum import Model
from t3_point_a import hidden
from t3_point_exact import Base, Equations, Stab
from t3_point_fine import fine
from t3_point_forces import OLD, miss
from t3_vacuum_physics import Physics
from t3_vacuum_split import content_of

DATA = Path(__file__).parent.parent / "data"
M = Model(DATA / "t3_vacuum_table.json.gz")
VAC = json.loads((DATA / "t3_point_vacua.json").read_text())
SETS = json.loads((DATA / "t3_point_sets.json").read_text())
KINDS = {"0 0 0 0", "0 0 1 0", "0 0 0 1/2", "0 0 0 -1/2", "1 0 0 1/6", "0 1 0 -1/6"}  # neutral or with fractional charge
WANT = {  # content, hidden generators left (the pure SU(3) apart), hidden U(1)s left, rank of the up and down matrices
    "P34": ({"f": 8, "L": 2, "D": 4, "t": 4, "d": 2}, 0, 0, 3, 3), "P36": ({"f": 8, "L": 2, "D": 6, "t": 4, "d": 2}, 0, 0, 3, 3), "P44": ({"f": 10, "L": 1, "D": 8, "t": 6, "d": 2}, 0, 0, 2, 3),
    "P29": ({"f": 10, "L": 2, "D": 6, "t": 3}, 3, 0, 1, 1), "P53": ({"f": 12, "L": 3, "D": 8, "t": 4, "d": 5}, 10, 2, 1, 0),
}  # fmt: skip

DECAY = {"P34": (12, 16), "P36": (6, 8), "P44": (12, 16), "P29": (0, 4), "P53": (28, 40)}  # number of u d d and u u d e combinations allowed


def content(s):
    return {k: v for k, v in content_of(M, s).items() if v}


def test_vacua():
    """W forbidden to every order, V < 1e-50 with all D and all F of the terms kept, dF of full rank on the set (the fields at zero give mass too), group and content at the point."""
    base, stab, ph = Base(M), Stab(M), Physics(M)
    clean = list(base.t.I)
    for name, (c, left, u1, up, down) in WANT.items():
        v = VAC[name]
        base.t.I[:] = clean
        for mono, x in v["extra"]:
            base.t.add([tuple(u) for u in mono], np.array(x))
        on = [int(i) for i in v["point"]]
        z = np.array([complex(float(a), float(b)) for a, b in v["point"].values()])
        p, r = fine(base, on, z)
        full = sorted(v["S"])
        e = Equations(base, full, M.generates_w(full)[1])
        y, err = e.solve(np.array([complex(p.get(i, 0)) for i in full]), np.vdot(z, z).real, 1 / np.abs(z).max() ** 2)
        s, _, _ = e.state(y)
        g, t = stab(on, z), ph.table(on)
        print(name, "V", r["V"], "| conditions", s["need"], "rank", s["rank"], f"smallest {s['smallest']:.1e}", "| left", g["left"], g["U(1)"], "| content", content(on), "| up", t["up"], "udd", t["udd"], "uude", t["uude"], t["H_d choices"][0], flush=True)
        assert not M.generates_w(on)[0] and not M.generates_w(full)[0] and mp.mpf(r["V"]) < 1e-50 and err < 1e-11
        assert s["need"] == s["rank"] and content(on) == content(full) == c and (g["left"], g["U(1)"]) == (left, u1) and set(g["U(1) felt by"]) <= KINDS and set(g["the rest felt by"]) <= {"0 0 0 0"}
        assert (t["up"], t["H_d choices"][0]["down"], t["udd"], t["uude"]) == (up, down, *DECAY[name])  # not zero: corrected in t3-small


def test_sets():
    ph = Physics(M)
    for name, v in SETS.items():
        w, xs = M.generates_w(v["S"])
        t = ph.table(v["S"])
        print(name, "| N", v["N"], "| sources", len(xs), "|", content(v["S"]), "| QdL", t["H_d choices"][0]["QdL"], "udd", t["udd"])
        assert not w and t["udd"] > 0 and ("forbidden" in name) == (t["H_d choices"][0]["QdL"] == 0)


def test_hidden():
    assert hidden(M) == 0


def test_forces():
    a = {"n": 1, "t": 1}
    one, two = miss(a, 3e3, 1, start=OLD, yukawa=False)[0], miss(a, 3e3)[0]
    print(f"A: miss at one loop {one:.2f}, at two loops {two:.2f}")
    assert abs(one - 0.86) < 0.01 and abs(two - 1.08) < 0.01


if __name__ == "__main__":
    test_vacua()
    test_sets()
    test_hidden()
    test_forces()
    print("ok")
