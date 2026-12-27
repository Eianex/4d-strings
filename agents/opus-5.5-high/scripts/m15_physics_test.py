# ruff: noqa: E501
r"""Targeted test of m15-physics, with files of the repository only: unbroken symmetry of M15, class of the extra pair, couplings that let it decay and that exchange protons for leptons, dangerous d pairs, light spectra of the 34 contents.
Run (from agents/opus-5.5-high/scripts): python m15_physics_test.py
"""

import contextlib
import io
import json
import tempfile

import m15_physics_floor as fl
import m15_physics_light as li
import m15_physics_pair as pa
import relations3_labels as la
from generic_count_lib import inside
from m15_physics_sizes import DATA, Point, points


def test_point():
    name, on, logs, *_ = points()[0]
    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
        la.labels(DATA / "relations3_def_3d9b.json", f"{tmp}/L.pkl")
        p = Point(f"{tmp}/L.pkl", on, logs)
    m, g = p.m, p.g
    assert li.group(m, p.on) == (1, [3])                                      # hypercharge and one Z3: no B - L, no matter parity
    assert {k: len(v) for k, v in li.neutral(p).items()} == {0: 51, 1: 47, 2: 28}
    ok = lambda *k: inside(p.b, m.t - sum(m.x[g[z][0]] for z in k))  # noqa: E731
    k0 = lambda *k: inside(p.b, sum(m.x[g[z][0]] for z in k))  # noqa: E731
    assert k0("X", "Xb") and not ok("X", "Xb") and not k0("Q", "Xb") and not ok("Q", "Xb")       # mass from K only, no mixing with the families
    assert ok("X", "L", "d") and ok("X", "Q", "Q", "Hd") and ok("Xb", "u", "d", "Hu")
    assert not any(ok(*z) for z in (("Q", "d", "L"), ("u", "d", "d"), ("L", "Hu"), ("Q", "Q", "Q", "L"), ("u", "u", "d", "e")))
    assert k0("Q", "d", "L") and k0("u", "d", "d")                             # s = 0 of R2404
    dang = 0
    for v in p.st["d"].values():
        w = [j for u in p.st["db"].values() if inside(p.b, m.t - m.x[v[0]] - m.x[u[0]]) for j in u]
        a = all(inside(p.b, m.t - m.x[v[0]] - m.x[g[x][0]] - m.x[g[y][0]]) for x, y in (("Q", "L"), ("u", "d")))
        b = inside(p.b, m.t - m.x[w[0]] - 2 * m.x[g["Q"][0]]) and inside(p.b, m.t - m.x[w[0]] - m.x[g["u"][0]] - m.x[g["e"][0]])
        dang += len(w) * (a or b)
    assert dang == 5 and len([t for t in m.type if t == "db"]) == 6


def test_operators():
    assert pa.spoils("L", 1) == "Hd Xb" and pa.spoils("Q", 2) == "Q Xb" and all(pa.spoils(k, 0) is None for k in "QudLe")
    assert pa.operators("Q", 0, 3) == [("d", "L", "X")]
    assert pa.exchange("d", pa.operators("d", 0))[0] == 6 and pa.exchange("Q", pa.operators("Q", 0))[0] == 7


def test_contents():
    d = json.load(open(DATA / "m15_physics_pair.json"))["contents"]
    key = next(k for k in d[0] if k.startswith("pattern"))
    good = [(r["key"], k[0], k[2]) for r in d for k in r[key] if k[1] == "light spectrum kept"]
    assert len(d) == 34 and len({g[0] for g in good}) == 19 and sum(g[1] == '{"Q": 1}' for g in good) == 15
    assert all("{0: 1, 2: -1, 1: 0}" in g[2] and "1: 1" not in g[2] for g in good)              # the extra pair always has the class of the Higgs


def test_floor():
    assert fl.miss(1e-4, 1e-4, 1e4)[0] == 0 and fl.miss(1e-4, 1e-1, 3e3)[0] > 2


if __name__ == "__main__":
    for name, f in list(globals().items()):
        if name.startswith("test_"):
            f()
            print(name, "ok", flush=True)
