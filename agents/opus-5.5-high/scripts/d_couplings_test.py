# ruff: noqa: E501
r"""Targeted test of d-couplings, with files of the repository only.  M15 = 3D9BBDB6B447: the cubic list and its exact sizes against the signed table of relations-4 (two programs), equal textures of a triplet
coupling and the Yukawa that shares a field with it, the bound on a light state, and the forces with one dangerous pair.
Run (from agents/opus-5.5-high/scripts): python d_couplings_test.py
"""

import contextlib
import io
import json
import shutil
import tempfile
from collections import defaultdict

import d_couplings as dc
import numpy as np
from d_couplings_m15 import LAM, exact4, names
from generic_count_lib import Model
from m15_physics_floor import miss
from m15_physics_sizes import points
from relations4_minors import Degrees

KEY = "3D9BBDB6B447"
DATA = dc.DATA
TERMS = json.load(open(DATA / "d_couplings_terms.json"))
LOW = json.load(open(DATA / "d_couplings_m15.json"))


def start():
    import relations3_labels as la

    d = tempfile.mkdtemp()
    dc.SCR = d
    shutil.copy(DATA / "relations3_def_3d9b.json", f"{d}/def_{KEY}.json")
    with contextlib.redirect_stdout(io.StringIO()):
        la.labels(f"{d}/def_{KEY}.json", f"{d}/L_{KEY}.pkl")
    return d, Model(f"{d}/L_{KEY}.pkl")


def test_cubics(m):
    got = dc.sizes(dc.engine(KEY), m, dc.cubics(m))
    assert got == TERMS[KEY]["cubics"] and len(got) == 25
    # the same sizes from the signed cubics of the other program
    d, f = (json.load(open(DATA / n)) for n in (f"relations4_{KEY}_quartic.json", f"a2cubed_{KEY}_fields.json"))
    g, sm = np.rint(m.d["gram"]).astype(np.int64), np.array(m.d["sm"], dtype=np.int64)

    def rest(q):
        a, b, c = (2 * int(q @ g @ s) // int(s @ g @ s) for s in sm)
        return tuple((6 * q - 2 * (2 * a + b) * sm[0] - 2 * (a + 2 * b) * sm[1] - 3 * c * sm[2]).tolist())

    n, by = names(m), {}
    for j, p in enumerate(m.c.p.tolist()):
        by.setdefault((tuple(p), tuple(m.c.r[j].tolist())), j)
    own = [next(by[k] for k in ((rest(np.array(x["charge"], dtype=np.int64)), tuple(s * v for v in x["r"])) for s in (1, -1)) if k in by) for x in f["fields"]]
    c3 = defaultdict(float)
    for s, v in d["C3"]:
        k = tuple(sorted(n[own[i]] for i in s))
        c3[k] = max(c3[k], abs(v))
    for r in got:
        k = tuple(sorted(x if x[0] != "1" else x[1:] for x in r["fields"]))
        assert abs(c3[k] - 2 ** (-r["n"] / 6)) < 1e-6, (r, c3[k])


def test_quartics(m):
    n, lam = names(m), exact4(m)
    at = {x: j for j, x in enumerate(n)}
    rows = [r for v in LOW["quartics"].values() for r in v]
    assert len(rows) == 12 and all(abs(lam[tuple(sorted(at[x] for x in r[:4]))] - r[4]) < 1e-5 and m.c.allowed([at[x] for x in r[:4]]) for r in rows)
    assert abs(LAM - json.load(open(DATA / f"relations4_{KEY}_quartic.json"))["Lambda"]) < 1e-12


def test_textures(m):
    """A Yukawa and a triplet coupling with one field in common: the same least degree for every other field in its place, and the same exact cubic size."""
    n = names(m)
    at = {x: j for j, x in enumerate(n)}
    g = Degrees(m, [m.c.name.index(v) for v in points()[0][1]])
    c, seen = LOW["cubics"], 0
    for a in (t for k in ("up", "down", "lepton") for t in c[k]):
        for b in (t for k in ("T Q L", "T u d", "Tb Q Q", "Tb u e") for t in c[k]):
            for f in set(a[:3]) & set(b[:3]):
                A, B = ([at[x] for x in t[:3] if x != f] for t in (a, b))
                assert a[3] == b[3] and all(g(j, *A) == g(j, *B) for j, t in enumerate(m.type) if t == m.type[at[f]])
                seen += 1
    assert seen == 6


def test_bound():
    """|w_f| <= (y + rest of the row) / |entry| for every light eigenvector w of a random matrix."""
    rng = np.random.default_rng(0)
    for _ in range(200):
        y = (rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))) * 10.0 ** rng.uniform(-4, 0, (3, 3))
        _, s, w = np.linalg.svd(y)
        for k in range(3):
            v = w[k].conj()
            for i in range(3):
                for f in range(3):
                    assert abs(v[f]) <= (s[k] + np.linalg.norm(np.delete(y[i], f))) / abs(y[i, f]) * (1 + 1e-9)


def test_contents():
    d = json.load(open(DATA / "d_couplings_table.json"))
    assert all(not r["T"] and r["path"][0]["A"]["any two"] is None and r["path"][0]["B"]["any two"] == 7 for r in d["A2875013B181"])
    assert all(not any(r["cubics"][k] for k in ("T Q L", "T u d", "Tb Q Q", "Tb u e")) for r in d["0D0A9B9832EE"])
    p = [("d", 1, True), ("d", 5, False), ("L", 4, False), ("e", 4, False), ("W", 1, False)]
    assert miss(1e-4, 1.0, 1e4, p)[0] < 0.01 and miss(1e-4, 1.0, 1e4)[0] > 2.8


if __name__ == "__main__":
    tmp, model = start()
    try:
        for name, f in list(globals().items()):
            if name.startswith("test_"):
                f(*([model] if name in ("test_cubics", "test_quartics", "test_textures") else []))
                print(name, "ok", flush=True)
    finally:
        shutil.rmtree(tmp)
