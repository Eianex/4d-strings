"""R400-: full scan of the unprotected SU(3)^3 points (R354), cheapest first.

Usage: python scripts/astra_line17_scan.py plane2 OUTDIR [SECONDS] [SHARD] [NSHARDS]
       python scripts/astra_line17_scan.py nets OUTDIR [SECONDS] [SHARD] [NSHARDS]
       python scripts/astra_line17_scan.py plane3 OUTDIR [SECONDS] [SHARD] [NSHARDS]

The 3 x 5850 level-matched points (s0, s2, s3) of the three SU(3)^3 copy-1 shifts where the
glue-phase criterion of R350 fails for at least one copy-1 (SU(3), SU(2)) pair
(astra_line16_nonuniversal.failing_points). Three observations make the full scan cheap:

* the plane-2 sectors (1, g^3), (g^3, 1), (g^3, g^3) only see 3h, and 3h mod the lattice only
  depends on the shift coordinates a mod 2: the plane-2 b' of a copy-1 factor (and its whole
  rigid threshold) is a function of (s1, a mod 2). Likewise plane 3 of (s1, a mod 3);
* the right-moving labels of the g^-2 / g^-3 traces in string_thresholds.plane_betas do not
  depend on the point (checked; cached here), and the LLL reductions only depend on the model
  (cached);
* y > 0 needs plane 2 not to push against it: on the R354 sample plane 2 gives
  b'_3 - b'_2 in {0, -8, -16, -32} and X_2 = 2.067 (R352), plane 3 at most +6 with
  X_3 ~ 2.53 (R356), so b'_3 - b'_2 = -8 already leaves y = -0.11. The stages are therefore

  1. plane2: plane-2 b' of all copy-1 factors per class (s1, a mod 2) (3375 classes);
  2. nets: for the points with a failing pair of plane-2 b'_3 - b'_2 >= -8 (BOUND2), the net
     (3, 2) count of the copy-1 pairs;
  3. plane3: for the three-family failing pairs among them, plane-3 b' per class (s1, a mod 3).

Author: opus-5.5-high (2026-12-16), astra's line (#130). Note: notes/astra-line17.md.
"""

from __future__ import annotations

import copy
import json
import sys
import time
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests"), str(ROOT / "scripts")]

BOUND2 = -8.0
_RIGHTS: dict = {}
_INSTALLED: list = []


def install_caches():
    """Memoise strings4d.leech.lll_gram (its inputs only depend on the model here)."""
    if _INSTALLED:
        return
    import strings4d.leech as L
    import strings4d.z6ii_chirality as ZC
    import strings4d.z6ii_g3 as G3
    orig = L.lll_gram
    cache: dict = {}

    def cached(rows, *a, **k):
        key = (tuple(tuple(r) for r in rows), a, tuple(sorted(k.items())))
        if key not in cache:
            cache[key] = orig(rows, *a, **k)
        return copy.deepcopy(cache[key])
    for mod in (L, G3, ZC):
        mod.lll_gram = cached
    _INSTALLED.append(orig)


def _rights(m, a, k: int, ys) -> set:
    """Right-moving labels of the g^-k traces (point independent; computed once per k)."""
    if k not in _RIGHTS:
        from strings4d.niemeier_e6_shift import left_factor_shift
        from strings4d.z6ii_anomaly import sector_traces
        tr = sector_traces(m, a, -k, list(ys), left=left_factor_shift)
        _RIGHTS[k] = {r for _, r in set().union(*tr.values())}
    return _RIGHTS[k]


def plane_betas_k(m, a, facs, k: int, split: bool = False):
    """The plane-k b' (k = 3: plane 2, k = 2: plane 3) of every factor of facs: the same sums as
    string_thresholds.plane_betas restricted to the N = 2 sectors of <g^k>, with the cached
    right-moving labels. Exact values are small rationals (returned as floats). split: return
    the untwisted ((0, k), (0, 2k)) and twisted parts separately."""
    import sympy as sp

    from strings4d.niemeier_e6_shift import nsv_shift, twisted_momenta_shift, untwisted_roots
    from strings4d.string_thresholds import _q2_factory, _sign, _weight
    from strings4d.z6ii_anomaly import r_states_untwisted
    from strings4d.z6ii_chirality import TWIST_V, invariant_basis
    install_caches()
    q2 = _q2_factory(facs, [F(0)] * 24)
    b1, g1 = invariant_basis(m, 1)
    wm = np.array((g1.inv() * b1[:, :24]).tolist(), dtype=float)
    h = sp.Matrix([list(a)]) * b1 / 6
    v = [F(int(t.p), int(t.q)) for t in TWIST_V]
    ns = [tuple(F(s) if j == i else F(0) for j in range(4)) for i in range(4) for s in (1, -1)]
    states = r_states_untwisted() + ns
    roots = np.array([list(al) for al, _ in untwisted_roots(m)], dtype=float)
    hf = np.array((h * m.form).tolist(), dtype=float)[0]
    phis = np.concatenate([roots, np.zeros((len(roots), 6))], axis=1) @ hf
    qs = np.array([q2(al) for al in roots])
    rv = [(float(sum(s * w for s, w in zip(r, v, strict=True))), 2 * _sign(r) * _weight(r))
          for r in states]
    ys = (1, 3, 5) if k == 2 else (1, 2, 4, 5)
    unt = np.zeros(len(facs) + 1)
    for yy in range(k, 6, k):                      # (0, k), (0, 2k)
        ph = sum(c * np.exp(2j * np.pi * yy * (phis - x)) for x, c in rv)
        tot = ph @ qs
        assert np.abs(tot.imag).max() < 1e-7
        unt += tot.real
    rights = _rights(m, a, k, ys)
    dk = nsv_shift(m, k)
    dims: dict = defaultdict(int)
    for q, nn in twisted_momenta_shift(m, a, k):
        dims[q] += dk * (1 if nn else 22)
    tw = np.zeros(len(facs) + 1)
    for q, n in dims.items():
        p = np.array([float(t) for t in q]) @ wm
        for r in rights:
            tw += 2 * _sign(r) * n * _weight(r) * q2(p)
    # twisted sectors (x, y): x in {k, -k mod 6}, y in {0, k, ..}: each gives tw
    tw = len({k, -k % 6}) * (6 // k) * tw
    if split:
        return unt / 6, tw / 6
    return (unt + tw) / 6


def shard_of(order, shard: int, nshards: int):
    return [x for i, x in enumerate(order) if i % nshards == shard]


def load_jsonl(path: Path) -> list[dict]:
    if not path.exists():
        return []
    return [json.loads(x) for x in path.read_text().splitlines() if x.strip()]


def points(cache: Path | None = None) -> list[tuple]:
    """[(s1, p, a)] of the failing points (failing_points order: shuffled, round robin), with
    the shift coordinates a (cached as JSON in cache)."""
    if cache is not None and cache.exists():
        return [(tuple(r[0]), tuple(tuple(x) for x in r[1]), tuple(r[2]))
                for r in json.loads(cache.read_text())]
    import astra_line15_scan as S15
    import astra_line16_nonuniversal as N

    from strings4d.hidden_shift_scan import shift_coordinates
    from test_three_family_shift import model
    order, _ = N.failing_points()
    mo = model()
    out = []
    for s1, p in order:
        a = shift_coordinates(mo, S15.total_shift1(s1, *p))
        out.append((tuple(s1), tuple(tuple(x) for x in p), tuple(int(x) for x in a)))
    if cache is not None:
        cache.write_text(json.dumps([[list(s), [list(x) for x in p], list(a)]
                                     for s, p, a in out]))
    return out


def setup_point(s1, p):
    import astra_line15_scan as S15

    from strings4d.niemeier_e6_shift import unbroken_factors
    from strings4d.three_family_point import Factor
    ts = S15.total_shift1(s1, *p)
    return ts, [Factor(c, rs) for c, rs in unbroken_factors(MODEL[0][0], ts / 6)]


MODEL: list = []


def _model():
    if not MODEL:
        import astra_line15_scan as S15

        import strings4d.three_family_point as TFP
        from test_three_family_shift import model
        TFP.SCALE = S15.FINE_SCALE
        MODEL.append(model())
    return MODEL[0]


def failing_pairs(s1, p, facs, tabs) -> list[tuple[int, int, bool]]:
    import astra_line16_plane3 as P
    return [(c, w, bool(P.criterion(P.link_phases_roots(s1, rc, rw), tabs[p[1]], tabs[p[2]])))
            for c, w, rc, rw in P.copy1_pairs(facs)]


def stage_plane(out: Path, k: int, budget: float, shard: int, nshards: int,
                keep=None) -> int:
    """Plane-k b' of all factors, once per class (s1, a mod (6/k)); keep(s1, p) filters."""
    mo = _model()
    pts = points(out / "points.json")
    mod = 6 // k
    classes: dict = {}
    for s1, p, a in pts:
        if keep is not None and not keep(s1, p):
            continue
        key = (s1, tuple(x % mod for x in a))
        classes.setdefault(key, (s1, p, a))
    todo = shard_of(sorted(classes), shard, nshards)
    path = out / f"plane{6 // k}_{shard}.jsonl"
    done = {(tuple(r["s1"]), tuple(r["amod"])) for r in load_jsonl(path)}
    t0, n = time.time(), 0
    with path.open("a") as fh:
        for key in todo:
            if key in done:
                continue
            if time.time() - t0 > budget:
                break
            s1, p, a = classes[key]
            _, facs = setup_point(s1, p)
            bp = plane_betas_k(mo[0], a, facs, k)
            fh.write(json.dumps({"s1": list(s1), "amod": list(key[1]), "p": [list(x) for x in p],
                                 "bp": [round(float(x), 6) for x in bp],
                                 "bp1": copy1_values(facs, bp)}) + "\n")
            fh.flush()
            n += 1
    return n


def copy1_values(facs, bp) -> list[float]:
    """The entries of bp (indexed like facs) of the copy-1 factors, in copy-1 order. The
    copy-1 factors only depend on s1, but their position in facs depends on how many copy-0
    factors a point has: class tables must be keyed by the copy-1 position."""
    return [round(float(bp[i]), 6) for i, f in enumerate(facs) if f.copy == 1]


def copy1_index(facs, i: int) -> int:
    return [j for j, f in enumerate(facs) if f.copy == 1].index(i)


def add_copy1(out: Path, k: int):
    """Add bp1 to plane-table rows written without it (recomputing the representative's
    factors)."""
    for f in sorted(out.glob(f"plane{6 // k}_*.jsonl")):
        rows = load_jsonl(f)
        if all("bp1" in r for r in rows):
            continue
        for r in rows:
            if "bp1" not in r:
                _, facs = setup_point(tuple(r["s1"]), tuple(tuple(x) for x in r["p"]))
                r["bp1"] = copy1_values(facs, r["bp"])
        f.write_text("".join(json.dumps(r) + "\n" for r in rows))


def plane_table_rows(out: Path, k: int) -> list[dict]:
    return [r for f in sorted(out.glob(f"plane{6 // k}_*.jsonl")) for r in load_jsonl(f)]


def plane_table(out: Path, k: int) -> dict:
    """{(s1, a mod (6/k)): b' of the copy-1 factors in copy-1 order}."""
    mod = 6 // k
    tab = {}
    for f in sorted(out.glob(f"plane{mod}_*.jsonl")):
        for r in load_jsonl(f):
            tab[(tuple(r["s1"]), tuple(r["amod"]))] = r["bp1"]
    return tab


_TYPES: dict = {}


def plane2_open(p) -> bool:
    """R401: plane-2 b'_3 - b'_2 = 0 (and never > 0) iff copy 0 is odd mod 2 and copies 2, 3
    have the same <g^3> type D (SO(10) x U(1)) or E (E6); otherwise it is < 0."""
    import astra_line15_scan as S15

    def typ(s):
        if s not in _TYPES:
            _TYPES[s] = "+".join(sorted(S15._label(c) for c in S15.copy1_components(s, 3)))
        return _TYPES[s]
    return (any(x % 2 for x in p[0]) and typ(tuple(p[1])) == typ(tuple(p[2]))
            and typ(tuple(p[1])) in ("45/5", "78/6"))


def stage_nets(out: Path, budget: float, shard: int, nshards: int,
               bound: float = BOUND2) -> int:
    """Net (3, 2) counts of the copy-1 pairs at points with a failing pair whose plane-2
    b'_3 - b'_2 >= BOUND2 (cheapest filter first)."""
    import astra_line15_scan as S15
    import astra_line16_plane3 as P
    from astra_line14_pairs import pair_counts

    from strings4d.hidden_neutral_scan import (
        UntwistedData,
        chiral_weights_fast,
        net_spectrum_fast,
        weight_matrix,
    )
    mo = _model()
    m, b1, g1, _ = mo
    tabs = {s: P.phase_table(s) for s in S15.KAC}
    t2 = plane_table(out, 3)
    unt, wm = UntwistedData(mo), weight_matrix(g1, b1)
    pts = shard_of(points(out / "points.json"), shard, nshards)
    name = "nets" if bound == BOUND2 else f"nets{bound:+g}"
    path = out / f"{name}_{shard}.jsonl"
    done = {json.dumps([r["s1"], r["p"]]) for f in out.glob(f"{name}_*.jsonl")
            for r in load_jsonl(f)}
    t0, n = time.time(), 0
    with path.open("a") as fh:
        for s1, p, a in pts:
            key = json.dumps([list(s1), [list(x) for x in p]])
            if key in done:
                continue
            if bound >= 0 and not plane2_open(p):
                continue                      # R401 rule: every pair has b'_3 - b'_2 < 0
            b1 = t2.get((s1, tuple(x % 2 for x in a)))
            if b1 is None:
                continue
            if time.time() - t0 > budget:
                break
            _, facs = setup_point(s1, p)
            bp2 = {i: b1[copy1_index(facs, i)] for i, f in enumerate(facs) if f.copy == 1}
            fp = failing_pairs(s1, p, facs, tabs)
            rec = {"s1": list(s1), "p": [list(x) for x in p], "pairs": [], "bp2": b1}
            want = [(c, w) for c, w, ok in fp if not ok and bp2[c] - bp2[w] >= bound]
            if want:
                total = net_spectrum_fast(mo, a, unt)
                w = chiral_weights_fast(total, wm)
                sub = sorted({i for cw in want for i in cw})
                pc = {(sub[c], sub[s]): nn
                      for c, s, nn, _ in pair_counts(w, [facs[i] for i in sub])}
                rec["pairs"] = [[c, wk, pc.get((c, wk)), bp2[c] - bp2[wk]] for c, wk in want]
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
            n += 1
    return n


def three_family_failing(out: Path) -> list[tuple]:
    """[(s1, p, colour, weak, net, db2)] of the nets stage with |net| = 3."""
    res = set()
    for f in sorted(out.glob("nets*.jsonl")):
        for r in load_jsonl(f):
            for c, w, n, db2 in r["pairs"]:
                if n is not None and abs(n) == 3:
                    res.add((tuple(r["s1"]), tuple(tuple(x) for x in r["p"]), c, w, n, db2))
    return sorted(res)


def main():
    stage, out = sys.argv[1], Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    budget = float(sys.argv[3]) if len(sys.argv) > 3 else 600
    shard = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    nshards = int(sys.argv[5]) if len(sys.argv) > 5 else 1
    if stage == "plane2":
        print(stage_plane(out, 3, budget, shard, nshards))
    elif stage == "nets":
        bound = float(sys.argv[6]) if len(sys.argv) > 6 else BOUND2
        print(stage_nets(out, budget, shard, nshards, bound))
    elif stage == "plane3":
        keep = {(s1, p) for s1, p, *_ in three_family_failing(out)}
        print(stage_plane(out, 2, budget, shard, nshards, keep=lambda s, q: (s, q) in keep))


if __name__ == "__main__":
    main()
