"""R470-R472: the k_Y floor of the unprotected SU(3)^3 three-family pairs with y > 0.

Usage: python scripts/astra_line18_floor.py floor SCANDIR OUT.jsonl [SECONDS] [KMAX] [LIMIT]
                                             [SHARD] [NSHARDS]
       python scripts/astra_line18_floor.py base SCANDIR OUT.jsonl [SECONDS] [SHARD] [NSHARDS]
       python scripts/astra_line18_floor.py summary SCANDIR K2DIR K3DIR K25DIR CUTDIR FULL.jsonl
                                             FULL2.jsonl OUT

SCANDIR holds the stages of scripts/astra_line17_scan.py / astra_line17_hyper.py (R400-R405).

The R327/R405 search kept every hidden factor, or broke one. Here every factor other than
SU(3)_c x SU(2)_w may break at once (y anywhere in the Cartan directions orthogonal to the roots
of colour and weak, and to the anomalous U(1)), which is the most general hypercharge of the
embedding. That search is far too large to enumerate; it becomes small with an exact
branch-and-bound on k_Y:

  every node of the staged search (R115) is an affine space {c : R c = r} of coefficients of
  y = sum_i c_i u_i, and every solution below it has k_Y = 2 c^T G c >= the minimum of that
  quadratic form on the affine space, k_node = 2 min_{Rc=r} c^T G c (G = Gram matrix of the u_i,
  positive definite). A node with k_node >= KMAX contains no solution with k_Y < KMAX and is cut.

* base: k_node of the root (anomalous U(1) + the four first-moment equations of R115 only):
  a lower bound for every hypercharge with exactly three SM families, whatever the
  identification of the particles and whatever hidden factors break.
* floor: the staged search with the cut; returns every solution subspace with k_Y < KMAX
  (min over the subspace), or certifies that there is none ("certified"), or hits LIMIT nodes.

The bound is evaluated in floating point with a safety margin (a node is cut only if
k_node > KMAX - 1e-6); every reported solution is re-evaluated exactly.
Author: opus-5.5-high (2026-12-16), astra's line (#130). Note: notes/astra-line18.md.
"""

from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests"), str(ROOT / "scripts")]

import astra_line17_scan as A  # noqa: E402

EPS = 1e-6


def node_min(aff, gram: np.ndarray) -> float:
    """2 min c^T G c over the affine space of aff (float)."""
    n = aff.n
    piv = [next(i for i, x in enumerate(r) if x) for r, _ in aff.rows]
    free = [i for i in range(n) if i not in piv]
    c0 = np.array([float(x) for x in aff.point()])
    if not free:
        return float(2 * c0 @ gram @ c0)
    nmat = np.zeros((n, len(free)))
    for j, f in enumerate(free):
        nmat[f, j] = 1.0
        for (row, _), p in zip(aff.rows, piv, strict=True):
            nmat[p, j] = -float(row[f]) / float(row[p])
    h = nmat.T @ gram @ nmat
    t = -np.linalg.solve(h, nmat.T @ gram @ c0)
    c = c0 + nmat @ t
    return float(2 * c @ gram @ c)


def node_argmin(aff, gram) -> list[Fraction]:
    """Exact minimiser c of c^T G c on the affine space (gram: Fraction matrix as lists)."""
    import sympy as sp
    n = aff.n
    if not aff.rows:
        return [Fraction(0)] * n
    a = sp.Matrix([[sp.Rational(str(x)) for x in r] for r, _ in aff.rows])
    b = sp.Matrix([sp.Rational(str(v)) for _, v in aff.rows])
    g = sp.Matrix(gram)
    gi = g.inv()
    lam = (a * gi * a.T).inv() * b
    c = gi * a.T * lam
    return [Fraction(str(x)) for x in c]


class IntAffine:
    """Affine.add/value/point/key of three_family_point.Affine with integer rows: every row is
    the reduced-row-echelon row scaled to a primitive integer vector with positive pivot (a
    canonical form, so key() deduplicates exactly as Affine.key does)."""

    __slots__ = ("n", "rows", "piv")

    def __init__(self, n, rows=(), piv=()):    # noqa: D107
        self.n = n
        self.rows = list(rows)                  # [(tuple ints a, int b)]
        self.piv = list(piv)

    def reduce(self, a, b):
        """(a', b', m): on the space, a'.c - b' = m (a.c - b), m > 0."""
        a, m = list(a), 1
        for (r, rb), p in zip(self.rows, self.piv, strict=True):
            f = a[p]
            if f:
                rp = r[p]
                a = [x * rp - f * y for x, y in zip(a, r, strict=True)]
                b = b * rp - f * rb
                m *= rp
        return a, b, m

    def add(self, a, b):
        a, b, _ = self.reduce(a, b)
        p = next((i for i, x in enumerate(a) if x), None)
        if p is None:
            return self if b == 0 else None
        g = math.gcd(*a, b)
        if a[p] < 0:
            g = -g
        a = tuple(x // g for x in a)
        b //= g
        rows, piv = [], []
        for (r, rb), q in zip(self.rows, self.piv, strict=True):
            f = r[q] and r[p]
            if f:
                ap = a[p]
                r = [x * ap - f * y for x, y in zip(r, a, strict=True)]
                rb = rb * ap - f * b
                h = math.gcd(*r, rb)
                r = tuple(x // h for x in r)
                rb //= h
            rows.append((r, rb))
            piv.append(q)
        rows.append((a, b))
        piv.append(p)
        order = sorted(range(len(piv)), key=piv.__getitem__)
        return IntAffine(self.n, [rows[i] for i in order], [piv[i] for i in order])

    def key(self):
        return tuple(self.rows)

    def value(self, form):
        """Constant value of the (integer form, denominator) on the space, or None."""
        a, d = form
        a, b, m = self.reduce(a, 0)
        if any(a):
            return None
        return Fraction(-b, m * d)

    def point(self):
        c = [Fraction(0)] * self.n
        for (r, rb), p in zip(self.rows, self.piv, strict=True):
            c[p] = Fraction(rb, r[p])
        return c


def int_form(f):
    """Fraction vector -> (integer vector, denominator)."""
    d = math.lcm(*(x.denominator for x in f))
    return [int(x * d) for x in f], d


def int_search(cls, forms, base, prune, order="QLDE", limit=10**6, width=2):
    """staged_search (strings4d.hidden_neutral_scan) on IntAffine, with the k_Y cut applied to
    every child; same branching and the same completeness argument."""
    from strings4d.hidden_neutral_scan import _class_ok
    from strings4d.three_family_point import TARGETS
    iforms = [int_form(f) for f in forms]
    current = {base.key(): base}
    stats = []
    for c in order:
        idx = [i for i in range(len(cls)) if cls[i][0] == c]
        out, seen, nodes = {}, set(), [0]

        def options(aff, i, c=c, idx=idx, seen=seen):
            sign = cls[i][1]
            fi, di = iforms[i]
            opts = [(fi, (sign * t if c in "QD" else t) * di)
                    for t in TARGETS[c] + ((Fraction(0),) if c == "E" else ())]
            for j in idx:
                if j == i or (c in "QD" and cls[j][1] == sign):
                    continue
                fj, dj = iforms[j]
                opts.append(([x * dj + y * di for x, y in zip(fi, fj, strict=True)], 0))
            news = {}
            for a, b in opts:
                if isinstance(b, Fraction):
                    if b.denominator != 1:
                        a = [x * b.denominator for x in a]
                    b = b.numerator
                new = aff.add(a, b)
                if new is None or new is aff:
                    continue
                k = new.key()
                if k in seen or k in news or prune(new):
                    continue
                news[k] = new
            return list(news.values())

        def rec(aff, c=c, idx=idx, out=out, seen=seen, nodes=nodes):
            k = aff.key()
            if k in seen:
                return
            seen.add(k)
            nodes[0] += 1
            if nodes[0] > limit:
                raise RuntimeError(f"stage {c}: node limit {limit}")
            ys = [aff.value(iforms[i]) if cls[i][0] == c else None for i in range(len(cls))]
            free = [i for i in idx if ys[i] is None]
            if not _class_ok(cls, ys, c, not free):
                return
            if not free:
                out[k] = aff
                return
            best = None
            for i in sorted(free, key=lambda j: (-cls[j][2], j))[:width]:
                news = options(aff, i)
                if best is None or len(news) < len(best):
                    best = news
                if len(best) <= 1:
                    break
            for new in best:
                rec(new)

        for aff in current.values():
            if not prune(aff):
                rec(aff)
        stats.append((c, nodes[0], len(out)))
        current = out
        if not current:
            break
    return list(current.values()), stats


def to_int_affine(aff) -> IntAffine:
    new = IntAffine(aff.n)
    for r, b in aff.rows:
        a, d = int_form(list(r) + [b])
        new = new.add(a[:-1], a[-1])
    return new


def setup(s1, p, c, w):
    """(ys, gram (float, exact), cls, forms, base) with every factor but c, w allowed to break;
    None if the SM classes do not fit (exotic class)."""
    from strings4d.hidden_neutral_scan import (
        UntwistedData,
        chiral_weights_fast,
        moment_cuts,
        net_spectrum_fast,
        weight_matrix,
    )
    from strings4d.hidden_shift_scan import shift_coordinates
    from strings4d.three_family_point import (
        Affine,
        anomalous_vector,
        charge,
        classify,
        dot,
        sm_states,
        u1_basis,
    )
    mo = A._model()
    _, b1, g1, _ = mo
    if not _UNT:
        _UNT.append((UntwistedData(mo), weight_matrix(g1, b1)))
    unt, wm = _UNT[0]
    ts, facs = A.setup_point(tuple(s1), tuple(tuple(x) for x in p))
    total = net_spectrum_fast(mo, shift_coordinates(mo, ts), unt)
    wts = chiral_weights_fast(total, wm)
    ys = u1_basis(b1, [facs[c], facs[w]])
    gram_q = [[dot(u, v) for v in ys] for u in ys]
    gram = np.array([[float(x) for x in r] for r in gram_q])
    base = Affine(len(ys)).add([dot(anomalous_vector(total, b1, g1), y) for y in ys],
                               Fraction(0))
    st = sm_states(wts, facs, c, w, ys)
    if not all(lab in ((0, 0), (1, 0), (0, 1)) and wd in (1, 2) for lab, wd, _, _ in st):
        return None
    net = 0
    for lab, wd, mult, _ in st:
        if wd == 2 and lab != (0, 0):
            net += mult if lab == (1, 0) else -mult
    colour3 = (1, 0) if net > 0 else (0, 1)
    cls = classify(st, colour3)
    forms = [[charge(x, y) for y in ys] for *_, x in cls]
    base = moment_cuts(base, cls, forms)
    return {"ys": ys, "gram": gram, "gram_q": gram_q, "cls": cls, "forms": forms,
            "base": base, "facs": facs, "net_q": net}


_UNT: list = []


def copy_split(y) -> list[str]:
    from strings4d.three_family_point import dot
    out = []
    for cp in range(4):
        z = [t if 6 * cp <= i < 6 * cp + 6 else Fraction(0) for i, t in enumerate(y)]
        out.append(str(2 * dot(z, z)))
    return out


def min_y(aff, s) -> list[Fraction]:
    """The hypercharge vector of smallest k_Y on a solution subspace (exact)."""
    cvec = node_argmin(aff, s["gram_q"])
    return [sum((ci * v[j] for ci, v in zip(cvec, s["ys"], strict=True)), Fraction(0))
            for j in range(24)]


def floor_pair(s1, p, c, w, kmax: Fraction, limit: int, order: str = "QLDE") -> dict:
    from strings4d.three_family_point import dot
    rec = {"s1": list(s1), "p": [list(x) for x in p], "pair": [c, w], "kmax": str(kmax)}
    s = setup(s1, p, c, w)
    if s is None:
        rec["status"] = "exotic-class"
        return rec
    rec["dim"] = len(s["ys"])
    rec["states"] = len(s["cls"])
    if s["base"] is None:
        rec["status"] = "no-solution"
        rec["k_base"] = None
        return rec
    gram = s["gram"]
    rec["k_base"] = round(node_min(s["base"], gram), 6)
    cut = float(kmax) - EPS

    def prune(aff):
        return node_min(aff, gram) > cut
    if prune(s["base"]):
        rec["status"] = "certified"
        rec["sols"] = []
        rec["nodes"] = 0
        return rec
    try:
        sols, stats = int_search(s["cls"], s["forms"], to_int_affine(s["base"]), prune,
                                 order=order, limit=limit)
    except RuntimeError as e:
        rec["status"] = "limit"
        rec["error"] = str(e)
        return rec
    rec["nodes"] = [list(t) for t in stats]
    out = []
    for aff in sols:
        y = min_y(aff, s)
        ky = 2 * dot(y, y)
        if ky < kmax:
            out.append({"ky": str(ky), "determined": len(aff.rows) == aff.n,
                        "y": [str(t) for t in y], "copy_split": copy_split(y)})
    rec["sols"] = sorted(out, key=lambda t: Fraction(t["ky"]))
    rec["status"] = "found" if out else "certified"
    return rec


def pairs(scandir: Path) -> list[dict]:
    import random

    import astra_line17_hyper as H
    pos = H.positive_pairs(scandir)
    pos.sort(key=lambda r: json.dumps([r["s1"], r["p"], r["pair"]]))
    random.Random(20261216).shuffle(pos)
    return pos


def run(stage: str, scandir: Path, path: Path, budget: float, kmax: Fraction, limit: int,
        shard: int, nshards: int) -> int:
    todo = A.shard_of(pairs(scandir), shard, nshards)
    done = {json.dumps([r["s1"], r["p"], r["pair"]]) for r in A.load_jsonl(path)} \
        if path.exists() else set()
    t0, n = time.time(), 0
    with path.open("a") as fh:
        for r in todo:
            key = json.dumps([r["s1"], r["p"], r["pair"]])
            if key in done:
                continue
            if time.time() - t0 > budget:
                break
            t1 = time.time()
            if stage == "base":
                s = setup(r["s1"], r["p"], *r["pair"])
                rec = {"s1": r["s1"], "p": r["p"], "pair": r["pair"]}
                if s is None:
                    rec["status"] = "exotic-class"
                elif s["base"] is None:
                    rec["status"] = "no-solution"
                else:
                    rec["k_base"] = round(node_min(s["base"], s["gram"]), 6)
                    rec["dim"] = len(s["ys"])
            else:
                rec = floor_pair(r["s1"], r["p"], *r["pair"], kmax, limit)
            rec["y_pair"] = r["y"]
            rec["db"] = [r["db2"], r["db3"]]
            rec["seconds"] = round(time.time() - t1, 1)
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
            n += 1
    return n


def summary(scandir: Path, k2dir: Path, k3dir: Path, k25dir: Path, cutdir: Path, full: Path,
            full2: Path, out: Path) -> dict:
    """Compact data for tests/data/astra_line18.json."""
    from collections import Counter

    import astra_line18_cut as C

    def load(d):
        return [r for f in sorted(d.glob("floor_*.jsonl")) for r in A.load_jsonl(f)]
    k2, k3, k25 = load(k2dir), load(k3dir), load(k25dir)
    kys = [Fraction(t["ky"]) for r in k3 for t in r.get("sols", [])]
    sol0 = next(t for r in k3 for t in r["sols"] if Fraction(t["ky"]) == min(kys))
    rec0 = next(r for r in k3 if sol0 in r["sols"])
    danger = A.load_jsonl(cutdir / "danger.jsonl")
    nets = Counter()
    for r in danger:
        for _, _, n, db3 in r["pairs"]:
            nets[f"{r['db2']} {n} {db3:g}"] += 1
    rep = C.report(scandir, cutdir)
    data = {
        "pairs_y_positive": len(pairs(scandir)),
        "k2": {"pairs": len(pairs(scandir)), "done": len(k2),
               "status": dict(Counter(r["status"] for r in k2)),
               "records": [{k: r.get(k) for k in ("s1", "p", "pair", "status", "k_base",
                                                  "nodes", "y_pair", "seconds")}
                           for r in k2]},
        "k3": {"done": len(k3), "status": dict(Counter(r["status"] for r in k3)),
               "min_ky": str(min(kys)),
               "kys": dict(Counter(str(k) for k in kys)), "records": k3},
        "k25": {"done": len(k25), "status": dict(Counter(r["status"] for r in k25)),
                "min_ky": [{"s1": r["s1"], "p": r["p"], "pair": r["pair"], "y_pair": r["y_pair"],
                            "kys": dict(Counter(t["ky"] for t in r["sols"])),
                            "best": r["sols"][0]} for r in k25 if r.get("sols")],
                "records": [{k: r.get(k) for k in ("s1", "p", "pair", "status", "nodes",
                                                   "y_pair", "seconds")} for r in k25]},
        "r474_full": A.load_jsonl(full2),
        "r470": {"s1": rec0["s1"], "p": rec0["p"], "pair": rec0["pair"], "solution": sol0,
                 "full": A.load_jsonl(full)},
        "cut": {"rule": C.rule_check(scandir, cutdir), "dropped_classes": rep["dropped_classes"],
                "b3_done": rep["b3_done"], "patterns": rep["patterns"],
                "danger_points": len(danger), "danger_nets": dict(nets),
                "delta": A.load_jsonl(cutdir / "delta.jsonl")},
    }
    out.write_text(json.dumps(data, indent=0) + "\n")
    return {k: (v["done"] if isinstance(v, dict) and "done" in v else "...")
            for k, v in data.items()}


def main():
    if sys.argv[1] == "summary":
        print(summary(*[Path(x) for x in sys.argv[2:10]]))
        return
    stage, scandir, path = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
    a = sys.argv[4:]
    budget = float(a[0]) if a else 600
    if stage == "base":
        shard = int(a[1]) if len(a) > 1 else 0
        nshards = int(a[2]) if len(a) > 2 else 1
        print(run("base", scandir, path, budget, Fraction(3), 0, shard, nshards))
        return
    kmax = Fraction(a[1]) if len(a) > 1 else Fraction(3)
    limit = int(a[2]) if len(a) > 2 else 200000
    shard = int(a[3]) if len(a) > 3 else 0
    nshards = int(a[4]) if len(a) > 4 else 1
    print(run("floor", scandir, path, budget, kmax, limit, shard, nshards))


if __name__ == "__main__":
    main()
