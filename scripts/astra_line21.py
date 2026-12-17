"""R640-: astra-line21 (notes/astra-line21.md). Structural floor of the hidden share of k_Y, the
flat directions at the k_Y = 2 point, and the physical-charge floor up to k_Y < 5/2.

Usage: python scripts/astra_line21.py census SCANDIR OUT.jsonl CACHEDIR [SECONDS]
       python scripts/astra_line21.py pass REPS.json OUT.jsonl CACHEDIR KMAX [SECONDS]

census: for every y > 0 pair of R530 (scripts/astra_line18_floor.pairs) caches the net chiral
spectrum of its point and records
  * the copy-1 lemma (R640): the kernel of the three Q conditions inside the hypercharge space
    has zero projection on copy 1, so the copy-1 part of y is the same for every three-family
    hypercharge; its share 2|y_1|^2 (= 1/3);
  * an invariant of the hypercharge problem (class signature and the spectrum of
    H = F G^-1 F^T, the Gram matrix of the class charges), used to group equivalent pairs.
pass: branch-and-bound of R470 with cut KMAX on representative pairs, every solution audited
with the charge test of R570 (vectorised), stops at the first physical one.

Author: opus-5.5-high (2026-12-16), astra's line (#130).
"""

from __future__ import annotations

import hashlib
import itertools
import json
import pickle
import sys
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests"), str(ROOT / "scripts")]

import astra_line17_scan as A  # noqa: E402
import astra_line18_floor as F  # noqa: E402


def key(r) -> str:
    return json.dumps([r["s1"], r["p"], r["pair"]])


# ------------------------------------------------------------------ cached spectra

def point_data(s1, p, cachedir: Path | None):
    """(total net spectrum, chiral weights, factors) of a point, cached on disk."""
    from strings4d.hidden_neutral_scan import (
        UntwistedData,
        chiral_weights_fast,
        net_spectrum_fast,
        weight_matrix,
    )
    from strings4d.hidden_shift_scan import shift_coordinates
    mo = A._model()
    _, b1, g1, _ = mo
    ts, facs = A.setup_point(tuple(s1), tuple(tuple(x) for x in p))
    path = None
    if cachedir is not None:
        h = hashlib.sha1(json.dumps([s1, p]).encode()).hexdigest()[:16]
        path = cachedir / f"{h}.pkl"
        if path.exists():
            total, wts = pickle.loads(path.read_bytes())
            return total, wts, facs
    if not F._UNT:
        F._UNT.append((UntwistedData(mo), weight_matrix(g1, b1)))
    unt, wm = F._UNT[0]
    total = net_spectrum_fast(mo, shift_coordinates(mo, ts), unt)
    wts = chiral_weights_fast(total, wm)
    if path is not None:
        path.write_bytes(pickle.dumps((total, wts)))
    return total, wts, facs


def setup(s1, p, c, w, cachedir: Path | None = None):
    """astra_line18_floor.setup with the spectrum from the cache."""
    from strings4d.hidden_neutral_scan import moment_cuts
    from strings4d.three_family_point import (
        Affine,
        anomalous_vector,
        charge,
        classify,
        dot,
        sm_states,
        u1_basis,
    )
    _, b1, g1, _ = A._model()
    total, wts, facs = point_data(s1, p, cachedir)
    ys = u1_basis(b1, [facs[c], facs[w]])
    gram_q = [[dot(u, v) for v in ys] for u in ys]
    gram = np.array([[float(x) for x in r] for r in gram_q])
    anom = anomalous_vector(total, b1, g1)
    base = Affine(len(ys)).add([dot(anom, y) for y in ys], Fraction(0))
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
    root = base
    base = moment_cuts(base, cls, forms)
    return {"ys": ys, "gram": gram, "gram_q": gram_q, "cls": cls, "forms": forms,
            "base": base, "root": root, "facs": facs, "net_q": net, "wts": wts,
            "anomalous": any(anom), "total": total}


# ------------------------------------------------------------------ R640: copy-1 lemma

def copy_part(v, cp):
    return [t if 6 * cp <= i < 6 * cp + 6 else Fraction(0) for i, t in enumerate(v)]


def copy_one_lemma(s) -> dict:
    """Kernel of the Q conditions (and of the anomalous-U(1) condition) inside span(ys):
    its projection on copy 1, and the minimal-norm y of the Q conditions alone."""
    import sympy as sp

    from strings4d.three_family_point import dot
    qi = [i for i, x in enumerate(s["cls"]) if x[0] == "Q"]
    rows = [[sp.Rational(str(x)) for x in s["forms"][i]] for i in qi]
    target = [sp.Rational(1, 6) * s["cls"][i][1] for i in qi]
    a = sp.Matrix(rows)
    ker = a.nullspace()
    proj = sp.Matrix([[sp.Rational(str(x)) for x in copy_part(y, 1)] for y in s["ys"]])
    rank = (sp.Matrix.hstack(*ker).T * proj).rank() if ker else 0
    # one particular solution (min-norm in the c metric is irrelevant: copy 1 is fixed)
    g = sp.Matrix(s["gram_q"])
    gi = g.inv()
    lam = (a * gi * a.T).pinv() * sp.Matrix(target)
    cvec = gi * a.T * lam
    y = [sum((cvec[j] * sp.Rational(str(s["ys"][j][k])) for j in range(len(s["ys"]))),
             sp.Integer(0)) for k in range(24)]
    y = [Fraction(str(t)) for t in y]
    y1 = copy_part(y, 1)
    return {"nq": len(qi), "q_signs": [s["cls"][i][1] for i in qi],
            "q_mults": [s["cls"][i][2] for i in qi],
            "q_rank": a.rank(), "kernel_copy1_rank": int(rank),
            "copy1_share": str(2 * dot(y1, y1)), "min_q_ky": str(2 * dot(y, y)),
            "q_only_copy1": all(all(x == 0 for k, x in enumerate(_w(s, i)) if not 6 <= k < 12)
                                for i in qi)}


def _w(s, i):
    import strings4d.three_family_point as T
    return [Fraction(int(x), T.SCALE) for x in np.array(s["cls"][i][3]) @ T.LF]


# ------------------------------------------------------------------ invariant

def invariant(s) -> str:
    """Signature of the hypercharge problem, invariant under relabelling: classes
    (type, sign, multiplicity) and the spectrum of H = F G^-1 F^T, with the eigenvalues of H
    restricted to each class type (6 decimals)."""
    f = np.array([[float(x) for x in r] for r in s["forms"]])
    h = f @ np.linalg.solve(s["gram"], f.T)
    sig = sorted(Counter((c, sg, m) for c, sg, m, _ in s["cls"]).items())
    parts = {"all": np.linalg.eigvalsh(h)}
    for t in "QDLE":
        idx = [i for i, x in enumerate(s["cls"]) if x[0] == t]
        if idx:
            parts[t] = np.linalg.eigvalsh(h[np.ix_(idx, idx)])
    ev = {k: [round(float(x), 6) + 0.0 for x in v] for k, v in parts.items()}
    return hashlib.sha1(json.dumps([sig, ev, s["anomalous"]]).encode()).hexdigest()[:12]


def census(scandir: Path, out: Path, cachedir: Path, budget: float) -> int:
    done = {key(r) for r in A.load_jsonl(out)} if out.exists() else set()
    t0, n = time.time(), 0
    rows = F.pairs(scandir)
    rows.sort(key=lambda r: json.dumps([r["s1"], r["p"]]))     # same point consecutively
    with out.open("a") as fh:
        for r in rows:
            if key(r) in done:
                continue
            if time.time() - t0 > budget:
                break
            t1 = time.time()
            rec = {"s1": r["s1"], "p": r["p"], "pair": r["pair"], "y_pair": r["y"]}
            s = setup(r["s1"], r["p"], *r["pair"], cachedir)
            if s is None:
                rec["status"] = "exotic-class"
            else:
                rec["states"] = len(s["cls"])
                rec["anomalous"] = s["anomalous"]
                rec["inv"] = invariant(s)
                rec["lemma"] = copy_one_lemma(s)
            rec["seconds"] = round(time.time() - t1, 1)
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
            n += 1
    return n


# ------------------------------------------------------------------ R570 audit, vectorised

def _lcm_den(v) -> int:
    import math
    return math.lcm(*[Fraction(x).denominator for x in v] + [1])


class FastQuant:
    """Charge test of R570/R534 in int64 arithmetic, with the confining group computed as the
    full centralizer of Y (astra/dot feedback, ASTRA-R474-CENTRALIZADOR): in every hidden
    factor ALL roots (not only the simple ones) with alpha.Y = 0 are kept and split into
    orthogonal simple components; each component confines with its own centre (closure of
    its fundamental coweights mod 1). mode="factor" reproduces the old R570 rule (a factor is
    kept whole if its simple roots commute with Y, dropped otherwise).
    check(y): unbroken components, fractional and free counts (free = fractional Q and no
    centre charge of colour or of any confining component), the minimal number of weights
    violating the centre rule."""

    def __init__(self, s, c, w, mode: str = "centralizer"):
        import strings4d.three_family_point as T
        facs = s["facs"]
        self.mode = mode
        self.c, self.w, self.facs = c, w, facs
        self.hidden = [i for i in range(len(facs)) if i not in (c, w)]
        self.left = [k for k, v in s["wts"].items() if v > 0]
        self.sc = T.SCALE
        self.W = np.array([np.array(k) @ T.LF for k in self.left], dtype=np.int64)
        self.alpha = [Fraction(int(x), T.SCALE) for x in facs[w].simple[0]]
        self.posLF = {i: np.array([np.array(r) @ T.LF for r in facs[i].pos], dtype=np.int64)
                      for i in range(len(facs))}
        self.simLF = {i: np.array([np.array(r) @ T.LF for r in facs[i].simple],
                                  dtype=np.int64) for i in range(len(facs))}
        self.unit: dict = {}
        self._ids: dict = {}
        self.colour = self._unit(c, tuple(range(len(facs[c].pos))))

    def _phases(self, v):
        """p.v mod 1 on every left weight as (integers, modulus m): p.v = ints / m."""
        d = _lcm_den(v)
        vi = np.array([int(Fraction(x) * d) for x in v], dtype=np.int64)
        m = self.sc * d
        return (self.W @ vi) % m, m

    def _unit(self, i, kept: tuple) -> list[int]:
        """ids of the simple components generated by the positive roots `kept` of factor i."""
        k = (i, kept)
        if k in self._ids:
            return self._ids[k]
        import math

        import astra_line20_audit as AU

        import strings4d.three_family_point as T
        fac = self.facs[i]
        roots = {tuple(int(v) // T.SCALE for v in r) for n in kept
                 for r in (fac.pos[n], -fac.pos[n])}
        comps = []
        while roots:
            comp = [min(roots)]
            roots.remove(comp[0])
            for r in comp:
                nb = {t for t in roots if T.dot(r, t)}
                comp.extend(sorted(nb))
                roots -= nb
            comps.append(T.Factor(fac.copy, comp))
        ids = []
        for f in comps:
            uid = len(self.unit)
            oms = AU.coweights(f)
            phs = [self._phases(om) for om in oms]
            m = math.lcm(*[t[1] for t in phs])
            gens = [tuple(int(x) for x in ph * (m // mm)) for ph, mm in phs]
            zero = tuple([0] * len(self.left))
            els, todo = {zero}, [zero]
            while todo:                                   # closure: the centre group
                e = todo.pop()
                for g in gens:
                    t = tuple((a + b) % m for a, b in zip(e, g, strict=True))
                    if t not in els:
                        els.add(t)
                        todo.append(t)
            charged = np.zeros(len(self.left), dtype=bool)
            for ph, _ in phs:
                charged |= ph != 0
            self.unit[uid] = {"factor": i, "fac": f, "copy": f.copy, "rank": f.rank,
                              "roots": 2 * len(f.pos),
                              "simple": [[Fraction(int(x), T.SCALE) for x in r]
                                         for r in f.simple],
                              "centre": [(np.array(e, dtype=np.int64), m) for e in sorted(els)],
                              "charged": charged}
            ids.append(uid)
        self._ids[k] = ids
        return ids

    def units(self, y) -> list[int]:
        """the confining hidden components left unbroken by y (ids)."""
        d = _lcm_den(y)
        yi = np.array([int(Fraction(t) * d) for t in y], dtype=np.int64)
        out = []
        for i in self.hidden:
            if self.mode == "factor":
                if not (self.simLF[i] @ yi).any():
                    out += self._unit(i, tuple(range(len(self.facs[i].pos))))
                continue
            kept = tuple(int(n) for n in np.flatnonzero((self.posLF[i] @ yi) == 0))
            if kept:
                out += self._unit(i, kept)
        return out

    def describe(self, ids) -> list[list[int]]:
        return [[self.unit[u]["factor"], self.unit[u]["copy"], self.unit[u]["rank"],
                 self.unit[u]["roots"]] for u in ids]

    def evaluate(self, y, conf: list[int]) -> dict:
        """free mask, fractional mask and violation matrix for the confining units conf
        (colour included by the caller)."""
        import math
        q = [a + b / 2 for a, b in zip([Fraction(t) for t in y], self.alpha, strict=True)]
        tq, mq = self._phases(q)
        frac = tq != 0
        carried = np.zeros(len(self.left), dtype=bool)
        for u in conf:
            carried |= self.unit[u]["charged"]
        big = math.lcm(mq, *[self.unit[u]["centre"][0][1] for u in conf])
        t = (tq * (big // mq)) % big
        acc = np.zeros((1, len(self.left)), dtype=np.int64)
        for u in conf:
            els = np.array([e * (big // m) for e, m in self.unit[u]["centre"]], dtype=np.int64)
            acc = ((acc[:, None, :] + els[None, :, :]) % big).reshape(-1, len(self.left))
        bad = (t[None, :] - acc) % big != 0
        return {"frac": frac, "free": frac & ~carried, "bad": bad, "q": q}

    def check(self, y) -> dict:
        y = [Fraction(t) for t in y]
        ub = self.units(y)
        ev = self.evaluate(y, self.colour + ub)
        free_q = sorted({str(self._qem(n, ev["q"])) for n in np.flatnonzero(ev["free"])})
        return {"unbroken": ub, "groups": self.describe(ub),
                "fractional": int(ev["frac"].sum()), "free": int(ev["free"].sum()),
                "free_charges": free_q, "violations": int(ev["bad"].sum(axis=1).min())}

    def _qem(self, n, q):
        return sum((int(a) * b for a, b in zip(self.W[n], q, strict=True) if a and b),
                   Fraction(0)) / self.sc

    def singlet_index(self, wts, y, conf: list[int]) -> dict:
        """dot's third row: net index of TRUE singlets of colour and of every confining unit
        (Weyl-denominator coefficient at -lambda, ASTRA-R474-CENTRALIZADOR), with fractional
        Q, by (Y, 2 T3)."""
        import strings4d.three_family_point as T
        facs = [self.unit[u]["fac"] for u in self.colour + [u for u in conf
                                                            if u not in self.colour]]
        evs = [_singlet_evaluator(f) for f in facs]
        out: Counter = Counter()
        for k, v in wts.items():
            for f, ev in zip(facs, evs, strict=True):
                v *= ev(f.labels(k))
                if not v:
                    break
            if v:
                hy = T.charge(k, y)
                ww = self.facs[self.w].labels(k)[0]
                if (hy + Fraction(ww, 2)).denominator != 1:
                    out[(str(hy), ww)] += v
        return {f"{a} {b}": int(n) for (a, b), n in sorted(out.items()) if n}


def _singlet_evaluator(fac):
    """Weyl denominator coefficient at -lambda: sgn(w) if rho - lambda = w rho, else 0
    (dot's astra20_centralizer.singlet_evaluator)."""
    from functools import cache
    cartan = [fac.labels(a) for a in fac.simple]

    @cache
    def coefficient(labs):
        u = [1 - v for v in labs]
        parity = 1
        while min(u) < 0:
            i = next(i for i, x in enumerate(u) if x < 0)
            u = [x - u[i] * g for x, g in zip(u, cartan[i], strict=True)]
            parity = -parity
        return parity if all(x == 1 for x in u) else 0
    return coefficient


# ------------------------------------------------------------------ R644: physical-charge pass

def floor_audit(s1, p, c, w, kmax: Fraction, limit: int, cachedir: Path | None) -> dict:
    """astra_line18_floor.floor_pair (exact branch-and-bound, every hidden factor free to
    break, cut KMAX) on the cached spectrum, then the R570 audit of every solution subspace (its
    minimal-k_Y y) in increasing k_Y. 'phys' is the smallest k_Y whose y passes (no free
    fractional weight, no centre violation)."""
    from strings4d.three_family_point import dot
    rec = {"s1": list(s1), "p": [list(x) for x in p], "pair": [c, w], "kmax": str(kmax)}
    s = setup(s1, p, c, w, cachedir)
    if s is None:
        rec["status"] = "exotic-class"
        return rec
    if s["base"] is None:
        rec["status"] = "no-solution"
        return rec
    gram = s["gram"]
    cut = float(kmax) - F.EPS

    def prune(aff):
        return F.node_min(aff, gram) > cut
    if prune(s["base"]):
        rec.update(status="certified", n_sols=0, by_ky={}, phys=None)
        return rec
    try:
        sols, stats = F.int_search(s["cls"], s["forms"], F.to_int_affine(s["base"]), prune,
                                   order="QLDE", limit=limit)
    except RuntimeError as e:
        rec.update(status="limit", error=str(e))
        return rec
    rec["nodes"] = [list(t) for t in stats]
    ys = {}
    for aff in sols:
        y = F.min_y(aff, s)
        ky = 2 * dot(y, y)
        if ky < kmax:
            ys.setdefault(tuple(y), ky)
    fq = FastQuant(s, c, w)
    rs = None
    by, phys, fullpair = {}, None, None
    for y, ky in sorted(ys.items(), key=lambda t: t[1]):
        res = fq.check(y)
        if rs is None:
            rs = Rescue(s, c, w, y, fq)
        else:
            rs.set_y(y)
        fp = rs.full_pairing()
        if fp and fullpair is None:
            fullpair = {"ky": str(ky), "y": [str(t) for t in y], "audit": res}
        b = by.setdefault(str(ky), {"n": 0, "free_min": None, "viol_min": None,
                                    "split": F.copy_split(list(y)), "full_pairing": 0})
        b["n"] += 1
        b["full_pairing"] += int(fp)
        b["free_min"] = res["free"] if b["free_min"] is None else min(b["free_min"],
                                                                         res["free"])
        b["viol_min"] = res["violations"] if b["viol_min"] is None else \
            min(b["viol_min"], res["violations"])
        if phys is None and res["free"] == 0 and res["violations"] == 0:
            phys = {"ky": str(ky), "y": [str(t) for t in y], "audit": res,
                    "split": F.copy_split(list(y))}
    rec.update(status="found" if ys else "certified", n_sols=len(sols), n_y=len(ys),
               by_ky=by, phys=phys, full_pairing=fullpair)
    return rec


def run_pass(reps: list[dict], out: Path, cachedir: Path, kmax: Fraction, budget: float,
             limit: int) -> int:
    done = {key(r) for r in A.load_jsonl(out)} if out.exists() else set()
    t0, n = time.time(), 0
    with out.open("a") as fh:
        for r in reps:
            if key(r) in done:
                continue
            if time.time() - t0 > budget:
                break
            t1 = time.time()
            rec = floor_audit(r["s1"], r["p"], *r["pair"], kmax, limit, cachedir)
            rec["y_pair"] = r.get("y_pair")
            rec["inv"] = r.get("inv")
            rec["seconds"] = round(time.time() - t1, 1)
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
            n += 1
    return n


# ------------------------------------------------------------------ R642-R643: rescue of k_Y = 2

class Rescue:
    """Index-level analysis of a hypercharge y: which unbroken hidden factors must be broken (by
    vevs of colour/weak singlets with Y = 0) so that every light (chiral under the group K' left
    over) state has physical charges, the abelian/Cartan D-flat directions among the net chiral
    singlets, and gauge-allowed mass terms of the free fractional states."""

    def __init__(self, s, c, w, y, fq: FastQuant | None = None):
        self.s, self.c, self.w = s, c, w
        self.fq = fq or FastQuant(s, c, w)
        self.set_y(y)
        wts = s["wts"]
        import strings4d.three_family_point as T
        self.allw = list(wts)
        self.chi = np.array([wts[k] for k in self.allw], dtype=np.int64)
        self.WA = np.array([np.array(k) @ T.LF for k in self.allw], dtype=np.int64)
        self.sc = T.SCALE
        self.lidx = {k: n for n, k in enumerate(self.fq.left)}
        self.facs = s["facs"]

    def set_y(self, y):
        self.y = [Fraction(t) for t in y]
        self.audit = self.fq.check(self.y)
        self.unbroken = self.audit["unbroken"]

    def _vecs(self, keep: list[int]) -> tuple[list, int]:
        import strings4d.three_family_point as T
        vecs = [self.y]
        for i in [self.c, self.w]:
            for r in self.facs[i].simple:
                vecs.append([Fraction(int(x), T.SCALE) for x in r])
        nsm = len(vecs)
        for u in keep:
            vecs += self.fq.unit[u]["simple"]
        return vecs, nsm

    def full_pairing(self) -> bool:
        """Every state outside the three families pairs under the whole unbroken group
        K = SU(3) x SU(2) x U(1)_Y x (centralizer components): the K-projected index is
        exactly three SM families (45 left weights, no hidden Cartan charge)."""
        vecs, nsm = self._vecs(self.unbroken)
        pa = self._proj(self.WA, vecs)
        tot: Counter = Counter()
        for row, n in zip(map(tuple, pa), self.chi, strict=True):
            tot[row] += int(n)
        pos = {v: n for v, n in tot.items() if n > 0}
        return sum(pos.values()) == 45 and all(not any(v[nsm:]) for v in pos)

    def _proj(self, W, vecs):
        cols = []
        for v in vecs:
            d = _lcm_den(v)
            cols.append(W @ np.array([int(Fraction(x) * d) for x in v], dtype=np.int64) *
                        (10**6 // d if 10**6 % d == 0 else 1))
        return np.stack(cols, axis=1) if cols else np.zeros((len(W), 0), dtype=np.int64)

    def k_chiral(self, keep: list[int]) -> np.ndarray:
        """mask on the left weights: chiral under K' = SU(3) x SU(2) x U(1)_Y x (units keep),
        i.e. the index summed over all weights with the same K' Cartan projection is not 0."""
        vecs, _ = self._vecs(keep)
        pa = self._proj(self.WA, vecs)
        tot: Counter = Counter()
        for row, n in zip(map(tuple, pa), self.chi, strict=True):
            tot[row] += int(n)
        pl = self._proj(self.fq.W, vecs)
        return np.array([tot[tuple(r)] != 0 for r in pl], dtype=bool)

    def pattern(self, broken: list[int]) -> dict:
        """Audit with the confining units `broken` (subset of the unbroken ones) broken by vevs:
        free fractional weights and centre violations, all and among the K'-chiral ones."""
        keep = [u for u in self.unbroken if u not in broken]
        ev = self.fq.evaluate(self.y, self.fq.colour + keep)
        chiral = self.k_chiral(keep)
        free, frac, badm = ev["free"], ev["frac"], ev["bad"]
        return {"broken": broken, "broken_groups": self.fq.describe(broken), "keep": keep,
                "free": int(free.sum()),
                "free_chiral": int((free & chiral).sum()), "chiral": int(chiral.sum()),
                "chiral_fractional": int((frac & chiral).sum()),
                "viol": int(badm.sum(1).min()),
                "viol_chiral": int((badm & chiral[None, :]).sum(1).min())}

    def patterns(self) -> list[dict]:
        out = []
        for r in range(len(self.unbroken) + 1):
            for b in itertools.combinations(self.unbroken, r):
                out.append(self.pattern(list(b)))
        return out

    # ---------------------------------------------------------- vev candidates and D-flatness
    def singlets(self) -> list[int]:
        """left weights that are colour and weak singlets (zero weight: no octets/triplets
        here) with Y = 0: the fields allowed to take vevs."""
        import strings4d.three_family_point as T
        vecs = [self.y] + [[Fraction(int(x), T.SCALE) for x in r]
                           for i in (self.c, self.w) for r in self.facs[i].simple]
        pl = self._proj(self.fq.W, vecs)
        return [n for n in range(len(self.fq.left)) if not pl[n].any()]

    def dflat(self, fields: list[int], must: list[int]) -> dict:
        """LP: n_i >= 0 on `fields`, sum n_i p_i = 0 (every Cartan direction: all gauge U(1)s and
        hidden Cartans), with sum of n over the fields charged under factor j >= 1 for every j
        in `must`. Returns the support of a solution (vertex), exactly re-checked."""
        from scipy.optimize import linprog
        pw = self.fq.W[fields].T.astype(float)              # 24 x m
        m = len(fields)
        a_ub, b_ub = [], []
        for j in must:
            row = [-1.0 if self.fq.unit[j]["charged"][f] else 0.0 for f in fields]
            a_ub.append(row)
            b_ub.append(-1.0)
        res = linprog(np.ones(m), A_ub=np.array(a_ub) if a_ub else None,
                      b_ub=np.array(b_ub) if b_ub else None, A_eq=pw, b_eq=np.zeros(24),
                      bounds=[(0, None)] * m, method="highs")
        if res.status != 0:
            return {"feasible": False, "status": int(res.status)}
        sup = [fields[i] for i, x in enumerate(res.x) if x > 1e-9]
        # exact: rational solution on the support (null vector of the support columns)
        import sympy as sp
        mat = sp.Matrix(self.fq.W[sup].T.tolist())
        ns = mat.nullspace()
        exact = None
        for v in ns:
            v = v * sp.ilcm(*[x.q for x in v])
            if all(x > 0 for x in v) or all(x < 0 for x in v):
                exact = [abs(int(x)) for x in v]
                break
        return {"feasible": True, "support": sup, "lp": [float(res.x[fields.index(i)])
                                                         for i in sup], "exact": exact}

    def roots_between(self, sup: list[int]) -> list[tuple]:
        """pairs of vev weights that differ by a root of a non-abelian factor (then the
        off-diagonal D-terms may not vanish with one component per weight)."""
        import strings4d.three_family_point as T
        roots = set()
        for f in self.facs:
            for r in f.pos:
                v = tuple(int(x) for x in np.array(r) @ T.LF)
                roots.add(v)
                roots.add(tuple(-x for x in v))
        bad = []
        for a, b in itertools.combinations(sup, 2):
            d = tuple(int(x) for x in self.fq.W[a] - self.fq.W[b])
            if d in roots:
                bad.append((a, b))
        return bad

    def mass_terms(self, vev: list[int], targets: list[int], degree: int = 4) -> dict:
        """For the left weights `targets` (free fractional states), gauge-allowed bilinears
        t t' phi^k (Cartan level: p_t + p_t' + sum k_i p_i = 0, k_i >= 0, sum k_i <= degree,
        phi in `vev`), t' any left weight; maximum matching among targets + partners."""
        W = self.fq.W
        sums = {tuple([0] * 24): 0}
        frontier = {tuple([0] * 24)}
        for d in range(1, degree + 1):
            nxt = set()
            for v in frontier:
                for i in vev:
                    u = tuple(int(a + b) for a, b in zip(v, W[i], strict=True))
                    if u not in sums:
                        sums[u] = d
                        nxt.add(u)
            frontier = nxt
        edges = {}
        for t in targets:
            for n in range(len(W)):
                if n == t:
                    continue
                need = tuple(-int(a) - int(b) for a, b in zip(W[t], W[n], strict=True))
                if need in sums:
                    edges.setdefault(t, set()).add((n, sums[need]))
        # maximum matching in the general graph of allowed bilinears, weighted by the number of
        # targets an edge covers (a mass term pairs two chiral multiplets)
        import networkx as nx
        g = nx.Graph()
        tset = set(targets)
        for t, es in edges.items():
            for pn, _ in es:
                g.add_edge(t, pn, weight=(t in tset) + (pn in tset))
        mt = nx.max_weight_matching(g)
        covered = {x for e in mt for x in e} & tset
        return {"targets": len(targets), "with_coupling": len(edges), "matched": len(covered),
                "min_degree": {str(t): min(d for _, d in e) for t, e in edges.items()}}


def rescue_point(s1, p, c, w, y, cachedir: Path | None = None, degree: int = 4,
                 trials: int = 30, seed: int = 1) -> dict:
    """R642-R643 at one hypercharge: all breaking patterns, the clash-free Cartan D-flat
    direction (random maximal independent sets of the root-clash graph of the Y-neutral SM
    singlets, then the largest D-flat support inside) that breaks the most factors and pairs the
    most free fractional states with gauge-allowed mass terms of degree <= `degree`."""
    import random

    import networkx as nx
    from scipy.optimize import linprog
    s = setup(s1, p, c, w, cachedir)
    res = Rescue(s, c, w, y)
    fq = res.fq
    pats = res.patterns()
    ok = [t for t in pats if t["free_chiral"] == 0 and t["viol_chiral"] == 0]
    best_pat = min(ok, key=lambda t: (len(t["broken"]), t["broken"])) if ok else None
    sg = res.singlets()
    wf = fq.W.astype(float)

    def maxsup(fields):
        out = []
        for i in fields:
            a = np.zeros((1, len(fields)))
            a[0, fields.index(i)] = -1
            r = linprog(np.ones(len(fields)), A_ub=a, b_ub=[-1], A_eq=wf[fields].T,
                        b_eq=np.zeros(24), bounds=[(0, None)] * len(fields), method="highs")
            if r.status == 0:
                out.append(i)
        return out

    rec = {"audit": res.audit, "patterns": pats, "minimal_pattern": best_pat,
           "singlets": len(sg)}
    # hidden factors that y itself breaks to a proper centralizer: the vacuum must break them
    # (Y-neutral SM-singlet vevs charged under the factor), else Y is not a symmetry of K
    d = _lcm_den(res.y)
    yi = np.array([int(t * d) for t in res.y], dtype=np.int64)
    import astra_line20_audit as AU
    ybroken = {}
    for i in fq.hidden:
        if not ((fq.posLF[i] @ yi) != 0).any():
            continue
        mask = np.zeros(len(fq.left), dtype=bool)
        for om in AU.coweights(fq.facs[i]):
            ph, _ = fq._phases(om)
            mask |= ph != 0
        # charged = nonzero weight under the factor (some simple root product != 0)
        ch = (fq.W @ fq.simLF[i].T != 0).any(axis=1)
        fields = [n for n in sg if ch[n]]
        feas = None
        if fields:
            sup = maxsup(sg)
            feas = any(n in sup for n in fields)
        ybroken[str(i)] = {"rank": fq.facs[i].rank, "roots": 2 * len(fq.facs[i].pos),
                           "charged_singlets": len(fields), "dflat_with_them": feas}
    rec["y_broken_factors"] = ybroken
    if best_pat is not None:
        conf = fq.colour + best_pat["keep"]
        rec["true_singlets_after"] = fq.singlet_index(s["wts"], res.y, conf)
    rec["true_singlets_before"] = fq.singlet_index(s["wts"], res.y, res.unbroken)
    if best_pat is None:
        return rec
    must = best_pat["broken"]
    keep = best_pat["keep"]
    targets = [int(t) for t in np.flatnonzero(fq.evaluate(res.y, fq.colour + keep)["free"])]
    g = nx.Graph()
    g.add_nodes_from(sg)
    g.add_edges_from(res.roots_between(sg))
    rng = random.Random(seed)
    best = None
    for _ in range(trials):
        ind = sorted(nx.maximal_independent_set(g, seed=rng.randint(0, 10**6)))
        ms = maxsup(ind)
        br = [j for j in must if any(fq.unit[j]["charged"][n] for n in ms)]
        m = res.mass_terms(ms, targets, degree)
        k = (len(br), m["matched"])
        if best is None or k > best[0]:
            best = (k, ms, br, m)
        if k == (len(must), len(targets)):
            break
    (_, matched), ms, br, m = best
    rec.update(targets=len(targets), vevs=[int(t) for t in ms], broken_by_vevs=br,
               matched=matched, clashes=len(res.roots_between(ms)),
               min_degree_hist=dict(Counter(m["min_degree"].values())),
               dflat_residual=float(np.abs(wf[ms].T @ _positive(wf[ms])).max()))
    return rec


def _positive(wsub: np.ndarray) -> np.ndarray:
    """a strictly positive D-flat vector on the given weights (sum of LP vertices)."""
    from scipy.optimize import linprog
    n = len(wsub)
    tot = np.zeros(n)
    for i in range(n):
        a = np.zeros((1, n))
        a[0, i] = -1
        r = linprog(np.ones(n), A_ub=a, b_ub=[-1], A_eq=wsub.T, b_eq=np.zeros(wsub.shape[1]),
                    bounds=[(0, None)] * n, method="highs")
        tot += r.x
    return tot


def representatives(census_path: Path, sample_path: Path, per_group: int,
                    seed: int = 20261216) -> list[dict]:
    """Up to per_group pairs of every invariant group that are not in the R534 sample (k25),
    distinct points first, seeded order."""
    import random
    rows = A.load_jsonl(census_path)
    done = {key(r) for r in A.load_jsonl(sample_path)}
    groups: dict = {}
    for r in sorted(rows, key=key):
        if "inv" in r and key(r) not in done:
            groups.setdefault(r["inv"], []).append(r)
    rng = random.Random(seed)
    picks = []
    for inv in sorted(groups):
        g = groups[inv]
        rng.shuffle(g)
        seen, pick = set(), []
        for r in g:
            pt = json.dumps([r["s1"], r["p"]])
            if pt not in seen:
                seen.add(pt)
                pick.append(r)
        pick += [r for r in g if r not in pick]
        picks.append([{"s1": r["s1"], "p": r["p"], "pair": r["pair"], "y_pair": r["y_pair"],
                       "inv": inv} for r in pick[:per_group]])
    # round robin over the groups, so that an interrupted pass covers every group
    out = []
    for k in range(per_group):
        out += [g[k] for g in picks if k < len(g)]
    return out


def reaudit(paths: list[Path], cachedir: Path) -> list[dict]:
    """R641: every solution of earlier floor files (all subspaces stored) re-audited with
    the centralizer rule; per pair and k_Y: count, minimal free, minimal violations, and the
    first physical solution."""
    out = []
    for path in paths:
        for r in A.load_jsonl(path):
            if not r.get("sols"):
                continue
            s = setup(r["s1"], r["p"], *r["pair"], cachedir)
            fq = FastQuant(s, *r["pair"])
            old = FastQuant(s, *r["pair"], mode="factor")
            rec = {"s1": r["s1"], "p": r["p"], "pair": r["pair"], "y_pair": r.get("y_pair"),
                   "by_ky": {}, "phys": None}
            for sol in sorted(r["sols"], key=lambda t: Fraction(t["ky"])):
                a, b = fq.check(sol["y"]), old.check(sol["y"])
                d = rec["by_ky"].setdefault(sol["ky"], {"n": 0, "free_min": 10**9,
                                                        "viol_min": 10**9,
                                                        "old_free_min": 10**9,
                                                        "old_viol_min": 10**9})
                d["n"] += 1
                d["free_min"] = min(d["free_min"], a["free"])
                d["viol_min"] = min(d["viol_min"], a["violations"])
                d["old_free_min"] = min(d["old_free_min"], b["free"])
                d["old_viol_min"] = min(d["old_viol_min"], b["violations"])
                if rec["phys"] is None and a["free"] == 0 and a["violations"] == 0:
                    rec["phys"] = {"ky": sol["ky"], "y": sol["y"], "audit": a}
            out.append(rec)
    return out


def summary(census_path: Path, pass_path: Path, reaudit_path: Path, rescue_path: Path,
            limit_path: Path, sample_path: Path, out: Path) -> dict:
    """Compact data for tests/data/astra_line21.json."""
    cen = A.load_jsonl(census_path)
    groups: dict = {}
    for r in cen:
        g = groups.setdefault(r["inv"], {"pairs": 0, "y": round(r["y_pair"], 4),
                                          "states": r["states"], "anomalous": r["anomalous"]})
        g["pairs"] += 1
    samp = {key(r): r for r in A.load_jsonl(sample_path)}
    inv_of = {key(r): r["inv"] for r in cen}
    for k, r in samp.items():
        g = groups[inv_of[k]]
        g.setdefault("sample", []).append(
            {"status": r["status"], "kys": sorted({t["ky"] for t in r.get("sols", [])},
                                                  key=Fraction)})
    pas = A.load_jsonl(pass_path) if pass_path.exists() else []
    for r in pas:
        g = groups[r["inv"]]
        g.setdefault("pass", []).append(
            {"status": r["status"], "kys": sorted(r.get("by_ky", {}), key=Fraction),
             "phys": r["phys"]["ky"] if r.get("phys") else None,
             "full_pairing": r["full_pairing"]["ky"] if r.get("full_pairing") else None})
    data = {
        "census": [{"key": key(r), "inv": r["inv"], "y": r["y_pair"], "states": r["states"],
                    "kernel_copy1_rank": r["lemma"]["kernel_copy1_rank"],
                    "copy1_share": r["lemma"]["copy1_share"], "nq": r["lemma"]["nq"],
                    "q_only_copy1": r["lemma"]["q_only_copy1"]} for r in cen],
        "groups": groups,
        "pass": pas,
        "reaudit": json.loads(reaudit_path.read_text()),
        "rescue": json.loads(rescue_path.read_text()),
        "limit_pair": A.load_jsonl(limit_path)[-1] if limit_path.exists() else None,
    }
    out.write_text(json.dumps(data, indent=0) + "\n")
    return {"pairs": len(cen), "groups": len(groups), "pass": len(pas)}


def main():
    cmd = sys.argv[1]
    if cmd == "census":
        a = sys.argv[2:]
        print(census(Path(a[0]), Path(a[1]), Path(a[2]), float(a[3]) if len(a) > 3 else 1e9))
        return
    if cmd == "summary":
        print(summary(*[Path(x) for x in sys.argv[2:9]]))
        return
    if cmd == "reaudit":
        a = sys.argv[2:]
        res = reaudit([Path(x) for x in a[2:]], Path(a[1]))
        Path(a[0]).write_text(json.dumps(res) + "\n")
        for r in res:
            print(r["pair"], {k: (v["n"], v["free_min"], v["viol_min"], v["old_free_min"],
                                  v["old_viol_min"]) for k, v in r["by_ky"].items()},
                  r["phys"] and r["phys"]["ky"])
        return
    if cmd == "reps":
        a = sys.argv[2:]
        reps = representatives(Path(a[0]), Path(a[1]), int(a[2]))
        Path(a[3]).write_text(json.dumps(reps) + "\n")
        print(len(reps), dict(Counter(r["inv"] for r in reps)))
        return
    if cmd == "rescue":
        a = sys.argv[2:]
        import astra_line20_audit as AU
        r = next(t for t in AU.cases() if t["s1"] == [0, 0, 0, 1, 0, 0] and t["pair"] == [4, 2]
                 and t["p"] == [[0, 1, 2, 0], [0, 2, 0, 0, 0, 0], [0] * 6])  # R474, dot's case
        rec = rescue_point(r["s1"], r["p"], *r["pair"], r["y"], Path(a[1]))
        rec.update(s1=r["s1"], p=r["p"], pair=r["pair"], y=r["y"])
        Path(a[0]).write_text(json.dumps(rec, indent=0) + "\n")
        print({k: v for k, v in rec.items() if k != "patterns"})
        return
    if cmd == "pass":
        a = sys.argv[2:]
        reps = json.loads(Path(a[0]).read_text())
        print(run_pass(reps, Path(a[1]), Path(a[2]), Fraction(a[3]),
                       float(a[4]) if len(a) > 4 else 1e9, int(a[5]) if len(a) > 5 else 200000))
        return
    raise SystemExit(f"unknown command {cmd}")


if __name__ == "__main__":
    main()
