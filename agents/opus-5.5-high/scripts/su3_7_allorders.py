# ruff: noqa: E501
"""Vacua of the SU(3)^7 model whose F-terms vanish at every order allowed by the selection rules
(task su3-7-breaking).

Rules used for a monomial of W: exact charges under the torus of the commutant, triality of every SU(3),
sector sum = 0 mod 6, and the discrete R symmetry of a 120 degree turn of the first right plane:
R(W) = 1 mod 3 with
   A 0   B1 1   B2 0   B3 0   P -1/2   C 3/2   D 1/3   E 1/3   F 7/6
(H-momentum along that plane, and the action on the T3 ground states: two of them, on which the turn has the
different eigenvalues fixed by a trace of modulus 1; see the report).
Every support is a circuit: charges of rank r and r + 1 fields, so every neutral monomial is a power of one
monomial m0 and the check over all orders is finite.
Run: python FILE EMBEDDING_NUMBER [DRAWS]      (writes data/su3_7_allorders_NUMBER.json)
"""

import itertools
import json
import sys
import time
from collections import Counter
from fractions import Fraction as Fr
from math import gcd, lcm
from pathlib import Path

import numpy as np
import su3_7_embed as se
import su3_7_flat as sf
import su3_7_read as sr
import su3_7_vacuum as sv
import sympy as sp
from scipy.optimize import linprog

DATA = Path(__file__).parent.parent / "data"
GRADE = {"A": 0, "B1": 0, "B2": 0, "B3": 0, "C": 3, "P": 3, "D": 4, "E": 4, "F": 5}
R6 = {"A": 0, "B1": 6, "B2": 0, "B3": 0, "C": 9, "P": -3, "D": 2, "E": 2, "F": 7}  # 6 R, W has 6 mod 18


def short(tag):
    return tag if tag[0] == "B" else tag[0]


def torus(md, emb, ys):
    """Diagonal commutant generators as {factor: integer triple}: per factor the root directions that commute."""
    out = []
    for i, e in enumerate(emb):
        if e == "N":
            out += [{i: (1, -1, 0)}, {i: (0, 1, -1)}]
        if e == "W":
            out.append({i: (1, 1, -2)})
    return out


class Weights:
    def __init__(self, num):
        self.md = sf.Model()
        self.sup = sv.Super(self.md)
        self.emb, self.ys = sr.pick(num)
        md = self.md
        self.pr = sv.Problem(md, self.sup, self.emb, self.ys)
        tor = torus(md, self.emb, self.ys)
        ops = [np.real(np.diag(md.matrix({i: np.diag(t).astype(complex) for i, t in el.items()}))) for el in tor]
        full = [md.matrix({i: np.diag(t).astype(complex) for i, t in el.items()}) for el in tor]
        assert ops
        b = self.pr.basis
        tags = np.array(self.pr.tags)
        self.vec, self.tag, self.q = [], [], []
        for t in dict.fromkeys(self.pr.tags):
            sub = b[:, tags == t]
            small = [sub.conj().T @ f @ sub for f in full]
            mix = sum(w * s for w, s in zip(np.random.default_rng(1).normal(size=len(small)), small, strict=True))
            _, u = np.linalg.eigh(mix)
            v = sub @ u
            for k in range(v.shape[1]):
                x = v[:, k]
                q = [float(np.real(np.vdot(x, f @ x))) for f in full]
                assert np.abs(np.array(q) - np.round(q)).max() < 1e-7
                self.vec.append(x)
                self.tag.append(t)
                self.q.append([int(round(y)) for y in q])
        self.q = np.array(self.q)
        fs = {}
        for name, _, f, n in se.fields():
            for c in range(n):
                fs[f"{name}{c + 1}" if n > 1 else name] = [{se.F3: 1, se.B3: -1}.get(f.get(i), 0) for i in range(6)]
        self.tri = np.array([fs[t] for t in self.tag])
        self.grade = np.array([GRADE[short(t)] for t in self.tag])
        self.r6 = np.array([R6[short(t)] for t in self.tag])

    def allowed(self, n):
        n = np.asarray(n)
        return not (n @ self.q).any() and not ((n @ self.tri) % 3).any() and (n @ self.grade) % 6 == 0 and (n @ self.r6) % 18 == 6

    def orders(self, support, m0):
        """Lowest allowed term of W inside the support, and linear in one other neutral field, over all orders."""
        size = len(self.tag)
        base = np.zeros(size, int)
        base[support] = m0
        hits = []
        for j in range(1, 55):
            if self.allowed(j * base):
                hits.append(("support", int(j * base.sum())))
                break
        qs = sp.Matrix(self.q[support].T.tolist())
        for x in range(size):
            if x in support:
                continue
            sol = particular(qs, -self.q[x])
            if sol is None:
                continue
            # all solutions: sol + t m0, t rational with integer entries
            sol = [Fr(int(s.p), int(s.q)) for s in sol]
            den = lcm(*[s.denominator for s in sol])
            t0 = next((Fr(a, den * max(m0)) for a in range(den * max(m0)) if all((s + Fr(a, den * max(m0)) * m).denominator == 1 for s, m in zip(sol, m0, strict=True))), None)
            if t0 is None:
                continue
            first = [int(s + t0 * m) for s, m in zip(sol, m0, strict=True)]
            low = max(-(a // m) for a, m in zip(first, m0, strict=True))
            for j in range(low, low + 55):
                n = np.zeros(size, int)
                n[support] = [a + j * m for a, m in zip(first, m0, strict=True)]
                assert (n >= 0).all()
                n[x] += 1
                if self.allowed(n):
                    hits.append((self.tag[x], int(n.sum())))
                    break
        return hits


def particular(m, rhs):
    try:
        s, p = m.gauss_jordan_solve(sp.Matrix([int(v) for v in rhs]))
    except ValueError:
        return None
    return list(s.subs({x: 0 for x in p}))


def search(num, draws):
    w = Weights(num)
    md = w.md
    gen = md.gen.reshape(-1, md.dim, md.dim)
    rng = np.random.default_rng(num)
    use = np.array([any(q) for q in w.q])  # neutral Cartan components of P are left at zero
    idx = np.flatnonzero(use)
    a = np.vstack([w.q[idx].T, np.ones(len(idx))]).astype(float)
    rhs = np.zeros(len(a))
    rhs[-1] = 1
    seen, stat, rows, t0 = set(), Counter(), [], time.time()
    print("".join(w.emb), se.levels(w.emb, w.ys), "neutral", len(w.tag), "charged", len(idx), "torus", w.q.shape[1], "rank", np.linalg.matrix_rank(w.q))
    for _ in range(draws):
        r = linprog(rng.exponential(size=len(idx)) ** 3, A_eq=a, b_eq=rhs, method="highs-ds")
        s = tuple(int(i) for i in idx[r.x > 1e-9])
        if s in seen:
            continue
        seen.add(s)
        rank = np.linalg.matrix_rank(w.q[list(s)])
        if rank < np.linalg.matrix_rank(w.q):
            stat["a U(1) left"] += 1
            continue
        assert len(s) == rank + 1
        x = r.x[np.isin(idx, s)]
        phi = sum(np.sqrt(v) * w.vec[i] for v, i in zip(x, s, strict=True))
        d = np.linalg.norm(np.real((gen @ phi) @ phi.conj()))
        if d > 1e-9:
            stat["root part of D not zero"] += 1
            continue
        st = sf.structure(sf.unbroken(md, phi, 1e-6)[0])
        if st != (12, 1):
            stat[f"left {st}"] += 1
            continue
        fr = [Fr(float(v / x.min())).limit_denominator(50) for v in x]
        den = lcm(*[f.denominator for f in fr])
        m0 = [int(f * den) for f in fr]
        g = gcd(*m0)
        m0 = [m // g for m in m0]
        assert not (np.array(m0) @ w.q[list(s)]).any()
        hits = w.orders(list(s), m0)
        low = min((h[1] for h in hits), default=None)
        cub = float(np.abs(w.sup.grad(phi)).max())
        stat[f"Standard Model group, first allowed term {low}"] += 1
        rows.append({"support": [w.tag[i] for i in s], "indices": list(s), "m0": m0, "first allowed": low, "terms": sorted({f"{t}:{n}" for t, n in hits}), "cubic F": cub, "phi2": [str(m) for m in m0]})
    print(dict(stat), f"[{time.time() - t0:.0f} s]", flush=True)
    rows.sort(key=lambda r: (r["first allowed"] is not None, -(r["first allowed"] or 0)))
    out = []
    for r in rows[:12]:
        phi = sum(np.sqrt(m) * w.vec[i] for m, i in zip(r["m0"], r["indices"], strict=True))
        phi = phi / np.linalg.norm(phi)
        cnt, s, _ = sv.light(md, w.sup, w.emb, w.ys, phi)
        r["massless with cubic W"] = sv.pretty(sv.multiplets(cnt))
        out.append(r)
        print(r["first allowed"], dict(Counter(r["support"])), r["m0"], "cubic F", f"{r['cubic F']:.1e}", r["terms"][:6], "|", r["massless with cubic W"], flush=True)
    (DATA / f"su3_7_allorders_{num}.json").write_text(json.dumps({"embedding": "".join(w.emb), "Y": [[str(v) for v in y] for y in w.ys], "draws": draws, "statistics": dict(stat), "best": out,
                                                                 "fields": [[t, q.tolist()] for t, q in zip(w.tag, w.q, strict=True)]}, indent=0))
    return w, rows


def rules_check(w):
    """The nine families of cubic terms used in su3_7_vacuum obey the rules above."""
    names = {n: (GRADE[short(n)], R6[short(n)]) for n in ("B1", "B2", "B3", "C", "P1", "E1", "F1")}
    for t in (("B1", "B2", "B3"), ("B3", "C", "P1"), ("E1", "E1", "E1"), ("P1", "E1", "F1")):
        assert sum(names[x][0] for x in t) % 6 == 0 and sum(names[x][1] for x in t) % 18 == 6, t
    bad = [t for t in itertools.combinations_with_replacement(("B1", "B2"), 1) for u in [("C", "P1")] if sum(names[x][1] for x in t + u) % 18 == 6]
    return "B1 C P or B2 C P allowed by the discrete rule alone: " + str(bad)


if __name__ == "__main__":
    print(rules_check(None))
    search(int(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 2000)
