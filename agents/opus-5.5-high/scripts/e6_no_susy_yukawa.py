"""Selection rules for masses, Yukawas and proton decay in the model 610 without supersymmetry.

States: ../data/e6_no_susy_yukawa.json, written by e6_no_susy_yukawa_states.py. Each state has 14
charges, right-moving momentum p (A2 + D4 Dynkin labels), internal H-momentum r and sector (a, al).
Tree amplitudes f f s_0 ... s_n: canonical pictures -1/2, -1/2, -1, ..., -1 and n picture changes.
Rules: sum a = 0 mod 6, sum al = 0 mod 2, all 14 charges add to zero, and (p, r) add to zero after n
steps (root of A2 + D4, r_i -> r_i +- 1). A step on a leg needs p.alpha +- r_i = -1 there (-1/2 on a
fermion), and the total must work for every choice of the n legs. Three scalars: one step, also on
any leg. These are NECESSARY conditions: no amplitude is computed. Four fermions: no step.
With two or more picture changes the terms k.psi k'.psi also exist (labels add to zero, no step);
they are counted apart.

Matrices get random coefficients on the allowed entries, so ranks are upper bounds, except `pivots`:
a triangular elimination that holds for any nonzero coefficients. Vevs are Cartan weight components;
a field and its conjugate are switched on together.
Run (3 min, one process): PYTHONPATH=src:agents/opus-5.5-high/scripts python \
agents/opus-5.5-high/scripts/e6_no_susy_yukawa.py
Options: --search N (N random common sets of vevs), --top (degrees of the Yukawas of the
supersymmetric orbit 5 with these rules, against e6_local_pictures.py).
"""

import argparse
import itertools
import json
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import e6_no_susy_orbits as no
import e6_orbit5_labels as lab
import numpy as np
import scipy.sparse as ss
import sympy as sp
from scipy.optimize import Bounds, LinearConstraint, milp

from strings4d import front_a3 as fa

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_no_susy_yukawa.json"
DEN, HALF = 36, Fr(1, 2)
Y6 = np.array([0, 0, 0, 0, -3, -4, 1, -2, 5, -1, -6, 0, 0, 0.])
STEPS = [row[:9] for row in lab.picture_changes()[1:]]
_M = sp.diag(lab.CARTAN["A2"], lab.CARTAN["D4"]).inv()
DUAL = [[lab.frac(x) for x in sp.Matrix([s[:6]]) * _M] for s in STEPS]
SHIFT = [np.array([0] * 14 + [DEN * t for t in s]) for s in STEPS]


def key(v, a, al):
    return (*map(int, v), int(a) % 6, int(al) % 2)


class Model:
    """Left-handed fermions F and scalars S (with conjugates) of a list of rows."""

    def __init__(self, rows, gi, colour, weak):
        self.gi, self.F, self.S = gi, [], []
        for a, al, q, r, p, n in rows:
            q, r, p = ([Fr(x) for x in t.split()] for t in (q, r, p))
            for s in (1,) if a in (0, 3) else (1, -1):
                if s * r[0] not in (0, HALF):
                    continue
                f = {"a": s * a % 6, "al": al, "n": n, "k": (s * a % 6, al),
                     "q": np.array([float(s * x) for x in q])}
                full = [DEN * s * x for x in (*q, *p, *r[1:])]
                assert all(x.denominator == 1 for x in full)
                f["L"] = np.array([int(x) for x in full])
                pole = -1 if r[0] == 0 else -HALF
                f["step"] = []
                for t, dual, vec in zip(STEPS, DUAL, SHIFT, strict=True):
                    x = sum(s * u * v for u, v in zip((*p, *r[1:]), (*dual, *t[6:]), strict=True))
                    assert x >= pole
                    if x == pole:
                        f["step"].append(vec)
                f["col"] = tuple(self.dynkin(f["q"], c) for c in colour)
                f["t3"], f["Y"] = self.dynkin(f["q"], weak), round(float(f["q"] @ Y6))
                (self.S if r[0] == 0 else self.F).append(f)
        self.at = defaultdict(list)
        for i, f in enumerate(self.S):
            self.at[key(f["L"], f["a"], f["al"])].append(i)
        self.bar = [self.at[key(-f["L"], -f["a"], f["al"])][0] for f in self.S]

    def dynkin(self, q, x):
        return round(2 * float(q @ self.gi @ x) / float(x @ self.gi @ x))

    def pick(self, X, col, t3, y):
        return [i for i, f in enumerate(X) if (f["col"], f["t3"], f["Y"]) == (col, t3, y)]

    def cubic(self, f, g):
        """Scalars s with f f s allowed."""
        return self.at.get(key(-f["L"] - g["L"], -f["a"] - g["a"], f["al"] + g["al"]), [])

    def entries(self, rows, cols, on):
        out = {}
        for i, j in itertools.product(rows, cols):
            c = [s for s in self.cubic(self.F[i], self.F[j]) if s in on]
            if c:
                out[i, j] = c
        return out

    def quartic(self, rows, cols, A, on):
        """{(i, j): pairs of scalars}, one picture change."""
        A, out = sorted(A), {}
        LA = np.array([self.S[s]["L"] for s in A])
        for i, j in itertools.product(rows, cols):
            f, g, hit = self.F[i], self.F[j], set()
            base = -f["L"] - g["L"]
            for st in f["step"]:
                for s, v in zip(A, base - st - LA, strict=True):
                    x = self.S[s]
                    for t in self.at.get(key(v, -f["a"] - g["a"] - x["a"],
                                             f["al"] + g["al"] + x["al"]), ()):
                        tot = base - x["L"] - self.S[t]["L"]
                        if t in on and all(any((tot == z).all() for z in y["step"])
                                           for y in (g, x, self.S[t])):
                            hit.add((s, t))
            if hit:
                out[i, j] = sorted(hit)
        return out

    def trilinears(self):
        """Triples of scalars allowed with one picture change."""
        out, S = set(), self.S
        for i, s in enumerate(S):
            for j in range(i, len(S)):
                t = S[j]
                for st in s["step"]:
                    v = -s["L"] - t["L"] - st
                    for k in self.at.get(key(v, -s["a"] - t["a"], s["al"] + t["al"]), ()):
                        if k >= j and (i, j, k) not in out and all(
                                any((st == z).all() for z in x["step"]) for x in (t, S[k])):
                            out.add((i, j, k))
        return out


def supersymmetric_control(m):
    """Every cubic term must appear with each of its three fields as the scalar."""
    half = np.array([0] * 20 + [DEN // 2] * 3)
    chi = {key(f["L"], f["a"], 0) for f in m.F
           if key(f["L"] + half, f["a"], 0) in m.at}
    terms, bad = set(), 0
    vec = [(np.array(k[:23]), k[23], k) for k in chi]
    for (x, a, kx), (y, b, ky) in itertools.combinations_with_replacement(vec, 2):
        if key(-x - y, -a - b, 0) in m.at:
            z = key(-x - y - half, -a - b, 0)
            bad += z not in chi
            terms.add(tuple(sorted((kx, ky, z))))
    return len(terms), bad, len(m.trilinears())


# ------------------------------------------------------------------ mass matrices

def pivots(M):
    """Lower bound of the rank for any nonzero coefficients (eliminates single entries)."""
    M, n = M.copy(), 0
    while M.any():
        c, r = np.flatnonzero(M.sum(0) == 1), np.flatnonzero(M.sum(1) == 1)
        if len(c):
            i, j = np.flatnonzero(M[:, c[0]])[0], c[0]
        elif len(r):
            i, j = r[0], np.flatnonzero(M[r[0]])[0]
        else:
            return n
        M[i], M[:, j], n = 0, 0, n + 1
    return n


class Masses:
    def __init__(self, m, seed=1):
        self.m, rng = m, np.random.default_rng(seed)
        self.co = defaultdict(lambda: rng.choice([-1, 1]) * rng.uniform(.5, 1.5))
        F, S, one, c, cb = m.F, m.S, (0, 0), (1, 0), (-1, 0)
        p = {"Q": (c, 1, 1), "Qd": (c, -1, 1), "Qb": (cb, -1, -1), "Qdb": (cb, 1, -1),
             "u": (cb, 0, -4), "ub": (c, 0, 4), "d": (cb, 0, 2), "db": (c, 0, -2),
             "X": (c, 1, -5), "Xb": (cb, -1, 5), "L": (one, -1, -3), "Lb": (one, 1, 3),
             "e": (one, 0, 6), "eb": (one, 0, -6), "T": (one, -2, 0), "Tb": (one, 2, 0),
             "O": ((2, -1), 0, 0), "Ob": ((-2, 1), 0, 0)}
        self.f = f = {k: m.pick(F, *v) for k, v in p.items()}
        self.neutral = set(m.pick(S, one, 0, 0))
        self.fields = sorted({min(i, m.bar[i]) for i in self.neutral})
        self.hu = m.pick(S, one, -1, 3)
        self.hd = [m.bar[i] for i in self.hu]
        self.blocks = {"Q": (f["Q"], f["Qb"]), "u": (f["ub"], f["u"]), "d": (f["db"], f["d"]),
                       "L": (f["L"], f["Lb"]), "e": (f["eb"], f["e"]), "X": (f["X"], f["Xb"]),
                       "T": (f["T"], f["Tb"]), "O": (f["O"], f["Ob"])}
        self.charged = {"up": (f["Q"] + f["ub"], f["u"] + f["Qb"]),
                        "down": (f["Qd"] + f["db"] + f["X"], f["d"] + f["Qdb"] + f["Xb"]),
                        "lepton": (f["L"] + f["eb"] + f["T"], f["e"] + f["Lb"] + f["Tb"])}
        self.ent = {k: m.entries(a, b, self.neutral) for k, (a, b) in self.blocks.items()}
        self.cent = {k: (m.entries(a, b, self.neutral), m.entries(a, b, {*self.hu, *self.hd}))
                     for k, (a, b) in self.charged.items()}
        self.tri = m.trilinears()

    def matrix(self, E, rows, cols, on):
        M = np.zeros((len(rows), len(cols)))
        for (i, j), v in E.items():
            for s in v:
                if s in on:
                    M[rows.index(i), cols.index(j)] += self.co[i, j, s]
        return M

    def rank(self, E, k, on):
        return int(np.linalg.matrix_rank(self.matrix(E, *self.blocks[k], on), 1e-9))

    def light(self, k, on, higgs):
        """Yukawa matrix of the massless fermions in the background `on`."""
        E0, E1 = self.cent[k]
        U, s, V = np.linalg.svd(self.matrix(E0, *self.charged[k], on))
        n = int((s > 1e-9).sum())
        return U[:, n:].T @ self.matrix(E1, *self.charged[k], higgs) @ V[n:].T

    def scalar_mass(self, states, on):
        """m^2 matrix linear in the vevs from the trilinears s_i s_j^* phi."""
        pos = {s: n for n, s in enumerate(states)}
        anti = {self.m.bar[s]: n for s, n in pos.items()}
        M = np.zeros((len(states),) * 2)
        for t in self.tri:
            a, b = [s for s in t if s in pos], [s for s in t if s in anti]
            if len(a) == len(b) == 1 and a != b and sum(s in on for s in t) == 1:
                M[pos[a[0]], anti[b[0]]] += self.co["s", t]
                M[anti[b[0]], pos[a[0]]] += self.co["s", t]
        return M

    def vacuum(self, sel):
        m = self.m
        on = {*sel, *(m.bar[s] for s in sel)}
        q = np.array([m.S[s]["q"] for s in sel])
        tr = sum(f["n"] * f["q"] for f in m.F)
        out = {"pivots": {k: pivots(self.matrix(E, *self.blocks[k], on) != 0)
                          for k, E in self.ent.items()},
               "massless Cartan bosons without / with the axion":
                   [14 - int(np.linalg.matrix_rank(x, 1e-6)) for x in (q, np.vstack([q, tr]))],
               "Y massless": bool(abs(q @ Y6).max() < 1e-9 and abs(tr @ Y6) < 1e-9)}
        w, V = np.linalg.eigh(self.scalar_mass(self.hu, on))
        K = V[:, abs(w) < 1e-9]
        out["doublets m^2 >0, <0, 0"] = [int(x.sum()) for x in (w > 1e-9, w < -1e-9,
                                                                abs(w) < 1e-9)]
        for k, hs in (("up", self.hu), ("down", self.hd), ("lepton", self.hd)):
            ys = [self.light(k, on, {h}) for h in hs]
            rk = [int(np.linalg.matrix_rank(sum(x * y for x, y in zip(v, ys, strict=True)), 1e-6))
                  for v in K.T]
            out[k] = {"light": list(ys[0].shape), "rank with each surviving doublet": rk}
        for y in (-2, 4):
            w = np.linalg.eigvalsh(self.scalar_mass(m.pick(m.S, (1, 0), 0, y), on))
            out[f"triplet scalars 6Y = {y}, m^2 >0, <0, 0"] = [
                int(x.sum()) for x in (w > 1e-9, w < -1e-9, abs(w) < 1e-9)]
        out["pairs that source a trilinear"] = len(self.sources() & {
            tuple(sorted(x)) for x in itertools.combinations(sel, 2)})
        return out

    def sources(self):
        """Pairs of neutral fields whose product is linear in a third neutral scalar."""
        m, out = self.m, set()
        for t in self.tri:
            if set(t) <= self.neutral:
                for x in itertools.combinations(t, 2):
                    out.add(tuple(sorted(min(i, m.bar[i]) for i in x)))
        return out

    def flat_bound(self, need=None, weights="QudLe"):
        """Largest number of cubic exotic masses (as a matching, so an upper bound of the ranks)
        for a set of fields without any trilinear source, cancellations not allowed."""
        ent = [(k, i, j, min(s, self.m.bar[s])) for k in "QudLe"
               for (i, j), v in self.ent[k].items() for s in v]
        at = {s: n for n, s in enumerate(self.fields)}
        nf, rows, lo, hi = len(at), [], [], []
        for a, b in self.sources():
            rows.append({at[a]: 1, at[b]: 1} if a != b else {at[a]: 2})
            lo.append(0)
            hi.append(1)
        once = defaultdict(dict)
        for n, (k, i, j, s) in enumerate(ent):
            rows.append({nf + n: 1, at[s]: -1})
            lo.append(-1)
            hi.append(0)
            once[k, "row", i][nf + n] = once[k, "col", j][nf + n] = 1
        for r in once.values():
            rows.append(r)
            lo.append(0)
            hi.append(1)
        for k, v in (need or {}).items():
            rows.append({nf + n: 1 for n, e in enumerate(ent) if e[0] == k})
            lo.append(v)
            hi.append(99)
        A = ss.lil_matrix((len(rows), nf + len(ent)))
        for n, r in enumerate(rows):
            for c, v in r.items():
                A[n, c] = v
        c = np.r_[np.zeros(nf), [-float(e[0] in weights) for e in ent]]
        r = milp(c, constraints=LinearConstraint(A.tocsr(), lo, hi), bounds=Bounds(0, 1),
                 integrality=np.ones(len(c)), options={"time_limit": 300})
        return None if r.x is None else (round(-r.fun), round(-r.mip_dual_bound, 3))


def all_orders(ms, on):
    """Rank allowed at some order: labels in the integer span of vevs, steps and moduli (6, 2, 2);
    the last coordinate is (scalars + picture changes) mod 2."""
    m = ms.m
    rows = [[*m.S[s]["L"], m.S[s]["a"], m.S[s]["al"], 1] for s in on]
    rows += [[*s, 0, 0, 1] for s in SHIFT]
    rows += [[0] * 23 + x for x in ([6, 0, 0], [0, 2, 0], [0, 0, 2])]
    h, _, r = fa._int_row_reduce([[int(x) for x in row] for row in rows])
    h = [(next(i for i, t in enumerate(x) if t), [int(t) for t in x]) for x in h[:r]]

    def has(v):
        for k, row in h:
            if v[k] % row[k]:
                return False
            c = v[k] // row[k]
            v = [a - c * b for a, b in zip(v, row, strict=True)]
        return not any(v)

    def rank(rows, cols, higgs):
        E = {}
        for i, j in itertools.product(rows, cols):
            for s in higgs:
                x = [m.F[i], m.F[j], *([] if s is None else [m.S[s]])]
                v = [-int(t) for t in sum(y["L"] for y in x)]
                if has([*v, -sum(y["a"] for y in x), -sum(y["al"] for y in x), 3 - len(x)]):
                    E[i, j] = [0]
                    break
        return int(np.linalg.matrix_rank(ms.matrix(E, list(rows), list(cols), {0}), 1e-9))
    return ({k: rank(a, b, [None]) for k, (a, b) in ms.blocks.items()},
            {k: rank(ms.f[a], ms.f[b], h) for k, a, b, h in (
                ("up", "Q", "u", ms.hu), ("down", "Qd", "d", ms.hd), ("lepton", "L", "e", ms.hd))})


# ------------------------------------------------------------------ proton decay

def four_fermions(m):
    """{operator: number of weight products whose labels add to zero, number with all al = 1}."""
    def leg(w):
        s = -1 if w[-1] == "*" else 1
        col, y = {"Q": (1, 1), "u": (-1, -4), "d": (-1, 2), "L": (0, -3), "e": (0, 6)}[w[0]]
        w3 = [(0, 0)] if col == 0 else [(col, 0), (-col, col), (0, -col)]
        return [(s * f["L"], s * f["a"], f["al"], i) for i, f in enumerate(m.F)
                if f["col"] in w3 and f["Y"] == y]

    def pairs(a, b):
        out = defaultdict(list)
        for x, y in itertools.product(leg(a), leg(b)):
            c = m.F[x[3]]["col"]
            if (a != b or x[3] <= y[3]) and (c != m.F[y[3]]["col"] or c == (0, 0)):
                out[key(x[0] + y[0], x[1] + y[1], x[2] + y[2])].append((x[3], y[3]))
        return out
    out = {}
    for op in ("Q Q Q L", "u u d e", "Q Q u* e*", "Q L u* d*"):
        a, b, c, d = op.split()
        A, B = pairs(a, b), pairs(c, d)
        hit = [(*p, *q) for k, v in A.items() for p in v
               for q in B.get(key(-np.array(k[:23]), -k[23], k[24]), ())]
        out[op] = len(hit), sum(all(m.F[i]["al"] for i in h) for h in hit)
    return out


def triplet_scalars(m):
    """Coloured scalars (3, 1), by hypercharge and the light-type pairs they couple to."""
    kinds = {"Q": (1, 1), "u": (-1, -4), "d": (-1, 2), "L": (0, -3), "e": (0, 6)}
    fam = {k: [f for f in m.F if f["Y"] == y and (sum(map(abs, f["col"])) == 0) == (c == 0)
               and (f["col"] in ((1, 0), (-1, 1), (0, -1))) == (c == 1)]
           for k, (c, y) in kinds.items()}
    co = defaultdict(set)
    for a, b in ("QQ", "ud", "QL", "ue", "dd", "uu"):
        for f, g in itertools.product(fam[a], fam[b]):
            for s in m.cubic(f, g):
                co[s].add(a + b)
    out = Counter()
    for y in (-2, 4):
        for s in m.pick(m.S, (1, 0), 0, y):
            out[y, (*sorted(co[s]), *(x + "*" for x in sorted(co[m.bar[s]])))] += 1
    return out


def load():
    raw = json.loads(DATA.read_text())
    gi = np.array(json.loads(no.DATA.read_text())["ginv"])
    c = [np.array(x, float) for x in raw["colour"]], np.array(raw["weak"], float)
    return raw, Model(raw["rows"], gi, *c), Model(raw["susy"], gi, *c)


def report():
    raw, m, parent = load()
    n = np.array([f["n"] for f in m.F])
    q = np.array([f["q"] for f in m.F])
    g = np.linalg.inv(m.gi)
    tr, viol = no.anomaly(q, n, m.gi)
    print("fermions", n.sum(), "real scalars", sum(f["n"] for f in m.S),
          "anomaly violation", f"{viol:.0e}", "Tr Y", float(tr @ Y6), "k_Y/k_2", Y6 @ g @ Y6 / 36)
    print("supersymmetric control (cubic terms, asymmetric ones, scalar trilinears):",
          supersymmetric_control(parent))
    anom = m.gi @ tr
    ms = Masses(m)
    print("anomalous charge, units of 6:", {k: dict(Counter(
        round(float(m.F[i]["q"] @ anom) / 6, 2) + 0. for i in ms.f[k]))
        for k in ("Q", "u", "d", "L", "e")})
    print("pairs of extra states:", {k: tuple(map(len, v)) for k, v in ms.blocks.items()})
    even = {s for s in ms.neutral if m.S[s]["al"] == 0}
    for name, on in (("all neutral", ms.neutral), ("al = 0 only", even)):
        print(name, "| cubic mass ranks", {k: ms.rank(E, k, on) for k, E in ms.ent.items()},
              "| ranks allowed at some order", *all_orders(ms, on))
    for k, a, b, h in (("up", "Q", "u", ms.hu), ("down", "Qd", "d", ms.hd),
                       ("lepton", "L", "e", ms.hd)):
        r, c = ms.f[a], ms.f[b]
        E = m.entries(r, c, set(h))
        E4 = m.quartic(r, c, ms.neutral, set(h))
        both = {x: [0] for x in {*E, *E4}}
        print(k, "Yukawa: cubic entries", len(E), "rank", np.linalg.matrix_rank(
            ms.matrix(E, r, c, set(h))), "| largest rank with one doublet", max(
            np.linalg.matrix_rank(ms.matrix(E, r, c, {x})) for x in h),
            "| with one vev more: entries", len(E4), "rank of both",
            np.linalg.matrix_rank(ms.matrix(both, r, c, {0})))
    for k in "XTO":
        a, b = ms.blocks[k]
        E = m.quartic(a, b, ms.neutral, ms.neutral)
        need = -(m.F[a[0]]["L"] + m.F[b[0]]["L"])[14:] / DEN
        norm = need[:6] @ np.array(_M.tolist(), float) @ need[:6] + need[6:] @ need[6:]
        print(k, "one or two vevs:", len(ms.ent[k]), len(E),
              "| right-moving norm of the scalar it needs", round(float(norm), 6), "(massless 1)")
    print("scalar trilinears:", len(ms.tri), "only neutral",
          sum(set(t) <= ms.neutral for t in ms.tri))
    print("exotic masses without trilinear sources (best, bound) of 40:", ms.flat_bound(),
          "d of 14:", ms.flat_bound(weights="d"), "L of 20:", ms.flat_bound(weights="L"),
          "with Q = u = e = 2:", ms.flat_bound({"Q": 2, "u": 2, "e": 2}))
    for sel in raw["vacua"]:
        for seed in (1, 2, 3):
            other = Masses.__new__(Masses)
            other.__dict__.update(ms.__dict__)
            rng = np.random.default_rng(seed)
            other.co = defaultdict(lambda rng=rng: rng.choice([-1, 1]) * rng.uniform(.5, 1.5))
            print(f"vacuum with {len(sel)} fields, coefficients {seed}:", other.vacuum(sel))
    print("four fermions (weight products, all al = 1):", four_fermions(m))
    print("triplet scalars (6Y, couplings; * for the conjugate):", dict(triplet_scalars(m)))


def search(trials, seed=11):
    """Random common sets with ranks 2, 2, 14, 20, 2 that leave only the SM Cartan bosons massless:
    (sets found, with an up Yukawa of a surviving doublet, with up, down and lepton)."""
    m = load()[1]
    ms, rng, tally = Masses(m), np.random.default_rng(seed), Counter()
    exotic = {k: ms.ent[k] for k in "QudLe"}
    tr = sum(f["n"] * f["q"] for f in m.F)

    def ranks(sel):
        on = {*sel, *(m.bar[s] for s in sel)}
        return sum(pivots(ms.matrix(E, *ms.blocks[k], on) != 0) for k, E in exotic.items())

    def broken(sel):
        return int(np.linalg.matrix_rank(np.array([*(m.S[s]["q"] for s in sel), tr]), 1e-6))
    for _ in range(trials):
        order, sel, now = rng.permutation(ms.fields).tolist(), [], 0
        for s in order:
            new = ranks([*sel, s])
            if new > now:
                sel, now = [*sel, s], new
            if now == 40:
                break
        if now < 40:
            continue
        for s in order:
            if broken([*sel, s]) > broken(sel):
                sel.append(s)
        for s in list(sel):
            rest = [x for x in sel if x != s]
            if ranks(rest) == 40 and broken(rest) == 10:
                sel = rest
        v = ms.vacuum(sel)
        got = [max([0, *v[k]["rank with each surviving doublet"]])
               for k in ("up", "down", "lepton")]
        tally["sets"] += 1
        tally["up"] += got[0] > 0
        tally["up, down and lepton"] += min(got) > 0
    return dict(tally)


def top_degree():
    """{term: {degree: (terms allowed by labels and singlets, those with a pole on every leg)}}
    for the supersymmetric orbit 5, two legs being fermions."""
    import e6_orbit5_yukawa_degree as yd
    legs = []
    for x in yd.MULT:
        p, h = [Fr(t) for t in x["p_A2"] + x["p_D4"]], [Fr(t) for t in x["H"]]
        for r, pole in ((h, -1), ([t + HALF for t in h], -HALF)):
            steps = {tuple(DEN * int(t) for t in s) for s, d in zip(STEPS, DUAL, strict=True)
                     if sum(u * v for u, v in zip((*p, *r), (*d, *s[6:]), strict=True)) == pole}
            legs.append((tuple(int(DEN * t) for t in (*p, *r)), steps))

    def ok(matter, vevs):
        term = [2 * matter[0] + 1, 2 * matter[1] + 1, *(2 * i for i in (*matter[2:], *vevs))]
        need = tuple(-sum(c) for c in zip(*(legs[i][0] for i in term), strict=True))
        for out in {tuple(sorted(c)) for c in itertools.combinations(term, len(term) - 3)}:
            tot = {(0,) * 9}
            for i in out:
                tot = {tuple(map(sum, zip(a, b, strict=True))) for a in tot for b in legs[i][1]}
            if need not in tot:
                return False
        return True
    return {name: {n: (len(t := yd.terms(name, n)[1]), sum(ok(e, c) for e, c in t))
                   for n in range(3, top + 1)}
            for name, top in (("down", 3), ("lepton", 4), ("udd", 3), ("up", 8))}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--search", type=int)
    ap.add_argument("--top", action="store_true")
    args = ap.parse_args()
    if args.search:
        print(search(args.search))
    elif args.top:
        print(top_degree())
    else:
        report()
