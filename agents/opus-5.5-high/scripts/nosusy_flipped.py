# ruff: noqa: E501, E741, E701, E702
r"""Flipped SU(5) x U(1) in the eight SU(5) strings of the corrected list  (task nosusy-flipped, steps 1 and 2).

Orientation: every massless scalar (w; K) of these strings has r1 + r2 + r3 = +-1; the field with +1 is taken, its partner is the antiparticle.  So 10 + 10bar needs two ORIENTED fields.
halves   net 10 and 5bar in each half of h (exact parity: no massless odd scalar).  Masses of all up quarks need the same numbers in each half.
charges  every U(1)_X, trace zero, with net content 3 [10(1) + 5bar(-3) + 1(5)] and nothing else net under SU(5) x U(1)_X; X in the centre and, for the factors listed, in the Cartan of hidden groups.
         Exhaustive search by branching: a group of equal charges with the wrong net number must sit at a wanted charge or join another group.  Hypercharge Y = (X - Z) / 5, k_Y = (5/3 + 2 X.X) / 25.
Run: python FILE EVEN.json CENSUS.json [content | halves | charges | yukawa]      (json files of nosusy_sixth_even and nosusy_sixth_census)
"""
import json
import sys
from collections import Counter, defaultdict

import numpy as np
from nosusy_sixth_census import load
from origin22_half import factors

NAMES = {(5, 157, 9, 1): "A", (8, 162, 29, 1): "B", (75, 157, 23, 0): "C", (75, 180, 76, 1): "D", (162, 243, 66, 0): "E", (157, 281, 9, 1): "A mirror", (75, 157, 70, 1): "C mirror", (75, 274, 76, 1): "D mirror"}
TARGET = {"T": {1: 3}, "F": {-3: 3}, "1": {5: 3}}


class SU5:
    def __init__(s, r):
        s.r, s.i = r, tuple(r["i"]); s.fer, s.R, s.sca, s.J = load("six", r); s.fac = factors(s.R); s.name = NAMES[s.i]
        s.c = next(t for n, t in s.fac if n == "A4"); s.P = np.array([p for *_, p in s.fer]); s.half = np.array([b for _, b, _ in s.fer]); s.d = np.round(s.P @ s.c.T).astype(int)
        o = [(a, p, k) for a, _, p, k in s.sca if k[9:].sum() > 0]
        s.a, s.w, s.K = np.array([z[0] for z in o]), np.array([z[1] for z in o]), np.array([z[2] for z in o]); s.dw = np.round(s.w @ s.c.T).astype(int)

    def label(s, p):
        return " ".join("".join(map(str, np.round(t @ p).astype(int))) if np.abs(t @ p).max() > .5 else "-" for _, t in s.fac)

    def top(s, p):
        return min(np.round(t @ p).min() for _, t in s.fac) >= 0

    def basis(s, free=()):
        """Orthonormal basis of the Cartan directions orthogonal to SU(5) and to every hidden factor that is not in `free`."""
        A = np.vstack([s.J, *[t for k, (_, t) in enumerate(s.fac) if k not in free]])
        return np.linalg.svd(A)[2][np.linalg.matrix_rank(A, tol=1e-6):]

    def species(s, B):
        q, out = s.P @ B.T, {}
        for name, h, hb in (("T", [0, 1, 0, 0], [0, 0, 1, 0]), ("F", [0, 0, 0, 1], [1, 0, 0, 0])):
            n = Counter()
            for g, k in ((1, h), (-1, hb)):
                for x in q[(s.d == k).all(1)]: n[tuple(np.round(g * x, 5) + 0.)] += g
            out[name] = n
        out["1"] = Counter(tuple(np.round(x, 5) + 0.) for x in q[(s.d == 0).all(1)])
        return {k: [(np.array(x), n) for x, n in v.items() if n and any(x)] for k, v in out.items()}

    def scalar(s, d):
        return next(p for p, x in zip(s.w, s.dw, strict=True) if (x == d).all())


def add(z, q, v):
    """Impose X.q = v on the affine space x0 + y N."""
    if z is None: return None
    x0, N = z; a = N @ q if len(N) else np.zeros(0); r = v - x0 @ q
    if not len(N) or np.linalg.norm(a) < 1e-4: return z if abs(r) < 1e-4 else None
    return x0 + N.T @ (a * r / (a @ a)), np.linalg.svd(a[None])[2][1:] @ N


def grouped(kind, sp, x0, N):
    g = {}
    for q, n in sp:
        k = (round(x0 @ q, 3) + 0., *(np.round(N @ q, 3) + 0. if len(N) else ()))
        if kind == "1":                                                    # a singlet of charge -q is an antiparticle of charge q
            s = next((np.sign(t) for t in k if abs(t) > 2e-3), 0)
            if s == 0: continue
            if s < 0: k, n, q = tuple(-t + 0. for t in k), -n, -q
        if k in g: g[k][0] += n
        else: g[k] = [n, q]
    return g


def search(kinds, sp, z, cap=60000):
    """(solutions {x0: (x0, N)}, nodes, complete)."""
    out, cnt = {}, [0]

    def rec(z):
        cnt[0] += 1
        if cnt[0] > cap: return
        for kd in kinds:
            g, T, bad, have = grouped(kd, sp[kd], *z), TARGET[kd], None, {}
            for k, (n, q) in g.items():
                if any(abs(t) > 2e-3 for t in k[1:]): bad = bad or ((k, n, q) if n else None); continue
                whole = abs(k[0] - round(k[0])) < 5e-3
                if whole: have[round(k[0])] = n
                if n != (T.get(round(k[0]), 0) if whole else 0): bad = bad or (k, n, q)
            if bad is None:
                if all(have.get(c, 0) == t for c, t in T.items()): continue
                return
            k, n, q = bad; o = [(q, c) for c in T] + ([(q, -c) for c in T] + [(q, 0)] if kd == "1" else [])
            for k2, (n2, q2) in g.items():
                if k2 != k and n2: o += [(q - q2, 0)] + ([(q + q2, 0)] if kd == "1" else [])
            for a, v in o:
                y = add(z, a, v)
                if y is not None and len(y[1]) < len(z[1]): rec(y)
            return
        out.setdefault((*np.round(z[0], 3), len(z[1])), z)
    if z is not None: rec(z)
    return out, cnt[0], cnt[0] <= cap


def charges(s, free=(), kinds=("T", "F", "1"), pair=False, cap=60000):
    """List of X (24 entries) with the wanted families.  pair: also X = +-1, -+1 on an oriented scalar 10 and 10bar."""
    B = s.basis(free); sp = s.species(B); g = int(np.sign(sum(n for _, n in sp["T"])))
    if g < 0: sp = {k: [(q, -n) if k != "1" else (-q, n) for q, n in v] for k, v in sp.items()}      # mirror: work with the antiparticles
    z0 = add((np.zeros(len(B)), np.eye(len(B))), s.P.sum(0) @ B.T, 0); res, nodes, done = {}, 0, True
    for v in ((1, -1) if pair else (0,)):
        z = z0
        if pair: z = add(add(z0, B @ s.scalar([0, 1, 0, 0]), v), B @ s.scalar([0, 0, 1, 0]), -v)
        o, n, c = search(kinds, sp, z, cap); nodes += n; done &= c
        for k, (x, N) in o.items(): res[(v, *k)] = (x @ B, N @ B)
    return list(res.values()), nodes, done


def k_y(X): return float((5 / 3 + 2 * X @ X) / 25)


def halves(s):
    n = Counter()
    for h, g, t in (((0, 1, 0, 0), 1, "10"), ((0, 0, 1, 0), -1, "10"), ((0, 0, 0, 1), 1, "5bar"), ((1, 0, 0, 0), -1, "5bar")):
        for b in s.half[(s.d == h).all(1)]: n[f"{t} half {b}"] += g
    return dict(sorted(n.items()))


def content(s, X=None):
    q = (lambda p: None) if X is None else (lambda p: round(float(X @ p), 2) + 0.)
    F = Counter((a, b, s.label(p), q(p)) for a, b, p in s.fer if s.top(p)); S = Counter((int(a), tuple(np.round(K[9:], 2).tolist()), s.label(p), q(p)) for a, p, K in zip(s.a, s.w, s.K, strict=True) if s.top(p))
    return F, S


def yukawa(s, X):
    """{(fermion, fermion, scalar): (allowed by the left momentum, by the whole momentum)} among fields charged under SU(5)."""
    from nosusy_sixth_content import fermion_states
    from turn_theorem_sixh import Six
    f = fermion_states(Six([np.array(x) for x in s.r["v"]], [np.array(x) for x in s.r["u"]])); P, K = np.array([z[2] for z in f]), np.array([z[3] for z in f])

    def lab(a, b, p):
        while True:
            bad = next((t for _, c in s.fac for t in c if t @ p < -.5), None)
            if bad is None: return a, b, s.label(p), round(float(X @ p))
            p = p - round(bad @ p) * bad
    lf, at, out = [lab(z[0], z[1], z[2]) for z in f], defaultdict(list), defaultdict(lambda: [0, 0])
    for k, p in enumerate(P): at[tuple(np.round(p, 3) + 0.)].append(k)
    for a, b, w, k3 in s.sca:
        l = lab(a, b, w); k3 = np.delete(k3, 8)
        for k in range(len(f)):
            for j in at.get(tuple(np.round(-P[k] - w, 3) + 0.), []):
                if k <= j and (s.d5(P[k]) or s.d5(w)):
                    o = out[(*sorted((lf[k], lf[j])), l)]; o[0] += 1; o[1] += np.abs(K[k] + K[j] + k3).max() < 1e-5
    return dict(out)


SU5.d5 = lambda s, p: np.abs(s.c @ p).max() > .5


def strings(even, census, mirrors=False):
    ok = [tuple(x["i"]) for x in json.load(open(census))["rows"] if x.get("su5")]; rows = {tuple(x["i"]): x for x in json.load(open(even))["rows"]}
    return [SU5(rows[i]) for i in ok if mirrors or "mirror" not in NAMES[i]]


# hidden factors allowed to enter X: those that act on fermions or scalars 5 and 10 (the others change nothing in T and F)
FREE = {"A": [(), (0,), (0, 2), (0, 3)], "B": [(), (2, 3)], "C": [(), (2,)], "D": [(), (1, 2), (1, 2, 3, 4)], "E": [()]}

if __name__ == "__main__":
    S, what = strings(*sys.argv[1:3], mirrors=True), sys.argv[3] if len(sys.argv) > 3 else "halves"
    keep = {}
    for s in S:
        print(s.name, s.i, s.r["group"], [n for n, _ in s.fac], halves(s), "| oriented scalars 10:", int((s.dw == [0, 1, 0, 0]).all(1).sum()), "10bar:", int((s.dw == [0, 0, 1, 0]).all(1).sum()))
        if "mirror" in s.name: continue
        if what == "content":
            for t in content(s): print(*sorted(t.items(), key=str), sep="\n   ")
        if what in ("charges", "yukawa"):
            best = None
            for free in FREE[s.name]:
                for pair in (False, True):
                    if pair and s.name == "E" or not pair and free and s.name in "AB": continue       # E has no 10; in A the extra solutions change neither the scalars 10 nor the halves
                    for kinds in (("T", "F"), ("T", "F", "1")):
                        X, n, done = charges(s, free, kinds, pair, 300000 if pair else 60000)
                        print("  X in the centre +", [s.fac[k][0] for k in free], "pair 10(1) + 10bar(-1)" if pair else "", "".join(kinds), "| solutions", len(X), "nodes", n, "complete", done, "| k_Y", sorted({round(k_y(x), 2) for x, _ in X})[:5], flush=True)
                        if not X: break
                        if len(kinds) == 3:
                            best = min([x for x, _ in X] + ([] if best is None else [best]), key=lambda x: x @ x); keep[s.name] = best.tolist()
            if what == "yukawa" and best is not None:
                for k, v in sorted(yukawa(s, best).items(), key=str): print("    ", k, "left", v[0], "whole", v[1])
    if keep: json.dump(keep, open("flipped_x.json", "w"))
