# ruff: noqa: E501, E741
r"""The half turn W -> -W in the stored strings of the right twist (1/6, 1/6, -1/3)  (task target-symmetry, part 3)

g = (-1 on the right E6 lattice) x (left automorphism G that exchanges L*/L), with G V = V mod L*, times an element of the torus.  G must leave colour, weak force and Y alone.
Class of the fields (chiral superfields, W has 1/2): U 1/2, T1 0, T2A 0, T2B 1/2, T3 0, plus the torus part; a pair of fields exchanged by G has classes y, y + 1/2 with
      2 y = 2 base + (p - p0).G(p - p0) / 2 (+ 2/3 if p - p0 is not in L) + (p + G p).chi,      p0 = a field of the same sector left alone by G.
Checks: the spectrum is symmetric under G; the mixed anomalies of g with every simple factor it leaves alone agree modulo 1 (option `anomaly`).
The scan asks, for every order 4 element, for the classes of Z4R up to hypercharge: matter 1/4, Higgs 0, every other pair massive from W (target_symmetry_count.cpp, complete list by depth first search).

NEEDS sixth_susy_engine.py and sixth_susy_parity.py of the branch opus-5.5-high/sixth-susy (head 94fc0017) in PYTHONPATH, and the compiled counter.
Run: python FILE select SOLUTIONS.json      (the list of solutions of sixth_susy_scan.py; writes data/target_symmetry_solutions.json)
     python FILE anomaly | python FILE scan ./count      (writes data/target_symmetry_scan.json)
"""
import itertools
import json
import subprocess
import sys
from collections import Counter
from functools import lru_cache
from pathlib import Path

import numpy as np
from asym_planes_scan import basis as lattice_basis
from nosusy_e6_engine import Left, combine, comp, klass, vec
from nosusy_e6_scan import orient
from nosusy_z3_class import algebra
from sixth_susy_engine import FLOW, RIGHT, TOL, gauge, norm2
from sixth_susy_parity import solve2

DATA = Path(__file__).parents[1] / "data"
L = Left("E6E6E6A2A2")
STAR = {w: k for w, k in L.star}
TARGET = {("Q", 1.0): (0, 3, 0, 0), ("3b", -4.0): (0, 3, 0, 0), ("3b", 2.0): (0, 3, 0, 0), ("1", 6.0): (0, 3, 0, 0), ("2", 3.0): (1, 3, -1, 0)}


@lru_cache(None)
def autos(t):
    """Nodes of the affine diagram and its automorphisms: (perm of nodes, sign on classes, linear part)."""
    _, s, m, w, _ = comp(t)
    n = np.vstack([-(m @ s), s])
    mk, C, out = np.r_[1, m], np.round(n @ n.T).astype(int), []
    for p in map(list, itertools.permutations(range(len(n)))):
        if (mk[p] != mk).any() or (C[np.ix_(p, p)] != C).any():
            continue
        R = np.linalg.lstsq(n, n[p], rcond=None)[0].T
        assert np.abs(n @ R.T - n[p]).max() < 1e-9
        g = next(x for x in w if klass(t, x) == 1)
        out.append((p, {1: 1, 2: -1}[klass(t, R @ g)], R))
    return n, out


def flips(V):
    """All G = automorphisms of the diagrams with G V = V mod L* and -1 on L*/L: (perm of components, signs, class of the shift, matrix)."""
    out = []
    lab = [comp(t)[4][i][0] for t, i in zip(L.types, V, strict=True)]
    for p in itertools.permutations(range(5)):
        if any(L.types[p[c]] != L.types[c] for c in range(5)):
            continue
        opt = [[(a[1], a[2]) for a in autos(L.types[c])[1] if all(lab[c][a[0][i]] == lab[p[c]][i] for i in range(len(lab[c])))] for c in range(5)]
        for o in itertools.product(*opt):
            s = [x[0] for x in o]
            if any(STAR.get(tuple(s[c] * w[p[c]] % 3 for c in range(5))) != -k % 3 for w, k in L.star):
                continue
            G = np.zeros((L.off[-1],) * 2)
            for c in range(5):
                G[L.off[c]:L.off[c + 1], L.off[p[c]]:L.off[p[c] + 1]] = o[c][1]
            d = vec(L, V) - G @ vec(L, V)
            w = tuple(int(klass(t, d[L.off[c]:L.off[c + 1]])) for c, t in enumerate(L.types))
            if w in STAR:
                out.append((p, s, w, G))
    return out


def nodes(V):
    return np.vstack([np.pad(autos(t)[0][[k == 0 for k in comp(t)[4][i][0]]], ((0, 0), (L.off[c], L.off[-1] - L.off[c + 1]))) for c, (t, i) in enumerate(zip(L.types, V, strict=True))])


def good_flips(V, ic, iw, Y):
    """Those that leave colour, the weak force and Y alone."""
    al, N = algebra(gauge(L, V)), nodes(V)
    cw = np.vstack([al[ic][1], al[iw][1]])
    P = np.linalg.pinv(cw) @ cw
    sn = N[np.abs(N @ P - N).max(1) < 1e-6]
    return [f for f in flips(V) if np.abs(sn @ f[3].T - sn).max() < 1e-6 and np.abs(f[3] @ Y - Y).max() < 1e-6]


def chirals(V):
    """Massless chiral fields: (sector, left momentum, H-momentum, class of L*/L, right phase)."""
    V2, out = norm2(L, V), []
    for a in range(4):
        rows = {}
        for c, k, r, b, e, ph in RIGHT[a]:
            if abs(e) < TOL and not b and r[0] > 0:
                rows.setdefault((c, round(36 * ph) % 36 / 36), []).append((k, r))
        for (c, ph), rr in rows.items():
            for w, j in L.star:
                if j != c:
                    continue
                p, pv = combine(L, V, w, a, 2.0)
                t = pv + ph - a * V2 / 2
                for x in p[np.abs(t - np.round(t)) < 1e-5]:
                    out += [(a, x, (r + FLOW)[1:], c, ph) for _, r in rr if a or (r + FLOW)[1:].sum() < 2.9]
    return out


class Half:
    """Fields of a string sorted by the half turn G: rows (index, partner or -1, class or twice the class at chi = 0, vector for chi)."""

    def __init__(s, V, ic, iw, Y, G):
        ch = chirals(V)
        P, a, ph = np.array([x[1] for x in ch]), np.array([x[0] for x in ch]), np.array([x[4] for x in ch])
        sig = (a == 2) & ((np.abs(ph - 2 / 3) < 0.01) | (ph < 0.01))
        fx = np.abs(P @ G.T - P).max(1) < 1e-6
        s.V, s.G, s.P, s.al = V, G, P, algebra(gauge(L, V))
        s.c, s.w = orient(P, s.al[ic][1], s.al[iw][1])[0], s.al[iw][1]
        base = np.where((a == 0) | sig, 0.5, 0.0)

        def key(i, p):
            return a[i], sig[i], tuple(np.round(ch[i][2], 3)), tuple(np.round(72 * p).astype(int))

        where = {}
        for i in range(len(P)):
            where.setdefault(key(i, P[i]), []).append(i)
        s.symmetric = Counter(key(i, P[i]) for i in range(len(P))) == Counter(key(i, G @ P[i]) for i in range(len(P)))
        s.rows, done = [], set()
        for i in range(len(P)):
            if i in done:
                continue
            if fx[i]:
                s.rows.append((i, -1, base[i], P[i]))
                continue
            j = next(j for j in where[key(i, G @ P[i])] if j not in done and j != i)
            done |= {i, j}
            x = P[i] - P[(a == a[i]) & fx][0]
            ll = x @ G @ x
            tot = ll + (0 if abs(ll - round(ll)) < 1e-4 else 4 / 3)
            assert abs(tot - round(tot)) < 1e-4, ll
            s.rows.append((i, j, (2 * base[i] + 0.5 * (round(tot) % 2)) % 1, P[i] + P[j]))
        A, b, y = np.round(P @ s.c.T).astype(int), np.round(P @ s.w[0]).astype(int), np.round(6 * P @ Y, 2) + 0.0
        s.par = np.array([r[1] >= 0 for r in s.rows])
        s.b4 = np.round([4 * r[2] for r in s.rows]).astype(int)
        s.S = {}
        for i, r in enumerate(s.rows):
            c, w, q = tuple(A[r[0]]), b[r[0]], float(y[r[0]])
            k = {((1, 0), 1): ("Q", q, 0), ((-1, 0), 1): ("Q", -q, 1), ((-1, 0), 0): ("3b", q, 0), ((1, 0), 0): ("3b", -q, 1)}.get((c, w))
            if c == (0, 0) and w == 1:
                k = ("2", abs(q), int(q > 0))
            elif c == (0, 0) and w == 0 and abs(q) > 0.01:
                k = ("1", abs(q), int(q < 0))
            if k:
                s.S.setdefault((k[0], k[1] + 0.0), ([], []))[k[2]].append(i)

    def torus(s):
        """Whole-number coordinates of the rows, and a basis mod 4 of the elements that commute with colour and weak force."""
        R = np.array([r[3] for r in s.rows])
        inv = np.linalg.pinv(lattice_basis(np.vstack([R, s.c, s.w])))
        s.X, cw = np.round(R @ inv).astype(int), np.round(np.vstack([s.c, s.w]) @ inv).astype(int)
        assert np.abs(R @ inv - s.X).max() < 1e-4
        out = []
        for k in solve2(cw % 2, cw.shape[1]):
            ker = solve2(np.c_[cw % 2, ((cw @ k) % 4 // 2) % 2], cw.shape[1] + 1)
            out.append((k + 2 * ker[ker[:, -1] == 1][0][:-1]) % 4)
        return np.array(out)


def inverse2(F):
    n = len(F)
    A = np.c_[F % 2, np.eye(n, dtype=int)]
    for c in range(n):
        i = next(i for i in range(c, n) if A[i, c])
        A[[c, i]] = A[[i, c]]
        for j in range(n):
            if j != c and A[j, c]:
                A[j] ^= A[c]
    return A[:, n:]


def count(h, exe, target=TARGET):
    """(parities left, elements that give the target, how far each kind is reached).  The basis is chosen so that each kind of field depends on the first bits only."""
    lift = h.torus()
    kinds = sorted(h.S.items(), key=lambda t: len(t[1][0]) + len(t[1][1]) + (t[0] not in target))
    Y, n, red, F, depth = (h.X @ lift.T) % 4, len(lift), [], [], []

    def new(v):
        v = v.copy()
        for p, w in red:
            if v[p]:
                v ^= w
        nz = np.flatnonzero(v)
        if len(nz):
            red.append((nz[0], v))
        return bool(len(nz))

    for _, (I, J) in kinds:
        F += [Y[r] % 2 for r in [*I, *J] if new(Y[r] % 2)]
        depth.append(len(F))
    F += [e for e in np.eye(n, dtype=int) if new(e)]
    Y = (Y @ inverse2(np.array(F))) % 4
    txt = [f"{n} {len(kinds)}"]
    for (k, (I, J)), B in zip(kinds, depth, strict=True):
        txt.append(" ".join(map(str, target.get(k, (0, 0, 0, 0)))) + f" {B} {len(I)} {len(J)}")
        txt += [f"{h.b4[r] % 4} {int(h.par[r])} " + " ".join(map(str, Y[r])) for r in [*I, *J]]
    r = list(map(int, subprocess.run([exe, "0"], input="\n".join(txt), capture_output=True, text=True, check=True).stderr.split()))
    return r[0], r[1], [f"{k[0]} {k[1]:g}: {x}" for (k, _), x in zip(kinds, r[2:], strict=True)]


def planted(h, rng):
    """Counts of the classes of one random element: a target that must be found.  None if some pairs have classes in eighths that do not balance."""
    lift = h.torus()
    val, tg = (h.X @ ((rng.integers(0, 4, len(lift)) @ lift) % 4) + h.b4) % 4, {}
    for k, IJ in h.S.items():
        d, odd = [0] * 4, 0
        for sg, U in zip((1, -1), IJ, strict=True):
            for i in U:
                odd += sg * int(h.par[i] and val[i] % 2)
                for c in ([] if h.par[i] and val[i] % 2 else [val[i] // 2, val[i] // 2 + 2] if h.par[i] else [val[i]]):
                    d[c if sg > 0 else (2 - c) % 4] += sg
        if odd:
            return None
        tg[k] = tuple(int(x) for x in d)
    return tg


def anomaly(h, rng, trials=40):
    """Mixed anomaly of g (in turns, W = 1/2) with the simple factors left alone, for random torus elements.  True if they agree mod 1."""
    g, N, facs = gauge(L, h.V), nodes(h.V), []
    for nm, s in h.al:
        P = np.linalg.pinv(s) @ s
        sn = N[np.abs(N @ P - N).max(1) < 1e-6]
        if np.abs(sn @ h.G.T - sn).max() < 1e-6:
            facs.append((nm, P, (np.abs(g @ P - g).max(1) < 1e-6).sum() / len(s)))
    lin, even = np.vstack([f[1] for f in facs]), (np.eye(len(h.G)) + h.G) / 2
    for _ in range(trials):
        x = even @ rng.normal(size=len(h.G))
        x -= np.linalg.pinv(lin) @ (lin @ x)
        v = []
        for _, P, cox in facs:
            rk = round(np.trace(P))
            v.append(cox * 0.5 + sum(h.P[i] @ P @ h.P[i] / rk * (b + p @ x - 0.25 + (0.25 if j >= 0 else 0)) for i, j, b, p in h.rows))
        if max(abs((y - v[0] + 0.5) % 1 - 0.5) for y in v) > 1e-5:
            return [f[0] for f in facs], False
    return [f[0] for f in facs], True


def main():
    sol, rng = DATA / "target_symmetry_solutions.json", np.random.default_rng(1)
    if sys.argv[1] == "select":
        keep, tot = [], Counter()
        for r in json.loads(Path(sys.argv[2]).read_text()):
            f = len(good_flips(tuple(r["V"]), r["c"], r["w"], np.array(r["Y"])))
            ok, tot["all"] = bool(r.get("D = 0") and r["forces"]["range"]), tot["all"] + 1
            tot["flip"] += f > 0
            tot["flip, D = 0, forces possible"] += f > 0 and ok
            if f and ok:
                keep.append({"V": r["V"], "c": r["c"], "w": r["w"], "Y": [round(y, 10) for y in r["Y"]], "k_Y": r["kY"], "algebra": r["algebra"], "charges": r["charges"], "ups at degree 3": r["cubic"]["up"][0]})
        sol.write_text(json.dumps(keep, separators=(",", ":")))
        print(dict(tot))
        return
    seen, out, ctl = set(), [], Counter()
    for r in json.loads(sol.read_text()):
        V = tuple(r["V"])
        if sys.argv[1] == "anomaly" and V in seen:
            continue
        seen.add(V)
        for p, s, _, G in good_flips(V, r["c"], r["w"], np.array(r["Y"])):
            h = Half(V, r["c"], r["w"], np.array(r["Y"]), G)
            assert h.symmetric
            if sys.argv[1] == "anomaly":
                names, ok = anomaly(h, rng)
                ctl[ok] += 1
                if not ok:
                    print(V, names)
                continue
            z, good, reach = count(h, sys.argv[2])
            out.append({"V": r["V"], "c": r["c"], "w": r["w"], "k_Y": round(r["k_Y"], 4), "half turn": [list(p), s], "parities left": z, "good": good, "reached": reach})
            if len(out) % 8 == 1:
                t = planted(h, rng)
                ctl["planted element found" if t and count(h, sys.argv[2], t)[1] else "MISSED" if t else "no balanced element drawn"] += 1
    print("half turns", sum(ctl.values()) if sys.argv[1] == "anomaly" else len(out), dict(ctl))
    if out:
        print("strings", len(seen), "elements with the classes of Z4R:", sum(x["good"] for x in out))
        (DATA / "target_symmetry_scan.json").write_text(json.dumps(out, separators=(",", ":")))


if __name__ == "__main__":
    main()
