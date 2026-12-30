# ruff: noqa: E501, E741
r"""CORE-61: the 70 strings one step below zero with three families, k_Y = 5/3 and one heavy up of core_direct.json: which one is best  (report core-filter70.md, R11900 to R11919)

build DIR        : hypercharges of the 70 stored shifts again (needs the compiled sixth_lattices_scan.cpp as DIR/scan) -> DIR/readings.json
symmetries DIR   : every exact discrete symmetry of order 2 or 3 (asked also with a charge of W) that is equal for the three families and allows the masses -> DIR/sym{n}_{N}.npy, DIR/symmetries.json
screen DIR       : filters 1, 2 by charges, 3 -> DIR/screen.json
again DIR I N    : symmetries and screen together for one part of N (added when `lists` and `lost` were corrected, core-m1mark: a real doublet has no mass with itself)
full DIR         : D = 0 of the whole group, then with the cubic F = 0 -> DIR/full.json
detail DIR n NAME: orders of everything for one string and one protection, NAME like baryon_parity_alone; n = number of the reading, 81 = M56
small DIR n NAME DEG TRIES LIMIT MOST LIGHT: sets with no F equation of one term up to DEG fields (selection rules) -> DIR/small_*.json
rest, branches, meet DIR n NAME ...: masses and forces with the convention of core_m56.py: every field D = 0 leaves on; points with D = cubic F = 0; stored points
ties DIR n NAME  : hidden forces left and spins of the fields with loose fractions;   deep: true orders of the up masses;   bare DIR 37: the string without extra d pairs, without protection
Data folder: CORE_DATA, default ../data
"""
import json
import os
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import core_direct as C
import numpy as np

DATA = Path(os.environ.get("CORE_DATA", Path(__file__).resolve().parent.parent / "data"))
HERE = Path(__file__).resolve().parent.parent / "data"
NUM = ("Qb", "xu", "xd", "xe", "L", "Hu", "N", "up", "up1", "down", "down1", "lep", "lep1", "frac", "loose")


def build(D):
    """the 70 shifts, one entry for every place of the forces and hypercharge with different numbers"""
    from nosusy_z3_class import algebra
    out, n = [], 0
    for t, e in json.load(open(HERE / "core_direct.json")).items():
        V = list({tuple(map(tuple, r["V"])): r["small"] for r in (e.get("one") or {}).get("readings", []) if r["up1"] == 1}.items())
        if not V:
            continue
        L = C.Lattice(t)
        lab = {x: {tuple(l): k for k, (l, _) in enumerate(y)} for x, y in L.lab.items()}
        W = C.dump(L, [tuple(lab[u][z] for u, z in zip(L.T, v, strict=True)) for v, _ in V], D / "t.tab")
        s = subprocess.run([D / "scan", D / "t.tab", "1.6667", "0", "free", str(len(L.T)), "x"], input="".join(" ".join(map(str, w)) + "\n" for w in W), capture_output=True, text=True, check=True).stdout
        basis, rows = [C.frame(x)[1] for x in L.T], defaultdict(list)
        for l in s.splitlines():
            f = [x.split() for x in l.split("|")]
            rows[tuple(map(int, f[0]))].append(f)
        n += len(V)
        for (v, small), w in zip(V, W, strict=True):
            i = [lab[u][z] for u, z in zip(L.T, v, strict=True)]
            x, _ = C.chirals(L, i)
            al, seen = algebra(C.gauge(L, x)), set()
            for f in sorted(rows[tuple(w)], key=lambda f: int(f[4][1])):
                pos = []
                for q in (f[1], f[2]):
                    j, u = int(q[0]), int(q[1])
                    k0 = sum(b.shape[1] for b in basis[:j])
                    rt = C.frame(L.T[j])[0]
                    y = rt @ x[k0:k0 + rt.shape[1]]
                    z = algebra(rt[np.abs(y - np.round(y)) < 1e-6])[u][1]
                    z = np.pad(z, ((0, 0), (k0, len(x) - k0 - z.shape[1])))
                    pos.append(next(i for i, (_, s) in enumerate(al) if len(s) == len(z) and np.abs(z @ np.linalg.pinv(s) @ s - z).max() < 1e-6))
                r = {"tag": t, "small": small, "V": v, "groups": "+".join(sorted(a for a, _ in al)), "place": pos, "kY": float(f[4][0]), "free": int(f[4][1]) // 10} | dict(zip(NUM, map(int, f[5] + f[6] + f[7]), strict=True)) | {"y": [float(q) for q in f[9]]}
                k = tuple(r[a] for a in NUM)
                if r["up1"] == 1 and k not in seen:
                    seen.add(k)
                    out.append(r)
    json.dump([*out, {"tag": "M56", "small": [], "xd": 3, "Hu": 5, "L": 8, "loose": -1, "kY": 5 / 3}], open(D / "readings.json", "w"))
    print(n, "shifts,", len(out), "readings; extra pairs Q, u, d, e:", dict(Counter(str([r[k] for k in ("Qb", "xu", "xd", "xe")]) for r in out)))
    print("loose fractions:", Counter(r["loose"] > 0 for r in out))


LAT = {}


def m56():
    """daughter 51 of M43 (m43_shift.json), for comparison"""
    from one_heavy_children_screen import build
    from sixth_lattices_tests import model
    D = json.loads((DATA / "m43_shift.json").read_text())
    p, r = D["parent"], next(r for r in D["daughters"] if r["content"] == 51)
    M = model("d4", p | {"y": np.array(p["y"]), "V": tuple(p["V"])})
    return build(M.L, tuple(p["V"]), np.array(r["l"]), r["k"], M.c, M.w, np.array(r["Y"]))


def get(r):
    """the model of one reading"""
    if r["tag"] == "M56":
        return m56()
    L = LAT.setdefault(r["tag"], C.Lattice(r["tag"]))
    return C.rebuild(L, {}, r, r)


class Rule:
    """The exact selection rule as a finitely generated abelian group: charges of the fields (P, k, h), relations of the picture changes, charge of W.  A symmetry of order N is a homomorphism to Z_N."""

    def __init__(self, M):
        from asym_planes_scan import basis
        from sixth_shifts_right import PLANE, R
        n, m = M.P.shape[1], M.k.shape[1]
        rel = [np.r_[np.zeros(n), -r, np.eye(3)[a]] for a, p in enumerate(PLANE) for r in R[p]]
        goal = np.r_[np.zeros(n + m), 1, 1, 1]
        F = np.c_[M.P, M.k, M.h]
        sm = np.c_[np.vstack([M.c, M.w]), np.zeros((3, m + 3))]
        B = basis(np.vstack([F, rel, goal, sm]))
        inv = np.linalg.pinv(B)

        def co(x):
            y = np.round(x @ inv).astype(int)
            assert np.abs(y @ B - x).max() < 1e-4
            return y
        self.F, self.rel, self.W, self.sm = co(F), co(np.array(rel)), co(goal[None])[0], co(sm)

    def hom(self, N, rows):
        """generators z and their orders of the group {z in Z_N^m : relations, colour, weak and `rows` give 0}"""
        from cypari2 import Pari
        pari = Pari()
        A = np.vstack([self.rel, self.sm, *rows]).astype(int)
        A = A[np.abs(A).sum(1) > 0]
        U, V, S = pari.matrix(*A.shape, [int(x) for x in A.ravel()]).matsnf(1)
        m = A.shape[1]
        V = np.array([[int(V[i, j]) for j in range(m)] for i in range(m)], dtype=object)
        S = np.array([[int(S[i, j]) for j in range(m)] for i in range(A.shape[0])], dtype=object)
        out = []
        for j in range(m):
            d = next((abs(S[i, j]) for i in range(A.shape[0]) if S[i, j]), 0)
            g = int(np.gcd(int(d % N), N))
            if g > 1:
                out.append(((V[:, j] * (N // g)) % N, g))
        Z = np.array([z for z, _ in out], dtype=int).reshape(-1, m)
        assert not (A @ Z.T % N).any()
        return Z, [g for _, g in out]


def universal(M, R):
    """rows that make Q neutral (always possible: add a multiple of 6Y) and u, e equal in the three families"""
    a, F = M.at, R.F
    assert all(len(a[k]) == 3 for k in ("Q+", "u", "e"))
    return [F[a["Q+"]], F[a["u"][1:]] - F[a["u"][0]], F[a["e"][1:]] - F[a["e"][0]]]


def echelon(X, p):
    """rows of X over F_p in reduced echelon form"""
    X, k = X.copy() % p, 0
    for c in range(X.shape[1]):
        i = next((i for i in range(k, len(X)) if X[i, c]), None)
        if i is None:
            continue
        X[[k, i]] = X[[i, k]]
        X[k] = X[k] * pow(int(X[k, c]), -1, p) % p
        o = X[:, c].copy()
        o[k] = 0
        X = (X - o[:, None] * X[k]) % p
        k += 1
        if k == len(X):
            break
    return X[:k]


def lists(M):
    """(name, fields, partners) of every kind; one component of colour and weak force; (1,2) with 6Y = 0 against itself: there partner number i is the other component of field number i, and a doublet has no mass with itself"""
    from guarded_build_window import mirror, partner
    from sixth_susy_parity import species
    P, out = M.P, []
    for nm, y, I, J in species(M):
        if (nm, y) in (("(3,2)", 1.), ("(3,1)", 4.), ("(1,1)", 6.)):
            continue
        out.append((nm, float(y), I, mirror(M, nm, y, J)))
    D = np.flatnonzero((np.abs(P @ M.c.T) < .1).all(1) & (np.abs(6 * P @ M.Y) < .02) & (np.abs(P @ M.w[0]) > .5))
    if len(D):
        t = np.round(P[D] @ M.w[0])
        J = {partner(M, j): int(j) for j in D[t == -1]}
        assert sorted(J) == sorted(D[t == 1].tolist())
        out.append((*REAL, D[t == 1], np.array([J[int(i)] for i in D[t == 1]])))
    return out


REAL = "(1,2)", 0.


def paired(A, p=2**31 - 1):
    """most fields that a mass table A (True: allowed) antisymmetric under exchange can make heavy: rank of a random antisymmetric matrix modulo a prime"""
    n, r = len(A), np.random.default_rng(0)
    A = np.asarray(A, bool) & ~np.eye(n, dtype=bool)
    assert (A == A.T).all()
    X = np.triu(r.integers(1, p, (n, n)), 1) * np.triu(A, 1)
    X = (X - X.T).astype(object) % p
    k = 0
    for c in range(n):
        i = next((i for i in range(k, n) if X[i, c]), None)
        if i is None:
            continue
        X[[k, i]] = X[[i, k]]
        X[k] = X[k] * pow(int(X[k, c]), -1, p) % p
        for j in range(k + 1, n):
            X[j] = (X[j] - X[j, c] * X[k]) % p
        k += 1
    return k


def search(M, N, R=None, cap=1 << 21):
    """N prime.  [(charges of all fields, {q u d l e hu hd})] of the symmetries of order N under which every extra particle can have a mass: the numbers of fields and partners balance charge by charge, kind by kind"""
    R = R or Rule(M)
    Z, g = R.hom(N, universal(M, R))
    assert set(g) == {N} and not (Z @ R.W % N).any()                     # the superpotential is neutral: no R symmetry equal for the three families
    a, K = M.at, sorted(lists(M), key=lambda t: (t[:2] not in (("(3,1)", -2.), ("(1,2)", 3.)), t[1] == 3, len(t[2])))
    order = np.concatenate([np.r_[I, J] for _, _, I, J in K] + [a["N"]])
    order = np.r_[a["u"][0], a["e"][0], order]
    order = np.r_[order, np.setdiff1d(np.arange(len(M.P)), order)]
    E = echelon(Z @ R.F.T[:, order], N)
    X = np.empty_like(E)
    X[:, order] = E
    piv = np.array([np.flatnonzero(r)[0] for r in E])
    cnt = lambda A: np.stack([(A == q).sum(1) for q in range(N)], 1)      # noqa: E731
    ch, used, end, info = np.zeros((1, len(M.P)), np.int8), 0, 2, {}

    def widen(ch, used, end):
        while used < len(piv) and piv[used] < end:
            ch = (ch[:, None] + np.arange(N)[None, :, None] * X[used].astype(np.int8)).reshape(-1, ch.shape[1]) % N
            used += 1
        return ch, used
    ch, used = widen(ch, used, end)
    for nm, y, I, J in K:
        end += len(I) + len(J)
        ch, used = widen(ch, used, end)
        assert len(ch) <= cap, len(ch)
        d = cnt(ch[:, I]) - cnt(-ch[:, J] % N)
        if (nm, y) == ("(3,1)", -2.):                                     # ~d minus d
            ch = ch[((d == 0).sum(1) == N - 1) & (d.min(1) == -3)]
        elif (nm, y) == ("(1,2)", 3.):
            u, e = ch[:, a["u"][0]].astype(int), ch[:, a["e"][0]].astype(int)
            Id, Jd = a["~d"], a["d"]
            d0 = -(cnt(ch[:, Id]) - cnt(-ch[:, Jd] % N)).argmin(1) % N
            hu, hd = -u % N, -d0 % N
            l = (-e - hd) % N
            want, n = np.zeros((len(ch), N), int), np.arange(len(ch))
            np.add.at(want, (n, -l % N), -3)
            np.add.at(want, (n, hu), 1)
            np.add.at(want, (n, -hd % N), -1)
            ch = ch[(want == d).all(1) & (ch[:, a["Hu-"]] == hu[:, None]).any(1) & (ch[:, a["L+"]] == hd[:, None]).any(1)]
        else:
            ok = (d == 0).all(1)
            if (nm, y) == REAL:                                            # antisymmetric table: an even number in every hour that is its own opposite
                ok &= (cnt(ch[:, I])[:, [q for q in range(N) if 2 * q % N == 0]] % 2 == 0).all(1)
            ch = ch[ok]
        if not len(ch):
            return []
    ch, used = widen(ch, used, len(M.P) + 1)
    assert len(ch) <= cap
    out = []
    for c in np.unique(ch, axis=0):
        c = c.astype(int)
        u, e = int(c[a["u"][0]]), int(c[a["e"][0]])
        h = Counter(c[a["d"]].tolist())
        h.subtract(Counter((-c[a["~d"]] % N).tolist()))
        d0 = next(k for k, v in h.items() if v == 3)
        info = {"q": 0, "u": u, "d": d0, "e": e, "hu": -u % N, "hd": -d0 % N}
        out.append((c, info | {"l": (-e - info["hd"]) % N}))
    return out


def judge(M, ch, s, N):
    """what the symmetry forbids: baryon number"""
    q, u, d, l, e, hu, hd = (s[k] for k in ("q", "u", "d", "l", "e", "hu", "hd"))
    z = lambda x: x % N == 0                                       # noqa: E731
    D, Db = ch[M.at["d"]], ch[M.at["~d"]]
    extra = Counter(D.tolist())
    extra[d] -= 3
    t = lambda x, n: x if n else ""                                      # noqa: E731
    c = {"QQ~D": any(z(2 * q + x) for x in Db), "ue~D": any(z(u + e + x) for x in Db), "QLD": any(z(q + l + x) and extra[int(x)] > 0 for x in D), "udD": any(z(u + d + x) and extra[int(x)] > 0 for x in D)}
    top = {int(h) for _, _, h in M.cubic(M.at["Q+"], M.at["u"], M.at["Hu-"])}
    top = {int(M.at["Hu-"][h]) for h in top}
    return {"QLd": z(q + l + d), "udd": z(u + 2 * d), "LLe": z(2 * l + e), "QQQL": z(3 * q + l), "uude": z(2 * u + d + e), "pairs": "+".join(t(k, v) for k, v in c.items() if v), "pairs safe": not ((c["QQ~D"] or c["udD"]) and (c["ue~D"] or c["QLD"])),
            "mu": z(hu + hd), "Majorana": z(2 * l + 2 * hu), "first-order up": any(ch[h] == hu for h in top), "neutral on": int((ch[M.at["N"]] % N == 0).sum())}


KEYS = ("u", "d", "l", "e", "hu", "hd")


def name(s, N):
    """usual names; charges u, d, L, e, H_u, H_d with Q = 0 (a multiple of 6Y added), up to the sign"""
    t = tuple(s[k] for k in KEYS)
    if N == 2:
        return {(0, 0, 0, 0, 0, 0): "1", (1, 1, 0, 1, 1, 1): "matter parity", (0, 0, 1, 1, 0, 0): "lepton parity", (1, 1, 1, 0, 1, 1): "baryon parity"}.get(t, "".join(map(str, t)))
    t = min(t, tuple(-x % N for x in t))
    return {(0, 0, 0, 0, 0, 0): "1", (1, 2, 1, 1, 2, 1): "baryon triality", (0, 0, 1, 2, 0, 0): "lepton triality", (1, 2, 2, 0, 2, 1): "baryon and lepton triality"}.get(t, "".join(map(str, t)))


def symmetries(D, only=None):
    out, t0 = [], time.time()
    for n, r in enumerate(json.load(open(D / "readings.json"))):
        if only is not None and n != int(only):
            continue
        M = get(r)
        R = Rule(M)
        w = {N: sorted({int(x) for x in R.hom(N, [])[0] @ R.W % N}) for N in (2, 3, 4)}
        o = {"n": n, "charge of W, families free": w}
        print(n, r["tag"], r["small"], "extra d", r["xd"], "L, H_u", r["L"], r["Hu"], "loose", r["loose"], "charge of W", w, flush=True)
        for N in (2, 3):
            J = [(c, s, judge(M, c, s, N)) for c, s in search(M, N, R)]
            np.save(D / f"sym{n}_{N}.npy", np.array([c for c, _, _ in J], np.int8))
            kind = Counter(json.dumps({"name": name(s, N)} | {x: v for x, v in j.items() if x != "neutral on"}) for _, s, j in J)
            o[N] = [json.loads(q) | {"number": v} for q, v in kind.items()]
            names = sorted({name(s, N) for _, s, _ in J})
            np.save(D / f"sym{n}_{N}_names.npy", np.array([name(s, N) for _, s, _ in J]))
            o[f"names {N}"] = names
            k = Counter((name(s, N), *(x for x in ("QLd", "udd", "QQQL", "uude") if j[x]), "| pairs", j["pairs"], "safe" * j["pairs safe"], "mu" * j["mu"], "Majorana" * j["Majorana"], "top" * j["first-order up"]) for _, s, j in J)
            print("  order", N, "allowed", len(J), round(time.time() - t0), "s", flush=True)
            for q, v in sorted(k.items(), key=lambda t: -t[1]):
                print("     ", v, *q, flush=True)
        out.append(o)
    f = D / "symmetries.json"
    if only is not None:                                                # one more, into the stored list
        out = [o for o in json.load(open(f)) if o["n"] != int(only)] + out
    json.dump(out, open(f, "w"))


class Sym:
    """several symmetries at once: rows of charges and their orders"""

    def __init__(self, M, rows, orders):
        self.M, self.c, self.N = M, np.array(rows).reshape(len(orders), -1), np.array(orders)
        self.off = (self.c != 0).any(0)                                  # fields that must stay off

    def zero(self, *F):
        """is the product of the fields (index arrays, broadcast) neutral?"""
        return (sum(self.c[:, f] for f in F) % self.N.reshape(-1, *[1] * np.ndim(sum(np.asarray(f) for f in F))) == 0).all(0)

    def verdict(self):
        a = self.M.at
        q, u, e = int(a["Q+"][0]), int(a["u"][0]), int(a["e"][0])
        P = [tuple(x) for x in self.c.T]
        d, l = (Counter(P[i] for i in a[k]) for k in ("d", "L-"))
        d.subtract(Counter(tuple(-self.c[:, i] % self.N) for i in a["~d"]))
        l.subtract(Counter(tuple(-self.c[:, i] % self.N) for i in a["Hu-"]))
        d0 = [k for k, v in d.items() if v == 3]
        if len(d0) != 1 or any(v for k, v in d.items() if k != d0[0]):
            return None
        D = next(int(i) for i in a["d"] if P[i] == d0[0])
        hd = tuple(-self.c[:, q] - self.c[:, D]) if len(self.c) else ()
        hd = tuple(np.array(hd) % self.N)
        L = tuple((-self.c[:, e] - np.array(hd)) % self.N)
        hu = tuple((-self.c[:, q] - self.c[:, u]) % self.N)
        w = Counter({L: 3})
        w[hd] += 1
        w.subtract(Counter({tuple(-np.array(hu) % self.N): 1}))
        if any(l[k] != w[k] for k in {*l, *w}) or L not in [P[i] for i in a["L-"]] or hd not in [P[i] for i in a["L-"]] or hu not in [P[i] for i in a["Hu-"]]:
            return None
        z = lambda *F: bool((sum(np.array(f) for f in F) % self.N == 0).all())                    # noqa: E731
        Q, U, E = (self.c[:, i] for i in (q, u, e))
        X, Y = [P[i] for i in a["d"]], [P[i] for i in a["~d"]]
        extra = Counter(X)
        extra[d0[0]] -= 3
        X = [x for x, v in extra.items() if v > 0]
        c = {"QQ~D": any(z(Q, Q, x) for x in Y), "ue~D": any(z(U, E, x) for x in Y), "QLD": any(z(Q, L, x) for x in X), "udD": any(z(U, d0[0], x) for x in X)}
        self.kind = {"L": [int(i) for i in a["L-"] if P[i] == L], "Hd": [int(i) for i in a["L+"] if P[i] == hd], "Hu": [int(i) for i in a["Hu-"] if P[i] == hu], "d": [int(i) for i in a["d"] if P[i] == d0[0]]}
        return {"QLd": z(Q, L, d0[0]), "udd": z(U, d0[0], d0[0]), "QQQL": z(Q, Q, Q, L), "uude": z(U, U, d0[0], E), "pairs": "+".join(k for k, v in c.items() if v),
                "pairs safe": not ((c["QQ~D"] or c["udD"]) and (c["ue~D"] or c["QLD"])), "mu": z(hu, hd), "Majorana": z(L, L, hu, hu)}


ROUTES = {"parity and lepton parity": (("matter parity", 2), ("lepton parity", 2)), "parity and baryon triality": (("matter parity", 2), ("baryon triality", 3)), "lepton parity and baryon triality": (("lepton parity", 2), ("baryon triality", 3)),
          "parity and lepton triality": (("matter parity", 2), ("lepton triality", 3)), "baryon parity and lepton triality": (("baryon parity", 2), ("lepton triality", 3)), "baryon and lepton triality": (("baryon and lepton triality", 3),),
          "matter parity alone": (("matter parity", 2),), "baryon parity alone": (("baryon parity", 2),), "baryon triality alone": (("baryon triality", 3),), "lepton parity alone": (("lepton parity", 2),)}


def lost(v, s):
    """extra pairs that no product of the fields on can make heavy, to all orders: {kind: (pairs, lost)}.  s (Sym): a pair must also be neutral under the symmetries, which v.table, by charges alone, does not see"""
    out, P = {}, v.M.P
    for nm, y, I, J in lists(v.M):
        n = min(len(I), len(J))
        h = (nm, y) == ("(1,2)", 3.)
        if not n - h:
            continue
        if not hasattr(v, "tables"):
            v.tables = {}
        if (nm, y) not in v.tables:
            v.tables[nm, y] = v.table(I, J)
        A = v.tables[nm, y] & s.zero(np.asarray(I)[:, None], np.asarray(J)[None])
        m = paired(A) if (nm, y) == REAL else v.match(A)
        k = max(n - m - h, 0)
        f = .5 if (nm, y) == REAL else 1
        out[f"{nm} {y:g}"] = ((n - h) * f, k * f)
    assert len(P)
    return out


def open_(M, off):
    """filter 2 by charges with the neutral fields outside `off`: (Even prepared, None) or (None, reason)"""
    from low_ky_pass import left
    from sixth_susy_parity import Even
    N = M.at["N"][~off[M.at["N"]]]
    if not hasattr(M, "rank"):
        M.rank = int(np.linalg.matrix_rank(np.vstack([M.P, M.g]), tol=1e-6))

    class All:                                                           # every even neutral field on, D = 0 not asked: a force left here is left always
        p, i = M.P[N], slice(None)
    All.M = M
    if not len(N) or left(All)[1]:
        return None, "extra force"
    v = Even(M, off, [])
    if not v.solvable():
        return None, "no D = 0"
    v.prepare()
    return (None, "extra force with D = 0") if left(v)[1] else (v, "passes")


class Case:
    """one string: its symmetries by name, with filter 2 done one by one (a joint symmetry passes only if each of its parts does)"""

    def __init__(self, M, n, D, most=6000):
        self.M, self.D, self.n, self.memo, self.most, self.good = M, D, n, {}, most, {}
        self.c = {N: (np.load(D / f"sym{n}_{N}.npy"), np.load(D / f"sym{n}_{N}_names.npy")) for N in (2, 3)}

    def test(self, off):
        k = off[self.M.at["N"]].tobytes()
        if k not in self.memo:
            self.memo[k] = open_(self.M, off)
        return self.memo[k]

    def single(self, nm, N):
        """(symmetries that pass, counts)"""
        if (nm, N) not in self.good:
            c, k = self.c[N][0][self.c[N][1] == nm] if len(self.c[N][0]) else np.zeros((0, len(self.M.P)), np.int8), Counter()
            k["all"] = len(c)
            if len(c) > self.most:
                c = c[np.argsort((c[:, self.M.at["N"]] != 0).sum(1), kind="stable")[:self.most]]     # those that keep most neutral fields first
                k["looked at"] = self.most
            out = []
            for x in c.astype(int):
                r = self.test(x != 0)[1]
                k[r] += 1
                if r == "passes":
                    out.append(x)
            self.good[nm, N] = out, k
        return self.good[nm, N]


def route(T, names, deep, most=20000):
    """one kind of protection: counts filter by filter and the best cases"""
    import itertools
    M, k, best = T.M, Counter(), []
    X = []
    for nm, N in names:
        g, c = T.single(nm, N)
        X.append([(x, N) for x in g])
        if len(names) == 1:
            k.update(c)
        else:
            k[f"{nm}: all"], k[f"{nm}: pass filter 2"] = c["all"], len(g)
    n = int(np.prod([len(x) for x in X], dtype=object))
    if not n:
        return k, best
    G = itertools.product(*X)
    if n > most:
        r = np.random.default_rng(0)
        G = (tuple(x[r.integers(len(x))] for x in X) for _ in range(most))
    if len(names) > 1:
        k["joint"], k["joint, looked at"] = n, min(n, most)
    for g in G:
        s = Sym(M, [c for c, _ in g], [N for _, N in g])
        v, why = T.test(s.off)
        if len(names) > 1:
            k["joint: " + why] += 1
        if v is None:
            continue
        j = s.verdict()
        if j is None:
            k["numbers wrong together"] += 1
            continue
        if not any(h in s.kind["Hu"] for h in M.top):
            continue
        k["first-order up"] += 1
        if not j["pairs safe"]:
            k["pairs break the proton"] += 1
            continue
        k["safe"] += 1
        best.append((-sum(len(v.kinds[i]) for i in v.i), len(best), s, j, v))
    best.sort(key=lambda t: t[:2])
    res, memo = [], set()
    for _, _, s, j, v in best:
        if id(v) not in memo and len(memo) == deep:
            continue
        memo.add(id(v))
        x = lost(v, s)
        res.append((sum(b for _, b in x.values()), s, j, v, x))
    res.sort(key=lambda t: t[0])
    k["safe, every extra pair can be heavy"] = sum(not r[0] for r in res)
    k["safe, looked at for masses"] = len(res)
    return k, res


def screen(D, only=None, deep=12):
    """filters 1, 2 (charges) and 3 (allowed at any order) for every reading and every kind of protection"""
    out, t0 = [], time.time()
    R = json.load(open(D / "readings.json"))
    for n, r in enumerate(R):
        if only is not None and n != int(only):
            continue
        M = get(r)
        M.top = {int(M.at["Hu-"][h]) for _, _, h in M.cubic(M.at["Q+"], M.at["u"], M.at["Hu-"])}
        print(n, r["tag"], r["small"], "extra d", r["xd"], "loose", r["loose"], round(time.time() - t0), "s", flush=True)
        o, T = {"n": n, "routes": {}}, Case(M, n, D)
        for nm, g in ROUTES.items():
            k, b = route(T, g, int(deep))
            o["routes"][nm] = {"counts": dict(k), "best": [{"lost": x[0], "charges": x[1].c.tolist(), "orders": x[1].N.tolist(), "verdict": x[2], "on": sum(len(x[3].kinds[i]) for i in x[3].i), "pairs": x[4]} for x in b[:3]]}
            print("   ", nm, "|", {a: c for a, c in k.items() if c}, round(time.time() - t0), "s",  *([b[0][0], b[0][2], {a: c for a, c in b[0][4].items() if c[1]}] if b else []), flush=True)
        out.append(o)
        if only is None:
            json.dump(out, open(D / "screen.json", "w"))


def again(D, part=0, parts=1, deep=12, only=""):
    """`symmetries` and `screen` in one go for the readings part, part + parts, ...: numbers of every kind of protection and of the filters -> DIR/again_{part}.json"""
    out, t0 = [], time.time()
    for n, r in list(enumerate(json.load(open(D / "readings.json"))))[int(part)::int(parts)]:
        if only and str(n) not in only.split(","):
            continue
        M = get(r)
        M.top = {int(M.at["Hu-"][h]) for _, _, h in M.cubic(M.at["Q+"], M.at["u"], M.at["Hu-"])}
        R, o = Rule(M), {"n": n, "small": r["small"], "tag": r["tag"], "routes": {}}
        for N in (2, 3):
            J = search(M, N, R)
            np.save(D / f"sym{n}_{N}.npy", np.array([c for c, _ in J], np.int8))
            np.save(D / f"sym{n}_{N}_names.npy", np.array([name(s, N) for _, s in J]))
            o[f"names {N}"] = dict(Counter(name(s, N) for _, s in J))
        T = Case(M, n, D)
        for nm, g in ROUTES.items():
            k, b = route(T, g, int(deep))
            o["routes"][nm] = {"counts": dict(k), "best lost": b[0][0] if b else None}
        out.append(o)
        print(n, {k: {a: c for a, c in v["counts"].items() if c} for k, v in o["routes"].items() if any(v["counts"].values())}, round(time.time() - t0), "s", flush=True)
        json.dump(out, open(D / f"again_{part}.json", "w"))


def exact(M):
    """charges as whole numbers (units 1/(72 x 2730): also exact for sevenths, ninths and thirteenths), for m33_orders.Terms"""
    from low_ky_orders import Light
    from m33_orders import ints
    S = Light.__new__(Light)
    B = np.vstack([M.c, M.w])
    out = np.eye(M.P.shape[1]) - np.linalg.pinv(B) @ B
    S.w, S.X, S.Xs = M.P.shape[1], np.c_[ints(2730 * M.P), ints(np.c_[M.k, M.h])], np.c_[ints(2730 * M.P @ out), ints(np.c_[M.k, M.h])]
    assert np.abs(np.c_[72 * 2730 * M.P, 72 * M.k, 72 * M.h] - S.X).max() < 2e-2
    return S


def terms(M, on, top):
    """monomials of the fields on, exact rule"""
    from m33_orders import Terms
    return Terms(exact(M), on, top)


def fall(M, T, top, light):
    """{(kind, 6Y): least orders of the extra pairs, best assignment, top + 1: none up to top values}; the light H_u taken out"""
    from guarded_build_window import partner
    from scipy.optimize import linear_sum_assignment
    out = {}
    for nm, y, I, J in lists(M):
        I = [int(i) for i in I]
        if (nm, y) == ("(1,2)", 3.):
            I.remove(partner(M, light))
        if not I or not len(J):
            continue
        L = np.array([[top + 1 if (x := T.least((a, int(b)))) is None else x for b in J] for a in I])
        if (nm, y) == REAL:
            np.fill_diagonal(L, top + 1)                                   # odd cycles of doublets are not excluded here: `lost` counts them
        i, j = linear_sum_assignment(L)
        n = sorted(L[i, j].tolist())
        out[nm, y] = n[::2] if (nm, y) == ("(1,2)", 0.) else n
    return out


def weighed(N, kY, scales=(1e9, 1e10, 1e11)):
    """forces: least error in 1/alpha when every pair weighs at most 1e17 GeV x 0.56^n x 3 (rule of guarded_build_window.py, the one used for M56), with superpartners at m_S, and with gauginos and higgsinos at 3 TeV"""
    import guarded_build_window as GW
    old, out = GW.bare, {}
    low = lambda x, ms: old(x, ms) - np.log(ms / 3e3) / 2 / np.pi * np.array([2 / 3, 2, 2])      # noqa: E731
    for tag, f in (("superpartners at m_S", old), ("gauginos and higgsinos at 3 TeV", low)):
        GW.bare = f
        out[tag] = {f"{m:.0e}": GW.window(N, kY, m)[0] for m in scales}
        lo, hi = 3.5, 14.
        if GW.window(N, kY, 10**lo)[0] <= .5:
            while hi - lo > .1:
                x = (lo + hi) / 2
                lo, hi = (x, hi) if GW.window(N, kY, 10**x)[0] <= .5 else (lo, x)
            out[tag]["meet up to log10 m_S"] = round(lo, 1)
    GW.bare = old
    return out


def matter(M, s, T, hu, single=True):
    """least orders of the masses of the three families with the light H_u and with every H_d; order of mu; terms that break the proton"""
    import itertools
    a, K, o = M.at, s.kind, {}
    q, L = [int(i) for i in a["Q+"]], K["L"]
    from guarded_build_window import partner
    down = {partner(M, i): i for i in a["L-"]}                           # (component up, component down)
    Q = {partner(M, i): int(i) for i in a["Q-"]}
    top = T.top
    f = lambda t: top + 1 if t is None else t                            # noqa: E731
    o["up"] = np.array([[f(T.least((i, int(j), hu), lo=0)) for j in a["u"]] for i in q]).tolist()
    o["down by H_d"] = {h: np.array([[f(T.least((Q[i], j, h), lo=0)) for j in K["d"]] for i in q]).tolist() for h in K["Hd"]}
    o["lepton by H_d"] = {h: np.array([[f(T.least((i, int(j), h), lo=0)) for j in a["e"]] for i in L]).tolist() for h in K["Hd"]}
    o["mu of the light H_u with every H_d"] = {h: T.least((hu, h)) for h in K["Hd"]}
    del down
    W = lambda F: min((n for t in F if (n := T.least(t, single)) is not None), default=None)      # noqa: E731
    two = itertools.combinations_with_replacement
    o["Q Q Q L"] = W([(*t, l) for t in two(q, 3) if len(set(t)) > 1 for l in L])
    o["u u d e"] = W([(*t, i, int(j)) for t in itertools.combinations(map(int, a["u"]), 2) for i in K["d"] for j in a["e"]])
    o["Q L d"] = W([(i, l, j) for i in q for l in L for j in K["d"]])
    o["u d d"] = W([(int(i), *t) for i in a["u"] for t in itertools.combinations(K["d"], 2)])
    return o


def whole(M, v, tries=4):
    """D = 0 for every generator with the fields of v on: (violation, forces left, ours, left and ours acting on ordinary matter)"""
    from core_forces import Group, acting
    if not hasattr(M, "G"):
        M.G = Group(M)
    on = np.array(sorted(i for k in v.i for i in v.kinds[k]))
    e, z = 9., None
    for seed in range(tries):
        try:
            x, y = M.G.solve(on, tries=1, seed=seed)
        except np.linalg.LinAlgError:
            continue
        if x < e:
            e, z = x, y
        if e < 1e-24:
            break
    if e > 1e-20:
        return {"D violation": float(e)}
    n, K, gen = M.G.left(z)
    return {"D violation": float(e), "forces left": n, "of": M.G.dim, "ours, and all that act on ordinary matter": acting(M, M.G, K, gen)}


def detail(D, n, *names, top=3, most=8, show=True):
    """filters 2 (whole group), 3 (orders) and 4 (forces) for one string and one kind of protection"""
    n, top, most, t0, nm = int(n), int(top), int(most), time.time(), " ".join(names)
    r = json.load(open(D / "readings.json"))[n]
    M = get(r)
    M.top = {int(M.at["Hu-"][h]) for _, _, h in M.cubic(M.at["Q+"], M.at["u"], M.at["Hu-"])}
    k, b = route(Case(M, n, D), ROUTES[nm], 40)
    out, seen = [], set()
    for x, s, j, v, _ in b:
        on = sorted(i for q in v.i for i in v.kinds[q])
        key = str(on) + str(sorted(s.kind.items()))
        if x or key in seen or len(seen) >= most:
            continue
        seen.add(key)
        w = whole(M, v)
        o = {"on": len(on), "charges": s.c.tolist(), "orders": s.N.tolist(), "verdict": j, "whole": w}
        if "forces left" in w and w["ours, and all that act on ordinary matter"][0] == w["ours, and all that act on ordinary matter"][1]:
            T = terms(M, on, top)
            for hu in sorted(M.top & set(s.kind["Hu"])):
                m, N = matter(M, s, T, hu), fall(M, T, top, hu)
                o[f"H_u {hu}"] = {"matter": m, "pairs": {f"{a} {y:g}": c for (a, y), c in N.items()}, "forces": weighed(N, 5 / 3)}
        out.append(o)
        if show:
            print(n, r["tag"], r["small"], nm, "on", len(on), w, round(time.time() - t0), "s", flush=True)
            for a, c in o.items():
                if a.startswith("H_u"):
                    print("   ", a, c["matter"], flush=True)
                    print("       ", {a: dict(Counter(z)) for a, z in c["pairs"].items()}, c["forces"], flush=True)
    return out


def full(D, only=None, deep=150, tries=3):
    """filter 2 with the whole group, then D = 0 together with the cubic F = 0: every kind of protection that passes by charges, every different set of fields on"""
    from core_forces import acting
    t0, R, out = time.time(), json.load(open(D / "readings.json")), []
    O = json.load(open(D / "screen.json"))
    first = [81, 3, 23, 45]
    for o in sorted(O, key=lambda o: (first.index(o["n"]) if o["n"] in first else 9, o["n"])):
        n = o["n"]
        N = {nm: c["counts"].get("safe", 0) for nm, c in o["routes"].items() if c["counts"].get("safe") and (c["counts"].get("safe, every extra pair can be heavy") or c["counts"]["safe"] > c["counts"]["safe, looked at for masses"])}
        if not N or only is not None and n != int(only):
            continue
        M = get(R[n])
        M.top = {int(M.at["Hu-"][h]) for _, _, h in M.cubic(M.at["Q+"], M.at["u"], M.at["Hu-"])}
        T, memo, zero_ = Case(M, n, D), {}, {}
        Z = Zero(M)
        M.G = Z.G
        a = Z.solve(M.at["N"], tries=2)
        print(n, R[n]["tag"], R[n]["small"], "extra d", R[n]["xd"], "loose", R[n]["loose"], "| cubic terms", len(Z.W), "invariants", Z.inv, "coefficients", Z.sizes, "not unique", len(Z.odd), "| every neutral field: violation", f"{a[0][0]:.0e}", "forces left", Z.G.left(a[0][1])[0] if a[0][0] < 1e-20 else None, flush=True)
        for nm in N:
            k, b = route(T, ROUTES[nm], int(deep))
            c, good = Counter(), []
            for x, s, j, v, _l in b:
                if x:
                    c["some extra pair never heavy"] += 1
                    continue
                on = tuple(sorted(i for q in v.i for i in v.kinds[q]))
                if on not in memo:
                    memo[on] = whole(M, v)
                w = memo[on]
                a = w.get("ours, and all that act on ordinary matter")
                c["D = 0 fails for the whole group" if a is None else "extra force on matter" if a[0] != a[1] else "passes D"] += 1
                if not a or a[0] != a[1]:
                    continue
                on = tuple(int(i) for i in M.at["N"] if not s.off[i])
                if on not in zero_:
                    r = Z.solve(on, tries=int(tries))
                    f = [(m, acting(M, Z.G, K, gen), z) for e, z in r if e < 1e-20 for m, K, gen in [Z.G.left(z)]]
                    f.sort(key=lambda t: (t[1][1], t[0]))
                    zero_[on] = r[0][0], f[0][:2] if f else None, f[0][2] if f else None
                e, f, z = zero_[on]
                c["D and cubic F: " + ("no common zero" if not f else "only our forces on matter" if f[1][0] == f[1][1] else "an extra force on matter")] += 1
                good.append({"charges": s.c.tolist(), "orders": s.N.tolist(), "verdict": j, "even": on, "whole": w, "cubic violation": float(e), "cubic: forces left, ours and all on matter": f, "z": [[int(i), float(z[i].real), float(z[i].imag)] for i in on if abs(z[i]) > 1e-8] if f else None})
            good.sort(key=lambda g: (g["cubic: forces left, ours and all on matter"] is None, (g["cubic: forces left, ours and all on matter"] or (0, (0, 0)))[1][1], -len(g["even"])))
            print("   ", nm, "safe by charges", k["safe"], dict(c), "| sets", len(zero_), "forces left", dict(Counter(str(g["cubic: forces left, ours and all on matter"]) for g in good)), round(time.time() - t0), "s", flush=True)
            out.append({"n": n, "route": nm, "counts": dict(k), "whole": dict(c), "good": good[:40]})
        if only is None:
            json.dump(out, open(D / "full.json", "w"), default=int)


def doublets(M, s, T):
    """least orders of the masses H_u x H_d"""
    return {h: {d: T.least((h, d)) for d in s.kind["Hd"]} for h in s.kind["Hu"]}


def bound(M, G, z):
    """the group left by z cut into its simple parts, and the spins of every field with a loose fraction of charge under the hidden ones: a fraction is bound when each such field has odd total 2j under the same set of hidden SU(2)"""
    _, K, gen = G.left(z)
    T = np.array([sum(c * g for c, g in zip(k, gen, strict=True)) for k in np.asarray(K)])
    n = len(T)
    B = T.reshape(n, -1).T
    inv = np.linalg.pinv(B)
    ad = np.array([[inv @ (T[a] @ T[b] - T[b] @ T[a]).ravel() for b in range(n)] for a in range(n)])            # [a, b] = ad[a, b, c] c
    assert max(np.abs(B @ ad[a, b] - (T[a] @ T[b] - T[b] @ T[a]).ravel()).max() for a in range(n) for b in range(3)) < 1e-6
    k = np.einsum("acd,bdc->ab", ad, ad)
    q = np.linalg.svd(k)
    r = int((q[1] > 1e-6 * q[1][0]).sum())                          # semisimple part: image of the Killing form = derived algebra
    D = np.linalg.svd(ad.reshape(-1, n))[2][:r]                     # derived algebra, rows
    t = np.einsum("ra,aij->rij", D, T)
    b = np.linalg.pinv(t.reshape(r, -1).T)
    a_ = np.array([[b @ (x @ y - y @ x).ravel() for y in t] for x in t])
    m = np.array([np.kron(x.T, np.eye(r)) - np.kron(np.eye(r), x) for x in a_]).reshape(-1, r * r)            # what commutes with the adjoint
    m = m.conj().T @ m
    e, v = np.linalg.eigh(m)
    c = v[:, e < 1e-8 * e[-1]]
    g = np.random.default_rng(0)
    w, V = np.linalg.eig((c @ g.normal(size=c.shape[1])).reshape(r, r))
    parts, left = [], list(range(r))
    while left:
        i = [j for j in left if abs(w[j] - w[left[0]]) < 1e-6]
        left = [j for j in left if j not in i]
        parts.append(V[:, i].T)
    P, W, ws, C = M.P, [], M.w[0], M.c
    c1, c2 = next((x, y) for x in C for y in C if abs(x @ y + 1) < 1e-6)
    f = P @ M.Y + P @ ws / 2
    f = next(h for sg in (1, -1) for h in [f + sg * P @ (c1 + 2 * c2) / 3] if np.abs(h[M.at["Q+"]] - np.round(h[M.at["Q+"]])).max() < 1e-6)
    loose = [i for i in range(len(P)) if abs(f[i] - round(f[i])) > 1e-6]
    ours = [i for k_ in ("Q+", "u", "e") for i in M.at[k_]]
    assert not set(ours) & set(loose)
    for p in parts:
        x = np.einsum("ra,aij->rij", p, t)
        y = np.linalg.pinv(x.reshape(len(x), -1).T)
        A = np.array([[y @ (u @ v_ - v_ @ u).ravel() for v_ in x] for u in x])
        assert np.abs(np.einsum("abc,cij->abij", A, x) - np.array([[u @ v_ - v_ @ u for v_ in x] for u in x])).max() < 1e-6
        kk = np.linalg.inv(np.einsum("acd,bdc->ab", A, A))
        W.append((len(x), np.einsum("ab,aij,bjk->ik", kk, x, x), max(np.abs(x[:, :, i]).max() for i in ours) > 1e-6))
    H = [(d, c_) for d, c_, o in W if not o]
    S, X = [], np.eye(len(P), dtype=complex)[:, loose]
    if loose:
        mix = sum((1.7**j * c_ for j, (_, c_) in enumerate(H)), np.zeros((len(P), len(P))))
        for V_ in np.linalg.eig(X.conj().T @ mix @ X)[1].T:
            u = X @ V_
            S.append(tuple(float(round((-1 + np.sqrt(1 + 8 * (u.conj() @ c_ @ u / (u.conj() @ u)).real)), 2)) if d == 3 else ("C", float(round((u.conj() @ c_ @ u / (u.conj() @ u)).real, 3))) for d, c_ in H))
    return {"hidden parts": [d for d, _ in H], "left": n, "fields with a loose fraction": len(loose), "2j under the hidden parts": dict(Counter(map(str, S)))}


def pairs_at(M, X, light, x=20., top=4, deep=16):
    """masses of the extra pairs with the convention of core_m56.py (coefficient 1, X the size of each value): [(kind, 6Y, None, [(least number of values or None, largest mass or None)])]; best assignment by size, what is left asked again up to `deep` values"""
    from guarded_build_window import partner
    from m33_orders import least
    from scipy.optimize import linear_sum_assignment
    on, E, g = sorted(X), exact(M), (4 * np.pi / x)**.5
    T, l, out = terms(M, on, top), {i: np.log(.317 * g * X[i]**.5) for i in X}, []
    for nm, y, I, J in lists(M):
        I = [int(i) for i in I]
        if (nm, y) == ("(1,2)", 3.):
            I.remove(partner(M, light))
        if not I or not len(J):
            continue
        t = [[max(((sum(l[i] for i in m), len(m)) for z in T.coupled((a, int(b))).values() for m in z), default=None) for b in J] for a in I]
        if (nm, y) == REAL:                                                # no doublet with itself; odd cycles are not excluded here: `lost` counts them
            for a, r in enumerate(t):
                r[a] = None
        C_, memo = np.full((len(I), len(J)), 1e3), {}
        for a, r in enumerate(t):
            for b, c in enumerate(r):
                if c:
                    C_[a, b] = -c[0]
        i, j = linear_sum_assignment(C_)
        if (C_[i, j] > 999).any():
            for a, b in zip(*np.nonzero(C_ > 999), strict=True):
                if (nm, y) == REAL and a == b:
                    continue
                k = C.key(M.P[I[a]] + M.P[int(J[b])]) if hasattr(C, "key") else (a, b)
                k = k, tuple(M.k[I[a]] + M.k[int(J[b])]), tuple(M.h[I[a]] + M.h[int(J[b])])
                if k not in memo:
                    memo[k] = least(E, (I[a], int(J[b])), on, top=deep)
                n = memo[k]
                if n is not None and n > 0:
                    C_[a, b], t[a][b] = 30 + n, (None, n)
            i, j = linear_sum_assignment(C_)
        v = [(c[1], 1.94e17 * g / .317 * float(np.exp(c[0])) if c[0] is not None else None) if (c := t[a][b]) else (None, None) for a, b in zip(i, j, strict=True)]
        out.append((nm, y, None, sorted(v, key=lambda e: (e[0] is None, e[0] or 0, -(e[1] or 0)))))
    return out


def meet(D, n, name_, light=None, most=3, deep=16):
    """forces with the convention of core_m56.py at the stored points of `small` (true sizes, D = 0 and cubic F = 0) and with the same values all at X = 1 or 6; gauginos and higgsinos at 3 TeV"""
    from core_m56 import forces
    n, out = int(n), []
    M = get(json.load(open(D / "readings.json"))[n])
    top = {int(M.at["Hu-"][h]) for _, _, h in M.cubic(M.at["Q+"], M.at["u"], M.at["Hu-"])}
    F = [b for b in json.load(open(D / "full.json")) if b["n"] == n and b["route"] == name_.replace("_light", "").replace("_", " ")][0]["good"]
    P = [("every field", {i: 1. for i in F[0]["even"]}, None)]
    if F[0]["z"]:
        P.append(("every field, D and cubic F", {i: a * a + b * b for i, a, b in F[0]["z"] if a * a + b * b > 1e-6}, 1))
    p = D / f"small_{n}_{name_}.json"
    for o in [o for o in (json.load(open(p)) if p.exists() else []) if o.get("z") and o["ours, and all on matter"][1] == 12][:int(most)]:
        X = {i: a * a + b * b for i, a, b in o["z"]}
        P += [(f"small, {o['values']} values", X, 1), (f"small, {o['values']} values, X = 1", dict.fromkeys(X, 1.), None)]
    for h in sorted(top) if light is None else [int(light)]:
        for a, X, z in P:
            t0 = time.time()
            for Y in ([X] if z else [X, dict.fromkeys(X, 6.)]):
                S = pairs_at(M, Y, h, deep=int(deep))
                e = {f"{ms:.0e}": min((round(forces(S, 5 / 3, ms, float(x)), 2), x) for x in range(12, 27)) for ms in (1e7, 1e8, 1e9, 1e10, 1e11)}
                out.append({"H_u": h, "set": a, "X": "point" if z else max(Y.values()), "range of X": [min(Y.values()), max(Y.values())], "miss, 1/alpha": e, "orders": {f"{q} {y:g}": dict(Counter(str(m[0]) for m in v)) for q, y, _, v in S}, "lightest pair with a mass (GeV)": min((m[1] for *_, v in S for m in v if m[1]), default=None)})
                print(n, "H_u", h, a, "X", out[-1]["X"], "range", [f"{t:.2g}" for t in out[-1]["range of X"]], e, out[-1]["orders"], f"{out[-1]['lightest pair with a mass (GeV)']:.1e}", round(time.time() - t0), "s", flush=True)
    json.dump(out, open(D / f"meet_{n}_{name_}.json", "w"), default=float)


def branches(D, n, name_, h, seeds=12, light=0, budget=500):
    """many starting points for D = cubic F = 0 (fixed seeds): every branch that leaves no extra force on matter, how many extra pairs have no term up to 16 values there, and the miss of the forces at that point and with its values at X = 1"""
    from core_forces import acting
    from core_m56 import forces
    n, h, t0, out, seen = int(n), int(h), time.time(), [], set()
    M = get(json.load(open(D / "readings.json"))[n])
    Z = Zero(M)
    F = [b for b in json.load(open(D / "full.json")) if b["n"] == n and b["route"] == name_.replace("_", " ")][0]["good"]
    p = D / f"small_{n}_{name_}{'_light' if int(light) else ''}.json"
    sets = [("every field", F[0]["even"], 0)]
    if p.exists():
        sets += [(f"F to 4, {o['values']}", sorted(map(int, o["X"])), 1) for o in sorted(json.load(open(p)), key=lambda o: -o["values"]) if o["parity"] == 0]
    if int(light):
        sets = sets[1:]
    for seed in range(int(seeds)):
        for a, on, f4 in sets:
            if time.time() - t0 > float(budget):
                break
            for e, z in Z.solve(on, seed=100 + seed, tries=1):
                near = [i for i in on if abs(z[i]) > 1e-3]
                if e > 1e-20 or (a, tuple(near)) in seen:
                    continue
                seen.add((a, tuple(near)))
                k, K, gen = Z.G.left(z)
                w = acting(M, Z.G, K, gen)
                if w[1] != 12:
                    continue
                X = {i: abs(z[i])**2 for i in near}
                r = {"set": a, "F to four fields by rule": f4, "values": len(near), "forces left": k, "z": [[i, float(z[i].real), float(z[i].imag)] for i in near]}
                for q, Y in (("point", X), ("X = 1", dict.fromkeys(X, 1.))):
                    S = pairs_at(M, Y, h)
                    r[q] = {f"{ms:.0e}": min((round(forces(S, 5 / 3, ms, float(x)), 2), x) for x in range(12, 27)) for ms in (1e7, 1e8, 1e9, 1e10)}
                    r["no term"] = {f"{u} {y:g}": m for u, y, _, v in S if (m := sum(c[0] is None or c[0] < 0 for c in v))}
                out.append(r)
                print(n, h, a, "seed", seed, "values", len(near), "forces left", k, "no term", r["no term"], "point", r["point"], "X = 1", r["X = 1"], round(time.time() - t0), "s", flush=True)
    json.dump(out, open(D / f"branches_{n}_{name_}{'_light' if int(light) else ''}.json", "w"), default=float)


def rest(D, n, name_, h, most=4, deep=24):
    """what D = 0 of the whole group switches off for good among the even fields, for every different set of `full`, and the pairs that then have no term up to `deep` values"""
    from core_m56 import forces
    n, h, seen, out = int(n), int(h), set(), []
    M = get(json.load(open(D / "readings.json"))[n])
    G = Zero(M).G
    F = [b for b in json.load(open(D / "full.json")) if b["n"] == n and b["route"] == name_.replace("_", " ")][0]["good"]
    for g in F:
        on = np.array(g["even"])
        if tuple(on) in seen or len(seen) >= int(most):
            continue
        seen.add(tuple(on))
        z = [y for s in range(4) for v, y in [G.solve(on, tries=1, seed=s)] if v < 1e-24]
        live = [int(i) for i in on if any(abs(y[i]) > 1e-5 for y in z)]
        free = [r for r in M.g if len(live) and np.abs(M.P[live] @ r).max() < 1e-6]
        S = pairs_at(M, dict.fromkeys(live, 1.), h, deep=int(deep))
        r = {"even": len(on), "off at every D = 0 point found": sorted(set(on.tolist()) - set(live)), "forces left": sorted({G.left(y)[0] for y in z}), "roots left": len(free), "points": len(z),
             "no term": {f"{u} {y:g}": m for u, y, _, v in S if (m := sum(c[0] is None or c[0] < 0 for c in v))}, "orders": {f"{u} {y:g}": [c[0] for c in v] for u, y, _, v in S}}
        for X in (1., 6.):
            S = pairs_at(M, dict.fromkeys(live, X), h, deep=int(deep))
            r[f"miss at X = {X:g}"] = {f"{ms:.0e}": min((round(forces(S, 5 / 3, ms, float(x)), 2), x) for x in range(12, 27)) for ms in (1e7, 1e8, 1e9, 1e10, 1e11)}
        out.append(r)
        print(n, name_, h, r, flush=True)
    json.dump(out, open(D / f"rest_{n}_{name_}.json", "w"), default=int)


def deep(D, n, name_, h, most=14):
    """least number of values, up to `most`, in front of Q u H_u for the H_u of the top and in front of H_u H_d, with every even field on"""
    from m33_orders import least
    n, h = int(n), int(h)
    M = get(json.load(open(D / "readings.json"))[n])
    g = [b for b in json.load(open(D / "full.json")) if b["n"] == n and b["route"] == name_.replace("_", " ")][0]["good"][0]
    s, E = Sym(M, g["charges"], g["orders"]), exact(M)
    s.verdict()
    q = [i for i in M.at["Q+"] if True]
    f = lambda *F: least(E, [int(i) for i in F], list(map(int, g["even"])), top=int(most))        # noqa: E731
    r = {"up": [[f(i, j, h) for j in M.at["u"]] for i in q], "H_u x H_d": {d: f(h, d) for d in s.kind["Hd"]}}
    print(n, name_, h, r, flush=True)
    json.dump(r, open(D / f"deep_{n}_{name_}.json", "w"), default=int)


def best(D, n, name_, h, most=3, top=14):
    """the points of `branches` with the least miss at 1e8 GeV: F equations with a single term up to 5 fields, true sizes and orders of the up, down and lepton masses and of H_u H_d, extra pairs"""
    from m33_orders import least
    n, h = int(n), int(h)
    M = get(json.load(open(D / "readings.json"))[n])
    E, x, out = exact(M), 20., []
    g = (4 * np.pi / x)**.5
    c0 = [b for b in json.load(open(D / "full.json")) if b["n"] == n and b["route"] == name_.replace("_", " ")][0]["good"]
    for o in sorted(json.load(open(D / f"branches_{n}_{name_}.json")), key=lambda o: o["point"]["1e+08"][0])[:int(most)]:
        X = {int(i): a * a + b * b for i, a, b in o["z"]}
        on = sorted(X)
        for b in c0:                                                    # a parity of `full` that leaves all these fields even
            s = Sym(M, b["charges"], b["orders"])
            s.verdict()
            if not any(s.off[i] for i in on):
                break
        else:
            print("no parity keeps this point")
            continue
        T, l = terms(M, on, 4), {i: np.log(.317 * g * X[i]**.5) for i in on}
        one = {d: [int(i) for i in M.at["N"] if not s.off[i] and sum(len(v) for k, v in T.coupled((int(i),), 1).items() if k <= d - 1) == 1] for d in (3, 4, 5)}
        big = lambda *F, T=T, l=l: max(((float(np.exp(sum(l[i] for i in m))), len(m)) for z in T.coupled([int(i) for i in F]).values() for m in z), default=(0., None))      # noqa: E731
        f = lambda *F, big=big, on=on: big(*F) if big(*F)[1] else (None, least(E, [int(i) for i in F], on, top=int(top)))        # noqa: E731
        Qm = [next(j for j in M.at["Q-"] if np.abs(M.P[j] + M.w[0] - M.P[i]).max() < 1e-6 and np.abs(M.k[i] - M.k[j]).max() < 1e-6 and np.abs(M.h[i] - M.h[j]).max() < 1e-6) if len(M.at["Q-"]) else i for i in M.at["Q+"]] if np.abs(M.w[0]).max() else []
        r = {"miss": o["point"], "values": len(on), "range of X": [min(X.values()), max(X.values())], "F equations with one term up to so many fields": one, "up": [[f(i, j, h) for j in M.at["u"]] for i in M.at["Q+"]],
             "down": {d: [[f(i, j, d) for j in s.kind["d"]] for i in Qm] for d in s.kind["Hd"]} if Qm else None, "H_u x H_d": {d: f(h, d) for d in s.kind["Hd"]}, "pairs": {f"{u} {y:g}": [c[0] for c in v] for u, y, _, v in pairs_at(M, X, h, deep=24)}}
        S = pairs_at(M, X, h, deep=24)
        r["lightest masses (GeV)"] = {f"{u} {y:g}": f"{min(m):.1e}" for u, y, _, v in S if (m := [c[1] for c in v if c[1]])}
        out.append(r)
        print(n, r, flush=True)
    json.dump(out, open(D / f"best_{n}_{name_}.json", "w"), default=float)


def ties(D, n, name_, most=3):
    """`bound` at the stored points of `full` and `small` that leave no extra force on matter"""
    n, nm = int(n), name_.replace("_", " ")
    M = get(json.load(open(D / "readings.json"))[n])
    G = Zero(M).G
    z = [("full", g["z"]) for b in json.load(open(D / "full.json")) if b["n"] == n and b["route"] == nm for g in b["good"] if g["z"]][:int(most)]
    p = D / f"small_{n}_{name_}.json"
    z += [(f"small, parity {o['parity']}, values {len(o['z'])}", o["z"]) for o in (json.load(open(p)) if p.exists() else []) if o.get("z") and o["ours, and all on matter"][1] == 12]
    for a, x in z:
        y = np.zeros(len(M.P), complex)
        for i, u, v in x:
            y[i] = u + 1j * v
        try:
            print(n, a, bound(M, G, y), flush=True)
        except (np.linalg.LinAlgError, AssertionError) as e:
            print(n, a, "not resolved", type(e).__name__, flush=True)


def small(D, n, name_, deg=4, tries=6, limit=60, most=6, light=0):
    """F = 0 one order further, by selection rules: sets of values with D = 0 of the Cartan part and no term of W up to `deg` fields alone in an F equation (few_values_ilp.py; pairs that differ by a hidden root allowed, `clash` False, or not, True); orders and forces of each set; light = 1: also without the fields that give the H_u of the top a first-order mass"""
    from core_forces import acting, charges
    from few_values_ilp import Few
    n, deg, tries, limit, nm = int(n), int(deg), int(tries), float(limit), name_.replace("_", " ")
    r = json.load(open(D / "readings.json"))[n]
    M, t0, out = get(r), time.time(), []
    M.top = {int(M.at["Hu-"][h]) for _, _, h in M.cubic(M.at["Q+"], M.at["u"], M.at["Hu-"])}
    E, Z = exact(M), Zero(M)
    M.G = G = Z.G
    N = M.at["N"]
    B = [b for b in json.load(open(D / "full.json")) if b["n"] == n and b["route"] == nm][0]["good"]
    B = [b for b in B if b["cubic: forces left, ours and all on matter"] and b["cubic: forces left, ours and all on matter"][1][1] == 12][:int(most)]
    for q, b in enumerate(B):
        s = Sym(M, b["charges"], b["orders"])
        s.verdict()
        one = terms(M, [int(i) for i in N if not s.off[i]], 1)
        kill = sorted({int(m[0]) for h in M.top & set(s.kind["Hu"]) for d in s.kind["Hd"] for ms in one.coupled((h, d), 1).values() for m in ms if len(m) == 1}) if int(light) else []
        print("H_u of the top", sorted(M.top), "fields off", kill, flush=True)
        for clash in (True, False):
            W = Few(M, E, s.off, (), deg=deg, off=kill, clash=clash)
            W.directions = lambda x, M=M: charges(M, np.array(x))
            for t in range(tries):
                c = {0: 0.} if t == 0 else dict(enumerate(np.random.default_rng(t).uniform(-1, .5 if t % 2 else -.3, W.n)))       # fixed seeds: other corners, and large sets
                z = W.least(cost=c, limit=limit, steps=30)
                if not z["X"]:
                    print("parity", q, "clash", clash, "try", t, "of", W.n, "no set, status", z["status"], round(time.time() - t0), "s", flush=True)
                    break
                f = sorted(z["X"])
                e, y = Z.solve(f, tries=3)[0]
                near = [i for i in f if abs(y[i]) > 1e-4]
                o = {"parity": q, "clash": clash, "X": z["X"], "values": len(f), "free": z["free"], "violation of D and cubic F": float(e), "values not zero there": len(near)}
                if e < 1e-20:
                    k, K, gen = G.left(y)
                    o |= {"forces left": k, "ours, and all on matter": acting(M, G, K, gen), "z": [[i, float(y[i].real), float(y[i].imag)] for i in near]}
                out.append(o)
                print("parity", q, "clash", clash, "try", t, "values", len(f), "of", W.n, "free", z["free"], "| D and cubic F:", f"{e:.0e}", "not zero", len(near), "forces left", o.get("forces left"), o.get("ours, and all on matter"), round(time.time() - t0), "s", flush=True)
                if e < 1e-20:
                    T = terms(M, near, 4)
                    lonely = [i for i in N if not s.off[i] for ms in [T.coupled((int(i),), 2)] if sum(len(x) for d, x in ms.items() if d <= deg - 1) == 1]
                    o["lonely terms"] = len(lonely)
                    for hu in sorted(M.top & set(s.kind["Hu"])):
                        m, F = matter(M, s, T, hu), fall(M, T, 4, hu)
                        o[f"H_u {hu}"] = {"matter": m, "H_u x H_d": doublets(M, s, T), "pairs": {f"{a} {y6:g}": c for (a, y6), c in F.items()}, "forces": weighed(F, 5 / 3)}
                        print("     lonely", len(lonely), "H_u", hu, "up", m["up"], "H_u x H_d", o[f"H_u {hu}"]["H_u x H_d"], {q: m[q] for q in ("Q Q Q L", "u u d e", "Q L d", "u d d")}, flush=True)
                        print("     down", m["down by H_d"], "lepton", m["lepton by H_d"], flush=True)
                        print("     pairs", {a: dict(Counter(c)) for a, c in o[f"H_u {hu}"]["pairs"].items()}, o[f"H_u {hu}"]["forces"], flush=True)
                json.dump(out, open(D / f"small_{n}_{name_}{'_light' if kill else ''}.json", "w"), default=int)
            if any(o["clash"] for o in out if o["parity"] == q):
                break


class Zero:
    """D = 0 for the whole group and F = 0 of the cubic W of the neutral fields.  Every cubic coefficient has the same size g; the signs inside one hidden multiplet are fixed by the hidden symmetry (null vector of the raising operators), and one sign per invariant is free: it is set to +1"""

    def __init__(self, M):
        from core_forces import Group
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        self.M, self.G = M, getattr(M, "G", None) or Group(M)
        N = self.N = np.sort(M.at["N"])
        W = terms(M, N, 3).coupled((), 3).get(3, [])
        at, G, eq = {m: i for i, m in enumerate(W)}, self.G, []
        step = [{int(i): [int(j) for j in np.flatnonzero(G.E[k][:, i])] for i in N} for a in G.simple for k in [tuple(np.round(np.asarray(a) * 720).astype(int).tolist())]]
        back = [{j: i for i, js in e.items() for j in js} for e in step]
        for e in back:                                                   # the field j of a term is replaced by the i with E i = j:  sum over terms = 0
            rows = defaultdict(Counter)
            for m, n in at.items():
                for x in set(m):
                    if x in e:
                        r = list(m)
                        k = r.count(x)
                        r.remove(x)
                        rows[tuple(sorted([*r, e[x]]))][n] += k
            eq += list(rows.values())
        I, J = [], []
        for r in eq:
            k = list(r)
            I += k[:-1]
            J += k[1:]
        nc, lab = connected_components(coo_matrix((np.ones(len(I)), (I, J)), shape=(len(W),) * 2), directed=False)
        c = np.zeros(len(W))
        self.odd = []
        for q in range(nc):
            k = np.flatnonzero(lab == q)
            p = {int(x): i for i, x in enumerate(k)}
            A = [r for r in eq if next(iter(r)) in p]
            B = np.zeros((max(len(A), 1), len(k)))
            for i, r in enumerate(A):
                for x, v in r.items():
                    B[i, p[x]] = v
            _, s, v = np.linalg.svd(B)
            v = v[int((s > 1e-9).sum()):]
            if len(v) != 1:
                self.odd.append((len(k), len(v)))
                if not len(v):
                    continue
            c[k] = v[0] / np.abs(v[0]).max()
        self.W, self.c, self.inv = W, c, nc
        self.sizes = sorted({round(abs(float(x)), 3) for x in c})

    def solve(self, on, seed=0, tries=20, off=()):
        """points with D = F = 0 on the fields on (minus off): list of (violation, z)"""
        from scipy.optimize import least_squares
        G, M = self.G, self.M
        on = np.array([i for i in on if i not in set(off)])
        n, p = len(on), {int(x): i for i, x in enumerate(on)}
        T = np.array([q for m in G.E.values() if (q := m[np.ix_(on, on)]).any()]).reshape(-1, n, n)
        H, want = G.U @ M.P[on].T, -G.U @ G.anom / 12
        F = defaultdict(list)                                            # F of every neutral field: terms with the other two on
        for m, c in zip(self.W, self.c, strict=True):
            for x in set(m):
                r = list(m)
                r.remove(x)
                if c and r[0] in p and r[1] in p:
                    F[x].append((p[r[0]], p[r[1]], c * m.count(x)))
        L = [(k, *t) for k, x in enumerate(sorted(F)) for t in F[x]]
        a, b, d, w = (np.array([t[i] for t in L]) for i in range(4)) if L else (np.zeros(0, int),) * 4
        nf = len(F)

        def parts(x):
            z = x[:n] + 1j * x[n:]
            f = np.zeros(nf, complex)
            np.add.at(f, a, w * z[b] * z[d])
            q = (T @ z) @ z.conj()
            return z, f, q

        def res(x):
            z, f, q = parts(x)
            return np.r_[H @ np.abs(z)**2 - want, q.real, q.imag, f.real, f.imag]

        def jac(x):
            z, _, _ = parts(x)
            A_, B_ = np.einsum("tij,i->tj", T, z.conj()), T @ z
            A, B = A_ + B_, 1j * (A_ - B_)
            K = np.zeros((nf, n), complex)
            np.add.at(K, (a, b), w * z[d])
            np.add.at(K, (a, d), w * z[b])
            return np.vstack([np.c_[2 * H * z.real, 2 * H * z.imag], np.c_[A.real, B.real], np.c_[A.imag, B.imag], np.c_[K.real, -K.imag], np.c_[K.imag, K.real]])
        out = []
        for t in range(tries):
            g = np.random.default_rng(1000 * seed + t)
            try:
                q = least_squares(res, jac=jac, x0=g.normal(size=2 * n) * g.choice([.2, .5, 1.]), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=400)
            except np.linalg.LinAlgError:
                continue
            z = np.zeros(len(M.P), complex)
            z[on] = q.x[:n] + 1j * q.x[n:]
            out.append((2 * q.cost, z))
        return sorted(out, key=lambda t: t[0])


def zero(D, n, name_, tries=12, off="", most=3):
    """cubic F = 0 and D = 0 for the whole group in one string: forces left and those that act on ordinary matter"""
    from core_forces import acting
    n, nm, t0 = int(n), name_.replace("_", " "), time.time()
    M = get(json.load(open(D / "readings.json"))[n])
    M.top = {int(M.at["Hu-"][h]) for _, _, h in M.cubic(M.at["Q+"], M.at["u"], M.at["Hu-"])}
    _, b = route(Case(M, n, D), ROUTES[nm], 40)
    Z = Zero(M)
    print("cubic terms of the neutral fields", len(Z.W), "invariants", Z.inv, "sizes of the coefficients", Z.sizes, "not unique", Z.odd[:5], round(time.time() - t0), "s", flush=True)
    seen, out = set(), []
    for x, s, _j, _, _ in b:
        on = [int(i) for i in M.at["N"] if not s.off[i]]
        if x or tuple(on) in seen or len(seen) >= int(most):
            continue
        seen.add(tuple(on))
        for v, z in Z.solve(on, tries=int(tries), off=[int(i) for i in off.split(",") if i]):
            k = None
            if v < 1e-20:
                k, K, gen = M.G.left(z) if hasattr(M, "G") else Z.G.left(z)
                k = k, acting(M, Z.G, K, gen)
                out.append({"charges": s.c.tolist(), "orders": s.N.tolist(), "z": [[i, float(z[i].real), float(z[i].imag)] for i in on if abs(z[i]) > 1e-7], "forces left, ours and all on matter": k})
            print(nm, "fields", len(on), "violation", f"{v:.1e}", "values above 1e-6:", int((np.abs(z) > 1e-6).sum()), "sum of X", round(float((np.abs(z)**2).sum()), 2), "forces left, (ours, all) on matter", k, round(time.time() - t0), "s", flush=True)
    json.dump(out, open(D / f"zero_{n}_{name_}.json", "w"), default=int)


def bare(D, n, top=3):
    """one string without any protecting symmetry and without keeping the forces that bind the fractions whole: D = 0 and cubic F = 0 with every neutral field, what is left, orders"""
    from core_forces import acting
    from sixth_susy_vacuum import Vac
    n, top = int(n), int(top)
    r = json.load(open(D / "readings.json"))[n]
    M = get(r)
    M.top = {int(M.at["Hu-"][h]) for _, _, h in M.cubic(M.at["Q+"], M.at["u"], M.at["Hu-"])}
    s = Sym(M, [np.zeros(len(M.P), int)], [2])
    j, v = s.verdict(), Vac(M)
    v.prepare()
    print(n, r["tag"], r["small"], r["groups"], "loose", r["loose"], "neutral", len(M.at["N"]), "on", sum(len(v.kinds[i]) for i in v.i), whole(M, v), flush=True)
    Z = Zero(M)
    for e, z in Z.solve(M.at["N"], tries=3):
        if e < 1e-20:
            k, K, gen = Z.G.left(z)
            print("   D and cubic F", f"{e:.0e}", "forces left", k, "ours, and all on matter", acting(M, Z.G, K, gen), flush=True)
        else:
            print("   D and cubic F: violation", f"{e:.1e}")
    print("   pairs, never heavy", lost(v, s), j)
    T = terms(M, sorted(i for q in v.i for i in v.kinds[q]), top)
    for hu in sorted(M.top):
        m, N = matter(M, s, T, hu), fall(M, T, top, hu)
        print("   H_u", hu, m, {f"{a} {y:g}": dict(Counter(c)) for (a, y), c in N.items()}, weighed(N, 5 / 3), flush=True)


if __name__ == "__main__":
    a = sys.argv[2:]
    if sys.argv[1] == "build":
        build(Path(a[0]))
    else:
        globals()[sys.argv[1]](Path(a[0]), *a[1:])
