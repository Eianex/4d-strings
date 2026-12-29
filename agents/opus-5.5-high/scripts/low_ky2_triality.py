# ruff: noqa: E501, E741
r"""Exact gauge symmetries of order 3 that act on the known matter as baryon triality, for the strings with low k_Y  (task low-ky-2, steps 1 and 2)

Charges mod 3, up to hypercharge:  Q 0, u -1, d 1, L -1, e -1, H_u 1, H_d -1, neutrino 0.  Then (L H_u)^2, all quark and lepton masses and mu are allowed, and udd, QQQL, uude (and any change of baryon number that is not a multiple of 3) are forbidden to all orders.
It is the only order-3 charge, equal for the three families, with the three mass terms, (L H_u)^2 allowed and udd forbidden (see alone()).
A homomorphism h from the charge lattice cut by Y = 0 (roots of colour and weak sent to 0) to Z/3.  Conditions, by counting, for every charge k: fields with k minus mirrors with -k = 3 for the known matter (doublets: L and H_d are alike), 0 otherwise.  Then D = 0 with fields of charge 0 only.
Run: python low_ky2_triality.py TAG PASS.json OUT.json [KMAX] [MOST]
"""
import json
import sys
import time

import numpy as np
from asym_planes_scan import basis
from low_ky_pass import left
from sixth_lattices_tests import model
from sixth_susy_flat import mirrors
from sixth_susy_parity import Even, species
from sixth_susy_vacuum import key

B3 = {("(3,2)", 1.): (0, 3), ("(3,1)", 4.): (1, -3), ("(3,1)", -2.): (2, -3), ("(1,2)", 3.): (1, -3), ("(1,1)", 6.): (2, 3)}   # charge of the field listed by species() (u, d, L as mirrors), net number
SM = {"Q+": 0, "Q-": 0, "u": 2, "d": 1, "e": 2, "L+": 2, "L-": 2, "Hu+": 1, "Hu-": 1, "~Q+": 0, "~Q-": 0, "~u": 1, "~d": 2, "~e": 1, "N": 0}


def alone():
    """Order-3 charges (m, l): Q 0, u -m, d m, H_u m, H_d -m, L l, e m - l, with 2 l + 2 m = 0 and udd forbidden."""
    return [(m, l) for m in range(3) for l in range(3) if (2 * l + 2 * m) % 3 == 0 and (-m + 2 * m) % 3]


def lattice(M, mod=3):
    """Integer coordinates (fields x rank - 1) on the part of the charge lattice with Y = 0, after a unimodular change of basis; roots of colour and weak in the same coordinates."""
    S = np.vstack([M.c, M.w])
    E = basis(np.vstack([M.P, S]))
    inv = np.linalg.pinv(E)
    X, R = np.round(M.P @ inv).astype(int), np.round(S @ inv).astype(int)
    assert max(np.abs(M.P @ inv - X).max(), np.abs(S @ inv - R).max()) < 1e-4
    y = E @ M.Y
    den = next(d for d in range(1, 4000) if np.abs(d * y - np.round(d * y)).max() < 1e-4 * min(1, d / 50))
    y = np.round(den * y).astype(int)
    U = np.eye(len(E), dtype=object)                                    # new basis rows U E; y -> U y
    y = y.astype(object)
    while (y != 0).sum() > 1:
        p = min((i for i in range(len(y)) if y[i]), key=lambda i: abs(y[i]))
        for i in range(len(y)):
            if i != p and y[i]:
                q = y[i] // y[p]
                y[i] -= q * y[p]
                U[i] -= q * U[p]
    p = next(i for i in range(len(y)) if y[i])
    Ui = np.round(np.linalg.inv(U.astype(float))).astype(int)
    assert (Ui @ U.astype(int) == np.eye(len(E), dtype=int)).all()
    keep = [i for i in range(len(E)) if i != p]
    assert not (R @ Ui)[:, p].any()
    return (X @ Ui)[:, keep] % mod, (R @ Ui)[:, keep] % mod


class Affine:
    """Solutions z in F3^r of a set of linear equations, kept reduced."""

    def __init__(self, r, rows=None):
        self.r, self.rows = r, rows or []                              # (pivot, row, value)

    def reduce(self, a, b):
        a, b = a.copy(), b
        for p, x, v in self.rows:
            if a[p]:
                b = (b - a[p] * v) % 3
                a = (a - a[p] * x) % 3
        return a, b

    def add(self, a, b):
        """New space with a.z = b, or None."""
        a, b = self.reduce(a, b)
        if not a.any():
            return self if b == 0 else None
        p = int(np.flatnonzero(a)[0])
        if a[p] == 2:
            a, b = 2 * a % 3, 2 * b % 3
        rows = [(q, (x - x[p] * a) % 3, (v - x[p] * b) % 3) if x[p] else (q, x, v) for q, x, v in self.rows]
        return Affine(self.r, [*rows, (p, a, b)])

    def all(self):
        """Special solution and kernel."""
        z = np.zeros(self.r, int)
        for p, _, v in self.rows:
            z[p] = v
        piv = {p for p, *_ in self.rows}
        K = []
        for c in range(self.r):
            if c not in piv:
                k = np.zeros(self.r, int)
                k[c] = 1
                for p, x, _ in self.rows:
                    k[p] = -x[c] % 3
                K.append(k)
        return z, np.array(K, int).reshape(-1, self.r)


def trialities(M, chunk=3**9, limit=3e7):
    """All h (rows), with t = charge mod 3 of every field relative to one net Q; None if the search would be larger than limit."""
    X, R = lattice(M)
    y6 = np.round(6 * M.P @ M.Y, 3)
    S = species(M)
    q0 = S[[s[:2] for s in S].index(("(3,2)", 1.))][2][0]
    whole = np.abs(y6 - np.round(y6)) < 2e-2
    W = X.copy()                                                       # t(f) = W(f).h ; fractional charges keep h(f), only their balance counts
    W[whole] = (X[whole] - np.round(y6[whole]).astype(int)[:, None] * X[q0]) % 3
    A = Affine(X.shape[1])
    for r in R:
        A = A.add(r, 0)
    ref = [A]
    S = [(*s, *B3.get(s[:2], (0, 0))) for s in S]
    known = sorted([s for s in S if s[:2] in B3], key=lambda s: len(s[2]) + len(s[3]))
    # known matter without mirrors: all fields have the charge asked
    for _, _, I, J, k, n in known:
        a, b = (I, J) if n > 0 else (J, I)
        c = k if n > 0 else -k % 3
        if len(b) == 0:
            for f in a:
                ref = [z for r in ref if (z := r.add(W[f], c))]
    if not ref:
        return W, np.zeros((0, X.shape[1]), int), 0
    # branch on the values of the fields of the smallest species with mirrors, until the rest can be listed

    def count_ok(A, s):
        nm, y, I, J, k, n = s
        cnt, free = np.zeros(3, int), 0
        for f, sg in [(f, 1) for f in I] + [(f, -1) for f in J]:
            a, b = A.reduce(W[f], 0)
            if a.any():
                free += 1
            else:
                cnt[(-b if sg > 0 else b) % 3] += sg                    # z.a = 0 -> t = -b
        need = np.array([n if j == k else 0 for j in range(3)]) - cnt
        return np.abs(need).sum() <= free
    out, seen, work = [], set(), 0

    def full(A):
        nonlocal work
        z, K = A.all()
        d = len(K)
        work += 3**d
        if work > limit:
            raise MemoryError
        for s in range(0, 3**d, chunk):
            m = np.arange(s, min(s + chunk, 3**d))
            B = (m[:, None] // 3 ** np.arange(d)) % 3 if d else np.zeros((1, 0), int)
            Z = (z + B @ K) % 3
            ok = np.ones(len(Z), bool)
            for _, _, I, J, k, n in S:
                i = np.flatnonzero(ok)
                if not len(i):
                    break
                ti = np.rint(Z[i].astype(np.float32) @ W[I].T.astype(np.float32)).astype(int) % 3 if len(I) else np.zeros((len(i), 0), int)
                tj = -np.rint(Z[i].astype(np.float32) @ W[J].T.astype(np.float32)).astype(int) % 3 if len(J) else np.zeros((len(i), 0), int)
                g = np.ones(len(i), bool)
                for j in range(3):
                    g &= (ti == j).sum(1) - (tj == j).sum(1) == (n if j == k else 0)
                ok[i[~g]] = False
            out.extend(Z[ok])
    todo = [f for s in known if len(s[2]) and len(s[3]) for f in (*s[2], *s[3])]

    def rec(A, i):
        d = A.r - len(A.rows)
        while i < len(todo) and not A.reduce(W[todo[i]], 0)[0].any():
            i += 1
        if i == len(todo) or d <= 9:
            k = json.dumps([(p, x.tolist(), int(v)) for p, x, v in sorted(A.rows, key=lambda t: t[0])])
            if k not in seen:
                seen.add(k)
                full(A)
            return
        for v in range(3):
            B = A.add(W[todo[i]], v)
            if B and all(count_ok(B, s) for s in known):
                rec(B, i + 1)
    for A in ref:
        rec(A, 0)
    return W, np.array(out, int).reshape(-1, X.shape[1]), work


def pairs(v, t, mod=3):
    """[(name, 6Y, pairs, never massive)] class by class; the light Higgs pair is left out."""
    out = []
    for nm, y, I, J in mirrors(v.M):
        n = lost = 0
        for k in range(mod):
            A, B = I[t[I] == k], J[t[J] == -k % mod]
            m = min(len(A), len(B))
            n, lost = n + m, lost + m - v.match(v.table(A, B))
        if (nm, y) == ("(1,2)", 3.):
            n, lost = n - 1, max(lost - 1, 0)
        if nm == "(1,2)" and y == 0:
            n, lost = n / 2, lost / 2
        if n:
            out.append((nm, float(y), n, lost))
    return out


def majorana(v, t):
    """Largest rank of (L H_u)^2 with one kind of H_u."""
    M, P = v.M, v.M.P
    pick = lambda k: M.at[k][t[M.at[k]] == SM[k]]                       # noqa: E731
    S = np.vstack([M.c, M.w])
    o = np.eye(P.shape[1]) - np.linalg.pinv(S) @ S
    L, H = pick("L-"), pick("Hu-")
    return max([int(v.match(np.array([[v.ok((P[x] + P[y] + 2 * P[h]) @ o) for y in L] for x in L]))) for h in {key(P[i] @ o): i for i in H}.values()], default=0)


def cubic(M, t):
    from sixth_susy_yukawa import ranks
    a, out = M.at, {}
    for n, (A, B, H) in {"up": ("Q+", "u", "Hu-"), "down": ("Q-", "d", "L+"), "lepton": ("e", "L-", "L+")}.items():
        A, B, H = (a[k][t[a[k]] == SM[k]] for k in (A, B, H))
        T = M.cubic(A, B, H)
        out[n] = [int(x) for x in ranks(T, len(A), len(B), len(H))[:3]]
    return out


def study(tag, o, most=300, conf=()):
    M = model(tag, o | {"y": np.array(o["y"]), "V": tuple(o["V"])})
    W, Z, work = trialities(M)
    N, seen, todo = M.at["N"], set(), []
    known = np.concatenate([M.at[k] for k in ("Q+", "u", "d", "L+", "e", "Hu-")])
    for z in Z:
        t = W @ z % 3
        k = (tuple((t[N] == 0).tolist()), tuple(t[known].tolist()))
        if k not in seen:
            seen.add(k)
            todo.append((int((t[N] == 0).sum()), t, z))
    todo.sort(key=lambda x: -x[0])
    out, no, tried = [], 0, 0
    bad = []                                                          # sets of neutral fields already without D = 0: subsets fail too
    for n, t, z in todo[:most]:
        tried += 1
        on = frozenset(N[t[N] == 0].tolist())
        if any(on <= b for b in bad):
            no += 1
            continue
        v = Even(M, t != 0, conf)
        if not len(v.p) or not v.solvable():
            bad.append(on)
            no += 1
            continue
        v.prepare()
        p = pairs(v, t)
        u = left(v)
        out.append({"z": z.tolist(), "neutral with charge 0": n, "on": int(sum(len(v.kinds[i]) for i in v.i)), "without mass": float(sum(x[3] for x in p)), "U(1) left": u[0], "on known matter": u[1], "Majorana": majorana(v, t), "cubic": cubic(M, t), "pairs": p})
    return M, W, {"trialities": len(Z), "different": len(todo), "tried": tried, "no D = 0": no, "models": out}


if __name__ == "__main__":
    print("order-3 charges with Majorana masses and without udd: (m, l) =", alone(), flush=True)
    res, kmax, most = [], float(sys.argv[4]) if len(sys.argv) > 4 else 2., int(sys.argv[5]) if len(sys.argv) > 5 else 300
    for o in json.load(open(sys.argv[2])):
        if not o["D = 0"] or o["kY"] > kmax or not o["quarks massive"][0]:
            continue
        t0 = time.time()
        try:
            _, _, r = study(sys.argv[1], o, most)
        except MemoryError:
            print(round(o["kY"], 4), o["V"], "too many", flush=True)
            res.append({k: o[k] for k in ("V", "c", "w", "kY", "y", "free", "hidden")} | {"too many": True})
            continue
        r = {k: o[k] for k in ("V", "c", "w", "kY", "y", "free", "hidden", "never massive")} | r
        res.append(r)
        json.dump(res, open(sys.argv[3], "w"), separators=(",", ":"))
        g = sorted(r["models"], key=lambda m: (m["without mass"], m["on known matter"], -m["Majorana"], -m["cubic"]["up"][0]))
        print(round(o["kY"], 4), o["V"], o["w"], o["hidden"], *[f"{k} {r[k]}" for k in ("trialities", "different", "tried", "no D = 0")], round(time.time() - t0), "s", [(m["on"], m["without mass"], m["U(1) left"], m["on known matter"], m["Majorana"], [c[:2] for c in m["cubic"].values()]) for m in g[:3]], flush=True)
