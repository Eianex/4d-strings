# ruff: noqa: E501, E741
r"""Exact gauge symmetries of order 3 that keep the proton stable, complete list for one string  (task sixth-susy, step 3)

A symmetry is an element z in F3^r of the torus on the lattice of all massless charges that commutes with colour and weak.  Q has charge 0 (this fixes the part along hypercharge), u = a, d = b, L = l, H_u = -a, H_d = -b, e = b - l.
Kept: Q Q Q L (l) and u u d e (2 a + 2 b - l) forbidden.  With a = -b: (b, l) = (1, -1) is baryon triality, which forbids u d d too.  Every symmetry is then combined with every matter parity of sixth_susy_parity.py (u d d, Q L d, L L e, L H_u forbidden): joint classes of order 6 must balance.
Counting: fields minus mirrors of opposite charge = 3 for the family charge, 0 for the others, at least one pair H_u, H_d.  Then D = 0 and masses of all extra pairs to all orders with invariant neutral fields only.
Run: python FILE E8_OR_E6 VACUUM.json OUT.json
"""
import json
import sys
import time

import numpy as np
from sixth_susy_parity import coordinates, parities, species
from sixth_susy_signs import Cocycle
from sixth_susy_vacuum import Vac, forces
from sixth_susy_yukawa import Model, ranks


def kernel(A, r, p=3):
    A, piv, k = A.copy() % p, [], 0
    for c in range(r):
        i = next((i for i in range(k, len(A)) if A[i, c]), None)
        if i is None:
            continue
        A[[k, i]] = A[[i, k]]
        A[k] = A[k] * pow(int(A[k, c]), -1, p) % p
        for j in range(len(A)):
            if j != k and A[j, c]:
                A[j] = (A[j] - A[j, c] * A[k]) % p
        piv.append(c)
        k += 1
        if k == len(A):
            break
    out = []
    for c in [c for c in range(r) if c not in piv]:
        z = np.zeros(r, int)
        z[c] = 1
        for i, q in enumerate(piv):
            z[q] = -A[i, c] % p
        out.append(z)
    return np.array(out).reshape(-1, r)


PATTERNS = [(a, b, l) for a in range(3) for b in range(3) for l in range(3) if l and (2 * a + 2 * b - l) % 3]


def symmetries(M, chunk=3**9):
    """[(pattern, z)], coordinates mod 3."""
    E, f = coordinates(M.P, np.vstack([M.c, M.w]))
    X, r = f(M.P) % 3, len(E)
    K = kernel(f(np.vstack([M.c, M.w])) % 3, r)
    n, S, out = len(K), species(M), []
    KX = (K @ X.T % 3).astype(np.float32)
    pw = 3 ** np.arange(n)
    S = sorted(S, key=lambda s: s[0] != "(3,2)")

    def count(B, I, J):
        """net number of charge t = 0, 1, 2."""
        p, q = np.rint(B @ KX[:, I]).astype(int) % 3, np.rint(B @ KX[:, J]).astype(int) % 3
        return np.stack([(p == t).sum(1) - (q == -t % 3).sum(1) for t in range(3)], 1)
    for s in range(0, 3**n, chunk):
        m = np.arange(s, min(s + chunk, 3**n))
        B = ((m[:, None] // pw) % 3).astype(np.float32)
        ok = [np.ones(len(m), bool) for _ in PATTERNS]
        for nm, y, I, J in S:
            i = np.flatnonzero(np.any(ok, 0))
            if not len(i):
                break
            c = np.zeros((len(m), 3), int)
            c[i] = count(B[i], I, J)
            for t, (a, b, l) in enumerate(PATTERNS):
                w = np.zeros(3, int)
                if (nm, y) == ("(3,2)", 1.):
                    w[0] = 3
                elif (nm, y) == ("(3,1)", 4.):                          # fields = ~u, mirrors = u
                    w[-a % 3] = -3
                elif (nm, y) == ("(3,1)", -2.):
                    w[-b % 3] = -3
                elif (nm, y) == ("(1,1)", 6.):
                    w[(b - l) % 3] = 3
                elif (nm, y) == ("(1,2)", 3.):                          # fields = H_u, mirrors = L, H_d
                    w[-l % 3] = -3
                if (nm, y) == ("(1,2)", 3.):
                    if (a - b) % 3 and (a + b) % 3:                      # mu forbidden: one light pair is not balanced
                        w[-a % 3] += 1
                        w[b] -= 1
                    elif (a + b) % 3:
                        w[-a % 3] += 1
                        w[b] -= 1
                    ok[t][i] &= (np.rint(B[i] @ KX[:, I]).astype(int) % 3 == -a % 3).any(1) & ((np.rint(B[i] @ KX[:, J]).astype(int) % 3 == -b % 3).sum(1) > (3 if (l + b) % 3 == 0 else 0))
                ok[t][i] &= (c[i] == w).all(1)
        for t, k in enumerate(ok):
            for i in np.flatnonzero(k):
                out.append((PATTERNS[t], B[i].astype(int) @ K % 3))
    return E, X, out


class Invariant(Vac):
    def __init__(self, M, ch, confined=()):
        at = M.at["N"]
        M.at["N"] = at[ch[at] == 0]
        try:
            super().__init__(M, confined)
        finally:
            M.at["N"] = at


def mirrors(M):
    y6 = 6 * M.P @ M.Y
    a, b = np.round(M.P @ M.c.T), np.round(M.P @ M.w[0])
    for nm, y, I, J in species(M):
        if nm in ("(1,2)", "(3,2)"):
            J = np.flatnonzero((np.abs(y6 + y) < .02) & (b == -1) & (a == ((-1, 0) if nm == "(3,2)" else (0, 0))).all(1))
        yield nm, y, I, J


def charges(pat):
    """Charge mod 6 of the families and of the light Higgs pair: 3 (parity) + 2 (triality)."""
    a, b, l = pat
    f = lambda o, t: (3 * o + 2 * t) % 6                               # noqa: E731
    return {("(3,2)", 1.): f(1, 0), ("(3,1)", 4.): f(1, a), ("(3,1)", -2.): f(1, b), ("(1,2)", 3.): f(1, l), ("(1,1)", 6.): f(1, b - l), "Hu": f(0, -a), "Hd": f(0, -b)}


def balanced(M, ch, q, S):
    for nm, y, I, J in S:
        n = np.bincount(ch[I], minlength=6)
        m = np.bincount(-ch[J] % 6, minlength=6)
        w = np.zeros(6, int)
        if (nm, y) in q:
            k = q[nm, y]
            if nm in ("(3,2)", "(1,1)"):
                w[k] = 3
            else:
                w[-k % 6] = -3
        if (nm, y) == ("(1,2)", 3.):
            w[q["Hu"]] += 1
            w[-q["Hd"] % 6] -= 1
            if not n[q["Hu"]] or m[-q["Hd"] % 6] < 1 + 3 * (q["Hd"] == q[nm, y]):
                return False
        if (n - m != w).any():
            return False
    return True


def joint(M, X2, Z2, X3, S3):
    """[(pattern, z2, z3, charge mod 6)], one for every charge of all fields."""
    S, out, seen = list(mirrors(M)), [], set()
    C2 = {tuple((X2 @ z % 2).tolist()): z for z in Z2}
    C3 = {(p, tuple((X3 @ z % 3).tolist())): z for p, z in S3}
    for c2, z2 in C2.items():
        for (p, c3), z3 in C3.items():
            ch = (3 * np.array(c2) + 2 * np.array(c3)) % 6
            if balanced(M, ch, charges(p), S) and (p, tuple(ch.tolist())) not in seen:
                seen.add((p, tuple(ch.tolist())))
                out.append((p, z2, z3, ch))
    return out


def pairs(v, ch, light=1):
    """Pairs beyond the families never massive with invariant fields."""
    out = []
    for nm, y, I, J in mirrors(v.M):
        n = lost = 0
        for t in range(6):
            A, B = I[ch[I] == t], J[ch[J] == -t % 6]
            k = min(len(A), len(B))
            n, lost = n + k, lost + k - v.match(v.table(A, B))
        if (nm, y) == ("(1,2)", 3.):
            n, lost = n - light, max(lost - light, 0)
        out.append((nm, float(y), int(n), int(lost)))
    return out


def first(M, ch, q, C):
    """Ranks of the three-field matrices of the light classes with exact signs, generic Higgs."""
    a, out = M.at, {}
    fam = {"Q": q["(3,2)", 1.], "u": q["(3,1)", 4.], "d": q["(3,1)", -2.], "L": q["(1,2)", 3.], "e": q["(1,1)", 6.]}
    for n, (A, B, H, x, y, h) in {"up": ("Q+", "u", "Hu-", "Q", "u", "Hu"), "down": ("Q-", "d", "L+", "Q", "d", "Hd"), "lepton": ("e", "L-", "L+", "e", "L", "Hd")}.items():
        A, B, H = a[A][ch[a[A]] == fam[x]], a[B][ch[a[B]] == fam[y]], a[H][ch[a[H]] == q[h]]
        t = M.cubic(A, B, H)
        s = C.cubic(A[[i[0] for i in t]], B[[i[1] for i in t]], H[[i[2] for i in t]]) if t else None
        out[n] = ranks(t, len(A), len(B), len(H), s)
    return out


def study(M, conf, kY, most=300):
    _, X3, S3 = symmetries(M)
    out = {"symmetries of order 3": len(S3), "patterns": sorted({p for p, _ in S3}), "joint": 0, "models": []}
    if not S3:
        return out
    _, X2, Z2 = parities(M)
    J = joint(M, X2, Z2, X3, S3)
    out |= {"parities": len(Z2), "joint": len(J)}
    N, C = M.at["N"], None
    J.sort(key=lambda t: -(t[3][N] == 0).sum())
    for pat, z2, z3, ch in J[:most]:
        v = Invariant(M, ch, conf)
        if not len(v.p) or not v.solvable():
            continue
        v.prepare()
        C = C or Cocycle(M)
        q = charges(pat)
        p = pairs(v, ch, int((q["Hu"] + q["Hd"]) % 6 == 0))
        out["models"].append({"pattern": pat, "z2": z2.tolist(), "z3": z3.tolist(), "neutral": int((ch[N] == 0).sum()), "on": len(v.i), "never massive": sum(x[3] for x in p), "pairs": p, "ranks": first(M, ch, q, C), "forces": forces(kY, p, grid=np.arange(1, 30, 1.))})
    return out


if __name__ == "__main__":
    t0, res = time.time(), []
    D = [o for o in json.load(open(sys.argv[2])) if o.get("D = 0") and o["forces"]["range"]]
    for n, o in enumerate(D):
        M = Model(sys.argv[1], o["V"], o["c"], o["w"], o["Y"])
        r = study(M, o["confining"], o["kY"])
        res.append({k: o[k] for k in ("V", "c", "w", "kY", "Y", "algebra", "charges", "confining", "cubic")} | r)
        print(n, len(D), o["V"], o["kY"], "order 3:", r["symmetries of order 3"], r["patterns"], "joint", r["joint"], "D = 0", len(r["models"]), sorted({(m["never massive"], *(m["ranks"][k][0] for k in ("up", "down", "lepton")), bool(m["forces"]["range"])) for m in r["models"]})[:6], round(time.time() - t0), "s", flush=True)
        json.dump(res, open(sys.argv[3], "w"))
