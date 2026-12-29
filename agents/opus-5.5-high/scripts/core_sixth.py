# ruff: noqa: E501, E741
r"""CORE-44: what the 1/6 of the third step is in M52, turn (7,1,2)/6  (report core-sixth.md)

  tower     right states of every class by energy, spin and origin, with the superstring projection; M52 and M50; and the turn (1,1,2)/6 of M30 for contrast
  levels    physical states (both sides, all projections) by class and energy up to 1/2: spins, number, left origin; first massive level with its forces
  charge    the vector z with 6 z.P = class mod 6; charge lattice of the massless states against the full one
  readings  the two places of M52 with three families: known fields by class, 1/6 scalars, neutral scalars by class, extra matter
  cubic     every fermion fermion scalar term with a 1/6 scalar, oscillators included; the others by class
  proton    four-fermion contacts by class, by all charges, and by charges + inner momenta
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_sixth.py <part>
"""
import itertools
import sys
from collections import Counter
from fractions import Fraction as Q

import core_nine as C
import numpy as np

TOL = 1e-6
SPIN = {0: "0", Q(1, 2): "1/2", 1: "1"}


def rights(S, k, top):
    """(boson, r, energy, oscillator energy, phase of the oscillators, number) with energy <= top"""
    d, out = S.d(k), []
    z = np.array(list(itertools.product(range(-3, 4), repeat=4)), float) - np.round(k * S.v)
    for bos in (True, False):
        L = z if bos else z + .5
        L = L[np.round(z.sum(1)) % 2 == (1 if bos else 0)] + k * S.v
        for r in L[(L * L).sum(1) <= 2 * float(top + Q(1, 2) - d) + TOL]:
            e = Q(float(r @ r / 2)).limit_denominator(2 * S.N**2) - Q(1, 2) + d
            for (o, p), m in S.osc(k, -1).items():
                if e + o <= top:
                    out.append((bos, r, e + o, o, p, m))
    return out


def level(S, k, E):
    """physical states of class k at energy E on both sides (no inner momentum): (boson, r, P, number, left oscillator energy, right oscillator energy)"""
    N, out, d = S.N, [], S.d(k)
    chi = np.array([S.chi(k, b) for b in range(N)], float)
    mult = (np.exp(2j * np.pi * np.outer(np.arange(N), np.arange(N)) / N) @ chi).real / N
    left = list(S.osc(k, 1).items()) + ([((Q(1), 0), 16)] if k == 0 else [])
    for bos, r, e, oR, pr, mr in rights(S, k, E):
        if e != E:
            continue
        for (o, pl), ml in left:
            n = 2 * (E + 1 - d - o)
            if n < 0:
                continue
            P = S.vectors(k, n)
            if not len(P):
                continue
            ph = N * (P @ S.V.ravel() - r @ S.v - k * S.V2 / 2) + pl + pr
            x = np.round(ph).astype(int)
            assert np.abs(ph - x).max() < 1e-5
            for p, y in zip(P, mult[x % N], strict=True):
                if y > TOL:
                    assert abs(y - round(y)) < TOL
                    out.append((bos, r, p, round(y) * ml * mr, o, oR))
    return out


class Turn(C.String):
    """only the right side matters: the turn (1,1,2)/6 of M30 (supersymmetric)"""
    def __init__(self):
        self.name, self.N, self.turn = "susy", 6, (1, 1, -2)
        self.v = np.array([0, 1, 1, -2]) / 6


def tower():
    for S in (C.String("six"), C.String("M50"), Turn()):
        print(f"\n== turn {S.turn}/{S.N}")
        for k in range(S.N):
            c = Counter()
            for bos, r, e, o, _p, m in rights(S, k, Q(1, 2)):
                c[e, "NS" if bos else "R", round(2 * float(r[0])) / 2, str(o)] += m
            print(f"   class {k}: " + "; ".join(f"E {e}: {n} x {s} helicity {h:g} (oscillator {o})" for (e, s, h, o), n in sorted(c.items(), key=str)))


def spins(c):
    """counter helicity -> number, into massive spins"""
    out, c = {}, Counter(c)
    for h in sorted({abs(x) for x in c}, reverse=True):
        n = c[h] if h else c[0]
        if n:
            out[h] = n
            for j in np.arange(-h, h + 1):
                c[j] -= n
    assert not any(c.values()), c
    return out


def levels():
    for name in ("six", "M50"):
        S = C.String(name)
        vec, _, _ = C.matter(S)
        print(f"\n== {S.name}: physical states without inner momentum, by class and energy E (mass = 2 sqrt(E) M_s)")
        for k in range(S.N // 2 + 1):
            for E in sorted({e for _, _, e, *_ in rights(S, k, Q(1, 2)) if e >= 0}):
                if k == 0 and E == 0:
                    continue
                st = level(S, k, E)
                if not st:
                    continue
                h, src = Counter(), Counter()
                for bos, r, _p, m, oL, oR in st:
                    h[round(2 * r[0]) / 2] += m
                    src["NS" if bos else "R", f"left osc {oL}", f"right osc {oR}"] += m
                text = f"helicities {dict(sorted(h.items()))}" if E == 0 else f"massive spins {({float(a): b for a, b in spins(h).items()})}"
                print(f"   class {k}, E = {E}, mass {2 * float(E)**.5:.3f}: {text}")
                for a, b in sorted(src.items()):
                    print("        ", *a, b)
                if E and k == 1 and E == Q(1, 6) or (name == "M50" and k == 3 and E == Q(1, 2)):
                    U, F = C.null(vec), [C.order(c) for c in C.simple(vec)]
                    F.sort(key=lambda c: (np.abs(c[0][:8]).max() < .1, -len(c)))
                    B = np.concatenate(F)
                    w = Counter()
                    rr = next(tuple(r) for b, r, *_ in st if b)
                    for _b, r, p, m, oL, _o in st:
                        x = np.round(B @ p).astype(int)
                        if tuple(r) == rr and (x >= 0).all():
                            w[tuple(map(int, x)), tuple((np.round(U @ p, 3) + 0.).tolist()), str(oL), round(float(p @ p), 4)] += m
                    print("         forces:", [len(f) + 1 for f in F], "dominant weights with one right state (weight, U(1), left oscillator, P^2):")
                    for a, b in sorted(w.items(), key=str):
                        print("            ", a, b)


def coords(P):
    """coordinates on simple roots of E8 + E8, times 6"""
    A = C.L8.S
    B = np.r_[np.c_[A, 0 * A], np.c_[0 * A, A]]
    x = 6 * P @ np.linalg.inv(B)
    assert np.abs(x - np.round(x)).max() < 1e-4
    return np.round(x).astype(int)


def rank_index(M):
    """rank and product of the diagonal of the integer row echelon form"""
    M = [list(map(int, r)) for r in np.unique(M, axis=0)]
    n, det, col, row = len(M[0]), 1, 0, 0
    while col < n and row < len(M):
        while True:
            nz = [i for i in range(row, len(M)) if M[i][col]]
            if len(nz) <= 1:
                break
            i = min(nz, key=lambda a: abs(M[a][col]))
            for j in nz:
                if j != i:
                    q = M[j][col] // M[i][col]
                    M[j] = [a - q * b for a, b in zip(M[j], M[i], strict=True)]
            M = M[:row] + sorted({tuple(r) for r in M[row:] if any(r)})
            M = [list(r) for r in M]
        if nz:
            M[row], M[nz[0]] = M[nz[0]], M[row]
            det *= abs(M[row][col])
            row += 1
        col += 1
    return row, det


def find_z(S):
    n = 6 * S.V.ravel()
    W = np.r_[C.R16, np.zeros((1, 16))]
    for a in itertools.product(range(len(W)), repeat=1):
        z = W[a[0]]
        if round(z @ n) % 6 == 1:
            return z
    raise ValueError


def charge():
    for name in ("six", "M50"):
        S = C.String(name)
        z = find_z(S)
        st = S.states()
        bad = sum(abs((6 * z @ p - k) / 6 - np.round((6 * z @ p - k) / 6)) > 1e-4 for k, _, _, p, *_ in st)
        print(f"\n== {S.name}: z = {z.tolist()}, z.z = {z @ z:g}; 6 z.P - class not a multiple of 6 for {bad} of {len(st)} massless entries")
        vec, fer, sca = C.matter(S)
        print("   z on the forces, 6 z.root mod 6:", sorted({int(np.round(6 * z @ p)) % 6 for p in vec}), "; so exp(2 pi i z.P) belongs to the centre of the forces")
        P = np.array([p for _, _, _, p, *_ in st])
        full = rank_index(np.r_[6 * np.eye(16, dtype=int), coords(S.V.reshape(1, 16))])
        print("   lattice of all charges (rank, volume x 6^16):", full, "; of the massless states:", rank_index(coords(P)), "; of the massless states of class 0:", rank_index(coords(np.array([p for k, _, _, p, *_ in st if k == 0]))))


FIELD = {**{v: k for k, v in C.SM.items()}}


def places(S):
    """the readings with exactly three net families and whole charges: (name, simple colour roots, weak root, hypercharge)"""
    vec, fer, sca = C.matter(S)
    W, ok = C.pool(S.V)
    out = {}
    for c, w, _a, _b, c1, c2, t in C.places(vec):
        if abs(C.count_q(fer, c1, c2, t)[0]) != 3:
            continue
        hit = np.nonzero((np.abs(W @ c1 - 1) < TOL) & (np.abs(W @ c2) < TOL) & (np.abs(W @ t - 1) < TOL) & ok)[0]
        for i in hit:
            y = W[i] - (2 * c1 + c2) / 3 - t / 2
            got, left = C.family(fer, c1, c2, t, y)
            if not left and set(got) == {3}:
                out.setdefault((c, w), []).append((c1, c2, t, y))
    return out, vec, fer, sca


def sign(fer, rd):
    """+1 if the left-handed net fields are Q, u, d, L, e as written in C.SM, -1 if they are the conjugates"""
    c1, c2, t, _ = rd
    return -1 if C.count_q(fer, c1, c2, t)[0] > 0 else 1                             # count_q counts the conjugate of C.SM's Q as positive


TR = {(0, 0): {(0, 0)}, (1, 0): {(1, 0), (-1, 1), (0, -1)}, (0, 1): {(0, 1), (1, -1), (-1, 0)}}


def member(P, rd, field, sg=1):
    """indices of all components of a field; field = (colour, colour, weak, 6Y)"""
    c1, c2, t, y = rd
    a = field if sg > 0 else C.CJ(field)
    w = np.round(np.c_[P @ c1, P @ c2, P @ t]).astype(int)
    col = np.zeros(len(P), bool)
    for m in TR[a[:2]]:
        col |= (w[:, 0] == m[0]) & (w[:, 1] == m[1])
    return np.nonzero(col & (np.abs(w[:, 2]) == a[2]) & (np.abs(6 * (P @ y) - a[3]) < 1e-3))[0]


SC = {"Hu or conj L": (0, 0, 1, 3), "Hd or L": (0, 0, 1, -3), "neutral": (0, 0, 0, 0), "like Q": (0, 1, 1, 1), "like conj Q": (1, 0, 1, -1), "like u": (1, 0, 0, -4), "like conj u": (0, 1, 0, 4),
      "like d": (1, 0, 0, 2), "like conj d": (0, 1, 0, -2), "like e": (0, 0, 0, 6), "like conj e": (0, 0, 0, -6)}


def readings():
    S = C.String("six")
    pl, vec, fer, sca = places(S)
    z = find_z(S)
    PF, mF, kF = np.array([p for _, _, p, _ in fer]), np.array([m for *_, m in fer]), np.array([k for k, *_ in fer])
    PS, mS, kS = np.array([p for _, _, p, _ in sca]), np.array([m for *_, m in sca]), np.array([k for k, *_ in sca])
    for (c, w), rds in pl.items():
        seen = Counter()
        for rd in rds:
            sg = sign(fer, rd)
            txt = []
            for n, a in FIELD.items():
                d = (a[0] + a[1]) * 2 + 1
                d = (3 if a[0] + a[1] else 1) * (a[2] + 1)
                i, j = member(PF, rd, a, sg), member(PF, rd, a, -sg)
                txt.append(f"{n}: " + " ".join(f"[{k}] {mF[i][kF[i] == k].sum() // d}-{mF[j][kF[j] == k].sum() // d}" for k in range(6) if (kF[i] == k).any() or (kF[j] == k).any()))
            s = []
            tot = 0
            for n, a in SC.items():
                d = (3 if a[0] + a[1] else 1) * (a[2] + 1)
                i = member(PS, rd, a, sg)
                tot += mS[i].sum()
                v = {k: int(mS[i][kS[i] == k].sum() // d) for k in range(6) if (kS[i] == k).any()}
                s.append(f"{n} {v}")
            seen["\n      fermions by class, field - mirror: " + "; ".join(txt) + "\n      scalars by class (class k and its antiparticle 6 - k): " + "; ".join(s) + f"\n      scalars outside these names: {mS.sum() - tot}"] += 1
        print(f"\n== colour in {c}, weak force {w}: {len(rds)} equivalent-looking hypercharges, {len(seen)} different tables")
        for t, n in seen.items():
            print(f"   {n} hypercharges:{t}")
    assert all(round(6 * z @ p - k) % 6 == 0 for k, _, p, _ in fer)


def cubic():
    """left-handed fermion x left-handed fermion x scalar: charges, inner momenta r and classes add up to zero"""
    for name in ("six", "M50"):
        S = C.String(name)
        key = lambda x, S=S: tuple(np.round(12 * S.N * np.asarray(x)).astype(int) + 0)  # noqa: E731
        vec, fer, _ = C.matter(S)
        sca = level_scalars(S)
        kinds = Counter()
        look, onlyP = {}, set()
        for k, r, p, oL, oR, _m in sca:
            look.setdefault((k, key(p), key(r[1:])), set()).add((oL, oR))
            onlyP.add((k, key(p)))
        c, cP = Counter(), Counter()
        fs = [(k, r[1:], p) for k, r, p, _ in fer]
        for a, b in itertools.combinations_with_replacement(range(len(fs)), 2):
            k = (-fs[a][0] - fs[b][0]) % S.N
            kp = key(-fs[a][2] - fs[b][2])
            if (k, kp) not in onlyP:
                continue
            cl = tuple(sorted((fs[a][0], fs[b][0]))), k
            cP[cl] += 1
            for o in look.get((k, kp, key(-fs[a][1] - fs[b][1])), ()):
                kind = "one fermion neutral, P = 0, left oscillator" if min(fs[a][2] @ fs[a][2], fs[b][2] @ fs[b][2]) < TOL else "both fermions charged"
                c[cl, f"scalar oscillators ({o[0]}, {o[1]})", kind] += 1
        for k, _r, _p, oL, oR, m in sca:
            kinds[k, str(oL), str(oR)] += m
        print(f"\n== {S.name}: massless scalar components by (class, left oscillator, right oscillator): {dict(sorted(kinds.items()))}")
        print("   fermion classes, scalar class: pairs allowed by the charges alone:", dict(sorted(cP.items())))
        print("   allowed by charges and inner momenta, with (left, right) oscillator of the scalar:", {str(a): n for a, n in sorted(c.items(), key=str)})


def level_scalars(S):
    return [(k, r, p, oL, oR, m) for k in range(S.N) for b, r, p, m, oL, oR in level(S, k, Q(0)) if b and abs(r[0]) < TOL and (oL, oR) != (1, 1)]


def proton():
    S = C.String("six")
    pl, _, fer, _ = places(S)
    key = lambda x: tuple(np.round(12 * S.N * np.asarray(x)).astype(int) + 0)  # noqa: E731
    P, R, K = np.array([p for _, _, p, _ in fer]), np.array([r[1:] for _, r, _, _ in fer]), np.array([k for k, *_ in fer])
    ops = {"QQQL": "Q Q Q L", "uude": "u u d e", "QQu*e*": "Q Q u* e*", "QLu*d*": "Q L u* d*", "Q u Hu": None}
    for (c, w), rds in pl.items():
        res = Counter()
        for rd in rds:
            sg = sign(fer, rd)
            line = []
            for n, op in ops.items():
                if op is None:
                    continue
                X = []
                for f in op.split():
                    i = member(P, rd, FIELD[f.strip("*")], sg)
                    s = -1 if f.endswith("*") else 1
                    X.append([(s * int(K[j]) % 6, key(s * P[j]), key(s * R[j])) for j in i])
                def pairs(A, B, full):
                    return {((a[0] + b[0]) % 6, tuple(np.add(a[1], b[1])), tuple(np.add(a[2], b[2])) if full else 0, a[0], b[0]) for a in A for b in B}
                got = []
                for full in (False, True):
                    A, B = pairs(X[0], X[1], full), pairs(X[2], X[3], full)
                    look = {}
                    for x in B:
                        look.setdefault(x[:3], set()).add(x[3:])
                    cl = Counter()
                    for x in A:
                        y = ((-x[0]) % 6, tuple(-np.array(x[1])), tuple(-np.array(x[2])) if full else 0)
                        for u in look.get(y, ()):
                            cl[tuple(sorted(x[3:])), *u] += 1
                    got.append(sorted(cl))
                line.append(f"{n}: by charges {[(*a, b, d) for a, b, d in got[0]]}, with inner momenta {[(*a, b, d) for a, b, d in got[1]]}")
            res["\n      ".join(line)] += 1
        print(f"\n== colour in {c}, weak force {w}: classes of the four fields when a contact exists with no value switched on (empty = forbidden)")
        for t, n in res.items():
            print(f"   {n} hypercharges:\n      {t}")


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
