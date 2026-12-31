# ruff: noqa: E501, E741
r"""build-halfcharge: when can a loose fractional charge get mass with ONE scalar?  (report build-halfcharge.md)

RIGHT  Each field has a momentum R in the three planes: (1,0,0) and permutations if unturned (U1, U2, U3), (1,1,1)/3 for class t, a permutation of (0,1,2)/3 for w, wt, wtt (w1 w2 w3 even, v1 v2 v3 odd: the other hand).
       One scalar joins a pair if R1 + R2 + R3 = (1,1,1); two fields of the division take the conjugate scalar, with the same sum.
LEFT   p = (visible weight, of norm n; hidden vector h), h^2 = 2 - n.  One scalar neutral under us has norm 2, so h1.h2 = n - 1.
Commands
hand            : table of the right rule: least number of scalars for each pair of labels; left angles for each visible weight
test NAME ..    : the rule against the terms of stored strings (D16 D17 D18 D19 N153 N138 N759 S0 S1 S2)
aligned         : the 18 aligned strings: labels of their half charges
phase           : for the proposal: is there a CP phase in the quark masses when Q, u, d and the Higgs sit at the three fixed points of an order-three turn?
price           : distance between forces for n pairs that need k scalars
Run with NOSUSY13=<repo>/local/half PYTHONPATH=src:agents/opus-5.5-high/scripts (lists: build_deep.py blocks, tables B; build_ten.py room).
"""
import json
import subprocess
import sys
from collections import Counter as C
from fractions import Fraction as Fr

import numpy as np

R = {**{f"U{i + 1}": tuple(3 * (i == j) for j in range(3)) for i in range(3)}, "t": (1, 1, 1),
     **{f"w{i + 1}": x for i, x in enumerate(((0, 1, 2), (1, 2, 0), (2, 0, 1)))}, **{f"v{i + 1}": x for i, x in enumerate(((0, 2, 1), (2, 1, 0), (1, 0, 2)))}}
TAG = {v: k for k, v in R.items()}


def least(a, b, top=5):
    """least number n of scalars that closes the right side: R_a + R_b + sum(+-R) = (1,1,1) + 3 m, m whole, n + |m| odd (picture changes come in threes in one plane)"""
    t, S = 3 - np.array(R[a]) - np.array(R[b]), {(0, 0, 0)}
    for n in range(1, top + 1):
        S = {tuple(x + g * y for x, y in zip(s, r, strict=True)) for s in S for r in R.values() for g in (1, -1)}
        for s in S:
            d = t - np.array(s)
            if not (d % 9).any() and (n + (d // 9).sum()) % 2 == 1:
                return n
    return None


def partner(a, b):
    return TAG.get(tuple((3 - np.array(R[a]) - np.array(R[b])).tolist()))


def hand():
    names = list(R)
    print("RIGHT: scalar that closes a pair at first order (a number: least number of scalars when one is not enough)")
    print("      ", *(f"{x:>3}" for x in names))
    for a in names:
        print(f"  {a:>3} ", *(f"{partner(a, b) or least(a, b)!s:>3}" for b in names))
    print("LEFT: weight, norm n, hidden norm 2 - n, product h1.h2 = n - 1, cosine")
    for k, n in (("(1,2) half charge, Y = 0", Fr(1, 2)), ("(1,1) |Y| = 1/2", Fr(3, 10)), ("(3,1) |Y| = 1/6", Fr(2, 3) + Fr(1, 30)), ("(1,1) |Y| = 1/3", Fr(6, 5) / 9), ("(1,2) |Y| = 1/6", Fr(1, 2) + Fr(1, 30)), ("(3,1) Y = 0", Fr(2, 3)),
                 ("(4) of SU(4)", Fr(3, 4)), ("(6)", Fr(1)), ("(2,2)", Fr(1)), ("(6,2,2)", Fr(2))):
        print("  ", k, n, 2 - n, n - 1, "-" if n == 2 else f"{float((n - 1) / (2 - n)):+.3f}")


def stored(name):
    """string, visible charges (rows on the 22)"""
    from build_nosusytop import NoSusy
    if name == "D19":
        d = json.load(open("agents/opus-5.5-high/data/build_ten.json"))
        return NoSusy([np.array(x) for x in d["V1 x 18"]], [np.array(x) for x in d["V2 x 18"]], 0, [np.array(x) for x in d["d x 4"]]), np.eye(22)[:5]
    if name in ("D16", "D17", "D18"):
        import build_color as K
        import build_deep as D
        e, z = {"D16": K.LIST["D16 first"], "D17": K.LIST["D17"], "D18": (("B", 16, 77, 2329, 2, 0), 5)}[name]
        return D.make(*e), D.reading(e[0], e[1], z)
    if name == "N153":
        import build_wr as W
        return W.n153(), W.D
    if name[0] == "N":
        import build_n138 as N
        return N.get("28", int(name[1:]), 0), N.D
    import build_planefam as P
    d = json.loads(subprocess.check_output(["git", "show", "HEAD:agents/opus-5.5-high/data/build_planefam.json"]))[int(name[1:])]
    return P.String([np.array(x) for x in d["V1_18"]], [np.array(x) for x in d["V2_18"]], d["phase"]), np.vstack([P.BASE, 6 * P.Y0])


class Side:
    """fields of a string: left vectors, labels in thirds, multiplicity, division label"""

    def __init__(self, o, scalar=False):
        import build_color as K
        susy = not hasattr(o, "s")
        if susy:
            o.s = np.zeros(len(o.nm), int)
        h = K.right(o, not scalar and not susy)
        z = np.where(o.s == 1, -1, 1)[:, None]
        r = h if scalar or susy else 3 + z * h
        assert not (r % 2).any()
        self.R = r // 2
        self.raw, self.X, self.m, self.s, self.nm = o.raw.reshape(len(o.nm), -1), o.X, o.m, o.s, o.nm
        self.tag = [TAG.get(tuple(x), "G") for x in self.R.tolist()]


def loose(W):
    """fractional charge once colour and weak are taken out"""
    return (W[:, 3] + 2 * (W[:, 0] + 2 * W[:, 1]) + 3 * W[:, 2]) % 6 != 0


def frame(name):
    st, D = stored(name)
    if name == "D19":
        A = np.zeros((4, 22))
        A[0, 2:4], A[1, 3:5], A[2, :2], A[3, :5] = (1, -1), (1, -1), (1, 1), (3, -3, -2, -2, -2)
        D = A
    elif name[0] == "D":
        import build_deep as B
        D = B.six(D)
    susy = not hasattr(st, "f")
    f, b = (Side(st), Side(st)) if susy else (Side(st.f), Side(st.b, True))
    return st, D, f, b, susy


def test(*names):
    for name in names:
        st, D, f, b, susy = frame(name)
        W, Wb = np.round(f.X @ D.T).astype(int), np.round(b.X @ D.T).astype(int)
        key, neu = {}, np.flatnonzero((Wb == 0).all(1))
        for c in neu:
            key.setdefault(tuple(b.raw[c].tolist()), []).append(c)
        if not susy:
            import build_nosusytop as N
            T = N.Terms(st)
        else:
            T = None
        bad = np.flatnonzero(loose(W))
        print(f"== {name}: fields {int(f.m.sum())}, loose {int(f.m[bad].sum())}, their division label {dict(C(np.repeat(f.s[bad], f.m[bad]).tolist()))}, neutral scalars {int(b.m[neu].sum())}")
        kinds = {}
        for i in bad:
            w = tuple(W[i].tolist())
            kinds.setdefault(max(w, (w[1], w[0], w[2], -w[3])) if w[0] or w[1] else (0, 0, abs(w[2]), abs(w[3])), []).append(i)
        for w, I in sorted(kinds.items()):
            why, lab, wrong, mn = C(), C(), 0, C()
            for i in I:
                got, best = set(), 9
                lab[f.tag[i]] += int(f.m[i])
                for j in np.flatnonzero((W == -W[i]).all(1) & (f.s == f.s[i])):
                    left = abs(((f.X[i] + f.X[j])**2).sum() - 2) < 1e-6
                    g = "G" in (f.tag[i], f.tag[j])
                    if g:
                        x = f.tag[i] if f.tag[j] == "G" else f.tag[j]
                        right = x != "G"
                    else:
                        x = partner(f.tag[i], f.tag[j])
                        right = x is not None
                        best = min(best, 1 if right else least(f.tag[i], f.tag[j]))
                    z = (1 if f.s[i] == 0 else -1) * (-1 if g else 1)
                    there = right and any(b.tag[c] == x for c in key.get(tuple((-z * (f.raw[i] + f.raw[j])).tolist()), []))
                    if T is not None:
                        wrong += there != any(c in neu for c in T.mass(i, j))
                    got.add((right, left, there))
                n = int(f.m[i])
                mn[best] += n
                if not got:
                    why["no partner at all"] += n
                elif any(x[2] for x in got):
                    why["one scalar"] += n
                elif not any(x[0] for x in got):
                    why["planes forbid"] += n
                elif not any(x[1] for x in got):
                    why["hidden angle forbids"] += n
                elif not any(x[0] and x[1] for x in got):
                    why["planes or angle, never both"] += n
                else:
                    why["both fit, scalar projected out"] += n
            r2 = float(f.X[I[0]] @ D.T @ np.linalg.inv(D @ D.T) @ D @ f.X[I[0]])
            print(f"   {w} norm {r2:.3f} x {sum(int(f.m[i]) for i in I)} | {dict(why)} | least by the planes {dict(mn)} | labels {dict(lab)}" + (f" | disagreements with the stored rule {wrong}" if T is not None else ""), flush=True)


def aligned(first="0", last="18"):
    """half-charged (2) of each hand and (4) in the 18 aligned strings: copies by label, how many get mass with one scalar (rank, free sizes)"""
    import build_deep as B
    import build_ten as T10
    tb, P8, P6, *_ = B.store("depth")
    rng = np.random.default_rng(1)
    for k, n, tor in T10.HITS[int(first):int(last)]:
        st = T10.make3(k, *np.load(T10.ROOT / f"room{k}.npy")[n], tor, tb, P8, P6)
        f, b = Side(st.f), Side(st.b, True)
        key = {}
        for c in np.flatnonzero((np.abs(b.X[:, :5]) < 1e-6).all(1)):
            key.setdefault((tuple(b.raw[c].tolist()), b.tag[c]), []).append(c)
        out = []
        for nm in ("2A", "2B", "4", "(6)"):
            w = np.array(T10.W5[nm])
            I, J = (np.flatnonzero((np.abs(f.X[:, :5] - g * w) < 1e-4).all(1)) for g in (1, -1))
            lab = C(np.repeat([f.tag[i] for i in I], f.m[I]).tolist()) if len(I) else C()
            M = np.zeros((int(f.m[I].sum()), int(f.m[J].sum())))
            oi, oj = np.r_[0, np.cumsum(f.m[I])].astype(int), np.r_[0, np.cumsum(f.m[J])].astype(int)
            for x, i in enumerate(I):
                for y, j in enumerate(J):
                    if f.s[i] != f.s[j]:
                        continue
                    z = 1 if f.s[i] == 0 else -1
                    q = partner(f.tag[i], f.tag[j]) if "G" not in (f.tag[i], f.tag[j]) else None
                    if q and (tuple((-z * (f.raw[i] + f.raw[j])).tolist()), q) in key:
                        M[oi[x]:oi[x + 1], oj[y]:oj[y + 1]] = rng.normal(size=(f.m[i], f.m[j]))
            out.append(f"{nm} {dict(sorted(lab.items()))}: {np.linalg.matrix_rank(M) if M.size else 0} of {len(M)}")
        print((k, n, tor), " | ".join(out), flush=True)


def price():
    """units of 1/alpha (SU(4) or colour minus weak) that spares of mass Ms e^k cost: k ln(1/e) / (2 pi) x (weights . one-loop coefficients)"""
    import build_color as K
    L = {e: float(np.log(1 / e) / 2 / np.pi) for e in (.17, .3, .4)}
    print("L = ln(1/e) / 2 pi:", {e: round(x, 3) for e, x in L.items()})
    # left-right road: M_R moves to keep the hypercharge
    gap = K.BSM + np.array([-2 / 3 * K.BSM[2], 0, 0])                    # (right, weak, colour)

    def weights(n6):
        """n6 sextets that weigh on SU(4) above M_R and not under it"""
        dR, dw, d4 = gap[0] - K.BASE[2], gap[1] - K.BASE[0], gap[2] - K.BASE[1] - 2 / 3 * n6
        r = (d4 - dw) / (dR + 2 / 3 * d4 - 5 / 3 * dw)
        return np.array([1 - 5 / 3 * r, -1 + 2 / 3 * r, r])
    for n6 in (0, 4):
        w = weights(n6)
        print(f"SU(4) x SU(2) x SU(2), M_R free, {n6} light (6): weights of (weak, SU(4), right)", np.round(w, 3))
        for k, b in (("pair of (2L)", (2 / 3, 0, 0)), ("pair of (2R)", (0, 0, 2 / 3)), ("(4) + (4bar), or one (6)", (0, 2 / 3, 0))):
            print("  ", k, "per scalar:", {e: round(float(w @ b) * x, 3) for e, x in L.items()}, "| n k that a margin of 1 allows at 0.17:", round(1 / abs(float(w @ b) * L[.17])))
        print("   D19, 20 (2L) and 20 (2R), from 1 to 4 scalars at 0.17:", round(3 * L[.17] * float(w[[0, 2]] @ (20 / 3, 20 / 3)), 1), "| build-ten, full program: 7.7 - 2.5 = 5.2")
    K.BELOW["p"] = np.zeros(3)
    for i, nm in enumerate(("weak", "SU(4)", "right")):
        r = []
        for m in (1e15, 1e17):
            K.ABOVE["p"] = 3. * np.eye(3)[i]
            z = K.stair([("p", 1, 0, m), ("big", 1, 1, 1e17), ("six", 4, 0, 1e10)])
            r.append(z[3] - z[2])
        print("   control, coefficient 3 in", nm, "from 1e17 to 1e15 GeV: full program", round(r[0] - r[1], 2), "| formula", round(3 * float(weights(4)[i]) * np.log(100) / 2 / np.pi, 2))
    for tag, b, c in (("Standard Model below Ms", (41 / 10, -19 / 6, -7), 2 / 3), ("with superpartners", (33 / 5, 1, -3), 1)):
        q = (b[2] - b[1]) / (b[0] - b[1])
        w = np.array([q, 1 - q, -1])                                     # (hypercharge in the 5/3 normalization, weak, colour): off = 1/a3 - 1/a2 where a1 = a2
        print(tag, "| scale free; weights of (Y, weak, colour)", np.round(w, 3))
        for k, d3, d2, Y in (("(1,2) Y 0", 1, 2, 0), ("(1,1) Y 1/2", 1, 1, 1 / 2), ("(3,1) Y 1/6", 3, 1, 1 / 6), ("(1,2) Y 1/6", 1, 2, 1 / 6), ("(1,1) Y 1/3", 1, 1, 1 / 3), ("(3,1) Y 0", 3, 1, 0)):
            p = c * np.array([6 / 5 * d3 * d2 * Y * Y, d2 == 2, d3 == 3], float) * [1, d3, d2]
            print("   one pair", k, "per scalar:", {e: round(float(w @ p) * x, 3) for e, x in L.items()})


def phase():
    """masses M_ij = (a if i = j = k else b) H_k with i + j + k = 0 modulo 3; downs with H conjugate.  J = Im det [Mu Mu+, Md Md+] over the norm"""
    w = np.exp(2j * np.pi / 3)

    def mat(H, a, b):
        M = np.zeros((3, 3), complex)
        for i in range(3):
            for j in range(3):
                k = -(i + j) % 3
                M[i, j] = (a if i == j == k else b) * H[k]
        return M

    def J(Mu, Md):
        A, B = Mu @ Mu.conj().T, Md @ Md.conj().T
        return float(np.linalg.det(A @ B - B @ A).imag / (np.trace(A).real * np.trace(B).real)**3)
    for nm, H in (("(1,1,1)", (1, 1, 1)), ("(1,1,w)", (1, 1, w)), ("(1,w,w^2)", (1, w, w * w)), ("sizes 1, 0.6, 0.3 real", (1, .6, .3)), ("sizes 1, 0.6, 0.3 with one phase w", (1, .6, .3 * w))):
        H = np.array(H, complex)
        Mu, Md = mat(H, 1, .3), mat(H.conj(), 1, .2)
        print("order three, H =", nm, "| up masses", np.round(np.linalg.svd(Mu)[1], 3), "| J", f"{J(Mu, Md):+.1e}", "| J with a second Higgs triplet (1, 0.5, 0.2) for the downs", f"{J(Mu, mat(np.array([1, .5, .2]), 1, .2)):+.1e}")


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
