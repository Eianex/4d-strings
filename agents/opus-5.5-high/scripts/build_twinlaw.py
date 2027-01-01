# ruff: noqa: E501, E731, E741, N803, N806
"""build-twinlaw: what the partner law (X.V = 1/2) leaves of the one-loop mass of each scalar, by the counting rule (report build-twinlaw.md)

Units g^2 M_s^2 / 48 pi^2.  Needs build_onetest.py, build_onetest12.py, build_choose.py (branch build-nosusytop) and build_dtsplit.py (branch build-pure) in local/onetest/other, and their lists
six LIST N ...      : H3, T1, T2 of strings of order six: even boxes by pieces, and the odd scalars by box and by the charge X.p
two K:NUM ...       : strings of two operations: is there a root X with the sign of the element without superpartners?
triples NAME ...    : sum of the one-loop masses over the three scalars of every product of three
tens LIST N ...     : totals of the scalars of the three families, T and H, in short
plain LIST N ...    : every scalar that feels our forces in strings of order six, by pieces
twelve NUM:PLACE .. : every scalar that feels our forces in strings of order twelve, by pieces
"""
import collections
import sys

import numpy as np

sys.path.append("local/onetest/other")
C = collections.Counter


def pieces(Q, pf, rf, sf, i):
    """force part with the lost gauginos; products of three (scalars - fermions); trace; odd boxes (scalars, fermions)"""
    h = Q.hand[i]
    o = np.flatnonzero(Q.hand == (h or 6))
    r = Q.C[i] - 2
    wf = np.round(72 * pf).astype(int)
    at = {tuple(a) + tuple(b): k for k, (a, b) in enumerate(zip(wf.tolist(), rf.tolist(), strict=True))}
    unit = abs(rf[:, 6:]).sum(1).max() and (rf[:, 6:] == rf[:, 6:7]).all(1) & (rf[:, :6] == 0).all(1)     # gauginos: no label but the spinor
    g = y = odd = 0
    for s in (1, -1):
        for a in range(len(wf)):
            b = at.get(tuple((s * Q.w[i] - wf[a]).tolist()) + tuple((s * Q.r[i] - rf[a]).tolist()))
            if b is not None and b > a:
                if sf[a, 0] % 2:
                    odd += 1
                elif unit[a] or unit[b]:
                    g += 1
                else:
                    y += 1
    tr = float((Q.p[o] @ Q.p[i]).sum() / 2)
    n = float(Q.N[i, o].sum())
    z = float(Q.scalars(i)[1])
    return dict(r=int(r), lost=g, force=float(2 * r + 4 - 2 * g), products=n - 2 * y, pairs=(n / 2, y), trace=tr, odd=z - 2 * odd, total=float(2 * r + 4 - 2 * g + n - 2 * y + tr + z - 2 * odd), check=round(float(Q.mass(i)[0]) * 48 * np.pi**2, 3))


def show(d):
    return f"forces {d['force']:+.0f} (r {d['r']}, lost {d['lost']}) products {d['products']:+.0f} (two scalars {d['pairs'][0]:.0f}, two fermions {d['pairs'][1]}) | trace {d['trace']:+.2f} odd {d['odd']:+.2f} | total {d['total']:+.2f} rule {d['check']:+.2f}"


def six(path, *nums):
    import build_dtsplit as D
    from build_choose import Rule
    tot = C()
    for n in nums:
        M = D.get(path, n)
        Q = Rule(M.p.s)
        f, F = D.find(M, Q), M.p.s.out["f"]
        H, T = f["H3"], f["T1"]
        P = {k: pieces(Q, *F, f[k]) for k in ("H3", "T1", "T2")}
        z = np.flatnonzero((Q.hand == 0) & np.isin(Q.sec[:, 0], (1, 3)))
        b, x, a = Q.sec[z][:, 0], np.round((Q.p[T] - Q.p[H]) @ Q.p[z].T, 3), np.round(Q.p[H] @ Q.p[z].T, 3)
        n1, n3 = (b == 1).sum(), (b == 3).sum() // 2
        up, dn, far = ((b == 1) & (x > 0)).sum(), ((b == 1) & (x < 0)).sum(), ((b == 3) & (abs(a) > .9)).sum() // 2
        ok = all(abs(p["total"] - p["check"]) < 1e-2 for p in P.values())
        key = tuple(round(P[k][q], 2) for k in ("H3", "T1") for q in ("force", "products", "trace", "odd", "total"))
        tot[key, int(n1), int(n3), int(up), int(dn), int(far)] += 1
        print(n, "sum right" if ok else "SUM WRONG", "|", " | ".join(k + " " + show(p) for k, p in P.items()), "| odd scalars box 1", int(n1), "X up", int(up), "down", int(dn), "| box 3 pairs", int(n3), "with |p_H p| = 1", int(far), "| p_H.p in box 1", dict(C(a[b == 1].tolist())), flush=True)
    for k, v in tot.items():
        print("CLASS", v, "strings | H3, T1: force, products, trace, odd, total", k[0], "| n1, n3, up, down, far", k[1:])


def listing(nm, s, Q, S):
    from scipy.sparse.csgraph import connected_components
    _, comp = connected_components(Q.root)
    seen, rows = set(), C()
    top = max(Q.hand)
    for i in np.flatnonzero(Q.hand == top):
        l = np.round(2 * Q.p[i] @ S.T).astype(int)
        if not l.any() or comp[i] in seen:
            continue
        seen.add(comp[i])
        d = pieces(Q, *s.out["f"], i)
        b = int(Q.sec[i][0])
        L = np.round(2 * Q.p[comp == comp[i]] @ S.T).astype(int)
        rows[("colour" if L[:, :2].any() else "") + ("weak" if L[:, 3].any() else ""), f"box {b}" if b else "plane " + str(int(np.argmax(Q.r[i, 6:])) + 1), int((comp == comp[i]).sum()), int(L[:, 2].max()), show(d)] += 1
    print("STRING", nm, [(n, w) for n, _, w in s.G])
    for k, v in sorted(rows.items(), key=str):
        print("   ", v, *k, flush=True)


def twelve(*names):
    import build_onetest12 as O
    for nm in names:
        s = O.string(nm)
        listing(nm, s, O.Rule12(s), np.array(s.sel))


def plain(path, *nums):
    """the same for strings of order six of the 75"""
    import build_dtsplit as D
    from build_choose import Rule
    for n in nums:
        M = D.get(path, n)
        listing(n, M.p.s, Rule(M.p.s), np.array(M.p.S))


def tens(path, *nums):
    """totals of the scalars Q, u, e of the planes (partners of our u, e and Q), and of T, H, in strings of order six of the 75; least coloured and least charged scalar of box 2"""
    import build_dtsplit as D
    from build_choose import Rule, U
    from scipy.sparse.csgraph import connected_components
    al = C()
    for n in nums:
        M = D.get(path, n)
        Q, S = Rule(M.p.s), np.array(M.p.S)
        f = D.find(M, Q)
        _, comp = connected_components(Q.root)
        out, seen = {k: [] for k in ("Q", "u", "e", "T", "H", "box 2 colour", "box 2 no colour")}, {comp[i] for i in f.values()}
        out["T"], out["H"] = [round(Q.mass(f[k])[0] / U, 2) for k in ("T1", "T2")], [round(Q.mass(f["H3"])[0] / U, 2)]
        for i in np.flatnonzero(Q.hand == 6):
            if comp[i] in seen:
                continue
            seen.add(comp[i])
            l = np.round(2 * Q.p[comp == comp[i]] @ S.T).astype(int)
            if not l.any():
                continue
            c, w, b = l[:, :2].any(), l[:, 3].any(), Q.sec[i][0]
            k = ("box 2 colour" if c else "box 2 no colour") if b else "Q" if c and w else "u" if c else "e" if not w else "other"
            out.setdefault(k, []).append(round(Q.mass(i)[0] / U, 2))
        row = tuple((k, tuple(sorted(v)) if "box" not in k else min(v, default=None)) for k, v in out.items())
        al[row] += 1
        print(n, row, flush=True)
    for k, v in al.items():
        print("CLASS", v, k)


def triples(*names):
    """sum of the one-loop masses of the three scalars of every product of three: N (order six, one of the 75) or NUM:PLACE (order twelve)"""
    from build_choose import Rule, U
    from scipy.sparse.csgraph import connected_components
    for nm in names:
        if ":" in nm:
            import build_onetest12 as O
            s = O.string(nm)
            Q, S = O.Rule12(s), np.array(s.sel)
        else:
            import build_dtsplit as D
            M = D.get("local/onetest/oneturn_strings.txt", nm)
            s, Q, S = M.p.s, Rule(M.p.s), np.array(M.p.S)
        comp, m = connected_components(Q.root)[1], {}
        o = np.flatnonzero(Q.hand == max(Q.hand))
        for i in o:
            if comp[i] not in m:
                m[comp[i]] = round(Q.mass(i)[0] / U, 2)
        L = np.round(2 * Q.p @ S.T).astype(int)
        name = lambda i, L=L: "Qq"[0] if L[i, :2].any() and L[i, 3] else "colour" if L[i, :2].any() else "weak" if L[i, 3] else "charge" if L[i, 2] else "0"
        ix, one = {(tuple(Q.w[i]), tuple(Q.r[i])): i for i in o}, np.array([0] * 6 + [int(Q.r[o[0], 6:].sum())] * 3)
        out, seen = collections.defaultdict(C), set()
        for i in o:
            for j in o[Q.N[i, o] > 0]:
                k = ix[tuple(-Q.w[i] - Q.w[j]), tuple(one - Q.r[i] - Q.r[j])]
                t = tuple(sorted((int(i), int(j), int(k))))
                if t not in seen:
                    seen.add(t)
                    out["+".join(sorted(name(x) for x in t))][round(sum(m[comp[x]] for x in t), 1)] += 1
        print("STRING", nm, {k: dict(sorted((float(a), b) for a, b in v.items())) for k, v in sorted(out.items())}, flush=True)


def two(*names):
    """strings K:NUM of two operations: is there a partner of a lost force with colour and weak (a root X that the element without superpartners turns by 1/2 and the others leave)?  and how many charged scalars have their partner"""
    import pickle

    from build_nolock import D, Mother, NoSusy, readings
    for nm in names:
        k, num = map(int, nm.split(":"))
        _, d, e, three, _ = pickle.load(open(D + f"good{k}.pkl", "rb"))[num]
        s = NoSusy(Mother(k), d, *e).spectrum()
        R = readings(s)
        (pf, _rf, _sf), (ps, rs, _) = s.out["f"], s.out["s"]
        import build_nolock as B
        r = B.B.R if hasattr(B, "B") else B.R
        r = r[B.whole(r @ s.M.v)]
        half = lambda x: np.round(2 * x, 3) % 2
        lab = set(map(tuple, np.round(72 * pf).astype(int).tolist()))
        for v in three:
            S = np.array(R[v])
            l = np.round(2 * r @ S.T).astype(int)
            x = r[l[:, :2].any(1) & (l[:, 3] != 0)]
            c = C(zip(half(x @ s.M.W).tolist(), half(x @ s.D).tolist(), strict=True))
            X = x[(half(x @ s.M.W) == 0) & (half(x @ s.D) == 1)]
            there = sum(tuple(np.round(72 * y).astype(int).tolist()) in lab for y in X)
            i = np.flatnonzero((rs[:, 6:].sum(1) > 0) & np.round(2 * ps @ S.T).astype(int).any(1))
            got = sum(any(tuple(np.round(72 * (ps[k] + y)).astype(int).tolist()) in lab for y in X) for k in i) if len(X) else 0
            print(nm, "place", v[:2], "forces", "+".join(n for n, _, _ in s.G), "| roots of the mother with colour and weak, by 2 X.W and 2 X.s (mod 2)", dict(c), "| partners of lost forces in the spectrum", there, "| charged ordinary scalars with a partner", got, "of", len(i), flush=True)


if __name__ == "__main__":
    {"six": six, "twelve": twelve, "two": two, "plain": plain, "tens": tens, "triples": triples}[sys.argv[1]](*sys.argv[2:])
