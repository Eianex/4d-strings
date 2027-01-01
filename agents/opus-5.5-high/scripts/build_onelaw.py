# ruff: noqa: E501, E731, E741, N803, N806
"""build-onelaw: one element of order six behind the whole charges (report build-onelaw.md)

Sectors: p in I* + aV + bW + cd + tT.  Element g = exp 2 pi i (Q + C), C = colour / 3, both read as left vectors.
gen K NAME  : Q + C and N/2 (half the number of eights) against every generator of the left lattice: the law at every mass
four K NAME : the string with both steps, without the 2, without the 3, without either: content, families, free charges by sector
more K NAME : left vectors of the first massive levels against the law; spin against the step of two; the doublets of the division
"""
import copy
import pickle
import sys

import build_nolock as B
import build_onesix as O
import build_tristep as T3
import numpy as np
from build_nolock import C, algebra, whole


def vectors(P):
    """Q, C and N/2 as left vectors (sign of the place included)"""
    S, H = P.p.g * P.p.S, P.g.H
    return T3.QEM @ S, (S[0] + 2 * S[1]) / 3, (H[0] + H[2] + H[4] + H[6]) / 2


def point(k, name):
    P = T3.Point(int(k))
    z = pickle.load(open(f"local/nine/{name}.pkl", "rb"))
    on, br = list(z[0]), list(z[1])
    T = P.u(P.rules(on)[0]) + P.T3 / 3
    return P, on, br, T, T3.step(P, T)


def glue():
    """one representative of every class of I* (blocks with their classes), and the roots"""
    out = []
    for w, _ in B.L.star:
        parts = []
        for i, c in enumerate(w):
            x = np.zeros(0)
            for _ in range(1):
                v = B.short(B.TYPES[i], c, np.zeros(B.OFF[i + 1] - B.OFF[i]))
                if len(v):
                    x = v[np.argmin((v * v).sum(1))]
                    break
            parts.append(x)
        out.append(np.concatenate(parts))
    return np.array(out)


def gen(k, name):
    P, on, br, T, x = point(k, name)
    q, c, h = vectors(P)
    M, D = P.s.M, P.s.D
    print(f"{k}:0 {name} | Q + C a root of E8 x E8 x E6, N/2 a root:", *[bool((np.abs(B.B.R.T - v[:, None] if B.B.R.shape[0] == 33 else B.B.R - v).max(1 if B.B.R.shape[1] == 33 else 0) < 1e-6).any()) for v in (q + c, h)], "| blocks", [[i for i, (a, b) in enumerate(((0, 12), (12, 24), (24, 33))) if np.abs(v[a:b]).max() > 1e-6] for v in (q + c, h)])
    print(f"{k}:0 {name} | Q^2, C^2, (Q+C)^2, (N/2)^2", [round(float(v @ v), 4) for v in (q, c, q + c, h)], "| products Q.C, (Q+C).N/2", round(float(q @ c), 4), round(float((q + c) @ h), 4))
    R = np.vstack([B.B.R if B.B.R.shape[1] == 33 else B.B.R.T, glue()])
    for nm, v in (("Q + C", q + c), ("N/2", h), ("Q + C + N/2", q + c + h)):
        f = lambda X, v=v: round(float((X @ v + 1e-7) % 1), 4)
        print("   ", nm, "| on roots and classes of the lattice", dict(C(f(y) for y in R)), "| V, W, d, T:", f(M.v), f(M.W), f(D), f(T))


def without_two(s):
    M = copy.copy(s.M)
    M.W = np.zeros_like(s.M.W)
    M.wb = [np.zeros_like(y) for y in s.M.wb]
    M.W2 = M.VW = M.z = 0
    M.memo = {}
    return B.NoSusy(M, s.d, s.e[0], 0)


def single(A):
    """string A through the same engine with the empty step"""
    keep, O.algebra = O.algebra, lambda r: []                               # its three copies of t are the same states
    x = O.Six(A, np.zeros(33)).spectrum()
    O.algebra = keep
    x.out = {k: tuple(y[v[2][:, 3] == 0] for y in v) for k, v in x.out.items()}
    v = x.out["v"][0]
    x.roots = v[(v * v).sum(1) > 1.9]
    x.G = [(n, r, [i for i, (a, b) in enumerate(((0, 12), (12, 24), (24, 33))) if np.abs(r[:, a:b]).max() > 1e-6]) for n, r in algebra(x.roots)]
    return x


def family(x, P):
    lab = np.round(36 * P.p.g * -x.out["f"][0] @ P.p.S.T).astype(int)
    return {q: int(sum(w * (lab == w * 36 * np.array(B.KIND[q])).all(1).sum() for w in (1, -1))) for q in "QudLe"}


def four(k, name):
    P, on, br, T, X = point(k, name)
    q, c, h = vectors(P)
    Z = without_two(P.s)
    y = O.Six(Z, T)
    e = next(e for e in range(3) if whole(y.VT + e / 3))
    y = O.Six(Z, T, e, 0)
    assert y.closes and Z.closes
    X.spectrum()
    y.spectrum()
    S = {"both": P.s, "without the 2": single(Z), "without the 3": X, "without either": y}
    for nm, x in S.items():
        gr = "+".join(sorted(z[0] for z in x.G))
        bad = (P.s.tachyon(), P.s.gravitino()) if nm == "both" else x.bad()
        print(f"{k}:0 {name} | {nm} | group {gr} | rank left {33 - 11} | f, s, v", [len(x.out[z][0]) for z in "fsv"], "| tachyon, gravitini", bad, "| net", family(x, P))
        for z in "fsv":
            p = -x.out[z][0]
            sec = x.out[z][2]
            t = sec[:, 3] if sec.shape[1] > 3 else np.zeros(len(p), int)
            g = np.round(((p @ (q + c)) % 1 + 1e-9) * 6, 3) % 6
            n2 = np.round(((p @ h) % 1 + 1e-9) * 2, 3) % 2
            print("     ", z, "(6(Q+C) mod 6, N mod 2, b, t): number", dict(sorted(C(zip(g.tolist(), n2.tolist(), sec[:, 1].tolist(), t.tolist(), strict=True)).items())))
            if z == "f":
                hid = np.abs(p @ P.g.H.T).max(1) < 1e-6
                col = np.abs(p @ P.p.S[:2].T).max(1) < 1e-6
                print("      fermions without SU(8) nor colour, charge mod 1", dict(C(np.round((p[hid & col] @ q) % 1 + 1e-9, 3).tolist())))
        sys.stdout.flush()


def more(k, name):
    P, on, br, T, X = point(k, name)
    q, c, h = vectors(P)
    x, W = q + c, P.s.M.W
    for sec, y in (("unturned a = 0", 0), ("a = 1", 1), ("a = 2", 2), ("a = 3", 3)):
        print(f"{k}:0 {name} |", sec, "| (kind, b, c, 2 p.W mod 2): number", {z: n for z, n in sorted(C((kd, int(s[1]), int(s[2]), round(float(2 * p @ W) % 2, 3) % 2) for kd in "fsv" for p, s in zip(P.s.out[kd][0], P.s.out[kd][2], strict=True) if s[0] == y).items())})
    hid = np.abs(P.p.b @ P.g.H.T).max(1) > 1e-6
    odd = np.round(2 * P.p.b @ h).astype(int) % 2 == 1
    S = P.p.g * P.p.S
    print("   scalars with an odd number of eights", int(odd.sum()), "of", int(hid.sum()), "| charge", dict(C(np.round(P.p.b[odd] @ q, 2).tolist())), "| weak", dict(C(np.round(np.abs(P.p.b[odd] @ S[3]), 2).tolist())), "| sectors (a, b, c)", dict(C(tuple(int(z) for z in s[:3]) for s in P.s.out["s"][2][odd])))
    of = np.round(2 * P.p.f @ h).astype(int) % 2 == 1
    print("   fermions with an odd number of eights", int(of.sum()), "| charge", dict(C(np.round(P.p.f[of] @ q, 2).tolist())), "| sectors", dict(C(tuple(int(z) for z in s[:3]) for s in P.s.out["f"][2][of])))
    z = np.abs(P.p.b @ np.vstack([P.g.all]).T).max(1) < 1e-6
    d = odd & (np.abs(P.p.b @ S[3]) > .5)
    print("   neutral scalars x weak doublets of the division: products p.p", dict(sorted(C(np.round(P.p.b[z] @ P.p.b[d].T, 3).ravel().tolist()).items())))
    n, bad = C(), 0
    tops = {0: (4.,), 1: (2 + 1 / 3, 2 + 2 / 3, 3.), 2: (2 + 2 / 3,), 3: (3.,), 4: (2 + 2 / 3,), 5: (2 + 1 / 3, 2 + 2 / 3, 3.)}
    for a in range(6):
        aa = a if a < 4 else a - 6
        for b in (0, 1):
            for t in range(3):
                for top in tops[a][:1]:
                    for cl in range(3):
                        V = X.join(aa, b, 0, t, cl, top)
                        if not len(V):
                            continue
                        r = V @ x - b / 2 - t * float(T @ x)
                        s = V @ (x + h) - t * float(T @ x)
                        bad += int((~whole(r)).sum() + (~whole(s)).sum())
                        n[b, t] += len(V)
    print("   left vectors above the massless level by (b, t)", dict(n), "| against the law", bad, flush=True)


def sisters(k, first="0", last="99"):
    """every stored string K:i: what the order-two step cuts, weak doublets with g^3 = -1 among the scalars, and products p.p = -5/6 with neutral scalars (they meet a state of the division at 1/6 of a level)"""
    M = B.Mother(int(k))
    rows = pickle.load(open(B.D + f"good{k}.pkl", "rb"))
    for i, (_r, d, e, three, _l) in list(enumerate(rows))[int(first):int(last)]:
        s = B.NoSusy(M, d, *e).spectrum()
        p = B.Place(s, B.readings(s)[three[0]])
        S = p.g * p.S
        x = S[2]
        b, sec = p.b, s.out["s"][2]
        half = lambda v, x=x: round(float(2 * v @ x)) % 2
        lab = np.round(36 * p.b @ S.T).astype(int)
        f = np.round(36 * p.g * p.f @ p.S.T).astype(int)
        net = tuple(int(sum(w * (f == w * 36 * np.array(B.KIND[q])).all(1).sum() for w in (1, -1))) for q in "QudLe")
        weak = (np.abs(lab[:, 3]) > 1) & (np.abs(lab[:, :2]).max(1) < 1)
        frac = ~whole(p.b @ x)
        neu = np.abs(lab).max(1) < 1
        div = sec[:, 2] == 1
        q = lambda c, p=p, neu=neu: int((np.abs(p.b[neu] @ p.b[c].T + 5 / 6) < 1e-4).sum()) if c.any() and neu.any() else 0
        print(f"{k}:{i} | x.W {half(M.W) / 2} x.d {half(s.D) / 2} | d^2 {round(s.d2, 2)} | net {net} | scalars {len(b)}, of the division {int(div.sum())} | uncoloured weak doublets with a half {int((weak & frac).sum())}, in the division {int((weak & frac & div).sum())} | neutral {int(neu.sum())} | products -5/6: with weak states of the division {q(weak & div)}, with any state of the division {q(div)}", flush=True)


def sister(k, i):
    """one of them: forces, superpartners, loose charges, light content, and who meets the neutral scalars at p.p = -5/6"""
    M = B.Mother(int(k))
    _r, d, e, three, _l = pickle.load(open(B.D + f"good{k}.pkl", "rb"))[int(i)]
    s = B.NoSusy(M, d, *e).spectrum()
    p = B.Place(s, B.readings(s)[three[0]])
    S = p.g * p.S
    x, div = S[2], s.out["s"][2][:, 2] == 1
    print(f"{k}:{i} | group", "+".join(sorted(f"{n}@{w}" for n, _, w in s.G)), "| f, s, v", [len(s.out[q][0]) for q in "fsv"], "| tachyon, gravitini", s.tachyon(), s.gravitino(), "| anomaly", [round(float(y), 4) for y in B.anomaly(s)])
    hid = np.vstack([r for _, r, w in s.G if w > 1])
    for kd, P in (("fermions", p.f), ("scalars", p.b)):
        fr = ~whole(P @ x)
        bl = np.abs(P @ hid.T).max(1) < 1e-6
        free = fr & bl
        print("   ", kd, "with half charge", int(fr.sum()), "| of them blind to every hidden force", int(free.sum()), "| hidden forces they feel", dict(C(tuple(n for n, r, w in s.G if w > 1 and np.abs(r @ v).max() > 1e-6) for v in P[fr])))
    lab = np.round(36 * p.b @ S.T).astype(int) / 36
    n = {q: (int((p.lf == 2 * np.array(v)).all(1).sum()), int((p.lf == -2 * np.array(v)).all(1).sum())) for q, v in B.KIND.items()}
    print("    fermions (field, mirror)", n, "| Higgs scalars", len(p.B["H_u"]), len(p.B["H_d"]))
    neu = np.abs(lab).max(1) < .01
    hit = (np.abs(p.b[neu] @ p.b.T + 5 / 6) < 1e-4)
    kind = lambda v, q: ("coloured " if np.abs(v[:2]).max() > .01 else "") + ("weak " if abs(v[3]) > .01 else "") + f"charge {round(float(q), 2)}"
    print("    who meets a neutral scalar at -5/6", dict(C(("division " if div[j] else "plain ") + kind(lab[j], p.b[j] @ (T3.QEM @ S)) for j in np.flatnonzero(hit.any(0)))))
    terms = p.tops()
    print("    first-order tops", str(terms)[:160], flush=True)


if __name__ == "__main__":
    {"gen": gen, "four": four, "more": more, "sisters": sisters, "sister": sister}[sys.argv[1]](*sys.argv[2:])
