#!/usr/bin/env python3
# ruff: noqa: E501, E701, E702, E731, E741, N803, N806
"""build-fewloose: protected families against loose charges, and the proton of the place (69,31,24,2,3) of build-nine31 (report build-fewloose.md)

count V0 V1 ...  : (outputs of build_line3.py exam) loose pairs, triplet and Higgs pairs whose mass the charges forbid, tops at first order
phase V0 V1 ...  : the same places by the phases of the bosons that join colour and weak under the turn and the line
root I,J,M,E,Q ...: the E6 of the first E8 behind the protection, its cut by the turn and the line, sectors of the loose fields
terms            : least number of neutral fields in Q Q D, u e D, Q L d, u d d and the masses, everything on; discrete rules left
rule P AB SECS   : rules of order P (2 or 3) of the charges and the sectors, blind to our forces and to the hidden one, that forbid A (all Q Q D and u d D') or B (all u e D and Q L D')
                   and allow all the masses of up, down and lepton with one H_u and one H_d; then D = 0 and the loose pairs with only the fields the rule leaves on
terms and rule need WORK/place.pkl (build_onesize.py strict) and WORK/W27.pkl (build_m72vac.py exact place.pkl)
"""
import collections
import itertools
import pathlib
import pickle
import sys
import time

import numpy as np

sys.path[:0] = [str(pathlib.Path(__file__).resolve().parent)]
C = collections.Counter
Z3 = [(1, 0), (-1, 1), (0, -1)]; neg = lambda t: (-t[0], -t[1])


def count(*paths):
    rows = []
    def split(d):
        t = C()
        for (a, b, w, y), n in d.items(): t["loose" if not (a or b or w) else "D" if (a or b) and not w and abs(abs(y) - 2) < .01 else "H" if w and not (a or b) and abs(abs(y) - 3) < .01 else "other"] += n
        return t
    for p in paths:
        for r in pickle.load(open(p, "rb")): k, l = split(r["kinds"]), split(r["light"]); rows.append((k["loose"], l["D"], l["H"], l["loose"], l["other"], max(r["tops"], default=0), r["force"][0], r["o"]))
    print("places", len(rows), "| (triplet, Higgs pairs without a mass by charges): places", dict(sorted(C(r[1:3] for r in rows).items())))
    for nm, f in (("three and three", lambda r: min(r[1:3]) >= 3), ("only one of the two", lambda r: (r[1] >= 3) != (r[2] >= 3)), ("one top for one Higgs", lambda r: r[5] == 1), ("fourteen loose pairs or fewer", lambda r: r[0] <= 14)):
        t = {}; [t.setdefault(r[:-1], []).append(r[-1]) for r in rows if f(r)]; print(nm, ": loose pairs, D, H, loose without mass, others without mass, tops, hidden force | places | first")
        for k, v in sorted(t.items()): print("   ", k, len(v), v[0])


def phase(*paths):
    import build_line3 as L
    r, O, memo, out = L.comp("E8")[0], L.classes(), {}, {}
    for p in paths:
        for z in pickle.load(open(p, "rb")):
            i, q = z["o"][0], z["o"][4]
            if (i, q) not in memo:
                x = r[np.round(6 * r @ L.broken(O[0][i])[q][2]) == 5]; a, b = np.round(6 * x @ L.VV[0]).astype(int) % 6, np.round(3 * x @ O[0][i]).astype(int) % 3; assert len(set(zip(a, b, strict=True))) == 1; memo[i, q] = min((int(a[0]), int(b[0])), (int(-a[0] % 6), int(-b[0] % 3)))
            v, w = memo[i, q]; s = sum((a * v + 2 * b * w) % 6 != 0 for a in range(4) for b in range(3)); k = (s, v, w); l = sum(n for (c1, c2, wk, _), n in z["kinds"].items() if not (c1 or c2 or wk)); out.setdefault(k, []).append((l, max(z["tops"], default=0), tuple(sum(n for (c1, c2, wk, y), n in z["light"].items() if bool(c1 or c2) == col and bool(wk) != col and abs(abs(y) - v_) < .01) for col, v_ in ((True, 2), (False, 3))), z["o"]))
    print("(sectors a = 0..3, b = 0..2 with fractions, of 12; 6 V.x; 3 W.x): places, least and mean number of loose pairs, places with each number of tops, places with (triplet, Higgs pairs) forbidden, first")
    for k, v in sorted(out.items()): print("  ", k, len(v), min(v)[0], round(sum(a[0] for a in v) / len(v), 1), dict(sorted(C(a[1] for a in v).items())), dict(sorted(C(a[2] for a in v).items())), min(v)[3])


def cast():
    """(first colour) indices of our fields; the two sets of d and L by their charge"""
    import build_signs as B
    at, G = B.at, B.G; two = lambda I: ([i for i in I if G[0, i] < .12], [i for i in I if G[0, i] > .12])
    f = dict(Q=at((1, 0), 1, 1), u=at((-1, 0), 0, -4), D=at((1, 0), 0, -2), e=at((0, 0), 0, 6), Hu=at((0, 0), -1, 3), Q2=at((-1, 1), -1, 1), D3=at((0, -1), 0, -2))
    f["d1"], f["d2"] = two(at((-1, 0), 0, 2)); f["l1"], f["l2"] = two(at((0, 0), -1, -3)); f["L1"], f["L2"] = two(at((0, 0), 1, -3))
    f["d1_2"], f["d2_2"] = two(at((1, -1), 0, 2)); f["d1_3"], f["d2_3"] = two(at((0, 1), 0, 2))
    return B, f


def terms():
    B, f = cast()
    for nm, a in (("Q Q D", ("Q", "Q2", "D3")), ("u e D", ("u", "e", "D")), ("u d1 d2", ("u", "d1_2", "d2_3")), ("Q d1 L2", ("Q", "d1", "l2")), ("Q d2 L1", ("Q", "d2", "l1")), ("e L1 L2", ("e", "L1", "l2")), ("Q u H_u", ("Q", "u", "Hu"))):
        n = [(B.PR.least(*t), t) for t in itertools.product(*[f[k] for k in a])]; print(f"{nm:8s} least number of fields: products", dict(sorted(C(k for k, _ in n).items())), "| first order", [t for k, t in n if not k])


def root(*places):
    """MOTHER=13,26,31 in the environment, as for build_onesize.py"""
    import build_line3 as L
    from build_onesize import place
    r = L.comp("E8")[0]; O = L.classes()
    for o in places:
        q = place(o); X, G, U, y, c, w, K = q["X"], q["G"], q["U"], q["y"], q["c"], q["w"], q["lab"][0]; n = r.shape[1]
        f = np.flatnonzero(((abs(c).sum(1) > 0) | (w != 0)) & (abs(np.round((y + 2 * (c[:, 0] - c[:, 1]) - 3 * w) % 6, 2) % 6) < .01)); u = np.linalg.svd(G[:, f]); k = int((u[1] > 1e-5).sum()) if len(G) else 0
        print("place", o, q["force"], "| on", len(q["N"]), "of", len(q["A"]), "| U(1) left", len(U), "felt by whole matter of ours", k)
        S = np.vstack([q["sm"][:, :n], (u[0][:, :k].T @ U)[:, :n]]) if k else q["sm"][:, :n]; P = np.linalg.pinv(S, rcond=1e-6) @ S; R = r[(abs(r - r @ P) < 1e-5).all(1)]; print("   roots of the first E8 in the plane of ours and those U(1):", [L.name(b)[0] for b in L.blocks(R)])
        V, W = L.VV[0], O[0][q["o"][0]]; x = R[np.round(6 * abs(R @ q["sm"][3, :n])) == 5]; print("   bosons that join colour and weak: (6 V.x, 3 W.x)", dict(C((round(6 * a) % 6, round(3 * b) % 3) for a, b in zip(x @ V, x @ W, strict=True))) if len(x) else "none in it")
        whole = abs(np.round((y + 2 * (c[:, 0] - c[:, 1]) - 3 * w) % 6, 2) % 6) < .01; lo = (abs(c).sum(1) == 0) & (w == 0) & (abs(y) > .01)
        print("   whole sectors", sorted({tuple(z) for z in K[whole].tolist()}), "| sectors with fractions", sorted({tuple(z) for z in K[~whole].tolist()}), "| loose by sector", {k_: v for k_, v in sorted(C(map(tuple, K[lo].tolist())).items())})
        z = C(tuple(np.round((u[0][:, :k].T @ G[:, i]), 3) + 0.) for i in q["A"]) if k else {}; print("   neutral fields that feel them: charges", {str(tuple(map(float, a))): v for a, v in z.items() if any(a)}, "| length in that plane of the fields on", dict(C(np.round(((X[q["N"]][:, :n] @ P)**2).sum(1), 3).tolist())), flush=True)


def lattice(M):
    """echelon basis of the whole-number span of the rows"""
    M, out = [list(map(int, r)) for r in M], []
    for c in range(len(M[0])):
        while len(nz := [r for r in M if r[c]]) > 1:
            p = min(nz, key=lambda r: abs(r[c])); M = [r if r is p else [a - r[c] // p[c] * b for a, b in zip(r, p, strict=True)] for r in M]
        if nz: out.append(nz[0]); M = [r for r in M if r is not nz[0]]
    return out


def coords(Ba, v):
    v, co = list(map(int, v)), []
    for r in Ba:
        j = next(k for k, x in enumerate(r) if x); t = v[j] // r[j]; co.append(t); v = [a - t * b for a, b in zip(v, r, strict=True)]
    assert not any(v); return co


def solve(A, b, p):
    """all solutions of A x = b mod p as (one, basis of the kernel), or None"""
    M = np.c_[np.array(A, int), np.array(b, int)] % p; n = M.shape[1] - 1; piv, r = [], 0
    for c in range(n):
        k = np.flatnonzero(M[r:, c])
        if not len(k): continue
        M[[r, r + k[0]]] = M[[r + k[0], r]]; M[r] = M[r] * pow(int(M[r, c]), -1, p) % p
        for i in range(len(M)):
            if i != r and M[i, c]: M[i] = (M[i] - M[i, c] * M[r]) % p
        piv.append(c); r += 1
        if r == len(M): break
    if M[r:, n].any(): return None
    x = np.zeros(n, int); x[piv] = M[:len(piv), n]; free = [c for c in range(n) if c not in piv]; K = np.zeros((len(free), n), int)
    for i, c in enumerate(free): K[i, c] = 1; K[i, piv] = -M[:len(piv), c] % p
    return x, K


def rule(p="2", ab="A", secs="50"):
    from build_m72vac import alive
    p, t0 = int(p), time.time(); B, f = cast(); q = B.q; Y = np.round(B.X * 72).astype(int); roots = np.round(q["g"] * 72).astype(int)
    Ba = lattice(np.unique(np.vstack([Y, roots]), axis=0)); T = np.array([coords(Ba, v) for v in Y]); ok = lambda R: (abs(R @ np.linalg.pinv(np.vstack([q["sm"], q["hid"]])) @ np.vstack([q["sm"], q["hid"]]) - R) < 1e-5).all(1)
    ours = np.array([coords(Ba, v) for v in roots[ok(q["g"])]]); K = q["lab"][0]; sec = K[:, :1] if p == 2 else K
    T = np.c_[T, sec]; ours = np.c_[ours, np.zeros((len(ours), sec.shape[1]), int)]; s = lambda *i: T[list(i)].sum(0)
    print("order", p, "forbid", ab, "| charges", len(Ba), "+ sectors", sec.shape[1], "| roots of ours and hidden", len(ours)); seen, tot, done = {}, C(), set()
    for hu, hd, (a, b) in itertools.product(range(3), range(3), (("1", "2"), ("2", "1"))):
        # physical d, L = set a ; D' and H_d = set b ; masses Q d_a H_d(l_b), e L_a H_d(l_b), Q u H_u
        eq = [(r, 0) for r in ours]; eq += [(s(x, y, f["Hu"][hu]), 0) for x in f["Q"] for y in f["u"]] + [(s(x, y, f["l" + b][hd]), 0) for x in f["Q"] for y in f["d" + a]] + [(s(x, y, f["l" + b][hd]), 0) for x in f["e"] for y in f["L" + a]]
        bad = [("Q", "Q2", "D3"), ("u", "d" + a + "_2", "d" + b + "_3")] if ab == "A" else [("u", "e", "D"), ("Q", "l" + a, "d" + b)]
        for v in itertools.product(range(1, p), repeat=2):
            z = solve(*zip(*(eq + [(s(*t), w) for g, w in zip(bad, v, strict=True) for t in itertools.product(*[f[k] for k in g])]), strict=True), p)
            if z is None: tot["no rule"] += 1; continue
            x, k = z
            if (key := x.tobytes() + k.tobytes()) in done: tot["same system"] += 1; continue
            done.add(key); tot[f"rules p^{len(k)}"] += 1; allN = T[q["A"]] % p
            if p**len(k) > 3e6: print("   too many", len(k)); continue
            co = np.array(list(itertools.product(range(p), repeat=len(k))), np.int16) if len(k) else np.zeros((1, 0), np.int16); kk = (k @ allN.T % p).astype(np.int16); off = (x @ allN.T % p).astype(np.int16)
            bits = np.packbits((co @ kk + off) % p == 0, axis=1); bits = np.unique(bits.view(np.dtype((np.void, bits.shape[1]))).ravel())
            for w in bits: seen.setdefault(w.tobytes(), (np.unpackbits(np.frombuffer(w.tobytes(), np.uint8))[:len(q["A"])].astype(bool), (hu, hd, a, v)))
    print("systems", dict(tot), "| different sets of neutral fields that a rule leaves on", len(seen), round(time.time() - t0), "s"); res = []
    al = sorted((w for w, _ in seen.values()), key=lambda w: -w.sum()); top = []
    for w in al:
        if not any((w <= v).all() for v in top): top.append(w)
    top = {w.tobytes() for w in top}; seen = {k: v for k, v in seen.items() if v[0].tobytes() in top}; print("of them, not inside another (a smaller one gives fewer masses):", len(seen))
    for w, how in sorted(seen.values(), key=lambda t: -t[0].sum()):
        if time.time() - t0 > float(secs): print("clock: looked at", len(res), "of", len(seen)); break
        E = q["A"][w]; r = alive(dict(P=B.X), E) if len(E) else []
        res.append((len(r), int(w.sum()), how, [int(i) for i in r]))
    print("fields left by the rule -> on with D = 0: sets", dict(C((b, a) for a, b, _, _ in res).most_common(12))); good = [r for r in res if r[0]]
    pk = B.pairs(); uniq = {}; match, csr_matrix = B.match, B.csr_matrix
    def ever(on):
        """loose pairs whose charge the fields that are on can pay at all, with any number of fields"""
        b = np.linalg.svd(B.X[list(on)], full_matrices=False); b = b[2][b[1] > 1e-6]; z = 0
        for k, (I, J, _) in pk.items():
            if k[0] == "1": s_ = B.X[I][:, None] + B.X[J][None]; z += int((match(csr_matrix(abs(s_ - s_ @ b.T @ b).max(2) < 1e-4), "column") >= 0).sum())
        return z
    for _, _, how, on in good: uniq.setdefault(tuple(on), how)
    table = []
    for on, how in sorted(uniq.items(), key=lambda z: -len(z[0])):
        if time.time() - t0 > float(secs) + 10: print("clock: masses looked at", len(table), "of", len(uniq)); break
        l = {f"{k[0]}({k[1]:g})": B.ladder(v, on)[0][-1] for k, v in pk.items()}; table.append((ever(on), sum(v for k, v in l.items() if k[0] == "1"), int(np.linalg.matrix_rank(B.X[list(on)], tol=1e-6)), len(on), l, how, on))
    print("loose pairs that can have a mass by charges with any number of fields, and within four (of 45), rank (of 11), fields on; every kind; H_u, H_d, set of d, phases:")
    for r in sorted(table, key=lambda r: (-r[0], -r[1], -r[2]))[:8]: print("  ", *r[:6])
    print("   all sets by (any, within four, rank):", sorted(C(r[:3] for r in table).items(), reverse=True)[:14]); good = table
    pickle.dump(good, open(pathlib.Path(__import__("os").environ["WORK"]) / f"rule{p}{ab}.pkl", "wb"))


if __name__ == "__main__": {"count": count, "root": root, "phase": phase, "terms": terms, "rule": rule}[sys.argv[1]](*sys.argv[2:])
