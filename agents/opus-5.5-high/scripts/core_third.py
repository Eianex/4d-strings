# ruff: noqa: E501, E741
r"""CORE-72: can a string with the order-3 turn alone be our world?  (report core-third.md, R12120 to R12139)

Fields: (left charge, class, copy); class -1 = the three planes, 0, 1, 2 = the three fixed points of one class.
Rules used (asym-planes-2, R9541 to R9544): integer programme `Orders` of asym_planes2_orders.py.
CORE_TMP holds the intermediate files.  Order of use (string N3 = number 2 of the list):
  build, survey                      the 14 stored strings and the least orders of their up, down and lepton masses
  show 2, terms 2, everything 2      content, W and mass terms of N3
  parity 2, pairs 2; three 2, deep 2 exact matter parity; exact baryon triality
  hunt, balance, check               first vacua (baryon number exact); D = 0; orders of F
  invariance                         control of the signs of W
  seek 8 60 1                        vacua with baryon number broken at the string scale
  flat 6 60 1;  flat 5 40 11 2 .6    vacua with D = F = 0 and massless pairs of baryon number +-1 (flat1.pkl, flat11.pkl); flat 6 60 21 1 .05 1 = none found
  full NAME, rest NAME 18, loose NAME, save   masses, proton, forces, fractional charges, data; NAME.pkl = (layout, values): flatp_n, flatq_n = number n of flat1, flat11
"""
import collections
import itertools
import json
import os
import pickle
import subprocess
import sys
from pathlib import Path

import core_direct as D
import core_second2 as S2
import numpy as np
from nosusy_z3_class import algebra

TMP = Path(os.environ.get("CORE_TMP", "/tmp"))
KIND = {"Q": (1, 0, 1, 1), "u": (0, 1, 0, -4), "d": (0, 1, 0, 2), "e": (0, 0, 0, 6), "L": (0, 0, 1, -3), "Hu": (0, 0, 1, 3), "N": (0, 0, 0, 0),
        "~Q": (0, 1, 1, -1), "~u": (1, 0, 0, 4), "~d": (1, 0, 0, -2), "~e": (0, 0, 0, -6)}


def stored():
    p = "agents/opus-5.5-high/data/core_second2.json"
    r = subprocess.run(["git", "rev-parse", "--show-toplevel"], capture_output=True, text=True, check=True).stdout.strip()
    return json.loads(subprocess.run(["git", "show", f"HEAD:{p}"], capture_output=True, text=True, check=True, cwd=r).stdout)


def build():
    """the 14 strings again from their labels, with every reading that has three families and k_Y = 5/3"""
    from asym_planes_scan import hypercharges
    d, out = stored(), []
    for tag, e in d.items():
        rows = e.get("list") if isinstance(e, dict) else None
        if not rows or "control" in tag:
            continue
        L = D.Lattice(e.get("lattice", tag))
        la = {t: S2.labels(t) for t in set(L.T)}
        N = S2.Near(L, la)
        for r in rows:
            v = r["v"]
            x = np.concatenate([D.flat(t, D.comp(t).lift(la[t][k][0]))[0] for t, k in zip(L.T, v, strict=True)])
            R, k = [], 0
            for t in L.T:
                q = D.frame(t)[0]
                R.append(np.pad(q, ((0, 0), (k, len(x) - k - q.shape[1]))))
                k += q.shape[1]
            R = np.vstack(R)
            ph = np.round(3 * R @ x).astype(int) % 3
            T, cl = N.points(v)
            P, kind = np.vstack([R[ph == 1], T]), np.r_[np.full((ph == 1).sum(), -1), cl]
            al, seen, reads = algebra(R[ph == 0]), set(), []
            for ic, iw in itertools.product(range(len(al)), repeat=2):
                if al[ic][0] != "A2" or al[iw][0] != "A1":
                    continue
                c, w = al[ic][1], al[iw][1][0]
                a, b = D.net(P, c, w[None])
                if abs(a - b) != 1:
                    continue
                c = c if a > b else c[::-1]
                hid = [s for i, (_, s) in enumerate(al) if i not in (ic, iw)]
                for frac in (2, 3):
                    for y in hypercharges(P, c, w, hid, 2., frac):
                        Y = y - (c[0] + 2 * c[1]) / 3 - w / 2
                        if (key := (ic, iw, *np.round(Y, 5))) in seen:
                            continue
                        seen.add(key)
                        s = S2.study(P, np.where(kind < 0, 9, kind), al, ic, iw, c, w, Y)
                        if s:
                            reads.append({"c": c, "w": w, "Y": Y, "place": (ic, iw), "study": s})
            out.append({"lattice": e.get("lattice", tag), "v": v, "P": P, "cl": kind, "al": al, "roots": R[ph == 0], "reads": reads})
            print(out[-1]["lattice"], v, "+".join(n for n, _ in al), "readings", len(reads), flush=True)
    pickle.dump(out, open(TMP / "strings.pkl", "wb"))


def at(s, r):
    x = S2.table(s["P"], r["c"], r["w"], r["Y"])
    return {k: np.flatnonzero((np.abs(x - np.array(v)) < .01).all(1)) for k, v in KIND.items()}


def survey():
    """classes, and least number of neutral values in the up, down and lepton masses by charges and copies"""
    from asym_planes2_orders import Orders
    for n, s in enumerate(pickle.load(open(TMP / "strings.pkl", "rb"))):
        P, cl, seen = s["P"], s["cl"], set()
        for m, r in enumerate(s["reads"]):
            a = at(s, r)
            on = D.level(P[a["N"]], 3 * P.sum(0))                      # three copies of everything
            use = a["N"] if on is None else a["N"][on]
            o = Orders([(P[i], int(cl[i]), k) for i in use for k in range(3)], 4)
            w = r["w"]
            org = lambda k, a=a, cl=cl: "".join("U" if cl[i] < 0 else str(cl[i]) for i in a[k])    # noqa: E731
            res = {}
            for nm, (x, y, h) in {"up": ("Q", "u", "Hu"), "down": ("Q", "d", "L"), "lepton": ("L", "e", "L")}.items():
                c = {}
                for i, j, k in itertools.product(a[x], a[y], a[h]):
                    if nm == "lepton" and k <= i:
                        continue
                    pp = P[i] + P[j] + P[k] - w
                    pp = pp - np.linalg.pinv(r["c"]) @ (r["c"] @ pp)
                    best = None
                    for t in itertools.product(range(3), repeat=2):     # the turn of the copies allows to fix one of them
                        z = o([(pp, int(cl[i]), 0), (0 * pp, int(cl[j]), t[0]), (0 * pp, int(cl[k]), t[1])])
                        if z is not None and z >= 0 and (best is None or z < best):
                            best = z
                    c[int(i), int(j), int(k)] = best
                res[nm] = dict(sorted(collections.Counter(str(z) for z in c.values()).items()))
            key = str((res, [org(k) for k in ("Q", "u", "d", "e", "L", "Hu", "~d")], on is None, len(use)))
            if key in seen:
                continue
            seen.add(key)
            print(n, m, s["lattice"], s["v"], "D = 0" if on is not None else "no D = 0", "neutral classes", len(use), "of", len(a["N"]), {k: org(k) for k in ("Q", "u", "d", "~d", "e", "~e", "L", "Hu", "~Q", "~u")}, res, "meet", flush=True)


def one(n=2, m=0):
    s = pickle.load(open(TMP / "strings.pkl", "rb"))[int(n)]
    return s, s["reads"][int(m)]


def multiplets(s, r):
    """[(name, kind, class, hidden highest weight labels, 6Y, U(1) charges, weights)]: fields joined into representations of the whole gauge group"""
    P, cl, al = s["P"], s["cl"], s["al"]
    x = S2.table(P, r["c"], r["w"], r["Y"])
    ic, iw = r["place"]
    order = [ic, iw] + [i for i in range(len(al)) if i not in (ic, iw)]
    simple = np.vstack([al[i][1] for i in order])
    U = np.linalg.svd(np.vstack([al[i][1] for i in range(len(al))]))[2][len(simple):]
    dyn = np.round(P @ simple.T).astype(int)
    u = np.round(P @ U.T, 5) + 0.
    seen, out = np.zeros(len(P), bool), []
    keys = {tuple(np.r_[np.round(p, 4) + 0., c]): i for i, (p, c) in enumerate(zip(P, cl, strict=True))}
    for i in range(len(P)):
        if (dyn[i] < 0).any() or seen[i]:
            continue
        todo, mem = [i], {i}
        while todo:
            j = todo.pop()
            for a in s["roots"]:
                k = keys.get(tuple(np.r_[np.round(P[j] - a, 4) + 0., cl[j]]))
                if k is not None and k not in mem:
                    mem.add(k)
                    todo.append(k)
        for j in mem:
            seen[j] = True
        lab, q = [], 0
        for o in order:
            n = len(al[o][1])
            lab.append(tuple(int(z) for z in dyn[i][q:q + n]))
            q += n
        out.append({"cl": int(cl[i]), "lab": lab, "Y": float(x[i][3]), "u": u[i], "mem": sorted(mem), "top": i})
    assert seen.all(), (~seen).sum()
    return out, [al[i][0] for i in order]


def rule(c):
    """class rule of a term of W: numbers of points of the three classes equal, modulo 3, to the number of planes; and no term of five fields"""
    n = [sum(z == k for z in c) for k in range(3)]
    m = sum(z < 0 for z in c)
    return len({k % 3 for k in n}) == 1 and n[0] % 3 == m % 3


def couplings(s, ms, ext, use, top):
    """[tuple of multiplets]: products ext x (at most `top` of `use`) allowed by the class rule, the U(1) charges and the existence of weights that add to zero (all groups)"""
    P, out = s["P"], []
    W = {i: P[ms[i]["mem"]] for i in {*ext, *use}}
    for k in range(top + 1):
        if len(ext) + k < 3:
            continue
        for t in itertools.combinations_with_replacement(use, k):
            f = (*ext, *t)
            if not rule([ms[i]["cl"] for i in f]) or np.abs(sum(ms[i]["u"] for i in f)).max() > 1e-3:
                continue
            z = {tuple(np.zeros(P.shape[1]))}
            for i in f:
                z = {tuple(np.round(np.array(a) + b, 3) + 0.) for a in z for b in W[i]}
            if any(max(map(abs, a)) < .01 for a in z):
                out.append(f)
    return out


def terms(n=2, m=0, top=3):
    s, r = one(n, m)
    ms, names = multiplets(s, r)
    neu = [i for i, q in enumerate(ms) if q["lab"][0] == (0, 0) and q["lab"][1] == (0,) and abs(q["Y"]) < .01]
    print("neutral", neu)
    for k in (3, 4, 6):
        print("W,", k, "fields:", [t for t in couplings(s, ms, (), neu, k) if len(t) == k], flush=True)
    cha = [i for i in range(len(ms)) if i not in neu]
    for a, b in itertools.combinations_with_replacement(cha, 2):
        if ms[a]["Y"] + ms[b]["Y"] == 0 and (ms[a]["lab"][0] == ms[b]["lab"][0][::-1]) and ms[a]["lab"][1] == ms[b]["lab"][1]:
            t = couplings(s, ms, (a, b), neu, int(top))
            if t:
                print("mass", (a, b), "6Y", ms[a]["Y"], [x[2:] for x in t], flush=True)


def parities(s, r, ms):
    """every element of order two of the gauge group with Q, u, e odd and our forces even: (odd fields); one per orbit of the hidden Weyl reflections is kept"""
    from asym_planes_scan import basis
    P = s["P"]
    B = basis(np.vstack([P, s["roots"]]))
    co = np.round(P @ np.linalg.pinv(B)).astype(int) % 2
    rt = np.round(s["roots"] @ np.linalg.pinv(B)).astype(int) % 2
    a = at(s, r)
    ours = np.array([np.linalg.norm(np.linalg.pinv(np.vstack([r["c"], r["w"]])) @ (np.vstack([r["c"], r["w"]]) @ x) - x) < 1e-6 for x in s["roots"]])
    rows = [(*q, 0) for q in rt[ours]] + [(*co[i], 1) for i in (*a["Q"], *a["u"], *a["e"])]
    A, piv, k = np.array(rows), [], 0
    for c in range(B.shape[0]):
        i = next((i for i in range(k, len(A)) if A[i, c]), None)
        if i is None:
            continue
        A[[k, i]] = A[[i, k]]
        for j in range(len(A)):
            if j != k and A[j, c]:
                A[j] ^= A[k]
        piv.append(c)
        k += 1
    if A[k:, -1].any():
        return []
    free = [c for c in range(B.shape[0]) if c not in piv]
    out = {}
    hid = [i for i in range(len(ms))]
    for t in itertools.product((0, 1), repeat=len(free)):
        z = np.zeros(B.shape[0], int)
        z[free] = t
        for i, c in enumerate(piv):
            z[c] = (A[i, -1] + A[i, free] @ z[free]) % 2
        odd = (co @ z % 2).astype(bool)
        key = tuple(int(odd[ms[i]["mem"]].sum()) for i in hid)          # numbers of odd components of every multiplet: the same along an orbit
        out.setdefault(key, odd)
    return list(out.items())


def parity(n=2, m=0):
    num = n
    s, r = one(n, m)
    ms, names = multiplets(s, r)
    P, a = s["P"], at(s, r)
    res = parities(s, r, ms)
    print("kinds of parity", len(res))
    good = []
    for key, odd in res:
        n = lambda k, odd=odd: (int(odd[a[k]].sum()), int((~odd[a[k]]).sum()))   # noqa: E731
        L, H, d, dd = n("L"), n("Hu"), n("d"), n("~d")
        # net odd: three L and three d; net even: none
        if L[0] - H[0] != 1 or L[1] != H[1] or d[0] - dd[0] != 1 or d[1] != dd[1]:
            continue
        N = a["N"][~odd[a["N"]]]
        on = D.level(P[N], 3 * P.sum(0)) if len(N) else None
        if on is None:
            print("no D = 0:", dict(L=L, Hu=H, d=d, dd=dd), "even neutral", len(N))
            continue
        use = N[on]
        sm = np.vstack([r["c"], r["w"], r["Y"]])
        good.append((key, odd))
        print(dict(L=L, Hu=H, d=d, dd=dd), "even neutral", len(N), "with D = 0", len(use), "rank of the charges on", np.linalg.matrix_rank(P[use], tol=1e-6), "of", 22 - len(sm), {i: key[i] for i in range(len(ms)) if ms[i]["Y"] == 0 and ms[i]["lab"][1] == (0,)}, "| even weights", {i: [int(ms[i]["mem"].index(j)) for j in ms[i]["mem"] if not odd[j]] for i in range(len(ms)) if ms[i]["Y"] == 0 and ms[i]["lab"][1] == (0,) and len(ms[i]["mem"]) < 4})
    pickle.dump(good, open(TMP / f"parity{num}.pkl", "wb"))


class Least:
    """least number of values in a product, by charges and the exact right-moving rule, all three copies of every value on, best choice of the copies of the outer fields"""

    def __init__(self, s, r, on, top):
        from asym_planes2_orders import Orders
        self.s, self.sm = s, np.vstack([r["c"], r["w"]])
        self.o = Orders([(s["P"][i], int(s["cl"][i]), k) for i in on for k in range(3)], top)
        self.memo = {}

    def __call__(self, f):
        """f: class-level fields; colour and weak weights are projected out"""
        P, cl = self.s["P"], self.s["cl"]
        p = P[list(f)].sum(0)
        p = p - np.linalg.pinv(self.sm) @ (self.sm @ p)
        k = (*np.round(p, 3) + 0., *sorted(cl[list(f)]))
        if k not in self.memo:
            best = None
            for t in itertools.product(range(3), repeat=len(f) - 1):
                z = self.o([(p if i == 0 else 0 * p, int(cl[j]), c) for i, (j, c) in enumerate(zip(f, (0, *t), strict=True))])
                if z is not None and z >= 0 and (best is None or z < best):
                    best = z
                if best is not None and best + len(f) <= 4:
                    break
            self.memo[k] = best
        return self.memo[k]


def kinds(s, r, odd):
    """[(kind, 6Y, parity, left fields, right fields)] of the pairs that may get a mass; highest weights of colour and weak force only"""
    x = S2.table(s["P"], r["c"], r["w"], r["Y"])
    out = []
    for nm, a, b, w in (("(3,1)", 1, 0, 0), ("(1,2)", 0, 0, 1), ("(1,1)", 0, 0, 0)):
        for y in sorted({abs(z) for z in x[(x[:, 0] == a) & (x[:, 1] == b) & (x[:, 2] == w), 3]} | {abs(z) for z in x[(x[:, 0] == b) & (x[:, 1] == a) & (x[:, 2] == w), 3]}):
            for sg in ((1, -1) if nm == "(3,1)" and y else (1,)):
                for q in (0, 1):
                    A = np.flatnonzero((x[:, 0] == a) & (x[:, 1] == b) & (x[:, 2] == w) & (np.abs(x[:, 3] - sg * y) < .01) & (odd == q))
                    B = np.flatnonzero((x[:, 0] == b) & (x[:, 1] == a) & (x[:, 2] == w) & (np.abs(x[:, 3] + sg * y) < .01) & (odd == q))
                    if len(A) and len(B) and not (nm == "(1,1)" and y == 0):
                        out.append((nm, sg * y, q, A, B))
    return out


def pairs(n=2, m=0, top=9):
    """for every parity that passes: least order of every pair (component by component) and how many can never be heavy"""
    from scipy.optimize import linear_sum_assignment
    s, r = one(n, m)
    P, a, seen, out = s["P"], at(s, r), set(), []
    for key, odd in pickle.load(open(TMP / f"parity{n}.pkl", "rb")):
        N = a["N"][~odd[a["N"]]]
        use = N[D.level(P[N], 3 * P.sum(0))]
        L, res, lost = Least(s, r, use, int(top)), {}, 0
        for nm, y, q, A, B in kinds(s, r, odd):
            t = [[L((int(i), int(j))) for j in B] for i in A]
            c = np.array([[99 if z is None else z for z in v] for v in t])
            i, j = linear_sum_assignment(c)
            v = sorted(int(z) for z in c[i, j])
            res[f"{nm} {y:g} {'odd' if q else 'even'}"] = v
            half = (nm, y) == ("(1,2)", 0.)
            lost += sum(z == 99 for z in v) / (2 if half else 1) - ((nm, y, q) == ("(1,2)", 3., 0) and 99 in v) / 3
        k = str(res)
        out.append((key, odd, use, res, lost))
        if k in seen:
            continue
        seen.add(k)
        print("never heavy (times three copies)", round(lost, 2), "odd d", int(odd[a["d"]].sum()), "values", len(use), res, flush=True)
    pickle.dump(out, open(TMP / f"pairs{n}.pkl", "wb"))


B3 = {"Q": 0, "~Q": 0, "u": 2, "~u": 1, "d": 1, "~d": 2, "L": 2, "e": 2, "~e": 1, "Hu": 1}     # baryon triality (charge modulo 3): no term changes baryon number by one or two


def triality(s, r, ms, want=B3, p=3):
    """every element of order p of the gauge group with the wanted charges on every field of our kinds: [(numbers of neutral components of the multiplets, charge of every field)], one of each kind"""
    from asym_planes_scan import basis
    P, a = s["P"], at(s, r)
    B = basis(np.vstack([P, s["roots"]]))
    co, rt = [np.round(x @ np.linalg.pinv(B)).astype(int) % p for x in (P, s["roots"])]
    our = np.vstack([r["c"], r["w"]])
    ours = np.array([np.linalg.norm(np.linalg.pinv(our) @ (our @ x) - x) < 1e-6 for x in s["roots"]])
    A = np.array([(*q, 0) for q in rt[ours]] + [(*co[i], v) for k, v in want.items() for i in a[k]])
    piv, k, n = [], 0, B.shape[0]
    for c in range(n):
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
    if A[k:, -1].any():
        return []
    free = [c for c in range(n) if c not in piv]
    out = {}
    for t in itertools.product(range(p), repeat=len(free)):
        z = np.zeros(n, int)
        z[free] = t
        for i, c in enumerate(piv):
            z[c] = (A[i, -1] - A[i, free] @ z[free]) % p
        q = co @ z % p
        out.setdefault(tuple(tuple(np.bincount(q[m["mem"]], minlength=p)) for m in ms), q)
    return list(out.items())


def three(n=2, m=0, top=9):
    """triality of every kind: D = 0, forces left, least order of every pair"""
    from scipy.optimize import linear_sum_assignment
    s, r = one(n, m)
    ms, names = multiplets(s, r)
    P, a, sm, good = s["P"], at(s, r), np.vstack([r["c"], r["w"], r["Y"]]), []
    res = triality(s, r, ms)
    print("kinds of triality", len(res), flush=True)
    for key, q in res:
        N = a["N"][q[a["N"]] == 0]
        on = D.level(P[N], 3 * P.sum(0)) if len(N) else None
        if on is None:
            print("no D = 0; neutral", len(N))
            continue
        use = N[on]
        L, o, lost = Least(s, r, use, int(top)), {}, 0
        for nm, y, _, A, B in kinds(s, r, np.zeros(len(P), int)):
            c = np.array([[99 if (q[i] + q[j]) % 3 or (z := L((int(i), int(j)))) is None else z for j in B] for i in A])
            i, j = linear_sum_assignment(c)
            o[f"{nm} {y:g}"] = sorted(int(z) for z in c[i, j])
            lost += (c[i, j] == 99).sum() / (2 if (nm, y) == ("(1,2)", 0.) else 1)
        good.append((q, use, o, lost))
        print("values", len(use), "of", len(N), "rank", np.linalg.matrix_rank(P[use], tol=1e-6), "of", 22 - len(sm), "never heavy", lost, o, {i: k[0] for i, k in enumerate(key) if ms[i]["Y"] == 0 and ms[i]["lab"][1] == (0,)}, flush=True)
    pickle.dump(good, open(TMP / f"three{n}.pkl", "wb"))


def everything(n=2, m=0, top=15):
    """all neutral fields on: which pairs stay without mass"""
    s, r = one(n, m)
    P, a = s["P"], at(s, r)
    ms, _ = multiplets(s, r)
    own = {i: k for k, q in enumerate(ms) for i in q["mem"]}
    L = Least(s, r, a["N"], int(top))
    for nm, y, _, A, B in kinds(s, r, np.zeros(len(P), int)):
        c = {}
        for i, j in itertools.product(A, B):
            z = L((int(i), int(j)))
            c.setdefault((own[i], own[j]), []).append(z)
        print(nm, y, {k: sorted({str(z) for z in v}) for k, v in c.items()}, flush=True)


def deep(n=2, m=0, top=16, most=3.):
    """the best trialities again, with products of up to `top` values; entries that stay without mass by multiplet"""
    from scipy.optimize import linear_sum_assignment
    s, r = one(n, m)
    ms, _ = multiplets(s, r)
    own = {i: k for k, q in enumerate(ms) for i in q["mem"]}
    out = []
    for g, (q, use, _, lost) in enumerate(pickle.load(open(TMP / f"three{n}.pkl", "rb"))):
        if lost > float(most):
            continue
        L, o = Least(s, r, use, int(top)), {}
        for nm, y, _, A, B in kinds(s, r, np.zeros(len(s["P"]), int)):
            c = np.array([[99 if (q[i] + q[j]) % 3 or (z := L((int(i), int(j)))) is None else z for j in B] for i in A])
            i, j = linear_sum_assignment(c)
            o[f"{nm} {y:g}"] = sorted(int(z) for z in c[i, j])
            if (c[i, j] == 99).any():
                o[f"{nm} {y:g} without"] = [(own[A[a]], own[B[b]]) for a, b in zip(i, j, strict=True) if c[a, b] == 99], [own[a] for k, a in enumerate(A) if (c[k] == 99).all()], [own[b] for k, b in enumerate(B) if (c[:, k] == 99).all()]
        out.append((g, o))
        print(g, "values", len(use), o, flush=True)


NAMES = {3: "A", 4: "B", 5: "V", 6: "S", 7: "S'", 8: "K", 13: "X", 16: "E", 20: "G", 17: "E'", 21: "G'", 23: "Psi", 28: "phi", 27: "G''", 33: "T", 36: "K''"}     # neutral multiplets of the string N3


class Neutral:
    """the neutral fields of one string, component by component and copy by copy, with W to four fields"""

    def __init__(self, n=2, m=0):
        from asym_planes2_tensors import EPS, C
        self.s, self.r = one(n, m)
        self.ms, self.names = multiplets(self.s, self.r)
        P = self.s["P"]
        self.neu = [i for i, q in enumerate(self.ms) if q["lab"][0] == (0, 0) and q["lab"][1] == (0,) and abs(q["Y"]) < .01]
        self.w = [(i, j) for i in self.neu for j in self.ms[i]["mem"]]   # (multiplet, field)
        self.cl = np.array([self.ms[i]["cl"] for i, _ in self.w])
        self.P = P[[j for _, j in self.w]]
        self.anom = 3 * P.sum(0)
        look = {tuple(np.round(q, 3) + 0.): i for i, q in enumerate(self.P)}
        N, self.mono = len(self.w), []                                   # sets of three or four (component, copy)
        ten = {}
        for i, j in itertools.combinations(range(N), 2):
            k = look.get(tuple(np.round(-self.P[i] - self.P[j], 3) + 0.))
            if k is not None and k > j and len({self.cl[i], self.cl[j], self.cl[k]}) == 1:
                ten[i, j, k] = EPS
        for t in couplings(self.s, self.ms, (), self.neu, 4):
            if len(t) == 4:
                t = sorted(t, key=lambda i: self.ms[i]["cl"])
                I = [[k for k, (i, _) in enumerate(self.w) if i == q] for q in t]
                for a, b, c in itertools.product(*I[:3]):
                    d = look.get(tuple(np.round(-self.P[a] - self.P[b] - self.P[c], 3) + 0.))
                    if d in I[3]:
                        ten[a, b, c, d] = C
        for f, F in ten.items():
            for x in np.argwhere(np.abs(F) > .5):
                self.mono.append(tuple(zip(f, map(int, x), strict=True)))

    def find(self, i, comp):
        """index of a component of a multiplet"""
        return [k for k, (q, _) in enumerate(self.w) if q == i][comp]

    def clean(self, fix=(), off=(), offdiag=True, seconds=60, weight=None, cap=6., free=()):
        """largest support with D = 0 (commuting), every term of every F with a factor off, and no two components of one multiplet and copy joined by a root; fix, off: lists of (component, copy)"""
        from scipy.optimize import Bounds, LinearConstraint, milp
        from scipy.sparse import coo_matrix
        N = 3 * len(self.w)
        ix = lambda f: 3 * f[0] + f[1]                                   # noqa: E731
        _, sv, vt = np.linalg.svd(np.vstack([self.P, self.anom]), full_matrices=False)
        B = vt[sv > 1e-6]
        q, a = np.repeat(self.P @ B.T, 3, axis=0), B @ self.anom / 12
        R, lo, hi = [], [], []
        def add(c, l, h):
            R.append(c)
            lo.append(l)
            hi.append(h)
        for j in range(len(a)):
            add({N + i: q[i, j] for i in range(N) if abs(q[i, j]) > 1e-9}, -a[j], -a[j])
        for i in range(N):
            add({N + i: 1, i: -cap}, -np.inf, 0)
            add({N + i: 1, i: -.01}, 0, np.inf)
        bad = set()
        for t in self.mono:
            for k in range(len(t)):
                bad.add(frozenset(t[:k] + t[k + 1:]))
        for t in bad:
            add({ix(f): 1 for f in t}, 0, len(t) - 1)
        if offdiag:
            for i, j in itertools.combinations(range(len(self.w)), 2):
                if self.w[i][0] == self.w[j][0] and self.w[i][0] not in free and abs(np.sum((self.P[i] - self.P[j])**2) - 2) < 1e-6:
                    for c in range(3):
                        add({3 * i + c: 1, 3 * j + c: 1}, 0, 1)
        up = np.r_[np.ones(N), np.full(N, cap)]
        low = np.zeros(2 * N)
        for f in fix:
            low[ix(f)] = 1
        for f in off:
            up[ix(f)] = 0
        M = coo_matrix(([v for r in R for v in r.values()], ([i for i, r in enumerate(R) for _ in r], [k for r in R for k in r])), shape=(len(R), 2 * N)).tocsr()
        w = np.ones(N) if weight is None else np.asarray(weight, float)
        z = milp(-np.r_[w, np.zeros(N)], constraints=LinearConstraint(M, np.array(lo) - 1e-9, np.array(hi) + 1e-9), integrality=np.r_[np.ones(N), np.zeros(N)], bounds=Bounds(low, up), options={"time_limit": seconds})
        if z.x is None:
            return z.status, None
        return z.status, {(i // 3, i % 3): float(z.x[N + i]) for i in range(N) if z.x[i] > .5}

    def label(self, f):
        i = self.w[f[0]][0]
        return f"{NAMES.get(i, i)}{f[0] - self.find(i, 0)}@{f[1]}"


def frame(n=2):
    """structure of the components, for the hand argument"""
    N = Neutral(n)
    print("components", len(N.w), "terms of W", len(N.mono))
    for i in N.neu:
        print(NAMES.get(i, i), [N.s["cl"][j] for j in N.ms[i]["mem"]][:1], [[l for l in np.round(N.s["P"][j] @ np.vstack([N.s["al"][o][1] for o in range(len(N.s["al"])) if o not in N.r["place"]]).T).astype(int).tolist()] for j in N.ms[i]["mem"]])
    st, x = N.clean(seconds=60)
    print("largest clean support", st, x and len(x), x and sorted(N.label(f) for f in x))


def spectrum(N, on, top=12, only=None):
    """{(kind, 6Y): (orders of the best pairing, number without mass)}: every copy of every component, exact integer rule, the values `on` = [(component, copy)]"""
    from asym_planes2_orders import Orders
    from scipy.optimize import linear_sum_assignment
    s, r = N.s, N.r
    P, cl, sm = s["P"], s["cl"], np.vstack([r["c"], r["w"]])
    o = Orders([(N.P[i], int(N.cl[i]), c) for i, c in on], top)
    out = {}
    for nm, y, _, A, B in kinds(s, r, np.zeros(len(P), int)):
        if only and (nm, y) not in only:
            continue
        X, Z = [(i, a) for i in A for a in range(3)], [(j, b) for j in B for b in range(3)]
        t = np.full((len(X), len(Z)), 99)
        for u, (i, a) in enumerate(X):
            for v, (j, b) in enumerate(Z):
                q = P[i] + P[j]
                q = q - np.linalg.pinv(sm) @ (sm @ q)
                z = o([(q, int(cl[i]), a), (0 * q, int(cl[j]), b)])
                t[u, v] = 99 if z is None or z < 0 else z
        u, v = linear_sum_assignment(np.where(t == 99, 1000, t))
        out[nm, y] = sorted(t[u, v].tolist()), t, X, Z
    return out


def hunt(seconds=8, top=12, tries=60, seed=1, dead="4,7,17"):
    """as `candidates`, only layouts with exactly one light Higgs pair, and random preferences among the neutral multiplets (bounded sample)"""
    N, out, rng = Neutral(), [], np.random.default_rng(int(seed))
    f = lambda i, c, k: (N.find(i, c), k)                                # noqa: E731
    base, lay = [f(33, c, c) for c in range(3)], []
    for b1, g1, g0, (a1, a2) in itertools.product(range(3), range(3), itertools.combinations(range(3), 2), itertools.permutations(range(3), 2)):
        on = [*base, f(28, 0, 0), f(23, 2 * g1, b1), *(f(23, 2 * g + 1, 0) for g in g0), f(13, 0, a1), f(13, 1, a2)]
        if spectrum(N, on, 2, [("(1,2)", 3.)])["(1,2)", 3.][0] == [2] * 5 + [99]:
            lay.append(((b1, g1, g0, a1, a2), on))
    print("layouts with one light Higgs pair", len(lay), [q[0] for q in lay if q[0][3:] == (0, 1)], flush=True)
    for _ in range(int(tries)):
        k, on = lay[rng.integers(len(lay))]
        cs = -(3 - k[3] - k[4]) % 3
        on = [*on, *(f(27, c, cs) for c in range(3))]
        off = [f(28, 1, q) for q in range(3)] + [f(28, 0, q) for q in (1, 2)] + [(i, q) for i in [N.find(23, c) for c in range(6)] for q in range(3) if (i, q) not in on]
        dead_ = [int(z) for z in dead.split(",") if z]
        off += [(i, q) for i, (z, _) in enumerate(N.w) for q in range(3) if z in dead_ or z == 33 and (i, q) not in on]
        w = {i: rng.choice([.2, 1., 4.]) for i in N.neu}
        w[21] = rng.choice([1., 6.])
        st, x = N.clean(on, off, seconds=float(seconds), free=(23, 33), weight=np.repeat([w[i] for i, _ in N.w], 3))
        if x is None:
            print(k, "none", st, flush=True)
            continue
        S = spectrum(N, list(x), int(top))
        lost = sum(z == 99 for v in S.values() for z in v[0])
        out.append((lost, k, x, {a: v[0] for a, v in S.items()}))
        print(lost, k, st, len(x), sorted(N.label(t) for t in x if t not in on), {f"{a} {y:g}": "".join(f"{z}x{c} " for z, c in sorted(collections.Counter(v[0]).items())) for (a, y), v in S.items()}, flush=True)
        pickle.dump(out, open(TMP / f"hunt{seed}.pkl", "wb"))


def lines(N):
    """matrix elements of every hidden root on the neutral fields: [(root, [(i, j)])] with weight j = weight i + root inside one multiplet"""
    our = np.vstack([N.r["c"], N.r["w"], N.r["Y"]])
    out = []
    for a in N.s["roots"]:
        if np.abs(our @ a).max() > 1e-6 or next(z for z in a if abs(z) > 1e-6) < 0:
            continue
        e = [(i, j) for i in range(len(N.w)) for j in range(len(N.w)) if N.w[i][0] == N.w[j][0] and np.abs(N.P[j] - N.P[i] - a).max() < 1e-6]
        out.append((a, e))
    return out


def balance(num=3, pick=0, top=4.):
    """a layout of `hunt` with sizes that solve D = 0 for the whole hidden group: linear program for the commuting part; the products joined by a root are cancelled by leaning T of one copy and by a full 3 x 3 matrix for A"""
    from scipy.optimize import linprog
    N = Neutral()
    q = sorted(pickle.load(open(TMP / f"hunt{num}.pkl", "rb")), key=lambda q: q[0])[int(pick)]
    lost, lay, on = q[:3]
    b1, g1, g0, *_ = lay
    e0, e1 = (g0[0], g0[1]) if g0[0] == g1 else (g0[1], g0[0]) if g0[1] == g1 else g0      # Psi of kind 2 has the components e0, e1; T of copy e1 leans on e0, so that T of copy g1 stays parallel to the other Psi
    lean, main = (N.find(33, e0), e1), (N.find(33, e1), e1)
    p0, p1 = (N.find(23, 2 * e0 + 1), 0), (N.find(23, 2 * e1 + 1), 0)
    keys = sorted({*on, lean})
    sv = np.linalg.svd(np.vstack([N.P, N.anom]), full_matrices=False)
    B = sv[2][sv[1] > 1e-6]
    A = np.array([N.P[i] for i, _ in keys]) @ B.T
    pos, n, best = {k: a for a, k in enumerate(keys)}, len(keys), None
    must = np.array([k != lean and N.w[k[0]][0] not in (3, 5) for k in keys], float)
    for xi, tau in itertools.product(np.arange(.2, 1.6, .1), np.arange(.6, float(top) + .1, .2)):
        E, b = np.c_[A.T, np.zeros(len(B))], -B @ N.anom / 12
        for k, v in ((p0, xi), (p1, xi), (main, tau), (lean, xi * xi / tau)):
            r = np.zeros(n + 1)
            r[pos[k]] = 1
            E, b = np.vstack([E, r]), np.r_[b, v]
        U = [np.r_[-np.eye(n)[a], 1] for a in range(n) if must[a]]
        gg = [np.r_[sum(np.eye(n)[pos[N.find(27, h), c]] for h in range(3) for c in range(3) if (N.find(27, h), c) in pos) - sum(np.eye(n)[pos[N.find(3, g), c]] for c in range(3) if (N.find(3, g), c) in pos), 0] for g in range(3)]     # each diagonal entry of A A+ above the length of G'': enough for a positive matrix
        z = linprog(np.r_[np.zeros(n), -1], A_eq=E, b_eq=b, A_ub=np.array(U + gg), b_ub=np.zeros(len(U) + 3), bounds=[(0, float(top))] * n + [(0, None)])
        if z.status == 0 and (best is None or z.x[-1] > best[0]):
            best = z.x[-1], z.x[:n], xi, tau
    if best is None:
        print("no sizes", lay)
        return
    m, x, xi, tau = best
    X = {k: float(np.sqrt(max(v, 0))) for k, v in zip(keys, x, strict=True) if v > 1e-9}
    X[p1] = -X[p1]
    a3, g3 = [N.find(3, c) for c in range(3)], [N.find(27, c) for c in range(3)]
    d3 = [next(k for k in range(3) if np.abs(N.P[a] @ s3 + N.P[g3[k]] @ s3).max() < 1e-6) for s3 in [next(q for _, q in N.s["al"] if len(q) == 2 and np.abs(q @ N.P[a3[0]]).max() > .1).T] for a in a3]
    cg = next(c for (i, c) in X if i in g3)
    v = np.array([X[g3[d3[g]], cg] for g in range(3)])
    M = np.outer(v, v)
    np.fill_diagonal(M, [sum(X.get((a, c), 0.)**2 for c in range(3)) for a in a3])
    w, u = np.linalg.eigh(M)
    assert w.min() > 0
    R = u @ np.diag(w**.5) @ u.T
    for g, c in itertools.product(range(3), repeat=2):
        X[a3[g], c] = float(R[g, c])
    X = {k: v for k, v in X.items() if abs(v) > 1e-9}
    keys, val = list(X), np.array(list(X.values()))
    c = np.abs(B @ (np.array([N.P[i] for i, _ in keys]).T @ val**2 + N.anom / 12)).max()
    o = max(abs(sum(element(N, a, i, j) * X[i, q] * X[j, q] for i, j in e for q in range(3) if (i, q) in X and (j, q) in X)) for a, e in lines(N))
    print("layout", lay, "values", len(X), "margin", round(m, 3), "largest size", round(max(val**2), 3), "D: commuting", c, "roots", o)
    print({N.label(k): round(t * t * np.sign(t), 3) for k, t in X.items()})
    pickle.dump((lay, X), open(TMP / f"point{num}_{pick}.pkl", "wb"))


def least(N, on, top):
    """function: least number of values in a product of outer fields [(field, copy)]; colour and weak weights projected out"""
    from asym_planes2_orders import Orders
    P, cl, sm = N.s["P"], N.s["cl"], np.vstack([N.r["c"], N.r["w"]])
    o = Orders([(N.P[i], int(N.cl[i]), c) for i, c in on], int(top))
    A = np.linalg.pinv(sm) @ sm

    def f(*ext):
        p = sum(P[i] for i, _ in ext)
        p = p - A @ p
        z = o([(p if k == 0 else 0 * p, int(cl[i]), c) for k, (i, c) in enumerate(ext)])
        return z if z is None or z >= 0 else "?"
    return f


def baryon(N, on):
    """is baryon number (Q 1/3, u and d -1/3, L, e and H_u 0) a charge of the gauge group that every value respects?  (answer, that charge, number of commuting charges without a value beyond colour, weak and Y)"""
    P, a = N.s["P"], at(N.s, N.r)
    rows, rhs = [*(N.P[i] for i, _ in on), *N.r["c"], N.r["w"]], [0.] * (len(on) + 3)
    for k, v in {"Q": 1, "u": -1, "d": -1, "L": 0, "e": 0, "Hu": 0}.items():
        for i in a[k]:
            rows.append(P[i])
            rhs.append(v / 3)
    b = np.linalg.lstsq(np.array(rows), np.array(rhs), rcond=None)[0]
    rank = lambda M: np.linalg.matrix_rank(np.array(M), tol=1e-6)        # noqa: E731
    return bool(np.abs(np.array(rows) @ b - rhs).max() < 1e-6), b, int(rank(P) - 4 - rank([N.P[i] for i, _ in on]))


def danger(N, on, top=6):
    """least number of values, best copies, in the terms that make the proton decay"""
    L, a = least(N, on, top), at(N.s, N.r)
    out = {}
    for nm in ("u d d", "Q Q Q L", "u u d e", "L Hu", "Q d L", "L L e"):
        f, best = [a[k] for k in nm.split()], None
        for t in itertools.product(*f):
            if nm in ("u d d", "L L e") and t[-2 if nm[0] == "u" else 0] > t[-1 if nm[0] == "u" else 1] or nm == "Q Q Q L" and t[:3] != (a["Q"][0],) * 3:
                continue
            for c in itertools.product(range(3), repeat=len(t)):
                z = L(*zip(t, c, strict=True))
                if z not in (None, "?") and (best is None or z < best):
                    best = z
            if best == 0:
                break
        out[nm] = best
    return out


def leaning(N, lay):
    """the extra component of T that cancels the root joining the two Psi of copy 0: (kinds e0, e1)"""
    g1, g0 = lay[1], lay[2]
    return (g0[0], g0[1]) if g0[0] == g1 else (g0[1], g0[0]) if g0[1] == g1 else g0


def level(N, lay, on, top=6.):
    """sizes with D = 0 for the whole hidden group: {(component, copy): value} or None; largest least size X"""
    from scipy.optimize import linprog
    e0, e1 = leaning(N, lay)
    lean, main = (N.find(33, e0), e1), (N.find(33, e1), e1)
    p0, p1 = (N.find(23, 2 * e0 + 1), 0), (N.find(23, 2 * e1 + 1), 0)
    keys, sv = sorted(on), np.linalg.svd(np.vstack([N.P, N.anom]), full_matrices=False)
    B, n, best = sv[2][sv[1] > 1e-6], len(keys), None
    A, pos = np.array([N.P[i] for i, _ in keys]) @ B.T, {k: a for a, k in enumerate(keys)}
    for ra in np.arange(.1, 1.01, .05):                                  # lean = ra x main;  Psi Psi = sqrt(lean main)
        E, b = np.c_[A.T, np.zeros(len(B))], -B @ N.anom / 12
        for u, v, c in ((p0, main, ra**.5), (p1, main, ra**.5), (lean, main, ra)):
            r = np.zeros(n + 1)
            r[pos[u]] += 1
            r[pos[v]] -= c
            E, b = np.vstack([E, r]), np.r_[b, 0]
        z = linprog(np.r_[np.zeros(n), -1], A_eq=E, b_eq=b, A_ub=np.c_[-np.eye(n), np.ones(n)], b_ub=np.zeros(n), bounds=[(0, float(top))] * n + [(0, None)])
        if z.status == 0 and z.x[-1] > 1e-3 and (best is None or z.x[-1] > best[0]):
            best = z.x[-1], z.x[:n]
    if best is None:
        return None
    X = {k: float(np.sqrt(v)) for k, v in zip(keys, best[1], strict=True)}
    X[p1] = -X[p1]
    worst = max(abs(sum(element(N, a, i, j) * X[i, q] * X[j, q] for i, j in e for q in range(3) if (i, q) in X and (j, q) in X)) for a, e in lines(N))
    assert worst < 1e-6, worst
    return X


def seek(seconds=10, tries=20, seed=1, top=9):
    """as `hunt`, only vacua where the string's own force on baryon number is broken (one E and one G' on at least), with the T that balances the two Psi on from the start: D = 0 is then a linear problem and one quadratic equality (`level`)"""
    N, out, rng = Neutral(), [], np.random.default_rng(int(seed))
    f = lambda i, c, k: (N.find(i, c), k)                                # noqa: E731
    base, lay, n = [f(33, c, c) for c in range(3)], [], collections.Counter()
    for b1, g1, g0, (a1, a2) in itertools.product(range(3), range(3), itertools.combinations(range(3), 2), itertools.permutations(range(3), 2)):
        on = [*base, f(28, 0, 0), f(23, 2 * g1, b1), *(f(23, 2 * g + 1, 0) for g in g0), f(13, 0, a1), f(13, 1, a2)]
        if spectrum(N, on, 2, [("(1,2)", 3.)])["(1,2)", 3.][0] == [2] * 5 + [99]:
            lay.append(((b1, g1, g0, a1, a2), on))
    for _ in range(int(tries)):
        k, on = lay[rng.integers(len(lay))]
        extra = [f(int(rng.choice([16, 21])), rng.integers(3), rng.integers(3))]
        e0, e1 = leaning(N, k)
        on = [*on, *extra, f(33, e0, e1)]
        off = [f(28, 1, q) for q in range(3)] + [f(28, 0, q) for q in (1, 2)] + [(i, q) for i in [N.find(23, c) for c in range(6)] for q in range(3) if (i, q) not in on]
        off += [(i, q) for i, (z, _) in enumerate(N.w) for q in range(3) if z == 33 and (i, q) not in on]
        w = {i: rng.choice([.2, 1., 4.]) for i in N.neu}
        st, x = N.clean(on, off, seconds=float(seconds), free=(23, 33), weight=np.repeat([w[i] for i, _ in N.w], 3))
        if x is None:
            n["none", st] += 1
            print(k, "none", st, flush=True)
            continue
        ok, _, left = baryon(N, x)
        n["exact" if ok else "broken", left] += 1
        X = level(N, k, list(x))
        if X is None:
            n["no sizes"] += 1
            print(k, "no sizes", ok, left, len(x), flush=True)
            continue
        Z = spectrum(N, list(x), int(top))
        lost, risk = sum(z == 99 for v in Z.values() for z in v[0]), danger(N, list(x))
        out.append((lost, k, x, {a: v[0] for a, v in Z.items()}, ok, left, risk, X))
        print(lost, k, "B exact" if ok else "B broken", "forces left", left, "least size", round(min(v * v for v in X.values()), 3), risk, len(x), sorted(N.label(t) for t in x if t not in on), {f"{a} {y:g}": "".join(f"{z}x{c} " for z, c in sorted(collections.Counter(v[0]).items())) for (a, y), v in Z.items()}, flush=True)
        pickle.dump(out, open(TMP / f"seek{seed}.pkl", "wb"))
    print(n)


def tensors(N):
    """W to four fields with its right-moving tensors and the signs of the hidden groups: [(term, coefficient)]"""
    from asym_planes2_tensors import EPS, C
    if not hasattr(N, "val"):
        N.val = [(t, float((EPS if len(t) == 3 else C)[tuple(k for _, k in t)] * group_sign(N, t))) for t in N.mono]
    return N.val


def invariance(seed=0):
    """control: W is invariant under every hidden root (largest change of W for random fields)"""
    N = Neutral()
    x = np.random.default_rng(int(seed)).normal(size=(len(N.w), 3))
    W = lambda x: sum(c * np.prod([x[f] for f in t]) for t, c in tensors(N))      # noqa: E731
    big = 0
    for a, e in lines(N):
        for up in (True, False):
            d = np.zeros_like(x)
            for i, j in e:
                p, q = (i, j) if up else (j, i)
                d[q] += element(N, a, i, j) * x[p]
            big = max(big, abs(W(x + 1e-5 * d) - W(x - 1e-5 * d)) / 2e-5)
    print("W", W(x), "largest change under", 2 * len(lines(N)), "roots", big)


def solve(N, on, var, tries=8, seed=0, noise=.05):
    """values of the fields `var` with D = 0 for the whole hidden group and F = 0 to four fields, all equations with their cancellations, by least squares from the linear sizes on `on`: (residual, {field: value}) or None"""
    from scipy.optimize import least_squares, linprog
    var = sorted(var)
    ix, nv, rows = {f: a for a, f in enumerate(var)}, len(var), collections.defaultdict(list)
    for t, c in tensors(N):
        for k in range(len(t)):
            r = t[:k] + t[k + 1:]
            if all(f in ix for f in r):
                rows[t[k]].append((c, [ix[f] for f in r]))
    R, c, J_ = [], [], []
    for a, l in enumerate(rows.values()):
        for v, r in l:
            R.append(a)
            c.append(v)
            J_.append(r + [nv] * (3 - len(r)))
    R, c, J_, nf = np.array(R, int), np.array(c), np.array(J_, int).reshape(-1, 3), len(rows)
    _, sv, vt = np.linalg.svd(np.vstack([N.P, N.anom]), full_matrices=False)
    B = vt[sv > 1e-6]
    A, d0, rt = np.array([N.P[i] @ B.T for i, _ in var]), B @ N.anom / 12, []
    for a, e in lines(N):
        l = [(element(N, a, i, j), ix[i, k], ix[j, k]) for i, j in e for k in range(3) if (i, k) in ix and (j, k) in ix]
        if l:
            rt.append(l)

    def res(x):
        y = np.r_[x, 1.]
        return np.r_[np.bincount(R, c * y[J_].prod(1), minlength=nf), A.T @ x**2 + d0, [sum(s * x[i] * x[j] for s, i, j in l) for l in rt]]

    def jac(x):
        y, J, K = np.r_[x, 1.], np.zeros((nf, nv + 1)), np.zeros((len(rt), nv))
        for k in range(3):
            np.add.at(J, (R, J_[:, k]), c * y[J_[:, [z for z in range(3) if z != k]]].prod(1))
        for a, l in enumerate(rt):
            for s, i, j in l:
                K[a, i] += s * x[j]
                K[a, j] += s * x[i]
        return np.vstack([J[:, :nv], 2 * A.T * x, K])
    k0 = sorted(f for f in on if f in ix)
    a0, m = A[[ix[f] for f in k0]], len(k0)
    z = linprog(np.r_[np.zeros(m), -1], A_eq=np.c_[a0.T, np.zeros(len(B))], b_eq=-d0, A_ub=np.c_[-np.eye(m), np.ones(m)], b_ub=np.zeros(m), bounds=[(0, 6)] * m + [(0, None)])
    if z.status:
        return None
    rng, best = np.random.default_rng(seed), None
    for tr in range(tries):
        x0 = rng.normal(size=nv) * noise * (tr > 0)
        for f, v in zip(k0, z.x, strict=False):
            x0[ix[f]] = np.sqrt(v) * rng.choice([-1, 1])
        try:
            q = least_squares(res, x0, jac, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=300)
        except np.linalg.LinAlgError:
            continue
        r = float(np.abs(res(q.x)).max())
        if best is None or r < best[0]:
            best = r, {f: float(q.x[a]) for f, a in ix.items() if abs(q.x[a]) > 1e-6}
        if r < 1e-10:
            break
    return best


def unbroken(N, X):
    """hidden generators (18 commuting, orthogonal to colour, weak and Y, and 34 roots) that leave the point invariant: (number, charges of Q, u, e under them)"""
    P, a, our = N.s["P"], at(N.s, N.r), np.vstack([N.r["c"], N.r["w"], N.r["Y"]])
    U = np.linalg.svd(P)[2][:np.linalg.matrix_rank(P)]
    v = np.linalg.svd(U - U @ np.linalg.pinv(our) @ our)
    U = v[2][:(v[1] > 1e-8).sum()]
    x = np.zeros((len(N.w), 3))
    for f, z in X.items():
        x[f] = z
    M = [((N.P @ c)[:, None] * x).ravel() for c in U]
    for r, e in lines(N):
        for up in (True, False):
            d = np.zeros_like(x)
            for i, j in e:
                p, q = (i, j) if up else (j, i)
                d[q] += element(N, r, i, j) * x[p]
            M.append(d.ravel())
    M = np.array(M)
    u, s, _ = np.linalg.svd(M)
    n = int((s < 1e-6).sum()) + max(0, len(M) - len(s))
    K = u[:, len(M) - n:].T[:, :len(U)] @ U
    return n, np.array([K @ P[a[k][0]] for k in ("Q", "u", "e")]).T


def spare(N, X):
    """physical massless pairs of neutral fields that carry baryon number, when it is exact: second derivative of W to four fields, eaten fields taken out; {charges: (number with this charge, number with the opposite one)}"""
    ok, b, _ = baryon(N, list(X))
    if not ok:
        return None
    P, a, nw, our = N.s["P"], at(N.s, N.r), len(N.w), np.vstack([N.r["c"], N.r["w"], N.r["Y"]])
    U = np.linalg.svd(P)[2][:np.linalg.matrix_rank(P)]
    v = np.linalg.svd(U - U @ np.linalg.pinv(our) @ our)
    U = v[2][:(v[1] > 1e-8).sum()]
    V = np.array([N.P[i] for i, _ in X]) @ U.T
    H = np.linalg.svd(V)[2][np.linalg.matrix_rank(V, tol=1e-6):] @ U
    F = np.array([H @ P[a[k][0]] for k in ("Q", "u", "e")])
    q = np.linalg.svd(F)[2][np.linalg.matrix_rank(F, tol=1e-6):] @ H
    ch, M, out, sec = np.c_[N.P @ b, N.P @ q.T], np.zeros((3 * nw, 3 * nw)), {}, collections.defaultdict(list)
    for t, c in tensors(N):
        for x, y in itertools.permutations(range(len(t)), 2):
            M[3 * t[x][0] + t[x][1], 3 * t[y][0] + t[y][1]] += c * np.prod([X.get(f, 0.) for k, f in enumerate(t) if k not in (x, y)])
    for i in range(nw):
        sec[tuple((np.round(ch[i], 3) + 0.).tolist())].append(i)
    for k, i0 in sec.items():
        if k[0] <= 0:
            continue
        j0 = sec.get(tuple(-z + 0. for z in k), [])
        r_, c_, G = [3 * i + z for i in i0 for z in range(3)], [3 * j + z for j in j0 for z in range(3)], []
        rk = np.linalg.matrix_rank(M[np.ix_(r_, c_)], tol=1e-6) if c_ else 0
        for r, e in lines(N):
            for up in (True, False):
                d = np.zeros((nw, 3))
                for i, j in e:
                    p, s = (i, j) if up else (j, i)
                    if s in i0:
                        d[s] += element(N, r, i, j) * np.array([X.get((p, z), 0.) for z in range(3)])
                G.append(d.ravel()[r_])
        g = np.linalg.matrix_rank(np.array(G), tol=1e-6)
        if len(r_) > rk + g:
            out[k] = int(len(r_) - rk - g), int(len(c_) - rk - g)
    return out


def heavy(N, X):
    """leading masses of matter from the exact tensors of the terms with one and two values: light H_u, light d, light L; copy of Q that holds the top; for every light L as H_d, the 3 numbers |mass| of the down quarks and the share of the top's Q in the heaviest; (rank of H_u L, rank of ~d d, results)"""
    from asym_planes2_tensors import EPS, C
    P, cl, a, sm = N.s["P"], N.s["cl"], at(N.s, N.r), np.vstack([N.r["c"], N.r["w"]])
    pr = np.eye(P.shape[1]) - np.linalg.pinv(sm) @ sm
    A = [(f, v) for f, v in X.items() if abs(v) > 1e-6]

    def matrix(rows, cols):
        M = np.zeros((3 * len(rows), 3 * len(cols)))
        for (u, i), (w, j) in itertools.product(enumerate(rows), enumerate(cols)):
            q = (P[i] + P[j]) @ pr
            for (f, x), (h, y) in itertools.combinations(A, 2):
                if np.abs(q + N.P[f[0]] + N.P[h[0]]).max() > 1e-3:
                    continue
                for ci, cj in itertools.product(range(3), repeat=2):
                    e = sorted([(int(cl[i]), ci), (int(cl[j]), cj), (int(N.cl[f[0]]), f[1]), (int(N.cl[h[0]]), h[1])])
                    if [z for z, _ in e] == [-1, 0, 1, 2]:
                        M[3 * u + ci, 3 * w + cj] += x * y * C[tuple(z for _, z in e)]
        return M
    null = lambda M, t=.02: (lambda z: z[2][int((z[1] > t * z[1][0]).sum()):])(np.linalg.svd(M))      # noqa: E731
    H, D_ = matrix(a["Hu"], a["L"]), matrix(a["~d"], a["d"])
    x = S2.table(P, N.r["c"], N.r["w"], N.r["Y"])
    c3 = [np.flatnonzero((np.abs(x - np.array(v)) < .01).all(1)) for v in ((1, 0, 0, 1), (0, 1, 0, -1))]
    colour = (np.linalg.svd(matrix(*c3))[1] / np.sqrt(3)).round(3).tolist()
    h, L, d = null(H.T), null(H), null(D_)
    if len(h) != 1 or len(d) != 3:
        return len(a["Hu"]) * 3 - len(h), 9 - len(d), colour, None
    U, h = np.zeros((3, 3)), h[0].reshape(-1, 3)
    for u, i in enumerate(a["Hu"]):
        q = (P[a["Q"][0]] + P[a["u"][0]] + P[i]) @ pr
        # colour and weak weights are projected out; the remaining value must be phi
        for f, x in A:
            if np.abs(q + N.P[f[0]]).max() < 1e-3:
                for i_, j, k in itertools.product(range(3), repeat=3):
                    e = sorted([(-1, i_), (int(cl[a["u"][0]]), j), (int(cl[i]), k), (int(N.cl[f[0]]), f[1])])
                    if [z for z, _ in e] == [-1, 0, 1, 2]:
                        U[i_, j] += h[u, k] * x * C[tuple(z for _, z in e)]
    q, up, _ = np.linalg.svd(U)
    top, T_ = q[:, 0], np.zeros((3, 3, len(L)))                          # Q copy, light d, light L
    pair = [(u, w) for (u, i), (w, j) in itertools.product(enumerate(a["d"]), enumerate(a["L"])) if np.abs((P[a["Q"][0]] + P[i] + P[j]) @ pr).max() < 1e-3]
    for (u, w), i_, j, k in itertools.product(pair, range(3), range(3), range(3)):
        T_[i_] += EPS[i_, j, k] * np.outer(d[:, 3 * u + j], L[:, 3 * w + k])
    # the H_d (a light L) whose down quark mass sits most in the doublet of the top
    best = None
    rng = np.random.default_rng(0)
    from scipy.optimize import minimize
    def miss(v):
        M = T_ @ (v / np.linalg.norm(v))
        z = np.linalg.svd(M)
        return 1 - (z[0][:, 0] @ top)**2 * z[1][0]**2 / max((z[1]**2).sum(), 1e-12) + .05 * (z[1][0] < 1e-3)
    for _ in range(12):
        z = minimize(miss, rng.normal(size=len(L)), method="Nelder-Mead", options={"maxiter": 600})
        if best is None or z.fun < best[0]:
            v = z.x / np.linalg.norm(z.x)
            m = np.linalg.svd(T_ @ v)
            best = float(z.fun), m[1].round(4).tolist(), float((m[0][:, 0] @ top)**2)
    return 5, 6, colour, {"up": up.round(4).tolist(), "down with the best H_d": best[1], "share of the top's Q in the bottom": round(best[2], 4)}


def flat(seconds=8, tries=40, seed=1, free=1, noise=.05, plane=0):
    """vacua with one light Higgs pair, baryon number exact at first, and A in a single copy: then neutral pairs with baryon number +-1 stay massless and can break that force at any lower scale"""
    N, rng, out, n = Neutral(), np.random.default_rng(int(seed)), [], collections.Counter()
    f = lambda i, c, k: (N.find(i, c), k)                                # noqa: E731
    lay = []
    for b1, g1, g0, (a1, a2) in itertools.product(range(3), range(3), itertools.combinations(range(3), 2), itertools.permutations(range(3), 2)):
        on = [*(f(33, c, c) for c in range(3)), f(28, 0, 0), f(23, 2 * g1, b1), *(f(23, 2 * g + 1, 0) for g in g0), f(13, 0, a1), f(13, 1, a2)]
        if spectrum(N, on, 2, [("(1,2)", 3.)])["(1,2)", 3.][0] == [2] * 5 + [99]:
            lay.append(((b1, g1, g0, a1, a2), on))
    for _ in range(int(tries)):
        k, on = lay[rng.integers(len(lay))]
        ca = int(rng.integers(3))
        lean = f(33, leaning(N, k)[0], leaning(N, k)[1])
        off = [f(28, 1, q) for q in range(3)] + [f(28, 0, q) for q in (1, 2)]
        for i, (z, _) in enumerate(N.w):
            off += [(i, q) for q in range(3) if z in (16, 21, 17) or z in (33, 23) and (i, q) not in on or z == 3 and (q != ca if not int(plane) else i == f(3, ca, 0)[0])]
        soft = {(i, q) for i, (z, _) in enumerate(N.w) for q in range(3) if not int(plane) and z == 3 and (q - ca) % 3 < int(free)}     # copies where A may grow in the solution
        if int(plane):                                                   # A in the three copies but only along two of its three directions: all colour pairs heavy, fewer spare pairs
            cs = -(3 - k[3] - k[4]) % 3
            two = [z for z in range(3) if z != ca]
            on = [*on, *(f(3, two[int(rng.integers(2))], q) for q in range(3)), *(f(27, z, cs) for z in two if rng.integers(2))]
        w = {i: rng.choice([.2, 1., 4.]) for i in N.neu}
        st, x = N.clean(on, off, seconds=float(seconds), free=(3, 23, 27, 33), weight=np.repeat([w[i] for i, _ in N.w], 3))
        if x is None:
            n["none", st] += 1
            continue
        dead = {t for t in off if N.w[t[0]][0] != 28} | {(i, q) for i, (z, _) in enumerate(N.w) for q in range(3) if z in (5, 6, 7) and (i, q) not in x}
        var = {(i, q) for i in range(len(N.w)) for q in range(3)} - dead - {f(28, 1, q) for q in range(3)} - {f(28, 0, q) for q in (1, 2)} | {lean} | soft
        s = solve(N, list(x), var, 6, int(rng.integers(10**6)), float(noise))
        if s is None or s[0] > 1e-9:
            n["not solved"] += 1
            print(k, ca, "not solved", s and s[0], flush=True)
            continue
        q, (u, _) = spare(N, s[1]), unbroken(N, s[1])
        n["solved"] += 1
        print(len(out), k, ca, "residual", s[0], "values", len(s[1]), "above .1", sum(abs(v) > .1 for v in s[1].values()), "unbroken", u, "spare", q, sorted({NAMES[N.w[i][0]] for i, _ in s[1]}), "matter", heavy(N, s[1]), flush=True)
        out.append((k, s[1], u, q))
        pickle.dump(out, open(TMP / f"flat{seed}.pkl", "wb"))
    print(n)


class Weigh:
    """largest product of values for given outer fields: integer programme of `Orders` with the weight -ln(0.317 g |value|) of every value; answers (number of values, product of the |value|)"""

    def __init__(self, N, X, top=12, g=.836, least_=.01):
        from asym_planes2_orders import Orders
        X = {k: abs(v) for k, v in X.items() if abs(v) > least_}
        self.N, self.v = N, np.array(list(X.values()))
        self.o = Orders([(N.P[i], int(N.cl[i]), c) for i, c in X], top)
        self.c = np.r_[np.maximum(-np.log(.317 * g * self.v), .02), np.zeros(12)]
        sm = np.vstack([N.r["c"], N.r["w"]])
        self.A, self.memo = np.linalg.pinv(sm) @ sm, {}

    def __call__(self, *ext):
        from scipy.optimize import Bounds, LinearConstraint, milp
        P, cl, o = self.N.s["P"], self.N.s["cl"], self.o
        p = sum(P[i] for i, _ in ext)
        p = p - self.A @ p
        key = (*np.round(p, 3) + 0., *sorted((int(cl[i]), c) for i, c in ext))
        if key in self.memo:
            return self.memo[key]
        self.memo[key] = None
        if np.abs(p - (p @ o.B.T) @ o.B).max() > 1e-6:
            return None
        b = np.zeros(o.A.shape[0])
        b[:o.o] = p @ o.B.T
        for i, a in ext:
            if cl[i] < 0:
                b[o.o + 9 + a] += 1
            else:
                b[o.o + 3 * cl[i] + a] += 1
                b[o.o + 9:o.o + 12] += 1 / 3
        b[o.o + 9:o.o + 12] -= 1
        n, t = o.n, o.top
        hi, lo = np.r_[np.full(n, t), np.full(9, t + len(ext)), np.full(3, 2. * t + 6)], np.r_[np.zeros(n + 9), np.full(3, -2. * t - 6)]
        r = milp(self.c, constraints=[LinearConstraint(o.A, -b - 1e-6, -b + 1e-6), LinearConstraint(np.r_[np.ones(n), np.zeros(12)][None], 0, t)], integrality=np.ones(n + 12), bounds=Bounds(lo, hi), options={"time_limit": 5, "mip_rel_gap": .02})
        if r.x is not None:
            k = np.round(r.x[:n])
            self.memo[key] = int(k.sum()), float(np.prod(self.v**k))
        return self.memo[key]


def scale(z, x):
    """mass in GeV of a term (n, product of values) at 1/alpha = x: the convention of core-m56"""
    g = (4 * np.pi / x)**.5
    return 1.94e17 * g / .317 * (.317 * g)**z[0] * z[1]


def full(name, top=12):
    """one point with D = F = 0: masses of all pairs with the real sizes, terms that destroy the proton, forces"""
    import core_m56 as M
    from a2cubed_5_proton import LIMIT
    from scipy.optimize import linear_sum_assignment
    N = Neutral()
    lay, X = pickle.load(open(TMP / f"{name}.pkl", "rb"))
    W, a = Weigh(N, X, int(top)), at(N.s, N.r)
    S, best = [], {}
    for nm, y, _, A, B in kinds(N.s, N.r, np.zeros(len(N.s["P"]), int)):
        U, V = [(i, k) for i in A for k in range(3)], [(j, k) for j in B for k in range(3)]
        Z = [[None if u == v else W(u, v) for v in V] for u in U]        # a doublet has no mass with itself (antisymmetric)
        c = np.array([[60. if z is None else -np.log(scale(z, 18.) / 1e18) for z in r] for r in Z])
        i, j = linear_sum_assignment(c)
        v = sorted((Z[k][m] for k, m in zip(i, j, strict=True)), key=lambda z: -scale(z, 18.) if z else 0)
        S.append((nm, y, v))
        print(nm, y, [f"{z[0]}: {scale(z, 18.):.0e}" if z else "none" for z in v], flush=True)
    for nm in ("u d d", "Q d L", "L L e", "Q Q Q L", "u u d e"):
        for t in itertools.product(*(a[k] for k in nm.split())):
            for c in itertools.product(range(3), repeat=len(t)):
                z = W(*zip(t, c, strict=True))
                if z and (nm not in best or scale(z, 18.) > scale(best[nm], 18.)):
                    best[nm] = z
    ok, b, _ = baryon(N, [k for k, v in X.items() if abs(v) > .01])
    if ok:                                                               # baryon number exact: one more neutral field E with baryon number 1
        E = [i for i in a["N"] if N.s["P"][i] @ b > .9]
        for t in itertools.product(a["u"], a["d"], a["d"], E):
            for c in itertools.product(range(3), repeat=4):
                z = W(*zip(t, c, strict=True))
                if z and ("u d d E" not in best or scale(z, 18.) > scale(best["u d d E"], 18.)):
                    best["u d d E"] = z
    print("baryon number exact" if ok else "baryon number broken", "largest term", best, flush=True)
    for ms in (1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15):
        b = (99, 0)
        for x in np.arange(6, 32, 1.):
            q = [(nm, y, 0, [(None, None) if z is None else (z[0], scale(z, x)) for z in (v[:-1] if (nm, y) == ("(1,2)", 3.) else v)]) for nm, y, v in S]
            b = min(b, (round(M.forces(q, 5 / 3, ms, x), 2), float(x)))
        g = (4 * np.pi / b[1])**.5
        c = {k: g * (.317 * g)**z[0] * z[1] for k, z in best.items()}
        print(f"m_S {ms:.0e} miss {b[0]} at 1/alpha {b[1]}; proton by u d d x Q d L: {c.get('u d d', 0) * c.get('Q d L', 0) / ms**2 / LIMIT:.1e} times the limit" + (f"; largest E = {LIMIT * ms**2 / (c['Q d L'] * c['u d d E'] * .317 * g):.1e} units" if "u d d E" in c else ""), flush=True)
    phi = abs(X.get((N.find(28, 0), 0), 0.))
    print("top at the string scale, 1/alpha 12, 16, 20:", [round(1.58057 * 2 / x * phi, 2) for x in (12, 16, 20)], "phi", round(phi, 3))
    pickle.dump((S, best), open(TMP / f"full_{name}.pkl", "wb"))


def rest(name, top=12):
    """a point with exact baryon number: moduli, first terms of F that touch a flat direction, and the pairs of fractional charge that need one more field E or G' (baryon number +-1, massless) for their mass"""
    from scipy.optimize import linear_sum_assignment
    N = Neutral()
    lay, X = pickle.load(open(TMP / f"{name}.pkl", "rb"))
    W, P, nw = Weigh(N, X, int(top)), N.s["P"], len(N.w)
    M, G = np.zeros((3 * nw, 3 * nw)), []
    for t, c in tensors(N):
        for x, y in itertools.permutations(range(len(t)), 2):
            M[3 * t[x][0] + t[x][1], 3 * t[y][0] + t[y][1]] += c * np.prod([X.get(f, 0.) for k, f in enumerate(t) if k not in (x, y)])
    u, s, _ = np.linalg.svd(M)
    K = u[:, (s > 1e-5).sum():]
    for q, e in lines(N):
        for up in (True, False):
            d = np.zeros((nw, 3))
            for i, j in e:
                p, o = (i, j) if up else (j, i)
                d[o] += element(N, q, i, j) * np.array([X.get((p, k), 0.) for k in range(3)])
            G.append(d.ravel())
    for i in range(P.shape[1]):
        G.append(np.array([[N.P[m][i] * X.get((m, k), 0.) for k in range(3)] for m in range(nw)]).ravel())
    g = np.linalg.svd(np.array(G).T, full_matrices=False)
    g = g[0][:, g[1] > 1e-6]
    K = np.linalg.svd(K - g @ (g.T @ K), full_matrices=False)
    K = K[0][:, K[1] > 1e-6]
    print(name, lay, {N.label(f): round(v, 3) for f, v in sorted(X.items()) if abs(v) > .01})
    print("matter", heavy(N, X), "unbroken hidden generators", unbroken(N, X)[0], "spare", spare(N, X))
    print("neutral fields", 3 * nw, "massive", int((s > 1e-5).sum()), "eaten", g.shape[1], "flat", K.shape[1])
    f = []
    for i, (_, j) in enumerate(N.w):
        for k in range(3):
            if (z := W((j, k))) and np.linalg.norm(K[3 * i + k]) > 1e-3:
                f.append((z[0], round(scale(z, 12.) / scale((1, 1.), 12.), 7), N.label((i, k))))
    print("first terms of F along flat directions: (values, size relative to one value, field)", sorted(f, key=lambda z: (z[0], -z[1]))[:8], flush=True)
    E = [(j, k) for q, j in N.w if q in (16, 21) for k in range(3)]
    size = lambda z: -np.log(scale(z, 12.) / 1e18)                       # noqa: E731
    for nm, y, _, A, B in kinds(N.s, N.r, np.zeros(len(P), int)):
        if (nm, y) not in (("(1,2)", 0.), ("(3,1)", 1.), ("(1,1)", 3.)):
            continue
        U, V = [(i, k) for i in A for k in range(3)], [(i, k) for i in B for k in range(3)]
        a = np.array([[60. if p == q or (z := W(p, q)) is None else size(z) for q in V] for p in U])
        b = np.array([[min((size(z) for e in E if p != q and (z := W(p, q, e))), default=60.) for q in V] for p in U])
        i, j = linear_sum_assignment(np.minimum(a, b + 16))
        print(nm, y, "GeV at 1/alpha 12:", sorted(f"{1e18 * np.exp(-a[p, q]):.0e}" if a[p, q] < 59 else f"E x {1e18 * np.exp(-b[p, q]):.0e}" if b[p, q] < 59 else "none" for p, q in zip(i, j, strict=True)), flush=True)


def loose(name):
    """forces of a point of `full` when 3 or 4 pairs of weak doublets of charge +-1/2 weigh only m_2 < m_S (fermions alone below m_S)"""
    import core_m56 as M
    S, _ = pickle.load(open(TMP / f"full_{name}.pkl", "rb"))
    old, g = M.bare, .5 * M.shifts2("(1,2)", 0.)
    for n, m2 in itertools.product((3, 4), (1e3, 1e5, 1e7, 1e9, 1e11)):
        out = []
        for ms in (1e9, 1e10, 1e11, 1e12, 1e13):
            ex = 2 * n * g * 2 / 3 * max(0, np.log(ms / m2)) / 2 / np.pi
            M.bare = lambda x, a, b, ex=ex: old(x, a, b) - ex
            out.append(min((round(M.forces([(nm, y, 0, [(None, None) if z is None else (z[0], scale(z, x)) for z in (v[:-1] if (nm, y) == ("(1,2)", 3.) else v)]) for nm, y, v in S], 5 / 3, ms, x), 2), float(x)) for x in np.arange(4, 30, 1.)))
        M.bare = old
        print(n, f"pairs at {m2:.0e} GeV; m_S 1e9 to 1e13: (miss, 1/alpha)", out, flush=True)


def save():
    """small data file: the point, its orders and the survey"""
    N = Neutral()
    out = {"string": {"lattice": N.s["lattice"], "shift": [int(z) for z in N.s["v"]]}}
    for name in ("flatq_6", "flatp_0"):
        lay, X = pickle.load(open(TMP / f"{name}.pkl", "rb"))
        S, best = pickle.load(open(TMP / f"full_{name}.pkl", "rb"))
        out[name] = {"layout": lay, "values [multiplet, component, copy, value]": [[NAMES[N.w[i][0]], i - N.find(N.w[i][0], 0), k, v] for (i, k), v in sorted(X.items())],
                     "pairs {kind: [number of values, product of values]}": {f"{a} {y:g}": v for a, y, v in S}, "largest terms": best}
    p = Path(__file__).resolve().parent.parent / "data" / "core_third.json"
    p.write_text(json.dumps(out, default=float, indent=0) + "\n")
    print(p, p.stat().st_size)


def check(num=3, pick=0, top=9, ftop=9):
    """a point of `balance`: F of every neutral field, light Higgs and light d, masses of matter, dangerous terms"""
    N = Neutral()
    lay, X = pickle.load(open(TMP / f"point{num}_{pick}.pkl", "rb"))
    on = list(X)
    F = collections.defaultdict(float)
    for t in N.mono:                                                     # terms of three and four fields, unit coefficients
        for k in range(len(t)):
            F[t[k]] += abs(np.prod([X.get(f, 0.) for f in t[:k] + t[k + 1:]]))
    print("largest F from terms of three and four fields", max(F.values()), flush=True)
    L = least(N, on, ftop)
    c = {}
    for i, (_, j) in enumerate(N.w):
        for k in range(3):
            c.setdefault(L((j, k)), []).append(N.label((i, k)))
    print("values in the first term of F", {str(k): (len(v), v[:12]) for k, v in c.items()}, flush=True)
    our = np.vstack([N.r["c"], N.r["w"], N.r["Y"]])
    al = [a for a, _ in lines(N)]
    V = np.array([N.P[i] for i, _ in on])
    print("rank of the charges on", np.linalg.matrix_rank(V, tol=1e-6), "of", N.P.shape[1] - len(our), "hidden roots", len(al), flush=True)
    a = at(N.s, N.r)
    L = least(N, on, top)
    name = lambda i: next(f"{q}.{N.ms[q]['mem'].index(i)}" for q in range(len(N.ms)) if i in N.ms[q]["mem"])      # noqa: E731
    f = lambda i, k: f"{name(i)}@{k}"                                    # noqa: E731
    H, D_ = [(i, k) for i in a["Hu"] for k in range(3)], [(i, k) for i in a["L"] for k in range(3)]
    print("L / H_d ->", [f(*x) for x in D_])
    for h in H:
        print("  H_u", f(*h), [L(h, x) for x in D_], flush=True)
    d, dd = [(i, k) for i in a["d"] for k in range(3)], [(i, k) for i in a["~d"] for k in range(3)]
    print("d ->", [f(*x) for x in d])
    for h in dd:
        print("  ~d", f(*h), [L(h, x) for x in d], flush=True)
    for h in H:
        print("up with", f(*h), [[L((a["Q"][0], i), (a["u"][0], k), h) for k in range(3)] for i in range(3)], flush=True)


def index(N):
    """[{factor: component number}] of every neutral component: 0, 1, 2 in a triplet or antitriplet (dual bases), 0, 1 in a doublet, 0..3 in the 4bar of SU(4), a pair in its sextet; the key is the place of the factor among the simple roots"""
    if not hasattr(N, "ix"):
        al, out = [(n, np.asarray(a)) for n, a in N.s["al"]], []
        four = next(i for i, (n, _) in enumerate(al) if n in ("A3", "D3"))
        W4 = [N.P[k] for k, (q, _) in enumerate(N.w) if q == 6]
        hw = [np.round(al[four][1] @ w).astype(int).tolist() for w in W4]
        for k, (q, _) in enumerate(N.w):
            d = {}
            for f, (n, a) in enumerate(al):
                l = tuple(np.round(a @ N.P[k]).astype(int))
                if not any(l):
                    continue
                if n == "A1" and any(l):
                    d[f] = 0 if l[0] > 0 else 1
                elif n == "A2":
                    d[f] = {(1, 0): 0, (-1, 1): 1, (0, -1): 2, (-1, 0): 0, (1, -1): 1, (0, 1): 2}[l]
                elif n in ("A3", "D3") and any(l):
                    d[f] = hw.index(list(l)) if q in (6, 7) else next(t for t in itertools.combinations(range(4), 2) if [-x - y for x, y in zip(hw[t[0]], hw[t[1]], strict=True)] == list(l))
            out.append(d)
        N.ix, N.four = out, four
    return N.ix


def eps(p):
    return round(float(np.linalg.det(np.eye(len(p))[list(p)]))) if len(set(p)) == len(p) else 0


def group_sign(N, t):
    """sign of one term of W from the invariants of the hidden groups: eps for two doublets, three triplets and sextet with two 4bar; +1 for triplet with antitriplet"""
    ix, s, v = index(N), 1, collections.defaultdict(list)
    for i, _ in t:
        for f, c in ix[i].items():
            v[f].append(c)
    for f, l in v.items():
        n = N.s["al"][f][0]
        if n == "A1":
            s *= eps(l)
        elif n == "A2" and len(l) == 3:
            s *= eps(l)
        elif n in ("A3", "D3"):
            q = next(c for c in l if isinstance(c, tuple))
            a, b = [c for c in l if not isinstance(c, tuple)]
            s *= 1 if (a, b) == q else -1
    return s


def element(N, a, i, j):
    """sign of the matrix element of the root a (weight j = weight i + a) in the bases of `index`"""
    ix = index(N)
    f = next(f for f in range(len(N.s["al"])) if np.abs(np.asarray(N.s["al"][f][1]) @ a).max() > .1)
    u, v = ix[i][f], ix[j][f]
    if isinstance(u, tuple):                                             # dual of the 4bar: V^(ik) -> - V^(jk)
        k = next(c for c in u if c in v)
        return -float((1 if u[0] < k or u[1] == k else -1) * (1 if v[1] == k else -1))
    if N.s["al"][f][0] == "A2" and tuple(N.ms[N.w[i][0]]["lab"][1 + sum(q not in N.r["place"] for q in range(f + 1))]) == (0, 1):
        return -1.
    return 1.


def show(n=2, m=0):
    s, r = one(n, m)
    ms, names = multiplets(s, r)
    print(names, "U(1)", len(ms[0]["u"]), "multiplets", len(ms))
    for i, q in sorted(enumerate(ms), key=lambda q: (q[1]["lab"][0], q[1]["lab"][1], q[1]["Y"], q[1]["cl"])):
        print(i, "U" if q["cl"] < 0 else q["cl"], "col", q["lab"][0], "weak", q["lab"][1][0], "6Y", q["Y"], "hidden", " ".join("." if not any(l) else f"{a}{l}".replace(" ", "") for a, l in zip(names[2:], q["lab"][2:], strict=True)), "dim", len(q["mem"]))


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
