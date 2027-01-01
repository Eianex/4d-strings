# ruff: noqa: E501, I001, E731, E741, N803, N806
"""build-topgap: which visible group separates the top from the bottom and the tau (report build-topgap.md)

groups A B : contents A..B-1 of the cleaned lists of build-nolock: the visible forces of every three-family string (colour, weak, right-handed partner)
sectors    : halves of the flipped SU(5) strings of build-onesix where the families are born
steps WHICH : those strings (S0..S12; WHICH = all or a number; needs local/nolock/flip_10.pkl, build_onesix.py flipped 10): first-order collisions of every Higgs, and how many neutral fields join H_u with H_d
direct K ..: strings of the lists K with the lock and no force that turns u into d
weak8 K_NUM ..: hidden eights with weak force and what can give them a mass
matrices WHICH X CLOCK FIELDS NUS : orders of the nine masses with a largest set of fields with D = F = 0; WHICH = number of a flipped string, or K_NUM
"""
import collections
import pickle
import sys

import numpy as np
from build_nolock import D, KIND, Mother, NoSusy, Place, lock, readings

C = collections.Counter


def places(s, three):
    """for every place of our forces: names of the factors of colour and weak force, of the force that turns u into d, and whether a root turns a quark into a lepton"""
    R, out = readings(s), []
    for v in three:
        S = np.array(R[v])
        g = np.round(2 * s.roots @ S.T).astype(int)
        fac = lambda q, g=g: sorted({n for n, r, w in s.G for x in s.roots[(g == 2 * q).all(1) | (g == -2 * q).all(1)] if np.abs(r @ x).max() > 1e-6})
        right, lq = fac(KIND["d"] - KIND["u"]), fac(KIND["Q"] - KIND["L"])
        out.append((v[0], v[1], tuple(right), tuple(lq), "A7@2" in lock(s, S[2])))
    return out


def spot(s, three):
    """the place of our forces with the lock in SU(8), without a root that turns u into d if there is one"""
    P = places(s, three)
    return next((i for i, q in enumerate(P) if q[4] and not q[2]), next(i for i, q in enumerate(P) if q[4]))


def groups(a, b):
    n, m = C(), C()
    for k in range(int(a), int(b)):
        M = Mother(k)
        here = C()
        for _num, (_row, d, e, three, _lk) in enumerate(pickle.load(open(D + f"good{k}.pkl", "rb"))):
            s = NoSusy(M, d, *e).spectrum()
            P = set(places(s, three))
            n["strings"] += 1
            for q in P:
                m[q] += 1
            best = max(P, key=lambda q: (q[4], not q[2]))
            here[best] += 1
        for q, v in here.items():
            n[q] += v
        print("content", k, "V", M.V, dict(here), flush=True)
    for q, v in sorted(n.items(), key=str):
        print("best place", v, q)
    for q, v in sorted(m.items(), key=str):
        print("any place", v, q)


UP, DOWN = np.array([0, 0, 0, -1]), np.array([0, 0, 1, -1])                  # H_u and H_d, the component that closes Q u H_u, L nu H_u and Q d H_d, L e H_d
ETA = np.array([0] * 6 + [3] * 3)                                           # a scalar of one hand and the fermion that its collision sees


class Ladder:
    """a flipped SU(5) string: families as multiplets of SU(5), Higgs fields, first-order collisions"""
    def __init__(self, s, p):
        from build_loop20_forces import Hol
        from build_onesix import zero
        self.s, self.p = s, p
        self.A4 = next((x for m, x, w in s.G if m == "A4" and w == 1), p.S[[0, 1, 3]])      # SU(5), or our colour and weak roots
        self.perp = np.eye(33) - np.linalg.pinv(self.A4) @ self.A4
        self.al, _ = p.neutral()
        one = np.abs(p.b[self.al] @ self.A4.T).max(1) < 1e-6
        self.on = zero(p, self.al)                                         # all that can be on with D = 0, the 10 and 10b that break included
        self.one = zero(p, self.al[one])                                   # the same, without them
        self.O, self.O1 = (Hol(p.b[x], p.br[x], 4) for x in (self.on, self.one))
        self.nu = np.flatnonzero((p.lf == 0).all(1) & (np.abs(p.f @ self.A4.T).max(1) > 1e-6))
        self.H = {q: np.flatnonzero((p.lb == 2 * v).all(1)) for q, v in (("u", UP), ("d", DOWN))}
        F = p.F
        self.T = {"up": p.terms(F["Q"], F["u"], self.H["u"]), "nu": p.terms(F["L"], self.nu, self.H["u"]), "down": p.terms(F["Q"], F["d"], self.H["d"]), "lepton": p.terms(F["L"], F["e"], self.H["d"])}

    def who(self, i):
        """the multiplet of SU(5) of fermion i: charges outside SU(5) and right labels"""
        return tuple(np.round(72 * self.p.f[i] @ self.perp).astype(int).tolist()) + tuple(self.p.fr[i].tolist())

    def mu(self, a, b, O):
        """least number of fields of one hand in the mass H_u H_d (9: none up to 4; 8: H_u and H_d are not of the same hand, no such mass)"""
        p = self.p
        if min(p.br[a, 6:].sum(), p.br[b, 6:].sum()) < 6:
            return 8
        return O.least(-(p.b[a] + p.b[b] + self.r), -(p.br[a] + p.br[b] - 2 * ETA))

    def both(self, a, b, on):
        """least number of fields, each as itself or conjugate, with the charge of H_u H_d (charges only; 9: none up to 3)"""
        if on not in self.memo:
            P = np.round(72 * self.p.b[getattr(self, on)]).astype(np.int64)
            k = np.unique(np.r_[P @ self.w, -P @ self.w])
            self.memo[on] = k, np.unique(k[:, None] + k[None])
        k, k2 = self.memo[on]
        t = -int(np.round(72 * (self.p.b[a] + self.p.b[b] + self.r)).astype(np.int64) @ self.w)
        return 0 if t == 0 else 1 if t in k else 2 if t in k2 else 3 if np.isin(t - k, k2).any() else 9


def steps(which="all"):
    from build_onesix import strings5
    tot = C()
    for n, (_a, s, p) in enumerate(strings5("10")):
        if which != "all" and int(which) != n:
            continue
        x = Ladder(s, p)
        x.w, x.memo = np.random.default_rng(5).integers(1, 2**50, 33, dtype=np.int64), {}
        x.r = next(r for r in s.roots if (np.round(2 * p.g * r @ p.S.T).astype(int) == (0, 0, -2, 4)).all())      # weak root: turns the component of H_d into the one opposite to H_u
        ten, five = {x.who(i) for i in x.nu} & {x.who(i) for i in p.F["Q"]}, {x.who(i) for i in p.F["u"]} & {x.who(i) for i in p.F["L"]}
        by = {q: collections.defaultdict(list) for q in x.T}
        for q, T in x.T.items():
            for i, j, l in T:
                by[q][l].append((x.who(i), x.who(j)))
        fam = lambda q, l, by=by, ten=ten, five=five: [(a, b) for a, b in by[q][l] if (a in ten and b in (five if q == "up" else ten)) or (q == "lepton" and a in five) or (q == "nu" and a in five and b in ten)]
        hand = lambda l, p=p: int(p.br[l, 6:].sum()) // 6
        sec = {}
        for i in np.r_[p.F["Q"], p.F["u"], p.F["d"], p.F["L"], p.F["e"]]:
            sec[x.who(i)] = int(s.out["f"][2][i, 2])
        cnt, seen = C(), collections.defaultdict(list)
        for a in x.H["u"]:
            tops = fam("up", a)
            if not tops:
                continue
            assert sorted((b, c) for c, b in by["nu"][a] if b in ten and c in five) == sorted(tops)               # the neutrino goes in the collision of the top
            cnt["H_u with a top"] += 1
            own = [b for b in x.H["d"] if (np.abs(p.b[a] + p.b[b] + x.r).max() < 1e-6) and (p.br[a] == -p.br[b]).all()]
            assert len(own) == 1
            cnt["H_u* itself gives a down or lepton mass at first order"] += bool(fam("down", own[0]) or fam("lepton", own[0]))
            o = fam("down", own[0]), fam("lepton", own[0])
            print("   H_u", int(a), "top sectors", [(sec[q], sec[u]) for q, u in tops], "| H_u* gives downs", [(sec[q], sec[d]) for q, d in o[0]], "leptons", [(sec[q], sec[e]) for q, e in o[1]], "| sharing the 10 or 5b of the top:", sum(y[0] in tops[0] for z in o for y in z))
            cnt["H_u*: number of downs, leptons", len(o[0]), len(o[1])] += 1
            good = []
            for b in x.H["d"]:
                dn, ta = ([y for y in fam(q, b) if any(y[0] == t[z] for t in tops)] for q, z in (("down", 0), ("lepton", 1)))
                if dn or ta:
                    good.append((int(b), hand(b), len(dn), len(ta), x.mu(a, b, x.O1), x.mu(a, b, x.O), x.both(a, b, "one"), x.both(a, b, "on")))
            full = [g for g in good if g[2] and g[3]]
            cnt["one H_d gives bottom and tau to the family of the top"] += bool(full)
            cnt["bottom by one H_d, tau by another"] += not full and any(g[2] for g in good) and any(g[3] for g in good)
            cnt["bottom only"] += any(g[2] for g in good) and not any(g[3] for g in good)
            cnt["tau only"] += any(g[3] for g in good) and not any(g[2] for g in good)
            cnt["neither"] += not good
            for g in good:
                cnt["fields that join H_u and that H_d, any hand", g[7]] += 1
            seen[hand(a), tuple(g[1:] for g in good)].append((int(a), [(sec[t[0]], sec[t[1]]) for t in tops], [g[0] for g in good]))
        nt = {q: len([1 for l in b for _ in fam(q, l)]) for q, b in by.items()}
        pairs = len({who for v in by["up"].values() for who in v} ), len(ten), len(five)
        print("string S", n, "| first-order collisions of families", nt, "| multiplets 10 and 5b with our charges", pairs[1:], "| fields on", len(x.on))
        for (h, g), v in sorted(seen.items(), key=str):
            print("   hand", h, "| H_u (field, sectors of Q and u in the top)", [y[:2] for y in v], "\n        H_d (hand, bottoms, taus, mass H_u H_d by one hand without, with the 10s; any hand without, with)", g, v[0][2])
        print("   COUNT S", n, dict(cnt), flush=True)
        tot += cnt
    print("ALL", dict(tot))


def sectors():
    """fermions of the flipped strings by sector of the division (0 or 1): 10, 10b with our charges and with others, 5b and 5, charged singlets"""
    from build_onesix import five, strings5
    for n, (_a, s, p) in enumerate(strings5("10")):
        x, f = Ladder(s, p), five(s, p, p.f)
        sec, out = s.out["f"][2][:, 2], {}
        ours = {"10": {x.who(i) for i in p.F["Q"]} & {x.who(i) for i in x.nu}, "10b": {x.who(i) for i in p.F["~Q"]} & {x.who(i) for i in x.nu},
                "5b": {x.who(i) for i in p.F["u"]} & {x.who(i) for i in p.F["L"]}, "5": {x.who(i) for i in p.F["~u"]} & {x.who(i) for i in p.F["~L"]}}
        for q, w in ours.items():
            out[q] = tuple(sum(int(sec[i]) == z for i in f[q, "1"] if x.who(i) in w) for z in (0, 1))
        for q, v in (("e", p.F["e"]), ("~e", p.F["~e"])):
            v = [i for i in v if np.abs(p.f[i] @ x.A4.T).max() < 1e-6]
            out[q] = tuple(sum(int(sec[i]) == z for i in v) for z in (0, 1))
        net = {a: tuple(u - v for u, v in zip(out[a], out[b], strict=True)) for a, b in (("10", "10b"), ("5b", "5"), ("e", "~e"))}
        print("string S", n, "| fermions in sectors 0, 1", out, "| net", net, "| hands", {z: C((p.fr[sec == z][:, 6:].sum(1)).tolist()) for z in (0, 1)}, flush=True)


def direct(*ks):
    """the strings of the cleaned lists KS with the lock and no root that turns u into d: content, sectors of the families, first-order collisions, what every H_u with a top gives as H_u*, flat directions"""
    for k in ks:
        M, seen = Mother(int(k)), C()
        for num, (_row, d, e, three, _lk) in enumerate(pickle.load(open(D + f"good{k}.pkl", "rb"))):
            s = NoSusy(M, d, *e).spectrum()
            R = readings(s)
            pl = places(s, three)
            w = next((i for i, q in enumerate(pl) if q[4] and not q[2]), None)
            if w is None:
                continue
            p = Place(s, R[three[w]])
            gr = "+".join(sorted(f"{x}@{y}" for x, _, y in s.G))
            sec = s.out["f"][2][:, 2]
            net = {q: tuple(int((sec[p.F[q]] == z).sum() - (sec[p.F["~" + q]] == z).sum()) for z in (0, 1)) for q in "QudLe"}
            key = gr, tuple(net.items()), len(s.out["f"][0]), len(s.out["s"][0])
            seen[key] += 1
            if seen[key] > 1:
                continue
            H = {q: np.flatnonzero((p.lb == 2 * v).all(1)) for q, v in (("u", UP), ("d", DOWN))}
            r = next(r for r in s.roots if (np.round(2 * p.g * r @ p.S.T).astype(int) == (0, 0, -2, 4)).all())
            T = {"up": p.terms(p.F["Q"], p.F["u"], H["u"]), "down": p.terms(p.F["Q"], p.F["d"], H["d"]), "lepton": p.terms(p.F["L"], p.F["e"], H["d"])}
            n = C()
            for a in {l for _, _, l in T["up"]}:
                own = next(b for b in H["d"] if np.abs(p.b[a] + p.b[b] + r).max() < 1e-6 and (p.br[a] == -p.br[b]).all())
                n["tops", sum(x[2] == a for x in T["up"]), "H_u*: downs", sum(x[2] == own for x in T["down"]), "leptons", sum(x[2] == own for x in T["lepton"])] += 1
            on, left, u1, odd = p.flat()
            f8 = s.out["f"][0][np.abs(s.out["f"][0] @ next(r for m, r, w in s.G if m == "A7" and w == 2).T).max(1) > 1e-6]
            weak = int((np.abs(f8 @ r) > 1e-6).sum())
            print("string", k, num, "V", M.V, gr, "| tachyon", s.tachyon(), "gravitini", s.gravitino(), "| f, s", key[2:], "| net by sector", net, "| Q and mirrors", len(p.F["Q"]), len(p.F["~Q"]), "| first order", {q: len(v) for q, v in T.items()}, "| every H_u", dict(n), "| D = 0: on", len(on), "visible roots left", left, "U(1)", u1, "| eights with weak force", weak, flush=True)
        print("content", k, "strings", sum(seen.values()), "different", len(seen))


def cubic(p, al):
    """products of three neutral scalars of one hand that the string has at first order (positions in AL)"""
    key = lambda b, r: tuple(np.round(72 * b).astype(int).tolist()) + tuple(int(z) for z in r)
    at = {key(-p.b[i], 2 * ETA - p.br[i]): k for k, i in enumerate(al)}
    return sorted({tuple(sorted((i, j, k))) for i in range(len(al)) for j in range(i, len(al)) if (k := at.get(key(p.b[al[i]] + p.b[al[j]], p.br[al[i]] + p.br[al[j]]))) is not None})


def vacuum(x, clock=60., must=1, off=()):
    """largest set of neutral scalars with D = 0, a 10 and a 10b in it, and no field whose F has exactly one term (products of three)"""
    from scipy.optimize import Bounds, LinearConstraint, milp
    from build_onesix import tenkind
    from scipy.sparse import coo_matrix
    p, al = x.p, x.al
    col, T, m = np.array([tenkind(p, x.A4, b) for b in p.b[al]]) if must else None, cubic(p, al), len(al)
    F = collections.defaultdict(set)
    for t in T:
        for q in range(3):
            F[t[q]].add(tuple(sorted(t[:q] + t[q + 1:])))
    prs = {v: 2 * m + k for k, v in enumerate(sorted(set().union(*F.values())))}
    N, rows = 2 * m + len(prs), []                                          # sizes, on, product on
    for (i, j), k in prs.items():
        rows += [({k: 1, m + i: -1}, 0), ({k: 1, m + j: -1}, 0), ({m + i: 1, m + j: 1, k: -1} if i != j else {m + i: 1, k: -1}, 1 if i != j else 0)]
    for v in F.values():
        for w in v:
            rows.append(({prs[w]: 1} | {prs[u]: -1 for u in v if u != w}, 0))
    rows = rows or [({0: 1}, 1)]
    I, J, V = zip(*[(r, c, a) for r, (d, _) in enumerate(rows) for c, a in d.items()], strict=True)
    L = [LinearConstraint(coo_matrix((V, (I, J)), (len(rows), N)).tocsr(), -np.inf, np.array([b for _, b in rows], float))]
    Z = np.zeros((33, N))
    Z[:, :m] = p.b[al].T
    L.append(LinearConstraint(Z, 0, 0))
    E = np.hstack([np.eye(m), -np.eye(m), np.zeros((m, N - 2 * m))])
    L += [LinearConstraint(E, -np.inf, 0), LinearConstraint(np.hstack([np.eye(m), -.02 * np.eye(m), np.zeros((m, N - 2 * m))]), 0, np.inf)]
    for c in (1, -1) if must else ():
        L.append(LinearConstraint(np.r_[np.zeros(m), (col == c).astype(float), np.zeros(N - 2 * m)], 1, np.inf))
    up = np.ones(N)
    up[[m + k for k in off]] = 0
    z = milp(np.r_[np.zeros(m), -np.ones(m), np.zeros(N - 2 * m)], constraints=L, integrality=np.r_[np.zeros(m), np.ones(N - m)], bounds=Bounds(0, up), options={"time_limit": clock})
    print("   vacuum: neutral", m, "products of three", len(T), "|", z.message[:70], "| bound", z.mip_dual_bound)
    return al[z.x[m:2 * m] > .5] if z.x is not None else None


def ladder(heavy, turn, v):
    """orders of the light masses from the orders of the blocks: HEAVY rows 1 x columns 2, TURN rows 2 x columns 1, V rows 1 x columns 1 (with the Higgs); leading order, no accidental zeros"""
    from scipy.optimize import linear_sum_assignment
    a, b = len(v) - heavy.shape[1], v.shape[1] - turn.shape[0]
    n, out, last = min(a, b), [], None
    for k in range(n + 1):
        ra, rb = a - k, b - k
        A = np.vstack([np.hstack([v, heavy, np.zeros((len(v), ra))]), np.hstack([turn, np.full((len(turn), heavy.shape[1] + ra), 1e4)]), np.hstack([np.zeros((rb, v.shape[1])), np.full((rb, heavy.shape[1] + ra), 1e4)])])
        t = A[linear_sum_assignment(A)].sum()
        out.append(t if last is None else t - last)
        last = t
    return [int(z) for z in out]


def seesaw(LL, Y, ZZ):
    """orders of the light neutrino masses: LL = L x mirrors, Y = L x neutral fermions with the Higgs, ZZ = neutral fermions among themselves"""
    from scipy.optimize import linear_sum_assignment
    (l, m), z, out, last = LL.shape, len(ZZ), [], None
    for k in range(l - m + 1):
        d = l - m - k
        A = np.full((l + m + z + d,) * 2, 1e4)
        A[:l, l:l + m], A[l:l + m, :l] = LL, LL.T
        A[:l, l + m:l + m + z], A[l + m:l + m + z, :l] = Y, Y.T
        A[l + m:l + m + z, l + m:l + m + z] = ZZ
        if d:
            A[:l, l + m + z:], A[l + m + z:, :l] = 0, 0
        t = A[linear_sum_assignment(A)].sum()
        if last is not None:
            out.append(int(t - last))
        last = t
    return out


def matrices(which, x0="0.3", clock="60", fields="", nus="0"):
    """string S WHICH (or K_NUM of direct()): a set of fields with D = F = 0 (or FIELDS), what it leaves, and the orders of the nine masses and of the heavy pairs for every H_u with a top; nothing is fitted"""
    from build_loop20_forces import Hol
    from build_onesix import strings5
    if "_" in which:
        k, num = which.split("_")
        M = Mother(int(k))
        _row, d, e, three, _lk = pickle.load(open(D + f"good{k}.pkl", "rb"))[int(num)]
        s = NoSusy(M, d, *e).spectrum()
        p = Place(s, readings(s)[three[spot(s, three)]])
    else:
        s, p = next((s, p) for n, (_a, s, p) in enumerate(strings5("10")) if n == int(which))
    x = Ladder(s, p)
    x.w, x.memo = np.random.default_rng(5).integers(1, 2**50, 33, dtype=np.int64), {}
    x.r = next(r for r in s.roots if (np.round(2 * p.g * r @ p.S.T).astype(int) == (0, 0, -2, 4)).all())
    on = np.array([int(z) for z in fields.split(",")]) if fields else vacuum(x, float(clock), must="_" not in which)
    if on is None:
        return print("   no set")
    A7 = next(r for m, r, w in s.G if m == "A7" and w == 2)
    vis = s.roots[np.abs(s.roots @ A7.T).max(1) < 1e-6]
    print("string S", which, "| fields on", len(on), "with colour of SU(5)", int((np.abs(p.b[on] @ x.A4.T).max(1) > 1e-6).sum()), "| roots left besides SU(8)", int((np.abs(vis @ p.b[on].T).max(1) < 1e-6).sum()), "(ours 8) | U(1) left", 22 - int(np.linalg.matrix_rank(np.vstack([p.b[on], p.S, A7]), tol=1e-6)), "|", on.tolist())
    O = Hol(p.b[on], p.br[on], 4)
    x.on = on

    def mass(I, J):
        t = np.full((len(I), len(J)), 99.)
        for a, i in enumerate(I):
            for b, j in enumerate(J):
                u, r = p.f[i] + p.f[j], p.fr[i] + p.fr[j]
                h = r[6:].sum()
                k = O.least(-u, -r) if h == -6 else O.least(u, r) if h == 6 else 9
                t[a, b] = k if k < 9 else 99
        return t

    def yuk(I, J, H):
        """least order over the Higgs fields H = {field: fields that mix it into the light one}"""
        t = np.full((len(I), len(J)), 99.)
        for a, i in enumerate(I):
            for b, j in enumerate(J):
                u, r = p.f[i] + p.f[j], p.fr[i] + p.fr[j]
                if r[6:].sum() and r[6:].sum() == -6 * (h := -np.sign(r[6:].sum())):        # the two halves of the string ask for opposite hands of the Higgs
                    for l, c in H.items():
                        if p.br[l, 6:].sum() == 6 * h and c < t[a, b] and (k := O.after(-h * (u + p.b[l]), -h * (r + p.br[l]), 1)) < 9:
                            t[a, b] = min(t[a, b], k + c)
        return t
    F = p.F
    secQ = s.out["f"][2][F["Q"], 2]
    fam = 1 if (secQ == 0).sum() > (secQ == 1).sum() else -1                # hand that gives mass to the families: fields, or conjugates when they come from sector 1
    fs = s.out["f"][2][:, 2]
    print("   families by sector", {q: tuple(int((fs[F[q]] == z).sum() - (fs[F["~" + q]] == z).sum()) for z in (0, 1)) for q in "QudLe"})
    M = {"QQ": mass(F["Q"], F["~Q"]), "uu": mass(F["~u"], F["u"]), "dd": mass(F["~d"], F["d"]), "LL": mass(F["L"], F["~L"]), "ee": mass(F["~e"], F["e"]).T}
    for q, t in M.items():
        print("   pairs", q, t.shape, "orders (99: none up to 4)", dict(C(t.ravel().astype(int).tolist())))
    tops = sorted({l for i, j, l in x.T["up"] if "_" in which or x.who(j) in {x.who(k) for k in F["L"]}})
    U = [l for l in x.H["u"] if abs(p.br[l, 6:].sum()) == 6]
    DN = [l for l in x.H["d"] if abs(p.br[l, 6:].sum()) == 6]

    def same(a, c):
        """fields that turn H_u number A into C (charges only)"""
        return 0 if a == c else x.both(a, next(b for b in x.H["d"] if np.abs(p.b[c] + p.b[b] + x.r).max() < 1e-6), "on") or 1
    X = float(x0)
    sec = s.out["f"][2][:, 2]
    Z = np.flatnonzero((p.lf == 0).all(1) & (np.abs(p.f @ A7.T).max(1) < 1e-6) & (sec == (0 if fam == 1 else 1)))
    ZZ = mass(Z, Z) if nus == "1" else None
    print("   neutral scalars of the division:", p.neutral()[1], "| H_u with a top:", len(tops), "of them from the division (they join one fermion of each half; not followed):", sum(p.br[a, 6:].sum() == 0 for a in tops))
    for a in [a for a in tops if p.br[a, 6:].sum()]:
        hu, hd = {l: same(a, l) for l in U}, {l: x.both(a, l, "on") for l in DN}
        own = lambda w: {l: c for l, c in w.items() if c < 9}
        hu, hd = own(hu), own(hd)
        up = ladder(M["QQ"], M["uu"], yuk(F["Q"], F["u"], hu))
        alone = ladder(M["QQ"], M["uu"], yuk(F["Q"], F["u"], {a: 0}))
        dn = ladder(M["QQ"], M["dd"], yuk(F["Q"], F["d"], hd))
        le = ladder(M["LL"], M["ee"].T, yuk(F["L"], F["e"], hd))
        tr = [l for l in DN if x.mu(a, l, O) < 8] if fam == 1 else []
        print("   H_u", int(a), "| mixes: H_u", dict(C(hu.values())), "H_d", dict(C(hd.values())), "| masses H_u H_d of one hand", dict(C(x.mu(a, l, O) for l in tr)), "\n      orders: heavy, then light from the heaviest: up", up, "(only this H_u)", alone, "| down", dn, "| lepton", le)
        if ZZ is not None:
            print("      light neutrinos: orders in units of (top mass)^2 / M_s", seesaw(M["LL"], yuk(F["L"], Z, hu) - up[1], ZZ))
        rel = lambda v, up=up: ["%.1e" % X**(z - up[1]) if z < 50 else "0" for z in v[1:]]
        print("      over the top with every field", x0, ": up", rel(up), "down", rel(dn), "lepton", rel(le), flush=True)


def weak8(*ks):
    """the strings K_NUM of direct() : sectors and right labels of the hidden eights with weak force, and the least number of fields on (D = 0) that gives them a mass"""
    from build_loop20_forces import Hol
    for z in ks:
        k, num = z.split("_")
        M = Mother(int(k))
        _row, d, e, three, _lk = pickle.load(open(D + f"good{k}.pkl", "rb"))[int(num)]
        s = NoSusy(M, d, *e).spectrum()
        w = spot(s, three)
        p = Place(s, readings(s)[three[w]])
        r = next(r for r in s.roots if (np.round(2 * p.g * r @ p.S.T).astype(int) == (0, 0, -2, 4)).all())
        A7 = next(r for m, r, w in s.G if m == "A7" and w == 2)
        on = p.flat()[0]
        O, up = Hol(p.b[on], p.br[on], 4), lambda x, A7=A7: (x @ A7.T > -1e-6).all(1) & (np.abs(x @ A7.T).max(1) > 1e-6)
        I = np.flatnonzero((np.abs(p.f @ r - 1) < 1e-6) & up(p.f))
        J = np.flatnonzero((np.abs(p.f @ r + 1) < 1e-6) & up(-p.f))
        print("string", z, "| (2;8) highest weights", [(int(s.out["f"][2][i, 2]), p.fr[i][6:].tolist(), np.round(p.f[i] @ A7.T).astype(int).tolist(), np.round(2 * p.g * p.f[i] @ p.S.T).astype(int).tolist()) for i in I])
        for i in I:
            row = []
            for j in J:
                u, q = p.f[i] + p.f[j], p.fr[i] + p.fr[j]
                h = q[6:].sum()
                row.append((O.least(-u, -q) if h == -6 else O.least(u, q) if h == 6 else "sectors") if np.abs(u @ A7.T).max() < 1e-6 else "-")
            print("    orders with its mirrors", row, flush=True)
        h8 = np.abs(p.f @ A7.T).max(1) > 1e-6
        S28 = np.flatnonzero((p.lb == 0).all(1) & (np.abs(p.b @ A7.T).max(1) > 1e-6))
        X = p.terms(np.flatnonzero(h8 & (np.abs(p.f @ r - 1) < 1e-6)), np.flatnonzero(h8 & (np.abs(p.f @ r + 1) < 1e-6)), S28)
        lab = C(tuple(np.round(p.b[i] @ A7.T).astype(int).tolist()) for i in S28 if (p.b[i] @ A7.T > -1e-6).all())
        far = C()
        for i in np.flatnonzero(h8 & (np.abs(p.f @ r - 1) < 1e-6)):
            for j in np.flatnonzero(h8 & (np.abs(p.f @ r + 1) < 1e-6)):
                for l in S28:
                    for c in {-np.sign((p.fr[i] + p.fr[j])[6:].sum())}:     # the hand of the fields on, as in matrices()
                        u, q = c * (p.f[i] + p.f[j]) + p.b[l], c * (p.fr[i] + p.fr[j]) + p.br[l]
                        if np.abs(u @ A7.T).max() < 1e-6 and q[6:].sum() == 0:
                            far[tuple(p.fr[i].tolist()) == tuple(p.fr[j].tolist()) and "same right label" or "different", O.after(-u, -q, 1)] += 1
        print("    with more neutral fields: orders (9: none up to 4)", dict(far))
        print("    neutral scalars with SU(8):", len(S28), "highest weights", dict(lab), "| first-order masses (2;8)(2;8) S:", len(X), "different eights", len({i for i, _, _ in X}), "of", int((h8 & (np.abs(p.f @ r - 1) < 1e-6)).sum()), flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
