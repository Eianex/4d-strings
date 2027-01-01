# ruff: noqa: B023, E501, E731, E741, N803, N806
"""build-boxmass: masses in the strings of ONE generator, where the three families are the three planes (report build-boxmass.md)
Needs build_oneturn.py, build_onebest.py and data build_oneturn_strings.txt (branch build-excess, 41255db6): STRINGS=path of that file

turns            : the turns of E6 that commute with the turn h (families as a doublet and a singlet)
fields           : what each string has in box 0 and box 4, with multiplicities
orders           : products that give down and lepton masses, tree level (sixth order) and one loop (fifth order)
least [WORD]     : least number of neutral fields that close every mass, by charges
light            : five-bars left light by first-order masses; H_u H_d and box-0 pairs by charges
vacua            : largest set of neutral fields with D = F = 0 and what it leaves
ours             : difference of the three forces with free masses
falls NUMBER ... : masses^2 by the sign rule, falls of the odd boxes, and sets with the bottom pair on and no such fall (needs build_onetest.py, branch build-nosusytop, de1da0a0)
"""
import ast
import collections
import itertools
import os
import sys

import numpy as np

C = collections.Counter


def turns():
    """W(E6) elements that commute with an element of order six with angles (1, 1, 2)/6; their action on the planes"""
    import build_noexo as N
    r = N.E.comp("E6")[0]
    u, s, vt = np.linalg.svd(r)
    r = r @ vt[:(s > 1e-6).sum()].T
    ref = [np.eye(6) - np.outer(x, x) for x in r]
    rng = np.random.default_rng(1)
    while True:                                                             # a walk until an element of the right kind (E6(a2)) appears
        g = np.eye(6)
        for i in rng.integers(len(ref), size=6):
            g = g @ ref[i]
        if np.allclose(np.poly(g), np.polymul(np.polymul([1, -1, 1], [1, -1, 1]), [1, 1, 1])):
            break
    at = {tuple(np.round(x, 3) + 0.): i for i, x in enumerate(r)}
    per = lambda m: tuple(at[tuple(np.round(y, 3) + 0.)] for y in r @ m.T)
    # commuting turns: images of a root basis chosen one after another; orbits of g fix the rest
    w, V = np.linalg.eig(g)
    P = [V[:, np.abs(w - np.exp(2j * np.pi * a / 6)) < 1e-6] for a in (1, 2)]
    pick = []
    for i in range(72):
        t = pick + [i]
        M = np.vstack([r[j] @ np.linalg.matrix_power(g, k).T for j in t for k in (0, 1)])
        if np.linalg.matrix_rank(M, tol=1e-6) == 2 * len(t):
            pick = t
        if len(pick) == 3:
            break
    M = np.vstack([r[j] @ np.linalg.matrix_power(g, k).T for j in pick for k in (0, 1)])
    out = {}
    for im in itertools.permutations(range(72), 3):
        Y = np.vstack([r[j] @ np.linalg.matrix_power(g, k).T for j in im for k in (0, 1)])
        if np.abs(Y @ Y.T - M @ M.T).max() > 1e-6:
            continue
        m = np.linalg.solve(M, Y).T
        if np.allclose(m @ g, g @ m) and {tuple(np.round(y, 3) + 0.) for y in r @ m.T} == set(at):
            out[per(m)] = m
    two = [np.round(np.linalg.lstsq(P[0], m @ P[0], rcond=None)[0], 6) for m in out.values()]
    one = [np.round(np.linalg.lstsq(P[1], m @ P[1], rcond=None)[0][0, 0], 6) for m in out.values()]
    # a turn of the lattice that is not of the Weyl group exchanges E6 and its conjugate glue: none commutes unless its glue sign is +
    glue = np.linalg.inv(r[pick_basis(r)]).T
    weyl = [all(np.abs(np.round(z) - z).max() < 1e-6 for z in ((glue @ m.T - glue) @ r.T)) and np.abs((lambda z: np.round(z) - z)((glue @ m.T - glue) @ glue.T)).max() < 1e-6 for m in out.values()]
    for tag, sel in (("all", [True] * len(two)), ("that keep the three classes", weyl)):
        A = [(a, b) for a, b, k in zip(two, one, sel, strict=True) if k]
        ch = np.array([np.trace(a) for a, _ in A])
        c3 = np.array([b for _, b in A])
        d = np.array([np.linalg.det(a) for a, _ in A])
        print(tag, len(A), "| doublet irreducible: <|trace|^2> =", round(float((np.abs(ch)**2).mean()), 4), "| angle of plane 3", dict(C(round(float(np.angle(z) / 2 / np.pi * 6)) % 6 for z in c3)))
        k = np.abs(d * c3 - 1) < 1e-4
        print("   that keep the gravitino of h^2 (product of the three = 1):", int(k.sum()), "| <|trace|^2> there", round(float((np.abs(ch[k])**2).mean()), 4))
        k2 = k & (np.abs(c3 - 1) < 1e-4)
        print("   of them with plane 3 untouched:", int(k2.sum()), "| <|trace|^2> there", round(float((np.abs(ch[k2])**2).mean()), 4), "orders", dict(C(next(n for n in range(1, 13) if np.allclose(np.linalg.matrix_power(a, n), np.eye(2), atol=1e-4)) for (a, _), q in zip(A, k2, strict=True) if q)))


def pick_basis(r):
    """six roots that generate the lattice"""
    d = r @ np.random.default_rng(3).normal(size=6)
    pos = r[d > 0]
    s = [x for x in pos if not any(np.abs(pos - (x - y)).sum(1).min() < 1e-6 for y in pos)]
    return [int(np.abs(r - x).sum(1).argmin()) for x in s]


def load(clean=True):
    import build_oneturn as T
    T.other("E6E6E6A2A2")
    out = []
    for l in open(os.environ["STRINGS"]):
        if l[0] == "#":
            continue
        f = l.strip().split(" | ")
        if clean and ("alone True" not in l or "lock []" in l):
            continue
        V = np.array(ast.literal_eval(f[-1][4:])) / 36
        S = np.array(ast.literal_eval(f[-2][8:])) / 36
        out.append((int(f[0]), int(f[1].split()[1]), ast.literal_eval(f[2][5:]), V, S, f))
    return out


class Str:
    """string with its left-handed fields by box"""
    def __init__(self, z):
        import build_onebest as O
        import build_oneturn as T
        self.num, self.content, lk, V, S, f = z
        self.o = O.Our((([V[a:b] for a, b in itertools.pairwise(T.OFF)]), (int(f[3].split()[-1]) - 1, 1, 1), lk, True, S))
        self.p = self.o.p
        s = self.o.s
        self.H = self.o.H
        self.bf, self.bb = s.out["f"][2][:, 0], s.out["s"][2][:, 0]


def fields():
    for z in load():
        x = Str(z)
        p = x.p
        lambda q: p.fr[q][6:]
        print("string", x.num, "content", x.content, "lock", z[2], z[5][5])
        for k in ("Q", "u", "e", "d", "L"):
            t = []
            for g in ("", "~"):
                c = C()
                for q in p.F[g + k]:
                    c[int(x.bf[q]), tuple(np.round(p.f[q], 3))] += 1
                t.append(g + k + " " + str(dict(C((b, n) for (b, _), n in c.items()))))
            print("   ", "  ".join(t))
        c = C()
        for q in p.B["H_u"]:
            c[int(x.bb[q]), tuple(p.br[q][6:].astype(int)), tuple(np.round(p.b[q], 3))] += 1
        print("    H_u scalars (box, label, multiplicity)", dict(C((b, r, n) for (b, r, _), n in c.items())))
        c = C()
        for q in x.o.neutral:
            c[int(x.bb[q]), tuple(p.br[q][6:].astype(int)), tuple(np.round(p.b[q], 3))] += 1
        print("    neutral scalars", dict(C((b, r, n) for (b, r, _), n in c.items())), flush=True)


W = lambda p: tuple(np.round(72 * np.asarray(p)).astype(int).tolist())
plane = lambda r: int(np.argmax(r * np.sign(r.prod()))) + 1                  # of a fermion of box 0


class Fields(Str):
    """left-handed fields as charge vectors: U by plane (planes 1, 2 share them: 'two'), T with their multiplicity"""
    def __init__(self, z):
        super().__init__(z)
        p = self.p
        self.U, self.T = {}, {}
        for k in ("Q", "u", "e", "d", "L"):
            for g in ("", "~"):
                v = p.F[g + k]
                self.U[g + k] = {q: {W(p.f[j]) for j in v if self.bf[j] == 0 and plane(p.fr[j][6:]) == q} for q in (1, 2, 3)}
                self.T[g + k] = C(W(p.f[j]) for j in v if self.bf[j] == 4)
                assert all(self.bf[j] in (0, 4) for j in v)
        sc = lambda idx: ({q: {W(p.b[j]) for j in idx if p.br[j][5 + q] == 6} for q in (1, 2, 3)}, C(W(p.b[j]) for j in idx if self.bb[j] == 4))
        self.Hu = sc(p.B["H_u"])
        self.Hd = sc([self.conj(j) for j in p.B["H_u"]])
        down = W(-p.g * p.S[3])                                              # the other component of the weak pair, the one that closes with Q and d, e and L
        self.Hd = {q: {add(h, down) for h in v} for q, v in self.Hd[0].items()}, C({add(h, down): n for h, n in self.Hd[1].items()})
        self.Hc = {add(neg(h), down) for h in self.Hu[0][3]}                # conjugate of the Higgs of the top, same component
        self.N = sc(self.o.neutral)
        assert self.U["Q"][1] == self.U["Q"][2] and self.N[0][1] == self.N[0][2]

    def conj(self, j):
        if not hasattr(self, "at"):
            self.at = {W(b) + tuple(r.astype(int)): i for i, (b, r) in enumerate(zip(self.p.b, self.p.br, strict=True))}
        return self.at[W(-self.p.b[j]) + tuple((-self.p.br[j]).astype(int))]

    def contents(self):
        """extra pairs (colour, weak, 6 |Y|) of the fermions, half charges included"""
        p = self.p
        a, b, x, c = p.S
        y = x - (x @ a) * (2 * a + b) / 3 - (x @ b) * (a + 2 * b) / 3 - (x @ c) * c / 2
        l = np.round(p.f @ np.array([a, b, c]).T).astype(int)
        d = {(0, 0): 1, (1, 0): 3, (0, 1): -3, (1, 1): 8, (2, 0): 6, (0, 2): -6}
        n = C((d[tuple(v[:2].tolist())], int(v[2]) + 1, round(6 * float(q @ y)) + 0) for v, q in zip(l, p.f, strict=True) if (v >= 0).all())
        out = C()
        for (e, w, q), v in n.items():
            k = (-e if abs(e) in (3, 6) else e, w, -q)
            if k >= (e, w, q):
                out[abs(e), w, abs(q)] += min(v, n.get(k, 0)) / (1 if k != (e, w, q) else 2)
        return C({k: v for k, v in out.items() if v})


add = lambda *v: tuple(map(sum, zip(*v, strict=True)))
neg = lambda v: tuple(-a for a in v)


def six(s, X, five, N=None):
    """tree level: X(U, plane i) N_U N_U . five(T) H_d(T) N_T closed by charges, with an even number of doublets (fields of planes 1, 2 and double places of box 4): {(i, five, H_d): [(N_U pair, N_T)]}"""
    N, out = N or s.N, collections.defaultdict(list)
    U = [(v, 1) for v in sorted(N[0][1])] + [(v, 0) for v in sorted(N[0][3])]
    for i in (1, 3):
        for x in s.U[X][i]:
            lack = collections.defaultdict(list)
            for (a, p), (b, q) in itertools.combinations_with_replacement(U, 2):
                lack[add(x, a, b)].append((a, b, p + q + (i == 1)))
            for f, m in s.T[five].items():
                for h, mh in s.Hd[1].items():
                    for n, mn in N[1].items():
                        for a, b, q in lack.get(neg(add(f, h, n)), ()):
                            if (q + (m == 2) + (mh == 2) + (mn == 2)) % 2 == 0:
                                out[i, f, h].append(((a, b), n))
    return out


def loops(s, X, five, N=None):
    """one loop, both hands: X(U, plane i) conj(H_u, plane 3) . five(T) N_T N_T, the same rule: {(i, five): [pairs]}"""
    N, out = N or s.N, collections.defaultdict(list)
    two = collections.defaultdict(list)
    for (a, p), (b, q) in itertools.combinations_with_replacement(sorted(N[1].items()), 2):
        two[add(a, b)].append((a, b, (p == 2) + (q == 2)))
    for i in (1, 3):
        for x in s.U[X][i]:
            for f, m in s.T[five].items():
                for h in s.Hc:
                    for a, b, q in two.get(neg(add(x, f, h)), ()):
                        if (q + (m == 2) + (i == 1)) % 2 == 0:
                            out[i, f].append((a, b))
    return out


def classes():
    """one string of every different table of fields"""
    seen = {}
    for z in load():
        s = Fields(z)
        k = (z[1], str({g: sorted(C(v.values()).items()) for g, v in s.T.items()}), str([len(v) for v in s.N[0].values()]), str(sorted(C(s.N[1].values()).items())))
        if k in seen:
            seen[k][1].append(z[0])
        else:
            seen[k] = s, [z[0]]
    return list(seen.values())


def say(t, i):
    k = [k for k in t if k[0] == i]
    return f"{sum(len(t[x]) for x in k)}/{len({x[1] for x in k})}"


def orders():
    """for every different string: products that give the masses at tree level (sixth order, H_d of box 4) and at one loop (fifth order, conjugate Higgs of the top): number of products / number of charges of five-bars in them"""
    tot, same_bt = C(), 0
    for s, same in classes():
        tab = {n: (six(s, a, b), loops(s, a, b)) for n, a, b in (("down", "Q", "d"), ("lepton", "e", "L"))}
        row = [n + ": " + ", ".join(f"{w} {o} {say(t, i)}" for t, w in zip(tab[n], ("tree", "loop"), strict=True) for i, o in ((1, "planes 1,2"), (3, "plane 3"))) for n in tab]
        net = lambda k: (C(s.T[k].values())[2] - C(s.T["~" + k].values())[2], C(s.T[k].values())[1] - C(s.T["~" + k].values())[1])
        print("string", same, "content", s.content, "| H_d in box 0:", sum(map(len, s.Hd[0].values())), "| neutral U by plane", [len(v) for v in s.N[0].values()], "T (doublets, singlets)", (C(s.N[1].values())[2], C(s.N[1].values())[1]), "| net (doublets, singlets) of box 4: d", net("d"), "L", net("L"), "| box 0: ~d planes", [i for i in (1, 2, 3) if s.U["~d"][i]], "~L planes", [i for i in (1, 2, 3) if s.U["~L"][i]], "|", " | ".join(row), flush=True)
        k = tuple(tuple(any(x[0] == i for x in t) for i in (1, 3)) for n in tab for t in tab[n])
        tot[k] += len(same)
        same_bt += len(same) * ([say(t, i) for t in tab["down"] for i in (1, 3)] == [say(t, i) for t in tab["lepton"] for i in (1, 3)])
    print("strings by (down tree, down loop, lepton tree, lepton loop), each (planes 1,2; plane 3)", dict(tot), "| strings with the same numbers for quarks and leptons", same_bt)


def reach(s, groups, both=False, N=None, clock=20.):
    """least number of neutral fields (U, T) that close a product by charges, one field taken from every group (vector, U, T); both hands if BOTH; counts of U and of T multiples of three"""
    from scipy.optimize import Bounds, LinearConstraint, milp
    N = N or s.N
    nu = sorted(set().union(*N[0].values()))
    nt = sorted(N[1])
    col = [(v, a, b, 0) for v, a, b in ((v, 1, 0) for v in nu)] + [(v, 0, 1, 0) for v in nt]
    if both:
        col += [(neg(v), -a, -b, 0) for v, a, b, _ in col]
    m = len(col)
    for g in groups:
        col += [(v, a, b, 1) for v, a, b in g]
    n = len(col)
    A = np.zeros((35 + len(groups), n + 2))
    A[:33, :n] = np.array([c[0] for c in col]).T
    A[33, :n], A[34, :n] = [c[1] for c in col], [c[2] for c in col]
    A[33, n], A[34, n + 1] = -3, -3
    k = m
    for q, g in enumerate(groups):
        A[35 + q, k:k + len(g)] = 1
        k += len(g)
    b = np.r_[np.zeros(35), np.ones(len(groups))]
    z = milp(np.r_[np.ones(m), np.zeros(n - m + 2)], constraints=LinearConstraint(A, b, b), integrality=np.ones(n + 2), bounds=Bounds(np.r_[np.zeros(n), -9, -9], np.r_[np.full(m, 6), np.ones(n - m), 9, 9]), options={"time_limit": clock})
    if z.x is None:
        return None if z.status == 2 else "?"
    x = np.round(z.x).astype(int)
    u = sum(x[j] for j in range(m) if col[j][1])
    return int(u), int(x[:m].sum() - u)


def groups(s):
    un = lambda v: [(w, 1, 0) for w in v]
    tw = lambda c: [(w, 0, 1) for w in c]
    hd = tw(s.Hd[1])
    hu = un(s.Hu[0][3])
    hc = [(w, -1, 0) for w in s.Hc]
    out = {}
    for i, t in ((1, "12"), (3, "3")):
        out["Q" + t + " d H_d"] = un(s.U["Q"][i]), tw(s.T["d"]), hd
        out["e" + t + " L H_d"] = un(s.U["e"][i]), tw(s.T["L"]), hd
        out["Q" + t + " d H_u*"] = un(s.U["Q"][i]), tw(s.T["d"]), hc
        out["e" + t + " L H_u*"] = un(s.U["e"][i]), tw(s.T["L"]), hc
    for a, b, t in ((3, 3, "Q3 u3 H_u"), (3, 1, "Q3 u12 H_u"), (1, 3, "Q12 u3 H_u")):
        out[t] = un(s.U["Q"][a]), un(s.U["u"][b]), hu
    out["~d3 d"] = un(s.U["~d"][3]), tw(s.T["d"])
    out["~L12 L"] = un(s.U["~L"][1]), tw(s.T["L"])
    return out


def least(only='',part="0", of="1"):
    """least number of neutral fields by charges: (U, T), tree level with H_d of box 4, both hands with the conjugate of the top's Higgs"""
    for s, same in classes()[int(part)::int(of)]:
        print("string", same[0], "content", s.content, {k: reach(s, g, both="*" in k) for k, g in groups(s).items() if only in k}, flush=True)


def products(s):
    """first-order products of three neutral fields, as charges: U of planes 1, 2 (two different) and 3; three T with an even number of doublets"""
    N, out = s.N, set()
    for a, b in itertools.combinations(sorted(N[0][1]), 2):
        c = neg(add(a, b))
        if c in N[0][3]:
            out.add((("U", a), ("U", b), ("U3", c)))
    for a, b in itertools.combinations_with_replacement(sorted(N[1]), 2):
        c = neg(add(a, b))
        if c in N[1] and c >= b and sum(N[1][v] == 2 for v in (a, b, c)) % 2 == 0:
            out.add((("T", a), ("T", b), ("T", c)))
    return sorted(out)


def vacuum(s, clock=15., must=True):
    """largest set of neutral charges with D = 0 in which no field has an F with exactly one term; MUST: a loop pair of T for the bottom among them"""
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import coo_matrix
    al = [("U", v) for v in sorted(s.N[0][1])] + [("U3", v) for v in sorted(s.N[0][3])] + [("T", v) for v in sorted(s.N[1])]
    at, m = {v: k for k, v in enumerate(al)}, len(al)
    F = collections.defaultdict(set)
    for t in products(s):
        t = tuple(at[v] for v in t)
        for q in range(3):
            F[t[q]].add(tuple(sorted(t[:q] + t[q + 1:])))
    prs = {v: 2 * m + k for k, v in enumerate(sorted(set().union(*F.values())))} if F else {}
    want = sorted({(at["T", a], at["T", b]) for v in loops(s, "Q", "d").values() for a, b in v}) if must else []
    n, rows = 2 * m + len(prs) + len(want), []
    for (i, j), k in prs.items():
        rows += [({k: 1, m + i: -1}, 0), ({k: 1, m + j: -1}, 0), ({m + i: 1, m + j: 1, k: -1} if i != j else {m + i: 1, k: -1}, 1 if i != j else 0)]
    for v in F.values():
        for w in v:
            rows.append(({prs[w]: 1} | {prs[u]: -1 for u in v if u != w}, 0))
    for q, (i, j) in enumerate(want):
        rows += [({n - len(want) + q: 1, m + i: -1}, 0), ({n - len(want) + q: 1, m + j: -1}, 0)]
    if want:
        rows.append(({n - len(want) + q: -1 for q in range(len(want))}, -1))
    rows += [({k: 1, m + k: -1}, 0) for k in range(m)] + [({k: -1, m + k: .02}, 0) for k in range(m)]
    I, J, V = zip(*[(r, c, a) for r, (d, _) in enumerate(rows) for c, a in d.items()], strict=True)
    Z = np.zeros((33, n))
    Z[:, :m] = np.array([v for _, v in al]).T / 72
    z = milp(np.r_[np.zeros(m), -np.ones(m), np.zeros(n - 2 * m)], constraints=[LinearConstraint(coo_matrix((V, (I, J)), (len(rows), n)).tocsr(), -np.inf, np.array([b for _, b in rows], float)), LinearConstraint(Z, 0, 0)], integrality=np.r_[np.zeros(m), np.ones(n - m)], bounds=Bounds(0, 1), options={"time_limit": clock})
    if z.x is None:
        return None, z.message
    return [al[k] for k in range(m) if z.x[m + k] > .5], z.mip_dual_bound


def vacua(part="0", of="1", clock="12"):
    """the vacuum of every different string: fields on, forces left, products of bottom and tau that use only fields that are on"""
    for s, same in classes()[int(part)::int(of)]:
        for must in (True, False):
            on, b = vacuum(s, float(clock), must)
            if on:
                break
        if not on:
            print("string", same[0], "no set with D = F = 0", b, flush=True)
            continue
        N = ({1: {v for k, v in on if k == "U"}, 3: {v for k, v in on if k == "U3"}}, {v: s.N[1][v] for k, v in on if k == "T"})
        N[0][2] = N[0][1]
        keep = np.vstack([s.p.S, s.H])
        P = np.array([v for _, v in on]) / 72
        left = 22 - int(np.linalg.matrix_rank(np.vstack([P, keep]), tol=1e-6))
        vis = int((np.abs(s.o.vis @ P.T).max(1) < 1e-6).sum())
        t = {n: (say(six(s, a, d, N), 1), say(six(s, a, d, N), 3), say(loops(s, a, d, N), 1), say(loops(s, a, d, N), 3)) for n, a, d in (("down", "Q", "d"), ("lepton", "e", "L"))}
        on3 = [x for x in products(s) if all(v in on for v in x)]
        print("string", same[0], "content", s.content, "| charges of neutrals", sum(len(s.N[0][i]) for i in (1, 3)) + len(s.N[1]), "on", dict(C(k for k, _ in on)), "bound", b, "| T pair for the bottom asked", must, "| products of three that are on", dict(C(x[0][0] for x in on3)), "| forces left: roots of ours", vis, "extra U(1)", left, "| products (tree 1,2; tree 3; loop 1,2; loop 3)", t, flush=True)


def marry(s, k, N=None, without=()):
    """first-order masses of the pairs of box 4, field (T) ~field (T) N_T: number of light fields left (each double place two fields), for generic numbers; WITHOUT: charges taken out"""
    from scipy.optimize import linear_sum_assignment
    N = N or s.N
    a = [v for v, m in s.T[k].items() for _ in range(m) if v not in without]
    b = [v for v, m in s.T["~" + k].items() for _ in range(m)]
    if not a:
        return 0, len(b), 0
    M = np.array([[(n := neg(add(x, y))) in N[1] and ((s.T[k][x] == 2) + (s.T["~" + k][y] == 2) + (N[1][n] == 2)) % 2 == 0 for y in b] for x in a], float)
    i, j = linear_sum_assignment(-M)
    return len(a), len(b), int(M[i, j].sum())


def gone(s, k, f):
    """a five-bar of charge f can be light: taking its charge out takes light fields out"""
    n, _, r = marry(s, k)
    return n - r - (n - s.T[k][f] - marry(s, k, without=(f,))[2]) > 0


def light(part="0", of="1"):
    """five-bars left light by the first-order masses; whether those of the bottom and tau products are among them; the other masses by charges"""
    for s, same in classes()[int(part)::int(of)]:
        row = []
        for X, k in (("Q", "d"), ("e", "L")):
            tree, one = {x[1] for x in six(s, X, k)}, {x[1] for x in loops(s, X, k)}
            n, m, r = marry(s, k)
            # rank lost when the charges of the products are taken out: how many of them can be light
            free = lambda w: n - r - (len([1 for v, q in s.T[k].items() for _ in range(q) if v not in w]) - marry(s, k, without=w)[2])
            row.append(f"{k}: {n} against {m}, marry {r}; in the tree products {sum(s.T[k][v] for v in tree)} fields, {free(tree)} light; in the loop products {sum(s.T[k][v] for v in one)} {C(s.T[k][v] for v in one)}, {free(one)} light")
        un, tw = (lambda v: [(w, 1, 0) for w in v]), (lambda c: [(w, 0, 1) for w in c])
        mu = reach(s, (un(s.Hu[0][3]), tw({add(h, W(s.p.g * s.p.S[3])) for h in s.Hd[1]})))
        anti = lambda k, i: reach(s, (un(s.U["~" + k][i]), tw(s.T[k])))
        print("string", same[0], "content", s.content, "|", " | ".join(row), "| H_u H_d", mu, "| box-0 ~d with d", anti("d", 3), "~L with L", anti("L", 1), flush=True)


def ours(part="0", of="1"):
    """largest difference of 1 / alpha with free masses, with every extra pair, and with one kind of pair added or taken out"""
    from build_nofall import miss
    for s, same in classes()[int(part)::int(of)]:
        n = s.contents()
        add1 = {k: miss(n + C({k: 1}))[0] for k in ((3, 2, 1), (3, 1, 4), (1, 1, 6), (3, 1, 2), (1, 2, 3))}
        print("string", same[0], "content", s.content, "| pairs", {k: v for k, v in sorted(n.items())}, "| miss", miss(n), "| one more pair of (colour, weak, 6Y)", add1, flush=True)


def falls(*names):
    """masses^2 of the scalars by the sign rule, and least mean mass^2 of a set of neutral fields with D = 0 and no first-order product between them; scalars of the odd boxes against the neutral ones"""
    import time

    import build_choose as K
    import build_onetest as O
    import build_oneturn as T
    from scipy.sparse.csgraph import connected_components
    for z in load():
        if str(z[0]) not in names:
            continue
        t0, x, f = time.time(), Str(z), z[5]
        s = O.One(([z[3][a:b] for a, b in itertools.pairwise(T.OFF)], (int(f[3].split()[-1]) - 1, 1, 1), z[2], None, z[4]))
        Q = K.Rule(s)
        _, comp = connected_components(Q.root)
        m = np.full(len(Q.p), np.nan)
        print("string", z[0], "multiplets", len(set(comp)), round(time.time() - t0), "s", flush=True)
        for c in sorted(set(comp)):
            v = np.flatnonzero(comp == c)
            if np.isnan(m[v[0]]):
                m[v] = Q.mass(v[0] if Q.hand[v[0]] >= 0 else Q.conj[v[0]])[0]
                m[Q.conj[v]] = m[v[0]]
        ch = np.round(2 * Q.p @ s.sel.T).astype(int)
        free = np.abs(Q.p @ x.H.T).max(1) < 1e-6
        zero, box = (ch == 0).all(1) & free, Q.sec[:, 0]
        kind = np.where((ch[:, :2] != 0).any(1), "colour", np.where(ch[:, 3] != 0, "weak", np.where(zero, "neutral", np.where(ch[:, 2] != 0, "electric", "lock"))))
        for k in ("neutral", "weak", "colour", "electric", "lock"):
            for name, g in (("box 0", box == 0), ("box 4", box == 4), ("odd boxes", box % 2 == 1)):
                w = {comp[i]: m[i] for i in np.flatnonzero((kind == k) & g & (Q.hand >= 0) | (kind == k) & g & (box == 4))}
                if w:
                    a = np.array(list(w.values()))
                    print("   ", k, name, "| multiplets", len(a), "below zero", int((a < 0).sum()), "| least", round(a.min(), 4), "largest", round(a.max(), 4))
        print("    Higgs of the top (box 0): mass^2", sorted({round(float(m[i]), 4) for i in np.flatnonzero((ch[:, 3] != 0) & (ch[:, :2] == 0).all(1) & (box == 0) & free)}), flush=True)
        N = np.flatnonzero(zero & (Q.hand == 6))
        u = K.least(Q, m, N, 60)
        if u is not None:
            print("    least mean mass^2 over D = 0 without products of three:", round(u.fun, 4), "with (box, mass^2, share)", [(int(box[i]), round(float(m[i]), 4), round(float(w), 3)) for i, w in zip(u.at, u.x, strict=True) if w > 1e-9], flush=True)
        o, rows, _ = O.tree(s, Q)
        print("    odd boxes against the neutral fields (kind: multiplets, pairs below the limit, multiplets with a falling D = F = 0 direction)", o, "least", min((r[5] for r in rows), default=None), round(time.time() - t0), "s", flush=True)

        if len(odd := np.flatnonzero(Q.hand == 0)):
            stand(z, Q, m, N, odd, box)


def stand(z, Q, m, N, odd, box):
    """least mean mass^2 over D = 0, no product of three in the way, with K u >= 0 for every scalar of the odd boxes; then the same with each pair of T fields that gives the bottom at one loop on (each at least 0.05 of the whole)"""
    from scipy.optimize import linprog
    K = np.unique(np.round([Q.contact(i, N) for i in odd], 6), axis=0)
    s = Fields(z)
    want, lep = collections.defaultdict(set), collections.defaultdict(set)
    for X, k, t in (("Q", "d", want), ("e", "L", lep)):
        for (i, f), v in loops(s, X, k).items():
            for a, b in v:
                t[tuple(sorted((a, b)))].add((i, sorted(s.T[k]).index(f), "double" if s.T[k][f] == 2 else "single", "light" if gone(s, k, f) else "marries"))
    w = {}
    for q, i in enumerate(N):
        w.setdefault(W(s.p.g * 0 + Q.p[i]), []).append(q)
        w.setdefault(W(-Q.p[i]), []).append(q)

    def go(low):
        best, todo, seen = None, [np.ones(len(N), bool)], 0
        while todo and seen < 150:
            ok = todo.pop()
            seen += 1
            if any(not ok[q] for q in low):
                continue
            r = linprog(m[N], A_ub=-K, b_ub=np.zeros(len(K)), A_eq=np.vstack([Q.p[N].T, np.ones(len(N))]), b_eq=np.r_[np.zeros(33), 1], bounds=[(.05 if q in low else 0, 1 if ok[q] else 0) for q in range(len(N))], method="highs")
            if r.x is None or (best is not None and r.fun >= best.fun - 1e-9):
                continue
            on = np.flatnonzero(r.x > 1e-9)
            bad = np.argwhere(Q.N[np.ix_(N[on], N[on])] > 0)
            if not len(bad):
                best = r
                continue
            for j in bad[0]:
                o = ok.copy()
                o[on[j]] = False
                todo.append(o)
        return best, seen
    r, seen = go(())
    print("    without falls in the odd boxes: conditions", len(K), "| least mean mass^2", None if r is None else (round(r.fun, 4), [(int(box[N[q]]), round(float(m[N[q]]), 4), round(float(r.x[q]), 3)) for q in np.flatnonzero(r.x > 1e-6)]), "steps", seen, flush=True)
    print("    the same with each loop pair of the bottom on:")
    for a, b in sorted(want):
        qa, qb = w.get(a, ()), w.get(b, ())
        got = None
        if qa and qb:
            got, seen = go({qa[0], qb[-1]})
        out = None if got is None else (round(got.fun, 4), "fields", int((got.x > 1e-6).sum()), "other pairs on", sum(all(got.x[w[v][0]] > 1e-6 or got.x[w[v][-1]] > 1e-6 for v in t if v in w) for t in want if t != (a, b)))
        print("        pair", (a == b and "twice the same" or "", s.N[1][a], s.N[1][b]), "gives (plane, number of the five-bar, double, light)", "quark", sorted(want[a, b]), "lepton", sorted(lep[a, b]), "|", out, flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
