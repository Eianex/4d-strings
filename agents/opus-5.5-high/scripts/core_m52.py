# ruff: noqa: E501, E741
r"""CORE-38: M52 (turn (7,1,2)/6, exp(2 pi i Y) in one E8, the M50 element in the other) with Wilson lines  (report core-m52.md, R11440 to R11459)

The turn on the torus is (1,1,2)/6.  det(1 - g) = 1 x 1 x 3: windings modulo (1 - g) are Z3, so the torus admits ONE line, of order 3, on the plane turned by a third.
A line is A = lam / 3, lam in E8 x E8 modulo 3.  The three fixed points of that plane have local shifts V + f A, f = 0, 1, 2.
Sectors 1, 2, 4, 5: one third of the fixed points for each f.  Sectors 0 and 3 (plane still): the states must also be neutral under A.

  recheck        M52 with fractions only: floors, anomalies and families from the multiplets worked out by hand
  scan NAME      NAME = M52 or second (the other pair of elements with this turn and nothing below zero): complete list of the lines at the ceiling, spectra, families
  anyy           places with three net quark doublets: smallest k_Y over all hypercharges (needs both scans)
  triplets       the only place with separate colour and weak force and three net doublets: is there any hypercharge?
  rest           the exception found by `below`
  masses         origin of the fields, Higgs doublets, first-order terms (needs anyy)
  below          control: the other lines of M52, colour and weak force as separate factors
Intermediate files in /tmp/core-m52.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_m52.py recheck | scan M52 | scan second | anyy | triplets | masses | below
"""
import itertools
import pickle
import sys
from collections import Counter

import core_nine as N9
import numpy as np
import turn_theorem_spectrum as T

L8, TOL = T.L8, 1e-6
R8, B8 = L8.R, L8.S
whole = lambda z: np.abs(z - np.round(z)) < TOL  # noqa: E731
M52 = N9.String("six")
V = M52.V
LAB = {c[0]: c[1] / 12 for c in N9.CT.classes(6)}
VB = LAB[0, 0, 1, 0, 0, 0, 0, 1, 0], LAB[0, 1, 0, 0, 0, 0, 1, 0, 0]
TMP = "/tmp/core-m52/"
PW = 3**np.arange(8)


def coords(x):
    return np.round(x @ np.linalg.inv(B8)).astype(int)


ALL = np.array(list(itertools.product(range(3), repeat=8)))[:, ::-1]           # E8 / 3 E8, row n has index n


def norm8(y):
    z = L8.reduce(y)
    return float(z @ z)


def orbits(v):
    """orbits of E8 / 3 E8 under the reflections that keep v modulo E8: label of each class, one vector of each orbit"""
    keep = R8[whole(R8 @ v)]
    G = B8 @ B8.T
    lab = np.arange(3**8)
    perms = []
    for r in keep:
        c = coords(r)
        perms.append(((ALL - np.outer(np.round(ALL @ G @ c).astype(int), c)) % 3) @ PW)
    while True:
        new = lab
        for p in perms:
            new = np.minimum(new, new[p])
        if (new == lab).all():
            break
        lab = new
    reps, size = np.unique(lab, return_counts=True)
    return lab, reps, size


def mother(name):
    """the two strings with this turn and every turned class at zero: M52, and the pair (0,0,1,0,0,0,0,1,0), (0,1,0,0,0,0,1,0,0)"""
    global V
    V = M52.V if name == "M52" else np.array([VB[0], VB[1]])
    return V


def lines(show=True, below=False):
    """pairs of orbits (one on each E8), up to A -> -A: level matching at the three points and floors of the classes k = 1, 2"""
    side = []
    for i in (0, 1):
        lab, reps, size = orbits(V[i])
        rows = []
        for r, s in zip(reps, size, strict=True):
            a = ALL[r] @ B8 / 3
            sh = [V[i] + f * a for f in (0, 1, 2)]
            fl = [[norm8(k * x) / 2 for k in (1, 2)] for x in sh]
            rows.append(dict(a=a, size=int(s), nn=[x @ x for x in sh], fl=np.array(fl), minus=int(lab[(-ALL[r]) % 3 @ PW]), rep=int(r), w3=[norm8(3 * V[i] + f * a) / 2 for f in (0, 1, 2)], w0=norm8(a) / 2,
                             roots=int((whole(R8 @ V[i]) & whole(R8 @ a)).sum())))
        side.append(rows)
        if show:
            print(f"E8 number {i + 1}: {len(reps)} orbits of lines, sizes add up to {size.sum()}")
    d = [float(M52.d(k)) for k in (1, 2, 3)]
    need = M52.v @ M52.v
    tot, good, allc = 0, [], Counter()
    seen = set()
    for x in side[0]:
        for y in side[1]:
            if not all(abs(3 * (x["nn"][f] + y["nn"][f] - need) - round(3 * (x["nn"][f] + y["nn"][f] - need))) < TOL for f in (1, 2)):
                continue
            key = min((x["rep"], y["rep"]), (x["minus"], y["minus"]))
            if key in seen:
                continue
            seen.add(key)
            if key == (0, 0):
                continue
            tot += 1
            fl = x["fl"] + y["fl"] - 1 + np.array(d[:2])
            allc[round(fl.min(), 4)] += 1
            if (fl.min() > -TOL) != below:
                good.append(dict(A=np.array([x["a"], y["a"]]), size=x["size"] * y["size"], fl=fl, w3=[p + q - 1 + d[2] for p, q in zip(x["w3"], y["w3"], strict=True)], w0=x["w0"] + y["w0"] - 1, roots=x["roots"] + y["roots"],
                                 one=(x["rep"] == 0, y["rep"] == 0)))
    if show:
        print("consistent classes of one line:", tot, "; lowest energy of the classes 1 and 2:", sorted(allc.items()))
        print("at the ceiling:" if not below else "below it:", len(good), "; number of roots left", sorted(Counter(g["roots"] for g in good).items()))
    return good


class Point(N9.String):
    """the string at the fixed points f of the third plane: shift V + f A, one third of the points of the classes 1, 2, 4, 5"""
    def __init__(self, A, f):
        super().__init__("six")
        self.V = V + f * np.asarray(A)
        self.V2 = (self.V**2).sum() - self.v @ self.v
        assert abs(3 * self.V2 - round(3 * self.V2)) < TOL, "level matching"
        old = self.chi
        self.chi = lambda k, b: old(k, b) if k in (0, 3) else old(k, b) / 3


class Daughter:
    N = 6

    def __init__(self, A):
        self.A = np.asarray(A, float)
        self.pt = [Point(A, f) for f in (0, 1, 2)]
        self.st = None

    def states(self):
        """(k, boson, r, P, copies, energy, left oscillator energy, f)"""
        if self.st is None:
            a = 4 * self.A.ravel()                                              # the same line; a.(3V) is then two thirds of a whole number and the phase has order three
            out = []
            for k in (0, 3):
                c = k * (V.ravel() @ a) / 2
                assert abs(3 * c - round(3 * c)) < TOL
                out += [(*s, 0) for s in self.pt[0].sector(k) if whole(s[3] @ a - c)]
            for f, S in enumerate(self.pt):
                for k in (1, 2, 4, 5):
                    out += [(*s, f) for s in S.sector(k)]
            self.st = out
        return self.st


def matter(st):
    vec = np.array([s[3] for s in st if s[1] and abs(s[2][0] - 1) < TOL and s[3] @ s[3] > 1])
    fer = [(s[0], s[2], s[3], s[4]) for s in st if not s[1] and s[2][0] > 0]
    sca = [(s[0], s[2], s[3], s[4]) for s in st if s[1] and abs(s[2][0]) < TOL]
    return vec, fer, sca


def forces(vec):
    return " x ".join(sorted(N9.group(c, vec)[0] for c in N9.simple(vec)))


def kind(v):
    """which of the two pairs a local shift is: number of roots left on each E8"""
    return "x".join(str(int(whole(R8 @ v[i]).sum())) for i in (0, 1))


def scan(name="M52"):
    """spectra of the strings at the ceiling, hypercharges W - lambda - t/2 with W of norm 2 (k_Y 5/3) or 4 (17/3)"""
    mother(name)
    G = lines()
    G.sort(key=lambda g: (g["roots"], g["size"]))
    G.append(dict(A=np.zeros((2, 8)), size=1, fl=np.zeros((3, 2)), w3=[0, 0, 0], w0=0, roots=int((whole(R8 @ V[0])).sum() + whole(R8 @ V[1]).sum())))      # the mother herself
    W, okV = N9.pool(V)
    store = []
    for n, g in enumerate(G):
        D = Daughter(g["A"])
        st = D.states()
        assert min(s[5] for s in st) >= 0
        vec, fer, sca = matter(st)
        assert len(vec) == g["roots"]
        a = N9.anomaly(fer)
        nb, nf = (sum(s[4] for s in st if s[1] == b) for b in (True, False))
        kinds = [kind(V + f * g["A"]) for f in (0, 1, 2)]
        print(f"\n== {name} line {n + 1}: local shifts (roots left) {kinds}, orbit {g['size']}, forces {forces(vec)} x U(1)^{16 - np.linalg.matrix_rank(vec)}; Weyl {sum(f[3] for f in fer)}, complex scalars {sum(f[3] for f in sca) / 2}, N_b - N_f {nb - nf}; anomaly left {a[0]:.0e}, |trace| {np.sqrt(a[2] @ a[2]):.3f}")
        print("   floors (k=1,2) at f=0,1,2:", np.round(g["fl"], 3).tolist(), "class 3 with winding:", np.round(g["w3"][1:], 3).tolist(), "winding alone:", round(g["w0"], 3))
        ok = okV & whole(W @ g["A"].ravel())
        res = []
        for c, w, f1, f2, c1, c2, t in N9.places(vec):
            q = N9.count_q(fer, c1, c2, t)
            hit = np.nonzero((np.abs(W @ c1 - 1) < TOL) & (np.abs(W @ c2) < TOL) & (np.abs(W @ t - 1) < TOL))[0]
            cnt = Counter()
            for i in hit:
                y = W[i] - (2 * c1 + c2) / 3 - t / 2
                got, left = N9.family(fer, c1, c2, t, y)
                if len(set(got)) == 1 and got[0]:
                    cnt["5/3" if i < 480 else "17/3", bool(ok[i]), got[0], left] += 1
                    if got[0] == 3 and not left:
                        res.append((c, w, f1, f2, c1, c2, t, y, "5/3" if i < 480 else "17/3", bool(ok[i])))
            print(f"   colour {c}{'' if f1 else ' (inside)'}, weak {w}{'' if f2 else ' (inside)'}: net (3,2) {q[0]}, net (3,1) {q[1]}", dict(cnt) or "")
        store.append(dict(g=g, st=st, res=res, kinds=kinds, name=f"{name} {n + 1}", V=V))
        sys.stdout.flush()
    pickle.dump(store, open(TMP + f"scan-{name}.pkl", "wb"))


def recheck():
    """fractions only.  6 and 6bar of SU(6), 3 and 3bar of SU(3) as lists of weights; multiplets of left-handed fermions found by hand:
      broken currents of the first E8, phases 5, 2, 2, 3 (sixths) of the four spinor states: (6bar,3,2) once, (15,3,1) twice, (20,1,2) once; second E8 likewise
      sector 1: three fixed points, one state each; sector 4: 27 points; sector 3: 16 points = 1 alone + 5 groups of three, so phases 6, 5, 5"""
    from fractions import Fraction as Q
    cl = {c[0]: c[2] for c in N9.CT.classes(6)}
    a, b = cl[0, 0, 0, 0, 1, 0, 0, 0, 0], cl[0, 0, 0, 1, 0, 0, 0, 0, 1]
    print("left floors k = 1..5:", [str(N9.CT.floor_left(6, (1, 1, 2), k) + a[k] + b[k]) for k in range(1, 6)])
    t = [Q(7, 6), Q(1, 6), Q(1, 3)]
    for k in range(1, 6):
        s = [[x * y * k / 2 for x, y in zip(e, t, strict=True)] for e in itertools.product((1, -1), repeat=3)]
        print(f"   k = {k}: a supercharge of the string without turn survives g^{k}:", any(sum(x).denominator == 1 for x in s))
    print("   planes still under both g^k and g^b, pairs with some plane still:", sorted({(k, b_) for k in range(6) for b_ in range(6) if k % 3 == b_ % 3 == 0}), "- all inside {1, g^3}, which keeps a supercharge")
    # cubic anomalies: A(6) = 1, A(15) = 2, A(20) = 0; A(3) = 1
    print("   anomaly SU(6)a:", -1 * 3 * 2 + 2 * 2 * 3 - 3 * 2, " SU(3)a:", 6 * 2 + 2 * 15 - (12 + 15 * 2), " SU(6)b:", -2 - 2 * 4 + 2 * 2 + 2 * 2 + 2 * (6 - 5))
    # place 1: colour in SU(6)a, weak force SU(2)a.  6bar = (3bar, q) + singlets x_i;  hypercharge  q = -1/6, x = (1/2, 1/2, -1/2), plus half the SU(2)b2 root
    q, x = Q(-1, 6), [Q(1, 2), Q(1, 2), Q(-1, 2)]
    net = Counter()

    def add(rep, y, n):
        net[rep, y] += n
    add("3bar 2", q, 3)
    for y in x:
        add("1 2", y, 3)
        add("3", -q - y, 6)                                                     # 15 = antisymmetric square of 6 = (3, -q) + (-x_i)
    add("3bar", -2 * q, 6)
    for i, j in itertools.combinations(range(3), 2):
        add("1", -x[i] - x[j], 6)
    for h in (Q(1, 2), Q(-1, 2)):
        add("3bar", q + h, 3)
        for y in x:
            add("1", y + h, 3)
    out = Counter()
    for (r, y), n in net.items():
        if r == "3bar":
            out["3", -y] -= n
        elif r in ("1", "1 2"):
            out[r, abs(y)] += n if y > 0 else -n if y < 0 else 0
        else:
            out[r, y] += n
    print("   place 1, conjugate fields, net:", {f"{r} at {y}": n for (r, y), n in out.items() if n})
    print("   k_Y = 2 |Y|^2 =", 2 * (3 * q * q + sum(y * y for y in x) + Q(1, 2)))


def nets(fer, c1, c2, t):
    """signed net weights of the four kinds of field: (3,2), (3,1), (1,2), (1,1); an antitriplet with charge y counts as minus a triplet with charge -y"""
    F = np.array([c1, c2, t])
    Pr = np.eye(16) - np.linalg.pinv(F) @ F
    out, rep = {k: Counter() for k in "ABCE"}, {}
    for _k, _r, p, m in fer:
        a = tuple(np.round(F @ p).astype(int))
        if min(a) < 0:
            continue
        kind_, s = {(1, 0, 1): ("A", 1), (0, 1, 1): ("A", -1), (1, 0, 0): ("B", 1), (0, 1, 0): ("B", -1), (0, 0, 1): ("C", 0), (0, 0, 0): ("E", 0)}[a]
        q = Pr @ p
        key = lambda x: tuple((np.round(x, 4) + 0.).tolist())  # noqa: E731
        rep.setdefault(key(q), q), rep.setdefault(key(-q), -q)
        if s:
            out[kind_][key(s * q)] += s * m
        else:
            out[kind_][key(q)] += m
            out[kind_][key(-q)] -= m
    return {k: [(rep[p], m) for p, m in v.items() if m] for k, v in out.items()}, Pr


def shortest(fer, c1, c2, t, top=17 / 3 + .01, cap=40000):
    """smallest k_Y = 2 |Y|^2 over ALL hypercharges (any direction that leaves colour and weak force alone) with exactly three net families and nothing else net.
    Best first: a set of linear conditions on Y is ranked by its shortest solution.  A field with net copies must have a charge of the family or the same charge as a field of opposite sign: one more condition per branch."""
    import heapq
    N, Pr = nets(fer, c1, c2, t)
    s = sum(m for _, m in N["A"])
    if abs(s) != 3:
        return None
    s //= 3
    target = {"A": {1 / 6: 3 * s}, "B": {2 / 3: -3 * s, -1 / 3: -3 * s}, "C": {-1 / 2: 3 * s, 1 / 2: -3 * s}, "E": {1.: 3 * s, -1.: -3 * s}}      # charges may be counted with either sign of Y
    items = [(k, p, m) for k in "ABCE" for p, m in N[k]]
    K = np.array([k for k, *_ in items])
    P = np.array([p for _, p, _ in items])
    M = np.array([m for *_, m in items])
    ord_ = np.array(["ABCE".index(k) for k in K], float)
    val = {k: sorted(v) for k, v in target.items()}
    basis = np.linalg.svd(Pr)[0][:, :13]                                         # Y = basis . x
    P = P @ basis
    start = [((K == k) * M @ P, sum(c * m for c, m in target[k].items())) for k in "ABCE"]

    def solve(eq):
        """orthonormal rows and values, or None"""
        Qm, v = np.zeros((0, 13)), np.zeros(0)
        for a, b in eq:
            c = Qm @ a
            a, b = a - c @ Qm, b - c @ v
            n = np.sqrt(a @ a)
            if n < 1e-6:
                if abs(b) > 1e-6:
                    return None
                continue
            Qm, v = np.r_[Qm, [a / n]], np.r_[v, b / n]
        return Qm, v
    first = solve(start)
    heap, seen, cnt = [], set(), itertools.count()
    if first is not None:
        heap = [(first[1] @ first[1], next(cnt), *first)]
    n = 0
    while heap:
        z, _, Qm, v = heapq.heappop(heap)
        n += 1
        if 2 * z > top:
            return dict(k=None, nodes=n)
        if n > cap:
            return dict(k=None, nodes=n, open_=2 * z)
        con = P @ Qm.T @ v
        perp = P - P @ Qm.T @ Qm
        free = (perp**2).sum(1) > 1e-9
        best = None
        for k in "ABCE":
            I = np.nonzero(K == k)[0]
            g = Counter()
            ex = {}
            for i in I:
                ex.setdefault((tuple((np.round(perp[i], 4) + 0.).tolist()) if free[i] else (), round(float(con[i]), 4) + 0.), (perp[i], float(con[i])))
                g[free[i], tuple((np.round(perp[i], 4) + 0.).tolist()) if free[i] else (), round(float(con[i]), 4) + 0.] += int(M[i])
            fr = [(*ex[q, c], m) for (f, q, c), m in g.items() if f and m]
            de = {c: m for (f, q, c), m in g.items() if not f and m}
            cx = {c: ex[(), c][1] for c in de}
            bad = {c for c in {*de, *(round(x, 4) + 0. for x in val[k])} if de.get(c, 0) != next((m for x, m in target[k].items() if abs(x - c) < 2e-4), 0)}
            if not fr:
                if bad:
                    best = (0, [])
                    break
                continue
            for q, c, m in fr:
                br = [("v", x) for x in val[k]] + [("v", cx[x]) for x, mm in de.items() if mm * m < 0 and min(abs(x - w) for w in val[k]) > 2e-4] + [("p", qq, cc) for qq, cc, mm in fr if mm * m < 0]
                if best is None or len(br) < best[0]:
                    best = (len(br), [(q, c, b) for b in br])
        if best is None:
            y = basis @ (Qm.T @ v)
            return dict(k=2 * z, y=y, nodes=n, s=s, free=13 - len(Qm))
        for q, c, b in best[1]:
            a = np.array(q) if b[0] == "v" else np.array(q) - np.array(b[1])
            r = (b[1] if b[0] == "v" else b[2]) - c
            new = solve([*zip(Qm, v, strict=True), (a, r)])
            if new is None or 2 * (new[1] @ new[1]) > top:
                continue
            pe = P - P @ new[0].T @ new[0]                                       # states equal up to a relabelling of the charges count once: table of products of what is still free
            co = P @ new[0].T @ new[1]
            T_ = np.c_[co * 1000, M, ord_, np.sort(np.round(pe @ pe.T, 4) * 1000 + np.round(co, 4)[None] * 1730.3 + (M * .377 + ord_ * 7.77)[None], axis=1)]
            T_ = np.round(T_, 1) + 0.
            h = hash((round(new[1] @ new[1], 5), T_[np.lexsort(T_.T)].tobytes()))
            if h not in seen:
                seen.add(h)
                heapq.heappush(heap, (new[1] @ new[1], next(cnt), *new))
    return dict(k=None, nodes=n)


def triplets(limit=1500):
    """places with three net doublets and no family found: do the colour triplets admit ANY hypercharge?  M52 12 is a control that must give one.
    Only the conditions of (3,2) and (3,1).  Depth first; states equal up to a relabelling of the charges (same table of products) are visited once."""
    import time
    pl = []
    for name in ("M52 12", "second 13", "second 15"):
        x = next(z for z in pickle.load(open(TMP + f"scan-{name.split()[0]}.pkl", "rb")) if z["name"] == name)
        vec, fer, _ = matter(x["st"])
        pl += [(f"{name}: {z[0]}", *z[1:7], fer) for z in N9.places(vec) if abs(N9.count_q(fer, *z[4:7])[0]) == 3]
    for c, w, _f1, _f2, c1, c2, t, fer in pl:
        N, Pr = nets(fer, c1, c2, t)
        s = sum(m for _, m in N["A"]) // 3
        P = np.array([p for p, _ in N["B"]])
        M = np.array([m for _, m in N["B"]]) * -s                                # wanted: 3 at 2/3 and 3 at -1/3
        A = np.array([p for p, _ in N["A"]])
        U = np.linalg.svd(np.r_[A, P])[2][:np.linalg.matrix_rank(np.r_[A, P], tol=1e-6)]
        P, A = P @ U.T, A @ U.T
        n = len(U)
        print(f"{c}, {w}: {len(A)} doublet charges, {len(P)} triplet charges with net copies {sorted(M.tolist())}, {n} unknowns", flush=True)
        eq0 = (np.zeros((0, n)), np.zeros(0))

        def add(eq, a, b):
            Qm, v = eq
            c = Qm @ a
            a, b = a - c @ Qm, b - c @ v
            r = np.sqrt(a @ a)
            if r < 1e-6:
                return eq if abs(b) < 1e-6 else None
            return np.r_[Qm, [a / r]], np.r_[v, b / r]
        for a in A if len(A) <= 3 and all(m == s for _, m in N["A"]) else ():
            eq0 = add(eq0, a, 1 / 6)
        eq0 = add(eq0, M @ P, 1.)
        want, seen, stack, nodes, t0 = {.6667: 3, -.3333: 3}, set(), [eq0], 0, time.time()
        found = None
        while stack and time.time() - t0 < limit:
            Qm, v = stack.pop()
            nodes += 1
            con, perp = P @ Qm.T @ v, P - P @ Qm.T @ Qm
            G, H, fr, de = perp @ perp.T, [], {}, Counter()
            for i in range(len(P)):
                if G[i, i] < 1e-9:
                    de[round(float(con[i]), 4) + 0.] += int(M[i])
                else:
                    k = (*np.round(perp[i], 4) + 0., round(float(con[i]), 4) + 0.)
                    fr.setdefault(k, [i, 0])[1] += int(M[i])
            fr = [z for z in fr.values() if z[1]]
            bad = {q: want.get(q, 0) - de.get(q, 0) for q in {*de, *want}}
            bad = {q: z for q, z in bad.items() if z}
            if not fr:
                if not bad:
                    found = Qm, v
                    break
                continue
            pos, neg = sum(m for _, m in fr if m > 0), -sum(m for _, m in fr if m < 0)
            if sum(z for z in bad.values() if z > 0) > pos or -sum(z for z in bad.values() if z < 0) > neg:
                continue
            idx = [i for i, _ in fr]
            H = np.round(np.c_[1000 * con[idx], [m for _, m in fr], np.sort(np.round(G[np.ix_(idx, idx)], 4) * 1000 + np.round(con[idx], 4)[None] * 1730.3 + np.array([m for _, m in fr])[None] * .377, axis=1)], 1) + 0.
            h = hash((H[np.lexsort(H.T)].tobytes(), tuple(sorted(bad.items()))))
            if h in seen:
                continue
            seen.add(h)
            # the condition with fewest ways: a missing charge must be filled by some field of its sign; a field with net copies goes to a wanted charge or meets the opposite sign
            ways = [[(P[i], q) for i, m in fr if m * z > 0] for q, z in bad.items()]
            for i, m in fr:
                ways.append([(P[i], q) for q, z in {**{q: 1 for q in want}, **bad}.items() if z * m > 0 or q in want] + [(P[i] - P[j], 0.) for j, mm in fr if mm * m < 0])
            exact = {.6667: 2 / 3, -.3333: -1 / 3}
            for a, q in min(ways, key=len):
                b = exact.get(q, q)
                if q and q not in exact:
                    b = next((float(z) for z in con if abs(z - q) < 1e-3), q)
                new = add((Qm, v), a, b)
                if new is not None:
                    stack.append(new)
        print("   ", "a solution" if found else "no hypercharge at all" if not stack else "not finished", "; cases", nodes, "; seconds", round(time.time() - t0), flush=True)


def rest():
    """the one line of M52 below the ceiling without tachyon and with separate colour and weak force and three net doublets: any hypercharge?"""
    for n, g in enumerate(lines(show=False, below=True)):
        if g["roots"] != 26 and g["roots"] != 22 or g["size"] != 10800:
            continue
        vec, fer, _ = matter([z for z in Daughter(g["A"]).states() if z[5] == 0])
        if any(s_[5] < 0 for s_ in Daughter(g["A"]).states()):
            continue
        for c, w, f1, f2, c1, c2, t in N9.places(vec):
            if f1 and f2 and abs(N9.count_q(fer, c1, c2, t)[0]) == 3:
                r = shortest(fer, c1, c2, t)
                print(n, forces(vec), "floors", np.round(g["fl"], 3).tolist(), c, w, "smallest k_Y", r["k"], "nodes", r["nodes"], "stopped at", r.get("open_"), flush=True)


def anyy():
    """every place for colour and weak force with three net quark doublets, in all strings of both lists: the smallest k_Y"""
    from fractions import Fraction as Q
    out = []
    for name in ("M52", "second"):
        for x in pickle.load(open(TMP + f"scan-{name}.pkl", "rb")):
            vec, fer, _ = matter(x["st"])
            for c, w, f1, f2, c1, c2, t in N9.places(vec):
                if abs(N9.count_q(fer, c1, c2, t)[0]) != 3:
                    continue
                if x["name"] == "second 15" and f1:                              # excluded by its triplets alone: by hand in the report and `triplets`
                    continue
                r = shortest(fer, c1, c2, t)
                res = sorted({z[8] + (" whole" if z[9] else "") for z in x["res"] if z[0] == c and z[1] == w})
                print(f"{x['name']}: {forces(vec)}; colour {c}{'' if f1 else ' (inside)'}, weak {w}{'' if f2 else ' (inside)'}: smallest k_Y {Q(r['k']).limit_denominator(1000) if r['k'] else None}, nodes {r['nodes']}, stopped at {r.get('open_')}; W readings {res}", flush=True)
                out.append((x["name"], c, w, f1, f2, c1, c2, t, r))
    pickle.dump(out, open(TMP + "anyy.pkl", "wb"))


def mass(st, c1, c2, t, y):
    """origin of each field, Higgs doublets, first-order terms fermion fermion scalar, extra and fractional matter.
    A term is allowed when charges, right momenta of the three planes, sectors and fixed points (sum of k f modulo 3) add up to zero; only scalars without oscillators."""
    F = [(s_[0], s_[2], s_[3], s_[4], s_[7]) for s_ in st if not s_[1] and s_[2][0] > 0]
    H = [(s_[0], s_[2], s_[3], s_[4], s_[7]) for s_ in st if s_[1] and abs(s_[2][0]) < TOL and s_[6] == 0]
    key = lambda x: tuple(np.round(72 * np.asarray(x)).astype(int) + 0)  # noqa: E731
    sc = {(k, k * f % 3, key(p), key(r[1:])) for k, r, p, _, f in H}
    lab = lambda Z: np.round(np.array([[*(np.array([c1, c2, t]) @ p), 6 * (y @ p)] for _, _, p, _, _ in Z]), 3) + 0.  # noqa: E731
    LF, LH = lab(F), lab(H)
    top = lambda a, L: np.nonzero((np.abs(L - np.array(a)) < 1e-3).all(1))[0]  # noqa: E731
    m = np.array([x[3] for x in F])
    net = sum(m[top(N9.CJ((0, 1, 1, 1)), LF)]) - sum(m[top((0, 1, 1, 1), LF)])
    f = {n: (a if net < 0 else N9.CJ(a)) for a, n in N9.SM.items()}
    if sum(m[top(f["u"], LF)]) - sum(m[top(N9.CJ(f["u"]), LF)]) != 3:
        return None
    by = {n: {int(k): (int(sum(m[i] for i in top(a, LF) if F[i][0] == k)), int(sum(m[i] for i in top(N9.CJ(a), LF) if F[i][0] == k))) for k in range(6) if any(F[i][0] == k for i in (*top(a, LF), *top(N9.CJ(a), LF)))} for n, a in f.items()}
    tr = {(0, 0): {(0, 0)}, (1, 0): {(1, 0), (-1, 1), (0, -1)}, (0, 1): {(0, 1), (1, -1), (-1, 0)}}
    term = {}
    for a, b in ("Qu", "Qd", "Le"):
        z = Counter()
        B = [j for j in np.nonzero(np.abs(LF[:, 3] - f[b][3]) < 1e-3)[0] if (LF[j, 0], LF[j, 1]) in tr[f[b][:2]] and abs(LF[j, 2]) == f[b][2]]
        for i in top(f[a], LF):
            for j in B:
                k = (-F[i][0] - F[j][0]) % 6
                if (k, (-F[i][0] * F[i][4] - F[j][0] * F[j][4]) % 3, key(-F[i][2] - F[j][2]), key(-F[i][1][1:] - F[j][1][1:])) in sc:
                    z[int(F[i][0]), int(F[j][0]), int(k)] += 1
        term[a + b] = dict(sorted(z.items()))
    hw = (LF[:, :3] >= 0).all(1)
    frac = sum(m[i] * (LF[i, 0] + 1) * (LF[i, 1] + 1) * (LF[i, 0] + LF[i, 1] + 2) / 2 * (LF[i, 2] + 1) for i in np.nonzero(hw)[0] if abs((x := LF[i, 3] / 6 + LF[i, 2] / 2 - (LF[i, 0] + 2 * LF[i, 1]) / 3) - round(x)) > 1e-3)
    return dict(fields=by, higgs=int(sum(H[i][3] for i in (*top((0, 0, 1, 3), LH), *top((0, 0, 1, -3), LH)))) // 2, terms=term, extra=int(m[(LF != 0).any(1)].sum()) - 45, fractional=int(frac))


def masses():
    """readings of the places with three families: whole charges (k_Y 17/3) and the shortest hypercharge"""
    for name in ("M52", "second"):
        pl = [z for z in pickle.load(open(TMP + "anyy.pkl", "rb")) if z[0].split()[0] == name]
        for x in pickle.load(open(TMP + f"scan-{name}.pkl", "rb")):
            for z in [z for z in pl if z[0] == x["name"]]:
                print(f"\n{x['name']}: {forces(matter(x['st'])[0])}, colour {z[1]}, weak {z[2]}")
                if z[8] and z[8]["k"]:
                    y = -z[8]["y"]                                              # N9.SM calls (0,1) the quark
                    print("   shortest:", 2 * y @ y, "6Y =", np.round(6 * y, 3).tolist(), "\n     ", mass(x["st"], *z[5:8], y))
                seen = Counter()
                for r in x["res"]:
                    if r[0] == z[1] and r[1] == z[2] and r[9]:
                        seen[str(mass(x["st"], *r[4:8]))] += 1
                for w, n in seen.most_common():
                    print(f"   whole charges, 17/3, {n} hypercharges: {w}")


def below():
    """control: the lines of M52 with some class below zero.  Colour and weak force as separate factors, three net quark doublets, k_Y 5/3 of SU(5) type or 17/3 with whole charges, tachyons"""
    W, okV = N9.pool(V)
    n3, out = Counter(), []
    for n, g in enumerate(lines(below=True)):
        root = np.r_[np.c_[R8, 0 * R8], np.c_[0 * R8, R8]]
        f = forces(root[whole(root @ V.ravel()) & whole(root @ g["A"].ravel())]).split(" x ")
        if "SU(3)" not in f or "SU(2)" not in f:
            n3["no separate SU(3) and SU(2)"] += 1
            continue
        D = Daughter(g["A"])
        st = D.states()
        tach = sum(s_[4] for s_ in st if s_[5] < 0)
        vec, fer, _ = matter([s_ for s_ in st if s_[5] == 0])
        assert N9.anomaly(fer)[0] < 1e-6
        ok = okV & whole(W @ g["A"].ravel())
        ok[:480] = True
        hits = Counter()
        for c, w, f1, f2, c1, c2, t in N9.places(vec):
            if not (f1 and f2) or abs(N9.count_q(fer, c1, c2, t)[0]) != 3:
                continue
            hits["three net doublets"] += 1
            for i in np.nonzero(ok & (np.abs(W @ c1 - 1) < TOL) & (np.abs(W @ c2) < TOL) & (np.abs(W @ t - 1) < TOL))[0]:
                y = W[i] - (2 * c1 + c2) / 3 - t / 2
                got, left = N9.family(fer, c1, c2, t, y)
                if got == (3,) * 5 and not left:
                    hits["5/3" if i < 480 else "17/3"] += 1
                    out.append((n, g, c, w, c1, c2, t, y, "5/3" if i < 480 else "17/3", tach))
        n3["tachyon" if tach else "no tachyon", "three net doublets" if hits else "not three", "5/3" if hits["5/3"] else "", "17/3" if hits["17/3"] else ""] += 1
        if hits:
            print(n, "floor", round(g["fl"].min(), 3), "orbit", g["size"], "x".join(f), "tachyons", tach, dict(hits), flush=True)
    print("summary:", *sorted(n3.items(), key=str), sep="\n   ")
    pickle.dump(out, open(TMP + "below.pkl", "wb"))


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
