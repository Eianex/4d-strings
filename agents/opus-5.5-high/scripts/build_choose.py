# ruff: noqa: E501, E731, E741, N803, N806
"""build-choose: one-loop masses of the scalars of a string without superpartners from its massless content alone (report build-choose.md)

    48 pi^2 m^2 / g^2 = S + V - F     S = sum over complex scalars of the four-scalar contact c_ij, V = 3 C / 2, F = 2 per pair of fermions that the field joins
order K:NUM ...  : the rule alone on strings K:NUM (or flip:J, the J-th flipped SU(5) x SU(8) string): signs, cures, directions, division scalars
fall K:NUM ...   : tree level, fourth order: can a neutral field (or a direction with D = F = 0 of neutral ones) and a scalar of the division fall without limit?
twice K:NUM      : every coupling K with the zero picture on one field and on the other
roll K:NUM ...   : exact masses: the string follows its steepest D = F = 0 direction; which charged scalars stay without tree mass, and their one-loop mass with the D term that the direction itself fixes
rule K:NUM ...   : the rule against the exact masses in local/loop20/masses_K_NUM_8_0.pkl
"""
import collections
import pickle
import sys

import numpy as np

C = collections.Counter
ONE = 6 * np.r_[np.zeros(6, int), 1, 1, 1]
U = 1 / (48 * np.pi**2)
_right = {}


def right():
    """supercurrent and metric of the right labels, once"""
    if not _right:
        import contextlib
        import io

        from build_loop20 import current
        from build_nolock import T10
        with contextlib.redirect_stdout(io.StringIO()):
            SR, r6, cur = current()
        x = np.linalg.solve(SR, np.ones(6)) / 6
        _, _, _e6, _c6, r6 = T10.lat()
        _right.update(S=SR, r6=r6, cur=cur, x=x, inv=np.linalg.inv(SR).T)
    return _right


def vec(lab):
    """right vectors (6 + 4) from the nine labels"""
    lab = np.atleast_2d(lab)
    return np.c_[lab[:, :6] / 6 @ right()["inv"], np.zeros(len(lab)), lab[:, 6:] / 6]


class Rule:
    def __init__(self, s):
        """s: string with out (f, s: left vectors, right labels, sectors) and roots"""
        self.s = s
        (self.p, self.r, self.sec), (pf, rf, _sf) = s.out["s"], s.out["f"]
        self.w, wf = np.round(72 * self.p).astype(int), np.round(72 * pf).astype(int)
        self.hand = self.r[:, 6:].sum(1)
        key = lambda w, r: tuple(w.tolist()) + tuple(r.tolist())
        self.at = {key(a, b): i for i, (a, b) in enumerate(zip(self.w, self.r, strict=True))}
        n = len(self.p)
        self.conj = np.array([self.at[key(-a, -b)] for a, b in zip(self.w, self.r, strict=True)])
        # forces
        self.root = np.zeros((n, n), bool)
        for x in np.round(72 * s.roots).astype(int):
            for i in range(n):
                j = self.at.get(key(self.w[i] + x, self.r[i]))
                if j is not None:
                    self.root[i, j] = True
        self.C = 2 + self.root.sum(1)
        # fermion pairs joined by the field or its conjugate
        self.F = np.zeros(n)
        sums = C()
        for i in range(len(wf)):
            a, b = wf[i] + wf[i + 1:], rf[i] + rf[i + 1:]
            g = np.abs((a**2).sum(1) / 72**2 - 2) < .01
            for x, y in zip(a[g], b[g], strict=True):
                sums[key(x, y)] += 1
        for k, m in sums.items():
            i = self.at.get(k)
            if i is not None:
                self.F[i] += m
                self.F[self.conj[i]] += m
        # products of three, ordinary fields
        self.N = np.zeros((n, n))
        for h in (6, -6):
            a = np.flatnonzero(self.hand == h)
            for i in a:
                for j in a:
                    if self.at.get(key(-self.w[i] - self.w[j], np.sign(h) * ONE - self.r[i] - self.r[j])) is not None:
                        self.N[i, j] = 1

    def contact(self, i, js):
        """c_ij by the amplitude <chi_i+ phi_j+ phi_j chi_i>, half of both orders, momenta: x = - y / 2"""
        import mpmath as mp
        from build_loop20 import picture
        mp.mp.dps = 30
        R, m = right(), self.__dict__.setdefault("memo", {})
        y = mp.mpf(10)**-6
        x = -y / 2

        def area(A, n):
            k = A, n
            if k not in m:
                a = mp.mpf(A) / 36
                g, rg = mp.gamma, mp.rgamma
                m[k] = g(1 + a + x) * g(y - 1) * g(1 - a - n - x - y) * rg(-a - n - x) * rg(2 - y) * rg(a + x + y)
            return m[k]
        out = []
        vi = vec(self.r[i])[0]
        for j in js:
            kj = ("pic", *self.r[j].tolist())
            if kj not in m:
                vj = vec(self.r[j])[0]
                z = picture(vj[:6], vj[6:], R["r6"], R["cur"], R["x"])[0]
                m[kj] = vj, np.array([v for v, _ in z]), np.array([w for _, w in z])
            vj, P, w = m[kj]
            a = float(self.p[i] @ self.p[j])
            k = kj, tuple(self.r[i].tolist()), round(a, 4)
            if k not in m:
                t = mp.mpf(0)
                for s in (1, -1):
                    A = round(s * a * 36)
                    assert abs(A / 36 - s * a) < 1e-6
                    for b, q in _gather(s * P @ vi - s * a, w):
                        t += q * area(A, b)
                    b = s * vj @ vi - s * a
                    assert abs(b - round(b)) < 1e-5
                    t -= y * area(A, round(b))
                m[k] = -float(t) / 2
            out.append(m[k])
        return np.array(out)

    def scalars(self, i):
        """S of scalar i: sum over one of each conjugate pair"""
        h = self.hand[i]
        ord_, zero = np.flatnonzero(self.hand == (h or 6)), [j for j in np.flatnonzero(self.hand == 0) if j < self.conj[j]]
        if h:
            a = (self.p[ord_] @ self.p[i] + self.root[i, ord_]) / 2 + self.N[i, ord_]
            a = a + (ord_ == i) * 1.
        else:
            a = self.contact(i, ord_)
        b = self.contact(i, zero) if len(zero) else np.zeros(1)
        if not h:                                                            # exchange of a light force vector: the limit of the amplitude depends on the momenta; its contact is that of the D terms
            b = b + 1.5 * (self.root[i, zero] | self.root[i, self.conj[zero]]) + 3. * np.isin(zero, (i, self.conj[i]))
        return a.sum(), b.sum()

    def mass(self, i):
        a, b = self.scalars(i)
        return U * (a + b + 1.5 * self.C[i] - 2 * self.F[i]), a, b


def _gather(b, w):
    assert np.abs(b - np.round(b)).max() < 1e-5
    c = collections.defaultdict(float)
    for x, y in zip(np.round(b).astype(int).tolist(), w.tolist(), strict=True):
        c[x] += y
    return c.items()


def string(k, num):
    from build_nolock import D, Mother, NoSusy
    M = Mother(int(k))
    _row, d, e, three, _lk = pickle.load(open(D + f"good{k}.pkl", "rb"))[int(num)]
    s = NoSusy(M, d, *e).spectrum()
    s.three = three
    return s


def rule(*names):
    for nm in names:
        k, num = nm.split(":")
        Q = Rule(string(k, num))
        # control of the contact against charges, ordinary fields
        a = np.flatnonzero(Q.hand == 6)
        rng, bad = np.random.default_rng(0), 0
        for i in rng.choice(a, 12, replace=False):
            j = a[(a != i) & ~Q.root[i, a]]
            bad = max(bad, np.abs(Q.contact(i, j) - ((Q.p[j] @ Q.p[i] + Q.root[i, j]) / 2 + Q.N[i, j])).max())
        z = np.flatnonzero(Q.hand == 0)
        if len(z):
            sym = max(np.abs(Q.contact(i, z) - np.array([Q.contact(j, [i])[0] for j in z])).max() for i in rng.choice(z, 4, replace=False))
        else:
            sym = 0
        print(nm, "| contact against charges, pairs that no force joins", round(float(bad), 6), "| symmetry among the scalars of the division", round(float(sym), 6))
        L = pickle.load(open(f"local/loop20/masses_{k}_{num}_8_0.pkl", "rb"))
        rows = []
        tot = Q.p[a].sum(0)
        for z in L:
            i = z["i"] if Q.hand[z["i"]] >= 0 else Q.conj[z["i"]]
            m, s1, s2 = Q.mass(i)
            rows.append((z["m2"], m, U * float(Q.p[i] @ tot) / 2 if Q.hand[i] else 0, s1, s2, Q.C[i], Q.F[i], Q.hand[i], len(z["members"]), z["name"], i))
        pickle.dump(rows, open(f"local/choose/rule_{k}_{num}.pkl", "wb"))
        x, y, q = (np.array([r[c] for r in rows]) for c in (0, 1, 2))
        h = np.array([r[7] for r in rows]) != 0
        for what, g in (("all", h | ~h), ("ordinary", h), ("division", ~h)):
            if g.any():
                print("  ", what, int(g.sum()), "| signs right", int(((x > 0) == (y > 0))[g].sum()), "always positive", int((x > 0)[g].sum()), "anomalous part alone", int(((x > 0) == (q > 0))[g].sum()), "| cosine", round(float(x[g] @ y[g] / np.linalg.norm(x[g]) / np.linalg.norm(y[g])), 3), "correlation", round(float(np.corrcoef(x[g], y[g])[0, 1]), 3), "slope", round(float(x[g] @ y[g] / (y[g] @ y[g])), 3), "| spread of exact - rule", round(float((x - y)[g].std()), 4), "mean", round(float((x - y)[g].mean()), 4))
        for r in rows[:: max(1, len(rows) // 14)]:
            print("     exact", round(r[0], 4), "rule", round(r[1], 4), "| S ordinary, S division, C, F", round(r[3], 2), round(r[4], 2), r[5], r[6], "hand", r[7], r[9])


def flip(j):
    """flipped string S_j of build-onesix (branch build-excess; its script in local/choose) and its place"""
    sys.path.append("local/choose")
    import build_onesix as O
    from build_nolock import Place
    L = pickle.load(open("local/nolock/flip_9.pkl", "rb"))
    _a, (d, e, sel) = [x for x in L.items() if set(x[0][1]) == {3} and x[0][2]][int(j)]
    s = O.once(O.NoSusy(O.bare(9), d, e))
    return s, Place(s, sel)


def place(k, num):
    """string K:NUM with its first place that has the lock and the right-handed force"""
    from build_nolock import Gate, Place, lock, readings
    s = string(k, num)
    R = readings(s)
    for v in s.three:
        if "A7@2" not in lock(s, R[v][2]):
            continue
        p = Place(s, R[v])
        try:
            Gate(p, 2)
        except StopIteration:
            continue
        return s, p
    print("   (no SU(8) lock with a right-handed force: first place with three families)")
    return s, Place(s, R[s.three[0]])


def strong(s):
    """roots of the hidden forces of level two: SU(8), or SU(4) x SU(4)"""
    return np.vstack([r for _, r, w in s.G if w == 2] or [np.zeros((1, 33))])


def least(Q, m, N, most=400):
    """direction with D = 0 among the fields N, no two of them in a product of three, with the least mean mass (branch and bound)"""
    from scipy.optimize import linprog
    best, todo, seen = None, [N], 0
    while todo and seen < most:
        at = todo.pop()
        seen += 1
        u = linprog(m[at], A_eq=np.vstack([Q.p[at].T, np.ones(len(at))]), b_eq=np.r_[np.zeros(33), 1], method="highs")
        if u.x is None or (best is not None and u.fun >= best.fun - 1e-9):
            continue
        on = at[u.x > 1e-9]
        bad = np.argwhere(Q.N[np.ix_(on, on)] > 0)
        if not len(bad):
            u.at = at
            best = u
            continue
        i, j = on[bad[0]]
        todo += [at[at != j], at[at != i]]
    if todo:
        print("     (search cut)")
    return best


def order(*names):
    from scipy.linalg import null_space
    from scipy.optimize import linprog
    from scipy.sparse.csgraph import connected_components
    for nm in names:
        exact = nm.endswith("=")
        k, num = nm.rstrip("=").split(":")
        s, pl = flip(num) if k == "flip" else place(k, num)
        Q, H = Rule(s), pl.S
        n = len(Q.p)
        _, comp = connected_components(Q.root)
        keep = [i for i in range(n) if Q.hand[i] == 6 or (Q.hand[i] == 0 and comp[i] <= comp[Q.conj[i]])]
        m = np.full(n, np.nan)
        for c in {comp[i] for i in keep}:
            v = np.flatnonzero(comp == c)
            m[v] = Q.mass(v[0])[0]
        if exact:
            by = m.copy()
            m[:] = np.nan
            for z in pickle.load(open(f"local/loop20/masses_{k}_{num}_8_0.pkl", "rb")):
                m[z["members"] + z["conj"]] = z["m2"]
        ch = np.round(2 * Q.p @ H.T).astype(int)
        r8 = strong(s)
        zero = (ch == 0).all(1) & (np.abs(Q.p @ r8.T).max(1) < 1e-6)
        kind, reps = {}, {}
        for c in {comp[i] for i in keep}:
            v = np.flatnonzero(comp == c)
            col, weak = (ch[v][:, :2] != 0).any(), (ch[v][:, 3] != 0).any()
            z = zero[v].any()
            reps[c] = v[0]
            kind[c] = ("breaker " if z and (col or weak) else "") + ("colour and weak" if col and weak else "colour" if col else "weak" if weak else "neutral" if z else "electric charge only" if (ch[v][:, 2] != 0).any() else "hidden")
        div = {c for c in kind if Q.hand[reps[c]] == 0}
        print(nm, "+".join(sorted(f"{a}@{w}" for a, _, w in s.G)), "| fermions, scalars", len(s.out["f"][0]), n, "| multiplets", len(kind), "negative", sum(bool(m[reps[c]] < 0) for c in kind), "| length of the anomalous charge", round(float(np.linalg.norm(Q.p[Q.hand == 6].sum(0))), 2))
        for what in sorted(set(kind.values())):
            for dv in (False, True):
                x = np.array([m[reps[c]] for c in kind if kind[c] == what and (c in div) == dv])
                if len(x):
                    print("    ", "division" if dv else "ordinary", what, "| multiplets", len(x), "negative", int((x < 0).sum()), "below -0.013", int((x < -.013).sum()), "| least", x.min().round(4), "largest", x.max().round(4))
        if exact:
            x, y = (np.array([a[reps[c]] for c in kind]) for a in (m, by))
            h = np.array([c not in div for c in kind])
            print("     rule against exact: signs right", int(((x > 0) == (y > 0)).sum()), "always positive", int((x > 0).sum()), "| cosine all", round(float(x @ y / np.linalg.norm(x) / np.linalg.norm(y)), 3), "ordinary", round(float(x[h] @ y[h] / np.linalg.norm(x[h]) / np.linalg.norm(y[h])), 3), "slope", round(float(x @ y / (y @ y)), 3), "spread", round(float((x - y).std()), 4))
            fc = np.array(["colour" in kind[c] for c in kind])
            print("     coloured: signs right", int(((x > 0) == (y > 0))[fc].sum()), "of", int(fc.sum()), "always positive", int((x > 0)[fc].sum()))
        N, uu = np.flatnonzero(zero & (Q.hand == 6)), np.zeros(n)
        u = least(Q, m, N)
        if u is not None:
            uu[u.at] = u.x
            N0 = linprog(m[N], A_eq=np.vstack([Q.p[N].T, np.ones(len(N))]), b_eq=np.r_[np.zeros(33), 1], method="highs")
            print("     least mean mass over D = 0 without looking at the products of three", round(N0.fun, 4))
            on = np.flatnonzero(uu > 1e-9)
            print("     neutral fields", len(N), "| least mean mass over D = 0 with no product of three in the way", round(u.fun, 4), "with", len(on), "fields", [(int(i), kind[comp[i]], round(float(m[i]), 4), round(float(uu[i]), 3)) for i in on], dict(C(kind[comp[i]] for i in on)))
        else:
            print("     neutral fields", len(N), "| no D = 0 direction at all")
        e = np.flatnonzero((ch[:, [0, 1, 3]] == 0).all(1) & (np.abs(Q.p @ r8.T).max(1) < 1e-6) & (Q.hand == 6))
        w = least(Q, m, e)
        if w is not None:
            on = w.at[w.x > 1e-9]
            print("     the same with fields that carry only electric charge too:", len(e), "fields, least", round(w.fun, 4), "|", [(int(i), int(ch[i, 2]), round(float(m[i]), 4)) for i in on])
        # charged scalars without a partner at first order: can any D term make them all positive?
        Z, part = set(N.tolist()), np.zeros(n, bool)
        key = lambda w, r: tuple(w.tolist()) + tuple(r.tolist())
        for i in np.flatnonzero(Q.hand == 6):
            for j in np.flatnonzero(Q.N[i]):
                if Q.at.get(key(-Q.w[i] - Q.w[j], ONE - Q.r[i] - Q.r[j])) in Z:
                    part[i] = part[j] = True
        K = null_space(H)                                                    # D terms that leave our charges alone
        for what, g in (("colour", (ch[:, :2] != 0).any(1)), ("weak without colour", (ch[:, :2] == 0).all(1) & (ch[:, 3] != 0)), ("electric charge only", (ch[:, [0, 1, 3]] == 0).all(1) & (ch[:, 2] != 0))):
            al = np.flatnonzero(g & (Q.hand == 6))
            i = al[~part[al]]
            if not len(i):
                print("    ", what, "| fields", len(al), "all with partner")
                continue
            A = Q.p[i] @ K
            box = [(None, None)] * A.shape[1] + [(None, 1)]
            cost = np.r_[np.zeros(A.shape[1]), -1]
            t = linprog(cost, A_ub=np.c_[-A, np.ones(len(i))], b_ub=m[i], bounds=box, method="highs")
            e = linprog(cost, A_ub=np.vstack([np.c_[-A, np.ones(len(i))], np.c_[-Q.p[N] @ K, np.zeros(len(N))]]), b_ub=np.r_[m[i], m[N]], bounds=box, method="highs")
            print("    ", what, "| fields", len(al), "without partner at first order", len(i), "of them negative", int((m[i] < 0).sum()), "| best least mass with free D terms", round(-t.fun, 4), "| neutral ones held too", None if e.x is None else round(-e.fun, 4))
        z = [c for c in div if "colour" in kind[c] or "weak" in kind[c]]
        print("     division scalars that feel our forces:", len(z), "multiplets", sorted({kind[c] for c in z}), "sizes", [int((comp == c).sum()) for c in z][:8])
        if z and uu.any():
            on = np.flatnonzero(uu > 1e-9)
            tr = [float(uu[on] @ Q.contact(i, on)) for c in z for i in np.flatnonzero(comp == c) if ch[i, [0, 1, 3]].any()]
            at = {c: np.flatnonzero(comp == c) for c in {comp[i] for c in z for i in np.flatnonzero(comp == c)}}
            al, rows = np.flatnonzero(Q.hand == 0), {}
            for i in al:
                rows[key(Q.w[i], Q.r[i])] = i
            mix = sum(key(Q.w[i] + Q.w[a] - Q.w[b], Q.r[i] + Q.r[a] - Q.r[b]) in rows for c in at for i in at[c] for a in on for b in on if a != b)
            print("     pairs of them that two fields of the direction can mix:", mix)
            print("     their tree mass along that direction, diagonal part: least", round(min(tr), 4), "largest", round(max(tr), 4))
        sys.stdout.flush()


def quartic(Q, v):
    """least V4 / v^2 of one multiplet: |sum p_i v_i|^2 / 4 over equal values of weights that no root joins (greedy largest set)"""
    G = np.round(Q.p[v] @ Q.p[v].T, 4)
    best = .5
    for a in range(min(len(v), 12)):
        s = [a]
        for b in range(len(v)):
            if b not in s and (G[b, s] < 1e-6).all():
                s.append(b)
                best = min(best, G[np.ix_(s, s)].sum() / 4 / len(s)**2)
    return best


def fall(*names):
    from scipy.sparse.csgraph import connected_components
    for nm in names:
        k, num = nm.split(":")
        s, pl = flip(num) if k == "flip" else place(k, num)
        Q = Rule(s)
        _, comp = connected_components(Q.root)
        ch = np.round(2 * Q.p @ pl.S.T).astype(int)
        r8 = strong(s)
        N = np.flatnonzero((ch == 0).all(1) & (np.abs(Q.p @ r8.T).max(1) < 1e-6) & (Q.hand == 6))
        z = np.flatnonzero(Q.hand == 0)
        reps = [np.flatnonzero(comp == c) for c in sorted({comp[i] for i in z}) if c <= comp[Q.conj[np.flatnonzero(comp == c)[0]]]]
        print(nm, "| neutral fields", len(N), "| multiplets of the division", len(reps))
        bad, near = {"ours": [0, 0], "hidden": [0, 0]}, 9.
        for v in reps:
            ours = (ch[v] != 0).any()
            neu = (ch[v] == 0).all(1) & (np.abs(Q.p[v] @ r8.T).max(1) < 1e-6)
            q = max(quartic(Q, v), 0)
            K = np.array([Q.contact(i, N) for i in (v if len(v) <= 2 else v[[0, -1]])]).min(0)
            lim = -np.sqrt(2 * q)
            c = np.zeros(len(Q.p))
            c[N] = Q.contact(v[0], N)
            d = least(Q, c, N)
            w = "ours" if ours else "hidden"
            m = Q.mass(v[0])[0]
            if d is not None and d.fun < -1e-6:
                near = min(near, m / -d.fun)
            bad[w][0] += int((K < lim - 1e-6).sum())
            bad[w][1] += int(d is not None and d.fun < -1e-6)
            print("    ", w, "size", len(v), "sector", tuple(int(x) for x in Q.sec[v[0]]), "neutral inside" if neu.any() else "", "| one-loop mass by the rule", round(m, 4), "| V4 / v^2", round(q, 4), "limit for K", round(lim, 3), "| least K", round(K.min(), 3), "pairs below", int((K < lim - 1e-6).sum()), "| along D = F = 0: least sum K u", None if d is None else round(d.fun, 3), "" if d is None else [(int(d.at[i]), round(float(d.x[i]), 2)) for i in np.flatnonzero(d.x > 1e-9)][:6])
        print("    TOTAL", {a: f"pairs {b[0]}, multiplets with a falling flat direction {b[1]}" for a, b in bad.items()}, "| first one to turn: sum of phi^2 =", round(near, 3), "M_s^2", flush=True)


def twice(nm):
    """K of the most negative pair: zero picture on one field, on the other, and by adding the exchanged states one by one"""
    k, num = nm.split(":")
    s, pl = flip(num) if k == "flip" else place(k, num)
    Q = Rule(s)
    ch = np.round(2 * Q.p @ pl.S.T).astype(int)
    N, z = np.flatnonzero((ch == 0).all(1) & (Q.hand == 6)), np.flatnonzero(Q.hand == 0)
    worst = {}
    for i in z[:: max(1, len(z) // 24)]:
        for j, c in zip(N, Q.contact(i, N), strict=True):
            worst.setdefault((round(float(Q.p[i] @ Q.p[j]), 3), round(float(c), 4)), (i, j))
    for (a, c), (i, j) in sorted(worst.items()):
        print("p.p", a, "| K with the zero picture on the neutral field", c, "| on the scalar of the division", round(float(Q.contact(j, [i])[0]), 4))


def roll(*names):
    for nm in names:
        k, num = nm.split(":")
        s, pl = flip(num) if k == "flip" else place(k, num)
        Q = Rule(s)
        n = len(Q.p)
        m, name = np.full(n, np.nan), [""] * n
        for z in pickle.load(open(f"local/loop20/masses_{k}_{num}_8_0.pkl", "rb")):
            m[z["members"] + z["conj"]] = z["m2"]
            for i in z["members"] + z["conj"]:
                name[i] = z["name"]
        ch = np.round(2 * Q.p @ pl.S.T).astype(int)
        r8 = strong(s)
        zero = (ch == 0).all(1) & (np.abs(Q.p @ r8.T).max(1) < 1e-6)
        N = np.flatnonzero(zero & (Q.hand == 6))
        d = least(Q, m, N)
        on, u = d.at[d.x > 1e-9], d.x[d.x > 1e-9]
        P = Q.p[on]
        y = np.linalg.lstsq(P @ P.T, d.fun - m[on], rcond=None)[0]
        D = y @ P
        print(nm, "direction", [(int(i), name[i], round(float(m[i]), 4), round(float(x), 2)) for i, x in zip(on, u, strict=True)], "mean", round(d.fun, 4), "| on-fields level to", float(np.abs(m[on] + P @ D - d.fun).max().round(6)))
        gone = {j for i in on for j in np.flatnonzero(Q.root[i])}                # moved by a force: eaten or D-heavy
        kept = [x for x in s.roots if np.abs(P @ x).max() < 1e-6]
        print("     roots left", len(kept), "of", len(s.roots), "| of ours", sum((np.round(2 * x @ pl.S.T) != 0).any() for x in kept), "| rank of the direction", np.linalg.matrix_rank(P))
        al = [i for i in np.flatnonzero((Q.hand == 6) & ~zero) if i not in gone]
        tree = np.array([Q.N[i, on] @ u for i in al])
        light = [i for i, t in zip(al, tree, strict=True) if t < 1e-9]
        row = sorted((round(float(m[i] + Q.p[i] @ D), 4), round(float(m[i]), 4), name[i], tuple(ch[i].tolist())) for i in light)
        print("     charged weights", len(al), "with tree mass", len(al) - len(light), "| without it, negative", sum(r[0] < 0 for r in row), "of", len(row), "| net of them: see names")
        c = C((r[0], r[1], r[2]) for r in row if r[0] < 0)
        for a, b in c.items():
            print("        mass with D", a[0], "bare", a[1], a[2], "weights", b)
        z = np.flatnonzero(Q.hand == 0)
        e = z[(ch[z] != 0).any(1)]
        t = np.array([u @ Q.contact(i, on) for i in e])
        print("     division scalars with our charges, tree k: least", round(float(t.min()), 4), "largest", round(float(t.max()), 4), flush=True)


if __name__ == "__main__":
    dict(rule=rule, order=order, fall=fall, twice=twice, roll=roll)[sys.argv[1]](*sys.argv[2:])
