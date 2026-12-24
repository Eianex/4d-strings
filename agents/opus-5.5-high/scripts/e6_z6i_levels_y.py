"""Hypercharge, spectrum and breaking of the hits of e6_z6i_levels.py.

F = Y + (2 a + b) / 3 + w / 2 with a, b, w the coroots of colour and weak (norms 2 k3, 2 k3, 2 k2)
acts on every state as Y plus the centres: electric charges of colour singlets are integer at every
mass level if and only if F.q is integer on every charge, that is F in I' and F.h integer. Then
F.a = k3, F.b = 0, F.w = k2 and F^2 = k_Y / 2 + 2 k3 / 3 + k2 / 2, k_Y = 2 Y^2. I' is even; F^2 = 2
gives k_Y < 1, impossible for a massless e^c (Y^2 <= k_Y). So the least value is F^2 = 4.

table LOG    distinct (lattice, group, levels, content) of the hits: every F with F^2 = 4, content
search LOG   for the diagonal suppliers: is there a charged scalar that ties the two halves (needed
             for the levels), and then every direction Y of the Cartan, fractional charges allowed,
             with exactly three net families and k_Y <= 26/3. Complete search: the net charge of
             each entry is a family value or is cancelled by another entry, branch by branch.
moments LOG  the same question by another method: least squares on power sums of the net charges
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts;DIR_OF_Z6I_CLASS python FILE CLASS_JSON MODE LOG..
"""

import json
import sys
import time
from collections import Counter

import e6_z6i_levels as lv
import e6_z6i_scan as sc
import numpy as np

EPS = 1e-5
FAM = {(0, 1, 1, 1): 3, (1, 0, 0, -4): 3, (1, 0, 0, 2): 3, (0, 0, 1, -3): 3, (0, 0, 0, 6): 3}


class Hit:
    last = {}

    def __init__(self, row, types):
        self.row, self.t = row, types[row["type"]]
        if row["type"] not in Hit.last:
            Hit.last = {row["type"]: lv.lattice(self.t)}
        sp, self.lat, case = Hit.last[row["type"]]
        self.h = np.array(row["216 h"]) / 216
        k = row["levels"]
        self.k3, self.k2 = k[:2]
        fr = np.array([row[z] for z in "abw"])
        self.co = fr if len(k) == 3 else np.array([2 * z / (z @ z) for z in fr])
        self.roots = sc.unbroken(self.lat, self.h)
        self.m = sc.zi.Model(case, self.h, self.lat.delta, self.lat.m)
        self.m.dd = self.lat.d1
        self.lh = sc.left_handed(self.m)
        self.sec = np.array([s for s, c in self.lh.items() for _ in c])
        self.q = np.array([x for c in self.lh.values() for x in c])
        self.n = np.array([k for c in self.lh.values() for k in c.values()])

    def fs(self):
        amb, eu = self.lat.f_vectors()
        t = amb @ sc.G24 @ self.h
        ok = np.abs(t - np.round(t)) < EPS
        ok &= np.abs(eu @ self.co.T - [self.k3, 0, self.k2]).max(1) < EPS
        return eu[ok]

    def y(self, f):
        a, b, w = self.co
        return f - (2 * a + b) / 3 - w / 2

    def content(self, y, q=None, n=None):
        """Left-handed multiplets {(l1, l2, lw, 6 Y): number}."""
        q, n = (self.q, self.n) if q is None else (q, n)
        lab = np.round(q @ self.co.T).astype(int)
        s = np.round(6 * q @ y, 3) + 0.
        w = Counter()
        for t, z, k in zip(lab.tolist(), s.tolist(), n.tolist(), strict=True):
            w[(*t, int(z) if z == int(z) else z)] += k
        out = Counter()
        for t in sorted(w, key=lambda t: (-t[0] - t[1], -t[2])):
            k = w[t]
            if min(t[:3]) < 0 or not k:
                continue
            assert t[:2] in lv.LOW, t
            if k > 0:
                out[t] = k
            else:
                assert t[:3] == (0, 0, 0) or k > 0 or t == (0, 0, 0, 0) or t[3] == 0, (t, k)
            for z in range(t[2], -1, -2):
                w[(*t[:2], z, t[3])] -= k
                for x, m in lv.LOW[t[:2]].items():
                    w[(*x, z, t[3])] -= k * m
        return out

    def broken(self, y):
        """(SM singlets that are charged, roots with Standard Model charge orthogonal to all of
        them, are the two halves of a diagonal weak or colour group tied by them, rank left)."""
        sm = np.vstack([self.co, y])
        s = np.unique(self.q[np.abs(self.q @ sm.T).max(1) < 1e-4], axis=0)
        r = self.roots
        ch = np.abs(r @ sm.T).max(1) > 1e-4
        if not len(s):
            return 0, int(ch.sum()), 14
        keep = np.abs(r @ s.T).max(1) < 1e-4
        return len(s), int((ch & keep).sum()), int(14 - np.linalg.matrix_rank(s, tol=1e-4))


def bar(t):
    return (t[1], t[0], t[2], -t[3])


def net(c):
    out = {t: k - c.get(bar(t), 0) for t, k in c.items() if t != bar(t)}
    out = {t: k for t, k in out.items() if k > 0 or bar(t) not in c and k}
    # SU(2) doublets: (0,0,1,y) and (0,0,1,-y) are conjugates, already handled by bar
    return out


def families(d):
    """True for exactly three families (or three antifamilies) and nothing else chiral."""
    d = {t: k for t, k in d.items() if k}
    return d == FAM or {bar(t): k for t, k in d.items()} == FAM


def table(files, types):
    seen, t0 = {}, time.time()
    for f in files:
        for line in open(f):
            row = json.loads(line)
            x = Hit(row, types)
            for g in x.fs():
                y = x.y(g)
                c = x.content(y)
                good = families(net(c))
                if not good:
                    continue
                pairs = tuple(sorted((t, min(k, c.get(bar(t), 0)) if t != bar(t) else k)
                                     for t, k in c.items() if t >= bar(t) and t[:3] != (0, 0, 0)
                                     or t[:3] == (0, 0, 0) and t[3] > 0))
                key = (row["type"], row["group"], tuple(row["levels"]), pairs)
                if key in seen:
                    continue
                seen[key] = 1
                print(json.dumps({"type": row["type"], "class": row["class"], "levels":
                    row["levels"], "group": row["group"], "kY": round(2 * y @ y, 4), "pairs": {
                    str(t): k for t, k in pairs if k}, "breaking": x.broken(y),
                    "216 h": row["216 h"], "F": np.round(g, 6).tolist()}), flush=True)
    print(len(seen), "distinct,", round(time.time() - t0), "s")


KIND = {"Q": (0, 1, 1), "T": (1, 0, 0), "L": (0, 0, 1), "e": (0, 0, 0)}
AIM = {"Q": {1 / 6: 3}, "T": {-2 / 3: 3, 1 / 3: 3}, "L": {-1 / 2: 3}, "e": {1.: 3}}
KMAX = 26 / 3 + 1e-6


def ties(x):
    """Charges of the scalars, neutral under the diagonal group, that break the two halves to it."""
    i = 2 if x.k2 == 2 else 0
    c, rest = x.co[i], [x.co[j] for j in range(3) if j != i and not (i == 0 and j == 1)]
    u = x.roots[((x.roots**2).sum(1) > 2 - EPS) & (np.abs(x.roots @ c - 2) < EPS)]
    for r in rest:
        u = lv.orth(u, r)
    if i == 2:
        u = lv.orth(u, x.co[0], x.co[1])
    s = x.q[np.abs(x.q @ x.co.T).max(1) < 1e-4]
    if not len(s) or not len(u):
        return s[:0]
    return np.unique(np.round(s[(np.abs(s @ (2 * u - c).T) > 1e-4).any(1)], 5), axis=0)


def entries(x):
    """{kind: [(hidden charge, net number)]}, families oriented as Q in (0, 1; 1)."""
    lab = np.round(x.q @ x.co.T).astype(int)
    z = x.q - (x.q @ x.co.T) @ np.linalg.inv(x.co @ x.co.T) @ x.co
    # exact keys: 36 z.b is an integer for b in I', so equal charges are never split by rounding
    bas = 36 * sc.euclid(sc.proj(x.lat.b)).T
    z = z @ bas
    assert np.abs(z - np.round(z)).max() < 2e-2
    z, back = np.round(z).astype(int), np.linalg.pinv(bas)
    acc = Counter()
    # highest weights: subtract the weights of higher representations by the character of colour
    for t, v, k in zip(map(tuple, lab.tolist()), z, x.n.tolist(), strict=True):
        acc[t, tuple(v)] += k
        acc[tuple(-a for a in t), tuple(-v)] -= k
    out = {}
    new = Counter()
    for (t, v), k in acc.items():
        if t[2] < 0 or not k:
            continue
        new[t, v] += k
    # SU(2) triplets contain the weight 0: remove
    top = {}
    for (t, v), k in sorted(new.items(), key=lambda a: (-a[0][0][2],)):
        k = k - sum(top.get(((*t[:2], u), v), 0) for u in range(t[2] + 2, 5, 2))
        top[t, v] = k
    # colour: octets and sextets above triplets and singlets
    fin = {}
    for (t, v), k in top.items():
        a, b, w = t
        if min(a, b) < 0:
            continue
        if (a, b) == (0, 0):
            k = k - 2 * top.get(((1, 1, w), v), 0)
        if (a, b) == (1, 0):
            k = k - top.get(((0, 2, w), v), 0)
        if (a, b) == (0, 1):
            k = k - top.get(((2, 0, w), v), 0)
        if k:
            fin[t, v] = k
    side = sum(k for (t, _), k in fin.items() if t == (0, 1, 1))
    side += -sum(k for (t, _), k in fin.items() if t == (1, 0, 1))
    side = 1 if side > 0 else -1
    other = {t: k for (t, _), k in fin.items() if t not in KIND.values()
             and t not in ((1, 0, 1), (0, 1, 0))}
    # everything else must be net zero: real ones in pairs (z, -z), complex ones by equal charges
    for t in sorted(other):
        if t != (t[1], t[0], t[2]) and t[0] < t[1]:
            continue
        KIND.setdefault(f"x{t}", t)
        AIM.setdefault(f"x{t}", {})
    for name, t in KIND.items():
        e = [(np.array(v), side * k) for (u, v), k in fin.items() if u == t]
        if t[0] == t[1]:                                       # (z, n) is the same as (-z, -n)
            e = [(np.array(v), k) for v, k in {tuple(v) if k > 0 else tuple(-v): abs(k)
                                               for v, k in e}.items() if any(v)]
        out[name] = sorted(((v @ back, k) for v, k in e), key=lambda t: -abs(t[1]))
    return out, other


class Search:
    def __init__(self, x, limit=20000, also=()):
        self.e, self.other = entries(x)
        self.t = x.n @ x.q
        self.co, self.limit, self.nodes = x.co, limit, 0
        self.found, self.seen, self.full = [], set(), True
        b = np.zeros((0, 18))
        v = np.zeros(0)
        for z in (*x.co, self.t, *also):
            b, v = self.add((b, v), z, 0.) or (b, v)
        s = (b, v)
        for k, aim in (("Q", 1 / 2), ("T", -1.)):              # traces: linear conditions
            m = sum(n * z for z, n in self.e[k])
            s = s and self.add(s, m, aim)
        if s:
            self.go(s)

    @staticmethod
    def add(s, z, c):
        b, v = s
        u = z - (b @ z) @ b
        rest = c - v @ (b @ z)
        k = np.linalg.norm(u)
        if k < 1e-3:
            return s if abs(rest) < 2e-3 else None
        return np.vstack([b, u / k]), np.append(v, rest / k)

    def go(self, s):
        self.nodes += 1
        if self.nodes > self.limit:
            self.full = False
            return
        b, v = s
        if 2 * v @ v > KMAX:
            return
        y = v @ b
        key = (len(v), np.round(y, 3).tobytes(), np.round(b.T @ b, 2).astype(np.float32).tobytes())
        key = hash(key)
        if key in self.seen:
            return
        self.seen.add(key)
        for k, e in self.e.items():
            real, aim = KIND[k][0] == KIND[k][1], AIM[k]
            fixed, free = Counter(), {}
            for z, n in e:                                 # equal charges on this whole subspace
                u, c = z - (b @ z) @ b, float(y @ z)
                if np.abs(u).max() < 1e-3:
                    sg = -1 if real and c * min(aim or [1]) < 0 else 1
                    if not real or abs(c) > 1e-3:
                        fixed[round(sg * c, 2) + 0.] += sg * n
                    continue
                sg = -1 if real and u[np.flatnonzero(np.abs(u) > 1e-3)[0]] < 0 else 1
                key = (np.round(u * sg * 500 + .123).astype(int).tobytes(), round(c * sg, 2) + 0.)
                old = free.get(key, (sg * z, 0))
                free[key] = old[0], old[1] + sg * n
            free = [(z, n) if n > 0 or not real else (-z, -n) for z, n in free.values() if n]
            left = Counter({q: n - {round(t, 2): m for t, m in aim.items()}.get(q, 0)
                            for q, n in fixed.items()})
            for t, m in aim.items():
                if round(t, 2) not in fixed:
                    left[round(t, 2)] = -m
            if not free:
                if any(left.values()):
                    return
                continue
            z, n = max(free, key=lambda t: abs(t[1]))
            opt = [(z, t) for t in aim] if n > 0 else []
            exact = {round(t, 2): t for t in aim}
            for q, m in fixed.items():
                if real:
                    opt += [(z, r * exact.get(q, q)) for r in (1, -1)]
                elif m * n < 0:
                    opt.append((z, exact.get(q, q)))
            if real:
                opt += [(z, 0.)] + [(z + w, 0.) for w, _ in free if w is not z]
            else:
                opt += [(z - w, 0.) for w, m in free if m * n < 0]
            for w, t in opt:
                new = self.add(s, w, t)
                if new:
                    self.go(new)
            return
        self.found.append(s)


def spectra(files, types):
    """(row, Hit, tying charges modulo sign) of the different spectra with a tying scalar."""
    rows = [json.loads(z) for f in files for z in open(f)]
    rows = sorted((r for r in rows if len(r["levels"]) > 2), key=lambda r: r["type"])
    stat, done = Counter(hits=len(rows)), set()
    for row in rows:
        x = Hit(row, types)
        tie = ties(x)
        if not len(tie):
            stat["no scalar that ties the halves"] += 1
            continue
        g = np.vstack([x.co, x.n @ x.q])
        sig = np.column_stack([x.n, np.round(np.abs(x.q @ x.q.T @ x.n), 1), np.round(
            np.abs(x.q @ g.T), 2)])
        sig = hash((row["type"], row["group"], np.array(sorted(sig.tolist())).tobytes()))
        if sig in done:
            stat["repeated spectrum"] += 1
            continue
        done.add(sig)
        stat["different spectra"] += 1
        yield row, x, sorted({min(tuple(z), tuple(-z + 0.)) for z in tie})
    print(dict(stat), flush=True)


def moments(x, also, rng, starts=40):
    """Second method: least squares on the power sums of the net charges, that three families fix.
    Smallest residual over random starts (0 is necessary, not sufficient)."""
    from scipy.optimize import least_squares

    e, _ = entries(x)
    a = np.vstack([x.co, x.n @ x.q / 60, *also])
    span = np.linalg.svd(sc.euclid(sc.proj(x.lat.b)))[2][:14]
    _, w, v = np.linalg.svd(span - span @ np.linalg.pinv(a, rcond=1e-4) @ a, full_matrices=False)
    free = v[w > 1e-3]
    todo = []
    for k, z in e.items():
        real = KIND[k][0] == KIND[k][1]
        if not z:
            continue
        n = np.array([m for _, m in z], float)
        m = np.array([a for a, _ in z]) @ free.T
        ks = (1, 3, 5) if real else (1, 2, 3, 4, 5)
        todo.append((n, m, ks, [sum(c * t**j for t, c in AIM[k].items()) for j in ks]))

    def f(y):
        return np.concatenate([[n @ (m @ y)**j - a for j, a in zip(ks, aim, strict=True)]
                               for n, m, ks, aim in todo])

    def jac(y):
        return np.vstack([j * (n * (m @ y)**(j - 1)) @ m for n, m, ks, _ in todo for j in ks])
    best = min((least_squares(f, rng.normal(size=len(free)) * .4, jac, max_nfev=300).cost
                for _ in range(starts)), default=9.)
    return np.sqrt(2 * best)


def second(files, types):
    rng, out = np.random.default_rng(6450), []
    for row, x, half in spectra(files, types):
        r = min(moments(x, (np.array(z),), rng) for z in half)
        out.append(r)
        print(json.dumps({"type": row["type"], "class": row["class"], "group": row["group"],
                          "levels": row["levels"][:2], "tying charges": len(half),
                          "least residual": round(float(r), 5)}), flush=True)
    print("spectra", len(out), "smallest residual", min(out))


def search(files, types):
    stat, t0 = Counter(), time.time()
    for row, x, half in spectra(files, types):
        stat["spectra searched"] += 1
        best, full, nodes = None, True, 0
        for z in half:                                     # Y neutral on a tying scalar
            r = Search(x, also=(np.array(z),))
            full, nodes = full and r.full, nodes + r.nodes
            for new in sorted(r.found, key=lambda t: t[1] @ t[1]):
                if best is not None and new[1] @ new[1] > best[1] @ best[1] - 1e-4:
                    break
                if families(net(x.content(new[1] @ new[0]))):
                    best = new
                    break
        stat["search not complete"] += not full
        stat["not complete and nothing found"] += not full and best is None
        if best is None:
            continue
        y = best[1] @ best[0]
        stat["with a Y"] += 1
        c = x.content(y)
        print(json.dumps({"type": row["type"], "class": row["class"], "levels": row["levels"],
            "group": row["group"], "kY": round(2 * y @ y, 5), "nodes": nodes, "complete": full,
            "ties": len(half),
            "breaking": x.broken(y), "content": {str(t): (k, c.get(bar(t), 0)) for t, k in sorted(
                c.items(), reverse=True) if t >= bar(t) and t != (0, 0, 0, 0)},
            "three": families(net(c)), "216 h": row["216 h"], "216 delta": row["216 delta"],
            "p": row["p"], "case": row["case"], "co": x.co.tolist(), "Y": y.tolist()}),
            flush=True)
    print(dict(stat), round(time.time() - t0), "s")


if __name__ == "__main__":
    T = json.load(open(sys.argv[1]))["invariant lattices"]
    if sys.argv[2] == "table":
        table(sys.argv[3:], T)
    elif sys.argv[2] == "moments":
        second(sys.argv[3:], T)
    else:
        search(sys.argv[3:], T)
