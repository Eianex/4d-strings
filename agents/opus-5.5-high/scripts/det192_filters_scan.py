# ruff: noqa: E501
"""All characters of order 2 and 3 of the exact labels of the det 192 models that can protect the proton, and their products.

A character chi is trivial on the six half roots (it commutes with the diagonal colour and weak groups) and is counted modulo
hypercharge. It qualifies when the net number of each type is three with one phase (Q, u, d, e, L) and zero otherwise, the broken
generators having eaten their multiplets, and the Yukawa couplings are allowed. The search is complete: a tree over the components
of chi, cut type by type.
D = 0: linear programme over the charges that commute with the Standard Model (necessary: Cartan part only).
Run: PYTHONPATH=<repo>/src:. python FILE DIR OUT.jsonl [i ...]
"""

import json
import math
import pickle
import sys
import time
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
from det192_filters_fields import KIND, bar, basis, guard, memory, peel, smith
from scipy.optimize import linprog

SUPPORTS = 400                                                         # order 6: supports tried per class, largest first
ENOUGH = 20                                                            # flat characters kept per class (with and without top)
NAME = {v: k for k, v in KIND.items()}
Q, U, D, L, E, ONE = (NAME[k] for k in ("Q", "u", "d", "L", "e", "1"))
OPS = {"udd": lambda c: c["u"] + 2 * c["d"], "QLd": lambda c: c["Q"] + c["L"] + c["d"], "LLe": lambda c: 2 * c["L"] + c["e"],
       "LHu": lambda c: c["L"] + c["Hu"], "QQQL": lambda c: 3 * c["Q"] + c["L"], "uude": lambda c: 2 * c["u"] + c["d"] + c["e"],
       "mu": lambda c: c["Hu"] + c["Hd"], "LLHH": lambda c: 2 * c["L"] + 2 * c["Hu"]}


class Group:
    """Labels modulo the relations, Z^16 x finite; pieces, broken generators and W in these coordinates."""

    def __init__(self, rec):
        self.rec = rec
        ps = rec["pieces"]
        root = [list(map(int, r)) + [0] * 9 for r in rec["roots"]]
        w = [0] * 28 + [6] * 3
        half = [list(map(int, r)) + [0] * 9 for r in rec["halves"]]
        gen = [p[1] for p in ps] + root + [w] + half + rec["rel"]
        b, co = basis(gen)
        d, v = smith([co(r) for r in (*half, *rec["rel"])], len(b))
        keep = [j for j, x in enumerate(d) if x != 1]
        self.div = [d[j] for j in keep]
        v = np.array(v, dtype=object)[:, keep]

        def to(x):
            z = np.array(co(x), dtype=object) @ v
            return [int(a) % m if m else int(a) for a, m in zip(z, self.div, strict=True)]
        self.to = to
        self.type, self.n, self.states = [p[0] for p in ps], np.array([p[2] for p in ps]), [p[3] for p in ps]
        self.x = np.array([to(p[1]) for p in ps], dtype=object)
        self.w = np.array(to(w), dtype=object)
        # broken generators
        grp = {}
        for r, q in zip(root, rec["root q"].tolist(), strict=True):
            grp.setdefault(tuple(to(r)), Counter())[tuple(q)] += 1
        zero = tuple([0] * len(self.div))
        self.et, self.ex = [], []
        for k, c in ((k, Counter(c)) for k, c in grp.items()):
            if k == zero:
                c[0, 0, 0, 0] += 6
            for t, n in peel(c).items():
                n -= k == zero and t in ((1, 1, 0, 0), (0, 0, 2, 0))
                if n and t != ONE:
                    self.et += [t] * n
                    self.ex += [k] * n
        self.ex = np.array(self.ex, dtype=object).reshape(-1, len(self.div))
        self.free = [j for j, m in enumerate(self.div) if m == 0]
        # 6Y as a function of the label
        a = np.array([*self.x[:, self.free], *(np.array(k, dtype=object)[self.free] for k in grp)], float)
        y6 = np.array([*(t[3] for t in self.type), *(next(iter(c))[3] for c in grp.values())], float)
        s = np.linalg.lstsq(a, y6, rcond=None)
        self.y = np.round(s[0]).astype(int)
        assert np.abs(s[0] - self.y).max() < 1e-6 and np.abs(a @ self.y - y6).max() < 1e-6
        self.trace = sum(self.x[i][self.free] * int(m) * dim(self.type[i]) for i, m in enumerate(self.n))
        one = [i for i, t in enumerate(self.type) if t == ONE]
        self.one = np.array(one)

    def control(self):
        """Every allowed cubic coupling adds up to W."""
        at = {}
        for i, s in enumerate(self.states):
            for k in s:
                at.setdefault(k, i)
        bad = 0
        for m in self.rec["cubic"].tolist():
            z = [(sum(int(self.x[at[k]][j]) for k in m) - int(self.w[j])) % d if d else
                 sum(int(self.x[at[k]][j]) for k in m) - int(self.w[j]) for j, d in enumerate(self.div)]
            bad += any(z)
        return bad


def dim(t):
    a, b, j, _ = t
    return (a + 1) * (b + 1) * (a + b + 2) // 2 * (j + 1)


def echelon(rows, p):
    """Rows (over F_p) -> list of pivot rows spanning them, in order."""
    out = []
    for r in rows:
        r = [int(x) % p for x in r]
        for j, b in out:
            if r[j]:
                c = r[j]
                r = [(x - c * y) % p for x, y in zip(r, b, strict=True)]
        j = next((j for j, x in enumerate(r) if x), None)
        if j is not None:
            c = pow(r[j], -1, p)
            out.append((j, [x * c % p for x in r]))
    return out


class Chars:
    def __init__(self, g, p):
        self.g, self.p = g, p
        self.on = [j for j, d in enumerate(g.div) if d % p == 0]
        x = np.array([[int(v) % p for v in r] for r in g.x[:, self.on]], np.int64)
        e = np.array([[int(v) % p for v in r] for r in g.ex[:, self.on]], np.int64).reshape(-1, len(self.on))
        w = np.array([int(v) % p for v in g.w[self.on]], np.int64)
        # hypercharge as a character: 6Y mod p
        y = np.zeros(len(self.on), np.int64)
        for j, k in enumerate(self.on):
            if k in g.free:
                y[j] = g.y[g.free.index(k)] % p
        assert y.any()
        assert ((x @ y - [t[3] for t in g.type]) % p == 0).all()
        self.y = y
        types = sorted({t if t >= bar(t) else bar(t) for t in g.type if t != ONE})
        ids = {t: [i for i, s in enumerate(g.type) if s == t] for t in {*types, *map(bar, types)}}
        lep = {L, bar(L)}
        fam = {Q, U, D, E}
        types = [t if t in fam or t == L else bar(t) if bar(t) in fam or bar(t) == L else t for t in types]
        for t in (Q, U, D, E, L):
            assert t in types, t
        size = {t: len(echelon(x[ids[t] + ids[bar(t)]], p)) for t in types}
        types = [t for t in sorted(types, key=lambda t: (t in lep, size[t])) if t != L] + [L]
        # new coordinates: functions c = chi(pivot row) in the order in which the types need them
        rows, stage = [w], []
        for t in types:
            i = ids[t] + ids[bar(t)]
            rows += [*x[i], *e[[k for k, s in enumerate(g.et) if s in (t, bar(t))]]]
            stage.append(len(echelon(rows, p)))
        rows += [*x, *e, *np.eye(len(self.on), dtype=np.int64)]
        piv = echelon(rows, p)
        assert len(piv) == len(self.on)
        self.b = b = np.array([r for _, r in piv], np.int64)
        inv = inverse(b, p)                                             # x = (x inv) b
        self.inv = inv
        self.x, self.e, self.w = x @ inv % p, e @ inv % p, w @ inv % p
        self.yc = b @ y % p                                             # chi_y in the new coordinates
        self.fix = int(np.flatnonzero(self.yc)[0])
        self.types, self.stage, self.ids = types, stage, ids
        self.eat = {t: [k for k, s in enumerate(g.et) if s == t] for t in ids}
        self.rank = len(piv)

    def count(self, c, t, n):
        out = np.zeros((len(c), self.p), np.int32)
        for i in self.ids[t]:
            ph = c @ self.x[i, :n] % self.p
            out[np.arange(len(c)), ph] += self.g.n[i]
        for i in self.eat[t]:
            ph = c @ self.e[i, :n] % self.p
            out[np.arange(len(c)), ph] -= 1
        return out

    def test(self, c, k):
        """Net of the type of stage k for the partial characters c (rows)."""
        t, n, p = self.types[k], c.shape[1], self.p
        a, b = self.count(c, t, n), self.count(c, bar(t), n)
        w = c @ self.w[:n] % p
        j = (w[:, None] - np.arange(p)) % p
        net = a - np.take_along_axis(b, j, 1)
        if t == bar(t):
            return ~net.any(1), a, b, net
        if t in (Q, U, D, E):
            return (net == 3).any(1) & (np.abs(net).sum(1) == 3), a, b, net
        if t == L:
            return np.abs(net).sum(1) <= 5, a, b, net
        return ~net.any(1), a, b, net

    def scan(self, block=20000):
        p, out = self.p, []
        self.tried = p**(self.rank - 1)
        todo = [(0, np.zeros((1, 0), np.int64))]
        self.seen = 0
        while todo:
            k, c = todo.pop()
            if k == len(self.types):
                out.append(c)
                continue
            n = self.stage[k]
            if c.shape[1] < n:
                m = c.shape[1]
                more = np.zeros((1, 1), np.int64) if m == self.fix else np.arange(p)[:, None]
                c = np.hstack([np.repeat(c, len(more), 0), np.tile(more, (len(c), 1))])
                if len(c) > block:
                    todo += [(k, z) for z in np.array_split(c, len(c) // block + 1)]
                else:
                    todo.append((k, c))
                continue
            self.seen += len(c)
            ok = self.test(c, k)[0]
            if ok.any():
                todo.append((k + 1, c[ok]))
            guard()
        c = np.vstack(out) if out else np.zeros((0, self.stage[-1]), np.int64)
        while c.shape[1] < self.rank:                                   # components no charged type sees
            m = c.shape[1]
            more = np.zeros((1, 1), np.int64) if m == self.fix else np.arange(p)[:, None]
            c = np.hstack([np.repeat(c, len(more), 0), np.tile(more, (len(c), 1))])
            assert len(c) < 3e6
        return self.charges(c)

    def charges(self, c):
        """[(chi, {w, Q, u, d, L, e, Hu, Hd})] of the characters that also allow the Yukawa couplings."""
        p, fam = self.p, {}
        if not len(c):
            return []
        for k, t in enumerate(self.types):
            ok, a, b, net = self.test(c, k)
            assert ok.all()
            if t == L:
                lep = a, b, net
            elif t in (Q, U, D, E):
                fam[t] = net.argmax(1)
        w = c @ self.w % p
        hu, hd = (w - fam[Q] - fam[U]) % p, (w - fam[Q] - fam[D]) % p
        le, r = (w - fam[E] - hd) % p, np.arange(len(c))
        want = np.zeros((len(c), p), int)
        want[r, le] += 3
        np.add.at(want, (r, hd), 1)
        np.add.at(want, (r, (w - hu) % p), -1)
        ok = (want == lep[2]).all(1) & (lep[1][r, hu] > 0) & (lep[0][r, hd] > 0)
        ch = {"w": w, "Q": fam[Q], "u": fam[U], "d": fam[D], "L": le, "e": fam[E], "Hu": hu, "Hd": hd}
        return [(c[i], {k: int(v[i]) for k, v in ch.items()}) for i in np.flatnonzero(ok)]


def inverse(b, p):
    n = len(b)
    a = np.hstack([b % p, np.eye(n, dtype=np.int64)])
    for j in range(n):
        i = j + int(np.flatnonzero(a[j:, j])[0])
        a[[j, i]] = a[[i, j]]
        a[j] = a[j] * pow(int(a[j, j]), -1, p) % p
        for i in range(n):
            if i != j:
                a[i] = (a[i] - a[i, j] * a[j]) % p
    return a[:, n:]


def forbids(c, n):
    return [k for k, f in OPS.items() if (f(c) - c["w"]) % n]


def name(c, n):
    """Class of a family-independent character of prime order."""
    f = set(forbids(c, n))
    if n == 2:
        return "parity" if {"udd", "QLd", "LLe", "LHu"} <= f else "other"
    if c["w"] == 0:
        if not {"udd", "QQQL", "uude"} <= f:
            return "other"
        return "triality" if "LHu" not in f else "B+L-2Y"
    return "R:" + ",".join(sorted(f)) if {"udd", "QQQL", "uude"} <= f else "R other"


class Flat:
    def __init__(self, g):
        self.g = g
        self.q = g.x[g.one][:, g.free].astype(float)
        self.t = np.array(g.trace, float)

    def look(self, on):
        """(D = 0 possible for the commuting Cartan, U(1) left with the largest support, exact certificate)."""
        a = np.unique(self.q[on], axis=0) if len(on) else np.zeros((0, len(self.t)))
        a = a[np.abs(a).max(1) > 0] if len(a) else a
        n, r = len(a), len(self.t)
        if not n:
            return False, r, None
        if np.linalg.matrix_rank(a) < r - 1:
            left = r - np.linalg.matrix_rank(a)
        else:
            left = 1
        z = linprog(np.r_[-np.ones(n), np.zeros(n + 1)], A_eq=np.c_[a.T, a.T, self.t], b_eq=np.zeros(r),
                    bounds=[(0, 1)] * n + [(0, None)] * n + [(1, None)], method="highs")
        if z.status == 0:
            s = a[(z.x[:n] + z.x[n:2 * n]) > 1e-7]
            return True, int(r - np.linalg.matrix_rank(s)), None
        # Farkas: y.a >= 0 on every vev and y.T > 0
        s = np.abs(self.t).max()
        z = linprog(-self.t / s, A_ub=-a, b_ub=np.zeros(n), bounds=[(-1, 1)] * r, method="highs")
        y = [Fr(float(v)).limit_denominator(5040) for v in z.x]
        m = math.lcm(*(v.denominator for v in y))
        y = np.array([int(v * m) for v in y], dtype=object)
        ok = bool((a.astype(int).astype(object) @ y >= 0).all() and sum(y * np.array([int(v) for v in self.g.trace], dtype=object)) > 0)
        return False, int(left), ok


def study(rec):
    g = Group(rec)
    out = {"entry": rec["entry"], "name": rec["name"], "group": rec["group"], "divisors": [d for d in g.div if d], "bad cubic sums": g.control(),
           "W": [int(a) for a, d in zip(g.w, g.div, strict=True) if d]}
    fl, sets = Flat(g), {}
    out["D = 0, all singlets"] = fl.look(np.arange(len(g.one)))[:2]
    for p in (2, 3):
        ch = Chars(g, p)
        got = ch.scan()
        out[f"tried {p}"], out[f"tests {p}"] = ch.tried, ch.seen
        sets[p] = [(c, q, name(q, p), ch.x[g.one] @ c % p) for c, q in got]
        out[f"classes {p}"] = dict(Counter(z[2] for z in sets[p]))
        tab, keep, memo = Counter(), [], {}
        good = [(z, top(g, ch, z[0], z[1], p)) for z in sets[p] if z[2] not in ("other", "R other")]
        good.sort(key=lambda z: (z[0][2], not z[1], int(np.count_nonzero(z[0][3]))))
        full = Counter()
        out[f"good {p}"] = {f"{nm}; top {t}": n for (nm, t), n in Counter((z[2], t) for z, t in good).items()}
        for (c, q, nm, ph), t in good:
            nn = singlets(g, ch, c, q, p)
            if full[nm, t, nn] >= ENOUGH:
                tab["not looked at"] += 1
                continue
            on = np.flatnonzero(ph == 0)
            k = on.tobytes()
            if k not in memo:
                memo[k] = fl.look(on)
            d, left, cert = memo[k]
            tab[f"{nm}; N {nn}; D {'yes' if d else 'no (exact)' if cert else 'no'}; U(1) left {left}"] += 1
            full[nm, t, nn] += d and left == 1
            keep.append({"p": p, "top": t, "chi": (c @ ch.inv.T % p).tolist(), "on": ch.on, "class": nm, "charges": q, "N": nn, "D": d, "left": left, "even": len(on)})
        out[f"table {p}"] = dict(sorted(tab.items()))
        out[f"kept {p}"] = keep
    # order 6: matter parity x order 3 (baryon triality gives hexality, B + L - 2Y and R the rest)
    par = [s for s in sets[2] if s[2] == "parity"]
    tri = [s for s in sets[3] if s[2] not in ("other", "R other")]
    out["products"], out["order 6"], out["kept 6"] = len(par) * len(tri), {}, []
    if par and tri:
        pch, tch = Chars(g, 2), Chars(g, 3)
        ok = joint(g, pch, par, tch, tri)
        out["joint"] = dict(Counter(tri[j][2] for _, j in np.argwhere(ok)))
        q = np.array([s[3] for s in par]) != 0
        for nm in out["joint"]:
            todo, memo = {}, 0
            for i, j in np.argwhere(ok):
                if tri[j][2] == nm:
                    on = ~q[i] & (tri[j][3] == 0)
                    todo.setdefault(on.tobytes(), (int(on.sum()), int(i), int(j)))
            best = None
            for _, i, j in sorted(todo.values(), reverse=True)[:SUPPORTS]:
                memo += 1
                on = np.flatnonzero(~q[i] & (tri[j][3] == 0))
                d, left, _ = fl.look(on)
                if d and (best is None or left < best[0]):
                    best = left, i, j, len(on)
                if d and left == 1:
                    break
            out["order 6"][nm] = {"supports": len(todo), "looked": memo, "best U(1) left": best and best[0]}
            if best:
                a, b = par[best[1]], tri[best[2]]
                out["kept 6"].append({"class": "parity x " + nm, "chi 2": (a[0] @ pch.inv.T % 2).tolist(), "chi 3": (b[0] @ tch.inv.T % 3).tolist(),
                                      "on 2": pch.on, "on 3": tch.on, "charges 2": a[1], "charges 3": b[1], "N": singlets(g, tch, b[0], b[1], 3),
                                      "D": True, "left": best[0], "even": best[3]})
    return out


def joint(g, a, par, b, tri):
    """par x tri: is the net content right for both phases at once? The sum over parities is already right, so only the
    difference even - odd is needed."""
    pc, qa = np.array([s[0] for s in par]), [s[1] for s in par]
    sx = 1 - 2 * (pc @ a.x.T % 2)
    se = 1 - 2 * (pc @ a.e.T % 2) if len(a.e) else np.zeros((len(pc), 0), int)
    sg = {k: 1 - 2 * np.array([q[k] for q in qa]) for k in ("Q", "u", "d", "L", "e", "Hu", "Hd")}
    ok = np.ones((len(par), len(tri)), bool)
    for j, (c, qb, _, _) in enumerate(tri):
        w, ph, eh = qb["w"], b.x @ c % 3, b.e @ c % 3 if len(b.e) else np.zeros(0, int)

        def diff(t, k, w=w, ph=ph, eh=eh):
            i, m = [z for z in a.ids[t] if ph[z] == k], [z for z in a.eat[t] if eh[z] == k]
            return sx[:, i] @ g.n[i].astype(int) - se[:, m].sum(1)
        for t in a.types:
            for k in range(3):
                want = np.zeros(len(par), int)
                if t in (Q, U, D, E, L):
                    want += 3 * sg[KIND[t]] * (qb[KIND[t]] == k)
                    if t == L:
                        want += sg["Hd"] * (qb["Hd"] == k) - sg["Hu"] * ((w - qb["Hu"]) % 3 == k)
                ok[:, j] &= diff(t, k) - diff(bar(t), (w - k) % 3) == want
    return ok


def top(g, ch, c, q, p):
    """Number of cubic Q u H_u monomials with the three phases of the light fields."""
    if not hasattr(g, "tops"):
        at = {k: i for i, s in enumerate(g.states) for k in s}
        w = [tuple(z) for z in g.rec["q"].tolist()]
        g.tops = set()
        for m in g.rec["cubic"].tolist():
            z = {w[k]: at[k] for k in m}
            if set(z) == {(1, 0, 1, 1), (-1, 0, 0, -4), (0, 0, -1, 3)}:
                g.tops.add((z[1, 0, 1, 1], z[-1, 0, 0, -4], z[0, 0, -1, 3]))
    ph = ch.x @ c % p
    return any(int(ph[a]) == q["Q"] and int(ph[b]) == q["u"] and int(ph[h]) == q["Hu"] for a, b, h in g.tops)


def singlets(g, ch, c, q, p):
    """Net singlets with the phase of N in L H_u N, minus those of the conjugate phase (order 3, w = 0)."""
    n = (q["w"] - q["L"] - q["Hu"]) % p
    ph = ch.x[g.one] @ c % p
    m = (q["w"] - n) % p
    return int(g.n[g.one][ph == n].sum() - g.n[g.one][ph == m].sum()) if n != m else 0


if __name__ == "__main__":
    d, out = Path(sys.argv[1]), Path(sys.argv[2])
    done = {json.loads(z)["entry"] for z in out.open()} if out.exists() else set()
    todo = [int(x) for x in sys.argv[3:]] or range(284)
    for i in todo:
        if i in done:
            continue
        t0 = time.time()
        r = study(pickle.load((d / f"{i}.pkl").open("rb")))
        r["s"] = round(time.time() - t0, 1)
        with out.open("a", newline="\n") as h:
            h.write(json.dumps(r) + "\n")
        print(i, r["name"], r["divisors"], "W", r["W"], "bad", r["bad cubic sums"], "D", r["D = 0, all singlets"], "|2", r["classes 2"], r["table 2"], "|3", r["classes 3"], r["table 3"],
              "|6", r["products"], r["order 6"], r["s"], "s", round(memory()), "MB", flush=True)
