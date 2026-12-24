# ruff: noqa: E501
"""All discrete symmetries of content 28 that a flat vacuum can leave, and what they do to the proton.

Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [2,3,4 | N alone]
Own code (task a2cubed-28-challenge). The rules G, S, H, P of a2cubed_28_challenge_rules.py are sums in one group:
labels (charge, sector, R, right momentum) modulo the relations of a picture change. G0 = labels without Standard
Model charge. A symmetry is a character of G0, W charged or not (then it is an R symmetry). Only values on gauge
invariant operators are used, so nothing depends on how it is combined with hypercharge or the centres.
"""

import itertools
from math import gcd

import a2cubed_28_challenge_rules as ru
import numpy as np
from scipy.optimize import linear_sum_assignment, linprog


def smith(a):
    """d, U, V integer with U a V diagonal; plain elimination with Python integers."""
    a = [[int(x) for x in r] for r in a]
    n, m = len(a), len(a[0])
    u = [[int(i == j) for j in range(n)] for i in range(n)]
    v = [[int(i == j) for j in range(m)] for i in range(m)]

    def addr(i, j, q):
        a[i] = [x + q * y for x, y in zip(a[i], a[j], strict=True)]
        u[i] = [x + q * y for x, y in zip(u[i], u[j], strict=True)]

    def addc(i, j, q):
        for r in (*a, *v):
            r[i] += q * r[j]
    t = 0
    while t < min(n, m):
        piv = [(abs(a[i][j]), i, j) for i in range(t, n) for j in range(t, m) if a[i][j]]
        if not piv:
            break
        _, i, j = min(piv)
        a[t], a[i], u[t], u[i] = a[i], a[t], u[i], u[t]
        for r in (*a, *v):
            r[t], r[j] = r[j], r[t]
        clean = True
        for i in range(t + 1, n):
            if a[i][t]:
                addr(i, t, -(a[i][t] // a[t][t]))
                clean &= not a[i][t]
        for j in range(t + 1, m):
            if a[t][j]:
                addc(j, t, -(a[t][j] // a[t][t]))
                clean &= not a[t][j]
        if clean:
            t += 1
    return [a[i][i] if i < n else 0 for i in range(m)], u, v


def inverse(v):
    """Inverse of a unimodular integer matrix."""
    n = len(v)
    a = [[int(x) for x in r] + [int(i == j) for j in range(n)] for i, r in enumerate(v)]
    for t in range(n):
        while True:
            piv = [(abs(a[i][t]), i) for i in range(t, n) if a[i][t]]
            i = min(piv)[1]
            a[t], a[i] = a[i], a[t]
            for i in range(t + 1, n):
                q = a[i][t] // a[t][t]
                a[i] = [x - q * y for x, y in zip(a[i], a[t], strict=True)]
            if not any(a[i][t] for i in range(t + 1, n)):
                break
    for t in reversed(range(n)):
        assert abs(a[t][t]) == 1
        a[t] = [x * a[t][t] for x in a[t]]
        for i in range(t):
            q = a[i][t]
            a[i] = [x - q * y for x, y in zip(a[i], a[t], strict=True)]
    return np.array([r[n:] for r in a], dtype=object)


class Group:
    def __init__(self, sp):
        self.sp = sp
        lab = np.hstack([sp.q, sp.n, sp.r, sp.pr]).astype(object)
        rel = []
        for g, k in ((22, 6), (23, 3)):
            z = [0] * 33
            z[g] = k
            rel.append(z)
        for i, root in ((0, ((-6, -6), (12, 12))), (1, ((-6, -6), (12, 12))), (2, ((12, 0), (0, 12), (-12, -12)))):
            for a in root:
                z = [0] * 33
                z[24 + i] = 6
                z[27 + 2 * i: 29 + 2 * i] = [-x for x in a]
                rel.append(z)
        w = [0] * 24 + [6, 6, 6] + [0] * 6
        rows = np.array([*lab.tolist(), w, *rel], dtype=object)
        # coordinates on the lattice of all labels: rows = c . B
        d, _, v = smith(self.short(rows))
        k = sum(x != 0 for x in d)
        c = (rows @ np.array(v, dtype=object))[:, :k]
        c = c // np.array([abs(x) for x in d[:k]], dtype=object)
        nf = len(lab)
        sm = np.hstack([sp.w[:, :3], np.array([[sp.y6(i)] for i in range(nf)])]).astype(object)
        # the four Standard Model charges as integer functionals: kernel by Smith on the field coordinates
        sol = np.linalg.lstsq(c[:nf].astype(float), sm.astype(float), rcond=None)[0]
        den = 36
        f = np.round(sol * den).astype(int).astype(object)
        assert not (c[:nf] @ f - den * sm).any() and not (c[nf:] @ f).any()
        d, _, v = smith(f.T.tolist())
        assert sum(x != 0 for x in d) == 4
        self.inv = inverse(v)                                       # y = inv . c (columns); first four must vanish
        y = c @ self.inv.T
        g0 = y[nf + 1:, 4:]
        assert not y[nf + 1:, :4].any()
        d, _, v = smith(g0.tolist())
        self.keep = [i for i, x in enumerate(d) if abs(x) != 1]
        self.div = [abs(int(d[i])) for i in self.keep]
        self.y, self.v = y, np.array(v, dtype=object)
        self.w = self.value(y[nf])
        self.nf = nf

    @staticmethod
    def short(rows):
        """Echelon rows spanning the same lattice (keeps the Smith step small)."""
        rows, out, t = [r.tolist() for r in rows], [], 0
        for t in range(len(rows[0])):
            while True:
                nz = [r for r in rows if r[t]]
                if len(nz) <= 1:
                    break
                p = min(nz, key=lambda r: abs(r[t]))
                rows = [r if r is p or not r[t] else [x - (r[t] // p[t]) * y for x, y in zip(r, p, strict=True)]
                        for r in rows]
            if nz:
                out.append(nz[0])
                rows = [r for r in rows if r is not nz[0]]
        return out

    def value(self, y):
        assert not any(y[:4]), "operator with Standard Model charge"
        z = (y[4:] @ self.v)[self.keep]
        return np.array([int(x) % k if k else int(x) for x, k in zip(z, self.div, strict=True)], dtype=np.int64)

    def op(self, idx):
        return self.value(self.y[list(idx)].sum(0))


class Tests:
    """Everything needed for one character: values of all operators, as tables over multiplets."""

    def __init__(self, sp, gr):
        self.sp, self.gr = sp, gr
        self.s = ru.neutral(sp)
        self.sv = np.array([gr.op([i]) for i in self.s])
        self.tab = {}
        for op in ru.OPS:
            legs = ru.rows(sp, op)
            self.tab[op] = (np.array([gr.op([i for _, i in t]) for t in itertools.product(*legs)]).reshape(
                *map(len, legs), -1), [[m for m, _ in x] for x in legs])
        q = sp.q[self.s].astype(float) / 432
        a = np.vstack([q, sp.q.sum(0) / 432]).T
        u, sv, _ = np.linalg.svd(a, full_matrices=False)
        a = u[:, sv > 1e-8 * sv[0]].T @ a
        self.a, self.b = a[:, :-1], -a[:, -1]
        self.rank = a.shape[0]

    def flat(self, on, single=False):
        """D = 0 with the Fayet-Iliopoulos term inside `on`: (largest set on together, rank) or None. single:
        one component of each hidden doublet at most (then the off-diagonal D terms vanish); tried greedily."""
        on = list(on)
        if single:
            by = {}
            for i in on:
                by.setdefault(self.sp.mult[self.s[i]], []).append(i)
            pairs = [v for v in by.values() if len(v) == 2]
            for bits in itertools.product((0, 1), repeat=len(pairs)):
                drop = {v[b] for v, b in zip(pairs, bits, strict=True)}
                r = self.flat([i for i in on if i not in drop])
                if r and r[1] == 11:
                    return r
            return None
        n = len(on)
        a = self.a[:, on]
        r = linprog(np.r_[-np.ones(n), np.zeros(n + 1)], A_eq=np.c_[a, a, -self.b], b_eq=np.zeros(len(a)),
                    bounds=[(0, 1)] * n + [(0, None)] * n + [(1, None)], method="highs")
        if r.status:
            return None
        part = [i for i, x in zip(on, r.x[:n], strict=True) if x > 1e-6]
        return part, int(np.linalg.matrix_rank(self.a[:, part], 1e-8)) if part else 0

    def mass(self, op, chi, n, w):
        t, legs = self.tab[op]
        ok = (t @ chi - w) % n == 0
        i, j = linear_sum_assignment(-ok.astype(int))
        return ok, [(a, b) for a, b in zip(i, j, strict=True) if ok[a, b]]


class Phases:
    """Phase of every multiplet under a character, chosen equal inside Standard Model multiplets (the freedom is
    hypercharge and the centres). co: integer coordinates of multiplets, last row the class of W."""

    def __init__(self, sp, gr):
        self.sp, self.gr = sp, gr
        up = []                                                     # label of the three Standard Model roots
        for r in range(3):
            for i in range(gr.nf):
                hit = np.flatnonzero((sp.q == sp.q[i] + sp.roots[r]).all(1) & (sp.mult == sp.mult[i]))
                if len(hit):
                    up.append(gr.y[hit[0]] - gr.y[i])
                    break
        up = np.array(up, dtype=object)
        d, u, v = smith(up[:, :4].tolist())
        assert [abs(x) for x in d] == [1, 1, 1, 0]
        z = np.array(u, dtype=object) @ up[:, 4:]
        z = np.array([z[i] * d[i] for i in range(3)] + [z[0] * 0], dtype=object)
        m = np.array(v, dtype=object) @ z
        assert not (up[:, :4] @ m - up[:, 4:]).any()
        y = (gr.y[:, 4:] - gr.y[:, :4] @ m) @ gr.v
        y = y[:, gr.keep]
        y = np.array([[int(x) % k if k else int(x) for x, k in zip(r, gr.div, strict=True)] for r in y], np.int64)
        for f in sp.fields:
            by = {}
            for k, i in f["comp"].items():
                by.setdefault(k[3], set()).add(tuple(y[i]))
            assert all(len(v) == 1 for v in by.values())            # hidden components may differ
        self.y, self.w = y[:gr.nf], y[gr.nf]
        self.self_mass = [gr.op([i for _, i in (t[0] for t in ru.rows(sp, o))]) for o in ("six", "W3")]
        self.legs = {}
        for a in ("Q", "u", "d", "D", "L", "H", "e", "E"):
            self.legs[a] = [i for m in sp.role[a] for k, i in sp.fields[m]["comp"].items() if k[:3] == ru_top(a)]

    def characters(self, n):
        """All characters with values in Z_n, in blocks."""
        size = [gcd(n, k) if k else n for k in self.gr.div]
        unit = np.array([n // x for x in size])
        total = int(np.prod(size))
        for lo in range(0, total, 1 << 15):
            yield np.array(np.unravel_index(np.arange(lo, min(total, lo + (1 << 15))), size)).T * unit


def ru_top(a):
    return {"Q": (0, 1, 1), "u": (1, 0, 0), "d": (1, 0, 0), "D": (0, 1, 0), "L": (0, 0, 1), "H": (0, 0, 1),
            "e": (0, 0, 0), "E": (0, 0, 0)}[a]


def match(a, b, s, w, n):
    """Generic rank of the matrix with entries allowed where a + b + s = w."""
    ok = np.array([[all((p + q + r - t) % k == 0 for p, q, r, t, k in zip(x, y, s, w, n, strict=True)) for y in b]
                   for x in a])
    i, j = linear_sum_assignment(-ok.astype(int))
    return int(ok[i, j].sum())


def left(a, b, w, n):
    """(unpaired classes of a, of b) after the masses a b."""
    a, b = list(a), list(b)
    for x in list(a):
        y = tuple((t - p) % k for p, t, k in zip(x, w, n, strict=True))
        if y in b:
            a.remove(x)
            b.remove(y)
    return a, b


def matter(ph, chis, mods):
    """What a set of simultaneous characters allows among the light fields; None if an exotic pair is massless."""
    c = np.array(chis)
    x = [tuple(int(v) for v in r) for r in (ph.y @ c.T) % np.array(mods)]
    w = tuple(int(v) for v in (ph.w @ c.T) % np.array(mods))
    g = {a: [x[i] for i in t] for a, t in ph.legs.items()}
    d_bar, d = left(g["D"], g["d"], w, mods)
    e_bar, e = left(g["E"], g["e"], w, mods)
    h, lep = left(g["H"], g["L"], w, mods)
    if d_bar or e_bar or len(h) > 1:
        return None
    for v in ph.self_mass:                                          # sextet and weak triplet
        if ((v @ c.T - np.array(w)) % np.array(mods)).any():
            return None

    def on(*t):
        return all((sum(v) - z) % k == 0 for v, z, k in zip(zip(*t, strict=True), w, mods, strict=True))
    top = x[ph.top]
    out = []
    for hu in (h or sorted(set(g["H"]))):
        for hd in (sorted(set(lep)) if h else [tuple((t - p) % k for p, t, k in zip(hu, w, mods, strict=True))]):
            ls = list(lep)
            if h:
                ls.remove(hd)
            q, u = g["Q"], g["u"]
            out.append({
                "Hu": hu, "Hd": hd, "mu allowed": not h, "top cubic": hu == top,
                "ranks": (match(q, u, hu, w, mods), match(q, d, hd, w, mods), match(ls, e, hd, w, mods)),
                "udd": any(on(a, d[i], d[j]) for a in u for i, j in itertools.combinations(range(3), 2)),
                "QLd": any(on(a, b, z) for a in q for b in ls for z in d),
                "LLe": any(on(ls[i], ls[j], z) for z in e for i, j in itertools.combinations(range(3), 2)),
                "LH": any(on(a, hu) for a in ls),
                "QQQL": sum(on(q[i], q[j], q[k], b) for i, j, k in itertools.combinations_with_replacement(range(3), 3)
                            if not i == j == k for b in ls),
                "uude": sum(on(u[i], u[j], a, b) for i, j in itertools.combinations(range(3), 2) for a in d for b in e),
                "classes": {"Q": q, "u": u, "d": d, "L": ls, "e": e}, "w": w})
    return out


def scan(ph, t, n, within=None, extra=(), least=11):
    """Characters of order dividing n whose even neutral fields, inside `within`, keep charge rank 11, and that allow
    the masses of all pairs but one Higgs pair. extra = [(chi, modulus)] kept at the same time."""
    s = np.array(t.s)
    inside = np.ones(len(s), bool) if within is None else np.isin(np.arange(len(s)), within)
    seen = 0
    for chi in ph.characters(n):
        seen += len(chi)
        x = chi @ ph.y.T % n
        w = chi @ ph.w % n
        even = (x[:, s] == 0) & inside
        ok = even.sum(1) >= least
        for a, b in (("D", "d"), ("E", "e"), ("H", "L")):
            ca = np.stack([(x[:, ph.legs[a]] == v).sum(1) for v in range(n)], 1)
            cb = np.stack([(x[:, ph.legs[b]] == v).sum(1) for v in range(n)], 1)
            cb = np.take_along_axis(cb, (w[:, None] - np.arange(n)) % n, 1)
            ok &= len(ph.legs[a]) - np.minimum(ca, cb).sum(1) <= (a == "H")
        for i in np.flatnonzero(ok):
            if (chi[i] % n).any():
                on = np.flatnonzero(even[i])
                if np.linalg.matrix_rank(t.a[:, on], 1e-8) == 11:
                    yield chi[i], on


def show(o):
    return {k: v for k, v in o.items() if k not in ("classes", "Hu", "Hd", "w")}


def main():
    sp = ru.Spectrum()
    gr = Group(sp)
    ph, t = Phases(sp, gr), Tests(sp, gr)
    ph.top = next(i for i in ph.legs["H"] if sp.mult[i] == 71)
    print("G0 divisors", gr.div, "class of W", gr.w.tolist())
    print("rank of the neutral charges", t.rank, "all neutral fields flat, rank", t.flat(range(99))[1])
    num = strong = 0
    par = None
    for chi, on in scan(ph, t, 2):
        r = t.flat(on)
        if not r or r[1] < 11:
            continue
        m = matter(ph, [chi], [2])
        num += m is not None
        for o in m or ():
            if min(o["ranks"]) == 3 and not (o["udd"] and (o["QLd"] or o["LLe"] or o["LH"])):
                strong += 1
                print("order 2, rank 3, proton protected:", chi.tolist(), "even", len(on), "together", len(r[0]), show(o))
                if not (o["udd"] or o["QLd"] or o["LLe"] or o["LH"]):
                    par = chi, on
    print("order 2: flat with masses", num)
    chi, on = par
    one = t.flat(on, single=True)
    print("parity: even neutral multiplets", len({sp.mult[t.s[i]] for i in on}), "| flat with one component per hidden doublet:",
          one and (len(one[0]), one[1]))
    return sp, gr, ph, t, par


def unbroken(gr, t, on):
    """Finite group left by the neutral fields `on` (0 = a U(1) is left): divisors of G0 / their labels."""
    k = [i for i, x in enumerate(gr.div) if x]
    rel = [[gr.div[i] * (j == i) for j in range(len(gr.div))] for i in k]
    d, _, _ = smith([*t.sv[list(on)].tolist(), *rel])
    return [abs(x) for x in d if abs(x) != 1]


def joint(sp, gr, ph, t, par, orders):
    """Symmetries of order n kept together with the parity."""
    chi0, on0 = par
    print("left by the 67 even fields:", unbroken(gr, t, on0))
    kept = {}
    for n in orders:
        base = {2: 1, 3: 1, 4: 2, 8: 4, 9: 3, 6: 3}[n]
        p = n // base
        if base == 1 or n == 4:
            cand = scan(ph, t, n, on0)
        elif n == 6:
            cand = scan_list(ph, t, [(3 * a + 2 * b) % 6 for a, _ in kept[2] for b, _ in kept[3]], 6, on0)
        else:
            size = [gcd(p, k) if k else p for k in gr.div]
            add = np.array(list(itertools.product(*map(range, size)))) * base
            print("   lifts of", len(kept[base]), "x", len(add))
            cand = scan_list(ph, t, (c + add for c, _ in kept[base]), n, on0)
        kept[n], best, full, seen = [], [], 0, set()
        for chi, on in cand:
            kept[n].append((chi, on))
            if gcd(n, *(int(x) for x in chi)) > 1:
                continue
            m = matter(ph, [chi0, chi], [2, n])
            if m is None:
                continue
            r = t.flat(on)
            if not r or r[1] < 11:
                continue
            full += 1
            for o in m:
                key = (tuple(on), o["QQQL"], o["uude"], o["ranks"], o["Hu"], o["Hd"])
                if key not in seen:
                    seen.add(key)
                    best.append((o, chi, on, r))
        good = [b for b in best if min(b[0]["ranks"]) == 3]
        safe = [b for b in good if not b[0]["QQQL"]]
        print(f"order {n} with the parity: charge rank 11 and D, e, one-Higgs counts {len(kept[n])}, flat with all masses {full}",
              f"rank 3 {len(good)}, of them without QQQL {len(safe)}, without QQQL and uude",
              sum(not b[0]["uude"] for b in safe), "| fewest QQQL with rank 3:", min((b[0]["QQQL"] for b in good), default=None),
              "| QQQL-free, best ranks:", max(((min(b[0]["ranks"]), sum(b[0]["ranks"]), b[0]["ranks"], b[0]["top cubic"])
                                              for b in best if not b[0]["QQQL"]), default=None), flush=True)
        for b in sorted(safe, key=lambda b: (b[0]["uude"], -len(b[2])))[:6]:
            print("     ", b[1].tolist(), "even", len(b[2]), "together", len(b[3][0]), show(b[0]), "left", unbroken(gr, t, b[3][0]))
    return kept


def scan_list(ph, t, blocks, n, within):
    s = np.array(t.s)
    inside = np.isin(np.arange(len(s)), within)
    for chi in blocks:
        chi = np.atleast_2d(chi)
        even = (chi @ ph.y[s].T % n == 0) & inside
        for i in np.flatnonzero(even.sum(1) >= 11):
            on = np.flatnonzero(even[i])
            if np.linalg.matrix_rank(t.a[:, on], 1e-8) == 11 and (chi[i] % n).any():
                yield chi[i] % n, on


def alone(gr, ph, t, n):
    """Order n without the parity: which rank-3 cases forbid Q Q Q L, and the near misses. 40 s for 3, 5 min for 4."""
    c = {}
    for chi, on in scan(ph, t, n):
        if n == 4 and not (chi % 2).any():
            continue
        m = matter(ph, [chi], [n])
        r = m and t.flat(on)
        if not r or r[1] < 11:
            continue
        for o in m:
            k = f"least rank {min(o['ranks'])}, QQQL {'no' if not o['QQQL'] else 'yes'}, udd {'yes' if o['udd'] else 'no'}"
            c[k] = c.get(k, 0) + 1
            if min(o["ranks"]) >= 2 and not o["QQQL"] and not o["udd"]:
                print("near miss", chi.tolist(), show(o), "left", unbroken(gr, t, r[0]))
    print("order", n, "alone:", dict(sorted(c.items())))


if __name__ == "__main__":
    import sys

    a = main()
    if len(sys.argv) > 2:
        alone(a[1], a[2], a[3], int(sys.argv[1]))
    elif len(sys.argv) > 1:
        joint(*a, [int(x) for x in sys.argv[1].split(",")])
