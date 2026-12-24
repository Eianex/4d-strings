"""Vacua with numbers: F = D = 0 for one set of vevs with random coefficients, and what stays light.

The set comes from z3xz6_vacua.higgs. Each allowed term gets a coefficient of modulus 0.5 to 1.5 and
random phase (one for each monomial); vevs in units of M_s = 1/sqrt(alpha'),
sum |v|^2 q = - Tr q / (48 pi^2). Terms of W of degree <= KW, masses with <= KM vevs.
Run: PYTHONPATH=SCRIPTS python FILE KEY WHICH "[positions]" [KW KM DRAWS TRIES]
     python FILE exact KEY WHICH "[positions]" [KW]     all terms up to degree KW: F = D = 0?
     python FILE deep KEY WHICH "[positions]" [KM]      ranks of the masses by number of vevs
"""

import itertools
import json
import sys
import time
from collections import Counter

import numpy as np
import z3xz6_check_content as ct
import z3xz6_check_orders as zo
import z3xz6_vacua as vc
from scipy.optimize import least_squares


def coefficient(rng, n):
    return rng.uniform(0.5, 1.5, n) * np.exp(2j * np.pi * rng.random(n))


def invariants(rows, up):
    """Orthonormal basis of the invariants of the hidden SU(2) in the span of the monomials `rows`
    (sorted tuples of one degree, closed under `up`): kernel of the raising operator."""
    im, ent = {}, []
    for k, r in enumerate(rows):
        for i, c in Counter(r).items():
            if i in up:
                y = list(r)
                y.remove(i)
                ent.append((im.setdefault(tuple(sorted([*y, up[i]])), len(im)), k, c))
    if not im:
        return np.eye(len(rows))
    a = np.zeros((len(im), len(rows)))
    for r, k, c in ent:
        a[r, k] += c
    _, sv, vh = np.linalg.svd(a)
    return vh[int((sv > 1e-9).sum()) :]


def project(rng, s):
    """Random coefficients projected on the invariants."""
    return s.T @ (s @ coefficient(rng, s.shape[1]))


class Vacuum:
    """F = D = 0 on the set `on` (positions in e.ids), hidden SU(2) covariant random W."""

    def __init__(self, e, on, kw=10):
        self.e, self.m, self.on = e, e.m, list(on)
        ids, n = e.ids, len(e.ids)
        pos = {i: k for k, i in enumerate(ids)}
        up = {}
        for t in zo.lowering(self.m.f):
            up.update({pos[i]: pos[j] for i, j in t.items() if i in pos and j in pos})
        self.up = up  # one simple root acts on neutral fields
        self.mono, self.space = [], []
        for d in range(3, kw + 1):
            rows = [tuple(r) for r in e.mo.find((), d).tolist()]
            if not rows:
                continue
            null = invariants(rows, up)
            self.mono.append(np.array([np.bincount(r, minlength=n) for r in rows]))
            self.space.append(null)
        # only terms with at most one field outside `on` matter
        self.off = [i for i in range(n) if i not in set(self.on)]
        q = ct.embed([self.m.f.f[i].charge for i in ids])
        allq = ct.embed([x.charge for x in self.m.f.f])
        b = np.linalg.svd(q, full_matrices=False)
        k = int((b[1] > 1e-8).sum())
        self.q, self.t = q @ b[2][:k].T, allq.sum(0) @ b[2][:k].T / 48 / np.pi**2
        assert abs((self.t**2).sum() * (48 * np.pi**2) ** 2 - (allq.sum(0) ** 2).sum()) < 1e-6
        self.pairs = list(up.items())

    def draw(self, rng):
        """Coefficients of all monomials: random, invariant, size ~ 1."""
        x = np.vstack(self.mono)
        c = np.concatenate([project(rng, s) for s in self.space])
        three = (x.sum(1) == 3) & (np.abs(c) > 1e-12)  # z3xz6-couplings: size g_st / sqrt(2)
        c[three] /= np.abs(c[three]) * np.sqrt(2)
        ok = (x[:, self.off].sum(1) <= 1) & (np.abs(c) > 1e-12)
        return x[ok], c[ok]

    def equations(self, x, c):
        """(number of the F equation, coefficient, exponents on `on`) of every term, and the list of
        fields with an equation."""
        eq, co, ex = [], [], []
        off = x[:, self.off].sum(1)
        for i in range(x.shape[1]):
            k = (x[:, i] > 0) & (off == (0 if i in set(self.on) else 1))
            y = x[k].copy()
            y[:, i] -= 1
            eq += [i] * int(k.sum())
            co.append(c[k] * x[k, i])
            ex.append(y[:, self.on])
        eq = np.array(eq, int)
        names, num = np.unique(eq, return_inverse=True)
        return names.tolist(), num, np.concatenate(co), np.vstack(ex)

    def solve(self, rng, tries=20, low=0.03, size0=0.17, drawn=None):
        """(vevs of all fields, largest relative residual, terms) of the best of `tries` starts."""
        n = len(self.on)
        x, c = drawn or self.draw(rng)
        names, num, co, ex = self.equations(x, c)
        m = len(names)
        deg = np.full(m, 99)
        np.minimum.at(deg, num, ex.sum(1))
        w = co / size0 ** deg[num]
        where = {i: k for k, i in enumerate(self.on)}
        pairs = [(where[i], where[j]) for i, j in self.pairs if i in where and j in where]
        q, best = self.q[self.on], None

        def parts(z):
            t = w * np.exp(ex @ (z[:n] + 1j * z[n:]))
            v = np.exp(z[:n] + 1j * z[n:])
            return t, v

        def res(z):
            t, v = parts(z)
            f = np.bincount(num, t.real, m) + 1j * np.bincount(num, t.imag, m)
            d = np.abs(v) ** 2 @ q + self.t
            o = sum(v[j].conjugate() * v[i] for i, j in pairs) + 0j
            return np.r_[f.real, f.imag, 20 * d, 20 * o.real, 20 * o.imag]

        def jac(z):
            t, v = parts(z)
            g = np.zeros((m, n), complex)
            np.add.at(g, num, t[:, None] * ex)
            d = 2 * (np.abs(v) ** 2)[:, None] * q
            o1, o2 = np.zeros(n, complex), np.zeros(n, complex)
            for i, j in pairs:
                a = v[j].conjugate() * v[i]
                o1[i] += a
                o1[j] += a
                o2[i] += 1j * a
                o2[j] -= 1j * a
            zero = np.zeros((q.shape[1], n))
            return np.vstack(
                [
                    np.c_[g.real, -g.imag],
                    np.c_[g.imag, g.real],
                    20 * np.c_[d.T, zero],
                    20 * np.r_[o1.real, o2.real],
                    20 * np.r_[o1.imag, o2.imag],
                ]
            )

        for _ in range(tries):
            z = np.r_[np.log(rng.uniform(0.05, 0.3, n)), 2 * np.pi * rng.random(n)]
            r = least_squares(
                res,
                z,
                jac=jac,
                method="trf",
                xtol=1e-15,
                ftol=1e-15,
                gtol=1e-15,
                max_nfev=400,
                bounds=(
                    np.r_[np.full(n, np.log(low)), np.full(n, -np.inf)],
                    np.r_[np.zeros(n), np.full(n, np.inf)],
                ),
            )
            size = np.abs(r.fun).max()
            if best is None or size < best[1]:
                v = np.zeros(len(self.q), complex)
                v[self.on] = np.exp(r.x[:n] + 1j * r.x[n:])
                best = (
                    v,
                    float(size),
                    (x, c),
                    dict(
                        zip(
                            names,
                            np.abs(r.fun[:m] + 1j * r.fun[m : 2 * m]).round(6).tolist(),
                            strict=True,
                        )
                    ),
                )
            if size < 1e-9:
                break
        return best


def matrix(e, rows, cols, v, rng, km, more=()):
    """Mass matrix with <= km vevs; new random coefficients, sqrt(1/2) in modulus at cubic order."""
    a = np.zeros((len(rows), len(cols)), complex)
    for (i, r), (j, c) in itertools.product(enumerate(rows), enumerate(cols)):
        for k in range(1 - len(more), km + 1):
            for m in e.mo.find((r, c, *more), k).tolist():
                if np.all(v[m] != 0) and vc.present(e.mo, (r, c, *more), m):
                    x = coefficient(rng, 1)[0]
                    a[i, j] += (x / abs(x) / np.sqrt(2) if k + len(more) == 1 else x) * np.prod(
                        v[m]
                    )
    return a


def analyse(e, on, kw=8, km=8, draws=3, tries=8, seed=1):
    """F = D = 0 for `on`; if it is solved, singular values of the masses and the light H_u."""
    t0, vac, g = time.time(), Vacuum(e, on, kw), e.m.sets()
    rng, out = np.random.default_rng(seed), []
    for _ in range(draws):
        v, size, _, worst = vac.solve(rng, tries)
        used = np.abs(v[on])
        print(
            "largest residual (F relative, D x 20)",
            f"{size:.1e}",
            "|v|",
            used.min().round(3),
            used.max().round(3),
            {e_: w for e_, w in worst.items() if w > 1e-3},
            round(time.time() - t0),
            "s",
            flush=True,
        )
        if size > 1e-6:
            continue
        hu, hd = [g["Hu+"][i] for i in e.hu], [g["L-"][j] for j in e.hd]
        u, s, vh = np.linalg.svd(matrix(e, hu, hd, v, rng, km))
        print(
            "  H H",
            s,
            "light H_u",
            dict(zip(e.hu, np.abs(u[:, -1]).round(3).tolist(), strict=True)),
            "light H_d",
            dict(zip(e.hd, np.abs(vh[-1]).round(3).tolist(), strict=True)),
        )
        odd = (
            [x for i, x in enumerate(g["Hu+"]) if i not in e.hu],
            [x for j, x in enumerate(g["L-"]) if j not in e.hd],
        )
        fr, low = vc.fractional(e.m), {}
        for t, (a, b) in {
            "h l": odd,
            "D d": (g["D"], g["d"]),
            "E e": (g["E"], g["e"]),
            **fr,
        }.items():
            u1, x, w = np.linalg.svd(matrix(e, a, b, v, rng, km))
            print("  ", t, x.round(9).tolist())
            low[t] = w[int((x > 1e-9).sum()) :].conj()  # light combinations of the columns
        yuk, res = {}, {"light H_u": np.abs(u[:, -1]), "light H_d": np.abs(vh[-1])}
        for name, (a, b, c, h, x, y) in {
            "up": (g["Q"], g["u"], [g["Hu-"][i] for i in e.hu], u[:, -1].conj(), None, None),
            "down": (g["Q"], g["d"], hd, vh[-1].conj(), None, low["D d"]),
            "lepton": (
                [g["L+"][j] for j in range(len(g["L-"])) if j not in e.hd],
                g["e"],
                hd,
                vh[-1].conj(),
                low["h l"],
                low["E e"],
            ),
        }.items():
            m = sum(
                h[k] * matrix(e, a, b, v, rng, min(km, 6), (f,))
                for k, f in enumerate(c)
                if abs(h[k]) > 1e-12
            )
            m = m if x is None else x @ m
            yuk[name] = np.linalg.svd(m if y is None else m @ y.T, compute_uv=False)
        print(
            "   Yukawas in units of g_st, <= 6 vevs",
            {k: x.round(8).tolist() for k, x in yuk.items()},
        )
        out.append({k: x.round(6).tolist() for k, x in {**res, **yuk}.items()})
    return out


def exact(key, which, on, kw=12, draws=3, tries=10):
    """F = D = 0 with every term of W up to degree kw: residual, rank of dF, |W|, moduli."""
    c, par = vc.parities(key)
    e = vc.Even(c, par[int(which)], 3, 1)
    on, kw, n, rows = json.loads(on), int(kw), len(e.ids), []
    mo = vc.Monomials(e.m, (kw + 1) // 2, [e.ids[i] for i in on])
    for d in range(3, kw + 1):
        rows += [[on[i] for i in r] for r in mo.find((), d).tolist() if vc.present(mo, (), r)]
        for i in set(range(n)) - set(on):
            f = (e.ids[i],)
            rows += [
                [i, *(on[k] for k in r)] for r in mo.find(f, d - 1).tolist() if vc.present(mo, f, r)
            ]
    vac = Vacuum(e, on, 3)
    assert all((i in on) == (j in on) for i, j in vac.up.items()), "half a doublet in the set"
    by = {d: sorted({tuple(sorted(r)) for r in rows if len(r) == d}) for d in range(3, kw + 1)}
    print("terms of W by degree", {d: len(r) for d, r in by.items() if r})
    if not rows:
        return "no term"
    x = np.array([np.bincount(r, minlength=n) for d in by for r in by[d]])
    inv = [invariants(r, vac.up) for r in by.values() if r]
    rng, out = np.random.default_rng(5), []
    for t in range(int(draws)):
        co = np.concatenate([project(rng, s) for s in inv])
        th = (x.sum(1) == 3) & (np.abs(co) > 1e-9)
        co[th] /= np.abs(co[th]) * np.sqrt(2)
        names, num, cc, ex = vac.equations(x, co)
        if t == 0:
            print(
                "F equations: number of vevs of each term",
                {i: ex[num == j].sum(1).astype(int).tolist() for j, i in enumerate(names)},
            )
        v, size, _, _ = vac.solve(rng, int(tries), drawn=(x, co))
        val, jac = v[on], np.zeros((len(names), len(on)), complex)
        np.add.at(jac, num, (cc * np.prod(val**ex, axis=1) / 0.17 ** ex.sum(1))[:, None] * ex)
        s = np.linalg.svd(jac, compute_uv=False)
        rf, g = int((s > 1e-6 * s[0]).sum()), int(np.linalg.matrix_rank(vac.q[on], tol=1e-8))
        w = abs((co * (x[:, vac.off].sum(1) == 0) * np.prod(v**x, axis=1)).sum())
        out.append((size, float(np.abs(val).min()), float(np.abs(val).max())))
        print(
            "residual",
            f"{size:.1e}",
            "|v|",
            np.abs(val).min().round(3),
            np.abs(val).max().round(3),
            "rank dF",
            rf,
            "of",
            len(names),
            "| gauge",
            g,
            "| massless moduli",
            len(on) - rf - g,
            "| |W|",
            f"{w:.1e}",
            flush=True,
        )
    return out


def deep(key, which, on, km=12):
    """Only the fields of `on` have vevs: W and dW made of them by degree, and the rank of each
    mass matrix by number of vevs, up to km (matching; hidden SU(2) through vc.present)."""
    import networkx as nx

    t0, on, km = time.time(), json.loads(on), int(km)
    c, par = vc.parities(key)
    e = vc.Even(c, par[int(which)], 3, 1)
    ids, g = [e.ids[i] for i in on], e.m.sets()
    mo = vc.Monomials(e.m, (km + 1) // 2, ids)

    def exists(f, k):
        return any(vc.present(mo, f, r) for r in mo.find(f, k).tolist())

    out_w, ranks = [k for k in range(3, km + 1) if exists((), k)], {}
    print(key, "degrees of W made of vevs", out_w)
    low = {}
    for i, f in enumerate(e.ids):
        if i not in on:
            low[i] = [k for k in range(2, km) if exists((f,), k)]
    print(
        "dW of the fields without vev, number of vevs",
        low,
        round(time.time() - t0),
        "s",
        flush=True,
    )
    odd = (
        [x for i, x in enumerate(g["Hu+"]) if i not in e.hu],
        [x for j, x in enumerate(g["L-"]) if j not in e.hd],
    )
    pairs = {
        "H H": ([g["Hu+"][i] for i in e.hu], [g["L-"][j] for j in e.hd]),
        "h l": odd,
        "D d": (g["D"], g["d"]),
        "E e": (g["E"], g["e"]),
        **vc.fractional(e.m),
    }
    for t, (a, b) in pairs.items():
        h, col, need, out = nx.Graph(), {}, min(len(a), len(b)), {}
        if t == "D0":  # antisymmetric in the copies of the doublet
            for q in zo.lowering(e.m.f):
                col.update({j: i for i, j in q.items() if i in a and j in b})
                col.update({i: j for i, j in q.items() if j in a and i in b})
            need //= 2
        for k in range(1, km + 1):
            for x, y in itertools.product(a, b):
                u, w = ("r", x), ("r", col[y]) if col else ("c", y)
                if u != w and not h.has_edge(u, w) and exists((x, y), k):
                    h.add_edge(u, w)
            n = len(nx.max_weight_matching(h, maxcardinality=True))
            if n > max(out.values(), default=0):
                out[k] = n
            if n == need:
                break
        ranks[t] = {"pairs": need, "rank by number of vevs": out}
        print("  ", t, "of", need, "rank by order", out, round(time.time() - t0), "s", flush=True)
    return {"degrees of W": out_w, "vevs in dW of fields without vev": low, "masses": ranks}


def main(key, which, on, kw=8, km=8, draws=3, tries=8):
    c, par = vc.parities(key)
    e = vc.Even(c, par[int(which)], int(kw), 1)
    e.mo = vc.Monomials(e.m, (max(int(kw), int(km)) + 1) // 2, e.ids)
    analyse(e, json.loads(on), int(kw), int(km), int(draws), int(tries))


if __name__ == "__main__":
    if sys.argv[1] in ("deep", "exact"):
        {"deep": deep, "exact": exact}[sys.argv[1]](*sys.argv[2:])
    else:
        main(*sys.argv[1:])
