# ruff: noqa: E501
"""One vacuum set of content 28 in numbers: F = D = 0, light Higgs, masses, Yukawas, proton (a2cubed-28).

A = positions (a2cubed_vacua.py). `deep`: terms of W and dW made of A by degree up to K, rank of every mass
matrix by number of vevs, lowest order of QQQL and u u d e inside A. `solve`: vevs with F = D = 0 for all terms
up to degree KW, |cubic coefficients| exact (a2cubed_couplings.py), the others random of modulus 0.5 to 1.5 and
projected on hidden SU(2) invariants; units of 1/sqrt(alpha'), sum |v|^2 q = -Tr q / 48 pi^2.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE deep "[A]" K | solve "[A]" KW KM DRAWS
"""

import itertools
import json
import sys
import time
from collections import Counter

import a2cubed_couplings as co
import a2cubed_orders as ao
import a2cubed_symmetries as sy
import a2cubed_vacua as av
import numpy as np
import z3xz6_solve as zs


def invariants(rows, up):
    """Orthonormal basis of the hidden SU(2) invariants in the span of `rows` (closed under `up`)."""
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
    return vh[int((sv > 1e-9).sum()):]


class Vacuum(zs.Vacuum):
    def __init__(self, e, on, kw):
        self.e, self.m, self.on = e, e.m, list(on)
        ids, n = e.ids, len(e.ids)
        pos = {i: k for k, i in enumerate(ids)}
        self.up = {}
        for t in self.m.fl.up:
            self.up.update({pos[i]: pos[j] for i, j in t.items() if i in pos and j in pos})
        odd = co.Odd(self.m.fl)
        self.mono, self.space, self.size = [], [], []
        for d in range(3, kw + 1):
            rows = [tuple(r) for r in e.mo.find((), d).tolist()]
            if rows:
                self.mono.append(np.array([np.bincount(r, minlength=n) for r in rows]))
                self.space.append(invariants(rows, self.up))
                self.size.append(np.array([odd.coefficient([co.part(self.m.f[ids[i]]) for i in r]) if d == 3
                                           and e.mo.present((), r) else 0.0 for r in rows]))
        self.off = [i for i in range(n) if i not in set(self.on)]
        a = np.linalg.cholesky(self.m.fl.lat.gram)
        q, allq = self.m.q[ids] / 432 @ a, self.m.q / 432 @ a
        b = np.linalg.svd(q, full_matrices=False)
        k = int((b[1] > 1e-8).sum())
        self.q, self.t = q @ b[2][:k].T, allq.sum(0) @ b[2][:k].T / 48 / np.pi**2
        assert abs((self.t**2).sum() * (48 * np.pi**2) ** 2 - (allq.sum(0) ** 2).sum()) < 1e-6
        self.pairs = list(self.up.items())

    def draw(self, rng):
        out = []
        for s, z, m in zip(self.space, self.size, self.mono, strict=True):
            c = s.T @ (s @ zs.coefficient(rng, s.shape[1]))
            if m[0].sum() == 3:
                k = np.abs(c) > 1e-12
                c[k] *= z[k] / np.abs(c[k])
            out.append(c)
        x, c = np.vstack(self.mono), np.concatenate(out)
        ok = (x[:, self.off].sum(1) <= 1) & (np.abs(c) > 1e-12)
        return x[ok], c[ok]


def blocks(e):
    g = e.m.sets()
    out = {t: (g[a], g[b]) for t, (a, b) in sy.PAIRS.items() if t != "Hu L"}
    out["H H"] = [g["Hu+"][i] for i in e.hu], [g["L-"][j] for j in e.hd]
    out["h l"] = ([x for i, x in enumerate(g["Hu+"]) if i not in e.hu],
                  [x for j, x in enumerate(g["L-"]) if j not in e.hd])
    return out


def deep(on, kmax=10):
    t0, kmax, e = time.time(), int(kmax), av.Parity(3, 1)
    m, a = e.m, [e.ids[i] for i in on]
    mo = ao.Monomials(m, (kmax + 1) // 2, a)
    f = e.s.flat.largest([m.s.index(i) for i in a])
    print("A", len(a), "all on and D-flat:", f is not None and len(f[0]) == len(a), "rank", f and f[1],
          "D-flat moduli", len(a) - (f[1] if f else 0), flush=True)
    res = {"W": {}, "dW": {}, "masses": {}}
    for d in range(3, kmax + 1):
        r = [x for x in mo.find((), d).tolist() if mo.present((), x)]
        if r:
            res["W"][d] = len(r)
        for i, b in enumerate(e.ids):
            if i not in on:
                r = [x for x in mo.find((b,), d - 1).tolist() if mo.present((b,), x)]
                if r:
                    res["dW"].setdefault(i, {})[d - 1] = len(r)
    print("W made of vevs {degree: terms}", res["W"], "\ndW, fields without vev {position: {vevs: terms}}", res["dW"],
          round(time.time() - t0), "s", flush=True)
    for t, (r, c) in blocks(e).items():
        low = {}
        for (i, x), (j, y) in itertools.product(enumerate(r), enumerate(c)):
            k = mo.lowest((x, y), kmax)
            if k:
                low[i, j] = k[0]
        rk = {k: ao.matching([(("r", i), ("c", j)) for (i, j), o in low.items() if o <= k])
              for k in range(1, kmax + 1)}
        res["masses"][t] = [min(len(r), len(c)), rk]
        print("  ", t, "of", min(len(r), len(c)), "rank by number of vevs", rk, round(time.time() - t0), "s", flush=True)
    g, t = m.sets(), m.t
    ops = {"QQQL": (t[0, 1, 1, 1], t[1, -1, 1, 1], t[-1, 0, -1, 1], [x for j, x in enumerate(g["L-"]) if j not in e.hd]),
           "uude": (t[1, 0, 0, -4], t[-1, 1, 0, -4], t[0, -1, 0, 2], g["e"])}
    for op, sets in ops.items():
        c, best = Counter(), None
        for i in itertools.product(*sets):
            r = mo.lowest(i, min(kmax, 8))
            if r:
                c[r[0]] += 1
                best = min(best or (99, 0), (r[0], i))
        res[op] = dict(c)
        print("  ", op, "components by order", dict(sorted(c.items())), best, round(time.time() - t0), "s", flush=True)
    for h in e.hu:
        x = [[(r[0] if (r := mo.lowest((q, u, g["Hu-"][h]), min(kmax, 8))) else 99) for u in g["u"]] for q in g["Q"]]
        print("  up with H_u", g["Hu-"][h], x)
    return res


def matrix(e, mo, rows, cols, v, rng, km, more=()):
    """Couplings row x col x more x vevs; exact modulus at cubic order, random otherwise."""
    odd, f = e.odd, e.m.f
    a = np.zeros((len(rows), len(cols)), complex)
    for (i, r), (j, c) in itertools.product(enumerate(rows), enumerate(cols)):
        for k in range(1 - len(more), km + 1):
            for m in mo.find((r, c, *more), k).tolist():
                if mo.present((r, c, *more), m):
                    x = zs.coefficient(rng, 1)[0]
                    if k + len(more) == 1:
                        x *= odd.coefficient([co.part(f[z]) for z in (r, c, *more, *mo.ids[m])]) / abs(x)
                    a[i, j] += x * np.prod(v[m])
    return a


def exchange(e, mo, v, rng, km, light_l):
    """Largest |A M^-1 B| of Q Q Q L from the parity-even colour triplets, units 1/M_s: over all families, and without
    the top's doublet. A = Q Q D, B = Q L d, M = D d. Also the number of massless even triplet pairs."""
    m, g, t = e.m, e.m.sets(), e.m.t
    qa, qb, q = t[1, -1, 1, 1], t[-1, 0, -1, 1], g["Q"]
    order = []                                                   # same multiplet order in the three lists
    for k in (qa, qb):
        d = np.round(m.q[k][:, None] - m.q[q][None], 6)
        root = Counter(tuple(x) for x in d.reshape(-1, d.shape[-1]).tolist()).most_common(1)[0]
        assert root[1] == 3
        order.append([k[int(np.nonzero((d[:, j] == np.array(root[0])).all(1))[0][0])] for j in range(3)])
    qa, qb = order
    # the parity e.x is defined up to hypercharge, so an even triplet is one with an allowed Q Q D or Q L d
    big = [i for i in g["D"] if (e.x[i] + e.x[qa[0]] + e.x[qb[0]]) % 2 == 0]
    small = [j for j in g["d"] if (e.x[j] + e.x[big[0]]) % 2 == 0]
    lp = [i for j, i in enumerate(g["L-"]) if j not in e.hd]
    mass = matrix(e, mo, big, small, v, rng, km)
    a = np.array([matrix(e, mo, qa, qb, v, rng, km, (i,)) for i in big])
    a = (a + a.transpose(0, 2, 1)) / 2
    b = np.array([matrix(e, mo, q, lp, v, rng, km, (j,)) for j in small]) @ light_l.T
    s = np.linalg.svd(mass, compute_uv=False)
    c = np.abs(np.einsum("iab,ij,jcl->abcl", a, np.linalg.pinv(mass, rcond=1e-14).T, b))
    k = [i for i, f in enumerate(q) if f != 96]
    return {"even triplets": [len(big), len(small)], "their masses": [float(f"{x:.3g}") for x in s], "massless": int((s < 1e-12).sum()),
            "QQQL all": float(c.max()), "QQQL without the top doublet": float(c[np.ix_(k, k, k)].max())}


def solve(on, kw=8, km=8, draws=3, tries=10, seed=1):
    t0, kw, km = time.time(), int(kw), int(km)
    e = av.Parity(kw, 1)
    e.odd = co.Odd(e.m.fl)
    vac, g = Vacuum(e, on, kw), e.m.sets()
    a = [e.ids[i] for i in on]
    mo = ao.Monomials(e.m, (km + 1) // 2, a)
    rng, out = np.random.default_rng(seed), []
    for _ in range(int(draws)):
        x, c = vac.draw(rng)
        names, num, _, ex = vac.equations(x, c)
        v, size, _, worst = vac.solve(rng, int(tries), drawn=(x, c))
        val = v[list(on)]
        print("F equations", len(names), "vevs in their terms",
              {i: sorted(ex[num == j].sum(1).astype(int).tolist())[:6] for j, i in enumerate(names)},
              "| largest residual (F relative to 0.17^n, D x 20)", f"{size:.1e}", "|v|",
              np.abs(val).min().round(3), np.abs(val).max().round(3), "sum |v|^2", (np.abs(val) ** 2).sum().round(3),
              {i: w for i, w in worst.items() if w > 1e-6}, round(time.time() - t0), "s", flush=True)
        if size > 1e-6:
            continue
        b = blocks(e)
        rec = {"residual": size, "|v|": np.abs(val).round(5).tolist()}
        u, s, vh = np.linalg.svd(matrix(e, mo, *b["H H"], val, rng, km))
        hu, hd = u[:, -1].conj(), vh[-1].conj()
        rec["H H"] = s
        rec["light H_u"] = dict(zip([g["Hu-"][i] for i in e.hu], np.abs(hu).round(4).tolist(), strict=True))
        rec["light H_d"] = dict(zip([g["L-"][i] for i in e.hd], np.abs(hd).round(4).tolist(), strict=True))
        low = {}
        for t in ("h l", "D d", "E e", "six", "W3"):
            _, s, w = np.linalg.svd(matrix(e, mo, *b[t], val, rng, km))
            rec[t] = s
            low[t] = w[min(len(b[t][0]), len(b[t][1])):].conj()
        rec["exchange"] = exchange(e, mo, val, rng, min(km, 6), low["h l"])
        lp = [i for j, i in enumerate(g["L+"]) if j not in e.hd]
        up = sum(h * matrix(e, mo, g["Q"], g["u"], val, rng, min(km, 6), (g["Hu-"][i],))
                 for h, i in zip(hu, e.hu, strict=True))
        dn = sum(h * matrix(e, mo, g["Q"], g["d"], val, rng, min(km, 6), (g["L-"][i],))
                 for h, i in zip(hd, e.hd, strict=True)) @ low["D d"].T
        le = low["h l"] @ sum(h * matrix(e, mo, lp, g["e"], val, rng, min(km, 6), (g["L-"][i],))
                              for h, i in zip(hd, e.hd, strict=True)) @ low["E e"].T
        for t, y in (("up", up), ("down", dn), ("lepton", le)):
            rec[t] = np.linalg.svd(y, compute_uv=False)
        rec = {k: [float(f"{z:.3g}") for z in x] if isinstance(x, np.ndarray) else x for k, x in rec.items()}
        out.append(rec)
        for k, x in rec.items():
            print("    ", k, x)
        print(round(time.time() - t0), "s", flush=True)
    return out


if __name__ == "__main__":
    mode, a, *more = sys.argv[1:]
    r = {"deep": deep, "solve": solve}[mode](json.loads(a), *more)
    p = sy.ru.DATA / "a2cubed_28_vacuum.json"
    old = json.loads(p.read_text()) if p.exists() else {}
    old[f"{mode} {a} {' '.join(more)}"] = r
    p.write_text(json.dumps(old, separators=(",", ":"), default=float) + "\n")
