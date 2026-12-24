# ruff: noqa: E501
"""Exact cubic couplings of content 28 of the A2^3 class, with controls (task a2cubed-28).

Fields and rules: a2cubed_rules.py. W = g_st C phi_1 phi_2 phi_3 with unit-norm fields, g_st^2 = k_a g_a^2:
  E E E  C = (number of image choices with sum(+-o) = 0) 2^(-(number of moved E)/2)
  T T E  C = sqrt(2) 2^(-o^2) for a moved E field, 1 for a fixed one
o = (left, right) N-odd momentum, o^2 = o_L^2 + o_R^2: the twist field has one-point function
2^(-o_L^2) 2^(-o_R^2) with V_o. This right part is new with respect to z3xz6_couplings.py.
Controls: `crossing` (four twist fields on a circle), `level`, `clebsch`, `a6` (the 470 terms known for A row 6).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [ROW]
"""

import itertools
import json
import sys
from collections import Counter, defaultdict

import a2cubed_rules as ru
import numpy as np

NAMES = {
    (0, 1, 1, 1): "Q", (1, 0, 0, -4): "u", (1, 0, 0, 2): "d", (0, 1, 0, -2): "dbar", (0, 0, 1, -3): "L",
    (0, 0, 1, 3): "Hu", (0, 0, 0, 6): "e", (0, 0, 0, -6): "ebar", (0, 0, 0, 0): "1", (0, 0, 2, 0): "W3",
    (2, 0, 0, -2): "six", (0, 2, 0, 2): "sixbar", (1, 0, 1, -1): "Qbar", (0, 1, 0, 4): "ubar",
}  # fmt: skip


class Odd:
    """N-odd momenta as (T?, vector); norm = left + right."""

    def __init__(self, fl):
        self.g = np.zeros((28, 28))
        self.g[:22, :22] = fl.lat.gram / ru.U**2
        self.g[22:, 22:] = fl.m.gr / 144

    def norm(self, o):
        return float(np.array(o, float) @ self.g @ np.array(o, float))

    def coefficient(self, parts):
        tw = sum(t for t, _ in parts)
        o = [np.array(p) for t, p in parts if not t and any(p)]
        assert tw in (0, 2)
        if tw == 0:
            n = sum(not np.tensordot(s, o, 1).any()
                    for s in itertools.product((1, -1), repeat=len(o))) if o else 1
            return n * 2 ** (-len(o) / 2)
        return np.sqrt(2) * 2 ** (-self.norm(o[0])) if o else 1.0


def part(f):
    return f.n[0] % 2, (*f.odd, *f.ro)


def vectors(fl):
    """{charge: (0, odd momentum)} of the charged gauge bosons."""
    out = {}
    for g, pl, pr, _r, lv, _ in ru.states(fl.m, 1.0):
        if lv == 0:
            assert g == (0, 0) and not pr.any()
            mir = pl @ fl.lat.nu
            c = tuple(ru.ints(216 * (pl + mir), 1e-3).tolist())
            out[c] = 0, (*ru.ints(216 * (pl - mir), 1e-3).tolist(), *(0,) * 6)
    return out


def raising(fl, root):
    """{i: j} with charge_j = charge_i + root, the rest equal."""
    key = defaultdict(list)
    for i, f in enumerate(fl.f):
        key[f.charge, f.n, tuple(f.r), tuple(f.pr)].append(i)
    out = {}
    for i, f in enumerate(fl.f):
        c = tuple(a + b for a, b in zip(f.charge, root, strict=True))
        j = [k for k in key.get((c, f.n, tuple(f.r), tuple(f.pr)), ())
             if tuple(fl.f[k].ro) in (tuple(f.ro), tuple(-f.ro))]
        assert len(j) <= 1
        if j:
            out[i] = j[0]
    return out


class Couplings:
    def __init__(self, fl):
        self.fl, self.f, self.odd = fl, fl.f, Odd(fl)
        self.vec = vectors(fl)
        self.cubic = {t: self.odd.coefficient([part(self.f[i]) for i in t]) for t in ru.cubic(fl)}
        self.steps = {v: raising(fl, v) for v in self.vec}
        self.simple = self.simple_roots()
        self.mult = list(range(len(self.f)))
        go = True
        while go:
            go = False
            for t in self.steps.values():
                for i, j in t.items():
                    m = min(self.mult[i], self.mult[j])
                    go |= self.mult[i] != self.mult[j]
                    self.mult[i] = self.mult[j] = m

    def simple_roots(self):
        """Positive roots (first non-zero entry > 0) that are not sums of two positive roots."""
        pos = [v for v in self.vec if next(x for x in v if x) > 0]
        two = {tuple(a + b for a, b in zip(x, y, strict=True)) for x in pos for y in pos}
        return [v for v in pos if v not in two]

    def type(self, m):
        w = max((self.f[i].lab for i in range(len(self.f)) if self.mult[i] == m),
                key=lambda w: (w[0] + w[1], w[2], w[0]) if min(w[:3]) >= 0 else (-1, 0, 0))
        return NAMES.get(w, str(w))

    def hidden(self, m):
        """Dimension of the multiplet under the hidden non-abelian group."""
        top = Counter(self.f[i].lab for i in range(len(self.f)) if self.mult[i] == m)
        return max(top.values())

    # ------------------------------------------------------------ controls
    def level(self):
        """Vector x field x conjugate field: C sqrt(k) against sqrt((j - m)(j + m + 1))."""
        g = self.fl.lat.gram
        worst, stat = 0.0, Counter()
        for v, p in self.vec.items():
            k = round(2 / (np.array(v) @ g @ np.array(v) / ru.U**2))
            t = self.steps[v]
            back = {j: i for i, j in t.items()}
            for i, x in enumerate(self.f):
                a, b, u, d = i, i, 0, 0
                while a in t:
                    a, u = t[a], u + 1
                while b in back:
                    b, d = back[b], d + 1
                want = np.sqrt(u * (d + 1) / k)
                got = 0.0
                if i in t:
                    y = part(self.f[t[i]])
                    got = self.odd.coefficient([p, part(x), y])
                worst = max(worst, abs(got - want))
                stat[k, x.n[0] % 2, round(got, 6)] += 1
        return {"vectors": len(self.vec), "largest error": worst,
                "(level, T, C): number": {str(a): b for a, b in sorted(stat.items()) if a[2]}}

    def clebsch(self):
        """Every orbit of allowed monomials is, in modulus, an invariant of the whole group."""
        def weight(t, i):
            back = set(t.values())
            return np.sqrt(2) if (i in t and (t[i] in t or i in back)) else 1.0

        ups = [self.steps[r] for r in self.simple]
        steps = [{i: (j, weight(t, i)) for i, j in t.items()} for t in ups]
        down = [{j: (i, w) for i, (j, w) in t.items()} for t in steps]
        left, res, worst, absent = set(self.cubic), Counter(), 0.0, 0
        while left:
            todo = [left.pop()]
            space = {todo[0]: 0}
            while todo:
                x = todo.pop()
                for t, d in itertools.chain(zip(steps, down, strict=True),
                                            zip(down, steps, strict=True)):
                    for i in set(x):
                        if i not in t:
                            continue
                        y = list(x)
                        y[y.index(i)] = t[i][0]
                        for j in set(y):
                            if j in d:
                                w = list(y)
                                w[w.index(j)] = d[j][0]
                                w = tuple(sorted(w))
                                if w not in space:
                                    space[w] = len(space)
                                    todo.append(w)
            left -= set(space)
            img, rows = {}, []
            for x, c in space.items():
                for a, t in enumerate(steps):
                    for i in x:
                        if i in t:
                            y = list(x)
                            y[y.index(i)] = t[i][0]
                            rows.append((img.setdefault((a, tuple(sorted(y))), len(img)), c, t[i][1]))
            m = np.zeros((max(len(img), 1), len(space)))
            for r, c, v in rows:
                m[r, c] += v
            _, s, vt = np.linalg.svd(m)
            ker = vt[int((s > 1e-9).sum()):]
            have = np.array([self.cubic.get(x, 0.0) for x in space])
            absent += len(ker) == 0
            if len(ker) == 1:
                k = np.abs(ker[0])
                worst = max(worst, np.abs(k * have.max() / k.max() - have).max())
            res[len(space), len(ker), tuple(sorted(Counter(np.round(have, 4)).items()))] += 1
        return {"largest error": float(worst), "orbits without invariant": absent,
                "(monomials, invariants, C): orbits": {str(k): v for k, v in res.items()}}


def crossing():
    """<s s s s> of the twist field of a circle, sum over p of C_p^2 |block_p|^2 with the c = 1 block
    (16 q)^h [x (1 - x)]^(-1/8) / theta3(q), x = theta2^4 / theta3^4, C_p = base^(-(p_L^2 + p_R^2)).
    Returns the relative violation of G(x) = G(1 - x) for bases 2 (ours), 1.8 and 2.2."""
    import mpmath as mp

    def g(x, base, r=1.3):
        tau = mp.ellipk(1 - x) / mp.ellipk(x)
        q = mp.exp(-mp.pi * tau)
        s = mp.mpf(0)
        for n in range(-14, 15):
            for w in range(-14, 15, 2):
                e = (n / r + w * r / 2) ** 2 + (n / r - w * r / 2) ** 2  # p_L^2 + p_R^2 = 2 (h + hb)
                s += mp.mpf(base) ** (-2 * e) * (16 * q) ** (e / 2)
        return s / mp.jtheta(3, 0, q) ** 2

    x = mp.mpf("0.23")
    return {str(b): float(abs(g(x, b) / g(1 - x, b) - 1)) for b in (2, 1.8, 2.2)}


def a6():
    """The same rules and formula on A row 6 (0, 0) of Z3 x Z6, whose 470 terms are known."""
    import a2cubed_check_validate as va

    d = json.loads((ru.DATA / "z3xz6_check_fields.json").read_text())["A6"]
    out = {}
    for t in range(3):
        fl = ru.Fields(model=va.model(d["definition"], t, 0)[0])
        o = Odd(fl)
        c = Counter(round(o.coefficient([part(fl.f[i]) for i in x]), 6) for x in ru.cubic(fl))
        out[t] = {"fields": len(fl.f), "terms": sum(c.values()), "C": {str(k): v for k, v in c.items()}}
    return out


def main(row=28):
    row = int(row)
    fl = ru.Fields(row)
    c = Couplings(fl)
    res = {"difference with the exported fields": ru.check_export(fl, row), "fields": len(fl.f),
           "multiplets": len(set(c.mult)), "fields without any charge": sum(not any(f.charge) for f in fl.f),
           "crossing violation by base": crossing(), "A row 6 (torsion: terms)": a6(),
           "level": c.level(), "clebsch": c.clebsch(),
           "monomials": len(c.cubic), "C": {str(k): v for k, v in Counter(
               round(v, 6) for v in c.cubic.values()).items()}}
    rows = defaultdict(set)
    for t, v in c.cubic.items():
        rows[tuple(sorted(c.mult[i] for i in t))].add(round(float(v), 6))
    res["multiplet couplings"] = len(rows)
    roles = Counter()
    lst = []
    for m, v in sorted(rows.items()):
        ty = [c.type(i) + ("*" if c.hidden(i) > 1 else "") for i in m]
        ty, m2 = zip(*sorted(zip(ty, m, strict=True)), strict=True)
        roles[" ".join(ty), str(sorted(v))] += 1
        lst.append([" ".join(ty), [int(i) for i in m2], [list(fl.f[i].n) for i in m2], sorted(v)])
    res["by type (* = hidden doublet)"] = {" ".join(k): v for k, v in sorted(roles.items())}
    print(json.dumps(res, indent=1))
    for x in lst:
        if x[0].replace("*", "") not in ("1 1 1",):
            print(x)
    res["couplings [type, multiplets, sectors, C]"] = lst
    p = ru.DATA / "a2cubed_28_couplings.json"
    old = json.loads(p.read_text()) if p.exists() else {}
    old[f"content {row}"] = res
    p.write_text(json.dumps(old, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
