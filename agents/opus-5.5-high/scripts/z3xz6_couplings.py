"""Cubic superpotential couplings of the Z3 x Z6 model A row 6 and its torsion/lift variants.

In the basis of z3xz6_check_spectrum.py the right movers of every massless field are one exponential
and the only true twist is the left involution nu (minus sign on N = E8(2), 8 directions, one fixed
point). Every charged massless field is then one of
  E0  n1 even, P_L = nu P_L                 |P>
  E1  n1 even, odd part o != 0, o^2 = 1     (|P> + phase |nu P>)/sqrt(2)
  T   n1 odd                                 sigma x exponential of the 14 charges.
Unit-norm three-point coefficient C (y = g_st C, g_st^2 = k_a g_a^2):
  E E E   (number of sign choices with sum(+-o) = 0) x 2^(-(number of E1)/2)
  T T E   (images of the E field) x (its norm) x 2^(-o^2)
The images enter with equal phases: theta acts on the correlator as a symmetry, leaves each field
invariant and exchanges the terms. 2^(-o^2) = <sigma V_o(1) sigma>, see `factorisation`.
Modes: `controls` (level, Clebsch-Gordan, factorisation, N = 4), `table T L`, `vevs`,
`all` (nine variants).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE MODE ... [--save]
"""

import itertools
import json
import sys
from collections import Counter, defaultdict

import numpy as np
import z3xz6_check_content as ct
import z3xz6_check_fields as zf
import z3xz6_check_orders as od
import z3xz6_check_spectrum as z
from scipy.optimize import linprog

G24 = np.kron(np.eye(4), z.C)
OUT = z.HERE / "data/z3xz6_couplings.json"
NAMES = {
    (0, 1, 1, 1): "Q", (1, 0, 0, -4): "u", (1, 0, 0, 2): "d", (0, 1, 0, -2): "dbar",
    (0, 0, 1, -3): "L", (0, 0, 1, 3): "Hu", (0, 0, 0, 6): "e", (0, 0, 0, -6): "ebar",
    (0, 0, 0, 0): "1", (1, 0, 0, -1): "f3", (0, 1, 0, 1): "f3bar", (0, 0, 1, 0): "f2",
    (0, 0, 0, 3): "f1", (0, 0, 0, -3): "f1bar", (0, 0, 2, 0): "W3",
}  # fmt: skip


def dump(x, **k):
    return json.dumps(x, default=lambda a: a.item(), **k)


def odd_part(v):
    return np.array(v, float) / (12 * z.U)


def norm2(o):
    return float(o @ G24 @ o)


def coefficient(parts):
    """|C| for [(twisted by nu, odd part)] of three unit-norm fields; 0 if a rule fails."""
    tw = sum(t for t, _ in parts)
    o = [p for t, p in parts if not t and np.abs(p).max() > 1e-9]
    assert tw in (0, 2)
    if tw == 0:
        n = sum(
            np.abs(np.tensordot(s, o, 1)).max() < 1e-9
            for s in itertools.product((1, -1), repeat=len(o))
        ) if o else 1
        return n * 2 ** (-len(o) / 2)
    return np.sqrt(2) * 2 ** (-norm2(o[0])) if o else 1.0


class Couplings:
    def __init__(self, torsion=0, lift=0, name="A6"):
        ct.CHOICE[name] = (torsion, lift)
        self.F = zf.Fields(name)
        self.f = self.F.f
        assert self.F.m.copies == 1
        self.part = [(x.n[0] % 2, odd_part(x.odd)) for x in self.f]
        assert {round(norm2(p), 6) for _, p in self.part} <= {0.0, 1.0}
        self.up = od.lowering(self.F)
        self.mult = self.multiplets()
        self.cubic = self.find()

    def multiplets(self):
        """Smallest id of the component's multiplet of the whole non-abelian group."""
        lab = list(range(len(self.f)))
        go = True
        while go:
            go = False
            for t in self.up:
                for i, j in t.items():
                    m = min(lab[i], lab[j])
                    go |= lab[i] != lab[j]
                    lab[i] = lab[j] = m
        return lab

    def find(self):
        by = defaultdict(list)
        for i, x in enumerate(self.f):
            by[x.charge].append(i)
        q = np.array([x.charge for x in self.f])
        out = {}
        for i in range(len(q)):
            for j in range(i, len(q)):
                for k in by.get(tuple((-q[i] - q[j]).tolist()), ()):
                    if k >= j and self.F.allowed((i, j, k)):
                        out[i, j, k] = coefficient([self.part[a] for a in (i, j, k)])
        return out

    def type(self, m):
        """Name of the Standard Model type of multiplet m (highest weight), hidden SU(2) aside."""
        lab = max((self.f[i].lab for i in range(len(self.f)) if self.mult[i] == m),
                  key=lambda w: (w[0] + w[1], w[2], w[0]) if min(w[:3]) >= 0 else (-1, 0, 0))
        return NAMES.get(lab, str(lab))

    def by_multiplet(self):
        out = defaultdict(set)
        for t, c in self.cubic.items():
            out[tuple(sorted(self.mult[i] for i in t))].add(round(c, 6))
        return out

    # ---------------------------------------------------------------- controls

    def level(self):
        """a. vector x field x conjugate field: C sqrt(k) = the matrix element of the group."""
        vec, det = [], []
        z.Model.spectrum(self.F.m, det)
        nu = z.lattice(self.F.m.case)[3]
        for n, pl, _, r, _ in det:
            if abs(r[0] - 1) < 1e-9:
                assert n == (0, 0)
                ch = tuple(np.round(pl + pl @ nu).astype(int).tolist())
                vec.append((ch, (pl - pl @ nu) / (2 * z.U)))
        vec = {c: o for c, o in vec}
        q18 = {c: ct.embed([c])[0] for c in vec}
        index = defaultdict(list)
        for i, x in enumerate(self.f):
            index[x.charge, x.n].append(i)
        stat, worst, hits = Counter(), 0.0, 0
        for a, o in vec.items():
            k = round(2 / (q18[a] @ q18[a]))
            for i, x in enumerate(self.f):
                e = tuple(s + t for s, t in zip(x.charge, a, strict=True))
                # string of weights through x: E_a |j, m> = sqrt((j - m)(j + m + 1))
                fam = {s for s in range(-3, 4) if self.partner(index, x, a, s)}
                p = next(s for s in range(4) if -s - 1 not in fam)
                r = next(s for s in range(4) if s + 1 not in fam)
                want = np.sqrt(r * (p + 1)) / np.sqrt(k)
                got = 0.0
                for j in index.get((e, x.n), ()):
                    y = self.f[j]
                    if (y.r == x.r).all() and (y.pr == x.pr).all():
                        got += coefficient([(0, o), self.part[i], self.part[j]]) ** 2
                worst = max(worst, abs(np.sqrt(got) - want))
                stat[k, x.n[0] % 2, round(np.sqrt(got), 6)] += 1
                hits += got > 0
        return {
            "vectors": len(vec), "non-zero matrix elements": hits, "largest error": worst,
            "(level, nu-twisted, |C|): number": {str(k): v for k, v in sorted(stat.items())},
        }  # fmt: skip

    def partner(self, index, x, a, s):
        e = tuple(u + s * t for u, t in zip(x.charge, a, strict=True))
        return any(
            (self.f[j].r == x.r).all() and (self.f[j].pr == x.pr).all()
            for j in index.get((e, x.n), ())
        )

    def clebsch(self):
        """b. in every orbit of monomials the moduli |C| are those of a group invariant."""
        left, res, worst = set(self.cubic), Counter(), 0.0
        steps = []
        for t in self.up:  # matrix element of each step: sqrt(2) inside a spin 1
            d = {j: i for i, j in t.items()}
            steps.append({i: (j, np.sqrt(2) if j in t or i in d else 1.0) for i, j in t.items()})
        down = [{j: (i, w) for i, (j, w) in t.items()} for t in steps]
        while left:
            todo = [left.pop()]
            space = {todo[0]: 0}
            while todo:
                x = todo.pop()
                for t, d in itertools.chain(zip(steps, down, strict=True),
                                            zip(down, steps, strict=True)):
                    for i in x:
                        if i in t:
                            y = list(x)
                            y[y.index(i)] = t[i][0]
                            for j in y:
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
                            r = img.setdefault((a, tuple(sorted(y))), len(img))
                            rows.append((r, c, t[i][1]))
            m = np.zeros((max(len(img), 1), len(space)))
            for r, c, v in rows:
                m[r, c] += v
            _, s, vt = np.linalg.svd(m)
            ker = vt[int((s > 1e-9).sum()):]
            have = np.array([self.cubic.get(x, 0.0) for x in space])
            if len(ker) == 1:
                k = np.abs(ker[0])
                k *= have.max() / k.max()
                worst = max(worst, np.abs(k - have).max())
            res[len(space), len(ker), tuple(sorted(Counter(np.round(have, 4)).items()))] += 1
        orbits = {str(k): v for k, v in res.items()}
        return {"largest error": float(worst), "(monomials, invariants, |C|): orbits": orbits}


def factorisation():
    """c. <sigma V_o(1) V_-o(x) sigma> of twisted bosons, from the mode sum, for o^2 = p.
    log F = p sum_{r = 1/2, 3/2, ..} x^r / r x 1 + const; normal ordering on the plane fixes the
    constant 4^(-p): check F (1 - x)^p -> 1 at x -> 1 (identity channel with coefficient 1)."""
    out = {}
    for p in (0.5, 1.0, 2.0):
        val = []
        for eps in (1e-4, 1e-6, 1e-8):
            x = 1 - eps
            # sum_{n >= 0} 2 x^(n + 1/2) / (2n + 1) = log((1 + sqrt x)/(1 - sqrt x))
            s = np.log((1 + np.sqrt(x)) / (-np.expm1(np.log(x) / 2)))
            val.append(float(4 ** (-p) * np.exp(p * s) * eps**p))
        n = np.arange(200000)
        x = 0.9
        series = float((2 * x ** (n + 0.5) / (2 * n + 1)).sum())
        closed = float(np.log((1 + np.sqrt(x)) / (1 - np.sqrt(x))))
        out[p] = {"F(1-x)^p at 1-x = 1e-4, 1e-6, 1e-8": val, "one-point": 2 ** (-p),
                  "mode sum - closed form at x = 0.9": series - closed}  # fmt: skip
    return out


def n4():
    """W = sqrt(2) g f_abc A B C of N = 4 SU(3) (level 1): |coefficient| of roots summing to zero in
    unit-norm fields, and of Cartan x root x -root (must be |root . e|)."""
    e = np.zeros((3, 3, 3, 3))
    for i, j in itertools.product(range(3), repeat=2):
        e[i, j, i, j] = 1 / np.sqrt(2)  # tr(T T^dagger) = 1/2

    def w(a, b, c):
        return abs(np.sqrt(2) * -2j * np.trace(a @ (b @ c - c @ b)))

    h = np.diag([1, -1, 0]) / 2
    return {"three roots, y/g": w(e[0, 1], e[1, 2], e[2, 0]),
            "Cartan (along the root), y/g; expected sqrt(2)": w(h, e[0, 1], e[1, 0])}  # fmt: skip


ROLE = {
    ("Hu", "Q", "u"): "top: Q u Hu", ("L", "Q", "d"): "bottom or lepton number: Q d L",
    ("L", "L", "e"): "tau or lepton number: L L e", ("d", "d", "u"): "baryon number: u d d",
}  # fmt: skip


def table(t, lift, full=True):
    c = Couplings(t, lift)
    f = c.f
    rows, count, sect = [], defaultdict(Counter), defaultdict(Counter)
    for m, v in sorted(c.by_multiplet().items()):
        ty = tuple(sorted(c.type(i) for i in m))
        role = ROLE.get(ty, " ".join(ty))
        s = [f[i].n for i in m]
        nt = sum(any(a) for a in s)
        kind = "untwisted" if nt == 0 else (
            "theta only" if all(a[1] == 0 for a in s) else
            "phi only" if all(a[0] == 0 for a in s) else "mixed")
        tw = "nu" if any(a[0] % 2 for a in s) else "no nu"
        for x in v:
            count[role][x] += 1
        sect[f"{kind}, {tw}"][str(sorted(v))] += 1
        rows.append([role, list(m), [list(a) for a in s], sorted(map(float, v))])
    types = Counter(c.type(m) for m in set(c.mult))
    out = {
        "torsion, lift": [t, lift], "fields": len(f), "multiplets": dict(sorted(types.items())),
        "neutral chiral fields": neutral(c), "monomials": len(c.cubic),
        "multiplet couplings": len(rows), "|C| of monomials": dict(
            Counter(str(round(v, 6)) for v in c.cubic.values())),
        "zero coefficients": sum(v < 1e-9 for v in c.cubic.values()),
        "not invariant under the non-abelian group": sum(
            not od.invariant(c.F, m) for m in c.cubic),
        "by sector": {k: dict(v) for k, v in sorted(sect.items())},
        "by role {|C|: number}": {k: {str(a): b for a, b in v.items()}
                                  for k, v in sorted(count.items())},
    }  # fmt: skip
    if full:
        out["couplings [role, multiplets, sectors, |C|]"] = rows
    return out, c


def neutral(c):
    """Neutral left-handed fermions beyond gravitino, dilatino and the 14 Cartan gauginos."""
    _, ne = c.F.m.spectrum()
    return sum(x for v in ne.values() for (k, r), x in v.items()
               if k != "spacetime" and r[0] == -0.5) - 14  # fmt: skip


def controls(t=0, lift=0):
    c = Couplings(t, lift)
    return {"torsion, lift": [t, lift], "a. level": c.level(), "b. Clebsch-Gordan": c.clebsch()}


def vevs(t, lift):
    """Fayet-Iliopoulos scale: least sum of n = 48 pi^2 alpha' |phi|^2 over the Standard Model
    singlets with sum n q = -Tr q on the 14 Cartan charges (linear program; the off-diagonal
    D terms of the hidden SU(2) are not imposed, F terms neither); and the mass terms of cubic
    order {pair: {|C|: number of (pair, singlet) couplings}}."""
    c = Couplings(t, lift)
    s = od.true_singlets(c.F)
    q = np.array([x.q18 for x in c.f])
    p = np.linalg.svd(q)[2][: np.linalg.matrix_rank(q, tol=1e-6)]
    r = linprog(np.ones(len(s)), A_eq=p @ q[s].T, b_eq=-p @ q.sum(0), bounds=[(0, None)] * len(s))
    rows, one = defaultdict(set), set(s)
    for m, v in c.cubic.items():
        o = [c.mult[i] for i in m if i not in one]
        if len(o) == 2:
            on = tuple(i for i in m if i in one)
            rows[" ".join(sorted(c.type(i) for i in o))].add((*sorted(o), on, round(v, 6)))
    return {
        "torsion, lift": [t, lift], "singlets": len(s), "least sum n": r.fun,
        "example {field: n}": {s[i]: round(x, 6) for i, x in enumerate(r.x) if x > 1e-9},
        "cubic mass terms": {k: dict(Counter(str(x[-1]) for x in v)) for k, v in rows.items()},
    }  # fmt: skip


def main(mode, *arg):
    save = "--save" in arg
    arg = [int(a) for a in arg if a != "--save"]
    old = json.loads(OUT.read_text()) if OUT.exists() else {}
    if mode == "controls":
        r = {"c. factorisation": factorisation(), "N = 4": n4(),
             "models": [controls(0, 0), controls(1, 2)]}  # fmt: skip
        print(dump(r, indent=1))
        old["controls"] = r
    elif mode == "table":
        r, _ = table(*arg)
        for x in r["couplings [role, multiplets, sectors, |C|]"]:
            if x[0] in ROLE.values() or "W3" in x[0]:
                print(x)
        print(dump({k: v for k, v in r.items() if "couplings [" not in k}, indent=1))
        old["variant " + " ".join(map(str, arg))] = r
    elif mode == "vevs":
        old["vevs"] = [vevs(0, 0), vevs(1, 2)]
        print(dump(old["vevs"], indent=1))
    elif mode == "all":
        old["nine variants"] = []
        for t, lift in itertools.product(range(3), repeat=2):
            r, _ = table(t, lift, False)
            print(dump(r), flush=True)
            old["nine variants"].append(r)
    if save:
        OUT.write_text(dump(old, separators=(",", ":")) + "\n", encoding="utf8")


if __name__ == "__main__":
    main(*sys.argv[1:])
