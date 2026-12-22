"""A direction with quark and charged-lepton Yukawas that is flat to all orders (R6019).

`find`: nine family antitriplets, the plane-3 weak adjoint and a charged theta^3 singlet on.
`Discrete`: the group left unbroken by the vevs, from u(1)^12, the family Cartan weights, the
Z3 R-charge of R6018 and the twist. It is Z^14 + Z3 + Z6 modulo the vectors of the fields on
(Smith form). A term with the fields X off is allowed only if class(X) = class(W).
Flatness: if class(W) is not 0, W vanishes on the vevs to all orders and only neutral fields in the
class of W can get F-terms. `masses` checks that those fields are massive among themselves and
the class-0 fields, so the F-terms are absorbed by a small shift (implicit function theorem).
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_lepton_vacuum.py [--all-shifts]
"""

import itertools
import sys
from collections import Counter

import e6_aligned_vacuum as av
import e6_all_orders as ao
import e6_degree7 as d7
import e6_yukawa_vacuum as yv
import exotics as ex
import numpy as np
import sympy as sp
from sympy.matrices.normalforms import smith_normal_decomp

from strings4d import e6_three_three_one as m


class Discrete:
    """Classes in the character group left by the fields on; ``order`` 0 is an unbroken U(1)."""

    def __init__(self, prog, on):
        self.prog, mo = prog, prog.model
        rows = [self.vec(mo.fs[mo.name[n]], g) for n, g in on]
        rows += [[0] * 14 + [3, 0], [0] * 14 + [0, 6]]
        d, _, v = smith_normal_decomp(sp.Matrix(rows), domain=sp.ZZ)     # d = u rows v
        self.v = np.array(v).astype(int)
        div = [abs(int(d[i, i])) if i < d.shape[0] else 0 for i in range(16)]
        self.keep = [(i, x) for i, x in enumerate(div) if x != 1]
        self.order = [x for _, x in self.keep]
        self.w = self.reduce([0] * 14 + [1, 0])

    def vec(self, f, g=None):
        w = av.weight(f, () if g is None else (g,), self.prog.model.f) if (
            f.dim == 1 or g is not None) else [*map(float, f.qi), 0., 0.]
        assert np.allclose(w, np.round(w))
        return [round(x) for x in w] + [ao.field_r(self.prog, f), f.tw]

    def reduce(self, e):
        c = np.array(e) @ self.v
        return tuple(int(c[i]) % x if x else int(c[i]) for i, x in self.keep)

    def add(self, *cs):
        return tuple(sum(x) % o if o else sum(x) for x, o in zip(zip(*cs, strict=True), self.order,
                                                                 strict=True))

    def neutral(self):
        """[(field, direction, class)] of every neutral component (diagonal adjoints)."""
        neu, mo = self.prog.neu, self.prog.model
        for a, i in enumerate(neu.gen):
            f = mo.fs[i]
            col = np.nonzero(neu.emb[:, a][int(mo.off[i]):int(mo.off[i]) + f.dim])[0]
            if f.dim == 9:
                p, q = divmod(int(col[0]), 3)
                e = self.vec(f)
                if p != q:                                       # off-diagonal family adjoint
                    x = [0, 0, 0]
                    x[p], x[q] = 1, -1
                    e[12], e[13] = x[0] - x[1], x[1] - x[2]
                    yield f.name, (p, q), self.reduce(e)
                    x = [-y for y in x]
                    e[12], e[13] = x[0] - x[1], x[1] - x[2]
                    yield f.name, (q, p), self.reduce(e)
                    continue
                yield f.name, None, self.reduce(e)
            else:
                g = int(col[0]) if f.dim == 3 else None
                yield f.name, g, self.reduce(self.vec(f, g))


def find(prog):
    """A solution with nine family antitriplets, group SM x U(1)' and class(W) not 0, or None."""
    aw = [n for n in prog.cats["Aw"] if n.startswith("A0")]
    seen = set()
    for s in [f.name for f in prog.model.fs if f.name[:2] == "S3" and any(f.q)]:
        if s in seen:
            continue
        on = prog.solve([[s], aw], min_family=9)
        if not isinstance(on, list):
            continue
        seen |= {n for n, _ in on}
        if prog.exact(on)[1] == 1 and any(Discrete(prog, on).w):
            return on
    return None


def masses(prog, vev, names):
    """Rank of the block (fields ``names``) x (all neutral) of the degree-6 Hessian."""
    neu, mo = prog.neu, prog.model
    phi = np.zeros(mo.n, complex)
    for i, v in vev.items():
        phi[int(mo.off[i]):int(mo.off[i]) + mo.fs[i].dim] = np.ravel(v)
    g, h = neu.f_terms(neu.emb.conj().T @ phi)
    rows = [a for a, i in enumerate(neu.gen) if mo.fs[i].name in names]
    s = np.linalg.svd(h[rows], compute_uv=False)
    return abs(g).max(), len(rows), int((s > 1e-9).sum()), float(s.min())


def udd(prog, vev, degs=(7, 8)):
    """{degree: number of (u, d, d) triples with a nonzero term}."""
    mo, out = prog.model, {}
    role = {n: r for r, ns in mo.kinds().items() for n in ns}
    for n in degs:
        hit = set()
        for c in d7.multisets(prog, vev, n, 3):
            off = tuple(sorted(mo.fs[i].name for i in c[-3:]))
            if sorted(role.get(x, x) for x in off) != ["C_d", "C_d", "C_u"] or off in hit:
                continue
            for t in ex.contractions(mo.fs, c):
                free = tuple(s for s, i in enumerate(t.slots) if i not in vev)
                if abs(ex.evaluate(t, [vev.get(i) for i in t.slots], free)).max() > 1e-9:
                    hit.add(off)
        out[n] = len(hit)
    return out


def lepton_rank(prog, cpl, higgs):
    """Rank of L x e with the Higgs along the doublets ``higgs`` = {W_d field: amplitude}."""
    ds, us = prog.model.kinds()["W_d"], prog.model.kinds()["W_u"]
    y = np.zeros((len(ds), len(us)))
    for names, (_, _, v) in cpl.get(("W_d", "W_d", "W_u"), {}).items():
        u = next(n for n in names if n in us)
        a, b = [n for n in names if n in ds]
        c = np.abs(v).max()                     # epsilon in the weak index: L_a H_b - L_b H_a
        y[ds.index(a), us.index(u)] += c * higgs.get(b, 0)
        y[ds.index(b), us.index(u)] -= c * higgs.get(a, 0)
    return int(np.linalg.matrix_rank(y, tol=1e-9))


def analyse(key):
    prog = yv.Program(key)
    mo, kinds = prog.model, prog.model.kinds()
    print("\n==", key, flush=True)
    on = find(prog)
    if on is None:
        print("  no direction of this kind")
        return
    sq, nu1 = prog.exact(on)
    print("  on:", " ".join(f"{n}" + ("" if g is None else f":{g}") for n, g in on))
    q = Discrete(prog, on)
    print("  |vev|^2:", sorted(set(sq.values())), "U(1) left besides hypercharge:", nu1, "orders:",
          dict(Counter(q.order)), "class of W:", q.w)
    zero = q.reduce([0] * 16)
    neutral = list(q.neutral())
    assert all(c == zero for n, g, c in neutral if (n, g) in on)
    ones = {n for n, _, c in neutral if c == q.w}
    vev = prog.vevs(on, sq, np.random.default_rng(2))
    g, size, rank, low = masses(prog, vev, ones)
    print(f"  neutral fields in the class of W: {sorted(ones)}; F to degree 6: {g:.1g};"
          f" mass rank {rank} of {size} (smallest {low:.3g})")
    bad, _ = d7.f_terms(prog, vev, 7)
    print("  degree-7 F-terms on:", sorted(set().union(*bad.values())) if bad else [], flush=True)

    def allowed(*fs):
        return q.add(*[q.reduce(q.vec(mo.fs[mo.name[n]])) for n in fs]) == q.w

    print("  mass terms allowed to all orders: mu", sum(
        allowed(a, b) for a in kinds["W_u"] for b in kinds["W_d"]), "charge one", sum(
        allowed(a, b) for a in kinds["S+"] for b in kinds["S-"]), "octets", sum(
        allowed(a, b) for a, b in itertools.combinations_with_replacement(kinds["A_c"], 2)),
        "weak adjoints", sum(allowed(a, b) for a, b in itertools.combinations_with_replacement(
            kinds["A_w"], 2)))
    cpl = yv.couplings(prog, vev)
    for r in (("W_d", "W_d", "W_u"), ("C_u", "T3", "W_u"), ("C_d", "T3", "W_d"),
              ("C_d", "C_d", "C_u")):
        x = cpl.get(r, {})
        print("  ", r, "to degree 6:", len(x), dict(Counter(d for d, _, _ in x.values())))
    print("   u d d triples at degree 7, 8:", udd(prog, vev), flush=True)
    light = yv.light_q(prog, yv.mass_matrix(prog, vev)[0])
    rng = np.random.default_rng(7)
    for up in (True, False):
        ws = kinds["W_u" if up else "W_d"]
        hs = [{w: float(w == x) for w in ws} for x in ws] + [{w: rng.normal() for w in ws}]
        print("  ", "up" if up else "down", "rank, one doublet at a time / generic:",
              [int(np.linalg.matrix_rank(light @ yv.yukawa(prog, cpl, x, up), tol=1e-9))
               for x in hs])
    ws = kinds["W_d"]
    print("   charged-lepton rank, one doublet at a time / generic:",
          [lepton_rank(prog, cpl, {x: 1.}) for x in ws],
          lepton_rank(prog, cpl, {w: rng.normal() for w in ws}), flush=True)


def main(all_shifts=False):
    for key in (m.load() if all_shifts else [ex.CANON]):
        analyse(key)


if __name__ == "__main__":
    main("--all-shifts" in sys.argv)
