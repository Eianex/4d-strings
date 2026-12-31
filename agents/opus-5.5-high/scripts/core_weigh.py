"""Exact controls for reports/core-weigh.md (what is left of the assumption (W)).

1. With the local field V of the stretch, pressure = energy after an improvement, and the
   stretch density becomes t h - s g plus a total derivative. No weight is used.
2. The tensor made of second derivatives of one field obeys both laws: this is what a family
   with infinitely many weights could hide.
3. w^3 (log w)^n has a commutator at x != 0 for n = 1, 2, 3, and none for n = 0.
4. The turn about the point i acts on a finite family as i L0 + L1/2, similar to i L0; a
   symmetric operator with a Jordan block forces the norm of the lower field to vanish.
"""

import sympy as sp

t, s = sp.symbols("t s", real=True)


def improvement():
    h, j, g, k, vt, vs = (sp.Function(n)(t, s) for n in ("h", "j", "g", "k", "Vt", "Vs"))
    law_e = sp.diff(h, t) + sp.diff(j, s)
    law_p = sp.diff(g, t) + sp.diff(k, s)
    law_d = sp.diff(t * h - s * g + vt, t) + sp.diff(t * j - s * k + vs, s)
    trace = h - k + sp.diff(vt, t) + sp.diff(vs, s)
    assert sp.expand(law_d - t * law_e + s * law_p - trace) == 0
    h2, j2 = h + sp.diff(vs, s), j - sp.diff(vs, t)
    g2, k2 = g + sp.diff(vt, s), k - sp.diff(vt, t)
    assert sp.expand(h2 - k2 - trace) == 0
    assert sp.expand(sp.diff(h2, t) + sp.diff(j2, s) - law_e) == 0
    assert sp.expand(sp.diff(g2, t) + sp.diff(k2, s) - law_p) == 0
    old, new = t * h - s * g + vt, t * h2 - s * g2
    assert sp.expand(old - new - sp.diff(s * vt - t * vs, s)) == 0


def hidden():
    c = sp.Function("c")(t, s)
    j, h, g = sp.diff(c, t, 2), -sp.diff(c, t, s), sp.diff(c, s, 2)
    assert sp.expand(sp.diff(h, t) + sp.diff(j, s)) == 0
    assert sp.expand(sp.diff(g, t) + sp.diff(h, s)) == 0


def logs():
    a, x = sp.symbols("a x", positive=True)
    # int_0^oo w^a sin(w x) dw = Gamma(a+1) cos(pi a/2) / x^(a+1), continued in a
    f = sp.gamma(a + 1) * sp.cos(sp.pi * a / 2) * x ** (-a - 1)
    return [sp.simplify(sp.expand_log(sp.diff(f, a, n).subs(a, 3)) * x**4) for n in range(4)]


def turn():
    # family K, E K, E^2 K of weights w, w-1, w-2, with [L0, E] = -E
    w = sp.symbols("w", real=True)
    l0, e = sp.diag(w, w - 1, w - 2), sp.Matrix([[0, 0, 0], [1, 0, 0], [0, 1, 0]])
    assert sp.simplify(l0 * e - e * l0 + e) == sp.zeros(3)
    c = -sp.I / 2
    m = (c * e).exp() * (sp.I * l0) * (-c * e).exp()
    assert sp.simplify(m - sp.I * l0 - e / 2) == sp.zeros(3)
    # Jordan block, Gram matrix G hermitian: G M = M^dagger G
    p, q, r, u = sp.symbols("p q r u", real=True)
    gram = sp.Matrix([[p, q + sp.I * r], [q - sp.I * r, u]])
    jordan = sp.Matrix([[w, 1], [0, w]])
    eqs = list(gram * jordan - jordan.T * gram)
    parts = [f(e0) for e0 in map(sp.expand, eqs) for f in (sp.re, sp.im)]
    return sp.solve(parts, [p, r], dict=True)


if __name__ == "__main__":
    improvement()
    hidden()
    print("improvement and hidden tensor: exact")
    print("x^4 * commutator of w^3 log^n w, n = 0..3:", logs())
    print("turn about i: exact; norm of the lower field:", turn())
