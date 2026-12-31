"""Controls for reports/core-review37.md (Lemma 2 of core-final @ 1689204f).

1. Step C: conservation of the stretch, the change of densities, f and r^2 f quadratic.
2. Step F: what commutation outside the cone says for weights (h, b): exp(2 pi i (h - b)) = 1,
   not sin 2 pi (h - b) = 0; and the cross terms of a field with several left weights.
(The growth of the joining with the energy is checked in core-exists3, not here.)
"""
import mpmath as mp
import sympy as sp

# ---------------------------------------------------------------- 1. step C
t, s, r, a, b, c = sp.symbols("t sigma r a b c", real=True)
h, j, g, k, Vt, Vs = (sp.Function(n)(t, s) for n in ("h", "j", "g", "k", "Vt", "Vs"))
law = {sp.diff(h, t): -sp.diff(j, s), sp.diff(g, t): -sp.diff(k, s)}
div = sp.diff(t * h - s * g + Vt, t) + sp.diff(t * j - s * k + Vs, s)
div = sp.expand(div.subs(law))
print("1a stretch conserved <=> 0 =", div)
h2, j2 = h + sp.diff(Vs, s), j - sp.diff(Vs, t)
g2, k2 = g + sp.diff(Vt, s), k - sp.diff(Vt, t)
e1 = sp.simplify((sp.diff(h2, t) + sp.diff(j2, s)).subs(law))
e2 = sp.simplify((sp.diff(g2, t) + sp.diff(k2, s)).subs(law))
e3 = sp.simplify(k2 - h2 + div)
print("1b new laws and k' - h' :", e1, e2, e3)
assert (e1, e2, e3) == (0, 0, 0)
f = a + b * r + c * r**2
rest = sp.Poly(sp.diff(r**2 * f, r, 3), r).coeffs()
print("1c (r^2 f)''' = 0 leaves", sp.solve(rest, [b, c], dict=True))
# without the stretch: f_h and f_g quadratic, no relation between them; f_h = r^2 f_j
print("1d without V: f_h = a + b r + c r^2 with f_h/r^2 locally finite -> a = b = 0, c free")


# ---------------------------------------------------------------- 2. step F
def two_point(hh, bb, xm, xp):
    """Positive two-point function: int p^(2h-1) q^(2b-1) exp(i p xm - i q xp)."""
    def leg(w, x, sign):
        return 1 if w == 0 else mp.gamma(2 * w) * mp.power(-sign * 1j * mp.mpf(x), -2 * w)
    return leg(hh, xm, 1) * leg(bb, xp, -1)


print("2a ratio <K(0)K+(x)> / <K+(x)K(0)> outside the cone, equal positive measures")
for hh, bb in ((1, 1), (2, 1), (1.5, 1), (1, 0.75), (0.5, 0)):
    x = (mp.mpf("0.7"), mp.mpf("1.9"))
    q = two_point(hh, bb, -x[0], -x[1]) / two_point(hh, bb, *x)
    print(f"   h-b = {hh - bb:5}: ratio {mp.nstr(mp.chop(q), 6):>14}   sin 2pi(h-b) = "
          f"{mp.nstr(mp.chop(mp.sin(2 * mp.pi * (hh - bb))), 4)}")

# cross terms: K = d_sigma A, A of weights (h, b): pieces (h+1, b) and (h, b+1) are not orthogonal
xm, xp, H, B = sp.symbols("x_- x_+ h b", positive=True)
A2 = xm ** (-2 * H) * xp ** (-2 * B)


def D(F):
    return sp.diff(F, xm) + sp.diff(F, xp)


print("2b <dA dA> / <A A> =", sp.expand(sp.simplify(-D(D(A2)) / A2)))

