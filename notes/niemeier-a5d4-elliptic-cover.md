# Elliptic cover selection for the three marked oscillators

**Status: symbolic** for the Fourier labels, oscillator weights and
integer winding calculation. The sphere conclusion is a **heuristic**
free-field argument for the transported oscillator subspaces in the
orbifold of the Cartan-deformed parent. It uses the classical and
Gaussian decomposition of twist correlators in
[Dixon et al., DOI 10.1016/0550-3213(87)90676-6](https://doi.org/10.1016/0550-3213(87)90676-6)
and the elliptic cover of
[Radosevich and Voight, arXiv:2111.07504](https://arxiv.org/abs/2111.07504).

## The cover sees the full rotation of each oscillator

The three insertions have twists $g$, $g^2$, $g^3$ and product one.
The sixfold cover has ramification sums $5,4,3$ above the three
punctures. By Riemann–Hurwitz its Euler characteristic is
$6\cdot2-(5+4+3)=0$. It is a torus, with deck rotation
$u\mapsto\zeta u$ and $\zeta=\exp(2\pi i/6)$. The holomorphic
one-form is $du$ and has primitive sixth-order character.

The original left Cartan oscillator is a $g$ eigenvector. The order
of its eigenvalue can differ from the denominator of its excitation
energy. For example, a mode costing $1/3$ in the $g^2$ sector can
have either $\zeta$ or $\zeta^4$ as its full $g$ eigenvalue, since
both eigenvalues square to $\zeta^2$. The exact phase-frame
enumeration for the marked states gives

| Sector | Energy increment | Full $g$ exponent $m$ in $\zeta^m$ | Count |
|---|---:|---|---:|
| $g$ | $1/6$ | $1$ | 12 |
| $g^2$ | $1/3$ | $4$ | 12 |
| $g^3$ | $1/2$ | $1$ or $3$ | 4 or 8 |

The left excitations fill exactly the gap from the twist vacuum
to weight one in all three sectors. The right bosons are twist
vacua as well, with the right fermions supplying the remaining
weight. There is no momentum in a twist-fixed direction for
these external vacua, since that would cost additional weight.
The two right Ramond vertices and the right NS vertex can use
the sphere pictures with no extra right bosonic derivative.

## Why the oscillator tensor stays zero

With the fixed-direction momentum zero, a classical derivative
extends to a regular differential on the cover. Locally, if the
cover coordinate is $u$ and the base coordinate is $u^n$, a
nontrivial twist exponent $\eta$ lifts the ground-state behavior
of a derivative to $u^{n\eta-1}\,du$ with $n\eta\geq1$ an integer.
In a fixed direction, the possible simple pole would be sourced
by fixed momentum. Affine translations affect periods and phases
but disappear on differentiation. This reasoning uses only the
linear twist and the ground-state weights, both fixed under the
Cartan deformations.

In particular there is no classical derivative for the $m=4$
oscillator, because the holomorphic one-form has primitive
sixth-order character. In the Gaussian fluctuation, a derivative
of character $\zeta^m$ can contract with another only if their
characters multiply to one. The homogeneous monodromy and the
quadratic action are invariant under the full $g$ rotation.
The $m=4$ derivative would need a partner of exponent $2$.
Neither other leg has that exponent. The correlator vanishes
on each classical sector before summing its affine phases.

This rules out the cubic of the three marked Fock subspaces
throughout the parent Cartan family, including its second
derivative in that transport. Individual exponentials can obey
momentum conservation at second order, as in the
[five-point support count](niemeier-a5d4-marginal-ascents.md).
The condition here uses the marked oscillator after its exponential
terms are combined. Mixing a marked state with a different
massless state would define a different trilinear restriction.

## Geometric period classes at the diagonal cusp

Let $W$ be the winding lattice dual to the cusp momentum lattice,
and let $\theta$ be its row action. The deck translation lattice
has basis $1,\zeta$. A period $w\in W$ along $1$ must have period
$w\theta$ along $\zeta$. The relation $\zeta^2-\zeta+1=0$ forces
$w(\theta^2-\theta+1)=0$. Write $W_6$ for this rank-two kernel.

Use the cover generators $A(u)=\zeta u$ and
$B(u)=\zeta^2u+1$. The product $AB$ has order two.
The unit translation is $BA^{-2}$. For a fixed translation
$\ell_1$ on the order-six generator, the target monodromies
are therefore
$$\ell_2=\ell_1(1+\theta)+w,\qquad
\ell_3=-(\ell_1+\ell_2\theta)\theta^3.$$
The order-three and order-two geometric labels are classes
modulo $W(1-\theta^2)$ and $W(1-\theta^3)$ respectively.
They are valid finite-order monodromies because the two
corresponding finite-power sums of translations vanish.

At the diagonal cusp the exact integral kernels are
$$ W_6\cap W(1-\theta^2)=W_6,\qquad
W_6\cap W(1-\theta^3)=2W_6. $$
Hence changing periods leaves the order-three label unchanged
and realizes four order-two classes. Each class of periods
is invariant under inversion. An odd geometric period sum
with even weights would vanish in that class. For the cubic
with only one primitive ascent, which is nonzero at the
enhanced point, this calculation leaves open the gauge and
affine weights of opposite periods and the map from the
physical twisted states to geometric labels.

The Fourier, vacuum-weight and winding checks are in
`tests/test_niemeier_a5d4_ascents.py` and `tests/test_niemeier_a5d4_cusp.py`.
