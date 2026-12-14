# A rank-twelve Yukawa along the diagonal six-radius boost

**Status: symbolic** for the projected vertices, neutrality, and
disjoint column support at the enhanced point. The nonzero correlator
and continuation are a **heuristic** free-field argument in the
perturbative Cartan orbifold. The parameter is the common boost
of the [diagonal cusp](niemeier-a5d4-diagonal-cusp.md).

## Which states can be followed

Keep the twelve marked $g$ ascents of energy $1/6$. In the middle
factor keep the projected $g^2$ modes of energy $1/3$. In the
last factor take phase-frame exponentials of $g^3$ that occur
in a conserving triple with the marked first factor. The
[elliptic selection](niemeier-a5d4-elliptic-cover.md) shows that the
projection of this last factor onto its oscillator states contributes
zero. The nonzero part of the tensor uses the fixed-momentum
part of the order-two leg.

Both oscillator factors have zero momentum in their twist-fixed
directions. The $g$ sector has no right fixed direction and the
left moving subspace has the same nontrivial rotation. In $g^2$
the oscillator uses the full gap of $1/3$ above the left vacuum,
so no fixed left momentum remains. The right bosonic factor is
the twist vacuum in both sectors.

The only moving left directions fixed by $g^3$ are the right
$A_2$ image in the first three coordinates of the third $A_5$.
Every contributing last-factor exponential has zero momentum
in those three phase coordinates. Each simple root step of
that triple would raise its left norm squared from two to
four. Hence the current zero modes of the triple annihilate
it, including the two Cartan directions after changing the
basis back. All the indicated last-factor states can therefore
be transported as superpositions with zero momentum along
the boosted fixed directions. The geometric boost preserves
the right bosonic vacuum in this sector as well.

## A nonzero minor at the starting point

For each fixed pair consisting of a middle oscillator and a
last-factor exponential, at most one term conserves both
phase momenta. Exactly 24 pairs have such a term. Each of the
twelve first-factor rows has two of these columns, and the
column supports are disjoint between rows. There is no sum of
terms within any supported entry, so the phase-frame
free-exponential correlator gives a nonzero number. Taking
one column per row gives a diagonal $12$ by $12$ minor with
nonzero determinant. The first-factor dimension bounds the
rank above by twelve.

Replacing each last-factor state by its projection onto the
no-oscillator Fock subspace gives the same tensor at the
starting point. An oscillator in this sector would consume
the entire gap $1/2$. Its complement instead has fixed
left momentum of squared norm one. The two middle and last
exponential terms of the all-oscillator calculation can
cancel, whereas a single last-factor exponential selects one
term. See [the enhanced-point calculation](niemeier-a5d4-yukawa.md).

## What survives at finite radius

The neutral states can be transported in the orbifold of the
deformed parent by following the twisted Fock spaces with the
same underlying lattice and lift. Their weights and projection
are unchanged. For compact radii the free-field sphere
correlator is real analytic in the boost parameter: the
classical sums have Gaussian suppression from the positive
bosonic quadratic form, uniform in a neighborhood of each
finite point. The homogeneous fluctuation correlators and
normalizations vary analytically with the compact boson
metric. This uses the free-field construction of
[Dixon et al., DOI 10.1016/0550-3213(87)90676-6](https://doi.org/10.1016/0550-3213(87)90676-6).

The determinant of the transported minor is nonzero at the
enhanced point. A real analytic function of one variable with
that property can have only isolated zeros on the finite
boost line. Thus the rank is twelve at generic finite radius,
including arbitrarily large finite radii. The argument does
not fix the zeros of that minor, its asymptotic magnitude,
or the correlator in the strict decompactification limit.
Those quantities still depend on the projected affine weights
of the [elliptic winding classes](niemeier-a5d4-cusp-wilson.md).

Reproduce the exact support and neutrality checks in
`tests/test_niemeier_a5d4_ascents.py`.
