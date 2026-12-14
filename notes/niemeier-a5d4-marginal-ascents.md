# Cartan deformations and the diagonal three-ascents zero

**Status: symbolic** for the finite charge calculation, **literature** for
the Narain deformation space, and **heuristic** for the conformal
perturbation interpretation. The calculation uses the repository
conventions. See [the enhanced-point cubic](niemeier-a5d4-yukawa.md)
for the projected vertex basis.

At the enhanced point, the distinguished sets consist of twelve
one-oscillator states in each of the sectors $k=1,2,3$. Their
three-oscillator cubic has two equal-magnitude terms of opposite sign.
This calculation asks whether an infinitesimal deformation of the parent
torus that commutes with the orbifold can change that cubic.

## Twenty invariant deformations

The real characteristic polynomials of the compact Cartan rotations are
given by the factors below. Here $\Phi_d$ is the cyclotomic polynomial
whose roots are the primitive $d$-th roots of unity.

| Cartan | Factorization |
|---|---|
| Left | $\Phi_1^6\Phi_2^4\Phi_3^4\Phi_6^2$ |
| Right | $\Phi_2^2\Phi_3\Phi_6$ |

An untwisted current-current deformation pairs a left and a right Cartan
mode. The matching complex multiplicities, in order of phases $m/6$
with $m=1,2,3,4,5$, are $2,4,8,4,2$. Complex conjugation pairs
$m$ with $6-m$, so the real dimension is 20. These are abelian
current-current deformations in the parent and stay on the Narain
moduli space. Taking the invariant directions preserves the linear twist
and its right supersymmetry. See [arXiv:1703.05323, §5.4](https://arxiv.org/abs/1703.05323)
and [arXiv:2012.02778, §4.2](https://arxiv.org/abs/2012.02778).

## The first derivative

In the exponential realization at the enhanced point, each mode becomes
a sum of root currents. On the left this is a Fourier sum of diagonal
offsets in a permuted $A_5$ block or a pair of opposed $D_4$ roots.
The right $A_2$ works by the same Fourier calculation. On the right
$D_4$, take the eigenvectors of the signed three-cycle and the final
sign in the eight-dimensional vector representation. The old Cartan
generators are $x_j\wedge y_j$. Expansion in the new basis gives
exactly the root supports in `_d4_modes`. In particular the $D_4$
Cartan contributes phases $1/6,1/2,5/6$, while the right $A_2$
contributes $1/3,2/3$. The convention for a right momentum in the
orbifold phase is the opposite of that for a left momentum, which
explains why the code matches their phase labels.

At first order the sphere integrand is a correlator of the three
vertices and one marginal insertion. A term can survive only if one
of the insertion's pairs of root momenta cancels the left and right
momentum deficits of that term. None of the 6,048 terms over the
three external oscillator sets meets this condition. The check is
exact, includes all twenty invariant directions, and applies before
integrating the insertion. The vanishing concerns the explicitly
tracked vertices and the first-order correlator within the
current-current family. Basis changes involving other external states
are an independent question.

With two marginal insertions there are 504 compatible terms, of
which 480 have a nonzero deficit before the insertions. The counts
refer to external exponential terms, each counted once if any
insertion momenta work. They give a necessary condition only.
Cocycles, oscillator coefficients and the integrated five-point
correlator still determine whether the second derivative vanishes.

**Reproduction.** Run
`pytest tests/test_niemeier_a5d4_deformation.py -q`. All matrix
entries, phases and charge comparisons use exact arithmetic.
