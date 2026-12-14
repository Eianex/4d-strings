# Cubic flatness of a six-field mirror direction

**Status `symbolic`** for the Cartan charges, finite holonomies,
projected multiplicities and local fixed-point orbits. **`Formal`**
for the neutral monomial powers on the selected weights. The local
correlator and the rotation argument are **`heuristic`** free-field
arguments at the geometric orbifold point.

Use the [mixed-hypercharge direction](nonabelian-mirror-hypercharge.md)
and set the two $T$-charged VEVs to zero. The first six rows still solve
the canonical D equations with squared norms $(1,1,2,1,1,2)$.
Write the six scalar weight spaces as $(A_1,A_2,B,C_1,C_2,S)$ in
table order. All six are $T$-neutral, so the spectator $U(1)_T$
survives along with the visible Standard Model algebra and hidden
$E_6$. The gauge roots broken by the first six VEVs are unchanged.
The following results concern the massless tree-level theory and
its cubic superpotential at large finite torus areas.

## The one cubic source can be removed by a choice of flavours

To generate a cubic contribution to an F equation with two VEVs,
the external field needs opposite Cartan charges, the negative sum
of their Wilson translation labels modulo three, and a point-group
class containing the inverse product of some two representatives.
We include charged and neutral twisted scalar weights and untwisted
geometric chiral multiplets. The untwisted charged states are
gauginos. In the six-field support the only possible identity
product of rotations comes from $B$ with itself, whose required
third leg lies in a freely translated sector and supplies no
massless states in this regime. This also excludes universal
untwisted singlets from these F equations.
[Space-group conjugacy rules, arXiv:2509.10019, §3](https://arxiv.org/abs/2509.10019).

The only pair passing these necessary tests is $A_1 C_2$. The
external field $X$ has the central order-three rotation $Z$,
Wilson label one and oscillator level zero. Its colour, weak-parent,
right-parent and spectator weights in order are
$(0,0)$, $(0,1)$, $(0,0)$ and $(0,1)$, and its $T$ charge is zero.
There are two copies. The three shifted gauge momenta in the
second $E_8$ sum exactly to zero. In the common tangent eigenbasis
all fermion spin vectors are $(-1,-1,-1)$ in sixths. Replacing
one fermion by its scalar partner adds $(3,3,3)$, so the right
momenta of the two fermions and one scalar sum to zero.

For these three fields the affine fixed locus has five projected
orbits of sizes $6,6,6,3,6$. $A_1$ has a flavour on each orbit.
$C_2$ and $X$ each have a flavour on the last two orbits only.
All three temporal characters multiply to one. If the three fields
use the same one of the common orbits, the constant classical map
contributes with no oscillator insertions. Its terms on the orbit
have a common phase. At zero antisymmetric tensor and large
positive areas the nonconstant maps are suppressed relative to the
constant contribution. This gives a nonzero coefficient for this
choice of flavours. [The unexcited $Z_3$ correlator, arXiv:hep-th/9110060](https://arxiv.org/abs/hep-th/9110060).

Fix a nonzero $C_2$ flavour and choose $C_1$ in the other,
orthogonal copy of its representation. The exact cubic tensor,
including all instantons, maps the five-dimensional $A_1$ flavour
space linearly to the two $F_X$ components. Its kernel has dimension
at least three. Choosing a nonzero $A_1$ in that kernel and rescaling
it to unit norm leaves the D certificate intact. This gives a
direction with all F terms zero in the cubic superpotential.
It uses the dimensions of the coefficient map and does not
require its entries. The cubic census and common orbits are tested
in `tests/test_heterotic_mirror_cubic_selection.py`.

## Mass terms for the three marked legs

Call the original legs $P,Q,U$ in oscillator order $1/6,1/3,1/2$.
None shares a rotation, Wilson label and oscillator level with a
VEV. The gauge-current zero modes preserve all three labels at the
orbifold point, so these legs are outside the Goldstone directions
obtained by acting on the VEVs.

* The same charge and finite-holonomy census allows no mass term
  pairing $P$ with a massless field and one of the six VEVs.
* The candidates for $Q$ use $C_1,C_2,S$. In all three cases
  the third complex plane has angle $1/3$ at every insertion.
  Its rotation by the primitive cube root $\omega$ preserves
  each third-plane fixed-point label and the Wilson line.
  The chosen $Q$ oscillator is holomorphic on the third torus.
  The terms with $C_1,C_2$ have this oscillator alone and vanish.
  The term with $S$ can have three holomorphic oscillators,
  counting the oscillator in the possible partner. The three
  phases multiply to one. That coefficient requires a correlator
  calculation.
* For $U$ only a term with $S$ survives the discrete census.
  The external partner has two copies with the specified weight
  at oscillator level $1/6$. Pick the initial $U$ flavour that
  participates in the original nonzero Yukawa. Its mass column
  from $S$ is a linear map from the three-dimensional $S$ flavour
  space to those two copies. A nonzero $S$ in the kernel can be
  rescaled to squared norm two and leaves the $A_1C_2$ F equations
  intact.

The $1/6$ leg has no mass term linear in the six VEVs, and an
appropriate $S$ flavour can protect the chosen $1/2$ leg at the
same order. The possible $1/3$ mass from $S$ is open. The
calculation leaves the original cubic coefficient at the
orbifold point and does not determine the light eigenstates
or the normalized interaction in the deformed background.

## What appears at quartic order

Let $a_1,a_2,b,c_1,c_2,s$ now be the nonnegative powers of the
six fields in a monomial. The five Cartan charge equations imply
$c_1=a_2$, $c_2=a_1$ and $b=s=a_1+a_2$. Thus every neutral
monomial on these weight components is a product of the weight
monomials $A_1BC_2S$ and $A_2BC_1S$.
`FourDStrings.NonabelianSixA.six_vev_neutral_powers` checks the
integer calculation.

Both quartics add to zero in the affine label and admit point-group
representatives with product one. In either case the sum of right
internal momenta with two scalar and two fermion insertions has
one excess unit in the first or second complex plane. A
picture-changing insertion can supply the opposite unit. Deciding
whether the correlators actually vanish requires the affine
fixed-point labels, oscillator distributions and integrated
four-point functions. Quartic sources with one external field
and three VEVs also remain open. The analogous cubic test when the
two $T$-charged VEVs are switched on has more candidate channels.
[Higher couplings and oscillator selection, arXiv:1107.2137, §3](https://arxiv.org/abs/1107.2137).
