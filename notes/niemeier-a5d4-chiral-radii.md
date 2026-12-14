# Four expanding radii in the three-singlet colour vacuum

**Status: symbolic** for the equivariant graphs and charge restrictions.
The enhanced-point fermion multiplicities are **numerical** from modular
transport with tolerance $10^{-7}$. The trace cancellation uses the FI term
at one loop, and the F selection concerns the perturbative massless
superpotential. The parity step for the rank bound is **formal** in
`FourDStrings.colourCusp_eisenstein_half_divisible_by_two`.

## Both colours can survive five radii

Start with the rotating Cartan of the
[original cusp](niemeier-a5d4-colour-cusp.md). Leave both colour blocks
untouched. In each of the two left six-cycles map the signed right triple
$(r_1,r_2,r_3)$ to $(r_1,r_2,r_3,-r_1,-r_2,-r_3)/2$. Map the right
$A_2$ vector $(a,b,c)$, with $a+b+c=0$, to $(a,b,c,a,b,c)/2$ in
each six-cycle. The two images are perpendicular and equivariant.
Their norms match the right norms. The final right sign axis $x$ is
left at finite radius. The rank-five graph is saturated after
intersecting with the lattice. The persistent charges are the twelve
Cartan generators of the two colour blocks and the $D_4$ slice.

The three singlets of the [perturbative vacuum](niemeier-a5d4-vacuum.md)
stay massless on this path, as shown below. Their charges still
cancel FI with the coefficients $(12,12,12)$ in trace units and still
give the same F selection. All weights pair on the Cartan preserved by
these three singlets. This pairing also follows if one cancels FI
using the two untwisted singlet copies, one in each colour block.
The kernel of the trace alone is larger and keeps 24 unpaired
coloured weights, so it leaves an opening for other FI supports.

## Opening only four radii retains more charges

In the right signed triple use only the sign line
$(r_1,r_2,r_3)=(u,-u,u)$, and include the sign coordinate $x$.
The right $A_2$ moves as well. Choose a left three-cycle in the first
$A_5$ and three transpositions in the second $A_5$. Put $(a,b,c)$
in the three-cycle. In the three transpositions put opposite entries
with amplitudes $(x+u)/2$, $(x-u)/2$ and $u$, respectively. The
sum of the squared norms of those three pairs is $x^2+3u^2$.
The isometry intertwines the order-three and order-two actions.

The three-cycle uses the even-indexed eigenphases $(1,5,-3)/12$
of the old six-cycle and has mean $1/12$. The three transpositions
use phases from pairs of indices $(i,i+3)$ for $i=0,1,2$ and have
means $(-2,0,2)/12$. The determinant-one Weyl representatives supply
the deviations $(0,4,-4)/12$ and $(3,-3)/12$ from those means.
The unchanged phases in the spectator blocks stay part of the affine
lift. The difference between the two descriptions is conjugation in
the left current algebra. The invariant phase is perpendicular to
the rank-four graph.

The generic algebra before FI is
$\mathfrak{su}(3)^2\oplus\mathfrak{su}(2)\oplus\mathfrak{u}(1)^{12}$.
The five additional Cartan generators compared with the five-radius
path are diagonal in the original phase frame. Three are constant
on the first block's active triple and two on the second block's
active pairs.

## The vacuum transports with its first colour

The untwisted singlet $s_0$ is in the fourth $A_5$, away from the
motion. For $s_1,s_2$ in the $g^2$ sector, the right momenta on
the fixed directions vanish in the starting massless trace. In
this sector the moving right $A_2$ is rotated, so it has no zero
mode. On the left, all sign currents used on the two paths are
linear combinations of the Cartan and step currents of the
commuting two-line algebras with roots $e_i-e_{i+3}$ in the first
two blocks. These roots are fixed under the squared phase.
Both left momenta have equal components within each such pair
and norm squared two. A step raises their squared norm to four.
Thus each zero mode annihilates both vertices, including after
the Fourier rotations into the rotating Cartan. This supplies a
zero fixed-momentum vacuum for the boost.

The restricted singlet charges remain linearly independent on both
paths. Even using the whole enhanced-point spectrum as an upper
bound on the surviving states, the charge and twist tests admit
only $Y s_1s_2$ as a possible F-term source. Its scalar $H$-momentum
sum is $(1,2,0)$ and is forbidden for the cubic sphere vertex.
The boost preserves the right fermion twist used in this rule.
After leading FI cancellation the rank-four path retains 103
unmatched components, including 12 charged under the first
colour factor. They are singlets under the second colour factor.
The count uses the enhanced-point index restricted to the charges
that remain unbroken at finite generic radius.

## A bound for the transported three-singlet support

With the right Cartan and action fixed as above, any rank-five or
rank-six invariant rational graph must include the primitive sixth-order
plane. It has dimension two, the right sign space has dimension two,
and the third-order plane has dimension two. In the left parent
algebra a Weyl rotation can supply a primitive sixth-order plane
only from a six-cycle in an $A_5$. Such a cycle needs six distinct
eigenphases. Only the first two blocks have them. The $D_4$ slice
has type $A_2$ and its Weyl permutations supply orders two and three.

In a single six-cycle the primitive plane can be written as $(r,-r)$,
where $r$ is perpendicular to $(1,-1,1)$. Its norm is double that
of the right plane with the same $r$. A rational intertwiner of the
two primitive rotations acts by a scalar in $\mathbb Q(\sqrt{-3})$.
An isometry into just one six-cycle would require the norm of that
scalar to be one half. In an Eisenstein basis the norm is
$a^2+ab+b^2$ up to the choice of sign of $b$. Clearing denominators
would yield $2(A^2+AB+B^2)=T^2$ with coprime integers. The parity
lemma forces all three integers to be even, because the binary
norm is odd if either of its arguments is odd.

Both six-cycle blocks must therefore receive a nonzero projection
of the primitive plane. In a six-cycle each coordinate has a
different primitive Fourier character, so every root pairs
nontrivially with the moving plane. A full six-cycle has no fixed
Cartan generator either. Thus any persistent Cartan is contained
in those of the final two $A_5$ blocks and the $D_4$ slice.
The five-radius comparison already checks pairing after restriction
to that larger Cartan and the three transported VEV constraints.
The rank-four example is maximal for this VEV support within the
stated invariant rational graphs. Changing the right Cartan or the
FI support requires a new calculation.

The lattice and charge calculations are tested in
`tests/test_niemeier_a5d4_cusp.py` and `tests/test_niemeier_a5d4.py`.
