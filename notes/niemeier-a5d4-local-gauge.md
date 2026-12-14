# Local gauge lifts and the zero-winding coefficient at the diagonal cusp

**Status `symbolic`** for the lattice lifts, the fixed-point census
and the shifted gauge shells. **Status `heuristic`** for the
interpretation as the local zero-winding factor of the
[transported amplitude](niemeier-a5d4-yukawa-limit.md).
The conventions are those of the diagonal $Z_6$-II model.

## Specializing the ordinary lattice lift

Write $U$ for the primitive cusp momentum lattice, $K=U^\perp/U$
for the $E_8\oplus E_8$ quotient and $A,B$ for the actions on
$U,K$. Extend an integral basis of $U^\perp$ by winding lifts
paired dually with $U$. This gives a unimodular basis of the
original Narain lattice. The bimultiplicative sign cocycle in
this basis, restricted to $U^\perp$, factors through $K$
because $U$ is the radical of $U^\perp$. We use the quadratic
sign for the lift of $g$ and a character correction making it
standard on the fixed lattice and trivial on $U$. The result
has order six. This reuses the repository's
[standard lift primitives](../src/strings4d/mixed_six_phase.py).

A geometric fixed point specifies a character $x$ of $U$
with $(A-1)x=0$ modulo integer coordinates. The Smith factors
give twelve such characters. Specialize a vertex of momentum
$u\in U$ to $\exp(2\pi i u x)$. If $B^k$ fixes a gauge
root $\alpha$, its integral lift $p$ differs from its
$g^k$ image by a momentum in $U$. The phase entering the
trace on the root current is the original lift phase of $p$
plus $(g^k p-p)x$, with the latter term evaluated in $U$.
A change of lift of $\alpha$ adds a multiple of $A^k-1$
to this term and leaves it integral. The character is therefore
well defined at each point. Conjugate choices of a standard
ambient lift translate the enumeration of the twelve points.

There is a direct check on why using a standard lift of $B$
alone loses information. The index of the image of the
$g^k$-fixed integral lattice in the $B^k$-fixed gauge
lattice is 6, 3 and 8 for $k=1,2,3$ respectively. These
are fixed-lattice image indices. They measure a different map
from the orders of the extension in the cusp note.

## Four local gauge embeddings

For each $E_8$ factor, sum its Cartan trace and the phases of
its fixed root currents for $g,g^2,g^3$. Match those three
exact traces to the denominator-six alcove of $E_8$. The
matches at all twelve points are unique. The table gives the
minimum squared shifted momenta in units of $1/36$, with the
two entries at each power referring to the two $E_8$ factors.

| Number of geometric centres | $g$ | $g^2$ | $g^3$ |
|---:|:---:|:---:|:---:|
| 2 | $(24,14)$ | $(24,8)$ | $(0,18)$ |
| 4 | $(26,24)$ | $(32,24)$ | $(18,36)$ |
| 4 | $(32,18)$ | $(32,24)$ | $(0,18)$ |
| 2 | $(30,32)$ | $(24,8)$ | $(18,36)$ |

All four pairs pass the cyclic level condition in all three
powers. In the first row the shifts $A_1=6V_1$ and
$A_2=6V_2$ can be taken as
$(0,0,0,0,0,2,2,4)$ and $(0,0,0,0,0,1,2,3)$.
The compact vacuum in the primitive sector costs $22/72$.
Only the first row leaves room for an oscillator costing
$1/6=12/72$, since there the gauge floor is $38/72$.
The other local minima are $50/72$ and $62/72$.
[Exact local traces and level checks](../tests/test_niemeier_a5d4_local_gauge.py).

## Obstruction for the gauge part of the transported cubic

The compact map at zero period is constant in the moving
coordinates. All three insertions then meet at a common
geometric centre, which is fixed by $g$.
For a marked primitive gauge oscillator only the two centres
in the first row can contribute.

The primitive gauge oscillator belongs to the second $E_8$,
the only factor with primitive sixth-order gauge eigenvalues.
Its first-factor momentum stays at squared norm $24/36$.
The marked middle oscillator of full character exponent four
belongs to the first $E_8$. Its energy $1/3$ raises its
squared gauge momentum from $24/36$ to $48/36$ in the
toral phase frame. Both factor weights are below one, so
integer-moded oscillators in that frame cannot carry the
difference. The last leg is untwisted in the first factor
because $3V_1$ is a lattice vector. Its full gauge
allotment is $54/72$, less than the weight of the lightest
nonzero momentum of this unshifted factor. Its first-factor
momentum is therefore zero. The first two gauge momenta
cannot be opposite with these unequal norms.

There is also a projection obstruction if the middle leg
is allowed to vary over **all** local gauge exponentials
with the compact bosons in their twist vacuum. A middle
leg opposite to the first leg in $E_8$ number one must
keep its squared norm $24/36$. The remaining second-factor
allotment then requires squared norm $32/36$.
There are three primitive first-factor momenta and one
second-factor momentum in the required shifted shell.
With the right Ramond spin of $g^2$, their $g$-insertion
phase is $36/72=1/2$ turns for all three choices, so
each is projected out.

Thus the local zero-winding factor supplies no coefficient
for the transported gauge rows with these compact bosonic
vacua. This result is independent of the odd-period
cancellation question. A finite-radius coefficient may use
nonzero winding sectors or corrections to the local cusp
description. We have not extracted the leading term of the
full normalized amplitude from those sectors.

## The limiting matrix and the first winding classes

The assignment of oscillators to gauge factors can be checked
without identifying the local toral frames. Project the ambient
primitive left Fourier plane orthogonally to the complement of the
moving left plane. The result has dimension two and lies wholly in
the second $E_8$ root space. The order-three Fourier planes of the
first two cycles span a dimension-four space in the first $E_8$.
These claims follow by taking the ranks of their pairings with the
two gauge root spaces, which give $(0,2)$ and $(4,0)$ respectively.
The zero-period obstruction therefore holds across the transported
oscillator spaces and does not depend on a choice of basis within a
local shifted shell.

**Status `heuristic` for the normalized asymptotic.** In the
geometric polarization the boost scales the compact metric and
leaves the gauge current algebra, its lift and the Wilson
characters fixed. The compact bosonic maps with period zero
are constant on the connected elliptic cover. Their gauge
monodromies are the powers of the lift at that common centre.
The compact primitive rows vanish on these maps by the derivative
selection. The gauge primitive rows vanish by the first-factor
momentum condition above, in the toral frame of that centre.
Consequently the zero-period sector drops out before summing the
centres in the free-field sphere construction. This use of
the local constant-map block presumes the original transported
external subspaces and canonical external norms.
[Dixon et al., DOI 10.1016/0550-3213(87)90676-6](https://doi.org/10.1016/0550-3213(87)90676-6).

The nonzero periods of the remaining terms have the same compact
Gaussian cost as for the six compact rows. Their gauge sums
have fixed metric, finite residue data and uniformly bounded
Gaussian sums. Under the normalization and free-field
assumptions of the [period estimate](niemeier-a5d4-yukawa-limit.md),
this gives the same upper bound for the full marked matrix.
In particular its strict limit is zero. This argument places
no lower bound on the leading winding coefficient and does not
resolve cancellations among shortest periods.

**Status `symbolic` for the Wilson refinements.** Project the
Wilson map of the rank-two primitive period lattice to each of
the two gauge lattices. In each factor the kernel is the double
of the period lattice. Thus all three nonzero parity classes
give nonzero Wilson residues in both factors. For a residue
$y$ of order two, $2y$ belongs to that gauge lattice.
The parity of ($2y$^2/2) is independent of the lift of $y$,
since adding a lattice vector changes $2y$ by twice that vector.
It is zero in the first factor and one in the second for all
three nonzero classes. The odd windings therefore probe the
first gauge factor as well as the second, even though the
primitive gauge oscillator itself lives only in the second.
The explicit projection and the parity calculation are reproduced
in `tests/test_niemeier_a5d4_local_gauge.py`. The relative phase of
the order-two leg on these winding classes remains open.

## The half-turn lift on opposite windings

**Status `symbolic`.** Write $T=g^3$ on the Narain lattice and
$\ell(w)$ for the integer lift of a primitive winding $w$ in the
adapted frame. Reversing the elliptic period changes the order-two
translation by twice that period, up to applying the order-six
rotation of the [cover convention](niemeier-a5d4-elliptic-cover.md).
The corresponding radical vector is $(1-T)\ell(w)$, written
here as a row action. That order-six rotation permutes the
three nonzero parity classes of the primitive basis.

The gauge part of this vector is integral. A different gauge
representative changes it by $(1-B^3)K$, where $B$ is the gauge
rotation and $K$ the gauge lattice. The two primitive generators
span the quotient $K^-/(1-B^3)K\simeq (\mathbb Z/2)^2$ of the
anti-invariant gauge lattice $K^-$. Every nonzero parity class
therefore has a gauge part. In this basis the compact and gauge
pairing matrices of the two operators are, respectively,
$$
\begin{pmatrix}2&-1\\-1&2\end{pmatrix},\qquad
\begin{pmatrix}6&-1\\-1&2\end{pmatrix}.
$$
The mixed pairings are odd in each factor and even in the full
Narain space. Thus the two sign commutators cancel in the full
space. This exhibits how the compact and gauge parts enter a
single lattice operator.

The standard lift of the half-turn is trivial on its integral
fixed lattice. On its dual, the massless no-oscillator shell
has left norm squared one with zero right fixed momentum. Requiring
zero projection onto the boosted fixed plane leaves 40 candidates
before the remaining projection. The radical exponent uses the
lift phase of $\ell(w)$ and its fixed part. A fixed momentum $p$
changes the exponent by $-\langle \ell(w),p\rangle$. In turns,
the three entries for $w_1,w_2,w_1+w_2$ are as follows.

| $w_1$ | $w_2$ | $w_1+w_2$ | Fixed momenta |
|---:|---:|---:|---:|
| 0 | 0 | 1/2 | 18 |
| 1/2 | 0 | 0 | 18 |
| 0 | 1/2 | 0 | 2 |
| 1/2 | 1/2 | 1/2 | 2 |

Every row has the same signs at the opposite periods. The product
of the three signs is $-1$ on all 40 momenta in this frame.
This calculation adapts the half-turn formula used by dot on the
[rootless cover](../agents/dot/check-mixed-six-rootless-cover.py).
[Exact reproduction](../tests/test_niemeier_a5d4_reflection_phase.py).

## Which fibres occur in the transported order-two leg

**Status `symbolic` for the weights and phases, `heuristic` for
identifying their vertex bases by the level-one current group.**
The phase representatives used in the [transported cubic](niemeier-a5d4-yukawa-transport.md)
excite one of the first two six-cycles. In the corresponding
$A_5$ block, the two triples of phase eigenvectors of $T$, at
even and odd indices of the six-cycle, each have one entry
shifted by a unit from the other two. The two units have
opposite signs. The weight therefore lies in the product of a
fundamental representation of one three-dimensional eigenspace
with the dual fundamental of the other, or in its conjugate.
All other blocks are at their vacuum weights. The root currents
that change the basis in these eigenspaces have trivial
half-turn phase and act within the twisted sector.

The pair basis diagonalizes the exchanges $(j,j+3)$ first.
The two three-element Fourier matrices then diagonalize the
original cycle within the two eigenspaces. Possible diagonal
phase choices for the cycle leave all matrix-entry magnitudes
$1/\sqrt3$. A pair-basis matrix unit with distinct indices
$i,j$ has fixed momentum $(e_i-e_j+e_{i+3}-e_{j+3})/2$, of
squared norm one. Here $e_i$ denotes a unit coordinate vector
in this block. A diagonal matrix unit has zero fixed momentum
and belongs to the oscillator component. Every marked phase
vertex consequently has squared projection $2/3$ onto the six
no-oscillator fibres. After normalizing that projection, it
has squared amplitude $1/6$ in each fibre.

The radical acts diagonally on these six momenta. Its phases
for opposite ordered pairs $i,j$ are equal. The table gives
one row for each unordered pair, with indices numbered from
zero. Signs encode the three primitive period classes in the
same order as above.

| Pair | First six-cycle | Second six-cycle |
|---|---|---|
| 01 | $+,-,+$ | $-,+,+$ |
| 02 | $-,+,+$ | $+,+,-$ |
| 12 | $-,-,-$ | $-,+,+$ |

The normalized diagonal matrix elements in the original phase
basis are therefore $(-1/3,-1/3,1/3)$ and $(-1/3,1,1/3)$,
respectively. These are averages of an operator acting on
several momenta. The equality between opposite windings is
an equality of those operators, and survives the change of
basis. Computing the relative terms in the sphere Yukawa
requires the characters of the order-six and order-three
vertices and their sewing with this operator. The radical
alone does not give the first nonzero winding coefficient.
[Transported weight checks](../tests/test_niemeier_a5d4_ascents.py) ·
[Momentum-fibre checks](../tests/test_niemeier_a5d4_reflection_phase.py).
