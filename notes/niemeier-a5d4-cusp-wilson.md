# Gauge and momentum glue of the elliptic periods

**Status: symbolic** for the exact lattice maps and residue groups,
and **heuristic** for the covariance of the classical coefficient.
The consequence for pairing opposite periods is a statement about
these labels. The physical twisted-vertex phases still require a
correlator calculation.

The [elliptic cover](niemeier-a5d4-elliptic-cover.md) permits periods in
the primitive sixth-order winding lattice $W_6$ of the diagonal
cusp. For each period $w$, the two geometric component labels
are determined by $w$ modulo $2W_6$. Opposite periods therefore
have the same geometric labels. We compute the extra information
from the integral Narain lattice of the chosen boost.

## Split a winding lift in the rational polarization

Let $\Gamma$ be the original Narain lattice, $U$ its isotropic
cusp momentum sublattice and $K=U^\perp/U$ its gauge quotient.
Unimodularity and primitivity make the pairing map
$\Gamma\longrightarrow W=U^\vee$ surjective. Thus every winding
$w$ has an integral lift $s(w)$ in $\Gamma$.

Write $J$ for the right-to-left embedding of the boost. In the
rational Narain vector space, the opposite graph consists of
$(Jy,-y)$. It pairs nondegenerately with $U$ and defines a unique
pure opposite-graph lift $v(w)$ with winding $w$. Orthogonal
projection of $s(w)$ to the positive sixteen-dimensional
complement gives a class $Y(w)$ modulo $K$. This is the Wilson
class in this polarization. It is independent of the integral
lift because two such lifts differ by an element of $U^\perp$.
It is equivariant under rotation modulo $K$.

If $Y(w)$ is integral, subtract a lift of this gauge vector
in $U^\perp$. The remainder differs from $v(w)$ by a rational
momentum $X(w)$ along $U$. Its class modulo $U$ is independent
of both choices of integral lifts. Vanishing of $X(w)$ is
the additional condition for $v(w)$ itself to belong to
$\Gamma$.

## The four geometric classes carry finer Narain labels

The image of the full Wilson map on $W$ has invariant factors
$2,2,2,6$ and order 48. Restricted to $W_6$ its kernel is
$2W_6$. Opposite primitive periods thus still have the same
Wilson class. The pure opposite-graph lattice, projected to
$W$, has invariant factors $2,2,4,4,8,24$ and index 12,288.
Its intersection with $W_6$ is $8W_6$. On $2W_6$ the map
$X$ has order four in each primitive direction.

In the basis $s_1,s_2$ of $W_6$ used by the exact calculation,
pairing $X(2s_i)$ with $s_j$ gives the matrix modulo integers
$$
\begin{pmatrix}
1/2 & 1/4\\
1/4 & 1/2
\end{pmatrix}.
$$
The two numerators on the off-diagonal entries are odd after
clearing fourths. Thus $X$ distinguishes inverse lifts of a
nonzero parity class even though their geometric and Wilson
labels agree. There are 64 classes modulo the pure winding
periods in the primitive lattice. Each parity class of the
geometric and Wilson labels contains sixteen.

For a term in the sphere correlator where the marked primitive
oscillator uses its classical slope, its derivative changes
sign under $g^3$. The full projected vertex is $g^3$ invariant.
Consequently the remaining coefficient of this classical term,
with physical external states, must transform oppositely when
all affine data are transported. The momentum residues show
explicitly why treating the remaining coefficient as a scalar
function only of the geometric and Wilson labels loses
information. Neither the residues nor this covariance give
the value of a coefficient for a specified projected vacuum.
The next step is to identify the other two legs and the
transport of their fixed momenta.

The integer and rational operations are reproduced by
`tests/test_niemeier_a5d4_cusp.py`.
