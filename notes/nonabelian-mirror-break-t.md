# The hidden Abelian charge can break through cubic order

**Status `symbolic`** for the projected flavours, all-degree
necessary charge selection and the ordered half-turn products.
**Status `heuristic`** for the application of the geometric
rotation and picture change to the free-field sphere amplitude.
The eight VEVs are the fields of the
[mixed-hypercharge D certificate](nonabelian-mirror-hypercharge.md).
We keep its canonical tree-level D terms.

## Choosing the eighth-field support

Call the last two fields D₋ and D₊, with hidden charges −9 and
+9 in the integer normalization of the spectrum. Each is the
unique level-zero flavour of its weight in the half-turn sector
at affine label zero. Their sixth-rotation geometric phase
index is four in the convention of the
[marked mass blocks](nonabelian-mirror-mass-blocks.md).
Each therefore has compensated rotation charge 21 in units of
1/36 turns. This is obtained by multiplying its geometric
index by six and subtracting the half-turn right momentum in
sixths, $6\cdot4-3=21$.

Take the inversion-odd fixed-label combination of the $S$
flavours. Its third-plane oscillator is also odd, so its
geometric index is four. The compensation used for the six
VEVs of the original direction gives this flavour of $S$
residual charge 18. The other five VEVs can retain their
inversion-even fixed labels. These choices preserve all squared
norms and copy orthogonality in the D certificate. The opposite
T charges of the last two fields now break T.

## Minimizing over arbitrarily high degrees

For any transverse field, let $q$ denote its charge under T.
If $q$ is a multiple of nine, gauge neutrality uses at least
$d=|q|/9$ of the oppositely charged VEVs. It may add $k$
neutral pairs D₊D₋. The parity of the number of exchanges in the
transverse sector must equal the parity of (d). The field's
compensated centre and affine charges must also vanish.

For the other six powers use the base solution of the
[transverse selection](nonabelian-mirror-transverse-flatness.md)
and add $j$ factors of the two neutral quartics. Here $j$
is their total number, and $s$ is the power of $S$ in the
base solution. If $r$ is the compensated rotation charge of
the transverse field, the total phase condition is
$$
  r + 18(s+j) + 21d + 6k = -6 \pmod{36}.
$$
The term (6k) comes from adding two fields of charge 21
and taking the remainder modulo 36. Increasing $j$ by two
leaves this congruence fixed and adds eight to the degree.
Increasing $k$ by six also leaves it fixed and adds twelve.
It is enough to compare the smallest nonnegative solutions
in each parity of $j$. Quadratic terms for already massless
fields are absent at the starting point. The pure support
first passes the phase test at degree eight, with one neutral
quartic and two D₊D₋ pairs. Untwisted chiral singlets have zero
rotation charge and their transverse terms start no earlier
than degree nine under the same test.
[Exact phase search](../tests/test_heterotic_mirror_t_breaking.py).

## Cubic flatness and the surviving quartic problem

Through degree three only the two flavours of $X$ in
$A_1C_2X$ pass the test. The cubic map of $A_1$ flavours
to these two sources has the same kernel as in the
[six-field vacuum](nonabelian-mirror-cubic-flatness.md).
Choose a nonzero $A_1$ flavour in this kernel and normalize
it to the D certificate. This solves the canonical D
terms and all cubic F terms with T broken.

At degree four the new candidates are D₋²D₊ times
an external field of charge +9, and D₊²D₋ times a field
of charge −9. Both external spaces lie in the same half-turn
class with affine label zero. Each has three flavours at
oscillator level 1/2 and geometric phase index one. There
are no other quartic candidates.

If the four half-turns have the same reflection axis, all
four scalars carry right H momentum $(0,1/2,1/2)$ in a
common tangent frame. The substitution of two fermions leaves
a total $(-1,1,1)$. A single picture change cannot cancel
these three entries, so the commuting branch vanishes.
[Right H momentum, arXiv:1107.2137, §2](https://arxiv.org/abs/1107.2137).

For the other branches take the two-sheeted cover that removes
the exchange of the first two tori. Four branch points give
genus one. The two independent cycle holonomies of the exchanged
coordinate are the products of neighbouring half-turns. Their
exponents give all nine ordered pairs modulo three when the
first half-turn is fixed. The same-axis branch is the pair of
zeros. The remaining eight require a nontrivial order-three
holonomy of the exchanged coordinate, paired with the third-torus
four-twist correlator.

On that exchange cover, the common fermion current of the
first two tori measures charges +1/2 at the scalar insertions
and −1/2 at the fermionic ones. The four branch points are the
four half-periods of the elliptic cover, up to a common
translation. The argument of the bosonized fermion theta
function is the charge-weighted sum of these points. With two
charges of each sign it is again a half-period. Any half-spin
characteristic places the unique zero of this theta function
at a half-period. Tensoring with a nontrivial flat character
of order three translates that zero by nonzero three-torsion,
so the individual fermion block is nonzero for the eight
nontrivial cover holonomies. This statement concerns the
fermion factor before sewing the projected gauge, geometric
and picture-changing factors and doing the sphere integral.
[Permutation covers, arXiv:hep-th/0103169](https://arxiv.org/abs/hep-th/0103169).
[Genus-one bosonization, DOI 10.1007/JHEP03(2018)190](https://doi.org/10.1007/JHEP03(2018)190).

The projected quartic coefficient and the stability of the
eight-field vacuum at higher orders remain open.
