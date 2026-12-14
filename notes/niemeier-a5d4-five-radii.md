# Five expanding radii while retaining colour

**Status: formal** for the integral congruence in
`FourDStrings.colourCusp_sign_form_divisible_by_three`.
The graph and charge restrictions are **symbolic**.
The starting fermion multiplicities are **numerical**, obtained by modular
transport with tolerance $10^{-7}$. The vacuum statement uses the
perturbative massless superpotential and the leading one-loop FI term.
Conventions are those of the [six-radius direction](niemeier-a5d4-colour-cusp.md).

## The bound in the original rotating Cartan

In the phase description each colour factor acts on the three equal-phase
lines of an $A_5$ block with cycles of lengths $3,2,1$. There is one such
line per cycle. The Fourier change back to the rotating Cartan makes the
line of each cycle have nonzero entries everywhere on that cycle.
A diagonal current in the rotating Cartan that commutes with the colour
algebra must act on the three lines by the same scalar. Its entries must
therefore be constant across the entire block. Tracelessness makes them zero.
This criterion applies to every left current paired with a moving right
boson when the original colour currents are preserved.

A rank-six invariant rational graph would supply an isometric image
of the whole right space, including its sign vector along $x$, of norm
one. After excluding either colour block, the rational left sign space
has form $6a^2+6b^2+2c^2$, from the alternating vectors in the two
six-cycles and the remaining transposition. If this equals one, clear
denominators to obtain $6A^2+6B^2+2C^2=T^2$ with coprime integers.
Modulo three this forces $3\mid C$ and $3\mid T$. Dividing by three
and reducing again gives $A^2+B^2=0\bmod 3$, forcing both $A$ and $B$
to be divisible by three. This contradicts coprimality. The bound is
for rational graphs **in this Cartan**. Different choices of rotating
currents require their own sign form.

## Saturated rank five and the finite-radius gauge algebra

In the right Cartesian coordinates $(a,b,c;r_1,r_2,r_3,x)$ with
$a+b+c=0$, take the subspace $x=0$. Map $(r_1,r_2,r_3)$ to
$(r_1,r_2,r_3,-r_1,-r_2,-r_3)/2$ in each of the first two left $A_5$
blocks. The two norms add to the full right norm of this triple.
Map $(a,b,c)$ to the first three coordinates of the active colour block.
The map intertwines the rotations, is perpendicular to the invariant
part of the affine lift, and leaves the chosen colour block untouched.
Its graph intersects the glued lattice in a saturated rank-five sublattice.

At generic finite boost parameter the pure-left roots are the 30 of the
intact $A_5$, the six on the three unused coordinates of the moving
$A_5$, and the six of the $A_2$ in $D_4$. The phase projection retains
six, two and two respectively. The persistent Cartan has dimension
$5+3+2=10$: five from the intact block, three from diagonal currents
constant on the moving three-cycle, and two from $D_4$. The gauge
algebra is $\mathfrak{su}(3)\oplus\mathfrak{su}(2)^2\oplus\mathfrak{u}(1)^6$.
The invariant current deformations use the Narain moduli construction of
[arXiv:1703.05323](https://arxiv.org/abs/1703.05323).

## FI cancellation and the index

For either choice, restricting the enhanced-point fermion charges to
the ten generators gives 97 unpaired weights, 12 with colour. These
are indices under the indicated full group. Pairwise masses cannot
alter the index in a continuous deformation preserving that group.
In the basis used by the tests, the trace is $(-8,16,-8,0,\ldots,0)$.
The untwisted scalar $s$ with root $e_2-e_1$ in the intact phase block
(positions start at zero) is a singlet and remains massless because
its entire vertex stays within that block. It has charge vector
$(1,-2,1,0,\ldots,0)$, so $|s|^2=8$ in FI trace units solves
the leading D equations. The field gives charge $-2$ on the current
with root $e_1-e_2$. The norm of that current is two, so $h_L\ge q^2/4$
for any field of charge $q$. A massless vertex has $h_L\le 1$.
This excludes terms $Y s^n$ for $n\ge 2$ by charge conservation.
Quadratic masses are absent around the undeformed massless vacuum.
See [arXiv:hep-th/9711178](https://arxiv.org/abs/hep-th/9711178)
for the perturbative FI and flatness framework.

The trace vanishes on every generator preserved by any leading FI
cancellation: that generator gives zero charge to every nonzero vacuum
expectation value, so the D equation requires its trace to vanish.
The fermion weights already pair on the full kernel of the trace.
Consequently this rank-five direction leaves colour gauge bosons
but no protected chiral matter after FI cancellation. Charged matter
can still be present in conjugate pairs. This is a result for the two
specified graphs.

Reproduce the exact lattice and restricted-charge calculations with
`tests/test_niemeier_a5d4_cusp.py` and `tests/test_niemeier_a5d4.py`.
