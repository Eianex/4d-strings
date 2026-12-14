# Chiral colour on paths to both heterotic gauge lattices

**Status: symbolic** for the equivariant embeddings, integral quotients
and charge calculations, **numerical** for the initial modular
multiplicities at tolerance $10^{-7}$, and **heuristic** for transporting
the twisted singlet and applying the leading FI and perturbative
massless F conditions. The sign-form congruence uses the Lean proof
`FourDStrings.colourCusp_sign_form_divisible_by_three`.

## Extend the five-radius graph

Start from the [five-radius vacuum](niemeier-a5d4-five-radius-vacuum.md)
with one singlet and both colours. The right $A_2$ and the signed
three-cycle are folded into the two left six-cycles. Keep that map.
For the sixth right axis $x$, take one half of $x$ times each of two
norm-two roots. One is $e_3-e_4$ in the colour block that will be
partially broken. The other is $e_1-e_2$ in $D_4$. The two
transpositions act by $-1$ on those roots, and their squared norms
add to $x^2$. The full graph is a rational equivariant isometry.

The two swapped eigenphase pairs are $(1,-5)/12$ and $(4,-2)/12$.
Replacing them by their respective means keeps the residual affine
phase perpendicular to the graph. The determinant-one transpositions
supply their separated eigenphases. The restriction to the other
colour block remains the original phase. Both cusp graphs are
saturated and have right index eight.

| Colour factor retained | Rank-sixteen gauge quotient | Rotation profiles of the root components |
|---|---|---|
| Third $A_5$ | $D_{16}^{+}$ | $\Phi_1^{10}\Phi_2^2\Phi_3\Phi_6$ |
| Fourth $A_5$ | $E_8\oplus E_8$ | $\Phi_1^6\Phi_3$ and $\Phi_1^4\Phi_2^2\Phi_6$ |

Here $\Phi_d$ denotes the polynomial of primitive order-$d$ roots
of unity. The exact extension obstruction has orders six, three and
two for the first, second and third powers of the rotation in each
case. The cusp statement concerns the gauge lattice in the limit.
Chirality below concerns the compactification at generic finite radius.

## One singlet and the protected chiral index

The fixed-momentum cancellation that made the $g^2$ singlet
massless along five radii is unchanged on the common slice.
On the sixth direction its right fixed momentum also vanishes.
Its phase-frame momenta have equal components in the swapped
pair of the active block and are zero in $D_4$. Adding either
norm-two root raises the left squared norm from two to four.
Thus each of the two new sign currents annihilates the singlet.

The generic gauge algebra has one $SU(3)$, an $SU(2)$ from the
two unchanged equal-phase lines in the active $A_5$, and seven
Abelian generators. The residual $D_4$ contributes one Cartan
generator. The original trace is still minus 24 times the
singlet charge. As on the five-radius path, no scalar in the
projected enhanced spectrum has the opposite double charge.
Three or more singlet insertions exceed the left weight bound.
The same leading FI cancellation leaves six Abelian generators.

For either choice, the index is 94 unpaired weight components
before FI and 56 afterwards. Of the latter, 12 carry colour
and are singlets of the surviving $SU(2)$. Eight form four
$SU(2)$ doublets and have no colour. The other 36 have only
Abelian charges. All these differences between representations
and their conjugates use the unbroken Abelian charges as well.

## Why both colours impose a five-radius bound in this class

For rank six the right primitive sixth-order plane must use
both six-cycles by the
[Eisenstein norm argument](niemeier-a5d4-chiral-radii.md).
The commutant of each colour $SU(3)$ within its parent $A_5$
consists of the remaining three defining lines and a common
diagonal charge. The three complementary phases are
$(5,-3,-5)/12$. No two differ by one half. Consequently the
commutant supplies no $-1$ eigencurrent in either block.
In $D_4$ the remaining root algebra is $A_2$, with at most a
single Weyl transposition direction of squared norm two in a
stable Cartan. The left sign form is then
$6a^2+6b^2+2c^2$ or a subform of it. It has no rational vector
of norm one, whereas the fixed right Cartan has an axis of
norm one along $x$. This rules out a full rank-six rational
graph preserving both colours in this class. The five-radius
example attains the bound with both colours and a chiral index.

Reproduce the exact lattice and charge calculations with
`tests/test_niemeier_a5d4_cusp.py` and `tests/test_niemeier_a5d4.py`.
