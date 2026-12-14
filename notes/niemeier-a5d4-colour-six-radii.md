# A six-radius cusp retaining a colour factor

**Status: symbolic** for the Cartan conjugation, the lattice and the charge
restriction. Enhanced-point multiplicities are **numerical** from modular
transport with tolerance $10^{-7}$. FI is at leading loop order. The
F-term statement concerns the perturbative massless superpotential.

The [five-radius bound](niemeier-a5d4-five-radii.md) used the original
rotating Cartan. In another Cartan the left sign form changes. We leave
one colour $A_5$ block entirely in its original phase basis. In the $A_2$
of the $D_4$ slice, the eigenphases on the three defining lines are
$(4,-2,-2)/12$. The first two differ by one half. They can be realized by a
determinant-one transposition with eigenphases $+1/4,-1/4$, multiplied by a
phase $1/12$ on both lines. The third line retains phase $-2/12$.
The lift uses the inner $SU(3)$ current-algebra rotation of these lines.
Conjugating the group element in this current algebra also transports
its action on the glued modules. The right action is unchanged.

## Graph and quotient

In the right Cartesian vector $(a,b,c;r_1,r_2,r_3,x)$ with $a+b+c=0$,
keep the map of the signed triple $(r_1,r_2,r_3)$ into the first two
$A_5$ blocks. Put $(a,b,c)$ in the three-cycle of the active colour
block. Embed the remaining coordinate $x$ along half of the active
$A_5$ transposition root and half of the $D_4$ transposition root. Both
roots have norm squared two, so the two contributions add to $x^2$.
Their signs agree with the right sign of $x$. The cycle means of the
affine shift are invariant and perpendicular to the graph, including
the intact block, which receives no right coordinate.

Both graphs give a primitive isotropic sublattice of rank six. Its image
in the right lattice has index eight. The induced positive even
unimodular rank-sixteen lattice has two components of 240 roots,
so is $E_8\oplus E_8$. The cyclotomic profiles on those components are
$\Phi_1^6\Phi_3$ and $\Phi_1^2\Phi_2^2\Phi_3\Phi_6$, where
$\Phi_d$ denotes the polynomial of primitive order-$d$ roots of
unity. The obstruction to splitting the integral extension has order
six, three and two for the first, second and third powers.

## Gauge symmetry and index

Only the 30 roots of the intact $A_5$ are perpendicular to the boost.
The phase leaves six, forming the original colour algebra. Eight
Cartan generators survive. Five are in the intact $A_5$, two are
constant on the cycles of the moving $A_5$, and one is constant on the
$D_4$ pair. At a generic finite radius the gauge algebra is
$\mathfrak{su}(3)\oplus\mathfrak{u}(1)^6$.

Restricting the weights at the enhanced point gives 89 unpaired
components, including 12 with colour. The same untwisted singlet as on
the corresponding five-radius path remains available, since its vertex
is contained in the intact block. The trace on the eight currents is
$(-8,16,-8,0,0,0,0,0)$. The singlet has the opposite charge divided
by eight and the same norm-two charge bound as in the five-radius
analysis. Its leading FI cancellation leaves the colour algebra.
The protected index vanishes already on the full kernel of the trace.
This result concerns the two explicit six-radius graphs. The question
of preserving chirality along other deformations remains open.

The exact graph, phase and charge checks are in
`tests/test_niemeier_a5d4_cusp.py` and `tests/test_niemeier_a5d4.py`.
