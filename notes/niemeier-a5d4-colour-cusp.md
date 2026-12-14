# The repaired colour lift also has a six-radius cusp

**Status: symbolic** for the equivariant embeddings, integral lattices,
charges and the projected chiral index. The starting fermion
multiplicities use modular transport with tolerance $10^{-7}$.
The FI treatment is at leading loop order and the F argument concerns
the perturbative massless superpotential. This follows the
[repaired colour example](niemeier-a5d4-z6ii.md) and its
[enhanced-point vacuum](niemeier-a5d4-vacuum.md).

## The rotating Cartan and its repaired lift

Write the right vector as $(a,b,c;r_1,r_2,r_3,x)$ with $a+b+c=0$,
as in the [diagonal cusp](niemeier-a5d4-diagonal-cusp.md). The first
two left $A_5$ blocks again receive $(r,-r)/2$ each. The third
block receives $(a,b,c,x/2,-x/2,0)$, and the fourth receives
$(0,0,0,x/2,-x/2,0)$. The last two pairs are exchanged by the
left half-turn, accounting for the right sign of $x$ while
contributing a total norm $x^2$. The left $D_4$ is untouched.

The colour example is defined by a repair of the Weyl lift. Before
diagonalizing, the invariant part $W$ of the left phase is given
by the means of its eigenphases on each cycle. For the two blocks
with lengths $3,2,1$, this gives $(1,1,1,-2,-2,1)/12$.
The $D_4$ carries the phase $(0,4,-2,-2)/12$. The remaining
cycle phases implement the determinant-one Weyl representatives. They
are respectively $(0,4,-4)/12$, $(3,-3)/12$, and zero for the
three lengths. Each mean shift commutes with the Weyl action.
The exact norm is $W^2=1/3$, and the isometric image of the right
slice is perpendicular to $W$. Thus the repair remains a
character along the boost, with zero component on the geometric
graph.

The saturated graph has rank six and right covolume eight. The
positive even unimodular quotient has a single connected root
component of size 480, giving $D_{16}^{+}$. This is the gauge
lattice of the other ten-dimensional supersymmetric heterotic
theory. The explicit diagonal graph has an $E_8\oplus E_8$
quotient. The colour quotient action is
$\Phi_1^6\Phi_2^2\Phi_3^3\Phi_6$, and the extension obstruction
orders are again $6,3,2$. The $\Phi_d$ denote cyclotomic
polynomials. These are statements about the integral linear
data at this chosen cusp.

## Gauge symmetry and chirality at finite generic radius

A vector root remains massless along a generic finite point of the
boost if it was purely left and perpendicular to the image of the
right slice. The criterion follows by expanding the right momentum
in $e^s$, $1$, and $e^{-s}$ and setting it to zero identically
along the boost. Other charged vectors can become massless at isolated
enhancement points. A nontrivial right twist adds positive weight to
a would-be spacetime vector, so the twisted sectors supply no
additional gauge currents here.

The original root system supplies 18 such roots. Twelve form an
$A_3$ in the fourth $A_5$ on positions $0,1,2,5$, and six
form the $A_2$ perpendicular to the spacetime plane in $D_4$.
The lift preserves one $SU(2)$ in each. In the phase frame the
restricted eigenphases on positions $0,1,2,5$ have just one
repetition, as do the three active $D_4$ phases. The full
generic-radii gauge algebra before FI cancellation is therefore
$\mathfrak{su}(2)^2\oplus\mathfrak{u}(1)^6$. The first and
second $SU(3)$ of the enhanced point are broken along this
chosen direction.

The Cartan generators of this algebra are explicit in the
phase frame. Restricting the fermion charges to these generators
gives 85 unpaired weights with respect to the full group,
including four doublets of the first $SU(2)$ and two of the
second. This calculation gives an index. Charged states that
become massive in a gauge-preserving continuous deformation
pair with opposite charges, so their masses do not alter this
restriction of the index. The primitive sector itself retains
all 64 massless weights because it has no fixed right momentum
and the boost fixes the left invariant space. They are singlets
of both surviving $SU(2)$'s.

## A singlet cancels FI and the protected index disappears

In the tracked basis the residual linear trace is $16$ in
the direction of the norm-two current on the fourth block
proportional to $e_1-e_2$ (using coordinates $0,\ldots,5$).
It vanishes in the other seven charge entries. The untwisted
singlet $s_0$ used in the enhanced-point vacuum still exists.
It is the root with charge $-2$ on that current and zero
on the other seven. The Fourier change back to the Weyl frame
only uses the first three coordinates of the fourth block,
so the entire vertex is perpendicular to the boosted plane.
The singlet is neutral under the two surviving simple factors.

Thus $|s_0|^2=8$ cancels the leading FI term in trace units,
with canonical normalization for the singlet. For any massless
field with charge $q$ on the same current, the current
contribution gives $h_L\ge q^2/4$ and $h_L\le1$. Hence
$|q|\le2$. A term $Y s_0^a$ with $a\ge 2$ would require
$q_Y=2a$. This excludes every such F-term candidate in the
perturbative massless superpotential. Quadratic masses are absent
among the massless fields before the VEV.

After dropping the Higgsed charge, the exact index is zero under
the remaining $SU(2)^2$ and five Abelian directions. Any
other leading FI cancellation preserving a subgroup of this
generic-radius gauge algebra also restricts its Cartan to the
kernel of the trace: every preserved generator annihilates each
VEV and therefore their weighted sum. Further restriction of
vectorlike weights cannot restore a protected chiral index. This
result concerns this particular six-radius path. The earlier
enhanced-point colour vacuum has a different unbroken group.

**Reproduction.** Run the tests in tests/test_niemeier_a5d4.py
and tests/test_niemeier_a5d4_cusp.py.
