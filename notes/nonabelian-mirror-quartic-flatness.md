# Third-torus selection through quartic order

**Status `symbolic`** for the momentum and polarization census.
**Status `heuristic`** for the geometric rotation of the sphere
correlators at the symmetric orbifold point. The result uses the
six-field [cubic direction](nonabelian-mirror-cubic-flatness.md)
with the hidden Abelian charge $T$ unbroken and assumes no
extra discrete torsion.

## The full gauge momenta

The six VEVs $A_1,A_2,B,C_1,C_2,S$ lie in the even subgroup
and are gauge exponentials in a common Cartan frame of the
two $E_8$ current algebras. The conserved momenta in the
sphere correlator include the direction of the first $E_8$
that is absent from the unbroken four-dimensional gauge algebra.
Let $r=(1,-1,0,0,0,0,0,0)$. The first-E8 momenta $6p$
of $A_1,C_1,C_2$ are zero. Those of $A_2,B,S$ are
$2r$ on the positive $R$ branch and $-2r$ on the
conjugate branch. The label $R$ here denotes the geometric
order-three generator, which the exchange conjugates to its
inverse.

For the quartic $A_2BC_1S$, the three noncentral rotations
must have equal $R$ signs for their product to be one. Their
first-E8 momenta then sum to $\pm6r$. The free gauge boson
zero mode removes the entire quartic. In $A_1BC_2S$, the
noncentral rotations can have opposite signs and the missing
Cartan condition is satisfied.

## The six possible quartic F sources

Require conservation of all sixteen gauge momenta, the affine
label sum, the product of representatives of the rotation
classes and the right momentum with one picture change.
Among all triples drawn from the six VEVs, allowing repeated
fields, only these six choices can source a fourth leg:

| Three VEVs | External class | Affine label | Oscillator level in sixths | Copies |
|---|---:|---:|---:|---:|
| $A_1BC_2$ | 4 | 0 | 2 | 3 |
| $A_1BS$ | 1 | 1 | 0 | 2 |
| $A_1C_2S$ | 3 | 1 | 0 | 1 |
| $A_2BC_1$ | 1 | 0 | 2 | 4 |
| $BC_1S$ | 1 | 1 | 0 | 5 |
| $BC_2S$ | 1 | 1 | 0 | 5 |

The class index and affine labels have the convention of the
[Wilson spectrum](nonabelian-mirror-hypercharge.md). Each row
has three third-plane twists of angle $1/3$ and one untwisted
third plane. The picture-changing operator acts in the first
or second complex plane. Each row has exactly one excited leg.
The polarization-resolved projection puts all three copies
of $S$ and all four copies of the central excited partner
in the single holomorphic oscillator of the third complex
plane. These are exact finite character calculations.
[`tests/test_heterotic_mirror_quartic_selection.py`](../tests/test_heterotic_mirror_quartic_selection.py).

Multiplication of the third torus coordinate by the primitive
cube root $\omega$ fixes each third-plane twisted label
modulo its lattice. The untwisted third plane has zero
momentum and no oscillator in these rows. The rotation
commutes with the point group and leaves the Wilson action
unchanged because its translation character is trivial on
the third torus. It sends a worldsheet map to one with the
same action and boundary labels. The right internal
momenta have no residual phase in that plane. The sole
left oscillator transforms by $\omega$, so the projected
correlator equals $\omega$ times itself and vanishes.
This applies to each of the six rows. The flavour choices
that solve the cubic F equations therefore also solve the
F equations from the quartic superpotential.
[Oscillator and picture-changing selection, arXiv:1107.2137, §§2–3](https://arxiv.org/abs/1107.2137).

## Every monomial supported solely on the six VEVs

The five Cartan equations express any neutral monomial on
these weight components as a product of the two monomials
$A_1BC_2S$ and $A_2BC_1S$. Let $k$ be the total
number of factors of these two quartics. There are $4k$
fields, $3k$ third-plane twists of angle $1/3$, and
$k$ left oscillators with holomorphic third-plane phase.
For the usual sphere amplitude with two fermions and
$4k-2$ scalars, the sum of right bosonized momenta in
the third plane before picture changing is $k-1$.
Each twisted scalar contributes $1/3$, each untwisted
one contributes zero and each of the two fermion substitutions
subtracts $1/2$. Right momentum conservation requires a net
correction of $-(k-1)$ from picture changes in that plane.
The coordinate derivative of the picture-changing insertion
carries the same rotation exponent as the change of right
momentum, since the supercurrent is invariant under the
rotation. The total coordinate exponent is therefore
$k-(k-1)=1$, again forbidden by $\omega$.

Thus the perturbative sphere superpotential restricted to
these six VEVs vanishes at every degree. Derivatives in
directions transverse to those VEVs have independent selection
rules. The quartic calculation controls them at degree four.
Higher-degree transverse terms and induced masses are open.
