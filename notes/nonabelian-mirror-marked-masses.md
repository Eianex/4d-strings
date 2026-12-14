# Marked modes on the mixed-hypercharge direction

**Status `symbolic`** for the refined third-torus phases, mass
selection and fixed-point matching. **Status `heuristic`** for the
sphere amplitude at large area and the geometric inversion rule.
The calculation concerns the [six-field power-series direction](nonabelian-mirror-transverse-flatness.md)
with the hidden Abelian charge $T$ preserved.

Denote the original three legs by $P,Q,U$ in oscillator order
$1/6,1/3,1/2$. The left oscillators of $P$ and $U$ are
on the antisymmetric coordinate of the first two tori. The
oscillator of $Q$ is holomorphic on the third torus. This note
chooses a different fixed-point flavour of $Q$ while retaining
the same oscillator and gauge weight.

## An all-degree filter for the quadratic masses

In the odd sectors the third rotation by $\omega$ can permute
fixed components. To split the projected scalar spectrum into
its three geometric phases, insert successively the identity,
$\omega$ and $\omega^2$ in the affine fixed-component trace.
Include the oscillator phase in the same trace before doing
the three-term Fourier projection. The shifted scalar
right momentum is added afterward. Summing the three
eigenspaces recovers every scalar weight of the mirror.
The chosen $P,Q,U$ have geometric phases $1,\omega,\omega^2$.
Here “geometric” includes the oscillator and fixed-component
parts and excludes the right fermion phase.

The Cartan solution for VEV powers now uses the sum of the two
external weights. The centre, affine translation and rotation
constraints remain constant upon adding either neutral quartic.
The census gives the following necessary possibilities for
mass terms. Degree includes the two external fields.

| Leg | Phase | Partner class and oscillator level in sixths | Copies | Lowest candidate degree |
|:---:|:---:|:---|---:|---:|
| $P$ | $1$ | class 8, level 1 | 1 | 5 |
| $Q$ | $\omega$ | class 1, level 2 | 4 | 3 |
| $Q$ | $\omega$ | class 4, level 2 | 3 | 3 |
| $U$ | $\omega^2$ | class 8, level 1 | 1 | 3 |
| $U$ | $\omega^2$ | class 6, level 0 | 1 | 6 |
| $U$ | $\omega^2$ | class 6, level 3 | 3 | 6 |

The class and oscillator columns refer to the partner. The
degree-two terms are absent at the massless orbifold point.
At lowest degree the full finite holonomy rule also removes
the class 1 candidate for $Q$. The class 4 candidate uses
$S$ as the VEV and has three holomorphic third-plane
oscillators. Its phase under $\omega$ is one. The two
terms with $C_1,C_2$ are already excluded by $\omega$.
This explains why the third rotation alone cannot protect
the middle leg. [Exact mass selection tests](../tests/test_heterotic_mirror_marked_masses.py).

## Fixed-point choice and cubic protection

Let $f=(1/3,2/3)$ in the hexagonal basis on one torus.
The marked $P$ has all three fixed coordinates at the origin.
For $U$, the three nonzero third-plane order-two labels
belong to one projected orbit. Its geometric phase under
$\omega$ is $\omega^2$. The third-plane inversion
$z_3\mapsto -z_3$ fixes each of these labels individually.

The central $Q$ has four projected geometric flavours.
Two have first-two-torus labels $(f,-f)$ or $(-f,f)$
and third-plane labels $f$ or $-f$. The third inversion
exchanges these two projected orbits. Take their inversion-odd
linear combination, where oddness refers to the fixed labels
before including the oscillator. For $S$ take its origin
flavour, which has even fixed-label inversion.

* There is no cubic mass source for $P$ in the required
  gauge and affine sectors.
* In the candidate $QSS'$, the two class 4 rotations have
  opposite noncentral parts. On each of the first two tori
  the two nontrivial twists are conjugate. The $Q$ label
  must match the corresponding class 4 fixed label, which
  is zero there. The off-origin choice fails the space-group
  product condition. The exact lift count checks this even
  before the oscillator correlator.
* The only cubic mass candidate for $U$ uses $S$ and
  a primitive level-one partner. Its phase $1$ under the
  third rotation forces its oscillator to the first two
  tori, since its third order-six fixed label is unique.
  The third inversion fixes both external geometric labels
  and the $S$ origin, and the right momentum sum vanishes.
  The single third-plane oscillator on $S$ is odd, so
  the amplitude is zero.

The first possible mass degrees are now bounded below by
5, 7 and 6 for $P,Q,U$ respectively. Those bounds follow
from the selection and the allowed increments of four in the
operator degree. They do not predict masses at those degrees.

## The original cubic with the new middle flavour

In the $PQU$ channel there are twelve compatible original
label triples for the off-origin middle flavour, each with
three compatible lifts to the cover. On the first two tori
the double cover still has three twists of angle $1/3$.
The three labels are now $0,f,-f$, so the constant map is
absent. As their angle sum is one, the finite-action classical
maps are holomorphic. The antiholomorphic left oscillator at
$U$ only contributes through the quantum contraction with
the oscillator at $P$. The contraction is the same normalized
local coefficient $-1/3$ as in the
[original double-cover calculation](nonabelian-heterotic-six-a.md#la-cubierta-del-intercambio).
The unexcited factor on the two exchanged tori is a theta sum
over nonempty classical sectors. At zero antisymmetric tensor
it has positive weights. The three Wilson-related lifts have
the same phase for the marked momenta because all three are
neutral under the added translation embedding.

The third torus has the same linearly excited theta sum as
in the original Yukawa, with the nonzero third-plane labels
and the projected order-two phase. The inversion exchanges
$f$ and $-f$ and reverses the sign of that linearly excited
factor. The inversion-odd combination of $Q$ makes the two
contributions add. Equivalently, on each projected orbit the
paired geometric contributions transform with the inverse of
the vertex phase. Thus the cubic with the new middle flavour
is nonzero at sufficiently large finite areas under the same
free-field and affine lift assumptions as the original.
The argument gives a nonzero starting coefficient and no mass
linear in the VEVs for any of the three legs. It does not fix a
mass eigenstate Yukawa at higher order.
[Twist correlators and oscillator selection, arXiv:1107.2137, §§3.2–3.4](https://arxiv.org/abs/1107.2137).
