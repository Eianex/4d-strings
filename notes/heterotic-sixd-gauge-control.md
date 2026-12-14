# The mixed gauge ascents can also couple in six dimensions

**Status `symbolic`** for the order-six frame, the weight and phase
census, the current-algebra pole and the irreducible gravitational
anomaly check. **Status `literature`** for cyclic heterotic level
matching and the interpretation of a projected current as a gauge
vector. We use the repository conventions with six noncompact
spacetime dimensions.

The [four-dimensional bound](heterotic-dimensional-test.md) assumes
that the order-six action is faithful on the geometric coordinates.
To test that hypothesis use two hexagonal tori with an opposite
one-third turn on them. The generator $g$ also acts on the two
gauge factors. Its cube is a pure gauge transformation of order
two. We ask whether there can still be a physical cubic connecting
the three ancestral sectors $g$, $g^2$, $g^3$.

## An order-six frame with a geometric order-three action

Write $V_1,V_2$ for the gauge shifts and $v$ for the two internal
tangent angles on the right, with roots of squared length two.
In units of one sixth take
$$
  6V_1=(3,3,2,-2,1,-1,0,0),\quad
  6V_2=(2,-2,0,2,-2,0,0,0),\quad 6v=(2,-2).
$$
The first gauge shift uses the two negative length-three cycles
and the two negative length-one cycles of the
[pure-gauge control](heterotic-dimensional-test.md#control-10d-mediante-un-giro-puramente-de-gauge).
The second uses two orthogonal $A_2$ Coxeter rotations on
coordinates 1–3 and 4–6. On each triple the shift is a root
divided by three. The geometric Cartan has two order-three
pairs, and the four transverse spacetime oscillators are fixed.
If the subscript of the cyclotomic polynomial $\Phi_d$
denotes the order of its primitive roots, the resulting factors
are
$$
  \Phi_1^8\Phi_2^4\Phi_3^4\Phi_6^2
  =(x-1)^2(x^2-1)^2(x^3-1)^2(x^6-1)^2 .
$$
Each factor $x^d-1$ is the characteristic polynomial of a cycle
of length $d$, giving precisely two cycles of each of the four
lengths. The two vectors in gauge coordinates have integer
entries and even coordinate sums, so they belong to the two
gauge lattices. The squares of the three integer vectors above
are 28, 16 and 8. Dividing their signed sum by 36 gives
$V_1^2+V_2^2-v^2=(28+16-8)/36=1$. Multiplication by six
gives the even integer required by level matching. The right
angles preserve the supercharges with equal internal spin signs.
[Cyclic heterotic shifts, arXiv:hep-th/9706158, §2](https://arxiv.org/abs/hep-th/9706158).

## A conserving triple and its current pole

At large generic torus radii the left geometric vacuum weights
for $g,g^2,g^3$ in units of $1/72$ are $16,16,0$.
The corresponding gauge weight floors are $44,32,36$ in the
same units. These follow from the minimum squared norms of
the shifted momenta in sixths, divided by 72. The total left
floors therefore leave $12,24,36$ units to reach one,
respectively $1/6,1/3,1/2$.

The following gauge momenta are projected at the common origin.
Each is obtained from a minimum-energy gauge momentum in its
sector by adding one root of the first factor. The right
internal spin entries shown for the two fermions and the vector
are also given in sixths.

| Sector | First gauge momentum times six | Second gauge momentum times six | Right internal charge times six |
|:---:|:---|:---|:---:|
| $g$ | $(-3,3,-4,-2,1,-1,0,0)$ | $(2,-2,0,2,-2,0,0,0)$ | $(-1,1)$ |
| $g^2$ | $(0,0,-2,2,-4,4,0,0)$ | $(-2,2,0,-2,2,0,0,0)$ | $(1,-1)$ |
| $g^3$ | $(3,-3,6,0,3,-3,0,0)$ | $(0,0,0,0,0,0,0,0)$ | $(0,0)$ |

All three gauge momenta sum to zero. The internal spin
charges of the two matter vertices cancel. With the six
spacetime coordinates complexified, their right spacetime
spin weights can be chosen as $(1,-1,1)/2$ and $(1,1,-1)/2$,
while the vector uses $(-1,0,0)$. These charges also sum
to zero. The two geometric twists are inverses and have a
nonzero two-point function at the common fixed point.

The $g^3$ leg has right spacetime vector polarization and a
left gauge current. Its inner product with the first gauge
momentum is $-36/36=-1$ in physical units. The free-boson
current acting on the first leg therefore has a simple pole
with the gauge momentum conjugate to the second leg.
The residue is nonzero and is a gauge vertex coupling the
vector to the hypermultiplet. The current algebra thus gives
a physical interaction with all three increments in this
six-dimensional example.
[Gauge current and vertex neutrality, arXiv:1107.2137, §2](https://arxiv.org/abs/1107.2137).
[Exact shell and pole checks](../tests/test_heterotic_sixd_gauge_control.py).

## Spectrum check and scope

The untwisted-geometric sectors $1$ and $g^3$ carry 168
projected gauge roots. They form two root systems of type
$D_7$, each with 84 roots and rank seven. Adding the sixteen
Cartans gives 184 vector multiplets. The one-polarization
hypermultiplet weight counts in order $1,g,\ldots,g^5$ are
$(236,72,198,80,198,72)$. The counts include two neutral
geometric hypermultiplets in sector 1. In the nontrivially
geometric sectors the two tori have three fixed labels each,
so the local multiplicities appear nine times.
There are 856 weights counting both charge conjugates,
hence 428 hypermultiplets weighted by representation dimension.
With one tensor multiplet the irreducible gravitational
anomaly relation gives $428-184+29=273$.
[Six-dimensional anomaly condition, arXiv:hep-th/9803072](https://arxiv.org/abs/hep-th/9803072).

This control retains the order-six oscillator pattern and
the cubic coupling while placing only the order-three part
of the symmetry on the geometry. The geometric hypothesis
in the four-dimensional bound is therefore substantive.
An interaction selection principle for four dimensions has
to distinguish the three geometrically twisted matter legs
from the gauge vertex exhibited here.
The [three-matter-leg bound](heterotic-dimensional-test.md#tres-patas-de-materia-con-una-acción-derecha-de-orden-menor)
does so by tracking the hypermultiplet polarizations of the
vertices, including on a leg with trivial right rotation.

## Local gauge and mixed anomaly factorization

**Status `symbolic`** for the Cartan trace polynomials.
Let $F$ denote the real gauge Chern roots in the parent
root metric, and write $s,t$ for its components along the
Abelian generators
$(0,0,1,-1,-1,1,0,0)$ and $(-1,1,0,-1,1,0,0,0)$
in the first and second factors respectively. The generators
are each orthogonal to the corresponding $D_7$ roots
and have squared norm four. Put $Q=\lVert F\rVert^2$ and
$B=s^2+st+t^2$. For the difference of the hyperino and
gaugino traces, with the hyperino polarizations counted
as above, the exact charge sums give
$$
 S_2=12Q+384B,\qquad S_4=192QB .
$$

To extend the check from one simple Cartan direction to
each full $D_7$, use Weyl invariance. At degree four the
two independent pure invariants are the square of the norm
and the primitive quartic. Evaluating the adjoint quartic
normalized by norm to the fourth at a root and at the sum
of two orthogonal roots gives 18 and 15, respectively.
The hyperino minus gaugino quartic vanishes at both
tests, excluding both pure quartics. The mixed terms
have only the degree-two invariant of each simple factor,
so the polynomial computed with one direction in each
factor determines the full expression.
[Exact trace tests](../tests/test_heterotic_sixd_gauge_control.py).

With $p_1$ the first Pontryagin class of the tangent
bundle, the ordinary index polynomial gives the gauge
and mixed contribution $S_4/24-p_1S_2/48$. In the
gravitational part the opposite chiral two-forms cancel.
The net spin-1/2 coefficient is 245 including the
tensorino, and the gravitino has opposite chirality.
Their index polynomial therefore gives $p_1^2/4$.
Consequently the local gravitational and gauge anomaly
polynomial factorizes as
$$
 I_8=\tfrac14(p_1-Q)(p_1-32B).
$$
This is the factorization needed for a tensor
Green–Schwarz term in this normalization.
[Index-polynomial conventions, arXiv:1408.5572, §A](https://arxiv.org/abs/1408.5572).
