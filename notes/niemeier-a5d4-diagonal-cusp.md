# A six-radius cusp of the diagonal $A_5^4D_4$ compactification

**Status: symbolic** for the equivariant embedding, lattice quotients
and extension orders. The large-radius interpretation uses the
standard Narain description of invariant moduli
[literature, arXiv:1703.05323, §§5–6](https://arxiv.org/abs/1703.05323).
All norms follow the repository conventions. The related construction
on the rootless model with a *second* order-three symmetry is
[dot's four-radius cusp](../agents/dot/MIXED-SIX-ROTATION-CUSP.md).

## An equivariant six-dimensional graph

The parent lattice $\Gamma$ has signature $(22,6)$, with compact
left norm positive and right norm negative. Write $g=(g_L,g_R)$
for the order-six integral twist. A right vector has coordinates
$(a,b,c;r_1,r_2,r_3,x)$, with $a+b+c=0$. The right $A_2$
cycles the first three entries. With $r=(r_1,r_2,r_3)$, the right
$D_4$ sends $r$ to $(-r_3,r_1,r_2)$ and $x$ to $-x$.
Define a rational map $J$ to the left coordinates as follows.

| Left block | Image |
|---|---|
| First and second $A_5$ | $(r,-r)/2$ in each |
| Third $A_5$ | $(a,b,c,0,0,0)$ |
| Fourth $A_5$ | zero |
| Left $D_4$ | $xe_1$ |

The two identical copies contribute $2(2|r|^2/4)=|r|^2$.
A six-cycle acts on $(r,-r)$ by the signed right three-cycle.
The last two nonzero pieces have the corresponding order-three and
order-two actions. Thus $J$ preserves the Euclidean norms and
intertwines the two twists. Its image is perpendicular to the two
left directions removed to make the noncompact four-dimensional
theory.

The graph $U_{\mathbb Q}=\{(Jy,y)\}$ has zero Narain pairings.
Its intersection $U$ with $\Gamma$ is primitive by construction
and has rank six. The opposite graph $\{(Jy,-y)\}$ is also invariant
and pairs nondegenerately with $U_{\mathbb Q}$. A Lorentzian boost
rescales these subspaces by $e^{-s}$ and $e^{s}$, with $s$ the
real deformation parameter, and fixes their orthogonal complement.
The momentum tower in $U$ becomes light at $s\to+\infty$, while
a charge with nonzero winding pairing with $U$ becomes heavy.
The boost commutes with the twist and keeps the right spinor action.
It is an explicit path among the invariant
[Cartan moduli](niemeier-a5d4-marginal-ascents.md).
The six directions being enlarged are internal. Their compact
large-radius limit does not identify additional Minkowski directions.

## The integral geometric and gauge data

The projection of $U$ onto the right has covolume 4 relative
to the right root lattice in the same coordinates. The sum of the
three integral eigensublattices for $\Phi_2,\Phi_3,\Phi_6$ in $U$
has index three. Here $\Phi_d$ denotes the cyclotomic polynomial
for primitive $d$-th roots of unity. The full integral torus action
has the following groups of discrete labels. Each group is the
torsion of the cokernel of $g^k-1$ on the momentum lattice, with
the same Smith factors on the dual winding lattice.

| Power $k$ | Torsion | Dimension of the fixed subtorus |
|---|---|---|
| 1 | $\mathbb Z/2\oplus\mathbb Z/6$ | 0 |
| 2 | $\mathbb Z/3$ | 2 |
| 3 | $(\mathbb Z/2)^4$ | 2 |

These labels count components of the linear geometric fixed loci.
The orbifold spectrum also requires the gauge and lift phases.

The positive definite quotient $K=U^\perp/U$ is even unimodular of
rank 16. Exact root enumeration gives two connected components
of 240 roots each, which identifies $E_8\oplus E_8$. The
induced actions on them have polynomials $\Phi_1^2\Phi_3^3$
and $\Phi_1^4\Phi_2^2\Phi_6$, respectively.
To test whether one can take gauge and momentum vectors independently
over the integers, choose lifts of the quotient basis. Write the row
action on $U^\perp$ as
$$
\begin{pmatrix}A&0\\ C&B\end{pmatrix}.
$$
A change of section by an integer matrix $X$ changes the coupling
$C$ by $XA-BX$. Exact integer reduction gives the order of the
class of $C$ as six for $g$, three for $g^2$, and two for
$g^3$. In particular no integral equivariant section exists for
any of these three powers at this cusp. This obstructs a description
with independent integral gauge and torus momenta in this
polarization. A rational section exists by averaging over the
finite group.

The boost tracks a parent torus with the specified linear action.
The cocycle of the lift and projected twisted vertex operators still
enter the interactions. In particular the torsion labels and the
gauge quotient alone cannot give the second derivative of the
three-oscillator cubic.

**Reproduction.** Run `pytest tests/test_niemeier_a5d4_cusp.py -q`.
The primitive embedding, Smith factors, root enumeration and extension
orders use exact arithmetic.
