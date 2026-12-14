# A perturbative power-series vacuum with mixed hypercharge

**Status `symbolic`** for the projected spectrum and the finite
all-degree selection on the six scalar weight spaces. **Status
`heuristic`** for the geometric rotation of the worldsheet and
the large-area rank of the cubic tensor. The power-series solution
then follows by the implicit function theorem in the massless
tree-level effective theory with canonical D terms.

The six scalar spaces $A_1,A_2,B,C_1,C_2,S$ are the first six rows
of the [mixed-hypercharge certificate](nonabelian-mirror-hypercharge.md).
They preserve the visible Standard Model Lie algebra, hidden $E_6$
and a hidden $U(1)_T$. The two extra VEVs that would break $T$
are set to zero here.

## A finite test for infinitely many degrees

Let $\rho$ rotate the third torus by $\omega=e^{2\pi i/3}$.
In the even sectors this fixes the third-plane labels modulo
lattice translations. In the untwisted third plane the relevant
states have zero geometric momentum. The Wilson line on the first
two tori is unchanged by $\rho$.

A scalar with rotation label $j$ in the third torus has third
twist angle $j/3$, with $j=0,1,2$. Its bosonic vertex has
bosonized right momentum $j/3$ in this plane. If the third-plane
oscillators have total geometric exponent $m$, its scalar phase
under $\rho$ is $\exp(2\pi i(m-j/3)/3)$. In tripled units
its charge is therefore $3m-j$ modulo nine. The chiral
supersymmetry relation between the two fermion vertices and their
scalar partners gives a superpotential charge of $-3$ in these
units. The six VEV spaces have charges $(-1,-1,0,-1,-1,2)$.
They equal the charges of the Cartan combination with coefficients
$(2,-1,-2,-2,0)$ on the rows $(b_L,a_R,b_R,a_D,b_D)$.
Thus a rotation followed by the inverse gauge transformation
acts trivially on the VEVs and still rotates the superpotential.
[Worldsheet rotation and H momentum, arXiv:1107.2137, §2](https://arxiv.org/abs/1107.2137).

For a possible transverse field, let $(h,r_1,r_2,d_1,d_2)$
be minus its five Cartan charges in these coordinates. Gauge
neutrality gives one compatibility equation
$d_2=h-d_1-r_1-2r_2$. The general integer solution for the
VEV powers is
$$
  (0,0,h,r_2,r_1+r_2,h-d_1)
  +a_1(1,0,1,0,1,1)+a_2(0,1,1,1,0,1).
$$
Here $a_1,a_2$ are the powers of $A_1,A_2$. A term in the
superpotential requires all six powers to be nonnegative.
The last two vectors are the powers of the two quartics.
Each has zero combined rotation charge and contributes zero
modulo three to the central phase and the affine translation
label. The necessary discrete tests consequently depend only
on the displayed base vector even when that vector has negative
entries.

Only an even sector can source a transverse F term, since the VEVs
all have even point-group holonomies. We project the oscillators
by their third-plane phases on all even twisted sectors, keeping
neutral weights. The only possible transverse weight is the
central external $X$ already found at cubic order. It has two
copies, no oscillator and affine label one. Untwisted chiral
geometric moduli are the two invariant Kähler deformations.
The central rotation removes untwisted complex-structure
deformations, and the independent third rotation preserves
the Kähler deformations. The dilaton is neutral as well.
There is no neutral untwisted gauge chiral multiplet, since the
neutral gauge currents are invariant under the central element
while right chiral matter acquires a nontrivial central phase.
These untwisted fields have rotation charge zero, which removes
them from the transverse equations. The twisted result is
reproduced by
`tests/test_heterotic_mirror_transverse.py`.

For $X$, the nonnegative powers reduce to
$$
 (a_1,a_2,a_1+a_2-1,a_2,a_1,a_1+a_2-1),
 \qquad a_1+a_2\geq1.
$$
The complete first-E8 Cartan condition requires $a_2$ even
because the number of momenta equal to either $+2r$ or $-2r$
in sixths is $2a_1+3a_2-2$. Thus the first source is
$A_1C_2X$. The next possible transverse terms have degree at
least seven, including $A_2^2BC_1^2SX$ and terms with an
extra $A_1BC_2S$ factor. Only the two $F_X$ components
remain at every degree. The coefficients at degrees above
three are not needed for the following existence argument.

## Solving the two equations and restoring D-flatness

Choose $C_2$ with nonzero components in the two common
fixed-point orbits of the [central cubic](nonabelian-mirror-cubic-flatness.md).
Choose an orthogonal nonzero $C_1$ from the same flavour
multiplet, since the two weights use different copies.
For the two $A_1$ flavours on those orbits, the constant
classical maps give two nonzero diagonal entries in the
cubic coefficient map to the two $X$ flavours. The two
off-diagonal entries require nonconstant maps. Their classical
actions are positive and scale with the torus areas. At zero
antisymmetric tensor and sufficiently large finite areas the
diagonal minor is nonzero. The cubic map has rank two.
[Large-area $Z_3$ Yukawa terms, arXiv:hep-th/9110060](https://arxiv.org/abs/hep-th/9110060).

Take a nonzero $A_1$ flavour in its three-dimensional kernel,
rescale its norm to the D certificate, and scale all six VEVs
by a parameter $\lambda$. Write the two F equations after
division by $\lambda^2$. At $\lambda=0$ their derivative
with respect to the two chosen $A_1$ coordinates is the
invertible cubic minor. The formal implicit function theorem
allows those two coordinates to vary as power series in
$\lambda$, starting with corrections of order $\lambda^4$.
The other VEVs can stay nonzero. For a convergent effective
superpotential the ordinary local implicit function theorem
gives the corresponding analytic solution.

The changed $A_1$ norm can be compensated by a real
complexified-Cartan rescaling. On the four independent
broken Cartans the derivative of the rescaled canonical
D terms is twice the Gram matrix of the VEV charges,
weighted by their positive squared norms. It is invertible.
The rescaling preserves the F equations by gauge covariance
and leaves every field in a single weight direction, so the
root D terms vanish as well. This gives a perturbative
supersymmetric solution of the tree-level massless equations.
[Gauge orbits and D-flatness, arXiv:hep-th/9506098, §II](https://arxiv.org/abs/hep-th/9506098).

The argument leaves open the convergence of the sphere
series as a string background, quantum stability and the full
mass matrices. The cubic analysis excludes a mass linear in the VEVs
for the $1/6$ leg. A choice of the $S$ flavour can protect the
$1/2$ leg at the same order, and a candidate mass for the $1/3$
leg survives the rotation. The masses and normalized coupling
in the deformed background are separate questions.
