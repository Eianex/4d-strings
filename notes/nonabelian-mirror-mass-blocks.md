# Three unpaired light combinations in the marked mirror channel

**Status `symbolic`** for the projected weights, their discrete
charges and the Hessian dimension bounds. **Status `heuristic`**
for their application to the formal tree-level string effective
theory. We use the [six-field power-series solution](nonabelian-mirror-transverse-flatness.md)
and the [fixed-point choice of the marked legs](nonabelian-mirror-marked-masses.md),
with the hidden Abelian charge $T$ preserved.

## Preserving the third-torus inversion

Choose the fixed-label flavour components of the six VEVs even
under inversion of the third complex coordinate. This is possible
for all six fields. The dimensions of the corresponding flavour
spaces are $4,2,1,2,2,2$, in the order $A_1,A_2,B,C_1,C_2,S$.
The $S$ oscillator has an extra minus sign under inversion. Its
origin flavour is even under inversion of the fixed labels and
lies in the dimension-two space counted for $S$.

Both flavours of $X$ and the two common cubic orbits used in the
implicit function theorem have even fixed labels. Thus the cubic
map on the dimension-four $A_1$ space still has rank two at
large finite areas. The implicit corrections to $A_1$ can be
made within this space. Both $C$ fields remain in the
dimension-two even space and can be chosen orthogonal. The
complexified Cartan correction to the D terms preserves the
inversion assignments.

## Charges of the mass blocks

Let $\rho$ be rotation by $\pi/3$ of the third torus. It equals
inversion composed with rotation by $4\pi/3$, so it preserves
both the point group and the Wilson line. For each twisted sector
we insert each of its six powers into the geometric fixed-component
and oscillator traces. Fourier projection gives the multiplicity
at each geometric phase $\exp(2\pi i m/6)$. Phases differing by
three sum to the previously computed third-rotation multiplicity.

In units of $1/36$ turns a chiral scalar transforms by the phase
charge (6m-	heta), where (	heta) is six times the third-plane
fractional twist angle. The right scalar momentum accounts for
the minus (	heta). The superpotential has phase charge $-6$.
The combined rotation is obtained by subtracting the Cartan
phase $4b_L-2a_R-4b_R-4a_D$ from this charge, using the
weight conventions of the [D certificate](nonabelian-mirror-hypercharge.md).
The VEVs all have combined charge zero. This uses $m=0$ on
the nonoscillating VEVs and $m=1$ on $S$.
[Geometric rotation and right momentum, arXiv:1107.2137](https://arxiv.org/abs/1107.2137).

Two more discrete charges survive on the support. Write $a$
for the affine translation label and $j$ for the third entry
of the point-group rotation. With $A=b_L+a_R+2b_R$, the
combined charges $a-A$ and $j-A+a_D$ are read modulo three.
The exchange parity is also preserved. These three charges
sum to zero on any mass pair. Pairing requires opposite
unbroken gauge weights and rotation charges summing to
$-6$ modulo 36. Untwisted chiral fields have $Y=T=0$
in these backgrounds, so they cannot add partners to these blocks.

| Starting leg | Gauge charges $(6Y,T)$ | Geometric $m$ | Fields with the same residual charges | Fields on the opposite side |
|:---|:---:|:---:|---:|---:|
| $P$, ascent $1/6$ | $(-2,9)$ | 0 | 2 | 1 |
| $Q$, ascent $1/3$ | $(2,0)$ | 4 | 4 | 4 |
| $U$, ascent $1/2$ | $(0,-9)$ | 2 | 2 | 1 |

The $Q$ phase includes its inversion-odd fixed-label combination
and its inversion-odd oscillator. The table counts fields before
removing the complexified gauge orbit. The two $P$ fields both
carry one primitive oscillator. One has affine label zero and the
other label one. The two $U$-side fields have oscillator levels
$1/2$ and $1/6$. The four $Q$-side fields have oscillator
level $1/3$.

## The Goldstone direction and the massless lower bound

The $P$ and $U$ blocks have at most rank one. Their states
carry nonzero $T$ while the gauge roots are $T$-neutral, so
the kernel on each two-dimensional side contains at least one
physical chiral field. The $Q$ block has a broken spectator
root on its opposite side. In spectator Dynkin coordinates this
is the lowering root $(1,-2)$. It acts on the $S$ VEV in
its triplet, going from $(-1,1)$ to $(0,-1)$. No root has
the charges of the $Q$ side. The exact charge and character
calculation is in `tests/test_heterotic_mirror_mass_blocks.py`.

To see the effect on the Hessian, differentiate gauge
invariance of the superpotential $W$. For any gauge generator
$t$ acting linearly on fields $\phi$, gauge invariance gives
$W_i(t\phi)_i=0$. At a point with all $W_i=0$, the differentiated
identity is $W_{ji}(t\phi)_i=0$. Thus the nonzero orbit direction
on the opposite side of the $Q$ block is in the Hessian kernel.
It is eaten by the massive vector multiplet. The other side
still has dimension four, with no corresponding gauge orbit
direction. Its rank is at most three, so at least one physical
chiral field remains massless in this block as well. The argument
applies to the full formal Hessian and does not assume values
for its allowed entries.

## First entries for the primitive block

Let $P_0,P_1$ denote the two primitive fields by affine label
and $P'$ their single allowed partner. Write
$I_1=A_1BC_2S$ and $I_2=A_2BC_1S$ for the two neutral
weight monomials. Solving gauge neutrality gives the powers
for $P_0P'$ by multiplying $S^{-1}$ by products of $I_1,I_2$.
For $P_1P'$, use $(BS)^{-1}$ instead. The inverse powers
here only encode solutions to the charge equations. An actual
operator must have nonnegative powers in every field.
The lowest two VEV products are $A_1BC_2,A_2BC_1$ for $P_0P'$
and $A_1C_2,A_2C_1$ for $P_1P'$.

If the degree-four coefficient for $P_1P'$ is nonzero on the
chosen vacuum, the light eigenline approaches $P_0$ as all
VEVs scale to zero. This follows because the $P_1$ entry then
starts at order two in the VEV scale and the $P_0$ entry can
only start at order three. The dimension bounds alone leave
the orientation of each light field and the cubic coupling
among the three light eigenvectors undetermined. The four-point
coefficient for $P_1P'$, including its restriction to the
cubic F-flat flavour kernel, is open.
