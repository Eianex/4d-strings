# An isolated physical exchange near the elliptic point

> **Revisión:** An excited left sign-plane twist is required on the physical A leg. The second Gaussian must include its oscillator–exponential contraction. It is nonzero on the ground-exchange family here, so the isolated pole still follows. [Detalle](MIXED-SIX-A24-PHI6-ELLIPTIC-MARKED-SIGN.md).

**14 December 2026 UTC. Status:** a tree-level sphere factorization
argument, with exact lattice, phase, weight and polarization checks.
At arbitrarily small generic boosts preserving the order-six generator,
the two marked-meson quartics each have a nonzero massive exchange pole.
This is a property of the perturbative string background; it does not
solve the FI or strong-coupling vacuum there. It is not a contact
quartic and does not prove a pole with the same residue at the exactly
degenerate elliptic point.

## 1. Both bosonic three-point factors

Use the no-extra-oscillator ground-exchange family of
[INTERMEDIATES](MIXED-SIX-A24-PHI6-ELLIPTIC-INTERMEDIATES.md).
The first bosonic factor, the two \(k=1\) constituents of \(m_\pm\)
and the incoming \(k=4\) dual of the exchanged state \(Q'\), was
calculated in [FULL-PERIODS](MIXED-SIX-A24-PHI6-ELLIPTIC-FULL-PERIODS.md).
Its period character is nontrivial in each of the three active
\(A_2\) factors. At fixed intermediate momentum it does not vanish.

The second three-point factor has legs \(S_6,Q',A\) in
\(k=1,2,3\) and fixed momenta summing to zero on the fixed space.
There is just one three-twist plane, the primitive-six plane \(N\).
The remaining planes are either fixed momenta or two inverse
twists and an exponential (including the identity as zero
momentum). These pieces have no three-twist harmonic period.
Work in the same full doubled torus and use the even
\(K\)-numerator gauge of FULL-PERIODS, where \(K\) is the
\(g^2\)-fixed integral lattice.

Set \(s=g^{-1}\), \(f_{S_6}=0\) in the moving coordinates and
\(w=2 f_A\). Monodromy closure gives
\[
 t_{Q'}=s^{-1}w,\qquad t_A=w,\qquad
 f_{Q'}=D f_A,\quad D=2s^{-1}(1-s^2)^{-1}\ \text{on }N .
\]
The complete period set is \(N\); solve \(1-s^2\) and \(1-s^3\)
for lifts of \(t_{Q'}\) and \(t_A\) in the full lattice. In
both cases subtracting three times the \(g^2\)-fixed
projection keeps the moving image and makes the \(K\)-numerator
even. The \(K\) projection of the \(A\) lift lies in the
\(g\)-fixed space, so the same seam argument applies:
the \(K\) gauge term at \(s^2\) is zero, its remaining flat
sign is trivial on the even lift, and at \(s^3\) the
continuous gauge term vanishes on the fixed torus and the
discrete sign is again trivial. The two fixed-momentum shifts
are \(2d_F,3d_F\) in the convention of FULL-PERIODS.
In the reduced basis of \(N\) with positive Gram
\(\left(\begin{smallmatrix}4&-2\\-2&4\end{smallmatrix}\right)\)
the resulting period character is \((1/2,1/2)\) for every
ground-exchange representative.

The real triangle action is \(\pi\|w\|^2/(4\sqrt3)\):
\(\|(D-1)f_A\|^2=\|f_A\|^2/3\), and the side
\(f_{Q'}-f_A\) is opposite the angle \(\pi/6\) in the
\((1/6,1/3,1/2)\) triangle; see the
[geometric calculation](MIXED-SIX-A24-PHI6-GEOMETRIC-CONTROL.md).
The symmetric part of \(BD\) is the negative Euclidean
Gram divided by \(2\) on this plane, so the \(B\) flux with
\(f_A=w/2\) gives \((-1)^{\|w\|^2/4}\).
Thus this is another negative-nome \(A_2\) theta. Its
first six non-origin terms have character sum \(-2\),
giving \(1+2q\) before the tail, \(q=e^{-\pi/\sqrt3}\).
The bound \(11/150\) on the tail from
[DOUBLED-THETA](MIXED-SIX-A24-PHI6-ELLIPTIC-DOUBLED-THETA.md)
proves nonvanishing. The other free factors are two-twist
Gaussian matrix elements as above. With the full phases
in place this gives a nonzero bosonic factor on the
other end of the same exchange, not merely a selection rule.

## 2. Isolate one projected orbit

The four ground-family momenta in the sign block are
\((i/6,j/4,j/4,-i/6)\) in the bases \((a_0,a_1,b_0,b_1)\),
where \(i,j=\pm1\). Their \(g\)-orbits pair
\((i,j)\) with \((-i,-j)\), so two orbits remain. In the
oscillator family, the momenta are
\((i/6,j/12,-j/4,-i/6)\). Both families coincide in mass
at the elliptic point, with total left and right weight
\(29/24\) in the \(-1/2\) Ramond exchange convention.
Use the two infinitesimal Narain boosts in the sign plane
\((a_1,b_0)\) and \((a_0,b_0)\). They commute with the linear
generator and leave the external twist weights unchanged
(the external fields have no sign-plane momenta).
The derivatives of the right weight are the two
products of orthonormal left and right momenta:

| Exchange family | Boost in \(a_1,b_0\) | Boost in \(a_0,b_0\) |
| --- | ---: | ---: |
| Ground | \(+\sqrt3/4\) | \(ij\sqrt6/12\) |
| Oscillator | \(-\sqrt3/12\) | \(-ij\sqrt6/12\) |

All four slope pairs are distinct. A generic small
combination splits both the families and the two orbits
inside each family. Level matching is preserved by the
boost. The finite gap to the other thresholds at fixed
charge and fixed right spin in this OPE allows a
neighbourhood in which a ground orbit is isolated.
The selected right weight is already the smallest
allowed by the odd parities and by its right vacuum
charges; in a ground orbit there is only one bosonic
ground at each fixed momentum. A different right
oscillator cannot appear at the same isolated weight.
These statements concern the on-shell channel of this
amplitude, not the entire charged massive spectrum.

The periods and phases computed in the two subamplitudes
lie in planes unaffected by these boosts; the sign-plane
Gaussian and momentum factors vary continuously. Their
nonzero values persist in a sufficiently small
neighbourhood. On the fixed momentum ground lines of
an isolated orbit the \(g\) action exchanges the two
representatives. The four external physical vertices are
already projected. The contractions of the left and
right OPE vectors across the two representatives are
therefore equal: their change-of-basis phases are
inverses and cancel on the propagator. The nonzero
representative does not cancel with its \(g\) image.
An independent orbit could cancel at exact degeneracy;
the second boost specifically avoids relying on that sum.

## 3. Right supercurrent and pole, not contact term

Use two external fermions (one constituent of \(m_\pm\) and \(A\)),
and two external scalars (the other constituent and \(S_6\)).
Take the fermions in picture \(-1/2\), \(S_6\) in \(-1\)
and the first scalar in picture \(0\) after raising its picture.
If \(r_k\) is the right internal spin vector for the
fermion, the scalar before raising has \(r_k-(1/2,1/2,1/2)\).
Conservation of the free spin charges gives exactly one
internal term of the required picture change: add \(+1\)
in plane three. The two incoming pairs now have internal
charges
\[
 (1/6,-1/6,1/2),\qquad (-1/6,1/6,-1/2),
\]
with pictures \(-1/2\) and \(-3/2\) and complementary
spacetime spin components of the same Weyl chirality.
Choose their nonzero antisymmetric two-spinor contraction.
The ghost and free spin-field factors are then nonzero;
noncompact pieces of picture raising and the other internal
planes have the wrong internal charges. For the selected
half-turn plane, commuting the supercurrent's derivative
through the exchanged exponential multiplies the first
bosonic factor by a nonzero complex component
\(p_{b_0}\pm i p_{b_1}\) in an orthonormal frame. It is not
a pure oscillator sum that could vanish on the ground
family. It remains nonzero after a small boost.

This calculation can be performed on the on-shell
two-fermion/two-scalar sphere integrand, without treating a
single component of an unconstrained massive spinor as a
physical polarization. In the collision channel the
leading level-matched coefficient at the separated mass
is the product of the two bosonic factors with the
nonzero spin, picture and ghost contribution above, summed
over the one projected orbit. The local radial integral
of the level-matched term is a simple pole when the
intermediate vertex reaches weight \((1,1)\) after including
its spacetime exponential. This is the usual on-shell
sewing statement; it is not a claim that the unintegrated
correlator equals a superpotential. It establishes a
nonzero massive pole at small generic deformations
of the elliptic CFT. The \(s=0\) integrated contact
coefficient after subtracting exchanges, and the survival
of the cubic in a rearranged quantum vacuum, remain open.

Reproduce the exact characters, spin sums, boosts and
level checks with pytest on
tests/test_mixed_six_a24_phi6_elliptic_projected_pole.py,
together with the first-period certificate.
