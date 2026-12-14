# A nonzero local meson coupling near an enhancement locus

**14 December 2026 UTC. Status:** tree-level Wilsonian matching, using
the exact period factors and a finite, \(g\)-preserving Narain
deformation. Each quartic has a nonzero meromorphic term near the
specified enhancement locus. This is not a calculation of the
quartic's value at the original elliptic point, a solution for the
FI or strong-coupling vacuum, or a mass calculation for the marked
vibrations in a rearranged vacuum.

## 1. Bring an isolated intermediate chiral pair to zero mass

Take either orbit of the ground exchange in
[PROJECTED-POLE](MIXED-SIX-A24-PHI6-ELLIPTIC-PROJECTED-POLE.md).
Write \(t\) for the part of its momentum in the sign block, so
\[
 t=(i/6,j/4,j/4,-i/6) \quad\text{in } (a_0,a_1,b_0,b_1),
 \qquad i,j=\pm1.
\]
At the elliptic point \(\|t_L\|^2=11/12\) and
\(\|t_R\|^2=5/12\). The difference \(1/2\) is positive. Both
directions in the two-plane spanned by \(t_L,t_R\) are odd
under \(g\). A boost in that plane with rapidity
\(-\operatorname{artanh}\sqrt{5/11}\) sets \(t_R\) to zero
at finite distance, without changing the linear symmetry.
The left fixed momentum plus the left twist weight is \(3/4\).
The boosted \(t\) is purely left with weight \(1/4\), so
the ground exchange becomes massless. The opposite sign
of \(t\) is its \(g\)-image, not an independent extra copy.
Its conjugate sector supplies the vectorlike partner.

An additional positive direction perpendicular to \(t\)
can be chosen generically on this locus. The left positive
plane must contain \(t\); requiring that it contain another
nonparallel momentum is a proper sublocus. In a bounded
neighbourhood and at bounded conformal weight, discreteness
of the lattice gives only finitely many candidate momenta
for the external charges here. Thus the genericity
qualification can be enforced without opening a different
dimension or assuming that the rest of the full spectrum
is unchanged.

For this matching it matters whether another charge channel
of the same quartic becomes massless simultaneously. Denote
the two constituents of \(m_\pm\) by \(L_m,R_m\); \(S_6\)
is the third \(k=1\) field and \(A\) is in \(k=3\). All
pairings can be checked on the side with two \(k=1\) fields,
with possible exchange in sector \(k=2\). For momenta
parallel to \(t\) in the sign block, the exact tests are:

| Pair | Left fixed plus twist weight | Parallel massless candidates |
| --- | ---: | --- |
| \(L_m R_m\) | \(3/4\) | \(+t,-t\), one orbit |
| \(L_m S_6\) | \(1\) | Would require zero sign momentum, which is not in this affine lattice fiber |
| \(R_m S_6\) | \(13/12\) | None |

For the first line the left weight along \(\lambda t\)
is \(3/4+\lambda^2/4+N_L\); any positive left oscillator
weight is at least \(1/3\), hence \(\lambda=\pm1\).
The tests verify both admissibilities and the exclusion of
the zero momentum in the second line in the full affine
lattice \(q_0+E_2\Gamma\), for each of the two mesons.
Thus no other crossed exchange in these charge channels
need share this zero mass. This is an amplitude-channel
statement, not an assertion that the entire compactification
has only one changing mass.

## 2. Two massless superpotential vertices on the locus

The bosonic parts of the two three-point factors were
computed in [FULL-PERIODS](MIXED-SIX-A24-PHI6-ELLIPTIC-FULL-PERIODS.md)
and [PROJECTED-POLE](MIXED-SIX-A24-PHI6-ELLIPTIC-PROJECTED-POLE.md).
Their nonzero period factors live in the order-three and
primitive-six directions, all unaltered by the sign-plane
boost. In the sign plane there are two inverse twists and
an exponential at each vertex; its ground-state Gaussian
is finite and nonzero also at zero right momentum. The
boost does not alter the integral affine charge relation
or the gluing characters, and the external twisted fields
remain at the same weights.

At the massless locus no picture raising is needed in
either cubic: use two left-handed Ramond fermions at
\(-1/2\) and a scalar at \(-1\). With the same internal
spin conventions as the pole calculation, the \(L_m,R_m\)
fermion–scalar pair has spin sum
\((1/6,-1/6,-1/2)\), canceled by the left-handed \(k=4\)
fermion. The \(A,S_6\) pair has sum
\((-1/6,1/6,-1/2)\), canceled by the left-handed \(k=2\)
fermion. Both couplings have the nonzero Weyl contraction.
The g-orbit is still long, since \(g t=-t\ne t\).
Level matching fixes its \(g^2\) stabilizer phase as in
the elliptic census. In the two three-point factors the
invariant orbit sum adds the images of the same
nonzero component; there is no second degenerate orbit
at a generic point of this locus in the charges above.
Thus for the chiral pair \(Q',\widetilde Q'\) there are
nonzero tree Yukawas at the wall:
\[
  W\supset Y_{m}\,\widetilde Q' L_mR_m+
             Y_A\,Q' A S_6 .
\]
This inference uses the two light chiral vertices, not a
limit of the zero-picture derivative in the four-point
amplitude. That derivative is part of the massive
exchange numerator and vanishes at zero right momentum;
it does not null either of these massless-picture Yukawas.

## 3. What is nonzero locally

Move slightly away from the locus along the sign-plane
moduli. The two chiral fields have a nonzero
superpotential mass \(m(z)\) which tends to zero at the
locus, with \(z\) denoting the deformation. In the
four-dimensional tree effective action which retains
the pair, there are the two couplings above and
\(m(z)Q'\widetilde Q'\). In the Wilsonian action **below**
this mass, eliminating \(Q',\widetilde Q'\) adds
\[
 W_{\rm low}\supset
 -\frac{Y_m(z)Y_A(z)}{m(z)}\, L_mR_m A S_6 .
\]
The two numerators are nonzero on the wall. The other
tree exchange channels do not develop this massless
intermediate at the generic point just checked; their
terms and the regular contact terms cannot cancel the
singular coefficient. The matching is at tree level,
at energies below \(|m(z)|\), in a basis of external
chiral fields regular across the locus. At the locus
itself the pair must instead be kept. In S-matrix terms
one removes massless exchanges when matching the
low-energy contact coefficient; the analytic expansion
of a **massive** exchange is precisely one of the
contributions to the local Wilsonian interaction.

This shows there is a nonzero local quartic in the
order-six perturbative family and identifies its origin.
The two mesons could still combine so as to cancel the
source on a particular strong-sector solution. Nothing
here establishes which solution is chosen, a mass shift
of the three marked vibrations, or four intrinsic
spacetime dimensions.

## 4. Why this is not a vacuum with all three original legs light

The original marked \(Q\) is **not** the state \(Q'\) made massless
above. Its sign momentum is \(q=a_1/6\) in the same basis (the
two marked choices differ in their other fixed charge).
For the ground exchange vectors the sign-plane Gram matrix of
\(q,t\) is
\[
  \begin{pmatrix}1/3 & j/2\\ j/2 & 1/2\end{pmatrix},
  \qquad \det=-1/12 .
\]
Thus they cannot both lie in the same positive left plane.
If \(Q'\) becomes massless at the chosen wall, the original
\(Q\) has \(\|q_R\|^2\ge1/6\), since the part of \(q\)
orthogonal to \(t\) has norm \(-1/6\).
The enhancement argument therefore stays outside the locus
where the original three legs are all light.

There is also a useful exact obstruction to applying the
preceding *pole-splitting* argument unchanged on that locus.
For the opposite sign of \(j\), the oscillator family
momentum \(t_{\mathrm{osc}}\) differs from its ground-family
partner by \(t-t_{\mathrm{osc}}=2j q\). Any boost keeping
\(q_R=0\) gives the two partners identical right momenta
and hence the same mass. They must be combined rather than
separated by such a boost. The local Wilsonian coefficient on
the three-light-leg locus, including the original elliptic
point, is consequently not inferred from the enhancement proof.

More generally, on the \(Q\)-light locus this exchange
channel has a lower mass bound. For a right vacuum write
the odd sign-plane indices as \(d_0,d_1,e_0,e_1\) in
the norm \(6,12,-4,-6\) basis. Full gluing gives
\(d_0+e_1=0\bmod6\), both for the displayed seed and for
the entire fixed-\(F\) moving lattice. If \(N_L=n/3\)
is the left excitation weight, level matching then gives
\[
 2d_0^2+d_1^2-3e_0^2-2e_1^2=6-8n,
 \qquad d_1^2\equiv n\bmod3 .
\]
Here \(H(q,t)=d_1/6\) and \(H(q,q)=1/3\).
For \(n=0\) the odd \(d_1\) has \(|d_1|\ge3\), and the
part of \(t\) orthogonal to \(q\) has norm at most
\(1/2-3(1/2)^2=-1/4\). For \(n=1\) the same bound follows
from \(-1/6-3(1/6)^2=-1/4\). For \(n\ge2\) it already
follows from the norm of \(t\) alone. Any right excitation
in this fixed spin channel costs at least \(1/3\).
Consequently \(\alpha' M_{\mathrm{ex}}^2/4\ge1/8\) for
this channel when the original \(Q\) is kept light.
This lower bound prevents using a singular massless
exchange to establish the value on that locus; it is not
a bound on the masses in other channels or sectors.

Reproduce the affine and spin checks with pytest on
tests/test_mixed_six_a24_phi6_elliptic_massless_wall.py.
