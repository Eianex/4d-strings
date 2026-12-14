# The optional four-field source has no massless exchange to subtract

> **Revisión:** El cálculo posterior con la pata A física demuestra que esta esfera es cero: su creación izquierda de nivel 1/2 queda sola entre dos reflexiones. Las cotas cinemáticas de esta nota siguen siendo válidas, pero ya no hay que integrar este componente. [Detalle](MIXED-SIX-A24-PHI6-ELLIPTIC-MARKED-SIGN.md).

**Status:** exact kinetic bounds and absence of physical massless
residues for the indicated two-fermion amplitude, plus analytic
periods of one right-moving block checked numerically. The integrated
amplitude and the induced local coupling are not yet known.

Use the optional \(A S_1 n_1\) source from
[the marked-mass census](MIXED-SIX-A24-PHI6-ELLIPTIC-MESON-MASSES.md).
The meson \(n_1=N_1N_2\) is the entry \((9,9)\) in the sorted
ten-flavor basis, with both constituents in \(k=4\).
The four elementary fields \(A,S_1,N_1,N_2\) belong to
sectors \(3,1,4,4\). Take the chiral fermions at \(A,S_1\) and
the two scalars at \(N_1,N_2\), the component relevant for
matching a holomorphic superpotential. The right picture
change is in the first internal plane, the order-six plane
\(N\). All statements below are at the original elliptic point.

## Three channels, no physical pole at zero mass

With the heterotic left intercept 1,
\(\alpha'M^2/4=h_L-1\). On pairing \(A,S_1\), the intermediate
sector is \(k=2\). Its projected fixed momentum contributes
\(11/9\) on the left and zero on the right, and the left twist
adds \(1/9\). Even before nonnegative sign momenta or
oscillator excitations, \(h_L\ge4/3\).
For either crossed pairing \(A,N_i\), the intermediate
sector is \(k=1\). The fixed momentum and left twist
contribute \(55/72+17/72=1\); a left ground state is
therefore not excluded by the mass bound alone.

In a crossed channel the cubic residue would sew one fermion
and one scalar to a Ramond state of sector \(k=5\) at the
\(A,N_i\) end. At zero mass there is one kinematic right spin
choice in that sector, the conjugate of the massless
\(k=1\) spin. The three internal bosonized fermion charges
of the first cubic sum to \((-1,0,0)\), in the convention
of the Python spectrum. Two Ramond pictures \(-1/2\) and
one scalar picture \(-1\) already saturate the sphere ghost
charge. No internal picture change can supply the missing
charge. Thus the cubic residue vanishes independently of
whether that left ground state passes the full projection.
This also uses that a right massless state cannot carry a
positive internal excitation above the Ramond ground.

The first positive left excitation in \(k=1\) here has
weight \(1/3\). Consequently in **all three** channels any
nonzero physical residue has \(\alpha'M^2/4\ge1/3\).
This is a lower bound, not a demonstration of a pole at its
endpoint. In this component there is no physical massless
exchange pole to subtract near zero momentum. That addresses
an infrared issue but does not calculate the finite contact
coefficient or remove the need for picture-independent
sewing.

## Isolating the genuine four-twist period problem

Both sign planes have two reflections, from \(A,S_1\).
The \(k=4\) scalars have zero momentum and no left oscillator
there, and the picture change is not in those planes.
The sign-module characters admit the identity pairing
(the characters of \(S_1\) relative to the marked \(P\) vanish,
and the sign character of the marked \(Q\) is even).
Thus the sign pieces on this channel require no four-twist
period matrix. The other order-three bosons see only
three nontrivial twists; the left one also sees the
untwisted momentum of \(A\). Neither statement sets their
normalized blocks or relative gluing phases to one.

Place \(A,S_1,N_1,N_2\) at \(0,x,1,\infty\), respectively.
The active right plane \(N\) has angles
\((1/2,1/6,2/3,2/3)\) in a convention where its orientation
is positive; reversing the orientation exchanges the two
complementary differentials. Their sum is two, so each
chirality supplies one cut differential. For the standard
construction see [Dixon, Friedan, Martinec and Shenker](https://doi.org/10.1016/0550-3213(87)90676-6).
Write
\[
 \omega_{a b c}(z)=z^{a-1}(z-x)^{b-1}(z-1)^{c-1},
\]
using \((a,b,c)=(1/2,1/6,2/3)\) for the angle
differential and \((1/2,5/6,1/3)\) for its complement.
On \(0<x<1\), the absolute segment periods on
\([0,x]\) and \([x,1]\) are
\[
 I_0=x^{a+b-1}B(a,b)\,{}_2F_1(1-c,a;a+b;x),\qquad
 I_1=(1-x)^{b+c-1}B(c,b)\,{}_2F_1(1-a,c;b+c;1-x).
\]
Here \(B\) is the Euler beta integral; the changes of
variable \(z=xu\) and \(z=1-(1-x)u\) give the formulas.
The segment magnitudes are strictly positive. Evaluating
above the real cut, the ratio of the two arc phases is
\(e^{-5\pi i/6}\) in the first column and
\(e^{+\pi i/6}\) in the conjugated complementary column.
They differ by a minus sign. Thus the absolute determinant
of the two arc columns is
\(I_0J_1+I_1J_0>0\), with \(J\) the complementary periods,
not the difference of those products. With nonzero
commutator factors this gives an invertible linear
system for a single prescribed pair of affine
monodromies on the real slice.

The actual compact answer sums over affine periods
compatible with the *full* Narain lattice. Their lifts,
phases and the coherent projection must still be found.
An invertible period matrix does not rule out cancellation
of the excited block in that sum or in the sphere integral.
This is the optional source, not a substitute for either
of the mandatory hidden mesons, and none of it establishes a
mass shift or an equilibrium.

Reproduce with
`pytest tests/test_mixed_six_a24_phi6_elliptic_optional_quartic.py -q`.
