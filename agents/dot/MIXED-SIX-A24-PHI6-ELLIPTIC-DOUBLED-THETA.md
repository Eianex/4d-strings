# A doubled geometric test for the marked-meson exchange

**14 December 2026 UTC. Status:** exact lattice calculation and analytic
three-twist result in a specified geometric control. This is not yet a
calculation of the correlator in the full asymmetric model or of the
integrated four-field coupling.

In the ground-exchange family of
[INTERMEDIATES](MIXED-SIX-A24-PHI6-ELLIPTIC-INTERMEDIATES.md), the left
order-three plane \(X\) and right primitive-six plane \(N\) share a
two-dimensional chiral fusion multiplicity. Counting separately on the
two sides cannot tell which linear combination contributes. This note
finds an exact geometric control in which phase labels select an
identically zero or a strictly nonzero sum.

## 1. Isolating and doubling the local lattice

Let \(M=\Gamma\cap(X\oplus N)\), with Narain pairing \(H\); denote
by \(J\) the isometry of the underlying real Euclidean space which
is \(+1\) on \(X\) and \(-1\) on \(N\). The Euclidean pairing is
\(E(u,v)=H(u,Jv)\). With the integral bases in the test:

- the two pure lattices combine into \(M\) with index \(4\), gluing
  their paired half-vectors; \(D(M)=\mathbb Z_3^2\);
- \(M\oplus(\Gamma\cap M^\perp)\) has index \(9\) in \(\Gamma\), so
  the remaining gluing to the other planes is only three-primary;
- \((M,E)\) is isometric to \(A_2\oplus A_2\) by a unimodular
  integral change of basis. The rotation \(g\) interchanges the two
  \(A_2\) blocks and squares to an order-three rotation in each.

The doubled bosonic control is a geometric torus with winding lattice
\(JM\) and an invariant antisymmetric tensor. To see the momentum
lattice explicitly, take \(u,v\in M^*\) with \(u-v\in M\), with
\(M^*\) the \(H\)-dual. The doubled momenta are
\(p_L=(u_X,v_N)\), \(p_R=(v_X,u_N)\). Their difference is
\(J(u-v)\), and their mean is \((u+v)/2\) in the common Euclidean
frame. This lattice is even and self-dual: the completion from
\(M\oplus(-M)\) has index \(9\) by diagonal gluing of \(D(M)\).
For the winding coordinates \(z\in M\) (geometric vectors \(Jz\)),
choose the covariant tensor
\[
B=\tfrac12 H(g^2-g^{-2}).
\]
It is skew, \(g\)-invariant, and \(B\equiv H/2\) modulo integers
on \(M\) since \(g^2+g^{-2}=-1\). Thus the shifted momentum
condition for winding \(J(u-v)\) is just
\((u+v)/2\equiv(u-v)/2\bmod M^*\), the desired condition.
This is a geometric theory with a specific completion, not a
claim that \(M\) by itself is self-dual or that its complement in
the original model is irrelevant. For the use of path integrals
and operator descriptions in asymmetric orbifolds, see
[Narain, Sarmadi and Vafa](https://doi.org/10.1016/0550-3213(91)90145-N).

## 2. Triangle periods and the Fourier labels in the geometric model

Put \(s=g^{-1}\). Work before the \(g\) projection, with three geometric
twist fields labelled by constructing elements with linear parts
\(s,s,s^{-2}\) and fixed positions \(f_1,f_2,f_4\); here and below the
positions are in winding coordinates, so \(M\) is the periodicity
lattice. The ordinary affine monodromy closure is
\((1-s)f_1+s(1-s)f_2+s^2(1-s^{-2})f_4=0\) for suitable representatives.
Therefore, with \(\delta=f_4-f_1\),
\[
 f_2-f_1=(1+g)\delta,\qquad
 w=(1-g^2)\delta\in M .
\]
Conversely, each \(w\in M\) and each \(s\)-fixed point \(f_1\bmod M\)
gives an allowed triangle, with the indicated representatives. In
particular, \((1-s)(f_2-f_1)=-g^{-1}w\). This is a geometric
constructing-element rule, used only in the doubled torus.

For geometric twist fields use the usual sphere triangle normalization
(\(h=p^2/2,\ \alpha'=2\)) as in the
[geometric three-point analysis](MIXED-SIX-A24-PHI6-GEOMETRIC-CONTROL.md);
see also [Casas, Gómez and Muñoz, hep-th/9110060](https://arxiv.org/abs/hep-th/9110060).
In the \(X\) plane the angles are \(1/3,1/3,1/3\), in the \(N\) plane
they are \(1/6,1/6,2/3\). All are expressed as fractions of a full
turn in the local complex orientation. Both triples have twist sum
one. The branches on the two halves of the sphere have total
triangle area \((2\pi)^2(\sqrt3/2)\|\delta\|_E^2\), because the
two side vectors are \(\delta,(1+g)\delta\) in period units and
\(|\sin(2\pi/3)|=|\sin(\pi/3)|=\sqrt3/2\).
Consequently the real action is \(\pi\sqrt3\,\|\delta\|_E^2/2\).
The \(B\) flux contributes \(\exp(\pm2\pi i B(\delta,(1+g)\delta))\);
the two choices of orientation give the same sign here. Indeed the
symmetric part of \(B(1+g)\) is \(3E/4\), and
\(\|\delta\|_E^2=\|w\|_E^2/3\). The full weight, up to the common
nonzero oscillator determinant, is
\[
 (-1)^{\|w\|_E^2/2}\exp(-\pi\|w\|_E^2/(2\sqrt3)).
\]
This derivation uses fixed-position geometric fields in the
pointwise-invariant \(B\) background. It does not substitute these
fields for the asymmetric twist fields.

Use coordinates in the two \(A_2\) bases. Write \(c_X=(1,1,1,1)\)
and \(c_N=(1,1,-1,-1)\) as rows modulo three. They are respectively
even and odd under \(g\). The first is a generator of characters of
\(M/(1-g^{-1})M\) and both generate the characters of \(M/(1-g^2)M\).
Define the position-space Fourier states by phases
\(\exp(2\pi i a_1c_X t_1/3)\), \(\exp(2\pi i a_2c_X t_2/3)\) and
\(\exp(2\pi i(a_4 c_X+b_4 c_N)t_4/3)\) with \(t_i=(1-s_i)f_i\).
The three coefficients \(a_i\) and \(b_4\) are integers modulo three.
The sum over the three allowed \(f_1\bmod M\) is zero unless
\(a_1+a_2+a_4=0\). When that holds the remaining weight is
\[
  \exp(2\pi i[(a_4-a_2)c_X+b_4c_N]w/3).
\]
For example, the \((0,1,-1;0)\) Fourier choice has a nontrivial
shared phase on both \(A_2\) factors.

## 3. Exact distinction between zero and nonzero

Put \(Q(i,j)=i^2+j^2-ij\), \(q=\exp(-\pi/\sqrt3)\), and define
\[
  T_t=\sum_{i,j\in\mathbb Z}(-q)^{Q(i,j)}
           e^{2\pi i t(i+j)/3}.
\]
After the common-position selection, the two factors are
\(T_{a_4-a_2+b_4}T_{a_4-a_2-b_4}\).
At \(t=0\), this is an \(A_2\) theta at
\(\tau=1/2+i/(2\sqrt3)\). Let \(\Theta(z)=\sum e^{2\pi i zQ}\).
Poisson summation on \(A_2\), whose dual is
\(A_2\) scaled by \(1/\sqrt3\) up to an isometry, gives
\(\Theta(-1/(3z))=-i\sqrt3 z\Theta(z)\).
Period one and \(-1/[3(\tau-1)]=\tau\) therefore imply
\[
 T_0 = \tfrac{1+i\sqrt3}{2}\,T_0,\qquad T_0=0 .
\]
For either nonzero \(t\), the six vectors of \(Q=1\) sum to
\(-3\) in character, so the first two terms are \(1+3q\).
For \(r=\max(|i|,|j|,|i-j|)\) the shell has \(6r\) vectors and
\(Q\ge r+1\) for \(r\ge2\). Since \(q<1/6\), the absolute tail is
at most \(6q\sum_{r\ge2}r q^r<11/150\). Thus \(T_1=T_2>0\).
The control vanishes if either of its two characters is trivial,
and is nonzero if both are nontrivial.

There is a candidate correspondence to the no-oscillator exchange:
the left \(X\) labels of its first subamplitude are of the relative
form \(0,a,-a\), and its right \(N\) exchange label is \(g\)-fixed.
This matches the pattern of the nonzero control if the two
geometric Fourier identifications and the joining of the
three-primary spectators in full \(\Gamma\) are as hypothesized.
Those identifications and the lift at the physical Ramond vertex
are not proven here. In particular, neither this nonzero control
nor the exact zero in its other Fourier sector is evidence that
the corresponding *full* quartic is nonzero or zero.

Reproduce the exact lattice, monodromy and tail constants with pytest
on tests/test_mixed_six_a24_phi6_elliptic_doubled_theta.py.
