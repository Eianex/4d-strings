# Full-lattice periods of the first bosonic meson exchange

**14 December 2026 UTC. Status:** exact projected lattice, cocycle parity
and characters. With the bosonic geometric doubling and the standard
twist-seam normalization described below, the first three-point
factor for the ground-state exchange is nonzero at fixed momentum,
**before** its fermionic/BRST and cyclic projections. No pole residue,
integrated quartic, or claim about the final vacuum follows yet.

## 1. The doubled full theory and its seam gauge

Take the bosonic Narain theory \(\Gamma\) and its parity-conjugate
copy with the opposite lattice form and conjugate lift. If their
lattice vectors are \(x,y\), put \(p_L=(x_L,y_R)\),
\(p_R=(y_L,x_R)\); the geometric winding is \(J(x-y)\), with \(J\)
reversing the original right coordinates. In integral lattice
coordinates let \(H\) be the original indefinite Gram matrix and
\(u\) the matrix of \(g\). If \(B\) is skew and \(2B\equiv H\bmod 2\),
this is the geometric torus with winding lattice \(J\Gamma\) and
canonical momentum coordinates
\[
  w=x-y,\qquad
  k=\tfrac12(H-2B)x+\tfrac12(H+2B)y .
\]
This follows directly by solving for \(x,y\), using unimodularity
and \(k\equiv H(x+y)/2-Bw\bmod \mathbb Z^{\mathrm{rk}\Gamma}\).
It is the full product, not the finite-index completion used in the
[local doubled control](MIXED-SIX-A24-PHI6-ELLIPTIC-DOUBLED-THETA.md).
An amplitude in fixed specified mirror components is a product
of their amplitudes, so a nonzero product certifies nonzero factors.
For the geometric and operator formulations see
[Narain, Sarmadi and Vafa](https://doi.org/10.1016/0550-3213(91)90145-N).

Write \(R=\Gamma\cap\ker E_2\), \(K=\Gamma\cap\operatorname{im}E_2\),
where \(E_2\) projects onto the \(g^2\)-fixed space. Here
\(R=M\oplus N_3\) integrally: \(M\) is the four-dimensional block
of the local control, and \(N_3\) is the pure right order-three
lattice. Their Euclidean Gram forms are
\(A_2\oplus A_2\) and \(A_2\), respectively.
The complement is attached through a group of exponent \(3\),
and \([\Gamma:R\oplus K]=27\). In particular the \(K\)-projection of
every integral lift in \(\Gamma\) belongs to \(\frac13 K\).

Let \(C_K\) be the rectangular \(K\)-projection in integral bases
of \(\Gamma\) and \(K\), and \(S_K\) the alternating matrix with
the upper-triangular entries of the Gram of \(K\). An explicit
choice is
\[
 2B=H(u^2-u^{-2})+9 C_K^tS_K C_K .
\]
The term on \(K\) restores the congruence without changing the
pointwise invariant field on \(R\). This \(B\) is \(g^2\)-invariant;
\(g^tBg-B\) is an integral gauge form supported on \(K\). This
distinction matters: taking an arbitrary invariant representative
on all of \(\Gamma\), or treating the \(g\)-gauge phase as a free
Fourier label, is not justified.

For an integral gauge form \(A_s=s^tBs-B\), the geometric winding
lift has the phase \((-1)^{q_{A_s}(w)}\) with polarization
\(A_s\bmod 2\). This follows from the torus cocycle
\((-1)^{k\cdot w'}\) by comparing the rotation before and after the
gauge change. Because \([\Gamma:R\oplus K]\) is odd, mod-two
coordinates split into \(R\) and \(K\); choose the quadratic
refinement supported on \(K\).
One can see the same normalization on the product directly: for
the two lattice cocycles take the matrices
\((H+2B)/2\) and its transpose, with the geometric cocycle obtained
by the cross cochain
\((-1)^{x^t(H+2B)y/2}\).
The remaining change of lift is a character of the winding.
Its part in the moving space is removable by conjugating by a dual
translation, and its fixed part is fixed by the toral shift and
the calibrated \(k=1\) lattice coset. This choice makes the dual
translation on the \(s=g^{-1}\) seam proportional to the fixed
space. In the test its actual fixed character is represented by
\(s_F=F(-\mathrm{SHIFT}/6-b/12)\); \(F\) is the \(g\)-fixed
projection and \(b\) is the elliptic Cartan vector. Removing the
geometric gauge contribution to that character gives the winding
translation \(d_F\) used in this gauge. The two representatives
give the same final period phases below. The geometric squared
lift is a flat sign character, not an additional arbitrarily
chosen fractional winding coordinate.

## 2. Sewing the periods and evaluating the phases

Take the two bosonic \(k=1\) constituents of either \(m_\pm\) and
the incoming \(k=4\) dual of the no-oscillator ground exchange of
[INTERMEDIATES](MIXED-SIX-A24-PHI6-ELLIPTIC-INTERMEDIATES.md).
In the product take the same fixed momentum in the mirror component
at each insertion. Fixed winding is then zero. The Smith test of
the original elliptic Cartan shows that \(1-s\) and \(1-g^2\) have
saturated moving images. Thus there is a single fixed-torus class at
this winding; before cyclic projection one can use the origin of
its reflected part. The conserved \(F\) momenta sum to zero.
The sign directions in \(K\) have just two reflections and an
exponential; they have no harmonic triangle period. Their
oscillator integral is the free two-twist–exponential matrix
element, a nonzero Gaussian. In \(R\), the sphere periods are
exactly \(w\in R\): for \(\delta=f_4-f_1\) one has
\(w=(1-g^2)\delta\), \(f_2-f_1=(1+g)\delta\), just as in the
local control, but now in the full winding lattice.

Here is the gauge choice for using the period representatives.
The constructing-element changes are \(-s w\) and \(w\).
Use integer lifts \(\ell_2,\ell_4\) through \(1-s,1-g^2\).
They exist by saturation. Replacing either lift by
\(\ell_i-3E_2\ell_i\) changes no such image:
\(E_2\ell_2\) is \(s\)-fixed since its sign projection is zero,
and \(E_2\ell_4\) is \(g^2\)-fixed. Use these representatives,
whose \(K\) numerators are even. The \(s\) seam gauge connection
can be written using the one-form \(X^t A_s\,dX\); translation
by a period has the continuous boundary term from \(A_s(\ell,X)\)
and the discrete winding refinement. In the reflected fixed
position used here the \(K\) terms at the \(s\) insertion only
see \((F,F)\), where \(A_s\) is zero, and its \(R\) term is
identically zero. At the \(g^2\) insertion the continuous
gauge form is zero. The discrete refinement and its square
are both trivial on the chosen even \(K\) numerators. Thus the
\(K\) Gaussian is unchanged by the period shifts; the remaining
boundary phase is the plane-wave phase, with the affine dual
translation removed. Equivalently a winding translation
defect acts by the line integral of \(d_F\,dX\), so contributes
\(-d_F\) and \(2d_F\) to the momenta in the representative
changes at \(s\) and \(s^{-2}\). The background-dependent
\(B\) flux in \(R\) is retained, not removed with these
boundary phases.

In this convention the period character is
\[
 w\longmapsto
 \exp\big(2\pi i[H(p_2-d_F,\ell_2(w))
                 +H(p_4+2d_F,\ell_4(w))]\big).
\]
Here \(p_2\) is the momentum of the second \(k=1\) constituent,
not a field of twisted sector \(k=2\), and \(p_4\) is the incoming
dual momentum. Reversing the winding and phase convention
complex conjugates this character. Evaluating with the actual
glued momenta gives, in integral \(A_2\oplus A_2\oplus A_2\)
coordinates, the row
\[
       (1,1,\;1,1,\;2,1)/3 .
\]
This is the same for both mesons and each of the four ground-shell
momenta. It is not inferred by assigning the local control's
Fourier labels to the full states. Using arbitrary lifts and
discarding the gauge transitions would **not** give a
representative-independent character.

## 3. Nonzero bosonic factor and what remains

In each \(A_2\) factor the real area weight has nome
\(q=e^{-\pi/\sqrt3}<1/6\). The doubled \(B\) flux gives the sign
\((-1)^{\|w\|^2/2}\) in each: the sign of the flux is the opposite
in \(N_3\) and in \(M\), which is immaterial for integer
\(\|w\|^2/2\). Thus the period sum is a product of the three
\(A_2\) character thetas at negative nome. For a nontrivial
denominator-three character the six norm-two vectors contribute
a character sum \(0\) or \(-3\) (the test enumerates the shell).
The tail bound \(11/150\) from the local note applies unchanged.
All three factors are nonzero. The K two-twist Gaussian is nonzero
as noted above, so this gives the first bosonic three-point
factor at the specified, unprojected momenta.

For the physical four-field interaction it remains to show the
Ramond and ghost completion, evaluate the other three-point
factor with the same intermediate state, and combine the two
physical orbits without relying on signs of individual bosonic
pieces. Even a nonzero pole would not by itself determine the
local superpotential after exchange subtraction.

Reproduce the lattice, even lifts, cocycle support, characters
and area forms with pytest on
tests/test_mixed_six_a24_phi6_elliptic_full_periods.py.
