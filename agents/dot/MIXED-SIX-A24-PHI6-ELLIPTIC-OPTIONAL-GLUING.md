# The full lattice changes the candidate periods of the optional source

> **Revisión:** Estos períodos corresponden al bloque auxiliar. Con la pata A física, la esfera opcional se anula por una identidad de Ward en el plano de signo izquierdo; no es necesario evaluar su suma cosida para este operador. [Detalle](MIXED-SIX-A24-PHI6-ELLIPTIC-MARKED-SIGN.md).

**Status:** exact integer arithmetic for the homogeneous doubled
monodromies and the restricted skew bilinear. The external affine
offsets and their sewn phases are not determined. No local string
amplitude or mass shift is inferred.

Use the infrared-safe component of
[the optional sphere calculation](MIXED-SIX-A24-PHI6-ELLIPTIC-OPTIONAL-QUARTIC.md),
with elementary fields at \(0,x,1,\infty\) in sectors \(3,1,4,4\).
The rotations on the doubled lattice \(\Gamma\) are
\(s_0=g^3,\ s_x=g^{-1},\ s_1=s_\infty=g^2\).
A homogeneous change of translation for a fixed twist has
\(t_i\in M_i=(1-s_i)\Gamma\). Holding the external states fixed
can supply additional affine translations and phases; here
we calculate the group of differences around a compatible choice.

## Two period lattices

The global zero-translation equation for these differences is
\[
 t_0+s_0t_x+s_0s_xt_1+s_0s_xs_1t_\infty=0.
\]
Changing the common origin by a lattice vector changes every \(t_i\)
by the corresponding \((1-s_i)\) image. Since the homogeneous
\(t_x\) is itself such an image, gauge it to zero. Then, because
\(M_1=M_\infty\) is stable under every power of \(g\), the closure
condition is precisely \(t_0\in M_0\cap M_1\); \(t_1\) is otherwise
arbitrary in \(M_1\). This does **not** gauge away any affine value
fixed by the external vertices.

Use the commutator of two affine twists for an adjacent
Pochhammer period. Its translation is
\((1-s_j)t_i-(1-s_i)t_j\). With the above origin,
\[
 D_0=(1-g^{-1})(M_0\cap M_1),
 \qquad D_1=-(1-g^{-1})M_1 .
\]
They are independent in these loop conventions. They label the
two columns' period data of the preceding integral, not a basis
of canonical cycles with unspecified intersection.

Write \(L_N=\Gamma\cap N\) for the pure right order-six
root lattice with Euclidean Gram \(2A_2\), and
\(U=\Gamma\cap(P_3\oplus N)\), where \(P_3\) includes
both left and right order-three planes. With \(A_2\) Gram
\(\begin{psmallmatrix}2&-1\\-1&2\end{psmallmatrix}\),
the exact Smith calculations give
\[
 M_0\cap M_1=D_0=L_N,\qquad
 M_1=U,\qquad [U:D_1]=9.
\]
In particular the first homogeneous period is already the
**whole** pure \(N\) lattice. The stand-alone geometric
\(N\) calculation, restricting each local lift to \(L_N\)
before applying closure, would give \(2(1-r_N)L_N\) with
\(r_N=g^2|_N\) in the positive-angle convention
(or its \(g^{-2}\) conjugate). That restriction does not
describe the full doubled lattice.

The projection of \(D_1\) on \(N\) is \(\tfrac12 L_N\),
whereas \(D_1\cap N=L_N\). The right order-three projection
is integral in its pure lattice. There are four simultaneous
half-classes tying the \(N\) projection to the **left**
order-three projection. In the reduced bases of the test,
an \(N\) class \((a/2,b/2)\) is tied to the left class
\((b/2,(a+b)/2\bmod1)\). So treating the \(N\) period alone
as integral discards terms; freely inserting all half-steps
independent of the left term adds spurious ones.

## What reflection and the skew bilinear actually tell us

The operation \(1-2P_N\) negates \(N\) without moving the
other planes. It preserves the homogeneous \(D_0,D_1\)
lattices; the half-classes are unchanged by a sign modulo
integers. But its matrix on \(\Gamma\) has denominator
three. It is not a symmetry of the full lattice and cannot
be used to pair the full physical integrand under sign
reversal. In particular a cancellation of an odd derivative
in the isolated geometric plane is not a cancellation proof
in the glued model.

In the gauge of
[the doubled period calculation](MIXED-SIX-A24-PHI6-ELLIPTIC-FULL-PERIODS.md),
the \(K\) contribution to the skew form vanishes on \(U\).
Its restriction is \(H(g^2-g^{-2})/2\), with \(H\) the
Narain pairing. On \(L_N\) the bilinear is
three times the integral antisymmetric area form.
Between a first period in \(L_N\) and a half-step of
the second \(N\) projection it gives the mod-one pairing
\[
 (n_1,n_2)\,,(a/2,b/2)
 \longmapsto (n_1 b-n_2 a)/2 \pmod 1 .
\]
It distinguishes all four half-classes by their pairings
against the two first-period generators. This is a
**bilinear evaluation**, not the physical phase of a
particular affine saddle: joining phases and external
vertex characters must also be carried through.

The next missing data are the affine translates in this
full lattice and the coherent phase with those translates.
The sphere integral cannot be obtained by summing just the
right-plane Gaussians.

Reproduce with
`pytest tests/test_mixed_six_a24_phi6_elliptic_optional_gluing.py -q`.
