# Which strong-sector mesons can change the marked cubic?

**Status:** exact charge and right \(H\)-momentum enumeration (Python, no
floating arithmetic); a nonzero pure right chiral block; conditional algebraic
\(F\)-term constraint. No integrated amplitude is established.

## 1. Two necessary coordinates of a symmetry-preserving deformation

Fix the original six FI singlets \(S_i\) and the marked cubic \(PQA\) that
survives the perturbative mass check. Take \(x,u\) to be the two connected
abelian charges and \(z\) the diagonal six charge from
[MESON-SYMMETRY](MIXED-SIX-A24-PHI6-ELLIPTIC-MESON-SYMMETRY.md) and
[DISCRETE-FI](MIXED-SIX-A24-PHI6-ELLIPTIC-DISCRETE-FI.md).
The three marked legs have \((x,u,z)=(-1,0,1),(1,-11,5),(0,11,0)\).
The meson matrix on the \(x\)-preserving locus is block diagonal. For
each nonzero \(x\) on the left, its matching block on the right is
one-dimensional. Denote the two corresponding entries \(m_+,m_-\).
Both must be nonzero at full rank. The invariant heavy masses are in
the \(x=0\) block, so they cannot remove either coordinate. Colours are
contracted in the mesons: this enumeration uses a common fixed conjugate
pair of weights to count flavours, not a sum over all colour multiplicities.

The two \(m\)'s have the same **full** 18-component electric charge, and
both consist of two \(k=1\) fields (original quantum label \(k=2\)). They
have \((x,u,z)=(0,-11,0)\). For a list of constituent fields \(V\), solve
\(Q(V)+\sum_i d_iQ(S_i)=0\) and \(k(V)+\sum_i d_i=0\bmod 6\) for integral
\(d_i\ge0\). The six columns \(Q(S_i)\) are independent. Thus each field
list has at most one support dressing; there is no degree cutoff.

- \(A m_+\) and \(A m_-\) each have the unique dressing \(S_6\), yielding
  two possible four-field interactions before expanding around the support.
- \(P Q M_j\), where \(M_j\) is a neutral-\(x,z\) meson of charge \(u=+11\),
  has six partners of multiplicity one. Their dressings, as expressions
  multiplying \(PQ M_j\), are \(1,S_1,S_2,S_2 S_5,S_4 S_6,S_4 S_6\).
  The last two act on distinct \(M_j\)'s.
- At quadratic meson degree, the two forced rows have precisely those
  same six allowed partners, each with **one extra \(S_6\)**. This follows
  in both directions from \(Q(m_\pm)+Q(S_6)=Q(P)+Q(Q)\), and also holds
  for \(k\) modulo six. This equality is a selection rule, not an
  equality of amplitudes.

The neutral-\(x,z\) bilinear counts by \(u=-22,-11,0,11,22\) are
\(2,13,24,23,4\), respectively. The supported \(A m_\pm\) terms could
source \(A\) if their coefficients do not vanish or cancel at the
chosen meson expectation values. The supported \(P Q M_j\) terms could
give \(P,Q\) a mass. Neither effect follows from the count. If some
neutral-block quarks are integrated out or further fields obtain
expectation values, the appropriate low-energy couplings must be
matched; the above list is in the original massless fields with just
the stated singlet dressing.

## 2. Right movers: an odd derivative is needed, but no independent parity

Use scalar \(H_i=1/2-r_i\), where \(r_i\) are the internal spin entries of
the chosen negative-helicity fermion in the \(-k\) convention. Two fermion
vertices and \(n-2\) scalars before raising pictures give the right
\(H\)-sum \(\sum H_i-1\) in each plane. A sphere correlator of \(n\) such
fields needs \(n-3\) picture changes; each internal supercurrent term
shifts one plane's \(H\) by a unit and includes a bosonic derivative.
Consequently \(\sum_i|\sum H_i-1|\le n-3\) is necessary. For the use
and limits of such filters in geometric heterotic orbifolds see
[arXiv:1107.2137](https://arxiv.org/abs/1107.2137); here we evaluate the
free right-moving supercurrent directly and do not import geometric
fixed-point selection into an asymmetric model.

For either \(A m_\pm S_6\) quartic the sectors are \((3,1,1,1)\) and the
sum is \((1,1,2)\). The single required change has right fermion
charge \(-1\) in plane three, the right sign plane \(B_2\). The
zero-dressing \(PQ M_j\) quartic has sum \((2,1,1)\); the change is
instead in plane one. All six \(PQ M_j\)'s pass the count, as do
their quadratic-meson counterparts: the extra \(S_6\) and replacement
of \(PQ\) by \(m_\pm\) increase the sum by precisely \((0,0,1)\).

In the pure right bosonic lattice, a basis of \(B_2\) has Gram matrix
\(\operatorname{diag}(-4,-6)\). There is no pure norm-two right lattice
vector there, so a substitution by a norm-two enhanced current
does not apply. Inverting just \(B_2\), or inverting it together with
right plane one while leaving the left unchanged, fails integrality
on the full Narain lattice (both coordinate matrices have denominator
six). Equivalently, right \(B_2\) inversion acts nontrivially on its
discriminant group, and cannot act alone on the full gluing graph.

The twisted-state labels give a stronger local result. For a pure
right lattice vector \(b\) in a moving plane, solve
\((1-g^{-1})\ell=b\) with \(\ell\) in the full lattice, and let \(E_1\) be
the projector onto the full fixed subspace. At fixed momentum \(p\),
the character relative to the reference marked \(P\) is
\(-\langle E_1\ell,p-p_P\rangle\bmod 1\). This is the zero-mode
commutator, as in [Bakalov–Kac, arXiv:math/0402315](https://arxiv.org/abs/math/0402315)
and the [elliptic cubic](MIXED-SIX-A24-PHI6-ELLIPTIC-YUKAWA.md).
Use bits \(0,1\) for sign-plane characters \(+1,-1\). With the
basis \(b_0,b_1\) of squared lengths 4 and 6, the two constituents of
\(m_-\) have relative bits \(00,10\), those of \(m_+\) have \(11,01\),
and \(S_6\) has \(11\).

The marked \(A\) is paired with the dual of the reference \(P\) on this
plane by the known cubic (the third field is the right sign-plane
vacuum). Dualizing the twisted module changes the zero-mode character
of a lattice primary by \((-1)^h\) through inversion of the chiral
coordinate, where \(h=\|b_i\|^2/2\); the dual difference is \(01\).
Both odd-sector powers restrict to the same reflection lift on this
pure lattice. In a channel pairing the constituents of \(m_\pm\) and
pairing \(S_6,A\), an intermediate untwisted exponent of momentum
\(v\in B_2^*\) shifts the sign character by
\((-1)^{(v,b_i)}\) (e.g. [arXiv:1502.04756](https://arxiv.org/abs/1502.04756),
eq. 2.24). Including the dual difference, both pairings require
\((v,b_0)\) and \((v,b_1)\) odd. The sign of \(v\) in the second
pairing does not change parity.

For example, the allowed pure right coset
\(v=b_0/4+b_1/6\bmod B_2\) has a unique shortest momentum and nonzero
projection onto both real axes. In that channel the two-twist
free-boson matrix element of the exponential has an invertible zero
mode. With one of its twists excited by the supercurrent derivative,
commuting a half-integer oscillator through the exponential gives a
coefficient proportional to the momentum along the complex direction
of the derivative; it cannot vanish for this real nonzero momentum.
Thus there is a nonzero **pure right sign-plane chiral block** with
the required derivative for each quartic. It need not survive the
gluing, sum over projected orbits, or integrated four-point contact
subtraction. The three \(k=1\) labels in the pure right order-three
plane also have zero relative sum (classes \(0,2/3,1/3\) on a
generator); that is an independent check, not a full amplitude.
The immediate missing input is the coefficient of these intermediate
cosets paired with the actual left and other right blocks.

## 3. Row-wise test when the dilaton is dynamical

Use the single-ADS truncation and \(K_S=-\kappa<0\) as in
[DILATON](MIXED-SIX-A24-PHI6-ELLIPTIC-DILATON.md). Let
\(W=W_P+W_A\), \(W_A=C e^{-\alpha S}(\det M)^{-1/p}\) with
\(\alpha,p>0\) and \(W_P\) independent of \(S\). Work at full rank and
finite dilaton, so \(W_A\ne0\). The dilaton equation gives
\(W/W_A=-\alpha/\kappa\). Let \(E_i\) scale a single left flavour
by multiplying its quark field, or equivalently its meson row, by
a complex parameter. The determinant is homogeneous of degree one
in each row even when \(W_P\) mixes many degrees. With \(c_i=E_i K\),
the row contraction of the \(F\) equations implies
\[
E_i W_A=-W_A/p,\qquad
\frac{E_iW_P}{W_A}=\frac1p+\frac{\alpha}{\kappa}c_i .
\]
For \(c_i\) real and nonnegative (in particular the canonical quark
metric) the right-hand side is positive. Both forced rows must have
a nonzero perturbative contribution at any solution on this locus.
Dependence only on other rows cannot balance them, even with mixed
degrees elsewhere. This is a necessary, not sufficient, condition.
The row terms can be supplied by higher degrees, by sources with
spectators, or by terms outside the truncation; the calculation does
not force \(A\) to move or \(P,Q\) to become massive. Extra
dilaton-dependent contributions change the right-hand side.

Reproduce with
`pytest tests/test_mixed_six_a24_phi6_elliptic_marked_mesons.py -q`.
