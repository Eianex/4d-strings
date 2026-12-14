# The first direct mass correction differs for the three marked legs

> **Revisión:** La fuente opcional de la entrada (9,9) pasa el censo de cargas, pero su esfera se anula al reponer el oscilador izquierdo obligatorio de la pata A. La lista de candidatos de esta nota es una cota por selección, no un listado de coeficientes no nulos. [Detalle](MIXED-SIX-A24-PHI6-ELLIPTIC-MARKED-SIGN.md).

**Status:** exact census of necessary charge selection and right
picture budget at genus zero. It gives exact exclusions in the
original field basis, not nonzero amplitudes, mass eigenvalues,
or a quantum vacuum.

Keep the original six FI singlets and let only hidden mesons
neutral under the residual continuous \(x\) and diagonal six
acquire expectation values besides those singlets. Use the
unreduced ten-flavor chart. In the fixed basis of the
[marked cubic](MIXED-SIX-A24-PHI6-ELLIPTIC-MARKED-MESONS.md),
\(P,Q,A\) are the marked legs of internal grades
\(1/6,1/3,1/2\), respectively. In this Cartan the last
grade comes from an internal momentum rather than a creation
operator; see [the two polarizations](MIXED-SIX-A24-PHI6-ELLIPTIC-RATIO.md).
Their residual \((x,u,z)\)
charges are \((-1,0,1),(1,-11,5),(0,11,0)\), with \(z\)
read modulo six. The test allows any nonnegative powers
of the original singlets for each listed monomial.

## No direct \(A^2\) term from one meson

The unbroken charges leave only \(PQ\) and \(A^2\) among
quadratic monomials in the three marked fields. With no
mesons the residual \(u\) charge rules both out. A single
meson must have \(u=+11\) to dress \(PQ\), or \(u=-22\)
to dress \(A^2\). The former has the six candidates
previously found; all six pass picture counting. The
latter has exactly one electric and twist-sector candidate,
a product of two \(k=3\) quarks with no FI insertions.

For that candidate the two fermions and two scalars, before
picture changing, have three internal \(H\)-charge deficits
\((1,-1,1)\). A genus-zero supersymmetric four-field
superpotential term has only one internal picture change,
which can supply at most one unit in one plane. Three are
needed, so the coefficient for this quartic vanishes.
The budget counted here is the free right supercurrent's
charge balance, not a geometric fixed-point rule; compare
[Kobayashi et al.](https://arxiv.org/abs/1107.2137).

At degree two in mesons there are 32 candidates for
\(A^2\), of which 29 pass that necessary test. In particular
\(A^2 S_6^2 m_i m_j\) with \(i,j\in\{+,-\}\) passes:
the deficits are \((1,1,3)\), and a term with those eight
elementary fields has five picture changes. Both
\(m_+\) and \(m_-\) are forced nonzero at full meson rank.
This is the first allowed direct order for \(A^2\), not
a calculation of its coefficients.

## A linear source for \(A\) is a separate question

At degree one in mesons there are four allowed source
positions. The two forced mesons have the same \(S_6\)
dressing. Call the remaining meson positions \(n_4,n_1\).
In the sorted charge-flavor basis of the test these are
\((6,8)\) and \((9,9)\), respectively; the indices start
at zero. The only possible direct contribution is
\[
  W\supset A\big[S_6(c_+m_++c_-m_-)
                  +c_4 S_4S_6 n_4+c_1 S_1 n_1\big].
\]
The right deficits for the two additional terms are
\((1,0,1)\) and \((1,0,0)\); both pass. If only the
two forced terms are present, their cancellation in \(F_A\)
also cancels the mixed derivative with \(S_6\) in this
truncation, but not the derivatives with the independent
meson coordinates. If an additional source is active,
cancelling the bracket need not cancel the mixed
derivative with its own singlet. These statements concern
unreduced holomorphic derivatives, before gauge quotient,
canonical normalization or supersymmetric vacuum matching.

As a combinatorial check, 18,096 of the 40,320 full-rank
pairings that preserve \(x\) and the diagonal six avoid all
six of the degree-one \(PQ\) positions. Thus rank alone
does not force a *direct* \(PQ\) mass at this order.
The pairings are only possible supports, and the preceding
[balance test](MIXED-SIX-A24-PHI6-ELLIPTIC-MESON-PAIRING.md)
already rules them out in its restricted truncation.

This comparison does not imply that \(A\) stays massless
to first order as a **physical eigenstate**. Off-diagonal
mixing, displacement from a linear source, the effective
Kähler metric, threshold matching, and nonperturbative
terms were not calculated. In particular the
[known massive exchange](MIXED-SIX-A24-PHI6-ELLIPTIC-EXACT-POLE.md)
is not the local value of \(c_\pm\).

Reproduce with
`pytest tests/test_mixed_six_a24_phi6_elliptic_meson_masses.py -q`.
