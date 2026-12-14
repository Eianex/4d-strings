# A single pairing of flavors cannot balance the first meson terms

**Status:** exact census of necessary charge selection and a linear
obstruction for a restricted effective potential. This is not a
no-go theorem for dense meson matrices or for the full quantum vacuum.

## What is being tested

Use the original six FI singlets and the ten-flavor chart of
[the strong-sector calculation](MIXED-SIX-A24-PHI6-ELLIPTIC-ADS.md).
Keep the marked fields \(P,Q,A\) and other charged spectators at zero.
Retain the single nonperturbative SQCD term from
[Intriligator–Seiberg, §4.1](https://arxiv.org/abs/hep-th/9509066):
\[
 W_A=C e^{-\alpha S}(\det M)^{-1/p},\qquad \alpha,p>0.
\]
We work at finite coupling, nonzero \(C\), and full rank. Restrict
the regular perturbative part to constant, linear and quadratic
terms in the meson matrix \(M\), with arbitrary coefficients.
We allow all insertions of the six FI singlets, not just operators
of lowest total string degree. This test in the ten-flavor basis
does not cover a rotated chart obtained by integrating out flavors,
or a threshold where the retained ADS expression is not appropriate.

In the charge basis, try a full-rank matrix with exactly one nonzero
entry per row and per column, as in the simple classical \(D\)-flat
construction of [the symmetry check](MIXED-SIX-A24-PHI6-ELLIPTIC-MESON-SYMMETRY.md).
The two nonzero-\(x\) blocks have size one and the \(x=0\) block has
size eight. Preserving \(x\) and the diagonal six thus allows \(8!\)
pairings in this basis. Arbitrary complex values of the paired entries
are allowed.

## A necessary equation for each paired entry

Write \(m_i\ne0\) for the entry in row \(i\) of the pairing and use
\(E_i=m_i\partial_{m_i}\) on this subspace. Equivalently, rescale one
of its constituent quarks in the unreduced chiral variables. Varying
that way does not activate the zero entries. A term with a spectator
set to zero likewise cannot contribute to this contraction, though
the spectator's own \(F\) equation must still be imposed.

At fixed \(S\) in rigid supersymmetry, a zero of all the meson
\(F\) terms needs \(E_iW_P/W_A=1/p\) in every row.
With a dynamical \(S\) in supergravity and \(K_S=-\kappa<0\), the
[dilaton and row equations](MIXED-SIX-A24-PHI6-ELLIPTIC-MARKED-MESONS.md)
instead require \(E_iW_P/W_A=1/p+(\alpha/\kappa)E_i K\).
In particular these are all equal and strictly positive on the
canonical equal-norm quark ray. They are still positive with unequal
norms, but need not be equal.

## Coefficient-independent certificate

On each paired support, a vertex represents one \(m_i\). Mark it
if a linear term is allowed, and connect two vertices if their
product is allowed (including loops for squares). A connected
component with no marked vertex and no odd cycle admits a scaling
with weights \(+1,-1\) on opposite sides. Its Euler derivative
annihilates \(W_P\) restricted to this support: every edge contributes
one of each sign and there are no linear terms on the component.
If its two sides have unequal sizes, that Euler derivative
contradicts the required common nonzero right-hand side. An unmarked
isolated vertex also contradicts the supergravity equation with
arbitrary unequal canonical norms.

For each meson monomial, solve the full electric and order-six
selection equations for the six singlet powers as in
[the marked-meson analysis](MIXED-SIX-A24-PHI6-ELLIPTIC-MARKED-MESONS.md).
The support charges are independent, so each monomial has at most
one nonnegative integer dressing. There are 8 linear and 125
quadratic monomials before any right-picture test. Using only the
necessary internal supercurrent budget leaves 6 and 121,
respectively (for comparison with the geometric case see
[Kobayashi et al.](https://arxiv.org/abs/1107.2137)). No nonzero
string vertex is inferred from either count.

Even the larger graph has an unmarked, unbalanced bipartite
component on **all 40,320** pairings. For **40,082** of them it
contains an unmarked isolated vertex. Removing interactions
cannot fix either obstruction. The graph test therefore excludes
the paired ansatz at fixed coupling in the rigid theory, and on
the canonical equal-norm ray with the dynamical dilaton. The
isolated-vertex certificate also excludes 40,082 pairings for
unequal canonical norms, or 40,102 with the right-picture filter. Where the certificate does not apply
it does not assert that a solution exists.

**Implication.** The easy arrangement of one condensate per
flavor, which could preserve the combined order-six symmetry and
cancel the gauge moment maps, cannot simply be promoted to a
supersymmetric solution of this truncation. One needs more general
meson mixing, higher meson degree, spectator backgrounds, or a
different strong-sector description. Nothing here determines
the local \(A S_6 m_\pm\) coefficient or the masses of the three
original vibrations in a genuine quantum vacuum.

Reproduce with
`pytest tests/test_mixed_six_a24_phi6_elliptic_meson_pairing.py -q`.
