# The paired-meson obstruction is sharp at the level of necessary rules

**Status:** exact algebraic witness using freely chosen coefficients
of operators which pass gauge, sector and right-picture tests.
This is not a vacuum of the string model. In particular it uses
no calculated local sphere coefficient and imposes no claim
about the quantum masses.

The [degree-two obstruction](MIXED-SIX-A24-PHI6-ELLIPTIC-MESON-PAIRING.md)
could reflect a serious limitation on a pairing ansatz, or only
a limitation of truncating the regular superpotential. Here we
keep the six original singlets in the same ten-flavor chart,
add terms of degree three in the mesons, and separate these
possibilities at the level of the necessary selection rules.
There are no linear meson terms in the construction.

## Eight monomials that pass the tests

Use the zero-based sorted charge-flavor basis of the Python
certificate. Select the nonzero columns
\((0,9,2,1,8,7,3,6,4,5)\) of the ten rows, with all selected
mesons nonzero. This preserves continuous \(x\) and the
diagonal six. Let \(m_i\) be the meson in row \(i\). Include
the unique allowed singlet dressing of each monomial below.
The table gives the **value of the whole dressed term**
at the selected point, divided by \(W_A\), not the bare
coefficient. The actual coefficients would be obtained by
dividing by the nonzero expectation values of its fields.

| Undressed monomial | Tunable value divided by \(W_A\) |
| --- | ---: |
| \(m_0m_2\) | \(-23s/3+2t\) |
| \(m_0m_3\) | \(s\) |
| \(m_6^2\) | \(-10s/3+t\) |
| \(m_0m_2m_6\) | \(23s/3-2t\) |
| \(m_1m_8m_9\) | \(s\) |
| \(m_2m_4m_9\) | \(s\) |
| \(m_5m_7m_9\) | \(s\) |
| \(m_9^3\) | \(-2s/3\) |

All eight pass the necessary picture budget, including the
cubic meson terms, which contain six quark fields before
singlet insertions. The presence of three mesons does not
mean a three-string vertex.

Each derivative \(m_i\partial_{m_i}\) multiplies the monomial
by the number of copies of \(m_i\). Summing those contributions
gives \(E_iW_P/W_A=s\) in **every** row, while \(W_P/W_A=t\).
In particular, \(s,t\) can be adjusted independently even
though the degree-two construction could not supply a common
nonzero row derivative. These eight terms contain no unpaired
meson, so the perturbative derivatives with respect to the
unpaired entries vanish there. The corresponding derivatives
of \(\det M\) are also zero for a matrix supported on a
permutation, by the inverse-matrix identity.

## Canonical equations including the dynamical dilaton

Use the single ADS term \(W_A=C e^{-\alpha S}/\det M\),
with \(C\ne0\) independent of the FI singlets here. We have
\(p=1\) because all ten flavors were retained. This is the
usual nonperturbative SQCD term of
[Affleck–Dine–Seiberg](https://doi.org/10.1016/0550-3213(84)90058-0).
Take \(K_S=-\kappa<0\) in the frame of the
[dilaton test](MIXED-SIX-A24-PHI6-ELLIPTIC-DILATON.md).
For a common canonical quark squared magnitude \(\rho\) on
distinct colors, one can solve the dilaton and meson equations
in the truncation by setting
\[
 t=-1-\alpha/\kappa,\qquad s=1+\rho\alpha/\kappa.
\]
These two values are not related by a positive homogeneous
degree. The signs in the table allow different degrees
to contribute with opposite phases.

We can also check the six original singlets, not only
the sum of meson equations. Write \(a\) for the full instanton
charge and \(D_i>0\) for the six rational numbers with
\(\sum_i D_i q(S_i)=-a/4\). The canonical non-Abelian
moment maps vanish for paired equal magnitudes on distinct
colors. The Abelian quark contribution is \(\rho a\). Choose
the convention in which the holomorphic axion shift is
\(-a/\alpha\); then the remaining field \(S\) gives the
Abelian contribution \((\kappa/\alpha)a\).
Thus the singlet squared magnitudes
\[
 |S_i|^2=4D_i\,(\rho+\kappa/\alpha)
\]
cancel both contributions. Independently, the **actual
dressing exponents of the eight selected operators** give
\(S_i\partial_{S_i}W_P/W_A=4D_i s\). In the stipulated
canonical metric the remaining singlet equation is
\(4D_i s + |S_i|^2(1+t)=0\), which holds with these
values. Equivalently, it follows from the gauge Ward
identity and the independence of the six singlet charges
once all row and dilaton equations hold on the zero
moment-map locus. This is a pointwise check, not an
isolated minimum or a proof that the assumed Kähler
potential is reliable after quantum effects.

## What this rules out, and what it does not

Gauge charge, right-picture counting and the canonical
single-ADS equations do **not** by themselves provide
a no-go at meson degree three. But a string amplitude
does not let us choose the eight coefficients or discard
all other interactions. In particular the marked \(A\)
may have a linear source from the two forced mesons, as
described in the [mass calculation](MIXED-SIX-A24-PHI6-ELLIPTIC-MESON-MASSES.md).
Its equation and those of all other spectators, the
true Kähler data, and the light mass matrix remain
independent tests. The construction is an algebraic
witness for the retained subsystem, not evidence that
the actual model picks these coefficients.

Reproduce with
`pytest tests/test_mixed_six_a24_phi6_elliptic_meson_cubic.py -q`.
