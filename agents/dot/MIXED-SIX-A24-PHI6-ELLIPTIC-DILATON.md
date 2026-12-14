# Finite dilaton test for the mesonic repair

**Status:** symbolic identities, tested in `tests/test_mixed_six_a24_phi6_elliptic_dilaton.py`; their application is conditional on the specified weak-coupling effective theory at generic finite radius. The known ADS term and the heterotic axion conventions are literature inputs, not new worldsheet amplitudes.

The [meson charge calculation](MIXED-SIX-A24-PHI6-ELLIPTIC-MESON-SYMMETRY.md) showed that a full-rank meson can preserve the order-six combination. That does not solve the equation for the field setting the strength of the condensing force. Here we impose that equation alongside the light-quark equations.

## Holomorphic and gravitational conventions

Use the hierarchy of [the finite-radius ADS calculation](MIXED-SIX-A24-PHI6-ELLIPTIC-ADS.md). The light theory has \(f=10-r\) flavors with \(0\le r\le5\), and \(p=N_c-f=1+r>0\). Denote the universal axion-dilaton by \(S\) (distinct from the six FI singlets). In a regular local holomorphic frame, take the color gauge kinetic function to be \(k S+\Delta\), with \(k>0\) and threshold \(\Delta\) independent of \(S\) at fixed other chiral fields. The matching factor from massive flavors is then also independent of \(S\) in this frame, provided their perturbative holomorphic masses are held at fixed singlets. Use \(g^{-2}=\operatorname{Re}(kS+\Delta)\), so the coefficient of \(S\) in the one-instanton action is \(\lambda=8\pi^2 k>0\); the sign of the universal axion is chosen accordingly.

On a branch with \(\det M\ne0\), the single retained nonperturbative term is
\[
W_A=C\,e^{-\lambda S/p}(\det M)^{-1/p},\qquad \alpha=\lambda/p>0.
\]
\(C\ne0\) can depend on other chiral fields. Let \(W_P\) denote everything retained that is independent of \(S\) in the same frame; this is the perturbative superpotential under the axion shift. We assume \(W=W_P+W_A\), not that every other string nonperturbative correction is absent in the full model. In particular this is a one-term test. See Intriligator–Seiberg [hep-th/9509066](https://arxiv.org/abs/hep-th/9509066), §4.1, and Dudas–Mambrini [hep-th/0607077](https://arxiv.org/abs/hep-th/0607077), §2.1, for the gauge-invariant heterotic form of the coupling and ADS factor. We do not assume their flux superpotential for this candidate.

If \(S\) is dynamical in rigid supersymmetry, \(\partial_S W=-\alpha W_A\ne0\) already excludes a supersymmetric solution at finite \(S\) and nonsingular finite \(M\), regardless of the detailed analytic \(W_P\). This is not the fixed-\(S\) problem. With gravity use reduced Planck units, \(D_IW=\partial_IW+K_IW\), and require \(K_S=-\kappa<0\) real in this frame. For the leading heterotic \(K=-\log(S+\bar S-\delta V)\) with the anomalous vector set to zero in the scalar calculation, \(\kappa=(S+\bar S)^{-1}\). Supersymmetry requires
\[
W_P/W_A=-1-\alpha/\kappa.
\]
It is not enough for \(\partial_M W\) alone to vanish.

The anomalous gauge redundancy does not turn a nonzero covariant gradient into a solution. In unreduced variables for a non-R gauge action \(X\) with invariant \(K\) and \(W\), \(X^I D_IW=(X^I K_I)W\). The right-hand side vanishes at zero moment map. Eliminating the heavy vector on that supersymmetric quotient removes a redundant combination, not the demand that the full covector vanish on both the physical tangent and the gauge direction. One may instead use a gauge-invariant coordinate containing \(S\) and the FI fields; one must not simply hold the real gauge coupling fixed because an axion enters the vector. The matching and gauge-invariance checks in the ADS note apply.

## A sign obstruction and an all-degree diagnostic

Work in a full-rank semiclassical quark chart. Let \(E=\tfrac12\sum_\Phi \Phi\partial_\Phi\) with the sum over the light quarks and antiquarks, holding \(S\) and spectator chiral fields fixed. Its normalization gives each meson degree one. There are \(f\) rows in \(M\), so \(E W_A=-(f/p)W_A\). Write \(c=EK\), real and nonnegative for the canonical or positive quadratic light-quark metric with fixed spectators, and assume these properties in the test. The contracted quark F equation is
\[
0=E W_P-(f/p)W_A+c(W_P+W_A).
\]
For \(EW_P=d W_P\) with any \(d>0\), it implies
\[
\frac{W_P}{W_A}=\frac{f/p-c}{d+c}
=-1+\frac{d+f/p}{d+c}>-1.
\]
This contradicts the dilaton equation. For \(W_P=0\) the dilaton equation directly fails. This rules out a finite supersymmetric vacuum in the homogeneous truncation for all allowed heavy ranks, even if the meson-only problem can be solved at fixed \(S\).

For a general analytic tree superpotential, choose a reference degree \(d>0\) and set the degree defect \(R_d=(E-d)W_P\). If both equations hold in the above approximation, then instead
\[
\frac{R_d}{W_A}=d+\frac{f}{p}+(d+c)\frac{\alpha}{\kappa}.
\]
Thus on any proposed weak-coupling branch where the degree defect is too small to meet this positive bound, the obstruction persists. This is a necessary condition, not an assertion that the true defect is small. Singlet displacements, several meson degrees, an independent \(S\)-dependent term, or departures from the assumed Kähler gradients must be evaluated rather than discarded. The charge test alone does not determine the defect or the superpotential coefficients.

## What a successful frozen-coupling balance would do

As a cross-check, make gravity negligible, fix spectators, and suppose \(\partial_M W=0\) has a full-rank solution of the homogeneous problem at one value of \(S\). Homogeneity maps it to \(M(S)=e^{-\alpha(S-S_0)/(d+f/p)}M(S_0)\), locally on a chosen nonzero branch. Both surviving terms scale on this family like \(\exp[-\lambda d(S-S_0)/(pd+f)]\). The meson equation also gives \(dW_P=(f/p)W_A\), so their sum is nonzero and inherits the slope. For \(d=1\) this is \(\lambda/N_c\) at every heavy rank, the familiar mass-deformation exponent. The scaling is holomorphic, not a simultaneous solution of the gauge D equations or a proof of a real runaway.

We have neither ruled out other supersymmetric regimes or nonsupersymmetric vacua nor shown that this approximation holds at infinite radius. We also have not shown that any condensate makes the \(1/6,1/3,1/2\) cubic disappear. The order-six symmetry remains a kinematic possibility from the charge calculation; establishing a stable interacting background needs additional dynamics.
