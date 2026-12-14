# A vanishing source for the half-mode does not remove its mixing

**Status:** exact statement about the leading holomorphic
source and an exact Hessian in a frozen model with freely
chosen coefficients. This is not a prediction of the
mass or survival of the half-mode in the string vacuum.

## A gauge-invariant direction through the proposed point

In the [degree-three meson witness](MIXED-SIX-A24-PHI6-ELLIPTIC-MESON-CUBIC.md),
the two forced mesons sit at positions \((2,2),(3,1)\);
write their nonzero values as \(m_2,m_3\). The optional
source positions are absent on that support. The
[direct source census](MIXED-SIX-A24-PHI6-ELLIPTIC-MESON-MASSES.md)
gives the same full charge for both forced mesons, with
the same singlet dressing \(S_6\). Their ratio is thus a
physical gauge-invariant complex direction. The motion
\(m_2\mapsto e^r m_2,\ m_3\mapsto e^{-r}m_3\) leaves
their product and the ADS determinant fixed. Its relative
phase at fixed magnitudes is tangent to the canonical
moment-map locus.

At first meson degree define \(f_i=c_i S_6m_i\), the
actual unknown coefficients \(c_i\) included. For this
pair of sources,
\[
 W_{\rm source}=A(f_2+f_3),\qquad
 \partial_r\partial_A W=f_2-f_3 .
\]
If the linear push on \(A\) is cancelled, \(f_2+f_3=0\),
yet a nonzero coefficient gives \(f_2-f_3=2f_2\ne0\).
Thus the vanishing source is not equivalent to a vanishing
mixed Hessian. This is a leading-order contribution, not
an exclusion of cancellation by additional operators.
Likewise an optional meson set to zero can still have
a nonzero derivative with respect to its own fluctuation.
The known [massive pole](MIXED-SIX-A24-PHI6-ELLIPTIC-EXACT-POLE.md)
does not determine the local \(c_i\).

## Exact frozen Hessian benchmark

Freeze the six singlets and the dilaton and retain only
the paired log-meson fluctuations \(x_i=\delta\log m_i\),
the eight witness terms, the single ADS term, and the
linear coupling to \(A\) above. Set the direct \(A^2\)
entry to zero in this **restricted model**, not in the
physical theory to every order. The ADS term divided by
its value at the point is \(e^{-\sum_i x_i}\). For a
monomial with row-count vector \(v\), its normalized
Hessian contribution is its value times \(vv^T\).

Let \(V\) have columns in the order
\((v_{02},v_{03},v_{66},v_{189},v_{249},v_{579},v_{999})\),
with repeated indices counted with multiplicity.
Then \(v_{026}=v_{02}+v_{66}/2\) and
\(\mathbf1=Va\), where \(a=(0,1,1/2,1,1,1,-2/3)^T\).
The hidden Hessian is \(W_{\rm ADS}VLV^T\), with
\(L=D+aa^T\). The diagonal of \(D\) is
\((0,s,e,s,s,s,-2s/3)\), and \(D_{02}=D_{20}=d\) are
its only nonzero off-diagonal entries, with
\[
 d=23s/6-t,\qquad e=-17s/12+t/2 .
\]
Here \(s,t\) are the row and total coefficients of the
witness, not the singlets or the axion-dilaton.

For real \(s>0,t<0\), \(V\) has rank seven and
\(\det L=\tfrac23 d^2s^5[1+10/(3s)]\) is nonzero.
The surviving three log-null directions are
\((j,k,-j,-j,j,\ell,0,-\ell,-k,0)^T\).
At source cancellation the mixed column is \(f_2Vu\),
where \(u=(1,-1,0,0,0,0,0)^T\).
It annihilates all three null directions. On the
responsive subspace the inverse contraction is
\[
 {\cal R}=u^TL^{-1}u
 =-\frac e{d^2}+\frac1s
 -\frac{(1/(2d)-1/s)^2}{1+10/(3s)}
 >\frac7{10s}.
\]
Indeed \(e<0,\ d>23s/6\) and the subtracted term is
smaller than \(3/(10s)\). At the rigid example
\(s=1,t=-2\), the exact value is \(13984/15925\).
The formula for general \(s>0\) is a holomorphic matrix
identity; in the frozen rigid model \(s=1\) is the
stationary row value. It is not a supergravity fermion
mass formula.

As a result, when \(f_2\ne0\), the enlarged holomorphic
Hessian has rank eight and keeps only those three
paired null modes, with no \(A\) component. This rank
statement does not require a hierarchy. If its seven
responsive hidden modes are heavy enough to eliminate,
the induced holomorphic entry is
\(-f_2^2{\cal R}/W_{\rm ADS}\); a direct entry, if
present in a larger model, adds to that expression.
The hierarchy is an extra condition, not established here.

The full quantum calculation must include unpaired mesons,
singlets, the dilaton, gauge reduction and the corrected
Kähler metric, and keep rather than eliminate any truly
light hidden modes. No actual eigenvalue is supplied by
the witness or by these rank identities.

Reproduce with
`pytest tests/test_mixed_six_a24_phi6_elliptic_meson_mixing.py -q`.
