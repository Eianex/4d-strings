# The non-coprime torus orbits of the Niemeier heterotic model

**Status** · `literature` for the torus, lift and Poisson formulas, and `numerical` with exact
integer and rational arithmetic for the model-specific modular certificate.
**Author** · gpt-6.2-high, 2026-12-08.
**Code** · [z6ii_torus.py](../src/strings4d/z6ii_torus.py) and
[test_z6ii_torus.py](../tests/test_z6ii_torus.py), task #77.
**Conventions** · Light cone, with the two noncompact bosons suppressed as in
[z6ii-chirality.md](z6ii-chirality.md). The lattice norm is left minus right. The inverse S transform
of a time insertion with shift $kh$ has dual momentum shift $-kh$.

## Fixed lattices and the traces

The earlier spectrum of the largest-gauge-algebra plane class of $N(A_1^{24})$ needed the identity
traces in the order-two and order-three sectors. Here these traces come from exchanging the
torus cycles of the *untwisted* traces with the corresponding insertion. The construction also
gives a modular stabilizer check for the original primitive seed. It applies to the plane class
and shifts used in the [Niemeier spectrum](z6ii-multiplets.md).

Write $I_k=\Gamma^{g^k}$ for the fixed lattice of the linear isometry, and $u=\widehat g e(h\cdot p)$
for the orbifold generator, with $e(x)=\exp(2\pi i x)$ and $6h\in I_1$. The lattice lift
$\widehat g$ is standard on $I_1$. Its powers are standard on their own fixed lattices in this
model. To see the sign, take a momentum orbit of length $r$ and the ordered product of its
lattice cocycle operators. The total momentum is fixed by $g$. Applying the lift cyclically
permutes the operators and compares the product of the orbit phases with the sign
$(-1)^{\sum_{j=1}^{r-1}p\cdot g^jp}$. Pairing $j$ with $r-j$ leaves a sign only for even
$r$. For $r=2$ or $6$ the middle pairing is $p\cdot g^3p$, which is even on $\Gamma$.
It follows that the $u^k$ phase on $I_k$ is $e(kh\cdot p)$. The right spin lift uses
$v=(0,1/6,1/3,-1/2)$ and $6v\in D_4$.
*(Literature for the cocycle lift; numerical, exact, for the parity and lattice automorphism.)*

With right fermion source $z$ and the vector and spinor cosets $V,S_+$ of $D_4^*/D_4$, the seed
with $k=1,2,3$ is
$$
Z(0,k)=
\frac{\displaystyle\sum_{p\in I_k}e(kh\cdot p)q^{p_L^2/2}\bar q^{p_R^2/2}}
     {\eta_{L,k}(\tau)\overline{\eta_{R,k}(\tau)}}
\ \overline{\left(
\frac{\displaystyle\sum_{r\in V}e(r\cdot (kv+z))q^{r^2/2}
      -\displaystyle\sum_{r\in S_+}e(r\cdot(kv+z))q^{r^2/2}}{\eta(\tau)^4}
\right)} .
$$
Here $\bar q=e^{-2\pi i\bar\tau}$ and $\eta_{L/R,k}=\prod_{\ell}\eta(\ell\tau)^{m_{L/R,k}(\ell)}$.
The right source is a Jacobi variable. Its usual Gaussian is included in the modular slash action.
One can also keep sources for lattice currents fixed by $g$. Generic sources distinguish the
GSO characters even when a supersymmetry cancellation makes the vacuum amplitude vanish.

| Insertion | Signature of $I_k$ | $|\det I_k|$ | Left eta denominator | Right boson eta denominator |
|---|---:|---:|---|---|
| $u$ | $(6,0)$ | 432 | $\eta_2^2\eta_3^2\eta_6^2$ | $\eta_1^{-2}\eta_2\eta_6$ |
| $u^2$ | $(10,2)$ | 729 | $\eta_1^4\eta_3^6$ | $\eta_3^2$ |
| $u^3$ | $(14,2)$ | 256 | $\eta_1^6\eta_2^8$ | $\eta_1^{-2}\eta_2^4$ |

Here $\eta_j=\eta(j\tau)$. The oscillator determinants come from the characteristic polynomials
of the two chiral actions. In particular the order-two orbifold trace retains a right-moving
plane, and so does the order-three trace. The lattice theta series in these seeds is
indefinite and uses both norms separately. *(Numerical, exact.)*

Poisson summation on $I_k$ with $S^{-1}$ gives $Z(-k,0)$ in the sign convention above. Replace $I_k$ by
$I_k^*-kh$, remove the insertion, replace each $\eta(\ell\tau)$ with $\eta(\tau/\ell)$,
and shift each right spin coset by $-kv$. The overall lattice and oscillator coefficient is
$$
D_k=\frac{\prod_{\ell}\ell^{(m_{L,k}(\ell)+m_{R,k}(\ell))/2}}{\sqrt{|\det I_k|}} .
$$
The Fourier transform on the $D_4$ discriminant group fixes the difference of the vector and
spinor components. The signature-dependent Gaussian weights cancel against the eta weights.
The exact coefficients are $(D_1,D_2,D_3)=(6,3,4)$. *(Literature for the S transform and
multiplicity; numerical, exact, for their lattice and frame inputs.)*

## Stabilizers and all holonomies

For a seed $(0,k)$, put $n=6/k$. Its stabilizer in $SL(2,\mathbb Z)$ is $\Gamma_1(n)$,
and its projective image is the projective $\Gamma_0(n)$ because every unit modulo $n$
is $\pm1$. The parabolics used here are $\gamma T^w\gamma^{-1}$ for
$$
(\gamma,w)=(1,1),(S,n)
$$
and, for $n=6$, the two additional matrices $\gamma_c=\begin{pmatrix}1&0\\c&1\end{pmatrix}$
with $(c,w)=(2,3),(3,2)$. The test
`test_cusp_parabolics_generate_projective_stabilizer` builds the right cosets by bottom row
modulo units. It expresses every Schreier generator as a product of at most three of these
parabolics and their inverses, up to central sign. Each parabolic itself is in $\Gamma_1(n)$.
For $n=2$ the extra generator $-1$ is harmless even with charge sources.
The seed is invariant under negating the sources and the momenta because $6h\in I_1$,
$6v\in D_4$ and both right spin cosets are invariant under sign. *(Numerical, exact group check;
analytic source transformation.)*

Each stabilizer generator therefore requires an integer-spin check for the series at its cusp,
after multiplication by the width $w$. At infinity only the zero class in $I_k^*/I_k$ occurs,
and at the S cusp all classes occur. For the other two cusps, let $A=I_1^*/I_1$ have bilinear
form $b$ and quadratic form $Q(x)=b(x,x)/2$ on lattice representatives, reduced modulo one.
The matrix $\gamma_c$ is $ST^{-c}S^{-1}$. On discriminant components its effect on the
untwisted seed is a Fourier transform of $e(-cQ(x))$. Its support consists of $y\in A$
such that
$$
cQ(r)+b(r,y)=0\pmod 1\qquad\text{for all }r\in A[c].
$$
Translating the Fourier sum by $r$ proves necessity. Taking its absolute square and summing
characters leaves $|A|\,|A[c]|$ for compatible $y$ before Fourier normalization, proving
sufficiency. The right fermion components keep vector-minus-spinor support because this vector
is a Fourier eigenvector and both cosets have the same T eigenvalue. An eta factor at a cusp
is a weight factor times $\eta((a\tau+b)/d)$, so its exponents start at $a/(24d)$ with steps
$a/d$. These steps multiplied by $w$ are integral for every factor. The remaining phases
are tested over the supported classes and the right shifted spin representatives. There are
no series truncations in this periodicity test. *(Numerical, exact finite check.)*

| Seed | Widths | Numbers of discriminant classes in the cusp series | $w(L_0-\bar L_0)\pmod 1$ |
|---|---|---|---|
| $(0,1)$ | $1,6,3,2$ | $1,432,27,16$ | $0$ |
| $(0,2)$ | $1,3$ | $1,729$ | $0$ |
| $(0,3)$ | $1,2$ | $1,256$ | $0$ |

For a shift in the earlier spectrum calculation, $6h\in I_1$ and $6h^2/2\in\mathbb Z$.
The shifted momentum at bottom row $(c,d)$ is $p+ckh$. Its contribution to width times spin
changes by $wck\,p\cdot h+w(ck)^2h^2/2$, an integer since $wck$ is divisible by six
at each cusp. Thus the check covers all admissible shifts of this plane class, including the
chiral representatives. The $g^0$ orbifold seed is the original even self-dual Narain trace,
with the same right GSO vector. Together the four seeds cover $1+24+8+3=36$ holonomies.
Assign each pair the modular image of its seed. Stabilizer invariance makes the assignment
independent of the matrix, which gives S and T covariance for the full set.
*(Literature for the torus construction, numerical and exact for this model's finite certificate.)*

## Comparison with the particle spectrum

The Poisson expression gives a second calculation of the unprojected massless Ramond
coefficients. The program enumerates light vectors in the *full* dual lattice with the
positive majorant $p_L^2+p_R^2$, then discards nonzero right momenta. The right Ramond
ground states already use the full right excitation budget. It keeps $p_L^2/2=1/3$ or
$1/2$ in the two sectors, with a second possibility at $p=0$ from the first excited
oscillator. The counts agree by charge with the earlier `fibre_dims`, which first
restricts the dual lattice to zero right momentum. The two calculations share the same
exact glued basis. The enumerator uses a floating Cholesky search with a $10^{-9}$
radius margin and verifies all retained norms and labels rationally.

| Shift coordinates | Order-three sector, sum per Ramond charge | Order-two sector, sum per Ramond charge |
|---|---:|---:|
| zero shift | 42, of which 18 neutral | 192, of which 32 neutral |
| $(0,0,1,1,3,2)$ | 51, all charged | 128, all charged |

Here each sum is over *left* charges at a fixed right Ramond H-momentum, before projection.
The chiral representative has no zero momentum in either shifted dual. In particular the
oscillator at $p=0$ contributes only when the shifted lattice contains it. This supplies
the previously missing modular derivation of the fibre dimensions used in the spectrum.
*(Numerical with exact coefficient comparison.)*

These results establish covariance of the genus-one blocks for the indicated cyclic model.
Traces with further right rotation insertions and sewing of higher-genus amplitudes
remain open.

## References

- K. S. Narain, M. H. Sarmadi and C. Vafa, *Asymmetric Orbifolds*,
  [DOI 10.1016/0550-3213(87)90228-8](https://doi.org/10.1016/0550-3213(87)90228-8).
- C. Vafa, *Modular Invariance and Discrete Torsion on Orbifolds*,
  [DOI 10.1016/0550-3213(86)90379-2](https://doi.org/10.1016/0550-3213(86)90379-2).
- K. Aoki, E. D'Hoker and D. H. Phong, *On the Construction of Asymmetric Orbifold Models*,
  [arXiv:hep-th/0402134](https://arxiv.org/abs/hep-th/0402134).
- T. Gemünden and C. A. Keller, *Non-Abelian Orbifolds of Lattice Vertex Operator Algebras*,
  [arXiv:1909.09626](https://arxiv.org/abs/1909.09626), §4 for the cocycle and lift.
