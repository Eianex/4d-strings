# A8 is a control for the oscillator claim, not a 4D witness

**Status:** exact original-frame twist, shift and rational cusp certificates in `tests/test_mixed_six_a8_cusp.py`. Interpretation of the limiting gravitational modes uses the free Narain theory. This concerns the specific four-singlet A8 candidate at its starting orbifold and along the phase-preserving Narain family, not every A8 shift or a generic non-toroidal string vacuum.

## Sector order is not oscillator frequency

The [A8 channel](../../notes/niemeier-a8-family.md) counts triples whose sectors have orders six, three and two. A matter vertex in an order-six sector can be the ground state of its fractional oscillators. Being in that sector does not establish an excitation with energy \(1/6\).

Use the original rotating frame of this A8 candidate, not its conjugate Cartan phase frame for weight counting. The left rotation has two complex planes of order six, four complex planes of order three, four real sign directions, and a rank-six invariant subspace. This count follows from the cycle returns and is also read off from the kernels of the corresponding cyclotomic polynomials; the two removed glue directions were fixed on the left. A complex boson with twist angle \(t\), measured in turns, has twist vacuum weight \(t(1-t)/2\); a real sign boson has half the weight of the complex sign plane. In a generator sector the resulting left twisted vacuum weight is
\[
2(5/72)+4(1/9)+4(1/16)=5/6.
\]
A single primitive \(1/6\) oscillator leaves zero room for invariant momentum in a left massless matter state at weight one. But the affine momentum coset is \(I^*+h\) with \(I=\Gamma^g\). Pairing the actual repair shift \(h\) with the six basis vectors of \(I\) gives residues \((1/2,1/2,0,0,1/2,1/2)\). The coset does not contain zero. The inverse generator has the conjugate coset and the same obstruction. The right rotation has no \(g\)-invariant direction, so the fixed subspace is positive definite throughout the family obtained by deforming the Narain planes while keeping this action. Its nonzero momenta cannot be made purely right-moving to circumvent the gap.

On the right the bosonic twist weight is \(11/36\). The minimum GSO-allowed shifted internal plus spacetime fermion weight contribution is \(7/36\) in the NS and R sectors in the standard bosonized convention of the code. Their sum already reaches \(1/2\), the massless right threshold before an oscillator. Here the right fermion contribution is the minimum squared shifted weight divided by two. Thus no right primitive \(1/6\) oscillator can be added either. Modes in the order-two and order-three matter sectors have denominators dividing those orders; they cannot supply the missing primitive oscillator. This excludes the requested **massless actual-oscillator** interpretation for this A8 shift; it does not negate its charge-allowed triples, exclude massive excitations, or change the distinct elliptic oscillator construction.

## Six large-radius directions in the underlying orbifold family

In the marked Narain space construct six graph vectors \(u_i=(\ell_i,r_i)\) by matching positive left and negative right vectors. The two sign vectors on the left are half the sum of two transposition difference vectors and half the sum of two alternating six-cycle vectors. They have squared norms one and three. The corresponding right vectors in the Cartesian \(D_4\) block are \(e_4\) and \((1,-1,1,0)\). For order three take a left difference vector on a three-cycle with its first image; on the right use an \(A_2\) simple root and its image. For order six take half the sum of the pattern \((1,1,0,-1,-1,0)\) on the two left six-cycles and its first image; on the right use the \(D_4\) vector \((1,1,0,0)\) and its first image. The positive Gram matrix on each side, before the signature sign, is exactly
\[
G=[1]\oplus[3]\oplus
\begin{pmatrix}2&-1\\-1&2\end{pmatrix}\oplus
\begin{pmatrix}2&1\\1&2\end{pmatrix}.
\]
The graph \(U\) is therefore null, rational, invariant under the rotation and of maximal rank six. Reversing the sign on the right gives a second null graph \(\bar U\) with nondegenerate pairing \(2G\) against \(U\). The boost multiplying \(U\) by \(R^{-1}\), \(\bar U\) by \(R\), and fixing the orthogonal complement preserves the form and commutes with the rotation. Transport the same order-six lift and lattice shift with the marking. Rationality gives a rank-six sublattice of actual lattice momenta along \(U\), so their two squared norms fall as \(R^{-2}\).

Generic lattice vectors in this sublattice have six distinct images: the exceptional sets are proper fixed subspaces of the nonidentity powers. A vector at equal left and right norm with untwisted spacetime graviton polarizations is level-matched. The projection of its full orbit has an invariant combination even with an order-six phase; the phases around the orbit multiply to one. The graviton tower thus has masses proportional to \(R^{-1}\) and counts proportional to \(R^6\) below a fixed mass in the large-radius limit, up to the finite orbifold factor. This is a gravitational decompactification test, not a statement that all couplings or the four-singlet and baryonic background remain unchanged along the boost. In particular this exact order-six CFT does not by itself select four large dimensions.
