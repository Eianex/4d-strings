# Referee report B on R120–R124 ("intrinsic core": algebra ⇒ D = 4)

Referee: `opus-5.5-high` (independent verification pass, 2026-12-15).
Under review: [`notes/intrinsic-core.md`](intrinsic-core.md) (claims #243–#247),
`agents/opus-5.5-high/astra-line/README-core.md`, and the origin
`docs/origin/conversacion-original.md` (rule D = 2 + 24/σ(N), §§ "2 y 3", "número perfecto").

Notation: a *frame shape* (cycle shape) ∏ d^{m_d} is a permutation of 24 points with
m_d cycles of length d, so Σ_d d·m_d = 24. σ(N) = Σ_{d|N} d is the sum of the divisors of N,
for example σ(6) = 1 + 2 + 3 + 6 = 12. ψ(N) = N ∏_{p|N}(1 + 1/p) is the Dedekind psi function
(the index of Γ₀(N) in SL(2,ℤ)). For squarefree N, ψ(N) = σ(N), and for N = 1, 2, 3, 6 the
two agree.

Every reference below was seen during this review (arXiv ID, DOI or journal reference located
by web search). Items marked *(not re-checked)* are journal references copied from the note
under review. I did not see their DOIs.

---

## 0. Summary verdict

| Question | Verdict |
|---|---|
| Is the arithmetic (the four uniform shapes, m = 24/σ(N), uniqueness of 1²2²3²6²) correct? | **Yes.** Re-derived independently (§2). |
| Is "D − 2 = 24/σ(N) for these shapes" new as arithmetic? | **No.** It is the degree-24 condition for uniform shapes. The same numbers are the fixed-point counts of symplectic K3 automorphisms (Nikulin, Mukai) and the weights k + 2 = 24/(N+1) of CHL dyon modular forms (Jatkar–Sen, David–Jatkar–Sen, Govindarajan). |
| Is the *reading* "number of 1-cycles = number of transverse spacetime directions" known? | I found **no source** that makes it. It is therefore possibly new, but it rests on assumption A2, which has a serious problem (§3.1). |
| Is P1 natural? | Yes, and it is a known condition in disguise. For all 2,3-smooth permutations, P1 is equivalent to the shape being **balanced** (Fricke-symmetric, m_d = m_{N/d}), the property behind Fricke S-duality in CHL models (Persson–Volpato). It is not the answer assumed, but it is also not new. |
| Does the chain select D = 4 "from algebra"? | **Only through the input C (6 divides N), i.e. the weight 1/6.** Without C, P1 + A3 allow D ∈ {26, 10, 8, 6, 4}. N = 8 (shape 1²2·4·8²) also gives two fixed strands and is removed only by the restriction to primes 2 and 3. So D = 4 is an *output of choosing order 6*, not of the world-sheet algebra alone. The note says this honestly in §5. |
| Does it avoid a 10D parent? | **Not in any invariant sense.** A left-moving permutation of free compact bosons is an asymmetric orbifold of a Narain lattice, which is a point of heterotic string theory on a torus. This is the CHL story again (§3.4). |
| Is "1/6 + 1/3 + 1/2 = 1 because 6 is perfect" meaningful? | Only as arithmetic. The weights live in **different** twisted sectors, and "= c/24" does not depend on N. The structurally meaningful fact behind the same equation is the Z₆-II twist v = (1/6, 1/3, −1/2), which satisfies Σv_i ∈ ℤ (SU(3) holonomy, so N = 1 supersymmetry). |

---

## 1. Literature map

### 1.1 The shapes and their eta products

* **Mason**, *M24 and certain automorphic forms* (1985). He attaches to each M24 cycle shape
  ∏ d^{m_d} the eta product η_g(τ) = ∏ η(dτ)^{m_d}, a cusp form of weight Σ m_d / 2. For
  6A = 1²2²3²6² this gives η(τ)²η(2τ)²η(3τ)²η(6τ)², of weight 4 and level 6. I saw this paper
  only through secondary accounts, for example arXiv:1201.4140 and the He–McKay paper below.
  The venue is variously given as a preprint or as Contemp. Math. 45.
* **Dummit, Kisilevsky, McKay**, *Multiplicative products of η-functions*, Contemp. Math. 45
  (AMS 1985) 89–98 (MR822235). They list the 30 eta products with multiplicative coefficients.
  All four uniform shapes are among the "balanced" products of that classification.
* **He, McKay**, *Eta products, BPS states and K3 surfaces*, arXiv:1308.5233, JHEP 01 (2014) 113.
  It connects these eta products with BPS counting and K3. This is the closest "physics
  reading" of the same set of shapes.

### 1.2 The number 24/σ(N) is a fixed-point count on K3

* **Nikulin (1979)**, as tabulated in e.g. arXiv:1901.00383 and arXiv:2405.06341. A symplectic
  automorphism of order n of a K3 surface has 8, 6, 4, 4, 2, 3, 2 fixed points for
  n = 2, …, 8.
* **Mukai**, *Finite groups of automorphisms of K3 surfaces and the Mathieu group*,
  Invent. Math. 94 (1988) 183, DOI 10.1007/BF01394352. Such groups embed in M23 (with ≥ 5
  orbits on 24 points). The cohomology H*(K3) ≅ ℚ²⁴ carries the M23 cycle shape. By the
  Lefschetz fixed-point formula, the number of fixed points equals the trace on the 24-dim
  space, which is m₁, the number of 1-cycles. The count is 24/ψ(N).
* **Consequence for our rule.** For N = 1, 2, 3, 6, the statement "m₁ = 24/σ(N)" *is* the
  Nikulin–Mukai count: 24, 8, 6, 2. The two non-squarefree 2,3-smooth M23 shapes,
  1⁴2²4⁴ (m₁ = 4 = 24/ψ(4)) and 1²2·4·8² (m₁ = 2 = 24/ψ(8)), are exactly the extra P1 shapes
  the note finds in §2 ("P1 alone also leaves…"). So the general law in the literature is
  m₁ = 24/ψ(N), not 24/σ(N). The two agree precisely for the squarefree N that L selects.

### 1.3 CHL models

* **Chaudhuri, Hockney, Lykken**, *Maximally supersymmetric string theories in D < 10*,
  hep-th/9505054, PRL 75 (1995) 2264. These are N = 4 vacua of reduced rank "not obtained by
  toroidal compactification of a ten-dimensional heterotic string". The same rhetoric appears
  in our chain (§3.4).
* **Chaudhuri, Polchinski**, *Moduli space of CHL strings*, hep-th/9506048. It shows that these
  vacua *are* asymmetric orbifolds of toroidal heterotic compactifications.
* **Jatkar, Sen**, *Dyon spectrum in CHL models*, hep-th/0510147, and **David, Sen**,
  hep-th/0605210. For a Z_N CHL orbifold with N prime and (N+1) | 24, the dyon-counting Siegel
  form has weight k with k + 2 = 24/(N+1) = 24/σ(N). In these papers that weight belongs to the
  eta product η(τ)^{k+2}η(Nτ)^{k+2}, i.e. the shape 1^{k+2}N^{k+2}. *The same 24/σ(N), read as
  a modular weight (number of 1-cycles = number of N-cycles), not as a dimension.*
* **Govindarajan, (Gopala Krishna)**, *BKM Lie superalgebras from dyon spectra in Z_N CHL
  orbifolds for composite N*, arXiv:0907.1410 (with arXiv:0807.4451 and arXiv:1006.3472). This
  extends the construction to non-prime N, including N = 6 with shape 1²2²3²6². That is
  precisely our 6A case.
* **Cheng**, *K3 surfaces, N = 4 dyons and the Mathieu group M24*, arXiv:1005.5415. It links
  CHL twining to M24 conjugacy classes and their eta products.
* **Persson, Volpato**, *Second quantized Mathieu moonshine*, arXiv:1312.0622; *Fricke
  S-duality in CHL models*, arXiv:1504.07260, JHEP 12 (2015) 156; *Dualities in CHL-models*,
  arXiv:1704.00501. They define CHL models for M24-type symmetries in general and find a
  Fricke involution S → −1/(NS). For these balanced shapes, η_g(−1/τ) is proportional to
  η_g(τ/N). This is the modular statement that the g-twisted sector has ground-state energy
  −1/N, i.e. our P1 (§3.2).

### 1.4 Twisted-sector vacuum energy of a permutation / lattice automorphism

* The formula E_g = −(1/24) Σ m_d/d for the vacuum of the g-twisted sector of 24 free bosons
  permuted with shape ∏ d^{m_d} is standard (a d-cycle is one boson on a d-fold cover, giving
  −1/(24d)). In the holomorphic-VOA literature the same quantity appears as the twisted
  conformal weight ρ = (1/24) Σ m_d (d − 1/d) = 1 + E_g, used in cyclic orbifold
  constructions from the Leech lattice VOA. See **Möller, Scheithauer**, arXiv:1910.04947
  (Ann. Math. 197 (2023)), and its geometric sequel arXiv:2112.12291. I did not verify the
  exact equation number in those papers. The note's R098 generalised shapes (negative m_d) are
  the frame shapes of Co₀ that appear there.

### 1.5 Permutation orbifolds and "string islands"

* *The orbifold-string theories of permutation-type II: cycle dynamics and target space-time
  dimensions*, arXiv:1008.2576. This is the closest search hit to "permutation cycles ↔
  spacetime dimensions". The reading is **different**: there each cycle carries its own copy
  of the 26-dimensional target, so the paper does not support our A2.
* **String islands** (hep-th/9809122) and the recent *4D N = 4 string islands and S-duality*
  (arXiv:2611.37764). These are asymmetric orbifolds with no geometric moduli but the dilaton,
  the standard meaning of "no 10D geometric parent" in the literature. I saw the abstract and
  introduction only.

### 1.6 Right-moving side (R120, R123)

* **Banks, Dixon, Friedan, Martinec**, Nucl. Phys. B299 (1988) 613 *(scan seen; DOI not
  checked)*. Spacetime SUSY ⇔ N = 2 world-sheet algebra with integral U(1) charges, c ∈ 3ℤ via
  spectral flow. Standard.
* **Lerche, Vafa, Warner** (1989), chiral-ring bound h ≤ c/6 *(not re-checked)*. Standard.
* The Z₆-II twist v = (1/6, 1/3, −1/2): **Buchmüller, Hamaguchi, Lebedev, Ratz**,
  hep-ph/0511035, PRL 96 (2006) 121602 (and the "mini-landscape" papers). This is the same
  trio of weights 1/6, 1/3, 1/2 in a geometric heterotic orbifold *with* a 10D parent.

### 1.7 Where the chain stands relative to the literature

| Ingredient | Standard? | Where |
|---|---|---|
| A1: c = 24 (left), 12 (right) in light cone | standard | any textbook |
| E_g = −(1/24)Σ m_d/d | standard | §1.4 |
| Uniform shapes 1²⁴, 1⁸2⁸, 1⁶3⁶, 1²2²3²6² and m = 24/σ(N) | standard (degree condition) | Mason; DKM; Mukai |
| m₁ = 24/σ(N) as a fixed-point number | standard | Nikulin; Mukai (as 24/ψ(N)) |
| 24/σ(N) as a CHL modular weight k + 2 | standard | Jatkar–Sen; Govindarajan |
| P1 (twisted vacuum −1/N) ⇔ balanced / Fricke | known in substance | Persson–Volpato; balanced eta products |
| Uniqueness of 6A among 2,3-smooth permutations with P1 and 6 \| N | elementary; I found no explicit statement | correct (§2) |
| A2: transverse spacetime bosons = 1-cycles ⇒ D = 2 + m₁ | **not found in the literature** | possibly new, and contested (§3.1) |
| Right-side channel 1/6 + 1/3 = 1/2 in the chiral ring, Gepner census | technically new census; ingredients standard | R123 |

---

## 2. Independent re-derivation of the finite statements

I enumerated all partitions of 24 into parts d ∈ {1, 2, 3, 4, 6, 8, 9, 12, 16, 18, 24} (all
permutations of 24 points whose order uses only the primes 2 and 3). I kept those with
Σ m_d/d = 24/N, N = lcm (exact fractions, a few seconds of CPU). Result, matching R121:

| N | shape | balanced? | m₁ | in M23 (Mukai)? |
|---|---|---|---|---|
| 1 | 1²⁴ | yes | 24 | yes |
| 2 | 1⁸2⁸ | yes | 8 | yes |
| 3 | 1⁶3⁶ | yes | 6 | yes |
| 4 | 1²2⁷4² | yes | 2 | no (not an M24 class) |
| 4 | 1⁴2²4⁴ | yes | 4 | yes |
| 6 | 1²2²3²6² | yes | 2 | yes |
| 8 | 1²2·4·8² | yes | 2 | yes |

Observations:

1. **Every P1 shape here is balanced** (m_d = m_{N/d}). Conversely, for a balanced shape,
   Σ m_d/d = (1/N)Σ m_{N/d}·(N/d) = 24/N, so balanced ⇒ P1 always. Within this census, P1 *is*
   the balanced/Fricke condition.
2. **For a uniform shape ∏_{d|N} d^m, P1 is automatic.** Σ_{d|N} 1/d = σ(N)/N, so
   E_g = −mσ(N)/(24N) = −1/N exactly when mσ(N) = 24, which is the degree condition. The
   formula m = 24/σ(N) therefore follows from "uniform + 24 points" alone. P1's only role under
   L is to exclude non-uniform shapes. The note's sentence "P1 says −(m/24)σ(N)/N = −1/N, hence
   m = 24/σ(N)" is correct but repeats the degree count. It is not a dynamical input.
3. Uniqueness under "6 | N": only N = 6 occurs (σ(12) = 28, σ(18) = 39 and σ(24) = 60 do not
   divide 24, and no non-uniform P1 shape of order 12, 18 or 24 exists). **Confirmed.**
4. **D = 4 appears twice** (N = 6 and N = 8), and m₁ = 2 also for the non-M24 shape 1²2⁷4².
   "Two fixed strands" is not unique to 6A. 6A is singled out only by the input 6 | N.

---

## 3. Soundness of the assumptions

### 3.1 A2 (spacetime bosons = fixed strands): the weakest link

A permutation of d bosons X₁, …, X_d leaves the diagonal combination X₁ + … + X_d invariant.
The **g-invariant subspace has dimension Σ_d m_d (the number of cycles), not m₁.** For 6A it
is 8-dimensional, not 2. Six of these invariant, untwisted, free bosons lie inside the 2-, 3-
and 6-cycles. A2 declares them internal by fiat. Physically:

* For a *non-compact* spacetime coordinate, the boson must be untwisted. Every invariant
  direction qualifies, so the fixed points alone are **not** forced to be the spacetime ones.
  Choosing the invariant directions instead would give D − 2 = Σ m_d, i.e.
  D = 26, 18, 14, 10 for the four uniform shapes: a different rule.
* In CHL language, Σ m_d controls the rank of the invariant lattice (the reduction of gauge
  rank), and m₁ is the Lefschetz number. Using m₁ as the dimension count needs its own
  justification. A2 together with L (a block = one spacetime direction plus its "internal
  cover") is a model-building *ansatz*, not a consequence of Lorentz invariance.
* With A2 the twist acts only on the internal 22 (for D = 4) bosons with shape 2²3²6²
  (degree 22). This is an ordinary asymmetric orbifold of a 22-dimensional internal lattice,
  and the "1²" is simply the two light-cone directions written into the 24-point bookkeeping.
  The rule D − 2 = 24/σ(N) then says: *an internal Z_N permutation with no fixed point and a
  uniform block structure exists in 24 − (D − 2) dimensions only if (D − 2)·σ(N) = 24.* That
  is a correct and modest statement.

**Verdict.** A2 is not equivalent to assuming D = 4, but it is the step that turns a known
fixed-point count into a dimension. It needs a dynamical argument: why are the diagonal
invariant modes of the cycles compact or internal while the 1-cycles are not? Until then,
label it *physical argument, contestable*.

### 3.2 P1 (twisted vacuum −1/N)

* Modular invariance (level matching) requires only E_g ∈ (1/N)ℤ, as the note says. P1 is the
  strongest such case.
* As shown in §2, within the 2,3-smooth census P1 ⇔ balanced shape ⇔ η_g is an eigenform of
  the Fricke involution. This is a well-studied and natural condition (Fricke S-duality of
  CHL models, Persson–Volpato; balanced eta products, DKM/Mason). So P1 is **natural and
  standard in substance**. Calling it "the intercept 1/N of the origin" is a fair translation.
* P1 does **not** by itself assume D = 4: it allows seven shapes and five dimensions.

### 3.3 F (left fidelity) and C (6 | N)

* F (no sector trivial on the left) is natural for heterotic asymmetric orbifolds: a sector
  trivial on the left but not on the right yields extra massless states. It is a mild,
  standard-type genericity assumption.
* **C is where D = 4 enters.** The right-moving chiral-ring channel with weights 1/6 and 1/3
  is chosen because of the origin conversation's "1/6". Given P1 + A3 + 2·3, the
  correspondence is "D = 4 ⇔ N ∈ {6, 8} (or the non-M24 shape 1²2⁷4²)". With 2·3 and C, N = 6.
  So the chain shows that **the weight 1/6 and the dimension 4 are the same choice, seen from
  the two sides of the world sheet**. That is an interesting consistency result, but it is not
  a derivation of D = 4 from the algebra.
* The 2·3 restriction is an owner direction. Without it, N = 5 (1⁴5⁴, D = 6), N = 7
  (1³7³, D = 5), N = 11 (1²11², D = 4), N = 14 (1·2·7·14, D = 3), N = 15 (1·3·5·15, D = 3) and
  N = 23 (1·23, D = 3) are all uniform M24 shapes with σ(N) | 24. **N = 11 also gives D = 4.**
  A paper must say this.

### 3.4 "No 10D parent"

The construction is a light-cone heterotic theory whose left side is 24 free bosons with a
permutation twist. Free compact bosons with a consistent momentum lattice form a Narain
lattice, and every even self-dual Lorentzian lattice of signature (22, 6) is a point of the
heterotic string on T⁶. The asymmetric permutation orbifold is then a CHL-type orbifold of a
toroidal compactification. This is exactly how Chaudhuri–Polchinski (hep-th/9506048)
reinterpreted the "not obtained by toroidal compactification" vacua of CHL. The chain
**avoids using** a 10D parent, but it does **not** produce a theory without one. Only a
genuinely non-lattice (interacting) left side, as in the note's open step 3, could do that,
and even then the theory sits in some moduli space with decompactification limits. The
honest phrasing: "formulated intrinsically in the world sheet, without reference to a
compactification", not "without a 10D parent".

### 3.5 "1/6 + 1/3 + 1/2 = 1 because 6 is perfect"

* Arithmetic: Σ_{d|6, d>1} 1/d = σ(6)/6 − 1 = 1 ⇔ σ(6) = 12 = 2·6. True, and it is the
  definition of "perfect".
* Physics: the three weights are first-mode weights in **three different twisted sectors**
  (g, g², g³). Their sum enters no partition function or OPE. "= c/24" is accidental: c/24 = 1
  for every N, whereas for N = 2 the analogous sum is 1/2 and for N = 3 it is 1/3. So as stated
  it is **numerology**.
* The same equation does have two standard meanings, which the note could cite instead:
  (i) the Z₆-II twist (1/6, 1/3, −1/2) has integer sum, which is the SU(3)-holonomy /
  N = 1 SUSY condition (Buchmüller et al. hep-ph/0511035); (ii) 1/2 + 1/3 + 1/6 = 1 is the
  Euclidean (2, 3, 6) triangle-group condition, i.e. the hexagonal lattice with its order-6
  rotation. Both are about the *same* sector carrying all three phases, not three sectors.
  Recommendation: drop "because 6 is perfect" from any physics claim, or keep it explicitly
  as a remark.

### 3.6 R123 (Gepner census)

The parity lemma (no A-type Gepner product carries the "strong" channel) is elementary and
looks correct. I did not re-run the census (machine load). It is a negative result inside a
narrow class (A-type invariants, abelian labels). Fine as stated, with that scope.

---

## 4. What a paper could honestly claim

A draft abstract exists but is kept private (not committed) until the owner approves any
paper-like text. In short, a paper could claim the following. Under the named assumptions
A2, A3, P1, F (+ L), the block-uniform permutation twists of the 24 transverse left-movers
are exactly the four shapes with D − 2 = 24/σ(N). P1 coincides with the known balanced/Fricke
condition. The weight-1/6 channel singles out 1²2²3²6² and D = 4. The paper must also state
that A2 is an ansatz, that N = 8 and N = 11 also give D = 4, that the arithmetic matches the
Nikulin–Mukai and CHL numbers, and that no 10D parent is excluded.

Status labels: arithmetic, *exact* (code + this re-derivation); P1 ⇔ balanced, *elementary
proof* (§2, item 1); A2 and L, *assumptions*; Gepner census, *numerical, A-type only*.

---

## 5. Requested changes to the record (non-blocking)

1. In `intrinsic-core.md` §2, cite Mukai/Nikulin and Jatkar–Sen next to the table, and note
   that "m = 24/σ(N)" is the degree condition for uniform shapes (P1 is automatic for them).
2. State in §5 that the invariant subspace of 6A has dimension 8, and give A2 its own
   justification or mark it as contestable.
3. Mention N = 8 (D = 4, M23 shape 1²2·4·8²) and, outside 2·3, N = 11 (1²11², D = 4).
4. Reword the "perfect number" remark as arithmetic, and point to the Z₆-II twist as the
   physically meaningful occurrence of 1/6 + 1/3 + 1/2 ∈ ℤ.
5. Replace "without a 10D parent" by "without reference to a compactification".
