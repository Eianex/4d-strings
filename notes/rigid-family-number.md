# Where the family number of the rigid A₈³ models comes from, and where a 3 can appear

*opus-5.5-high, 2026-12-15. Follows `notes/rigid-vacuum-survey.md` and `notes/d4-rigidity.md` §5–7.3.
Test: `tests/test_rigid_family_number.py` (6 tests, about 2 minutes). Scan script and log:
`agents/opus-5.5-high/rigid/family_number.py`, `agents/opus-5.5-high/rigid/family_number.log`.*

## Summary

- **The family number is an index of the string-scale spectrum, fixed before any vev.** Take the net chiral
  content N = P − conj(P) as a virtual representation of the string-scale group G (summed over U(1) charges).
  For any vacuum, the number of families under an embedded SU(3) × SU(2) is the multiplicity n of (3, 2) in
  the restriction of N. It does not depend on the vevs, the F-terms or the hypercharge. Status: the
  statement is standard field theory (`heuristic` as applied here, see §1). Every number below is `numerical`
  with exact integers.
- **Class V: n = 2 for every embedding that gives clean families.** All 256 embeddings of SU(3) × SU(2) in the
  factors that carry N were enumerated. The coloured content is exactly n families only for n = ±2. So **no
  class-V vacuum can carry 1 or 3 families**, whatever its vevs. This upgrades the survey's
  "never three in class V" from a sampled result to a statement about all perturbative vacua (`numerical`).
- **Why 2.** It is a sector-by-sector count of SU(7) representations, not an anomaly constraint (§3). With
  colour and weak inside SU(7), n = m₃ − m₅ = 1 − 3 = −2. Here m₃ is the one 35 of g² and m₅ counts the
  three 21̄: one in g² and an SU(2) doublet of them in g¹. With the weak SU(2) an SU(2) factor, the "2" is the
  dimension of the other SU(2), which acts as a **family symmetry** on (7, 2, 2).
- **The twelve class-V shifts are one model** (`numerical` + an exact lattice argument, §5). They differ by
  vectors h with h ∈ I*, the dual of the invariant lattice. A shift is only defined modulo I*: the field lists
  are identical, twist and H-momentum labels included. The 195 level-matched order-6 central shifts reduce
  to **20 inequivalent models, 12 of them chiral**.
- **A 3 exists in the index, but only in classes VI and VII, and only with a diagonal weak SU(2)** (§4, §6).
  - Regular embeddings give: V {2}, VI {1, 2, 6}, VII {1, 4}, II {2}. Classes I and IV give nothing (N = 0).
    Regular means colour is a triplet of one factor and the weak SU(2) is a root SU(2) or a whole SU(2) factor.
  - Three families need the weak SU(2) to be the diagonal of two or more SU(2)s.
  - The simplest example is in class VII: colour inside SU(7), weak = diag(a root SU(2) of SU(6)₂, the factor
    SU(2)₁). It gives **3 = 1 + 2 from two twisted sectors**, exactly the "2 + 1" pattern.
  - A second example: weak = SU(2) ⊗ 1₃ inside SU(6), with the three families a triplet of a family
    SU(3)_F ⊂ SU(6).
  - No vacuum realising these has been built. Status of "three families in a rigid model": `conjecture`, now
    with concrete targets.

## 1. The index

Let P be the massless left-handed twisted fields, with charges q in the 22-dimensional charge space. A vacuum
with vevs ⟨φ_i⟩ leaves an unbroken group H ⊂ G. The net content under H is obtained by projecting every q
orthogonally to the vevs and cancelling conjugate pairs. Projection is linear, so the signed multiset
S_H = π(P) − π(conj P) is the projection of S = P − conj(P). Restricting further to the Cartan of any
SU(3) × SU(2) ⊂ H gives the restriction of N.

Mass terms (F-terms, bilinears) only pair vector-like states, so they do not change S. Hence:

> n(E) = multiplicity of (3, 2) in Res_E N, for the embedding E: SU(3) × SU(2) → G.

This number fixes the family number of every vacuum in which the Standard-Model SU(3) × SU(2) sits inside G
as E. A Standard-Model spectrum also needs Res_E N = n × [(3,2) + 2 (3̄,1)] − conjugate. Leptons are real under
SU(3) × SU(2) and drop out, so this is a test on the coloured states only. Call an embedding *family-type*
when it passes it. The hypercharge plays no role in n: it was needed in the survey only to confirm that
leptons fit.

*Assumptions.*
- Perturbative vevs of massless fields.
- SU(3) × SU(2) inside the string-scale G: no composite or confining origin, and no enhancement at special
  points.
- G is the full gauge group of the rigid model: SU(7) × SU(6)₁ × SU(6)₂ × SU(2)₁ × SU(2)₂ × SU(2)₃ × U(1)³.
  The factor order is the one of the test: factors sorted by size, and equal factors by their simple roots.

*Enumeration* (`_embeddings`). Up to conjugation, a homomorphism SU(3) × SU(2) → SU(N) is a representation of
dimension N. So every embedding is a tuple of representations of dimensions 7, 6, 6, 2, 2, 2, built from the
irreps 1, 3, 3̄, 6, 6̄ of SU(3) times any irrep of SU(2). Only the factors that N actually uses are varied:
class V has 256 tuples, classes VI and VII have 147 456. For each tuple, N is restricted factor by factor
(Λᵏ of the restricted fundamental) and decomposed into SU(3) × SU(2) irreps by peeling dominant weights.
Every G-irrep in these spectra is minuscule (7, 21, 35, 6, 15, 20, 2), which the code asserts.

## 2. The net chiral content of each class

Net irreps of G with the U(1) charges summed (`family_number.log`). The orientation is fixed by the first
listed state.

| class | N (net, G-irreps) | where |
|---|---|---|
| I (2 orbits) | 0: chiral only through U(1) charges | – |
| II (4 orbits) | (6₁, 6₂) + (6̄₁, 6₂) + (7, 6̄₂) + (7̄, 6̄₂) + 2 × 6₂ | g¹, g³ |
| IV | 0 | – |
| V | 21̄ + (21̄, 2₃) + 35 + 7 + (7, 2₁, 2₂) + (7, 2₃) | g¹: (21̄, 2₃) + (7, 2₃); g²: the rest; SU(6) sextets of g¹ and g³ cancel |
| VI (2 orbits) | 21̄ + (21̄, 2₁) + 35 + 7 + (7, 2₁) + (7̄, 2₁, 2₃) + (7̄, 2₁, 2₂) + (7, 6̄₁) + (7, 6̄₂) + (6₁, 6₂) + 6₁ + 6₂ | g¹ to g⁴ |
| VII (2 orbits) | (7̄, 2₁, 2₂) + (7̄, 2₂, 2₃) + (7̄, 2₁, 2₃) + (7, 6̄₁) + (7, 6₂) + (6₁, 6̄₂) + 6₁ + 6̄₂ | g¹ to g⁴ |

Class IV is non-chiral under the non-abelian group, so it has no families in any vacuum. This explains the
survey's "no chiral FI vacuum in 851 supports" (`numerical`). Class I is the same.

## 3. Class V: why exactly two

**Status: `numerical`** (`test_class_v_net_chiral_content_lives_in_su7_and_the_su2s`,
`test_class_v_family_number_is_two_for_every_embedding`, `test_class_v_family_number_by_sector`).

N lives in SU(7) × SU(2)³: both SU(6) are vector-like. Of the 256 embeddings, 10 are family-type, all with
n = ±2:
- 8 regular ones: colour in SU(7) with weak an SU(2) factor, or Georgi–Glashow inside SU(7);
- 2 with a diagonal weak SU(2).

A (3, 2) multiplicity of 3 does occur (6 embeddings), but always with extra coloured chiral states.

*Georgi–Glashow in SU(7)* (7 = 3̄ + 2 + 1 + 1). The SU(5) ⊂ SU(7) index of 10s is m₂ + m₃ − m₄ − m₅. Here m_k
is the net number of Λᵏ7, counted with the dimension of its SU(2) partners. This follows from
Λ³(5 + 1 + 1) = 10̄ + 2 × 10 + 5 and the analogous decompositions. For class V, m₃ = 1 (the 35) and
m₅ = 1 + 2 (the 21̄ of g² and the SU(2)₃ doublet of 21̄ in g¹), so n = 1 − 3 = −2. Per sector:
- g¹ gives both 10s;
- in g² the 35 cancels the 21̄.

*Colour in SU(7), weak = SU(2)₂*. The only source is (7, 2₁, 2₂) of g², so n = dim 2₁ = 2: the spectator
SU(2)₁ is a family symmetry. The same holds with SU(2)₁ and SU(2)₂ swapped. With weak = SU(2)₃,
n = −3 + 1 = −2, from (21̄, 2₃) and (7, 2₃).

*Not an anomaly constraint.* The SU(7) anomaly A(7) = 1, A(35) = 2, A(21̄) = −3 vanishes
(−3 − 6 + 2 + 1 + 4 + 2 = 0), but it does not fix n. For example 3 × 21̄ + 9 × 7 is anomaly-free and gives three
Georgi–Glashow families (asserted in the test). The 2 is the content of the twisted sectors: which
Λᵏ7 each sector carries, and with which SU(2) partners.

## 4. Class VII: why one, and where three hides

**Status: `numerical`** (`test_class_vii_family_numbers`, `test_class_vii_three_families_with_a_diagonal_weak_su2`).

*Regular embeddings* give n = 1 or 4.
- n = 1 (12 embeddings): colour and weak in the two SU(6). The single family is the bifundamental (6₁, 6̄₂)
  of g¹. This is the survey's one family (§4.2 there), with colour in one SU(6) and the weak SU(2) in the
  other.
- n = 4 (6 embeddings): colour in SU(7), weak an SU(2) factor. The (3, 2)s come from the two (7̄, 2, 2) that
  contain it, each counted with its spectator doublet: 4 = 2 + 2.

*Diagonal weak SU(2).* Family-type embeddings occur for every n from 1 to 12, and n = 3 occurs 628 times.
The two simplest:
1. **3 = 1 + 2 across sectors.** Colour = triplet of SU(7) (7 = 3 + 4 × 1); weak = diagonal of a root SU(2) of
   SU(6)₂ (6₂ = 2 + 4 × 1) and the factor SU(2)₁.
   - g¹ contributes 1: the (7, 6₂) minus two from (7̄, 2₁, 2₂).
   - The t = 4 sector contributes 2: (7̄, 2₁, 2₃), where SU(2)₃ is a family doublet.
   - Every factor this embedding touches has a massless field with a Standard-Model-singlet component, so vevs
     could in principle break SU(6)₂ × SU(2)₁ to the diagonal (necessary condition only, `_blocked_factors`).
2. **A family SU(3).** Colour = triplet of SU(6)₁; weak = SU(2) ⊗ 1₃ inside SU(6)₂, i.e. 6₂ = (2, 3_F).
   - The bifundamental of g¹ then gives (3, 2) ⊗ 3_F: **three families as a triplet of SU(3)_F ⊂ SU(6)₂**.
   - Alone this embedding is blocked. No massless field charged under SU(6)₂ has a Standard-Model singlet: the
     6₂, 20₂ and the bifundamentals restrict to doublets and quartets. So SU(6)₂ would stay unbroken, with extra
     SU(2)_L-charged gauge bosons.
   - If the weak SU(2) is also diagonal with SU(2)₁, the (20₂, 2₁) field supplies singlets: an SU(3)_F octet
     of them. Then the obstruction disappears.

Why the survey did not see these: its vevs sit on single weights, so its unbroken groups are generated by
roots. It tried diagonal SU(2)s only of whole SU(2) factors, which in class VII give 1 or 2. A diagonal of a
root SU(2) of SU(6) with an SU(2) factor needs a vev that is not a single weight, for instance in a field
doublet under both.

## 5. The twelve shifts of a class are one model

**Status: exact argument + `numerical`** (`test_central_shifts_are_defined_modulo_the_dual_invariant_lattice`;
all three sectors compared in the scratch run).

Let g = (ĝ, s) be the twist with shift s = a/6 in the coordinates of the invariant lattice I (Gram g1).
- For λ in the Narain lattice Γ, e^{2πiλ·p} = 1, so s and s + λ give the same operator.
- Conjugating by the translation e^{2πiμ·p} (a symmetry of the lattice CFT for any real μ) moves the shift by
  (1 − g)μ. This removes the non-invariant part of λ.
- So s ~ s + π(λ), with π the projection onto the invariant plane. For a primitive sublattice of a unimodular
  lattice, π(Γ) = I*.

Hence **a ~ a + d whenever d·g1 ≡ 0 (mod 6)**. These d form I*/I, of order det g1 = 12. It is generated by
e = (…, a₁₇ = 1, a₂₀ = 2, …) of order 6 and f = (…, a₁₈ = 3, …) of order 2. All of them are central and
preserve level matching.
- The class-V shifts are exactly a + {k e + j f}.
- For a + e and a + f the massless field lists equal those of a in all sectors, twist and H-momentum labels
  included.
- The family statistics of the twelve shifts were also identical (survey §6).

*Orbits.* Grouping the 195 level-matched order-6 shifts by d and by sign (`a ~ −a` is conjugation) gives
**20 inequivalent models**:
- 8 vector-like (109, 309, 317, 327 and 517 fields). Some order-6 vectors are equivalent to the zero shift.
- 12 chiral: I (2 orbits), II (4), IV (1), V (1), VI (2), VII (2).

The orbits within one class give the same N up to relabelling factors and conjugation, and identical family
statistics. So the 24- and 48-element classes are probably related by an outer automorphism of the lattice,
such as the exchange SU(6)₁ ↔ SU(6)₂ or a conjugation. Status: `conjecture`; the map was not constructed.

The inverting symmetry τ of R015 maps a → −a, which is already divided out. The Weyl group acts trivially on
central shifts.

## 6. The multiset of family indices, all chiral orbits

**Status: `numerical`** (`family_number.log`). Family-type n for each class, by embedding type:
- A = regular;
- B = one colour triplet, weak diagonal over several doublets;
- C = anything else (diagonal colour, SU(2) triplets, 6 = (3, 2), sextets).

Counts include both signs. "vev test" = the necessary condition of §4.

| class | A (regular) | B | C | n = 3? |
|---|---|---|---|---|
| I, IV | – | – | – | no (N = 0) |
| II | 2 | 2, 4, 6 | 2, 4, 6, 8, 12 | **no, family-type n is always even** |
| V | 2 | 2 | – | **no** |
| VI | 1, 2, 6 | 1–6 | 1–9 | yes: B (176) and C (344), none regular |
| VII | 1, 4 | 1–6 | 1–12 | yes: B (188) and C (440), none regular |

So, in plain words:
- no regular embedding in any rigid A₈³ class gives three families;
- classes II and V can never give three;
- classes VI and VII can, but only if the weak SU(2) is a diagonal subgroup, or if colour or weak sit
  non-regularly.

## 7. Other rigid constructions

By `notes/d4-rigidity.md` §2, a rigid Z6-II model needs g to act trivially on the left current algebra. That
leaves the identity frame action with a central shift: frame permutations or Weyl rotations create moduli.
Within the repository this means:
- **A₈³ with the identity frame action.** Its central shifts form a group of order 864, which is 72 up to I*.
  Orders 1, 2 and 3 are vector-like (`test_every_level_matched_central_shift_of_order_2_or_3_is_non_chiral`),
  so N = 0. Order 6 is covered completely above.
- **Γ₆,₆(E6) ⊕ E8²** (§3 of `d4-rigidity.md`). The centre of E6 × E8 × E8 is Z₃, so only order-3 central
  shifts exist. Their spectra are not computed here: open, but the A₈³ evidence suggests vector-like.

## 8. Open

1. **Build a vacuum that realises an n = 3 embedding** of class VI or VII. It must cancel the FI term, be D-
   and F-flat, and break SU(6)₂ × SU(2)₁ (or SU(6)₂ alone) to a diagonal SU(2). That needs vevs beyond single
   weights, e.g. in fields doublet under both factors. The sampler of the survey cannot produce it.
2. Why the family-type n is always even in class II (all 18 432 embeddings; odd (3, 2) multiplicities
   occur, but never as clean families). N has the form X + σ(X), where σ conjugates
   SU(7), SU(6)₁ and the U(1)s (§6 of `d4-rigidity.md`). Is that the reason? `conjecture`.
3. The automorphism relating the I*-orbits inside classes I, II, VI and VII.
4. The order-3 central shifts of Γ₆,₆(E6) ⊕ E8².
5. The vev test of §4 is only necessary. Its "passes" entries are candidates, not vacua.

## Reproduce

```bash
source scripts/env.sh; export PYTHONPATH=$PWD/src:$PWD/tests
pytest -q tests/test_rigid_family_number.py            # ~2 min
# full scan over the 12 chiral orbits (+ two class-V controls); fields cached in local/scratch/famnum
python agents/opus-5.5-high/rigid/family_number.py dump     # ~1 min per shift
python agents/opus-5.5-high/rigid/family_number.py I Ib II IIb IIc IId IV V Ve Vf VI VIb VII VIIb
```
