# A survey of the Fayet–Iliopoulos vacua of the rigid A₈³ Z6‑II classes: one or two families, never three

*opus-5.5-high, 2026-12-14/15. Builds on `notes/d4-rigidity.md` §6–7.3 (R016, R025, R029, R036).
Code: `agents/opus-5.5-high/rigid/survey.py` (scratch). Logs: `agents/opus-5.5-high/rigid/survey_table.log`,
`agents/opus-5.5-high/rigid/survey_classV_members.log`. Test: `tests/test_rigid_vacuum_survey.py`.*

**Status.**
- Every count in the tables is `numerical` with exact arithmetic (Python `Fraction`). The LP sampler uses floats
  only to propose supports; each support is then rechecked exactly.
- The two vacua in §4 are `numerical`, exact, and asserted by pytest.
- "Never three families" is `numerical` **for the sampled supports only**. The sampling is not exhaustive
  (§5), so for the classes as a whole it is a `conjecture`.

## 1. What was done

Classes IV–VII of the order-6 central shifts of the rigid A₈³ model (`notes/d4-rigidity.md` §6) each have
one anomalous U(1) with a Fayet–Iliopoulos (FI) term, so some charged fields must take vevs. For one
representative shift per class:

1. **Supports.** The sampler draws a random maximal set of charge vectors with no two differing by a root,
   then solves the LP Σ wᵢ qᵢ = −L, w ≥ 0, with a random objective. It keeps the vertex support.
   This is `indep.py`, run as 4 seeds × 300 trials per class.
2. **Exact analysis of each distinct support** (the same tests as `fsafe.py`, faster code):
   - D-flatness: linearly independent rows, unique solution w > 0, and no root differences;
   - the unbroken roots and their simple factors;
   - the net chiral weights (projection orthogonal to the vevs, minus conjugates), decomposed exactly into
     irreducible representations of the unbroken group. This uses dominant weights, Kostka numbers and a
     peeling of the signed character, so it is a real decomposition, not an orbit count;
   - the F-flatness charge test of R029: the lowest degree of a ψ·Πφⁿ candidate that passes gauge, Z6 and
     (at cubic order) H-momentum, with "99" meaning none. **F-safe** means no candidate of degree ≥ 3.
3. **Hypercharge search** on every F-safe vacuum (§3).

The chosen shifts are those of `notes/d4-rigidity.md` §6. Class IV is
(2,4,2,5,4,0,0,0,0,0,0,5,4,3,2,1,0,0,0,4,2,0) with 388 fields; V, VI and VII are as in the mandate of this
survey. Every field has multiplicity 1.

## 2. Results per class

| class | trials | LP-feasible | distinct supports | D-flat chiral | lowest source degree among chiral vacua | **F-safe** | F-safe patterns | families (any Y) |
|-------|-------:|------------:|------------------:|--------------:|-------------------|-----------:|----------------:|------------------|
| IV    | 1200 | 1158 | 851  | **0** (all 851 vector-like) | – | 0 | – | – |
| V     | 1200 | 1195 | 1153 | 719 | 3: 617, 4: 38, 5: 2, 10: 1 | **61** | 19 | **2** (15 patterns), none (4 patterns) |
| VI    | 1200 | 1071 | 1071 | 966 | 3: 527, 4: 424, 6: 11, 10: 3, 21: 1 | **0** | – | (degree ≥ 6 vacua: 1 or 2) |
| VII   | 1200 | 1188 | 1188 | 996 | 3: 990, 4: 5 | **1** | 1 | **1** (2 with a diagonal SU(2)) |

(One VI support was not D-flat: its weights are not all positive. The "lowest degree" column counts the
chiral, not F-safe vacua.)

**Class V, the 19 F-safe patterns.** Notation: irreps of the simple factors listed in the order of the group,
with `b` for a conjugate. `_q` marks an irrep charged under the U(1)s, `_0` one that is neutral. Each factor
of SU(N ≥ 3) can be conjugated independently, which is a relabelling of its generators, so conjugate-related
labels are identified. The full list with every embedding that works is in `survey_table.log`.

| supports | unbroken group | net chiral content | SM families |
|---:|---|---|---|
| 23 | SU(6)² × SU(5) × SU(2)² × U(1)² (= R029) | 2×10̄ + 2×5̄ + (5,2,2) of SU(5); 6, 6̄, 20 of each SU(6); 8 doublets and 1 (2,2); 1 singlet | 2: GG in SU(5) |
| 7 | SU(6)² × SU(2) × U(1)³ | 2×15 + 2×(6̄,2)_q | 2: colour in SU(6), weak = the SU(2) factor (§4.1) or inside SU(6) |
| 5 | SU(6)² × SU(5) × SU(2) × U(1) | 2×10̄ + 2×5̄ + 2×(5,2)_q | 2: GG |
| 3 + 2 | SU(6)² × SU(2)² × U(1)² or U(1)³ (the second is R036) | 2×15 + (6̄,2,2) | 2: Pati–Salam in SU(6), or weak = either SU(2) |
| 3 | SU(6) × SU(5) × SU(2)² × U(1)³ | 2×15 + (6̄,2,2) (SU(5) hidden) | 2 |
| 2 | SU(6) × SU(2)⁴ × U(1)³ | 2×15 + (6̄,2,2) | 2 (also with diagonal weak SU(2)s) |
| 2 + 2 | SU(6) × SU(3) × SU(2)² × U(1) or U(1)² | 2×15 + (6̄,2,2) (SU(3) hidden) | 2 |
| 2 + 1 | SU(6)² × U(1)³ or U(1)⁴ | 2×15 + 4×6̄ | 2: weak inside SU(6) |
| 1 | SU(6) × SU(2)⁴ × U(1)³ | 2×15 + 4×6̄ | 2 |
| 1 + 1 | SU(6)² × SU(5) × U(1)² or U(1) | 2×10 + 2×5̄_q | 2: GG |
| 1 | SU(6)² × SU(5) × SU(2) × U(1) | 2×15 + 2×(6̄,2)_q | 2 |
| 2 | SU(6) × SU(4) × SU(2)² × U(1)³ | (4,2,2) + 4×4̄ | none |
| 1 | SU(4) × SU(2)⁶ × U(1)² | (4,2,2) + 4×4̄ | none |
| 1 | SU(4) × SU(3) × U(1)³ | 3s, 3̄s, 4s, 4̄s, 6s and 40 singlets, all U(1)-charged | none (no doublet) |
| 1 | SU(6) × SU(3) × U(1)⁵ | 2×3 + 2×3̄, U(1)-charged | none (no doublet) |

**Class VII**, the only F-safe support (10 vevs, |vev|² ∝ 9:9:14:8:8:8:14:8:9:9):
- unbroken group SU(6) × SU(2)⁵ × U(1)², rank 12;
- net chiral content (6,2₁) + (6,2₂) + (6,2₃) + 6×6̄, plus six U(1)-charged doublets for each of the three SU(2)s
  that carry matter. The other two SU(2)s carry no chiral matter;
- **one family** with colour in SU(6) and weak = one SU(2) factor (§4.2).

## 3. The hypercharge test

For each F-safe vacuum and each embedding of SU(3) × SU(2), the question is whether **any** Y gives a net
chiral content of exactly n Standard-Model families (n ≥ 1), with nothing else chiral under SU(3) × SU(2) × U(1)_Y.
Here Y may be any Cartan element of the unbroken group that commutes with SU(3) × SU(2), so it can mix the central
U(1)s, the remaining Cartan of the factor that holds colour, and the Cartans of all other factors (hidden
ones included).

*Embeddings tried* (up to the Weyl group, which preserves the chiral content):
- colour as a regular SU(3) (three indices) in any SU(N ≥ 3) factor;
- weak SU(2) as a root of another factor, as a root of the same SU(N ≥ 5) on two further indices (this covers
  Georgi–Glashow in SU(5) and Pati–Salam in SU(6)), or as the diagonal SU(2) of two or three whole SU(2)
  factors.

Not tried: diagonal SU(3)s, SU(2) as the diagonal of a root of SU(N ≥ 3) with another factor, and
non-regular (principal) embeddings.

*Method* (`hypercharge_search` in `survey.py`; exact). Write the net chiral content as a signed weight
multiset S = P − conj(P). Restrict it to SU(3) × SU(2)-dominant weights, which loses nothing because the
multiset is Weyl invariant. Group the weights by their shape (a₁, a₂, 2T₃) and their charge vector c under
the commutant torus, so that Y = c·λ with λ unknown. Then:
- the count of weights of each shape does not depend on λ and must equal n times the one-family count. This
  fixes n and the overall sign, which means families or anti-families;
- the first Y-moment of each shape is linear in λ and must match;
- a depth-first search gives each group either an SM value for its shape, or the value of an opposite-sign group
  of the same shape so that the two cancel. Groups that become identical under the constraints so far are merged.
  Each leaf is checked weight by weight against n × (Q + u^c + d^c + L + e^c) minus its conjugate.

No search hit its call limit.

*Checks.*
- R036: Pati–Salam in SU(6) gives 2 families, as in `test_an_f_safe_vacuum_carries_exactly_two_standard_model_families`.
- R029: GG in SU(5) gives 2 families, the SU(5) index of §7.1.
- R025: 2 families.

## 4. Two new exact results

### 4.1 Class V: two families with the weak SU(2) an unbroken factor

**Status: `numerical`, exact** (`tests/test_rigid_vacuum_survey.py::test_a_class_v_vacuum_with_an_unbroken_weak_su2_factor_carries_two_families`).

*The vacuum.* Eight vevs (|vev|² ∝ 1:1:2:2:4:4:1:1) cancel the FI term and all D-terms, and there is no
source of degree ≥ 3.
- Unbroken group SU(6) × SU(6) × SU(2) × U(1)³, rank 14.
- Net chiral content 2 × 15 + 2 × (6̄, 2), with the 6̄s U(1)-charged.

*The hypercharge.* Colour is a regular SU(3) of the SU(6) with matter, and the weak SU(2) is the **whole
unbroken SU(2) factor**. Y lies in the commutant. On the SU(6) simple roots it takes the values
0, 0, −1/3, 1, 0, that is diag(1/6, 1/6, 1/6, 1/2, −1/2, −1/2) up to U(1) pieces. So Y keeps
SU(3) × SU(2)′ × U(1)² of SU(6), where SU(2)′ is an extra SU(2) on indices 5, 6.
- Net content: exactly 2 × (Q + u^c + d^c + L + e^c).
- The quark doublets come from the (6̄, 2); u^c, d^c and e^c come from the 15s.

Unlike R029 or R036, the weak SU(2) does not have to come out of a larger group: it already is a factor at the
string scale. SU(6) still has to break to SU(3) × SU(2)′ × U(1)².

### 4.2 Class VII: one family

**Status: `numerical`, exact** (`tests/test_rigid_vacuum_survey.py::test_the_f_safe_class_vii_vacuum_carries_one_family`).

The only F-safe vacuum among 1188 class-VII supports. Unbroken SU(6) × SU(2)⁵ × U(1)², net chiral content as
in §2.

*The hypercharge.* Colour is in SU(6), weak = SU(2)₁, and Y = (SU(6) Cartan) + (U(1)s) − T₃ of a second
matter-carrying SU(2). That second SU(2) acts like SU(2)_R, so this is a left–right-like structure. Y
commutes with the other three SU(2) factors.
- Net content: exactly **one** Standard-Model family.
- The search finds no Y that also commutes with SU(2)_R. The third (6, 2) and its doublets pair up into
  vector-like states under the SM.
- Diagonal weak SU(2)s of two or three of the SU(2) factors give 1 or 2 families. In particular the
  diagonal of the three matter-carrying SU(2)s gives 2, not 3.

## 5. Interpretation

- **Two is the family number of class V.** Every class-V F-safe pattern that admits any hypercharge gives
  exactly 2 families. That holds for GG, Pati–Salam, colour in SU(6) with weak from a separate factor,
  and diagonal weak SU(2)s. The R030 obstruction (§7.2 of `d4-rigidity.md`) concerns breaking SU(5) by vevs.
  It does not change the count here, which is a property of the chiral index: the net SU(5) or SU(6) index
  is 2 in every class-V pattern.
- **Class VII gives one family**, with a left–right-like Y. **No sampled vacuum gives three.** Classes VI
  and VII with degree ≥ 6 sources also give only 1 or 2 (9 class-VI patterns, end of `survey_table.log`).
- **Class IV has no chiral FI vacuum** in 851 supports. Class VI has no F-safe one in 966 D-flat chiral supports
  (lowest source degree 3 to 21; 15 vacua have degree ≥ 6, where the lowest source is strongly suppressed).
- By the open-mind rule, one and two families are results to keep, not flaws. Three would need either another
  class or lattice, or a non-F-safe vacuum whose low-degree sources have zero coefficients. The charge test is
  only necessary, so 617 class-V and 990 class-VII vacua "fail" on candidates whose coefficients are not computed.

*Not exhaustive.* A 300-trial run with seed 201 found three class-V patterns that 1200 trials with seeds 101–104
missed:
- SU(6) × SU(2)² × U(1)² with 2×15 + (6̄,2,2);
- SU(6) × SU(2)² with no U(1)s;
- SU(6) × SU(2)³ with no U(1)s.

All three again give 2 families. The pattern lists are lower bounds.

## 6. Sanity check: the twelve class-V shifts behave identically

The other 11 shifts of class V (`a8_order6_scan.log`, 420 fields each) were run with seed 201 × 300 trials,
and so was the representative.
- All 12 give **identical statistics**: 296 distinct supports, 183 D-flat chiral, 11 F-safe, and lowest degrees
  3: 164, 4: 7, 5: 1.
- They give identical F-safe pattern lists (equal hashes of the table), always 2 families.
- They have the same multiset of (q·q, twist) over the fields.

This points to an exact symmetry relating the 12 shifts (`numerical` evidence; the map itself is not
constructed). `survey_classV_members.log` has the per-shift tables.

## 7. Open

- Three families: other classes (I, II have no FI term; the order-6 shifts of other rigid lattices), or vacua
  with vevs of fields related by roots (D-flat through non-Cartan cancellations; the sampler excludes them).
- The coefficients of the low-degree candidates in classes V–VII: a zero coefficient would widen the F-safe set.
- Breaking SU(6) → SU(3) × … in §4.1 and §4.2 by flat directions, and Higgs doublets: the vector-like
  pairs under the SM are the candidates.
- Normalisation of Y (k_Y) and gauge coupling relations; diagonal embeddings change the levels.
- The symmetry behind §6.

## Reproduce

```bash
source scripts/env.sh; export PYTHONPATH=$PWD/src
S=agents/opus-5.5-high/rigid/survey.py        # outputs in local/scratch/vacsurvey (VS=... to change)
for c in V VI VII IV; do
  for seed in 101 102 103 104; do python $S sample $c $seed 300; done   # ~1-2 min each
  python $S analyse $c                                                  # ~0.5 s per support
  python $S sm $c                                                       # seconds to minutes
done
python $S table V VI VII IV          # = agents/opus-5.5-high/rigid/survey_table.log
# class-V members: python $S sample <a> 201 300; python $S analyse <a>; python $S sm <a>, with <a> comma-separated
pytest -q tests/test_rigid_vacuum_survey.py   # ~3 min, two tests
```
