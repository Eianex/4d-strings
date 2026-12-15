# Standard-Model vacua of the new census models, and an exact shift_counts

*opus-5.5-high (subagent), 2026-12-15. Follows `notes/rigid-lattice-census.md` (the models) and
`notes/rigid-wl-three.md`, `notes/rigid-wl-sm-vacua.md` (the method, R071/R072). Code:
`src/strings4d/rigid_census_vacua.py`, the fix in `src/strings4d/niemeier_e6_shift.py`. Test:
`tests/test_rigid_census_vacua.py` (3 tests, exact, about 80 s). Scratch scripts and logs:
`agents/opus-5.5-high/rigid/census/vacua/` (see its README). The census pickles they read are not
committed.*

## Summary

- **No new vacuum beats R071/R072.** The four models picked by the census were run through the
  Standard-Model pipeline. Status: `numerical`, exact arithmetic, within the hypercharge faces
  covered (see the table).
  - **A7²D5² #25** (the census's "most promising" model). Its four three-family embeddings are two
    Weyl classes. With colour and weak inside the SU(6), the only three-family hypercharge of the
    faces searched (≤ 2 free roots, complete) is the Georgi–Glashow one, and it leaves **SU(5)
    unbroken** (wall A). With weak in an SU(2) factor there is no three-family hypercharge with
    ≤ 1 free root, and none in the 82 of 105 two-root faces that finished.
  - **A5⁴D4 #24** gives a **D-flat Standard-Model vacuum with k_Y = 5/3** (sin²θ_W = 3/8 at the
    string scale): colour in an SU(6), weak in an SU(3). The unbroken group is exactly
    SU(3) × SU(2) × U(1)_Y × SU(3)_hidden and the net chiral content is exactly three families.
    But every such support found has **rule-passing cubic F-term sources**, and the model has
    **232 vector-like multiplets with fractional electric charge**. It reproduces model 12 of
    R071 (same k_Y, same hidden SU(3), same kinds of exotics) and does not improve on it.
  - **A6⁴ #2**: in the SU(6) class, two hypercharges (≤ 2 free roots): Georgi–Glashow (SU(5)
    stays) and k_Y = 11/3 (the D-flat directions keep an SU(6) around colour and weak). The two
    other classes have no three-family hypercharge with ≤ 1 free root.
  - **A11D7E6 #28** ("3 or 10 families in every embedding"): with colour in an SU(3) factor and
    weak in the SU(12), **no D-flat direction ever breaks the SU(12)**, for any hypercharge
    (a Y-independent wall). With colour in the SU(12) there is no three-family hypercharge with
    ≤ 1 free root. The other model without an anomalous U(1) on the same background (774 fields)
    has none with ≤ 1 free root either.
- **The census wall flags were too optimistic.** Both flags were off for #25 (11 "SU(5)
  breakers") and for A5⁴D4 #24 and A6⁴ #2. Within the faces searched the obstruction comes from
  the hypercharge: the breakers are charged under every three-family Y found. Status:
  `numerical` for the faces covered; `conjecture` beyond them.
- **The float-margin bug in `niemeier_e6_shift.shift_counts` is fixed, and it was not only an
  assertion.** The left factor (`_CappedFactor._vectors`) and the twisted momenta
  (`twisted_momenta_shift`) now enumerate lattice points exactly (rational centre and bound, exact
  LDL Fincke–Pohst, `leech.short_vectors_exact`). On A11D7E6 #42 the old routine:
  - stopped with a non-integer count in the θ² sector (the known symptom);
  - **silently returned 355 untwisted fields instead of 361**, all counts integral. It lost six
    states (one with charge (0,0,0,0,−1/3,0,…,0,1,23/6,−82/3,0,0,23/3,0) and five more).

  After the fix, all three sectors equal the census's fast spectrum
  (`rigid_lattice_census.shift_counts_fast`) as dictionaries. Status: `numerical`, exact.
  Earlier results that went through `shift_counts` were protected only against the visible
  symptom. The silent case is possible whenever a shifted centre sits near the float margin. The
  census cross-check (40 models agree with the fast spectrum, `notes/rigid-lattice-census.md`)
  limits it but does not exclude it on other backgrounds (open).

## 1. From the basics: what each step checks

The pipeline is the one of `notes/rigid-wl-three.md` §1–2 and `notes/rigid-wl-sm-vacua.md` §1.

- **Hypercharge.** Y is a Cartan generator (a 22-component vector) orthogonal to the colour and
  weak simple roots. A field with charge vector q has hypercharge ⟨q, Y⟩.
  - A three-family Y makes the net chiral content exactly three copies of
    Q = (3, 2)_{1/6}, u^c = (3̄, 1)_{−2/3}, d^c = (3̄, 1)_{1/3}, L = (1, 2)_{−1/2}, e^c = (1, 1)_1.
  - The search goes face by face in the dominant chamber of the non-abelian commutant H. "K free
    roots" means Y may break at most K simple roots of H. Within a face the search is complete
    (exact branch and bound).
- **k_Y and sin²θ_W.** k_Y = 2 Y·Y (roots have norm 2). At the string scale
  sin²θ_W = 1/(1 + k_Y): for k_Y = 5/3, 1/(1 + 5/3) = 3/8.
- **D-flatness without an FI term.** None of these models has an anomalous U(1), so the
  Fayet–Iliopoulos term is zero. The vevs are Standard-Model singlets with Y = 0 (weights s_i),
  with |vev_i|² = w_i > 0 and Σ w_i s_i = 0.
  - The vevs break exactly the roots that are not orthogonal to the span of the s_i.
  - So "unbroken group exactly SM × hidden" is a statement about that span. Here it has
    dimension 22 − 4 − 2 = 16: four Cartan directions for SU(3) × SU(2) × U(1)_Y and two for the
    hidden SU(3).
- **Conflict-free.** No two vevs lie in one multiplet of the full gauge group (charges that differ
  by a root, with the same twist and H-momentum). Then the off-diagonal D-terms vanish.
- **Kernel.** The kernel is the set of integer vectors n with Σ n_i s_i = 0. Each kernel vector
  gives a gauge-invariant monomial of vevs alone (a GIO).
  - Without an FI term the D-flat weights w are themselves a kernel vector, so the kernel is
    never 0. This is the difference from the R072 trick (kernel 0 there needs the FI term).
  - The analogue here is **kernel 1**: the only vev-only monomials are the powers of one GIO I.
    The sources of any field ψ then form a single tower ψ·Πφ^{n₁}·I^t, so the all-order source
    list is again finite and exact (`towers.py`).
- **F-term sources.** A source is a gauge-invariant term ψ·Πφ^n (one non-vev field) or Πφ^n
  (vevs only); its F-term is non-zero unless its coefficient vanishes.
  - The rules are necessary conditions for a non-zero coefficient: the twist sum is 0 mod 6, the
    H-momentum sum is (1, 1, 1) for cubic terms, and astra's block rule (`factor_allowed`).
  - Bilinears ψ·φ are left out: there are no mass terms for massless string states
    (`heuristic`).
- **Electric charge.** Q = T₃ + Y. A colour singlet must have an integer charge. For a colour
  triplet, Q + 1/3 must be an integer (and Q − 1/3 for an antitriplet). Anything else is a
  fractionally charged exotic.

## 2. Results per model

Weyl classes: the census lists every regular embedding (colour = an A2 of one factor, weak = a
root orthogonal to it). The Weyl group of an SU(n) factor moves any such choice to any other, so
the class is fixed by (colour factor, weak factor); the census's 4 + 21 + 5 + 4 embeddings are
2 + 3 + 3 + 4 classes. "Y-indep." is the group left by the D-flat directions of *all* SM singlets
(before choosing Y): if it is already bigger than SU(3) × SU(2), no hypercharge can help.

| model | class (colour, weak) | Y-indep. | faces done (K = free roots) | three-family Y found | after D-terms | verdict |
|---|---|---|---|---|---|---|
| A7²D5² #25 | SU(6), same SU(6) | SU(3) × SU(2) | K ≤ 2, complete | 1: Georgi–Glashow, k_Y = 5/3 | SU(5) × SU(3) | wall A |
| A7²D5² #25 | SU(6), SU(2) factor | SU(3) × SU(2) | K ≤ 1; K = 2: 82 of 105 faces (23 hit the node cap) | none | – | open beyond |
| A5⁴D4 #24 | SU(3) factor, SU(6) | SU(3) × SU(2) | K ≤ 1 | none | – | open beyond |
| A5⁴D4 #24 | SU(6), SU(3) factor | SU(3) × SU(2) | K ≤ 1 (K = 2 hit the 30-min cap) | 1: k_Y = 5/3 (face: one free root) | **SM × SU(3)_hid** | D-flat SM vacuum, §3 |
| A5⁴D4 #24 | SU(6), same SU(6) | SU(3) × SU(2) | K ≤ 1 | 1: Georgi–Glashow | SU(5) × SU(3) | wall A |
| A6⁴ #2 | SU(6), same SU(6) | SU(3) × SU(2) | K ≤ 2, complete | Georgi–Glashow; k_Y = 11/3 | SU(5) unbroken; SU(6) ⊃ colour, weak unbroken | walls |
| A6⁴ #2 | SU(6), SU(2) factor (×2) | SU(3) × SU(2) | K ≤ 1 | none | – | open beyond |
| A11D7E6 #28 | SU(12), SU(3) factor (×2) | SU(3) × SU(2) | K ≤ 1 | none | – | open beyond |
| A11D7E6 #28 | SU(3) factor, SU(12) (×2) | **SU(3) × SU(12) × U(1)** | – | – | – | Y-independent wall |
| A11D7E6 #28, 774 fields | SU(12), SU(3); SU(3), SU(12) | SU(3) × SU(2) | K ≤ 1 | none | – | open beyond |

Status: `numerical`, exact arithmetic. The D-flatness bound ("after D-terms") is an LP over the
candidates (float) with an exact stabiliser computation. "None" is complete for the faces done.

**The Georgi–Glashow walls, exactly** (`test_a7_2d5_2_25_georgi_glashow_hypercharge_keeps_su5`).
For #25 the Georgi–Glashow Y (inside the SU(6)) gives exactly three families (with conjugated colour) and
k_Y = 5/3. Of the 318 SM singlets, 307 have Y = 0, and every one of them is an SU(5) singlet: the
subgroup fixing all of them is SU(5) × SU(3) with no extra U(1). So no vev can break SU(5), with
or without D-flatness.

## 3. A5⁴D4 #24: a D-flat Standard-Model vacuum with k_Y = 5/3, and why it does not beat R071

Background A5⁴D4 #24 (I-roots A5² D4 A2², 654 fields, no anomalous U(1)); shift
a = (0,…,0,2,4,3,0,3,0,…,0). Colour is an A2 inside the first SU(6); weak is a root of an SU(3)
factor. Test: `test_a5_4d4_24_standard_model_vacuum_at_the_d_term_level`.

- **Hypercharge.** The face search finds one three-family Y, on the face where one H root is free.
  - k_Y = 5/3, so sin²θ_W = 3/8 at the string scale.
  - The net content is exactly 3 × (Q, u^c, d^c, L, e^c). Status: `numerical`, exact.
- **D-flat support** (`vac2.py`; exact).
  - There are 177 SM singlets with Y = 0, all switched on by some D-flat direction. Together they
    leave exactly SU(3) × SU(2) × U(1)_Y × SU(3)_hidden.
  - A conflict-free support of **19 vevs** with integer |vev|² = (2,1,2,2,2,1,1,1,2,1,2,2,1,2,1,1,1,1,1)
    is exactly D-flat: Σ w_i s_i = 0.
  - It leaves exactly that group: its span has dimension 16 = 22 − 4 − 2. Its kernel has
    dimension 3.
- **How the supports were found.** If d is a kernel vector, w + t·d stays D-flat. At the first t
  where some w_j reaches 0, j lies in the support of d, so dropping it keeps the span, and with it
  the unbroken group. Repeating this from 12 random conflict-free D-flat sets gave 8 distinct
  supports, with kernels 3, 4 and 5.
  - **Kernel 1 was not reached.** The reduction stops when the support splits into disjoint
    positive circuits: every vev is then needed for D-flatness. About 80 attempts by LP vertices
    and by the conic reduction with one vev fixed were all degenerate (fewer than 16 directions).
    Status: `numerical`; "no kernel-1 SM support exists" is a `conjecture`.
- **F-terms.**
  - The two best supports were checked to degree 6 (`fterms.py`). Both have charge-allowed
    cubic sources ψ·φ_iφ_j: 8 and 10 of them. Of these, 4 and 9 pass all three rules (twist, H,
    block); the test checks the 4 that pass twist and H on the first support. Rule-passing
    sources also appear at degree 5.
  - All 8 supports have charge-allowed cubic sources.
  - A MILP that excludes the 657 rule-passing cubic pairs and the 454 conflicts finds D-flat
    supports breaking every root outside SM × SU(3)_hid. But each of them keeps 2 to 4 extra
    U(1)s (40 rounds of rank cuts).
  - So no cubic-F-safe exact-SM support was found. Status: `numerical` (float MILP) for the
    search; `conjecture` that none exists.
- **Exotics.** The vector-like states include 232 multiplets with fractional electric charge:
  - 79 + 79 singlets (1, 1)_{±1/2}, of charge ±1/2;
  - 56 doublets (1, 2)_0, of charges ±1/2;
  - 9 + 9 triplets (3, 1)_{1/6} and (3̄, 1)_{−1/6}.

  Status: `numerical`, exact. This is the same pattern as model 12 of R071 (74 + 74, 56, 12 + 12).
- **Comparison with R071/R072.** R071's model 12 has the same k_Y and the same hidden SU(3), with
  a cubic-F-safe vacuum (no rule-passing source to degree 6). Here every SM support found has
  cubic sources, and the exotics are the same kind. So this vacuum is a second, independent
  example of the k_Y = 5/3 pattern on a different Niemeier lattice, not an improvement.

## 4. What the four criteria give

| criterion | R071/R072 best | this note |
|---|---|---|
| all-order F-flat | no: model 13 has 2 quartic sources (kernel 0); model 12 F-flat to degree 6 | no: cubic sources in every SM support found (A5⁴D4 #24) |
| no fractional-charge exotics | yes: model 13 (k_Y = 17/3) | no: 232 fractional multiplets (A5⁴D4 #24) |
| k_Y = 5/3 | yes: model 12 | yes: A5⁴D4 #24 (D-flat level only) |
| exotics massive | partly (model 13: 32 pairs stay massless) | not reached (no F-flat vacuum to compute masses in) |

## 5. The shift_counts fix

`niemeier_e6_shift.shift_counts` counts the massless twisted and untwisted fields of a shift
model by projecting with lattice theta functions. It needs every lattice vector of norm ≤ 2 in a
shifted dual lattice. Before, it found them with a floating-point Fincke–Pohst search with a 10⁻⁹
margin. When a shifted centre puts a vector within rounding error of the boundary, the search can
miss it.

- **The fix:**
  - `_CappedFactor._vectors` computes the centre exactly (an exact linear solve with the integer
    reduced basis) and enumerates with `leech.short_vectors_exact` at the exact bound 2;
  - `twisted_momenta_shift` reduces its Gram matrix (LLL) and enumerates the shifted lattice
    exactly.
- **Speed.** Unchanged within noise on A11D7E6 #42: 18–27 s per sector before and after.
- **Check on A11D7E6 #42** (plane and shift in the test):

  | sector | old shift_counts | exact (this fix) | census fast spectrum |
  |---|---|---|---|
  | untwisted (k = 1) | 355 fields | 361 | 361 (identical dict) |
  | θ² (k = 2) | AssertionError: non-integer count | 182 | 182 (identical dict) |
  | θ³ (k = 3) | 262 | 262 | 262 (identical dict) |

- **Regression test:** `test_shift_counts_is_exact_on_a11d7e6_42`.
- **The existing tests** that use `shift_counts` (directly or through the modules that call it)
  were re-run: see §7.

## 6. Ranking the other three-family models without an anomalous U(1)

See §6 of the census note for the wall flags. The cheap ranking (`rank.py`: Y-independent
D-flat bound, exact hypercharges on the K = 0 face, census flags) is reported below.

RANK_PLACEHOLDER

## 7. Open

1. **Larger faces.** The negative results hold for the faces done (K ≤ 1 or 2). Hypercharges that
   break more of the hidden group are not covered. This matters most for A7²D5² #25 with weak in
   an SU(2) factor (23 faces capped) and A5⁴D4 #24 at K = 2.
2. **Kernel-1 supports** for A5⁴D4 #24 (and an argument for or against their existence). With
   kernel 1 the all-order source list would be exact (`towers.py`).
3. **Cubic-safe exact-SM supports** for A5⁴D4 #24: the MILP leaves 2–4 extra U(1)s. A proof of
   infeasibility, or a better search, is open.
4. **Other earlier users of `shift_counts`.** A silent loss like the one on A11D7E6 #42 cannot
   happen any more. Spectra computed before the fix on other backgrounds could be recomputed
   with the exact routine to confirm them.

## Reproduce

```bash
source scripts/env.sh; export PYTHONPATH=$PWD/src
pytest -q tests/test_rigid_census_vacua.py                     # ~80 s
cd agents/opus-5.5-high/rigid/census/vacua                      # needs the census pickles in $CENSUS_PKL
./run.sh hyp_A72D52_25_K2_log.txt hyp.py A72D52_25 2 20000 0     # SU(6) class, K <= 2
./run.sh hyp_A54D4_24_K1_log.txt hyp.py A54D4_24 1 20000
./run.sh vac2_A54D4_24_hom_log.txt vac2.py A54D4_24 1 0 12 1 hom
./run.sh fterms_A54D4_24_s1_log.txt fterms.py A54D4_24 0 1 6 0,1
./run.sh charges_A54D4_24_log.txt charges.py A54D4_24 1 0
```
