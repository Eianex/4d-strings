# The other three-family Wilson-line models: the full table, a better A8 A5 A5 vacuum

*opus-5.5-high (subagent), 2026-12-15. Follows `notes/rigid-wl-three.md` (same pipeline, same
conventions). Test: `tests/test_rigid_wl_other_models.py` (2 tests, exact, about 1.5 min). Scratch scripts and logs:
`agents/opus-5.5-high/rigid/wl/three/` (`other.py`, `other_vac.py`, `obst12.py`, `list_embs.py`,
`run_other.sh`, `run_vac.sh`; all logs concatenated in `other_results.txt`). They read
`../spectra.pkl` from `spectra.py` (not committed).*

## Summary

- **Every three-family Wilson-line model and embedding has now been through the pipeline**, at
  K ≤ 2 free H roots per face. The pipeline runs these steps:
  1. exact face-by-face hypercharge search;
  2. minimal flats;
  3. D-term vacuum with the FI term;
  4. unbroken group;
  5. cubic source test (twist, H-momentum and astra's block rule);
  6. first surviving source degree.

  The list of embeddings comes from `list_embs.py`: 30 (model, embedding) pairs in 15 models.
  Status: `numerical` (exact arithmetic) within the faces covered. Some faces hit the node cap; they
  are listed below and are not covered.
- **New, and better than model 13: model 14, embedding (1, 2), k_Y = 17/3.** Status: `numerical`,
  exact (test).
  - **What it is.** The earlier run of model 14 found the k_Y = 14/3 hypercharges first. Its float
    F-MILP then hit the time limit before this case was reached, so this hypercharge was never examined.
  - **Group and charges.** It leaves **exactly SU(3) × SU(2) × U(1)_Y**, with no hidden group. All
    charges are **integer** (quark-like thirds for coloured states).
  - **FI term.** It is cancelled with unique weights: the 18 vev charges are linearly independent, so
    no flat direction is left.
  - **Sources.** No cubic source survives, and **no gauge-invariant quartic ψ·φ³ exists at all**. The
    first surviving sources are ψ·φ⁴ at **degree 5**.
  - **Why it is better.** Model 13's vacuum has the same k_Y, the same group and integer charges, but
    sources at degree 4. Model 14's k_Y = 14/3 vacuum also reaches degree 5, but it keeps a hidden
    SU(2) and has fractional charges. So this is now the cleanest anomalous-U(1) vacuum in the survey.
- **New: model 8 (A7 A5 A3 A2 A1², embedding (0, 4)) has SM vacua with no hidden group and integer
  charges.** This holds at k_Y = 41/3 (first source at degree 5) and k_Y = 29/3 (degree 4). Status:
  `numerical`, exact checks in `other_vac.py`. They are not in the test. Both values of k_Y are very
  large: sin²θ_W = 3/44 and 3/32 at the string scale.
- **Models 6 and 7 (A7 A5 A3 A2 A1²) have k_Y = 17/3 hypercharges with exactly SM D-terms and
  integer charges, but no cubic-safe vacuum.** Status: `numerical` (float MILP).
  - Many pairs of D-alive singlets form cubic sources: 960 and 384 pairs.
  - The float MILP is **infeasible** for all four hypercharges. It looks for a support that:
    - cancels the FI term;
    - breaks every root outside the SM;
    - is conflict-free and free of cubic-source pairs;
    - has vev ratios ≤ 1000.
  - So these points hit the cubic F-term wall, as model 12 at k_Y = 11/3 does.
- **Walls.** Status: `numerical`, exact where stated.
  - With colour and weak in the same SU(n), every model stops at **SU(5)** (wall A): models 0–7,
    with 11 and 12 known before.
  - Models 9 and 10 (colour and weak in SU(7)) stop at SU(5) **by the D-terms, for every Y**. This is
    now exact for model 10: an exact Farkas certificate is checked in the test.
  - In models 0–5, the embeddings with colour and weak in different factors have **no three-family
    hypercharge** with ≤ 2 free roots. Several faces were capped (node limit 20000).
- **Nothing beats model 12 on "no FI term" or on k_Y = 5/3 (sin²θ_W = 3/8).** Every model except 12
  has an anomalous U(1). The only other k_Y = 5/3 hypercharges are the Georgi–Glashow ones inside an
  unbroken SU(5) (wall A).
- **Exactness of the float steps.**
  - *The Y-independent walls* are now exact (test, model 10; the same certificate method applies to 9
    and to model 11's FI wall).
  - *Model 12's k_Y = 11/3 obstruction* is **not** yet exact. An exact branch-and-bound
    (`obst12.py`) works as follows:
    - drop one end of a cubic source pair;
    - recompute the D-alive set;
    - stop when the stabiliser grows, with a Farkas certificate.

    It did not finish in 30 min (95 candidates, 111 source pairs). It remains `numerical` (float
    MILP, vev ratio ≤ 1000).

## 1. Basics

- A **family** is Q = (3, 2)_{1/6}, u^c = (3̄, 1)_{−2/3}, d^c = (3̄, 1)_{1/3}, L = (1, 2)_{−1/2},
  e^c = (1, 1)_1. The pair (a, b) gives the SU(3) and SU(2) representations, and the subscript is
  the hypercharge Y.
- **k_Y = 2 Y·Y** (roots have norm 2). With SU(3) and SU(2) at level 1,
  sin²θ_W = 1/(1 + k_Y) at the string scale. Status: `literature`, Dienes hep-th/9602045 §2.
  - k_Y = 5/3: 1/(1 + 5/3) = 3/8, the Georgi–Glashow value.
  - k_Y = 17/3: 1/(1 + 17/3) = 3/20.
  - k_Y = 41/3: 3/44.
- **Electric charge** Q = T₃ + Y. A spectrum has *integer charges* when:
  - every colour singlet has an integer Q;
  - every coloured state has a Q in Z/3, fixed by its colour triality as for quarks.

  The test is that 3Q + ε(a − b) ≡ 0 mod 3 for every weight, with one fixed sign ε, where (a, b)
  are the colour Dynkin labels. *Fractional* means some state breaks this, for example a colour
  singlet with Q = ±1/2.
- **FI term.** If the model has an anomalous U(1), the D-terms are Σ|φ|² q = −L, where L = Σ q over
  all massless fields. The singlet vevs must cancel this.
- **First source degree.** For the chosen support S of vevs, a term ψ·φ₁⋯φ_{n−1} with all the φ in S
  gives a nonzero F-term for ψ, unless a selection rule forbids it. The rules are:
  - gauge invariance;
  - the twists add up to 0 mod 6;
  - H-momentum (1, 1, 1) at cubic order;
  - astra's block rule.

  The first surviving degree is the smallest n with a term that passes all of them. Bilinears ψ·φ
  (n = 2) are mass terms, which vanish at tree level for massless string states (`heuristic`), and
  are not counted. The rules are necessary conditions only: a surviving term may still have a zero
  coefficient.

## 2. The table

Pipeline at K ≤ 2 free H roots per face. Notation:

- "emb (f, g)": colour is on the first two simple roots of factor f; weak is on the 4th root of f
  (if g = f) or on the first root of factor g.
- "group" is the unbroken group of the D-flat vacuum ('D' stabiliser).
- "exotics": the electric-charge type of the whole massless spectrum.
- "first deg.": the best support found.
- "–" means not reached.

| model | background | emb | k_Y | sin²θ_W | unbroken group | exotics | FI? | first deg. | status |
|---|---|---|---|---|---|---|---|---|---|
| 0 | A6² A3² | (0,0) | 5/3 | 3/8 | SU(5) (wall A) | – | yes | – | `numerical`, 27 faces capped |
| 0 | A6² A3² | (0,2) | none found | – | – | – | yes | – | `numerical`, 10 faces capped |
| 1 | A6² A3² | (0,0) | 5/3 | 3/8 | SU(5) (wall A) | – | yes | – | 45 faces capped |
| 1 | A6² A3² | (0,3) | none found | – | – | – | yes | – | 19 faces capped |
| 2 | A6² A3² | (1,1) | 5/3 | 3/8 | SU(5) (wall A) | – | yes | – | 27 faces capped |
| 2 | A6² A3² | (1,2) | none found | – | – | – | yes | – | 17 faces capped |
| 3 | A6² A3² | (1,1) | 5/3 | 3/8 | SU(5) (wall A) | – | yes | – | 35 faces capped |
| 3 | A6² A3² | (1,3) | none found | – | – | – | yes | – | 3 faces capped |
| 4, 5 | A6² A4 A1² | (2,2) | 5/3 | 3/8 | SU(5) (wall A) | – | yes | – | complete at K ≤ 2 |
| 4, 5 | A6² A4 A1² | (2,3), (2,4) | none | – | – | – | yes | – | complete at K ≤ 2 |
| 6 | A7 A5 A3 A2 A1² | (1,1) | 5/3 | 3/8 | SU(5) (wall A) | – | yes | – | 10 faces capped |
| 6 | A7 A5 A3 A2 A1² | (1,4) | 17/3 (×2) | 3/20 | SM exactly (D-terms) | integer | yes | not cubic-safe (MILP infeasible) | `numerical` (float) |
| 7 | A7 A5 A3 A2 A1² | (1,1) | 5/3 | 3/8 | SU(5) (wall A) | – | yes | – | 36 faces capped |
| 7 | A7 A5 A3 A2 A1² | (1,5) | 17/3 (×2) | 3/20 | SM exactly (D-terms) | integer | yes | not cubic-safe (MILP infeasible) | `numerical` (float) |
| 8 | A7 A5 A3 A2 A1² | (0,4) | **41/3** | 3/44 | **SM exactly** | **integer** | yes | **5** | `numerical`, exact checks |
| 8 | A7 A5 A3 A2 A1² | (0,4) | 29/3 | 3/32 | SM exactly | integer | yes | 4 | `numerical`, exact checks |
| 8 | A7 A5 A3 A2 A1² | (0,4) | 11/3 | 3/14 | SM exactly (D-terms) | fractional | yes | not cubic-safe (MILP infeasible) | `numerical` (float) |
| 8 | A7 A5 A3 A2 A1² | (0,5) | 11/3 | 3/14 | SM × SU(3)_hid (D-terms) | fractional | yes | not cubic-safe (MILP infeasible) | `numerical` (float) |
| 9 | A7 A6 A3 A2 | (0,1) | none | – | – | – | yes | – | complete at K ≤ 2 |
| 9, 10 | A7 A6 A3 A2 | (1,1) | any | – | SU(5) by D-terms, every Y | – | yes | – | **exact** (model 10 in test) |
| 11 | A8 A5 A3 A2 A1² | all | see `rigid-wl-three.md` | – | SU(6) / SU(5) / extra U(1) / FI | – | yes | – | `numerical` |
| 12 | A8 A5 A3 A2 A1² | (0,4) | **5/3** | **3/8** | SM × SU(3)_hid | fractional | **no** | 7 | `numerical` (R071) |
| 12 | A8 A5 A3 A2 A1² | (0,4) | 11/3 | 3/14 | SM × SU(3)_hid | – | no | not cubic-safe | `numerical` (float MILP; exact B&B did not finish) |
| 13 | A8 A5² | (1,2), (2,1) | 17/3 | 3/20 | SM exactly | integer | yes | 4 | `numerical` (R071) |
| 14 | A8 A5² | (1,2), (2,1) | 14/3 | 3/17 | SM × SU(2)_hid | fractional | yes | 5 | `numerical` (R071) |
| **14** | A8 A5² | (1,2), (2,1) | **17/3** | 3/20 | **SM exactly** | **integer** | yes | **5** | **`numerical`, exact (test)** |

Notes on the table:

- **Mirror embeddings.** Embedding (2,1) of model 14 gives the same four hypercharge points, groups,
  charge types and cubic-pair counts as (1,2). It is the mirror (the two SU(6) factors swapped).
  Status: `numerical`, `other_14_K2.log`.
- **Two Y points per entry.** "(×2)" means two distinct Y points on the same face (two minimal
  flats). They have the same k_Y and the same outcome.
- **Charge types.** In model 14, k_Y = 14/3 has 96 fractionally charged weights. The k_Y = 11/3 cases
  of model 8 have 356 and 304.
- **Bilinears in model 8.** For the model-8 supports, 9–10 bilinears ψ·φ pass the charge test. As for
  model 12, these are mass terms, not F-term sources at tree level (`heuristic`).

## 3. The model-14 k_Y = 17/3 vacuum in detail

All exact in `test_model_14_k_y_seventeen_thirds_vacuum_has_no_hidden_group_and_no_source_below_degree_5`.

- **Model.** A8^3 Wilson-line background (u, w as in the test), I roots A8 A5 A5, central shift
  a = (0,0,0,3,0,3,0,3,0,3,2,4,0,2,1,5,0,0,2,0,3,0). It has 616 fields and an anomalous U(1).
- **Embedding (1, 2).** Colour is an A2 inside the first A5 = SU(6), and weak is an A1 of the second.
- **Y.** Y = `_Y14` in the test, with 2 Y·Y = 17/3. The net chiral content is exactly 3 families
  (with the 3 ↔ 3̄ relabelling of SU(3), as for model 13).
- **Charges.** Every massless weight satisfies the integer-charge condition: every state outside
  the families has an integer (colour singlets) or quark-like (coloured) electric charge. The
  vector-like content itself was not listed here.
- **Vevs.**
  - There are 289 Y-neutral SM singlets, and all 289 are D-alive.
  - The support is 18 of them, with |vev|² = (54, 108, 54, 36, 126, 54, 36, 54, 54, 108, 36, 90, 90,
    54, 90, 18, 54, 144).
  - These weights give Σ|vev|² q = −L exactly.
  - The 18 charge vectors have rank 18. So the weights are unique (no flat direction), and no
    monomial of vevs alone is gauge invariant at any degree.
  - No two vevs of one field differ by a root, so the off-diagonal D-terms vanish.
- **Unbroken group.** Exactly SU(3) × SU(2) × U(1)_Y (stabiliser (6, 2, 1, (2, 6))).
- **F-terms.**
  - Degree 3: the gauge-invariant ψ·φ·φ terms all fail the twist or H-momentum rule.
  - Degree 4: no field ψ has the charge −(φ_i + φ_j + φ_k), so there is no quartic term at all.
  - Degree 5: six ψ·φ⁴ terms pass all rules, including the block rule (`other_vac.py`, not in the
    test).

  So the vacuum is F-flat through degree 4 under the necessary rules. Model 13's vacuum is F-flat
  only at cubic order.
- **Other support.** A different support for the second Y point of the same face has a gauge-
  invariant quartic that passes. The support matters, not only Y.

## 4. Open

1. **Models 6, 7 and 8 (k_Y = 17/3 and 11/3): make the "not cubic-safe" verdicts exact.** They are
   float MILPs with vev ratio ≤ 1000. They also impose conflict-freeness, which is stricter than
   model 12's MILP. A support with two vevs of one field differing by a root needs an off-diagonal
   D-term check instead.
2. **The degree-5 sources of the model-14 k_Y = 17/3 vacuum.** Their coefficients, and whether other
   supports among the 289 candidates avoid them.
3. **Exact model-12 k_Y = 11/3 obstruction.** It needs a better branching order or a cut-based exact
   method; the plain branch-and-bound does not finish.
4. **Capped faces.** These are the many capped faces in models 0–3 and 6–7. The caps hit mostly the
   same-factor (SU(5)-wall) embeddings, but they also hit 3 to 19 faces of the different-factor
   embeddings of models 0–3. Faces with K ≥ 3 were not run for any model here.
5. **Running sin²θ_W.** k_Y = 17/3 gives 3/20 at the string scale, far below 3/8. Whether the
   vector-like states can bring it to 0.231 at M_Z is not computed. k_Y = 41/3 and 29/3 (model 8)
   look even harder.
6. **Exotic masses and the Higgs** for the model-14 k_Y = 17/3 vacuum (it has vector-like doublets
   and triplets). This connects to the wl-sm-vacua line of work.

## Reproduce

```bash
source scripts/env.sh
pytest -q tests/test_rigid_wl_other_models.py
cd agents/opus-5.5-high/rigid/wl/three        # needs ../spectra.pkl (spectra.py 'A8^3')
python list_embs.py
./run_other.sh 14:1,2 8:0,4 ...               # other.py per embedding (model:f,g[:node limit])
./run_vac.sh 14:14_all:1,2 8:8_04 ...         # other_vac.py: supports, FI weights, source degrees
python obst12.py                              # exact B&B for model 12, k_Y = 11/3 (did not finish)
```
