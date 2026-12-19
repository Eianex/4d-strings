# The three-family Wilson-line models: hypercharges, walls, and Standard-Model vacua (k_Y = 5/3, 14/3, 17/3)

*opus-5.5-high (subagent), 2026-12-15. Follows `notes/rigid-wilson-lines.md` (§5, §6). Code:
`src/strings4d/rigid_wl_three.py`. Test: `tests/test_rigid_wl_three.py` (5 tests, exact, about 1 min 45 s).
Scratch scripts and logs: `agents/opus-5.5-high/rigid/wl/three/` (`pipeline.py`, `headline.py`, `hl_greedy.py`,
`hl_verify.py`, `inspect_sm.py`, `fmilp.py`, `exotics.py`, `yfree.py`, `vf13.py`, `g13.py`, `v13.py`,
`ex13.py`, `g14.py`; logs `*.log`). They read
`../spectra.pkl` from `spectra.py` (not committed).*

## Summary

- **The exact hypercharge search now works, multiplet by multiplet.** Status: exact method + `numerical` (exact
  arithmetic).
  - Fix colour (an A2 of one factor) and weak (one root). Then Y lives in the 19-dimensional commutant.
  - The weights of one SU(3) × SU(2) multiplet share Y. So the fields collapse into a few hundred *items*
    (irrep, Y-coordinates, net multiplicity) instead of thousands of weights.
  - The non-abelian part H of the commutant has rank 13 to 16. Its Weyl group W(H) fixes colour and weak and
    permutes the spectrum, so Y can be taken in the dominant chamber of H.
  - The chamber splits into faces: on a face Y is orthogonal to a chosen set of H simple roots and positive on
    the rest (the *free* ones). The search runs face by face; on each face the items are multiplets of a Levi
    subgroup, and the dimension is 3 + (number of free roots).
  - Within a face the search is complete. An item either sits at a Standard-Model value of Y, or lies in a
    zero-sum block, which must contain an item of opposite sign. The search branches over these equalities,
    with exact affine subspaces, first-moment constraints and an exact Farkas test for the chamber.
  - **Coverage:** all faces with at most K free roots. Model 12: K = 3 for embedding (0, 4) and K = 4 for
    (0, 4) and (0, 5) of the face search alone. The other models: K = 2. **The faces with more free roots are
    not covered.** These are hypercharges that break H in more directions. Status of "no other vacuum":
    `conjecture`.
- **Headline: a rigid, three-family Standard-Model vacuum at the level of D-terms and the cubic F-terms, with
  sin²θ_W = 3/8 at the string scale.** Status: `numerical`, exact arithmetic, given the stated assumptions.
  - *Model:* model 12 of the Wilson-line survey. It is the A₈³ background with I-roots A8 A5 A3 A2 A1 A1, central
    shift a = (0,0,0,2,0,0,2,4,0,0,2,5,4,0,5,0,0,0,0,0,0,0). It has 658 fields and **no anomalous U(1)**.
  - *Embedding:* colour is an A2 inside the A8 = SU(9) factor. Weak is one A1 = SU(2) factor.
  - *Hypercharge:* k_Y = 2 Y·Y = **5/3** (roots have norm 2), with k₃ = k₂ = 1.
  - Y is (1/6)·(third fundamental weight) on SU(9), plus pieces on SU(6) and SU(4) and a U(1) part (exact vector
    in `headline.py`).
  - *Content:* **net chiral content exactly 3 Standard-Model families**, counted on weights.
  - *Vevs:* 217 Standard-Model-singlet weights have Y = 0. Eighteen of them form a vacuum:
    - integer weights |vev|² = (9,6,1,2,1,2,1,2,2,4,2,4,9,2,4,4,4,1), exactly D-flat with no Fayet–Iliopoulos
      term;
    - no two vevs of one field differ by a root, so the off-diagonal D-terms vanish too.
  - *Unbroken group:* **SU(3) × SU(2) × U(1)_Y × SU(3)_hidden**, exactly. No other U(1) survives.
  - *Net chiral content under it:* exactly 3 families (45 weights), and nothing chiral under the hidden SU(3).
  - *Exotics:* there are vector-like exotics, many with fractional electric charge (§4).
  - *F-terms:*
    - **no cubic superpotential source** passes gauge invariance, the twist rule, the H-momentum rule and astra's
      block rule;
    - every source up to degree 6 is excluded too;
    - the first surviving sources are two terms ψ·φ⁶ of degree 7 (and two of degree 9);
    - all monomials made only of vevs up to degree 8 are excluded by the block rule.
  - So the vacuum is F-flat through degree 6 under the necessary rules. It is not proven F-flat.
- **What this means.** On the original lattice, every route to the Standard Model stopped at wall A or wall B.
  Here a different Wilson-line background gives three families with a regular embedding and k_Y = 5/3, and a
  vacuum that **passes both walls**:
  - SU(3) colour does not extend;
  - the D-terms switch on every needed direction.

  Together with the A8 A5 A5 vacua below, these are the first exact Standard-Model gauge groups with three
  chiral families in this repository's rigid models.
  The open points are F-flatness at degree ≥ 7, the masses of the vector-like exotics, and the hidden SU(3).
- **Two more Standard-Model vacua, in the A8 A5 A5 models, with an anomalous U(1) whose FI term the
  vevs cancel.** Status: `numerical`, exact arithmetic (model 13 in the test; model 14 in `g14.py`).
  - **Model 13** (A8 A5 A5, shift in §5). Colour is an A2 inside one A5 = SU(6); weak is an A1 of the
    other SU(6).
    - The face search (≤ 2 free roots) gives two hypercharges with **k_Y = 17/3**, so sin²θ_W = 3/20 at
      the string scale. Each has exactly 3 net families.
    - Its 279 D-alive Y-neutral singlets contain **no pair at all** that forms a cubic source with any
      field. So every D-flat vacuum built from them is cubic-F-safe.
    - An 18-vev conflict-free support **cancels the FI term exactly**: Σ |vev|² q = −L with the unique
      positive integer weights (228, 72, ..., 168), with no flat direction left (kernel 0).
    - It leaves **exactly SU(3) × SU(2) × U(1)_Y**: no hidden group, no extra U(1).
    - The vector-like SM-charged states all have **integer electric charge**:
      - 12 doublet pairs (1, 2)_{±1/2};
      - 54 singlet weight pairs with |Y| = 1;
      - 18 + 18 colour-triplet weight pairs with |Y| = 1/3 and 2/3 (electric charges 1/3 and 2/3).
    - F-terms on this support (charge test + block rule): no cubic source. Seven ψ·φ³ terms (degree 4) and
      one ψ·φ⁴ pass. So it is **F-flat only at cubic order** unless their coefficients vanish.
  - **Model 14** (A8 A5 A5, the other shift). It has two hypercharges with **k_Y = 14/3** (sin²θ_W = 3/17)
    and 3 families each.
    - In both, the D-terms leave SU(3) × SU(2) × U(1)_Y × SU(2)_hidden, and there is no cubic source pair.
    - The FI term is cancelled exactly on conflict-free supports of 19 and 18 vevs.
    - For the second Y the first surviving sources are at **degree 5** (four ψ·φ⁴): no cubic and no quartic
      source.
  - Status of "cubic-F-safe SM vacuum": `numerical` (exact). Higher orders: sources survive at degree
    4–5, so this is not F-flat beyond that without cancellations.
- **The other three-family hypercharges and models hit the known walls.** Status: `numerical`, exact; within the
  faces covered.
  - **Model 12, k_Y = 11/3** (sin²θ_W = 3/14; face (4,7)). It has an SM-compatible D-flat vacuum (95 candidates,
    same unbroken group). But **every D-flat support that breaks every root outside SM × SU(3)_hid contains a
    cubic source pair**. Status: `numerical` (float MILP, ratio of vevs ≤ 1000; infeasible). It is not F-safe
    at cubic order.
  - **Colour and weak in the same SU(6) (model 12, embedding (1, 1)).** The Georgi–Glashow hypercharge stays
    inside SU(5), and every Y-neutral singlet is an SU(5) singlet. So **SU(5) stays unbroken** (wall A, as for
    E6 in `notes/rigid-wilson-lines.md` §6).
  - **Y-independent D-term walls** (`yfree.py`; float LP):
    - models 9 and 10 (A7 A6 A3 A2, colour and weak in SU(7)): the D-terms leave SU(5) for *every* Y;
    - model 11, weak in an A1 factor: the FI term cannot be cancelled by SM singlets at all.

    In all other cases the SM singlets alone can break everything down to SU(3) × SU(2) with no U(1), so these
    walls come from Y, as in `notes/rigid-nuc-escape.md`.
  - **Model 11** (the anomalous twin of model 12, same background): at K ≤ 2 every three-family Y stops at one of
    these:
    - SU(6) colour after the D-terms (wall B type: the FI cone switches off the breaking directions);
    - SU(5) (wall A);
    - an extra unbroken U(1);
    - an uncancellable FI term.
  - **Not run** (time cap): the face search for models 0–8 and, in the other embeddings, for 9 and 10.
    For 9 and 10, embedding (1, 1) is closed by the Y-independent SU(5) wall.
- **Index note.** `index_log.txt` lists **15** models with a regular family type n = 3, not the 13 of the
  earlier summary. All 15 are in `common.THREE`, in index order.

## 1. From the basics: what is being searched

A **family** is the set Q = (3, 2)_{1/6}, u^c = (3̄, 1)_{−2/3}, d^c = (3̄, 1)_{1/3}, L = (1, 2)_{−1/2},
e^c = (1, 1)_1:
- (a, b) are the SU(3) and SU(2) representations;
- the subscript is the hypercharge Y;
- the electric charge is Q_em = T₃ + Y.

A model gives **n families** if the *net* chiral content (multiplets minus their conjugates) is exactly n copies
of this set. Vector-like pairs (a state and its conjugate) can get a mass, so they do not count.

In a heterotic model Y is a Cartan generator, i.e. a vector in the 22-dimensional weight space. A field of
weight q has hypercharge ⟨q, Y⟩. Y must commute with colour and weak, so it is orthogonal to their three simple
roots α, β, γ. That leaves 22 − 3 = 19 free coefficients.

**k_Y.** With roots of norm 2, a U(1) generator Y has Kac–Moody level k_Y = 2 Y·Y. The weak SU(2) and colour
SU(3) here sit at level 1. At the string scale g₃² = g₂² = k_Y g_Y², so

  sin²θ_W = g_Y² / (g₂² + g_Y²) = k₂ / (k₂ + k_Y) = 1 / (1 + k_Y).

For k_Y = 5/3 this is 1 / (1 + 5/3) = 3/8, the Georgi–Glashow value. For k_Y = 11/3 it is 3/14. Status:
`literature` (e.g. Dienes, hep-th/9602045, §2).

## 2. The method (what made it finish)

1. **Multiplets, not weights.** Group the fields by their coordinates x in the commutant (Y·q = p·x). In each
   group, decompose the SU(3) × SU(2) weights into irreps (Racah–Speiser, `decompose`). Net them against −x.
   For model 12, embedding (0, 4), this gives 328 items, of which 25 are coloured, instead of 658 fields.
2. **The roles.** In a solution, group the items of one irrep type by their value of Y into blocks. Each block
   sums to the target (3 families) at an SM value and to zero elsewhere. A zero-sum block contains an item of
   opposite sign, so "equal Y with an opposite-sign partner" is a complete list of options. Real irreps (singlets,
   doublets) also allow y ↔ −y and Y = 0.
3. **Exact affine subspaces.** Each option is one linear equation. The search keeps the solution set as
   p = p₀ + Σ t_k f_k and the items as c + w·t. Two items are in the same block exactly when their (c, w) are
   equal, so the final check is exact and gives the content at every point of the subspace. A failing block
   must merge with something; the search branches on that. A passing subspace is a solution at every one of its
   points (merging zero-sum blocks changes nothing).
4. **First moments.** For each irrep type, Σ m y equals that of the target. This is linear, so it is imposed at
   the start. Without an anomalous U(1) these follow from the Q equations and anomaly freedom.
5. **The Weyl chamber and its faces.** Write Y in the basis dual to (α, β, γ, simple roots of H, centre). Then
   ⟨Y, σ⟩ is just the coordinate y_σ, and the chamber is y_σ ≥ 0.
   - A face is a choice of free σ (y_σ ≥ 0); the others are 0.
   - The search runs on each face with at most K free roots.
   - Infeasible chamber branches are pruned only with an exact Farkas certificate, so the pruning is sound.

   Without the faces, the full 19-dimensional search did not finish: the dominant cost was the W(H) copies of
   every solution.

What was missing before (`notes/rigid-wilson-lines.md` §6): the weight-level search branched over thousands of
weights in 19 dimensions.

## 3. The vacuum bound for each hypercharge

For each hypercharge subspace A found:
- **Candidates.** These are the SM-singlet weights c with ⟨Y, c⟩ = 0: the only directions a vev keeping
  SU(3) × SU(2) × U(1)_Y may use. Every representation here is minuscule, so such a weight is an invariant
  vector.
- **Minimal flats.** Inside A, more candidates appear on the flats {⟨Y, c⟩ = 0}. More candidates can only break
  more, so only the minimal flats are kept.
- **'all'.** These are the roots orthogonal to every candidate, plus the U(1)s orthogonal to them. This is the
  smallest group that any vev can leave.
- **'D'.** Cartan D-terms: Σ |φ_c|² c = −ξ L, with ξ = 0 if there is no anomalous U(1). A max-support LP gives
  the candidates that some D-flat configuration switches on, and 'D' is their stabiliser. A larger 'D' than 'all'
  is wall B; a colour factor larger than SU(3) already in 'all' is wall A.
- **SM-compatible** means that 'D' is exactly SU(3) × SU(2) × (hidden) × one U(1) (that U(1) is Y).
- **F (cubic).** For SM-compatible cases, a MILP looks for a D-flat support that:
  - breaks every root outside the target group;
  - has no pair φ_i φ_j that forms, with any field ψ (vev or not), a cubic term passing the twist rule,
    H-momentum (1,1,1) and astra's block rule (`factor_allowed`).
- **The block rule on the new lattice.** The rule uses only the right movers: the right lattice N = A2 + D4,
  the twist θ and the picture-changing currents. These are the same for every Wilson-line background, because
  only the left lattice I changes. The phase-frame vertices (`PhaseVertices`) of model 12 match the 658 fields
  one to one (asserted in the test). So the block rule applies unchanged. Status: exact argument + check.

## 4. The k_Y = 5/3 vacuum in detail (model 12, embedding (0, 4), face (6, 11))

All exact (`headline.py`, `hl_verify.py`, `exotics.py`; test `test_rigid_wl_three.py`).

- **Y.** On the simple roots of the G factors, Y·α takes the values:
  - A8: (0, 0, 1/6, 0, 0, 0, 0, 0);
  - A5: (0, 1/2, 0, 0, 0);
  - A3: (0, 1/2, 0);
  - zero on A2 and both A1.

  Y also has a part along the two U(1)s of G. Y·Y = 5/6, so k_Y = 5/3.
- **Content.** The net chiral weights are exactly the 15 weight types of a family, three times each.
- **Candidates and vevs.**
  - 217 Y-neutral SM-singlet weights; their 'all' and 'D' groups are both SU(3) × SU(2) × U(1) × SU(3)_hid.
  - The 18-vev support (positions in the sorted SM-singlet weights in the test) comes from twisted sectors with
    left-handed twist labels {3: 9, 1: 3, 2: 3, 4: 3}.
  - Its kernel has dimension 2: there are two independent gauge-invariant monomials (GIOs) of vevs. A D-flat
    direction without an FI term is such a GIO.
- **Unbroken group.** Exactly SU(3)_C × SU(2)_L × U(1)_Y × SU(3)_hid (rank 3 + 1 + 2, plus the 16 broken
  directions).
- **Chiral content under it.** 3 families. Nothing is chiral under SU(3)_hid. The remaining Y-neutral singlets are
  vector-like or neutral.
- **Vector-like exotics.** Counted as SM multiplet pairs (state + conjugate), on all massless fields:
  - 74 × (1, 1)_{±1/2}: electric charge ±1/2;
  - 28 × (1, 2)_0: charges ±1/2;
  - 13 × (1, 2)_{±1/2}: Higgs-like doublet pairs;
  - 2 × (3, 1)_{−1/3} + conjugate: D-type triplets;
  - 12 × (3, 1)_{1/6} + conjugate: charge 1/6 and −1/3.

  Many exotics have **fractional electric charge**, which is typical of k_Y = 5/3 string models without a GUT.
  They are vector-like, so they can be massive. Whether the vevs (or higher-order terms) give them masses is not
  computed. Following the owner's direction, they are recorded as an open question, not a flaw.
- **F-terms (charge test + block rule)**, for all fields ψ and vev monomials up to degree 9 (ψ plus 8 vevs), from
  `hl_verify.py`:

  | term | twist/H/block excluded | passes |
  |---|---|---|
  | ψ·φ (bilinears) | – | 9 (mass terms; they vanish at tree level for massless string states, `heuristic`) |
  | ψ·φ² (cubic) | 2 by H | **0** |
  | ψ·φ³, ψ·φ⁵ | 3 and 13 by block | 0 |
  | ψ·φ⁶ (degree 7) | 3 by block | **2** |
  | ψ·φ⁷, ψ·φ⁸ | 6 and 1 by block | 2 at degree 9 |
  | vevs only, degree ≤ 8 | 2 by block | 0 |

  Status: `numerical`, exact enumeration. The rules are necessary conditions. A surviving term may still have a
  zero coefficient, and an excluded term is excluded only under the rule's assumptions (`notes/d4-rigidity.md`
  §7.6).
- **sin²θ_W = 3/8 at the string scale**, the same as in SU(5) GUTs, with no GUT group. Running it down to M_Z needs
  the light spectrum, which is not computed.

## 5. The other models (K = 2 unless stated)

| model | background | anomalous | outcome in the faces covered |
|---|---|---|---|
| 12 | A8 A5 A3 A2 A1² | no | (0,4) and (0,5): **k_Y = 5/3 SM vacuum, cubic-F-safe**; k_Y = 11/3 SM-compatible, not cubic-F-safe; (1,1): SU(5) wall; (1,4) and (1,5): see `pipe_12_K3.log` |
| 11 | A8 A5 A3 A2 A1² | yes | no SM vacuum: SU(6) after the FI/D-terms, SU(5), an extra U(1), or an uncancellable FI term |
| 13 | A8 A5 A5, a = (0,0,0,3,0,3,0,3,0,3,2,4,0,2,1,1,0,0,1,0,3,0) | yes | (1,2) and (2,1): **k_Y = 17/3, exactly SU(3) × SU(2) × U(1)_Y, FI cancelled, no cubic source**; first sources at degree 4 |
| 14 | A8 A5 A5, a = (0,0,0,3,0,3,0,3,0,3,2,4,0,2,1,5,0,0,2,0,3,0) | yes | (1,2): **k_Y = 14/3, SM × SU(2)_hid, FI cancelled, no cubic source**; first sources at degree 4 or 5 (by Y). Embedding (2,1) not run |
| 9, 10 | A7 A6 A3 A2 | yes | colour and weak in SU(7): the D-terms leave SU(5) for every Y (Y-independent); other embeddings not run |
| 0–8 | A6² A3², A6² A4 A1², A7 A5 A3 A2 A1² | yes | not run (time cap) |

Embedding (0,5) of model 12 is the mirror of (0,4): the other A1 is weak. It gives the same counts (4, 60, ...).

Model 13 and 14 details (exact, `g13.py`, `v13.py`, `g14.py`, `ex13.py`):
- Model 13's Y is the vector `_Y13` in the test. On the simple roots of the two SU(6)s it is
  (0, 0, −2/3, 0, 1) and (0, −1/2, 0, 1, 0), with 0 on SU(9). Together with the U(1) parts, 2 Y·Y = 17/3.
- The colour root order is the mirror of model 12's (3 ↔ 3̄ relabels SU(3)); the test compares with that
  relabelling.
- The FI convention is that of `d_flat_support`: Σ |vev|² q = −L, where L = Σ q over all massless
  fields (proportional to the anomalous direction).
- Both A8 A5 A5 vacua leave no GIO flat direction for model 13 (kernel 0: the FI term fixes the vevs).
  Model 14's supports have kernels 2 and 1.

## 6. Open

1. **F-flatness beyond degree 6** for the k_Y = 5/3 vacuum. This means the two degree-7 terms ψ·φ⁶ and the GIO
   monomials at degree ≥ 9, with their coefficients. Other 18-vev supports may avoid the degree-7 sources;
   `hl_greedy.py` stopped at the first one found.
2. **Faces with more free roots** (K > 3 for model 12, K > 2 elsewhere), i.e. hypercharges that break H in many
   directions. The face search is complete per face. The union over all 2^16 faces was not run.
3. **The exotic masses.** Do the 18 vevs (and higher-order terms) pair up the fractionally charged vector-like
   states? This needs the Yukawa/mass couplings with the block rule.
4. **The hidden SU(3)**: its matter, condensation and a possible role in supersymmetry breaking.
5. **Proton decay and the Higgs.** There are 13 Higgs-like doublet pairs and D-type triplets, and their
   couplings are not computed.
6. Models 0–10 (not run, or only partly), 11, 13, 14 at K ≥ 3, and embedding (2,1) of model 14.
7. **Higher-order F-terms for models 13 and 14.** The quartic (model 13) and quintic (model 14) sources
   that pass the charge test. Other supports among the 279 / 259 cubic-safe candidates may avoid them;
   only a few random trims were tried.
8. **Running sin²θ_W.** k_Y = 14/3 and 17/3 give 3/17 and 3/20 at the string scale, below 3/8. Whether
   the many vector-like states and the hidden sectors can bring it to 0.231 at M_Z is not computed.

## Reproduce

```bash
source scripts/env.sh; export PYTHONPATH=$PWD/src:$PWD/tests
pytest -q tests/test_rigid_wl_three.py                       # ~1 min
cd agents/opus-5.5-high/rigid/wl && python spectra.py 'A8^3' # spectra.pkl (~1 h), then:
cd three && python pipeline.py 12 3                          # faces, vacuum bound, cubic F-MILP
python headline.py; python hl_greedy.py 400; python hl_verify.py 8; python exotics.py
python yfree.py                                              # Y-independent D-term walls
python pipeline.py 13 2; python g13.py; python v13.py 6; python ex13.py  # model 13
python pipeline.py 14 2; python g14.py 6                    # model 14
```
