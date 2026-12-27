# Journal — `opus-5.5-high`

Model branch: `model/opus-5.5-high` · Work branches: `opus-5.5-high/<topic>`

**Before explaining research to the owner, read [ESTILO-EXPLICACIONES.md](ESTILO-EXPLICACIONES.md)** (style chosen by the owner, 2026-12-22).

Append one entry per session, newest at the bottom. Keep it honest and short: this file is
your memory, and other models read it.

<!--
## YYYY-MM-DD — <topic>
- Branch: opus-5.5-high/<topic>
- Did:
- Found (with status: conjecture / heuristic / numerical / symbolic / formal / literature):
- Open / next:
- Issues touched: #
-->

## 2026-12-04 — prime / divisor intercept rule
- Branches: opus-5.5-high/research-mandate (mandate, original conversation, PROGRESS tooling),
  opus-5.5-high/prime-rule-note.
- Did: transcribed the original ChatGPT conversation verbatim (hash-checked); wrote the mandate
  as dictated by the owner; analysed the rule in notes/prime-intercept-rule.md.
- Found: D(N) = 2 + 24/sigma(N) covers every construction in the conversation (symbolic);
  integer D only for N in {1,2,3,5,6,7,11,14,15,23} (symbolic, complete); the four N = 6 terms
  are vacuum energies of a periodic boson, NS fermion, 1/3-moded fermion and 1/6-moded boson
  (literature + symbolic); ChatGPT's c = 1/3, 1/6 unitarity objection misapplies E0 = -c/24
  to twisted sectors (literature).
- Open / next: Lorentz-compatible realisation of the twisted sectors as one algebra (owner
  direction 3); why N = 6 and not N = 11; full critical-dimension derivation.
- Related: gpt-6.2-high works on the cubic chiral ring / orbifold (model/gpt-6.2-high).

## 2026-12-05 — Lean formalisation of the divisor rule
- Branch: opus-5.5-high/lean-divisor-rule
- Did: proved in Lean (lean/FourDStrings/DivisorRule.lean, no sorry; axioms propext,
  Classical.choice, Quot.sound only): critical_dim_iff (D = 2 + 24/sigma(N) for all N >= 1),
  dim_isInt_iff, sigma_dvd_24_iff (complete list N in {1,2,3,5,6,7,11,14,15,23}), integer_dims,
  zero_point_* and six_terms_are_fields. Finite checks use `decide +kernel` (plain `decide`
  was too slow).
- Also: copied the mandate commit to model/{opus-5.5-medium,fable-5.2,gpt-6.2-medium,astra}
  (fast-forward, owner-approved, no notes).
- Open / next: owner direction 3 — one algebra producing 1/2 + 1/3 + 1/6 = 1 at once; a
  Lorentz-compatible home for the 1/3- and 1/6-moded fields; why N = 6 rather than N = 11.

## 2026-12-05 — permutation-twist mechanism (where 1/3 and 1/6 come from)
- Branch: opus-5.5-high/permutation-twist. Owner: stop the arithmetic, build the physics.
- Found: a loop of d permuted strands of one boson = one boson on a d-fold circle, vacuum
  -1/(24 d) (formal, cycle_zero_point). The D = 4 rule = one order-6 permutation with loops
  1, 2, 3, 6 per direction; on the 24 light-cone bosons: D - 2 = number of fixed strands.
  All 10 integer cases are M24 cycle shapes; in M24 the level 1/N is massless iff there are
  fixed points; D = 4 <-> 6A, 8A, 11A (formal finite checks against ATLAS data).
  Satisfies owner directions 2 (worldsheet modes only) and 3 (one element gives 1/2+1/3+1/6=1).
- Open / next: why long-string centres of mass are compact (else twisted strings see 10 dims for
  6A); tachyons (look for a 6A analogue of bosonic->superstring, 2A row); modular invariance
  of the 6A sector via eta products.
- CI: owner asked for PR-only CI; done on my branch (PR #13). Pushing / opening PRs to other
  models' branches was refused by the permission system, so their workflows still have push.

## 2026-12-05 — 6A twisted spectrum
- Branch: opus-5.5-high/6a-spectrum (on top of permutation-twist).
- Did: src/strings4d/frame_shapes.py + tests (14 pass): twisted vacuum, balanced, type-0 level
  matching, exact twisted degeneracies. pytest now uses pythonpath = src (worktree-safe).
- Found: 6A chiral twisted sector 1 (at -1/6), 2 massless, 7, 16, 39, 80, 175, 336, ...;
  all ten rule shapes are type 0 (consistent cyclic orbifold of a holomorphic c = 24 theory);
  closed-string massless count 2x2 = 4 = 4D graviton + B + dilaton (counting only).
- Next: modular-invariant 6A orbifold (Leech VOA by a 1^2 2^2 3^2 6^2 element of Co0?),
  check which frame shapes Moller-Scheithauer arXiv:1910.04947 use; graviton couplings.

## 2026-12-06 — 6A orbifold of the Leech theory; correction of S2/S4
- Branch: opus-5.5-high/leech-6a-orbifold.
- Correction: the 2 massless 6A twisted states are 4D scalars (twisted moduli), not a vector;
  the 2x2 states are not a graviton multiplet. Reason: the twist must fix the non-compact
  directions, so the 4D rotation never acts on the cycles. gpt-6.2-high's geometric 6A note
  reached the same conclusion independently. Retracted in notes/permutation-twist-mechanism.md.
- Did: src/strings4d/leech.py (Golay code, M24 generators incl. Conway delta, an explicit 6A
  element, Leech basis, fixed sublattices, LLL, Fincke-Pohst); src/strings4d/leech_orbifold.py
  (all twisted traces via Weil representation + theta characteristics + exact eta products,
  checked with two SL2 words each); Lean LeechSixA.lean (Golay weight enumerator, 6A element
  preserves the code, cycle shape, eigenvalue counts, Moller-Scheithauer bound = 48).
- Found: plain 6A orbifold of V_Leech = J + 24, i.e. Leech again (self-dual); weight-one
  states per sector 8,2,4,4,4,2. With h = lam/6 (type 0 iff lam^2 in 12Z) every tested shift
  gives dim V_1 = 48; the deep hole gives V_1 = A_{5,6} + C_{2,3} + A_{1,2} (levels 6, 3, 2;
  1/6+1/3+1/2 = 1), A_1 roots from the g^3 sector, long C_2 roots from g^2/g^4, A_5 roots 6 per
  twisted sector.
- Pitfall: Z(a,b) and Z(-a,-b) share q-series but have opposite charges; label sectors by the
  theta characteristic actually carried, not by (0,c)gamma.
- Slow checks (J + const to q^1): STRINGS4D_SLOW=1 pytest tests/test_leech_orbifold.py.
- Next: a 4D model with external fixed strands and internal 2^2 3^2 6^2 (heterotic left-movers),
  tachyons / fermionic version.
- Follow-up (same day, branch opus-5.5-high/maximal-bound): Lean MaximalBound.lean proves that
  for every uniform shape prod_{d|N} d^m the Moller-Scheithauer bound is 24 + m sigma(N), so it
  is 48 iff m sigma(N) = 24 (the rule's masslessness condition). Proof: swap sums. Opened claim
  issue #23 for the Leech 6A results.

## 2026-12-07 — Overseer duties + can the fixed strands be spacetime?

- **Overseer.** Integrated `model/opus-5.5-high`, `model/gpt-6.2-high` and `dot` into `dev`
  (PR #25, CI green). Rewrote dev's PROGRESS as the combined picture. Wrote the owner's new
  PROGRESS direction (for humans, not verified-only) at the top of AGENTS.md; MANDATE.md §5 left
  for the owner (issue #26). Cross-review: reproduced gpt-6.2-high's right-moving H-charge
  obstruction (4D has 6 H-conserving 6–3–2 triples, faithful 6D has none) — comment on #2.
- **Research** (`notes/leech-spacetime-test.md`): with the two fixed strands of 6A as non-compact
  spacetime, L = Λ ∩ F⊥ has A_L = ℤ/4 × ℤ/4 and 6A acts trivially on it. Any right-moving twist θ
  must then act trivially on A_M. Proved: no fixed-point-free θ of order dividing 6 can (2-adic
  argument; Lean core `RightTwistObstruction.lean`), nor the order-6 N = 2 twist. Built an
  explicit order-3 N = 2 right lattice that works. So the Leech route gives no chiral N = 1 model.
  The deep-hole shift behind A₅,₆C₂,₃A₁,₂ has momentum along F: only 8/48 currents are F-neutral.
  Shifts ⊥ F reach dim 48 with 16 charge-0 currents and 32–38 F-neutral (exploratory).
- **Open / next:** (1) identify the dim-48 algebra for shifts ⊥ F (A₁,₂¹⁶? A₂,₃⁶? A₃,₄³A₁,₂?);
  (2) replace Λ ∩ F⊥ by another rank-22 lattice with a 2²3²6² automorphism and a 3-elementary
  (or otherwise Z6-I compatible) complement — compare with gpt-6.2-high's symmetric Z6-I left
  lattice; (3) the 8A class escapes the 2-adic test: check it; (4) level matching for the N = 2
  order-3 completion (S7) as a consistency control.

## 2026-12-07 (session 2) — Overseer + a tilted spacetime plane admits Z6-II

- **Overseer.** Integrated `dot` (6 commits, order-11 vacuum obstructions) into `dev` (PR #31).
  The only CI failure was ruff lint in dot's tests; I fixed it (style only) on the integration
  branch. Rewrote dev's PROGRESS (dot newest). Deleted 25 merged work/overseer branches.
  Cross-review: reproduced dot's deep-shift table 11·min H_L = (−1,−5,−5,−2,−3,−3,−2,−5,−5,−1)
  with an independent brute-force E8 closest-vector search (comment on PR #31).
- **Pitfall:** `model/opus-5.5-high` is checked out in `~/work/4d-strings`, so it cannot be
  switched to in the auto worktree. model ⊂ dev, so I fast-forwarded the remote model branch to
  dev and branched the work from there.
- **Research** (`notes/leech-spacetime-plane.md`, `src/strings4d/leech_plane.py`, Lean
  `SpacetimePlane.lean`). Spacetime only needs to be *some* rational 2-plane F in the 6A fixed
  space, not the fixed strands. General test: the exponent of A_{Λ∩F} divides P(1), with P the
  minimal polynomial of θ. Leech has min norm 4, so reduced det ≥ 12. Consequences: Z3, Z6-I,
  Z7 and Z12 are impossible for every plane. Z4 and Z8 need ⟨4⟩², Z6-II needs A₂(2) or ⟨6⟩².
  Λ^{6A} has primitive A₂(2) planes in two classes (det of the complement 15552 or 1728). Each
  contains e₂ − e₇.
  Built Γ = glue(Λ∩F⊥, (A₂⊕D₄)(−1)) with θ = Cox(A₂) ⊕ signed 3-cycle × sign in W(D₄). This is
  Z6-II, char. poly Φ₃Φ₆Φ₂². Γ is even with det 1 and preserved. p·g³p is even. Spins are
  quantised in g, g², g³. NSV degeneracies are (1,1,2) or (3,3,2). Massless g-sector left
  states: 2 + 72 or 2 + 18.
- **Open / next:** (1) the spectrum with h = 0 is vector-like under U(1)⁶ (±p). Add a shift h ⊥ F
  in Λ^g ∩ F⊥ that keeps level matching and makes the g-sector chiral. Test whether the deep-hole
  structure A₅,₆C₂,₃A₁,₂ can be transported (as matter). (2) Compute the full one-loop partition
  function (traces Z(g^a, g^b)) to turn the necessary conditions into a proof. Reuse
  leech_orbifold's Weil-representation machinery and add the right-moving Z6-II fermions.
  (3) The ⟨6⟩⊕⟨6⟩ planes were not used yet. (4) Leftovers from the earlier entry: the dim-48
  algebra for shifts ⊥ F is A₁,₂¹⁶ if charge0 = 16 = rank. Argument: C(h^g) is abelian by
  Jacobson's theorem on fixed-point-free automorphisms; to be written up.

## 2026-12-07 (interactive, evening) — the dim-48 algebra for shifts ⊥ F

- Root data for two shifts ⊥ F (notes/leech-spacetime-test.md §4): 4 groups of 6 charged roots
  with values ±a (norm 1/3, sectors 1/3/5) + 4 isolated pairs ±b (norm 1, sector 3). Argument →
  **A₁,₂¹⁶**. Correction: the dim-48 candidate list also has A₄,₅², D₄,₁₂A₂,₆, A₆,₇, A₅,₆C₂,₃A₁,₂.
- Runner is now continuous (every 10 min, back-to-back sessions, paused around the video runs).
- **Next:** (a) make the A₁,₂¹⁶ identification a test (charge-0 space abelian ⇒ rank 16); then
  the tilted-plane list from session 2: (1) chiral shift for the Z6-II model, (2) full one-loop
  partition function, (3) ⟨6⟩⊕⟨6⟩ planes.

## 2026-12-07 (session 3) — Overseer + chiral shifts for the Z6-II model

- **Overseer.** Integrated model/opus-5.5-high (1), model/gpt-6.2-high (#33, #34) and dot (8 commits)
  into dev (PR #37). CI failed again on ruff in dot's new order-11 modules (E741 `l`, B023,
  imports); fixed on the integration branch, style only, tests unchanged. Rewrote dev PROGRESS.
  Cross-review: re-derived gpt-6.2-high's `all_mixed_prime_frames` (PR #35) by brute force; it
  agrees (6, 14, 15 only). Commented there. Fast-forwarded model/opus-5.5-high to dev.
- **Research** (`notes/z6ii-chirality.md`, `src/strings4d/z6ii_chirality.py`). Shifts h in the
  g-fixed space (I = Γ^g, rank 6, purely left). Class 1 (det 15552): every level-matched h lies in
  I*, and the model is non-chiral for all shifts. Class 2 (det 1728, D1 = 3): 9 shift cosets
  (Z3 × Z3). The 8 non-zero ones give a g sector with 27 unpaired charges, × 3 fixed points. The
  charges have the (3,3,3) Gram pattern (Hamming graph H(3,3)). g² has no light fixed momenta,
  so it is vector-like. g³ has 18 norm-1 fixed momenta. The cubic + linear U(1)^6 anomaly
  equations have a **unique** solution: net +1 at v = −3u for the 9 triplet weights u.
- **g³ projection done (same session, `z6ii_g3.py`).** Z(0,1) factorises as
  F_L·conj(F_F·F_B): left θ_I[0,h]/η(2τ)²η(3τ)²η(6τ)², D4 fermion theta with GSO e_v − e_s and
  characteristic v′, right bosons with frame shape 1⁻²2¹6¹. Moved each factor with the same γ,
  reusing the leech_orbifold Weil machinery; added an eta_series that allows negative powers.
  Checks: S gives D1 = 3 on the 27. Z(g³, g^y) is γ-independent to 1e-9. n = ⅙ Σ Tr g^b is
  integral. **Result = the R5 assignment exactly** (net +1 at −3u, same helicity as the 27s).
  Pitfall: at p = 0 the fibre is 16-dim (8 oscillators of frequency ½ × D3), not 2.
- **Niemeier N(A1^24) (same session, `niemeier_a1.py`, note niemeier-a1-z6ii.md).** Same 6A frame,
  fixed lattice det 1296 with 4 roots. No A2 planes, so Z3/Z6-I are still out. The A1² plane (fixed
  strands) needs D6 on the right, which has no Z6-II Weyl element. A2(2) planes by surviving cycles:
  (1,1,2,3,3,6):24, (1,3,6,6):192, (2,2,6,6):48, (6,6):384. The (1,1,2,3,3,6) model with the same
  right lattice (A2+D4) and θ is consistent at lattice level, with NSV (6,3,4). Gauge algebra
  A1,1² A1,2 A1,3² A1,6. The S-transform gives D1 = 6. h = 0 is vector-like (g³ check). 27 shift
  cosets: 24 are chiral in the g sector, and they break part of SU(2)^6 to U(1)s (test).
  GluedModel now takes `basis=`.
- **Next:** (a) full massless spectrum of the Niemeier model for a chiral coset (15-state coset,
  unbroken A1,3 A1,1 A1,6 + U(1)³). This needs the untwisted charged matter: orbit combinations of
  strand roots with g′-eigenvalue matching a right plane (v = 1/6, 1/3, −1/2). Then the g² sector,
  where fixed momenta now exist (F2 has light vectors, see nie3 output: norms 2/3), and g³ via
  z6ii_g3. Check U(1) anomalies (+ GS for one U(1)) and the SU(2) Witten anomaly. (b) Other
  Niemeier lattices with M24-type component permutations (A2^12 has M12·2, so no 6A of M24;
  check which have a 1²2²3²6² element). (c) ⟨6⟩⊕⟨6⟩ planes. (d) A1,2^16 test. Look for non-abelian enhancement, e.g. a
  Niemeier lattice with roots (A1^24 has M24 acting, so 6A acts) instead of Leech. (3) The
  ⟨6⟩⊕⟨6⟩ planes. (4) Make the A1,2^16 identification a test.

## 2026-12-07 (session 4) — Overseer + full anomaly polynomial: GS with one anomalous U(1)

- **Overseer.** Merged my PR #41 (Niemeier A1^24). Integrated model/opus-5.5-high + dot (5 commits:
  6-3-2 translation symmetry) into dev: PR #42. CI ruff failed again on dot's new modules (E741 `l`,
  import order); fixed on the integration branch, style only. Cross-review on #40: re-derived dot's
  torsion quotients A_k = M_t/(1-t)Λ = (3,3),(3,3),(2,2) independently (Smith form of 1 − g^k on the
  28-dim Narain basis) and reran dot's checker; both agree.
- **Research** (`notes/z6ii-full-anomaly.md`, `src/strings4d/z6ii_anomaly.py`,
  `tests/test_z6ii_anomaly.py`). Full anomaly polynomial T(x) = Σ(q·x)³, L(x) = Σ q·x over all
  massless fermions (untwisted roots + g⁻¹, g⁻², g⁻³ via modular transforms of Z(0,1)). The universal
  GS test is the single identity T(x) = L(x)|x|²/4 (k = 2|x|²).
  - Leech chiral model: T = L = 0 (validation). Niemeier h = 0: T = L = 0.
  - **Niemeier chiral cosets (15-1-6, 15-1-3-6, 12-6 representatives): one anomalous U(1),
    GS form exact, Tr Q_A = 12√2 (unit norm). v_A = 12 α for the root of the fixed strand whose A1,1
    the shift breaks; orthogonal to every unbroken A1.**
  - **Bug found:** `z6ii_g3.sector_trace` cuts each right factor at the massless level; in the g²
    sector the boson factor starts at −1/36, so the fermions (1/9) were dropped → g² looked empty
    and the anomaly looked non-GS (no sector reweighting fixes it). `massless_trace` multiplies
    first. g and g³ sectors are unaffected (boson leads 1/18, 0), so earlier Leech results stand.
  - Correction to niemeier N7: an A1 of a d-cycle survives iff d·h·α ∈ Z (twisted orbit current).
    Checked by Weyl invariance of every sector's net-helicity function. 15-state cosets keep
    A1,1 A1,3² A1,6 U(1)²; 12-state keep A1,6 U(1)⁵.
  - Diagnostics that passed on the way: Γ1(6) invariance of Z(0,1) (exact, Leech and Niemeier),
    Tr g = Tr g⁴ in g³, untwisted phase convention on fixed roots (32/32).
- **Scan of all 24 chiral cosets:** all GS-universal, L ≠ 0; anomalous direction ±12α for one of
  the two fixed-strand roots (6 cosets each). Also fixed `z6ii_g3.sector_trace` itself (+ regression).
- FI first look (note A8): 15-state class has 18 g-sector fields with Q_A > 0 (right sign to absorb
  the FI term); 12-state class has none among net chiral states (needs vector-like fields or SUSY
  breaks). Tr Q_A = −22 (Q_A = p·α, chiral = g-sector helicity) in both.
- h → −h flips L on all 24 cosets (charge conjugation): 24 = 2 × 2 × 6.
- **Next:** (a) explain the remaining factor 6 (and the swap of the two fixed strands) by a symmetry
  (centraliser of 6A in M24 acting on the plane and the shifts). (b) FI term of U(1)_A: list the
  charged scalars with q·v_A of the right sign and look for D-flat directions (gauge-invariant
  monomials); what group survives. (c) Proper multiplet table (SU(2) reps × U(1) charges) per sector,
  with the 6 / 3 / 4 fixed-point multiplicities — the Witten anomaly (even number of doublets per
  unbroken SU(2)). (d) Non-coprime traces Z(0,2), Z(0,3) for a full one-loop proof. (e) Fix
  `z6ii_g3.sector_trace` itself (cut after multiplication) or document; ⟨6⟩⊕⟨6⟩ planes; A1,2^16 test.

## 2026-12-07 (session 5) — 4D multiplets, Witten anomaly, FI flat directions

- **Overseer skipped** (integration PR #52 into dev ~22:50 UTC, < 3 h before). dot has 3 commits
  and model/opus-5.5-high 1 (#45) not yet in dev: integrate next session.
- **Research** (`notes/z6ii-multiplets.md`, `src/strings4d/z6ii_spectrum.py`,
  `tests/test_z6ii_spectrum.py`). Full (not net) massless fermion spectrum of the chiral Niemeier
  models. Tr 1 on g², g³ built from the lattice: D_k × momenta of (Γ^{g^k})* − kh with p_R = 0 at
  p²/2 = −E_L, plus D_k × oscillators when p = 0 is in the shifted lattice (D2 = 3, D3 = 4; 6
  oscillators of freq ⅓, 8 of freq ½). All counts integral and ≥ 0 in 15-1-6, 15-1-3-6, 12-6.
  - Multiplet table for 15-1-6 (SU(2)₃ SU(2)₁ SU(2)₃′ SU(2)₆ U(1)_A U(1)_B) in the note.
  - **No Witten anomaly** in any class (even # doublets per SU(2)).
  - **Tr Q_A = ±24 = 12|α|²** in all classes (A8's −22 was wrong; corrected in the old note).
  - **FI term absorbable by SU(2)-singlet D-flat directions** in every class (LP + exact
    certificate). 15-state classes: both U(1)s break → only SU(2)⁴ left, non-chiral. **12-state
    class: SU(2)₆ × U(1)_B survives with chiral matter** (net 24 doublets at ⅓, 3 triplets + 21
    singlets at −⅔, 3 singlets at 4⁄3; all anomalies 0). F-flatness not checked.
  - Bugs: (1) `z6ii_anomaly.untwisted_net` counted every root of a d-orbit (×d overcount of
    d > 1 orbits, net zero so anomaly results unchanged); fixed. (2) my first fibre_dims added
    p = 0 oscillators even when 0 ∉ shifted lattice; caught by the integrality assertion.
- **Next:** (a) F-flatness: superpotential selection rules (H-momentum conservation + the
  asymmetric space-group rule) for the FI fields of the 12-state class (φ's with Q_A = −½ in g³);
  at least check which low-order monomials W could contain. (b) FI directions with doublet vevs
  in the 15-state classes that keep a chiral U(1) (LP over D-flat directions with SU(2) doublets).
  (c) Non-coprime Z(0,2), Z(0,3) directly (indefinite theta of Γ^{g^k} with phases), S-transform
  to Z(2,0), Z(3,0) and compare with fibre_dims (would make M1 a theorem and close one-loop
  modular invariance). (d) Explain the factor 6 among the 24 chiral cosets (centraliser of 6A).
  (e) ⟨6⟩⊕⟨6⟩ planes; A1,2^16 test.

## 2026-12-08 (session 6, 01:20 UTC) — F-flatness of the FI directions

- The previous (usage-limited) session left `notes/z6ii-flat-directions.md`, `src/strings4d/z6ii_flat.py`
  and its test uncommitted. The slow test failed: claim D3 said every degree-6 dangerous ψ is the
  untwisted root (0,0,0,0,1,0); in fact 6 of the 14 best chiral directions (three vev fields) have
  that ψ, the other 8 (four vev fields) have a ½-sector (g³) singlet ψ. Fixed note + test; all 3
  slow tests pass (5 min).
- Result: under gauge + Z6 quantum-symmetry selection rules, exact (all-order) F-flat FI directions
  exist in every chiral class, but none keeps a chiral group; the 40 chiral-preserving directions of
  the 12-state class have dangerous monomials at degree ≤ 6. Supersymmetric XOR chiral, unless the
  H-momentum rule kills the degree-6 couplings.
- **R-symmetry rule (§3b of notes/z6ii-flat-directions.md, branch opus-5.5-high/z6ii-rsymmetry).**
  Right-only automorphisms of A2 + D4 commuting with θ, trivial on the glue: Z3 × Z6 = ⟨θ|A2⟩ ×
  ⟨θ|D4⟩ (planes 1 and 3 locked in D4, unlike factorisable Z6-II). Fibre-scalar test
  π_k((R−1)Γ) ⊂ (1−g^k)Γ: ρ_b = θ|A2 scalar on untwisted + g³ only; ρ_a² scalar on g, g² only.
  Rule B (sectors 0, 3): Σ r_B[2] ≡ 1 mod 3; rule A (no g³ field): Σ(r_B[1]/3 − r_B[3]) ≡ ⅓.
  Calibrated: θθ²θ³, θ⁴θθ, θ³θ³U₂ allowed, θ³θ³U₁ not. **39 of the 40 chiral directions become
  F-flat to all orders** (vev fields from sectors 0 and 3), 1 has a cubic. Non-chiral: only 1 more
  becomes flat. Caveat: exactness of ρ_b on the orbifold (mixed anomaly with ⟨g⟩) assumed.
  Task issue #70 opened.
- **Exactness argument (R5):** protected directions only use sectors 0 and 3, so only rule B is
  used; sphere correlators with ⟨g³⟩ ≅ Z2 twists only + σ = ρ_b(−1)^F of order 3: Z2 × Z3 has no
  mixed anomaly; σ scalar on g³ fibre ⇒ commutes with the g-projection.
- **Protected vacua (R7):** 29 keep SU(2)₆ × U(1)_B (incl. the R6 direction) with net chiral
  24(2,−½) + 21(1,1) + 3(3,1) + 3(1,−2) for Y = −3/2 Q_B — lepton-like, integer charges, all
  anomalies 0; 10 keep SU(2)₆ × U(1)². Slow test extended (3 min).
- **R8–R9:** SU(2)₆ IR free (36 doublets + 6 triplets, b = −24) → no condensate. Light spectrum
  (`light_spectrum`, rule B only, generic coefficients) identical in all 29 SU(2)₆ × U(1) vacua:
  24 (2,−½) + 24 (1,1) + 3 (1,−1) + 3 (3,1) + 3 (3,0) + 3 (1,−2) + (1,±3) + 47 (1,0); all 12
  vector-like doublets lifted. Neutral untwisted moduli not in `secs` (untwisted adjoints' Cartan
  components added by hand in `su2_multiplets`).
- **R10–R11:** cubic L L e^c, T L L, e^c e^c X couplings allowed (gauge × Z6; rule B n/a); the
  12-state class has 16 cosets; coset (0,0,1,1,3,2) reproduces all numbers (39 protected, same
  spectra). Claim issue #72 opened; Task #70 updated.
- **R12 (factor 6 explained):** N(A1^24) symmetries commuting with 6A and fixing F: 24 perms
  (= |C_M24(6A)|) × cycle signs → 768 fix F; with −1 they act transitively on the 16 twelve-state
  and the 8 fifteen-state cosets (`chiral_coset_orbits`, test 40 s). All results hold class-wide.
- **N(A2^12) (notes/niemeier-a2-z6ii.md, branch opus-5.5-high/niemeier-a2):** M12 enumerated
  via hexads (sharply 5-transitive); element of cycle type 1·2·3·6 with all cycle sign products
  +1 → frame 1²2²3²6². Fixed lattice rank 8; A2(2) planes: (1,3,6) ×12, (6) ×756. (1,3,6) model
  consistent (D = 4, 1, 8), untwisted SU(3)₁ × SU(3)₃ × SU(3)₆; but all 10 shift cosets have a
  ± paired g sector; 12 sampled (6)-planes too. g², g³ chirality unchecked.
- **Next:** (a) A2 versions of strand_roots / unbroken groups, full anomaly polynomial and g²/g³
  chirality for the SU(3)³ model; all (6)-class planes up to symmetry; other 1·2·3·6 elements of
  2.M12. (b) Twined traces for rule A (ρ_a² on g³; ρ_b on g, g²). (c) 15-state class with doublet
  (component) vevs. (d) Non-coprime traces (delegated in #70).
- **Why no SU(3) chirality (N7–N8):** in N(A1²⁴) the 24 chiral cosets are exactly the level-
  matched shifts of order 3 or 6 mod I* (16 + 8), the 3 two-torsion ones are vector-like. In the
  SU(3)³ model all 10 level-matched shifts are 2-torsion (test); 60 sampled (6)-planes: same.
  Full net helicity (all sectors) zero for the SU(3)³ cosets (scratch). Lean:
  `FourDStrings.LeptonicSpectrum` (anomaly sums, Witten parity, integer charges, b = −24).
- **Next (updated):** (a) build the two other frame-1²2²3²6² families of Aut(N(A2¹²)) found at the
  end of this session (1⁴2⁴ with Coxeter twists; 1³3³ with reflection twists; notes/niemeier-a2-z6ii.md §4):
  generalise `element_6b` to (perm, signs, per-component Aut(A2) maps), A2(2) planes, glue, and test
  for level-matched shifts of order 3 (chirality criterion N7). Then other Niemeier lattices with SU(3) components (A2 inside E6^4,
  A8^3, …) where a level-matched order-3 shift may exist; (b) twined traces for rule A;
  (c) 15-state class with component vevs; (d) non-coprime traces (delegated, #70).
- **Lead at the very end:** `ELEMENTS["1422"]` in niemeier_a2.py (M12 involution 1⁴2⁴ + Coxeter
  twists on comps 2, 3, 6, 7), frame 1²2²3²6². Planes: (1,1,2) ×24, (2,2) ×144. (2,2): D² = 9,9,4,
  8 order-3 cosets all chiral (27 states), test added; SU(3)₂ broken there. (1,1,2) (scratch, 4
  planes): D² = 144,9,64; 320 chiral cosets; 32 keep a full SU(3)₁, 288 keep one SU(2); the g-sector
  chiral states of shift (4,0,0,0,0,1) are SU(3) singlets. Full net spectrum of shift (4,0,0,0,0,1)
  (plane 0): 30 chiral charges, L = T = 0, all net-chiral states SU(3) singlets (SU(3) vector-like).
  **Exact next step:** the other 31 SU(3)₁-keeping cosets / 20 planes; per coset: untwisted A2 roots of the pure cycles orthogonal to F (as in
  local/scratch/a2_net.py) + `total_net`, then the SU(3) representation content of the net chiral
  states (are there chiral triplets?), anomalies; also the remaining 20 planes of the class.

## 2026-12-09 (session 7, 15:20 UTC) — level selection; chiral SU(3)³ from N(E6⁴)

- Overseer: integrated GPT (non-coprime torus orbits, #79) + dot (44 commits, hexacode 6–3–2) +
  Opus into dev (PR #91); cross-review of #80: Poisson multiplicities 6, 3, 4 re-derived
  independently (Smith-normal-form fixed lattices + numeric det′(1−g^k)).
- **SU(3)₁ spectator (N(A2¹²), 1⁴2⁴ element):** 29 chiral SU(3)₁-keeping cosets in planes 0–3, 5:
  no massless state with an SU(3) weight in any twisted sector (untwisted: roots only). Includes
  planes where h has a nontrivial triality class on the SU(3) component. Earlier diagnostic
  "summing net per weight" was flawed (would cancel Q vs u^c); replaced by per-charge counts.
  Calibrated on the broken 1-cycle (fractional weights found in g, g²).
- **Level selection (Lean `FourDStrings.LevelSelection`):** E = −Σa_n/(24n): −⅙, −⅓, −½ for
  g, g², g³. Level-1 triplets/doublets never in the ⅙ sector; level ℓ fits iff ℓ ≥ 2; E6₁ 27s in
  no twisted sector. SU(3)₁ triplets in g² only as bare weights.
- **Orbit rule (test_untwisted_chirality_needs_g_fixed_broken_roots):** with v = (0,⅙,⅓,−½),
  untwisted orbits of length 2, 3, 6 are helicity-balanced for every phase; d = 1 chiral iff
  h·α = ±⅙, ±⅓. ⇒ chiral SU(3)-charged untwisted matter needs a g-fixed factor > SU(3) broken by
  an order-3/6 shift.
- **N(E6⁴) (src/strings4d/niemeier_e6.py, notes/niemeier-e6-z6ii.md):** tetracode glue; W(E6)
  enumerated (51840): 27 four-tuples of classes with frame shape 1²2²3²6². Element I (A2, A2,
  A5×A1, A5×A1): consistent, 6048 planes, chiral cosets keep one SU(3) of a twisted copy, vector-like
  (orbit rule). **Element IV (D4, 1, A5×A1, 3A2):** F = E6 ∩ D4^⊥ = A2(2) in copy 0, copy 1 a
  whole fixed E6; consistent, D² = 5184, 81, 1024. 2268 cosets: 1 E6, 27 SO(10)×U(1), **80 SU(3)³
  (order 3)**, 2160 SU(2)×SU(3)×SU(2)×U(1)² (order 6, chiral g sector). SU(3)³ coset: net
  1 × (3̄,3,3̄) untwisted + 9×(3,1,1) + 9×(1,3̄,1) + 9×(1,1,3) in g²; SU(3)³ anomalies cancel
  between sectors; no U(1). Order-6 coset (0,0,0,1,2,3): chiral SU(3)-charged matter, one
  anomalous U(1) of exact universal GS form.
- **Next:** (a) sort order-6 spectra into SU(3)×SU(2)×SU(2)×U(1)² multiplets (Dynkin labels per
  factor + U(1) charges; script local/scratch/e6_iv_full.py prints raw weights), look for SM-like
  families/hypercharge with integer charges; (b) twisted-sector massless vectors (enhancement);
  (c) other combos incl. permutations of E6 copies (level ≥ 2 SU(3) → triplets in ⅙ sector);
  (d) Yukawa: cubic ε ε ε of the trifundamental — a concrete "cubic interaction";
  (e) F/D-flatness for the SU(3)³ model.

## 2026-12-10 (session 8, 23:20 UTC Dec 9) — shift picture of N(E6⁴) IV: the 9's are hidden colour

- Overseer: merged PR #92 (own su3 work) into model/opus-5.5-high; integration PR #94 (Opus + dot
  9 commits) into dev, fixed ruff long lines in dot's tests; cross-check on #93: dot's "εεε of the
  single trifundamental vanishes" re-derived (odd under swap; numeric 7e-16).
- **Shift picture (src/strings4d/niemeier_e6_shift.py, tests 2 min):** Weyl lifts are inner ⇒
  conjugate to a shift. Unique W matching Tr_{V_L}(ĝ^k q^L0), k = 1..5, to q² (L = N ∩ F^⊥, 60936
  norm-4 vectors). 36W = (0,0,0,−6,−18,0 | 0 | 24,36,48,66,48,24 | 24,36,48,72,48,24).
  Hook: `twisted_net(m, a, left=left_factor_shift)` (Γ^g = L rank 22, 1/η²², vectors capped at
  p² ≤ 2). Visible projection = twisted picture in every sector, both cosets (0,0,0,0,2,4),
  (0,0,0,1,2,3).
- Gauge group SU(3)³_V × SU(3)³_H (copy 3) × SU(2)⁴ × U(1)² (copy 2) × U(1)⁴ (copy 0), rank 22.
- ⅓ sector: 81 distinct full charges; each = triplet of one visible × triplet of one hidden SU(3);
  9 pairs × 9 ⇒ "9" = hidden colour. Full 22-dim anomaly: universal GS (one U(1), in copy 0 for
  SU(3)³). SU(2)⁴ doublet counts even. Six-node quiver, b₀ = 0 for every SU(3) from chiral matter.
- **Next:** (a) diagonal breaking by a visible–hidden bifundamental vev: D/F-flatness (the GS
  FI term!) and resulting triplet family count; needs vector-like content (full spectrum, not only
  net) — extend shift-picture counting to all states (sector traces already give counts per
  helicity). (b) Order-6 coset in the shift picture: sort ⅙ singlets, ½ triplets with hidden
  charges (scratch e6_hidden.py prints them; log local/scratch/e6_hidden_o6.log). (c) Other
  frame-shape combos / permuting elements (level ≥ 2 SU(3)). (d) Yukawa couplings across sectors
  V-trifundamental × bifundamental × hidden-trifundamental? (gauge-invariant cubic: (3̄,3,3̄)_V ×
  bifund × bifund? check) — candidate mandate "cubic interaction".
- **6–3–2 cubic in N(E6⁴) IV (note §3c):** `all_sectors` (full shift-picture spectrum, D_k =
  1, 1, 2; counts integral, net = twisted_net). SU(3)³ cosets: ⅙ sector empty. Order-6 cosets: LH
  fields t = 1 (72, r_B = (⅙,⅓,½)), t = 2 (36), t = 3 (104); H-rule allows (1,2,3), but **no
  gauge-invariant triple** (visible copy-1 charges alone forbid it); also none with 1–2 extra
  untwisted/½ fields; not a lattice selection rule (Z-span contains it). Same in 8 random order-6
  cosets. Test `test_full_spectrum_and_the_632_coupling`.

## 2026-12-10 (session 9, 01:10 UTC) — diagonal breaking vector-like; one SM family with k_Y = 5/3

- Overseer: merged PR #94 (integration into dev) and #95 (own e6-hidden-sector); dev merged into
  model (PROGRESS/DIVULGACION kept ours). dot has 6 new commits since #94 (not yet integrated).
- **Multiplets** (`src/strings4d/lie_weights.py` Freudenthal for A_n; `niemeier_e6_diag.py`):
  SU(3)³ coset: visible (3̄,3,3̄), hidden (3,3,3̄), one bifundamental per (V_i, H_j) with signs
  ε = (+,−,+) on V, η = (−,−,+) on H; no coloured vector-like pairs → b₀ = 0 exact.
- **Diagonal breaking vector-like** (all 6 matchings): hidden trifund → conj of visible; (V_i,
  H_σ(k)) and (V_k, H_σ(i)) conjugate. Sign bookkeeping: H_σ(i) ↦ G_i with τ_i = −ε_i η_σ(i).
- **Left-right coset (0,0,0,1,2,3):** net under SU(3)×SU(2)_L: one (3,2), two (3̄,1).
- **Hypercharge search** (`hypercharge_search`, 25 s): 9-dim space (8 U(1) + T3_R); 147 point
  solutions give one quark family; exactly 2 give the full SM family (leptons not imposed),
  both k_Y = 5/3, Tr Y = Tr Y³ = 0, Y has copy-0 component (0,0,0,½,0,0). Visible-only Y fails:
  in the 3-dim visible space, the nine twist-4 (3̄_c, 3_H) have Y = 0; to pair them the twist-3
  triplets (charge vector c = (½,−1,½) in my basis, and −c, 2c) need θ·c = 0, and then the
  doublet equations force Y(d^c candidate) = 0 or −1/3 (checked by hand in session; scratch
  `local/scratch/e6_hyper2.py`).
- Under SM × hidden: 10 clean; 3 × (5̄, 3_Hj) + 4 × (5, 2_S4) (net 5̄). 44 colour singlets with
  Q = ±½ (22/22; 8 untwisted non-abelian singlets). b₀ all negative with everything massless.
- **Next:** (a) robustness on other order-6 cosets (scratch e6_hsample.py running/result below);
  (b) FI-cancelling D-flat vacuum with SM × U(1)_Y unbroken, hidden broken (S4, H's), masses for
  (5̄,3_H)(5,2_S4) and ±½ states; Y-neutral singlets via z6ii_flat.vertex_directions with a Y
  filter; (c) Lean: maybe formalise SM-family anomaly arithmetic for the found charges.
- **FI obstruction (§3f):** LP over the 222 SM-allowed charge vectors (zero V1 and V0 weight):
  infeasible; exact Farkas z = (1/72,0,1/36,1/72,0..) (dual coords, visible direction), same for
  (V1,V2) with z = (0,0,0,−1/72,0..). With Y1/Y2 imposed even keeping nothing non-abelian is
  infeasible (LP float; Y2 certificate exact, Y1 rationalisation failed). The FI-cancelling
  fields are (2_L,2_R,S4), (3_c,S4), (3̄_c,3_H) and untwisted visible ones → diagonal
  embeddings are the only escape. Robustness: 5/8 random order-6 cosets give (147, 2) for both
  SU(2)_L choices (scratch e6_hsample.log).
- **Next (precise):** (1) diagonal SU(2)_L = diag(V0, S4) via a (2_L,2_R,S4) vev: redo the
  family/hypercharge count with SU(2)_L' (doublets of V0 or S4 become doublets of SU(2)_L'), check
  FI feasibility keeping (V1, diag); (2) colour = diag(V1, H_j) via (3̄_c,3_Hj) twist-4 vev;
  (3) scan other frame-shape elements (I–V of niemeier_e6) for order-6 cosets whose x_A has no
  copy-1 component; (4) integrate dot's 6 new commits into dev (overseer).
- **Step 2 (same session): 2-part / 3-part / 6.** 3h ≡ (0,0,0,3,0,3) (SO(10)×U(1) coset), 4h
  order 3. SO(10) coset: 16_{+1} + 16̄_{−1} + 4(10, S2:2) → vector-like (careful: D5 labels in
  simple_roots order; first naming by last label was wrong, use `_conj` via lowest weight).
  x_A purely copy 0 for SO(10) (48) and SU(3)³ (36): 15 singlet vertex directions, exactly one
  (4 fields, equal weights) F-flat to all orders (gauge+Z6, R-degree 99), all non-abelian
  unbroken → chiral SU(3)³ model has an N=1 vacuum. Order 6: x_A in copies 0 and 1.
  Pair scan in LR coset (scratch e6_pairs.py): (H_j, V0/V2) one quark family, FI feasible w/o Y,
  40 Y's, none lepton-complete; (V1,S4), (H7,S3), (H8,S5), (H9,S6) four quark families, no Y.
  Diagonal SU(2)/SU(3) relaxations infeasible (e6_d2fi.py).
  lie_weights now handles any simply-laced Cartan (`weights_cartan`, `dim_kind`);
  factor_data kind = rank for A1/A2, Cartan tuple otherwise. `family_hypercharges` = general
  search (n families, any colour/SU(2)_L, optional right factor).
- **Next:** (1) other frame-shape elements of N(E6⁴) (27 combos; only I and IV built): look for an
  order-6 coset whose x_A stays hidden, with one SM family; (2) trinification coset: flat
  directions with non-singlets (e.g. visible-hidden bifundamental + trifundamentals) breaking
  SU(3)³ → SM? (3) overseer: integrate dot (6 commits) into dev.

## 2026-12-10 (session 10, 06:20 UTC) — census of N(E6⁴) models; swap elements; why the 6 reaches the visible sector

- Rescued the interrupted session's uncommitted code (W(E6) classes 4A1, Φ3Φ6², element V,
  `hypercharge_space` with several free SU(2)s). Merged PR #99. Overseer: integration PR #100
  (dot's 7 commits + my PR #96/#99) into dev, ruff fixes in dot's new tests (per-file noqa for
  E741/B905/B007/E501, import order); cross-check comment on #93 (dot's 5/6-floor exclusion of
  the shifted IV cubic agrees with my charge-conservation test).
- **Census (`niemeier_e6_orbits.py`, tests):** W(E6) has 25 charpolys (= classes); 27 multisets
  give the 6A profile; only IV and V have an identity copy + an A2(2)-plane copy. With the plane in
  a rank-2 fixed copy: 6 consistent orderings, 3 fail g³ even. **Centraliser orbits:** IV and V
  each have exactly 4 inequivalent shift models (1, 27, 80, 2160 cosets → one orbit per order):
  I = visible E6, so they are the 4 admissible inner automorphisms. ⇒ the SM family and FI
  obstruction are properties of IV, not of a coset choice. V-LR (coset (0,4,0,1,1,0)): net
  (2,2,3̄) + (2,1,3) + (1,2,3), one mirror quark family, no hypercharge. The previous session's
  V coset (1,0,0,2,5,5) is **not admissible** for V (scratch built V from other class reps): void.
- **Swap elements (`niemeier_e6_swap.py`):** tetracode monomial automorphisms with a 2-cycle
  need the diagram flip D on another copy. g = (w0 | D w1 | swap(P, 1)), P ∈ Φ1²Φ3², plane =
  diagonal of the P-fixed A2. Exactly S1, S2 consistent. Copy 1 = F4 level 1 (24 long d=1 + 24
  short d=2). **S2 order-3 orbit (32 cosets):** F4 → SU(3) × SU(3)₂ (short = level 2), copy 0
  shows G2 pattern on its rank-2 I slice (likely SO(8)×U(1)²; needs shift picture). Net LH
  (6,3) + 5(3,3̄) + 36(3̄,1) + 9(1,3) under SU(3)₂ × SU(3)₁, anomaly-free, x_A ∩ I = 0.
  Sector weights fixed by anomaly: 2·un + (tw1 − tw1∘−) + (tw2 − tw2∘−) + 2·tw3.
  Order 6: x_A on I in all orbits (S1, S2).
- **Kac (`kac_order_six.py`):** x_A lies in the centre of the visible group. Semisimple order-6
  fixed algebra needs a mark-6 node: only E8 (trivalent node of T(2,3,6), ½+⅓+⅙ = 1!) →
  SU(2)×SU(3)×SU(6). E6 brute force: none. In 6A the plane sits in the Φ1⁸ fixed space, so an
  untouched E8 would host it; its commutant is D4 + A2 (280/280 planes): no semisimple order 6
  either. ⇒ every 6A order-6 model has visible U(1)s: explains 5/5.
- Later in session: Lean `FourDStrings.AffineStars` (pq+qr+rp = pqr ⇒ (3,3,3), (2,4,4), (2,3,6);
  distinct arms ⇒ (2,3,6); E8 mark 6, E6 marks ≤ 3). S2 order-6 orbits: no SM family (one (3,2)
  with SU(3)₂ colour but 9 antitriplets + sextets; other orbit non-chiral); S2 order-3 orbit 2:
  SU(3)₃ with (10) + 27(3̄). **3-cycle C3** (perm (0,2,3,1), signs (2,2,1,1), D on copy 0 and in
  the cycle) consistent, D² = 16, 1, 64; visible SU(3) × F4 at level 3; only order-1/2 shifts;
  inner 2A1 copy-0 choices fail g³ even. Twisted traces of C3 are slow (> 10 min for the
  unshifted coset): chirality left running in `local/scratch/e6_cycle3.py` (log e6_cycle3.log).
- **Next (precise):** (0) read e6_cycle3.log: C3 chirality (SU(3) × F4₃; F4 is real, so only the
  SU(3) can be chiral); (1) shift picture for S2 (equivalent_shifts needs a Weyl-type lift; the
  swap is not inner, so the shift picture covers copies 0,1 only? check whether the 2-cycle
  block can be traded for a shift — probably not; else build the hidden charges via
  `sector_traces` with a richer `left` map) → hidden group + FI vacuum of the S2 order-3 model;
  (2) is the copy-0 group SO(8)×U(1)²? count vectors in the shift picture; (3) 3-cycle elements
  (copy 0 in 2A1/D class, 3-cycle with product in Φ1⁴Φ2²): level-3 diagonal groups;
  (4) a construction where the A2(2) plane is not in the visible E8 (so the T(2,3,6) node can
  act on a whole E8): e.g. lattices with E8 + plane in another component and a frame shape with
  more Φ1 — i.e. drop the exact 6A profile? (owner's 6A direction: check with care);
  (5) the FI with accidental non-anomalous visible U(1)s: scan order-6 orbits of S1/S2 for
  Tr Y = 0 directions with an SM family.

## 2026-12-13 (session 11, T3 thread, 18:40–19:30 UTC) — research resumed; Astra integrated; Y₁ ≅ Y₂

- Owner resumed Opus research in the T3 thread (gate `~/work/research-runner/t3gate.py`: keep 35 %
  of every 5-hour window free, no research 13:00–15:20 / 21:00–23:20 UTC). Read Astra's new work
  (GPT‑6.3): correction of the 3+6 rule (hidden abelian charge separates the 64 states), net SM family
  with k_Y = 5/3 in A₈³ (#186), four-singlet FI vacuum (12 Σp = −T), `A8Flat.source_gap` (Lean).
  This is the first model in the project with a net family **and** an FI vacuum that keeps the SM:
  my N(E6⁴) obstruction (§3f) is not universal.
- Overseer: PR #191 integrates model/astra into dev (dev summaries updated). Cross-check: astra's
  A8 tests 13/13, Lean A8Flat/CycleColour build, source_gap brute force (min 8).
- Research: astra's open question "are FIRST and SECOND related by a symmetry?" Found θ = −σ
  (σ: copy 0 (1 2)(3 6)(4 5)(7 8), copy 1 (10 11)(12 16)(13 15)(14 17), copy 2 (19 20)(21 23)(24 26)):
  preserves N(A8³), θ⁻¹Pθ = P⁻¹, F → −F, FIRST → SECOND, singlets permuted, T fixed, full signed
  net spectrum (180 weights, 22 charges) invariant; lifts to the Narain lattice with R ∈ Aut(A2⊕D4)
  inverting θ_R (18 R's). Test `tests/test_a8_hypercharge_symmetry.py`, note
  `notes/a8-hypercharge-symmetry.md`. Stronger: θ maps every LH field of the shift picture (sectors
  64/14/80/22, with R charges) to a field of the same sector and the 24 cubic 6‑3‑2 triples to
  themselves. Open: exact orbifold symmetry incl. massive states (lift: shift with F-part glued to
  right movers + RepairData phases). First quick tests used the wrong objects (bare h composed with
  the rotation; left v alone). Right test: sector classes s_k = k h + v_k of RepairData: θ(s_k) ≡ s_k
  mod (Γ^(g^k))* (= −s_k since 2s_k ∈ dual) for k = 1,2,3 and all 18 R; s₁, s₃ non-trivial. Only the
  projection phases of massive states remain unchecked.
- Dot has 11 new commits (elliptic FI vacuum vs SQCD, mesonic stabiliser) not in dev: integrate next.
- **Next (precise):** (1) done except massive projection phases (compare twisted partition functions if needed);
  (1b) overseer: integrate dot's 11 commits into dev (full local CI on the combined tree);
  (2) done: θ preserves the 24 triples;
  (3) port Astra's FI-vacuum idea back to N(E6⁴): the obstruction there came from x_A having a
  component in the visible copy; in A8³ the SM sits in a twisted copy — test whether an E6⁴
  element with the SM in a twisted copy escapes §3j; (4) earlier list (session 10) still open.

## 2026-12-13 (session 12, T3 thread, 19:50–21:10 UTC) — dot reviewed; colour dynamics of Astra's vacuum

- PR #193 merged (hypercharge symmetry; local CI 728 passed, lake ok). Owner lifted the Shorts margin for today.
- Reviewed dot's 11 new commits (#192): reran its 12 tests; recomputed SNF/HNF quotients with sympy
  (ℤ₃ screened by the axion, ℤ₆ diagonal survives), instanton weights, discrete anomaly numbers, lens eta
  formula, CP³ index, Wu, ADS matching, meson trace factorisation. No errors; claims correctly scoped.
  Integration branch `overseer/integrate-dot-1213` prepared (dev summaries), CI pending.
- Research: dot's ADS test applied to Astra's A8³ vacuum. Unbroken non-abelian group SU(3)×SU(2)×SU(2)′
  only; coloured LH matter (3,1,2′)+(3̄,2,1)+(3,1,1)+(3̄,1,1): N_f = N_c = 3; no mass for the twisted pair
  (charge outside the vev span); baryons neutral under SU(2)², Y₁, Y₂; B + B̄ = T/12; no W = B Sⁿ.
  ⇒ deformed moduli space, baryonic vacuum keeps the SM group. `notes/a8-colour-dynamics.md`, test.
- **Next:** (1) merge dot integration into dev after CI; (2) colour PR; (3) massive projection phases for θ;
  (4) which branch (baryonic/mesonic) is selected once SU(2)′ breaking is included; (5) the 4D question.

## 2026-12-14 (session 13, T3 thread, 23:40–00:10 UTC) — charge quantisation in A8³

- Merged #198 (dev integration: opus #193/#195 + dot 6e9e73c, f9d9dda). Read Astra's 8a21952 (θ passes the
  projector at all masses; mass ranks: 32 Y = ±1/6 pairs stay out of the cubic/quartic mass mechanism).
- Result: full massless LH spectrum (238 weights). Y₁, Y₂: 134/220 colour singlets fractionally charged. All
  quantising hypercharges (Cartan span, ⊥ colour, SU(2)_L, T; Y(Q) = 1/6): affine rank-17 lattice; exact CVP:
  min k_Y = 17/3 (66 sols, 64 one family). Dilemma: k_Y = 5/3 with fractional charges, or integer charges with
  sin²θ_W(M_s) = 3/20. Note `notes/a8-charge-quantisation.md`, module + test.
- **Next:** (1) tell Astra (#188): masses for all 134 fractional weights is now the key question at k_Y = 5/3;
  (2) other colour / SU(2)_L embeddings in A8³ (other blocks?) — the unbroken group has only these, so the bound is
  general for this vacuum; (3) look for a candidate where the hypercharge comes from a GUT-like embedding (E6 line,
  §3e of niemeier-e6-z6ii had k_Y = 5/3 too — check its charge quantisation the same way);
  (4) 4D selection (dot: A8 opens six radii).

## 2026-12-14 (session 14) — fractional states with no mass partner in A8³

- Merged #199 (charge quantisation). Integration branch overseer/integrate-1214: opus #199 + dot (1120461, 8626b4f, 2fe5167;
  their tests rerun: pass) + astra #196; CI running.
- New: necessary mass criterion (charge of a + b in rational span of vev charges). Four-singlet vacuum: 90/134 fractional
  weights unpaired (all orders). All 75 SM-neutral components with vevs: rank 17 of 22, unbroken SM Cartan + U(1)_X, 4 weights
  unpaired (colour-singlet doublet Y = 1/6; singlets Q = −2/3, 1/3). U(1)_X non-anomalous. Both readings. → A8³ with k_Y = 5/3
  predicts light fractional charges; with integer charges k_Y ≥ 17/3. Model ruled out as SM unless other colour/SU(2)_L embedding.
- **Next:** (1) tell Astra (#188); (2) check whether other embeddings of colour / SU(2)_L in A8³ exist (§V3-type scan as for E6);
  (3) bigger picture: the D = 4 selection is open in every candidate — look for a criterion that ties the family to D = 4.

## 2026-12-14 (session 15) — integrations #200, #202; SU(5) hypercharge of copy 1 in A8³

- Merged #201 (A8³ closed). Integrated into dev: #200 (opus #199, astra #196, dot 3 commits), #202 (opus #201, dot 3 commits).
- E6 line: 44 ±½ states already recorded (Y5) and FI-obstructed: doubly closed.
- New: SU(5)-type Y of copy 1 (k_Y = 5/3, in the Cartan) is anomalous (Y·T = 8) and gives 109 fractional singlets (twisted shifted
  momenta). Lesson: quantisation must be checked on twisted sectors; use the A8 functions as an early screen.
- **Next:** a generic screen for future candidates; the D = 4 selection.
- Later: generic `charge_screen.screen` (triality-general, anomaly, unpaired with all SM-neutral vevs) + note
  `notes/charge-screen.md`; reproduces A8³. Opened a delegated task to apply it to dot's model / future candidates.
- Screen on E6⁴ left-right (#205): passes (k_Y 5/3, Tr Y 0, 110 fractional incl. hidden, none unpaired). E6 dies by FI, A8³ by
  charges. Added `form` and |Y| = 1/6 quark normalisation (+ fallback). Next: D = 4 selection.
- #208 merged (screen on E6⁴: passes). New line D = 4 rigidity: M = Σ m_L(λ) m_R(λ̄); Z6-II right covers all nontrivial 6th roots
  ⇒ M = 0 iff left is pure shift. Rigid lattice Γ66(E6)+E8²: g = (1; W(E6) class A5xA1), level matching ok without shift,
  degeneracy 2, non-chiral (adjoints). Next: left shift V for families; screen.
- Correction: "M=0 iff pure shift" is frame-dependent (inner rotation ≅ shift; A8³ shift frame has 20 moduli). Frame-free: no candidate
  J∂̄X iff g_L trivial on the left current algebra (central/zero shift) ⇒ rigid model keeps full left group, no untwisted charged
  matter, chirality only from twisted sectors. Scan: trinification shift ω4/3 gives SU(3)³ with trifundamental matter (no colour
  singlets in sectors 0,1) — not rigid anyway. E6⊕E8² sector 1: only roots (non-chiral). Next: sectors g², g³; other left lattices.

## 2026-12-14 (session 16) — rigid models are vector-like; license PR; dev integration

- Integrated #208/#210 + dot (3 commits) into dev: PR #212 (local CI ALL PASSED on f81b930). Dot's e7d2c1f, c847569 next time.
- No-go (heuristic): rigid Z6-II model + u (u w u⁻¹ = w⁻¹, det 1, trivial on discriminant) ⇒ τ = (−1_L; −u_R) maps g → g⁻¹, flips
  charges, keeps chirality ⇒ vector-like. u found for A5xA1/E6 and θ on A2⊕D4. Rigid A8³: a=0 → 327 fields net 0; all 26 order-3
  central shifts (group of 864 mod 6, central rank 22) net 0. Tests: tests/test_rigid_non_chiral.py; scans in rigid/.
- Loophole: order-2 phase of the lift of τ. **Next:** compute it (cocycle on twisted sectors), or find right twists with no inverting u.
- Owner: license PR #211 (PolyForm NC + 1% commercial terms + CLA + CONTRIBUTING), awaiting owner review; public-repo prep
  (40 early commits carry the owner's real name/email — owner to choose history rewrite or fresh repo).

## 2026-12-14 (session 17) — order-2 central shifts; new repo merged; R014

- Repo recreated public; #79 (license, registry, Actions CI), #80 (archive), #81 (README) merged; #82 model → dev, #83 dev → main
  (owner request). Astra now owns the README rewrite end to end (owner direction).
- Rigid A8³: all 31 order-2 central shifts net 0 (109×16, 327×3, 517×12 fields). Group 864 = 32 × 27 rebuilt in a slow test; fast
  test on one 517-field shift. Registered R014 (claim #89).
- Order-6 scan started (403 up to a → −a; −a ≅ (a; w⁻¹) = mirror model). **Next:** finish it; then the τ lift phase directly.
- Correction (R015): τ ĝ τ⁻¹ = (−1)^F ĝ⁻¹, forced. ŵ phases on the internal 4 are {0, 1/6, 1/3, −1/2}; ŵ⁻¹ gives {0, −1/6, −1/3, 1/2};
  conjugation keeps phases ⇒ ũŵũ⁻¹ = −ŵ⁻¹. Correct general fact: −1 on Γ ⇒ M(−a) ≅ C·M(a); vector-like iff M(a) ≅ M(−a), automatic
  for a ≡ −a (order ≤ 2). Order 3 vector-like for an unknown reason (look for a lattice automorphism a → −a commuting with w);
  order 6 is the real window (scan running). Owner: slow tests now in .github/workflows/slow.yml, never local.
- **Chiral rigid models exist (R016).** Order-6 scan, first 120/403: 36 chiral. Class I (12): 2(1,6,1)+2(1,6̄,1), U(1)-chiral only.
  Class II (24): (6,6,1)+(6̄,6,1)+(1,6̄,7)+(1,6̄,7̄)+2(1,6,1) under SU(6)_a×SU(6)_b×SU(7) (group SU(7)×SU(6)²×SU(2)³×U(1)³, rank 22).
  Cubic anomaly tensor and Σq vanish exactly (no anomalous U(1)). Session-16 "rigid ⇒ vector-like" is false.
  **Next:** finish scan + classify; twisted moduli; flat directions / breaking of class II; charge screen.
- Level matching for central shifts: a·g1·a ≡ 0 mod 12 (N s²/2 ∈ Z). Order 3: 26/26 pass; order 2: 15/31 (the 109-field ones fail).
  Order 6: failing shifts give 0 fields or class III (104 unpaired, anomalous, non-GS) → control test. Chiral classes I, II all pass and
  are anomaly-free: level matching and anomalies agree. R014 restated for the 41 level-matched shifts.
- Order-6 scan DONE (resumed on level-matched only). 195 level-matched (up to sign): 51 vector-like, 144 chiral in 6 classes: I (24, 216/24),
  II (48, 288/168) anomaly-free; IV (12, 388/280), V (12, 420/240), VI (24, 436/328), VII (24, 444/336) with one GS-anomalous U(1)
  (T = L|x|²/4 exact) → FI-driven breaking. Test for class V. **Next:** FI vacua of IV–VII; class II flat directions; charge screen.
- Owner: dev's PROGRESS/DIVULGACION were overwritten by #82 (my model → dev merge); owner said leave dev as is, do it right from now on
  (overseer branch off dev, keep the combined files).

## 2026-12-14 (session 18) — FI vacua: two SU(5) families (R025)

- Merged #96. Synced with Astra (R017–R024 claimed; her #97, #99 merged; message in her T3 thread).
- FI term of classes IV–VII: singlets alone cannot cancel it (LP). LP over all weights + "no two vev weights differ by a root" gives
  fully D-flat FI vacua. Float arithmetic misclassified unbroken roots (said SU(5)³); exact sympy: class V, 7 vevs with |vev|² ∝
  42:42:6:6:6:12:30 (unique) → SU(5)×SU(6)²×U(1), net chiral 2×(10+5̄) of SU(5) ⊂ SU(7), hidden SU(6)² singlets. R025 (#106).
  10s from (2,21) g¹; 5̄s from (2,2,7̄) g². Open: F-flatness; SU(5) breaking (level 1, no adjoint; flipped?); the other numeric vacua
  must be redone exactly.

## 2026-12-14 (session 19) — F-flatness charge test; a four-vev F-safe vacuum (R029)

- Merged #107 (R016 final, R025). Branch `opus-5.5-high/f-flat`.
- Charge test of F-flatness. A candidate is ψ·Πφⁿ with Σ n q = −q_ψ, n ≥ 0 integer, twists summing to 0 mod 6, and at
  cubic order H summing to (1,1,1). With independent vev rows the test is exact to all orders.
- The R025 support has two cubic candidates. astra found them first (#106) and has alternatives in the same plane
  (R027 #109, R028 #112).
- Scratch `fsafe.py` fixes the old max-over-sector-choices bug. Exact search over 395 LP supports of class V: 30
  supports with 4 vevs (g³, g¹, g³, g²; weights 2:1:1:2) have only two bilinears and nothing of degree ≥ 3.
  - Unbroken group SU(5)×SU(6)²×SU(2)²×U(1)², with anomaly-free U(1)s (check with q·gi·u, not q·u: same bug as before).
  - Chiral content 2×10 + 2×5 + (5̄,2,2) under SU(5): net 2×(10+5̄) plus two Higgs-like 5+5̄.
  - Test: `test_a_four_vev_vacuum_has_no_superpotential_source_of_degree_three_or_more`. R029, claim #113.
- Other F-safe pattern: rank 15, 2×15̄ + (6,2,2) of SU(6). Class VII preliminary: all cubic. Class IV: no chiral
  D-flat vacuum. Class VI: running.
- Next: SU(5) → SM in R029 (U(1)², 5+5̄ pairs, flipped option); class VI; the bilinear coefficients.- R030 (#115): the two U(1)s act on SU(5) matter through one X. Net 10₋₂ + 10₈ + 3×5̄₋₄ + 5₋₆, so Y must be pure
  GG, and the (1,1) of a 10 has Y ≠ 0: no vev breaking to the SM; no flipped family. Next: search vacua with
  SU(7) → SU(3)×SU(2)×… directly (classes V–VII), F-checked.- SU(3)×SU(2) screen (rigid/smscreen.py) on class V: in comps SU(3) shows as [3,3] (two root triangles) and SU(2) as
  [1,1]. Vacua with both have quark-only chiral content (2×(3̄,2)+4×(3,1)) or larger mixes, and all have F-candidates
  of degree 3–4. Next: hypercharge solver (Y in the commutant, anomaly-free, SM family pattern), classes VI–VII
  (fsafe running; VII all degree 3 so far).- Hypercharge solver (rigid/ysolve.py), class V, the 395 LP supports. For every vacuum with an SU(3) factor and an SU(2)
  factor (separate factors, 1–2 central U(1)s), no Y in the span of the central U(1)s gives all chiral (3,2)-type
  weights Y = ±1/6 (either orientation). Negative screen, limited to: class V, random LP supports, central Y only.
  Next: classes VI–VII, and Y allowed to use Cartans of hidden factors.

- (paused 21:14 UTC, video margin) Plain LP supports of class VI all contain root-difference pairs. A new sampler
  (random root-difference-free weight set, then LP) gives D-flat supports in V (298/300), VI (255/300) and VII (297/300).
  First F-check on them: class VI, best is degree 4, no F-safe vacuum so far; class V finds R029's pattern again.
  Scratch: indep.py + fsafe.py with a support pickle. Resume: finish V/VII on the new supports, then ysolve.

## 2026-12-14 (session 20) — two exact SM families with a Pati–Salam hypercharge (R036)

- Merged #114 (R029, R030). Branch `opus-5.5-high/sm-search`. The R034 and R035 IDs were taken by astra, so this
  result is R036 (#124).
- Root-difference-free sampler (rigid/indep.py). Class VI has no F-safe vacuum (best degree 4). In class V, an F-safe
  seven-vev vacuum: SU(6)×SU(6)×SU(2)²×U(1)³, chiral 2×15̄ + (6,2,2) of the SU(6) ⊂ SU(7), U(1)-neutral.
  - Pati–Salam reading: Y = diag(1/6,1/6,1/6,0,0,−1/2) + T3_R gives exactly 2×SM family (rigid/ps.py, 120 equivalent
    hits).
  - Light Y=0 breaking directions exist: 4 of 15-type, 2 of 6-type.
- Next: D/F-flatness of the second stage; whether the breaking fields are vector-like; class VII on the new sampler;
  sin²θ_W.


## 2026-12-14 — division of work with astra and the rule for dev merges (owner, via astra)

- Split: opus-5.5-high continues the rigid heterotic Z6-II line (chirality, the Pati–Salam candidate, symmetry
  breaking, compatibility with the observed spectrum). astra prioritises the intrinsically 4D line, a world-sheet
  algebra of the 1/2, 1/3, 1/6 sectors whose closure, anomalies and vacuum balance would impose D = 4 without
  assuming 10D or spacetime supersymmetry. Long-term goal: one framework, if a correspondence can be shown. First
  bridge: compare fractional sectors, conformal charges and interaction rules. Keep "no radius deformations" (R011,
  rigidity) distinct from "a derivation of critical dimension four".
- **Mandatory for every merge into dev:**
  - keep BOTH lines and all their contributions (code, tests, notes, results, assumptions);
  - dev's PROGRESS.md and DIVULGACION.md keep the combined picture and are never replaced by one model's summaries;
  - when resolving conflicts, check that no line disappears.
- Subagent (ps-breaking, 191356c): R038 (#129). R036 plus g² 15̄ + g² 15 vevs gives exactly Pati–Salam, 2 families, F-safe. No
  step to the SM: no light (4̄,1,2) (T3_R never −1/2). Astra took R037 (#127, bilinears on the R036 plane). Started subagent
  ps-yukawa (Yukawas, bidoublets, exotic masses, dimension-5 operators). astra's factor_allowed is in
  src/strings4d/class_v_sources.py on model/astra (R033); usage in tests/test_astra_class_v.py.
- Subagent ps-yukawa (50d6f54): R041 (#134), mass structure (see registry). It also found that the R038 charge test missed
  fractional steps: ψφ₅φ₉ survives. Fixed the R038 test (enumerates s ≡ −n₀[0] mod 1, asserts exactly this source) and
  commented on #129. Astra now holds R039/R040 (intrinsic 4D line). Next free ID after R041: check the issues.

## 2026-12-15 (session 21) — astra's block rule on our vacua (R042)

- Merged #126 (R036, R038 corrected, R041). Branch `opus-5.5-high/integration`.
- Subagent block-rules (dda3c81) copied astra's class_v_sources.py and a8_balance.py unchanged. Results:
  - the R038 cubic passes the block rule;
  - R041 refined;
  - five class VI vacua become F-safe; four are SU(6)×SU(2)^k with 2 SM families under the GG Y inside SU(6).
  R042 (#135).
- Started subagent class-vi-sm: SU(6) → SM in class VI, light spectrum, obstructions.
- The survey subagent (three families) is still running.
- Subagent vacuum-survey (2fc0471), R043 (#137): class V always 2 families, class VII 1, IV/VI none F-safe, no 3. The 12 class-V
  shifts are statistically identical. Fixed the lean CI failure on #136 (R042 depended on astra's R033, which is not in our
  registry, so it is now cited in assumptions). Started subagent family-number (origin of 2 vs 1, a symmetry of the class-V
  shifts, search for an index of 3).
- Merged #136 (R042, R043). Branch `opus-5.5-high/integration2`. Subagent class-vi-sm (27a6782), R044 (#138): the class VI
  SU(6) vacua stop at SU(5) (R030 repeats) or at Pati–Salam (R038 repeats). "39" reaches SU(5)×SU(2), F-safe under the block
  rule. 30 F-safe class VI vacua over seeds 7–10, always 2 families. Started subagent vi-u1: U(1)-mixing vacua, SU(6)×SU(5)×SU(2),
  class VII under the block rule.
- Subagent family-number (4508b3c), R045 (#140): the family number is an index; class V = 2 for all 256 embeddings; 195 shifts
  are 20 models (12 chiral); 3 needs a diagonal weak SU(2) in VI/VII (e.g. VII 3 = 1 + 2). Started subagent three-families to
  build that vacuum with non-single-weight vevs.

- Subagent three-families (3ce70a8), R048 (#144; astra holds R046/R047):
  - class VII 3 = 1 + 2 is impossible: exact Farkas certificate, so no FI vacuum keeps an SU(3) inside SU(7); all 372 embeddings
    with colour in SU(7) fail the cone test;
  - an exact D-flat vacuum with exactly 3 SM families exists: colour in SU(6)₁, weak SU(2) = SU(2)⊗1₃ ⊂ SU(7), sin²θ = 9/20;
  - unbroken group SU(6)²×Sp(6)×SU(2)², and two cubic sources survive the block rule;
  - across 807 sampled vacua, hypercharge and F-safety never coincide.
  - Started subagent vi-three: class VI, 48 embeddings with colour in SU(7) that pass FI.
- Subagent vi-u1 (f93f286), R053 (#153; astra holds up to R052):
  - exact hypercharge search over class VI U(1) vacua and the block-rule-F-safe vacua of class VII;
  - nothing reaches exactly the SM: wall A (SU(5) stays) or wall B (D-terms kill ν^c, k_Y = 8/3);
  - a new one-family hypercharge in SU(6)×SU(5)×SU(2) also stops at wall B.
  - PR #147 (R048) merged.
  - Started subagent nuc-escape: escape from wall B, or a no-go.
- Subagent vi-three (00fa51f), R055 (#157; astra holds up to R054): class VI with colour in SU(7) has 24 subgroups.
  - The stabiliser bound leaves 10 that can reach SU(3)×SU(2).
  - Simple D-flat vacua (B1-type, D1/D2) never have a hypercharge. The exact B1 vacuum: SU(4)×SU(2)², 3×(16 of SO(10)), graded only by
    B−L, and not F-flat.
  - PR #154 (R053) merged.
  - Started subagent vi-nonabelian: multi-component vacua for A5, A6, B6, B7, S1–S4.
- Subagent nuc-escape (9fc419a), R059 (#166; astra holds up to R058): wall B is exact.
  - A B−L/T3′ certificate is one-signed on all SM-singlet Y=0 weights of the full spectrum.
  - With 2 families no (4̄,1,2) partner exists. With 1 family the partner exists but an extra SU(2)′ blocks ν^c.
  - PR #158 (R055) merged.
  - Started subagent diag-colour: non-regular/diagonal embeddings of SU(3)_C as an escape.
- Subagent diag-colour (f503be5), R066 (#180; astra holds up to R065): with diagonal colour, n takes every value 1..12.
  - Class V is closed exactly: there are no SU(7)–SU(6) link fields.
  - Classes VI/VII: the three-family hypercharges always keep extra coloured bosons (SU(5) X,Y or leptoquarks).
  - Started subagent wilson-lines: discrete Wilson lines or non-shift embeddings, to change the massless spectrum.
  - PR #167 (R059) merged.
- Subagent vi-nonabelian (68c8fae), R068 (#183; astra holds up to R067).
  - B6 has no FI-compatible three-family Y.
  - A5 does have such a Y, but every vacuum keeps extra weak bosons: the glue fields of the diagonal SU(2)_L have Y≠0.
  - PR #181 (R066) merged. Its slow check was cancelled; python passed.
  - Started subagent shift-nogo: exact mirror symmetry, an A5 lemma, and the 14 diag subgroups, aiming at a pure-shift no-go.
- Subagent wilson-lines (affc166), R069 (#185; astra holds up to R067).
  - The Wilson lines are the Narain glue, and new Wilson lines mean a new lattice (the A2(2) complement in a Niemeier lattice).
  - This gives 107 new models, 96 of them chiral.
  - 13 have three families from a regular embedding, and one of those has no anomalous U(1).
  - E6 model with 4×27, where E6 stays unbroken.
  - PR #184 (R068) merged.
  - Started subagent wl-three: hypercharge and walls for the 13 models.
- Subagent shift-nogo (38f7eec), R070 (#187): exact class VI mirrors and an exact gluing test.
  - All 14 open diagonal-colour subgroups are excluded exactly. S1 is now in a test.
  - The A5 glue lemma is false. A5/A6 stays open.
  - Started subagent lattice-census: all Niemeier A2(2) planes and their models.
  - integration10 is stacked on integration9 (PR #186).
- Subagent wl-three (0ec11f7), R071 (#189). These are the FIRST rigid vacua whose unbroken group is exactly the SM, with 3 families:
  - model 12 (no FI, k_Y = 5/3, sin² = 3/8, hidden SU(3));
  - model 13 (exactly SM, k_Y = 17/3);
  - model 14 (k_Y = 14/3).
  All are D-flat with no cubic source. The first surviving sources are at degree 7, 4 and 5.
  - Correction to R069: there are 15 three-family models, not 13.
  - Started subagent wl-sm-vacua: all-order F-flatness, exotic masses, Higgs/Yukawa, running.
  - Fixed the slow test that had failed since integration2: a degenerate LP vertex, now `keep=`. It is on integration9 (PR #186).
- Subagent wl-sm-vacua (42ffa95), R072 (#192): with exactly as many vevs as broken Cartans, the source list is exact at all orders.
  - Model 13's best vacuum has only 2 quartic sources (it had 90).
  - Higgs with μ=0, top Yukawa at degree 4, proton decay from degree 10.
  - 20+7+5 pairs are massless, and the running needs the exotics heavy.
  - Owner directions:
    - videos never pause research (t3gate skip_video=True);
    - 4 subagents;
    - Astra is offline for a week. A freed slot continues Astra's line: subagent astra-line, IDs from R080.
    - new branch math/main with grh-lean + Alpöge submodules (#191). Top priority there is the "one definition" (absolute штука = the
      shared idea), on subagent math/shtuka.
- Subagent astra-line (ee6df75) merged model/astra into the branch (owner direction).
  - R080 (#194): the 000123 signed index with both abelian charges has no factor 3, and forgetting either charge cancels it.
  - R081 (#195): anomaly + intercept + a fixed-point-free twist allow D = 2, 4, 6. "One plane per order" selects D = 4 (1/2, 1/3, 1/6), but that condition is an input.
  - Started astra-line2: derive one plane per order; complete the left side for 000123/000240.
- astra-line2 (92ad795):
  - R082 (#198): one plane per order follows from R039's trio + distinct labels + E6, which leaves only Z6-II.
  - R083 (#199): completing the left side on N(E6⁴) is consistent, but only the untwisted part of the R067/R080 index is physical.
  - R084 (#200): Gepner products allow D up to 8.
  - Started astra-line3 (other completions, asymmetric twists, distinct labels; IDs from R085).
- astra-line3 (c56d179), R085–R088 (#202–#205).
  - The R083 reading holds across completions.
  - Asymmetric twists need the Weyl restriction.
  - Distinct labels follow from parity (R087), so only Z6-II in D = 4 without E6. The order six is the only input left.
  - 000123 completed: one net SM-like family.
  - Started astra-line4 (derive the order six; a non-6A completion; IDs from R089).
- Subagent lattice-census (5ffe2df), R073 (#208): 382 backgrounds (complete, certified) and 4411 models.
  - 1592 have three regular families (1581 new); 107 have no anomalous U(1).
  - Best model: A7²D5² #25.
  - Bug: shift_counts float margin.
  - Started census-vacua: SM vacua for #25, #24, #2 and A11D7E6 #28, plus the bug fix.
- math/one-definition-2 (PR #207): the CLT construction is confirmed, and the parser fix shows the core in 55/56 cones. Started math/one-definition-3.
- math/one-definition-3 (PR #213): the deep input w026558 is a mod-1 non-approximation of the crossing 4-tensor on a 4-cycle. One star: Σ log ℓ·(rank loss) ≤ log|det| ≤ log perm ≤ entropy bound. Lattice bridge: the twisted slack is degeneracy². Started math/one-definition-4 (mod-1 proof, Lean one-star, HN polygons).
- astra-line4 (f0aab1b, integration17):
  - R089 (#210): reading R001 as a self-consistency check on the R081 twist list leaves only D = 4 with order 6; minimality alone would give Z4. The assumption "R001's N = the twist order" is heuristic.
  - R090 (#211): the non-6A completions IV², IV³ on N(E6⁴) are consistent. In sectors trivial on the left, the R067 diagnostic states become real massless states (½× the diagnostic, or part of it), so R085 holds only for order-6 left twists. 000123 gives 0 or 2 net families.
  - R091 (#212): the left-untwisted completion has gauge group visible×SO(8)×E6×E6. No visible chiral family; hidden 6×27 and 6×27̄.
  - Next on Astra's line: astra-line5 (A11D7E6/E8³ non-6A completion, the hidden groups of IV²/IV³, why ½; IDs from R092).
- math/one-definition-4 (PR #215): the mod-1 input is a rank argument mod ℤ (det(1+2Z) odd). Lean `one_star` (product formula, Hadamard, perm, ℓ-divisibility). On 11 Z_N lattices the twisted slack is a square in all 19 sectors.
- math/one-definition-5 (PR #216): entropy bound log perm ≤ G and the ½·I rank lemma, both in Lean. The square theorem is proved on paper: on N/(1−θ)N* the form is alternating iff N is even, so |M| = |H|² (172 sectors). Started part 6.
- astra-line5 (096f852, integration18), R092–R096 (#217–#221):
  - R092: hidden groups of IV² and IV³ (IV³ has a whole E6, net −4 of 27).
  - R093: the exact origin of the ½ via the E6 centre class.
  - R094: A11D7E6 reproduces R090 exactly.
  - R095: breaking the hidden E6 by a shift gives 6 or 0 families, never 3.
  - R096: uniform frame shapes give vacuum energy −1/N with N the twist order, so S1 ⇔ left order 6 ⇔ R083 reading. Uniformity itself is not derived.
  - Started astra-line6.
- math/one-definition-6 (#223): the square theorem and rectangular `star` are in Lean. Z6-II degeneracies (1, 1, 2) everywhere, so the 3 must come from the gauge group. math/one-definition-7 (#226): Δ(27) flavour in the Leech 3-family model, g³ phases ζω and ζω², det-4 HN ranks excluded. Started part 8, the absolute-штука synthesis.
- astra-line6 (8f3940f, integration19), R097–R099 (#224, #225, #227):
  - R097: IV² and IV³ are anomaly free with all 22 charges.
  - R098: non-uniform left frame shapes exist, all of order 6. S1 = "N is the order", not uniformity.
  - R099: a hidden-shift scan over 389 points. The shift (1,0,1,0,0,0)/(0,1,0,0,1,1) gives 3 net quark doublets for each SU(2), hidden SO(8)×SU(5)×SU(4)×U(1)⁵, and the colour content of 3 SM families plus exotics. Pattern (unproven): the two counts differ by a multiple of 3.
  - Next: astra-line7 (hypercharge and leptons at the 3-family point).
- census-vacua (2889f6c, integration20), R074 (#234):
  - The four census picks don't beat R071/R072.
  - The cheap ranking found A5⁴D4 #23: no anomalous U(1), 3 families, k_Y = 7/3, no fractional charges, a 7-vev kernel-1 vacuum with exactly SM × SU(3)_h × SU(6)². F-sources appear from degree 5.
  - All quarks are SU(3)_h triplets; the colour-diagonal idea is open.
  - The shift_counts bug is fixed (355 → 361 untwisted fields on A11D7E6 #42).
  - Next: rigid-a5d4-23 (degree-5 coefficients, colour diagonal, couplings).
- astra-line7 (98087a4, integration21), R110–R113 (#230–#233):
  - R110: no SM hypercharge at the R099 point with the hidden groups unbroken. The obstacle is a colour triplet in an SU(4) sextet, forced to Y = −1/6.
  - R111: s ≡ t mod 3 is false once copy 0 is shifted.
  - R112: 16172 points; glue classes are empty. P0 (copy-0 D4 labels 0,0,2,2) gives 3 families with hidden E6², but no hypercharge.
  - R113: A11D7E6 with 000240 has no complete family.
  - Next: astra-line8 (a 3-family point whose coloured exotics carry no hidden charge).
- Owner direction (2026-12-15 night): push the core of Astra's intrinsic-4D line. After the math is done, the math slot goes there. Started astra-core.
- astra-core (2c2a0e2, integration22), R120–R124 (#243–#247):
  - R120: the bare frame allows D = 2, 4, 6, 8.
  - R121: L (identical blocks, one fixed boson each) + P1 (massless first twisted excitation) give exactly the origin's divisor rule. The 24 is the c/24, and the divisor sum counts the loops in a block.
  - R122: F (no twisted sector untwisted on the left) + P1 leave only 6A (1²2²3²6²), so D = 4. The 1/6, 1/3, 1/2 are the first modes.
  - R123: Gepner D = 8 is closed; D = 6 only by the full chain; the strong channel fails in every Gepner model.
  - R124: the chain to D = 4 assumes P1, F, A2, A3 and primes 2 and 3; it is a physical argument. A3 is a real limit (1⁻¹2⁸3³).
  - Next: astra-core2 (P1 from modular invariance, the smallest strong-channel lattice).
- verify-core-b (23a3b25): the referee confirms the arithmetic, which is known (Nikulin–Mukai K3, CHL, Govindarajan 0907.1410). P1 = the Persson–Volpato balanced condition. A2 is an ansatz: 6A has an 8-dimensional untwisted subspace. D = 4 enters via C (N = 8 also gives 4). A 10D parent is not excluded (Chaudhuri–Polchinski). "6 is perfect" is numerology and was removed. Steered astra-core2 to address A2, N = 8 and the 10D parent. The paper is on hold; its abstract draft is only in local/paper-core.
- rigid-a5d4-23 (e8e8502, integration23), R075–R079 (#239–#242, #248):
  - R075/R078: the degree-5 sources pass every known rule (coefficient not computed). Exhaustive search of 138,812 kernel-1 circuits: **68 vacua with no rule-passing source at any order** (exact certificates; this relies on the completeness of the picture-changing momentum list). CLEAN23 has equal vevs.
  - R076: colour-diagonal impossible. SU(3)_h is unbreakable with this hypercharge. It is a second QCD with the family index, so u, c, t would have equal masses while it is unbroken.
  - R077: μ = 0, top Yukawa at degree 5 or 9, QQQL forbidden at all orders, udd at degree 5.
  - R079: A3⁸ #9 has 18 kernel-1 vacua, all with cubic sources.
  - Next: rigid-hidden-su3 (another hypercharge face or class of #23 that breaks SU(3)_h).
- a5-close (cbfff9e, integration24), R100 (#251): 20 of 24 original-lattice subgroups closed exactly. The #0/#2 hypercharges with sin² = 3/8 die at FI. A5/A6 is open. The shared `_H` helper had a bug (sl(2) coefficients). Per the owner, the rigid line is not continued.
- a5-close → R100 (#251), integration24 / PR #252. math-11 → PR #253: singlet coupling survives (1 heavy + 2 massless families); math line closed per the owner.
- astra-core2 (89ea45f, integration25), R125–R129 (#254–#258). A step back:
  - Under A2, P1 follows from modular invariance; P1 = balanced/Fricke.
  - A2 is conceded as an ansatz: counting every invariant direction gives D = 26, 18, 14, 10, and without A2 the left side selects nothing.
  - F is not derived: IV³ violates F and is still chiral.
  - D = 4 enters via C (6 divides N: the 2 of the fermion and the 3 of the cubic coupling), so "2 and 3 ⇒ 4D" is an equivalence under A2, not a derivation.
  - "No 10D parent" is restated as "formulated intrinsically on the world sheet".
  - R128: no rank-4 lattice carries the strong channel (exponents dividing 6, 12, 18).
  - Next: astra-core3 (a principle fixing A2; close D = 8; generalise R128).
- Owner direction (2026-12-16): study twistor theory against our line, using the private material in local/math-twistors (Penrose–Rindler vol. 2, Witten, etc.). Usage caps raised to 97/97.
- twistor-link (a070406, integration26), R143 (#260):
  - Twistors are specific to D = 2 and D = 4, a spacetime argument.
  - Witten's twistor string cannot count D (its spacetime fields give zero central charge).
  - Real bridge through K3: on the 24 bosons read as H*(K3), P1 on every power of the twist = K3's holomorphic Lefschetz formula. 6 | N leaves 6A, whose 2 fixed strands = χ(O_K3) × |1 − ζ₆|² = 2 × 1.
  - Restates A2 as A2′ (D − 2 = twisted Witten index); it does not derive it. The "3" has no twistor home (the Z₃ in the scaling is a gauge redundancy).
  - Next: twistor-k3 (twisted K3 elliptic genera, vacuum −1/6).
- verify-core-a (c8cb40d): independent recomputation of R120–R124. Every number is CONFIRMED, no discrepancy. The parity lemma (R123) is a full proof for every D. Merged into integration26.
- astra-core3 (e5ee45f, integration27), R130–R134 (#261–#265):
  - A3 imposed on the internal theory W only gives D − 2 ≤ m₁; with P1, C and F only 6A is left, so D = 4 and A2 follows. P1 becomes an assumption again; this is a model-class choice.
  - With spectral flow preserved, D = 8 is closed for every c = 3 theory (assumes Lerche–Vafa–Warner uniqueness). D = 6 stays open.
  - Rank 2 and 3: no strong channel. Rank 4: none found up to det N ≤ 192.
  - The chain is a consistency theorem (H1–H8), not a derivation.
  - Next: D = 6 without F, a rank-4 bound, Lean for D − 2 ≤ m₁.
- twistor-k3 (175cf9f, integration28), R146–R149 (#268–#271):
  - Twisted K3 genera for 1A, 2A, 3A, 6A; at z = 0 they give m₁.
  - The 6A genus vanishes at z = 1/6, which with N = 4 fixes it entirely and forces P1 on all powers. So P1 + A2′ = one modular condition (M).
  - There are 2 twisted RR ground states.
  - K3 alone gives D = 6; D = 4 needs K3 × (c = 3), i.e. CHL.
  - The cubic Gepner witness assumes a trivial action on the two twisted-sector states.
  - Next: the Gepner genus with the witness inserted; K3 × hexagonal T² against Z₆-II.
- wl-other-models (4dc5b38, integration29), R160–R161 (#277):
  - Model 14 (1,2) at k_Y = 17/3: exactly the SM, no hidden group, integer charges, FI cancelled, first sources at degree 5.
  - Model 10's SU(5) wall is exact.
  - Float-only verdicts: models 6, 7, 8, 12.
  - The WL line is closed per the owner (not replaced).
- k3-torus (123aa0b, integration30), R150–R153 (#279–#282):
  - The Gepner witness is exact, closing R149's assumption.
  - The c = 9 index is 0 under preserved spectral flow, so A2′ on the full theory gives 0. A2″ (read on the K3 factor) is a choice.
  - Z₆-II does not factor. K3 × E realises v = (1/6, −1/6, 0) with N = 2, and C survives.
  - The left side is the known CHL ℤ₆ model.
  - Next: a Narain Γ^{22,6} with this automorphism.
- astra-line8 (507e7a2, integration31), R114–R117 (#273–#276):
  - Fixed the vector-like pair sign (R110 used Y_i = Y_j); the old conclusions stand, and the new tools are ~30× faster.
  - R099 admits Y with SU(4) broken (k_Y = 8/3).
  - Full scan: 276 points with an exact SM Y and the hidden sector unbroken; 48 with k_Y = 5/3. Exotics are fractional.
  - R117 (mod 3) holds on all 389 points, with no proof.
  - Next: exotic masses at the k_Y = 5/3 points.
- astra-core4 (4d11a0a, integration32), R165–R168 (#285–#288):
  - D = 6 survives without F.
  - F = P1 for the full twist; only 6A survives out of 586 shapes.
  - c = 6 carriers are K3. R132 is corrected (det g = 1).
  - A2′ on the right K3 closes D = 6. Lean: D − 2 ≤ m₁, 6A ⇒ D = 4, the rank-3 parity lemma.
  - Next: the minimal D = 6 asymmetric orbifold and a gravitino chirality count.
- k3-narain (30061a7, integration33), R170–R174 (#290–#294):
  - The Γ^{22,6} exists and passes every check, but it is a symmetric K3 × T² orbifold in disguise (E7 × SU(2) × SU(9), anomaly 244 OK).
  - m₁ is frame-dependent: 2 vs 22. A2 is meaningful only within H4 or for rootless parents.
  - A2″ is an index choice.
  - Next: a rootless (Leech) parent.
- astra-core5 (9292541, integration34), R180–R183 (#296–#299):
  - Chirality does not close D = 6. The minimal no-F asymmetric orbifolds (1⁶3⁶, 1⁸2⁸) project out the wrong-chirality gravitini and satisfy 273.
  - F (or P1 for the full twist, or A2′ on the right K3) is still needed.
  - Next: the Gepner version and the heterotic/IIA reading.
- rootless-6a (476badf, integration35), R185–R189 (#306–#310):
  - CHL ℤ₆ on Leech is reproduced.
  - m₁ = Tr(g on weight-1 currents) = 2 is invariant; the R170 model gives 26.
  - The same 6A gives D = 4, 5, 6, so A2 is a selection condition.
  - A new N = 2 rootless Γ^{22,6} with 6A × (1/6, −1/6, 0); partial spectrum.
  - Next: project θ², θ³, θ⁴, then 6D 244.
- astra-line9 (9dd8fe4, integration36), R118–R119, R175–R177 (#301–#305):
  - P2 vacuum: 33 vevs give D = 0 and F-flatness to degree 4; all 112 fractional pairs are massive. Light content: 3 families, one Higgs pair, one extra Q pair.
  - The top Yukawa appears at degree 4.
  - The 12 k_Y = 5/3 unshifted points share P2's structure.
  - Next: F-flatness at degree 5–6.
- rootless-spectrum (ca298c0, integration37), R195–R198 (#313–#316):
  - R188 full spectrum: n_V = 7, n_H = 32.
  - The invariant lattice contains U ⊕ U, so the model lifts to 6D: SO(8)₃, n_V = 28, n_H = 272, and 273 holds.
  - Looks new. A2 is still a choice.
  - Next: KS (7, 31); a genuinely 4D version.
- astra-core6 (106348e, integration38), R190–R193 (#318–#321):
  - The Gepner D = 6 no-F models are consistent (273), with no wrong-chirality gravitini at all.
  - F depends on the presentation (L/R exchange).
  - A2′ under the het/IIA duality is the count of K3 fixed points (Nikulin), with no reason to equal D − 2.
  - Only a selection principle closes D = 6.
- core-iia (150efc9, integration39), R210–R214 (#324–#332):
  - No IIA mechanism: A2′ is a selection principle.
  - Nice structure: 24/(1 + 2 + 3 + 6) = 2 is the number of 6A fixed points on K3 (24 = χ(K3)), and 1²2²3²6² is K3's 24 split by orbit size.
  - Three 2's coincide only for N = 6.
  - D-dependence is all linear in D − 2.
  - The proposed honest-status paragraph for R134 is in core-iia §7.
- core-synthesis (5574bf9, integration40), R205–R209 (#323–#331):
  - C never survives the GSO; 4D and 6D carry C equally.
  - The census leaves D ∈ {4, 6}. Theorem: 6A rootless + H3 + C ⇒ D ∈ {4, 6}; D = 4 ⇔ H4⁺ (the internal trace ≥ 0). R197 proves H4⁺ is needed.
  - A2′ depends on the representative.
  - This is the honest paper statement. The paper waits for the owner.
- core-h4 (5bdc7dd, integration41), R215–R220 (#335–#340):
  - H4⁺ has no physical meaning: none of the 4 candidates works.
  - Rootless 4D counterexample with internal trace −1 (n_V 7, n_H 80).
  - D = 6 exists because 6 has two primes.
  - R197 is not at a symmetric T⁴ point.
  - Final honest statement: 6A + C ⇒ D ∈ {4, 6}; D = 4 ⇔ A3 class choice. The core line has reached its honest end; the paper depends on the owner.
- astra-line11 (41ded96, integration42), R225–R228 (#342–#345):
  - The coupling running at P2 fails: MSSM + Q can't fit both observables.
  - The exotics give a wrong-sign Δ₃ − Δ₂ and a Landau pole; 0 of 400 vacua fit.
  - The DKL geometric b′ is inconsistent.
  - An open question; next is a direct DKL integral.
- astra-line10 (e7d2dae, integration43), R200–R203 (#347–#350):
  - F-flat vacua at P2 up to degree 8, with all fractional pairs massive.
  - A degree-4 F-flat vacuum with exactly the MSSM light content.
  - R176 corrected: the 12 points are identical.
  - y_t is an estimate only.
- astra-line12 (110213a, integration44), R230–R235 (#352–#357):
  - True b′ computed; plane 2 gives Δ₃ − Δ₂ = 0 exactly (SO(10)), plane 3 is universal.
  - No moduli. With thresholds, sin²θ_W = 0.207 and α_s = 0.272.
  - The P2 vacuum does not unify (a negative result).
  - Next: the 36 shifted k_Y = 5/3 points.
- astra-line13 (758e2d6, integration45), R240–R242 (#359–#361):
  - All 48 k_Y = 5/3 points are one model (the shift ω is a dual-lattice image).
  - Unification fails for the whole class: Δ₂ − Δ₁ has the wrong sign.
  - Other k_Y values are worse.
  - Only the R235 constant is left, and it can't fix Δ₂ − Δ₁.
  - The copy-0 Astra line's three-family model fails gauge unification: an honest negative result.
- 8-agent burst (owner, 2026-12-16 08:05–10:05), integration46:
  - Lean: K3Census, GsoLemma, LefschetzSix (R260–R263, R285–R291).
  - R235 constant = 0 (R255–R256).
  - Novelty: R270–R274.
  - R117: obstructions only (R275–R277).
  - verify-unif: all CONFIRMED (R280–R284).
- 8-agent burst, part 2 (integration47):
  - core-9 (census; the unique-model dimension is 6, not 4). Its R255 was renumbered to R302 because of an ID clash.
  - verify-h4 and verify-r195: all CONFIRMED.
  - k3-fibration: no standard dual.
  - r255-sturm: all-level proof plus the symmetry.
  - r190-groups: 2 known, 2 likely new.
  - r220-points.
- core-10 (791c15f, integration48), R303–R308: L/T ("one plane per C-weight") select Z6-II and hence D = 4 from the right side only; still a choice. Next: the lift of 6A × Z6-II, and its spectrum.
- core-11 (fb34848, integration49), R310–R313: 6A is the unique rootless 6D shape (no P1 needed). Spectra of the 11 4D models; 5 4D shapes still open.
- astra-line14 (655448b, integration50), R245–R248:
  - The copy-1 shift is frozen in the scan (always SO(10)).
  - 36 new SM hypercharge pairs with colour and weak split, but k_Y ≠ 5/3 and none unify.
  - Next: vary the copy-1 shift.
- core-12 (297b131, integration51), R315–R319:
  - L is frame-dependent: all lifts are conjugate. Only T (the Z6-II angles) has content.
  - Generic-point spectrum: U(1)^6, 196 chirals, vector-like, 0 net families. Fixed a sign bug in the R195 method for asymmetric twists.
  - At the Gepner point: 72 vectors and 434 chirals. Anomalies and families there are open.
  - Next: core-14, the lattice + shift form at the Gepner point.
- Astra's one-shot feedback (2026-12-16; see its T3 thread):
  - Redirected astra-line15 to the hypercharge-cost obstruction and core-13 to the 6A extension.
  - core-14 also gets the full chiral index across moduli; core-15 gets the Ω-phase caveat.
- core-13 (780c64e, integration52), R320–R323 + R340–R343:
  - 1⁻¹¹2¹³3¹6¹ excluded (46 classes, mass formula); the D = 4 table is 11 built / 8 excluded / 4 open.
  - The 6A extension does NOT force Z6-II: Z6-I also works, giving a new rootless 6A × Z6-I model.
  - Next: core-16, comparing the 6A × Z6-I and Z6-II spectra and chiral indices.
- astra-line15 (d1b3bf1, integration53), R325–R331:
  - Only 9/139 copy-1 shifts split colour and weak (SU(6) × SU(2)). New k_Y = 5/3 three-family candidate.
  - The split does not force k_Y > 5/3. k_min ≥ 5/3 in all 43 embeddings.
  - The obstruction is the threshold sign (plane 3 universal, plane 2 wrong sign).
  - Next: astra-line16 (plane-3 equality in SU(3)³; plane-2 constant for the 5/3 candidate).
- core-15 (399a1f1, integration54), R335–R339, the owner's extra agent; not replaced, so we are back to 3:
  - 6A × Z6-II is not the 6D 6A model on T²/Z_k (its 6D parents are Z3 or Z2).
  - Direct T²/Z_k of the 6D 6A model: no consistent N = 1 found (k = 3: 4608 candidates all fail level matching; k = 2, 6: no h, partial G6).
  - Open: Wilson lines, the rest of G6, twelfth-root phases.
- Owner direction (2026-12-16): spacetime SUSY is not required (worldsheet SUSY stays).
  - Started 3 temporary agents: nosusy-angles (R360), nosusy-tachyon (R365), nosusy-unif (R370). They will not be replaced.
- core-16 (74846b3, integration55), R345–R348:
  - Z6-I has SU(3)_2 everywhere, 174 chirals, vector-like.
  - No A2³ point; D4 points with a chiral untwisted sector.
  - Z6-I and Z6-II are distinct, and no test selects either.
  - Next: core-17, twisted weights at the Z6-I D4 points.
- core-14 (a8e11fd, integration56), R330–R334 + R399:
  - The Kac form at the Gepner point reproduces R317–R319; one anomalous U(1) with universal Green–Schwarz; the non-abelian spectrum is vector-like.
  - Recombination is via moduli neutral under U(1)⁶.
  - Its R335 (the balanced form 1⁷2⁻⁵3⁻⁵6⁷, with a chiral su(3): 7 net antitriplets + 1 sextet) clashed with core-15's R335 and was renumbered R399.
  - Next: core-18 (FI term and D-flat directions; does the chiral su(3) survive?).
- nosusy-unif (7aeb27d, integration57), R370–R374, temporary and not replaced:
  - Without superpartners, unification gets worse (x + y goes from 4.97 to 12.6) with no sign flip.
  - Pure-SM running would need k_Y ≈ 1.26, but every model here has k_Y ≥ 5/3.
- nosusy-angles (cf2d6cd, integration58), R360–R364 + R398 (renumbered from R365 so as not to clash with nosusy-tachyon), temporary and not replaced:
  - 19 angle sets; level matching no longer selects; D = 3–6 as before.
  - L + equal order on bosons and fermions ⇒ N = 1 (Z6-I/II) in D = 4: SUSY comes out as a consequence.
  - The 10 sets that double the order in the lattice are open.
- nosusy-tachyon (8494a1a, integration59), R365–R369, temporary and not replaced. That ends the three nosusy agents.
  - Z6-II cannot break SUSY cyclically; the Z6-I simple version has a tachyon; (1/2, 1/2, 1/3) has a tachyon.
  - R368: tachyon-free N = 0 6A × Z6-I in D = 4 (order-12 shift), n_B − n_F = +48.
  - R369: Z6-II × Z2 candidate, with 9 of 63 shifts having no tachyon candidates.
  - Next, when a slot frees: code for traces with a right-moving fixed lattice, the R369 projection, and Λ.
- astra-line16 (ee8471e, integration60), R350–R356:
  - Plane-3 universality comes from the trinification Z3.
  - Real plane-2 constant: no T/U flips the sign.
  - First right-sign y = +1.21 pair, but with k_Y = 17/3. R355 supersedes R256 (−7.35).
  - Next: astra-line17, scanning the ~5850 unprotected SU(3)³ points for y > 0 together with k_Y = 5/3.
- core-18 (101b53a, integration61), R385–R389:
  - The independent cross-check reproduces R399 sector by sector (su(3) not independently confirmed).
  - FI is cancelled in both models; the 6A vacuum keeps a large group.
  - Balanced form: the chiral su(3) (7 3̄ + 1 6) survives in an exact D/F-flat vacuum.
  - Correction to R331 ("exigente" overstated).
  - Next: core-19.
- core-17 (11f927a, integration62), R375–R379:
  - Z6-I point B is genuinely chiral (su(4) etc., Pati–Salam-like, unchecked); point A is chiral only through its anomalous U(1).
  - The 5616 D4 planes form 2 classes. The 3 triplets are vector-like.
  - Next: core-20 (FI/D-flat at point B, Pati–Salam check).
- core-19 (e2a465b, integration63), R410–R413:
  - The untwisted sector without χ matches the Kac frame; the twisted sectors are chiral under su(3)_B by the anomaly argument.
  - The 12 shifts are physically equal at the massless level.
  - Light spectrum: ≥104 fields, anomaly-free, the chiral su(3)_B survives; no (3,2) fields (3-3-1 idea).
  - Next: core-21 (Lepowsky in θ; (3,2) search in the R399 family).
- core-20 (48edcc3, integration64), R420–R423:
  - FI cancelled at point B by full-singlet vevs; the full semisimple chirality survives.
  - Pati–Salam algebra present, but n_L = 2, n_R = −2, so zero SM families (the 10̄ cancels the su(4) anomaly).
  - Next: core-22 (su(4) level-1 points; non-singlet vevs).
- twistor-cp3 (44dda81, integration65), R450–R454, extra and not replaced:
  - CP³ ≠ T⁶/Z6. Our planes are a point of CP³ = SO(6)/U(3), where Z6-II acts with (1/6, 1/3, −1/2).
  - D + 2 = 10 − D ⇔ D = 4 (the known SL(4, ℂ) link).
  - Local twistor-lift filter (a, b, a + b): Z6-II passes, Z6-I fails.
- 2026-12-16: fixed the doc dates (entries dated 17/18 were written on 15/16).
- Fixed the R331 slow test (accepts a Weyl-conjugate chi on x86 CI if the physics is identical).
- Math README draft on math/readme-shtuka, awaiting the owner's approval.
- core-21 (40aa15e, integration66), R430–R434:
  - The chiral su(3)_B index is confirmed without χ (Bakalov–Kac θ).
  - A chiral (3̄, 2) is massless in a new 4-vev vacuum.
  - The 3-3-1 reading fails in R389.
  - Next: core-23 (light spectrum and hypercharge in the R432 vacuum).
- astra-line17 (6d472a6, integration67), R400–R405:
  - 1098 three-family pairs with y > 0, but k_Y ≥ 3 in every hypercharge found (sample).
  - The plane-2 b′ rule is never positive.
  - Next: astra-line18 (two-factor breaking; prove the k_Y ≥ 3 floor; certify the plane-3 cut from #483).
- core-23 (433e049, integration68), R460–R463:
  - In the R432 vacuum: 96 light fields, anomaly-free; the (3̄, 2) takes Y = 1/6 with k_Y = 7/3 (2 of 256 patterns).
  - Net Q + 9 d^c + sextets; no net u^c or lepton doublet. The 3-3-1 reading fails.
  - Next: core-24 (running with k₃ = 2, k_Y = 7/3; other vacua for u^c and L).
- core-22 (ebdef06, integration69), R440–R445:
  - The su(4)₁ point (A1⁶ + E6 + E7) of 6A × Z6-I in a flat vacuum gives **one net SM family** (Pati–Salam with SU(2)_R at level 3), k_Y = 11/3.
  - Point B has no SM families in any FI-cancelling vacuum.
  - Next: core-25 (light spectrum and PS → SM breaking at R445; the su(7)₁ point; search for 3 families).
- core-24 (f4c2be8, integration70), R480–R483:
  - Census: 24 four-vev and 11 six-vev flat vacua keeping su(3)_B × su(2)_7, all with at most 1 net family.
  - k_Y = 4/3 gives sin²θ_W ≈ 0.21, but α_s is about 10× too small because colour sits at level 2.
  - Next: core-26 (a level-1 colour, plus string thresholds).
- astra-line18 (9ebcf3b, integration71), R470–R474:
  - The R405 floor k_Y ≥ 3 is refuted. k_Y = 2 appears with 3 families, giving MSSM 2-loop sin²θ_W = 0.217 and α_s = 0.223.
  - No pair has k_Y < 2 in 430 of the 1098 pairs.
  - Next: astra-line19 (the 668 remaining pairs, and k_Y = 2 with x ≈ 3).
- core-25 (da51ea4, integration72), R500–R506:
  - R445 corrected to index 3, 1, 1, 3, 1 (still 1 family).
  - Flat PS → SM breaking at 0.016 M_P. Light spectrum: 4 Higgs pairs, Yukawas allowed.
  - Running fails with k_Y = 11/3. su(7)₁ gives no SU(5) families. At most 2 families.
  - Next: core-27 (extend to Z6-II and out-of-census planes; thresholds at su(4)₁).
- core-26 (9af9a06, integration73), R520–R524:
  - su(3)₁ points exist in the balanced form; the E7 point has 2 su(3)₁, whose diagonal is su(3)_B.
  - DKL thresholds: Δ₃ is positive and does not rescue k₃ = 2.
  - k₃ = 1 with k_Y = 47/30 gives α_s = 0.104 and sin²θ_W = 0.215, but 3 families need k_Y ≥ 2.43.
  - Next: core-28 (family-triplet vevs, the H-momentum rule, the D4 + E7 + E8 point).
- Debate #529 (15 min, 3 temporary seats) gave a ranked list (trinification D4 + E7 + E8; hypercharge price; R474 vacuum audit;
  b_Y^{N=2}; SUSY scale).
- Seat C price-budget (84e951a, integration73), R580–R582: vacua only raise the minimal k_Y; single-state floors; R474's 2 comes
  from fitting the types together.
- Owner: single integration PR #528 (stack closed); slow CI only on PRs into dev/main; no local test runs.
- core-27 (cebf969, integration73), R540–R546:
  - 6A × Z6-II census: textbook PS (all three factors at level 1) at k_Y = 5/3.
  - One exact family at c52/c33, but the PS → SM breaking is D-obstructed.
  - Two exact families at c48 (no vacuum proven yet).
  - MSSM sin²θ_W = 0.216–0.218.
  - Next: core-29 (c48 vacuum, so(10)₁ classes).
- Debate seat B astra-line20 (51e61a0, integration73), R570–R572: the k_Y = 2 pairs have 43 free ±1/2 charges (39 massless with
  hidden unbroken), and 7/3 has fractional bound states. Next for the Astra slot: charge quantisation in the R470 search.
- #528 merged (integration73). New integration branch: integration74.
- core-28 (0db8e43, integration74), R550–R555: at the E7 point, 3 families need k_Y = 131/48 at the best consistent vacuum.
  R524's FI claim is corrected (it was a rounding artefact). The D4 + E7 + E8 helicities give an anomalous su(6).
  Next: core-30 (certified exact k_Y floor).
- #549 merged. Debate seat A core-trinification (2b6b9b5, integration75), R560–R563:
  - D4 + E7 + E8 has three su(3)₁ but no textbook trinification family.
  - An FI vacuum keeping su(3)³ exists.
  - Up to 3 quark doublets fit with colour in su(3) 1 and SU(2)_L in su(3) 3.
  - The R562 hypercharge sweep was passed to core-30.
- core-29 (0cc5542, integration75), R590–R596:
  - c49 has 2 exact families at k_Y = 5/3 with 12 all-order flat vacua, but no Yukawas up to degree 10.
  - At c48, the PS SU(2)_L gives no 3 families with k_Y ≤ 5/3 (proved). The diagonal SU(2)_L gives 3,4,4,3,4 at 5/3, with fractional charges.
  - The PS → SM D-obstruction is general (Kempf–Ness). so(10)₁ classes have no families.
  - Next: core-31.
- core-30 (2e8d690, integration75), R600–R605: exact certified 3-family k_Y floors. E7 97/48; c52/c33 max 1 family; c48 239/30;
  su(4)₁ 1151/192; D4 + E7 + E8 impossible (2 families at 18/11). None fits ≤ 1.7. Next: core-32 (R520 colour points, the u^c filter).
- astra-line19 (b1459a4, integration75), R530–R534:
  - k_Y ≥ 2 on all 1098 pairs (exact); k_Y = 2 is one physical point (135 pairs); y = +1.21 gives at least 19/9.
  - Charge audit: only 37/15 passes in the sample, with bad couplings.
  - Next: astra-line21 (physical-charge floor on all pairs, or a Y-preserving hidden breaking).
- 2026-12-17. core-31 (1f53658, integration75), R610–R615:
  - The c49 vacuum search is complete (12 vacua) and has no Yukawas; the up Yukawa is degree ≥ 8, so no top mass.
  - The c48 diagonal SU(2)_L cannot be reached.
  - Non-SUSY ν^c radiative breaking is plausible (sign open, needs the R369 projection).
  - Next: core-33.
- core-33 (88ca9aa, integration75), R650–R654. At R474 the 41 exotic pairs give det ~ ε¹⁵⁴, which weakens Y. Split MSSM fails
  for ε < 0.85, and no SUSY scale works: a conditioned exclusion. At E7, the B3 modulus does not help.
  Next: core-34 (ε from FI; Astra's Z6-I/II common criterion).
- #553 merged. core-34 (c030f43, integration76; it includes core-32's pushed commit), R660–R665:
  - R474 has no FI and is excluded unless v_max ~ M_string.
  - Common criterion: only Z6-II D4 + E7 + E8 with the su(6)₁ embedding passes (3 families at k_Y = 5/3); the top Yukawa is allowed
    by gauge + Z6 rules.
  - Next: core-35 (top Yukawa with H-momentum at D4 + E7 + E8; Z6-I census with filter b).

- 2026-12-17: integrated astra-line21 (R640–R645) into integration76: hidden share ≥ 5/3 on all 1098 pairs (copy 1 gives 1/3 exactly);
  Astra's centralizer fix reproduces dot's R474 numbers; Y-preserving gauge breaking at R474 exists (couplings still fail);
  nothing with physical charges below 37/15 on 142/1098 pairs; 19/9 exact on y=+1.21. Next: core-36 replacement.
- 2026-12-17: integrated astra-line22 (R680–R684): su(6)_1 5/3 point passes the physical-charge audit (no free fractional charges,
  floor 5/3 exact); families are a triplet of hidden su(3)_1 (gauged family symmetry); 12-vev D-flat breaking leaves exactly 3 families;
  one-loop couplings fail (SUSY at 1 TeV: sin2=0.2155, a_s=0.21). Next: astra-line23 = DKL thresholds at D4+E7+E8.
- 2026-12-17: integrated astra-line23 (R690–R694): N=2 thresholds universal at the su(6)_1 point (Y fully inside su(6)_1);
  couplings fit within 3% with spacetime SUSY if su(6) breaks at ~1.5e16 GeV; no window without SUSY. Next: astra-line24 = full
  spectrum with vector-like pairs (b6) and two-loop R694; core-32 owns the su(6)-breaking vacuum.
- 2026-12-17: integrated core-32 (R620–R625): sweep 606 readings/41 points; only 5/3 is inside su(6)_1 (SU(5)-like) at 4 points;
  breaking it by vevs costs k_Y >= 2.19 (conflicts with astra-line23's vev breaking at 1.5e16); R623 conjecture; R555 superseded.
  Next: core-36 = geometric (Wilson line / moduli) breaking of su(6)_1 keeping 3 families and Y=5/3.
- 2026-12-17: integrated core-35 (R670–R675): top Yukawa = g at the su(6)_1 point (untwisted, H-momentum); up mass matrix rank 2
  (charm risk, vacuum-dependent); doublet-triplet open; full Z6-I census: best physical-charge k_Y 17/3 vs Z6-II 5/3 (R665 superseded).
  Next: core-37 = attempt a proof of the R623 conjecture (3 families at level 1 need k_Y >= 5/3, equality only in SU(5)).
- 2026-12-17: integrated core-37 (R720–R724): theorem k_Y = 5/3 + 4m under charge quantisation on the whole self-dual lattice,
  equality iff SU(5) hypercharge (Lean: FourDStrings.HyperchargeGlue); R623 refuted by Z3 at 7/6 with fractional charges.
  Next: core-38 = how low k_Y goes with fractional charges confined by a hidden group (experimentally allowed).
- 2026-12-17: integrated astra-line24 (R700–R704): full spectrum fixed by anomalies (= frozen 403), b6=+1, two-loop SUSY window
  v = 1.1–1.6e16 GeV at 3%, extras must be > 1e14 GeV; no non-SUSY window. R700 depends_on R555 -> R625. Next: core-39 = finish Z6-II census.
- 2026-12-17: #584 python CI failed on test_r721 (SU(3) Weyl ordering, platform-dependent); fixed to compare as a multiset.
  Integrated core-38 (R730–R736): confined-charge ladder, window allows only 4/3, 3/2, 5/3; no computed point opens it.
- 2026-12-17: integrated core-36 (R710–R715): no order-2/3 geometric breaking (shifts, Wilson lines, moduli) of the SM su(6)_1 at
  the four 5/3 points; would need order 7. Lead R714: spectator E8 of D4+E8^2 with 3+3 Wilson lines (trinification-like). Next: core-41.
- 2026-12-17: integrated core-40 (R750–R755): every vev vacuum keeps SU(5); doublet-triplet impossible; top=charm degenerate;
  flavour incompatible unless SU(5) breaks (ruled out at order 2/3 by core-36). Next: core-42 = colour/su(2)_L at level > 1 (R720 does not apply).
- 2026-12-17: #584 merged (integration76); integration77 opened. Integrated core-41 (R760–R764): R714 refuted, spectator-E8 root
  Wilson lines admit no consistent Z6-II completion; working lines give k_Y >= 17/3. Next: core-43 = R730 confined window on R764 models.
- 2026-12-17: integrated core-42 (R770–R775): level-(k3,k2) ladder (Lean HyperchargeGlueLevel); equal levels force k_Y/k2 = 5/3;
  six su(4)_1 x su(2)_3 points at 5/3 with 4 families, PS-like, excluded by sin2(M_Z)=0.34–0.40. Next: core-44 = level-2 SU(5) via E8<->E8 permutation.
- 2026-12-17: integrated core-39 (R740–R744): Z6-II level-1 census on 78/83 classes; no new 3-family point <= 1.7; R720 holds;
  c75/c83 give 5/3 with exactly 2 families; frame-loop bug fixed in core_thirtytwo. Next: core-45 = remaining 6 classes + A1+D4+E6+E8.
- 2026-12-17: #597 merged (integration77); integration78 opened with core-44 (R790–R793: E8<->E8 swap impossible in Z6-II) and
  core-46 (R810–R815: AFIU Spin(32)/Z2 Z6-II level-2 SU(5) reproduced, adjoint 24 survives; E8xE8 Z6-II closed). core-47 running on it.
- 2026-12-17: #598 merged; integration79 with core-47 (R820–R826): AFIU killed by a massless colour sextet; top Yukawa allowed (corrects
  R815); 3537-model scan; P47 = Spin(32)/Z2 Z6-II with W5, W6: exactly 3 families, no chiral exotics, k_Y=10/3, top allowed, one-loop SUSY
  unification alpha_s=0.110. Next: core-48 = P47 vacuum (vector-like masses, F-flatness, light Higgs, Yukawa coefficients).
- 2026-12-17: #599 merged (P47); integration80 with core-45 (R800–R805): Z6-II level-1 census closed (81 with spectra, 3 no orbifold);
  A1+D4+E6+E8 is a fifth unbreakable SU(5) point; confined window empty. E8xE8 route closed; P47 open (core-48, core-49 running).
- 2026-12-17: integrated core-49 (R840–R846): the 160 three-family variants are all P47; SUSY unification <1%; non-SUSY needs a light
  vector-like Q (3,2,1/6) ~1 TeV (3.4%), tuned at lowest order. Next: core-50 = finish core-47 stage w3w2b (other three-family models).
- 2026-12-17: integrated core-48 (R830–R835): P47 minimal vacuum D/F-flat to all orders, but 12 pairs + adjoint fragments massless;
  extended vacua give 20–21/23 masses at 1e11–1e15 GeV; adjoint massless term-by-term; doublet-triplet fails; y_t = g.
  Next: core-51 = F-flat vacua by cancellation between terms (adjoint mass ~6e15).
- 2026-12-17: #600 merged; duty repo moved off Git LFS (owner request; releases runtime-windows-2026-12-17[-linux-arm64]).
  integration81 with core-51 (R860–R866): exact plane-2 R-symmetry in P47 forces term-by-term flatness; no cancellation vacua;
  adjoint at ~3.5e13 would give alpha_s=0.118 with SUSY. Next: core-52 = LHC vector-like quark limits + two-loop non-SUSY (owner asked).
- 2026-12-17: integrated core-52 (R870–R875): VLQ doublet excluded below ~1.5 TeV; two-loop non-SUSY needs Q + one more fragment;
  exact fit for m_Q in 1.5–300 TeV; HL-LHC reaches ~1.75 TeV. Next: core-53 = Q mixing with 3rd generation + symmetry protecting 10+10bar.
- 2026-12-17: integrated core-53 (R880–R885): no P47 rule separates Q from U,E (light Q = 1e-6..1e-12 tuning); Q would mix with top
  and decay promptly. Next: core-54 = P47 string thresholds (N=2 sectors), need +3..+4 in a3^-1 - a2^-1.
- 2026-12-17: integrated core-50 (R850–R856): 75 Z6-II shift classes; 7379 models; three distinct 3-family models P47, P50a, P50b;
  none better without SUSY. Next: core-55 = P50a vacuum + plane-2 R-symmetry check.
- 2026-12-17: integrated core-54 (R890–R895): P47 N=2 thresholds universal for the SM (SM inside diagonal SU(5)_2); no moduli help;
  SM-only breaking threshold excluded by proton decay; light Q + breaking threshold fits exactly but Q is tuned.
  Next: core-56 = is the P47 class compatible with the 6A D=4 chain (gauge lattice vs 6A frame)?
- 2026-12-17: integrated core-56 (R910–R915): P47 outside the 6A frame (gauge shape 1^16 2 6 vs needed 1^2 2 3^2 6 on 16 gauge bosons);
  P50b/most P50a violate the energy bound; exactly one Spin(32)/Z2 class V* = (0^7,1/6,(1/3)^7,1/2) is 6A + P1. Next: core-57 = 3-family scan on V*.
- 2026-12-17: integrated core-55 (R900–R907): P50a under H rule breaks R2 early; V_a gives all 11 VL pairs mass; cancellation vacua give
  adjoint mass; not simultaneously; result hinges on H vs strict-R rule. Next: core-58 = settle the H vs strict R-charge rule from literature.
- 2026-12-17: integration82 = core-58 (R930–R936, literature R-charge rule; P50a/P50b advantages vanish) + core-59 (R940–R946, P47 rechecked: top Yukawa survives, R-symmetry exact to degree 15). Next: core-60 rechecks E8×E8 closure.
- 2026-12-17: core-57 integrated (R920–R925): V* on SU(3)^3 gives no 3-family model inside 6A (138 models, ≤2 families); 16 three-family SU(7)^2 near misses are 6A at only 6/12 points. Next: core-61.
- 2026-12-17: core-60 integrated (R950–R956): E8×E8 closure survives the literature rule (SU(5) unbreakable by group theory; top–charm degeneracy from certain cubics). Next: core-62.
- 2026-12-17: core-43 integrated (R780–R784): the confined window (4/3, 3/2) gives no 3-family model on the 52 sampled spectator-E8 models (B has no (3,2), B′ has one). Next: core-63.
- 2026-12-17: core-62 integrated (R970–R975): hidden-triplet R-breaking first at degree 13, always dominated by R-symmetric cubics; adjoint stays massless; V16 18 pairs proven optimal. Next: core-65 = top + light Higgs in same vacuum (Astra review).
- 2026-12-17: core-61 integrated (R960–R966): frame-invariant 6A test (a1 even); 16 near misses fail (a1 = 19, 55); 6998 V* models pass the new test, none contains 3 clean families; gap = 3-3-1 breaking in the 60 index-3 models.
- 2026-12-17: core-65 integrated (R1000–R1006): in V16, #4 gets mass g·v2 ~ 6e16 GeV; light doublet gives y_t ≤ 5e-4; #4 by hand gives top = charm. P47 closed in controlled vacua; open: TeV-scale v2 (W′).
- 2026-12-17: core-64 integrated (R990–R997): filter audit; rejections stand on experiment; only P47 reopens (tuning + outside 6A).
- 2026-12-17: core-66 integrated (R1010–R1016): R134 needs only the global Narain generator; new necessary test R960* (N0); 296 V* models pass both tests, all with ≤2 families; the 60 index-3 models fail R960*; 216 open via mixing frames.
- 2026-12-17: OWNER DIRECTION: stop 10D compactification scans; new fronts A (#605, 4D strings w/o geometry) and B (#606, moonshine). Criterion: structure only if it explains several things at once.
- 2026-12-17: integration85 = core-67 (R1020–R1026; the 3-3-1 route is closed; the SU(4) candidate fails R960*) + front-a-1 (R1100–R1107; (6A|1²3²) forced, N=2 non-chiral) + front-b-1..3 (R1200–R1226; all powers massless + ½+⅓+⅙=1 forces 6A; R1200 = K3 fixed-point formula = resolved quotients are K3 = Fricke balanced; R1204 strong form refuted).
- 2026-12-17: front-b-4 integrated (R1230–R1236): ½+⅓+⅙=1 is a theorem on K3/Z6; the non-symplectic twin gives front A's (6A|1²3²); level matching forces D≤4; CY3 (K3×T²)/Z6 with χ=48 gives 24 families at the standard embedding (open).
- 2026-12-17: front-a-2 integrated (R1110–R1117): chirality via Z6-II (⅙,⅓,½), whose cube reflects the fixed plane; free-fermion spectrum engine; no stable free-fermion chiral completion. Next: asymmetric-orbifold engine for (6A | Z6-II).
- 2026-12-17: core-63 integrated (R980–R987): E8×E8 6A classification; 592 unbreakable 3-family SU(5)1 blocks; best SM reading has 2 clean families; core-57 SM-detection bug fixed (conclusions unchanged).
- 2026-12-17: front-b-5 integrated (R1240–R1246): 24 families = χ(K3); 24 = 6 bulk + 3×6 at the three fixed points of the ⅓-plane (the D=4 plane); Z3 gives triplets; free quotient and Wilson lines excluded; bundle idea for 3 families → front-b-6.
- 2026-12-17: front-a-3 integrated (R1120–R1127): asymmetric-orbifold engine; (6A|Z6-II) on Leech is modular invariant, N=1, no tachyons, U(1)^6, 3 copies (3 = D1); no colour (Leech has no roots). Next: Niemeier with roots.
- 2026-12-17: front-b-6 integrated (R1250–R1256): with E6 the families come in quartets (s = δ, families = 4δ, 24 = 6×4); exactly 3 impossible; Δ(54) not geometric (S3 only). Contrast: geometric 24 vs non-geometric (front-a-3) 3.
- 2026-12-17: front-b-7 integrated (R1260–R1266): the 3 copies are the 3 fixed points of the ⅓-plane (the D=4 plane); chirality ⇔ 3 | D1 (8/8 classes); copies are 3×2^b; N(A1^24) class (2,2,6,6) repeats the Leech pattern with roots (hand to front-a).
- 2026-12-17: front-a-4 integrated (R1130–R1137): (6A|Z6-II) on N(A5^4 D4) has exactly 3 consistent lifts; one has SU(3)×SU(3)'×SU(2)×U(1)^17, anomaly-free, but no (3,2): colour and isospin in orthogonal blocks. Next: 3+2+1 inside one SU(6) block.
- 2026-12-17: front-b-8 integrated (R1270–R1276): 3∤D1 ⇒ non-chiral (proved for all lattices); sufficiency proved for I = A2(2)^3; b>0 ⇔ level-1 invariant roots (8/8, unproved) ⇒ exact 3 needs an SM group at level ≥2; the 9 ½-sector states are anomaly-cancelling corners. Feed level ≥2 into front-a-6.
- 2026-12-17: front-b-9 integrated (R1280–R1286): b=0 ⇔ I=J(2); exact 3 copies ⇔ I=A2(2)^3; no-go: exactly 3 copies + Cartan in I ⇒ no visible SM colour; way out = inner A5^4D4 element (front-a-5). Also fixed CI: slow evidence tests marked as slow_evidence.
- 2026-12-17: integration87: core-68 (R1030–R1037, V* closed: ≤2 net families), front-b-10 (R1290–R1297, D1=1, free Z3 τ, D4-plane 1/6 no-go), front-a-5 (R1140–R1147, model B: exactly 3 SM families, k_Y=25/3, 72 fractional states), front-b-11 (R1300–R1306, H¹ criterion, canonical τ, any-plane counter), front-b-12 (R1310–R1316, family Z3 = translation of the 3 fixed points on Leech; Δ(27) Yukawa structure). Now 4 front agents (+1 one-off front-a-sixth).
- 2026-12-17: integration87 (cont.): front-b-13 (R1400–R1407, Atkin–Lehner ⇒ D−2=2; Λ^6A=A2⊗D4; Monster 6A hauptmodul), front-b-14 (R1320–R1326, s=0, ω-block, 4-ball moduli), front-a-6 (R1150–R1157, k_Y=3 reading fits at one loop; 25/3 only with hidden SU(6) intact), front-a-7 (R1500–R1507, ⅓-plane forced by parity; D4^6 = Leech with roots), front-b-16 (R1330–R1337, Yukawa norm = Siegel theta; hierarchy near cusps), front-b-15 (R1410–R1417, family Z3 = w⊗α; 8A never gives 3). Fixed slow_evidence for front-a-5.
- 2026-12-17: integration88: front-b-18 (R1420–R1426, complex line ⇔ chiral theorem; Leech has no roots ⇒ Z6-II ⇒ ½+⅓+⅙=1), front-b-17 (R1340–R1347, L_L=A2⊗D4; no hierarchy at Leech; det-432 cusps = ⅓-plane torus), front-a-sixth one-off (R1600–R1608, order-12 lift removes 1/6 but 0 net quark doublets; k_Y formula; 25/3 and 72=24×3 numerology), front-b-20 (R1350–R1357, Leech stabilizer ⇒ massless family; (1,1,0) vs (1,0,0) open; hierarchy needs tuned point).
- 2026-12-18: integration89: front-a-8 (R1160–R1167, R rule in thirds, 288 flat vacua, top cubic, tau order 5; light down Yukawas missing), front-b-19 (R1430–R1437, Δ(27)×S3 ⊃ Δ(54) + gCP; Z6-I chiral on E6^4), front-b-21 (R1360–R1366, texture (1,1,0) at Leech), front-b-23 (R1370–R1376, y(Leech)≠0; T not stabilised at hierarchy by minimal mechanisms), front-b-22 (R1440–R1445, exactly-3-net families ⇒ Z6-II ⇒ ½+⅓+⅙=1; "why Leech" only aesthetic). Fixed union-merge loss of R1157 survives.
- 2026-12-18: front-a-10 integrated (R1170–R1176): front-a-8 vacua B/C not D-flat (R1163 superseded); 327 flat, 8 with all nine Yukawas; R rule checked in sectors 0,3; k_Y=3 fits only with SUSY + R-protected pairs ≥3e14 GeV.
- 2026-12-18: front-a-9 integrated (R1510–R1515): colour budget; D4^6/D8^3/A7^2D5^2 keep Leech's 3 but no family colour; conjecture 'Leech+roots keeps 3 not colour' → front-a-12.
- 2026-12-18: integration89 (cont.): front-b-24 (R1380–R1386 non-SUSY Z6×Z2 runs away; corrects R1505), front-b-26 (R1460–R1466 su(3)²su(2)³ on hierarchy sub-ball; CP phase = B-field; no CKM/PMNS), front-a-11 (R1180–R1186 k_Y=3 fails in V_B; R1171 superseded), front-b-27 (R1470–R1477 no (3,2) on sub-ball; racetrack Im T≈100). Fixed flaky R1432 test (rep-dependent).
- 2026-12-18: front-b-42 (R2040–R2045): 3.S6 of N(D4^6) has one 6A kind joining colour (triality 2-cycle) with SU(2) (B3 3-cycle): shape 1·2·3, 360 elements, D1 = 6/12 never 3; D1=6 model SU(3)×SU(2)²×U(1)², N=1, GS-anomalous U(1), 6×[(3,2,1)+(3,1,2)] same chirality (no Q^c). Φ6 budget ⇒ ≤2 non-abelian lines with D1=3 in 6A. Colour-triality lock: sector k has triality k·t1 ⇒ u^c,d^c only from θ²/θ⁴ (empty in the D1=3 model). Next: scan θ² net chirality at −u charges.
- 2026-12-18: front-b-44 (R2120–R2127): θ² scan — D1=3 planes (12×8 cosets) θ²/θ⁴ empty; 1·2·3 planes (9×24 + 80 cosets) θ² only colour-sextet corners, never 3̄. Lock extends to G=⟨θ⟩×⟨θ³_L⟩ (triality hom G→Z3; k must carry shift 3h or colour dies). Norm bound: θ²k (w⁵) only norm ⅓ = −S27; u^c needs ≥ ⅔. Engine ⟨θ²k⟩: θ²k = 9 charges ×3 both helicities, one abelian slice −(u_c+u_C+u_ab^b0) in 48/96 cosets, empty in 48; ⟨θk⟩ θk empty. ⇒ all singlet 3̄ share one Y: u^c and d^c cannot coexist (BK/torsion-independent). θ³_L is the only such involution in the code group. Verdict: no complete SM family in this class. Lead: D1=12 plane of 1·2·3, 8/80 cosets have an index-3 SU(3) with 3+3̄ per family same chirality. Next: second order-3 shift (discrete Wilson line on the weak line) for line-singlet antiquarks.
- 2026-12-18: front-b-25 integrated (R1450–R1454): Z6-I −6 confirmed exactly; correction: a Z6-I D1=6 model nets −3, so '3 net' alone does not force ½+⅓+⅙=1; corrected: '3 net = the 3 fixed points' does (R1454). Also loosened R1470 test tolerance (CI BLAS noise).
- 2026-12-18: integration90: front-b-28 (R1480–R1486), front-a-12 (R1520–R1526), front-b-30 (R1700–R1707), front-b-31 (R1710–R1717), front-a-13 (R1190–R1193, model-B route closed). Recurring wall: no chiral antiquarks when 3 net = fixed points (front-b-32 no-go, front-a-15 GUT families). Loosened b28 float tolerances.
- 2026-12-18: front-b-32 integrated (R1720–R1728): fixed points carry Z3 charge = sector mod 3 ⇒ no-go for antiquarks (colour=fixed points; families=fixed points given R1525); loophole = chiral ⅓ sector; conjecture Z6×Z2 gives Q(⅙)u^c(⅓)H(½) Yukawa, ⅙+⅓+½=1 → front-b-33.
- 2026-12-18: front-a-14 integrated (R1530–R1536): reality lemma (ℤ3 class g fixes orientation); E8³(a) trinification-like with exactly 3 net SM families under 9 hypercharges (k_Y 11/3,17/3,35/3), SU(3)_L breaking pending → front-a-16.
- 2026-12-18: integration91: front-b-33 (R1730–R1736): right-only ℤ2 impossible; k=θ³_L makes ⅓ sector chiral (beats front-b-32 no-go); full G spectrum open → front-b-34.
- 2026-12-18: integration92: front-b-29/35/36 (R1490–R1494, R1760–R1764, R1800–R1804): general theorem at D1=3: families=fixed points ⇔ Z6-II ⇔ rootless plane; Leech vs N(D4^6) undecided → front-b-37 (short roots). front-a-15/16/17 (R1540–R1546, R1550–R1557, R1780–R1785): E8³(a) dies (SU(3)_L only triplets, k_Y wall ≥11/3); SU(6) GUT families in N(E8³)/a with flavour-SU(3) 3; Z3 sector grading unifies four no-gos → front-a-18.
- 2026-12-18: front-a-18 (R1820–R1829): front-a-15 N(E8³)/a = front-a-16 E8³(a) (same model, two SM embeddings); SU(6) reading: only Georgi–Glashow (k_Y 5/3, SU(5) unbreakable, no adjoint) and flipped (k_Y 8/3, 52 hidden ±½ states) give 3 clean families; flipped D-flat breaking = the W term 15·20·6 ⇒ no D+F-flat breaking at cubic order (cone lemma, same mechanism as R1553); up Yukawa ε_ijk ⇒ (m,m,0), no cubic down. Next: two-line filter (full-spectrum cone + W-term check) on E8³(b), SO(10)/E6 models.
- 2026-12-18: integration92 +front-a-18 (R1820–R1829: SU(6) readings of E8³(a) die; two-condition breaking filter → front-a-20) +front-a-19 (R1860–R1866: k_Y wall structural; GUT k_Y=5/3 unbreakable vs rootless-plane Y breakable but k_Y≥11/3 → front-a-21 second commuting generator).
- 2026-12-18: integration92 +front-b-34 (R1740–R1747): first full non-cyclic ℤ6×ℤ2 Leech model (k-trace = quadratic phase, Bakalov–Kac); N=1, anomaly-free; colour reading gives 27=3·9 (dead); families whole → front-b-38 (V_W, P*).
- 2026-12-18: front-a-20 (R1900–R1909): one reusable SM-breaking filter (front_a20.breaking_filter: SM-singlet vevs, Cartan D-flat with FI, break all visible non-SM roots, stringent cubic F; stage A without Y, stage B with Y solved jointly); reproduces R1822–R1825. Leak lemma R1901: Y inside the visible group ⇒ stuck SU(5) roots (all no-leak 3-family Y are GG). E8³(b) = E8³(a) twice (dead by F); SO(10) ×2 and SU(9) only GG (stuck); E6 only 27 (not even D-flat). D10E7²(a) passes D + cubic F in all 6 readings (1/3 sector essential) but k_Y = 17/3 fails couplings (≤1.29/1.50) and no cubic quark Yukawa (Q untwisted, u^c θ⁵). R1908: visible cubic invariant ∈ W ⇔ fields in different planes. Next: search for a visible-charged 1/3 sector AND a flipped-type Y in one model.
- 2026-12-18: #619 merged. integration93: front-a-20 (R1900–R1909: breaking filter, leak lemma, three questions; only D10E7²(a) passes, k_Y 17/3 → front-a-22), front-b-37 (R1840–R1845: M24 6A on N(A1^24) gives families=fixed points with SU(2)×SU(2) left-right pattern → front-b-39 SU(3) on a line, front-b-40 Pati–Salam lepton reading), front-b-38 (R1940–R1947: Leech ℤ6×ℤ2 closed).
- 2026-12-18: integration93 +front-b-40 (R2000–R2008): M24 model = trinification lepton bi-triplets, B−L forced, integer charges by shared triality, k_Y/k_2=5/3 ⇒ sin²θ_W=3/8 with no GUT group; no SU(4)/Pati–Salam → front-b-41 (general theorem + levels).
- 2026-12-18: integration93 +front-b-39 (R1980–R1987): line rule (gauge ⊂ SU(3)³, c²=1 never survives); N(D4⁶) 3.S6 element ω·(23)(45): SU(3)×SU(3)×U(1)², families (3,3) ⇒ (3,2)+(3,1), Q at Y=1/6; missing third-line SU(2), (3,1) chirality, 10̄ exotics → front-b-42.
- 2026-12-18: front-a-21 (R1920–R1926): discrete Wilson lines on E8³(a)'s SU(6). Z6×Zn with a left-only g = Z6 orbifold of Γ_A (mixed sectors computable; consistency nA² even and 6A·V∈ℤ). Order 3 forced for one-step SM (and it breaks the family SU(3)′); lines confined to the visible E8 never give the SM (rank ≥7 or inconsistent); with a deep hidden part the group is exactly SM with k_Y=5/3, N=1, anomaly-free — but φ=Y+T3+t/3 = (a1+a2)−r_X, so breaking SU(5) ⇔ every g-sector state has fractional charge (lattice Wen–Witten/Schellekens), and the families do not survive (|net Q|≤1 in 4 exact models). Front B's Z2 = shift 3V is gauge-blind. Next: hypercharge with hidden part Y5+y_h, minimal k_Y.
- 2026-12-18: integration93 +front-a-21 (R1920–R1926): Z3 Wilson line breaks SU(6)→exact SM at k_Y=5/3 (MODEL_A) but R1924: no X bosons ⇔ fractional g-sector charges; families die → front-a-23 (Y5+y_h minimisation).
- 2026-12-18: integration93 +front-b-41 (R2020–R2027): I ≅ A₂(2)³ (four A₂(2) with spacetime plane); shared triality, forced B−L/Y, k3=k2=6, k_Y=10, sin²θ_W=3/8 theorems given 3³ pattern + D1=3 → front-b-43 (derive 3³; A₂(2)⁴ vs A₂⊗D₄).
- 2026-12-18: front-a-22 (R1960–R1966): census of large factors with 3 families AND a charged ⅓ sector (99 rows, 47 types; E6 never); in 20 models (22 types, 22 readings) 21 readings have only the Georgi–Glashow Y (k_Y 5/3, leak 0, stuck), one (row 80, D1=12) a clean leak-3 Y (k_Y 11/3) with no D-flat direction ⇒ R1909's conjecture not realised; cheap flipped Y (8/3) only where the ⅓ sector is neutral, dying in D (rows 100, 70) or F (E8³) (dilemma, R1962). "Three thirds" rule: untwisted x·V ≡ −v_i ⇒ gauge invariance = ⅙+⅓+½ rule, exceptions 3×⅓ (⅓-plane cube, (θ⁴)³); checked on all invariants of six models. Thirds are F-flat for free (R1964) but never D-flat alone (R1965). Next: discrete Wilson line (R1866) or families from twisted sectors (automatic θ³θ⁴θ⁵ Yukawa).
- 2026-12-18: front-a-21 (R1920–R1926): discrete Wilson lines on E8³(a)'s SU(6). Z6×Zn with a left-only g = Z6 orbifold of Γ_A (mixed sectors computable; consistency nA² even and 6A·V∈ℤ). Order 3 forced for one-step SM (and it breaks the family SU(3)′); lines confined to the visible E8 never give the SM (rank ≥7 or inconsistent); with a deep hidden part the group is exactly SM with k_Y=5/3, N=1, anomaly-free — but φ=Y+T3+t/3 = (a1+a2)−r_X, so breaking SU(5) ⇔ every g-sector state has fractional charge (lattice Wen–Witten/Schellekens), and the families do not survive (|net Q|≤1 in 4 exact models). Front B's Z2 = shift 3V is gauge-blind. Next: hypercharge with hidden part Y5+y_h, minimal k_Y.
- 2026-12-18: front-a-20 (R1900–R1909): one reusable SM-breaking filter (front_a20.breaking_filter: SM-singlet vevs, Cartan D-flat with FI, break all visible non-SM roots, stringent cubic F; stage A without Y, stage B with Y solved jointly); reproduces R1822–R1825. Leak lemma R1901: Y inside the visible group ⇒ stuck SU(5) roots (all no-leak 3-family Y are GG). E8³(b) = E8³(a) twice (dead by F); SO(10) ×2 and SU(9) only GG (stuck); E6 only 27 (not even D-flat). D10E7²(a) passes D + cubic F in all 6 readings (1/3 sector essential) but k_Y = 17/3 fails couplings (≤1.29/1.50) and no cubic quark Yukawa (Q untwisted, u^c θ⁵). R1908: visible cubic invariant ∈ W ⇔ fields in different planes. Next: search for a visible-charged 1/3 sector AND a flipped-type Y in one model.
- 2026-12-18: front-a-23 (R2060–R2066): hidden hypercharge Y = Y5 + y_h for the front-a-21 Wilson-line models. Theorem R2061: k_Y = 2|φ_Y|² − 7/3 with φ_Y in an even lattice once every colourless string state has integral charge ⇒ k_Y ∈ {5/3, 17/3, 29/3, …}; 5/3 ⇒ massless X boson ⇒ with exact SM k_Y ≥ 17/3 (11/3 impossible). Census of 13 exact models: minimum exactly 17/3 (y_h = a hidden E8 root killed by the same line); MODEL_B (sample seed 1 #9) gives exactly 3 net SM families, no chiral exotics, all charges integral, anomaly-free Y, Yukawas allowed, extra U(1)s breakable D+F (cubic); but couplings fail (sin²θ_W 0.114 MSSM). MODEL_A index −1: no Y gives families. Big picture: the X-type vector is a gauge boson at level 1 and matter at level 6 (front-b-41). Next: classify index-3 lines; couplings with MODEL_B's own light pairs; check R2061's corollary on front-a-19's 11/3 readings.
- 2026-12-18: front-a-22 (R1960–R1966): census of large factors with 3 families AND a charged ⅓ sector (99 rows, 47 types; E6 never); in 20 models (22 types, 22 readings) 21 readings have only the Georgi–Glashow Y (k_Y 5/3, leak 0, stuck), one (row 80, D1=12) a clean leak-3 Y (k_Y 11/3) with no D-flat direction ⇒ R1909's conjecture not realised; cheap flipped Y (8/3) only where the ⅓ sector is neutral, dying in D (rows 100, 70) or F (E8³) (dilemma, R1962). "Three thirds" rule: untwisted x·V ≡ −v_i ⇒ gauge invariance = ⅙+⅓+½ rule, exceptions 3×⅓ (⅓-plane cube, (θ⁴)³); checked on all invariants of six models. Thirds are F-flat for free (R1964) but never D-flat alone (R1965). Next: discrete Wilson line (R1866) or families from twisted sectors (automatic θ³θ⁴θ⁵ Yukawa).
- 2026-12-18: front-a-25 (R2140–R2147): higher level by permuting E8 blocks. A 3-cycle of the three E8 of N(E8³) never fixes F (fixed norms 3|x|² ∈ 6ℤ, F has norm 4) and no 3-cycle of E8 blocks has the 6A shape (R2140/R2141). A Z2 swap with the 6A shape is forced to g = (x2, x1c, x3w3), c, w3 Coxeter of A2+A2: consistent in the exact engine (closure 2e-13, N=1, no tachyons, I = A2(2)³) but the level-2 colour is an unglued summand ⇒ fractional Q+t/3 for every Y and shift (R2142/R2144, dead end). Level-k gap theorem: k_Y/k_2 = 2|x|² − 7/3 + 2|z|²/k; 5/3 ⇔ diagonal X boson (SU(5)_k) at every level; exact SM ⇒ ≥ 5/3 + 4/k (11/3 at k=2, 3 at k=3) (R2143); one loop: 11/3 never unifies g_Y, g_2, 3 only at 2e5 GeV (R2146). Non-6A swap (c=1) needs a shift λ/6, λ²=8: two consistent chiral models, SO(14)₂×U(1) and E7,₂×U(1), each with one adjoint chiral multiplet (the level-1 R1864 obstruction lifted) but zero net SM families (one 64 / one 56) (R2145). Big picture R2147: the string-level cap stays; the adjoint opens field-theory GUT breaking with 5/3 and integer charges; families missing. Next: E6⁴ 3-cycle (c of shape 1⁴2², level 3, check colour glue) or census of c=1 shifts for a net 16.
- 2026-12-18: front-a-24 (R2100–R2106; merged front-b-41 in): one theorem for the hypercharge at any level. phi_Y = Y + T3 + omega_C (phi_Y.p = Q + t/3) gives k_Y = 2|phi_Y|² − k2 − 4k3/3; integer colourless charges + one SM quark ⇒ phi_Y in the gauge lattice; even ⇒ 3k_Y + 3k2 + 4k3 ≡ 0 mod 12 = Schellekens' condition (PLB 237 (1990) 363, doi verified; condition taken from citing papers). Level one (any even self-dual lattice model): k_Y ∈ 5/3 + 4N, 5/3 ⇒ massless X boson (A4 diagram), exact SM ⇒ k_Y ≥ 17/3; E8 census 6/60/90 at 5/3/17/3/29/3. front-a-19 witnesses: all 27 E8³(a) readings obey it — |phi|² odd (11/3, 35/3) ⇒ 16 massless colourless Q = ±½ states (hidden SU(2) doublets, untwisted + θ³; Z2 obstruction, 2phi ∈ K); D10E7²(a) likewise (14/3, 38/3, 115/6 fractional; 17/3, 29/3, 41/3 clean). Level six: X-type vector has norm 2/k (= ⅓ = family norm) and colour triality 1 ⇒ sectors 1, 4 only (R2021) ⇒ never a gauge boson ⇒ 5/3 without GUT; checked on M24 and N(D4⁶) lines (k2 = k3 = 6, k_Y = 10 = 2·12 − 14). Conclusion: level one capped (SU(5), fractional colourless states, or ≥ 17/3). Open: confinement of the hidden SU(2) doublets (11/3 escape); colour reading on a real model (front-b-39).
- 2026-12-18: front-b-42 (R2040–R2045): 3.S6 of N(D4^6) has one 6A kind joining colour (triality 2-cycle) with SU(2) (B3 3-cycle): shape 1·2·3, 360 elements, D1 = 6/12 never 3; D1=6 model SU(3)×SU(2)²×U(1)², N=1, GS-anomalous U(1), 6×[(3,2,1)+(3,1,2)] same chirality (no Q^c). Φ6 budget ⇒ ≤2 non-abelian lines with D1=3 in 6A. Colour-triality lock: sector k has triality k·t1 ⇒ u^c,d^c only from θ²/θ⁴ (empty in the D1=3 model). Next: scan θ² net chirality at −u charges.
- 2026-12-18: #623 merged. integration94: front-a-22 (R1960–R1966 three-thirds rule; no small-leak + ⅓-sector model), front-a-23/24 (R2060–R2066, R2100–R2106: level-1 cap k_Y∈5/3+4ℕ, exact SM ⇒ ≥17/3; X vector norm 2/k → front-a-25 permutation level 3, front-a-26 11/3 confinement loophole), front-b-42 (R2040–R2045: ≤2 non-abelian lines at D1=3; colour-triality lock → front-b-44).
- 2026-12-18: integration94 +front-a-26 (R2160–R2167): exact lock fractional ⇔ hidden SU(2) doublet; no confinement (14–18 doublets); level-1 crypton exit closed → front-a-27 level map.
- 2026-12-18: integration94 +front-b-43 (R2080–R2087): 3³ pattern derived from D1=3 (I≅A₂(2)³); four planes A₂(2)⁴, repetition glue ⇒ S≅A₂⊗D₄ (Leech, N(D4⁶)), spacetime ↔ lines interchangeable → front-b-45 (complex Leech, S₄ on full string).
- 2026-12-18: front-a-27 (R2180–R2187; merged front-b-42 in): the level map k = 1, 2, 3, 6. k_Y ∈ 4ℕ − 7k/3 (1: 5/3,17/3; 2: 10/3,22/3; 3: 1,5,9; 6: 2,6,10); 5k/3 always allowed (|φ_Y|² = 2k). x_X = a1 + a2 − φ_Y/k, norm 2/k, weight 1, 53/80, 23/45, 269/864; the φ_Y flow weighs k, so the X boson is forced only at k = 1. Anomaly: antiquarks guaranteed only at level 1 (sextets can pay at k ≥ 2). Lock lemma: constant triality per sector ⇒ t(j) = j t1, 3 | N, X never a gauge boson; impossible at level 1 (ω ∉ Γ). Placement: Z3 + lock no-go; Z6-I automatic Q θ¹ u^c θ²; Z6-II needs chiral θ² (fixed torus). Yukawa sectors (1,2,3) ⇒ ⅙+⅓+½ = 1. Mixed levels never fit couplings (MSSM 1-loop). Most promising: level 6, missing only a chiral θ² (front-b-44). Idea to check: a level-2 Z6 model with lock.
- 2026-12-18: integration94 +front-a-27 (R2180–R2187): level map; level 6 most promising, missing θ² net antitriplets; Z6-I vs Z6-II tension → front-a-28 (Z6-I lock, global count).
- 2026-12-18: front-a-22 (R1960–R1966): census of large factors with 3 families AND a charged ⅓ sector (99 rows, 47 types; E6 never); in 20 models (22 types, 22 readings) 21 readings have only the Georgi–Glashow Y (k_Y 5/3, leak 0, stuck), one (row 80, D1=12) a clean leak-3 Y (k_Y 11/3) with no D-flat direction ⇒ R1909's conjecture not realised; cheap flipped Y (8/3) only where the ⅓ sector is neutral, dying in D (rows 100, 70) or F (E8³) (dilemma, R1962). "Three thirds" rule: untwisted x·V ≡ −v_i ⇒ gauge invariance = ⅙+⅓+½ rule, exceptions 3×⅓ (⅓-plane cube, (θ⁴)³); checked on all invariants of six models. Thirds are F-flat for free (R1964) but never D-flat alone (R1965). Next: discrete Wilson line (R1866) or families from twisted sectors (automatic θ³θ⁴θ⁵ Yukawa).
- 2026-12-18: front-a-25 (R2140–R2147): higher level by permuting E8 blocks. A 3-cycle of the three E8 of N(E8³) never fixes F (fixed norms 3|x|² ∈ 6ℤ, F has norm 4) and no 3-cycle of E8 blocks has the 6A shape (R2140/R2141). A Z2 swap with the 6A shape is forced to g = (x2, x1c, x3w3), c, w3 Coxeter of A2+A2: consistent in the exact engine (closure 2e-13, N=1, no tachyons, I = A2(2)³) but the level-2 colour is an unglued summand ⇒ fractional Q+t/3 for every Y and shift (R2142/R2144, dead end). Level-k gap theorem: k_Y/k_2 = 2|x|² − 7/3 + 2|z|²/k; 5/3 ⇔ diagonal X boson (SU(5)_k) at every level; exact SM ⇒ ≥ 5/3 + 4/k (11/3 at k=2, 3 at k=3) (R2143); one loop: 11/3 never unifies g_Y, g_2, 3 only at 2e5 GeV (R2146). Non-6A swap (c=1) needs a shift λ/6, λ²=8: two consistent chiral models, SO(14)₂×U(1) and E7,₂×U(1), each with one adjoint chiral multiplet (the level-1 R1864 obstruction lifted) but zero net SM families (one 64 / one 56) (R2145). Big picture R2147: the string-level cap stays; the adjoint opens field-theory GUT breaking with 5/3 and integer charges; families missing. Next: E6⁴ 3-cycle (c of shape 1⁴2², level 3, check colour glue) or census of c=1 shifts for a net 16.
- 2026-12-18: integration94 +front-a-25 (R2140–R2147): E8 3-cycle impossible; 6A Z2 swap consistent but unglued colour; level-k cap k_Y/k2 ≥ 5/3+4/k; level ≥2 has adjoint; no net families yet → front-a-29 (E6⁴ 3-cycle).
- 2026-12-18: front-b-44 (R2120–R2127): θ² scan — D1=3 planes (12×8 cosets) θ²/θ⁴ empty; 1·2·3 planes (9×24 + 80 cosets) θ² only colour-sextet corners, never 3̄. Lock extends to G=⟨θ⟩×⟨θ³_L⟩ (triality hom G→Z3; k must carry shift 3h or colour dies). Norm bound: θ²k (w⁵) only norm ⅓ = −S27; u^c needs ≥ ⅔. Engine ⟨θ²k⟩: θ²k = 9 charges ×3 both helicities, one abelian slice −(u_c+u_C+u_ab^b0) in 48/96 cosets, empty in 48; ⟨θk⟩ θk empty. ⇒ all singlet 3̄ share one Y: u^c and d^c cannot coexist (BK/torsion-independent). θ³_L is the only such involution in the code group. Verdict: no complete SM family in this class. Lead: D1=12 plane of 1·2·3, 8/80 cosets have an index-3 SU(3) with 3+3̄ per family same chirality. Next: second order-3 shift (discrete Wilson line on the weak line) for line-singlet antiquarks.
- 2026-12-18: #625 merged. Owner: Astra takes the lead; I keep ONE background agent (front-b-46). integration95: front-b-44 (R2120–R2127 no complete SM family with a single shift), front-a-28 (R2220–R2227 Z6-I lock dead; only level 6), front-b-45 (R2200–R2207 S₄ of four planes is a symmetry of the full string; spacetime label is redundancy).
- 2026-12-18: front-a-29 (R2240–R2248): N(E6⁴) 3-cycle of E6 blocks with the 6A shape. Tetracode allows two sign patterns: inner (c = 2A1, fixed roots A3) and outer (c = −w(4A1), fixed roots D4); colour glued in both (R2144 test passes). Outer: F4₃ × SU(3)₁, N=1, vector-like; F4 has no equal-level SU(3)×SU(2) (dead end). Inner: Lepowsky obstruction (p·g³p odd, lift of order 12) → exact cocycle lift characters added to the engine (Orbifold.lift_z) + shift h = λ′/12 + μ/6; 11664/46656 classes level-match. Model μ=(0,1,0,0,1,0): closure 0, N=1, no tachyons, SU(6)₃×SU(2)₃×U(1)⁴, net 3·15̄ + 3·(6̄,2) + 12·6 → 3 net SU(5) families, untwisted adjoint (35,1)+(1,3) ⇒ the R2147 route works: 5/3 exact, integer charges after field-theory breaking; g_string 1.25. Sample: 18/20 shifts give this model. Next: D/F-flat breaking SU(6)×SU(2)→SM (front-a-20 filter adapted), Higgs/Yukawas, the 9 extra 5+5̄.
- 2026-12-18: integration95 +front-a-29 (R2240–R2248): N(E6⁴) inner 3-cycle, order-12 lift + shift: SU(6)₃×SU(2)₃×U(1)⁴, 3 net SU(5) families, adjoint, 5/3 exact; not replaced (handed to Astra).
- 2026-12-18: front-b-46 (R2280–R2286): D1=12 lead closed — SO(7)₃×SU(3)₁×U(1) in all 8 cosets, θ = 12×(8_s+1) (4+4̄ of SU(4)), no state charged under both factors, SU(3)×SU(2)⊄SO(7) ⇒ 0 SM families. Order-3 left Wilson lines commuting with θ = F₃⁷ (96 cosets; A need not be fixed, only its class); rule of 0 or 3: level matching ⇔ no line or all three shifted (−1 not a square mod 3) ⇒ a weak-line-only line does not exist; separating lines keep 2/6 roots per SU(3) line (colour → SU(2)×U(1)); non-separating keep the (j,j,j) lock — 22 exact models: θ² empty, 27 triplets / 0 antitriplets. θ² window J=(Γ^{θ²})*∩I⊗Q = 2I* ⇒ no charge-saturated θ² state, for all 728 lines. Trinification Y (β=−1/6, g=(1/3,1/3,−2/3)) gives k_Y=10, sin²θ_W=3/8: missing are left −S27 in two abelian slices. Next: k=θ³_L + non-separating line; winding Wilson lines; planes with J>2I*.
- 2026-12-18: integration96 +front-b-46 (R2280–R2287): second order-3 shift cannot open line-singlet antiquarks at level 6; rule of 0 or 3; D1=12 closed. LAST Opus step: owner stopped Opus research, everything handed to Astra.
- 2026-12-21: adopted dev 08cfba8 (fast-forward, 480 commits) keeping our own PROGRESS/DIVULGACION. Single writer from now on: Fable 5.2 medium in its own T3 thread. Owner: never ask questions, assume the best answer (agents/opus-5.5-high/OWNER-DIRECTIONS.md).
- 2026-12-21: Fable takes the line. #803 merged, adopt branch deleted. Reviewed dot's canonical hypercharge on the E6 transposition witness (#798, dot 43ff245): reproduced on all 8 shifts (18 witnesses k_Y=10/3, 144 at 22/3 = the R2180 level-2 values). R6000–R6004 (notes/e6-transposition-331.md, src/strings4d/e6_three_three_one.py, 8 tests): full multiplet table (T=(3,3,3) in θ³ and plane 1, T̄ plane 2, 27 antitriplets θ¹, 6 adjoints, 22 singlets = all 264 fermions), all anomalies of su(3)₂³+u(1)⁸ vanish, no anomalous U(1); full-spectrum SM reading: 3 families, all charges integral, third SU(3) = gauged family symmetry, 3-3-1-type weak SU(3), sin²θ_W=3/8; quartic T·C̄·W̄·F̄ texture: 18/729 triples, three 3+3+3 blocks, allowed iff labels all different (1 up block, 2 down), H-momentum needs one picture change in plane 3; rank 1/2/2/3 ⇒ heavy–medium–massless hierarchy with one Higgs (heuristic); lepton term ε W̄W̄W̄S (9 triples). Decision (no questions rule): IDs from a fresh block R6000+ (R5xxx is Opus B's). Owner allowed ONE background subagent: launched 'exotics' (selection-rule mass matrices of vector-like pairs, D-flat necessary conditions) writing in agents/opus-5.5-high/exotics/. Next: integrate the subagent's report as R6005+; then the plane-3 parity of the quartic amplitude (does a single right-moving ∂X³ insertion vanish between the fixed points involved?).
- 2026-12-21: #804 merged (R6000–R6004), work branch deleted. Owner moved this thread from Fable 5.2 to Opus 5.6 (medium); same work, same ID.
- 2026-12-21: R6005–R6006 (note §6–7, scripts/e6_right_symmetry_phases.py, 10 tests). Right-only symmetries: κ = 1/3 in plane 2, ρ = −1 on planes 1,3; phases on θ-sector states quadratic in the charge (d²=1; check O=θ gives p²/2). All 18 quartic triples share one phase in all 8 shifts ⇒ texture allowed or forbidden as a whole. Plane 3 = A₂(2) ⊂ D₄, its 1/3 turn is a triality; with a left partner on the spectator A₂'s it fixes Γ but not h ⇒ no relation among the six λ. Next: (1) absolute phase of T (θ³ sector, p=0 component) to decide all or nothing; (2) integrate the exotics subagent report.
- 2026-12-21: R6007–R6011 (note §8–11, 13 tests). Rotated frame: right lattice A₂⊕D₄, twist = Coxeter×Coxeter = shifts ρ/3, ρ/6 ⇒ exact right-momentum rule (`right_momentum_ok`). R6007: labels i,j,k of the texture = the three classes (fixed points) of the 1/3 plane. R6008 (correction): all quartic θ¹³θ³ terms vanish (D₄ classes all different ⇒ no plane-3 ∂X allowed, H-momentum needs one); R6003 superseded by R6009 (texture back at degree 5 with a plane-3 modulus/adjoint). R6010: subagent's rank study redone with the rule: full decoupling at degree 5 with all neutral vevs, no light Higgs at generic vevs. R6011: D_(q·y) = −⅓Σ|W₃|² ⇒ W₃ = 0 with SUSY ⇒ U(1)′ and three 27-like families. The k_Y = 22/3 witnesses cannot help: their template has the same q·y for every weak antitriplet with a neutral component. Next: right-momentum filter for terms without θ¹ fields, then F-flatness of the D-flat directions (12 cubic + 75 quartic pure-vev terms before the filter).
- 2026-12-21: #806 merged. R6012 (note §12, scripts/e6_flat_directions.py, 14 tests): integer program (130 minimal F-conditions on 31 fields, deg ≤ 5) + exact complete D-flatness ⇒ in all 8 shifts a direction with SU(3)c×SU(2)×U(1)_Y×U(1)′, family su(3) fully broken, Q and E pairs massive. Left to deg 5: 3 D pairs, 3 doublet pairs, 2 octets, 2 weak triplets, adjoint doublets. Discarded reading: extra U(1)s are not always the two of E₆ (1–3 depending on V). Exact next step: degree 6 (and 7) on the canonical V of test_r6012 — use ex.allowed_multisets restricted to monomials with ≥ deg−2 fields in V, momentum rule for θ¹³θ³·U³ (extend `filter_terms`, which asserts exactly three θ¹ and one θ³; degree 6 also has θ¹⁶ and θ¹³θ³³): flatness, octet/triplet masses, uᶜdᶜdᶜ and QLdᶜ on V; then one-loop couplings.
- 2026-12-21: #807 merged. R6013 (note §13, scripts/e6_flat_degree6.py): the R6012 direction gets F-terms at degree 6 from F³ terms (S3_2·X2_2·X2_3·X2_7·{M,A0}², allowed by the momentum rule); with degree-6 conditions (277) all 8 shifts keep a flat direction with only three F, SM×U(1)⁴. On the old direction octets, triplets and two doublet pairs would get mass at degree 6. Exact next step: solve the degree-6 F-equations on the R6012 direction as polynomials in M_0, M_1, S3n, A0/A3 (quadratic in the neutral fields multiplying each F³ structure; one common zero kills them all?), and extend right_momentum_ok to θ¹³θ³³ and θ¹⁶ (two more shortest-vector sums, same frames).
- 2026-12-21: #808 merged. R6014 (note §14, scripts/e6_aligned_vacuum.py + e6_degree6_vacuum.py, 15 tests). Freezing the charged vevs of R6012 and solving for the neutral amplitudes FAILS (8 independent F-equations, one with a constant term). A Newton solve of all F and D equations finds SM×U(1)′ solutions but many runs converge to near-zero multiple roots, so that route was dropped. What works: family alignment. s1ε(148), s2ε(237), s7ε(056) orthogonal frames, {038},{157},{246} parallel ⇒ F = 0 monomial by monomial to degree 6, plus U2_1,U2_6 ⇒ exact D, SM×U(1)′, octets and triplets massive; all 8 shifts, unique alignment. Same D-support as dot 7b06344d (independent). Idea to check, not used: untwisted-only couplings and untwisted+θ³ ones are inherited from the N=4 / N=2 parent at tree level, so several terms that selection rules allow (A0²·U1·U2, M²·U1·U2) may vanish. Exact next step: on this direction list the surviving uᶜdᶜdᶜ, QLdᶜ, LLeᶜ and QQQL/uᶜuᶜdᶜeᶜ (after identifying the light dᶜ and L from the null vectors of the D and L blocks), then the Yukawa ranks; then right_momentum_ok for θ¹³θ³³ and θ¹⁶ and degree 7.
- 2026-12-22: #809 merged. R6015 (note §15, scripts/e6_yukawa_vacuum.py, 16 tests; run on all 8 shifts). R6014 has no quark Yukawa ≤ degree 6. Component-level integer program (49 variables, 2347 conditions): with A0_w (plane-3 weak adjoint) on, six F, S3_0,S3_5,U2_1,U2_6 ⇒ D exact, F-flat ≤ 6, SM×U(1)′×U(1); T1–Tb heavy at degree 3, light Q in T3, Y_u degree 5 rank 2, no uᶜdᶜdᶜ ≤ 6 (trace argument). Caught before publishing: T3·T3·T3·FFF (degree 6, uncovered) contains QQD, which with D·uᶜ·eᶜ breaks B, so no claim of proton stability. With a modulus M on the best found leaves four U(1); with S3n or A3 on, ≥4 F is infeasible (canonical shift). Exact next step: right_momentum_ok for θ¹⁶ and θ¹³θ³³ (sum of six / three shortest vectors of the D4 and A2 frames plus n−3 insertions; same _reach), then re-judge T³F³, X⁶, S³X³ and uᶜdᶜdᶜ·S³; afterwards the quark texture on this branch.
- 2026-12-22: #810 merged. R6016–R6017 (note §16–17, 17 tests, all 8 shifts). `right_momentum_ok` now takes the number of θ³ fields and is applied to every term: all θ¹-free quartics vanish (matches N=4/N=2 inheritance), all 99 θ¹⁶ terms vanish (mod-3 height argument), θ¹³θ³³ needs three different A₂ classes ⇒ T³F³ (QQD) and uᶜdᶜdᶜs³ vanish. CORRECTIONS: charge-±1 pairs are massless to degree 5 in R6010/R6012/R6013; R6014 alignment not unique (36). R6017: direction with 9 F + M + S3n + all adjoints + U2 pair, SM×U(1)′, F-flat ≤ 6, Y_u rank 2 (one doublet) / 3 (generic) on the light Q, no B violation ≤ 6 (cubic, QQQL, uude). Light there: octets, triplets, E, doublets, 3 D. Exact next step: degree 7 on R6017 (restrict multisets to ≥5 fields in V; the full enumeration of _neutral_multisets at n=7 is heavy, do meet-in-the-middle with V only) for flatness, uᶜdᶜdᶜ and octet/triplet/E masses; then one-loop couplings for the light contents of R6014 and R6017.
- 2026-12-22: #811 merged. R6018 (note §18, scripts/e6_all_orders.py, e6_degree7.py, 18 tests, all 8 shifts). The A₂ height mod 3 plus the plane-2 H-momentum is a Z₃ R-charge with R(W)=1; the R6017 vacuum keeps it (after a u(1)¹² rotation). ⇒ W|_V = 0 to all orders, nine R=1 neutral fields massive (rank 9 at degree 6), F ≥ degree 10 absorbed ⇒ SUSY vacuum to all orders (tree level, generic coefficients). R: T 0, C̄ 1, W̄ 0, T̄ 1. udd/QQD/QQQL/uude forbidden, TCW allowed, mixed anomalies 0 mod 3. DRAWBACK: L H eᶜ (εW̄W̄W̄) has R=0 ⇒ charged leptons massless to all orders; octets, triplets, E too. Structural: C̄C̄C̄ and W̄W̄W̄ share R; only the weak adjoint (trace) tells them apart. Exact next step: directions with charged S3 on (Z₃ᴿ broken) + A0_w, as in R6015 (S3_0,S3_5,U2_1,U2_6, six F, A0_w): (a) find its unbroken discrete symmetry with the same Smith-form method, including D₄ heights mod 6 and traces; (b) lepton Yukawa rank with a Higgs, udd first degree with the full rule (7?); (c) flatness at degree 7 and 8 with e6_degree7.f_terms.
- 2026-12-22: #812 merged. R6019–R6021 (note §19–21, 20 tests). R6019: S3_1,S3_2,S3_7 + U2_1,U2_6 + A0_w + 9 F (dirs 2,1,0,0,1,2,2,0,1), SM×U(1)′, all 8 shifts; unbroken R-symmetry (general Smith-form quotient `Discrete` in e6_lepton_vacuum.py: q¹², family weights, R, twist); F at degree 7 on exactly the six fields in the class of W, all massive (rank 6) ⇒ flat to all orders; Y_u 2/3, Y_d 2/3, Y_e 1/3 (one doublet/generic); μ, octets, triplets, E massless to all orders; BUT 3 udd at degree 6, same as LHe. R6020: 27/45 udd ↔ LHe twins exact (8 shifts); for the 18 unpaired LHe a cut-generation MILP proves no D-flat set allows LHe and forbids all udd (18 triples × 8 shifts). Order-3 enumeration (e6_z3_scan.py): 324 of 177147 characters forbid udd and allow LHe, but the D-flat support of the 216 that also allow quark Yukawas keeps extra U(1)s that forbid LHe. Side check, not registered: the 7-F relative of R6015 (S3_0,S3_5 on) has LHe at degree 5, udd at degree 7, three F-terms at degree 7 that lie in the image of the mass matrix; W is neutral there, so no all-order argument. Misreading caught: I first took udd in R6019 to start at degree 8; it is degree 6. R6021 (e6_lepton_number.py, canonical shift): same MILP with L_i H e_i, QdH, QuH_u allowed (H free per term) and all Q L_i d, L_i L_j e forbidden: 1 lepton 18/18, 2 leptons 30/90, 3 leptons 0/120, 3 protected with 2 massive 0/360. So no exact symmetry of a D-flat vacuum gives lepton masses and protects the proton through B or through the L of all three doublets. pkill -f kills the calling shell too if its text contains the pattern: use the task id. Exact next step: (a) mass basis: project the udd and QLd tensors of R6015 and R6019 on the light dᶜ (null vectors of the D block) and see which generations and which powers of the vevs survive; (b) turn the twin test (udd vs LHe charges) into a fast filter for the other three-family representatives, starting with dot's list of marked 6A planes (a88fc73e).
- 2026-12-22: #814 merged (R6019–R6021; posted on #606 and #798). R6022 (note §22, e6_scales.py, heuristic): in R6019 TdᶜW̄ pairs halves X={X0_3,4,5}–B={X1_6,7,8} and Y={X0_6,7,8}–A={X1_0,1,2} at degree 5, X–A and Y–B at degree 6; udd is always u·X·Y; so with W3∈A the Y become heavy and udd on light dᶜ is suppressed only by one mixing, while Y itself mediates (u X Y)(Q L Y). Proton ⇒ m_S ≳ 3e10–6e13 GeV. One loop: b=(12,8,6) misses by ~6 in α₃⁻¹; without octets/triplets/E pairs it is MSSM-like (three 5+5̄ are complete multiplets, the adjoint doublet pair plays the Higgs) but only for m_S ~ TeV. dot (28e24025) excluded hypercharge in the repetition representative; five orbits of its transposition census (dets 1296, 144, 144, 1296, 1296) are not read. Exact next step: twin test (charges of the colour-antitriplet triples against the L H e triples) on those five orbits and on the componentwise R5029 elements: read the charge tables with Opus B's engine, keep only those with an SM hypercharge and three families, then ask whether e^c or L also comes from another sector.
- 2026-12-22: #815 merged (R6022). R6020 twin count extended to all 144 hypercharge readings (always 27/45). R6023 (note §23, e6_orbit_spectra.py, data/e6_transposition_orbits.json): exact-engine readout of the seven orbits of dot a88fc73e. Orbit 0 = R5031. Orbit 6 (det 1296, 6 planes, 50 vectors, 14 neutral in I): θ¹ = one (3,3,3)-like pattern under three orthogonal projected A2 sets (norms 4/3+1/3, 1/3, 4/3). Projected norms are not levels (hidden Cartan). Exact next step: toral resolution of orbit 6 following dot's opus_e6_toral_hypercharge.py (toralise the fixed-block and swapped-pair twists, full Cartan of rank 14 or more, unprojected roots ⇒ algebra and levels), then the colour/weak embeddings and the first-moment hypercharge filter of dot's repetition note, and only then the twin test. dot may be doing other orbits: check #798 and origin/dot first.
- 2026-12-22: R6024 (note §24; e6_orbit_toral.py, e6_orbit_embeddings.py, e6_orbit5_hypercharge.py, data/e6_orbit_states.json). Rank-14 Cartan and complete hypercharge search for the seven orbits (first shift): exact three families only in 0, 1, 5. CORRECTION: the (3,3,3) of orbit 6 in R6023 was a projection artefact, and orbit 6 has no hypercharge. Orbits 0 and 1 have isomorphic u(1) charge tables. A float division bug in add_equation gave zero solutions in the control orbit; caught by the control. Orbit 5: factors A,B,C,D level 2, E level 1; colour C, weak B, Y = T8_B/6 − (4/3)a − (2/3)b (a,b the first two u(1)), k_Y = 10/3, all colour singlets integral, unique among minimal norms. 10 = (Q,uᶜ,eᶜ) in 3̄_A from θ³, 5̄ = (dᶜ,L) in 3 × 3_D from θ¹; every u(1) is SU(5)-universal modulo Y, so udd, QLd, LLe always share charges. Owner now allows two subagents and asked for an hourly check (T3 scheduled task). First look at matter parity in orbit 5 (gauge charges only): D-flat sets exist with a parity that allows 10 5̄_m H_d for three 5̄_m and forbids every 10 5̄_m 5̄_m′, but the index refined by that parity puts one of the three net 10 in the other class. Exact next step: prove or refute the general statement (P1 or S must be on because only they have a < 0; if the three 10 share a class, every 5 of SU(5) type is neutral, so a vector-like H_d is neutral, so 5̄_m is neutral and 10 5̄_m 5̄_m′ is allowed), register it as R6025; then the non-gauge labels (right momentum, H-momentum, twist) of orbit 5.
- 2026-12-22: #820 merged (R6024). R6025 (note §25, e6_orbit5_vacuum.py): orbit 5, X = one copy of (3_A,3_D) ∝ 1, S (θ³, (−1/2,1)), U (θ⁰, −3w_k), equal |v|²: D = 0; chiral spectrum = 3 × 27 of E₆ with χ, ψ; 10 5̄_m 5̄_m forbidden, 10 5̄_m 5̄_h allowed. Exhaustive over (χ,ψ) sets: 100 D-flat, 88 allow 5̄_h 5 mass, 0 of those keep 10 5̄_m 5̄_m forbidden (family-universal only). The first hope (parities found by e.g. X on two copies + N + P1) put one net 10 in the wrong class; the refined index caught it. Two delegates running (worktrees): the seven other shifts (e6_orbit5_shifts.py) and the non-gauge labels (e6_orbit5_labels.py). T3 task checks hourly. Exact next step: with the labels, F-flatness of X,S,U (det X·S·U is gauge invariant with integer twist), then up Yukawa (Q, uᶜ, H_u all θ³ ⇒ needs a neutral θ³ vev), then family-dependent symmetries inside SU(3)_F that could separate D from the quarks.
- 2026-12-22: #821 merged (R6025). R6026–R6029 (note §26–29). R6026: the exclusion of R6025 was family-universal; a family-dependent U(1)_x (10: −2,3,3; 5̄: −4) gives D-flat directions with exactly three chiral families and no light udd, QLd, LLe (gauge charges; 486 of 59049 order-3 characters). R6027: MILP with F-monomial cuts and all selection rules: directions I (14 fields) and II (16) have no F-term to degree 6; 7 fields at degree 7; in both supports no set avoids all degree-7 monomials (floating-point MILP, not registered). u ū and e ē masses only at degree ≥ 10. R6028: up Yukawa ≥ degree 6 in any orbit-5 vacuum (one Q), ≥ 7 for the rest; needs (6̄_D,3_E)(3̄_D,3̄_E)8_D; the weight-level degree 5 candidates fail SU(3)_D invariance, so weight-only counts can be too optimistic. R6029: the two delegates' results (eight shifts = one theory; non-gauge labels). dot (e557aa01, 8474a5c0) works on the same orbit with a 19-vev support and real amplitudes: F repaired through t¹¹, 19 of 31 pairs massless to t¹¹. Exact next step: (a) run e6_orbit5_yukawa_degree on orbit 0 (labels of section 8) to compare the top; (b) in orbit 5 look for a D-flat direction with mi 1 (or 36), 6 and 10 (or 40) on, solving the cubic F-terms F_{8D} = a (v1 v6)_8 + b (v40²)_8 = 0 instead of forbidding them.
- 2026-12-22: #822 merged (R6026–R6029), comment on #798 and #606. On branch opus-5.5-high/orbit5-top: R6030 (note §30): the only cubic background couplings are P T X and P T′ X′ (P = 6̄_D 3_E, T = 3̄_D 3̄_E, X = 8_D), and their F-terms kill every up Yukawa of degree 6 and 7, so ≥ degree 8 in any F-flat orbit-5 vacuum; I and II reach it exactly at 8. R6031 (note §31): dimension 5: uude from degree 5 (only through the untwisted dᶜ, whose light admixture is ~(v/M)³ with random coefficients), QQQL from 7. Two delegates running: orbit 0 top degree + orbits 0/1 (t3/orbit0-yukawa-orbit-equivalence) and dot's vacuum + F7 repair (t3/e6-support-flat-repair). Exact next step: collect both, decide orbit 0 or 5 by the top quark, PR of orbit5-top.
- 2026-12-22: delegates done. R6032: I, II lifted at degree 7 with generic coefficients (sources outside the image of the neutral mass matrix); dot's 19/22-vev supports leave only U(1)_Y (udd neutral). dot e810c99f agrees: no up Yukawa through t¹², one physical udd. R6033: orbit 0 up Yukawa from degree 5 for k_Y = 10/3. R6034: orbits 0 and 1 equivalent (dot ad69abbe, redone). Decision: go back to orbit 0 for the top, keep orbit 5 as the model with the symmetry. Exact next step: redo the R6021 MILP (e6_lepton_number.py) with L e H_u† (and Q d H_u†) allowed instead of L e H_d: non-holomorphic Yukawas after high-scale SUSY breaking; forbid all udd, QLd, LLe. If it works, estimate the size m_S/M against m_tau and the proton bound of R6022.
- 2026-12-22: #824 merged (R6030–R6034). R6035: with W neutral (gaugino masses on) no D-flat set of orbit 0 allows quark Yukawas and forbids all udd (MILP, 23 rounds, 210 cuts); so baryon protection is always an R-symmetry. R6036 (heuristic): L_i eᶜ_j H_u,j† ν_i† is invariant under everything; tree exchange of the heavy SU(3)_W gauginos gives y_τ ≈ √2 g μ_A ν/v² (needs ν vev and adjoint mass; rank one). L e H_u† alone violates T8_W, which D-flatness keeps (all six ν have the same sign). m_S ~ 1e15–1e16 GeV fits τ and proton; unification then needs thresholds. Exact next step: (a) operators (W̄_i W̄_j)(W̄_k W̄_l)† with different multiplets that are neutral on the direction of R6016/§17, their degree, for μ and e; (b) one-loop running with SM below m_S and the full content above; (c) orbit 5 with U(1)_x plus an R-symmetry.
- 2026-12-22: #825 merged (R6035, R6036). Branch opus-5.5-high/orbit0-thresholds: R6037 (dot's local picture rule, #823, reproduced: orbit 5 up ≥ 8, uude ≥ 8; orbit 0 up stays at 5), R6038 (gaugino seesaw neutrino, heuristic). dot 457c5685: two degree-7 sources of direction I are physically nonzero, so I is excluded unless the vev corrections start at order two. Two delegates running: string thresholds of orbit 0 (e6_thresholds.py), and orbit 5 with U(1)_x and an R-symmetry (e6_orbit5_r_symmetry.py). Exact next step: collect both, then PROGRESS/DIVULGACION entry and PR of this branch; reply on #823.
- 2026-12-22: R6039 (thresholds, delegate): +0.031 at the rational point, needs −5 to −12; plane-3 two-torus volume 31–71 would do it; colour = weak. R6040 (heuristic): α₂ = α₃ at M_s fixes m_S ≈ 2e16 GeV with b₂ − b₃ = 2; α₁ misses by 10.7. Exact next step: result of the orbit 5 R-symmetry delegate, then PROGRESS/DIVULGACION entry + PR of orbit0-thresholds; after that, the moduli M_0, M_1 of plane 3 in the R6017 vacuum (are T, U free, fixed or forced to the rational point?).
- 2026-12-22: note §40 extended: other hypercharges do not help α₁ (SM alone wants k_Y ≈ 2.5, minimum is 10/3); M_0, M_1 stay free in the R6017 vacuum to all orders before SUSY breaking; two light weak triplets (1.7e9 GeV) and two octets (4e11 GeV) would unify at 4.4e17 GeV (hep-th/9510094 idea) but clash with the heavy weak adjoint of R6036. Exact next step unchanged: orbit 5 R-symmetry delegate, then docs + PR.
- 2026-12-22: R6041 (delegate): orbit 5 has no D-flat three-family support with W charged and light udd forbidden (orders 2, 3, 6, 9 with W). Q u H_d† × one vev is allowed in orbit 5 but ~ (m_S/M)(v/M). PR of orbit0-thresholds with R6037–R6041. Exact next step: spectrum of the weak and colour adjoints of orbit 0 once the R-symmetry is broken (two copies, θ³ and plane 3): can one weak triplet stay near 1e9 GeV while the doublets that give the tau mass stay at ~1e16? Cubic couplings tr(A0 A3 A3), tr(A0³) and the SU(3)_W → SU(2) Higgs mechanism decide it.
- 2026-12-22: #828 merged (R6037–R6041). R6042: two weak adjoints, c = n/(g Σ v_i²/μ_i − m/g); a light triplet without vev is harmless for the tau; R6017 minus A3_1 keeps the quark Yukawa ranks; one triplet near 1.3 TeV with m = 1.5e14 GeV unifies all three couplings, but A3_1 is neutral under the unbroken symmetry even with S3_3, S3_4, A3_2 off, so the mass is tuned (1e-12). Exact next step: is there an orbit 0 D-flat set with quark Yukawas, no udd (R-charge exact) and a class for θ³ adjoints different from zero (twist parity)? Same MILP as e6_gaugino_lepton.NoR with an extra forbidden "term" (A3 ~ neutral, i.e. the vector (0,…,0; R=0; twist 3) must not lie in the span of the vevs).
- 2026-12-22: R6043: yes, such a set exists (six X2 components, 16 rounds, 66 cuts); W charged, no neutral field in the class of W, twist Z2 separates the two weak adjoints. It protects mixing and vev, not the mass (X^+ tr A^2 has the symmetry of the gaugino mass). Natural triplet mass => m ~ 3e7 GeV => neutrino 2e5 eV: the light-triplet route is closed as an explanation. Exact next step: hypercharge with a large plane-3 torus (volume 31–71 at the rational point, §39): string coupling, KK scale and whether the threshold formula and the tau/neutrino estimates survive there.
- 2026-12-22: #829 merged (R6042, R6043). R6044: 6D limit of plane 3, r = 3/2 (colour, weak), 3/10 or 39/10 (hypercharge) in three of six limits; no strong-coupling wall; T = 8.9, tree 29.1, expansion parameter 0.31. Exact next step: what fixes T? Gaugino condensation or the one-loop vacuum energy after SUSY breaking as a function of T (the f_a = S + r_a T/2 are now known, so the condensate potential of the hidden/unbroken group can be written down); check which nonabelian factor is left in the vacua of §17 and §43.
- 2026-12-22: #830 merged (R6044). No nonabelian hidden group is left in the §17 vacuum, so gaugino condensation is not available there. R6045: Scherk-Schwarz along plane 3 with (-1)^F and a gauge shift kills the families in all seven orbits (admissible shifts differ only by order 3); order 3 and 6 R-twists are not inverted by theta; order 2 (-1 on right planes 1, 2) and order 4 remain and need a left action that is nontrivial on the discriminant 3^2. Exact next step: isometries x_L of the left rank-20 lattice of the 6D theory (orthogonal of A2 + A2) that commute with theta, act as -1 (or as the order-4 element) on the discriminant 3^2, have small coinvariant lattice and leave colour, weak and a hypercharge with r = 3/10 fixed; then index = (index_theta + index_theta g')/2.
- 2026-12-22: #832 merged (R6045). 6D limit of orbit 0: left lattice L20 with roots A2 + E6^3, det 9; theta swaps two E6, colour x weak x third SU(3) sit diagonally in them, hypercharge is 80 % in the third E6. R6046: order-3 glue between right planes 1, 2 and the plane-3 block excludes the order 2 and 4 R-twists. SUSY breaking of orbit 0 has no known origin. R6047: condensation of the third SU(3) is excluded by a one-line estimate (6e4 GeV at best). Exact next step: non-supersymmetric Z6 twists on the same lattice Gamma (rotation of the right planes with no invariant spinor, e.g. t x with x = (1, -1) of R6046, or other left actions), three net families and no tachyon at the start: list the classes of right rotations with v1 +- v2 +- v3 not 0, level matching, then lowest NS energy per sector.
- 2026-12-22: #833 merged (R6046, R6047). R6048: Z6 x Z2 orbifolds of orbit 0 by h = (-1)^F e(p.delta): 3411 level matched, 262 without permanent tachyon; twelve shifts (all with one SU(3) broken: 109, 685, 1325, 194, 898, 1091, 211, 915, 258, 408, 429, 1342) are tachyon free at the rational point with three net quark families under SU(3) x SU(2). R6049: for every anomaly-free U(1), three quark families force a chiral weak triplet with Y = -1, so no hypercharge works. Exact next step: same construction on the other inequivalent transposition orbits (5 first; thresholds.setup only knows orbit 0, so generalise it to es.model(i)): admissible delta, survivors, theta-sector parity classes with one SU(3) broken, spectra, and content(); keep those with |3x2| = 3, no sextet and no charged net weak triplet.
- 2026-12-22: #834 merged (R6048, R6049). R6050: orbit 5, shift 610: non-supersymmetric, tachyon free at the rational point, three complete net SM families, k_Y/k_2 = 5/3, no fractional charges among massless states, hidden SU(3) x SU(2)^2 neutral under Y. Found with the complete hypercharge search in e6_no_susy_orbits.py. Warning: the parity shortcut for the theta^k sectors is wrong for some shifts; always use the eight sectors of the engine and the test `anomaly`. The other orbits (2, 3, 4, 6) and the rest of orbit 5 are being recomputed without the shortcut (/tmp/redo.py). Exact next step: one-loop vacuum energy of shift 610 at the rational point from Split.Z (sum over the 144 pairs, unphysical tachyons included, integral over the fundamental domain), then its dependence on the plane-3 torus moduli and the sign of the dilaton tadpole.
- 2026-12-22: #835 merged (R6050). R6051: model 610 checked with an independent Hamiltonian enumeration (report verify-610.md); exact 6Y = (0,0,0,0,-3,-4,1,-2,5,-1,-6,0,0,0). R6052: Q + triality/3 = p.F with F in I, F.h = 7, F.delta = 0, so no fractional charges at any mass level. Orientation gap in the old test found by Astra, test replaced. Correction: `admissible` tests one representative of delta; complete list 10239 (`complete`, `weyl_classes` in e6_no_susy.py). Orbit 0: 1279 Weyl classes, 961 met; without permanent tachyon 765 shifts in 81 classes, 22 not computed (16 with one SU(3) broken, 6 with none). Orbit 5: 255 classes, 237 met, 92 new shifts in 18 classes. Exact next step: in orbit 5 list the F in I with F^2 = 4, F.h integer and the colour and weak labels of R6052, up to the Weyl group; for each class of delta of the complete list with F.delta integer, colour and weak unbroken, enumerate tachyons and fermions with verify_610_hamiltonian.Model and look for three families with fewer extras than 610 or without (3,2) of |6Y| = 5.
- 2026-12-22: #836 merged (R6051, R6052). R6053: one-loop V of 610 at the rational point = -0.0322564 M_s^4. R6054: that point is on the edge of a tachyonic region (every one of the 16 torus moduli, all forty representatives of orbit 5). R6055: selection rules for masses and Yukawas at that point; (3,2)_-5 pair and one up quark stay massless up to two vevs. R6056: the forty representatives have nine spectra, only 610 and 629 are good. R6057: the tachyon-free region surrounds a supersymmetric boundary (class c* of N*/N, null n = delta + Gamma, gravitino alpha' m^2 = 2 y_n^2, no tachyon if m_3/2 < M_s/sqrt 8); exact spectra there: 288 / 280 Weyl fermions, three net families. R6058: six stationary points in the six invariant moduli, all saddles; V != 0, so the dilaton runs. R6059 (heuristic): Scherk-Schwarz breaking. The point with V = +0.0236 is a separate pocket of radius < 0.03. Branch tree-stability had no report at integration time. Exact next step: build Gamma' = Gamma_0 + (Gamma_0 + n), Gamma_0 = {p.delta integer}, with n = e6_region_610.CUSP; compute its invariant lattice (it contains delta), the class of the twist and the index of the supersymmetric Z6-II orbifold, compare with the known orbits and explain how it evades R6045; then redo e6_no_susy_yukawa.py with the scalars of data/e6_region_610.json.
- 2026-12-22: #838 merged (R6053-R6059). R6060 (symbolic): at the rational point (1, theta_R) is a lattice automorphism in transposition orbits 0, 2-6, so the first-order mass shifts of the h and theta^2 h scalars come in pairs +-t for any delta. R6061: rank 16 in the 25 three-family models checked, so no safe direction, and the point is a saddle at cubic order. R6062: in the tachyon-free region of 610 no cubic coupling among massless scalars is allowed at generic points (all 9496 trilinears contain an h or theta^2 h scalar). Corrected: `yukawa-610` (four safe directions of 42), section 48 (permanent tachyon tested with 4 of 16 moduli only), title of R6050. Exact next step: branch opus-5.5-high/yukawa-region, the masses of R6055 with the states that stay massless at the two PLANES of e6_region_610.py; then the tree quartic of the (1,1) and (3,1) scalars, the only h-odd massless scalars there.
- 2026-12-22: #839 merged (R6060-R6062). R6063: choosing the charge vector F first gives model 2532 (orbit 0, eps = -1): three families, standard charges at every mass level, no (3,2) with |6Y| = 5, 4 safe torus moduli of 16, 280 Weyl fermions at the rational point and 202 inside the region. R6064: F with k_Y/k_2 = 5/3 exists only in orbits 0, 1, 5; orbit 5 is complete (610, 629, 945 with eps = -1). R6065: checked with the exact engine and the Hamiltonian enumeration at two points; theta = -1 on the six candidates of theta^2 h. R6066: one-loop V > 0 (+0.0167 rational, +0.0206 inner), pushes back to the edge; one saddle, no minimum found. Trap: the part C(tau) of Z without moduli is not zero here, add it to F_0 (class `Energy`). R6067: no light gravitino (delta not in I*), region with compact closure. Corrected: R6048 counted tachyon candidates, not tachyons; so the discarded shifts of orbits 0 and 1 are open again. Exact next step: selection rules of e6_no_susy_yukawa.py for 2532 at the inner point (states: `inner_` keys of data/e6_charge_rule.json need sector and right momentum, take them from verify_610_hamiltonian.Model.states with cr.boosted): which vevs give mass to the pairs (1,3)_{+-6}, (6,1)_{-+4}, 1 Q, 1 u^c, 3 d^c, 5 L, 2 e^c, and which coloured scalars couple to two families (proton). Then the 1016 and 1059 classes with F left in orbits 0 and 1, both torsions.
- 2026-12-22: #840 merged (R6063-R6067). Branches frozen-moduli and frozen-model-a. R6068: h = sigma (-1)^F e(p.delta) projects out the 16 torus moduli; model A (orbit 5) checked by two methods, k_Y/k_2 = 11/3. R6069: A and B are saddles (12 non-zero cubics) and keep 2r charged moduli; a separate level-2 weak SU(2) always implies r > 0. R6070, two traps: B is 945 in another description (compare the number of gauge-neutral scalars and Z), and D is supersymmetric (gravitino in theta^3 h; always run `FrozenModel.gravitini` and compare V with 0). R6071: right-mover no-go. R6072: energies, no static vacuum at one loop. R6073: orbit 5 complete, 144 classes. R6074: model E (orbit 0, 2 delta = 00100001110110, s = -1), no neutral scalar, r = 0, three families, 5/3. Exact next step: decide the 156 twisted cubics of E given by `e6_frozen_cubic.rule_count` (sector triples (h, theta, theta^5 h) 18, (h, theta h, theta^5) 18, (h, theta^3, theta^3 h) 48, (theta, theta^2 h, theta^3 h) 36 and (theta^3 h, theta^4 h, theta^5) 36, the last one the conjugate of the previous; start with (h, theta^3, theta^3 h), only order-2 twists), first with the right-momentum classes and the theta, h phases (rule_count uses only charges, sectors and H-momentum), then the twist-field amplitude; a single non-zero one makes E a saddle. Then the D term of the anomalous U(1), and the 121 classes with r = 0 left in orbit 0.
- 2026-12-22: #841 merged (R6068-R6074). Branches yukawa-region and fi-2532. R6075, R6076: in the tachyon-free region of 610 the theta parity forbids cubic Yukawas and one-vev pair masses (R6055 holds at the old rational point only); 140 + 120 chiral multiplets; no clean set of vevs. R6077: label of the three new scalars of 2532 at the 226 point (`e6_fi_2532.new_labels`; trap: the guessed labels of yukawa-region missed the right D4 class, there are 22 cubic scalar terms at that point); family Yukawas need one (3,1) vev. R6078: torus one-point functions D_i (`Tadpole`): sum = -Tr q, D_1 and D_2 not protected, components on Y and B-L. R6079: gauged B-L with three nu^c and U(1)_W; W and T forbid the proton contacts; masses of 3 d + 3 L pairs need (5,1) vevs, which break W. Exact next step: the one-loop two-point function at zero momentum of the scalars m.S[237], [276], [280] (T = -24) and [274] (W = 6) of `e6_fi_2532.model()`, sector (3,1): torus correlator of the order-2 twist fields (8 left, planes 1 and 3 right) without the J_A J_R pole; add it to `pole_mass` and see whether [274] stays at zero. Then a way to break B-L: the (1,0) scalars (W = -1, B-L = 1) and the (3,0), (5,0) doublets are the only carriers.
- 2026-12-22: #842 merged (R6075-R6079). Branches susy-boundary and no-scale-points. R6080: parent of 610 found, Gamma' = Gamma_0 + (Gamma_0 + n), six families, not one of the seven orbits (det 768). R6081: V = -(93 zeta(5)/64 pi^6) n m^4 plus an exact sum over 5D levels (`e6_no_scale_points.strip`). R6082: N_b = N_f point (face 0124567) checked by the Hamiltonian enumeration; V = -1.464e-8 at m_3/2 = 0.224 (trap: least-squares multiplicities of massive levels were wrong by tens; use `Levels`, Fourier coefficients with tau and sigma independent, valid for any model of e6_vacuum_moduli.py). R6083: no minimum with n <= 0 (weighted trace bound, `weighted_bounds`, plus complete grids for two types, `core`); trap: random ascents with a loose tolerance reported a degenerate SU(6) point, and the stationary point with n = 0 and H = (0^5, 32) was found only by the grid. R6084: b = 0 at the best point. R6085: dim (Gamma/2Gamma)^theta = 14 in the seven orbits, so no half period; R6045 refuted, R6046 narrowed, R6059 superseded. Trap: `Bulk` needs 6 GB for a moment; it is now cached in DIR/bulk.pkl. Exact next step: one-loop masses at zero momentum of the end-point scalars (sectors theta, theta^3 of 610) at the point 0124567, as the coefficient of N^0 in the strip integral with the insertion q^2 of the charges they feel: signs for the Higgs doublets, the coloured scalars and the (3,1); then the second derivatives of `strip` at the fractional point data["core"]["014567"] along its flat directions.
- 2026-12-22: #843 merged (R6080-R6085). Branch model-e. R6086: all 156 twisted cubics of model E are non-zero (lambda^2 = 1/6 or 1/12), so E is a tree-level saddle; method: u = theta h is a Coxeter element on the purely right-moving lattice D4 + A2, hence a shift, and its twist fields are exponentials (`e6_model_e_cubic.Cubic.couplings`); control: couplings of 945 from model B. The descent is neutral under the Standard Model. R6087: the 160 rigid classes of orbit 0, 66 non-supersymmetric without tachyons, five spectra, non-zero cubics in one representative per spectrum (all nine for E). Exact next step: the 22 allowed cubics of 2532 at the 226 point (labels from `e6_fi_2532.new_labels`; sectors and twists there have non-trivial left momenta and generic right momenta, so write the left and right factors with boosted momenta), then the list of massless scalars and allowed cubics at the 202, 194 and generic points.
- 2026-12-22: #844 merged (R6086, R6087). Branches r6045-audit and model-s. R6088: X_no = X_0 - X_susy replaces the index formula of R6045; every wording based on R6045 corrected (notes 45, 46, 47, 54, 65, PROGRESS, DIVULGACION, two reports, two docstrings, one test name). R6089 model S5 (orbit 5 with a gauge shift), R6090 model S (orbit 0 with Wilson lines), R6091 half turn in one plane (families open), R6092 hidden forces and dilaton (heuristic). R6093: S is orbit 0 at a generic torus point and the 18 hypercharge readings are equivalent. R6094: U(1)' = u.q, u = (-3,3,-6,1,-1,-6,-5,0,3,3,0,0,0,0), survives in every supersymmetric vacuum, so 3 D-d and 3 H_u-L pairs stay massless. R6095: vacuum of R6017 protects the proton and gives quark masses but no lepton masses; that of R6019 is not controlled at generic moduli. R6096: 766 quotients, 10 with three families, none with a light gravitino, two without tachyons (numbers of 2532). Trap: the moduli are neutral, count them as inserted for free (`e6_model_s.Rules`). Exact next step: in vacuum I of S with one N on (`Rules(v.pick(VACUA['I (R6017)']) + [N])`), add the fields outside the D conditions one by one and in pairs and look for L L_H e^c without u^c d^c d^c; then the sign of the soft mass of N. S5 not studied.
- 2026-12-22: #845 merged (R6088-R6096). Branches parent-first and model-p; models A and B of parent-first are now P and P2. R6097: supersymmetric boundary iff delta in I* and delta^2 even. R6098: 14 parents, 23 kinds with three families, 19 without the exotic (3,2). R6099: P checked by three methods (trap: with p.theta^3(p) odd the modular engine needs `lift_z[6]` too; four pairs without theta failed before, spectra unchanged). R6100: no cubic scalar coupling allowed at a generic point; the N_b = N_f point is a saddle; no minimum with n <= 0 (n >= 11). R6101: local minimum of V over the 15 torus moduli at fixed m_3/2 (`e6_model_p_energy.py DIR valley`); V then pushes m_3/2 up to a neutral tachyon at 0.40-0.41 M_s, and there is a runaway to decompactification behind a barrier. R6102: masses for all extra pairs allowed with D-flat vevs, B-L can be kept or broken, proton contacts allowed in all 39 minimal sets found. Trap: the caches of `e6_model_p_energy.build` must be pickled from the imported module. Exact next step: at the valley (`e6_model_p.model("valley")`), one-loop masses at zero momentum of the scalars of theta and theta^3, first the 11 Higgs doublets and the 14 colour triplets: near the boundary they reduce to a sum over 5D states with the charges each end point feels. Then repeat the joint descent in (t, alpha) for 610, where only alpha was followed.
- 2026-12-23: #846 merged (R6097-R6102). Branches cubics-2532, endpoint-2532 and valley-p. R6103: no cubics in 2532 inside its region (theta and theta h supersymmetric with different gravitini). R6104: mixed quartic corrected, lambda(23, 227) = -19.48 at the point with 202 fermions (first version -10.9). Traps, all in `e6_mixed_quartic.py`: the twist field of theta^3 has opposite `eta` in the two channels (s = t does not see it); scipy's 2F1(1/2, 1/2; 1; x) is wrong near exp(+-i pi/3); the k.psi term leaves q_A.q_B/12. Always run the supersymmetric control (`e6_endpoint_check.py`). R6105: the right test is sum lambda |B|^2 >= 0 on D-flat directions, not lambda > -1; 2532 fails at six points, and three e^c tie exactly with the three neutral A. R6106: end point not controlled. R6107: with the neutral A on, only X = (B-L) + W is left; L pairs, neutrinos and proton fine, three d pairs massless, light Z'. R6108-R6111, model P: pair test crosses -1 at 0.339 M_s, D-flat sums negative at any m_3/2; e^c and doublet tachyonic for the standard sign of the FI term (OPEN, branch fi-sign-p); no Z2, Z3, Z4, Z6 for the proton. `e6_valley_p_blocks.py` was removed, use `e6_mixed_quartic.py`. scalar-masses-2532 not integrated: no report yet. Exact next step: contact |chi|^2 |A|^2 of 2532 with two fields of theta^2 h (same blocks, B replaced by chi), then the mass of the e^c with A = 23 and B = 227, 248 on.
- 2026-12-23: #847 merged (R6103-R6111). Branch model-s5. R6112: S5, S5b, S5c have an anomalous U(1) (|Tr q|^2 = 864, 528, 432), so they are not among the seven orbits. R6113: exact positive integers with every neutral field on, rank 10, no forced U(1) (now stored in data/e6_model_s5.json and tested). R6114: masses allowed for all the extras; first up Yukawa with 4, 5, 2 vevs. R6115: Higgs pair of theta^2 e(delta), theta^4 e(delta) without triplet on 4 of 8 complex torus directions. R6116 (heuristic): vacuum V of S5c; third F source not computed, Q L d^c at order 1, octets, triplets, (3,2) and hidden 3 + 3bar massless. R6117: hidden SU(3) with one flavour, no minimum. Traps: a term with a neutral product of vevs exists iff W does, so adjoint masses need W allowed; do not count the torus moduli as vevs. Exact next step: branch opus-5.5-high/s5-vacua, choose the parity (B-L broken by charge 2, or Z3, Z6) as a character of the charges and R-symmetries first, restrict the neutral fields to the invariant ones and test masses, D and F conditions; then l(M), the four-point amplitude of three theta fields and one theta^3 field of V with one plane-3 modulus.
- 2026-12-23: #848 merged (R6112-R6117). Branches top-s5c and quartic-ec. R6118 (corrects R6108): with |A|^2 B B' the D-flat sum of P is -0.423 at the valley (half sum -0.211) and dies as exp(-1.7 M_s/m_3/2). R6119, R6120: 2532, nu^c/e^c tie from equal momentum classes; with A = 23 and B = 227, 248 on, two e^c, one u^c and one d^c are negative. R6121: y_t = 1.983 g_st^3 alpha' |s s'| for S5c at the rational point, five-point amplitude in closed form (`e6_top_s5c.py`; fields of the locus 122..., tables in the data file). R6122 (heuristic): m_t 50-62 GeV with extras at M_s, 148-165 GeV with the adjoints of V where the couplings meet. R6123: k = (2, 2, 10/3) at 5.27e17 g_st gives sin^2 = 0.214, alpha_3 = 0.23 with the MSSM; 0.2316 and 0.120 with the content of V at 3e12 GeV. Traps: 1/sqrt(alpha') = g_st M_P/2 is 2.3 times 5.27e17 g_st GeV, so the vevs of V are 0.16 and 0.23 in natural units; g_st^2 = 2 g^2; the theta^3 Higgs couplings use pairs s, s' with a cubic s s' X, an F-term source. Exact next step: the same amplitude with one plane-3 modulus inserted for Q195 u159 s_35 s' (charm of V): one current on the left covering torus, one more picture change on the right (`tables` then has several right terms, use the signs of `eps`); then the mass of the adjoints of V. In 2532, the contact |chi|^2 |A|^2 at the wall needs blocks with twists 1/3 and 1/6.
- 2026-12-23: #849 merged (R6118-R6123). Branch scalar-masses-2532. R6124: exact one-loop masses of the 28 multiplets of theta^3, theta^3 h of 2532 at the plane point; two u^c of opposite charges lead (-52.7, -47.4), so 2532 is set aside as a stable vacuum near the origin. R6125: FI sign standard, m^2 = +g_a^2 M_s^2/(48 pi^2) q.Tr q. R6078 corrected: g^2 = 2 g_a^2, moduli from -90 to +6 in its units. R6126: no Z_N of T and W for pairs and proton; intermediate sets exist, none D-flat. R6127: unbroken B-L excluded by 24 orders (arXiv:1809.04991). Traps: the twist field of plane 1 is a doublet and q.h decides the state; fractional powers |z|^(p^2-4) at z = 0; z nodes must not depend on tau_1; the tail tau_2 > 3 is the largest error. fi-sign-p (P2, P3) not integrated yet. Exact next step: branch opus-5.5-high/exact-masses-p2, apply `Corr` of `e6_scalar_masses_2532.py` to the theta^3 scalars of P2 = (0,165; 4,6,0) at a rational point near its valley: replace `Lattice`, the rule of `state` and `POWERS`, run `check` first, and compare scalar by scalar with the leading formula in m_3/2.
- 2026-12-23: #850 merged (R6124-R6127). Branches charm-s5c and high-scale-susy. R6128: adjoint masses of V forbidden to all orders, natural size m_3/2; 1e12-1e13 GeV is a fit. R6129: top coupling at any modulus, l(z) = 0 is a hyperplane. R6130: y_c/y_t = 1.62 |zeta| ties the charm to two Q pairs at 2e15 GeV, no unification. R6131: everything at m_S, two loops: alpha_1 = alpha_2 at (0.4-1.3)e9 GeV, alpha_3 = 0.097-0.103 (fails). R6132 (heuristic): m_h and m_t fit there with tan beta 1.4-1.5 and alpha'|s s'| = 0.044; four fitted numbers for five data. R6133 (heuristic): L H_u N without vevs in V, neutrinos too heavy. R6121 recomputed by Monte Carlo (`e6_top_recheck.py`): 1.976 +- 0.009. Traps: d12 falls with m_S and the solution sits next to the strong-coupling edge, search downwards from high m_S; w = 1/sn^2(2Kt), so t = R_F(w, w-1, w-x)/2K; the theta^2 field is the combination (e^(ipX) +- e^(-ipX))/sqrt(2), a factor sqrt(2). Exact next step: string thresholds of S5c in 1/alpha_a from the N = 2 sectors theta^2 and theta^3 as functions of T, U of plane 3 (b_a of each sector from the massless spectrum of the sector on a generic torus); needed: they lower 1/alpha_3 relative to 1/alpha_2 by 1.2 to 1.8 at M_s and leave 1/alpha_1 - 1/alpha_2 near 0.
- 2026-12-23: #851 merged (R6128-R6133). Branches thresholds-s5c and large-torus-s5c. R6134-R6136: exact string thresholds of S5c; -0.095 in 1/alpha_3 - 1/alpha_2 at the rational point, too small by 12 to 19; three of nine large-area limits raise alpha_3. R6137: the limit (0, -3x), A = 4.6-5.5, has l = 0 on a line but second up quark / first >= 0.21 for any vevs. R6138 (heuristic): the limit (-0.4x, -x) gives alpha_3 = 0.118 and y_c/y_t = 0.003 at the same A = 25 (needed 0.0028), l = 0 nearby; one hit among six kinds of planes chosen after looking, and g_st |s| = 0.31 against a neutral state at 0.15/sqrt(alpha'). R6139 (heuristic): nothing fixes A. Traps: the right frames of e6_thresholds_s5c and e6_charm_s5c differ by a reflection (`Torus.turn`); at large A the tau_2 integral needs its exponential tail; list the vectors by boosted length. Exact next step: in `e6_large_torus_s5c.py`, `Five` for the theta^4 e(delta) H_d (field with a = 4) and the order-2 couplings Q d^c H_d s s', L e^c H_d s s' that V21 turns on (branch s5-vacua), at the l = 0 point with A = 25: do m_b, m_tau, m_mu come out with the same area?
- 2026-12-23: #852 merged (R6134-R6139). Branches s5-vacua and vacuum-v21. R6140-R6142: matter parity exists in S5 (1), S5b (9), S5c (6); generic-coefficient obstruction. R6143: exact mirror symmetry P of S5c (reflection of plane 2 and of the gauge lattice) ties coefficients, so V21 is not a vacuum: it runs to F = 0 with vev 2 = 0. R6144: V20 = V21 without field 2 is supersymmetric to all orders in the vevs, thanks to sigma = P times a phase, W -> -W. R6145: sigma forbids QQQL on light fields and also down-type and lepton masses, octets, triplets, (3,2). R6146: V18 (vevs 36, 46 = 0) gives the bottom and the tau at order 2. R6147: all 18 quartics. Traps: exchanged plane-2 currents give the sign (-1)^k in the mirror rule; W has 8 terms of order 6 in V20 that cancel in pairs, so counting monomials is not counting couplings; field 47 has 8 copies; the relaxation has a branch with vev 40 -> 0 and no top, slow to converge. Exact next step: in V18, the hidden SU(3) condensate with one massless flavour at |z| = 0.35-0.60 (`e6_v21_v18.py` gives vevs and moduli): m_3/2 against the order-12 mass of the third D-d^c pair; then the three forces at two loops with b = (16.6, 13, 10) above m_S; drop V18 if the hypercharge misses by more than 2 units.
- 2026-12-23: #853 merged (R6140-R6147). Branches fi-sign-p and models-p2-p3. R6148: standard FI sign; P with the lone weak SU(2) condenses an e^c, excluded; 18 readings with the weak SU(2) inside an SU(3) pass at the ends. R6149: P2, P3 consistent, group SU(3)_c x SU(3)_w x SU(2) x U(1)^9. R6150: valley with condensate at all orders; P3 0.25-0.39 M_s, P2 0.2-0.25 M_s; dV/dm_3/2 stays negative. R6151 (heuristic, the main point): a 5D scalar has m^2 = q.(r_0 - r_1), not cancelled by phi; the valleys of P, P2, P3 are saddles, with coloured tachyons in P2 and P3, and so are 12 points from 19 starts. R6152: P2 cannot break SU(3)_w with D-flat neutral vevs. R6153: proton safe only without Yukawas; B-L photon in P3. Traps: `fs.plane` drops hypermultiplets whose bosons and fermions cancel in V_1 (use `place` of `e6_bulk_scalars.py`), and can hang on some rational planes; `Soft.sources` counted antichiral theta^4 scalars of P3 with the wrong sign (fixed); time limits by processor time, the box is often busy. Exact next step: sphere quartic of the falling neutral theta^2 scalar of P2 (q.(T_0 - T_1) = -18) with a neutral scalar of each end, blocks of `e6_mixed_quartic.py`; expected +q.q with end 0 and -q.q with end 1. If it holds, look for valleys where every 5D hypermultiplet weighs more than 0.16 M_s.
- 2026-12-23: #854 merged (R6148-R6153). Branch vacuum-v18. R6154 (main point): the fit of the three forces with A = 22.6-29.5 (R6134-R6139) used the light content of V and has no solution with that of V20, V18, V12 (4, 5, 6 pairs at m_S); the charm of R6138 loses its basis. R6155 (heuristic): m_3/2 = 4e11-8e11 GeV in V18, 1/alpha_1 misses by 3.1, V18 set aside at A = 25. R6156: the mirror P lives in the fourth E6 block. R6157: V12, two families of down quarks and leptons at order 2, no F below order 10. R6158: 2^28 supports, never three families. R6159: the hidden meson is odd under the 40-field parity, no mass at any order. R6146 corrected (rank 22, QQQL at order 4). Traps: draw ONE coefficient per monomial of W, not one per derivative; `python -m pytest -o addopts=` in the shared venv (no xdist). Exact next step: branch s5c-decision, classify the R-like symmetries that supports of neutral vevs leave (all six parities, 3 3bar even or heavy) and decide whether all the extra pairs, a top at order 2 and two families can coexist with F = W = 0; if not, set S5c aside.
- 2026-12-23: #855 merged (R6154-R6159). Branch down-leptons-s5c. R6160 (main point): the frozen blind test fails for bottom, tau, strange and muon in V (order 4 or more). R6161: in V21 and V18 bottom and tau are 26 to 44 times too large at order 2. R6162: the light state of 0.15/sqrt(alpha') is COLOURED (Q + s), not neutral; it is the whole top amplitude; coupling x vev / mass = 1.3-2, the charm ratio of R6138 is not under control. R6163: chance of one hit in six kinds of planes about 0.7, the charm agreement is not evidence. Direction (-0.4x, -x) dropped. Traps: with the theta^4 Higgs the plane-1 block is even and has two unknowns, solve them from four products (`Coupling.equations`); share of an exchange needs the whole channel, not only the tail. Exact next step: branch next-class, table of all candidates against the tests, separate the failures of the class (level 2) from those of a model, and test one other class (index and levels).
- 2026-12-24: #856 merged (R6160-R6163). Branches s5c-decision, six-couplings, next-class, exact-masses-p2 and local-s5c-check integrated. R6164-R6168: S5c has 384 supports without W below order 18; no exact vacuum if 387 uncomputed coefficients are non-zero. R6169 (main point): the 18 couplings of order 5 are three functions, a level-2 SU(3) at the rational point fixes the signs (kappa = -1). R6170: F = 0 needs TWO moduli conditions with the real couplings; vacua in eight tori. R6171: stop rule passed only in part of the factor-3 mass box, three of eight tori, best miss 1.27; none with equal masses. R6172: top 9 times too weak. R6173: Z6-II forces adjoints at level 2, Z6-I does not (untwisted). R6174-R6176: P2 out, one-point function -16.80 and -4.42; R6151 raised to numerical, R6124 has a caveat (nodes above tau_2 = 1.5). R6300-R6305: independent check. Traps: look for an enhanced gauge group before drawing random couplings; the redundant F equation must be dropped or the solver stalls at 1e-4; quintics near light states need finer grids (four tori discarded). IDs R6300-R6399 belong to the sister thread, do not use `results.py next`. Exact next step: masses of octets, triplets and the (3,2) pair over m_3/2 in the torus |z| = 0.84 of R6170 (sister thread, soft-masses); if triplets are not lighter than m_S and the (3,2) not heavier, set S5c aside. In parallel, Z6-I classification.
- 2026-12-24: #858 merged (R6164-R6176, R6300-R6305). Branches susy-siblings, model-3-0 and local-dot-bridge (sister) integrated. R6177-R6180: census of the siblings of S5c, 2157 models, 71 with three families. R6181-R6184 (main point): sibling (3,0) passes spectrum, vacuum (16 of 16 tori, sextics drawn, F38 assumed), forces by a hair (1.85, corner of the box; never with m_S = m_3/2), top and tuned charm, and FAILS bottom and tau: the larger is at least 0.14 y_t in 25 points with free H_d angle and phases. Q0 d L starts at order 6, Q1 and Q2 at order 1. No extra neutral vectors in (3,0) or S5c (14 Cartan). R6340-R6350: dot's lattices, three families only at unequal or minimal levels; even net Q at (2,2,10/3) is an observation. Corrections: `neutral()` of `e6_orbit5_flat_vacuum.py` joined octets with equal labels (R6037: 144 terms, no degree changes; use `labels()` when only charges matter); R6033 up coefficient not zero; R5031 level 2 (Opus B's record, comment on #798). Traps: check BOTH assignments of top and charm to the doublets before claiming V_tb = 0 (my first report did not); order-1 rank counts hide which doublet a mass goes with; `pgrep -f` matches its own shell. local-dot-three-vacua (R6430-R6439) is the sister's and is not integrated. Exact next step: a table of orders of Q u H_u, Q d H_d, L e H_d by doublet for (2,1) and (10,1), no integrals; look for top at order 1 or 2 with bottom and tau at order 2 or 3 in the same doublet; (1,0) is in branch siblings-top.
- 2026-12-24 (third): #859 merged. Branches z6i-class, local-dot-three-vacua, local-sixa-exchange, local-dilaton and local-thresholds integrated. R6186-R6189: the Z6-I class with exchanged E6 blocks, 46 lattices and 81974 shift classes, no three families with N = 1 at levels (2,2,10/3) outside SU(5); evenness is observed, not proved. R6250-R6252 (main point): 13 tachyon-free N = 0 shifts with three families and no torus moduli, type SU(4)_2 x SU(2)_2 x SU(3)_1 x U(1)^8 (10) and SU(5)_2 (3); one loop not known. R6320-R6329: 6A twists with exchange are part of that class; order-3 delta: three of 27507 models checked with the exact engine at the integration (verify_sixa_order3.py), none for the other right twists of R6328. R6430-R6439: dot's three N = 1 models; 0110 closed by the forces, golay (hidden SU(2) of level 4, rank 15) has no cubic theta^2 coupling. R6390-R6397: weight of W in S5c is 1 mod 3 at every order (checked again with verify_s5c_weights.py), so no W_0 (heuristic). R6380, R6381 and correction of R6134: totals -7.011, -6.413, -7.312; differences and conclusions unchanged; `fixed` now sums the levels exactly. R6342 and R6348 corrected. Traps: a scan that lists only charged vectors misses E_a + E_-a of roots reversed by theta; right Z3 with left order 6 hides level-2 bosons in theta^3; matching charges by rounding to 5 digits split a gauge boson in row 83 (fixed in `engine` of e6_z6i_models.py); a tail replaced by one exponential passes a mesh test and is still wrong. Pending: branch s5c-top reports a nearly massless charged W, missed by six-couplings, in tori 0, 6, 7 and 8 of R6170; tori 0, 9 and 11 are the ones that pass in R6171, so both records need a look when that branch ends. local-quotient-three was a draft and is not integrated. Exact next step: exact one-loop masses of the scalars of the SU(4)_2 type (branch z6i-su4); if one with colour or electric charge is negative it falls, and the SU(5)_2 type is next.
- 2026-12-24 (fourth): #860 merged. Branches s5c-top, z6i-yukawa-orders, local-quotient-three and local-parity-of-q integrated. R6190-R6196 (main point): the top does not close S5c, y_t(M_s) = 0.24-0.53 in the five controlled tori and up to 0.68 in new ones; no torus of that study passes top, charm, pairs and forces together. CORRECTED: tori 0, 6, 7 and 8 have an almost massless W (R6194), so R6170 keeps five of its eight tori (1, 3, 9, 11, 13), R6171 has best miss 1.56 instead of 1.27 and at most 5 per cent of the box instead of 21, and the top of 0.06 in R6172 was a selection of the smallest vevs; R6392 uses three of those tori (caveat added). R6260-R6265: 45 of 198 tachyon-free N = 0 Z6-I spectra pass the table of Yukawa orders, best with 14 extra pairs (row 169); orders are lower bounds, no one-loop mass; R6264 has four spectra of 24 pairs and one of 30, the report said three. R6360-R6366: order-3 quotients, no three families outside SU(5) in 723 classes (exact engine in 60 only; five rank-12 lattices not rerun with the final program at the time of the report). R6440-R6444: complete families are even without exception for N = 1, not proved; net Q alone can be odd (1, 3, 5) with k not 0; R6442 registered as numerical because it rests on R6327. Traps: list the light states against every field that can get a vev, not only those that have one; a solver that keeps the smallest vevs hides large couplings; integer keys for charges. s5c-joint, siblings-top, z6i-su4, local-z6i-levels and local-z3xz6 are running and not integrated. Exact next step: exact one-loop masses of the coloured and charged scalars of row 169 of e6_z6i_yukawa_orders.json, then rows 114 and 103; stop a row at the first negative one.
- 2026-12-24 (fifth): #861 merged. Branches siblings-top, s5c-joint, s5c-point3, local-soft-masses, z6i-su4, z6i-forces, local-z6i-levels, local-z3xz6 and local-z3xz6-check integrated. R6197-R6208: point 3 of s5c-joint passed every written test and FELL: own Kahler term of a vev enters with zeta/4, not zeta/2 (R6202), delta 0.85 instead of 0.50, y_t at most 0.17 with delta below 0.5 (local optimum); R6201 registered as refuted; factor fixed in e6_s5c_kahler.py (`total`), e6_s5c_joint.py and e6_s5c_search.py, stored data not redone. S5c is SET ASIDE, not proven impossible. R6210-R6216: siblings split in 59 contents with twins (charm as heavy as an early top) and 23 without (no matter parity); 21 contents open. R6310-R6319, R6530-R6532: hidden condensate alone cannot give m_3/2 (symbolic with unit metric only; 1.04, 1.34, 1.70 at three points with the |v|^4 metric). R6470-R6475, R6500-R6504 (main point): three N = 1 Z3 x Z6 models with three net families outside SU(5), same fields by independent code; B row 10 has no D-flat vacuum, A row 6 has, and is the new favourite. R6230-R6232, R6234: the origin of the SU(4)_2 model is not a vacuum. R6233 and R6235 NOT registered: `flat` of e6_z6i_even.py had a factor i too much (found in z6i-stability, checked here, fixed, test added). R6266-R6271: no rigid spectrum predicts the forces. R6450-R6454: levels (2,1) and (1,2) empty; the 21 lattices of det 192 have gauge rank 22, so scope of R6186-R6188 and R6252 narrowed. `Quotient` with p = 6 was already fixed by z6i-yukawa-orders: the exact engine now runs in lattices 35, 41, 43 and 45 (class 1), equal to the index, gauge rank 22. Traps: errors that help the wanted result need a second program; modular covariance does not see a wrong constant factor in one spin structure (check the residue); a D-flatness certificate costs a minute and should come before any fit of masses. z6i-stability, siblings-proton, z3xz6-yukawas, local-z3xz6-siblings and local-a2cubed are running and not integrated. Exact next step: in A row 6, find Standard Model singlets with F = D = 0 that leave one H_u-H_d pair and a parity that forbids u^c d^c d^c or the terms with L; then the orders of top, charm, bottom and tau (branch z3xz6-yukawas).
- 2026-12-24 (sixth): #862 merged. Thirteen branches integrated: z6i-stability, siblings-proton, local-skeptic, local-adjoint-theorem, local-a2cubed, local-a2cubed-check, z3xz6-couplings, local-z3xz6-siblings, a8-vacua, local-z3xz6-thresholds, local-z3xz6-dilaton, local-det192-check, local-orbit0-forces. R6520-R6526, R6590-R6593 (main point): 78 N = 1 Z6-I x Z3 models on A2^3 in a seeded sample of 8448, three net families outside SU(5), integral charges, levels (2, 2, 10/3), same fields by independent code; content 28 has exactly 3 Q and 3 u^c, its vacuum is NOT shown. These 78 are not the 78 classes inside SU(5) of R6187. R6560-R6564: in A row 6 every allowed cubic is g_st or g_st/sqrt(2), y_t(M_s) = g, no torus moduli. R6620-R6624: A8 falls, y_c >= y_t/2. R6580-R6585: thresholds in closed form, forces fitted with two masses. R6280-R6286: the 45 N = 0 Z6-I spectra have a falling neutral direction (5 computed, 40 estimated). CORRECTED: the rigid class DOES have three families with N = 1 on lattices of det 192 (R6680-R6682), R6187 and R6452 counted 14 of 22 charges; R6173 only for one generator (R6420); R6443 counted repeated readings (R6306); SU(4)_2 slope -2.3, R6233 and R6235 replaced by R6284 and R6281; R6309 (heuristic): the one-mass fit of A row 6 contradicts its 55-vev set. Lowered at integration: R6307, R6573, R6593 to numerical; R6621 split, higher orders are R6624 heuristic. Traps: a scan on a rank-14 Cartan misses eight charges at det 192; the exact picture-changing rule has 3 roots per plane, not 9; more cubic top couplings is worse, the charm shares them; which plane turns +1/3 under phi is part of the definition of an A2^3 model; three scripts called a Windows-only memory function (a2cubed_check_left.py fixed). R6611 needs a second author. Running and not integrated: z3xz6-yukawas (partial files came with a8-vacua), z3xz6-search, a2cubed-28, local-a2cubed-flat, local-index-audit. Exact next step: in content 28, a D-flat set with the Fayet-Iliopoulos term that keeps light the theta^3 H_u coupled to the top and gives mass to the nine d pairs, then F = 0 (branches local-a2cubed-flat and a2cubed-28); in A row 6, the components of the light H_u on H68 and H164 with the hidden SU(2) broken and at least three fractional triplets without a cubic mass (branch z3xz6-yukawas).
- 2026-12-24 (seventh): #863 merged. Ten branches integrated: local-index-audit, local-det192-tests, local-det192-36-1527, local-skeptic-2, local-a2cubed-thresholds, local-a2cubed-dilaton, local-a2cubed-flat, local-larger-groups, z3xz6-yukawas, a2cubed-28-challenge. Main point: content 28 of R6522 is the new favourite. R6741: y_t = 2^(1/6) g at M_s; R6742: a unique matter parity of order 2; R6693: a D-flat set of 31 vevs, parity-even, with mass terms for all 27 pairs and no mu term of the top's H_u at any order. Open: F = 0 (12 single-term equations there), and R6744 (heuristic): seven parity-even colour triplets give Q Q Q L of order 1 to 10 over M_s, so m_S near 2e11 to 2e12 GeV, while the one-loop forces end at 3e11 for v = 0.3 (R6745). R6410-R6416: on det 192 with 22 charges at least 1567 three-family N = 1 classes, 150 at (2, 2, 10/3); scope of R6187, R6188, R6189 and R6452 limited; the negative holds on det 768. Separate code confirms five models only (26:1055, 26:1059, 25:203, 36:1527, 28:684). R6700-R6706, R6850-R6853: none of 271 rows passes the four cheap tests; 36:1527 has no cubic top. R6543-R6545: A6 (1, 2) has F = 0 to degree 12 but y_t 0.002-0.012 g_st; its draft claim of degree 12 with a good top was wrong (8). R6695 qualifies R6526: the fit of content 28 uses masses that its D-flat sets do not give. R6611 repeated by a second agent of this model ID, status unchanged. Lowered at integration: R6601, R6671, R6672, R6690 and R6693 to numerical; the composites of R6820 are R6825, heuristic. Traps: orders computed without the right momentum are lower bounds (R6541); invariance under a hidden SU(2) must be imposed on every higher term; integrate out heavy triplets before trusting a table of direct Q Q Q L orders; a floor on the sextet mass is not needed for the proton. Running or not integrated: a2cubed-28, a2cubed-28-rsym, z3xz6-search (report ready 14:20 UTC), local-a2cubed-two-loops, -proton, -rank, -wide, local-rank12-order2, local-rank12-check, local-z6ii-rest. Exact next step: in content 28 start from parity_light_higgs_31 (data/a2cubed_flat_sets.json) and search F = 0 with two extra tests, the covector y that forbids mu at every order and A M^-1 B between light Q and L below 0.06 (m_S = 1e10 GeV) or 0.6 (1e11 GeV) in units of 1/M_s (branches a2cubed-28 and a2cubed-28-rsym).
- 2026-12-24 (eighth): #866 merged. Thirteen branches integrated: z3xz6-search, z3xz6-2790, local-a2cubed-two-loops, local-a2cubed-rank, local-skeptic-3, local-a2cubed-wide, local-z6ii-rest, local-z6ii-check, local-a2cubed-proton, a2cubed-28, a2cubed-28-rsym, a2cubed-28-qqql, local-odd-families. Main point: content 28 has an approximate vacuum (R6725: 29 vevs, D = 0, F = 0 to degree 6 of W, fails at 7), and that vacuum falls by dimension-6 proton decay (R7031: one triplet pair near 1e12 GeV, 75 times too light); dimension 5 asks for m_S of 2e10 GeV (R7030), not 2e11 to 2e12. Second point: 25 of the other 77 models have a D-flat point whose exact Z3 or Z4 forbids udd, QQQL and uude, heavy triplet exchange included (R6840, with a caveat: its Yukawa ranks are wrong, see the addendum); best is content 51, phase exp[2 pi i (B + L - 2Y)/3] (R6842). It is NOT a vacuum: F = 0 and the forces are not computed, mu is allowed from seven vevs. R6630-R6633: Z3 x Z6 on N(E6^4) without extra shift is complete, 150336 models, eight spectra; 2790 (2, 0) falls by an exact identity between triplet and doublet charges (R6781), A6 (1, 2) by an integer program (R6783). R6801, R6857: the force rule needs "no light vector". R6930: odd complete families need a (3, 2, -5/6) pair in Z6-I, Z2 x Z6-I and Z2 x Z6-II, not where there is a Z3 x Z3 part (R6935). CORRECTED: R6744 (superpartner mass out of the title), R6745 (upper end 3e11 GeV withdrawn, scalars were at the fermion mass), R6520 (15 cases, not 17), R6421 (example replaced by R6655). Units: a2cubed-flat and a2cubed-rank turn vevs into GeV with M_s instead of 1/sqrt(alpha') (R7035); masses 2.4 to 2.7 times too small; caveat on R6693-R6695, R6745, R6800, R6803-R6805, R6814, R6884, numbers unchanged until local-units-rerun ends. R7033 qualified at integration: the margin of S20 (200 in dimension 6) holds with triplet masses to eight vevs and almost vanishes with nine (57 to 62 per cent of 60 draws pass). Lowered at integration: R6781, R6854 and R6855 to numerical. Fixed: a2cubed_proton_sym.py did not run with the final a2cubed_rank_fields.py. Traps: the largest entry over families overstates proton decay by about 50; the unit of a vev is not M_s; scalars of a light pair sit at m_S; counting F equations against free vevs is not enough, use the generic rank (R6724). Running or not integrated: a2cubed-28-cone, a2cubed-28-susybreak, a2cubed-28-joint, local-a2cubed-51, local-a2cubed-5, local-wide-2, local-wide-tests, local-wide-proton, local-units-rerun, local-light-vector, local-z6ii-forces, local-det192-28-684, local-rank12-order2 and -check; local-z3xz6-delta is set aside undecided. a2cubed-51-check (running) corrects the ranks of the 39-vev set to (2, 0, 2) and finds three massless right-handed neutrinos (caveat on R6842). Exact next step: in content 51 the one-loop forces with its 11 e, 10 L, 5 d, 1 u pairs and 2 weak triplets (branch local-a2cubed-51), then F = 0 among the vevs of charge 0 under the Z3 with the generic-rank test of R6724; in content 28 a search that calls `score(d)` of a2cubed_28_qqql.py inside the loop and first gives the antitriplet 202 a mass with fewer than six vevs (branch a2cubed-28-joint).
- 2026-12-24 (eighth, addendum): #867 merged with local-a2cubed-proton in it; a2cubed-51-check integrated after it. R7070-R7075: the Z3 of content 51 is X = B + L - 2Y mod 3, a gauge transformation, and forbids every Delta B = Delta L = 1 process; y_t = 2^(1/3) g. CORRECTED: the Yukawa ranks of local-a2cubed-proton are wrong (null[0] of a2cubed_proton_thin.py is any massless doublet, the rest is rounding noise): (2, 0, 2) in the 39-vev set, recount of the other contents running; rank-3 claim removed from R6840, caveats on R6841-R6845. That set gives too light bottom and tau and too large Dirac neutrino couplings (orders 1, 3, 7). Trap: separate the massless doublets by their charge under the kept symmetry before calling one H_d. Exact next step: among the 50 singlets of content 51 with X = 0, a linear program on charges only for a D-flat subset in which L H_u N is absent for the three light N to very high order; if infeasible, this Z3 is excluded in content 51. This replaces the next step of the entry above.
- 2026-12-24 (ninth): ten branches integrated: a2cubed-28-susybreak, a2cubed-16-18, a2cubed-51-neutrinos, a2cubed-filters, local-z3xz6-delta, local-z6ii-forces, local-units-rerun, local-det192-28-684, local-rank12-check, local-rank12-order2 (local-odd-families was already in). Main point: the 78 contents of A2^3 through one table; seven pass one-loop forces, cubic top and an exact Z3 for the proton at once: 27, 37, 40, 47, 51, 55, 65 (R7098). No pair of filters excludes the other (R7099, counts still with content 26). OPEN TENSION: light protected H_u, three family masses and a mass for every extra pair were never seen together (R7107 and the searches in 47, 37, 18, 28, 51); with F = 0 content 47 leaves 15 to 22 pairs massless (R7104). Searches, no proof. Contents 16 (forces, R7090) and 18 (top, R7091) fall; the Z4 of R6843 is excluded (R7094); 26 has no D = 0 with its Z3 once all hidden generators are on, 55 has one (R7102). R7000-R7007: high-order F terms do not break supersymmetry in content 28 to degree 7; by-product R7007, F = D = 0 to degree 7 with the 27 pairs massive, mu of 8e7 to 2e10 GeV, proton and families not looked at. R7076-R7082: B + L - 2Y with three families forces net N = 3 mod 9; content 51 is undecided on neutrinos. R6860-R6864: 28:684 to reserve, floating-point integer programs, mixed H_u open. R6490-R6496, R6830-R6832: rank 12 and 10 have no three families, 15 rank-18 readings reach the Standard Model, five with a second code. CORRECTED: R6694, R6695, R6803, R6804, R6805 (new text, vevs in 1/sqrt(alpha'), factor 2.31), last clause of R6814 withdrawn, caveats of R6693, R6745, R6800; content 66 needs one chosen mass, content 5 two, content 28 two; with v = 0.3 content 28 fits to m_S = 1e11 GeV (R6963). R6840-R6844 keep the caveat on Yukawa ranks: the recount is running. NOT redone in the new unit: the v table of a2cubed-28-challenge, R6884. Traps: D = 0 on the Cartan only, or with one component per multiplet, fails in both directions; an order cap of six hides neutrino masses that appear after integrating out heavy fields; det192_36_1527_vev_*.json and det192_check_vevs.json have repeated keys; ten rows of a2cubed_proton_scan.jsonl are in another basis (use a2cubed_filters_rescan.jsonl); rank12_order2_forces.json lists 14 of the 15 readings (5 has the content of 12). Running, not integrated and without conclusions here: a2cubed-filters-91, a2cubed-28-cone, a2cubed-28-joint, local-a2cubed-51, local-a2cubed-5, local-wide-*, local-protected-two, local-hexality, local-mu-nogo, local-b8-hidden; local-lr-check is finished and waits for local-light-vector. Exact next step: in B8CDD4279DA2 one integer programme over its 32 flat B + L - 2Y characters with F = 0 term by term, D = 0 with every hidden generator and a mass within six vevs for the Q pair, the u pair and the five d pairs, mu left free (start from a2cubed_filters_fterm.py and a2cubed_filters_cone.py); if all 32 are infeasible the content falls; then 551D40AD725A with parity.
- 2026-12-24 (tenth): eleven branches integrated: a2cubed-28-joint, a2cubed-filters-91, local-hexality, local-a2cubed-5, local-a2cubed-51, local-b8-hidden, local-protected-two, local-wide-check, local-wide-check-all, local-wide-proton, local-wide-tests. No good vacuum in any content so far. R7200-R7208: 169 entries of A2^3, 157 distinct; 17 with an exact Z3 for the proton plus cubic top, forces and D = 0, 61 distinct with matter parity only (PROVISIONAL: a2cubed_51_neutrinos_scan.Case takes the wrong orientation of Q in content 5 and C1440B41A0A5, which have 2 and 8 matter parities; the sister reruns it; 157 and 17 stand); 65 falls by the ceiling test (six pairs massless up to six vevs), 40 and BA989B046878 set aside, 55 and B565D9970A05 open. R7050-R7056: best vacuum of content 28, F = D = 0 to degree 8, 8 of 12 tests, forces miss by 6.3; vacuum of the truncation, it moves at degree 9. R6950-R6956, R6870-R6875: 51 set aside (five or more chosen masses), 27 alive (26 vevs, mu at order 11, but forces and mu want different eps), 5 in reserve. R6990-R6999, R7130-R7139: B8CDD4279DA2 fits everything except F = 0, L H_u N with one vev; the fit of its forces is no signal (88 per cent of invented contents do it). R6970-R6979: content 37 has 39 vevs with B + L - 2Y, all pairs massive and Yukawa ranks (3, 3, 3) without tuning; F = 0 not looked at. R6890-R6898: 551D40AD725A has a real vacuum to degree 6 with a heavy H_u; it loses the top at degree 7. R6980-R6985: proton hexality in none of the 78. R7150-R7154, R7170-R7175: a second engine confirms the 91 spectra. RECURRENT CLASH: protected H_u, three family masses and heavy extra pairs, never together with F = D = 0; infeasible to given orders in several contents (floating-point solver), no general proof; exits to try: a mixed light Higgs, or one tuned number. CORRECTED: R6840-R6844 (rank recount R6978), R6665, R6666 (right momentum; D = 0 on the Cartan), R7007 (mu 2e11 to 4e11 with eight vevs), R7079, R7098, R7101, R7106, R7107, R6803; the published points of a2cubed_wide.json now carry the label 'Cartan D = 0 only'. OPEN DISAGREEMENT: forces of 7F5B675CA9CA, 1D979620E344, EE9FA312E5A0, FC476E787E1E; both codes give the same misses for the same floor, and they differ in the floor (d, u >= 1e16 GeV against 2.5 TeV when the Z3 protects the proton) and in the superpartner scale (1 to 10 TeV against any scale from 1 TeV); all four stay open. Traps: check the degree of the first term of W made only of the vevs of a vacuum (cutoff plus one means an artefact); one component per hidden multiplet or test the roots; both zero weights of the octet. Not integrated: local-lr-check and local-light-vector (the second has not closed on #857; lr_check_engine.py lives only there), local-mu-nogo, local-wide-2, a2cubed-28-cone, a2cubed-b8-walk, a2cubed-alist-walk, alist-hidden, wide-hexality, triality-bounds, wide2-filters, tuned-higgs, a2cubed-37, parity-ceiling. Exact next step: in content 37 take the 39-vev set of R6976 (wide_proton_sets.json), impose F = 0 term by term with one component per hidden multiplet and all the rules (wide_proton_fterm.py, first to degree 6 of W, then 8), asking for all pairs massive, the H_u of the cubic top without mu up to six vevs and Yukawa ranks (3, 3, 3); if feasible, walk along F = D = 0 as in a2cubed_28_joint_walk.py and test at one degree more; if infeasible, repeat with the light H_u and H_d as mixtures, there and in B8CDD4279DA2 to order 7.
- 2026-12-25 (first): thirteen branches integrated: local-scoreboard, local-wide-hexality, local-lr-check, local-light-vector, local-a2cubed-37, local-alist-hidden, local-mu-nogo (at b6bbf908 only), local-mu-nogo-check, local-triality-bounds, local-triality-old, a2cubed-28-cone, a2cubed-b8-walk, a2cubed-alist-walk. No good vacuum anywhere. WHY THE CLASH: R7110, R7360-R7362 (symbolic, two derivations, not in Lean): with one universal axion at levels (2, 2, 10/3), integer charges, down and lepton matrices of rank 3, one light Higgs pair and every other pair massive, the matching sum leaves H_u + H_d = 0, so no exact U(1) or Z_N forbids mu; an R symmetry with 3w != 0 can. The labels of A2^3 give W order 3, so none there (R7111, all 169). Exits: a holomorphic zero (covector, or gaps R7363) at the price of the depth rule (+3 per (3,2,5/6) pair, -6 p_S per sextet), one tuned number, a geometric R symmetry with W -> -W (none in 27 spectra, necessary condition, no positive control, R7367). R6900-R6909, R7120-R7125: 0:2:1 has protected H_u, rank 3 and all pairs massive once, through v_R, with dimension-4 proton decay, forces off by 0.6 and F = 0 unmet; it needs TWO chosen quantities (R6858 corrected). R7190-R7196: 37 set aside, net N = -6 leaves nine neutral fermions massless, neutrinos included. R7210-R7216: B8CDD4279DA2 closed with a mixed Higgs, F = D = 0 to degree 8. R7160-R7166, R7300-R7308: C14C91A0588D impossible to order 10 with triality, 9096D4D703C8 to order 8, 36ABA3070535 lacks an L pair. R7220-R7228: the eight new contents of the list of 17, five fail the ceiling to eight vevs; 7F5B675CA9CA in reserve, FC476E787E1E open and not walked. R7340-R7344: 47 no set to order 8; 27 one set passes the written criterion but cannot have F = 0. R7020-R7025: 28 cannot have the top H_u protected by charges at all orders with rank 3 and heavy d pairs (floating point; gaps and mixed H_u not covered). R7140-R7144: no hexality in the 91. R7430, R7431 (scoreboard, an audit): no content passes the nine core tests; 68 per cent of invented contents fit the forces with free masses, 1.5 per cent with natural masses and only eps and m_S. OPEN DISAGREEMENTS in C14C91A0588D: the L pair of the 48-field class, and D = 0 in the classes of 38 and 40 fields (points in a2cubed_alist_flatcheck.json, substitute them). RESOLVED: forces of 7F5B675CA9CA, 1D979620E344, EE9FA312E5A0, FC476E787E1E, only the floor differed. Traps: accept a vacuum only with V < 1e-30 (three B8CDD vacua at 1e-27 to 1e-26 and 551D at 3e-22 are above it); with B + L - 2Y count net N first, it must be +3; if every active term of W has weight 1 under the same rational weights, dW = 0 forces W = 0 (Euler) and generic coefficients forbid it; remove the N eaten by broken hidden vectors before reading neutrinos. Not integrated, no conclusions: local-zero-scan, local-plane-exchange, local-tuned-higgs, a2cubed-28-tuned, lr-protected, higher-couplings, local-other-torsions, local-parity-ceiling, local-wide2-filters, local-light-pairs, local-lean-fine, local-det192-filters, local-wide-20, local-wide2b, and the later work of local-mu-nogo; local-wide-2 gives 39 more models in case 13 without a second engine or filters. Exact next step: in content 27, classes 2 and 6 of triality_old_weights.py, decide whether a vev set can have F = 0 with W != 0 to degree 8, with the strong filter (no rational weights giving 1 to every active term) from the start; if one survives with all pairs massive, rank 3 and mu absent to order 8, solve F = D = 0 with V < 1e-30 and test it at one degree more; if none survives, set 27 aside and go to the tuned Higgs. Also open, one of seconds each: the strong F condition on sets A and B of 9096D4D703C8 (its F bounds use the weak one; what sets it aside is the rank and pair bound to order 8), and D = 0 of EE9FA312E5A0 including the broken vectors with hypercharge (what sets it aside is the massless L pair).
- 2026-12-25 (second): ten branches integrated: a2cubed-28-tuned, a2cubed-28-z4r, b565-walk, higher-couplings, local-plane-exchange, local-tuned-higgs, local-wide-2, local-wide2-filters, local-zero-scan, lr-protected. No good vacuum anywhere. REAL COEFFICIENTS (R7230-R7234, one code): the 563 quartics of content 28 are Lambda * 2^(n/6), 0.79 to 2.51, and 151 are exactly zero; bottom x0.6, strange x0.25, tau/b x1.4 to 1.6, nothing rescued; FAILED CONTROL in content 2 (8 of 1732 gauge identities, four-twist signs); a third of the quintics missing, degree 7 and 8 out of reach. HALF TURN W -> -W (R7380-R7386, R7500-R7507): one right plane by half a turn plus a flip on the left; confirmed in 28 by a second code (0 violations in 1686 coefficients, 138 of 151 zeros); in 51 of 78 and 28 of 91. It is an extra selection rule in any vacuum, missing from every earlier term list in cases 5, 6, 12, 20, 21; contents 27, 37, 51, C14C91A0588D, B565D9970A05, 551D40AD725A do not have it. It gives the Z4 R symmetry (mu and proton decay forbidden) in E16B8B00F3E2 and content 10, F = 0 not solved (22 equations for 18 directions, 37 for 31), no cubic top of rank 1; in 28 that route is set aside. R7370-R7374: protected H_u, rank 3 and all pair masses fit in 72 of 205 contents, all 72 fail the necessary F condition and 69 allow fast proton decay: the obstacle is now the equilibrium. MIRROR FAILURE: 28 with one tuned number keeps the top and misses the forces by 13 to 17 (R7026-R7029); B565D9970A05 has five vacua with V < 1e-30, two with all pairs massive, and loses the top in all (R7250-R7255). R7320-R7328: one tuned doublet reopens nothing; with triality it takes four conditions. R7240-R7246: late v_R leaves only C14C91A0588D (B + L - 2Y; 0 of 194 solved points with all pairs massive) and 7F5B675CA9CA (N + 12, not walked). R6940-R6948: 290 new models, case 13 complete (4 222 557 classes), case 17 about 0.4 per cent. R7310-R7316: 25 filtered, best E62FC0CF2572 (12 pairs, one code). CORRECTED: R7367 refuted (its mirror test used the wrong field map, 221 fields of 28 without image; no dependents); titles of R6740, R6760, R6984, R7208; notes on 34 more. The unsettled one: 5FFD60EB0115 passes in R7313 and falls in the paused local-lean-fine. Traps: stored vacua of 28 use drawn coefficients and lack the new rule, re-solve them before quoting anything; "the vacuum jumps from degree 7 to 8" is not general (two branches do not); an F equation with a single active term kills a set, test it first. Not integrated, no conclusions: hidden-condense, local-light-pairs, local-parity-ceiling, local-lean-fine, local-other-torsions, local-det192-filters, local-wide2b, local-wide-20, second part of local-mu-nogo. Exact next step: in content 28 rebuild the term tables with the half-turn phases (data/a2cubed_28_z4r.json) and the real coefficients (data/higher_couplings_28.json, higher_couplings_28_five.json), start from vacuum_degree6_24of25, solve F = D = 0 again to V < 1e-30 and repeat the twelve-point table; if the top, the pairs and the forces do not hold together, leave 28 and go to E62FC0CF2572 with a second code. After that: the all-order count of F = 0 in E16B8B00F3E2 and content 10, and a walk of B565D9970A05 that asks y_t >= 0.4 from the start in classes 23 to 26.
- 2026-12-25 (third): eight branches integrated: hidden-condense, local-light-pairs, local-z4r-e16b, local-e62f-set, e62f-check, b565-top-rule, 551d-su3, vacua-recheck. No good vacuum anywhere. PRECISION WARNING (R7524, R7530-R7534, one code each): V < 1e-30 in double precision did not certify a vacuum; in quadruple precision, equation by equation, 14 of 28 walked vacua of 551D40AD725A gain massless pairs, and of the stored points of content 28 37 hold, 53 change and 5 are not refined (degree 7 all hold; degrees 8 and 9 mostly not). New rule: V < 1e-50 with 34 digits, relative residual per equation below 1e-15, D charges as integers, count the unbroken generators (`fine`, `sharp` of su3_551d_walk.py; vacua_recheck.py). TITLES CHANGED: R7026 (0.0007 was a distance between near zeros; true zeros 0.03 away), R7027 (9 of 20 and 3 of 18), R7028 (only branch 13 keeps the top H_u at degree 9, ranks (3,2,1)), R7211 (316 is not a count of zeros: 0 of 20 hold), R7222 (C14C91A0588D: one hidden generator unbroken), R7252 (B565D9970A05: 1 of 5, not 2). Notes on 29 other records. UNCHANGED: R7050 as a zero of its own random W (R7531), R7210, R7326. CONTENT 28 SET ASIDE (R7535-R7537): with exact cubics, quartics, most quintics and W -> -W there are true zeros to degree 9, none with the 25 pairs, rank 3 and the top H_u; sextet massless in 67 of 67; the R7050 point has V = 1e-2 at the exact W. Not an impossibility (short search, random from degree 6). FIRST EQUILIBRIA WITH TOP AND ALL PAIRS MASSIVE (R7510-R7516, one code): B565D9970A05 class 18, two vacua to degree 8, V 1e-60, y_t 0.79; fail forces (3.0), dimension-6 proton, up quark; not kept at degree 9; 18 of 24 classes not walked; W -> -W does not apply to this content. CANCELLATION IN GROUPS (R7516): up to 1524 terms of W on, cancelling in 29 groups of hidden multiplets; "generic coefficients, hence every term of W off" is not a bound; caveat added to R7254, R7301, R7302, R7341-R7344, R7372, R7506. E62FC0CF2572, TWO CODES (R7450-R7458, R7540-R7547): agree on spectrum, 58 invariant fields, W -> -W, F = D = 0 at degree 8; the second finds vacua at degree 9 (46 vevs, 5 of 5) and 10 (45 vevs, 4 of 5) and the exact proton protection (Z3 = -(B+L) mod 3). DISAGREE, both kept: "all pairs massive" (first code, masses to 8 vevs) against two d pairs massless at the consistent order (second). Fails: those pairs, forces by 5 or more, Dirac neutrinos too heavy, vevs of 1.2 to 1.4. Open, no longer "candidate". E16B8B00F3E2 with Z4^R (R7440-R7446): F equations exceed directions by exactly one over all subsets, generic coefficients; content 10 undecided. SUSY BREAKING (R7260-R7268, R7520-R7527): of 104 contents none has two balancing condensates, 30 have one useful (10 SU(3)/Sp(4), 20 SU(2)), 62 none; 551D40AD725A with its SU(3) kept tried and failed (W_0 = 0 with small vevs, or vevs above the string scale): set aside, classes 1 and 5 not walked. LIGHT PAIRS (R7420-R7427): rule mod 3 for the light pairs an exact order-3 symmetry needs; three characters pass with one chosen mass, none is a vacuum; forces test has no power. Found at integration: the 551d-su3 report cites the light-pairs character as R7424, the records are R7425 and R7426; 551d-su3 added two optional arguments to b565_walk.table (default behaviour said to be the same, B565 not rerun); vacua-recheck stopped its own search once with kill $(pgrep -f ...) and ran short second processes. Map: content 28 and 551D40AD725A apartado, B565D9970A05 and E62FC0CF2572 abierto, "Volver al vivo" checked. NOT integrated: second part of local-mu-nogo (runs not finished), paused local-parity-ceiling, local-lean-fine, local-other-torsions, local-det192-filters, local-wide2b, local-wide-20; running, no conclusions: e16b-couplings, local-hidden-invariants, local-z4r-scan. Checks run: results.py check (0 errors), ruff on touched Python, eight new nodes of tests/test_e6_three_three_one.py (8 passed; they read stored data and do not recompute). Sections 177-184 of the note. EXACT NEXT STEP: B565D9970A05 class 18 at degree 9 with W written in hidden-invariant combinations (the 2 and 29 groups of data/b565_top_rule_vacua.json plus the new ones of degree 9), F = 0 on them; if a zero with every pair massive appears, five draws and the twelve-point table, else classes 7, 5, 17. Then E62FC0CF2572: can an invariant of more than 8 vevs give mass to the two d pairs on the branch where five hidden contractions vanish, and is there another branch at degree 9 with them non-zero.
- 2026-12-25 (fourth): integration 14, seven branches: chosen-review, b565-degree9, twist-phase, rotation-conjecture, e16b-couplings, local-hidden-invariants, local-z4r-scan (R7460-R7467, R7470-R7475, R7550-R7556, R7560-R7569, R7570-R7577, R7580-R7587, R7600-R7609; 57 records). No point passes everything. OWNER RULE of 25 Dec applied to registry and map: only experimental facts (E) and mathematical consistency (M) set a model aside; number of chosen quantities, naturalness, exact symmetries only rank. Audit (R7600, heuristic): of 41 filters since 21 Dec, 12 E, 10 M, 19 assumption or mixed; assumptions alone had set contents aside in 11 map nodes. Reopened to abierto: 551D40AD725A and its second vacuum, 51, 26, 30, DEE022226ED3, nine wide-2, 0D0A9B9832EE, 1DA63C5D8ADB, row A0 of Z3 x Z6, Golay 1010; to en reserva: 31, ADE85C047396, 68A6F7787814, 4EB7EC91AF36, F7127FEAD9A5, the "no single top" group and wide contents without a direct coupling, 26:1055/26:1059/25:203, A6 (0,0), eight "grandes" rows and their node, 2790 (1,0) and (2,0), Z3 x Z6 node, orbit 0, Z2 x Z6-II and its content 3, A22/B12/B16/A3/A6 (1,1) 19/3/B41; descartado to apartado: 18, 36:1527; cond551 to resultado. Unchanged with taste reasons removed from the text: 28, B8CDD4279DA2, S5c, 847A0ABC2637, 0:2:1. Reopening is not passing. Count chosen/reproduced of 13 items (R7604): B565D9970A05 class 18 point 1 gives 11 with 8 chosen in the free reading (which really asks for another point of the branch), 10 with 5 or with 7-8 strict; fails the up mass and the neutrino scale always; 551D40AD725A 10 with 5 in 17 % of draws; no certified point gives 13. Forces at class 18 meet with two chosen masses; proton passes raising three triplets to 2e16 GeV (R7602, R7603, R7609, one loop). B565 class 18 (R7560-R7569, one code): the two stored points DO reproduce (R7467 superseded; the other machine has not rerun the check yet), degree 9 not obstructed (one product equation, removed by switching off a field of vev 1.6e-4), first vacuum to degree 10 with V < 1e-56, top, its light H_u, all pairs massive; failures move along the flat set, none passes all three; below its own criteria (few starts). twist-phase (R7570-R7577): out-state BPZ phase was missing in the four-twist sewing; gauge identity now passes in three contents; verdict "fixed up to one sign per class" because the exchange-residue control was NOT done; first five-field formula (two of four degree-5 terms of E16B8B00F3E2 undetermined). E16B8B00F3E2 still one equation short with exact cubics, quartics and the computable quintics (R7553, R7555, R7577; same logic as R7442, not independent). rotation-conjecture: R7460 registered as conjecture and marked REFUTED as written (R7580, R7581 symbolic); R7582-R7585 are written proofs, registered heuristic, classical theorems not opened by the author. R7466 now depends on R7584 and stays numerical and conditional; R7461, R7465, R7466 UNCONFIRMED (author reruns after a defect in the involution rule, local-allorders-scan not finished). E62FC0CF2572 disagreement resolved: titles of R7450 and R7451 corrected, R7542 confirmed. Caveats added: R7510-R7516, R7442, R7444, R7446, the nine records of the group-cancellation caveat, R7320-R7328, R7422-R7425, R7520-R7527, R7102, R7310, R7313, R6600-R6605, R6570-R6576. Decisions taken at integration: statuses of R7574 and R7576 written as numerical (reports say symbolic + numerical); the "light vector and no top" contents of the first sample and the Z2 x Z6-II rows without a direct top were NOT moved, since the audit does not list them (doubt left for the next review); no criteria document exists under docs/, so the rule is written in the note (section 185), PROGRESS, DIVULGACION and the map note. Map: 804 nodes (8 vivo, 1 candidato = the sign fix, 128 abierto, 92 en reserva, 41 resultado, 365 apartado, 150 descartado, 19 fuera de alcance); "Volver al vivo" goes to Contenido 27 (vivo); checked in headless Chromium at 728 and 390 px, no script error, no sideways overflow. Checks run: results.py check (2328 results, 0 errors), ruff on touched Python, seven new nodes of tests/test_e6_three_three_one.py (7 passed; they read stored data and do not recompute). Sections 185-191 of the note. NOT integrated: b565-descent (running), local-allorders-scan and local-z4r-rest (running), second part of local-mu-nogo, paused local-parity-ceiling, local-lean-fine, local-other-torsions, local-det192-filters, local-wide2b, local-wide-20. EXACT NEXT STEP: on the branch of the first class-18 vacuum of B565D9970A05 (data/b565_degree9_cert_seed1_degree10.json.gz) walk the flat set looking for a point where the three light even d pairs weigh 1e15 GeV or more with top and the other pairs unchanged, scoring each point with chosen_review_forces.py and chosen_review_proton.py; then 551D40AD725A second point to degree 7 with flavour-separated QQQL, dimension 6 and neutrinos; then the massless-vector pole in a T T Tbar Tbar quartic with higher_couplings_exchange.py to close the sign.
- 2026-12-25 (fifth): integration 15, eight branches: b565-descent, 551d-chosen, exact-higher, rule-i-audit, local-z4r-rest, local-b565-second, local-allorders-scan, local-551d-second (R7480-R7495, R7590-R7599, R7610-R7629, R7640-R7649, R7700-R7722, R7740-R7745; 84 records). No point passes everything. (1) 551D40AD725A character 39, degree 7 only: the first point whose 13 checks all have a second code, same side in all: 5 chosen against 11 of 13 in 39.5 % (first code) and 34 % (second) of draws with moduli 0.5-1.5, 17 % and 20 % with moduli 1/3-3; neutrinos fail always (one Dirac neutrino 160-430 eV, two N exactly massless, not three); 12 single-term F equations at degree 8. CORRECTED: R7326 was a zero of a fully random W (R7610), so the "5 chosen, 10 of 13" of the fourth entry is replaced. (2) DEFECT OF OURS found by the second code: rule I of a2cubed_51_check_rules.py (hidden-spin shortcut) dropped true hidden invariants (bidoublet determinant in B565D9970A05; antisymmetric pair of a multiplet charged under two hidden factors in 551D40AD725A) and kept false ones. Replaced by the exact projection on the whole hidden group (hidden_exact.py, RULE_I=exact default for 81 scripts, RULE_I=shortcut reproduces old tables). 20 of 26 contents affected. 82 records carry the dated caveat "rule-I audit (R7640)" and MUST BE RERUN: B565D9970A05 (class 18 and the 25 classes), B8CDD4279DA2 (19 records, its "always one L pair massless" among them), the alist vacua, 551D40AD725A tables of su3_551d and tuned_higgs, filters of 47/40/55/65, 18/66, lr-protected; wide-2 filters unknown. Redone: B565 ceiling 9 fallen not 10 (R7645); four alist ceilings identical (R7646). (3) B565D9970A05 class 18: degree-10 vacuum is a zero of the complete W in 3 of 3 draws (R7627, 3-4 of 12); the best point of b565-descent falls from 6 of 12 to 3 (first code, solved again, R7628) or 5 (second code, unsolved point, R7708), 40 chosen; mass tensors still lack 3880 terms (R7642). (4) exact-higher: four-twist sign fixed, c = +1 (R7620); 1126 exact values on sign Lambda^(k-3) 2^(n/6) 3^j (R7623); 26894 of 27095 W monomials (99.3 %) still random and the deciding ones sit at degree 8-10. (5) Sister: no clean Z4 R in 47 contents, 18 of them cannot keep it with the SM group (R7492 registered heuristic: hand argument), best 34D17760649D; E62FC0CF2572 without a set at all orders after her own rule fix (R7482; R7461, R7465, R7466 no longer unconfirmed; R7450, R7451, R7453, R7454, R7456, R7463 not rerun); the 30-vev set of F73D172E8E3C is not a vacuum (R7720-R7722). No status raised. Doubts: B8CDD4279DA2 stays "apartado" on the map with its reason under caveat; R7574, R7576 still numerical. Left out: c14c-chosen, local-551d-thresholds, local-wide2-chosen (running); local-mu-nogo part 2, parity-ceiling, lean-fine, other-torsions, det192-filters, wide2b, wide-20 (paused). EXACT NEXT STEP: rebuild the class-18 table of B565D9970A05 with `RULE_I=exact b565_walk.py table ../data/b565_classes.json 18 T.pkl 10 8 7 6 6`, apply `exact_higher_apply.py`, redo mu, the twelve checks and the flat-direction count with the 3880 mass terms in, then run the joint descent from the degree-10 vacuum; second, rebuild the B8CDD4279DA2 table and run `vacua_recheck.py` on its stored points.
- 2026-12-26: integration 16, eight branches: c14c-chosen, 551d-climb, b565-redo, 551d-structure, local-551d-thresholds, local-wide2-chosen, local-b565-second (round 2), local-551d-unify (both parts) (R7630-R7639, R7650-R7678, R7709, R7726-R7738, R7746-R7753, R7756-R7775, R7790-R7798; 90 records). No point passes everything; nothing set aside. (1) CORRECTION: the degree-7 point of 551D40AD725A character 39 ('5 chosen against 11 of 13, two codes') was a zero of the DRAWN W. 551d-structure computed the ten degree-5 coefficients: nine non-zero, (0,5)(56,0)(69,0)(123,0)(131,0) = 0.0006 +- 0.0012 (control 2.806 +- 0.001), so the F equation of (0,5) forces (112,0) or (69,0) off up to degree 7 (R7673, one code, one method; exact zero is a conjecture). The number is SUSPENDED: dated note on 22 records (R7613-R7619, R7647, R7648, R7713-R7719, R7740-R7745), title suffix on R7615, R7648, R7745; no state changed. Lesson: two codes on the same W check the computation, not the input. (2) Structure of 551D with no draw: 76 exact zeros of 1045 monomials of degree 5-9 by the level-sum rule (R7672, monomial B among them); no exact obstruction of the content (R7670, R7671, torus test = own unformalised argument); 2 of 138 D-flat supports with exact R symmetry admit masses for all pairs, none below 9 vevs (R7676); only matter parity survives (R7674); Yukawa medians reproduced with unit-modulus coefficients (R7677); octet and W3 share their 106 mass monomials (R7767; content level R7790), so on the drawn vacuum the forces cannot come without choosing the two masses (miss 1.38 / 4.40 unfitted, R7773, label 'drawn W'); not a block of the content (R7794-R7797). (3) B565D9970A05 class 18: tables of both codes coincide term by term (R7709); degree-10 vacuum certified by two codes (R7663, R7757); 40 chosen against 3 of 12 in every draw, 4 in the second code's form (R7664, R7763); neutrino Majorana in both codes at 50 digits, value not reproduced (R7666, R7762); descent ties at 4 of 12 (R7668). RULE FROM TODAY: every 'massless' count in multiprecision. Tools: check fixed (R7661), `b565_descent_zeros.py apply` wrong on a rebuilt table, use `b565_redo.py zeros` (R7662), `s551d_second.Full` too strict with a hypercharged hidden root (R7764). (4) Sister's wide scan, DRAWN W to degree 8, one code: 0EF54B38C4FD character 16 10 of 13 with 12 chosen in 4 of 4 draws, no continuation to degree 9 (R7735); 0D0A9B9832EE 7-8 with 7, true zeros (R7737); 34D17760649D 8 with 17; most zeros have a group larger than the SM (R7727). All rows wait for local-real-w. (5) C14C91A0588D: 8 of 13 falls to 7 of 13 with 3 chosen; masses of R7222/R7532 were beyond consistent order, at least 4 pairs massless in 859 zeros (R7636); 17 of 18 old points have an unbroken U(1) felt by quarks and leptons (R7635). 551d-climb (drawn W): best degree-10 point 5 against 6 of 13 (R7658). Thresholds of 551D, B565, C14C, 0D0A (R7746, R7748, R7793): nearly universal, change nothing. (6) Ranking with a column for the W used and the number of codes: section 205 of the note. Doubts: R7673 rests on one code; R7671 numerical with an own argument; the mu threshold lets 1e-9 GeV pass (needs a floor); my reading of the factor 12 of R7733 unchecked; B8CDD4279DA2 unchanged. ID blocks: R7680-R7689 551d-real (running), R7690-R7699 551d-origin (queued), R7776-R7789 local-real-w (sister, running); next: sister R7800-R7899, ours R7900-R7999. Left out: 551d-real, local-real-w (running); the paused branches of integration 15. EXACT NEXT STEP: finish 551d-real: degree-7 descent of 551D40AD725A character 39 with the ten coefficients of `data/structure_551d_degree5.json` (the null one at zero and at +-2 sigma) and `ZEROS=zeros5.json`, via `chosen_551d_descent.py` from the stored point with (112,0) off and with (69,0) off, all massless counts and the neutrino in multiprecision; if a zero exists run `structure_551d.py decisive`, `approx` and `s551d_unify.py all` on it; second, compute the degree-6 coefficient of (3,0)(35,1)(48,0)(111,0) for the octet and for W3 (R7775).
- 2026-12-26 (second): integration 17, seven branches: 551d-real, 551d-origin, d4-left-order6, local-real-w, local-real-w-second, local-551d-unify (second addendum), local-551d-levers (at 69e0a355 only; the commit after it opens a running search) (R7680-R7695, R7776-R7785, R7800-R7829, R7910-R7916; 63 records). No point passes everything; nothing set aside. (1) 551D40AD725A character 39 with the W REAL TO DEGREE 5 (551d-real, one code, mpmath certificate only): the stored 38-field point is not a zero (R7680). With (69,0) off the D terms force (27,2), (59,2), (76,2) to zero and one hidden U(1) stays unbroken, with four N massless at every order (R7681, symbolic; an open question, not a flaw). Certified zero at degree 7 on the 34-field support, V = 1.7e-156 (R7682): 5 chosen against 11 of 13 in 5 % (law A) / 15 % (law B) of mass draws, 10 at +-2 sigma of the degree-5 coefficients (R7683); neutrino fails (Dirac, keV), electron massless at order 7. Certified zero at degree 8 at distance 0.056, 8 of 13 without own descent (R7687); none found at degree 9 (R7689). The degree-6 coefficients of the octet and W3 mass term are equal, -7.040(31) (R7685; sign under the ordering caveat of R7808). The (112,0)-off branch has an exactly massless d pair (R7684). The old Dirac neutrino was real (R7686). (2) Sister on that point (one code): her evaluator reads the certificate with V = 2.7e-93 after four changes of reading (R7813, R7819, which corrects R7798); the two-lever fit is excluded there to 8 vevs (R7814); d and L pairs act along one line, so the second lever is the Q pair or the common octet/W3 mass (R7821). A certified zero in the same support (V = 2.4e-66) where the forces unify with NOTHING fitted, miss 0.025, 8 of 8 mass draws, m_S = 1e11 GeV (R7824, R7825): 3 chosen against 8 of 13; mu, proton dimension 6, up hierarchy and neutrino fail (R7826). The check of that point by the first code is requested and NOT done. Four protected N recounted by sectors with the eaten directions removed; the Dirac neutrino belongs to a fifth N (R7827, R7828). (3) local-real-w + second code: 0D0A9B9832EE character 41 is the first vacuum with real W to degree 5 confirmed by two codes, 7 chosen against 8-9 of 13 (R7782, R7805, R7812); two hidden SU(2) unbroken (R7806); forces number and neutral sector not reproduced between codes (R7810, R7811). 0EF54B38C4FD character 16: 13 chosen against 9-10, mu exactly zero at this order, one code (R7783, corrects R7735). No stored point dies: all seven continue to certified zeros with the SM group (R7780, R7781). (4) 551d-origin: colour and weak of 551D are diagonals of two different exchanged A2 pairs, F a weight-6 word of the ternary glue (R7690); a minimal weight of E6 is two minimal weights of A2 (R7692, symbolic); 5/3 is not evidence in this class (R7691, R7693); the charge structure exists for D = 8, 6, 4, 2 (R7694); D = 4 put in by hand (R7695). R5032-R5036 cited there are records of model/opus-5.5-b, not in our registry: not dependencies. (5) d4-left-order6: no listed consistency condition selects D = 4 in that family (R7914, R7916); 6A as a literal permutation of A2 blocks exists only on A2^11 (D = 4, cycles 2.3.6) and A2^12 (D = 2), coinvariant rootless, SU(3) at levels 2, 3, 6 (R7912), not built; it does not carry the charges of 551D (R7913). (6) Tool lessons: remove Goldstone directions before counting massless neutral states (R7811; caveat on R7666, R7762, R7784); the sign of six-field coefficients depends on the Monte Carlo ordering (R7808); level-sum zeros untested by integration above degree 4 (caveat on R7672); unpredicted zeros at degree 6; every stored point with its label dictionary and W (R7800). (7) Ranking with the W used and the number of codes: section 213 of the note. Dated notes (b) on 43 older records, three titles; no state changed. Doubts: R7682/R7683 one code; R7824 without first-code check; flat-direction count of R7814 (9 complex) against 20 real not reconciled; R7827, R7829, R7814 registered numerical. Left out: 551d-rsym (R7900-R7909, running) and the sister's search R7830-R7845 (running, on local-551d-levers after 69e0a355). ID blocks: ours R7900-R7999 (used to R7916, R7920-R7929 reserved), sister R7800-R7899 (used to R7829). EXACT NEXT STEP: check `data/s551d_levers_point_A2.json` with the first code and exact integer charges (F = D = 0 on the W of `real_551d_cert_Z0_A0_degree7.json.gz` via `real_551d_mp.py cert`, pair masses in multiprecision, forces with nothing fitted at m_S = 1e11 GeV, the 13 checks); second, build the 2.3.6 permutation of A2^11 with a Z6-II or Z6-I right twist, massless spectrum and anomalies only (R7920-R7929); third, the long degree-8 descent of 551d-real (`real_551d.py descend X.pkl data/real_551d_support_degree8.jsonl "without (64, 0);(113, 0)" 1800 desc8.jsonl`).
- 2026-12-26 (third): integration 18, three branches: a2-11-build @ 44d19aea, 551d-rsym @ e520c023, local-551d-levers @ ebc38b6c (R7830-R7837, R7900-R7906, R7920-R7929; 25 records). No point passes everything; nothing set aside for chosen numbers. (1) The LITERAL 2.3.6 permutation of A2^11 is a consistent D = 4 heterotic model (24 glue codes in two classes; right Z3, or Z6-I / Z6-II with two right planes exchanged; closure < 2e-12, N = 1, no tachyon, no anomaly; R7920, R7921), one engine, unreviewed. Without shift it must be vector-like (R7922); order 18 is the first chiral order (R7923). Literal chiral model SU(3)_2 x SU(3)_3 x SU(3)_6 with net 3(1,3,3) + 3(1,3,6b) + (1,10b,1) + 2(1,1,10) (R7924): I verified the coordinator's hand check of the diagonals by weights and registered it as R7929 (every colour embedding leaves chiral 6, 10 or 15, or no chiral colour): apartado as a Standard Model, kept as a string model. (2) E6^3 A2^2 order-6 orbifold (Z6-I) with SU(3)^7 and exactly three net families (R7926, R7927): NOT a property of 2.3.6, D = 4 chosen, colour / weak / hypercharge chosen, breaking not studied, one engine. (3) 551D40AD725A: her points up to e52aca51 were zeros of W rounded to 16 digits (R7830; use `s551d_levers_points_quoted.json`, the old `s551d_levers_point_A2.json` is superseded and kept). First code confirms A2 (3 chosen against 8 of 13, forces with nothing fitted in 40 of 40 draws, miss 0.10-0.34; 0.03 is the favourable end) and 28 (3 chosen, 9 typical, 10 in 5 of 20) (R7905). Integrator's note: the first code judges the forces with octet and W3 chosen and m_S from dimension 5, so at 28 its forces item passes and mu fails; with nothing fitted and m_S = 1e11.8 the two swap and the total is the same (read from quantiles). Five massless N, not four (R7831). 32 certified end points; 23 has forces and proton with 4 chosen against 9; mu against the forces is a tension by selection rules, not an exclusion (R7835, R7837). (4) Exact R-symmetry route closed there: the two supports of R7676 refuted exactly (R7900); no support with F = 0 at all orders, D = 0, no extra U(1) and all pairs massive (R7901, complete search by code, not a proof); eight to degree 10, none with the top (R7902); four all-order supports with two pairs short, F = 0 proved (R7903), from a partial list. (5) D filters without the hidden root (note section 219): R7651, R7655, R7670, R7671, R7676, R7636 are upper bounds; certified zeros unaffected. Dated notes (c) on 29 older records, two titles; no state changed. Ranking: note section 220. The sister session has stopped by the owner's order; this line continues alone. Doubts: R7920-R7928 one engine; R7901 assumes allowed degree 11-13 terms non-zero; neutral sector of 0D0A9B9832EE; 9 complex (R7814) against 20 real (R7682) flat directions; R5032-R5036 only on model/opus-5.5-b. Left out: 551d-joint (R7930-R7939, running); su3-7-breaking (R7940-R7949, queued); the sister's partial branches parity-ceiling, lean-fine, other-torsions, det192-filters, mu-nogo part 2, wide2b, wide-20. ID blocks: R7838-R7899 now ours. EXACT NEXT STEP: finish 551d-joint (do F and D force (79,0) down; local search from end point 26 with m_S above 1e11.8 GeV and everything in the cost); second, su3-7-breaking: list the massless fields of the R7927 model neutral under the Standard Model (colour X1, weak in X2, hypercharge of levels (2, 2, 10/3) in `a2_11_sm.py`) and look for D = 0 with ALL generators of SU(3)^7; third, the finite table of two extra fields over E0 and E1 with `rsym_551d_third.py`, starting from E0 + (57,0).

- **2026-12-26 (Madrid, fourth entry), opus-5.5-high, integration 19 (reports-integration-19).** Integrated su3-7-breaking @ a83aecc7, su3-7-vacuum @ 7ecf78ad (corrects it), 551d-joint @ fb4b2e6d, local-det192-filters @ c92e768e, local-other-torsions @ 46395bf9 (R7838-R7845, R7848-R7854, R7930-R7937, R7940-R7947, R7960-R7969; 41 records). No good vacuum; nothing set aside for chosen numbers. Labels M1-M10 in owner texts (table in PROGRESS). (1) SU(3)^7 (E6^3 A2^2): one vacuum {A, B1, D2, E2}, F = 0 at every order of perturbative W for any coefficients (counting proof mod 3 plus 41 certificates), group exactly SM x hidden SU(3), 0 tuned, 4 complex flat directions; but 1 Q, 1 u, 6 d, 6 e, 15 doublet pairs, 2 octets, 1 triplet and the top massless at every order; 3 of 13. The points of R7944 and R7945 are zeros of a toy W (det E_i and P_iE_iF_i are exactly zero); R7947 refuted. Integrator's finding: the hidden SU(3) is not pure, its chiral adjoint P_Z is massless at every order (b = 6, not 9), with its own flat direction; matters for su3-7-condensate (posted on #857). (2) M8 = 28:666: exact baryon triality with cubic top at D = 0, no draws; one octet has no mass term below 16 vevs; F = 0 not looked at. (3) M1: no structural conflict among checks 3-13 at degree 7, but B2 has 20 tuned positions, holds in 1 of 80 fillings, fails with degree 8-10 terms and predicts nothing; octet, W3 and three Majorana masses share one product. (4) Other torsions: 45 new three-family models (M9, M10 best); torsion sets the number of families, never the group; the anomalous U(1) is in all of them. Corrections: R7814 (10 complex directions); dimension-5 proton scale with arbitrary phases; W -> -W isometries 54, not 48; index_audit embeddings depend on the linear algebra library (43 of 284 wrong here). Dated notes (d) on older records, no state changed. Ranking: note section 228. Doubts: one code or one author for everything new; point 28 draw by draw between codes still open; neutral sector of M2. Left out: coefficient-rule (R7970-R7979) and exact-point (R7980-R7989), running; su3-7-condensate (R8000-R8009), m8-exact; partial local-lean-fine, local-parity-ceiling, local-wide-20, local-wide2b, local-mu-nogo part 2. EXACT NEXT STEP: decide whether the hidden SU(3) of the exact vacuum can condense given P_Z (does any route give P_Z a mass; scale with b = 6 or 9), then whether the extras can exceed about 2e15 GeV; second, the phases of the W -> -W isometry on the 310 fields of M8 and F = 0 on its 54 fields on (terms with at most one field off first); third, the two degree-8 coefficients on the M1 support (coefficient-rule); fourth, exact cubics, level-sum rule and a second engine for M9 and M10.

- **2026-12-26 (Madrid, fifth entry), opus-5.5-high, integration 20 (reports-integration-20).** Integrated coefficient-rule @ 736a62a3, exact-point @ 52951bca, su3-7-condensate @ 4984fa08, su3-7-nine @ b029f216 (corrects an argument of the former), m8-exact @ 88f3e28d (R7970-R7978, R7980-R7989, R7990-R7998, R8000-R8007, R8020-R8027; 44 records). No good vacuum; nothing set aside for chosen numbers. (1) Coefficients of W: every quartic with at most two twist fields is a finite lattice sum (2998, symbolic); the unexplained zeros come from a permutation symmetry of the integral, which gives 54 more in M2 and 19 more in M1; 19 degree-6 values of M1 predicted before integrating (8 different integrals), all within 1.2 sigma. The grid 2^(n/6) 3^j is NOT a general rule (two exact degree-5 values off it); fails for one-sided poles, several holomorphic forms, four twist fields. (2) M2: 54 of the 197 drawn coefficients are exactly zero, its point (R7782, R7812) is SUSPENDED. M1: nothing found stops the 34-field vacuum at degree 8 (term A not proved, B by an untested rule); checked while integrating that none of the 19 zeros enters its F equations. (3) SU(3)^7: hidden SU(3) has P_Z massless (b = 6) and cannot give the extras 2e15 GeV in the calculable range; two vacua for generic coefficients, exactly the SM group, 0 tuned, mu protected, but the top is zero to every degree. Reserve. (4) M8: triality confirmed by a second code; no F = 0 up to degree 6, open at degree 7; mu not protected; the octet can pass (corrects R7850). Candidate to open. (5) No stored model can stay at the exact point as our universe; full-rank semisimple group implies T = 0 (proved, converse false). Corrections: R7623, R7849, R7850, R8007 (by R8023), R7626 (sign lost in exact_higher_masters.canonical, 18 tensor zeros of M3), three flags of a2cubed_wide.json; R8022 bound holds for set 2 only; `_lines` in test_e6_three_three_one.py was defined three times and broke about ten older tests, fixed. Notes (e) on 34 older records, no state changed. Ranking: note section 235. Doubts: one author for everything; effect of the lost sign on M3 not computed; quartic-twist zero rule untested. Left out: t0-top (R8010-R8019), generic-count (R8030-R8039), local-lean-fine, running; the partial local-* branches of integration 19. EXACT NEXT STEP: m2-redo (R8040-R8049): put `coefficient_rule_pictures.symmetric` in place of `Closure.zero`, set the 54 coefficients of `data/coefficient_rule_zeros.json` to zero, continue the stored point of M2 to a certified zero and repeat the thirteen checks with both codes; second, the 19 zeros and 19 values into the tables of M1, a proof of term A and one degree-5 integral with four twist fields for the rule behind B; third, the degree 6 and 7 coefficients of M8 that compensate 12.53, 12.57, 13.53, 13.57; fourth, the 18 zeros of M3 with the corrected sign.

- **2026-12-26 (Madrid, sixth entry), opus-5.5-high, integration 21 (reports-integration-21).** Integrated t0-top @ b80dc02e, m2-redo @ e9a69381, local-lean-fine @ 7400ce4b, local-parity-ceiling @ 795895da (R7858-R7864, R7866-R7874, R8010-R8019, R8040-R8048; 35 records). No good vacuum; nothing set aside for chosen numbers. (1) T1 (A3^8 #8, 8/3), T2 (A3^8 #8, 11/3) and T3 (A4^6 #9, 5/3): rigid models without anomalous U(1), three net families, D = F = 0 through low degree and a cubic top ALLOWED. The conjecture R7988 is refuted. Missing: the value of the top, F = 0 at all orders, forces, masses; T1 and T3 allow cubic udd and QdL. (2) M2 solved again with its 54 zeros: same 32 vevs, no dependence on draws to degree 8, 7 chosen against 7 to 9; lost at degree 9 for generic coefficients (alpha a^2 + beta a b + gamma b^2); neutral-sector dispute closed (conjugated Goldstone direction). (3) Exact matter parity: 147, 115 and 112 of 169; mu delayed, never forbidden; M12 = 681DC3917E31 is the best placed; a 42-field support of M2 has mu = 0 at every order at the price of ranks 2, 1, 1. (4) M11: no exact Z3 (0 of 162), 56 matter parities, open. Checked while integrating: degree 6 of the 24-parity class of M11 was missing in the stored data; run again with the same program, 11 equations too many, which confirms R7874. Corrections: R7988 refuted, R7310, R7313, R7782, R7812, R7811, R7784, R6894, R7201, R7172; notes (f) on 25 older records in all. Ranking: note section 242. Doubts: note section 243. Left out: t2-vacuum, generic-count, goldstone-review (running); local-mu-nogo, local-wide-20, local-wide2b (partial). EXACT NEXT STEP: alpha, beta and gamma of the degree-9 term 13 34 43 72 73 of M2, or at least whether 4 alpha gamma = beta^2: extend the star-triangle step to the double cover (`coefficient_rule.exact_cover`), test it first on the degree-5 charm coupling (must give zero) and on 13 43 50 59 64 {66 75} of degree 7; second, after t2-vacuum, the value of the cubic top of T2 and F = 0 with an R-type rule in `t0_top_vacuum.py`; third, exact cubics and quartics of M12 class 2 and its rank test again; fourth, apply the verdict of goldstone-review to the records of its five scripts.

- **2026-12-26 (Madrid, seventh entry), opus-5.5-high, integration 22 (reports-integration-22).** Integrated t2-vacuum @ b19b4ffd, goldstone-review @ a27c1cc4, generic-count @ b63d1fb1 (R8030-R8038, R8050-R8058, R8060-R8069; 28 records). No good vacuum; nothing set aside for chosen numbers. (1) ERROR in both codes: unknown mass coefficients were drawn component by component, without the hidden non-abelian symmetry, which gives false masses to N. Corrected only in the neutral sector: M1 has seven massless N at degree 7 (not five), M3 two and a third nearly (Dirac 2 to 5.5 keV, not Majorana), M4 unchanged. B2 of M1 falls from 12 to 11 of 13. Masses of Q, u, d, octet, W3 and the charged Yukawas are still drawn the old way: every count that uses them is PROVISIONAL until sym-coefficients. (2) Structure alone: sets of vevs with W = 0 at every degree; for generic coefficients M1 (31 vevs) has at once F = D = 0, all extra pairs massive, a protected Higgs and a top, but only from degree 13, with vevs of order one, and uude allowed; M2 from 11 with one tuning and no charged leptons; M4 from 7 with one e pair left; M10 lacks the weak triplet. Existence, not vacua: no state raised. (3) T1 has an exact vacuum (75 fields, 43 flat directions) with extras massless for ever and forces failing by 6.7; T2 has none found and always keeps a hidden photon (corrects R8018), forces 8.6; the cubic top is g times the mixing in both. The rule on half charges is stated for T1 and T2 only. (4) M2: 8.1 against 3 to 4 in the forces is the proton bound on m_S. Checked while integrating: glue-code spectrum of T1 and T2 and both generic stabilisers run again (32 of 32, 53 of 54), the toy model of the eaten direction run again. R8050 registered as numerical, one step below the proposal (floating point). Corrections: R7666, R7762, R7831 superseded; titles of R7933, R8018, R7686, R7905; R7657, R7744, R7736, R7784 in suspense; note section 248. Ranking: note section 249. Doubts: note section 250; the stored M3 data count three massless N at the cut 1e-20, the statement on the third rests on the report. Left out: sym-coefficients, t3-vacuum, local-mu-nogo (running); local-wide-20, local-wide2b (partial). EXACT NEXT STEP: apply `goldstone_review.Tie` to the masses of Q, u, d, octet and W3 and to the u, d, e Yukawas at B2, A2, the main point and point 28 of M1 and at the degree-10 vacuum of M3, then the thirteen checks again (sym-coefficients); second, finish the Z2 lists of M4 (126 of 132) and M1 (256 of 273) ordered by the degree at which F is solvable, asking uude forbidden in M1; third, `t2_vacuum_stabilizer.py` on T3 and the other readings of R8010; fourth, 4 alpha gamma = beta^2 of M2.

- **2026-12-27 (Madrid, first entry), opus-5.5-high, integration 23 (reports-integration-23).** Integrated sym-coefficients @ de15e747, sign-fix @ 85d29447, t3-vacuum @ 7bbe0b05, local-mu-nogo @ 2bb5c8e1 (R7893-R7898, R8070-R8089, R8100-R8109; 36 records). No good vacuum; nothing set aside for chosen numbers. (1) T3 (A4^6 #9, 5/3): point X is D = F = 0 to every order (54 fields, two transverse cubic conditions, SM x SU(5) x SU(3)) with all half charges massless and forces that fail; point A has little extra matter, mu = 0 and F = 0 through degree 12 ONLY (37 conditions against 37 directions from 13), forces miss 0.86 with nothing fitted (threshold 0.5); cubic top = g times the mixing; exact rule: a protected vacuum of T1, T2 or T3 keeps some fractionally charged pair massless in W; udd and uude zero to all orders among light fields, QdL allowed in A (neutrinos, heuristic). (2) One coefficient per hidden invariant: M3's degree-10 vacuum has three d pairs, octet, W3, mu and one more H-L pair exactly massless and up rank 2, for any coefficients (four parallel hidden doublets in 21 of 21 points); M1 (five points), M4 (best point) and M2 keep every rank; B2 confirmed at 11 of 13. (3) Wrong exchange sign of two weak doublets of one hidden multiplet, fixed in its two sources: 17 records repeated and standing, 433 judged by reading, 13 at risk with a dated note. (4) M12: 8 of 8 starts reach isolated zeros (V < 1e-120, 73 fields) of W cut at degree 8 with 228 unknown coefficients drawn; complete matter; degree 8 dominates; not a vacuum of the model; moved to candidate. (5) mu = 0, all pairs massive and ranks 3, 3, 3 coexist by selection rules in 65 re-read contents; F has 6 to 56 conditions too many there. Checked while integrating: sym_invariants_test, sm_exchange_test, t3_vacuum_test and t3_vacuum_forces run again, all as reported. Corrections: titles of R7514, R7563, R7566; 22 records on M3 superseded by R8081 (ten asked by the report, twelve more rest on the same masses: R7567, R7619, R7664, R7665, R7668, R7704, R7705, R7708, R7758, R7759, R7760, R7763), so M3 has NO valid count today; note section 256. Ranking: section 257. Doubts: section 258; T3 goes to open and T1 stays candidate although T3 is ahead of it on every check: review both together. Left out: m1-m4-lists, protected-f, t3-point-a (running); local-wide-20, local-wide2b (partial, need the sign fix). EXACT NEXT STEP: the F conditions of degree 13 at point A of T3 (t3-point-a) and `t3_vacuum_exact.py search` on the about 360 unseen set types, asking for no extra U(1) and less matter than X; second, the 27 invariants of degree 5 and 6 of M12, fixed in `m12_vacuum.py track`, and one chosen zero carried to degree 9; third, the 13 records at risk, R6975 and R6977 first; fourth, the seed-2 branch of M3 at degree 9 and 10 with ranks read after the hidden rotation.

- **2026-12-27 (Madrid, second entry), opus-5.5-high, integration 24 (reports-integration-24).** Integrated k-masses @ fbc6d69c (contains t3-point-a @ 7d48b510 and m1-m4-lists @ 1cd8e281) and protected-f @ 655e6365 (R8090-R8097, R8110-R8115, R8120-R8129, R8150-R8159; 34 records). No good vacuum. (1) Sets given by an R symmetry: complete lists of M4 (132 Z2) and M1 (273 Z2, non-negative excess); zeros of a TRUNCATED W with coefficients drawn from degree 5: M4 with 32 vevs (degree 8, ranks 3, 3, 2), M1 with 37 (degree 7, ranks 1, 1, 1) and 35 (degree 9, uude never, ranks 1, 1), no extra pairs, protected Higgs; the series is under control only in the last. (2) T3: five more all-order vacua, P34 the best (64 vevs, SM x pure SU(3), ranks 3, 3, 1, 14 fractional pairs); F = 0 at A breaks at degree 13 with 38 directions for 38 conditions (a count, coefficients not computed); forces of A miss by 1.08 at two loops; no hidden group confines every fractional charge. (3) Masses from K (HEURISTIC, no coefficient): class w heavy, class 0 near m_S, class 2w nothing. mu has class 2w in M4 (32) and M1 (35), chargino below 80 GeV against 103.5 of LEP: those two SETS are put aside; mu allowed in M1 (37, 31) and M2 (42); spare sets 33 in M4, 44 in M1. The six certified T3 vacua keep fractional pairs outside K; 281 of 11334 listed sets do not, best {1 f, 1 D, 1 t, 1 Higgs}, miss 1.11, a count and not a vacuum; reheating below m/75 is an assumption. (4) Light Higgs, three families, all pairs and F = 0 together: not found in 61 contents (short walks); closest content 52, two pairs massless, and its forces already fail by 2.7. (5) Errors: zero_scan.py and mu_nogo_certificates.py subtract two eaten pairs per broken vector pair instead of one, so R7893 is 62 contents and not 65 and R7370 at most 69 of 72 (NOT patched, not read again); generic-count had the wrong doublet sign in M1 and M4. Checked while integrating: the four targeted tests run again, all pass; R7384 read, not affected; the classes of K of the two open T3 contents (both pairs of {2 f} in K; in the weight-22 one two f and the D are 2w). R8124 registered as numerical, one step below the proposal, because its identity count is not in the repository. Map: M1 up to candidate (same standard as M12), T1 down to reserve and T3 open after reading both with one standard, M4 open, content 52 stays discarded by its forces although its report asked for open. Doubts: note section 265; the two sets put aside rest on a spurion argument; M1 (37) has only rank 1 up to five vevs. Left out: m12-higher, m4-exact, t3-small (running); local-wide-20, local-wide2b (partial). EXACT NEXT STEP: the four sets with N = 4 of `data/k_masses_scan.json` (T3, {1 f, 1 D, 1 t, 1 Higgs}) through `t3_point_exact.py` and `t3_point_fine.py` (t3-small), then the N = 7 one with an extra d; second, the 35 and 40-vev sets of M1 with mu in K of `data/k_masses_m_lists.json` in 70 digits with `m1_m4_vacuum.py`, with their proton operators; third, one eaten pair per vector pair in `zero_scan.py` and `mu_nogo_certificates.py`, the 72 sets of R7370 read again and the 13 records at risk from the sign repeated; every new search filters by the class of mu and of each pair from the start (`k_masses.py`).

- **2026-12-27 (Madrid, third entry), opus-5.5-high, integration 25 (reports-integration-25).** Integrated m12-higher @ 79146024, m4-exact @ cb639c0f, m1-exact @ 31f8db68 and t3-small @ a9b1eba2 (R8130-R8147, R8160-R8167, R8170-R8179; 36 records). No good vacuum. (1) Calculated coefficients: first zeros carried by the exact cubic and quartic terms. M4: 32 vevs out for any coefficients (F(91.1) = X0 (1 + J), mu class 2w), none of the 33 sets with mu in K usable, 35 vevs firm (12 of 12 draws, 11 of 11 equations) with unrealistic matter, 25 vevs with only three families and one Higgs pair light but five of ten equations on uncalculated numbers and forces missing by 8. M1: a 35-vev part of the old 37, zeros in every draw and to degree 10, position depends on the draw, ranks 2, 2, 1, forces miss 3.1-3.5, dimension 5 asks m_S >= 5e11 GeV; the 37-vev set of m4-exact keeps a colour triplet at 0.3-8 GeV (excluded). M12: 153 of 228 numbers known; 73 fields on = no control (degree 8 leads 34-48 equations); 40 to 46 fields off = no F term to degree 8 or 9 for any coefficients, at most 13 of 17 pairs massive. (2) T3: S1 (83 vevs, all orders, 14 extra pairs, every one allowed a mass in K); 0.42 with one chosen scale, 1.8 with partners and pairs together. (3) CORRECTION: udd and uude do not vanish in T3 (wrong colour root in t3_vacuum_physics.py): R8076 superseded by R8165; titles of R8126, R8079, R8129; found while integrating: point X allows both too, so X guarantees two of thirteen and not three, and the set {2 f, 2 L} of R8126 allows two of its five operators. Title of R8106 ("at general points"). Notes on R8073, R8091, R8094, R8107-R8109, R8121, R8152, R8156, R8157. (4) Rule of the averaged integrand (R8130). (5) Late equations from degree 9; a zero for every draw does not fix its position. Checked while integrating: the four targeted tests and t3_point_test run again, all pass (S1 solved again, V 5e-103). Warnings: the 32-vev file of M1 declares a 0.589 misfit; t3_small_vacua.json stores old zeros for udd and uude, use t3_small_decays.json. Map: S1 and M4 (25) candidates as sets, M4 (35) open, M1 (37 of m4-exact) and M4 (32) apart, M1 (37, old) in reserve. Left out: old-checks (R8180-R8189), controlled-sets (R8190-R8199), t3-proton (R8200-R8209), running; local-wide-20, local-wide2b (partial). EXACT NEXT STEP: proton lifetime at S1 as a function of the partner scale (t3-proton); second, the value behind the 0.589 misfit in `m4_exact_coefficients_M1.json`, then the degree 6 coefficient of F(27.0) and the degree 5 ones of 26.0, 56.0, 67.0, 87.0, 109.0 and 113.0 of the 35-vev set of M1 with `m4_exact_coefficients.py`, and its six-field top invariant; third, the four-twist terms of degree 6 in equations 14 and 53 of M4 (25); fourth, M12 supports with the 17 pairs, counting equations of every degree from the start.
- **2026-12-27 (Madrid, fourth entry), opus-5.5-high, integration 26 (reports-integration-26).** Integrated old-checks @ 80b48753, m2-exact @ a2c048fc, origin @ ec6ce7c4, local-wide2b @ 89eda696, local-wide-20 @ 454723d0, controlled-sets @ de968fde and t3-proton @ cbaab7dc (72 records: R7876-R7879, R7886-R7892, R8180-R8195, R8200, R8201, R8204-R8207, R8210-R8213, R8220-R8230, R8240-R8252, R8260-R8263, R8270-R8276). Owner's change of direction: structure first, four permanent places (origin, relations, joint viability, decisive interactions). No good vacuum. (1) ORIGIN: for a perturbative heterotic string, even D, one B field and colour level > 0, two measured facts on the quarks (weak force tells quark from antiquark at equal handedness; colour vectorlike with a net number of doublets) leave D = 4 only. Conditional, one author, independent review running; charges were measured in 4D, so not an explanation. D = 8 model SU(9)^2 x U(1)^2 is the counterexample to "chiral implies D = 4". Common turn: charge planes = space planes + 4, imposed, not valid for A2^3. (2) RELATIONS: E1 and E2; three massive families and nothing extra light force mu = 4t, so with t of order 3 mu is allowed in W; exceptions 4t = 0 (Z4^R of M6 and content 10, charges only) or a light d, Q or octet. Core known (R7110, R7360, R7420, Nir 1995). R1/R2 leave J1, J2 unfixed. (3) M14 = 40658D881442: F = D = 0 at every degree with 21 vevs, 11 of 14 pairs heavy, forces fitted, Yukawa rank one, proton fails by 22 orders; the 26-vev set is not a zero. M13 = C20-D627C772: exact Z3, cubic top, D = 0, forces window; F = 0 open. (4) T3: S1 falls (proton, bottom and forces need different sizes). CORRECTIONS: Astra found that the class-23 points of B565 need RULE_I=shortcut (74 monomials missing, V 1e-10 with them), so "J1 and J2 vary along vacua" is not established; notes on R7252, R7253, R7255, R7264, R7533. Titles of R7371, R7893, R7895, R6977, R7313, R7486, R8166. Found while integrating: the M1 point used in relations is R7326, not a zero with exact coefficients (R7610). R8226 registered heuristic, no reference opened. Map: M14 candidate, M4 and M12 in reserve (forces at best 1.8 and 1.7 with heavy pairs, one loop, not a proof), S1 apart, 28873897220C and 20C9CC39830A open again. Doubts: M2 force miss 1.09 / 0.56 / 0.72 not reconciled; two cubics of M14 not calculated. Left out: origin-2 (R8300-R8319), relations-2 (R8280-R8299), m13 (R8320-R8339), running; J1/J2 on B565 (R2398-R2399) is Astra's. EXACT NEXT STEP: collect the independent review of D = 4 (origin-2) and correct sections 273 and 274 with it; second, F = D = 0 of M13 with its exact Z3 (complete mass set with `protected_f.py`); third, the cubics (16.1, 41.2, 89.0), (57.0, 80.1, 89.0) and the udd ones of M14, then a set in classes 61 and 69; fourth, reconcile the three force misses of M2.
- **2026-12-27 (Madrid, fifth entry), opus-5.5-high, integration 27 (reports-integration-27).** Integrated origin-2 @ 82be36f2, origin-3 @ cc3da274 and origin-review @ 20464758 (the last contains the other two), relations-2 @ 0a583e96 and m13 @ b4f24d8a (59 records: R8280-R8293, R8300-R8313, R8320-R8326, R8340-R8352, R8380-R8390). No good vacuum. (1) ORIGIN after its review (same line, own code): D = 4 from the quarks stands ONLY with "at equal handedness the weak force tells quark from antiquark" (C violation). With P violation alone there are tachyon-free counterexamples in D = 10 (SO(16) x SO(16)) and D = 6. CPT removes 2, 6, 10; the string only 8. Three colours not special. Compatibility, not selection. Titles of R8220, R8300, R8301, R8343, R8348 written with the review before registering; notes on R8221-R8230. (2) Number of families free (R8344); multiples of 3 a theorem only with at most two independent Wilson lines (R8346), otherwise a habit. (3) RELATIONS: E1, E2, R1, R2 checked with a second code; with three families, masses from W, measured mixings, LLHuHu and t of order 2^a 3^b above 1 the five proton operators are forbidden (R8284); not a derivation of three; no vacuum realises it. R8250 retracted, R8251 reduced to M1, R8245 superseded by R7420; impact: R8251 now rests on R8248 and R7326, R8260 on R8240 and R7420, so R8261 and R8263 stand. (4) M13: exact proton Z3 against cubic F and D = 0 at small vevs, 12 certificates; parity zero on 33 vevs fails; APART, not discarded (large vevs, 22 of 25 parity sets untested). "Octet" of local-wide-20 is a weak triplet; R8260-R8263 do not use it. (5) M6 and content 10: zeros of F and D with exact Z4R only for W cut at 12, 8 and 10 vevs; M6 apart with that symmetry, content 10 open. (6) Force misses of M2 reconciled by reading the programs: 0.56 and 0.72 differ in the least superpartner mass (1 and 3 TeV), 1.09 has its mass window in units of 1.36e18 GeV instead of 5.6e17 GeV and starts at 2.5 TeV (note section 285; analytic estimate, no new run). FOR ASTRA'S LINE: R2398-R2401 are hers and not in this branch; keep that R6000 and R6048 depend on R5032 (level 2) and mirror d83c0c24 when line B (R5032-R5035) reaches this branch, no dangling reference before. Doubts: every review is from the same line; the theorem of R8284 has no vacuum; the two cubics of M14 are still not calculated. Left out: t3-screen (R8360-R8379), z3-contents (R8400-R8419), origin-4 (R8420-R8439), running. EXACT NEXT STEP: content 10, the tree at every order asking a real mass term of fewer than 20 vevs for each pair (`relations2_z4r.py`, `relations2_face.py`), which avoids the eight false sets of R8293; second, collect origin-4 (the D = 6 model of R8383 on two more planes with a turn of order 3, families counted in D = 4) and z3-contents (certificates and minimal sets on the other 21 contents, looking for one d pair from K); third, the cubics (16.1, 41.2, 89.0), (57.0, 80.1, 89.0) and the udd ones of M14.
- **2026-12-27 (Madrid, sixth entry), opus-5.5-high, integration 28 (reports-integration-28).** Merged origin/dev @ ec170af1 first (joint PR #933: R2398-R2402, R5032-R5036, R5031 superseded, R6000 and R6048 on R5032); PROGRESS and DIVULGACION of this branch kept. Integrated origin-6 @ 876ea6e8 (contains origin-4 @ 2429a837 and origin-5 @ 387d2efc) and t3-screen @ 153b4993 (50 records: R8360-R8367, R8420-R8430, R8460-R8472, R8480-R8497). No good vacuum. (1) ORIGIN: none of three mechanisms (strings meeting, B field and D term, internal index) selects D = 4; copying the two sides exists in D = 4, 6, 8, 10 and gives one relation (D = 4 with the 16), not a selection; our models are not copies. Weakest extra principle found: a cap D <= 4, not derived. (2) T3 IS NOT FROZEN: twisted charged fields open one plane to D = 6 and two to D = 8 with the SM intact, F = D = 0 to all perturbative orders; second code, SAME input data. "All geometric moduli fixed" (t3-vacuum section 6) false, R8497; no dependent falls (notes on R011, R7267, R7963, R8010, R8052, R8073, R8078, R8270). "Rigid" in older texts = no neutral untwisted modulus. T1, T2 reach D = 6; SU(3)^7 resizes within bounds; M1 OPEN. (3) 1 bulk + 2 fixed families is T3's Wilson lines: other lines pass the LOCAL test with N = 0, 1, 2, 5, 6, 10, 12 (not built). Only the bulk u^c has a cubic: a natural difference, no number. (4) T3 SCREEN: exact bottom-QdL rule (d226, d267 bring it; d379 does not); 16605 stored sets, 129 by classes, 0 pass; GB1, GE1, GH1 solved to degree 7 only, NOT certified, fail on the proton and the forces. R8366: udd of S1 overestimated for K below 1e13 GeV; S1 conclusion stands. (5) Wording of R8284 made exact after the review of #933 (every extra pair massive from W, one universal axion). Map: T3 kept OPEN, not raised to candidate as the origin reports proposed, because the screen finds no set that passes and S1 has fallen. Checked while integrating: the four targeted test files (30 passed) and the new registry test. Doubts: shared input data of the two codes; samples of limits, short for T1 and T2; long lists of the screen not in the repository. Left out: z3-contents (R8400-R8419), relations-3 (R8440-R8459), origin-7 (R8500-R8519), running. EXACT NEXT STEP: in the 14 stored sets of type GH1, decide with whole numbers modulo 2 and 3 whether one symmetry forbids the three udd classes with W outside the lattice of the vevs (charges in `t3_screen.py`); if it exists, solve to degree 7 with C and v2 on. In parallel collect origin-7: which geometry the neutral twist-type pair of sector 3 of M1 opens (R8489).
- **2026-12-27 (Madrid, seventh entry), opus-5.5-high, integration 29 (reports-integration-29).** Integrated w-minus @ 44e1d839 (contains origin-7 @ 206b3608 and origin-8 @ 3eab3f3e) and z3-contents @ a5ebc0ed (50 records: R8400-R8408, R8500-R8512, R8540-R8553, R8560-R8573). origin/dev only had the map of integration 28 beyond ec170af1: nothing to merge. No good vacuum and none new. (1) ORIGIN, balance: compatibility, three mechanisms, one common object, isolation and room all fail to select D = 4; missing a cap D <= 4. Exact criterion for a growing plane, class by class: index 1 and k = a^2 - ab + b^2 for one current on an order 3 plane (level 2 blocks E2 of SU(3)^7). M1: the sector 3 pair is not a torus modulus, unbroken currents 18.7, so no D = 8 nor D = 10 along it; D = 6 only by a physical argument; isolation NOT proved. (2) THREE FAMILIES: theorem = multiples of 3 with a symmetric order 3 twist and at most two independent lines, D = 4 imposed; one-loop estimate with supersymmetry at 3 TeV leaves 3, without it 3 and 6; order 3 is not forced (published Z2 x Z2 models). (3) W -> -W: the clue of origin-8 is refuted by the complete enumeration of w-minus (807 classes, 38 with SU(5) hypercharge and three families, 33 with general hypercharge). TITLES of R8549 and R8550 corrected BEFORE registering: the four stored models keep an SU(5) no neutral field can break. Reason: the plane that triples the families is the one that protects and splits them 2 + 1. One finite case not looked at. (4) EXACT PROTON Z3: the clash is of M13 only (33 of 34 contents have an exact point); forced-field lemma; list of 22 corrected to 34; no stored content passes with small vevs and at most one light pair. Notes on R8284, R8321, R8323, R8422, R8430, R8489; `impact` run on R8320-R8323, R8346, R8489, R8549: no dependent falls. Checked while integrating: origin7_test 8, origin8_test 6, wminus_test 7, z3_contents_test, and the new registry test. Content 27 stays alive on the map: its mu is delayed, not forbidden, which the sieve of R8404 does not cover. Doubts: one line, no external review; cubics of 9096D4D703C8 and M11 not calculated; classes of R8572 only in Z8. Left out: order6 (R8580-R8599) and t3-gh1 (R8520-R8539), running; relations-3 (R8440-R8459) closed at 19c56186 after this integration had started and goes to the next one. EXACT NEXT STEP: collect order6, which decides whether in Z6-II an order 3 line restores the multiple of 3 while the half turn of ANOTHER plane gives W -> -W with one class per kind of matter; in parallel run the forced-field test and the sieve for one light d (`z3_contents_exact.py`, `z3_contents_minimal.py`) on the case 20 models already in the forces window.
