# The one definition, part 11: the cocycle lift of the shear, the R-charges, and the equal-action coincidence

**Status:** mixed, every claim labelled (`AGENTS.md` §4).
- §1 (cocycle lift):
  - The linear algebra is exact. It is solved numerically to 1e-9 on 3×3 monomial matrices over ℤ[ω].
  - Why genus-one data cannot fix the phase is `literature` + `heuristic` (§1.1).
  - The physical input is `heuristic`: the class decomposition (R1)–(R3), and "the coincident
    coupling is nonzero".
  - So the verdict **"the singlet survives"** is `heuristic`, with a precise, checkable list of
    assumptions.
- §2 (R-charges):
  - The angles are `numerical` (part 10, exact multiples of 60°).
  - The left-moving phases are fixed by consistency, not computed from the CFT: `heuristic`.
- §3 (equal action): `numerical`, exact.
  - The exact lattice, the exact identity Q = |(1 − g)v|²₊/3 and PARI `qfauto` on rank 16.
  - Short vectors are enumerated in floating point, tolerance 1e-9.
- Script: `math-tools/cocycle_lift.py`. Tests: `tests/test_math_part11.py` (12 tests; one is
  slow-marked, ≈ 20 s).

**Authors:** opus-5.5-high (subagent)   **Issue:** #191   **Date:** 2026-12-15
**Follows:** [part 8](one-definition-part8.md), [part 9](one-definition-part9.md),
[part 10](one-definition-part10.md). Summary of the whole math line for 4D:
[math-to-4d-summary.md](math-to-4d-summary.md).

## 0. In plain words

1. **Which coupling survives: the singlet** (`heuristic`, with a precise list of assumptions).
   - **The question.** The order-81 family symmetry of part 10 lets only one of two patterns
     survive in the T1·T1·T4 and T2·T2·T2 couplings:
     - a **singlet**: one massive family and two massless ones;
     - or a **doublet**: two degenerate massive families.

     Which one depends on a single cube root χ. It is the phase with which the shear acts on the
     three twisted ground states, beyond what the lattice fixes.
   - **Why the usual tools cannot fix it.**
     - Pure group theory cannot: SL(2, 3), the symmetry group of the family labels, has exactly
       a ℤ3 of one-dimensional characters. The Weil representation is therefore ambiguous by a
       cube root on precisely this shear.
     - One-loop modular invariance cannot either. The twist g (order 6) and the shear (order 3)
       generate ℤ6 × ℤ3, which is not cyclic, so this sector is not reached from the untwisted
       one. Its phase is a discrete-torsion-like choice.

     But χ = (phase on T1)² × (phase on T4) is physical. It does not change under the quantum ℤ6
     of the orbifold, since 1 + 1 + 4 = 6.
   - **How we decide.** Write the coupling as a sum over the 9 classes of connecting vectors
     (part 8): Y = Σ_c Θ_c 𝒯_c. Then solve exactly for the allowed class tensors 𝒯_c. We find:
     - The "position" line, the family labels conserved when two strings meet at the same point,
       must be the shear's fixed line H₀. For the other three lines there is no solution at all.
     - With χ = 1, the class-0 term (the **unsuppressed** coupling, no instanton, of order 1) is
       allowed. The total coupling is then the singlet. The six "different-label" classes cancel
       exactly in threes, because 1 + ω + ω² = 0.
     - With the other values of χ, the class-0 term and the two H₀ classes must vanish. The
       unsuppressed coincident coupling would then be zero, which never happens in a known
       orbifold.

     So **χ = 1 and the singlet survives.** In a convention-free form:
     Tr(shear on T1)² · Tr(shear on T4) = (2 + ω)³ = 3√3·i. The same holds for T2T2T2.
   - **What it gives** (`heuristic`). The surviving coupling is Y₀ = Σ_i T1_i T1_i T4_i, "same
     label", in the basis where the shear is diagonal.
     - With T4 vacuum values v_i the mass matrix is **diag(v₁, v₂, v₃)**: the three family masses
       are the three components of the T4 vacuum value.
     - A vacuum along one family gives one massive family and two massless ones (part 10).
     - The two massless families get masses only from higher-order terms or from a misaligned
       vacuum.
   - **The equal-action accident no longer matters.** The 6-orbit classes, whose action equals
     that of H₀, feed only the doublet, and the doublet cancels.
2. **R-charges field by field** (`heuristic`). For every Δ(54) mirror element (54 angle
   triples), left-moving vacuum phases make every cubic coupling (T1T1T4, T1T2T3, T2T2T2) carry
   exactly the phase of W:
   - in the gauge λ₁ = λ₄ = 0 they are λ₂ = −λ₃ = (β₂ − β₃)/3;
   - this solves part 10's T2T2T2 mismatch.

   Nine mirror elements have β₂ = β₃ and need **no** left-moving phase. The cleanest one has
   right-moving angles (60°, 60°, 60°). In units of 60° it gives:

   | field | T1₊ | T1₋ | T2 | T3₊ | T3₋ | T4 | W |
   |---|---|---|---|---|---|---|---|
   | ℤ6 charge | 1 | 0 | 1 | 1 | 0 | 1 | 3 |
   | R-charge (R_W = 2) | 2/3 | 0 | 2/3 | 2/3 | 0 | 2/3 | 2 |

   ± is the sign of the H-momentum on the Φ2 plane. This is a ℤ6 R-symmetry under which W has
   odd charge. It acts on the families as the Δ(54) mirror e_i ↦ e_{−i}, which fixes the singlet
   Y₀. Field R-charges are defined only modulo the quantum ℤ6 (charge ∝ k on T_k).
3. **The equal-action coincidence is not a symmetry** (`numerical`, exact).
   - **One norm.** On the T1T1T4 connecting lattice the instanton action is one single norm:
     S = (π/2√3)·|(1 − g)v|²₊ (exact identity).
   - **No symmetry relates the two orbits.** We computed **all** isometries of this action form:
     a group of order 165 888 = 2¹¹·3⁴. It never maps an H₀ minimiser to a 6-orbit minimiser, so
     no symmetry relates them, of the model or of the action alone.
   - **They are different objects.**
     - The H₀ minimisers are roots of the right-moving A2 torus (⟨v, v⟩ = −2, purely
       right-moving).
     - The 6-orbit minimisers are mixed vectors with ⟨v, v⟩ = +2.
     - Their next shells already differ: 126 vs 144 vectors at Q = 8/3 per class.

     So the equality π√3 = π√3 is an arithmetic accident of the first shell. After §1 it is also
     physically irrelevant.

## 1. The cocycle lift of the shear (task 1)

### 1.1 What is fixed and what is not

**The setting.**
- On the g^k-twisted ground states the shear σ_S acts as φ_k = c_k·D_k, where D_k is the Weil
  operator of the transvection S on M_k. This is exact up to the scalar c_k, by Schur, since the
  ground states are the unique irreducible representation of the Heisenberg group of M_k (part 7).
- Part 10 computed D = diag(1, 1, ω) in the basis where the shear's fixed line H₀ acts
  diagonally, and the action of D⊗D⊗D on the three Δ(27) invariants Y_d:
  - for T1T1T4: charges (0, 1, 1);
  - for T2T2T2, with D̄: charges (0, 2, 2).

**Why the scalars are not fixed by the usual tools:**
- **Group theory.** For p odd the Weil representation of Sp(2n, 𝔽_p) is canonical because the
  group is perfect, so no nontrivial character can be multiplied in. Sp(2, 𝔽₃) = SL(2, 3) is the
  exception: its abelianisation is ℤ3 (exact). For the canonical Weil representation see
  S. Gurevich, R. Hadani, arXiv:math/0610818 (`literature`). The transvection generates that ℤ3,
  so the ambiguity is exactly a cube root on the shear.
- **Modular invariance at genus one** (`heuristic`). Z(g, σ_S) is the g-twisted trace with σ_S
  inserted. It is reached from untwisted traces only if ⟨g, σ_S⟩ is cyclic. It is
  ℤ6 × ℤ3, so it is not. The genus-one functions fix the phase only up to discrete-torsion-like
  choices: H²(ℤ6 × ℤ3, U(1)) = ℤ3, and separately for ⟨g², σ_S⟩ ≅ ℤ3 × ℤ3.
- **What is physical.**
  - The lift of σ_S to the orbifold theory is fixed up to the quantum ℤ6, which multiplies c_k
    by ζ^k with ζ⁶ = 1.
  - So χ = c₁²c₄ (T1T1T4) and c₂³ (T2T2T2) are invariant, because 1 + 1 + 4 ≡ 2 + 2 + 2 ≡ 0 mod 6.
  - The question "singlet or doublet" is therefore physical, but it needs three-point
    (factorisation) information, not just one-loop information.

### 1.2 The class decomposition and its constraints

**The decomposition.** Write the coupling as a sum over the classes c ∈ M₁ of the connecting
vector, Y = Σ_c Θ_c 𝒯_c:
- Θ_c is part 8's classical instanton sum. It is constant on the shear orbits (part 10, exact).
- 𝒯_c is a tensor of the three ground-state spaces.

**The constraints** (`heuristic`, each standard in symmetric orbifolds):

| | constraint | origin |
|---|---|---|
| (R1) | each 𝒯_c is Δ(27)-invariant | translations do not change the connecting vector |
| (R2) | for some Lagrangian line L ⊂ M₁ and ℓ ∈ L, R_ℓ = U_ℓ ⊗ U_ℓ⁻¹ ⊗ 1 acts on 𝒯_c by ω^{⟨ℓ, c⟩} | the "position" (space-group) selection rule: at zero connecting vector the two strings sit at the same place, i.e. have the same L-label |
| (R3) | 𝒯_{S c} = χ·(D⊗D⊗D)𝒯_c | σ_S is a symmetry and permutes the classes (part 10) |

**The computation.** `class_tensor_solutions` solves (R1)–(R3) as one linear system (9 × 27
unknowns) for each of the 4 lines L and each χ ∈ {1, ω, ω²}.

| L | χ (T1T1T4) | solutions | 𝒯₀ ≠ 0 possible | total coupling for Θ constant on shear orbits |
|---|---|---|---|---|
| H₀ (shear-fixed) | 1 | 5 | **yes** | **Y₀ only (singlet)** |
| H₀ | ω² | 2 | no (𝒯₀ = 𝒯_{H₀} = 0) | Y₁, Y₂ (doublet), from the 6-orbit only |
| H₀ | ω | 2 | no | 0 |
| any other line | any | **0** | — | — |

For T2T2T2 (3̄, D̄) the table is the same with ω ↔ ω².

**Reading.**
- **The position line is H₀.** If L is not shear-invariant, (R2) for L and for S(L) together make
  𝒯₀ invariant under non-commuting relative operators, so 𝒯₀ = 0. In fact every 𝒯_c then
  vanishes. Only H₀ is shear-invariant (`shear_invariant_lines`). This matches the symmetric
  orbifold: the modular T (B-shift) fixes the momentum line pointwise, and the momentum line is
  the diagonal one.
- **χ = 1, the singlet.**
  - **The input.** The class-0 term contains v = 0: no instanton, an unsuppressed coincident
    coupling. Its classical factor is Θ₀ = 1 + 6e^{−π/√3} + …, because class 0 has 6 vectors with
    Q = 2/3. Its quantum prefactor is nonzero in every known orbifold (Dixon–Friedan–Martinec–
    Shenker, Nucl. Phys. B282 (1987) 13; Hamidi–Vafa, Nucl. Phys. B279 (1987) 465). We take
    𝒯₀ ≠ 0 as the physical input.
  - **The consequence.** Only χ = 1 allows it.
  - **What cancels.** The six 6-orbit classes form two shear 3-cycles c → c + h → c + 2h. Their
    tensors are related by D⊗D⊗D with eigenvalue ω, so each 3-cycle sums to (1 + ω + ω²)𝒯_c = 0.
  - **What survives.** The coupling is

        Y = (Θ₀ t₀ + Θ_{H₀}(t₁ + t₂))·Y₀.

    The t's are three free constants (one per class in {0} ∪ H₀). The mirror relates t₁ and t₂.
- **Trace form.** Each |Tr D_k| = √3 = √(number of shear-fixed classes), as for any Weil
  operator. The answer χ = 1 in invariant form is

      Tr(φ|T1)²·Tr(φ|T4) = (2 + ω)³ = 3√3·i,

  `traces`. Equivalently, in the gauge c_k = 1, the shear acts on every twisted sector by the
  bare Weil operator: D on T1 and T4, D̄ on T2. This gauge is also consistent with T1T2T3, whose
  invariant δ_ij is fixed by D ⊗ D̄. The gauge is defined up to the quantum ℤ6.
- **Left-moving phases.** σ_S acts trivially on the right movers and on the gauge lattice. So
  c_k is *entirely* a left-moving twisted-vacuum phase, and the result says it is trivial (up to
  the quantum ℤ6).

### 1.3 Mass pattern

Y₀ = Σ_i e_i ⊗ e_i ⊗ e_{−2i} = Σ_i e_i ⊗ e_i ⊗ e_i, since −2i ≡ i mod 3.

**The mass matrix.**
- It is M_ij = Y_ijl ⟨T4_l⟩ = δ_ij v_i (exact). The family masses are the components of the T4
  vacuum value in the shear basis.
- A vacuum along one family gives (1, 0, 0): one massive family, two massless (part 10's
  `mass_patterns`).
- The fully X-symmetric vacuum v = (1, 1, 1) would give three equal masses.

**Two more points.**
- **Identical fields.** Y₀ is symmetric in the two T1 factors, so it survives even for identical
  T1 fields (equal momenta). The doublet's antisymmetric part would have needed distinct momenta,
  and it is gone anyway.
- **Where hierarchies must come from.** The classical hierarchy of part 8 (e^{−π√3} entries)
  does **not** appear in the trilinear mass matrix. Hierarchies must come from the T4 vacuum
  alignment and from higher-order couplings (`heuristic`).

## 2. R-charges field by field (task 1, second half)

**The constraints.** Write the R-phase of a field of sector k under an element with right-moving
plane angles (β₆, β₃, β₂) as the right-moving H-momentum part q_sh·β (part 10's table) plus a
left-moving vacuum phase λ_k. The cubic couplings require:
- T1T1T4: 2λ₁ + λ₄ ≡ 0;
- T1T2T3: λ₁ + λ₂ + λ₃ ≡ 0;
- T2T2T2: 3λ₂ ≡ β₂ − β₃.

The last one is part 10's mismatch e^{i(β₃ − β₂)}.

**The gauge freedom.** The solutions form a coset of the group of "charges" (a, λ₂⁰, −a − λ₂⁰, −2a)
with 3λ₂⁰ ≡ 0. That group contains the quantum ℤ6 (charge ∝ k). Couplings to untwisted fields
would fix the rest. `r_charge_table` uses the gauge λ₁ = λ₄ = 0, λ₂ = −λ₃ = (β₂ − β₃)/3 and checks
all 54 mirror elements and all 54 family-trivial elements of Stab(h): every cubic coupling
carries W's phase.

**The left phases come in multiples of 20°.** T2 then carries exactly one third of W's phase.

**The clean representative.** Nine mirror elements have β₂ = β₃, and they need λ = 0:
- (60, 60, 60), (60, 180, 180), (60, 300, 300);
- (180, 60, 60), (180, 180, 180), (180, 300, 300);
- (300, 60, 60), (300, 180, 180), (300, 300, 300).

For these the symmetric-orbifold H-momentum rule holds with no left-moving correction. The
element with β = (60°, 60°, 60°) gives the table of §0: ℤ6 charges (1, 0, 1, 1, 0, 1) for
(T1₊, T1₋, T2, T3₊, T3₋, T4) and 3 for W. Checks: 1 + 1 + 1 = 3 (T1₊T1₊T4), 1 + 1 + 1 = 3
(T1₊T2T3₊), 1 + 1 + 1 = 3 (T2T2T2).

**The Δ(54) part.** On the families this element acts as P: e_i ↦ e_{−i}. P⊗P⊗P fixes Y₀
(`mirror_on_singlet`), so the singlet coupling is R-covariant. On the supercharges the element is
of order 12, a ℤ12 with ℤ6 on W (part 10).

**Caveat.** That the left-moving vacuum phases are exactly these, and not these times an element
of the residual group, needs the same three-point data as §1.1. What is solid is:
- consistency: a solution exists for all 108 elements;
- the clean representative with λ = 0.

## 3. The equal-action coincidence (task 2)

`action_form_facts` (exact identities, `qfauto`, enumeration to 1e-9).

| quantity | value |
|---|---|
| connecting lattice R (no Φ2 component) | rank 16 |
| action form Q = \|E₃v\|²₊ + \|E₆v\|²₊/3 | **= \|(1 − g)v\|²₊ / 3** exactly (since \|1 − ω\|² = 3 and \|1 − e^{iπ/3}\|² = 1) |
| det Q; 3Q integral | 1; yes |
| \|Aut(R, 3Q)\| | **165 888** = 2¹¹·3⁴ (every generator preserves class 0, checked on its short vectors) |
| vectors with Q ≤ 2 | 6 at 2/3 and 12 at 4/3 (all in class 0); 156 at 2 |
| Aut-orbits on the Q = 2 vectors | class 0: 6 and 72; **H₀: 6; 6-orbit: 72**, four separate orbits |
| H₀ minimisers | Φ3 only, purely right-moving (L, R) = (0, 2); ⟨v, v⟩ = −2: roots of the right A2 |
| 6-orbit minimisers | Φ3 (2/3, 2/3), Φ6 (2, 0); ⟨v, v⟩ = +2 |
| per-class shells Q = 2, 8/3, 10/3 | H₀: 3, 126, 1044; 6-orbit: 12, 144, 513 |

So the instanton action is the single norm S = (π/2√3)|(1 − g)v|²₊.

**Verdict.**
- **No symmetry.** No symmetry of the action form, and so none of the model (C ⊂ Aut(R, 3Q)),
  relates the two orbits.
- **Different objects.** Their theta series differ from the second shell on.
- **An accident.** The coincidence is an arithmetic accident of the first shell: a right-moving
  root (norm 2 in the A2 of the geometric torus) and a mixed vector with Q = 4/3 + 2/3 happen to
  have the same weighted norm.
- **No physical effect.** After §1, the 6-orbit classes feed only the doublet, which cancels.

## 4. Next steps (for 4D)

1. **Check (R2) against an explicit three-point function.** For example, use a symmetric
   sub-orbifold of the same lattice, or the twist-field OPE of Dixon et al. with the asymmetric
   majorant. That would turn §1 from `heuristic` into `numerical`.
2. **The T4 vacuum alignment.** The family masses are now the components of ⟨T4⟩. Their
   hierarchy is a potential-minimisation question (F- and D-flatness with the order-81 group),
   not an instanton question.
3. **Couplings with untwisted fields** (U·T_k·T_{6−k}). They fix the residual R-charge gauge of
   §2.

## Reproduction

```bash
PY=local/.venv/bin/python
nice -n 10 $PY math-tools/cocycle_lift.py                                   # all (~2 min, cypari2)
STRINGS4D_SLOW=1 nice -n 10 $PY -m pytest tests/test_math_part11.py -q      # 12 tests (~40 s)
```
