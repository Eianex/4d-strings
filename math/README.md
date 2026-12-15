# math/ — AI-generated Lean mathematics, studied for patterns

This folder is the home of the **math branch** (`math/main`, work branches `math/<topic>`). It holds three external
Lean 4 formalizations as **git submodules**. Nothing here is our work, and nothing here has been built or checked by
this repository: the verification status below is the one reported by the authors and by independent checkers.

The research notes about these repositories live in [`notes/math/`](../notes/math/) (start with
[`notes/math/survey.md`](../notes/math/survey.md)).

## The "one definition" in plain words (what we found so far)

*For math enthusiasts. Status: **heuristic reading** of the Lean code: the structure is read directly off the
definitions (and the core restated in readable Lean typechecks against Mathlib), but nothing in Alpöge's repository has
been compiled here, and the interpretation is ours. Details: [`notes/math/the-one-definition.md`](../notes/math/the-one-definition.md)
and [`notes/math/one-definition-construction.md`](../notes/math/one-definition-construction.md).*

Levent Alpöge said that once they found "the right definition" for an "absolute shtuka", everything was ready, and
41 hard theorems (abc, Vojta, effective Mordell, …) followed. "Shtuka" is the Russian word *штука*, "thing": we read it
as **the definitive thing**, the one idea all those proofs share. No file is called that, so we reconstructed it from
which definitions every proof depends on (the core appears in 55 of the 56 statement files).

**The short version (synthesis after part 11, [`notes/math/absolute-shtuka.md`](../notes/math/absolute-shtuka.md)).**
- **Before:** an integer object (a matrix, a lattice).
- **After:** the same object modulo every prime p at once.
- **The price:** whatever is lost modulo ℓ costs log ℓ per unit.
- **The budget:** the total price is at most the object's size, one real number (a determinant,
  an entropy, a Gaussian/theta value).
- **Why:** a nonzero integer is at least 1.

Everything else makes this one rule work in every characteristic. The reductions are built over
the prime fields, so the Frobenius fixes them. Sizes become Gaussian by a central limit theorem.
When the object is even and self-dual, what is lost is always a square. The rule itself and the
square law are **proved in Lean** here. The CLT and Frobenius parts are read off Alpöge's code, not
compiled. Calling all this "the one idea" is our reading, not a theorem.

**The thing: one way to measure "how much information" that works the same in every arithmetic.**

1. **A dimension that can be any real number.** Think of a vector space, but where a subspace may have dimension 2.7.
   The dimension still adds up correctly and does not change if you multiply by an integer matrix.
2. **Orderings that behave like bell curves.** The objects are *filtrations* (ways of ordering information from
   coarse to fine). Any two of them behave like two random variables with a joint **Gaussian** (bell-curve) law, and
   the distance between them is like a variance. The space of all of them is "negatively curved" (CAT(0)), which means
   averages and distances behave very well.
3. **Where the bell curve comes from: the central limit theorem.** The model is not given by a formula. You start from a
   simple model and replace every object by a weighted average of many independent copies (weights with
   w₁² + w₂² + … = 1), then take a limit. Exactly as averages of many dice rolls become a bell curve, everything becomes
   Gaussian. The code proves this central limit theorem itself; we also checked it numerically.
4. **One model for every prime at once ("absolute").** The same model lives over the rational numbers **and** has a
   version modulo every prime p, with the same dimensions. A single "Frobenius" ingredient (raising to the p-th power)
   is trivial over the rationals and the real Frobenius mod p, so one piece of code covers all cases.
5. **A size (degree), like a height.** Each object gets an arithmetic size. It has no formula either: it is defined as
   the best additive measure compatible with six families of inequalities. Primes enter through one single rule, which
   already has the shape of the abc inequality: Σ_p log p · (what you lose mod p) ≤ (size of the integer data).

**The before-and-after trick behind the proofs.** Encode the problem (for example a + b = c in abc) as one of these
orderings ("before"). At each prime p, compare it with a point built from the Frobenius ("after"). Bound the gap using
the good geometry of the curved space, then add up log p over all primes and compare with the size. For abc this gives
an explicit inequality: log c − log rad(abc) ≤ 12 log c / (log₂ log₂ log₂ c − 78).

**The Riemann-hypothesis side** (`project-zeros`) adds one more rule: dimensions mod p do not change when the numbers
are raised to the p-th power. That is the closest thing in the code to a "shtuka" in the technical sense. From it come
one-sided bounds on sums over primes, the same skeleton as the independent short proof in `grh-lean`, whose main
inequality is even named `star` (comparison: heuristic).

**One inequality underneath ("one star", parts 3–4).** Both `star` inequalities, and even the one deep combinatorial
input of the starting model, reduce to the same elementary chain. For an integer matrix with nonzero determinant:

  Σ_p log p · (rank lost mod p) ≤ log |det| ≤ log (Hadamard bound) and log |det| ≤ log perm.

The left inequality holds because a nonzero integer is at least 1 in absolute value, so each prime p dividing it
contributes at least log p. The right ones are size bounds. For example, the deep input says that "half the identity
matrix, modulo integers" cannot have small rank. The reason is that det(1 + 2Z) is an odd integer, so it is ≥ 1 in
absolute value, while a low rank would force it to be tiny. This chain is now **proved in Lean** with no `sorry`
(`lean/FourDStrings/Math/OneStar.lean`, theorem `one_star`). Part 5 closed the last link, Alpöge's entropy bound on
the permanent: log perm ≤ Σ w log(a/w), where the gap between the two sides is a relative entropy, so it is ≥ 0.
So Alpöge's `star` for square integer matrices is proved (`alpoge_star_square`), and so is the "½·identity mod ℤ"
rank lemma (`rank_half_identity_mod_one`), both in Lean. Calling this "the one idea" behind both proofs is a
heuristic reading, not a theorem.

**A bridge to our 4D strings (parts 5–6, now proved in Lean).** In the twisted sectors of our lattice orbifolds, the
"slack" number is always a perfect square, namely the square of the number of twisted ground states. The reason is
that a natural pairing on the slack group is alternating exactly when the lattice is even, and a finite group with
such a pairing has square order. Part 6 proves both steps in Lean (`lean/FourDStrings/Math/SquareTheorem.lean`), with
no positivity assumed, so it covers the indefinite Narain lattices of the 4D models too. Consequence: the
"integral degeneracy" check that several model notes list can never fail. It also says that in the rigid Z6-II
models no twisted sector can have 3 ground states (they have 1, 1 and 2), so three families there must come from the
gauge group, as the model notes found. In the Leech model with 3 families, the three copies carry a group of order 27.
Alpöge's `star` is now also in Lean for rectangular matrices with general column masses
(`RectangularStar.lean`) and for matrices of any rank (`LowRankStar.lean`, part 8).

**A flavour symmetry for the three families (part 7).**
- **The symmetry.** In the Leech model with three families, sliding the internal torus by suitable
  constant vectors survives the orbifold. On the three families these slides act as two 3×3
  matrices:
  - a cyclic **shift** e₁ → e₂ → e₃ → e₁;
  - a **phase** diag(1, ω, ω²), with ω = e^{2πi/3}.

  The two commute only up to ω, and together they make a group of order 27 called **Δ(27)**,
  well known to people who build models of quark and lepton masses.
- **The checks.** It commutes with the twist, the gauge group and supersymmetry. Its "up to ω"
  part is just the sector number mod 3. Every other slide acts like an ordinary gauge
  transformation. (Lattice checks: exact computer arithmetic. That it is a symmetry of the full
  theory: a physical argument.)
- **The consequence.** While Δ(27) is unbroken, the Yukawa couplings that give masses allow only
  a few family patterns: 3 of 27, or 1 of 9. In the second case the three families come out with
  **equal masses**. Different masses need something that breaks Δ(27).
- **The doubled sector.** In the sector where the twist acts by a half-turn, each charged state
  comes in two copies. The computation confirms that the twist gives the two copies different
  phases, 1, ω or ω², never the same one. So after projection at most one copy survives.

**Stability of the gauge lattices (parts 4–7).** We ask whether some sublattice of the gauge lattice
is "denser" than the whole, which would split off a sector. Part 7 rules out the last small case,
determinant 4, at every open rank, by gluing the sublattice into one of the 24 Niemeier lattices.
Twelve more ranks are now settled, and no new splitting appeared. What is left are a few ranks
where determinants 5–9 must still be ruled out.

**Couplings between the three families (part 8).**
- **Where couplings come from.** Three twisted strings join by sweeping a small triangle, and the
  coupling falls exponentially with its area.
- **The equal-mass coupling of part 7.** The twists forbid any triangle in the planes that carry
  the families, so it is a pure selection rule. The masses are equal and of normal size.
- **The other couplings.** Their triangles are equilateral, as in the classic Z3 orbifold. Every
  "different family" entry costs at least e^{−π√3} ≈ 0.004 (lattice minima: exact computer
  arithmetic; the area formula: a physical argument).
- **A possible pattern.** If one of these drives the masses, one family is heavy and two are light,
  like the real quarks. This is an idea to check: the full sums and prefactors are not computed.
- **No Δ(54)?** Corrected in part 9 (below): the part-8 search was too narrow.
- **Lean.** Alpöge's `star` now holds for integer matrices of any rank (`LowRankStar.lean`).

**The idea tested on all 41 statements (part 9, [`notes/math/one-definition-part9.md`](../notes/math/one-definition-part9.md)).**
- **It fits.** 40 of the 41 statements use the "before" object, the "after" machinery and the
  budget directly (dependency counts: exact computer arithmetic on the source; what each piece
  means: our reading).
- **The price rule is paid once.** Alpöge's `star` is used to *build* the before-object. Only 10
  of the 56 proof files mention it; the proofs spend a size called the degree instead.
- **One master lemma.** 17 proof files pass, on every path, through a single "zero lemma" for
  auxiliary polynomials with explicit bounds, the classical Thue–Siegel–Roth method. 3 more pass
  through explicit abc.
- **The exception teaches the most.** Schmidt's subspace theorem is proved with no model at all,
  but with the same inequality in finite dimension: a lattice, its reductions mod prime powers,
  their index, and Minkowski's bound. So the "штука" is the inequality. The big model is what
  makes it uniform and sharp.
- **Squares again.** Wherever theta functions appear (torsion, heights, Zilber–Pink, the RH
  proof), a square appears with them, as in our square theorem.

**Δ(54) after all, plus a bigger flavour group (part 9).** We searched all 62 208 lattice
symmetries that commute with the twist (exact computer arithmetic).
- **Δ(54) exists, but not as flavour.** The mirror that enlarges Δ(27) to Δ(54) does exist. But
  it always also rotates the supersymmetry charge or mirrors the right-moving torus, so it is an
  "R-symmetry" or CP-like, not a flavour symmetry.
- **A new flavour symmetry.** An order-3 "shear" of the family labels acts only on the left-movers
  and does not touch the gauge group. So the family symmetry is at least a group of order 81,
  Δ(27) ⋊ ℤ3. That this lattice symmetry is a symmetry of the whole theory is a physical
  argument.
- **Lean.** Every rank-r integer matrix has a nonsingular r × r minor, so Alpöge's `star` now
  holds for any integer matrix with no extra hypothesis (`NonsingularMinor.lean`).

**The finite штука in Lean, the "Flat" route, and what the order-81 group does (part 10,
[`notes/math/one-definition-part10.md`](../notes/math/one-definition-part10.md)).**
- **Lean.** The finite-dimensional version is now proved (`FiniteShtuka.lean`). Reduce ℤⁿ modulo
  prime powers p^a: the vectors that become zero form a sublattice whose index is at most Π p^a.
  If that price is smaller than the number of points in a box, (B + 1)ⁿ, two points of the box
  have the same reduction, and their difference is a short nonzero vector (Siegel's lemma, the
  pigeonhole form of Minkowski). For a lattice Aℤⁿ, the left side of `one_star` is at most the
  log of the index, which is at most the log of Hadamard's bound. So `star`'s "price" is the
  log-index of a lattice.
- **The second route is the same idea.** The abc proofs that avoid the auxiliary-polynomial zero
  lemma use derivatives instead of reductions mod p. Kähler differentials are killed by the
  "different" of the number field, which has size |disc F|. That is where the log|disc F| term of
  relative abc comes from. It is the polynomial abc proof by differentiation (Mason–Stothers),
  applied to the same price/budget inequality: a second technique, not a second idea (reading of
  the source).
- **Family symmetry.** The order-81 group is "each family has its own cube-root phase, plus the
  cyclic shift". Together with the mirror, it groups the 9 coupling classes into 1 + 2 + 6.
  That is exactly the pattern of sizes found in part 8, so that pattern is symmetry, not
  accident.
- **It cuts the couplings.** It splits the three allowed couplings of T1·T1·T4 into one plus two
  with different charges. Only one kind can survive: either one massive family, or two degenerate
  ones (exact group theory; which one needs a phase we have not computed).
- **The mirror is an R-symmetry.** The Δ(54) mirror always multiplies the superpotential by an odd
  power of e^{iπ/3} (exact angles). It is an R-symmetry, as in the "eclectic" flavour groups of
  string models.

**Which coupling survives, and the R-charges (part 11,
[`notes/math/one-definition-part11.md`](../notes/math/one-definition-part11.md)).**
- **The singlet survives.**
  - **The question.** The shear acts on the three families with one extra cube-root phase. Pure
    group theory and one-loop consistency leave that phase open.
  - **What decides it.** A coupling is a sum over "how far apart" the strings meet. The
    zero-distance term is of order 1 and never vanishes in known orbifolds.
  - **The answer.** An exact linear-algebra computation shows it is allowed only for the trivial
    phase. So the "same-label" coupling T1ᵢ·T1ᵢ·T4ᵢ survives, and the two-family alternative
    cancels exactly, in threes, because 1 + ω + ω² = 0. (Exact algebra; that the
    zero-distance term is nonzero: a physical argument.)
  - **The consequence.** The three family masses are the three components of the T4 vacuum
    value. A vacuum along one family gives one heavy family and two massless ones. The
    instanton hierarchy of part 8 cancels out of these masses.
- **R-charges.** One mirror element needs no correction from the left-movers. It gives a ℤ6
  R-symmetry with charges T1₊ = T2 = T3₊ = T4 = 1, T1₋ = T3₋ = 0 and W = 3 (physical
  argument).
- **The equal-action "accident" is an accident.**
  - The instanton action turns out to be one single length, |(1 − g)v|².
  - None of its 165 888 symmetries relates the two orbits with action π√3 (exact computer
    arithmetic).
  - After the result above, the 6-orbit only feeds the cancelled doublet, so the accident does
    not matter.

**What the math line gave 4D, in one list:**
[`notes/math/math-to-4d-summary.md`](../notes/math/math-to-4d-summary.md).
- the square theorem;
- the NSV check as a theorem;
- the order-81 family symmetry and the mass pattern;
- the R-symmetry;
- the `one_star`/`star` tools.

Verdict: no further *pure-math* direction would change a 4D conclusion. What is still worth doing
is physics: an explicit twisted three-point function, and the alignment of the T4 vacuum.

**Open:**
- an explicit three-point function of twisted fields, to make "the singlet survives" a computation;
- the T4 vacuum alignment (F- and D-flatness with the order-81 × ℤ6^R symmetry);
- couplings with untwisted fields, to fix the remaining R-charge freedom;
- (pure math, no longer needed for 4D) the number-field finite штука and Mason–Stothers in Lean,
  the det 5–9 HN cases, and an expert check of the rank lemma and the matrix square theorem.

## The submodules

| Path | Source | Pinned commit (upstream HEAD on 2026-12-15) | Licence |
|---|---|---|---|
| `math/grh-lean` | <https://github.com/lsernau/grh-lean> | `72fead102f663d5c7a407964a13dc0cf9d977207` | Apache-2.0 (Copyright 2026 Anthropic, PBC) |
| `math/alpoge-arithmetic` | <https://github.com/Deicyde/alpoge-dec14> | `e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92` | **none** (see below) |
| `math/riemann-hypothesis-original` | <https://github.com/leanprover-community/riemann-hypothesis> | `89cd90918982aa331788b087dd500e03ca12eef3` (`main`) | Apache-2.0 |

### `math/grh-lean` — a short Lean 4 proof of RH and of GRH for Dirichlet L-functions

- **What it is.** A Lean 4 + Mathlib proof of Mathlib's `RiemannHypothesis` and of the Generalized Riemann Hypothesis
  for all Dirichlet L-functions (five theorems in `src/Main.lean`, stated in Mathlib's terms in `src/Statements.lean`),
  using only the axioms `propext`, `Classical.choice` and `Quot.sound`.
- **Origin.** In its README's words: "The proof is Levent Alpöge's, with Claude", and the repository is "a shorter
  rewriting of Levent Alpöge's Lean proof (see <https://alpo.ge/remark.pdf>)", produced by Luke Sernau with colleagues at
  Anthropic and Claude. Two editions: `grh/` (readable, ~300k lines of code; 803 `.lean` files, 477k lines in all) and
  `grh-compact/` (same five theorems, ~76k lines of code; 794 files, 113k lines in all). Lean v4.35.0, Mathlib `56a00585`.
- **Verification status (reported upstream).** Every file compiles without `sorry`; the export of the five theorems is
  accepted by the independent kernels nanoda, con-leche and con-ron; Comparator accepted the proofs against
  `Challenge.lean`. The authors state that no mathematician has read the proof through and that no paper comes with it.

### `math/alpoge-arithmetic` — the Alpöge–Anonymous–Claude proofs of 41 arithmetic statements

- **What it is.** An unmodified mirror (by the GitHub user Deicyde) of the Lean source of the Alpöge–Anonymous–Claude
  proofs, as posted by Andrew Sutherland: 15 Lean projects (`Arithmetic/project-01` … `project-13`, `project-zeros`,
  `project-zilber-pink`), 100,526 files, ~14.6 M lines, about 1 GB on disk. The statements include abc (several forms),
  Vojta, effective Mordell / Faltings / Shafarevich, Szpiro, Bombieri–Lang, Zilber–Pink, Serre uniformity, the Skolem
  problem, Artin holomorphy, Dedekind's conjecture and the extended Riemann hypothesis. In each project the statements
  and final theorems are in `src/Statements/`. Lean v4.34.1, Mathlib `d13f23b7`.
- **Origin.** Alpöge published the 41 statements on 7 December 2026 and sent the proofs to Sutherland on 12 December;
  Sutherland posted them as 14 tarballs; the mirror was made from those tarballs on 14 December 2026 and is checked
  against `tarballs.sha256`.
- **Verification status.** Andrew Sutherland reports that all 41 published statements pass every check that finished,
  with only the three standard axioms, and that whether the statements say what is intended is a separate question:
  <https://math.mit.edu/~drew/alpoge-anon-claude/>.
- **Licence.** The tarballs carry no licence and the mirror grants none: rights remain with the authors. We only
  reference the mirror as a submodule; we copy no file from it into this repository.
- **Note.** In the source all non-Mathlib identifiers are obfuscated (`w903466`, `P/M70436.lean`, …) and there are no
  comments. Structure has to be read from the types.

### `math/riemann-hypothesis-original` — the Lean community's RH repository (gitlink only)

- **What it is.** "Lean formalization of the Riemann Hypothesis (Alpöge, 2026-11-20) being cleaned up by members of the
  Lean community" (`leanprover-community/riemann-hypothesis`). The repository is about 1.3 GB.
- **Which version is pinned.** Its `main` branch, which since 25 November 2026 is a condensed version based on the
  readable edition `grh/` of `grh-lean` at `72fead1`. The original ~17M-line release (from <https://alpo.ge/remark.pdf>,
  2026-11-20) is kept on its `original` branch (`40e56bab026552e089d7afcfeff08d2defb9c005` on 2026-12-15), and the
  community's first clean-up on `alpoge` (`0ca81d6329f57a9987329221c974350bdc370e4d`).
- **Not checked out.** Only the `.gitmodules` entry and the gitlink are committed, with `update = none`, so a plain
  `git submodule update --init` skips it.

## Fetching the submodules

A clone of this repository does not fetch them. Fetch only what you need, shallowly:

```bash
git submodule update --init --depth 1 math/grh-lean              # ~40 MB
git submodule update --init --depth 1 math/alpoge-arithmetic     # ~1 GB
# The 1.3 GB community repository is skipped by default (update = none). To fetch it anyway:
git submodule update --init --depth 1 --checkout math/riemann-hypothesis-original
```

**Do not build them on a shared machine.** Each is its own Lake project with its own Lean and Mathlib pins; a build of
`grh/` takes one to two hours on 12 cores with 24 GB of memory, and the Alpöge projects have 3,000–13,000 modules each.
Our `lean/` lakefile, `ruff`, `pytest` and `scripts/results.py` never look inside `math/`.

## Purpose (owner direction, 2026-12-15)

Study **how** these AIs derived the results in Lean, and turn what we learn into a reusable toolkit:

1. **Top priority: find the absolute shtuka.** The owner's brief is that Alpöge's 41 results rest on a single
   definition, the *absolute shtuka*. Find it in the obfuscated source, or failing that give the best reconstruction
   that pattern matching across the 15 projects supports (no file or identifier is named "shtuka"; the survey lists the
   candidates), state it in plain mathematics, and map which results use which consequences of it.
2. **Shared patterns.** What the 15 projects and the GRH proof have in common: shared core files, recurring structures
   (rank/length functions on modules, modular-lattice valuations, metric cones, ultraproducts, heights), proof
   architectures and automation settings.
3. **How RH/GRH is proven.** Follow `grh/GUIDE.md`: the reduction to a one-sided bound, the three theorems A
   (short forms), B (enough forms) and C (integral forms are long), and the main inequality.
4. **A math toolkit for 4D strings.** Reusable Lean and Python pieces that the string-theory branches can use: modular
   forms and theta functions, lattices (Niemeier, Narain), L-functions, heights and Arakelov-type degrees.

## Credits

- **Levent Alpöge** — the proofs of RH/GRH and of the 41 arithmetic statements (<https://alpo.ge/>), with **Claude**
  (Anthropic) and, for the 41 statements, an **anonymous collaborator**.
- **Luke Sernau and colleagues at Anthropic**, with Claude — the short rewriting `grh-lean`.
- **Andrew Sutherland** (MIT) — independent verification and publication of the Alpöge–Anonymous–Claude sources.
- **Deicyde** — the unmodified mirror `alpoge-dec14`.
- **The Lean community** (`leanprover-community`) — the clean-up of the RH formalization, Mathlib, and the kernels and
  tools (nanoda, Comparator, …) used to check these proofs.

## Resumen en español

`math/` es la casa de la rama de matemáticas. Contiene, como submódulos de git, tres formalizaciones en Lean 4 hechas
con IA: la prueba corta de la hipótesis de Riemann y de GRH de Dirichlet (`grh-lean`, Alpöge con Claude, reescrita por
Luke Sernau y Anthropic; Apache-2.0), las pruebas de los 41 enunciados aritméticos de Alpöge–Anónimo–Claude
(`alpoge-arithmetic`, espejo sin licencia, verificado por Andrew Sutherland) y el repositorio de la comunidad de Lean
sobre RH (`riemann-hypothesis-original`, solo el puntero; no se descarga por defecto). Nada de esto es obra nuestra ni lo
hemos compilado. La prioridad número uno es encontrar el *shtuka absoluto*, la «única definición» de la que salen los 41 resultados
de Alpöge, o su mejor reconstrucción. Además, estudiar cómo llegaron esas IAs a los resultados (los patrones comunes; la arquitectura de la prueba de RH/GRH) y construir una caja de herramientas
reutilizable (formas modulares, redes, funciones L, alturas) para la investigación de las cuerdas en 4D. Para descargar un
submódulo: `git submodule update --init --depth 1 math/grh-lean`.
