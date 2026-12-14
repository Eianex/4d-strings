module

public import Mathlib.Data.List.Lex
public import Mathlib.Algebra.Field.Basic
import Mathlib.Tactic.LinearCombination

@[expose] public section

namespace FourDStrings.FractionalShuffle

/-- Two consecutive contractions distinguish both orders of two distinct modes. -/
theorem two_mode_injective {K : Type*} [Field K] (ζ x y : K) (h : ζ ^ 2 ≠ 1)
    (first : x + ζ * y = 0) (second : ζ * x + y = 0) : x = 0 ∧ y = 0 := by
  have hn : 1 - ζ ^ 2 ≠ 0 := sub_ne_zero.mpr (Ne.symm h)
  have hx : (1 - ζ ^ 2) * x = 0 := by linear_combination first - ζ * second
  have hy : (1 - ζ ^ 2) * y = 0 := by linear_combination second - ζ * first
  exact ⟨(mul_eq_zero.mp hx).resolve_left hn, (mul_eq_zero.mp hy).resolve_left hn⟩

abbrev ModePair := ℕ × ℕ

def letters (p : ModePair) : List ℕ := [p.1, p.2]

def descending (p q : ModePair) : Prop :=
  q.1 < p.1 ∨ (q.1 = p.1 ∧ q.2 < p.2)

/-- The index identifies the lane from which the head is taken. Completed lanes disappear. -/
inductive Pick : List (List ℕ) → ℕ → ℕ → List (List ℕ) → Prop
  | last {x : ℕ} {rest : List (List ℕ)} : Pick ([x] :: rest) 0 x rest
  | more {x y : ℕ} {ys : List ℕ} {rest : List (List ℕ)} : Pick ((x :: y :: ys) :: rest) 0 x ((y :: ys) :: rest)
  | later {lane : List ℕ} {rest left : List (List ℕ)} {k x : ℕ} : Pick rest k x left → Pick (lane :: rest) (k + 1) x (lane :: left)

/-- A shuffle path records the lane choices and the output word. -/
inductive Interleave : List (List ℕ) → List ℕ → List ℕ → Prop
  | done : Interleave [] [] []
  | step {lanes left : List (List ℕ)} {choices word : List ℕ} {k x : ℕ} : Pick lanes k x left → Interleave left choices word →
      Interleave lanes (k :: choices) (x :: word)

def pairWord (pairs : List ModePair) : List ℕ := (pairs.map letters).flatten

private def HeadsBelow (b : ℕ) (lanes : List (List ℕ)) : Prop :=
  ∀ lane ∈ lanes, lane.headD 0 < b

private theorem headsBelow_cons (b : ℕ) (lane : List ℕ) (rest : List (List ℕ)) :
    HeadsBelow b (lane :: rest) ↔ lane.headD 0 < b ∧ HeadsBelow b rest := by
  simp [HeadsBelow]

private theorem pick_below {b k x : ℕ} {lanes left : List (List ℕ)} (take : Pick lanes k x left)
    (bound : HeadsBelow b lanes) : x < b := by
  induction take with
  | last => exact (headsBelow_cons _ _ _).mp bound |>.1
  | more => exact (headsBelow_cons _ _ _).mp bound |>.1
  | later _ ih => exact ih ((headsBelow_cons _ _ _).mp bound).2

private theorem pair_heads_below {pairs : List ModePair} {b : ℕ}
    (bound : ∀ p ∈ pairs, p.1 < b) : HeadsBelow b (pairs.map letters) := by
  intro lane mem
  obtain ⟨p, hp, rfl⟩ := List.mem_map.mp mem
  exact bound p hp

/-- Reading a first letter of an intact pair can expose only that pair's second letter. -/
private theorem pick_from_pairs {pairs : List ModePair} {k x : ℕ} {left : List (List ℕ)}
    (take : Pick (pairs.map letters) k x left) (b : ℕ) :
    ∃ p ∈ pairs, x = p.1 ∧
      (p.2 < b → (∀ q ∈ pairs, q.1 < b) → HeadsBelow b left) := by
  induction pairs generalizing k x left with
  | nil => cases take
  | cons p rest ih =>
    simp only [List.map_cons, letters] at take
    cases take with
    | more =>
      refine ⟨p, by simp, rfl, fun last first => ?_⟩
      exact (headsBelow_cons _ _ _).mpr
        ⟨last, pair_heads_below fun q hq => first q (by simp [hq])⟩
    | later next =>
      obtain ⟨q, hq, rfl, newHeads⟩ := ih next
      refine ⟨q, by simp [hq], rfl, fun last first => ?_⟩
      exact (headsBelow_cons _ _ _).mpr
        ⟨first p (by simp), newHeads last (fun r hr => first r (by simp [hr]))⟩

/-- Taking the leading increasing pair in one piece always realizes the concatenation. -/
theorem pairWord_interleave (pairs : List ModePair) :
    Interleave (pairs.map letters) (List.replicate (2 * pairs.length) 0) (pairWord pairs) := by
  induction pairs with
  | nil => exact .done
  | cons p rest ih =>
    have length : 2 * (p :: rest).length = (2 * rest.length + 1) + 1 := by simp; omega
    rw [length]
    simpa [List.replicate_succ, pairWord, letters] using
      (Interleave.step (Pick.more (x := p.1) (y := p.2) (ys := []))
        (Interleave.step Pick.last ih))

/-- For distinct increasing pairs sorted in descending lexicographic order, the greatest
    shuffle word is their concatenation. Its path always selects the first remaining lane. -/
theorem greatest_pair_shuffle (pairs : List ModePair) {choices word : List ℕ}
    (increasing : ∀ p ∈ pairs, p.1 < p.2)
    (ordered : pairs.Pairwise descending)
    (path : Interleave (pairs.map letters) choices word) :
    List.Lex (· < ·) word (pairWord pairs) ∨
      (word = pairWord pairs ∧ choices = List.replicate (2 * pairs.length) 0) := by
  induction pairs generalizing choices word with
  | nil =>
    cases path with
    | done => exact Or.inr ⟨rfl, rfl⟩
    | step take next => cases take
  | cons p rest ih =>
    have hp : p.1 < p.2 := increasing p (by simp)
    have hrest := (List.pairwise_cons.mp ordered).1
    have firstBounds : ∀ q ∈ rest, q.1 < p.2 := by
      intro q hq
      rcases hrest q hq with h | ⟨h, _⟩ <;> omega
    simp only [List.map_cons, letters] at path
    cases path with
    | step first tail =>
      cases first with
      | more =>
        cases tail with
        | step second after =>
          cases second with
          | last =>
            rcases ih (fun q hq => increasing q (by simp [hq]))
                (List.pairwise_cons.mp ordered).2 after with h | ⟨words, picks⟩
            · exact Or.inl (List.Lex.cons (List.Lex.cons h))
            · refine Or.inr ⟨by simpa [pairWord, letters] using words, ?_⟩
              have length : 2 * (p :: rest).length = (2 * rest.length + 1) + 1 := by
                simp; omega
              rw [length]
              simp [List.replicate_succ, picks]
          | later readRest =>
            exact Or.inl (List.Lex.cons (List.Lex.rel
              (pick_below readRest (pair_heads_below firstBounds))))
      | later readRest =>
        obtain ⟨q, hq, rfl, nextHeads⟩ := pick_from_pairs readRest p.2
        rcases hrest q hq with h | ⟨equal, smaller⟩
        · exact Or.inl (List.Lex.rel h)
        · cases tail with
          | step second after =>
            have below := pick_below second
              ((headsBelow_cons _ _ _).mpr ⟨hp, nextHeads smaller firstBounds⟩)
            rw [equal]
            exact Or.inl (List.Lex.cons (List.Lex.rel below))

/-- The concatenation records the original ordered list of pairs. -/
theorem pairWord_injective : Function.Injective pairWord := by
  intro pairs other same
  induction pairs generalizing other with
  | nil =>
    cases other with
    | nil => rfl
    | cons q rest => simp [pairWord, letters] at same
  | cons p rest ih =>
    cases other with
    | nil => simp [pairWord, letters] at same
    | cons q more =>
      simp only [pairWord, List.map_cons, List.flatten_cons, letters, List.cons_append,
        List.nil_append, List.cons.injEq] at same
      exact congrArg₂ List.cons (Prod.ext same.1 same.2.1) (ih same.2.2)

/-- A rectangular array of increasing pairs. The final index groups them in triples. -/
def rectanglePair (m : ℕ) (i k : Fin m) (s : Fin 3) : ModePair :=
  (i, m + 3 * k.val + s.val)

theorem rectangle_injective (m : ℕ) :
    Function.Injective (fun p : Fin m × Fin m × Fin 3 => rectanglePair m p.1 p.2.1 p.2.2) := by
  rintro ⟨i, k, s⟩ ⟨j, l, t⟩ h
  have first := congrArg Prod.fst h
  have second := congrArg Prod.snd h
  change i.val = j.val at first
  change m + 3 * k.val + s.val = m + 3 * l.val + t.val at second
  have indices : k.val = l.val ∧ s.val = t.val := by omega
  exact Prod.ext (Fin.ext first) (Prod.ext (Fin.ext indices.1) (Fin.ext indices.2))

theorem rectangle_pair_bounds (m : ℕ) (i k : Fin m) (s : Fin 3) :
    (rectanglePair m i k s).1 < (rectanglePair m i k s).2 ∧
      (rectanglePair m i k s).1 + 1 + ((rectanglePair m i k s).2 + 1) ≤ 5 * m := by
  dsimp [rectanglePair]
  omega

end FourDStrings.FractionalShuffle
