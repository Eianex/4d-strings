import FourDStrings.CubicChiralRing

namespace FourDStrings.CubicCouplings

/-- Positive-coefficient polynomials as lists of squarefree supports, retaining
duplicates as multiplicities. -/
def polynomialMultiply (left right : List Nat) : List Nat :=
  left.flatMap (fun a => right.filterMap (CubicChiralRing.multiply a))

/-- Four symmetric pair coordinates followed by the unpaired coordinates. -/
def coordinate (index : Nat) : List Nat :=
  if index < 4 then [2 ^ (2 * index), 2 ^ (2 * index + 1)] else [2 ^ (index + 4)]

/-- The normal Hessian contributes the product of the four pair coordinates,
up to the nonzero normalization of the twisted sector. -/
def twistedProduct (first second : Nat) : List Nat :=
  [0, 1, 2, 3, first, second].foldl
    (fun terms index => polynomialMultiply terms (coordinate index)) [0]

def topCoefficient (variables first second : Nat) (untwisted : List Nat) : Nat :=
  let terms := untwisted.foldl (fun terms index => polynomialMultiply terms (coordinate index))
    (twistedProduct first second)
  terms.count (2 ^ variables - 1)

def untwistedTriples : List (List Nat) :=
  (List.range 5).flatMap (fun i => (List.range 5).flatMap (fun j =>
    ((List.range 5).filter (fun k => i < j && j < k)).map (fun k => [i, j, k])))

theorem number_of_triples : untwistedTriples.length = 10 := by decide

/-- The full ten by ten matrix with columns indexed by triples is a permutation
matrix times 16: only the complementary triple couples to each pair. -/
theorem complement_couplings : ∀ i j : Fin 5, i < j →
    untwistedTriples.all (fun triple =>
      topCoefficient 9 i.val j.val triple ==
        (if triple.contains i.val || triple.contains j.val then 0 else 16)) = true := by
  decide

theorem repeated_twisted_product_zero : ∀ i : Fin 5, twistedProduct i.val i.val = [] := by decide

/-- Three charge-one insertions occupy degree nine, while the top monomial of n
cubics has degree n. Under conventional RNS balance the resulting condition is D=4. -/
theorem dimension_from_nonzero_cubic_residue (dimension cubics : Nat)
    (balance : 3 * dimension + 2 * cubics = 30) (topDegree : 3 * 3 = cubics) :
    dimension = 4 ∧ cubics = 9 := by omega

/-- At twelve cubics, use two complementary untwisted triples in place of one. -/
theorem twelve_cubic_four_point_example : topCoefficient 12 0 1 [2, 3, 4, 5, 6, 7] = 16 := by
  decide

end FourDStrings.CubicCouplings
