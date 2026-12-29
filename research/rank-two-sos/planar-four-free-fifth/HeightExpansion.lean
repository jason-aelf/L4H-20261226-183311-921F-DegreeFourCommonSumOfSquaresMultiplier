import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Basic.Real.Basic
import Mathlib.Data.Fintype.Perm
import Mathlib.Data.Fintype.BigOperators
import Mathlib.GroupTheory.Perm.Basic
import Mathlib.Tactic.Ring

namespace PermanentalHeight

open scoped BigOperators

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- The lifted frame has one column with height t. -/
def liftedGram (u : ι → ℝ × ℝ) (q : ι) (t : ℝ) (i j : ι) : ℝ :=
  (u i).1 * (u j).1 + (u i).2 * (u j).2 +
  (if i = q then t else 0) * (if j = q then t else 0)

def addDiagonal (A : ι → ι → ℝ) (q : ι) (h : ℝ) (i j : ι) : ℝ :=
  A i j + if i = q ∧ j = q then h else 0

omit [Fintype ι] in
theorem liftedGram_eq (u : ι → ℝ × ℝ) (q : ι) (t : ℝ) :
    liftedGram u q t =
      addDiagonal (fun i j => (u i).1 * (u j).1 + (u i).2 * (u j).2) q (t ^ 2) := by
  funext i j
  by_cases hi : i = q <;> by_cases hj : j = q <;>
    simp [liftedGram, addDiagonal, hi, hj, pow_two]

def permutationProduct (A : ι → ι → ℝ) (σ : Equiv.Perm ι) : ℝ :=
  ∏ i, A i (σ i)

/-- The change in one permutation monomial is supported on permutations fixing q. -/
theorem permutationProduct_addDiagonal
    (A : ι → ι → ℝ) (q : ι) (h : ℝ) (σ : Equiv.Perm ι) :
    permutationProduct (addDiagonal A q h) σ =
      permutationProduct A σ +
        if σ q = q then h * (∏ i ∈ Finset.univ.erase q, A i (σ i)) else 0 := by
  have rest :
      (∏ i ∈ Finset.univ.erase q, addDiagonal A q h i (σ i)) =
        ∏ i ∈ Finset.univ.erase q, A i (σ i) := by
    apply Finset.prod_congr rfl
    intro i hi
    have hne : i ≠ q := (Finset.mem_erase.mp hi).1
    simp [addDiagonal, hne]
  unfold permutationProduct
  rw [← Finset.mul_prod_erase Finset.univ
    (fun i => addDiagonal A q h i (σ i)) (Finset.mem_univ q), rest]
  rw [← Finset.mul_prod_erase Finset.univ
    (fun i => A i (σ i)) (Finset.mem_univ q)]
  by_cases hfix : σ q = q
  · simp [addDiagonal, hfix, add_mul]
  · simp [addDiagonal, hfix]

def weighted (A : ι → ι → ℝ) (w : Equiv.Perm ι → ℝ) : ℝ :=
  ∑ σ, permutationProduct A σ * w σ

def changeCoefficient (A : ι → ι → ℝ) (q : ι) (w : Equiv.Perm ι → ℝ) : ℝ :=
  ∑ σ, if σ q = q then (∏ i ∈ Finset.univ.erase q, A i (σ i)) * w σ else 0

theorem weighted_addDiagonal
    (A : ι → ι → ℝ) (q : ι) (h : ℝ) (w : Equiv.Perm ι → ℝ) :
    weighted (addDiagonal A q h) w = weighted A w + h * changeCoefficient A q w := by
  simp only [weighted, changeCoefficient, Finset.mul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro σ _
  rw [permutationProduct_addDiagonal]
  by_cases hfix : σ q = q
  · simp [hfix]
    ring
  · simp [hfix]

/-- The constant, quadratic, and fourth-power height coefficients in a product. -/
theorem weighted_product_height
    {κ : Type*} [Fintype κ] [DecidableEq κ]
    (A : ι → ι → ℝ) (B : κ → κ → ℝ) (q : ι) (r : κ) (t : ℝ)
    (u : Equiv.Perm ι → ℝ) (v : Equiv.Perm κ → ℝ) :
    weighted (addDiagonal A q (t ^ 2)) u * weighted (addDiagonal B r (t ^ 2)) v =
      weighted A u * weighted B v +
      t ^ 2 * (changeCoefficient A q u * weighted B v +
        weighted A u * changeCoefficient B r v) +
      t ^ 4 * (changeCoefficient A q u * changeCoefficient B r v) := by
  rw [weighted_addDiagonal, weighted_addDiagonal]
  ring

#print axioms PermanentalHeight.weighted_product_height

end PermanentalHeight
