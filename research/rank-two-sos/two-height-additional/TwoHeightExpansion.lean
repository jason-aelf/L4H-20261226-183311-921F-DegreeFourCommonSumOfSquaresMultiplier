import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Basic.Real.Basic
import Mathlib.Data.Fintype.BigOperators
import Mathlib.GroupTheory.Perm.Basic
import Mathlib.Tactic.Ring

namespace PermanentalTwoHeights

open scoped BigOperators

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

def height (q r : ι) (t u : ℝ) (i : ι) : ℝ :=
  if i = q then t else if i = r then u else 0

def addHeight (A : ι → ι → ℝ) (q r : ι) (t u : ℝ) (i j : ι) : ℝ :=
  A i j + height q r t u i * height q r t u j

def planarRemainder (A : ι → ι → ℝ) (σ : Equiv.Perm ι) (q r : ι) : ℝ :=
  ∏ i ∈ (Finset.univ.erase q).erase r, A i (σ i)

theorem two_perturbed_factors
    (A : ι → ι → ℝ) (σ : Equiv.Perm ι) (q r : ι) (hqr : q ≠ r) (t u : ℝ) :
    (∏ i, addHeight A q r t u i (σ i)) =
      (A q (σ q) + t * height q r t u (σ q)) *
        (A r (σ r) + u * height q r t u (σ r)) * planarRemainder A σ q r := by
  have hr : r ∈ Finset.univ.erase q := Finset.mem_erase.mpr ⟨hqr.symm, Finset.mem_univ r⟩
  have hrest :
      (∏ i ∈ (Finset.univ.erase q).erase r, addHeight A q r t u i (σ i)) =
        planarRemainder A σ q r := by
    unfold planarRemainder
    apply Finset.prod_congr rfl
    intro i hi
    have hir := (Finset.mem_erase.mp hi).1
    have hiq := (Finset.mem_erase.mp (Finset.mem_erase.mp hi).2).1
    simp [addHeight, height, hiq, hir]
  rw [← Finset.mul_prod_erase Finset.univ
    (fun i => addHeight A q r t u i (σ i)) (Finset.mem_univ q)]
  rw [← Finset.mul_prod_erase (Finset.univ.erase q)
    (fun i => addHeight A q r t u i (σ i)) hr, hrest]
  simp [addHeight, height, hqr.symm, mul_assoc]

omit [Fintype ι] in
/-- Two perturbed factors contribute only if the permutation preserves the lifted pair. -/
theorem double_perturbation
    (σ : Equiv.Perm ι) (q r : ι) (hqr : q ≠ r) (t u : ℝ) :
    (t * height q r t u (σ q)) * (u * height q r t u (σ r)) =
      if (σ q = q ∧ σ r = r) ∨ (σ q = r ∧ σ r = q)
      then t ^ 2 * u ^ 2 else 0 := by
  have hσ := σ.injective.ne hqr
  by_cases hq1 : σ q = q <;> by_cases hq2 : σ q = r <;>
    by_cases hr1 : σ r = q <;> by_cases hr2 : σ r = r <;>
    simp_all [height] <;> ring

theorem permutation_product_expansion
    (A : ι → ι → ℝ) (σ : Equiv.Perm ι) (q r : ι) (hqr : q ≠ r) (t u : ℝ) :
    (∏ i, addHeight A q r t u i (σ i)) =
      (A q (σ q) * A r (σ r) +
        A q (σ q) * (u * height q r t u (σ r)) +
        (t * height q r t u (σ q)) * A r (σ r) +
        (if (σ q = q ∧ σ r = r) ∨ (σ q = r ∧ σ r = q)
          then t ^ 2 * u ^ 2 else 0)) * planarRemainder A σ q r := by
  rw [two_perturbed_factors A σ q r hqr t u, ← double_perturbation σ q r hqr t u]
  ring

#print axioms PermanentalTwoHeights.permutation_product_expansion

end PermanentalTwoHeights
