import Mathlib.Basic.Real.Basic
import Mathlib.LinearAlgebra.Matrix.Permanent
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith

namespace LaviRankTwoLift

open scoped BigOperators

abbrev Column := ℝ × ℝ

def dot (x y : Column) : ℝ := x.1 * y.1 + x.2 * y.2

def det (x y : Column) : ℝ := x.1 * y.2 - x.2 * y.1

def transform (c x : Column) : Column := (dot c x, det c x)

def scale (t : ℝ) (x : Column) : Column := (t * x.1, t * x.2)

def axis : Column := (1, 0)

theorem dot_transform (c x y : Column) :
    dot (transform c x) (transform c y) = dot c c * dot x y := by
  simp only [dot, transform, det]
  ring

theorem transform_self (c : Column) :
    transform c c = scale (dot c c) axis := by
  apply Prod.ext
  · simp [transform, scale, axis]
  · simp [transform, det, scale, axis] ; ring

theorem dot_scale (t u : ℝ) (x y : Column) :
    dot (scale t x) (scale u y) = (t * u) * dot x y := by
  simp only [dot, scale]
  ring

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- A permutation-weighted Gram product. Unit weights give the permanent. -/
def weightedGram (w : Equiv.Perm ι → ℝ) (x : ι → Column) : ℝ :=
  ∑ σ, (∏ i, dot (x (σ i)) (x i)) * w σ

theorem weightedGram_transform (w : Equiv.Perm ι → ℝ) (x : ι → Column) (c : Column) :
    weightedGram w (fun i => transform c (x i)) =
      dot c c ^ Fintype.card ι * weightedGram w x := by
  simp only [weightedGram, dot_transform, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro σ _
  rw [Finset.prod_mul_distrib, Finset.prod_const, Finset.card_univ, mul_assoc]

def scaleAt (j : ι) (t : ℝ) (x : ι → Column) (i : ι) : Column :=
  scale (if i = j then t else 1) (x i)

theorem weightedGram_scaleAt (w : Equiv.Perm ι → ℝ) (x : ι → Column) (j : ι) (t : ℝ) :
    weightedGram w (scaleAt j t x) = t ^ 2 * weightedGram w x := by
  classical
  let a (i : ι) : ℝ := if i = j then t else 1
  have ha : ∏ i, a i = t := by
    rw [Fintype.prod_eq_single j]
    · simp [a]
    · intro i hi
      simp [a, hi]
  simp only [weightedGram, scaleAt, dot_scale, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro σ _
  change (∏ i, (a (σ i) * a i) * dot (x (σ i)) (x i)) * w σ = _
  rw [Finset.prod_mul_distrib, Finset.prod_mul_distrib, Equiv.prod_comp σ a, ha, pow_two, mul_assoc]

def fixedSection (j : ι) (x : ι → Column) (i : ι) : Column :=
  if i = j then axis else transform (x j) (x i)

omit [Fintype ι] in
theorem scaleAt_fixedSection (j : ι) (x : ι → Column) :
    scaleAt j (dot (x j) (x j)) (fixedSection j x) = fun i => transform (x j) (x i) := by
  funext i
  by_cases h : i = j
  · subst i
    simpa [scaleAt, fixedSection] using (transform_self (x j)).symm
  · rcases hx : transform (x j) (x i) with ⟨a, b⟩
    simp [scaleAt, fixedSection, h, scale, hx]

theorem weightedGram_zero_column (w : Equiv.Perm ι → ℝ) (x : ι → Column)
    (j : ι) (h : x j = (0, 0)) : weightedGram w x = 0 := by
  unfold weightedGram
  apply Finset.sum_eq_zero
  intro σ _
  have hp : (∏ i, dot (x (σ i)) (x i)) = 0 :=
    Finset.prod_eq_zero (Finset.mem_univ j) (by rw [h]; simp [dot])
  rw [hp, zero_mul]

omit [Fintype ι] in
theorem scaleAt_restrict {κ : Type*} [DecidableEq κ] (embed : κ ↪ ι)
    (k : κ) (t : ℝ) (x : ι → Column) :
    (fun i => scaleAt (embed k) t x (embed i)) = scaleAt k t (x ∘ embed) := by
  funext i
  simp [scaleAt, embed.injective.eq_iff]

/-- The fixed section for a retained column gives the fifth-power lift. -/
theorem retained_column_lift (embed : Fin 4 ↪ Fin 5) (k : Fin 4)
    (w : Equiv.Perm (Fin 5) → ℝ) (x : Fin 5 → Column) :
    weightedGram (fun _ => 1) (fixedSection (embed k) x ∘ embed) *
        weightedGram w (fixedSection (embed k) x) =
      dot (x (embed k)) (x (embed k)) ^ 5 *
        (weightedGram (fun _ => 1) (x ∘ embed) * weightedGram w x) := by
  let j := embed k
  let t := dot (x j) (x j)
  let y := fixedSection j x
  change weightedGram (fun _ => 1) (y ∘ embed) * weightedGram w y =
    t ^ 5 * (weightedGram (fun _ => 1) (x ∘ embed) * weightedGram w x)
  by_cases ht : t = 0
  · have hz : (x j).1 = 0 ∧ (x j).2 = 0 := by
      dsimp [t, dot] at ht
      constructor
      · nlinarith [sq_nonneg (x j).1, sq_nonneg (x j).2]
      · nlinarith [sq_nonneg (x j).1, sq_nonneg (x j).2]
    have hi : j + 1 ≠ j := by omega
    have hcol : y (j + 1) = (0, 0) := by
      have hc : x j = (0, 0) := Prod.ext hz.1 hz.2
      simp [y, fixedSection, hi, hc, transform, dot, det]
    rw [weightedGram_zero_column w y (j + 1) hcol, ht]
    simp
  · have hfull : t ^ 2 * weightedGram w y = t ^ 5 * weightedGram w x := by
      rw [← weightedGram_scaleAt w y j t]
      change weightedGram w (scaleAt j (dot (x j) (x j)) (fixedSection j x)) = _
      rw [scaleAt_fixedSection, weightedGram_transform]
      simp [t]
    have hprincipal : t ^ 2 * weightedGram (fun _ => 1) (y ∘ embed) =
        t ^ 4 * weightedGram (fun _ => 1) (x ∘ embed) := by
      rw [← weightedGram_scaleAt _ _ k t, ← scaleAt_restrict]
      change weightedGram (fun _ => 1) (fun i => (scaleAt j t y) (embed i)) = _
      rw [show scaleAt j t y = fun i => transform (x j) (x i) from scaleAt_fixedSection j x]
      exact weightedGram_transform _ (x ∘ embed) (x j)
    apply mul_left_cancel₀ (pow_ne_zero 4 ht)
    calc
      _ = (t ^ 2 * weightedGram (fun _ => 1) (y ∘ embed)) *
          (t ^ 2 * weightedGram w y) := by ring
      _ = _ := by rw [hprincipal, hfull]; ring

def gramMatrix (x : ι → Column) : Matrix ι ι ℝ := fun i j => dot (x i) (x j)

theorem principal_permanent_lift (embed : Fin 4 ↪ Fin 5) (k : Fin 4)
    (w : Equiv.Perm (Fin 5) → ℝ) (x : Fin 5 → Column) :
    Matrix.permanent (gramMatrix (fixedSection (embed k) x ∘ embed)) *
        weightedGram w (fixedSection (embed k) x) =
      dot (x (embed k)) (x (embed k)) ^ 5 *
        (Matrix.permanent (gramMatrix (x ∘ embed)) * weightedGram w x) := by
  simpa only [weightedGram, Matrix.permanent, gramMatrix, mul_one] using
    retained_column_lift embed k w x

#print axioms principal_permanent_lift

end LaviRankTwoLift
