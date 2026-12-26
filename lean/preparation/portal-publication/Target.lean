import Mathlib

open scoped BigOperators

abbrev LaviIndex := Fin 5
abbrev LaviPerm := Equiv.Perm LaviIndex
abbrev LaviEntry := LaviIndex × LaviIndex
abbrev LaviPolynomial := MvPolynomial (LaviEntry ⊕ LaviPerm) ℝ

noncomputable def laviGram : Matrix LaviIndex LaviIndex LaviPolynomial :=
  fun i j => ∑ k : LaviIndex,
    MvPolynomial.X (Sum.inl (k, i)) * MvPolynomial.X (Sum.inl (k, j))

noncomputable def laviX (g : LaviPerm) : LaviPolynomial :=
  MvPolynomial.X (Sum.inr g)

noncomputable def laviZ (g : LaviPerm) : LaviPolynomial :=
  laviX g - (if g = 1 then
    ∑ h : LaviPerm, if Equiv.Perm.sign h = 1 then laviX h else -laviX h
  else 0)

noncomputable def laviGap : LaviPolynomial :=
  laviGram.permanent * (∑ g : LaviPerm, laviZ g ^ 2) -
    (∑ g : LaviPerm, ∑ h : LaviPerm,
      (∏ i : LaviIndex, laviGram (g i) (h i)) * laviZ g * laviZ h)

def wishpool_target_prop : Prop :=
  ∃ p : MvPolynomial LaviEntry ℝ, p.totalDegree ≤ 4 ∧
    (∀ A : Matrix LaviIndex LaviIndex ℝ, A.PosSemidef →
      (∀ i : LaviIndex, 0 < A i i) →
      0 < MvPolynomial.eval (fun e : LaviEntry => A e.1 e.2) p) ∧
    IsSumSq (MvPolynomial.aeval (fun e : LaviEntry => laviGram e.1 e.2) p * laviGap)
