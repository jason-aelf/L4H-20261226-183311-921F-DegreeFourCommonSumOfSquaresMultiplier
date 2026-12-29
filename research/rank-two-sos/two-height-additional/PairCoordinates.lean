import Mathlib.Data.Fin.VecNotation
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Ring
import Mathlib.Data.Fintype.Basic

namespace PermanentalPairCoordinates

/-- Lexicographic order of pairs 01,02,03,04,12,13,14,23,24,34. -/
def IncidenceZero (x : Fin 10 → ℝ) : Prop :=
  x 0 + x 1 + x 2 + x 3 = 0 ∧
  x 0 + x 4 + x 5 + x 6 = 0 ∧
  x 1 + x 4 + x 7 + x 8 = 0 ∧
  x 2 + x 5 + x 7 + x 9 = 0 ∧
  x 3 + x 6 + x 8 + x 9 = 0

def incidence (z : Fin 5 → ℝ) : Fin 10 → ℝ :=
  ![z 2 + z 3 + z 4, z 0 + z 1 + z 4, -z 0 - z 2 - z 4,
    -z 1 - z 3 - z 4, -z 0 - z 1 - z 2 - z 3 - z 4,
    z 0, z 1, z 2, z 3, z 4]

def incidenceCoordinates (x : Fin 10 → ℝ) : Fin 5 → ℝ :=
  ![x 5, x 6, x 7, x 8, x 9]

theorem incidence_zero (z : Fin 5 → ℝ) : IncidenceZero (incidence z) := by
  simp [IncidenceZero, incidence]
  exact ⟨by ring, by ring, by ring, by ring, by ring⟩

theorem incidence_recover (x : Fin 10 → ℝ) (h : IncidenceZero x) :
    incidence (incidenceCoordinates x) = x := by
  obtain ⟨a, b, c, d, e⟩ := h
  funext i
  fin_cases i <;> simp [incidence, incidenceCoordinates]
  · linear_combination (-a - b + c + d + e) / 2
  · linear_combination (-a + b - c + d + e) / 2
  · linear_combination -d
  · linear_combination -e
  · linear_combination (a - b - c - d - e) / 2

theorem incidence_left_inverse (z : Fin 5 → ℝ) :
    incidenceCoordinates (incidence z) = z := by
  funext i
  fin_cases i <;> simp [incidenceCoordinates, incidence]

/-- The skew array uses the same upper-triangular ordering. -/
def DivergenceZero (x : Fin 10 → ℝ) : Prop :=
  x 0 + x 1 + x 2 + x 3 = 0 ∧
  -x 0 + x 4 + x 5 + x 6 = 0 ∧
  -x 1 - x 4 + x 7 + x 8 = 0 ∧
  -x 2 - x 5 - x 7 + x 9 = 0 ∧
  -x 3 - x 6 - x 8 - x 9 = 0

def oriented (z : Fin 6 → ℝ) : Fin 10 → ℝ :=
  ![z 0, z 1, z 2, -z 0 - z 1 - z 2, z 3, z 4, z 0 - z 3 - z 4,
    z 5, z 1 + z 3 - z 5, z 2 + z 4 + z 5]

def orientedCoordinates (x : Fin 10 → ℝ) : Fin 6 → ℝ :=
  ![x 0, x 1, x 2, x 4, x 5, x 7]

theorem oriented_zero (z : Fin 6 → ℝ) : DivergenceZero (oriented z) := by
  simp [DivergenceZero, oriented]
  ring

theorem oriented_recover (x : Fin 10 → ℝ) (h : DivergenceZero x) :
    oriented (orientedCoordinates x) = x := by
  obtain ⟨a, b, c, d, _⟩ := h
  funext i
  fin_cases i <;> simp [oriented, orientedCoordinates]
  · linear_combination -a
  · linear_combination -b
  · linear_combination -c
  · linear_combination -d

theorem oriented_left_inverse (z : Fin 6 → ℝ) :
    orientedCoordinates (oriented z) = z := by
  funext i
  fin_cases i <;> simp [orientedCoordinates, oriented]

#print axioms PermanentalPairCoordinates.incidence_recover
#print axioms PermanentalPairCoordinates.oriented_recover

end PermanentalPairCoordinates
