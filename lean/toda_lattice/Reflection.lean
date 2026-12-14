import CyclicTrace
import TodaTransfer
open MeasureTheory Filter Topology Toda.Cylinder Toda.Transfer
open scoped ComplexConjugate RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Reflection
variable {D J : Type} [Fintype D] [Fintype J] {n : ℕ}

abbrev Path (D : Type) (n : ℕ) := Fin n → Field D
abbrev Boundary (D : Type) := Field D × Field D

def interior (ν : Measure (Field D)) (n : ℕ) := Measure.pi (fun _ : Fin n => ν)

def extend (s : Boundary D) (x : Path D n) : Fin (n+2) → Field D :=
  Fin.cons s.1 (Fin.snoc x s.2)

def bridge (m : Factor D) (s : Boundary D) (x : Path D n) :=
  m.links (extend s x)

/-- Each internal site carries two half factors. At the two cuts
each of the reflected paths contributes one half. -/
def potential (m : Factor D) (s : Boundary D) (x : Path D n) :=
  ∏ i : Fin (n+1), m.f (extend s x i.succ) * m.f (extend s x i.castSucc)

def bare (s : Boundary D) (x : Path D n) := bridge (freeHalf D) s x

theorem split (m : Factor D) (s : Boundary D) (x : Path D n) :
    bridge m s x = bare s x * potential m s x := by
  unfold bare bridge Factor.links potential
  rw [← Finset.prod_mul_distrib]
  apply Finset.prod_congr rfl
  intro i _
  simp only [Factor.kernel,freeHalf,one_mul,mul_one]
  ring

omit [Fintype D] in
theorem extend_neg (s : Boundary D) (x : Path D n) :
    extend (-s) (-x) = - extend s x := by
  funext i
  cases i using Fin.cases with
  | zero => simp [extend]
  | succ i => cases i using Fin.lastCases <;> simp [extend]

theorem potential_neg (m : Factor D) (h : ∀ y, m.f (-y) = conj (m.f y))
    (s : Boundary D) (x : Path D n) :
    potential m (-s) (-x) = conj (potential m s x) := by
  simp only [potential,extend_neg,Pi.neg_apply,h,map_prod,map_mul]

theorem bare_real (s : Boundary D) (x : Path D n) : conj (bare s x) = bare s x := by
  simp only [bare,bridge,Factor.links,Factor.kernel,freeHalf,one_mul,mul_one,map_prod,Complex.conj_ofReal]

theorem bare_neg (s : Boundary D) (x : Path D n) : bare (-s) (-x) = bare s x := by
  simp only [bare,bridge,Factor.links,Factor.kernel,extend_neg,Pi.neg_apply,neg_sub_neg,norm_sub_rev,freeHalf]

def amp (ν : Measure (Field D)) (F : Boundary D → Path D n → ℂ) (s : Boundary D) :=
  ∫ x, bare s x * F s x ∂interior ν n

def reflect (F : Boundary D → Path D n → ℂ) (s : Boundary D) (x : Path D n) :=
  F (-s) (-x)

def dress (m : Factor D) (F : Boundary D → Path D n → ℂ) (s : Boundary D) (x : Path D n) :=
  potential m s x * F s x

def os (ν : Measure (Field D)) (F G : Boundary D → Path D n → ℂ) :=
  ∫ s, conj (amp ν F s) * amp ν G s ∂ν.prod ν

/-- Cut the time circle at the fixed slices of reflection. Both paths
are indexed from the first cut to the second. -/
def glued (ν : Measure (Field D)) (m : Factor D) (F G : Boundary D → Path D n → ℂ) :=
  ∫ s, (∫ y, (∫ x, conj (F (-s) (-y)) * G s x * (bridge m s y * bridge m s x)
    ∂interior ν n) ∂interior ν n) ∂ν.prod ν

theorem os_positive (ν : Measure (Field D)) (F : Boundary D → Path D n → ℂ) :
    ∃ r : ℝ, 0 ≤ r ∧ os ν F F = (r : ℂ) := by
  refine ⟨∫ s, ‖amp ν F s‖^2 ∂ν.prod ν,
    integral_nonneg fun _ => sq_nonneg _,?_⟩
  rw [os,← integral_complex_ofReal]
  simp only [RCLike.conj_mul,Complex.ofReal_pow]
  rfl

theorem twisted (ν : Measure (Field D)) (m : Factor D) (h : ∀ y, m.f (-y) = conj (m.f y))
    (F G : Boundary D → Path D n → ℂ) :
    glued ν m F G = os ν (reflect (dress m F)) (dress m G) := by
  unfold glued os amp
  apply integral_congr_ae
  refine Eventually.of_forall fun s => ?_
  dsimp only
  rw [← integral_conj,← integral_mul_const]
  apply integral_congr_ae
  refine Eventually.of_forall fun y => ?_
  dsimp only
  rw [← integral_const_mul]
  apply integral_congr_ae
  refine Eventually.of_forall fun x => ?_
  simp only [split,reflect,dress,map_mul,bare_real,potential_neg m h,starRingEnd_self_apply]
  ring

end Toda.Reflection
