import Primitive
open Filter Topology Set MeasureTheory
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  {U : ℝ → H →L[ℂ] H} {S : H →L[ℂ] H}

def leftPair (y : H) : H →L[ℝ] ℂ :=
  (Complex.conjCLE : ℂ →L[ℝ] ℂ).comp ((innerSL ℂ y).restrictScalars ℝ)

theorem left_apply (y x : H) : leftPair y x = inner ℂ x y := inner_conj_symm _ _

def Reflects (U : ℝ → H →L[ℂ] H) (S : H →L[ℂ] H) :=
  ∀ t : ℝ, 0 ≤ t → ∀ x y, inner ℂ (U t x) (S y) = inner ℂ x (S (U t y))

def dualPair (U : ℝ → H →L[ℂ] H) (S : H →L[ℂ] H) (y z : H) :=
  ∀ x w, (x,w) ∈ (hamiltonian U).graph → inner ℂ w (S y) = inner ℂ x (S z)

theorem graph_symmetry (hs : Reflects U S) {y z : H}
    (hy : (y,z) ∈ (hamiltonian U).graph) : dualPair U S y z := by
  intro x w hx
  rw [energy_iff] at hx hy
  let R := ((innerSL ℂ x).comp S).restrictScalars ℝ
  have hl := (leftPair (S y)).hasFDerivAt.comp_hasDerivWithinAt 0 hx
  have hr := R.hasFDerivAt.comp_hasDerivWithinAt 0 hy
  have he : leftPair (S y) (-w) = R (-z) := by
    refine (uniqueDiffWithinAt_Ici (0:ℝ)).eq_deriv _ hl ?_
    refine hr.congr_of_mem ?_ Set.self_mem_Ici
    intro t ht
    exact (left_apply _ _).trans (hs t ht x y)
  rw [map_neg,map_neg,neg_inj,left_apply] at he
  exact he

variable [CompleteSpace H]

theorem integral_balance (h : Evolution U) (hs : Reflects U S) (x y : H) (t : ℝ) :
    inner ℂ (primitive U x t) (S y) = inner ℂ x (S (primitive U y t)) := by
  let R := (innerSL ℂ x).comp S
  rw [← left_apply]
  change leftPair (S y) (primitive U x t) = R (primitive U y t)
  unfold primitive
  rw [← (leftPair (S y)).intervalIntegral_comp_comm ((path_continuous h x).intervalIntegrable _ _),
    ← R.intervalIntegral_comp_comm ((path_continuous h y).intervalIntegrable _ _)]
  exact intervalIntegral.integral_congr fun s _ => (left_apply _ _).trans
    (hs (max s 0) (le_max_right _ _) x y)

theorem krein_graph (h : Evolution U) (hs : Reflects U S) (hi : Function.Involutive S)
    (y z : H) : (y,z) ∈ (hamiltonian U).graph ↔ dualPair U S y z := by
  refine ⟨graph_symmetry hs,fun hd => ?_⟩
  have he (t : ℝ) (ht : 0 ≤ t) : U t y = y - primitive U z t := by
    apply hi.injective
    apply ext_inner_left ℂ
    intro x
    have hh := hd _ _ (integrated_pair h x t ht)
    rw [inner_sub_left,hs t ht,integral_balance h hs] at hh
    rw [map_sub,inner_sub_right,← hh,sub_sub_cancel]
  rw [energy_iff]
  have ha : HasDerivAt (primitive U z) z 0 := by simpa [path,h.zero] using primitive_deriv h z 0
  exact (ha.const_sub y).hasDerivWithinAt.congr_of_mem he Set.self_mem_Ici

end Toda.Transfer
