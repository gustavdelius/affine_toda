import SlabQuadrature
import FreeContinuity
open Filter Topology MeasureTheory Real Toda.NN Toda.NN.Grid Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine.Schedule
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L : ℝ} {n : ℕ} {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]
  (b : Schedule L) (g : GasData J R 0)

/-- At a fixed order an arbitrary constant multiple of the periodic
gas suffices. The constant need not be uniform in the order. -/
theorem dominated_slab (hq : ∀ j, ‖g.charge j‖^2 < 4*π)
    (f : ∀ i, Mesh.Sites ((b.rows R).m i) n → ℝ)
    {B : ℝ} (hB : 0 ≤ B)
    (hb : ∀ᶠ i in atTop, ∀ u, ‖f i u‖ ≤ B * g.density (((b.rows R).m i).pairs Fin.elim0 u))
    {F : (Fin n → Point 1) → ℝ}
    (ht : ∀ᵐ x ∂area 1 L n, Tendsto (fun i => f i (((b.rows R).m i).locate ∘ x))
      atTop (𝓝 (F x))) :
    Tendsto (fun i => (((b.rows R).m i).a^2)^n * ∑ u, f i u)
      atTop (𝓝 (∫ x, F x ∂area 1 L n)) := by
  let m := (b.rows R).m
  let v : Fin 0 → Point 1 := Fin.elim0
  have hv : Function.Injective v := fun i => Fin.elim0 i
  have hL := b.length
  obtain ⟨γ,hγ,hu,hs⟩ := small_exponent g hq (fun i => Fin.elim0 i)
  obtain ⟨_,_,hi⟩ := integral_bound 1 L hL hγ hu
  obtain ⟨_,_,hc⟩ := hi 0 v hv
  let D := 2*1+L
  let K := L/1 + 4 + 1/(2*π)
  let C := prefactor D K γ ^ 0 * NN.rate g D K γ ^ n / n.factorial
  have hD : min 1 L / 4 ≤ D := by unfold D; linarith [min_le_left (1:ℝ) L]
  have hK : 0 ≤ K := by unfold K; positivity
  have hd : ∀ᶠ i in atTop, ∀ᵐ x ∂area 1 L n, ‖(m i).quadrature (f i) x‖ ≤
      B * (C * (integrand (min 1 L / 4) γ v x).toReal) := by
    filter_upwards [hb] with i hi
    filter_upwards [ae_distinct hL v hv n] with x hx
    have h := log_bound (m i).pos (m i).time (m i).space
    exact ((m i).quadrature_bound g (f i) hi x).trans (mul_le_mul_of_nonneg_left
      ((m i).step_bound g v hL hD hK h hs (fun j => Fin.elim0 j) x hx) hB)
  have he : Covers m := covers (fun i => Transfer.dt_pos (b.t i)) (b.rows R).period
    b.space (b.rows R).small
  have hl : ∀ᵐ x ∂area 1 L n, Tendsto (fun i => (m i).quadrature (f i) x)
      atTop (𝓝 (F x)) := by
    filter_upwards [ae_interior 1 L n,ht] with x hx h
    refine h.congr' ?_
    filter_upwards [eventually_all.mpr (fun j => he _ (hx j))] with i hi
    rw [Mesh.quadrature_eq,Set.indicator_of_mem (show x ∈ (m i).box ((m i).locate ∘ x)
      from Set.mem_univ_pi.mpr hi)]
  exact (tendsto_integral_filter_of_dominated_convergence _
    (Eventually.of_forall fun i => ((m i).quadrature_integrable (f i)).aestronglyMeasurable)
    hd (((hc n).2.1.const_mul C).const_mul B) hl).congr'
      (Eventually.of_forall fun i => (m i).quadrature_integral (f i))

end Toda.Cylinder.Sine.Schedule
