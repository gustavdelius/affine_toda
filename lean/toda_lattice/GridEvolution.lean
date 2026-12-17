import CommonVacuum
open Filter Topology
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  {A : ℕ → H →L[ℂ] H} {q : ℕ → ℕ} {U : ℝ → H →L[ℂ] H}

/-- Convergence on vectors along refining meshes, including sequences
of elapsed times tending to zero. -/
structure GridLimit (A : ℕ → H →L[ℂ] H) (q : ℕ → ℕ) (U : ℝ → H →L[ℂ] H) : Prop where
  refine : Tendsto q atTop atTop
  strong : ∀ (f k : ℕ → ℕ) (x : ℕ → H) (t : ℝ) (v : H), Tendsto f atTop atTop →
    Tendsto (fun j => (k j:ℝ) * dt (q (f j))) atTop (𝓝 t) → Tendsto x atTop (𝓝 v) →
    Tendsto (fun j => (A (f j)^k j) (x j)) atTop (𝓝 (U t v))

def ticks (q : ℕ → ℕ) (t : ℝ) (i : ℕ) := ⌊t*((q i:ℝ)+1)⌋₊

theorem GridLimit.round (h : GridLimit A q U) {t : ℝ} (ht : 0 ≤ t) :
    Tendsto (fun i => (ticks q t i:ℝ) * dt (q i)) atTop (𝓝 t) :=
  (mesh_approx t ht).comp h.refine

theorem GridLimit.at_time (h : GridLimit A q U) {t : ℝ} (ht : 0 ≤ t) (x : H) :
    Tendsto (fun i => (A i ^ ticks q t i) x) atTop (𝓝 (U t x)) :=
  h.strong id _ (fun _ => x) _ _ tendsto_id (h.round ht) tendsto_const_nhds

theorem GridLimit.evolution (h : GridLimit A q U) : Evolution U := by
  constructor
  · apply ContinuousLinearMap.ext
    intro x
    apply tendsto_nhds_unique (h.at_time le_rfl x)
    simp [ticks]
  · intro s t hs ht
    apply ContinuousLinearMap.ext
    intro x
    have hm := h.strong id (fun i => ticks q s i + ticks q t i) (fun _ => x) (s+t) x
      tendsto_id (by simpa only [id_eq,Nat.cast_add,add_mul] using (h.round hs).add (h.round ht))
      tendsto_const_nhds
    have hn := h.strong id (ticks q s) _ _ _ tendsto_id (h.round hs) (h.at_time ht x)
    refine tendsto_nhds_unique_of_eventuallyEq hm hn (Eventually.of_forall fun i => ?_)
    simp only [id_eq,pow_add,mul_apply_eq_comp]
  · intro a x t v ha ht hx
    have he (n : ℕ) : ∃ i : ℕ, n ≤ i ∧
        dist (a n) ((ticks q (a n) i:ℝ) * dt (q i)) < dt n ∧
        dist ((A i ^ ticks q (a n) i) (x n)) (U (a n) (x n)) < dt n := by
      obtain ⟨i,hi,hu,hv⟩ := ((eventually_ge_atTop n).and
        (((h.round (ha n)).eventually (Metric.ball_mem_nhds _ (dt_pos n))).and
          ((h.at_time (ha n) (x n)).eventually (Metric.ball_mem_nhds _ (dt_pos n))))).exists
      exact ⟨i,hi,by rw [dist_comm]; exact hu,hv⟩
    choose f hf hu hv using he
    have hl : Tendsto dt atTop (𝓝 0) := tendsto_one_div_add_atTop_nhds_zero_nat
    have hg := h.strong f (fun n => ticks q (a n) (f n)) x t v
      (tendsto_atTop_mono hf tendsto_id)
      (ht.congr_dist (squeeze_zero (fun _ => dist_nonneg) (fun n => (hu n).le) hl)) hx
    exact hg.congr_dist (squeeze_zero (fun _ => dist_nonneg) (fun n => (hv n).le) hl)

end Toda.Transfer
