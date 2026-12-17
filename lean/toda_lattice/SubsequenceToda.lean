import TightToda
open Filter Topology Toda.NN Toda.Transfer Toda.OS
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine.Schedule
variable {L : ℝ} {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]
  (b : Schedule L)

theorem compact_limit (g : GasData J R 0) {U : ℝ → H R →L[ℂ] H R}
    (h : PositiveTimes ((b.rows R).step g) b.t U) {t : ℝ} (ht : 0 < t) :
    IsCompactOperator (U t) := by
  have hl := h id (sample b.t t) t tendsto_id (fun _ => Nat.succ_pos _)
    ht (sample_time b.grow ht)
  refine isCompactOperator_of_tendsto hl (Eventually.of_forall fun i => ?_)
  have hc : IsCompactOperator ((b.rows R).step g (id i)) := by
    rw [Refinement.step_eq]
    exact ((b.rows R).cut g (id i)).spectral_data.1
  rw [sample,pow_succ']
  exact hc.comp_clm _

/-- A finite spatial interval and the Wick reference circumference one.
The selected subsequence can depend on the coupling and activities. -/
theorem hamiltonian_subsequence (α : J → Field R) (β z : ℝ) (w : J → ℝ)
    (hz : 0 < z) (hw : ∀ j, 0 < w j) (hα : ∀ j, ‖α j‖^2 ≤ 2) (hu : β^2 < 2*Real.pi) :
    let g := background α β z w hz hw
    ∃ (f : ℕ → ℕ) (U : ℝ → H R →L[ℂ] H R), StrictMono f ∧
    PositiveTimes (((b.rows R).step g) ∘ f) (b.t ∘ f) U ∧
    GridLimit (((b.rows R).step g) ∘ f) (b.t ∘ f) U ∧
    (∀ t, 0 < t → IsCompactOperator (U t)) ∧
    Evolution U ∧ Reflects U (S R) ∧ (hamiltonian U).domain.topologicalClosure = ⊤ ∧
    (hamiltonian U).IsClosed ∧
    (∀ x y, (x,y) ∈ (hamiltonian U).graph ↔ dualPair U (S R) x y) ∧
    ∃ (E₀ : ℝ) (v : H R), ‖v‖ = 1 ∧
      Tendsto (fun i => -((b.t (f i):ℝ)+1) * Real.log (scaledRadius ((b.rows R).m (f i)) g))
        atTop (𝓝 E₀) ∧
      (v,(E₀:ℂ) • v) ∈ (hamiltonian U).graph ∧
      ∀ (E : ℂ) (x : H R), x ≠ 0 → (x,E • x) ∈ (hamiltonian U).graph → E₀ ≤ E.re := by
  intro g
  have hq (j) : ‖g.charge j‖^2 < 4*Real.pi := by
    change ‖β • α j‖^2 < _
    rw [norm_smul,Real.norm_eq_abs,mul_pow,sq_abs]
    linarith [mul_le_mul_of_nonneg_left (hα j) (sq_nonneg β)]
  obtain ⟨f,hf,U,h0,hm⟩ := b.extract g hq
  let a := b.restrict f hf.tendsto_atTop
  have hp := (a.rows R).positive_times g hq symmetric (involution R)
    (fun _ => compatible) (a.free_compact R) hm
  have hg := hp.grid a.grow ((a.rows R).transfer_zero g hq (a.free_zero R)) h0
  exact ⟨f,U,hf,hp,hg,fun _ ht => a.compact_limit g hp ht,
    a.reconstruct α β z w hz hw hα hu h0 hm⟩

/-- Explicit square meshes at every positive rational aspect ratio. -/
def rational (p q : ℕ) (hp : 0 < p) (hq : 0 < q) : Schedule ((p:ℝ) / q) where
  t i := q*(i+2)-1
  w i := p*(i+2)-2
  grow := by
    refine tendsto_atTop_mono (f := id) (fun i => ?_) tendsto_id
    have h := Nat.le_mul_of_pos_left (i+2) hq
    change i ≤ q*(i+2)-1
    omega
  length := by positivity
  space i := by
    have h1 := Nat.le_mul_of_pos_left (i+2) hp
    have h2 := Nat.le_mul_of_pos_left (i+2) hq
    rw [dt,Nat.cast_sub (by omega : 2 ≤ p*(i+2)),Nat.cast_sub (by omega : 1 ≤ q*(i+2))]
    push_cast
    field_simp
    ring

end Toda.Cylinder.Sine.Schedule
