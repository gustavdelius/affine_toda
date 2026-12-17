import Scale

open MeasureTheory Finset
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda.NN

def growth (γ : ℝ) : ℝ≥0∞ := ENNReal.ofReal (Real.exp 1) ^ (γ/2)

theorem factorial_scale {γ : ℝ} (hg : 0 ≤ γ) (n : ℕ) :
    ((↑(n+1 : ℕ) : ℝ≥0∞) ^ n) ^ (γ/2) ≤
      growth γ ^ (n+1) * (n.factorial : ℝ≥0∞) ^ (γ/2) := by
  have hp : 0 < (n.factorial : ℝ) := by exact_mod_cast n.factorial_pos
  have ht := (div_le_iff₀ hp).mp
    (Real.pow_div_factorial_le_exp _ (by positivity : 0 ≤ (↑(n+1 : ℕ) : ℝ)) n)
  have he : Real.exp (↑(n+1 : ℕ)) = Real.exp 1 ^ (n+1) := by
    simpa only [mul_one] using Real.exp_nat_mul 1 (n+1)
  rw [he] at ht
  have hw := ENNReal.ofReal_le_ofReal ht
  rw [ENNReal.ofReal_pow (by positivity), ENNReal.ofReal_mul (by positivity),
    ENNReal.ofReal_pow (by positivity), ENNReal.ofReal_natCast, ENNReal.ofReal_natCast] at hw
  refine (ENNReal.rpow_le_rpow hw (by positivity : 0 ≤ γ/2)).trans (le_of_eq ?_)
  rw [growth, ENNReal.mul_rpow_of_nonneg _ _ (by positivity), ← ENNReal.rpow_natCast_mul,
    mul_comm _ (γ/2), ENNReal.rpow_mul_natCast]

variable {X : Type} [MetricSpace X] [MeasurableSpace X] [Nonempty X]
  {μ : Measure X} [IsFiniteMeasure μ] {d : X → X → ℝ}

/-- Finite-volume nearest-neighbour estimate. The first constant works for
every number and placement of fixed points. The second depends on them. -/
theorem estimate (h : Planar μ d) {γ : ℝ} (hg : 0 ≤ γ) (hu : γ < 1)
    {A : ℝ≥0∞} (ha : A ≠ ⊤) :
    ∃ C : ℝ≥0∞, C ≠ ⊤ ∧ ∀ (M : ℕ) (v : Fin M → X), Function.Injective v →
      ∃ c : ℝ≥0∞, c ≠ ⊤ ∧ ∀ N : ℕ,
      (∫⁻ x : Fin N → X, nearest A d v γ x ∂Measure.pi (fun _ => μ)) ≤
        c * C ^ N * (↑(N+M).factorial : ℝ≥0∞) ^ (γ/2) := by
  have hh : 0 ≤ γ/2 := by positivity
  have hA : 1 ⊔ A ≠ ⊤ := (max_lt (by simp) ha.lt_top).ne
  obtain ⟨B,step⟩ := uniform_step h hg hu hA
  have hE : growth γ ≠ ⊤ := ENNReal.rpow_ne_top_of_nonneg hh ENNReal.ofReal_ne_top
  refine ⟨growth γ * ENNReal.ofReal B, ENNReal.mul_ne_top hE ENNReal.ofReal_ne_top, ?_⟩
  intro M v hv
  let D := sep (1 ⊔ A) v
  have hd : D ≠ ⊤ := sep_finite hA v
  let P := (D ^ M) ^ (γ/2) * 2
  have hp : P ≠ ⊤ := ENNReal.mul_ne_top
    (ENNReal.rpow_ne_top_of_nonneg hh (ENNReal.pow_ne_top hd)) (by norm_num)
  refine ⟨growth γ ^ (M+1) * P, ENNReal.mul_ne_top (ENNReal.pow_ne_top hE) hp, ?_⟩
  intro N
  let n := N + M + 1
  have hn : 0 < n := Nat.succ_pos _
  have hs : Step μ (base (1 ⊔ A) (scaled d n) v) (scaled d n) γ B (Fintype.card (Fin N)) := by
    simpa only [n, Fintype.card_fin] using step v N
  have hb := both_bound (I := Fin N) hs (D := D) le_sup_left
    (le_sup_of_le_left le_sup_left) hd (sep_unique h hn hv)
  simp only [Fintype.card_fin] at hb
  have hb' : (∫⁻ x : Fin N → X, both (1 ⊔ A) D (scaled d n) v γ univ x
      ∂Measure.pi (fun _ => μ)) ≤ P * ENNReal.ofReal B ^ N := hb
  have hr := rescale (A := A) (N := N) h hv hg hn
  simp only [Fintype.card_fin] at hr
  refine (lintegral_mono hr).trans ?_
  have hf := ENNReal.rpow_ne_top_of_nonneg hh
    (ENNReal.pow_ne_top (n := N+M) (by simp : (n : ℝ≥0∞) ≠ ⊤))
  rw [lintegral_const_mul' _ _ hf]
  refine (mul_le_mul' (factorial_scale hg (N+M)) hb').trans (le_of_eq ?_)
  rw [Nat.add_assoc N M 1, pow_add, mul_pow]
  ac_rfl

end Toda.NN
