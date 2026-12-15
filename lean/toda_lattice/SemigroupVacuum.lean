import Blocks
open Filter Topology ContinuousLinearMap
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer

variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  {U : ℝ → H →L[ℂ] H}

/-- Conditions on the nonnegative half-line only. -/
structure Evolution (U : ℝ → H →L[ℂ] H) : Prop where
  zero : U 0 = 1
  add : ∀ s t, 0 ≤ s → 0 ≤ t → U (s+t) = U s * U t
  joint : ∀ (a : ℕ → ℝ) (x : ℕ → H) (t : ℝ) (v : H), (∀ i, 0 ≤ a i) →
    Tendsto a atTop (𝓝 t) → Tendsto x atTop (𝓝 v) →
    Tendsto (fun i => U (a i) (x i)) atTop (𝓝 (U t v))

def Leading (T : H →L[ℂ] H) (r : ℝ) :=
  0 < r ∧ Module.End.HasEigenvalue T.toLinearMap (r:ℂ) ∧
  ∀ z ∈ spectrum ℂ T, ‖z‖ ≤ r

def dt (n : ℕ) := 1 / ((n:ℝ)+1)

theorem dt_pos (n : ℕ) : 0 < dt n := by unfold dt; positivity

theorem iterate_time (h : Evolution U) (k n : ℕ) :
    U (k * dt n) = (U (dt n))^k := by
  induction k with
  | zero => simp [h.zero]
  | succ k ih =>
    rw [Nat.cast_succ,add_mul,one_mul,h.add _ _ (mul_nonneg (Nat.cast_nonneg k)
      (dt_pos n).le) (dt_pos n).le,ih,pow_succ]

theorem time_one (h : Evolution U) (n : ℕ) : U 1 = (U (dt n))^(n+1) := by
  have he : ((↑(n+1:ℕ)):ℝ) * dt n = 1 := by
    rw [Nat.cast_succ,dt,one_div,mul_inv_cancel₀ (by positivity)]
  exact he ▸ iterate_time h (n+1) n

variable [CompleteSpace H]

theorem leading_mem {T : H →L[ℂ] H} {r : ℝ} (h : Leading T r) :
    (r:ℂ) ∈ spectrum ℂ T := by
  rw [ContinuousLinearMap.spectrum_eq]
  exact h.2.1.mem_spectrum

theorem same_radius (h : Evolution U) {ρ r : ℝ} (hρ : Leading (U 1) ρ)
    {n : ℕ} (hr : Leading (U (dt n)) r) : r^(n+1) = ρ := by
  have hh := leading_mem hρ
  rw [time_one h n,spectrum.map_pow_of_nonempty ⟨_,leading_mem hr⟩] at hh
  obtain ⟨z,hz,he⟩ := hh
  change z^(n+1) = (ρ:ℂ) at he
  have hm := spectrum.pow_mem_pow _ (n+1) (leading_mem hr)
  rw [← time_one h] at hm
  have h₁ := hρ.2.2 _ hm
  rw [norm_pow,Complex.norm_real,Real.norm_eq_abs,abs_of_pos hr.1] at h₁
  have h₂ := pow_le_pow_left₀ (norm_nonneg _) (hr.2.2 _ hz) (n+1)
  rw [← norm_pow,he,Complex.norm_real,Real.norm_eq_abs,abs_of_pos hρ.1] at h₂
  exact le_antisymm h₁ h₂

omit [CompleteSpace H] in
theorem unit_vector {T : H →L[ℂ] H} {r : ℝ} (hr : Leading T r) :
    ∃ x : H, ‖x‖ = 1 ∧ ∀ k : ℕ, (T^k) x = ((r^k:ℝ):ℂ) • x := by
  obtain ⟨v,hv⟩ := hr.2.1.exists_hasEigenvector
  let x := (‖v‖:ℂ)⁻¹ • v
  have h : T x = (r:ℂ) • x := by
    unfold x
    rw [map_smul,show T v = _ from hv.apply_eq_smul,smul_comm]
  refine ⟨x,?_,?_⟩
  · unfold x
    rw [norm_smul,norm_inv,Complex.norm_real,
      Real.norm_eq_abs,abs_of_nonneg (norm_nonneg _),inv_mul_cancel₀ (norm_ne_zero_iff.mpr hv.2)]
  intro k
  induction k with
  | zero => simp
  | succ k ih =>
    rw [pow_succ',mul_apply_eq_comp,ih,map_smul,h,smul_smul,pow_succ,Complex.ofReal_mul]

end Toda.Transfer
