import CompactEnd
import FreeFraction
import GridWick
open Filter Topology
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H E : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  [NormedAddCommGroup E] [InnerProductSpace ℂ E]

def lifted (e : E →L[ℂ] H) (p : H →L[ℂ] E) (A : E →L[ℂ] E) := e.comp (A.comp p)

theorem lifted_power {e : E →L[ℂ] H} {p : H →L[ℂ] E} (hi : ∀ x, p (e x) = x)
    (A : E →L[ℂ] E) {k : ℕ} (hk : 0 < k) :
    lifted e p A ^ k = lifted e p (A^k) := by
  induction k, hk using Nat.le_induction with
  | base => rw [pow_one,pow_one]
  | succ k _ ih =>
    rw [pow_succ',ih,pow_succ']
    apply ContinuousLinearMap.ext
    intro x
    change e (A (p (e ((A^k) (p x))))) = _
    rw [hi]; rfl

theorem lifted_norm {e : E →L[ℂ] H} {p : H →L[ℂ] E} (he : ‖e‖ ≤ 1) (hp : ‖p‖ ≤ 1)
    (A : E →L[ℂ] E) : ‖lifted e p A‖ ≤ ‖A‖ := by
  apply ContinuousLinearMap.opNorm_le_bound _ (norm_nonneg _)
  intro x
  exact (e.le_opNorm _).trans ((mul_le_of_le_one_left (norm_nonneg _) he).trans
    ((A.le_opNorm _).trans (mul_le_mul_of_nonneg_left ((p.le_opNorm x).trans
      (mul_le_of_le_one_left (norm_nonneg _) hp)) (norm_nonneg _))))

theorem lifted_difference {e : E →L[ℂ] H} {p : H →L[ℂ] E} (he : ‖e‖ ≤ 1) (hp : ‖p‖ ≤ 1)
    (hi : ∀ x, p (e x) = x) (A F : E →L[ℂ] E) (k : ℕ) :
    ‖lifted e p A ^ k - lifted e p F ^ k‖ ≤ ‖A^k - F^k‖ := by
  by_cases hk : 0 < k
  · rw [lifted_power hi A hk,lifted_power hi F hk]
    have h : lifted e p (A^k) - lifted e p (F^k) = lifted e p (A^k-F^k) := by
      apply ContinuousLinearMap.ext
      intro x
      change e ((A^k) (p x)) - e ((F^k) (p x)) = e ((A^k) (p x) - (F^k) (p x))
      rw [map_sub]
    rw [h]
    exact lifted_norm he hp _
  · simp [Nat.eq_zero_of_not_pos hk]

def FreeZero (F : ℕ → H →L[ℂ] H) (q : ℕ → ℕ) :=
  ∀ (f k : ℕ → ℕ) (x : ℕ → H) (v : H), Tendsto f atTop atTop →
    Tendsto (fun j => (k j:ℝ) * dt (q (f j))) atTop (𝓝 0) → Tendsto x atTop (𝓝 v) →
    Tendsto (fun j => (F (f j)^k j) (x j)) atTop (𝓝 v)

variable {q : ℕ → ℕ} {F A : ℕ → H →L[ℂ] H}

theorem FreeZero.lower [Nontrivial H] (hf : FreeZero F q) (hq : Tendsto q atTop atTop)
    {r : ℕ → ℝ} (hr : ∀ i, 0 ≤ r i) (hb : ∀ i k : ℕ, 0 < k → ‖F i ^ k‖ ≤ r i ^ k) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ᶠ i in atTop, δ ≤ r i ^ (q i + 1) := by
  refine positive_fraction (N := fun i => q i + 1) (fun _ => Nat.succ_pos _) ?_ hr ?_
  · simpa only [Function.comp_def,Nat.cast_succ] using tendsto_one_div_add_atTop_nhds_zero_nat.comp hq
  intro f k ht hk hu
  obtain ⟨v,hv⟩ := exists_ne (0:H)
  have h := hf f k (fun _ => v) v ht (by simpa only [dt,Nat.cast_succ] using hu) tendsto_const_nhds
  filter_upwards [h.norm.eventually (lt_mem_nhds (half_lt_self (norm_pos_iff.mpr hv)))] with j hj
  apply lt_of_mul_lt_mul_right _ (norm_nonneg v)
  rw [one_div,inv_mul_eq_div]
  exact lt_of_lt_of_le hj (((F (f j)^k j).le_opNorm _).trans
    (mul_le_mul_of_nonneg_right (hb _ _ (hk j)) (norm_nonneg _)))

theorem FreeZero.transfer (hf : FreeZero F q)
    (hs : ∀ f k : ℕ → ℕ, Tendsto f atTop atTop →
      Tendsto (fun j => (k j:ℝ) * dt (q (f j))) atTop (𝓝 0) →
      Tendsto (fun j => ‖A (f j)^k j - F (f j)^k j‖) atTop (𝓝 0)) : FreeZero A q := by
  intro f k x v ht hk hx
  apply (hf f k x v ht hk hx).congr_dist
  have hh := (hs f k ht hk).mul hx.norm
  rw [zero_mul] at hh
  apply squeeze_zero (fun _ => dist_nonneg) _ hh
  intro j
  rw [dist_comm,dist_eq_norm,← sub_apply]
  exact ContinuousLinearMap.le_opNorm _ _

end Toda.Transfer
