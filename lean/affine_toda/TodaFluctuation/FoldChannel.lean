module

public import TodaFluctuation.FoldMode

/-! Normalization at the two spatial ends and the physical spectral derivative. -/
@[expose] public section
noncomputable section
namespace Toda.Folded
open Toda.Classical (wave)
open Filter Topology

variable {n a : ℕ} [NeZero (2*n)] {μ : ℝ}

def incident (a : ℕ) (ξ M : ℂ) (μ : ℝ) (j : ZMod (2*n)) (x : ℝ) (z : ℂ) :=
  wave n j * profile (C a ξ j) (D n a ξ) μ x (kappa M z) -
    wave n (j-1) * profile (C a ξ (j-1)) (D n a ξ) μ x (kappa M z)

theorem incident_at (hm : 0 < μ) (a : ℕ) (ξ M : ℂ) (j : ZMod (2*n)) (x : ℝ) :
    incident a ξ M μ j x (M^2-(μ:ℂ)^2) = modeHead a ξ μ j x := by
  rw [incident, kappa_at hm, profile_at, profile_at, modeHead]

theorem incident_deriv (hm : 0 < μ) (a : ℕ) (ξ M : ℂ) (j : ZMod (2*n)) (x : ℝ) :
    HasDerivAt (incident a ξ M μ j x) (modeTangent a ξ μ j x) (M^2-(μ:ℂ)^2) := by
  have d (i : ZMod (2*n)) :=
    (lambda_deriv hm (C a ξ i) (D n a ξ) M x).const_mul (wave n i)
  exact (d j).sub (d (j-1))

theorem incident_scaled (hm : 0 < μ) (a : ℕ) (ξ : ℂ) (j : ZMod (2*n)) :
    Tendsto (fun x => R (-μ) x * modeHead a ξ μ j x) atBot
      (𝓝 (wave n j - wave n (j-1))) := by
  have e (i : ZMod (2*n)) (x : ℝ) :
      R (-μ) x * (wave n i * head (C a ξ i) (D n a ξ) μ x) =
      wave n i * (tau (C a ξ i) (D n a ξ) μ x)⁻¹ := by
    rw [R_neg, head, div_eq_mul_inv, mul_left_comm, ← mul_assoc (R μ x)⁻¹, inv_mul_cancel₀ (R_ne _ _),
      one_mul]
  have l (i : ZMod (2*n)) :=
    ((tau_left hm (C a ξ i) (D n a ξ)).inv₀ one_ne_zero).const_mul (wave n i)
  simp_rw [modeHead, mul_sub, e]
  simpa only [inv_one, mul_one] using! (l j).sub (l (j-1))

theorem transmitted_scaled (hm : 0 < μ) {ξ : ℂ} (hd : D n a ξ ≠ 0) (j : ZMod (2*n)) :
    Tendsto (fun x => R μ x * modeHead a ξ μ j x) atTop
      (𝓝 ((wave n j - wave n (j-1))/D n a ξ)) := by
  have e (i : ZMod (2*n)) (x : ℝ) :
      R μ x * (wave n i * head (C a ξ i) (D n a ξ) μ x) =
      wave n i * (rev (C a ξ i) (D n a ξ) μ x)⁻¹ := by
    rw [head_rev, R_neg, div_eq_mul_inv, mul_left_comm, ← mul_assoc (R μ x), mul_inv_cancel₀ (R_ne _ _),
      one_mul]
  have l (i : ZMod (2*n)) :=
    ((rev_right hm (C a ξ i) (D n a ξ)).inv₀ hd).const_mul (wave n i)
  simp_rw [modeHead, mul_sub, e]
  rw [sub_div, div_eq_mul_inv, div_eq_mul_inv]
  exact (l j).sub (l (j-1))

theorem modeHead_ne (hm : 0 < μ) (a : ℕ) (ξ : ℂ) :
    modeHead (n := n) a ξ μ ≠ 0 := by
  intro e
  have l := incident_scaled hm a ξ (1 : ZMod (2*n))
  rw [e] at l
  simp only [Pi.zero_apply, mul_zero] at l
  have h := sub_eq_zero.mp (tendsto_nhds_unique l tendsto_const_nhds)
  have hn := NeZero.pos (2*n)
  apply channel_ne (nat_ne (show 0 < n by omega) le_rfl)
  rw [channel, symmetricWave, symmetricWave, neg_last, h, sub_self]

end Toda.Folded
