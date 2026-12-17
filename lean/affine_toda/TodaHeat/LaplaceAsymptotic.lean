module

public import TodaHeat.GaussBase
public import TodaHeat.Levels
public import Mathlib.MeasureTheory.Integral.IntegralEqImproper

/-! The translation channel survives at large time. All other channels
decay exponentially, including those with negative weight. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology MeasureTheory Set Real
open Toda.Classical (particleMass particle_positive angle)
open Toda.Cyclic (κ)
open Toda.CyclicLimit (Particle)
open Toda.Gauss (erf term)
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h}

theorem erf_limit : Tendsto erf atTop (𝓝 1) := by
  have i : Integrable (fun y : ℝ => exp (-(y^2))) := by
    simpa using integrable_exp_neg_mul_sq (b := 1) zero_lt_one
  have z := (intervalIntegral_tendsto_integral_Ioi 0 i.integrableOn
    (tendsto_id (x := atTop (α := ℝ)))).const_mul (2 / √π)
  rw [Gauss.erfc,Gauss.erf_zero,sub_zero,mul_one,
    show 2 / √π * (√π / 2) = 1 by
      have p : 0 < √π := by positivity
      field_simp] at z
  exact z

theorem term_decay {M b : ℝ} (hE : 0 < M^2-b^2) : Tendsto (term M b) atTop (𝓝 0) := by
  have d : Tendsto (fun t => exp (-t*(M^2-b^2))) atTop (𝓝 0) := by
    simpa only [Function.comp_def,id_eq,neg_mul,mul_comm] using
      tendsto_exp_neg_atTop_nhds_zero.comp ((tendsto_const_mul_atTop_of_pos hE).mpr tendsto_id)
  refine squeeze_zero_norm (fun t => ?_) d
  rw [Gauss.term,norm_mul,Real.norm_of_nonneg (exp_pos _).le]
  exact mul_le_of_le_one_right (exp_pos _).le (Gauss.erf_bound _)

theorem energy_pos (hm : 0 < m) {b : ZMod h} (hb : b ≠ 0) (hne : b ≠ a) :
    0 < particleMass m b ^ 2 - κ m a b ^ 2 := by
  rw [← Cyclic.energy,Cyclic.energy_sine]
  have p := particle_positive (sub_ne_zero.mpr hne) hm
  unfold particleMass at p
  have s : 0 < sin (angle (b-a)) := pos_of_mul_pos_right p (by positivity)
  apply mul_pos (pow_pos (particle_positive hb hm) _)
  rcases Cyclic.wrapping a b with e|e
  · rw [show angle a - angle b = -angle (b-a) by linarith,sin_neg,neg_sq]
    exact pow_pos s _
  · rw [show angle a - angle b = π - angle (b-a) by linarith,sin_pi_sub]
    exact pow_pos s _

theorem large_time (hm : 0 < m) (ha : a ≠ 0) :
    Tendsto (fun t => ∑ i : Particle h, term (particleMass m i.val) (κ m a i.val) t)
      atTop (𝓝 1) := by
  classical
  let j : Particle h := ⟨a,ha⟩
  have l (i : Particle h) :
      Tendsto (term (particleMass m i.val) (κ m a i.val)) atTop (𝓝 (if i = j then 1 else 0)) := by
    split_ifs with e
    · subst i
      change Tendsto (term (particleMass m a) (κ m a a)) atTop (𝓝 1)
      unfold Gauss.term
      simp only [κ,sub_self,cos_zero,mul_one,mul_zero,exp_zero,one_mul]
      exact erf_limit.comp ((tendsto_const_mul_atTop_of_pos (particle_positive ha hm)).mpr
        tendsto_sqrt_atTop)
    exact term_decay (energy_pos hm i.property fun p => e (Subtype.ext p))
  simpa using tendsto_finsetSum Finset.univ fun i _ => l i

end Toda.Heat
