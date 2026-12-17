module

public import TodaHeat.Resolvent

/-! Transfer the free resolvent estimate to the perturbed physical
plane. The bounded potential is absorbed uniformly on each sufficiently
far right vertical line in the Laplace variable. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter
open Toda.Modal (plane)
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ : ℂ}

theorem absorb {R S W : Op h} (e : ∀ f, S (f - W (R f)) = R f)
    (b : ‖S‖ * ‖W‖ ≤ 1/2) : ‖R‖ ≤ 2 * ‖S‖ := by
  apply ContinuousLinearMap.opNorm_le_bound _ (by positivity)
  intro f
  have p : ‖R f‖ ≤ ‖S‖ * (‖f‖ + ‖W‖ * ‖R f‖) := by
    calc
      _ = ‖S (f - W (R f))‖ := by rw [e]
      _ ≤ _ := (S.le_opNorm _).trans (mul_le_mul_of_nonneg_left
        ((norm_sub_le _ _).trans (add_le_add le_rfl (W.le_opNorm _))) (norm_nonneg _))
  linarith [mul_le_mul_of_nonneg_right b (norm_nonneg (R f))]

theorem vertical (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
    {C : ℝ} (hc : 0 ≤ C)
    (bound : ∀ c : ℝ, 1 ≤ c → ∀ y : ℝ, ∀ S : Op h,
      Resolves (vacuum h m) (-((c:ℂ)+2*Real.pi*Complex.I*y)) S → ‖S‖ ≤ C/(c+|y|)) :
    ∀ᶠ c : ℝ in atTop, ∀ y : ℝ, ∀ R S : Op h,
      Resolves (Regular.matrix m a ξ) (-((c:ℂ)+2*Real.pi*Complex.I*y)) R →
      Resolves (vacuum h m) (-((c:ℂ)+2*Real.pi*Complex.I*y)) S → ‖R‖ ≤ (2*C)/(1+|y|) := by
  obtain ⟨L,B,l,b⟩ := Weight.maps hm ha reg
  let W : Op h := (B.codRestrict (plane h) (Weight.range_plane b)).comp
    (L.comp (plane h).subtypeL)
  filter_upwards [eventually_ge_atTop (1:ℝ),eventually_ge_atTop (2*C*‖W‖)] with c p q
  intro y R S r u
  have e (f : plane h) : S (f - W (R f)) = R f := by
    have g := (r (R f) f).mpr rfl
    rw [Isolated.graph _ (Weight.factors l b),Riesz.shifted] at g
    exact (u _ _).mp g
  have bs := bound c p y S u
  have cp : 0 < c := zero_lt_one.trans_le p
  have small : ‖S‖ * ‖W‖ ≤ 1/2 := by
    refine (mul_le_mul_of_nonneg_right bs (norm_nonneg W)).trans ?_
    rw [div_mul_eq_mul_div,div_le_iff₀ (by positivity)]
    linarith [abs_nonneg y]
  refine (absorb e small).trans ?_
  rw [mul_div_assoc]
  exact mul_le_mul_of_nonneg_left
    (bs.trans (div_le_div_of_nonneg_left hc (by positivity) (add_le_add p le_rfl)))
    (by positivity)

end Toda.Heat
