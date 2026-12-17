module

public import TodaHeat.Evolution
public import TodaHeat.Transport
public import TodaHeat.LaplaceIdentify
public import TodaHeat.GaussVertical
public import TodaHeat.PhaseVertical
public import TodaHeat.PhaseCubic
public import TodaHeat.PhaseNormalized

/-! Trace formula for any pair of heat semigroups with the specified
generators. The estimates used for Fourier inversion are proved on one
common vertical line, uniformly in the finite sections. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology MeasureTheory Complex
open Toda.Classical (particleMass conjugate_mass)
open Toda.Cyclic (κ pole)
open Toda.CyclicLimit (Particle sheet determinant)
variable {h : ℕ} [NeZero h] {m s : ℝ} {a : ZMod h} {ξ : ℂ}
open Toda.Modal (plane modes nonsingular)
open Toda.FreeMode (H project assemble)
open Toda.CyclicLimit (first second kernel good finite)
open Toda.WeakDomain (State Graph)
open Toda.Weight (Aux)
open Toda.Gauss (column_action)
open Set
open scoped FourierTransform
open Toda.Laplace (ν)
variable {U V : ℝ → Op h} {W : Potential h}

theorem line_norm (c y : ℝ) :
    ‖-line c y - -(c:ℂ)‖ ≤ 2*Real.pi*(1+|y|) := by
  rw [line,neg_add,add_sub_cancel_left]
  simp only [norm_neg,norm_mul,norm_I,mul_one,norm_real,Real.norm_eq_abs,abs_of_pos Real.pi_pos,
    norm_ofNat]
  exact mul_le_mul_of_nonneg_left (le_add_of_nonneg_left (zero_le_one : (0:ℝ) ≤ 1)) (by positivity : 0 ≤ 2*Real.pi)

theorem pair_limit {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]
    [NormedSpace ℝ E] [SMulCommClass ℂ ℝ E] [CompleteSpace E]
    {U V : ℝ → E →L[ℂ] E} (P : PartialTrace E) {c : ℝ} {G T : ℝ → ℂ} {d : ℂ → ℂ}
    (a : HasTransform d T)
    (ul : ∀ t u : ℝ, 0 < t → 0 < u → U (t+u) = U t * U u)
    (vl : ∀ t u : ℝ, 0 < t → 0 < u → V (t+u) = V t * V u)
    (uc : ContinuousOn U (Ioi 0)) (vc : ContinuousOn V (Ioi 0))
    (i : Integrable (damped U c) ν) (j : Integrable (dampedSquare U c))
    (k : Integrable (damped V c) ν) (l : Integrable (dampedSquare V c))
    (g : ∀ y, Tendsto (fun n => P.tr n ((2:ℂ) •
      (verticalInverse U c y ^ 3 - verticalInverse V c y ^ 3))) atTop (𝓝 (G y)))
    (hg : ∃ B : ℝ → ℝ, Integrable B ∧ ∀ n y, ‖P.tr n ((2:ℂ) •
      (verticalInverse U c y ^ 3 - verticalInverse V c y ^ 3))‖ ≤ B y)
    (h : ∀ᶠ s : ℝ in atTop, Integrable (damped (U-V) s) ν ∧
      Tendsto (fun n => P.tr n (∫ t, damped (U-V) s t ∂ν)) atTop
        (𝓝 (-logDeriv d (-(s:ℂ))))) (t : ℝ) (ht : 0 < t) :
    Tendsto (fun n => P.tr n (U t - V t)) atTop (𝓝 (T t)) := by
  have i' : Integrable (dampedSquare (U-V) c) := by rw [square_sub]; exact j.sub l
  refine identify_trace (U := U-V) P (G := G) a (uc.sub vc) i' ?_ ?_ h t ht
  · intro y
    rw [frequency ul vl i k j l]
    exact g y
  · simp_rw [frequency ul vl i k j l]
    exact hg

variable (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
include hm ha reg

theorem heat_trace (P : PartialTrace (plane h))
    (u : Evolution (Regular.matrix m a ξ) U) (v : Evolution (vacuum h m) V)
    {t : ℝ} (ht : 0 < t) :
    Tendsto (fun n => P.tr n (U t - V t)) atTop (𝓝 (heat m a t)) := by
  have := Sheet.complete h
  obtain ⟨C,p,b⟩ := free_vertical h m
  obtain ⟨c,⟨⟨i,j,r⟩,⟨k,l,q⟩⟩,w,hc⟩ :=
    ((u.data.and v.data).and ((vertical hm ha reg p b).and (eventually_ge_atTop 1))).exists
  have a₀ : 0 < c := zero_lt_one.trans_le hc
  obtain ⟨A,B,e,f,_⟩ := resolvents hm ha reg a₀
  let M := max (2*C) (2*Real.pi)
  have d := control hm ha reg P a₀ e f
  have N : 0 ≤ M := le_max_of_le_left (by positivity)
  have a₁ (y : ℝ) : ‖verticalInverse U c y‖ ≤ M/(1+|y|) :=
    (w y _ _ (r y) (q y)).trans (div_le_div_of_nonneg_right (le_max_left _ _) (by positivity))
  have a₂ (y : ℝ) : ‖verticalInverse V c y‖ ≤ M/(1+|y|) :=
    (b c hc y _ (q y)).trans (div_le_div₀ N
      (le_max_of_le_left (by linarith)) (by positivity) (by linarith))
  obtain ⟨G,g,hg⟩ := d.cubic N (fun y => transport (r y) e (q y) f)
    (fun y => (line_norm c y).trans
      (mul_le_mul_of_nonneg_right (le_max_right _ _) (by positivity))) a₁ a₂
  exact pair_limit P (inverse hm ha reg) u.law v.law u.cont v.cont i j k l g hg
    (real_trace hm ha reg P u v) t ht

theorem spectral_trace (P : PartialTrace (plane h))
    (u : Evolution (Regular.matrix m a ξ) U) (v : Evolution (vacuum h m) V)
    {t : ℝ} (ht : 0 < t) :
    Tendsto (fun n => P.tr n (U t - V t)) atTop (𝓝 (Phase.spectral m a t)) := by
  rw [Phase.spectral_eq m a ht,ofReal_sum]
  exact heat_trace hm ha reg P u v ht

end Toda.Heat
