module

public import TodaHeat.Evolution
public import Mathlib.Analysis.Normed.Module.HahnBanach

/-! Heat evolutions with the same generator agree at all nonnegative
times. No assertions about their extensions to negative times are needed. -/
@[expose] public section
noncomputable section
namespace Toda.Generation
open Filter MeasureTheory Set
open Toda.Heat (Evolution Op Potential damped)
open Toda.Laplace (ν)

theorem operator_unique {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]
    [NormedSpace ℝ E] [SMulCommClass ℂ ℝ E] [CompleteSpace E]
    {U V : ℝ → E →L[ℂ] E} (cu : ContinuousOn U (Ioi 0)) (cv : ContinuousOn V (Ioi 0))
    (data : ∀ᶠ s : ℝ in atTop, Integrable (damped U s) ν ∧ Integrable (damped V s) ν ∧
      (∫ t, damped U s t ∂ν) = ∫ t, damped V s t ∂ν) :
    EqOn U V (Ioi 0) := by
  intro t ht
  by_contra ne
  have n := norm_ne_zero_iff.mpr (sub_ne_zero.mpr ne)
  obtain ⟨L,_,hL⟩ := exists_dual_vector ℂ (U t - V t) n
  have e : EqOn (L ∘ U) (L ∘ V) (Ioi 0) := by
    apply Laplace.unique (L.continuous.comp_continuousOn cu)
      (L.continuous.comp_continuousOn cv)
    filter_upwards [data] with s d
    obtain ⟨i,j,k⟩ := d
    have p (F : ℝ → E →L[ℂ] E) : (fun x => (Real.exp (-s*x) : ℂ) * (L ∘ F) x) =
        (fun x => L (damped F s x)) := by
      funext x
      rw [Function.comp_apply,damped,map_smul,smul_eq_mul]
    rw [p U,p V]
    refine ⟨L.integrable_comp i,L.integrable_comp j,?_⟩
    exact (L.integral_comp_comm i).trans
      ((congrArg L k).trans (L.integral_comp_comm j).symm)
  have a : L (U t) = L (V t) := e ht
  rw [map_sub,a,sub_self] at hL
  exact Complex.ofReal_ne_zero.mpr n hL.symm

theorem unique {h : ℕ} [NeZero h] {U V : ℝ → Op h} {W : Potential h}
    (u : Evolution W U) (v : Evolution W V) :
    EqOn U V (Ici 0) := by
  have := Sheet.complete h
  intro t ht
  rcases (mem_Ici.mp ht).eq_or_lt with p|p
  · subst t
    exact u.zero.trans v.zero.symm
  refine operator_unique u.cont v.cont ?_ p
  filter_upwards [u.real,v.real] with s i j
  exact ⟨i.1,j.1,i.2.unique j.2⟩

end Toda.Generation
