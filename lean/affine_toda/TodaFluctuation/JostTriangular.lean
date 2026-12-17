module

public import TodaProof.Tail
public import Mathlib.LinearAlgebra.Matrix.Determinant.Basic

/-! The change of basis between two frames with identical incoming data.
We project the terms of largest order, allowing repeated rates. -/
@[expose] public section
noncomputable section
namespace Toda.Jost
open Filter Topology Complex Toda.Domain

variable {C ι : Type*} {κ : C → ℂ} {e : C → ι → ℂ} {f g : C → FieldVec ι}

def Heads (f : C → FieldVec ι) (κ : C → ℂ) (e : C → ι → ℂ) : Prop :=
  ∀ c i, Tendsto (fun x : ℝ => exp (-(κ c) * x) * f c i x) atTop (𝓝 (e c i))

private theorem faster {z w a : ℂ} {u : ℝ → ℂ}
    (h : Tendsto (fun x : ℝ => exp (-z*x) * u x) atTop (𝓝 a))
    (lt : z.re < w.re) : Tendsto (fun x : ℝ => exp (-w*x) * u x) atTop (𝓝 0) := by
  have v : Tendsto (fun x : ℝ => exp ((z-w) * x)) atTop (𝓝 0) := by
    refine tendsto_exp_comap_re_atBot.comp (f := fun x : ℝ => (z-w)*x) ?_
    rw [tendsto_comap_iff]
    simpa only [Function.comp_def,id_eq, mul_re, ofReal_re, ofReal_im, mul_zero, sub_zero] using
      (tendsto_const_mul_atBot_of_neg (show (z-w).re < 0 by rw [sub_re]; exact sub_neg.mpr lt)).mpr
        tendsto_id
  simpa only [← mul_assoc (exp _) (exp _) _, ← exp_add,
    show ∀ x : ℂ, (z-w)*x + -z*x = -w*x by intro x; ring, zero_mul] using v.mul h

variable [Fintype C] [Fintype ι]

theorem negligible (he : LinearIndependent ℂ e) (h : Heads f κ e)
    (a : C → ℂ) (z : ℂ)
    (zero : ∀ i, Tendsto (fun x : ℝ => exp (-z*x) * (∑ c, a c • f c) i x) atTop (𝓝 0))
    (d : C) (hd : z.re ≤ (κ d).re) : a d = 0 := by
  by_contra ha
  let A (c : C) := if z.re ≤ (κ c).re then a c else 0
  obtain ⟨b,hb,P,t⟩ := Asymptotic.dominant he h A d (by simpa only [A, ite_eq_left hd] using ha)
  have hz : z.re ≤ (κ b).re := by
    by_contra hn
    exact hb (ite_eq_right hn)
  have diff (i c) :
      Tendsto (fun x : ℝ => exp (-z*x) * ((a c - A c) * f c i x)) atTop (𝓝 0) := by
    by_cases hc : z.re ≤ (κ c).re
    · simp [A, hc]
    simpa only [mul_zero, mul_left_comm (a c - A c) (exp _) _] using
      (faster (h c i) (lt_of_not_ge hc)).const_mul (a c - A c)
  have u : Tendsto (fun x : ℝ => exp (-z*x) • (fun i => (∑ c, A c • f c) i x))
      atTop (𝓝 (0 : ι → ℂ)) := by
    apply tendsto_pi_nhds.mpr
    intro i
    have v := (zero i).sub (tendsto_finsetSum Finset.univ (fun c _ => diff i c))
    simp only [Finset.sum_const_zero, sub_zero, Finset.sum_apply, Pi.smul_apply, smul_eq_mul,
      sub_mul, mul_sub, Finset.sum_sub_distrib, ← Finset.mul_sum, sub_sub_cancel] at v
    simpa only [Finset.sum_apply, Pi.smul_apply, smul_eq_mul, Pi.zero_apply] using v
  have v := (P.continuous_of_finiteDimensional.tendsto 0).comp u
  simp only [Function.comp_def, map_smul, smul_eq_mul, map_zero] at v
  have bound : ∀ᶠ x : ℝ in atTop, ‖exp ((z-κ b)*x)‖ ≤ 1 := by
    filter_upwards [eventually_ge_atTop (0:ℝ)] with x hx
    rw [norm_exp, Real.exp_le_one_iff, mul_re, ofReal_re, ofReal_im, mul_zero, sub_zero, sub_re]
    exact mul_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr hz) hx
  have w := isBoundedUnder_le_mul_tendsto_zero (f := fun x : ℝ => exp ((z-κ b)*x))
    ⟨1, eventually_map.mpr bound⟩ v
  simp only [← mul_assoc (exp _) (exp _) _, ← exp_add,
    show ∀ x : ℂ, (z-κ b)*x + -z*x = -(κ b)*x by intro x; ring] at w
  exact hb (tendsto_nhds_unique t w)

variable [DecidableEq C]

def UnitTri (κ : C → ℂ) (A : Matrix C C ℂ) : Prop :=
  (∀ b, A b b = 1) ∧ ∀ b c, b ≠ c → A b c ≠ 0 → (κ c).re < (κ b).re

theorem triangular (he : LinearIndependent ℂ e) (h : Heads f κ e)
    (l : Heads g κ e)
    (span : ∀ b, g b ∈ Submodule.span ℂ (Set.range f)) :
    ∃ A : Matrix C C ℂ, UnitTri κ A ∧ ∀ b, g b = ∑ c, A b c • f c := by
  choose a ha using fun b => (Submodule.mem_span_range_iff_exists_fun ℂ).mp
    (Submodule.sub_mem _ (span b) (Submodule.subset_span (Set.mem_range_self b)))
  have van (b c) (hc : (κ b).re ≤ (κ c).re) : a b c = 0 := by
    refine negligible he h (a b) (κ b) (fun i => ?_) c hc
    rw [ha]
    simpa only [Pi.sub_apply, mul_sub, sub_self] using (l b i).sub (h b i)
  refine ⟨Matrix.of (fun b c => a b c + if b = c then 1 else 0), ⟨?_,?_⟩,?_⟩
  · intro b
    simp [van b b le_rfl]
  · intro b c hbc hn
    by_contra! hle
    exact hn (by simp [van b c hle, hbc])
  · intro b
    simp [add_smul, Finset.sum_add_distrib, ite_smul, ha]

theorem det_triangular {A : Matrix C C ℂ} (h : UnitTri κ A) : A.det = 1 := by
  rw [Matrix.det_apply']
  refine (Finset.sum_eq_single 1 ?_ ?_).trans ?_
  · intro σ _ hs
    suffices z : ∏ i, A (σ i) i = 0 by rw [z,mul_zero]
    by_contra nz
    have t (i : C) : A (σ i) i ≠ 0 := fun hi =>
      nz (Finset.prod_eq_zero (Finset.mem_univ i) hi)
    have bound (i : C) (_ : i ∈ Finset.univ) : (κ i).re ≤ (κ (σ i)).re := by
      by_cases hi : σ i = i
      · rw [hi]
      exact (h.2 _ _ hi (t i)).le
    obtain ⟨i,hi⟩ := not_forall.mp (mt Equiv.ext hs)
    have lt := Finset.sum_lt_sum bound ⟨i,Finset.mem_univ i,h.2 _ _ hi (t i)⟩
    exact lt.ne (Equiv.sum_comp σ (fun i => (κ i).re)).symm
  · simp
  · simp [h.1]

end Toda.Jost
