module

public import TodaFluctuation.JostPoly
public import TodaSpectral.ThetaEnergy

/-! The logarithmic derivative of a nonzero finite exponential sum
converges to its largest occupied frequency. Subtracting the limit
first then yields the slope limit for rational functions. -/
@[expose] public section
noncomputable section
namespace Toda.Jost
open Complex Filter Topology Toda.Theta

variable {f : ℝ → ℂ}

theorem log_slope (a : Poly f) :
    ∃ l : ℂ, Tendsto (fun x => deriv f x / f x) atTop (𝓝 l) ∧
      ∀ᶠ x in atTop, deriv f x / f x * f x = deriv f x := by
  classical
  obtain ⟨s,c,h⟩ := a
  let t := s.filter fun i => c i ≠ 0
  let b (i : t) : ℂ := i.val
  let d (i : t) := c i.val
  have e : f = exponentialSum b d := by
    funext x
    rw [h, exponentialSum]
    unfold b d
    rw [Finset.sum_coe_sort (f := fun i : ℝ => c i * exp (i*(x:ℂ))) (s := t)]
    exact (Finset.sum_subset (Finset.filter_subset _ s) (fun i hi h' => by
      have : c i = 0 := by by_contra ne; exact h' (Finset.mem_filter.mpr ⟨hi,ne⟩)
      rw [this, zero_mul])).symm
  by_cases ht : t.Nonempty
  · let p : t := ⟨t.max' ht, Finset.max'_mem t ht⟩
    have pos : d p ≠ 0 := (Finset.mem_filter.mp p.property).2
    have dom (i : t) (hi : i ≠ p) : Tendsto (fun x => (b i - b p).re * x) atTop atBot := by
      apply (tendsto_const_mul_atBot_of_neg ?_).mpr tendsto_id
      rw [sub_re, sub_neg, show (b i).re = i.val by rfl, show (b p).re = p.val by rfl]
      exact lt_of_le_of_ne (Finset.le_max' t _ i.property) (fun r => hi (Subtype.ext r))
    rw [e]
    refine ⟨b p,?_,?_⟩
    · have eq : deriv (exponentialSum b d) = exponentialSum b (fun i => d i * b i) :=
        funext fun x => (derivative_sum b d x).deriv
      rw [eq]
      exact leading_ratio b d b p atTop pos dom
    · filter_upwards [(leading b d p atTop dom).eventually_ne pos] with x hx
      exact div_mul_cancel₀ _ (fun he => hx (by rw [he,zero_div]))
  · have ef : f = (fun _ => 0) := by
      rw [e]
      have i : IsEmpty t := ⟨fun j => ht ⟨j.val,j.property⟩⟩
      funext x
      simp [exponentialSum]
    rw [ef]
    exact ⟨0,by simp, by simp⟩

theorem vanishing_deriv (a : RationalExp f) (l : Tendsto f atTop (𝓝 0)) :
    Tendsto (deriv f) atTop (𝓝 0) := by
  obtain ⟨m,n,p,q,h,e⟩ := a
  obtain ⟨u,lu,eu⟩ := log_slope p
  obtain ⟨v,lv,ev⟩ := log_slope q
  have lim := l.mul (lu.sub lv)
  rw [zero_mul] at lim
  refine lim.congr' ?_
  obtain ⟨t,ht⟩ := eventually_atTop.mp e
  filter_upwards [eventually_gt_atTop t,h,eu,ev] with x hx hn hu hv
  have a' : f =ᶠ[𝓝 x] (fun y => m y / n y) := by
    filter_upwards [lt_mem_nhds hx] with y hy using ht y (le_of_lt hy)
  rw [a'.deriv_eq, (((derivative p).2 x).hasDerivAt.fun_div
    ((derivative q).2 x).hasDerivAt hn).deriv, ht x hx.le]
  rw [eq_div_iff (pow_ne_zero 2 hn)]
  generalize deriv m x / m x = w at hu ⊢
  generalize deriv n x / n x = r at hv ⊢
  rw [← hu, ← hv]
  field_simp

theorem slope {A : ℂ} (a : RationalExp f) (l : Tendsto f atTop (𝓝 A)) :
    Tendsto (deriv f) atTop (𝓝 0) := by
  have li : Tendsto (fun x => f x - A) atTop (𝓝 0) := by simpa using l.sub_const A
  have r := vanishing_deriv (rat_sub a (rational (constant A))) li
  simpa only [deriv_sub_const_fun] using r

end Toda.Jost
