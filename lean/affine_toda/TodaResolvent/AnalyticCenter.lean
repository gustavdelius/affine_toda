module

public import TodaResolvent.AnalyticTails
public import TodaResolvent.RegularMatch

/-! Normalization of the growing solution at a removable simple zero. -/
@[expose] public section
noncomputable section
namespace Toda.HalfPlane
open Complex Filter Topology Toda.Regular Toda.Cyclic
variable {h : ℕ} [NeZero h] {m : ℝ} {a b c : ZMod h} {ξ z l : ℂ}

omit [NeZero h] in
theorem decays (t : ClosedAt m b z) :
    Tendsto (fun x : ℝ => exp (-rate m b z*x)) atTop (𝓝 0) ∧
    Tendsto (fun x : ℝ => (x:ℂ)*exp (-rate m b z*x)) atTop (𝓝 0) := by
  obtain ⟨p,hp,rfl⟩ := t.witness
  simp only [rate,Folded.kappa_at hp,← ofReal_neg]
  exact ⟨Folded.R_right hp,Folded.xR_right hp⟩

theorem right_W (m : ℝ) (a b : ZMod h) (ξ : ℂ) (j : ZMod h)
    (hm : 0 < m) (ha : a ≠ 0) :
    Tendsto (W m a b ξ j) atTop (𝓝 (channel b j)) := by
  simpa only [sub_zero] using!
    (tendsto_const_nhds (x := channel b j)).sub (right_U m a b ξ j hm ha)

theorem in_derivative (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0)
    (t : ClosedAt m b z) (zero : rate m b z = κ m a b) (j : ZMod h) (x : ℝ) :
    HasDerivAt (fun w => incoming m a b ξ w j x)
      (exp (rate m b z*x) * (deriv (rate m b) z * (x * U m a b ξ j x) +
        deriv (X m a b) z * W m a b ξ j x)) z := by
  obtain ⟨u,hx,_⟩ := X_zero hm ha hb t zero
  have d := (((rate_info t).1.differentiableAt.hasDerivAt).mul_const (x:ℂ)).cexp
  have r := (u.differentiableAt.hasDerivAt.mul_const (W m a b ξ j x)).const_add
    (1 * U m a b ξ j x)
  refine (d.mul r).congr_deriv ?_
  simp only [hx,zero_mul,add_zero,one_mul]
  ring

theorem out_derivative (hm : 0 < m) (ha : a ≠ 0) (hc : c ≠ 0)
    (t : ClosedAt m c z) (p : -rate m c z = pole m a c) (j : ZMod h) (x : ℝ) :
    HasDerivAt (fun w => outgoing m a c ξ w j x)
      (-deriv (rate m c) z * ((x:ℂ) * exp (-rate m c z*x)) * W m a c ξ j x +
        exp (-rate m c z*x) * (deriv (Y m a c) z * U m a c ξ j x)) z := by
  obtain ⟨u,hy,_⟩ := out_info hm ha hc t p
  have d := (((rate_info t).1.differentiableAt.hasDerivAt.neg).mul_const (x:ℂ)).cexp
  have r := (u.differentiableAt.hasDerivAt.mul_const (U m a c ξ j x)).add_const
    (1 * W m a c ξ j x)
  refine (d.mul r).congr_deriv ?_
  simp only [hy,zero_mul,zero_add,one_mul,Pi.neg_apply]
  ring

theorem center (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0)
    (e : Match m a b c ξ z l) (j : ZMod h) :
    Tendsto (fun x : ℝ => exp (-(rate m b z)*x) *
      deriv (fun w => incoming m a b ξ w j x - l * outgoing m a c ξ w j x) z)
      atTop (𝓝 (deriv (X m a b) z * channel b j)) := by
  have u := ((x_right_U m a b ξ j hm ha).const_mul (deriv (rate m b) z)).add
    ((right_W m a b ξ j hm ha).const_mul (deriv (X m a b) z))
  obtain ⟨dc,xc⟩ := decays e.dest
  have v := (((xc.const_mul (-deriv (rate m c) z)).mul (right_W m a c ξ j hm ha)).add
    (dc.mul ((right_U m a c ξ j hm ha).const_mul (deriv (Y m a c) z)))).const_mul l
  have r := u.sub ((decays e.source).1.mul v)
  simp only [mul_zero,zero_mul,zero_add,sub_zero] at r
  apply r.congr'
  filter_upwards with x
  have d := (in_derivative (ξ := ξ) hm ha hb e.source e.zero j x).fun_sub
    ((out_derivative (ξ := ξ) hm ha hc e.dest e.pole_eq j x).const_mul l)
  rw [d.deriv,mul_sub,← mul_assoc (exp (-rate m b z*x)) (exp (rate m b z*x)),
    ← exp_add,neg_mul,neg_add_cancel,exp_zero,one_mul]

end Toda.HalfPlane
