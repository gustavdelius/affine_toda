module

public import TodaProof.Primitive
public import TodaDet.OdeFeatureBase

/-! Weak calculus for the two first-order Green equations. -/
@[expose] public section
noncomputable section
namespace Toda.Kernel11
open Filter Topology MeasureTheory Set Complex Toda.Domain
variable {k : ℂ} {u v f g : ℝ → ℂ}

theorem linear (lu : LocallyIntegrable u volume) (lv : LocallyIntegrable v volume)
    (lf : LocallyIntegrable f volume) (lg : LocallyIntegrable g volume)
    (a : Weak u f) (b : Weak v g) (p q : ℂ) :
    Weak (fun x => p*u x + q*v x) (fun x => p*f x + q*g x) := by
  intro φ hs hφ
  have d := hφ.continuous_deriv le_rfl
  have i : Integrable (fun x => u x * deriv φ x) :=
    lu.integrable_smul_right_of_hasCompactSupport d hs.deriv
  have j : Integrable (fun x => v x * deriv φ x) :=
    lv.integrable_smul_right_of_hasCompactSupport d hs.deriv
  have r : Integrable (fun x => f x * φ x) :=
    lf.integrable_smul_right_of_hasCompactSupport hφ.continuous hs
  have t : Integrable (fun x => g x * φ x) :=
    lg.integrable_smul_right_of_hasCompactSupport hφ.continuous hs
  simp only [add_mul,mul_assoc]
  rw [integral_add (i.const_mul p) (j.const_mul q),integral_add (r.const_mul p) (t.const_mul q)]
  simp only [integral_const_mul,a φ hs hφ,b φ hs hφ,mul_neg]
  abel

theorem product (lu : LocallyIntegrable u volume) (lf : LocallyIntegrable f volume)
    (a : Weak u f) (b : ContDiff ℝ 1 v) (d : ∀ x, HasDerivAt v (g x) x) :
    Weak (fun x => v x * u x) (fun x => g x * u x + v x * f x) := by
  intro φ hs hφ
  have cg : Continuous g := by
    rw [show g = deriv v from funext fun x => (d x).deriv.symm]
    exact b.continuous_deriv le_rfl
  have i : Integrable (fun x => u x * (g x * φ x)) :=
    lu.integrable_smul_right_of_hasCompactSupport (cg.mul hφ.continuous) hs.mul_left
  have j : Integrable (fun x => u x * (v x * deriv φ x)) :=
    lu.integrable_smul_right_of_hasCompactSupport (b.continuous.mul (hφ.continuous_deriv le_rfl))
      hs.deriv.mul_left
  have r : Integrable (fun x => f x * (v x * φ x)) :=
    lf.integrable_smul_right_of_hasCompactSupport (b.continuous.mul hφ.continuous) hs.mul_left
  have e (x) : deriv (fun y => v y * φ y) x = g x * φ x + v x * deriv φ x :=
    ((d x).mul (hφ.differentiable one_ne_zero x).hasDerivAt).deriv
  have w := a (fun y => v y * φ y) hs.mul_left (b.mul hφ)
  simp only [e,mul_add] at w
  rw [integral_add i j] at w
  simp only [add_mul,show ∀ x y z : ℂ, x*y*z = y*(x*z) from fun _ _ _ => by ring]
  rw [integral_add i r]
  linear_combination w

theorem exp_primitive (k : ℂ) (lf : LocallyIntegrable f volume)
    (a : ∀ x, u x - u 0 = ∫ t in (0:ℝ)..x, exp (-k*t) * f t) :
    Weak (fun x => exp (k*x) * u x) (fun x => k * (exp (k*x) * u x) + f x) := by
  let F (t : ℝ) := exp (-k*t) * f t
  have l : LocallyIntegrable F volume := lf.continuous_mul (by fun_prop)
  obtain ⟨c,w⟩ := WeakDomain.primitive l
  have e : (fun x => ∫ t in (0:ℝ)..x, F t) = fun x => u x - u 0 :=
    funext fun x => (a x).symm
  rw [e] at c w
  have cu : Continuous u := by
    have j : Continuous (fun x => u x - u 0 + u 0) := c.add continuous_const
    simpa using j
  have wu : Weak u F := by
    intro φ hs hφ
    have h := w φ hs hφ
    have j : Integrable (deriv φ) :=
      (hφ.continuous_deriv le_rfl).integrable_of_hasCompactSupport hs.deriv
    have z : (∫ x, deriv φ x) = 0 := integral_eq_zero_of_hasDerivAt_of_integrable
      (fun x => (hφ.differentiable one_ne_zero x).hasDerivAt) j
      (hφ.continuous.integrable_of_hasCompactSupport hs)
    simp only [sub_mul] at h
    rwa [integral_sub ((show Continuous (fun x => u x * deriv φ x) from cu.mul (hφ.continuous_deriv le_rfl)).integrable_of_hasCompactSupport
      hs.deriv.mul_left) (j.const_mul (u 0)),integral_const_mul,z,mul_zero,sub_zero] at h
  have d (x : ℝ) : HasDerivAt (fun y : ℝ => exp (k*y)) (k * exp (k*x)) x := by
    simpa [mul_comm] using ((hasDerivAt_id' x).ofReal_comp.const_mul k).cexp
  have p := product cu.locallyIntegrable l wu (contDiff_const.mul ofRealCLM.contDiff).cexp d
  simpa only [ofRealCLM_apply,F,mul_assoc,neg_mul,exp_neg,mul_inv_cancel_left₀ (exp_ne_zero _)] using p

end Toda.Kernel11
