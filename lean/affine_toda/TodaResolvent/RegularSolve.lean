module

public import TodaResolvent.RegularMatch
public import TodaResolvent.AnalyticVary

/-! Linear combinations of exact waves, and their removable spectral quotients. -/
@[expose] public section
noncomputable section
namespace Toda.Regular
open Complex Filter Topology Toda.Probe Toda.Domain
open Toda.Cyclic (single scattering transmission pole κ)
open Toda.Classical (wave particleMass pulse)
variable {h : ℕ} [NeZero h] {m : ℝ} {a b : ZMod h} {ξ z : ℂ}

def matrix (m : ℝ) (a : ZMod h) (ξ : ℂ) := V m (single m a ξ)

theorem as_wave (m : ℝ) (a b : ZMod h) (ξ w : ℂ)
    (reg : ∀ j x, single m a ξ j x ≠ 0) :
    incoming m a b ξ w = reconstruct (scattering m a b ξ (-I * rate m b w)) := by
  have r : I * (-I * rate m b w) = rate m b w := by
    rw [← mul_assoc,mul_neg,I_mul_I,neg_neg,one_mul]
  funext j x
  have pu : pulse a m 0 ξ x 0 = exp (particleMass m a * (x:ℂ) + ξ) := by simp [pulse]
  simp only [incoming,profile,W_eq _ _ _ _ reg,U,reconstruct,Pi.sub_apply,base,scattering,
    r,transmission,X,pu]
  ring

theorem wave_sol (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0)
    (reg : ∀ j x, single m a ξ j x ≠ 0) (w : ℂ) (k : ℂ)
    (ds : (particleMass m b:ℂ)^2 - k^2 = w) (ne : k ≠ pole m a b) :
    op (matrix m a ξ) w (profile m a b ξ k 1 ((k - κ m a b)/(k - pole m a b))) = 0 := by
  have r : I * (-I * k) = k := by rw [← mul_assoc,mul_neg,I_mul_I,neg_neg,one_mul]
  have sol := Cyclic.scattering_op m a b ξ (-I*k) hm ha hb reg (r.symm ▸ ne)
  have e : reconstruct (scattering m a b ξ (-I*k)) =
      profile m a b ξ k 1 ((k - κ m a b)/(k - pole m a b)) := by
    funext j x
    have pu : pulse a m 0 ξ x 0 = exp (particleMass m a * (x:ℂ) + ξ) := by simp [pulse]
    simp only [profile,W_eq _ _ _ _ reg,U,reconstruct,Pi.sub_apply,base,scattering,
      r,transmission,pu]
    ring
  rw [e,show (particleMass m b:ℂ)^2+(-I*k)^2 = w by
    rw [mul_pow,neg_sq,I_sq,neg_one_mul,← sub_eq_add_neg,ds]] at sol
  exact sol

variable {L : ℝ → ZMod h → ZMod h → ℂ} {f g : Profile h}

theorem scale_sol (sf : ∀ i, Smooth (f i)) (ef : op L z f = 0) (c : ℂ) :
    op L z (c • f) = 0 := by
  funext i x
  have d : deriv (c • f i) = c • deriv (f i) := funext fun y => deriv_const_smul c ((sf i).1 y)
  have e := congrFun (congrFun ef i) x
  simp only [op,applyV,Pi.zero_apply] at e
  simp only [op,applyV,Pi.smul_apply,smul_eq_mul,Pi.zero_apply,d,deriv_const_smul c ((sf i).2 x)]
  simp_rw [mul_left_comm (L x i _) c, ← Finset.mul_sum]
  linear_combination c * e

theorem difference (sf : ∀ i, Smooth (f i)) (sg : ∀ i, Smooth (g i))
    (ef : op L z f = 0) (eg : op L z g = 0) : op L z (f-g) = 0 := by
  funext i x
  have d : deriv (f i - g i) = deriv (f i) - deriv (g i) :=
    funext fun y => deriv_sub ((sf i).1 y) ((sg i).1 y)
  have u := congrFun (congrFun ef i) x
  have v := congrFun (congrFun eg i) x
  simp only [op,applyV,Pi.zero_apply] at u v
  simp only [op,applyV,Pi.zero_apply,Pi.sub_apply,mul_sub,Finset.sum_sub_distrib,
    d,deriv_sub ((sf i).2 x) ((sg i).2 x)]
  linear_combination u - v

theorem profile_smooth (m : ℝ) (a b : ZMod h) (ξ : ℂ)
    (reg : ∀ j x, single m a ξ j x ≠ 0) (k A B : ℂ) (j : ZMod h) :
    Smooth (profile m a b ξ k A B j) := by
  obtain ⟨_,v⟩ := HalfPlane.vary_profile m a b ξ j (z := 0)
    reg (analyticAt_const (v := k)) (analyticAt_const (v := A)) (analyticAt_const (v := B))
  exact v.space 0

theorem outgoing_sol (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0)
    (reg : ∀ j x, single m a ξ j x ≠ 0) (w : ℂ)
    (ne : -rate m b w ≠ pole m a b) (nk : -rate m b w ≠ κ m a b) :
    op (matrix m a ξ) w (outgoing m a b ξ w) = 0 := by
  let k := -rate m b w
  have s := wave_sol hm ha hb reg w k (by rw [show k = -rate m b w from rfl,neg_sq,dispersion]) ne
  have t := scale_sol (profile_smooth _ _ _ _ reg _ _ _) s (Y m a b w)
  have u : Y m a b w * ((k-κ m a b)/(k-pole m a b)) = 1 :=
    by unfold Y k; rw [← inv_div, inv_mul_cancel₀ (div_ne_zero (sub_ne_zero.mpr nk) (sub_ne_zero.mpr ne))]
  refine (congrArg (op (matrix m a ξ) w) ?_).trans t
  funext i x
  simp only [outgoing,Pi.smul_apply,smul_eq_mul,profile]
  change exp (k*x) * _ = _
  linear_combination -exp (k*x) * W m a b ξ i x * u

end Toda.Regular
