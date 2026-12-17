module

public import TodaResolvent.PaisResidual

/-! From ordinary quadrature consistency to the determinant limit. No
uniform convergence of the solved Volterra frames is assumed here. -/
@[expose] public section
noncomputable section
namespace Toda.Pais
open Matrix Filter Topology Toda.Wronskian
variable {C : Type*} [Fintype C] [DecidableEq C] {κ : C → ℂ}
    {m : Grid C} {M δ : ℝ}

def trialPlus (t : Trial κ m M δ) :=
  (1 : Matrix C C ℂ) + outgoing κ m.x m.Q * west m.x * t.Y
def trialMinus (t : Trial κ m M δ) := -(outgoing κ (-m.x) m.Q * west m.x * t.Y)
def dualMinus (t : Trial κ m M δ) :=
  (1 : Matrix C C ℂ) + t.Z * east m.x * incoming κ m.x m.P
def dualPlus (t : Trial κ m M δ) := -(t.Z * east m.x * incoming κ (-m.x) m.P)

variable {a : ℕ → Grid C} {ε : ℕ → ℝ} {f g : C → Wave C}
    (t : ∀ n, Trial κ (a n) M (ε n))

structure Consistency (f g : C → Wave C) : Prop where
  error : Tendsto ε atTop (𝓝 0)
  left : ∀ b i, Tendsto (fun n => trialPlus (t n) i b + trialMinus (t n) i b)
    atTop (𝓝 ((f b).f i 0))
  leftD : ∀ b i, Tendsto (fun n => κ i * (trialPlus (t n) i b - trialMinus (t n) i b))
    atTop (𝓝 ((f b).d i 0))
  right : ∀ b i, Tendsto (fun n => κ b / κ i * (dualMinus (t n) b i + dualPlus (t n) b i))
    atTop (𝓝 ((g b).f i 0))
  rightD : ∀ b i, Tendsto (fun n => κ b * (dualPlus (t n) b i - dualMinus (t n) b i))
    atTop (𝓝 ((g b).d i 0))

private theorem small {w : ℕ → ℂ} (he : Tendsto ε atTop (𝓝 0))
    (h : ∀ n, ‖w n‖ ≤ M * (ε n * Real.exp M)) : Tendsto w atTop (𝓝 0) := by
  apply tendsto_zero_iff_norm_tendsto_zero.mpr
  refine squeeze_zero (fun _ => norm_nonneg _) h ?_
  simpa only [zero_mul,mul_zero] using (he.mul_const (Real.exp M)).const_mul M

private theorem cancel {w v : ℕ → ℂ} {u : ℂ} (ht : Tendsto w atTop (𝓝 u))
    (he : Tendsto (fun n => w n - v n) atTop (𝓝 0)) : Tendsto v atTop (𝓝 u) := by
  simpa only [sub_sub_cancel,sub_zero] using! ht.sub he

theorem consistent (h : Consistency t f g) : Approximates κ f g a := by
  have westE (b i) : Tendsto (fun n =>
      trialPlus (t n) i b - plusLeft κ (a n).x (a n).P (a n).Q i b) atTop (𝓝 0) := by
    simp only [trialPlus,plusLeft,Matrix.add_apply,add_sub_add_left_eq_sub]
    exact small h.error fun n => moment_left (t n) (r := (a n).x) (by simp) i b
  have westF (b i) : Tendsto (fun n =>
      trialMinus (t n) i b - minusLeft κ (a n).x (a n).P (a n).Q i b) atTop (𝓝 0) := by
    simp only [trialMinus,minusLeft,Matrix.neg_apply,neg_sub_neg]
    exact small h.error fun n => by
      rw [norm_sub_rev]; exact moment_left (t n) (r := -(a n).x) (by simp) i b
  have eastE (b i) : Tendsto (fun n =>
      dualMinus (t n) b i - minusRight κ (a n).x (a n).P (a n).Q b i) atTop (𝓝 0) := by
    simp only [dualMinus,minusRight,Matrix.add_apply,add_sub_add_left_eq_sub]
    exact small h.error fun n => moment_right (t n) (r := (a n).x) (by simp) b i
  have eastF (b i) : Tendsto (fun n =>
      dualPlus (t n) b i - plusRight κ (a n).x (a n).P (a n).Q b i) atTop (𝓝 0) := by
    simp only [dualPlus,plusRight,Matrix.neg_apply,neg_sub_neg]
    exact small h.error fun n => by
      rw [norm_sub_rev]; exact moment_right (t n) (r := -(a n).x) (by simp) b i
  constructor
  · intro b i
    refine cancel (h.left b i) ?_
    have e := (westE b i).add (westF b i)
    rw [add_zero] at e
    apply e.congr'
    filter_upwards with n
    simp only [lval]
    ring
  · intro b i
    refine cancel (h.leftD b i) ?_
    have e := ((westE b i).sub (westF b i)).const_mul (κ i)
    rw [sub_zero,mul_zero] at e
    apply e.congr'
    filter_upwards with n
    simp only [lslope]
    ring
  · intro b i
    refine cancel (h.right b i) ?_
    have e := ((eastE b i).add (eastF b i)).const_mul (κ b / κ i)
    rw [add_zero,mul_zero] at e
    apply e.congr'
    filter_upwards with n
    simp only [rval]
    ring
  · intro b i
    refine cancel (h.rightD b i) ?_
    have e := ((eastF b i).sub (eastE b i)).const_mul (κ b)
    rw [sub_zero,mul_zero] at e
    apply e.congr'
    filter_upwards with n
    simp only [rslope]
    ring

theorem consistent_limit (hk : ∀ c, 0 < (κ c).re) (h : Consistency t f g) :
    Tendsto (fun n => sampled κ (a n)) atTop
      (𝓝 ((Toda.Jost.table f g 0).det / (Toda.Jost.free κ (Equiv.refl C)).det)) :=
  limit_ratio hk (consistent t h)

end Toda.Pais
