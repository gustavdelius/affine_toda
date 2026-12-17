import ScaleIntegral

open Set MeasureTheory Real
set_option autoImplicit false
noncomputable section
namespace Toda.Scales

/-- Forest of internal nodes, with a signed exponent at each node. -/
inductive Forest where
  | empty
  | join (left right : Forest)
  | node (e : ℝ) (children : Forest)

namespace Forest
def count : Forest → ℕ
  | .empty => 0
  | .join l r => l.count + r.count
  | .node _ f => f.count + 1

def total : Forest → ℝ
  | .empty => 0
  | .join l r => l.total + r.total
  | .node e f => f.total + e

def admissible : Forest → Prop
  | .empty => True
  | .join l r => l.admissible ∧ r.admissible
  | .node e f => f.admissible ∧ 0 < 2*((f.count:ℝ)+1) - (f.total + e)

def factor : Forest → ℝ
  | .empty => 1
  | .join l r => l.factor * r.factor
  | .node e f => f.factor / gap (2*((f.count:ℝ)+1)) (f.total + e)

def nested (b : ℝ) : Forest → ℝ → ℝ
  | .empty => fun _ => 1
  | .join l r => fun t => nested b l t * nested b r t
  | .node e f => fun t => ∫ x in (0:ℝ)..t, x * (max x b)^(-e) * nested b f x

variable {b : ℝ}

theorem continuous_nested (hb : 0 < b) (f : Forest) : Continuous (nested b f) := by
  induction f with
  | empty => exact continuous_const
  | join l r hl hr => exact hl.mul hr
  | node e f ih =>
    apply intervalIntegral.continuous_primitive
    intro x y
    apply Continuous.intervalIntegrable
    exact (continuous_id.mul ((continuous_id.max continuous_const).rpow_const
      (fun z => Or.inl (ne_of_gt (hb.trans_le (le_max_right z b)))))).mul ih

theorem nested_nonneg (f : Forest) {t : ℝ} (ht : 0 < t) :
    0 ≤ nested b f t := by
  induction f generalizing t with
  | empty => exact zero_le_one
  | join l r hl hr => exact mul_nonneg (hl ht) (hr ht)
  | node e f ih =>
    simp only [nested]
    rw [intervalIntegral.integral_of_le ht.le]
    apply integral_nonneg_of_ae
    filter_upwards [ae_restrict_mem measurableSet_Ioc] with x hx
    have hp : 0 < x := hx.1
    exact mul_nonneg (by positivity) (ih hp)

theorem factor_pos (f : Forest) (h : f.admissible) : 0 < f.factor := by
  induction f with
  | empty => exact one_pos
  | join l r hl hr => exact mul_pos (hl h.1) (hr h.2)
  | node e f ih => exact div_pos (ih h.1) (lt_min h.2 (by positivity))

/-- Signed nested-scale bound. A single reciprocal gap suffices per node. -/
theorem nested_bound (hb : 0 < b) (f : Forest) (h : f.admissible) {t : ℝ} (ht : 0 < t) :
    nested b f t ≤ t ^ (2 * (f.count:ℝ)) * (max t b) ^ (-f.total) * f.factor := by
  induction f generalizing t with
  | empty => simp [nested, count, total, factor]
  | join l r hl hr =>
    have h1 := hl h.1 ht
    have h2 := hr h.2 ht
    refine (mul_le_mul h1 h2 (nested_nonneg (b := b) r ht) ((nested_nonneg (b := b) l ht).trans h1)).trans_eq ?_
    rw [count, total, factor, Nat.cast_add, mul_add, neg_add, rpow_add ht, rpow_add
      (show 0 < max t b by positivity)]
    ring
  | node e f ih =>
    let d := 2*((f.count:ℝ)+1)
    let C := f.total + e
    have hg : 0 < gap d C := lt_min h.2 (by unfold d; positivity)
    have hf := factor_pos f h.1
    have hd : 0 < d := by unfold d; positivity
    have ha : Continuous (fun x : ℝ => (max x b) ^ (-C)) :=
      (continuous_id.max continuous_const).rpow_const
        (fun z => Or.inl (ne_of_gt (hb.trans_le (le_max_right z b))))
    have hp : 0 ≤ d-1 := by unfold d; linarith [Nat.cast_nonneg (α := ℝ) f.count]
    have hi : Continuous (fun x : ℝ => x ^ (d-1) * (max x b) ^ (-C) * f.factor) :=
      ((continuous_id.rpow_const (fun _ => Or.inr hp)).mul ha).mul continuous_const
    calc
      _ ≤ ∫ x in (0:ℝ)..t, x ^ (d-1) * (max x b) ^ (-C) * f.factor := by
        simp only [nested]
        apply intervalIntegral.integral_mono_on_of_le_Ioo ht.le _
          (hi.intervalIntegrable _ _)
        · intro x hx
          have hx' := hx.1
          refine (mul_le_mul_of_nonneg_left (ih h.1 hx') (by positivity :
            0 ≤ x * (max x b) ^ (-e))).trans_eq ?_
          have hm : 0 < max x b := by positivity
          rw [show d-1 = 1 + 2*(f.count:ℝ) by unfold d; ring, rpow_add hx', rpow_one,
            show -C = -f.total + -e by unfold C; ring, rpow_add hm]
          ring
        · apply Continuous.intervalIntegrable
          exact (continuous_id.mul ((continuous_id.max continuous_const).rpow_const
            (fun z => Or.inl (ne_of_gt (hb.trans_le (le_max_right z b)))))).mul (continuous_nested hb f)
      _ ≤ _ := by
        rw [intervalIntegral.integral_mul_const]
        refine (mul_le_mul_of_nonneg_right (single_scale hb ht hg) hf.le).trans_eq ?_
        rw [count, total, factor, Nat.cast_succ]
        unfold C d
        ring

end Forest
end Toda.Scales
