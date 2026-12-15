import OccupationEnergy
import StrongModes
open Filter Topology MeasureTheory Real Toda.Transfer Toda.OS Toda.NN Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩

variable {L : ℝ} {W : ℕ} {R : Type} [Fintype R] [DecidableEq R]

structure Schedule (L : ℝ) where
  t : ℕ → ℕ
  w : ℕ → ℕ
  grow : Tendsto t atTop atTop
  length : 0 < L
  space : ∀ i, ((w i:ℝ)+2) * dt (t i) = L

namespace Schedule
variable (b : Schedule L)

def rows (R : Type) [Fintype R] [DecidableEq R] : Refinement L R (H R) where
  T := b.t
  W := b.w
  grow := b.grow
  length := b.length
  space := b.space
  e i := inj (b.w i) R
  p i := proj (b.w i) R
  he _ := inj_norm _ _
  hp _ := proj_norm _ _
  left _ := Sine.left

theorem wide (W : ℕ) : ∀ᶠ i in atTop, W ≤ b.w i := by
  have h := (b.rows Unit).small.const_mul ((W:ℝ)+2)
  rw [mul_zero] at h
  filter_upwards [h.eventually (gt_mem_nhds b.length)] with i hi
  by_contra! hn
  have hl : (b.w i:ℝ) ≤ W := by exact_mod_cast hn.le
  have he := mul_le_mul_of_nonneg_right (add_le_add_left hl 2) (dt_pos (b.t i)).le
  change ((W:ℝ)+2) * dt (b.t i) < L at hi
  linarith [b.space i]

theorem zero_fixed {f k : ℕ → ℕ} (hf : Tendsto f atTop atTop)
    (hk : Tendsto (fun j => (k j:ℝ)*dt (b.t (f j))) atTop (𝓝 0))
    (x : States W R) :
    Tendsto (fun j => ((b.rows R).base (f j) ^ k j) (inj W R x)) atTop (𝓝 (inj W R x)) := by
  let m := fun j => (b.rows R).m (f j)
  let v := inj W R x
  let y := fun j => ((b.rows R).base (f j) ^ k j) v
  have hw : ∀ᶠ j in atTop, W ≤ (m j).W := hf.eventually (b.wide W)
  change Tendsto y atTop (𝓝 v)
  apply tendsto_subtype_rng.mpr
  apply strong_modes
  · intro i
    by_cases hi : i ∈ Set.range (tag W R)
    · obtain ⟨n,rfl⟩ := hi
      let A := cost 1 L R + π / L * energyN n
      have ht : Tendsto (fun j => exp (-(k j * (m j).a * A))) atTop (𝓝 1) := by
        simpa only [zero_mul,neg_zero,exp_zero] using! (Real.continuous_exp.tendsto _).comp (hk.mul_const A).neg
      have hl : Tendsto (fun j => (1-exp (-(k j * (m j).a * A))) * ‖v.val (tag W R n)‖)
          atTop (𝓝 0) := by simpa using (ht.const_sub 1).mul_const ‖v.val (tag W R n)‖
      rw [tendsto_iff_norm_sub_tendsto_zero]
      refine squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _) ?_ hl
      filter_upwards [hw] with j hj
      obtain ⟨t,_,hu,he,hd⟩ := lifted_coord (m j) (k j) hj x (tag W R n)
      change ‖((lift (m j) R ^ k j) (inj W R x)).val _ - (inj W R x).val _‖ ≤ _
      rw [he,← sub_one_mul,norm_mul,← Complex.ofReal_one,← Complex.ofReal_sub,
        Complex.norm_real,Real.norm_eq_abs,abs_of_nonpos (sub_nonpos.mpr hu),neg_sub]
      exact mul_le_mul_of_nonneg_right (sub_le_sub_left (hd n rfl) 1) (norm_nonneg _)
    · apply tendsto_const_nhds.congr'
      filter_upwards [hw] with j hj
      obtain ⟨t,_,_,he,_⟩ := lifted_coord (m j) (k j) hj x i
      have hv : (inj W R x).val i = 0 := (model W R).outside hi x
      exact (show (inj W R x).val i = ((lift (m j) R ^ k j) (inj W R x)).val i by
        rw [he,hv,mul_zero])
  · filter_upwards [hw] with j hj i
    obtain ⟨t,ht,hu,he,_⟩ := lifted_coord (m j) (k j) hj x i
    change ‖((lift (m j) R ^ k j) (inj W R x)).val i - (inj W R x).val i‖ ≤ _
    rw [he,← sub_one_mul,norm_mul,← Complex.ofReal_one,← Complex.ofReal_sub,
      Complex.norm_real,Real.norm_eq_abs,abs_of_nonpos (sub_nonpos.mpr hu)]
    exact mul_le_of_le_one_left (norm_nonneg _) (by linarith)

theorem free_zero (R : Type) [Fintype R] [DecidableEq R] :
    FreeZero (b.rows R).base b.t := by
  intro f k x v hf hk hx
  refine dense_contractions (A := fun j => (b.rows R).base (f j) ^ k j)
    (fun j => lift_contraction ((b.rows R).m (f j)) R (k j)) hx ?_
  intro ε hε
  obtain ⟨W,y,hy⟩ := dense_levels v hε
  exact ⟨_,hy,b.zero_fixed hf hk y⟩

end Schedule
end Toda.Cylinder.Sine
