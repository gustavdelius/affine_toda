import DiscOrders
import SubsequenceToda
open Filter Topology Toda.NN Toda.Cylinder Toda.Transfer
set_option autoImplicit false
noncomputable section
namespace Toda.OS.Refinement
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L : ℝ} {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]
  {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  (b : Refinement L R H) (g : GasData J R 0)

def probe (t : ℝ) (x y : H) (i : ℕ) (z : ℂ) : ℂ :=
  inner ℂ y (lifted (b.e i) (b.p i)
    (discStep (b.m i) (enlarge g (by norm_num : (0:ℝ) ≤ 2)) z ^ sample b.T t i) x)

theorem probe_diff (t : ℝ) (x y : H) (i : ℕ) : Differentiable ℂ (b.probe g t x y i) := by
  let G := enlarge g (by norm_num : (0:ℝ) ≤ 2)
  have hd := family_diff (ν := rowLaw (b.W i) R) (freeScale (b.m i) R)
    (halfPotential (b.m i) G) (sample b.T t i)
  exact (innerSL ℂ y).differentiable.comp ((b.e i).differentiable.comp
    (hd.clm_apply (differentiable_const (b.p i x))))

theorem probe_value (t : ℝ) (x y : H) (i : ℕ) :
    b.probe g t x y i (2:ℂ)⁻¹ = inner ℂ y ((b.step g i ^ sample b.T t i) x) := by
  have he := disc_rescale (b.m i) g (by norm_num : (0:ℝ) < 2)
  rw [Complex.ofReal_ofNat] at he
  rw [probe,he]
  exact congrArg (fun A : H →L[ℂ] H => inner ℂ y (A x))
    (lifted_power (b.left i) (normalizedStep (b.m i) g) (show 0 < sample b.T t i from Nat.succ_pos _)).symm

theorem probe_bound (hq : ∀ j, ‖g.charge j‖^2 < 4*Real.pi)
    {t : ℝ} (ht : 0 < t) (x y : H) :
    ∃ M : ℝ, ∀ᶠ i in atTop, ∀ z : ℂ, ‖z‖ ≤ 1 → ‖b.probe g t x y i z‖ ≤ M := by
  let G := enlarge g (by norm_num : (0:ℝ) ≤ 2)
  obtain ⟨C,hC,hb⟩ := stable_steps (fun i => dt_pos (b.T i)) b.period b.space b.small
    b.length (balancedGas G) (split_small G hq)
  refine ⟨‖y‖ * (Real.exp (C * (t+1)) * ‖x‖),?_⟩
  filter_upwards [(sample_time b.grow ht).eventually (gt_mem_nhds
    (lt_add_one t))] with i hi z hz
  let A := discStep (b.m i) G z ^ sample b.T t i
  let B := lifted (b.e i) (b.p i) A
  refine (norm_inner_le_norm y (B x)).trans (mul_le_mul_of_nonneg_left
    ((B.le_opNorm x).trans (mul_le_mul_of_nonneg_right ?_ (norm_nonneg _))) (norm_nonneg _))
  exact (lifted_norm (b.he i) (b.hp i) A).trans ((disc_power (b.m i) G C (hb i) _ z hz).trans
    (Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_left (le_of_lt hi) hC)))

theorem probe_limit (hq : ∀ j, ‖g.charge j‖^2 < 4*Real.pi)
    {t : ℝ} (ht : 0 < t) (x y : H)
    (hc : ∀ n, ∃ c, Tendsto (fun i => halfTerm (b.probe g t x y i) n) atTop (𝓝 c)) :
    ∃ v, Tendsto (fun i => inner ℂ y ((b.step g i ^ sample b.T t i) x)) atTop (𝓝 v) := by
  obtain ⟨M,hb⟩ := b.probe_bound g hq ht x y
  obtain ⟨v,hv⟩ := half_limit (b.probe_diff g t x y) hb hc
  exact ⟨v,hv.congr' (Eventually.of_forall (b.probe_value g t x y))⟩

end Toda.OS.Refinement
