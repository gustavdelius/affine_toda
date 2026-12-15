import PositiveTimes
import WickCompact
open Filter Topology MeasureTheory Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Transfer
set_option autoImplicit false
noncomputable section
namespace Toda.OS

local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩

/-- One common space. Time is measured in units of the reference period. -/
structure Refinement (L : ℝ) (R H : Type) [Fintype R] [DecidableEq R]
    [NormedAddCommGroup H] [InnerProductSpace ℂ H] where
  T : ℕ → ℕ
  W : ℕ → ℕ
  grow : Tendsto T atTop atTop
  length : 0 < L
  space : ∀ i, ((W i:ℝ)+2) * dt (T i) = L
  e : ∀ i, Slice (rowLaw (W i) R) →L[ℂ] H
  p : ∀ i, H →L[ℂ] Slice (rowLaw (W i) R)
  he : ∀ i, ‖e i‖ ≤ 1
  hp : ∀ i, ‖p i‖ ≤ 1
  left : ∀ i x, p i (e i x) = x

namespace Refinement
variable {L : ℝ} {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]
  {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  (b : Refinement L R H)

theorem period (i : ℕ) : ((b.T i:ℝ)+1)*dt (b.T i) = 1 := by
  rw [dt,one_div,mul_inv_cancel₀ (by positivity)]

theorem small : Tendsto (fun i => dt (b.T i)) atTop (𝓝 0) :=
  tendsto_one_div_add_atTop_nhds_zero_nat.comp b.grow

def m (i : ℕ) : Mesh 1 L := square (dt_pos (b.T i)) (b.period i) (b.space i)

def base (i : ℕ) := lifted (b.e i) (b.p i) (reference (b.m i) R)

def step (g : GasData J R 0) (i : ℕ) := lifted (b.e i) (b.p i) (normalizedStep (b.m i) g)

def cut (g : GasData J R 0) (i : ℕ) : Cutoff R J H :=
  let w : Window 1 L R H := ⟨b.m i,0,b.e i,b.p i,b.left i⟩
  { w.cutoff g with
    scalar := rowScale (b.m i) g
    positive := rowScale_pos _ _ }

theorem step_eq (g : GasData J R 0) (i : ℕ) : b.step g i = (b.cut g i).op := by
  apply ContinuousLinearMap.ext
  intro x
  change b.e i ((rowScale (b.m i) g:ℂ) • rowStep (b.m i) g (b.p i x)) =
    (rowScale (b.m i) g:ℂ) • b.e i ((rowStep (b.m i) g ^ (0+1:ℕ)) (b.p i x))
  rw [pow_one]
  exact (b.e i).map_smul (rowScale (b.m i) g:ℂ) (rowStep (b.m i) g (b.p i x))

theorem radius_eq (g : GasData J R 0) (i : ℕ) :
    (b.cut g i).radius = scaledRadius (b.m i) g := by
  change rowScale (b.m i) g * (spectralRadius ℂ (rowStep (b.m i) g)).toReal ^ (0+1:ℕ) = _
  rw [pow_one]
  rfl

theorem survive [Nontrivial H] (g : GasData J R 0) (hz : FreeZero b.base b.T) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ᶠ i in atTop, δ ≤ (b.cut g i).radius ^ (b.T i + 1) := by
  have h (i k : ℕ) (hk : 0 < k) : ‖b.base i ^ k‖ ≤ ‖reference (b.m i) R‖ ^ k := by
    refine (congrArg norm (lifted_power (b.left i) (reference (b.m i) R) hk)).le.trans ?_
    exact (lifted_norm (b.he i) (b.hp i) (reference (b.m i) R ^ k)).trans (norm_pow_le' _ hk)
  obtain ⟨δ,hδ,hb⟩ := hz.lower b.grow (fun i => norm_nonneg (reference (b.m i) R)) h
  refine ⟨δ,hδ,?_⟩
  filter_upwards [hb] with i hi
  rw [radius_eq]
  exact hi.trans ((free_share_norm (b.m i) R).le.trans (radius_bounds (b.m i) g).1)

theorem transfer_zero (g : GasData J R 0) (hq : ∀ j, ‖g.charge j‖^2 < 4*Real.pi)
    (hz : FreeZero b.base b.T) : FreeZero (b.step g) b.T := by
  apply hz.transfer
  intro f k hf hk
  have h := short_limit (fun i => dt_pos (b.T (f i))) (fun i => b.period (f i))
    (fun i => b.space (f i)) (b.small.comp hf) b.length g hq k hk
  exact squeeze_zero (fun _ => norm_nonneg _) (fun j =>
    lifted_difference (b.he (f j)) (b.hp (f j)) (b.left (f j))
      (normalizedStep (b.m (f j)) g) (reference (b.m (f j)) R) (k j)) h

end Refinement
end Toda.OS
