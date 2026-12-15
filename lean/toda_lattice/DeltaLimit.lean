import ImageIdentity
open Filter Topology Real Toda.NN Toda.Transfer Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine.Schedule
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L s X Y : ℝ} (b : Schedule L)

theorem delta_limit (x y : ∀ i, Site (b.t i) (b.w i))
    (hs : Tendsto (fun i => (Nat.dist (x i).1.val (y i).1.val:ℝ) * dt (b.t i)) atTop (𝓝 s))
    (hx : Tendsto (fun i => coord (x i).2 * dt (b.t i)) atTop (𝓝 X))
    (hy : Tendsto (fun i => coord (y i).2 * dt (b.t i)) atTop (𝓝 Y))
    (ht : ∀ᶠ i in atTop, (Nat.dist (x i).1.val (y i).1.val:ℝ) * dt (b.t i) ≤ 1/2) :
    Tendsto (fun i => deltaCov (x i) (y i)) atTop (𝓝 (∑' j, continuumImage L s X Y j)) := by
  refine (b.image_limit hs hx hy (ht.mono fun i hi =>
    ⟨mul_nonneg (Nat.cast_nonneg _) (dt_pos _).le,hi⟩)).congr' ?_
  exact Eventually.of_forall fun i => (delta_image ((b.rows Unit).m i) (x i) (y i)).symm

end Toda.Cylinder.Sine.Schedule
