import ModeReconstruction
import TimeLimit
open Filter Topology Toda.NN Toda.Transfer Toda.OS
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine

variable {L : ℝ} {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]

theorem countable_tests (R : Type) [Fintype R] [DecidableEq R] :
    ∃ v : ℕ × ℕ → H R, ∀ x : H R, ∃ d : ℕ → ℕ × ℕ, Tendsto (v ∘ d) atTop (𝓝 x) := by
  have hs (W : ℕ) : TopologicalSpace.SeparableSpace (States W R) := by
    have := slice_countable (rowLaw W R)
    infer_instance
  let v := fun i : ℕ × ℕ => inj i.1 R (TopologicalSpace.denseSeq (States i.1 R) i.2)
  refine ⟨v,fun x => ?_⟩
  have he (n : ℕ) : ∃ j, dist x (v j) < dt n := by
    have hp := half_pos (dt_pos n)
    obtain ⟨W,y,hy⟩ := dense_levels x hp
    obtain ⟨_,⟨k,rfl⟩,hk⟩ := Metric.mem_closure_iff.mp
      (TopologicalSpace.denseRange_denseSeq (States W R) y) _ hp
    have hd : dist (inj W R y) (v (W,k)) < dt n / 2 :=
      ((inclusion W R).isometry.dist_eq _ _).trans_lt hk
    exact ⟨(W,k),(dist_triangle x _ _).trans_lt ((add_lt_add hy hd).trans_eq (add_halves _))⟩
  choose d hd using he
  have h0 : Tendsto dt atTop (𝓝 0) := tendsto_one_div_add_atTop_nhds_zero_nat
  exact ⟨d,tendsto_const_nhds.congr_dist (squeeze_zero (fun _ => dist_nonneg)
    (fun n => (hd n).le) h0)⟩

namespace Schedule

variable (b : Schedule L)

def restrict (f : ℕ → ℕ) (hf : Tendsto f atTop atTop) : Schedule L where
  t := b.t ∘ f
  w := b.w ∘ f
  grow := b.grow.comp hf
  length := b.length
  space i := b.space (f i)

set_option maxHeartbeats 800000 in
theorem tight (g : GasData J R 0) (hq : ∀ j, ‖g.charge j‖^2 < 4*Real.pi) :
    TightRows ((b.rows R).step g) b.t := by
  let a := b.rows R
  refine ⟨b.grow,a.transfer_zero g hq (b.free_zero R),?_,?_⟩
  · obtain ⟨C,_,hC⟩ := stable_steps (fun i => dt_pos (a.T i)) a.period a.space
      a.small a.length g hq
    refine ⟨C,fun i k => ?_⟩
    by_cases hk : k = 0
    · simp [hk]
    exact (congrArg norm (lifted_power (a.left i) (normalizedStep (a.m i) g)
      (Nat.pos_of_ne_zero hk))).le.trans ((lifted_norm (a.he i) (a.hp i) _).trans (hC i k))
  · intro f k t hf hk ht hl
    have he : (fun j => (b.rows R).step g (f j)^k j) =
        liftSteps (fun j => a.e (f j)) (fun j => a.p (f j))
          (fun j => normalizedStep (a.m (f j)) g) k := by
      funext j
      exact lifted_power (a.left (f j)) _ (hk j)
    rw [he]
    refine wick_collective (W := a.W ∘ f) (T := a.T ∘ f)
      (fun j => dt_pos (a.T (f j))) (fun j => a.period (f j)) (fun j => a.space (f j))
      (a.small.comp hf) a.length g hq (fun j => a.he (f j)) (fun j => a.hp (f j)) ?_ hk ht hl
    intro s M h₁ h₂
    obtain ⟨K,hK,h⟩ := b.free_compact R s M h₁ h₂
    exact ⟨K,hK,hf.eventually h⟩

theorem extract (g : GasData J R 0) (hq : ∀ j, ‖g.charge j‖^2 < 4*Real.pi) :
    ∃ (f : ℕ → ℕ) (hf : StrictMono f) (U : ℝ → H R →L[ℂ] H R),
      U 0 = 1 ∧ ((b.restrict f hf.tendsto_atTop).rows R).elements g U := by
  obtain ⟨v,hv⟩ := countable_tests R
  obtain ⟨f,hf,U,h0,h⟩ := (b.tight g hq).extract v hv
  refine ⟨f,hf,U,h0,fun a k t ha hk ht hl x y => ?_⟩
  exact tendsto_const_nhds.inner (h t ht x a k ha hk hl)

end Schedule
end Toda.Cylinder.Sine
