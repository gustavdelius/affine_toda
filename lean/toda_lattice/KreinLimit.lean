import Blocks
open Filter Topology Toda.Density Toda.Transfer ContinuousLinearMap
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Cutoff
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
variable {R J : Type} [Fintype R] [DecidableEq R] [Fintype J]

def flipRow (b : Cutoff R J H) :=
  parity (even_free (field_pos R 0 b.width).posSemidef)

theorem row_power (b : Cutoff R J H) (k : ℕ) (x y : Slice (rowLaw b.width R)) :
    inner ℂ ((b.step^k) x) (b.flipRow y) = inner ℂ x (b.flipRow ((b.step^k) y)) := by
  have h : ∀ u v, inner ℂ (b.step u) (b.flipRow v) = inner ℂ u (b.flipRow (b.step v)) :=
    (transfer_vacuum b.width b.mesh_pos b.hw
      (z := fun i => b.fugacity i.2) (fun i => b.hz i.2) b.charges).2.1.symmetric
  induction k generalizing y with
  | zero => simp
  | succ k ih =>
    calc
      _ = inner ℂ (b.step ((b.step^k) x)) (b.flipRow y) := by rw [pow_succ']; rfl
      _ = inner ℂ x (b.flipRow ((b.step^k) (b.step y))) := (h _ _).trans (ih _)
      _ = _ := by rw [pow_succ]; rfl

/-- Compatibility of the projection with the two fundamental symmetries. -/
def compatible (b : Cutoff R J H) (S : H →L[ℂ] H) :=
  ∀ x y, inner ℂ (b.embed x) (S y) = inner ℂ x (b.flipRow (b.project y))

theorem block_balance (b : Cutoff R J H) (S : H →L[ℂ] H)
    (hs : ∀ x y, inner ℂ x (S y) = inner ℂ (S x) y) (he : b.compatible S) (x y : H) :
    inner ℂ (b.op x) (S y) = inner ℂ x (S (b.op y)) := by
  have hp (u v : Slice (rowLaw b.width R)) :
      inner ℂ u (b.flipRow v) = inner ℂ (b.flipRow u) v := by
    rw [← adjoint_inner_right]
    exact congrArg (fun T : Slice (rowLaw b.width R) →L[ℂ] Slice (rowLaw b.width R) =>
      inner ℂ u (T v)) (transfer_vacuum b.width b.mesh_pos b.hw
      (z := fun i => b.fugacity i.2) (fun i => b.hz i.2) b.charges).2.1.selfadjoint.symm
  have hh (w : Slice (rowLaw b.width R)) :
      inner ℂ x (S (b.embed w)) = inner ℂ (b.project x) (b.flipRow w) := by
    rw [hs,← inner_conj_symm,he, hp,inner_conj_symm]
  simp only [op,block,smul_apply,comp_apply,map_smul,inner_smul_left,inner_smul_right,
    Complex.conj_ofReal,hh]
  rw [he,row_power]

theorem limit_adjoint [CompleteSpace H] (b : ℕ → Cutoff R J H) (S : H →L[ℂ] H)
    (hs : ∀ x y, inner ℂ x (S y) = inner ℂ (S x) y)
    (hi : Function.Involutive S) (he : ∀ n, (b n).compatible S)
    {T : H →L[ℂ] H} (hl : Tendsto (fun n => (b n).op) atTop (𝓝 T)) :
    adjoint T = S.comp (T.comp S) := by
  have hb (x y : H) : inner ℂ (T x) (S y) = inner ℂ x (S (T y)) := by
    have h (z : H) : Tendsto (fun n => (b n).op z) atTop (𝓝 (T z)) :=
      (show Continuous (fun A : H →L[ℂ] H => A z) by fun_prop).continuousAt.tendsto.comp hl
    exact tendsto_nhds_unique_of_eventuallyEq ((h x).inner tendsto_const_nhds)
      (tendsto_const_nhds.inner (S.continuous.continuousAt.tendsto.comp (h y)))
      (Eventually.of_forall fun n => (b n).block_balance S hs (he n) x y)
  apply ContinuousLinearMap.ext
  intro x
  apply ext_inner_left ℂ
  intro y
  rw [adjoint_inner_right,comp_apply,comp_apply,← hb,hi]

end Toda.Cylinder.Cutoff
