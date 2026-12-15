module

public import TodaHeat.GaussVerticalBase
public import TodaHeat.Resolvent
public import TodaProof.WeakUnique

/-! Sharp real resolvent bound for the unshifted scalar Laplacian
and identification with the weak equation on the line. -/
@[expose] public section
noncomputable section
namespace Toda.Generation
open Filter MeasureTheory Toda.Domain Toda.WeakDomain Toda.Modal
open Toda.FreeMode (H)

variable {s : ℝ} {R : H →L[ℂ] H} {h : ℕ} [NeZero h]

def Solves (s : ℝ) (R : H →L[ℂ] H) : Prop :=
  ∀ f : H, ∃ u v w : ℝ → ℂ, H2 u v w ∧ R f =ᵐ[volume] u ∧
    ∀ᵐ x, w x = (s:ℂ) * u x - f x

theorem scalar_resolvent (hs : 0 < s) :
    ∃ R : H →L[ℂ] H, Solves s R ∧ ‖R‖ ≤ s⁻¹ := by
  have r := Real.sqrt_pos.mpr hs
  have k : 0 < (Real.sqrt s : ℂ).re := r
  obtain ⟨R,g,d⟩ := Kernel11.solve k
  refine ⟨R,fun f => ?_,?_⟩
  · simpa only [← Complex.ofReal_pow,Real.sq_sqrt hs.le] using d f
  refine R.opNorm_le_bound (by positivity) fun f => ?_
  have b := Schur.estimate (Heat.kernel_mass k) _ _ (g f)
  rwa [Complex.norm_real,Real.norm_of_nonneg r.le,Complex.ofReal_re,← sq,
    Real.sq_sqrt hs.le,one_div] at b

theorem zero_free (h : ℕ) [NeZero h] :
    (0 : Heat.Potential h) = (fun _ i j => Physical.free h 0 i j) := by
  funext x i j
  simp [Physical.free_entry]

theorem Solves.graph (r : Solves s R) (u f : State (ZMod h)) :
    Graph 0 (-(s:ℂ)) u f ↔ (fun i => R (f i)) = u := by
  have a : Graph 0 (-(s:ℂ)) (fun i => R (f i)) f := by
    choose x y z d p q using fun i => r (f i)
    refine ⟨x,y,z,d,p,fun i => ?_⟩
    simpa only [applyV,Pi.zero_apply,zero_mul,Finset.sum_const_zero,neg_mul,zero_sub,neg_neg]
      using q i
  refine ⟨fun b => ?_,fun e => e ▸ a⟩
  have t := FreeMode.diff a b
  rw [zero_free h] at t
  exact sub_eq_zero.mp (FreeMode.free_unique t)

theorem Solves.injective (r : Solves s R) : Function.Injective R := by
  intro f g e
  let u : State (ZMod 1) := fun _ => R f
  have p := (r.graph u (fun _ => f)).mpr rfl
  have q := (r.graph u (fun _ => g)).mpr (funext fun _ => e.symm)
  exact congrFun (graph_unique p q) 0

end Toda.Generation
