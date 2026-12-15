module

public import TodaWell.Plane
public import TodaSchatten.Result

@[expose] public section
noncomputable section
namespace Toda.Well
open Filter Topology Complex MeasureTheory Set

variable {a c t M : ℝ} {z b : ℂ}

open Toda.Heat (WaveL2 Potential)
open Toda.Domain (H2 Weak applyV)
open Toda.Modal (plane)
open Toda.Generation (relation CZero)

def pair {F : Type} [Neg F] (f : F) (j : ZMod 2) : F := if j = 0 then f else -f

theorem second_eq (u : plane 2) : u.val 1 = -u.val 0 := by
  have t : ∑ j, u.val j = 0 := u.property
  rw [two_sum,add_comm] at t
  exact eq_neg_of_add_eq_zero_left t

def coordinate : plane 2 ≃L[ℂ] WaveL2 where
  toFun u := u.val 0
  invFun f := ⟨pair f,by
    change ∑ j, pair f j = 0
    rw [two_sum]
    simp [pair]⟩
  map_add' _ _ := rfl
  map_smul' _ _ := rfl
  left_inv u := by
    apply Subtype.ext
    funext i
    change pair (u.val 0) i = u.val i
    rcases two_cases i with rfl|rfl <;> simp [pair,second_eq]
  right_inv _ := by simp [pair]
  continuous_toFun := (continuous_apply _).comp continuous_subtype_val
  continuous_invFun := by
    apply Continuous.subtype_mk
    refine continuous_pi fun i => ?_
    rcases two_cases i with rfl|rfl <;> simp [pair] <;> fun_prop

def scalarGraph (V : ℝ → ℝ) (u r : WaveL2) : Prop :=
  ∃ f g h : ℝ → ℂ, H2 f g h ∧ u =ᵐ[volume] f ∧
    ∀ᵐ x, h x = ↑(V x) * f x - r x

def Acts (W : Potential 2) (V : ℝ → ℝ) :=
  ∀ (f : ZMod 2 → ℝ → ℂ) (x : ℝ), f 1 x = -f 0 x → ∀ i, applyV W f i x = ↑(V x) * f i x

theorem neg_regular {f g h : ℝ → ℂ} (p : H2 f g h) : H2 (-f) (-g) (-h) := by
  have r {u v : ℝ → ℂ} (d : Weak u v) : Weak (-u) (-v) := by
    intro φ c k
    simp only [Pi.neg_apply,neg_mul,integral_neg,d φ c k]
  exact ⟨p.zero.neg,p.first.neg,p.second.neg,r p.weak_first,r p.weak_second⟩

variable {W : Potential 2} {V : ℝ → ℝ}

theorem reduce_graph (p : Acts W V) (u r : WaveL2) :
    relation W (coordinate.symm u) (coordinate.symm r) ↔ scalarGraph V u r := by
  change Toda.WeakDomain.Graph W 0 (pair u) (pair r) ↔ _
  constructor
  · rintro ⟨f,g,h,d,e,j⟩
    have e₀ : u =ᵐ[volume] f 0 := e 0
    have e₁ : -u =ᵐ[volume] f 1 := by simpa [pair] using e 1
    refine ⟨f 0,g 0,h 0,d 0,e₀,?_⟩
    filter_upwards [e₀,e₁,j 0,Lp.coeFn_neg u] with x l m n k
    have s : f 1 x = -f 0 x := by rw [← m,k]; exact congrArg Neg.neg l
    rw [n,p f x s,zero_mul,sub_zero]
    rfl
  · rintro ⟨f,g,h,d,e,j⟩
    refine ⟨pair f,pair g,pair h,?_,?_,?_⟩
    · intro i
      rcases two_cases i with rfl|rfl
      · exact d
      · simpa [pair] using neg_regular d
    · intro i
      rcases two_cases i with rfl|rfl
      · exact e
      · filter_upwards [e,Lp.coeFn_neg u] with x l k
        simpa only [pair,ite_eq_right one_ne_zero,Pi.neg_apply] using k.trans (congrArg Neg.neg l)
    · intro i
      filter_upwards [j,Lp.coeFn_neg r] with x l k
      rw [p (pair f) x (by simp [pair]),zero_mul,sub_zero]
      rcases two_cases i with rfl|rfl
      · exact l
      · simp only [pair,ite_eq_right one_ne_zero,Pi.neg_apply,k,l]
        ring

theorem scalar_flow {U : ℝ → Heat.Op 2} (p : Acts W V) (u : Heat.Evolution W U) :
    CZero (scalarGraph V) (fun t => coordinate.conjContinuousAlgEquiv (U t)) := by
  have v : CZero (relation W) U := ⟨u.zero,u.law,u.strong,u.graph⟩
  have e : (fun x y => relation W (coordinate.symm x) (coordinate.symm y)) = scalarGraph V :=
    funext fun x => funext fun y => propext (reduce_graph p x y)
  rw [← e]
  exact Schatten.change_space coordinate v

end Toda.Well
