module

public import TodaNet.Seed
public import TodaContinuum.Limit
public import TodaContinuum.Channel

/-! An incoming solution with a nonzero growing coefficient has no
square-integrable head. Its right channel can differ from its left one. -/
@[expose] public section
noncomputable section
namespace Toda.Net
open Filter Topology MeasureTheory Complex Toda.Domain Toda.Spectrum Toda.Regular
open Toda.Cyclic (single channel)
open Toda.Classical (particleMass particle_positive)
open Toda.CyclicLimit (Particle sheet)
open Toda.SimpleNet (Seed)
variable {h : ℕ} [NeZero h] {m : ℝ} {a b c : ZMod h} {ξ z : ℂ}

theorem left_square {k e : ℂ} {u : ℝ → ℂ} (p : 0 < k.re) (cu : Continuous u)
    (ht : Tendsto (fun x : ℝ => exp (-k*x) * u x) atBot (𝓝 e)) : MemLp u 2 leftMeasure := by
  let f (x : ℝ) := exp (-k*x) * u x
  have cf : Continuous f := by unfold f; fun_prop
  obtain ⟨x,hx⟩ := eventually_atBot.mp (ht.norm.eventually
    (gt_mem_nhds (show ‖e‖ < ‖e‖ + 1 by linarith)))
  obtain ⟨M,hM⟩ := (isCompact_Icc (a := x) (b := 0)).exists_bound_of_continuousOn cf.continuousOn
  have bd (y : ℝ) (hy : y ≤ 0) : ‖f y‖ ≤ max (‖e‖ + 1) M := by
    rcases le_total y x with h|h
    · exact le_max_of_le_left (le_of_lt (hx y h))
    exact le_max_of_le_right (hM y ⟨h,hy⟩)
  obtain ⟨F,_,l⟩ := HalfPlane.left (z := 0) (k := fun _ => k) analyticAt_const p cf bd
  apply (Lp.memLp (F 0)).ae_eq
  filter_upwards [l.self_of_nhds] with y hy
  rw [hy]
  change exp (k*y) * (exp (-k*y) * u y) = u y
  rw [← mul_assoc,← exp_add,neg_mul,add_neg_cancel,exp_zero,one_mul]

def lifted (m : ℝ) (a : ZMod h) (ξ z : ℂ) (x : ℝ) (i j : ZMod h) :=
  matrix m a ξ x i j + z / h

theorem lift_op {u : FieldVec (ZMod h)} (s : ∀ x, ∑ j, u j x = 0) :
    op (lifted m a ξ z) z u = op (matrix m a ξ) z u := by
  funext i x
  simp only [op,applyV,lifted,add_mul,Finset.sum_add_distrib,← Finset.mul_sum,s,mul_zero,add_zero]

theorem direct {u : FieldVec (ZMod h)} {D : ℂ}
    (d : D ≠ 0) (p : 0 < (rate m b z).re)
    (sm : u ∈ twice (ZMod h)) (s : ∀ x, ∑ j, u j x = 0) (sol : op (matrix m a ξ) z u = 0)
    (l : ∀ j, Tendsto (direction (rate m b z) u j) atBot (𝓝 (channel b j)))
    (r : ∀ j, Tendsto (direction (rate m c z) u j) atTop (𝓝 (D * channel c j))) :
    Nonempty (Seed (lifted m a ξ z) z 0 (rate m b z) (rate m c z) (channel b) (channel c)) := by
  have ll : u ∈ square (ZMod h) leftMeasure :=
    fun j => left_square p (sm j).1.continuous (l j)
  refine ⟨⟨u,u,by decide,sm,ll,(lift_op s).trans sol,sm,ll,fun _ => rfl,by simp,l,
    D⁻¹ • u,D,d,?_,?_⟩⟩
  · intro i
    simp only [Pi.smul_apply,smul_eq_mul,mul_inv_cancel_left₀ d,sub_self]
    exact MemLp.zero
  · intro i
    have g := (r i).const_mul D⁻¹
    rw [inv_mul_cancel_left₀ d] at g
    apply g.congr'
    filter_upwards with x
    simp only [direction,Pi.smul_apply,smul_eq_mul,mul_left_comm]

end Toda.Net
