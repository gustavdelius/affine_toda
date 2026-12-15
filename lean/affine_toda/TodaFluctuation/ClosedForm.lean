module

public import TodaFluctuation.BridgePair
public import TodaFluctuation.Matrix
public import TodaFluctuation.CyclicField
public import TodaFluctuation.CyclicTail
public import TodaFluctuation.JostSpan

/-! Explicit closed-channel solutions on the paired background.
Keep the two probe factors distinct except in the last channel. -/
@[expose] public section
noncomputable section
namespace Toda.Pair
open Complex ZMod AddChar Filter Topology
open Toda.Classical (wave particleMass pulse angle phase_ne)
open Toda.Probe Toda.Hirota Toda.Folded
open Toda.Cyclic (correction)
variable {n a : ℕ} [NeZero (2*n)] {m k : ℝ} {ξ : ℂ}

theorem weighted (ha : 0 < a) (h : a < n) (ξ : ℂ) (m : ℝ) (w : Bool → ℂ)
    (j : ZMod (2*n)) (x : ℝ) :
    (∑ s, static m (pair (a:ZMod (2*n))) (fun _ => ξ) w j x s) =
    let E := R (mass m n a) x
    1 + ((wave a j*w false + wave (-(a:ZMod (2*n))) j*w true)*exp ξ)*E +
      (D n a ξ*w false*w true)*E^2 := by
  have u : (Finset.univ : Finset (Finset Bool)) = {∅,{false},{true},{false,true}} := by decide
  have ww : wave (-(a:ZMod (2*n))) j = (wave a j)⁻¹ := by simp [wave, neg_mul, map_neg_eq_inv]
  have ne : wave a j ≠ 0 := phase_ne _
  rw [u, Finset.sum_insert (by decide), Finset.sum_insert (by decide),
    Finset.sum_insert (by decide), Finset.sum_singleton]
  simp [static, interactions, Finset.prod_filter, pair, pulse, pair_coeff _ (nat_ne ha h.le),
    Toda.Classical.conjugate_mass, ww, exp_add, show ¬ true < false by decide, D, R,
    physical h.le, particle h.le]
  field_simp
  ring

theorem leading (hm : 0 < m) (ha : 0 < a) (h : a < n)
    (A B F c d : ℂ) (k : ℝ) :
    Tendsto (fun x : ℝ => exp (-(k:ℂ)*x) * correction (mass m n a) k A B F c d x) atBot
      (𝓝 A) := by
  let μ := mass m n a
  have u := R_left (positive ha h.le hm)
  have t := ((tendsto_const_nhds (x := A) |>.add (u.const_mul B)).add
    ((u.pow 2).const_mul F)).div (tau_left (positive ha h.le hm) c d) one_ne_zero
  have e (x : ℝ) : exp (-(k:ℂ)*x) * correction μ k A B F c d x =
      (A+B*R μ x+F*R μ x^2) / tau c d μ x := by
    rw [correction, ← mul_div_assoc, ← mul_assoc, R, ← exp_add, neg_mul, neg_add_cancel, exp_zero, one_mul]
  change Tendsto (fun x : ℝ => exp (-(k:ℂ)*x) * correction μ k A B F c d x) atBot (𝓝 A)
  simp_rw [e]
  simpa only [mul_zero, add_zero, zero_pow (by decide : 2 ≠ 0), div_one] using! t

def column {h : ℕ} (v : Profile h) : Wronskian.Wave (ZMod h) :=
  ⟨reconstruct v,fun j => deriv (reconstruct v j)⟩

theorem column_solves {h : ℕ} [NeZero h] {T v : Profile h} {z : ℂ}
    (inp : modeEq m z T v ∧ ∀ j, Smooth (v j)) :
    Wronskian.Solves (V m T) z (column v) := by
  have sm i := smooth_sub (inp.2 i) (inp.2 (i-1))
  constructor
  · exact fun i x => ((sm i).1 x).hasDerivAt
  · intro i x
    have e := congrFun (congrFun (homogeneous inp) i) x
    exact ((sm i).2 x).hasDerivAt.congr_deriv (sub_eq_zero.mp e).symm

end Toda.Pair
