module

public import TodaContinuum.GreenColumns
public import TodaContinuum.GreenBeamODE
public import TodaFluctuation.JostFactor

/-! The integral solution gives genuine Jost frames for a continuous
compactly supported symmetric rank-one perturbation. -/
@[expose] public section
noncomputable section
namespace Toda.Green
open Complex Set MeasureTheory Filter Topology Toda.Wronskian
variable {A : ℝ} {C : Type*} [DecidableEq C] {κ : C → ℂ} {P Y Z : C → ℝ → ℂ}

def potential (d : C → ℂ) (P : C → ℝ → ℂ) (t : ℝ) (i j : C) :=
  (if i = j then d i else 0) + P i t * P j t

def axes (C : Type*) [DecidableEq C] (b i : C) : ℂ := if b = i then 1 else 0

theorem west_head (A : ℝ) (κ : C → ℂ) (P Y : C → ℝ → ℂ) :
    Jost.Incoming (westWave A κ P Y) κ (axes C) := by
  intro b i
  apply tendsto_const_nhds.congr'
  filter_upwards [eventually_lt_atBot (-A)] with t ht
  by_cases e : i = b
  · subst i
    simp [westWave,beam,lp,lm,front_free ht,axes,neg_mul,exp_neg]
  simp [westWave,beam,lp,lm,front_free ht,axes,e,Ne.symm e]

theorem east_head (A : ℝ) (κ : C → ℂ) (P Z : C → ℝ → ℂ) (h : ∀ i, κ i ≠ 0) :
    Jost.Outgoing (eastWave A κ P Z) κ (axes C) := by
  intro b i
  apply tendsto_const_nhds.congr'
  filter_upwards [eventually_gt_atTop A] with t ht
  by_cases e : b = i
  · subst b
    simp [eastWave,beam,rm,rp,back_free ht,axes,div_self (h i),neg_mul,exp_neg]
  simp [eastWave,beam,rm,rp,back_free ht,axes,Matrix.one_apply,e]

variable [Fintype C]
theorem action_eq (d : C → ℂ) (P : C → ℝ → ℂ) (f : Wave C) (i : C) (t : ℝ) :
    action (potential d P) f i t = d i * f.f i t + P i t * ∑ j, P j t * f.f j t := by
  simp [action,potential,add_mul,ite_mul,Finset.sum_add_distrib,Finset.mul_sum,mul_assoc]

theorem frame {d : C → ℂ} {w : ℂ} (p : Bump A P) (k : ∀ i, κ i ≠ 0)
    (disp : ∀ i, κ i ^ 2 = d i - w) (v : Volterra κ P P (box A) A Y Z) :
    Jost.Frame (potential d P) w κ (axes C) (westWave A κ P Y) (eastWave A κ P Z) := by
  refine ⟨fun b => ⟨fun i t => (west_ode p v.y k b i t).1,?_⟩,
    fun b => ⟨fun i t => (east_ode p v.z k b i t).1,?_⟩,west_head _ _ _ _,east_head _ _ _ _ k⟩
  · intro i t
    refine (west_ode p v.y k b i t).2.congr_deriv ?_
    rw [action_eq,disp]
    by_cases h : t ∈ Icc (-A) A
    · rw [west_col p v b h]
      ring
    rw [p.off i t h]
    ring
  · intro i t
    refine (east_ode p v.z k b i t).2.congr_deriv ?_
    rw [action_eq,disp]
    by_cases h : t ∈ Icc (-A) A
    · rw [east_col p v k b h]
      ring
    rw [p.off i t h]
    ring

end Toda.Green
