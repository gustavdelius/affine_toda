module

public import TodaFluctuation.FoldBounds
public import TodaFluctuation.FoldSlope
public import TodaFluctuation.Linearize
public import Mathlib.MeasureTheory.Integral.IntegralEqImproper

/-! The bilinear Lagrange identity with a threshold resonance. The
generalized solution is bounded and its derivative tends to zero, so
integration by parts does not need an L² hypothesis on this solution. -/
@[expose] public section
noncomputable section
namespace Toda.Folded
open Filter Topology MeasureTheory Toda.Domain

section Boundary
variable {ι : Type*} [Fintype ι] {V : ℝ → ι → ι → ℂ} {z : ℂ} {f g : FieldVec ι}

def boundary (f g : FieldVec ι) (x : ℝ) :=
  ∑ i, (g i x * deriv (f i) x - deriv (g i) x * f i x)

theorem boundary_deriv (hs : ∀ x i j, V x i j = V x j i)
    (hf : ∀ i, Probe.Smooth (f i)) (hg : ∀ i, Probe.Smooth (g i))
    (eig : op V z f = 0) (assoc : op V z g = f) (x : ℝ) :
    HasDerivAt (boundary f g) (∑ i, f i x * f i x) x := by
  have t := Wronskian.transpose (V := V) hs ⟨g,0⟩ ⟨f,0⟩ x
  change ∑ i, g i x * applyV V f i x = ∑ i, applyV V g i x * f i x at t
  have hw (i : ι) : HasDerivAt
      (fun y => g i y * deriv (f i) y - deriv (g i) y * f i y)
      (g i x * applyV V f i x - applyV V g i x * f i x + f i x * f i x) x := by
    have h := (((hg i).1 x).hasDerivAt.mul ((hf i).2 x).hasDerivAt).sub
      (((hg i).2 x).hasDerivAt.mul ((hf i).1 x).hasDerivAt)
    have e : applyV V f i x - z * f i x - deriv (deriv (f i)) x = 0 :=
      congrFun (congrFun eig i) x
    have a : applyV V g i x - z * g i x - deriv (deriv (g i)) x = f i x :=
      congrFun (congrFun assoc i) x
    convert h using 1
    linear_combination g i x * e - f i x * a
  have d := HasDerivAt.fun_sum (u := Finset.univ) (fun i _ => hw i)
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, t, sub_self, zero_add] at d
  exact d

theorem boundary_limit {l : Filter ℝ} {r : ι → ℂ}
    (h : ∀ i, Tendsto (f i) l (𝓝 0)) (k : ∀ i, Tendsto (g i) l (𝓝 (r i)))
    (dh : ∀ i, Tendsto (deriv (f i)) l (𝓝 0)) (dk : ∀ i, Tendsto (deriv (g i)) l (𝓝 0)) :
    Tendsto (boundary f g) l (𝓝 0) := by
  have lim (i) : Tendsto (fun x => g i x * deriv (f i) x - deriv (g i) x * f i x)
      l (𝓝 0) := by
    simpa only [mul_zero, sub_zero] using! ((k i).mul (dh i)).sub ((dk i).mul (h i))
  simpa only [Finset.sum_const_zero] using!
    tendsto_finsetSum Finset.univ (fun i _ => lim i)

end Boundary

variable {n a : ℕ} [NeZero (2*n)] {ξ : ℂ} {μ : ℝ}

private theorem slope_sub {l : Filter ℝ} (u : ZMod (2*n) → ℝ → ℂ)
    (du : ∀ i, Differentiable ℝ (u i)) (lim : ∀ i, Tendsto (deriv (u i)) l (𝓝 0))
    (j : ZMod (2*n)) :
    Tendsto (deriv (fun x => Toda.Classical.wave n j * u j x -
      Toda.Classical.wave n (j-1) * u (j-1) x)) l (𝓝 0) := by
  have h (i : ZMod (2*n)) (x : ℝ) := (du i x).hasDerivAt.const_mul (Toda.Classical.wave n i)
  have d : deriv (fun x => Toda.Classical.wave n j * u j x -
      Toda.Classical.wave n (j-1) * u (j-1) x) =
      fun x => Toda.Classical.wave n j * deriv (u j) x -
        Toda.Classical.wave n (j-1) * deriv (u (j-1)) x :=
    funext fun x => ((h j x).sub (h (j-1) x)).deriv
  rw [d]
  have e (i) := (lim i).const_mul (Toda.Classical.wave n i)
  simpa only [mul_zero, sub_zero] using! (e j).sub (e (j-1))

theorem orthogonal {V : ℝ → ZMod (2*n) → ZMod (2*n) → ℂ} {z : ℂ}
    (hm : 0 < μ) (hd : D n a ξ ≠ 0) (reg : Regular n a ξ μ)
    (hs : ∀ x i j, V x i j = V x j i)
    (hf : ∀ j : ZMod (2*n), Probe.Smooth (modeHead a ξ μ j))
    (hg : ∀ j : ZMod (2*n), Probe.Smooth (modeTangent a ξ μ j))
    (eig : op V z (modeHead a ξ μ) = 0) (assoc : op V z (modeTangent a ξ μ) = modeHead a ξ μ) :
    ∫ x, ∑ i : ZMod (2*n), modeHead a ξ μ i x * modeHead a ξ μ i x = 0 := by
  let f := modeHead (n := n) a ξ μ
  let g := modeTangent (n := n) a ξ μ
  let u := fun j : ZMod (2*n) => head (C a ξ j) (D n a ξ) μ
  let v := fun j : ZMod (2*n) => tangent (C a ξ j) (D n a ξ) μ
  have du (i) : Differentiable ℝ (u i) := fun x => (head_slope (reg i) x).differentiableAt
  have dv (i) : Differentiable ℝ (v i) := fun x => (tangent_slope (reg i) x).differentiableAt
  have l : Tendsto (boundary f g) atBot (𝓝 0) :=
    boundary_limit (r := fun _ => 0) (modeHead_left hm a ξ) (modeTangent_left hm a ξ)
      (slope_sub u du (fun i => (slope_left hm (reg i)).1))
      (slope_sub v dv (fun i => (slope_left hm (reg i)).2))
  have r : Tendsto (boundary f g) atTop (𝓝 0) :=
    boundary_limit (r := modeTail a ξ μ) (modeHead_right hm hd) (modeTangent_right hm hd)
      (slope_sub u du (fun i => (slope_right hm hd (reg i)).1))
      (slope_sub v dv (fun i => (slope_right hm hd (reg i)).2))
  have hi := modeHead_L2 hm hd reg
  have h : Integrable (fun x => ∑ i, f i x * f i x) :=
    integrable_finsetSum Finset.univ (fun i _ => (hi i).integrable_mul (hi i))
  exact (integral_of_hasDerivAt_of_tendsto (boundary_deriv hs hf hg eig assoc) h l r).trans
    (sub_self _)

end Toda.Folded
