module

public import TodaFluctuation.Matrix

/-! Commutation of the spectral derivative with two spatial derivatives,
proved by closure under sums and products of separated functions and waves. -/
@[expose] public section
noncomputable section
namespace Toda.Probe
open Complex Filter Topology

structure Vary (f : ℂ → ℝ → ℂ) (g : ℝ → ℂ) (z : ℂ) : Prop where
  space : ∀ w, Smooth (f w)
  tangent : Smooth g
  val : ∀ x, HasDerivAt (fun w => f w x) (g x) z
  slope : ∀ x, HasDerivAt (fun w => deriv (f w) x) (deriv g x) z
  bend : ∀ x, HasDerivAt (fun w => deriv (deriv (f w)) x) (deriv (deriv g) x) z

variable {f h : ℂ → ℝ → ℂ} {g k : ℝ → ℂ} {z : ℂ}

theorem smooth_mul (a : Smooth g) (b : Smooth k) : Smooth (g*k) := by
  have d : deriv (g*k) = deriv g * k + g * deriv k := funext fun x => deriv_mul (a.1 x) (b.1 x)
  refine ⟨a.1.mul b.1, ?_⟩
  rw [d]
  exact (a.2.mul b.1).add (a.1.mul b.2)

theorem smooth_add (a : Smooth g) (b : Smooth k) : Smooth (g+k) := by
  have d : deriv (g+k) = deriv g + deriv k := funext fun x => deriv_add (a.1 x) (b.1 x)
  refine ⟨a.1.add b.1, ?_⟩
  rw [d]
  exact a.2.add b.2

theorem twice_add (a : Smooth g) (b : Smooth k) (x : ℝ) :
    deriv (deriv (g+k)) x = deriv (deriv g) x + deriv (deriv k) x := by
  have d : deriv (g+k) = deriv g + deriv k := funext fun y => deriv_add (a.1 y) (b.1 y)
  rw [d, deriv_add (a.2 x) (b.2 x)]

theorem vary_add (a : Vary f g z) (b : Vary h k z) : Vary (f+h) (g+k) z := by
  refine ⟨fun w => smooth_add (a.space w) (b.space w), smooth_add a.tangent b.tangent,
    fun x => (a.val x).add (b.val x), ?_, ?_⟩
  · intro x
    simp only [Pi.add_apply, deriv_add ((a.space _).1 x)
      ((b.space _).1 x), deriv_add (a.tangent.1 x) (b.tangent.1 x)]
    exact (a.slope x).add (b.slope x)
  · intro x
    simp only [Pi.add_apply, twice_add (a.space _) (b.space _), twice_add a.tangent b.tangent]
    exact (a.bend x).add (b.bend x)

theorem vary_mul (a : Vary f g z) (b : Vary h k z) :
    Vary (f*h) (g*h z + f z*k) z := by
  have u := smooth_mul a.tangent (b.space z)
  have v := smooth_mul (a.space z) b.tangent
  refine ⟨fun w => smooth_mul (a.space w) (b.space w), smooth_add u v,
    fun x => (a.val x).mul (b.val x), ?_, ?_⟩
  · intro x
    simp only [Pi.mul_apply, deriv_add (u.1 x) (v.1 x), deriv_mul ((a.space _).1 x)
      ((b.space _).1 x), deriv_mul (a.tangent.1 x) ((b.space z).1 x),
      deriv_mul ((a.space z).1 x) (b.tangent.1 x)]
    refine (((a.slope x).mul (b.val x)).add ((a.val x).mul (b.slope x))).congr_deriv ?_
    ring
  · intro x
    simp only [Pi.mul_apply, twice_add u v, twice_mul _ _ (a.space _) (b.space _),
      twice_mul _ _ a.tangent (b.space z), twice_mul _ _ (a.space z) b.tangent]
    have t := (a.slope x).mul (b.slope x)
    refine ((((a.bend x).mul (b.val x)).add t).add
      (t.add ((a.val x).mul (b.bend x)))).congr_deriv ?_
    ring

end Toda.Probe
