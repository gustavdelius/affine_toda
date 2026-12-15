module

public import TodaFluctuation.BridgePair
public import TodaFluctuation.Matrix

/-! Spatial limits of the physical potential. The common quadratic term
cancels in the difference between adjacent tau functions, yielding the
first exponential correction to the incoming mass matrix. -/
@[expose] public section
noncomputable section
namespace Toda.Folded
open Filter Topology
open Toda.Probe (V weight root)
open Toda.Pair (bg)

private theorem rescale_weight (m u v t r : ℂ) (ht : t ≠ 0) (hr : r ≠ 0) :
    m^2*u*v/t^2 = m^2*(u/r^2)*(v/r^2)/(t/r^2)^2 := by
  field_simp

private theorem scale_difference (m u v t r a b : ℂ) (ht : t ≠ 0) (hr : r ≠ 0)
    (ha : u = t + a*r) (hb : v = t + b*r) :
    (m^2*u*v/t^2 - m^2)/r = m^2 * (a*v + b*t) / t^2 := by
  rw [ha,hb]
  field_simp
  ring

variable {n a : ℕ} [NeZero (2*n)] {μ : ℝ} {ξ : ℂ}

private theorem cont_weight (reg : Regular n a ξ μ) (m : ℝ) (j : ZMod (2*n)) :
    Continuous (weight m (bg n a ξ μ) j) := by
  have t (i : ZMod (2*n)) := tau_cont (C a ξ i) (D n a ξ) μ
  exact (((t (j-1)).const_mul ((m:ℂ)^2)).mul (t (j+1))).div ((t j).pow 2)
    (fun x => pow_ne_zero _ (reg j x))

private theorem right_weight (hm : 0 < μ) (hd : D n a ξ ≠ 0)
    (reg : Regular n a ξ μ) (m : ℝ) (j : ZMod (2*n)) :
    Tendsto (weight m (bg n a ξ μ) j) atTop (𝓝 ((m:ℂ)^2)) := by
  have t (i : ZMod (2*n)) := rev_right hm (C a ξ i) (D n a ξ)
  have l := (((t (j-1)).const_mul ((m:ℂ)^2)).mul (t (j+1))).div ((t j).pow 2)
    (pow_ne_zero _ hd)
  rw [show (m:ℂ)^2 * D n a ξ * D n a ξ / D n a ξ ^ 2 = (m:ℂ)^2 by field_simp] at l
  refine l.congr' ?_
  filter_upwards with x
  simp only [Pi.div_apply, weight, bg, rev_eq]
  exact (rescale_weight _ _ _ _ _ (reg j x) (R_ne μ x)).symm

private theorem left_weight (hm : 0 < μ) (a : ℕ) (ξ : ℂ) (m : ℝ) (j : ZMod (2*n)) :
    Tendsto (weight m (bg n a ξ μ) j) atBot (𝓝 ((m:ℂ)^2)) := by
  have t (i : ZMod (2*n)) := tau_left hm (C a ξ i) (D n a ξ)
  simpa only [mul_one, one_pow, div_one] using!
    (((t (j-1)).const_mul ((m:ℂ)^2)).mul (t (j+1))).div ((t j).pow 2)
      (pow_ne_zero _ one_ne_zero)

private theorem correction (hm : 0 < μ) (reg : Regular n a ξ μ) (m : ℝ) (j : ZMod (2*n)) :
    Tendsto (fun x => (weight m (bg n a ξ μ) j x - (m:ℂ)^2)/R μ x) atBot
      (𝓝 ((m:ℂ)^2 * ((C a ξ (j-1) - C a ξ j) + (C a ξ (j+1) - C a ξ j)))) := by
  have t (i : ZMod (2*n)) := tau_left hm (C a ξ i) (D n a ξ)
  let u := C a ξ (j-1) - C a ξ j
  let v := C a ξ (j+1) - C a ξ j
  have l := ((((t (j+1)).const_mul u).add ((t j).const_mul v)).const_mul
    ((m:ℂ)^2)).div ((t j).pow 2) (pow_ne_zero _ one_ne_zero)
  simp only [mul_one, one_pow, div_one] at l
  refine l.congr' ?_
  filter_upwards with x
  refine (scale_difference (m:ℂ) (bg n a ξ μ (j-1) x) (bg n a ξ μ (j+1) x)
    _ _ u v (reg j x) (R_ne μ x) ?_ ?_).symm
  all_goals simp only [bg, tau, u, v]; ring

omit [NeZero (2*n)] in
private theorem roots (j i : ZMod (2*n)) : (Toda.Classical.root j i : ℂ) = root j i := by
  simp [Toda.Classical.root, root, Pi.single_apply, eq_sub_iff_add_eq, eq_comm]

theorem potential (hm : 0 < μ) (hd : D n a ξ ≠ 0) (reg : Regular n a ξ μ) (m : ℝ) :
    Domain.Potential (V m (bg n a ξ μ)) ∧ ∀ i j, ∃ c : ℂ,
      Tendsto (fun x => (V m (bg n a ξ μ) x i j -
        Toda.Classical.mass Toda.Classical.root (fun _ => 1) (m:ℂ) i j) / R μ x)
        atBot (𝓝 c) := by
  constructor
  · constructor
    · exact fun i j => continuous_finsetSum _ fun k _ =>
        ((cont_weight reg m k).mul_const (root k i)).mul_const (root k j)
    · exact fun i j => ⟨_, tendsto_finsetSum Finset.univ fun k _ =>
        ((left_weight hm a ξ m k).mul_const (root k i)).mul_const (root k j)⟩
    · exact fun i j => ⟨_, tendsto_finsetSum Finset.univ fun k _ =>
        ((right_weight hm hd reg m k).mul_const (root k i)).mul_const (root k j)⟩
  intro i j
  have l := tendsto_finsetSum Finset.univ fun k _ =>
    ((correction hm reg m k).mul_const (root k i)).mul_const (root k j)
  refine ⟨_, l.congr' ?_⟩
  filter_upwards with x
  simp only [V, Toda.Classical.mass, Matrix.of_apply, roots, one_mul, Finset.mul_sum,
    ← Finset.sum_sub_distrib, Finset.sum_div]
  exact Finset.sum_congr rfl fun _ _ => by ring

end Toda.Folded
