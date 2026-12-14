import ModeLimit

open Real Filter Topology Toda.NN Toda.NN.Grid
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode

variable {T W : ℕ → ℕ} {a : ℕ → ℝ} {P L : ℝ}
    (ha : ∀ n, 0 < a n) (ht : ∀ n, ((T n:ℝ)+1)*a n = P)
    (hw : ∀ n, ((W n:ℝ)+2)*a n = L) (hz : Tendsto a atTop (𝓝 0))

include ha ht hw hz

theorem convergence {x y : Point P} (hne : x ≠ y)
    (u v : (n : ℕ) → Site (T n) (W n))
    (hx : Tendsto (fun n => center P (a n) (u n)) atTop (𝓝 x))
    (hy : Tendsto (fun n => center P (a n) (v n)) atTop (𝓝 y)) :
    Tendsto (fun n => green (T n) (W n) (u n) (v n)) atTop (𝓝 (continuumGreen L x y)) ∧
    Tendsto (fourierPartial L x y) atTop (𝓝 (continuumGreen L x y)) := by
  have hd : Tendsto (fun n => periodicDist (a n) (u n) (v n)) atTop (𝓝 (distance x y)) := by
    have he : Continuous (fun p : Point P × Point P => distance p.1 p.2) := by
      unfold distance
      fun_prop
    apply (he.continuousAt.tendsto.comp (hx.prodMk_nhds hy)).congr'
    exact Eventually.of_forall fun n => center_distance (ht n) _ _
  refine truncation_limit _ _ _ _ hd (distance_pos hne) (partial_limit ha ht hw hz u v hx hy)
    (K := 4*P) ?_
  intro m
  filter_upwards [eventually_modes ha ht hz m] with n hn
  exact truncation_error (ha n) (ht n) _ _ hn

theorem green_limit : GreenLimit T W a L (continuumGreen (P := P) L) := by
  intro x y _ _ hxy u v hx hy
  exact (convergence ha ht hw hz hxy u v hx hy).1

variable [Fact (0 < P)]

theorem fourier_converges {x y : Point P} (hx : interiorPoint L x) (hy : interiorPoint L y)
    (hne : x ≠ y) :
    Tendsto (fourierPartial L x y) atTop (𝓝 (continuumGreen L x y)) :=
  (convergence ha ht hw hz hne _ _ (lookup_limit ha ht hw hz x hx)
    (lookup_limit ha ht hw hz y hy)).2

end Toda.Cylinder.Mode
