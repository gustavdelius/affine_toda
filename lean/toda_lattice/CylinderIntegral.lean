import Nearest
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Periodic
open MeasureTheory Finset
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda.NN
variable {T : ℝ} [Fact (0 < T)]

abbrev Point (T : ℝ) := AddCircle T × ℝ

def distance (x y : Point T) : ℝ :=
  Real.sqrt (dist x.1 y.1 ^ 2 + dist x.2 y.2 ^ 2)

def cylinder (T L : ℝ) [Fact (0 < T)] : Measure (Point T) :=
  volume.prod (volume.restrict (Set.Ioo 0 L))

instance (L : ℝ) : IsFiniteMeasure (cylinder T L) := by
  unfold cylinder
  have : IsFiniteMeasure (volume.restrict (Set.Ioo 0 L)) :=
    isFiniteMeasure_restrict.mpr (by rw [Real.volume_Ioo]; finiteness)
  infer_instance

theorem flat (L : ℝ) : Planar (cylinder T L) distance := by
  constructor
  · unfold Function.uncurry distance
    fun_prop
  · intro x y
    rw [Prod.dist_eq]
    exact max_le (Real.le_sqrt_of_sq_le (le_add_of_nonneg_right (sq_nonneg _)))
      (Real.le_sqrt_of_sq_le (le_add_of_nonneg_left (sq_nonneg _)))
  · intro y r hr
    have he : Metric.closedBall y r =
        Metric.closedBall y.1 r ×ˢ Metric.closedBall y.2 r := by
      ext x
      simp [Metric.mem_closedBall, Prod.dist_eq]
    rw [he, cylinder, Measure.prod_prod, AddCircle.volume_closedBall]
    refine (mul_le_mul' (ENNReal.ofReal_le_ofReal (min_le_right _ _))
      (Measure.restrict_le_self (μ := (volume : Measure ℝ)) (s := Set.Ioo 0 L)
        (Metric.closedBall y.2 r))).trans (le_of_eq ?_)
    rw [Real.volume_closedBall, ← ENNReal.ofReal_mul (by positivity)]
    ring_nf

variable {N M : ℕ}

/-- Capped nearest distances for the moving and fixed points respectively. -/
def movingDist (r : ℝ) (x : Fin N → Point T) (v : Fin M → Point T) (i : Fin N) : ℝ≥0∞ :=
  (ENNReal.ofReal r ⊓ univ.inf (fun j => ENNReal.ofReal (distance (x i) (v j)))) ⊓
    (univ.erase i).inf (fun l => ENNReal.ofReal (distance (x i) (x l)))

def fixedDist (r : ℝ) (x : Fin N → Point T) (v : Fin M → Point T) (j : Fin M) : ℝ≥0∞ :=
  (ENNReal.ofReal r ⊓ (univ.erase j).inf (fun l => ENNReal.ofReal (distance (v j) (v l)))) ⊓
    univ.inf (fun i => ENNReal.ofReal (distance (x i) (v j)))

def invSq (a : ℝ≥0∞) := (a ^ 2)⁻¹

theorem invSq_min (a b : ℝ≥0∞) : invSq (a ⊓ b) = invSq a ⊔ invSq b := by
  have anti : Antitone invSq :=
    fun _ _ h => ENNReal.inv_le_inv' (ENNReal.pow_le_pow_left h)
  rcases le_total a b with h | h
  · rw [inf_eq_left.mpr h, sup_eq_left.mpr (anti h)]
  · rw [inf_eq_right.mpr h, sup_eq_right.mpr (anti h)]

theorem invSq_inf {I : Type} (s : Finset I) (f : I → ℝ≥0∞) :
    invSq (s.inf f) = s.sup (fun i => invSq (f i)) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [invSq]
  | @insert i s _ ih => rw [inf_insert, sup_insert, invSq_min, ih]

omit [Fact (0 < T)] in
theorem invSq_distance (x y : Point T) :
    invSq (ENNReal.ofReal (distance x y)) = kernel distance x y := by
  rw [invSq, kernel, ENNReal.ofReal_pow (show 0 ≤ distance x y from Real.sqrt_nonneg _)]

theorem invSq_rpow (a : ℝ≥0∞) (γ : ℝ) : invSq a ^ (γ/2) = a ^ (-γ) := by
  rw [invSq, ENNReal.inv_rpow, ← ENNReal.rpow_two, ← ENNReal.rpow_mul,
    show 2 * (γ/2) = γ by ring, ENNReal.rpow_neg]

omit [Fact (0 < T)] in
theorem nearest_eq (r : ℝ) {γ : ℝ} (hg : 0 ≤ γ) (x : Fin N → Point T) (v : Fin M → Point T) :
    (∏ i, movingDist r x v i ^ (-γ)) * (∏ j, fixedDist r x v j ^ (-γ)) =
    nearest (invSq (ENNReal.ofReal r)) distance v γ x := by
  have hh : 0 ≤ γ/2 := by positivity
  simp_rw [← invSq_rpow, movingDist, fixedDist, invSq_min, invSq_inf, invSq_distance,
    ENNReal.prod_rpow_of_nonneg hh, ← ENNReal.mul_rpow_of_nonneg _ _ hh]
  rfl

/-- The nearest-neighbour integral on the cylinder with periodic time.
The empty infimum is infinity, so an isolated point uses the cap.
Coincident points contribute infinity when γ is positive. -/
theorem nearest_neighbour_integral (T L : ℝ) [Fact (0 < T)] (hL : 0 < L)
    {γ : ℝ} (hg : 0 ≤ γ) (hu : γ < 1) :
    let r := min T L / 4
    ∃ C : ℝ≥0∞, C ≠ ⊤ ∧ ∀ (M : ℕ) (v : Fin M → Point T), Function.Injective v →
      ∃ c : ℝ≥0∞, c ≠ ⊤ ∧ ∀ N : ℕ,
        (∫⁻ x : Fin N → Point T,
          (∏ i, movingDist r x v i ^ (-γ)) * (∏ j, fixedDist r x v j ^ (-γ))
          ∂Measure.pi (fun _ => cylinder T L)) ≤
        c * C ^ N * (↑(N+M).factorial : ℝ≥0∞) ^ (γ/2) := by
  intro r
  have hr : 0 < r := div_pos (lt_min (Fact.out : 0 < T) hL) (by norm_num)
  have hf : invSq (ENNReal.ofReal r) ≠ ⊤ := by
    rw [invSq, ENNReal.inv_ne_top]
    positivity
  simp_rw [nearest_eq r hg]
  exact estimate (flat (T := T) L) hg hu hf

end Toda.NN
