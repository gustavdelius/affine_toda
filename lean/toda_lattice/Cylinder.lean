import Sites

/-! A concrete lattice with periodic time and two Dirichlet rows. The integers
T and W parameterise Nₜ = T + 1 time slices and Nₓ = W + 2 spatial intervals.
The spatial coordinates 0,...,W label the interior sites 1,...,Nₓ - 1. -/
open MeasureTheory Matrix
open scoped Matrix
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder

abbrev Time (T : ℕ) := Fin (T+1)
abbrev Site (T W : ℕ) := Time T × Fin (W+1)
abbrev Edge (T W : ℕ) := Site T W ⊕ (Site T W ⊕ Time T)

variable {T W : ℕ}

/-- Rows for temporal bonds, spatial bonds from the left, and the right wall.
The first spatial difference starts at the zero boundary value. -/
def gradient (T W : ℕ) : Matrix (Edge T W) (Site T W) ℝ :=
  Matrix.of fun e => match e with
    | .inl (t,i) => Pi.single (t + 1,i) 1 - Pi.single (t,i) 1
    | .inr (.inl (t,i)) =>
      Fin.cases (motive := fun _ => Site T W → ℝ) (Pi.single (t,0) 1)
        (fun j => Pi.single (t,j.succ) 1 - Pi.single (t,j.castSucc) 1) i
    | .inr (.inr t) => Pi.single (t,Fin.last W) 1

theorem temporal (x : Site T W → ℝ) (t : Time T) (i : Fin (W+1)) :
    (gradient T W *ᵥ x) (.inl (t,i)) = x (t+1,i) - x (t,i) := by
  simp [gradient, Matrix.mulVec, ← Pi.sub_def, sub_dotProduct]

theorem left_wall (x : Site T W → ℝ) (t : Time T) :
    (gradient T W *ᵥ x) (.inr (.inl (t,0))) = x (t,0) := by
  simp [gradient, Matrix.mulVec]

theorem spatial (x : Site T W → ℝ) (t : Time T) (i : Fin W) :
    (gradient T W *ᵥ x) (.inr (.inl (t,i.succ))) = x (t,i.succ) - x (t,i.castSucc) := by
  simp [gradient, Matrix.mulVec, ← Pi.sub_def, sub_dotProduct]

theorem right_wall (x : Site T W → ℝ) (t : Time T) :
    (gradient T W *ᵥ x) (.inr (.inr t)) = x (t,Fin.last W) := by
  simp [gradient, Matrix.mulVec]

theorem gradient_injective (T W : ℕ) : Function.Injective (gradient T W).mulVec := by
  intro x y h
  funext p
  obtain ⟨t,i⟩ := p
  induction i using Fin.induction with
  | zero => simpa only [left_wall] using congrFun h (.inr (.inl (t,0)))
  | succ i ih =>
    have he := congrFun h (.inr (.inl (t,i.succ)))
    rw [spatial, spatial, ih] at he
    exact sub_left_inj.mp he

def laplacian (T W : ℕ) := (gradient T W)ᵀ * gradient T W
def green (T W : ℕ) := (laplacian T W)⁻¹

/-- Scalar kinetic energy, before the factor 1/2. -/
theorem kinetic_form (x : Site T W → ℝ) :
    x ⬝ᵥ laplacian T W *ᵥ x = ∑ e, ((gradient T W *ᵥ x) e) ^ 2 := by
  rw [laplacian, ← mulVec_mulVec, dotProduct_mulVec, vecMul_transpose]
  simp only [dotProduct, sq]

theorem laplacian_pos (T W : ℕ) : (laplacian T W).PosDef := by
  simpa [laplacian] using PosDef.one.conjTranspose_mul_mul_same (gradient_injective T W)

theorem green_pos (T W : ℕ) : (green T W).PosDef := (laplacian_pos T W).inv

theorem green_inverse (T W : ℕ) : laplacian T W * green T W = 1 :=
  Matrix.mul_nonsing_inv _ (Matrix.isUnit_iff_isUnit_det _ |>.mp (laplacian_pos T W).isUnit)

variable {R J : Type} [Fintype R] [DecidableEq R] [Fintype J]

theorem field_pos (R : Type) [Fintype R] [DecidableEq R] (T W : ℕ) :
    (covariance R (green T W)).PosDef := (green_pos T W).kronecker PosDef.one


theorem field_inverse (R : Type) [Fintype R] [DecidableEq R] (T W : ℕ) :
    covariance R (laplacian T W) * covariance R (green T W) = 1 := by
  rw [covariance, covariance, ← mul_kronecker_mul, green_inverse, Matrix.one_mul,
    one_kronecker_one]

theorem actual_covariance (x y : Field (Site T W × R)) :
    ProbabilityTheory.covarianceBilin (free (covariance R (green T W))) x y =
      x.ofLp ⬝ᵥ covariance R (green T W) *ᵥ y.ofLp :=
  ProbabilityTheory.covarianceBilin_multivariateGaussian (field_pos R T W).posSemidef x y

/-- The hypotheses concern only the supplied couplings. All Gaussian and
lattice hypotheses are discharged, including the two Dirichlet boundaries. -/
theorem existence (a : ℝ) {n : J → ℝ} {z : Site T W → J → ℝ}
    (hn : ∀ j, 0 ≤ n j) (hz : ∀ u j, 0 ≤ z u j) (q : J → Field R) :
    let w := weight (activity a n z) (atSites (Site T W) q)
    let μ := free (covariance R (green T W))
    (∀ x, ‖w x‖ ≤ 1) ∧ Integrable w μ ∧
      ∀ F : Field (Site T W × R) → ℂ, Integrable F μ → Integrable (fun x => F x * w x) μ :=
  ⟨bounded_weight (activity_nonneg a hn hz) _, lattice_existence (activity_nonneg a hn hz) _ _⟩

/-- The gas coefficient is the explicit double sum of lattice pairs in
`Toda.lattice_coefficient`. No nonzero coupling or neutrality assumption. -/
theorem positivity (a : ℝ) {n : J → ℝ} {z : Site T W → J → ℝ}
    (hn : ∀ j, 0 ≤ n j) (hz : ∀ u j, 0 ≤ z u j) (q : J → Field R) :
    let b := activity a n z
    let Q := atSites (Site T W) q
    let C := covariance R (green T W)
    (∀ N, 0 ≤ coefficient C b Q 0 N ∧
       coefficient C b Q 0 N ≤ (∑ j, b j) ^ N / N.factorial) ∧
    Summable (fun N => ‖coefficient C b Q 0 N‖) ∧
    partition C b Q = (gas C b Q 0 : ℂ) ∧ 0 < gas C b Q 0 := by
  have hC := (field_pos R T W).posSemidef
  have hb := activity_nonneg a hn hz
  exact ⟨coefficient_bounds hC hb _ _, absolute_convergence hC hb _ _,
    partition_eq hC hb _, gas_pos hC hb _ _⟩

theorem inserted {M : Type} [Fintype M] (a : ℝ) {n : J → ℝ} {z : Site T W → J → ℝ}
    (hn : ∀ j, 0 ≤ n j) (hz : ∀ u j, 0 ≤ z u j) (q : J → Field R)
    (u : M → Site T W) (r : M → Field R) :
    let b := activity a n z
    let Q := atSites (Site T W) q
    let C := covariance R (green T W)
    let v := ∑ m, insertAt (u m) (r m)
    (∫ x, (∏ m, vertex (r m) (slice x (u m))) * weight b Q x ∂free C) = (gas C b Q v : ℂ) ∧
    Summable (fun N => ‖coefficient C b Q v N‖) ∧ 0 < gas C b Q v := by
  have hC := (field_pos R T W).posSemidef
  have hb := activity_nonneg a hn hz
  refine ⟨?_, absolute_convergence hC hb _ _, gas_pos hC hb _ _⟩
  simp_rw [← vertex_local, ← vertex_sum, coulomb_gas hC hb]

end Toda.Cylinder

