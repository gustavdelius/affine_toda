module

public import TodaDet.SplitFeature
public import Mathlib.Analysis.Complex.LocallyUniformLimit

/-! Each term of the Fredholm series is homogeneous in the kernel.
The majorant is uniform on every bounded disc in the coupling plane. -/
@[expose] public section
noncomputable section
namespace Toda.Fred
open Filter Topology MeasureTheory Toda.Fredholm
variable {ι : Type} [MeasurableSpace ι] {μ : Measure ι} {K : ι → ι → ℂ}

theorem scaled_term (μ : Measure ι) (K : ι → ι → ℂ) (z : ℂ) (n : ℕ) :
    term μ (fun i j => z * K i j) n = z ^ n * term μ K n := by
  have e (y : Fin n → ι) :
      integrand (fun i j => z * K i j) y = z ^ n * integrand K y := by
    have g : sample (fun i j => z * K i j) y = z • sample K y := by ext; rfl
    rw [integrand,g,Matrix.det_smul,Fintype.card_fin,integrand]
  unfold term
  simp_rw [e]
  rw [integral_const_mul,mul_div_assoc]

theorem kernel_entire (μ : Measure ι) [IsFiniteMeasure μ] (b : ∀ i j, ‖K i j‖ ≤ 1) :
    AnalyticOnNhd ℂ (fun z : ℂ => Fredholm.det μ (fun i j => z * K i j)) Set.univ := by
  intro z _
  let R := ‖z‖ + 1
  let U := Metric.ball (0 : ℂ) R
  have h : IsOpen U := Metric.isOpen_ball
  have zU : z ∈ U := by simp [U,R]
  have p : 0 ≤ R := by unfold R; positivity
  let F := fun (n : ℕ) (w : ℂ) => term μ (fun i j => w * K i j) n
  have d (n : ℕ) : DifferentiableOn ℂ (F n) U := by
    unfold F
    simp_rw [scaled_term]
    exact ((differentiableOn_id.pow n).mul_const _)
  have s := Pais.majorant (mul_nonneg p (measureReal_nonneg (μ := μ) (s := Set.univ)))
  refine (Complex.differentiableOn_tsum_of_summable_norm (F := F) s d h ?_).analyticOnNhd h z zU
  intro n w hw
  refine SplitDet.term_bound p (fun i j => ?_) n
  rw [norm_mul]
  exact (mul_le_of_le_one_right (norm_nonneg _) (b i j)).trans
    (by simpa [U] using (Metric.mem_ball.mp hw).le)

end Toda.Fred
