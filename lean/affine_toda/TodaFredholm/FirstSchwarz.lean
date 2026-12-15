module

public import Mathlib.Analysis.Complex.Schwarz
public import Mathlib.Analysis.Complex.LocallyUniformLimit
public import TodaDet.Intrinsic

/-! Uniform bounds on finite section determinants imply local uniform
convergence by the Schwarz lemma. This includes parameters where a
compression or the limiting operator is singular. -/
@[expose] public section
noncomputable section
namespace Toda.Fred
open Filter Topology Metric InnerProductSpace

theorem schwarz_limit {ι : Type*} {p : Filter ι} [p.NeBot] {U : Set ℂ}
    {f : ι → ℂ → ℂ} {g : ℂ → ℂ} {C : ℝ} (o : IsOpen U)
    (a : ∀ i, DifferentiableOn ℂ (f i) U) (b : ∀ i z, z ∈ U → ‖f i z‖ ≤ C)
    (t : ∀ z ∈ U, Tendsto (fun i => f i z) p (𝓝 (g z))) :
    TendstoLocallyUniformlyOn f g p U := by
  rw [Metric.tendstoLocallyUniformlyOn_iff]
  intro ε hε z hz
  obtain ⟨r, hr, sub⟩ := Metric.isOpen_iff.mp o z hz
  let L := (C + C) / r
  have lip (i : ι) (y : ℂ) (hy : y ∈ ball z r) :
      dist (f i y) (f i z) ≤ L * dist y z := by
    refine Complex.dist_le_div_mul_dist_of_mapsTo_ball ((a i).mono sub) ?_ hy
    intro x hx
    rw [mem_closedBall, dist_eq_norm]
    exact (norm_sub_le _ _).trans (add_le_add (b i x (sub hx)) (b i z hz))
  have sm : ∀ᶠ y in 𝓝 z, L * dist y z < ε / 3 :=
    (continuous_const.mul (continuous_id.dist continuous_const)).continuousAt.eventually
      (gt_mem_nhds (by simpa using (show 0 < ε / 3 by positivity) :
        L * dist z z < ε / 3))
  refine ⟨ball z r ∩ {y | L * dist y z < ε / 3},
    mem_nhdsWithin_of_mem_nhds (inter_mem (ball_mem_nhds _ hr) sm), ?_⟩
  filter_upwards [Metric.tendsto_nhds.mp (t z hz) (ε / 3) (by positivity)] with i hi
  rintro y ⟨hy, hy'⟩
  have h : dist (g y) (g z) ≤ L * dist y z :=
    le_of_tendsto ((t y (sub hy)).dist (t z hz)) (Eventually.of_forall fun j => lip j y hy)
  change L * dist y z < ε / 3 at hy'
  have v := dist_triangle (g y) (g z) (f i y)
  have w := dist_triangle (g z) (f i z) (f i y)
  rw [dist_comm (g z) (f i z), dist_comm (f i z) (f i y)] at w
  linarith [lip i y hy]

theorem section_differentiable {E ι : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    {f : ℂ → E →L[ℂ] E} {w : ℂ} (a : DifferentiableAt ℂ f w)
    (e : HilbertBasis ι ℂ E) (s : Finset ι) :
    DifferentiableAt ℂ (fun z => Det.sectionDet (f z) e s) w := by
  simp only [Det.sectionDet, Matrix.det_apply', Matrix.add_apply, Matrix.of_apply]
  apply DifferentiableAt.fun_sum
  intro σ _
  apply DifferentiableAt.const_mul
  apply DifferentiableAt.fun_finsetProd
  intro i _
  apply DifferentiableAt.const_add
  exact (innerSL ℂ (e (σ i))).differentiableAt.comp w
    (a.clm_apply (differentiableAt_const (e i)))

end Toda.Fred
