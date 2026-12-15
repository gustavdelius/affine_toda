module

public import TodaProduct.Result
public import TodaMultiplicity.Result

@[expose] public section
noncomputable section
namespace Toda.ProdDet
open Filter Topology Complex MeasureTheory Set InnerProductSpace
open scoped _root_.Classical

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]

open Toda.Sector (R Floor)
open Toda.Fred
variable {F : Type} [NormedAddCommGroup F] [InnerProductSpace ℂ F] [CompleteSpace F]
  [SecondCountableTopology F] {P : E →ₗ.[ℂ] E} {L : E →L[ℂ] F} {J : F →L[ℂ] E}
  {w z : ℂ} {m : ℝ}

/-- The eigenvalue product as a function of the spectral parameter. -/
def spectralProduct (P : E →ₗ.[ℂ] E) (L : E →L[ℂ] F) (J : F →L[ℂ] E) (z : ℂ) :=
  ∏' μ : ℂ, (1 + μ) ^ mult (L.comp ((R (-P) z).comp J)) μ

/-- Chapter 19, opening of the net count. The sum of absolute values
converges at each point and the product is analytic on the free slit plane.
Individual eigenvalue branches are never selected. -/
theorem chapter_product (p : IsSelfAdjoint P) (lb : Floor P (m^2))
    (h : Ideals (-P) L J w) (s : (m:ℂ)^2 - z ∈ slitPlane) :
    let Q := L.comp ((R (-P) z).comp J)
    Summable (fun μ : ℂ => (mult Q μ : ℝ) * ‖μ‖) ∧
    HasProd (fun μ : ℂ => (1 + μ) ^ mult Q μ) (delta (-P) L J z) ∧
    AnalyticAt ℂ (spectralProduct P L J) z := by
  have r := LinearPMap.mem_resolventSet_neg_iff.mpr (Mult.vacuum p lb s)
  have a := (h.move r).nuclear
  refine ⟨eigen_sum a,?_,(h.analytic r).congr ?_⟩
  · simpa only [delta,one_smul,one_mul] using hasProd a 1
  · filter_upwards [free_near r] with y ry
    exact fredholm_product (h.move ry).nuclear

end Toda.ProdDet
