module

public import TodaProduct.Match
public import TodaProduct.Schmidt
public import TodaProduct.Sum
public import TodaProduct.Unique

@[expose] public section
noncomputable section
namespace Toda.ProdDet
open Filter Topology Complex MeasureTheory Set InnerProductSpace
open scoped _root_.Classical

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E] [SecondCountableTopology E] {A B : E →L[ℂ] E}

/-- The entire coupling determinant is the genus-zero product, including
at singular couplings. No normality or eigenbasis is assumed. -/
theorem determinant (h : Summable A.singularValue) :
    Mult.coupling A = canonical (mult A) :=
  unique (Fred.coupling_entire h) (canonical_entire (eigen_sum h))
    (by simp [Mult.coupling,Fred.det_zero]) (canonical_zero _) (same_orders h (eigen_sum h))
    (coupling_minimal h) (canonical_minimal (eigen_sum h))

theorem hasProd (h : Summable A.singularValue) (z : ℂ) :
    HasProd (fun μ : ℂ => (1 + z * μ) ^ mult A μ) (Det.detOneAdd (z • A)) := by
  have a := canonical_prod (eigen_sum h) z
  rw [← determinant h] at a
  exact a

theorem fredholm_product (h : Summable A.singularValue) :
    Det.detOneAdd A = ∏' μ : ℂ, (1 + μ) ^ mult A μ := by
  simpa only [one_smul,one_mul] using (hasProd h 1).tprod_eq.symm

theorem locally_uniform (h : Summable A.singularValue) :
    HasProdLocallyUniformlyOn (fun (i : Σ μ, Fin (mult A μ)) (z : ℂ) => 1 + z * i.1)
      (Mult.coupling A) univ := by
  rw [determinant h]
  exact canonical_locally_uniform (eigen_sum h)

theorem repeated (h : Summable A.singularValue) :
    HasProd (fun i : Σ μ, Fin (mult A μ) => 1 + i.1) (Det.detOneAdd A) := by
  have b := canonical_copies (eigen_sum h) 1
  rw [← determinant h] at b
  simpa only [Mult.coupling,one_smul,one_mul] using b

end Toda.ProdDet
