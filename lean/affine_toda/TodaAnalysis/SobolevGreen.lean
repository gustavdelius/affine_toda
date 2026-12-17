module

public import TodaAnalysis.Sobolev
public import TodaSpectral.Wronskian

/-! Green identity on the full line. The test functions are now other
domain elements and there is no compact-support restriction. -/
@[expose] public section
noncomputable section
namespace Toda.Domain
open MeasureTheory

/-- Bilinear Green identity for two classical H² representatives. -/
theorem green {f g h u v w : ℝ → ℂ} (a : H2 f g h) (b : H2 u v w)
    (df : ∀ x, HasDerivAt f (g x) x) (dg : ∀ x, HasDerivAt g (h x) x)
    (du : ∀ x, HasDerivAt u (v x) x) (dv : ∀ x, HasDerivAt v (w x) x) :
    (∫ x, f x * w x) = ∫ x, h x * u x := by
  have e := integral_mul_deriv_eq_deriv_mul_of_integrable
    (fun x _ => df x) (fun x _ => dv x) (a.zero.integrable_mul b.second)
    (a.first.integrable_mul b.first) (a.zero.integrable_mul b.first)
  have d := integral_mul_deriv_eq_deriv_mul_of_integrable
    (fun x _ => dg x) (fun x _ => du x) (a.first.integrable_mul b.first)
    (a.second.integrable_mul b.zero) (a.first.integrable_mul b.zero)
  rw [e, d, neg_neg]

variable {ι : Type*} [Fintype ι] {f g h u v w : ι → ℝ → ℂ}

/-- With u the second vector of a Jordan chain and f its head, the
inhomogeneity is f. The pairing is bilinear even for complex eigenvalues. -/
theorem self_orthogonal (V : ℝ → ι → ι → ℂ) (z : ℂ)
    (hs : ∀ x i j, V x i j = V x j i)
    (a : ∀ i, H2 (f i) (g i) (h i)) (b : ∀ i, H2 (u i) (v i) (w i))
    (df : ∀ i x, HasDerivAt (f i) (g i x) x) (dg : ∀ i x, HasDerivAt (g i) (h i x) x)
    (du : ∀ i x, HasDerivAt (u i) (v i x) x) (dv : ∀ i x, HasDerivAt (v i) (w i x) x)
    (eig : ∀ i x, h i x = (∑ j, V x i j * f j x) - z * f i x)
    (assoc : ∀ i x, w i x = (∑ j, V x i j * u j x) - z * u i x - f i x) :
    (∫ x, ∑ i, f i x * f i x) = 0 := by
  have e (x : ℝ) : ∑ i, f i x * f i x =
      ∑ i, (h i x * u i x - f i x * w i x) := by
    have t := Toda.Wronskian.transpose (V := V) hs ⟨f,g⟩ ⟨u,v⟩ x
    simp only [Toda.Wronskian.action] at t
    have m (i : ι) : h i x * u i x - f i x * w i x =
        f i x * f i x + ((∑ j, V x i j * f j x) * u i x - f i x * (∑ j, V x i j * u j x)) := by
      rw [eig, assoc]
      ring
    simp_rw [m]
    rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, t, sub_self, add_zero]
  have left (i : ι) : Integrable (fun x => h i x * u i x) :=
    (a i).second.integrable_mul (b i).zero
  have right (i : ι) : Integrable (fun x => f i x * w i x) :=
    (a i).zero.integrable_mul (b i).second
  have k (i : ι) : Integrable (fun x => h i x * u i x - f i x * w i x) :=
    (left i).sub (right i)
  simp_rw [e]
  rw [integral_finsetSum _ (fun i _ => k i)]
  refine Finset.sum_eq_zero fun i _ => ?_
  rw [integral_sub (left i) (right i),
    green (a i) (b i) (df i) (dg i) (du i) (dv i), sub_self]

end Toda.Domain
