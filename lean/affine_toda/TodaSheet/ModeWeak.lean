module

public import TodaAnalysis.Sobolev

/-! Constant finite linear combinations commute with both weak derivatives. -/
@[expose] public section
noncomputable section
namespace Toda.FreeMode
open MeasureTheory Toda.Domain

variable {ι : Type} [Fintype ι] {f g u : ι → ℝ → ℂ}

def blend (a : ι → ℂ) (v : ι → ℝ → ℂ) (x : ℝ) := ∑ i, a i * v i x

theorem test (a : ι → ℂ) (hf : ∀ i, MemLp (f i) 2 volume)
    {φ : ℝ → ℂ} (hp : MemLp φ 2 volume) :
    (∫ x, blend a f x * φ x) = ∑ i, a i * ∫ x, f i x * φ x := by
  simp only [blend,Finset.sum_mul,mul_assoc]
  rw [integral_finsetSum Finset.univ (f := fun i x => a i * (f i x * φ x))
    (fun i _ => ((hf i).integrable_mul hp).const_mul (a i))]
  exact Finset.sum_congr rfl fun _ _ => integral_const_mul _ _

theorem weak (a : ι → ℂ) (hf : ∀ i, MemLp (f i) 2 volume)
    (hg : ∀ i, MemLp (g i) 2 volume) (e : ∀ i, Weak (f i) (g i)) :
    Weak (blend a f) (blend a g) := by
  intro φ hs hφ
  rw [test a hf ((hφ.continuous_deriv le_rfl).memLp_of_hasCompactSupport hs.deriv),
    test a hg (hφ.continuous.memLp_of_hasCompactSupport hs),← Finset.sum_neg_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [e i φ hs hφ,mul_neg]

theorem h2 (a : ι → ℂ) (e : ∀ i, H2 (f i) (g i) (u i)) :
    H2 (blend a f) (blend a g) (blend a u) := by
  have b (v : ι → ℝ → ℂ) (h : ∀ i, MemLp (v i) 2 volume) : MemLp (blend a v) 2 volume :=
    memLp_finsetSum Finset.univ (f := fun i x => a i * v i x) fun i _ => (h i).const_mul _
  exact ⟨b f (fun i => (e i).zero),b g (fun i => (e i).first),b u (fun i => (e i).second),
    weak a (fun i => (e i).zero) (fun i => (e i).first) (fun i => (e i).weak_first),
    weak a (fun i => (e i).first) (fun i => (e i).second) (fun i => (e i).weak_second)⟩

end Toda.FreeMode
