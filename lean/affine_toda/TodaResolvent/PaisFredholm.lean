module

public import TodaResolvent.PaisLimit
public import Mathlib.LinearAlgebra.Matrix.Charpoly.Coeff
public import Mathlib.Analysis.Normed.Group.Tannery

/-! Principal minors in the Nyström approximation. The continuum data are
the limits of individual orders and a summable bound, not a hypothesis
equating a determinant to the Wronskian. -/
@[expose] public section
noncomputable section
namespace Toda.Pais
open Matrix Polynomial Filter Topology

variable {I : Type*} [Fintype I] [DecidableEq I]

def minors (K : Matrix I I ℂ) (k : ℕ) :=
  ∑ s ∈ Finset.univ.powersetCard k,
    (K.submatrix (Subtype.val : s → I) (Subtype.val : s → I)).det

theorem series (K : Matrix I I ℂ) (r : ℂ) :
    (1 + r • K).det = ∑' k, minors K k * r^k := by
  let F := (1 + (X : ℂ[X]) • K.map Polynomial.C).det
  have e : (1 + r • K).det = F.eval r := by
    unfold F
    rw [← coe_evalRingHom,RingHom.map_det]
    congr 1
    ext i j
    simp [Matrix.one_apply, RingHom.mapMatrix_apply, Matrix.map_apply]
    rw [mul_comm r]
    split <;> simp only [eval_one,eval_zero]
  have h (k : ℕ) : minors K k = F.coeff k :=
    (Matrix.coeff_det_one_add_X_smul_eq_sum_minors K k).symm
  simp only [e,h,eval_eq_sum,Polynomial.sum]
  exact (tsum_eq_sum (s := F.support) fun k hk => by
    rw [Polynomial.notMem_support_iff.mp hk,zero_mul]).symm

variable {C : Type*} [Fintype C] {κ : C → ℂ} {a : ℕ → Grid C} {term : ℕ → ℂ}

def coefficient (κ : C → ℂ) (m : Grid C) := minors (kernel κ m.x m.P m.Q)

structure Orders (κ : C → ℂ) (a : ℕ → Grid C) (term : ℕ → ℂ) : Prop where
  quadrature : ∀ k, Tendsto (fun j => coefficient κ (a j) k) atTop (𝓝 (term k))
  dominated : ∃ bound : ℕ → ℝ, Summable bound ∧
    ∀ᶠ j in atTop, ∀ k, ‖coefficient κ (a j) k‖ ≤ bound k

theorem absolute (h : Orders κ a term) : Summable (fun k => ‖term k‖) := by
  obtain ⟨b,s,d⟩ := h.dominated
  exact Summable.of_nonneg_of_le (fun _ => norm_nonneg _) (fun k =>
    le_of_tendsto (h.quadrature k).norm (d.mono fun j hj => hj k)) s

theorem fredholm_limit (h : Orders κ a term) :
    Tendsto (fun j => sampled κ (a j)) atTop (𝓝 (∑' k, term k)) := by
  obtain ⟨b,s,d⟩ := h.dominated
  have lim := tendsto_tsum_of_dominated_convergence
    (f := fun j => coefficient κ (a j)) s h.quadrature d
  have eq (j) : sampled κ (a j) = ∑' k, coefficient κ (a j) k := by
    simpa [sampled,coefficient] using series (kernel κ (a j).x (a j).P (a j).Q) 1
  simp only [eq]
  exact lim

theorem fredholm_ratio [DecidableEq C] {f g : C → Toda.Wronskian.Wave C}
    (hk : ∀ c, 0 < (κ c).re) (h : Orders κ a term) (t : Approximates κ f g a) :
    (∑' k, term k) = (Toda.Jost.table f g 0).det / (Toda.Jost.free κ (Equiv.refl C)).det :=
  jost_pais hk ⟨a,t,fredholm_limit h⟩

end Toda.Pais
