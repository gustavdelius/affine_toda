module

public import TodaResolvent.PaisFredholm
public import Mathlib.LinearAlgebra.Matrix.AbsoluteValue
public import Mathlib.Analysis.Normed.Unbundled.RingSeminorm
public import Mathlib.Data.Nat.Choose.Bounds

/-! Summable bounds for the Fredholm orders directly from the weighted factors. -/
@[expose] public section
noncomputable section
namespace Toda.Pais
open Matrix Filter Topology

variable {C : Type*} [Fintype C] {κ : C → ℂ}

def size (κ : C → ℂ) (m : Grid C) (i j : Fin m.n) :=
  ∑ c, ‖m.P i c‖ * (1 / ‖2 * κ c‖) * ‖m.Q c j‖

theorem kernel_bound (hk : ∀ c, 0 < (κ c).re) (m : Grid C) (i j : Fin m.n) :
    ‖kernel κ m.x m.P m.Q i j‖ ≤ size κ m i j := by
  rw [kernel,of_apply,size]
  refine norm_sum_le_of_le _ fun c _ => ?_
  simp only [norm_mul,green,norm_div]
  have h : ‖Complex.exp (-κ c * |m.x i - m.x j|)‖ ≤ 1 := by
    rw [Complex.norm_exp,Real.exp_le_one_iff,Complex.mul_re,Complex.ofReal_re,
      Complex.ofReal_im,mul_zero,sub_zero,Complex.neg_re]
    exact mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr (hk c).le) (abs_nonneg _)
  gcongr

variable {a : ℕ → Grid C} {term : ℕ → ℂ} {M : ℝ}

theorem order_bound {n : ℕ} {K : Matrix (Fin n) (Fin n) ℂ} {d B : ℝ} (k : ℕ)
    (hd : 0 ≤ d) (hm : n * d ≤ M) (hb : 0 ≤ B)
    (h : ∀ s ∈ Finset.univ.powersetCard k,
      ‖(K.submatrix (Subtype.val : s → Fin n) (Subtype.val : s → Fin n)).det‖ ≤ B * d^k) :
    ‖minors K k‖ ≤ B * M^k / k.factorial := by
  have u := norm_sum_le_of_le _ h
  rw [Finset.sum_const, nsmul_eq_mul, Finset.card_powersetCard, Finset.card_univ,
    Fintype.card_fin] at u
  refine u.trans ?_
  calc
    _ ≤ ((n:ℝ)^k / k.factorial) * (B * d^k) :=
      mul_le_mul_of_nonneg_right (Nat.choose_le_pow_div k n) (by positivity)
    _ = B * ((n:ℝ)*d)^k / k.factorial := by rw [mul_pow]; ring
    _ ≤ _ := by gcongr

theorem small_orders (hk : ∀ c, 0 < (κ c).re)
    (h : ∀ k, Tendsto (fun j => coefficient κ (a j) k) atTop (𝓝 (term k)))
    (p : 0 ≤ M) (q : M < 1)
    (s : ∀ᶠ j in atTop, ∃ d : ℝ, 0 ≤ d ∧ (a j).n * d ≤ M ∧
      ∀ i l, size κ (a j) i l ≤ d) : Orders κ a term := by
  refine ⟨h,fun k => M^k,summable_geometric_of_lt_one p q,?_⟩
  filter_upwards [s] with j hj
  obtain ⟨d,hd,hm,b⟩ := hj
  intro k
  have pos : (k.factorial : ℝ) ≠ 0 := by positivity
  have u : (k.factorial : ℝ) * M^k / k.factorial = M^k := by field_simp
  refine le_trans ?_ u.le
  refine order_bound k hd hm (by positivity) fun t ht => ?_
  have card : Fintype.card t = k := (Fintype.card_coe t).trans (Finset.mem_powersetCard.mp ht).2
  have bd := Matrix.det_le (abv := NormedField.toAbsoluteValue ℂ)
    (A := (kernel κ (a j).x (a j).P (a j).Q).submatrix
      (Subtype.val : t → Fin (a j).n) (Subtype.val : t → Fin (a j).n))
    (x := d) fun i l => (kernel_bound hk (a j) i l).trans (b i l)
  rw [card,nsmul_eq_mul] at bd
  exact bd

end Toda.Pais
