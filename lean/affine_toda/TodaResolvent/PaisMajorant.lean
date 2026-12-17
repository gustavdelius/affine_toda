module

public import TodaResolvent.PaisHadamard
public import TodaResolvent.PaisBounds

/-! A summable majorant without a smallness condition. -/
@[expose] public section
noncomputable section
namespace Toda.Pais
open Matrix Filter Topology

theorem majorant {M : ℝ} (p : 0 ≤ M) :
    Summable (fun k : ℕ => (Real.sqrt k)^k * M^k / k.factorial) := by
  apply (summable_geometric_of_lt_one (r := (1/2:ℝ)) (by norm_num) (by norm_num)).of_norm_bounded_eventually_nat
  filter_upwards [tendsto_natCast_atTop_atTop.eventually
    (eventually_ge_atTop ((M * (2 * Real.exp 1))^2))] with k hk
  rw [Real.norm_of_nonneg (by positivity), ← mul_pow]
  have l : M * (2 * Real.exp 1) ≤ Real.sqrt k :=
    (Real.le_sqrt (by positivity) (by positivity)).mpr hk
  have u : Real.sqrt k * M ≤ (k:ℝ) / (2 * Real.exp 1) := by
    rw [le_div_iff₀ (by positivity),mul_assoc]
    exact (mul_le_mul_of_nonneg_left l (Real.sqrt_nonneg _)).trans_eq
      (Real.mul_self_sqrt (by positivity))
  calc
    _ ≤ ((k:ℝ) / (2 * Real.exp 1))^k / k.factorial := by gcongr
    _ = ((k:ℝ)^k / k.factorial) / (2 * Real.exp 1)^k := by rw [div_pow,div_right_comm]
    _ ≤ Real.exp k / (2 * Real.exp 1)^k :=
      div_le_div_of_nonneg_right (Real.pow_div_factorial_le_exp (k:ℝ) (by positivity) k) (by positivity)
    _ = _ := by
      rw [show Real.exp k = Real.exp 1 ^ k by rw [← Real.exp_nat_mul, mul_one], ← div_pow]
      congr 1
      field_simp

variable {C : Type*} [Fintype C] {κ : C → ℂ} {a : ℕ → Grid C} {term : ℕ → ℂ} {M : ℝ}

theorem bounded_orders (hk : ∀ c, 0 < (κ c).re)
    (h : ∀ k, Tendsto (fun j => coefficient κ (a j) k) atTop (𝓝 (term k)))
    (p : 0 ≤ M)
    (s : ∀ᶠ j in atTop, ∃ d : ℝ, 0 ≤ d ∧ (a j).n * d ≤ M ∧
      ∀ i l, size κ (a j) i l ≤ d) : Orders κ a term := by
  refine ⟨h,_,majorant p,?_⟩
  filter_upwards [s] with j hj
  obtain ⟨d,hd,hm,b⟩ := hj
  intro k
  refine order_bound k hd hm (by positivity) fun t ht => ?_
  have card : Fintype.card t = k := (Fintype.card_coe t).trans (Finset.mem_powersetCard.mp ht).2
  let e := (Fintype.equivFinOfCardEq card).symm
  rw [← Matrix.det_submatrix_equiv_self e]
  exact hadamard _ hd fun i l => (kernel_bound hk (a j) (e i) (e l)).trans (b _ _)

end Toda.Pais
