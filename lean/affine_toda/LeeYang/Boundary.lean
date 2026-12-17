module

public import LeeYang.Bulk

@[expose] public section

/-! The identity boundary, the family Φ(b) and fusion with the defect. -/
open Complex Filter Topology
open scoped Real
noncomputable section
namespace Toda.LeeYang

def KId (z : ℂ) := B 1 z * B 3 z / B 4 z
def K (b z : ℂ) := KId z * (B (1-b) z)⁻¹ * B (1+b) z * B (5-b) z * (B (5+b) z)⁻¹

theorem KId_meromorphic : Meromorphic KId :=
  ((block_meromorphic 1).mul (block_meromorphic 3)).div (block_meromorphic 4)

theorem K_meromorphic (b : ℂ) : Meromorphic (K b) :=
  (((KId_meromorphic.mul (block_meromorphic (1-b)).inv).mul
    (block_meromorphic (1+b))).mul (block_meromorphic (5-b))).mul
    (block_meromorphic (5+b)).inv

theorem KId_off (p : ℂ) : ∀ᶠ z in 𝓝[≠] p, KId z ≠ 0 := by
  filter_upwards [block_off 1 p, block_off 3 p, block_off 4 p] with z h k l
  exact div_ne_zero (mul_ne_zero h k) l

theorem KId_neg (z : ℂ) : KId (-z) = (KId z)⁻¹ := by
  unfold KId
  simp only [rapidity_neg, div_eq_mul_inv, mul_inv, inv_inv]

theorem KId_unitarity (p : ℂ) : ∀ᶠ z in 𝓝[≠] p, KId z * KId (-z) = 1 := by
  filter_upwards [KId_off p] with z h
  rw [KId_neg, mul_inv_cancel₀ h]

theorem KId_pair (s z : ℂ) : pair KId s z =
    (B (1+s) z * B (1-s) z) * (B (3+s) z * B (3-s) z) / (B (4+s) z * B (4-s) z) := by
  rw [← shift, ← shift, ← shift]
  unfold pair KId
  rw [div_mul_div_comm]
  ring

theorem KId_bootstrap (p : ℂ) :
    ∀ᶠ z in 𝓝[≠] p, KId z = KId (z+2*d) * S (2*z) * KId (z-2*d) := by
  filter_upwards [block_off 1 p, block_off 2 p, block_off 4 p, block_off 5 p,
    block_six p] with z h₁ h₂ h₄ h₅ h₆
  rw [mul_right_comm]
  change KId z = pair KId 2 z * S (2*z)
  rw [KId_pair, S_double]
  norm_num
  rw [param_neg, h₆]
  unfold KId
  field_simp

theorem KId_crossing (p : ℂ) :
    ∀ᶠ z in 𝓝[≠] p, KId (π*I/2-z) = S (2*z) * KId (π*I/2+z) := by
  filter_upwards [block_off 1 p, block_off 2 p, block_off 4 p, block_off 5 p,
    block_six p, block_zero p] with z h₁ h₂ h₄ h₅ h₆ h₀
  have e : S (2*z) * pair KId 3 z = 1 := by
    rw [KId_pair, S_double]
    norm_num
    rw [param_neg, h₆, h₀, show (7:ℂ) = 12-5 by norm_num, complement]
    field_simp
  unfold pair at e
  rw [show z-3*d = -(π*I/2-z) by unfold d; ring,
      show z+3*d = π*I/2+z by unfold d; ring, KId_neg, ← mul_assoc] at e
  by_cases h : KId (π*I/2-z) = 0
  · simp [h] at e
  exact ((mul_inv_eq_one₀ h).mp e).symm

/-- The opposite sign fails on every sufficiently small deleted neighbourhood. -/
theorem wrong_sign (p : ℂ) :
    ∀ᶠ z in 𝓝[≠] p, -KId z ≠ (-KId (z+2*d)) * S (2*z) * (-KId (z-2*d)) := by
  filter_upwards [KId_off p, KId_bootstrap p] with z h e
  rw [neg_mul, neg_mul_neg, ← e]
  exact neg_ne_self.mpr h

theorem fusion (b z : ℂ) : Tbar b z * KId z * T b z = K b z := by
  have h := S_pair (3-b) z
  rw [show 2+(3-b) = 5-b by ring, show 2-(3-b) = -(1-b) by ring,
      show 4+(3-b) = 12-(5+b) by ring, show 4-(3-b) = 1+b by ring, param_neg, complement] at h
  unfold Tbar T K
  rw [mul_right_comm]
  change pair S (3-b) z * KId z = _
  rw [h]
  ring

theorem K_zero (p : ℂ) : ∀ᶠ z in 𝓝[≠] p, K 0 z = KId z := by
  filter_upwards [block_off 1 p, block_off 5 p] with z h k
  simp only [K, sub_zero, add_zero]
  field_simp

theorem K_minus_two (p : ℂ) : ∀ᶠ z in 𝓝[≠] p,
    K (-2) z = (B 3 z)⁻¹ * (B 4 z)⁻¹ * (B 5 z)⁻¹ := by
  filter_upwards [block_off 1 p, block_off 3 p] with z h k
  unfold K KId
  norm_num
  rw [param_neg, show (7:ℂ) = 12-5 by norm_num, complement]
  field_simp

theorem K_unitarity (b p : ℂ) : ∀ᶠ z in 𝓝[≠] p, K b z * K b (-z) = 1 := by
  filter_upwards [T_unitarity b p, Tbar_unitarity b p, KId_unitarity p] with z ht hb hk
  rw [← fusion, ← fusion, show Tbar b z * KId z * T b z * (Tbar b (-z) * KId (-z) * T b (-z)) =
    (T b z * Tbar b (-z)) * (Tbar b z * T b (-z)) * (KId z * KId (-z)) by ring, ht, hb, hk]
  norm_num

theorem K_crossing (b p : ℂ) :
    ∀ᶠ z in 𝓝[≠] p, K b (π*I/2-z) = S (2*z) * K b (π*I/2+z) := by
  filter_upwards [KId_crossing p] with z hk
  rw [← fusion, ← fusion, hk, show π*I/2-z = π*I-(π*I/2+z) by ring,
      T_crossing, Tbar_crossing]
  ring

theorem K_bootstrap (b p : ℂ) :
    ∀ᶠ z in 𝓝[≠] p, K b z = K b (z+2*d) * S (2*z) * K b (z-2*d) := by
  filter_upwards [KId_bootstrap p, T_bootstrap b p, Tbar_bootstrap b p] with z hk ht hb
  simp only [← fusion]
  rw [hk, ← ht, ← hb]
  ring

end Toda.LeeYang
