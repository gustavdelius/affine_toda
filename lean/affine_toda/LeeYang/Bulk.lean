module

public import LeeYang.Blocks

@[expose] public section

/-! The bulk amplitude and its two translated transmission amplitudes. -/
open Complex Filter Topology
open scoped Real
noncomputable section
namespace Toda.LeeYang

/-- The book's f_{2/3}. -/
def S (z : ℂ) := (sinh z + I * sin (π * (2/3 : ℂ))) / (sinh z - I * sin (π * (2/3 : ℂ)))
def T (b z : ℂ) := S (z - (3-b)*d)
def Tbar (b z : ℂ) := S (z + (3-b)*d)

theorem coupling : I * sin (π * (2/3 : ℂ)) = sinh (2*d) := by
  rw [mul_comm I, ← sinh_mul_I, show (π:ℂ)*(2/3)*I = -(2*d)+π*I by unfold d; ring,
    sinh_add_pi_mul_I, sinh_neg, neg_neg]

theorem S_formula (z : ℂ) : S z = (sinh z + sinh (2*d)) / (sinh z - sinh (2*d)) := by
  unfold S
  rw [coupling]

private theorem factor (z w : ℂ) :
    sinh z + sinh w = 2 * (sinh ((z+w)/2) * cosh ((z-w)/2)) := by
  have h (x y : ℂ) : sinh (x+y) + sinh (x-y) = 2 * (sinh x * cosh y) := by
    rw [sinh_add, sinh_sub]; ring
  rw [← h, show (z+w)/2+(z-w)/2 = z by ring, show (z+w)/2-(z-w)/2 = w by ring]

theorem S_blocks (z : ℂ) : S z = -(B 2 z * B 4 z) := by
  rw [S_formula, factor, sub_eq_add_neg (sinh z), ← sinh_neg, factor,
    show (4:ℂ) = -2 + 6 by norm_num, half_block, mul_neg, neg_neg]
  unfold B
  rw [div_mul_div_comm, mul_div_mul_left _ _ (by norm_num : (2:ℂ) ≠ 0)]
  ring_nf

theorem S_meromorphic : Meromorphic S := by
  rw [show S = -(B 2 * B 4) from funext S_blocks]
  exact ((block_meromorphic 2).mul (block_meromorphic 4)).neg

theorem S_off (p : ℂ) : ∀ᶠ z in 𝓝[≠] p, S z ≠ 0 := by
  filter_upwards [block_off 2 p, block_off 4 p] with z h k
  rw [S_blocks]
  exact neg_ne_zero.mpr (mul_ne_zero h k)

theorem S_neg (z : ℂ) : S (-z) = (S z)⁻¹ := by
  rw [S_blocks, S_blocks, rapidity_neg, rapidity_neg, inv_neg, mul_inv]

theorem S_unitarity (p : ℂ) : ∀ᶠ z in 𝓝[≠] p, S z * S (-z) = 1 := by
  filter_upwards [S_off p] with z h
  rw [S_neg, mul_inv_cancel₀ h]

theorem S_crossing (z : ℂ) : S (π*I-z) = S z := by
  rw [S_formula, S_formula, show π*I-z = -z+π*I by ring, sinh_add_pi_mul_I, sinh_neg, neg_neg]

theorem S_pair (s z : ℂ) : pair S s z =
    B (2+s) z * B (2-s) z * (B (4+s) z * B (4-s) z) := by
  rw [← shift, ← shift]
  unfold pair
  rw [S_blocks, S_blocks]; ring

theorem S_bootstrap (p : ℂ) : ∀ᶠ z in 𝓝[≠] p, S (z+2*d) * S (z-2*d) = S z := by
  filter_upwards [block_zero p, block_six p] with z h k
  change pair S 2 z = _
  rw [S_pair, S_blocks]
  norm_num
  rw [h, k]; ring

theorem S_double (z : ℂ) : S (2*z) = -(B 1 z * B 2 z / (B 5 z * B 4 z)) := by
  have h := double_block 1 z
  have k := double_block 2 z
  norm_num at h k
  rw [S_blocks, h, k, show (7:ℂ) = 12-5 by norm_num, complement,
    show (8:ℂ) = 12-4 by norm_num, complement, div_eq_mul_inv, mul_inv]
  ring

theorem T_crossing (b z : ℂ) : Tbar b (π*I-z) = T b z := by
  unfold Tbar T
  rw [show π*I-z+(3-b)*d = π*I-(z-(3-b)*d) by ring, S_crossing]

theorem Tbar_crossing (b z : ℂ) : T b (π*I-z) = Tbar b z := by
  unfold Tbar T
  rw [show π*I-z-(3-b)*d = π*I-(z+(3-b)*d) by ring, S_crossing]

theorem T_unitarity (b p : ℂ) : ∀ᶠ z in 𝓝[≠] p, T b z * Tbar b (-z) = 1 := by
  filter_upwards [(translate p (-((3-b)*d))).eventually (S_unitarity _)] with z h
  simpa only [T, Tbar, sub_eq_add_neg, neg_add, neg_neg] using h

theorem Tbar_unitarity (b p : ℂ) : ∀ᶠ z in 𝓝[≠] p, Tbar b z * T b (-z) = 1 := by
  filter_upwards [(translate p ((3-b)*d)).eventually (S_unitarity _)] with z h
  simpa only [T, Tbar, sub_eq_add_neg, neg_add] using h

theorem T_bootstrap (b p : ℂ) : ∀ᶠ z in 𝓝[≠] p, T b (z+2*d) * T b (z-2*d) = T b z := by
  filter_upwards [(translate p (-((3-b)*d))).eventually (S_bootstrap _)] with z h
  unfold T
  convert h using 1
  ring_nf

theorem Tbar_bootstrap (b p : ℂ) :
    ∀ᶠ z in 𝓝[≠] p, Tbar b (z+2*d) * Tbar b (z-2*d) = Tbar b z := by
  filter_upwards [(translate p ((3-b)*d)).eventually (S_bootstrap _)] with z h
  unfold Tbar
  convert h using 1
  ring_nf

end Toda.LeeYang
