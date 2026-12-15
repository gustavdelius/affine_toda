module

public import LeeYang.Blocks

/-! Sinh-Gordon (prp-defect-fusion-k, part 2). A unit of the h=2 block
corresponds to three units of the h=6 block. -/

@[expose] public section
noncomputable section
namespace Toda.Boundary
open Complex Toda.LeeYang
open scoped Real

def unitBlock (x z : ℂ) := B (3*x) z
def T (δ z : ℂ) := -I / unitBlock 1 (z-δ)
def Tbar (δ z : ℂ) := I / unitBlock 1 (z+δ)

def dirichletSinh (b E z : ℂ) :=
  unitBlock 1 z * unitBlock (2-b/2) z * unitBlock (1+b/2) z /
    (unitBlock (1-E) z * unitBlock (1+E) z)

def reflectionSinh (b E F z : ℂ) :=
  dirichletSinh b E z / (unitBlock (1-F) z * unitBlock (1+F) z)

theorem transmission_crossed (δ z : ℂ) : T δ (π*I-z) = Tbar δ z := by
  unfold T Tbar unitBlock
  rw [show (π:ℂ)*I-z-δ = π*I-(z+δ) by ring, block_crossing,
    show (6:ℂ)-3*1 = 3*1 by norm_num, neg_div_neg_eq]

theorem sinh_fusion (b E δ z : ℂ) :
    Tbar δ z * dirichletSinh b E z * T δ z =
      reflectionSinh b E (2*I*δ/π) z := by
  have hp : (π : ℂ) ≠ 0 := by exact_mod_cast Real.pi_ne_zero
  have he := Toda.LeeYang.shift 3 (3*(2*I*δ/π)) z
  unfold pair at he
  have hs : 3*(2*I*δ/π)*d = -δ := by
    unfold d
    field_simp
    linear_combination 6 * δ * I_sq
  rw [hs, ← sub_eq_add_neg, sub_neg_eq_add,
      show 3 + 3*(2*I*δ/π) = 3*(1+2*I*δ/π) by ring,
      show 3 - 3*(2*I*δ/π) = 3*(1-2*I*δ/π) by ring] at he
  unfold Tbar T reflectionSinh unitBlock
  rw [mul_right_comm, div_mul_div_comm, mul_neg, I_mul_I, neg_neg, mul_comm (B _ (z+δ)),
    mul_one (3 : ℂ), he, mul_comm (B _ z), one_div, inv_mul_eq_div]

end Toda.Boundary
