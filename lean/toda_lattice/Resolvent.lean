import SmallCoupling

open Matrix Finset Toda.Newton
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Mode

variable {W : ℕ} {r s : ℝ}

def op (W : ℕ) (r : ℝ) := laplacian 0 W + r • (1 : Matrix (Site 0 W) (Site 0 W) ℝ)

theorem op_network (W : ℕ) (hr : 0 ≤ r) : Network (op W r) := by
  have h := network 0 W
  refine ⟨h.pd.add_posSemidef (PosSemidef.one.smul hr), ?_, ?_⟩
  · intro i j hij
    simpa [op, Matrix.one_apply, hij] using h.off i j hij
  · intro i
    simp only [op, Matrix.add_apply, sum_add_distrib]
    exact add_nonneg (h.rows i) (sum_nonneg fun j _ => by
      simp [Matrix.one_apply]; split <;> simp [hr])

def coord (i : Fin (W+1)) := (i.val:ℝ)+1
def width (W : ℕ) : ℝ := W+2

def kernel (r : ℝ) (i j : Fin (W+1)) := (op W r)⁻¹ (0,i) (0,j)

theorem kernel_nonneg (hr : 0 ≤ r) (i j : Fin (W+1)) : 0 ≤ kernel r i j :=
  green_nonneg (op_network W hr) _ _

theorem kernel_antitone (hr : 0 ≤ r) (hrs : r ≤ s) (i j : Fin (W+1)) :
    kernel s i j ≤ kernel r i j := by
  let f := fun t => fun k : Site 0 W => (op W t)⁻¹ k (0,j)
  suffices hh : ∀ x, 0 ≤ (f r - f s) x from sub_nonneg.mp (hh (0,i))
  apply comparison (op_network W hr)
  intro x _
  have he (t : ℝ) (ht : 0 ≤ t) : (laplacian 0 W *ᵥ f t) x + t * f t x =
      if x = (0,j) then 1 else 0 := by
    have hh := green_column (op_network W ht) (0,j) x
    change (op W t *ᵥ f t) x = _ at hh
    rwa [op, add_mulVec, smul_mulVec, one_mulVec, Pi.add_apply, Pi.smul_apply, smul_eq_mul] at hh
  have hn : 0 ≤ f s x := green_nonneg (op_network W (hr.trans hrs)) _ _
  rw [mulVec_sub, Pi.sub_apply, op, add_mulVec, smul_mulVec, one_mulVec, Pi.add_apply,
    Pi.smul_apply, smul_eq_mul, add_mulVec, smul_mulVec, one_mulVec, Pi.add_apply,
    Pi.smul_apply, smul_eq_mul]
  linarith [he r hr, he s (hr.trans hrs), mul_le_mul_of_nonneg_right hrs hn]

theorem op_at (r : ℝ) (f : Site 0 W → ℝ) (i : Fin (W+1)) :
    (op W r *ᵥ f) (0,i) = (2+r) * f (0,i) - leftValue f 0 i - rightValue f 0 i := by
  rw [op, add_mulVec, smul_mulVec, one_mulVec, Pi.add_apply, Pi.smul_apply, smul_eq_mul,
    laplacian_at]
  rw [show (0:Time 0)+1 = 0 by decide, show (0:Time 0)-1 = 0 by decide]
  ring

theorem kernel_unique (hr : 0 ≤ r) (j : Fin (W+1)) (f : ℝ → ℝ)
    (hl : f 0 = 0) (hu : f (width W) = 0)
    (he : ∀ i : Fin (W+1), (2+r) * f (coord i) - f (coord i - 1) - f (coord i + 1) =
      if i = j then 1 else 0) (i : Fin (W+1)) :
    kernel r i j = f (coord i) := by
  let g := fun x : Site 0 W => f (coord x.2)
  have h1 (k : Fin (W+1)) : leftValue g 0 k = f (coord k - 1) := by
    cases k using Fin.cases <;> simp [leftValue,g,coord,hl]
  have h2 (k : Fin (W+1)) : rightValue g 0 k = f (coord k + 1) := by
    cases k using Fin.lastCases with
    | last =>
      simp only [rightValue, Fin.lastCases_last, coord, Fin.val_last]
      rw [show (W:ℝ)+1+1 = width W by unfold width; ring, hu]
    | cast k => simp [rightValue,g,coord]
  have hh : (fun x => (op W r)⁻¹ x (0,j)) = g := by
    apply Matrix.mulVec_injective_iff_isUnit.mpr (op_network W hr).pd.isUnit
    funext x
    rcases x with ⟨t,k⟩
    rw [show t = 0 by apply Fin.ext; simp, green_column (op_network W hr), op_at, h1, h2]
    simpa [g] using (he k).symm
  exact congrFun hh (0,i)

end Toda.Cylinder.Mode
