module

public import TodaFluctuation.CyclicField
public import Mathlib.LinearAlgebra.LinearIndependent.Basic

/-! The physical Fourier channels remain independent after reconstruction. -/
@[expose] public section
noncomputable section
namespace Toda.Cyclic
open Toda.Classical ZMod AddChar

theorem independent {h : ℕ} [NeZero h] {I : Type*} {b : I → ZMod h}
    (hi : Function.Injective b) (hn : ∀ i, b i ≠ 0) :
    LinearIndependent ℂ (fun i => channel (b i)) := by
  let w := fun i => channel (b i) 0
  have e : (fun i => channel (b i)) = w • (wave ∘ b) := by
    funext i j
    change channel (b i) j = channel (b i) 0 * wave (b i) j
    simp only [channel, wave, sub_eq_add_neg, mul_add, mul_neg, mul_one, mul_zero,
      map_add_eq_mul, map_neg_eq_inv, map_zero_eq_one]
    ring
  rw [e]
  exact ((wave_basis_independent h).comp b hi).smul_of_isRightRegular
    (w := w) (fun i => (isUnit_iff_ne_zero.mpr (channel_ne _ 0 (hn i))).isRegular.right)

end Toda.Cyclic
