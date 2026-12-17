module

public import TodaClassical.Roots
public import Mathlib.Analysis.InnerProductSpace.PiL2
public import Mathlib.LinearAlgebra.Dual.Lemmas
public import Mathlib.Tactic.Linarith

/-! Isometric coordinates for the Part IX species interface. -/

@[expose] public section
noncomputable section
namespace Toda.Classical
open Module Matrix
open scoped Real
variable {h : ℕ} [NeZero h]

def total (h : ℕ) [NeZero h] : Dual ℝ (EuclideanSpace ℝ (ZMod h)) where
  toFun x := ∑ j, x j
  map_add' x y := by simp [Finset.sum_add_distrib]
  map_smul' c x := by simp [Finset.mul_sum]

abbrev physical (h : ℕ) [NeZero h] := LinearMap.ker (total h)

theorem physical_rank (h : ℕ) [NeZero h] : finrank ℝ (physical h) = h-1 := by
  have hn : total h ≠ 0 := by
    intro e
    have he := LinearMap.congr_fun e (WithLp.toLp 2 (fun _ => (1:ℝ)))
    simp [total, ZMod.card, NeZero.ne h] at he
  have e := Dual.finrank_ker_add_one_of_ne_zero hn
  rw [finrank_euclideanSpace, ZMod.card] at e
  unfold physical
  omega

def coordinates (h : ℕ) [NeZero h] : physical h ≃ₗᵢ[ℝ] EuclideanSpace ℝ (Fin (h-1)) :=
  ((stdOrthonormalBasis ℝ (physical h)).reindex (finCongr (physical_rank h))).repr

def physicalRoot (j : ZMod h) : physical h :=
  ⟨WithLp.toLp 2 (root j), root_mem j⟩

def chargeRoot (j : ZMod h) : EuclideanSpace ℝ (Fin (h-1)) :=
  coordinates h (physicalRoot j)

theorem charge_balance (h : ℕ) [NeZero h] :
    ∑ j : ZMod h, chargeRoot j = 0 := by
  have e : ∑ j : ZMod h, physicalRoot j = 0 := by
    apply Subtype.ext
    rw [Submodule.coe_sum]
    apply (EuclideanSpace.equiv (ZMod h) ℝ).injective
    rw [map_sum]
    exact balance ℝ h
  unfold chargeRoot
  rw [← map_sum, e, map_zero]

theorem charge_sq (hh : 2 ≤ h) (j : ZMod h) : ‖chargeRoot j‖^2 = 2 := by
  rw [chargeRoot, LinearIsometryEquiv.norm_map]
  change ‖(WithLp.toLp 2 (root j) : EuclideanSpace ℝ (ZMod h))‖^2 = _
  rw [EuclideanSpace.real_norm_sq_eq]
  simpa only [pow_two, dotProduct] using length_sq (K := ℝ) j hh

def marks (_ : ZMod h) : ℝ := (1 : ℕ)

theorem species_bounds (hh : 2 ≤ h) :
    (∀ j : ZMod h, 0 ≤ marks j) ∧ (∀ j : ZMod h, ‖chargeRoot j‖^2 ≤ 2) :=
  ⟨fun _ => by simp [marks], fun j => (charge_sq hh j).le⟩

theorem small_charges (hh : 2 ≤ h) (β : ℝ) (hb : β^2 < 2*π) (j : ZMod h) :
    ‖β • chargeRoot j‖^2 < 4*π := by
  rw [norm_smul, Real.norm_eq_abs, mul_pow, sq_abs, charge_sq hh]
  linarith

end Toda.Classical
