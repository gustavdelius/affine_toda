module

public import TodaResolvent.RieszContour
public import Mathlib.LinearAlgebra.Eigenspace.Basic

/-! On every generalized eigenspace for a nonzero eigenvalue, K has an
inverse even if the range of K in the ambient space is not closed. -/
@[expose] public section
noncomputable section
namespace Toda.Mult

variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]

theorem kernel_lift (K : Module.End ℂ E) (c : ℂ) (hc : c ≠ 0) {n : ℕ} {x : E}
    (h : ((K - c • 1) ^ n) x = 0) :
    ∃ y, K y = x ∧ ((K - c • 1) ^ n) y = 0 := by
  let N := K - c • 1
  change (N ^ n) x = 0 at h
  change ∃ y, K y = x ∧ (N ^ n) y = 0
  induction n generalizing x with
  | zero =>
    rw [pow_zero,one_apply_eq_self] at h
    exact ⟨0,(map_zero K).trans h.symm,map_zero _⟩
  | succ n ih =>
    have t : (N ^ n) (N x) = 0 := by rw [pow_succ] at h; exact h
    obtain ⟨u,e,d⟩ := ih t
    refine ⟨c⁻¹ • (x-u),?_,?_⟩
    · rw [map_smul,map_sub,e]
      change c⁻¹ • (K x - (K x - c • x)) = x
      rw [sub_sub_cancel,inv_smul_smul₀ hc]
    · have q : (N ^ (n+1)) u = 0 := by
        rw [pow_succ']
        change N ((N ^ n) u) = 0
        rw [d,map_zero]
      rw [map_smul,map_sub,h,q,sub_zero,smul_zero]

theorem coupling_step (K : E →L[ℂ] E) (z : ℂ) (hz : z ≠ 0) (x y : E) :
    x = -K (y + z • x) ↔ K y = -(z • ((K.toLinearMap - (-z⁻¹) • 1) x)) := by
  change x = -K (y + z • x) ↔ K y = -(z • (K x - (-z⁻¹) • x))
  rw [map_add,map_smul,neg_smul,sub_neg_eq_add,smul_add,smul_inv_smul₀ hz]
  constructor
  · intro h
    have e := congrArg Neg.neg h
    rw [neg_neg] at e
    rw [eq_sub_iff_add_eq.mpr e.symm]
    abel
  · intro h
    rw [h]
    abel

theorem coupling_tower (K : E →L[ℂ] E) (z : ℂ) (hz : z ≠ 0) (x : E) (n : ℕ) :
    Riesz.tower (fun u v => u = -K (v + z • u)) n x ↔
      ((K.toLinearMap - (-z⁻¹) • 1) ^ n) x = 0 := by
  let N := K.toLinearMap - (-z⁻¹) • 1
  change _ ↔ (N ^ n) x = 0
  induction n generalizing x with
  | zero => simp [Riesz.tower]
  | succ n ih =>
    rw [Riesz.tower,pow_succ]
    change _ ↔ (N ^ n) (N x) = 0
    constructor
    · rintro ⟨y,e,p⟩
      have h := (ih y).mp p
      have q : (N ^ n) (K y) = 0 := by
        have a : K y = N y + (-z⁻¹) • y := (sub_add_cancel _ _).symm
        have b : (N ^ n) (N y) = N ((N ^ n) y) := by
          change (N ^ n * N) y = (N * N ^ n) y
          rw [← pow_succ,← pow_succ']
        rw [a,map_add,map_smul,b,h,map_zero,smul_zero,add_zero]
      rw [(coupling_step K z hz x y).mp e,map_neg,map_smul,neg_eq_zero] at q
      exact (smul_eq_zero.mp q).resolve_left hz
    · intro h
      obtain ⟨y,e,p⟩ := kernel_lift K.toLinearMap (-z⁻¹) (neg_ne_zero.mpr (inv_ne_zero hz))
        (n := n) (x := -(z • N x)) (by change (N ^ n) _ = 0; rw [map_neg,map_smul,h,smul_zero,neg_zero])
      exact ⟨y,(coupling_step K z hz x y).mpr e,(ih y).mpr p⟩

theorem coupling_root (K : E →L[ℂ] E) (z : ℂ) (hz : z ≠ 0) (x : E) :
    (∃ n, Riesz.tower (fun u v => u = -K (v + z • u)) n x) ↔
      x ∈ Module.End.maxGenEigenspace K.toLinearMap (-(z⁻¹)) := by
  rw [Module.End.mem_maxGenEigenspace]
  exact exists_congr fun n => coupling_tower K z hz x n

end Toda.Mult
