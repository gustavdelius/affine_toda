module

public import Mathlib.Analysis.Complex.LocallyUniformLimit
public import Mathlib.Analysis.Meromorphic.Order
public import Mathlib.Analysis.Normed.Module.MultipliableUniformlyOn
public import Mathlib.Topology.Algebra.InfiniteSum.Real

/-! Canonical products of genus zero. Repeating each parameter a finite
number of times permits the ordinary product criterion to be used before
grouping the terms. Vanishing factors are allowed throughout. -/
@[expose] public section
noncomputable section
namespace Toda.ProdDet
open Filter Topology Set
open scoped _root_.Classical

def canonical (m : ℂ → ℕ) (z : ℂ) : ℂ := ∏' μ : ℂ, (1 + z * μ) ^ m μ

theorem canonical_zero (m : ℂ → ℕ) : canonical m 0 = 1 := by
  simp [canonical]

variable {m : ℂ → ℕ} (h : Summable fun μ : ℂ => (m μ : ℝ) * ‖μ‖)
include h

theorem copies_sum : Summable fun i : Σ μ, Fin (m μ) => ‖i.1‖ := by
  refine (summable_sigma_of_nonneg (fun _ => norm_nonneg _)).mpr
    ⟨fun _ => (hasSum_fintype _).summable,?_⟩
  simpa only [tsum_fintype,Finset.sum_const,Finset.card_univ,Fintype.card_fin,nsmul_eq_mul] using h

theorem scaled_sum (z : ℂ) : Summable fun i : Σ μ, Fin (m μ) => ‖z * i.1‖ := by
  simp_rw [norm_mul]
  exact (copies_sum h).mul_left _

theorem grouped (z : ℂ) :
    HasProd (fun μ : ℂ => (1 + z * μ) ^ m μ)
      (∏' i : Σ μ, Fin (m μ), (1 + z * i.1)) := by
  refine (multipliable_one_add_of_summable (scaled_sum h z)).hasProd.sigma ?_
  intro μ
  simpa using hasProd_fintype (fun _ : Fin (m μ) => 1 + z * μ)

theorem canonical_prod (z : ℂ) :
    HasProd (fun μ : ℂ => (1 + z * μ) ^ m μ) (canonical m z) :=
  (grouped h z).multipliable.hasProd

theorem canonical_copies (z : ℂ) :
    HasProd (fun i : Σ μ, Fin (m μ) => 1 + z * i.1) (canonical m z) := by
  rw [canonical,(grouped h z).tprod_eq]
  exact (multipliable_one_add_of_summable (scaled_sum h z)).hasProd

theorem canonical_locally_uniform :
    HasProdLocallyUniformlyOn (fun (i : Σ μ, Fin (m μ)) (z : ℂ) => 1 + z * i.1)
      (canonical m) univ := by
  apply hasProdLocallyUniformlyOn_of_forall_compact isOpen_univ
  intro K _ k
  obtain ⟨C,c⟩ := k.exists_bound_of_continuousOn (continuousOn_id (s := K))
  refine (Summable.hasProdUniformlyOn_one_add (f := fun (i : Σ μ, Fin (m μ)) (z : ℂ) => z * i.1)
    k ((copies_sum h).mul_left C) ?_ (fun _ => continuousOn_id.mul continuousOn_const)).congr_right ?_
  · filter_upwards with i z hz
    rw [norm_mul]
    exact mul_le_mul_of_nonneg_right (c z hz) (norm_nonneg _)
  · exact fun z _ => (canonical_copies h z).tprod_eq

theorem canonical_entire : AnalyticOnNhd ℂ (canonical m) univ := by
  have t := canonical_locally_uniform h
  unfold HasProdLocallyUniformlyOn at t
  refine (t.differentiableOn ?_ isOpen_univ).analyticOnNhd isOpen_univ
  filter_upwards with s
  fun_prop

theorem canonical_ne_zero {z : ℂ} (p : ∀ μ, m μ ≠ 0 → 1 + z * μ ≠ 0) :
    canonical m z ≠ 0 := by
  rw [← (canonical_copies h z).tprod_eq]
  exact tprod_one_add_ne_zero_of_summable (fun i => p i.1 (Nat.ne_of_gt (Fin.pos i.2)))
    (scaled_sum h z)

theorem canonical_split (a : ℂ) :
    ∃ n : ℂ → ℕ, Summable (fun μ => (n μ : ℝ) * ‖μ‖) ∧ n a = 0 ∧
      ∀ z, canonical m z = canonical n z * (1 + z * a) ^ m a := by
  let n := fun μ => if μ = a then 0 else m μ
  have s : Summable (fun μ => (n μ : ℝ) * ‖μ‖) := by
    refine h.of_nonneg_of_le (fun _ => by positivity) (fun μ => ?_)
    apply mul_le_mul_of_nonneg_right _ (norm_nonneg _)
    exact_mod_cast (show n μ ≤ m μ by by_cases e : μ = a <;> simp [n,e])
  refine ⟨n,s,by simp [n],fun z => ?_⟩
  refine eq_mul_of_hasProd_ite (canonical_prod h z) a _ ?_
  apply (canonical_prod s z).congr_fun
  intro μ
  by_cases e : μ = a <;> simp [n,e]

theorem canonical_order {z : ℂ} (hz : z ≠ 0) :
    meromorphicOrderAt (canonical m) z = (m (-(z⁻¹)) : WithTop ℤ) := by
  let a := -(z⁻¹)
  have na : a ≠ 0 := neg_ne_zero.mpr (inv_ne_zero hz)
  obtain ⟨n,s,zero,split⟩ := canonical_split h a
  have p : canonical n z ≠ 0 := by
    apply canonical_ne_zero s
    intro μ hm e
    have u : μ = a := by
      unfold a
      apply mul_left_cancel₀ hz
      rw [mul_neg,mul_inv_cancel₀ hz]
      exact eq_neg_of_add_eq_zero_left ((add_comm _ _).trans e)
    exact hm (u ▸ zero)
  have c : AnalyticAt ℂ (fun w => canonical n w * a ^ m a) z :=
    (canonical_entire s z (mem_univ z)).mul (analyticAt_const (v := a ^ m a))
  have q : canonical m = (fun w => canonical n w * a ^ m a) * ((· - z) ^ m a) := by
    funext w
    rw [split,Pi.mul_apply,Pi.pow_apply,mul_assoc,← mul_pow]
    have l : 1 + w * a = a * (w-z) := by unfold a; field_simp; ring
    rw [l]
  rw [q,meromorphicOrderAt_mul_of_ne_zero c (mul_ne_zero p (pow_ne_zero _ na)),
    meromorphicOrderAt_pow_id_sub_const]

end Toda.ProdDet
