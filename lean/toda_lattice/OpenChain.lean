import WeakKernel
import DiagonalTrace
open MeasureTheory ProbabilityTheory Filter Topology ContinuousLinearMap
open scoped ENNReal InnerProductSpace ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer.Factor
variable {D : Type} [Fintype D] (m : Factor D) {ν : Measure (Field D)} [IsProbabilityMeasure ν]

abbrev pathMeasure (ν : Measure (Field D)) (n : ℕ) :=
  Measure.pi fun _ : Fin (n+1) => ν

def links {n : ℕ} (x : Fin (n+1) → Field D) :=
  ∏ i : Fin n, m.kernel (x i.succ) (x i.castSucc)

def chain {n : ℕ} (p q : Field D) (x : Fin (n+1) → Field D) :=
  m.plane q (x 0) * m.links x * conj (m.bar.plane p (x (Fin.last n)))

theorem links_cons {n : ℕ} (y : Field D) (x : Fin (n+1) → Field D) :
    m.links (n := n+1) (Fin.cons y x) = m.kernel (x 0) y * m.links x := by
  rw [links,Fin.prod_univ_succ]
  simp [links,Fin.castSucc_succ]

theorem chain_cons {n : ℕ} (p q y : Field D) (x : Fin (n+1) → Field D) :
    m.chain (n := n+1) p q (Fin.cons y x) =
    m.kernel (x 0) y * (m.plane q y * (m.links x * conj (m.bar.plane p (x (Fin.last n))))) := by
  rw [chain,links_cons,Fin.cons_zero,Fin.cons_last]
  ring

theorem links_cont (n : ℕ) : Continuous (fun x : Fin (n+1) → Field D => m.links x) := by
  have h := m.cont
  unfold links kernel
  fun_prop

theorem links_bound {n : ℕ} (x : Fin (n+1) → Field D) : ‖m.links x‖ ≤ 1 := by
  rw [links,norm_prod]
  apply Finset.prod_le_one₀ (fun _ _ => norm_nonneg _)
  intro i _
  simp only [kernel,norm_mul,Complex.norm_real,Real.norm_eq_abs,abs_of_pos (Real.exp_pos _)]
  refine (mul_le_of_le_one_right (by positivity) (m.bound _)).trans ?_
  exact (mul_le_of_le_one_left (Real.exp_pos _).le (m.bound _)).trans
    (Real.exp_le_one_iff.mpr (by have := sq_nonneg (‖x i.succ - x i.castSucc‖); linarith))

theorem chain_bound {n : ℕ} (p q : Field D) (x : Fin (n+1) → Field D) :
    ‖m.chain p q x‖ ≤ 1 := by
  rw [chain,norm_mul,norm_mul,RCLike.norm_conj]
  exact (mul_le_of_le_one_right (by positivity) (m.bar.bound_plane _ _)).trans
    ((mul_le_of_le_one_left (norm_nonneg _) (m.bound_plane _ _)).trans (m.links_bound x))

theorem chain_cont (n : ℕ) :
    Continuous (fun z : (Field D × Field D) × (Fin (n+1) → Field D) =>
      m.chain z.1.1 z.1.2 z.2) := by
  have ha := m.cont
  have hb := m.bar.cont
  have hc := m.links_cont n
  unfold chain plane vertex
  fun_prop

theorem path_cons {n : ℕ} (f : (Fin (n+1) → Field D) → ℂ) :
    (∫ z, f z ∂pathMeasure ν n) =
      ∫ z : Field D × (Fin n → Field D), f (Fin.cons z.1 z.2)
        ∂ν.prod (Measure.pi (fun _ : Fin n => ν)) := by
  unfold pathMeasure
  rw [← (measurePreserving_piFinSuccAbove (fun _ : Fin (n+1) => ν) 0).symm.integral_comp']
  simp only [MeasurableEquiv.piFinSuccAbove_symm_apply,Fin.insertNthEquiv,
    Equiv.coe_fn_mk,Fin.insertNth_zero,cast_eq]

end Toda.Transfer.Factor
