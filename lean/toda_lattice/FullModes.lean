import ModePeak
import FockTrace
open Filter Topology
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
variable {D : Type} [Fintype D]

theorem Vanishes.iterate {x : (D → ℕ) → ℂ} (h : Vanishes x) (m : D → ℕ) (k : ℕ) :
    Vanishes (fun n => (peak m n:ℂ)^k * x n) := by
  induction k with
  | zero => simpa using h
  | succ k ih => simpa only [pow_succ',mul_assoc] using ih.focus m

theorem Vanishes.unique {x : (D → ℕ) → ℂ} (h : Vanishes x) (m : D → ℕ) : x m = 0 := by
  classical
  let u : Field D := WithLp.toLp 2 fun _ => 1
  let a := fun n => (monomial u n:ℂ) * x n
  have he : Tendsto (fun k : ℕ => ∑' n, (peak m n:ℂ)^k * a n)
      atTop (𝓝 (∑' n, if n = m then a n else 0)) := by
    have hs : Summable (fun n => ‖a n‖) := (h u).summable.norm
    refine tendsto_tsum_of_dominated_convergence hs ?_ ?_
    · intro n
      by_cases hn : n = m
      · subst n
        simp [peak]
      rw [ite_eq_right hn]
      have hl := tendsto_pow_atTop_nhds_zero_of_lt_one (peak_bounds m n).1 (peak_lt hn)
      simpa using (hl.ofReal.mul_const (a n))
    refine Eventually.of_forall fun k n => ?_
    rw [norm_mul,norm_pow,Complex.norm_real,Real.norm_eq_abs,abs_of_nonneg (peak_bounds m n).1]
    exact mul_le_of_le_one_left (norm_nonneg _)
      (pow_le_one₀ (peak_bounds m n).1 (peak_bounds m n).2)
  have hz (k : ℕ) : ∑' n, (peak m n:ℂ)^k * a n = 0 := by
    refine Eq.trans (tsum_congr fun n => ?_) ((h.iterate m k) u).tsum_eq
    exact mul_left_comm _ _ _
  simp only [hz,tsum_ite_eq] at he
  have ha : a m = 0 := tendsto_nhds_unique he tendsto_const_nhds
  have hp : 0 < monomial u m := by
    apply Finset.prod_pos
    intro j _
    change 0 < (1:ℝ)^_ / _
    positivity
  exact (mul_eq_zero.mp ha).resolve_left (Complex.ofReal_ne_zero.mpr hp.ne')

theorem vector_total (z : Space (D → ℕ))
    (h : ∀ u : Field D, inner ℂ (vector (Function.Embedding.refl _) u) z = 0) : z = 0 := by
  have hv : Vanishes (fun n => z n) := by
    intro u
    rw [← h u]
    refine (lp.hasSum_inner _ _).congr_fun fun n => ?_
    rw [RCLike.inner_apply]
    have he : vector (Function.Embedding.refl _) u n = (monomial u n:ℂ) :=
      coeff_on (Function.Embedding.refl _) u n
    rw [he,Complex.conj_ofReal,mul_comm]
  exact lp.ext (funext hv.unique)

variable {W : ℕ} {R : Type} [Fintype R] [DecidableEq R]

theorem Model.onto (m : Model (Function.Embedding.refl (Index W R → ℕ))) :
    Function.Surjective m.embed := by
  let S := LinearMap.range m.embed.toLinearMap
  have ht : S.topologicalClosure = ⊤ := by
    rw [Submodule.topologicalClosure_eq_top_iff,Submodule.eq_bot_iff]
    intro z hz
    exact vector_total z fun u => hz _ ⟨_,m.on_vector u⟩
  have hc : IsClosed (S : Set (Space (Index W R → ℕ))) :=
    m.embed.isometry.isClosedEmbedding.isClosed_range
  have he := S.topologicalClosure_minimal le_rfl hc
  rw [ht,top_le_iff] at he
  exact LinearMap.range_eq_top.mp he

end Toda.Cylinder.Sine
