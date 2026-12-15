module

public import TodaProduct.Canonical
public import TodaProduct.Growth

/-! Logarithmic differentiation of the locally uniform product. At zero
the logarithmic derivative is the sum of the eigenvalues, and the
operator derivative from Jacobi's formula is the Hilbert trace. -/
@[expose] public section
noncomputable section
namespace Toda.ProdDet
open Filter Topology Set
open scoped _root_.Classical

variable {m : ℂ → ℕ} {w : ℂ}

theorem canonical_logDeriv_copies (h : Summable fun μ : ℂ => (m μ : ℝ) * ‖μ‖)
    (a : canonical m w ≠ 0) :
    HasSum (fun i : Σ μ, Fin (m μ) => i.1 / (1 + w * i.1)) (logDeriv (canonical m) w) := by
  let F := fun (i : Σ μ, Fin (m μ)) (z : ℂ) => 1 + z * i.1
  have n (i) : F i w ≠ 0 :=
    fun e => a ((canonical_copies h w).unique (hasProd_zero_of_exists_eq_zero ⟨i,e⟩))
  have p (i) : HasDerivAt (F i) i.1 w := by
    simpa only [F,one_mul] using (((hasDerivAt_id' w).mul_const i.1).const_add (1:ℂ))
  have t : HasProdLocallyUniformlyOn F (canonical m) univ := canonical_locally_uniform h
  refine Complex.logDeriv_tendsto isOpen_univ (mem_univ w) t
    (.of_forall <| by unfold F; fun_prop) a |>.congr fun s => ?_
  rw [logDeriv_fun_prod (f := F) (fun i _ => n i) (fun i _ => (p i).differentiableAt)]
  exact Finset.sum_congr rfl fun i _ => congrArg (fun x => x / F i w) (p i).deriv

theorem canonical_logDeriv (h : Summable fun μ : ℂ => (m μ : ℝ) * ‖μ‖)
    (a : canonical m w ≠ 0) :
    HasSum (fun μ : ℂ => (m μ : ℂ) * (μ / (1 + w * μ))) (logDeriv (canonical m) w) := by
  refine (canonical_logDeriv_copies h a).sigma ?_
  intro μ
  simpa [nsmul_eq_mul] using hasSum_fintype (fun _ : Fin (m μ) => μ / (1 + w * μ))

theorem canonical_deriv (h : Summable fun μ : ℂ => (m μ : ℝ) * ‖μ‖) :
    HasSum (fun μ : ℂ => (m μ : ℂ) * μ) (deriv (canonical m) 0) := by
  simpa [logDeriv_apply,canonical_zero] using
    canonical_logDeriv h (show canonical m 0 ≠ 0 by rw [canonical_zero]; exact one_ne_zero)

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
  [SecondCountableTopology E] {K : E →L[ℂ] E}

theorem lidskii_of_product (h : Summable fun μ : ℂ => (mult K μ : ℝ) * ‖μ‖)
    (s : Summable K.singularValue) (e : Toda.Mult.coupling K = canonical (mult K)) :
    HasSum (fun μ : ℂ => (mult K μ : ℂ) * μ) (Schatten.trace K) := by
  have t := Toda.Mult.coupling_trace s (w := 0) (by simp)
  have f : -Toda.Mult.invR K 0 = K := by
    rw [Toda.Mult.invR,neg_neg,zero_smul,add_zero,Ring.inverse_one,
      ContinuousLinearMap.one_def,ContinuousLinearMap.id_comp]
  rw [f,e,logDeriv_apply,canonical_zero,div_one] at t
  rw [t.value]
  exact canonical_deriv h

end Toda.ProdDet
