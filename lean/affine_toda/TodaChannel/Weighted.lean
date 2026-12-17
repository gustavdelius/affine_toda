module

public import TodaChannel.Orders

@[expose] public section
noncomputable section
namespace Toda.Channel
open Filter Topology Complex MeasureTheory Set Toda.Sector

variable {a c t M : ℝ} {w z b : ℂ}

variable {X : ℂ → ℂ} {ζ : ℂ}

theorem simple_log_pole (h : RationalLevel X) (hz : meromorphicOrderAt X ζ ≠ 0) :
    meromorphicOrderAt (logDeriv X) ζ = -1 := by
  obtain ⟨S,n,f⟩ := h.factors
  exact meromorphicOrderAt_logDeriv_eq_neg_one hz (by rw [factor_order f]; simp)

theorem order_limit (h : RationalLevel X) (D : Divisor X) (hz : ζ ∈ lower D) :
    Tendsto (fun k => (k-ζ) * logDeriv X k) (𝓝[≠] ζ) (𝓝 (D.ord (I*ζ) : ℂ)) := by
  obtain ⟨S,n,f⟩ := h.factors
  have en : n ζ = D.ord (I*ζ) := WithTop.coe_inj.mp
    ((factor_order f ζ).symm.trans (lower_order D ζ))
  have mem : ζ ∈ S := by
    apply (f.1 _).mpr
    intro e
    apply ((lower_iff D _).mp hz).2
    rw [factor_order f,e,WithTop.coe_zero]
  have lim (w : ℂ) : Tendsto (fun k => (k-ζ) * ((n w:ℂ) * (1/(k-w)))) (𝓝[≠] ζ)
      (𝓝 (if ζ = w then (n w:ℂ) else 0)) := by
    by_cases e : ζ = w
    · subst w
      rw [ite_eq_left rfl]
      refine tendsto_const_nhds.congr' ?_
      filter_upwards [self_mem_nhdsWithin] with k hk
      have p := sub_ne_zero.mpr (show k ≠ ζ from hk)
      simp only [one_div,mul_left_comm (k-ζ),mul_inv_cancel₀ p,mul_one]
    rw [ite_eq_right e]
    have v := (show ContinuousAt (fun k => (k-ζ) * ((n w:ℂ) * (1/(k-w)))) ζ by
      have := sub_ne_zero.mpr e
      fun_prop).continuousWithinAt (s := {ζ}ᶜ)
    simpa [ContinuousWithinAt] using v
  have u := tendsto_finsetSum S (fun w _ => lim w)
  simp only [Finset.sum_ite_eq,ite_eq_left mem,en] at u
  refine u.congr' ?_
  filter_upwards [S.eventually_cofinite_notMem.filter_mono (nhdsNE_le_cofinite ζ)] with k hk
  rw [(factor_deriv f k hk).2.2,Finset.mul_sum]

theorem weighted_residue (h : RationalLevel X) (D : Divisor X) (hz : ζ ∈ lower D) (M t : ℝ) :
    Tendsto (fun k => (k-ζ) * (weight t ((M:ℂ)^2+k^2) * logDeriv X k)) (𝓝[≠] ζ)
      (𝓝 ((D.ord (I*ζ) : ℂ) * weight t ((M:ℂ)^2+ζ^2))) := by
  have g : Continuous (fun k : ℂ => weight t ((M:ℂ)^2+k^2)) := by unfold weight; fun_prop
  refine ((order_limit h D hz).mul ((g.tendsto ζ).mono_left nhdsWithin_le_nhds)).congr' ?_
  filter_upwards with k
  ring

end Toda.Channel
