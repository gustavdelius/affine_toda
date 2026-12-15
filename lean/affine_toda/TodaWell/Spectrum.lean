module

public import TodaWell.Roots
public import TodaChannel.Net
public import TauCeti.Topology.Algebra.Module.LinearPMap.Resolvent.Shift

/-! The physical sheet and the exclusion of nonreal and negative spectral points. -/
@[expose] public section
noncomputable section
namespace Toda.Well
open Complex Set Toda.Channel

variable {ι : Type} {m : ι → ℝ} {X : ι → ℂ → ℂ} {d : ℂ → ℂ} {z : ℂ}

def positiveRay : Set ℂ := Complex.ofReal '' Ici (0 : ℝ)

theorem outside_physical (m : ι → ℝ) (hz : z ∉ positiveRay) : physical m z := by
  intro i
  rw [← ofReal_pow,mem_slitPlane_iff,sub_re,sub_im,ofReal_im,ofReal_re]
  by_cases hi : z.im = 0
  · have h : z.re < 0 := by
      by_contra! p
      exact hz ⟨z.re,p,Complex.ext rfl (by simp [hi])⟩
    exact .inl (by linarith [sq_nonneg (m i)])
  · exact .inr (sub_ne_zero.mpr (Ne.symm hi))

theorem order_energy {M : ℝ} {Y : ℂ → ℂ} (b : BoundedRoots M Y)
    (s : (M:ℂ)^2-z ∈ slitPlane) (o : meromorphicOrderAt Y (momentum M z) ≠ 0) :
    z ∈ positiveRay := by
  obtain ⟨w,h,e⟩ := b _ o
  have p := momentum_sq s
  rw [e,mul_pow,neg_sq,I_sq,ofReal_mul,mul_pow] at p
  have q : 0 ≤ 1 - w^2 := by
    obtain ⟨l,r⟩ := abs_le.mp h
    nlinarith
  refine ⟨M^2*(1-w^2),mul_nonneg (sq_nonneg M) q,?_⟩
  rw [ofReal_mul,ofReal_sub,ofReal_one,ofReal_pow,ofReal_pow]
  linear_combination p

theorem level_nonzero {M : ℝ} {Y : ℂ → ℂ} (h : RationalLevel Y)
    (b : BoundedRoots M Y) (s : (M:ℂ)^2-z ∈ slitPlane) (hz : z ∉ positiveRay) :
    Y (momentum M z) ≠ 0 := by
  obtain ⟨S,n,f⟩ := h.factors
  refine (factor_deriv f _ ?_).2.1
  intro t
  apply hz
  apply order_energy b s
  rw [factor_order f]
  intro e
  exact (f.1 _).mp t (WithTop.coe_inj.mp (e.trans WithTop.coe_zero.symm))

variable [Fintype ι] (lev : ∀ i, RationalLevel (X i)) (b : ∀ i, BoundedRoots (m i) (X i))
  (fac : Factorizes m X d)
include lev b fac

theorem determinant_nonzero (hz : z ∉ positiveRay) : d z ≠ 0 := by
  have p := outside_physical m hz
  have n (i : ι) := level_nonzero (lev i) (b i) (p i) hz
  rw [fac z p n]
  exact Finset.prod_ne_zero_iff.mpr fun i _ => n i

variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E] {A : E →ₗ.[ℂ] E}

theorem resolvent_outside (inv : ∀ w, physical m w → d w ≠ 0 → -w ∈ A.resolventSet)
    (hz : z ∉ positiveRay) : -z ∈ A.resolventSet :=
  inv z (outside_physical m hz) (determinant_nonzero lev b fac hz)

theorem spectrum_nonnegative (inv : ∀ w, physical m w → d w ≠ 0 → -w ∈ A.resolventSet) :
    (-A).spectrum ⊆ positiveRay := by
  intro w hw
  by_contra h
  have e := LinearPMap.mem_resolventSet_neg_iff.mpr (resolvent_outside lev b fac inv h)
  rw [neg_neg] at e
  exact ((LinearPMap.mem_spectrum_iff _ _).mp hw) e

end Toda.Well
