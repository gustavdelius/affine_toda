module

public import TodaChannel.Transform
public import TodaChannel.Rational

@[expose] public section
noncomputable section
namespace Toda.Channel
open Filter Topology Complex MeasureTheory Set Toda.Sector

variable {a c t M : ℝ} {w z b : ℂ}

/-- The finite signed divisor in the lower momentum half-plane, indexed by b = iζ. -/
structure Divisor (X : ℂ → ℂ) where
  roots : Finset ℂ
  ord : ℂ → ℤ
  pos : ∀ b ∈ roots, 0 < b.re
  support : ∀ b : ℂ, b ∈ roots ↔ 0 < b.re ∧ meromorphicOrderAt X (-I*b) ≠ 0
  order : ∀ b : ℂ, meromorphicOrderAt X (-I*b) = ↑(ord b)
  formula : ∀ k : ℂ, (∀ b ∈ roots, k^2 + b^2 ≠ 0) →
    DifferentiableAt ℂ X k ∧ X k ≠ 0 ∧
    logDeriv X k = ∑ b ∈ roots, (ord b : ℂ) * (-2*I*b/(k^2+b^2))

variable {X : ℂ → ℂ}

theorem divisor_exists (h : RationalLevel X) : Nonempty (Divisor X) := by
  obtain ⟨B,o,p,s,q,f⟩ := expansion h
  exact ⟨⟨B,o,p,s,q,f⟩⟩

def divisor (h : RationalLevel X) := Classical.choice (divisor_exists h)

variable (D : Divisor X)

def enclosesLevel (a c M : ℝ) (D : Divisor X) :=
  a < M^2 ∧ ∀ b ∈ D.roots, Encloses a c (energy M b)
def discrete (M t : ℝ) (D : Divisor X) :=
  ∑ b ∈ D.roots, (D.ord b : ℂ) * weight t (energy M b)
def continuum (M t : ℝ) (X : ℂ → ℂ) :=
  (Real.pi * I : ℂ)⁻¹ * ∫ k : ℝ in Ioi 0, weight t ↑(wave M k) * logDeriv X k
def evaluated (M t : ℝ) (D : Divisor X) := discrete M t D + continuum M t X

theorem signed_energy (M : ℝ) (b : ℂ) :
    energy M b = (M:ℂ)^2+(-I*b)^2 := by
  rw [energy,mul_pow,neg_sq,I_sq]
  ring

theorem real_regular (k : ℝ) :
    DifferentiableAt ℂ X k ∧ X k ≠ 0 ∧
    logDeriv X k = ∑ b ∈ D.roots, (D.ord b : ℂ) * (-2*I*b/((k:ℂ)^2+b^2)) :=
  D.formula k fun b hb => poisson_ne (D.pos b hb) k

theorem continuum_sum (M : ℝ) (ht : 0 < t) :
    IntegrableOn (fun k : ℝ => weight t ↑(wave M k) * logDeriv X k) (Ioi 0) ∧
    continuum M t X =
      -∑ b ∈ D.roots, (D.ord b : ℂ) * ∫ k : ℝ in Ioi 0, density b k * weight t ↑(wave M k) := by
  let f := fun (b : ℂ) (k : ℝ) => (D.ord b : ℂ) * (density b k * weight t ↑(wave M k))
  have i : ∀ b ∈ D.roots, IntegrableOn (f b) (Ioi 0) := fun b hb =>
    (density_integrable M (D.pos b hb) ht).const_mul _
  have e : (fun k : ℝ => weight t ↑(wave M k) * logDeriv X k) =
      fun k => -(Real.pi * I : ℂ) * ∑ b ∈ D.roots, f b k := by
    funext k
    rw [(real_regular D k).2.2,Finset.mul_sum,Finset.mul_sum]
    refine Finset.sum_congr rfl fun b _ => ?_
    unfold f density
    have p := ofReal_ne_zero.mpr Real.pi_ne_zero
    rw [div_mul_eq_div_div]
    simp only [div_eq_mul_inv]
    field_simp
  rw [continuum,e]
  refine ⟨(integrable_finsetSum D.roots i).const_mul _,?_⟩
  rw [integral_const_mul,integral_finsetSum _ i,neg_mul,mul_neg,inv_mul_cancel_left₀
    (mul_ne_zero (ofReal_ne_zero.mpr Real.pi_ne_zero) I_ne_zero)]
  simp only [f,integral_const_mul]

def levelPhase (M : ℝ) (D : Divisor X) (z : ℂ) :=
  ∑ b ∈ D.roots, (D.ord b : ℂ) * pairPhase M b z

theorem on_frame (h : enclosesLevel a c M D) (hc : 0 < c) (hz : z ∈ frame a c) :
    DifferentiableAt ℂ (X ∘ momentum M) z ∧ X (momentum M z) ≠ 0 ∧
    logDeriv (X ∘ momentum M) z = levelPhase M D z := by
  have s := frame_slit h.1 hc hz
  have q (b : ℂ) (hb : b ∈ D.roots) := frame_avoid (h.2 b hb) hz
  obtain ⟨d,n,r⟩ := D.formula (momentum M z) (fun b hb => by
    rw [momentum_sq s,show z-(M:ℂ)^2+b^2 = z - energy M b by unfold energy; ring]
    exact sub_ne_zero.mpr (q b hb))
  have m := (momentum_deriv s).differentiableAt
  refine ⟨d.comp z m,n,?_⟩
  rw [logDeriv_comp d m,r,Finset.sum_mul]
  refine Finset.sum_congr rfl fun b hb => ?_
  rw [mul_assoc,pair_chain (D.pos b hb) s (q b hb)]

end Toda.Channel
