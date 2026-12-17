module

public import TodaFluctuation.FoldPotential
public import TodaFluctuation.JostTransfer
public import TodaFluctuation.Special

/-! The dimension estimate for the full cyclic matrix at the folded threshold. -/
@[expose] public section
noncomputable section
namespace Toda.Pair
open Toda.Folded Toda.Control Toda.Probe Toda.Spectrum Complex
open Toda.Classical (particleMass wave wave_basis_independent mass_eigenvector)
variable {n a : ℕ} [NeZero (2*n)] {m : ℝ} {ξ : ℂ}

def rate (m : ℝ) (n a : ℕ) [NeZero (2*n)] (b : ZMod (2*n)) : ℂ :=
  sqrt ((particleMass m b ^ 2 - mass m n (n-a)^2 : ℝ):ℂ)

theorem real_dispersion (b : Closed (rate m n a)) :
    (rate m n a b.val).re ^ 2 = particleMass m b.val ^ 2 - mass m n (n-a)^2 := by
  have t := b.property
  rw [rate, re_sqrt_ofReal] at t ⊢
  exact Real.sq_sqrt (Real.sqrt_pos.mp t).le

theorem estimate (ha : 0 < a) (h : a < n) (hm : 0 < m)
    (reg : Regular n a ξ (mass m n a)) :
    let U := V m (bg n a ξ (mass m n a))
    Domain.Potential U ∧ LeftBound U ((mass m n (n-a):ℂ)^2)
      (Fintype.card (Closed (rate m n a))) := by
  obtain ⟨p,tail⟩ := potential (positive ha h.le hm) (D_ne ha h ξ) reg m
  have pos (i) : 0 ≤ (rate m n a i).re := by
    rw [rate, re_sqrt_ofReal]
    exact Real.sqrt_nonneg _
  refine ⟨p, Jost.left_bound (V₀ := Toda.Classical.mass Toda.Classical.root (fun _ => 1) (m:ℂ))
    p pos (wave_basis_independent (2*n)) ?_ ⟨_, positive ha h.le hm, tail⟩⟩
  intro i
  have eq : (mass m n (n-a):ℂ)^2 + rate m n a i ^ 2 = (particleMass m i:ℂ)^2 := by
    rw [rate, ofReal_sub, ofReal_pow, ofReal_pow]
    have sqr := kappa_square (particleMass m i) ((mass m n (n-a):ℂ)^2)
    unfold kappa at sqr
    linear_combination -sqr
  rw [eq]
  exact mass_eigenvector i m

end Toda.Pair
