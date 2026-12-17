module

public import TodaHeat.GaussBase
public import TodaHeat.Levels
public import Mathlib.Analysis.Calculus.Deriv.MeanValue

/-! Pairing conjugate particles proves positivity of the sum even though
an individual signed channel can be negative. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Real
open Toda.Classical (particleMass conjugate_mass)
open Toda.Cyclic (κ)
open Toda.CyclicLimit (Particle)
open Toda.Gauss (erf term)
variable {h : ℕ} [NeZero h] {m t : ℝ} {a : ZMod h}

theorem erf_mono : StrictMono erf := by
  apply strictMono_of_deriv_pos
  intro x
  rw [(Gauss.erf_deriv x).deriv]
  positivity

theorem term_mono (M : ℝ) (ht : 0 < t) : StrictMono (fun x => term M x t) := by
  have p {x y : ℝ} (hx : 0 ≤ x) (hxy : x < y) : term M x t < term M y t := by
    have e : 0 ≤ erf (x * √t) := by
      simpa only [Gauss.erf_zero] using
        erf_mono.monotone (show 0 ≤ x * √t by positivity)
    have u := erf_mono (mul_lt_mul_of_pos_right hxy (sqrt_pos.mpr ht))
    unfold term
    have d : -t*(M^2-x^2) ≤ -t*(M^2-y^2) :=
      mul_le_mul_of_nonpos_left (sub_le_sub_left (pow_le_pow_left₀ hx hxy.le 2) _) (by linarith)
    exact (mul_le_mul_of_nonneg_right (exp_le_exp.mpr d) e).trans_lt
      (mul_lt_mul_of_pos_left u (exp_pos _))
  intro x y hxy
  change term M x t < term M y t
  rcases le_or_gt 0 x with hx|hx
  · exact p hx hxy
  rcases le_or_gt y 0 with hy|hy
  · have n := p (neg_nonneg.mpr hy) (neg_lt_neg hxy)
    rwa [Gauss.term_neg,Gauss.term_neg,neg_lt_neg_iff] at n
  have n := p le_rfl (neg_pos.mpr hx)
  rw [Gauss.term_neg,Gauss.term_zero,neg_pos] at n
  have u := p le_rfl hy
  rw [Gauss.term_zero] at u
  exact n.trans u

theorem strictly_positive (hm : 0 < m) (ha : a ≠ 0) (ht : 0 < t) :
    0 < ∑ i : Particle h, term (particleMass m i.val) (κ m a i.val) t := by
  let F := fun i : Particle h => term (particleMass m i.val) (κ m a i.val) t
  have p (i : Particle h) : 0 < F i + F (bar h i) := by
    change 0 < F i + term (particleMass m (-i.val)) (κ m a (-i.val)) t
    rw [Cyclic.conjugate_zero m a i.val i.property,conjugate_mass,Gauss.term_neg,
      ← sub_eq_add_neg]
    exact sub_pos.mpr (term_mono _ ht (Cyclic.gap_positive m a i.val hm ha i.property))
  have s : 0 < ∑ i : Particle h, (F i + F (bar h i)) :=
    Finset.sum_pos (fun i _ => p i) ⟨⟨a,ha⟩,Finset.mem_univ _⟩
  rw [Finset.sum_add_distrib,Equiv.sum_comp (bar h) F] at s
  change 0 < ∑ i : Particle h, F i
  linarith

end Toda.Heat
