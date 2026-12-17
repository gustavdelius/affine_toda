module

public import TodaFluctuation.CyclicEnergy

/-! Zero net order of the full four-channel product in the energy plane.
The two complementary channels are regular and nonzero. -/
@[expose] public section
noncomputable section
namespace Toda.Cyclic
open Toda.Classical Toda.Folded Complex
open scoped Real

private theorem off {h : ℕ} [NeZero h] (m : ℝ) (a b : ZMod h) (hb : b ≠ 0)
    {E r : ℝ} (hr : 0 < r) (e : particleMass m b ^ 2 - r ^ 2 = E)
    (p : -pole m a b < r) (q : -κ m a b < r) :
    MeromorphicAt (energyFactor m a (-b)) E ∧ meromorphicOrderAt (energyFactor m a (-b)) E = 0 := by
  let M : ℂ := particleMass m b
  have t : (M^2 - E) ∈ slitPlane := by
    unfold M
    rw [← e, ofReal_sub, ofReal_pow, sub_sub_cancel, ofReal_mem_slitPlane]
    positivity
  have y : kappa M E = r := by
    rw [← e, ofReal_sub, ofReal_pow, ofReal_pow]
    exact kappa_at hr M
  have c : AnalyticAt ℂ (fun z : ℂ => M^2 - z) E := analyticAt_const.sub analyticAt_id
  have d : AnalyticAt ℂ (kappa M) E := c.cpow analyticAt_const t
  have i : pole m a (-b) = -κ m a b := by
    rw [← neg_eq_iff_eq_neg, ← conjugate_zero m a (-b) (neg_ne_zero.mpr hb), neg_neg]
  have v : energyFactor m a (-b) =
      (fun z => kappa M z - (-pole m a b:ℝ)) / (fun z => kappa M z - (-κ m a b:ℝ)) := by
    funext z
    simp only [energyFactor, transmission, conjugate_mass, conjugate_zero m a b hb, i, M, Pi.div_apply,
      ← mul_assoc, mul_neg, I_mul_I, neg_neg, one_mul]
  have f (s : ℝ) (hs : s < r) : meromorphicOrderAt (fun z => kappa M z - s) E = 0 := by
    have ad : AnalyticAt ℂ (fun z => kappa M z - s) E := d.sub analyticAt_const
    have n : kappa M E - s ≠ 0 := by rw [y, sub_ne_zero, Ne, ofReal_inj]; exact hs.ne.symm
    rw [ad.meromorphicOrderAt_eq, ad.analyticOrderAt_eq_zero.mpr n]
    simp
  have md (s : ℝ) : MeromorphicAt (fun z => kappa M z - s) E :=
    (d.sub analyticAt_const).meromorphicAt
  rw [v]
  refine ⟨(md _).div (md _),?_⟩
  rw [meromorphicOrderAt_div (md _) (md _), f _ p, f _ q]
  norm_num

theorem a4_product (m : ℝ) (hm : 0 < m) :
    meromorphicOrderAt (energyFactor m (1 : ZMod 5) 1 * energyFactor m (1 : ZMod 5) 2 *
      energyFactor m (1 : ZMod 5) 3 * energyFactor m (1 : ZMod 5) 4) (↑(5/4*m^2:ℝ)) = 0 := by
  obtain ⟨hz,hp⟩ := a4_collision m hm
  have z := meromorphicAt_of_meromorphicOrderAt_ne_zero (hz.trans_ne (by norm_num))
  have p := meromorphicAt_of_meromorphicOrderAt_ne_zero (hp.trans_ne (by norm_num))
  obtain ⟨_,hk,hl,el⟩ := a4_growth m hm
  have i := gap_positive m (1 : ZMod 5) 1 hm (by decide) (by decide)
  obtain ⟨f₄,o₄⟩ := off m (1 : ZMod 5) 1 (by decide) hl el (by linarith) (by linarith)
  have j : -pole m (1 : ZMod 5) 2 < κ m (1 : ZMod 5) 2 := by
    have a : angle (1 : ZMod 5) = π/5 := by
      rw [angle, show (1 : ZMod 5).val = 1 by decide]
      norm_num
    have b : angle (2 : ZMod 5) = 2*π/5 := by
      rw [angle, show (2 : ZMod 5).val = 2 by decide]
      push_cast
      ring
    have ca := Real.cos_pos_of_mem_Ioo (show angle (1 : ZMod 5) ∈ Set.Ioo (-(π/2)) (π/2)
      by rw [a]; constructor <;> linarith [Real.pi_pos])
    have cb := Real.cos_pos_of_mem_Ioo (show angle (2 : ZMod 5) ∈ Set.Ioo (-(π/2)) (π/2)
      by rw [b]; constructor <;> linarith [Real.pi_pos])
    rw [pole, κ, Real.cos_add, Real.cos_sub]
    linarith [mul_pos (particle_positive (show (2 : ZMod 5) ≠ 0 by decide) hm) (mul_pos ca cb)]
  obtain ⟨f₃,o₃⟩ := off m (1 : ZMod 5) 2 (by decide) hk (a4_energy m) j (by linarith)
  rw [show (3 : ZMod 5) = -2 by decide, show (4 : ZMod 5) = -1 by decide,
    meromorphicOrderAt_mul ((p.mul z).mul f₃) f₄, meromorphicOrderAt_mul (p.mul z) f₃,
    meromorphicOrderAt_mul p z, hp, hz, o₃, o₄]
  norm_num

end Toda.Cyclic
