import PhaseGas
import OverlapOrder
import AbsKernel
open MeasureTheory Filter
open scoped ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {D J : Type} [Fintype D] [Fintype J]

def Factor.modulus (m : Factor D) : Factor D where
  f := fun x => (‖m.f x‖:ℂ)
  cont := Complex.continuous_ofReal.comp m.cont.norm
  bound := fun x => by simpa using m.bound x

theorem modulus_real (m : Factor D) : m.modulus.bar = m.modulus := by
  cases m
  simp [Factor.modulus,Factor.bar]

variable [DecidableEq D] {C : Matrix D D ℝ} {b : J → ℝ} {c : J → ℂ}

theorem phase_overlap (hC : C.PosSemidef) (hc : ∀ j, ‖c j‖ ≤ b j)
    (q : J → Field D) (m : Factor D)
    (hm : ∀ x, (‖m.f x‖:ℂ)^2 =
      (Real.exp (-(∑ j, b j)) : ℂ) * Complex.exp (phaseSource c q x))
    (p t : Field D) :
    ‖inner ℂ (m.modulus.bar.wave (free C) p) (m.modulus.wave (free C) t)‖ ≤ gas C b q (t-p) := by
  refine le_trans (le_of_eq (congrArg norm ?_)) (phase_gas hC hc q (t-p))
  rw [L2.inner_def]
  apply integral_congr_ae
  filter_upwards [m.modulus.bar.ae_wave (free C) p,m.modulus.ae_wave (free C) t] with x hp ht
  rw [hp,ht,RCLike.inner_apply,vertex_diff,← hm]
  simp only [Factor.plane,Factor.bar,Factor.modulus,map_mul,starRingEnd_self_apply]
  ring

theorem phase_compare (hC : C.PosSemidef) (hc : ∀ j, ‖c j‖ ≤ b j)
    (hb : ∀ j, 0 ≤ b j) (q : J → Field D) (m : Factor D)
    (hm : ∀ x, (‖m.f x‖:ℂ)^2 =
      (Real.exp (-(∑ j, b j)) : ℂ) * Complex.exp (phaseSource c q x)) :
    ‖(m.pair (free C)).op‖ ≤ ‖((half hb q).pair (free C)).op‖ := by
  have hf := positive_overlap hC hb q
  obtain ⟨r,hr,hs,_,_⟩ := Pair.vacuum hf ((half hb q).k_cont _) zero_lt_one
  refine (abs_op (ν := free C) m m.modulus (fun _ => rfl)).trans ?_
  refine le_trans (Pair.gram_compare (G := m.modulus.pair (free C)) hf ?_ ?_ hr.le hs) ?_
  · intro p
    change m.modulus.bar.wave _ _ = m.modulus.wave _ _
    rw [modulus_real]
  · intro p t
    change _ ≤ (inner ℂ ((half hb q).bar.wave _ p) ((half hb q).wave _ t)).re
    rw [overlap hC hb,Complex.ofReal_re]
    exact phase_overlap hC hc q m hm p t
  · have h := ENNReal.toReal_mono ENNReal.coe_ne_top
      (spectralRadius_le_nnNorm (𝕜 := ℂ) ((half hb q).pair (free C)).op)
    rw [hs,ENNReal.toReal_ofReal hr.le] at h
    exact h

end Toda.Transfer
