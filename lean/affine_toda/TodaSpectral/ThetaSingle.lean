module

public import TodaSpectral.ThetaCharge
public import TodaSpectral.ThetaPulse

/-! For one species the canonical densities in tau coordinates supply the
total derivative input of the general N-soliton convergence theorem. -/
@[expose] public section
noncomputable section
namespace Toda.Theta
open Complex Toda.Classical MeasureTheory

def single (z : ℂ) (s : Finset Unit) := if s = ∅ then (1:ℂ) else z

theorem single_sum (p z : ℂ) (x : ℝ) :
    exponentialSum (slopes (fun _ : Unit => p)) (single z) x = 1 + z * exp (p*x) := by
  rw [exponentialSum, show (Finset.univ : Finset (Finset Unit)) = {∅, {()}} by decide]
  simp [single, slopes]

theorem single_jet (p b z : ℂ) (x : ℝ) :
    jet (fun _ : Unit => p) (fun _ => b) (single z) x = b*w (z * exp (p*x)) := by
  rw [jet, single_sum, exponentialSum, show (Finset.univ : Finset (Finset Unit)) = {∅, {()}} by decide]
  simp [single, slopes, w]
  ring

variable {h : ℕ} [NeZero h]

theorem single_integral (p b : ℂ) (z : Row h) (β : ℝ)
    (hp : 0 < p.re) (hz : ∀ j, z j ≠ 0) (reg : ∀ j (x : ℝ), 1+z j*exp (p*x) ≠ 0)
    (ρ : ℝ → ℂ) (d : ∀ x : ℝ, ρ x = 2*p*b * (∑ j, dw (z j*exp (p*x))) / β^2) :
    Integrable ρ ∧ (∫ x, ρ x) = 2*h*b / β^2 := by
  let a := fun _ : Unit => p
  let B := fun _ : Unit => b
  let c := fun j => single (z j)
  have e : ∀ x, HasDerivAt (boundary a B c (2/β^2)) (ρ x) x := by
    intro x
    have der (j : ZMod h) : HasDerivAt (jet a B (c j)) (b * (p * dw (z j * exp (p*x)))) x := by
      rw [show jet a B (c j) = _ from funext (single_jet p b (z j))]
      apply HasDerivAt.const_mul
      refine pulse_jet p ?_ (reg j x)
      have r := ((((hasDerivAt_id' x).ofReal_comp).const_mul p).cexp.const_mul (z j))
      simp only [ofReal_one, mul_one] at r
      rw [mul_left_comm p, mul_comm p (exp _)]
      exact r
    rw [d]
    have v : 2*p*b*(∑ j, dw (z j*exp (p*x))) / β^2 =
        ((2/β^2:ℝ):ℂ) * ∑ j, b * (p * dw (z j * exp (p*x))) := by
      rw [← Finset.mul_sum, ← Finset.mul_sum]
      push_cast
      ring
    rw [v]
    unfold boundary
    apply HasDerivAt.const_mul
    exact HasDerivAt.fun_sum (fun i _ => der i)
  have low (j : ZMod h) : c j ∅ ≠ 0 := by simp [c, single]
  have high (j : ZMod h) : c j Finset.univ ≠ 0 := by simp [c, single, hz]
  have pos (i : Unit) : 0 < (a i).re := hp
  have hn (j : ZMod h) (x : ℝ) : exponentialSum (slopes a) (c j) x ≠ 0 := by
    rw [show exponentialSum (slopes a) (c j) x = _ from single_sum p (z j) x]
    exact reg j x
  have hi := boundary_converges a B c (2/β^2) pos low high hn ρ e
  refine ⟨hi, ?_⟩
  rw [boundary_integral a B c (2/β^2) pos low high ρ hi e, ZMod.card, Fintype.sum_unique]
  unfold B
  push_cast
  ring

/-- Regular one-soliton energy and momentum. C is the nonzero time-slice
coefficient of the pulse, including the constant shift ξ. -/
theorem one_soliton {a : ZMod h} (ha : a ≠ 0) (m β : ℝ) (hm : 0 < m)
    (θ C : ℂ) (ht : 0 < (cosh θ).re) (hc : C ≠ 0)
    (reg : ∀ j (x : ℝ), 1+wave a j * (C * exp ((particleMass m a:ℂ)*cosh θ*x)) ≠ 0) :
    let p := (particleMass m a:ℂ)*cosh θ
    let q := (particleMass m a:ℂ)*sinh θ
    let Z := fun (x : ℝ) j => wave a j * (C * exp (p*x))
    let E := fun x => scaledEnergy (Z x) m p q / β^2
    let P := fun x => scaledMomentum (Z x) p q / β^2
    (Integrable E ∧ (∫ x, E x) = 2*h*p / β^2) ∧
    (Integrable P ∧ (∫ x, P x) = 2*h*q / β^2) := by
  intro p q Z E P
  let z := fun j => wave a j * C
  have hp : 0 < p.re := by
    simpa only [p, mul_re, ofReal_re, ofReal_im, zero_mul, sub_zero]
      using mul_pos (particle_positive ha hm) ht
  have hz (j : ZMod h) : z j ≠ 0 := mul_ne_zero (phase_ne _) hc
  have hr (j : ZMod h) (x : ℝ) : 1 + z j * exp (p*x) ≠ 0 := by
    rw [show z j = wave a j * C by rfl, mul_assoc]
    exact reg j x
  have eq (x : ℝ) := pulse_densities ha m θ (C*exp (p*x)) (fun j => reg j x)
  constructor
  · refine single_integral p p z β hp hz hr E ?_
    intro x
    have hE : scaledEnergy (Z x) m p q = 2*p^2 * ∑ j, dw (Z x j) := (eq x).1
    unfold E
    rw [hE, pow_two]
    simp only [Z, z, mul_assoc]
  · refine single_integral p q z β hp hz hr P ?_
    intro x
    have hP : scaledMomentum (Z x) p q = 2*p*q * ∑ j, dw (Z x j) := (eq x).2
    unfold P
    rw [hP]
    simp only [Z, z, mul_assoc]

end Toda.Theta
