module

public import TodaHeat.Synthesis
public import TodaHeat.PhaseWaves

/-! Apply the first minor to the two free factors. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology MeasureTheory Complex
open Toda.Classical (particleMass conjugate_mass)
open Toda.Cyclic (κ pole)
open Toda.CyclicLimit (Particle sheet determinant)
variable {h : ℕ} [NeZero h] {m s : ℝ} {a : ZMod h} {ξ : ℂ}
open Toda.Modal (plane modes nonsingular)
open Toda.FreeMode (H project assemble)
open Toda.CyclicLimit (first second kernel good finite)
open Toda.WeakDomain (State Graph)
open Toda.Weight (Aux)
open Toda.Gauss (column_action)

variable {L : State (ZMod h) →L[ℂ] Aux m a} {B : Aux m a →L[ℂ] State (ZMod h)}
    (b : ∀ g i, ∀ᵐ x : ℝ, B g i x = ∑ j : Fin h,
      Physical.delta m a ξ i (ZMod.finEquiv h j) x * g (x,j))
    (l : ∀ f (i : Fin h), ∀ᵐ x : ℝ, L f (x,i) = f (ZMod.finEquiv h i) x)
    {R : Particle h → H →L[ℂ] H}
    (r : ∀ c (f : H), R c f =ᵐ[volume] fun x =>
      ∫ y, Pais.green (Regular.rate m c.val (-(s:ℂ))) x y * f y)
    (hs : 0 < s)

variable (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
include hm ha reg

include b l r hs in
theorem correction {K : (ℝ × Fin h) → (ℝ × Fin h) → ℂ} (k : Minor.Good K)
    (f : plane h) :
    letI := finite hm ha
    let g := L (assemble R f.val)
    let μ := CyclicLimit.measure m a
    let u := outgoing m a ξ s
    let v := incoming h m s
    (⟨assemble R (B ((1 - Minor.operator μ k) g)),FreeMode.physical R _⟩ : plane h) =
      (∫ x, v x f • u x ∂μ) - ∫ x, ∫ y, (K x y * v y f) • u x ∂μ ∂μ := by
  have := finite hm ha
  have := Sheet.complete h
  intro g μ u v
  let p := Minor.operator μ k g
  have d := waves hm ha reg hs
  have t : ⇑g =ᵐ[μ] fun x => v x f := analysis_map l r hs f
  have e (q : Aux m a) : Integrable (fun x => q x • u x) μ := by
    obtain ⟨C,c⟩ := d.bu
    exact ((Lp.memLp q).integrable (by norm_num)).smul_bdd C d.cu.aestronglyMeasurable
      (Eventually.of_forall c)
  change (⟨assemble R (B (g-p)),_⟩ : plane h) = _
  rw [synthesis_map b r hs hm ha reg]
  have h₁ : (∫ x, g x • u x ∂μ) = ∫ x, v x f • u x ∂μ := by
    apply integral_congr_ae
    filter_upwards [t] with x hx
    rw [hx]
  have h₂ : (∫ x, p x • u x ∂μ) = ∫ x, ∫ y, (K x y * v y f) • u x ∂μ ∂μ := by
    apply integral_congr_ae
    filter_upwards [Minor.representation k g] with x hx
    rw [show p x = _ from hx,Minor.action,integral_smul_const]
    apply congrArg (· • u x)
    apply integral_congr_ae
    filter_upwards [t] with y hy
    rw [hy]
  rw [← h₁,← h₂,← integral_sub (e g) (e p)]
  apply integral_congr_ae
  filter_upwards [Lp.coeFn_sub g p] with x hx
  rw [hx,Pi.sub_apply]
  exact _root_.sub_smul (g x : ℂ) (p x : ℂ) (u x)

end Toda.Heat
