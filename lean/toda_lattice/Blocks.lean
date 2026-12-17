import VacuumLimit
import TodaTransfer
import PeriodicTrace
open Filter Topology Toda.Density Toda.Transfer
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder
variable {H E : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  [NormedAddCommGroup E] [InnerProductSpace ℂ E]

def block (T : E →L[ℂ] E) (e : E →L[ℂ] H) (p : H →L[ℂ] E) (c : ℝ) (m : ℕ) :=
  (c:ℂ) • e.comp ((T^(m+1)).comp p)

theorem compact_block {T : E →L[ℂ] E} (hc : IsCompactOperator T)
    (e : E →L[ℂ] H) (p : H →L[ℂ] E) (c : ℝ) (m : ℕ) :
    IsCompactOperator (block T e p c m) := by
  have ht : IsCompactOperator (T^(m+1)) := by
    rw [pow_succ']
    exact hc.comp_clm (T^m)
  exact ((ht.comp_clm p).clm_comp e).smul (c:ℂ)

theorem block_eigen [CompleteSpace H] {T : E →L[ℂ] E} {r : ℝ}
    (he : Module.End.HasEigenvalue T.toLinearMap (r:ℂ))
    (e : E →L[ℂ] H) (p : H →L[ℂ] E) (hp : ∀ x, p (e x) = x) (c : ℝ) (m : ℕ) :
    ((c*r^(m+1) : ℝ) : ℂ) ∈ spectrum ℂ (block T e p c m) := by
  obtain ⟨x,hx⟩ := he.exists_hasEigenvector
  have h (k : ℕ) : (T^k) x = (r:ℂ)^k • x := by
    induction k with
    | zero => simp
    | succ k ih =>
      rw [pow_succ',mul_apply_eq_comp,ih,map_smul,
        show T x = (r:ℂ) • x from hx.apply_eq_smul,smul_smul,pow_succ]
  rw [ContinuousLinearMap.spectrum_eq]
  apply Module.End.HasEigenvalue.mem_spectrum
  apply Module.End.hasEigenvalue_of_hasEigenvector (x := e x)
  refine ⟨Module.End.mem_eigenspace_iff.mpr ?_,?_⟩
  · change (c:ℂ) • e ((T^(m+1)) (p (e x))) = _
    rw [hp,h,map_smul,smul_smul,Complex.ofReal_mul,Complex.ofReal_pow]
  · intro hz
    exact hx.2 (by rw [← hp x,hz,map_zero])

variable {R J : Type} [Fintype R] [DecidableEq R] [Fintype J]

structure Cutoff (R J H : Type) [Fintype R] [DecidableEq R] [NormedAddCommGroup H]
    [InnerProductSpace ℂ H] where
  width : ℕ
  mesh : ℝ
  mesh_pos : 0 < mesh
  steps : ℕ
  weight : J → ℝ
  fugacity : Fin (width+1) → J → ℝ
  charges : J → Field R
  hw : ∀ j, 0 ≤ weight j
  hz : ∀ i j, 0 ≤ fugacity i j
  scalar : ℝ
  positive : 0 < scalar
  embed : Slice (rowLaw width R) →L[ℂ] H
  project : H →L[ℂ] Slice (rowLaw width R)
  left_inv : ∀ x, project (embed x) = x

namespace Cutoff

def step (b : Cutoff R J H) :=
  transferStep b.width R (multiplier b.mesh b.hw b.hz b.charges)

def op (b : Cutoff R J H) := block b.step b.embed b.project b.scalar b.steps

def radius (b : Cutoff R J H) :=
  b.scalar * (spectralRadius ℂ b.step).toReal ^ (b.steps+1)

theorem spectral_data [CompleteSpace H] (b : Cutoff R J H) :
    IsCompactOperator b.op ∧ 0 < b.radius ∧ (b.radius : ℂ) ∈ spectrum ℂ b.op := by
  obtain ⟨_,hk,r,hr,hs,he,_⟩ := transfer_vacuum b.width b.mesh_pos b.hw
    (z := fun i => b.fugacity i.2) (fun i => b.hz i.2) b.charges
  have h : (spectralRadius ℂ b.step).toReal = r := by
    have hh : spectralRadius ℂ b.step = ENNReal.ofReal r := hs
    rw [hh,ENNReal.toReal_ofReal hr.le]
  unfold radius
  rw [h]
  exact ⟨compact_block (T := b.step) hk.compact b.embed b.project b.scalar b.steps,
    mul_pos b.positive (pow_pos hr _),
    block_eigen (T := b.step) he b.embed b.project b.left_inv b.scalar b.steps⟩

def energy (b : Cutoff R J H) (τ : ℝ) :=
  -Real.log (spectralRadius ℂ b.step).toReal / b.mesh - Real.log b.scalar / τ

theorem energy_eq [CompleteSpace H] (b : Cutoff R J H) {τ : ℝ} (ht : ((b.steps:ℝ)+1) * b.mesh = τ) :
    b.energy τ = -Real.log b.radius / τ := by
  have hs := b.mesh_pos
  have hp : 0 < (spectralRadius ℂ b.step).toReal := by
    refine lt_of_le_of_ne ENNReal.toReal_nonneg ?_
    intro hz
    have hu := b.spectral_data.2.1
    simp [radius,← hz] at hu
  unfold energy radius
  rw [Real.log_mul b.positive.ne' (pow_pos hp _).ne',Real.log_pow,← ht,Nat.cast_add,Nat.cast_one]
  have hc : (b.steps:ℝ)+1 ≠ 0 := by positivity
  field_simp
  ring

theorem continuum_vacuum [CompleteSpace H] [Nontrivial H] (b : ℕ → Cutoff R J H)
    {τ C : ℝ} (ha : 0 < τ) (ht : ∀ n, (((b n).steps:ℝ)+1) * (b n).mesh = τ)
    {T : H →L[ℂ] H} (hne : T ≠ 0)
    (hl : Tendsto (fun n => (b n).op) atTop (𝓝 T))
    (hu : ∀ n k : ℕ, ‖(b n).op ^ k‖ ≤ C * (b n).radius ^ k) :
    ∃ ρ : ℝ, 0 < ρ ∧ Tendsto (fun n => (b n).energy τ) atTop (𝓝 (-Real.log ρ / τ)) ∧
      Module.End.HasEigenvalue T.toLinearMap (ρ:ℂ) ∧
      ∀ z ∈ spectrum ℂ T, z ≠ 0 → -Real.log ρ / τ ≤ (-Complex.log z / (τ:ℂ)).re := by
  obtain ⟨ρ,hρ,_,he,hv,_,hm⟩ := vacuum_limit hl hne (fun n => (b n).spectral_data.1)
    (r := fun n => (b n).radius) (fun n => (b n).spectral_data.2.1)
    (fun n => (b n).spectral_data.2.2) hu ha
  exact ⟨ρ,hρ,he.congr' (Eventually.of_forall fun n => ((b n).energy_eq (ht n)).symm),hv,hm⟩

end Cutoff
end Toda.Cylinder
