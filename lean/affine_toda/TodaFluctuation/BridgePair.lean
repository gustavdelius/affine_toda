module

public import TodaFluctuation.Pair
public import TodaFluctuation.FoldMode

/-! Identify the last-channel wave with the linearized three-soliton sum. -/
@[expose] public section
noncomputable section
namespace Toda.Pair
open Toda.Classical (wave particleMass pulse angle particle_positive)
open Toda.Hirota Toda.Probe Toda.Folded Complex
open scoped Real
variable {n a : ℕ} [NeZero (2*n)] {m : ℝ}

def bg (n a : ℕ) [NeZero (2*n)] (ξ : ℂ) (μ : ℝ) : Profile (2*n) :=
  fun j => tau (C a ξ j) (D n a ξ) μ

def incoming (n a : ℕ) [NeZero (2*n)] (ξ : ℂ) (μ : ℝ) (p : ℂ) : Profile (2*n) :=
  fun j x => wave n j * profile (C a ξ j) (D n a ξ) μ x p

theorem particle (h : a ≤ n) (m : ℝ) :
    particleMass m (a:ZMod (2*n)) = mass m n a := by
  rw [particleMass, physical h, mass]

theorem positive (ha : 0 < a) (h : a ≤ n) (hm : 0 < m) : 0 < mass m n a := by
  rw [← particle h]
  exact particle_positive (nat_ne ha h) hm

theorem static_pair (ha : 0 < a) (h : a < n) (ξ : ℂ) (m : ℝ) :
    background m (pair (a:ZMod (2*n))) (fun _ => ξ) = bg n a ξ (mass m n a) := by
  funext j x
  rw [background, show (1 : Bool → ℂ) = (fun _ => 1) from rfl,
    expansion _ _ _ _ _ _ (nat_ne ha h.le)]
  simp [bg, tau, C, D, R, particle h.le, physical h.le]

theorem factors (ha : 0 < a) (h : a < n) (hm : 0 < m)
    (θ p : ℂ) (he : cosh θ = p / mass m n n) (hp : p + mass m n a ≠ 0) :
    Clear (pair (a:ZMod (2*n))) n θ ∧
    X (pair (a:ZMod (2*n))) n θ = fun _ => factor (mass m n a) p := by
  have hn : 0 < n := by omega
  have mn : (mass m n n:ℂ) ≠ 0 := ofReal_ne_zero.mpr (positive hn le_rfl hm).ne'
  have s (i) : Real.sin (angle (pair (a:ZMod (2*n)) i)) = Real.sin (theta n a) := by
    cases i
    · rw [pair, physical h.le]
    · rw [pair, Toda.Cyclic.opposite _ (nat_ne ha h.le), Real.sin_pi_sub, physical h.le]
  have e : (Real.sin (theta n a):ℂ) = mass m n a / (mass m n n:ℂ) := by
    rw [eq_div_iff mn, mul_comm, ← ofReal_mul, (threshold h m).1]
  constructor
  · intro i
    rw [he, physical (le_refl n), half hn, ← ofReal_add, ← ofReal_cos, add_comm (π/2), Real.cos_add_pi_div_two,
      ofReal_neg, s, e, sub_neg_eq_add, ← add_div]
    exact div_ne_zero hp mn
  · funext i
    rw [X, interaction, he, physical (le_refl n), half hn, ← ofReal_add, ← ofReal_sub,
      ← ofReal_cos, ← ofReal_cos, Real.cos_pi_div_two_sub, add_comm (π/2), Real.cos_add_pi_div_two,
      ofReal_neg, s, e, sub_neg_eq_add]
    exact rescale mn _ _

theorem solution (ha : 0 < a) (h : a < n) (hm : 0 < m)
    {ξ : ℂ} (reg : Regular n a ξ (mass m n a)) (p : ℂ) (hp : p + mass m n a ≠ 0) :
    modeEq m ((mass m n n:ℂ)^2 - p^2) (bg n a ξ (mass m n a))
      (incoming n a ξ (mass m n a) p) := by
  have hn : 0 < n := by omega
  have na := nat_ne ha h.le
  have nb := nat_ne hn (le_refl n)
  obtain ⟨r,hr⟩ := Complex.cos_surjective (p / mass m n n)
  let θ := r*I
  have e : cosh θ = p / mass m n n := (cosh_mul_I _).trans hr
  obtain ⟨cl,hx⟩ := factors ha h hm θ p e hp
  have ne : ∀ i, pair (a:ZMod (2*n)) i ≠ 0 := by
    rintro (_|_)
    · exact na
    · exact neg_ne_zero.mpr na
  have nz : ∀ j x, background m (pair (a:ZMod (2*n))) (fun _ => ξ) j x ≠ 0 := by
    rw [static_pair ha h ξ m]
    exact reg
  have t := (Toda.Probe.incident m (pair (a:ZMod (2*n))) (fun _ => ξ) n θ ne nb
    (regular _ na) cl nz).1
  have mn : (mass m n n:ℂ) ≠ 0 := ofReal_ne_zero.mpr (positive hn le_rfl hm).ne'
  have val : (particleMass m (n:ZMod (2*n)):ℂ) * cosh θ = p := by
    rw [particle (le_refl n), e, mul_div_cancel₀ _ mn]
  have idn : signal m (pair (a:ZMod (2*n))) (fun _ => ξ) n θ / bg n a ξ (mass m n a) =
      incoming n a ξ (mass m n a) p := by
    funext j x
    have pu : pulse (n:ZMod (2*n)) m θ 0 x 0 = exp (p*x) := by
      simp only [pulse, ofReal_zero, zero_mul, sub_zero, add_zero]
      rw [mul_comm (x:ℂ), ← mul_assoc, val]
    simp only [Pi.div_apply, signal, hx, expansion _ _ _ _ _ _ na, particle h.le, physical h.le,
      pu, incoming, profile, C, D, R, bg]
    ring
  rw [static_pair ha h ξ m, idn, val, particle (le_refl n)] at t
  exact t

end Toda.Pair
