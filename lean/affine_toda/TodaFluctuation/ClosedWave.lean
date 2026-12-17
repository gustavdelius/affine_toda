module

public import TodaFluctuation.ClosedForm
public import TodaFluctuation.CyclicClosed

/-! All left-decaying columns, including both members of each conjugate pair. -/
@[expose] public section
noncomputable section
namespace Toda.Pair
open Complex Filter Topology
open Toda.Classical (wave particleMass pulse angle particle_positive)
open Toda.Probe Toda.Folded
open Toda.Cyclic (correction)
variable {n a : ℕ} [NeZero (2*n)] {m k : ℝ} {ξ : ℂ}

def Term (μ k : ℝ) (c d : ℂ) (u : ℝ → ℂ) : Prop :=
  ∃ A B F : ℂ, (k = μ → B = 0 ∧ F = 0) ∧ u = correction μ k A B F c d

theorem closed_solution (ha : 0 < a) (h : a < n) (hm : 0 < m)
    (reg : Regular n a ξ (mass m n a)) (b : ZMod (2*n)) (hk : 0 < k)
    (disp : k^2 = particleMass m b ^ 2 - mass m n (n-a)^2) :
    b ≠ 0 ∧ k ≤ mass m n a ∧
    ∃ v : Profile (2*n),
      Wronskian.Solves (V m (bg n a ξ (mass m n a))) ((mass m n (n-a):ℂ)^2) (column v) ∧
      (∀ i, Tendsto (fun x : ℝ => exp (-(k:ℂ)*x) * (column v).f i x) atBot (𝓝 (Cyclic.channel b i))) ∧
      ∀ j, Term (mass m n a) k (C a ξ j) (D n a ξ) (v j) := by
  obtain ⟨r,hr⟩ := cos_surjective ((k:ℂ)/particleMass m b)
  let t := r*I
  have ht : cosh t = k / (particleMass m b:ℂ) := (cosh_mul_I _).trans hr
  obtain ⟨hb,cl,le,top⟩ := Cyclic.closed_pair ha h hm b hk disp t ht
  have na := nat_ne ha h.le
  have ne : ∀ i, pair (a:ZMod (2*n)) i ≠ 0 := by
    rintro (_|_)
    · exact na
    · exact neg_ne_zero.mpr na
  have nz : ∀ j x, background m (pair (a:ZMod (2*n))) (fun _ => ξ) j x ≠ 0 := by
    rw [static_pair ha h ξ m]
    exact reg
  have t₀ := Toda.Probe.incident m (pair (a:ZMod (2*n))) (fun _ => ξ) b t ne hb
    (regular _ na) cl nz
  have val : (particleMass m b:ℂ) * cosh t = k := by
    rw [ht, mul_div_cancel₀ _ (ofReal_ne_zero.mpr (particle_positive hb hm).ne')]
  have lam : (particleMass m b:ℂ)^2 - (k:ℂ)^2 = (mass m n (n-a):ℂ)^2 := by
    exact_mod_cast (show particleMass m b ^ 2 - k^2 = mass m n (n-a)^2 by linarith)
  rw [static_pair ha h ξ m, val, lam] at t₀
  let w := X (pair (a:ZMod (2*n))) b t
  let v := signal m (pair (a:ZMod (2*n))) (fun _ => ξ) b t / bg n a ξ (mass m n a)
  let B (j : ZMod (2*n)) := wave b j *
    ((wave a j*w false + wave (-(a:ZMod (2*n))) j*w true)*exp ξ)
  let F (j : ZMod (2*n)) := wave b j * (D n a ξ*w false*w true)
  have e (j) : v j = correction (mass m n a) k (wave b j) (B j) (F j) (C a ξ j) (D n a ξ) := by
    funext x
    have pu : pulse b m t 0 x 0 = R k x := by
      simp only [pulse, ofReal_zero, zero_mul, sub_zero, add_zero]
      rw [mul_comm (x:ℂ), ← mul_assoc, val, R]
    simp only [v, Pi.div_apply, signal, weighted ha h, pu, bg, correction, B, F, w]
    ring
  have l (j) : Tendsto (fun x : ℝ => exp (-(k:ℂ)*x)*v j x) atBot (𝓝 (wave b j)) := by
    rw [e]
    exact leading hm ha h _ _ _ _ _ _
  refine ⟨hb, le, v, column_solves t₀, ?_, ?_⟩
  · intro i
    simp only [column, reconstruct, Pi.sub_apply, mul_sub]
    exact (l i).sub (l (i-1))
  · intro j
    refine ⟨_,_,_,?_,e j⟩
    intro eq
    simp [B, F, w, top eq]

end Toda.Pair
