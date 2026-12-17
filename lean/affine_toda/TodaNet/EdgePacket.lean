module

public import TodaNet.EdgePulse

/-! Transfer a scalar approximate plane wave to the weak physical
Schrödinger graph with the same scalar error plus the scattering error. -/
@[expose] public section
noncomputable section
namespace Toda.SimpleNet
open Filter Topology MeasureTheory Toda.Domain Toda.Spectrum Toda.WeakDomain
open Toda.Classical (wave wave_mem particleMass)
variable {n : ℕ} [NeZero n] {m : ℝ} {a b : ZMod n} {ξ : ℂ}

theorem packet (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0)
    (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0) (k : ℝ) (f : ℝ → ℂ)
    (cf : ContDiff ℝ 2 f) (h : MemLp f 2 volume)
    (g : MemLp (fun x => deriv (deriv f) x + (k:ℂ)^2 * f x) 2 volume)
    {C : ℝ} (bd : ∀ i : ZMod n, ∃ p : MemLp
      (fun x => (∑ j, Physical.delta m a ξ i j x * wave b j) * f x) 2 volume, ‖p.toLp _‖ ≤ C) :
    ∃ u r, Modal.restricted (Regular.matrix m a ξ) (↑(particleMass m b ^ 2 + k ^ 2 : ℝ)) u r ∧
      ‖h.toLp f‖ ≤ ‖u‖ ∧ ‖r‖ ≤ C + ‖g.toLp _‖ := by
  let z : ℂ := ↑(particleMass m b ^ 2 + k ^ 2 : ℝ)
  let G := fun x => deriv (deriv f) x + (k:ℂ)^2 * f x
  let F := pulse b f
  let R := op (Regular.matrix m a ξ) z F
  let p (i : ZMod n) := (bd i).choose
  let u : State (ZMod n) := fun i => wave b i • h.toLp f
  let r : State (ZMod n) := fun i => (p i).toLp _ - wave b i • g.toLp G
  have fr (i : ZMod n) : R i = (fun x => scatter m a b ξ i x * f x) - wave b i • G :=
    pulse_op m a b ξ k cf i
  have l : L2 F := fun i => h.const_smul (wave b i)
  have t : L2 R := by
    intro i
    rw [fr]
    exact (p i).sub (g.const_smul _)
  have ur (i : ZMod n) : u i =ᵐ[volume] F i := (h.const_smul (wave b i)).coeFn_toLp
  have rr (i : ZMod n) : r i =ᵐ[volume] R i := by
    rw [fr]
    exact ((p i).sub (g.const_smul (wave b i))).coeFn_toLp
  have dom := graph_domain (Physical.potential hm ha reg) z (f := F)
    (fun i => (pulse_diff cf b i).1) (fun i => (pulse_diff cf b i).2.1)
    (fun i => (pulse_diff cf b i).2.2.1) l t
  have w : ∑ i, wave b i = 0 := wave_mem hb
  refine ⟨u,r,⟨?_,?_,?_⟩,?_,?_⟩
  · change ∑ i, wave b i • h.toLp f = 0
    rw [← Finset.sum_smul,w,zero_smul]
  · change ∑ i, r i = 0
    apply Lp.ext
    filter_upwards [Lp.coeFn_fun_finsetSum Finset.univ r,ae_all_iff.mpr rr,
      Lp.coeFn_zero ℂ 2 volume] with x hx a d
    rw [hx,d]
    simp only [a,fr,Pi.sub_apply,Pi.smul_apply,smul_eq_mul,Finset.sum_sub_distrib,
      ← Finset.sum_mul,w,scatter_sum m _ hb,zero_mul,sub_zero,Pi.zero_apply]
  · refine ⟨F,_,_,dom,ur,fun i => ?_⟩
    filter_upwards [rr i] with x hx
    rw [hx]
    exact (sub_sub_cancel _ _).symm
  · have q := norm_le_pi_norm u 0
    simpa only [u,norm_smul,wave_norm,one_mul] using q
  · have c := (norm_nonneg _).trans (bd 0).choose_spec
    refine (pi_norm_le_iff_of_nonneg (add_nonneg c (norm_nonneg _))).mpr fun i => ?_
    refine (norm_sub_le _ _).trans (add_le_add (bd i).choose_spec ?_)
    rw [norm_smul,wave_norm,one_mul]

end Toda.SimpleNet
