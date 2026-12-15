module

public import TodaContinuum.Jordan
public import TodaContinuum.PhysicalDecay

/-! Uniqueness can be tested by differencing weak solutions. The
perturbation always takes values in the physical plane. -/
@[expose] public section
noncomputable section
namespace Toda.FreeMode
open Filter MeasureTheory Toda.Domain Toda.WeakDomain Toda.Modal
open Toda.Classical (wave wave_mem particleMass)
variable {h : ℕ} [NeZero h] {m : ℝ} {z : ℂ}

theorem weak_sub {f g u v : ℝ → ℂ} (hf : MemLp f 2 volume) (hg : MemLp g 2 volume)
    (hu : MemLp u 2 volume) (hv : MemLp v 2 volume) (a : Weak f g) (b : Weak u v) :
    Weak (f-u) (g-v) := by
  intro φ hs hφ
  have p : MemLp φ 2 volume := hφ.continuous.memLp_of_hasCompactSupport hs
  have q : MemLp (deriv φ) 2 volume := (hφ.continuous_deriv le_rfl).memLp_of_hasCompactSupport hs.deriv
  simp only [Pi.sub_apply,sub_mul]
  rw [integral_sub (f := fun x => f x * deriv φ x) (g := fun x => u x * deriv φ x)
      (hf.integrable_mul q) (hu.integrable_mul q),
    integral_sub (f := fun x => g x * φ x) (g := fun x => v x * φ x)
      (hg.integrable_mul p) (hv.integrable_mul p),a φ hs hφ,b φ hs hφ]
  abel

theorem h2_sub {f g w u v t : ℝ → ℂ} (a : H2 f g w) (b : H2 u v t) :
    H2 (f-u) (g-v) (w-t) :=
  ⟨a.zero.sub b.zero,a.first.sub b.first,a.second.sub b.second,
    weak_sub a.zero a.first b.zero b.first a.weak_first b.weak_first,
    weak_sub a.first a.second b.first b.second a.weak_second b.weak_second⟩

theorem diff {ι : Type} [Fintype ι] {V : ℝ → ι → ι → ℂ} {u v r : State ι}
    (a : Graph V z u r) (b : Graph V z v r) : Graph V z (u-v) 0 := by
  obtain ⟨f,g,w,p,e,d⟩ := a
  obtain ⟨f',g',w',p',e',d'⟩ := b
  refine ⟨f-f',g-g',w-w',fun i => h2_sub (p i) (p' i),fun i => ?_,fun i => ?_⟩
  · filter_upwards [Lp.coeFn_sub (u i) (v i),e i,e' i] with x t l m
    simp only [Pi.sub_apply,t,l,m]
  · filter_upwards [d i,d' i,Lp.coeFn_zero ℂ 2 volume] with x t y l
    simp only [Pi.sub_apply,t,y,applyV,mul_sub,Finset.sum_sub_distrib,Pi.zero_apply,l]
    ring

theorem delta_col (m : ℝ) (a : ZMod h) (ξ : ℂ) (j : ZMod h) (x : ℝ) :
    ∑ i, Physical.delta m a ξ i j x = 0 := by
  simp only [Physical.delta,Finset.sum_sub_distrib,Physical.col_sum,Physical.free_entry]
  rw [Finset.sum_comm]
  simp only [← Finset.sum_mul,← Finset.mul_sum,Physical.root_sum,mul_zero,zero_mul,
    Finset.sum_const_zero,sub_zero]

theorem delta_plane {f : State (ZMod h)} {a : ZMod h} {ξ : ℂ} {u : State (ZMod h)}
    (e : ∀ i, ∀ᵐ x : ℝ, u i x = ∑ j, Physical.delta m a ξ i j x * f j x) : u ∈ plane h := by
  change ∑ i, u i = 0
  apply Lp.ext
  filter_upwards [Lp.coeFn_fun_finsetSum Finset.univ u,ae_all_iff.mpr e,
    Lp.coeFn_zero ℂ 2 volume] with x s t r
  rw [s,r]
  simp_rw [t]
  rw [Finset.sum_comm]
  simp only [← Finset.sum_mul,delta_col,zero_mul,Finset.sum_const_zero,Pi.zero_apply]

end Toda.FreeMode
