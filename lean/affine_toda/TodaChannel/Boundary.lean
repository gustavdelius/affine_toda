module

public import TodaSector.Result

@[expose] public section
noncomputable section
namespace Toda.Channel
open Filter Topology Complex MeasureTheory Set Toda.Sector

variable {a c t M : ℝ} {w z b : ℂ}

/-- An edge with its parameter measure and the integrable heat weight. -/
structure Edge (a c t : ℝ) where
  path : ℝ → ℂ
  dom : Set ℝ
  meas : Measurable path
  inside : ∀ᵐ x ∂volume.restrict dom, path x ∈ frame a c
  decay : IntegrableOn (fun x => weight t (path x)) dom

def horizontal (a : ℝ) (ht : 0 < t) (y : ℝ) (hy : |y| = c) : Edge a c t where
  path x := x+y*I
  dom := Ioi a
  meas := by fun_prop
  inside := by
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx
    exact .inr ⟨by simpa using (mem_Ioi.mp hx).le,by simpa using hy⟩
  decay := by
    refine (integrableOn_exp_mul_Ioi (neg_neg_of_pos ht) a).mono' ?_ ?_
    · exact (show Continuous (fun x : ℝ => weight t (x+y*I)) by unfold weight; fun_prop).aestronglyMeasurable
    · filter_upwards with x
      simp [weight_norm]

def upright (a c t : ℝ) : Edge a c t where
  path y := a+y*I
  dom := Ioc (-c) c
  meas := by fun_prop
  inside := by
    filter_upwards [ae_restrict_mem measurableSet_Ioc] with y hy
    exact .inl ⟨by simp,by simpa using (abs_le.mpr ⟨hy.1.le,hy.2⟩ : |y| ≤ c)⟩
  decay := (show Continuous (fun y : ℝ => weight t (a+y*I)) by unfold weight; fun_prop
    ).integrableOn_Icc.mono_set Ioc_subset_Icc_self

def along (e : Edge a c t) (f : ℂ → ℂ) (x : ℝ) := weight t (e.path x) * f (e.path x)
def line (e : Edge a c t) (f : ℂ → ℂ) := ∫ x in e.dom, along e f x
def Good (a c t : ℝ) (f : ℂ → ℂ) := ∀ e : Edge a c t, IntegrableOn (along e f) e.dom

variable (hc : 0 < c) (ht : 0 < t)
include hc ht

theorem split_phase (a : ℝ) (f : ℂ → ℂ) :
    phaseIntegral f a c t = (2 * Real.pi * I : ℂ)⁻¹ *
      (line (horizontal (c := c) a ht (-c) (by rw [abs_neg,abs_of_pos hc])) f -
       line (horizontal a ht c (abs_of_pos hc)) f - I * line (upright a c t) f) := by
  unfold phaseIntegral contour vertical
  rw [intervalIntegral.integral_of_le (by linarith : -c ≤ c)]
  rfl

variable {f g : ℂ → ℂ}

theorem phase_change (h : ∀ z ∈ frame a c, f z = g z) :
    phaseIntegral f a c t = phaseIntegral g a c t := by
  have p (e : Edge a c t) : line e f = line e g := by
    apply integral_congr_ae
    filter_upwards [e.inside] with x hx
    rw [along,along,h _ hx]
  rw [split_phase hc ht,split_phase hc ht,p,p,p]

theorem phase_subtract (u : Good a c t f) (v : Good a c t g) :
    Good a c t (fun z => f z - g z) ∧
    phaseIntegral (fun z => f z - g z) a c t = phaseIntegral f a c t - phaseIntegral g a c t := by
  have r (e : Edge a c t) : along e (fun z => f z - g z) = fun x => along e f x - along e g x :=
    funext fun _ => mul_sub _ _ _
  have p (e : Edge a c t) : line e (fun z => f z - g z) = line e f - line e g := by
    rw [line,r,integral_sub (u e) (v e)]
    rfl
  refine ⟨fun e => by rw [r]; exact (u e).sub (v e),?_⟩
  simp only [split_phase hc ht,p]
  ring

theorem phase_scale (q : ℂ) (u : Good a c t f) :
    Good a c t (fun z => q * f z) ∧
    phaseIntegral (fun z => q * f z) a c t = q * phaseIntegral f a c t := by
  have r (e : Edge a c t) : along e (fun z => q * f z) = fun x => q * along e f x :=
    funext fun _ => mul_left_comm _ _ _
  have p (e : Edge a c t) : line e (fun z => q * f z) = q * line e f := by
    rw [line,r,integral_const_mul]
    rfl
  refine ⟨fun e => by rw [r]; exact (u e).const_mul q,?_⟩
  simp only [split_phase hc ht,p]
  ring

theorem phase_sum {ι : Type} (s : Finset ι) {F : ι → ℂ → ℂ} (u : ∀ i ∈ s, Good a c t (F i)) :
    Good a c t (fun z => ∑ i ∈ s, F i z) ∧
    phaseIntegral (fun z => ∑ i ∈ s, F i z) a c t = ∑ i ∈ s, phaseIntegral (F i) a c t := by
  have r (e : Edge a c t) : along e (fun z => ∑ i ∈ s, F i z) = fun x => ∑ i ∈ s, along e (F i) x :=
    funext fun _ => Finset.mul_sum ..
  have p (e : Edge a c t) : line e (fun z => ∑ i ∈ s, F i z) = ∑ i ∈ s, line e (F i) := by
    rw [line,r,integral_finsetSum s (fun i hi => u i hi e)]
    rfl
  refine ⟨fun e => by rw [r]; exact integrable_finsetSum s (fun i hi => u i hi e),?_⟩
  simp only [split_phase hc ht,p,mul_sub,Finset.mul_sum,Finset.sum_sub_distrib]

end Toda.Channel
