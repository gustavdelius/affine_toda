module

public import TodaResolvent.RegularDivide
public import TodaResolvent.AnalyticProfile
public import TodaResolvent.AnalyticClassical

/-! A channel witness for R1, R2 and R3, with the exact incoming family,
two homogeneous equations and the Taylor regularity used in Jordan theory. -/
@[expose] public section
noncomputable section
namespace Toda.Regular
open Filter Topology MeasureTheory Complex Toda.Domain Toda.HalfPlane Toda.Probe
open Toda.Cyclic (single channel κ pole)
variable {h : ℕ} [NeZero h] {m : ℝ} {a b c : ZMod h} {ξ z l : ℂ}

def direction (k : ℂ) (f : Profile h) (i : ZMod h) (x : ℝ) :=
  exp (-k*x) * f i x

structure Data (m : ℝ) (a b : ZMod h) (ξ z : ℂ) (p : ℕ) where
  q : ZMod h → ℝ → Taylor
  tails : ∀ i, Tails z p (q i)
  classical : ClassicalFamily (matrix m a ξ) tails
  common : ∀ i, (tails i).X = X m a b
  exactWave : ∀ i x w, (tails i).u x w = incoming m a b ξ w i x
  grow : ℂ → Profile h
  exactGrow : ∀ i x w, (tails i).G x w = grow w i x
  pos : 0 < (rate m b z).re
  near : ∀ᶠ w in 𝓝 z, op (matrix m a ξ) w (incoming m a b ξ w) = 0 ∧
    op (matrix m a ξ) w (grow w) = 0 ∧
    ∀ j, Tendsto (direction (rate m b w) (incoming m a b ξ w) j) atBot (𝓝 (channel b j)) ∧
      Tendsto (direction (rate m b w) (grow w) j) atTop (𝓝 (channel b j))

theorem profile_an (m : ℝ) (a b : ZMod h) (ξ : ℂ) (j : ZMod h) (x : ℝ)
    {k A B : ℂ → ℂ} (ak : AnalyticAt ℂ k z) (aa : AnalyticAt ℂ A z) (ab : AnalyticAt ℂ B z) :
    AnalyticAt ℂ (fun w => profile m a b ξ (k w) (A w) (B w) j x) z := by
  unfold profile
  exact (ak.mul analyticAt_const).cexp.mul
    ((aa.mul analyticAt_const).add (ab.mul analyticAt_const))

theorem limits (hm : 0 < m) (ha : a ≠ 0) (b : ZMod h) (ξ w : ℂ) (j : ZMod h) :
    Tendsto (direction (rate m b w) (incoming m a b ξ w) j) atBot (𝓝 (channel b j)) ∧
    Tendsto (direction (rate m b w) (incoming m a b ξ w) j) atTop (𝓝 (X m a b w * channel b j)) := by
  have e : direction (rate m b w) (incoming m a b ξ w) j =
      fun x => U m a b ξ j x + X m a b w * (channel b j - U m a b ξ j x) := by
    funext x
    rw [direction,incoming,profile,← mul_assoc,← exp_add,neg_mul,neg_add_cancel,exp_zero,one_mul,one_mul,W]
  rw [e]
  have p := left_U m a b ξ j hm ha
  have q := right_U m a b ξ j hm ha
  constructor
  · simpa using! p.add ((p.const_sub (channel b j)).const_mul (X m a b w))
  · simpa using! q.add ((q.const_sub (channel b j)).const_mul (X m a b w))

theorem assemble {p : ℕ} (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0)
    (reg : ∀ j x, single m a ξ j x ≠ 0) (t : ClosedAt m b z)
    (ne : rate m b z ≠ pole m a b) (ax : AnalyticAt ℂ (X m a b) z)
    (ord : analyticOrderAt (X m a b) z = p)
    (G : ℂ → Profile h) (ag : ∀ i x, AnalyticAt ℂ (fun w => G w i x) z)
    (sg : ∀ᶠ w in 𝓝 z, op (matrix m a ξ) w (G w) = 0)
    (rg : ∀ᶠ w in 𝓝 z, ∀ j, Tendsto (direction (rate m b w) (G w) j) atTop (𝓝 (channel b j)))
    (tail : ∀ i, ∃ F : ℂ → Lp ℂ 2 rightMeasure, AnalyticAt ℂ F z ∧
      ∀ᶠ w in 𝓝[≠] z, ∀ᵐ x ∂rightMeasure, F w x = incoming m a b ξ w i x - X m a b w * G w i x) :
    Nonempty (Data m a b ξ z p) := by
  obtain ⟨ak,pos,_⟩ := rate_info t
  have inc : ∀ᶠ w in 𝓝 z, op (matrix m a ξ) w (incoming m a b ξ w) = 0 := by
    filter_upwards [ak.continuousAt.eventually_ne ne] with w hw
    exact wave_sol hm ha hb reg w _ (dispersion m b w) hw
  have f (i x) : AnalyticAt ℂ (fun w => incoming m a b ξ w i x) z :=
    profile_an m a b ξ i x ak analyticAt_const ax
  choose q hq using fun i x => show ∃ Q, HasFPowerSeriesAt (fun w => incoming m a b ξ w i x) Q z from f i x
  choose L al el using fun i => left_profile m a b ξ i hm ha reg ak pos
    (analyticAt_const (v := (1:ℂ))) ax
  choose R ar er using tail
  let d (i) : Tails z p (q i) :=
    ⟨fun x w => incoming m a b ξ w i x,fun x w => G w i x,X m a b,L i,R i,
      hq i,ag i,ax,ord,al i,ar i,(el i).filter_mono nhdsWithin_le_nhds,er i⟩
  refine ⟨⟨q,d,HalfPlane.classical m a b ξ reg ak (analyticAt_const (v := (1:ℂ))) ax
    d (fun _ _ _ => rfl) inc,fun _ => rfl,fun _ _ _ => rfl,G,fun _ _ _ => rfl,pos,?_⟩⟩
  filter_upwards [inc,sg,rg] with w u v r
  exact ⟨u,v,fun j => ⟨(limits hm ha b ξ w j).1,r j⟩⟩

end Toda.Regular
