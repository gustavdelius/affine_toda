module

public import TodaFluctuation.Obstruction
public import TodaFluctuation.FoldOrthogonal
public import TodaFluctuation.FoldChannel
public import TodaFluctuation.FoldThreshold

/-! The folded mode as an eigenvector in the weak operator graph.
Its line has no second member in the Hilbert space. -/
@[expose] public section
noncomputable section
namespace Toda.Pair
open Toda.Probe Toda.Domain Toda.Spectrum Toda.Folded Toda.WeakDomain
open MeasureTheory
variable {n a : ℕ} [NeZero (2*n)] {m : ℝ} {ξ : ℂ}

theorem threshold_block (ha : 0 < a) (h : a < n) (hm : 0 < m)
    (reg : Regular n a ξ (mass m n a)) :
    let μ := mass m n a
    let U := V m (bg n a ξ μ)
    let z := (mass m n (n-a):ℂ)^2
    let u := modeHead (n := n) a ξ μ
    let v := modeTangent (n := n) a ξ μ
    analyticOrderAt (spectral m n a) z = 2 ∧
    op U z u = 0 ∧ op U z v = u ∧ L2 u ∧ ¬ L2 v ∧
    (∫ x, ∑ i, u i x * u i x) = 0 ∧
    ∃ f : admissible (ZMod (2*n)), f.val = u ∧ toClasses f ≠ 0 ∧
      Graph U z (toClasses f) 0 ∧ ∀ g, ¬ Graph U z g (toClasses f) := by
  intro μ U z u v
  obtain ⟨eig,assoc,su,sv⟩ := equations ha h hm reg
  have hp := positive ha h.le hm
  have hd := D_ne ha h ξ
  have pot := (estimate ha h hm reg).1
  have t : u ∈ twice _ := twice_of_rhs pot su (fun _ => continuous_const) eig
  have l := modeHead_L2 hp hd reg
  let f : admissible (ZMod (2*n)) := ⟨u,t,l⟩
  refine ⟨spectral_order hm ha h,eig,assoc,l,modeTangent_not_L2 ha h hp ξ,
    orthogonal hp hd reg (symmetric _ _) su sv eig assoc, f,rfl, ?_, ?_, ?_⟩
  · intro zero
    have e : f = 0 := classes_injective (zero.trans (map_zero toClasses).symm)
    exact modeHead_ne hp a ξ (congrArg Subtype.val e)
  · have g := included (z := z) pot f 0 eig
    rwa [map_zero] at g
  · intro g hg
    obtain ⟨w,_,ew⟩ := realized pot f hg
    exact no_lift ha h hm reg w.property.1 w.property.2 ew

end Toda.Pair
