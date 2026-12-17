module

public import TodaResolvent.RieszPole

/-! The pole order equals the length of the longest Jordan chain, measured by the nilpotence order on the Riesz range. -/
@[expose] public section
noncomputable section
namespace Toda.Riesz
open Filter Topology Metric Complex circleIntegral
open scoped Real
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
variable {R : ℂ → E →L[ℂ] E} {G : E → E → Prop} {z : ℂ} {r : ℝ}

theorem powers (h : OnCircle G R z r) {n : ℕ}
    (van : ∀ x, moment R z r (n+1:ℕ) x = 0) (x : E) (j : ℕ) (hj : j ≤ n) :
    ((part R z r ^ j) (⟨projection R z r x,x,rfl⟩ : space R z r)).val =
      moment R z r j x := by
  induction j with
  | zero =>
    rw [pow_zero, Nat.cast_zero, zero_moment h]
    rfl
  | succ j ih =>
    have eq := step h (j:ℤ) (by omega) x
    rw [← Nat.cast_succ] at eq
    have t := descend h x (j+1) (n-j) (by rw [show j+1+(n-j) = n+1 by omega]; exact van x)
    rw [pow_succ']
    let y := (part R z r ^ j) (⟨projection R z r x,x,rfl⟩ : space R z r)
    change projection R z r (first R z r y.val) = _
    rw [show y.val = _ from ih (by omega),first_action h eq t,fixes h t]

theorem nilpotence_order {n : ℕ} (h : Resolves G R z) (m : MeromorphicAt R z)
    (o : meromorphicOrderAt R z = ((-(n:ℤ)-1 : ℤ) : WithTop ℤ)) :
    ∀ᶠ r in 𝓝[>] (0:ℝ), part R z r ^ (n+1) = 0 ∧ part R z r ^ n ≠ 0 := by
  filter_upwards [regular_circles h m, pole_moments m o] with r hr data
  obtain ⟨v,x,ne⟩ := data
  constructor
  · apply LinearMap.ext
    intro y
    apply kills hr y
    obtain ⟨u,hu⟩ := y.property
    rw [← hu]
    change tower G (n+1) (projection R z r u)
    rw [← zero_moment hr]
    exact descend hr u 0 (n+1) (by simpa using v u)
  · intro p
    have e := powers hr v x n le_rfl
    rw [p] at e
    exact ne e.symm

end Toda.Riesz
