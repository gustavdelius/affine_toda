module

public import TodaResolvent.RieszFix
public import TodaResolvent.RieszShift

/-! A meromorphic inverse on the punctured disk gives a contour projection onto precisely the generalized nullspace. No assumptions on finite rank or boundedness of the original operator. -/
@[expose] public section
noncomputable section
namespace Toda.Riesz
open Filter Topology Metric Complex circleIntegral
open scoped Real
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
variable {R : ℂ → E →L[ℂ] E} {G : E → E → Prop} {z : ℂ} {r : ℝ}

theorem regular_circles (h : Resolves G R z) (m : MeromorphicAt R z) :
    ∀ᶠ r in 𝓝[>] (0:ℝ), OnCircle G R z r := by
  obtain ⟨s,hs,f⟩ := Metric.mem_nhdsWithin_iff.mp (h.and m.eventually_analyticAt)
  filter_upwards [self_mem_nhdsWithin, (gt_mem_nhds hs).filter_mono nhdsWithin_le_nhds]
    with r hr lt
  have p {w : ℂ} (hw : w ∈ sphere z r) : w ∈ ball z s ∩ {z}ᶜ := by
    refine ⟨mem_ball.mpr ((mem_sphere.mp hw).trans_lt lt), ?_⟩
    intro e
    change w = z at e
    rw [e, mem_sphere, dist_self] at hw
    exact (show 0 < r from hr).ne hw
  exact ⟨hr, fun _ hw => (f (p hw)).2.continuousAt.continuousWithinAt,
    fun _ hw => (f (p hw)).1⟩

theorem vanishing (m : MeromorphicAt R z) :
    ∃ n : ℕ, ∀ᶠ r in 𝓝[>] (0:ℝ), ∀ x, moment R z r n x = 0 := by
  obtain ⟨n,a⟩ := m
  refine ⟨n, ?_⟩
  let F := fun w : ℂ => (w-z)^n • R w
  have d : ∀ᶠ w in 𝓝 z, DifferentiableAt ℂ F w :=
    a.eventually_analyticAt.mono fun _ h => h.differentiableAt
  filter_upwards [self_mem_nhdsWithin,
    (eventually_closedBall_subset d).filter_mono nhdsWithin_le_nhds] with r hr hd
  intro x
  have g : DifferentiableOn ℂ F (closedBall z r) := fun _ hw => (hd hw).differentiableWithinAt
  have pos := (show 0 < r from hr).le
  have e := DiffContOnCl.circleIntegral_eq_zero pos
    (g.mono closure_ball_subset_closedBall).diffContOnCl
  have ci := (g.continuousOn.mono sphere_subset_closedBall).circleIntegrable pos
  have hx := congrArg (fun t : E →L[ℂ] E => t x) e
  change (∮ w in C(z,r), F w) x = 0 at hx
  rw [integrate_apply ci] at hx
  simp only [F, smul_apply] at hx
  simp only [moment,zpow_natCast,hx,smul_zero]

theorem descend (h : OnCircle G R z r) (x : E) (k n : ℕ)
    (van : moment R z r (k+n:ℕ) x = 0) : tower G n (moment R z r k x) := by
  induction n generalizing k with
  | zero => exact van
  | succ n ih =>
    have j := step h k (by omega) x
    refine ⟨moment R z r (k+1:ℕ) x, by simpa using j, ih (k+1) ?_⟩
    rw [show k+1+n = k+(n+1) by omega]
    exact van

theorem spectral (h : Resolves G R z) (m : MeromorphicAt R z) :
    ∀ᶠ r in 𝓝[>] (0:ℝ),
      (∀ x, projection R z r (projection R z r x) = projection R z r x) ∧
      Set.range (projection R z r) = {x | ∃ n, tower G n x} ∧
      ∃ n, ∀ x, tower G n (projection R z r x) := by
  obtain ⟨n,van⟩ := vanishing m
  filter_upwards [regular_circles h m,van] with r hr v
  have t (x : E) : tower G n (projection R z r x) := by
    rw [← zero_moment hr]
    exact descend hr x 0 n (by simpa using v x)
  refine ⟨fun x => fixes hr (t x), ?_, n, t⟩
  ext x
  constructor
  · rintro ⟨y,rfl⟩
    exact ⟨n,t y⟩
  · rintro ⟨k,hk⟩
    exact ⟨x,fixes hr hk⟩

end Toda.Riesz
