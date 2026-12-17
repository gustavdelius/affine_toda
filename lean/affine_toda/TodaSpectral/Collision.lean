module

public import TodaSpectral.Threshold

/-! The coincident zero and pole in the a₃ example after lem-wronskian. -/
@[expose] public section
noncomputable section
namespace Toda.Threshold
open Complex Filter Topology

def X13 (m k : ℂ) := I*k / (I*k + m)
def X11 (m k : ℂ) := (I*k - m) / (I*k)

theorem collision {m : ℂ} (hm : m ≠ 0) :
    meromorphicOrderAt (X13 m) 0 = 1 ∧
    meromorphicOrderAt (X11 m) 0 = -1 ∧
    meromorphicOrderAt (X13 m * X11 m) 0 = 0 := by
  let a := fun k : ℂ => I*k
  have ha : AnalyticAt ℂ a 0 := analyticAt_const.mul analyticAt_id
  have hp : AnalyticAt ℂ (fun k => a k+m) 0 := ha.add analyticAt_const
  have hn : AnalyticAt ℂ (fun k => a k-m) 0 := ha.sub analyticAt_const
  have h : meromorphicOrderAt a 0 = 1 := by
    change meromorphicOrderAt (I • (id : ℂ → ℂ)) 0 = 1
    rw [meromorphicOrderAt_const_smul_eq_meromorphicOrderAt I_ne_zero, meromorphicOrderAt_id]
  have zero {u : ℂ → ℂ} (hu : AnalyticAt ℂ u 0) (ne : u 0 ≠ 0) :
      meromorphicOrderAt u 0 = 0 := by
    rw [hu.meromorphicOrderAt_eq, hu.analyticOrderAt_eq_zero.mpr ne]
    simp
  have z : meromorphicOrderAt (X13 m) 0 = 1 := by
    change meromorphicOrderAt (a / (fun k => a k+m)) 0 = 1
    rw [meromorphicOrderAt_div ha.meromorphicAt hp.meromorphicAt, h, zero hp (by simp [a, hm])]
    simp
  have p : meromorphicOrderAt (X11 m) 0 = -1 := by
    change meromorphicOrderAt ((fun k => a k-m) / a) 0 = -1
    rw [meromorphicOrderAt_div hn.meromorphicAt ha.meromorphicAt, h, zero hn (by simp [a, hm])]
    simp
  refine ⟨z, p, ?_⟩
  have u : MeromorphicAt (X13 m) 0 := ha.meromorphicAt.div hp.meromorphicAt
  have v : MeromorphicAt (X11 m) 0 := hn.meromorphicAt.div ha.meromorphicAt
  rw [meromorphicOrderAt_mul u v, z, p]
  norm_num

/-- The physical product has removable value −1 although totalized
division assigns the product zero at k = 0. -/
theorem collision_limit {m : ℂ} (hm : m ≠ 0) :
    Tendsto (X13 m * X11 m) (𝓝[≠] 0) (𝓝 (-1)) := by
  let r := fun k : ℂ => (I*k-m)/(I*k+m)
  have hr : ContinuousAt r 0 := by
    unfold r
    exact ((continuousAt_const.mul continuousAt_id).sub continuousAt_const).div
      ((continuousAt_const.mul continuousAt_id).add continuousAt_const) (by simp [hm])
  have e : r 0 = -1 := by simp [r, hm]
  rw [← e]
  apply hr.continuousWithinAt.tendsto.congr'
  filter_upwards [self_mem_nhdsWithin] with k hk
  have ne := mul_ne_zero I_ne_zero (show k ≠ 0 from hk)
  simp only [Pi.mul_apply, X13, X11, r]
  rw [mul_comm (_ / _) (_ / _), div_mul_div_cancel₀ ne]

end Toda.Threshold
