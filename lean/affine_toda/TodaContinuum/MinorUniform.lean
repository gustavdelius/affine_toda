module

public import TodaContinuum.MinorBound
public import Mathlib.Topology.UniformSpace.LocallyUniformConvergence

/-! Convergence along the mesh and the parameter simultaneously implies
local uniform convergence, without assuming the limit continuous. -/
@[expose] public section
noncomputable section
namespace Toda.Minor
open Filter Topology

variable {β : Type*} [TopologicalSpace β] {U : Set β} {F : ℕ → β → ℂ} {g : β → ℂ}

def Joint (F : ℕ → β → ℂ) (g : β → ℂ) (U : Set β) : Prop :=
  ∀ z ∈ U, Tendsto (fun t : ℕ × β => F t.1 t.2) (atTop ×ˢ 𝓝[U] z) (𝓝 (g z))

theorem pointwise (h : Joint F g U) {z : β} (hz : z ∈ U) :
    Tendsto (fun n => F n z) atTop (𝓝 (g z)) :=
  (h z hz).comp (tendsto_id.prodMk (tendsto_const_nhdsWithin hz))

theorem locally (h : Joint F g U) :
    TendstoLocallyUniformlyOn F g atTop U := by
  rw [Metric.tendstoLocallyUniformlyOn_iff]
  intro ε p z hz
  obtain ⟨l,hl,r,hr,t⟩ := eventually_prod_iff.mp
    (Metric.tendsto_nhds.mp (h z hz) (ε / 2) (half_pos p))
  refine ⟨{y | r y} ∩ U,inter_mem hr self_mem_nhdsWithin,?_⟩
  filter_upwards [hl] with n hn
  rintro y ⟨hy,hu⟩
  have v : dist (g y) (g z) ≤ ε / 2 :=
    le_of_tendsto ((pointwise h hu).dist tendsto_const_nhds) (hl.mono fun _ hm => (t hm hy).le)
  rw [← add_halves ε]
  exact (dist_triangle _ (g z) _).trans_lt
    (add_lt_add_of_le_of_lt v (by rw [dist_comm]; exact t hn hy))

theorem series {A : ℕ → β → ℕ → ℂ} {a : β → ℕ → ℂ}
    (terms : ∀ k, Joint (fun n z => A n z k) (fun z => a z k) U)
    (major : ∀ z ∈ U, ∃ b : ℕ → ℝ, Summable b ∧
      ∀ᶠ w in 𝓝[U] z, ∀ n k, ‖A n w k‖ ≤ b k) :
    Joint (fun n z => ∑' k, A n z k) (fun z => ∑' k, a z k) U := by
  intro z hz
  obtain ⟨b,s,q⟩ := major z hz
  apply tendsto_tsum_of_dominated_convergence (f := fun t : ℕ × β => A t.1 t.2)
    s (fun k => terms k z hz)
  exact (tendsto_snd.eventually q).mono fun t ht => ht t.1

end Toda.Minor
