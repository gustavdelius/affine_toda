import TodaWindow
open Real Filter Topology Finset MeasureTheory Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Cylinder.Mode
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster
variable {J R : Type} [Fintype R] {M : ℕ} {β : ℝ}


def total (α : J → Field R) (s : Multiset J) := (s.map α).sum
def squares (α : J → Field R) (s : Multiset J) := (s.map fun j => ‖α j‖^2).sum
def rootDeficit (α : J → Field R) (s : Multiset J) := squares α s - ‖total α s‖^2

/-- The threshold for β². Nonpositive denominators impose no restriction. -/
def uv (α : J → Field R) : ℝ :=
  sInf {r : ℝ | ∃ s : Multiset J, 2 ≤ s.card ∧ 0 < rootDeficit α s ∧
    r = 8*π*((s.card:ℝ)-1) / rootDeficit α s}

def admissible (α : J → Field R) (w : Fin M → Field R) (β : ℝ) : Prop :=
  ∀ j (s : Multiset J), 0 < s.card →
    β^2/(4*π) * (squares α s + ‖w j‖^2 - ‖w j + total α s‖^2) < 2*(s.card:ℝ)

variable {α : J → Field R}

theorem uv_le {s : Multiset J} (hs : 2 ≤ s.card) (hp : 0 < rootDeficit α s) :
    uv α ≤ 8*π*((s.card:ℝ)-1) / rootDeficit α s := by
  unfold uv
  refine csInf_le ⟨0,?_⟩ ⟨s,hs,hp,rfl⟩
  rintro _ ⟨t,ht,hd,rfl⟩
  have h : 1 ≤ (t.card:ℝ) := by exact_mod_cast (show 1 ≤ t.card by omega)
  exact div_nonneg (mul_nonneg (by positivity) (sub_nonneg.mpr h)) hd.le

theorem uv_upper {i j : J} (h : ⟪α i, α j⟫ ≤ -1) : uv α ≤ 4*π := by
  let s : Multiset J := i ::ₘ j ::ₘ 0
  have he : rootDeficit α s = -2 * ⟪α i, α j⟫ := by
    simp [rootDeficit,s,squares,total,norm_add_sq_real]
  have hc : s.card = 2 := by simp [s]
  have hp : 0 < rootDeficit α s := by rw [he]; linarith
  refine (uv_le hc.ge hp).trans ((div_le_iff₀ hp).mpr ?_)
  rw [hc]
  push_cast
  nlinarith [mul_le_mul_of_nonneg_left (show 2 ≤ rootDeficit α s by linarith)
    (show 0 ≤ 4*π by positivity)]

theorem bulk (hu : β^2 < uv α) (s : Multiset J) (hs : 2 ≤ s.card) :
    β^2/(4*π) * rootDeficit α s < 2*((s.card:ℝ)-1) := by
  by_cases hd : 0 < rootDeficit α s
  · have h := (lt_div_iff₀ hd).mp (hu.trans_le (uv_le hs hd))
    rw [div_mul_eq_mul_div,div_lt_iff₀ (by positivity)]
    linarith
  have h : 1 < (s.card:ℝ) := by exact_mod_cast (show 1 < s.card by omega)
  exact lt_of_le_of_lt (mul_nonpos_of_nonneg_of_nonpos (by positivity) (le_of_not_gt hd))
    (by linarith)

theorem collect [Nonempty J] {I : Type} (s : Finset I) (x : I → Field R)
    (hx : ∀ i ∈ s, x i ∈ Set.range α) :
    ∃ t : Multiset J, t.card = s.card ∧ squares α t = ∑ i ∈ s, ‖x i‖^2 ∧
      total α t = ∑ i ∈ s, x i := by
  classical
  choose! f hf using hx
  refine ⟨s.val.map f,Multiset.card_map _ _,?_,?_⟩
  · rw [squares,Multiset.map_map]
    exact sum_congr (s₁ := s) rfl (fun i hi => by simp [hf i hi])
  rw [total,Multiset.map_map]
  exact sum_congr (s₁ := s) rfl (fun i hi => hf i hi)

theorem noCollapse_of_uv [Nonempty J] {w : Fin M → Field R}
    (hu : β^2 < uv α) (he : admissible α w β) : NoCollapse α w β := by
  classical
  intro I s x hs hx
  rcases hx with h|⟨j,hj,⟨k,hk⟩,h⟩
  · obtain ⟨t,ht,ha,hb⟩ := collect s x h
    have hd := bulk hu t (by omega)
    rwa [rootDeficit,ht,ha,hb] at hd
  obtain ⟨t,ht,ha,hb⟩ := collect (α := α) (s.erase j) x
    (fun i hi => h i (mem_erase.mp hi).2 (mem_erase.mp hi).1)
  have hc : t.card + 1 = s.card := by rw [ht,card_erase_add_one hj]
  have hd := he k t (by omega)
  rw [ha,hb,hk] at hd
  rw [← sum_erase_add _ _ hj,← add_sum_erase _ (fun i => x i) hj,← hc]
  push_cast
  linarith

end Toda.Cluster
