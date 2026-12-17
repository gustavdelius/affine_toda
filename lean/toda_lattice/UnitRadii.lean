import SignedMajorant
open Finset Toda.Cylinder Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster.Geometry
variable {I : Type} [Fintype I] [DecidableEq I] (g : Geometry I) {m : ℕ}

def partOf (hm : 1 ≤ m) (i : I) := (g.partition hm i).exists.choose

omit [DecidableEq I] in
theorem part_spec (hm : 1 ≤ m) (i : I) : g.UnitAt m (g.partOf hm i) ∧ i ∈ g.partOf hm i :=
  (g.partition hm i).exists.choose_spec

theorem part_block (hm : 1 ≤ m) (i : I) : block (g.partOf hm) i = g.partOf hm i := by
  ext j
  simp only [block,mem_filter,mem_univ,true_and]
  constructor
  · intro h; rw [← h]; exact (g.part_spec hm j).2
  exact fun hj => g.unit_unique (g.part_spec hm j).1 (g.part_spec hm i).1 j (g.part_spec hm j).2 hj

theorem part_card (hm : 1 ≤ m) (i : I) : (block (g.partOf hm) i).card ≤ m := by
  rw [part_block]; exact (g.part_spec hm i).1.2.1

theorem exterior (hm : 1 ≤ m) (i j : I) (he : g.partOf hm j ≠ g.partOf hm i) :
    g.isolation (g.partOf hm i) ≤ g.d i j := by
  have hn : j ∉ g.partOf hm i := by
    rw [← part_block,block]; simp [he]
  unfold isolation
  apply min'_le
  exact mem_insert_of_mem (mem_image.mpr ⟨(i,j),mem_product.mpr
    ⟨(g.part_spec hm i).2,mem_sdiff.mpr ⟨mem_univ j,hn⟩⟩,rfl⟩)

def radius (l : ℝ) (B : Finset I) := min l (max 0 (g.isolation B / 3 - g.a))

theorem radius_nonneg {l : ℝ} (hl : 0 ≤ l) (B : Finset I) : 0 ≤ g.radius l B :=
  le_min hl (le_max_left _ _)

theorem radius_apart (hm : 1 ≤ m) {l : ℝ} (hl : 0 < l) (i j : I)
    (he : g.partOf hm j ≠ g.partOf hm i) :
    g.radius l (g.partOf hm i) + g.radius l (g.partOf hm j) + g.a < g.d i j ∨
    (g.radius l (g.partOf hm i) = 0 ∧ g.radius l (g.partOf hm j) = 0) := by
  have hi := g.exterior hm i j he
  have hj := g.exterior hm j i he.symm
  rw [g.symm j i] at hj
  by_cases hd : 3*g.a < g.d i j
  · left
    have hh (B) (h : g.isolation B ≤ g.d i j) : g.radius l B ≤ g.d i j/3 - g.a :=
      (min_le_right _ _).trans (max_le (by linarith) (by linarith))
    linarith [hh _ hi,hh _ hj,g.mesh]
  right
  have hz (B) (h : g.isolation B ≤ g.d i j) : g.radius l B = 0 := by
    rw [radius,max_eq_left (by linarith),min_eq_right hl.le]
  exact ⟨hz _ hi,hz _ hj⟩

def factor (m : ℕ) := (3*g.K+3)^(m-1) * 12

omit [Fintype I] [DecidableEq I] in
theorem factor_ge (m : ℕ) : 1 ≤ g.factor m := by
  have h := one_le_pow₀ (show 1 ≤ 3*g.K+3 by linarith [g.sep]) (n := m-1)
  unfold factor
  linarith

theorem close_labels (hm : 1 ≤ m) {l : ℝ} (hc : g.factor m * l ≤ g.D)
    (i : I) (hi : max (g.radius l (g.partOf hm i)) g.a < l) :
    m ≤ ((univ.erase i).filter fun j => g.d i j ≤
      g.factor m * max (g.radius l (g.partOf hm i)) g.a).card := by
  let B := g.partOf hm i
  let A := max (g.radius l B) g.a
  have hpos : 0 < g.factor m := one_pos.trans_le (g.factor_ge m)
  have hd : g.factor m * A < g.D := (mul_lt_mul_of_pos_left hi hpos).trans_le hc
  have h1 : g.radius l B < l := lt_of_le_of_lt (le_max_left _ _) hi
  have h2 := le_max_right (g.radius l B) g.a
  have h3 : g.isolation B / 3 - g.a ≤ g.radius l B := by
    rw [radius] at h1 ⊢
    rw [min_eq_right (by grind : max 0 (g.isolation B/3-g.a) ≤ l)]
    exact le_max_right _ _
  have hh : 2 * max (g.isolation B) g.a ≤ 12 * A := by
    unfold A
    have ha := g.mesh
    have hb := le_max_left (g.radius l B) g.a
    rcases le_total (g.isolation B) g.a with h|h
    · rw [max_eq_right h]; linarith
    rw [max_eq_left h]; linarith
  have hu := g.tightness (g.part_spec hm i).1 (g.part_spec hm i).2
  refine (g.nth_mono hu (t := g.factor m * A) ?_).resolve_left (not_le.mpr hd)
  rw [factor, mul_assoc]
  exact mul_le_mul_of_nonneg_left hh (pow_nonneg (by linarith [g.sep]) _)

end Toda.Cluster.Geometry
