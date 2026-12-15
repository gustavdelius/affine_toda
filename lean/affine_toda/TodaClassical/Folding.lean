module

public import TodaClassical.Roots
public import Mathlib.Basic.Real.Basic

/-! The C-fold of the 2n-cycle. Reflect the nodes by j ↦ -j. On the ambient
coordinate space the corresponding involution is x(i) ↦ -x(1-i). -/

@[expose] public section
open Matrix
noncomputable section
namespace Toda.Classical

variable {n : ℕ} [NeZero n]

def cnOrbit (j : ZMod (2*n)) : Finset (ZMod (2*n)) := {j, -j}

def cnNodes (n : ℕ) [NeZero n] := Finset.univ.image (cnOrbit (n := n))

def cnRoot (s : Finset (ZMod (2*n))) : ZMod (2*n) → ℝ :=
  (s.card : ℝ)⁻¹ • ∑ j ∈ s, root j

theorem cn_fixed_iff (j : ZMod (2*n)) : j = -j ↔ j.val = 0 ∨ j.val = n := by
  rw [← (ZMod.val_injective (2*n)).eq_iff, ZMod.neg_val]
  by_cases h : j = 0
  · simp [h]
  · rw [ite_eq_right h]
    have := (ZMod.val_ne_zero j).mpr h
    have := j.val_lt
    omega

omit [NeZero n] in
theorem cn_orbit_eq (i j : ZMod (2*n)) :
    cnOrbit i = cnOrbit j ↔ i = j ∨ i = -j := by
  constructor
  · intro h
    have e : i ∈ cnOrbit j := h ▸ (show i ∈ cnOrbit i by simp [cnOrbit])
    simpa [cnOrbit] using e
  · rintro (rfl | rfl)
    · rfl
    · ext k
      simp [cnOrbit, or_comm]

private theorem orbit_fiber (i : ZMod (2*n)) :
    (Finset.univ.filter fun j => cnOrbit j = cnOrbit i) = cnOrbit i := by
  ext k
  simp only [Finset.mem_filter, Finset.mem_univ, true_and, cn_orbit_eq]
  simp [cnOrbit]

/-- The endpoints have mark one, the remaining nodes mark two. -/
theorem cn_marks (j : ZMod (2*n)) :
    (cnOrbit j).card = if j.val = 0 ∨ j.val = n then 1 else 2 := by
  simp only [← cn_fixed_iff j]
  split
  next h =>
    have e : cnOrbit j = {j} := by unfold cnOrbit; rw [← h]; simp
    simp [e]
  next h => exact Finset.card_pair_eq_two_iff.mpr h

theorem cn_coxeter (n : ℕ) [NeZero n] : ∑ s ∈ cnNodes n, s.card = 2*n := by
  unfold cnNodes
  rw [Finset.sum_image' (fun _ => 1)]
  · simp [ZMod.card]
  · intro i _
    rw [orbit_fiber]
    simp

theorem cn_balance (n : ℕ) [NeZero n] :
    ∑ s ∈ cnNodes n, (s.card : ℝ) • cnRoot s = 0 := by
  unfold cnNodes
  rw [Finset.sum_image' (root (h := 2*n) (K := ℝ))]
  · exact balance ℝ (2*n)
  · intro i _
    have ne : (cnOrbit i).card ≠ 0 := Finset.card_ne_zero.mpr ⟨i, by simp [cnOrbit]⟩
    rw [orbit_fiber, cnRoot, smul_smul, mul_inv_cancel₀ (by exact_mod_cast ne), one_smul]

omit [NeZero n] in
private theorem opposite_not_adjacent (j : ZMod (2*n)) : j + 1 ≠ -j := by
  intro h
  let f := ZMod.castHom (dvd_mul_right 2 n) (ZMod 2)
  have e := congrArg f h
  rw [map_add, map_one, map_neg] at e
  have bad : ∀ k : ZMod 2, k + 1 ≠ -k := by decide
  exact bad _ e

private theorem opposite_orthogonal (j : ZMod (2*n)) (h : j ≠ -j) :
    (root j : ZMod (2*n) → ℝ) ⬝ᵥ root (-j) = 0 := by
  have h' : j ≠ -j+1 := by simpa using (opposite_not_adjacent (-j)).symm
  rw [cartan, ite_eq_right h, ite_eq_right h', ite_eq_right (opposite_not_adjacent j)]
  ring

theorem cn_root_sq (j : ZMod (2*n)) :
    cnRoot (cnOrbit j) ⬝ᵥ cnRoot (cnOrbit j) =
      if j.val = 0 ∨ j.val = n then 2 else 1 := by
  have hh : 2 ≤ 2*n := by have := NeZero.ne n; omega
  simp only [← cn_fixed_iff j]
  split
  next e =>
    have h : cnOrbit j = {j} := by unfold cnOrbit; rw [← e]; simp
    simp [h, cnRoot, length_sq j hh]
  next e =>
    have a := opposite_orthogonal j e
    have b : (root (-j) : ZMod (2*n) → ℝ) ⬝ᵥ root j = 0 := by rw [dotProduct_comm]; exact a
    unfold cnRoot cnOrbit
    rw [Finset.card_pair_eq_two_iff.mpr e, Finset.sum_pair e, smul_dotProduct, dotProduct_smul,
      add_dotProduct, dotProduct_add, dotProduct_add, a, b, length_sq j hh, length_sq (-j) hh]
    norm_num

def cnFixed (x : ZMod (2*n) → ℝ) : Prop := ∀ i, x i = -x (1-i)

omit [NeZero n] in
/-- The sign and the offset in the coordinate reflection carry the parent
root at j exactly to the one at -j. -/
theorem cn_reflect_root (j i : ZMod (2*n)) :
    (root (-j) i : ℝ) = -root j (1-i) := by
  have h : 1-i = j ↔ i = -j+1 := by
    rw [sub_eq_iff_eq_add, eq_comm, ← eq_sub_iff_add_eq', sub_eq_add_neg, add_comm]
  have g : 1-i = j+1 ↔ i = -j := by
    rw [sub_eq_iff_eq_add, eq_comm, ← eq_sub_iff_add_eq', show 1-(j+1) = -j by ring]
  simp only [root, Pi.sub_apply, Pi.single_apply, h, g]
  ring

omit [NeZero n] in
theorem cn_root_fixed (j : ZMod (2*n)) : cnFixed (cnRoot (cnOrbit j)) := by
  intro i
  by_cases e : j = -j
  · have h : cnOrbit j = {j} := by unfold cnOrbit; rw [← e]; simp
    have a := cn_reflect_root j i
    rw [← e] at a
    simpa [h, cnRoot] using a
  have a := cn_reflect_root j i
  have b := cn_reflect_root (-j) i
  rw [neg_neg] at b
  unfold cnRoot cnOrbit
  rw [Finset.sum_pair e]
  simp only [Pi.smul_apply, smul_eq_mul, Pi.add_apply, a, b]
  ring

theorem cn_projection {x : ZMod (2*n) → ℝ} (hx : cnFixed x) (j : ZMod (2*n)) :
    cnRoot (cnOrbit j) ⬝ᵥ x = root j ⬝ᵥ x := by
  have e : root (-j) ⬝ᵥ x = root j ⬝ᵥ x := by
    rw [root_dot, root_dot, hx (-j), hx (-j+1), show 1- -j = j+1 by ring,
      show 1-(-j+1) = j by ring]
    ring
  by_cases h : j = -j
  · have he : cnOrbit j = {j} := by unfold cnOrbit; rw [← h]; simp
    simp [he, cnRoot]
  unfold cnRoot cnOrbit
  rw [Finset.card_pair_eq_two_iff.mpr h, Finset.sum_pair h, smul_dotProduct,
    add_dotProduct, e, smul_eq_mul]
  push_cast
  ring

/-- Specialize f to t ↦ exp(βt) - 1 for the Toda potential. -/
theorem cn_restriction (f : ℝ → ℝ) {x : ZMod (2*n) → ℝ} (hx : cnFixed x) :
    ∑ s ∈ cnNodes n, (s.card : ℝ) * f (cnRoot s ⬝ᵥ x) = ∑ j, f (root j ⬝ᵥ x) := by
  unfold cnNodes
  refine Finset.sum_image' _ ?_
  intro i _
  rw [orbit_fiber]
  calc
    _ = ∑ _j ∈ cnOrbit i, f (cnRoot (cnOrbit i) ⬝ᵥ x) := by simp
    _ = _ := by
      refine Finset.sum_congr rfl fun j hj => ?_
      have e : cnOrbit j = cnOrbit i := (cn_orbit_eq j i).mpr (by simpa [cnOrbit] using hj)
      rw [← e, cn_projection hx]

/-- Nodes indexed by the unique representatives 0 through n. -/
theorem cn_node_count (n : ℕ) [NeZero n] : (cnNodes n).card = n+1 := by
  let g : ℕ → Finset (ZMod (2*n)) := fun j => cnOrbit (j : ZMod (2*n))
  have hn := NeZero.ne n
  have cover : cnNodes n = (Finset.range (n+1)).image g := by
    apply Finset.Subset.antisymm
    · intro s hs
      obtain ⟨j, _, rfl⟩ := Finset.mem_image.mp hs
      by_cases hj : j.val ≤ n
      · exact Finset.mem_image.mpr ⟨j.val, Finset.mem_range.mpr (by omega),
          by simp [g]⟩
      · refine Finset.mem_image.mpr ⟨(-j).val, Finset.mem_range.mpr ?_, ?_⟩
        · rw [ZMod.neg_val]
          split <;> omega
        · unfold g
          rw [ZMod.natCast_zmod_val]
          exact (cn_orbit_eq _ _).mpr (.inr rfl)
    · intro s hs
      obtain ⟨j, _, rfl⟩ := Finset.mem_image.mp hs
      exact Finset.mem_image_of_mem _ (Finset.mem_univ (j : ZMod (2*n)))
  rw [cover, Finset.card_image_of_injOn, Finset.card_range]
  intro i hi j hj he
  have hi' := Finset.mem_range.mp hi
  have hj' := Finset.mem_range.mp hj
  have vi := ZMod.val_natCast_of_lt (n := 2*n) (a := i) (by omega)
  have vj := ZMod.val_natCast_of_lt (n := 2*n) (a := j) (by omega)
  rcases (cn_orbit_eq _ _).mp he with e | e
  · rw [e, vj] at vi
    exact vi.symm
  · rw [e, ZMod.neg_val, vj] at vi
    split at vi
    next h => rw [h, ZMod.val_zero] at vj; omega
    next => omega

theorem cn_dual_coxeter (n : ℕ) [NeZero n] :
    ∑ s ∈ cnNodes n, (s.card : ℝ) * (cnRoot s ⬝ᵥ cnRoot s) / 2 = (n:ℝ) + 1 := by
  calc
    _ = ∑ _s ∈ cnNodes n, (1 : ℝ) := by
      apply Finset.sum_congr rfl
      intro s hs
      obtain ⟨j, _, rfl⟩ := Finset.mem_image.mp hs
      rw [cn_marks, cn_root_sq]
      split <;> norm_num
    _ = _ := by simp [cn_node_count]

/-- Restriction of the parent mass matrix to the fixed fields. -/
theorem cn_mass (m : ℝ) {x : ZMod (2*n) → ℝ} (hx : cnFixed x) (i : ZMod (2*n)) :
    (mass root (fun _ => 1) m *ᵥ x) i =
      m^2 * ∑ s ∈ cnNodes n, (s.card : ℝ) * cnRoot s i * (cnRoot s ⬝ᵥ x) := by
  rw [mass_apply]
  congr 1
  symm
  unfold cnNodes
  refine Finset.sum_image' _ ?_
  intro j _
  rw [orbit_fiber]
  have e : (cnOrbit j).card ≠ 0 := Finset.card_ne_zero.mpr ⟨j, by simp [cnOrbit]⟩
  have w : ((cnOrbit j).card : ℝ) * cnRoot (cnOrbit j) i = ∑ k ∈ cnOrbit j, (root k i : ℝ) := by
    simp only [cnRoot, Pi.smul_apply, smul_eq_mul, Finset.sum_apply, ← mul_assoc,
      mul_inv_cancel₀ (by exact_mod_cast e : ((cnOrbit j).card : ℝ) ≠ 0), one_mul]
  rw [w, Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro k hk
  have eq : cnOrbit k = cnOrbit j := (cn_orbit_eq k j).mpr (by simpa [cnOrbit] using hk)
  rw [← eq, cn_projection hx, one_mul]

/-- The dual endpoint in the floating interpolation differs from the dual Coxeter number. -/
def floating (h hd B : ℝ) := h + 1 / 2 * (hd - h) * B

theorem floating_endpoints (h hd : ℝ) :
    floating h hd 0 = h ∧ floating h hd 2 = hd := by
  unfold floating
  constructor <;> ring

theorem floating_cn (n : ℕ) (B : ℝ) :
    floating (2*n) (2*(n+1)) B = 2*n + B := by
  unfold floating
  ring

end Toda.Classical
