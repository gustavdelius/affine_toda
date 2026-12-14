import Walk
import Mathlib.Analysis.Normed.Lp.ProdLp
import Mathlib.Analysis.Normed.Group.AddCircle

open Matrix Finset Toda.Newton
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder

variable {T W : ℕ} {a : ℝ}

def timeCoord (a : ℝ) (t : Time T) : AddCircle (((T:ℝ)+1)*a) := ↑((t.val : ℝ)*a)

def position (a : ℝ) (u : Site T W) :
    WithLp 2 (AddCircle (((T:ℝ)+1)*a) × ℝ) :=
  WithLp.toLp 2 (timeCoord a u.1, ((u.2.val:ℝ) + 1) * a)

def periodicDist (a : ℝ) (u v : Site T W) := dist (position a u) (position a v)

theorem next_time (a : ℝ) (t : Time T) :
    timeCoord a (t + 1) = timeCoord a t + (a : AddCircle (((T:ℝ)+1)*a)) := by
  unfold timeCoord
  rw [← AddCircle.coe_add]
  cases t using Fin.lastCases with
  | last =>
    rw [Fin.last_add_one]
    simp only [Fin.val_zero, Nat.cast_zero, zero_mul, Fin.val_last,
      show (T:ℝ) * a + a = ((T:ℝ)+1)*a by ring, AddCircle.coe_period]
    simp
  | cast i =>
    simp [add_mul]

theorem time_bond (ha : 0 < a) (t : Time T) (i : Fin (W+1)) :
    periodicDist a (t+1,i) (t,i) ≤ a := by
  rw [periodicDist, WithLp.prod_dist_eq_of_L2]
  change Real.sqrt (dist (timeCoord a (t+1)) (timeCoord a t) ^ 2 +
    dist (((i.val:ℝ)+1)*a) (((i.val:ℝ)+1)*a) ^ 2) ≤ a
  rw [next_time, dist_self, zero_pow (by decide : (2:ℕ) ≠ 0), add_zero,
      Real.sqrt_sq dist_nonneg, dist_eq_norm, add_sub_cancel_left]
  exact le_trans (QuotientAddGroup.norm_mk_le_norm (m := a)) (by simp [abs_of_pos ha])

theorem space_bond (ha : 0 < a) (t : Time T) (i : Fin W) :
    periodicDist a (t,i.succ) (t,i.castSucc) ≤ a := by
  rw [periodicDist, WithLp.prod_dist_eq_of_L2]
  change Real.sqrt (dist (timeCoord a t) (timeCoord a t) ^ 2 +
    dist (((i.succ.val:ℝ)+1)*a) (((i.castSucc.val:ℝ)+1)*a) ^ 2) ≤ a
  rw [dist_self, zero_pow (by decide : (2:ℕ) ≠ 0), zero_add, Real.sqrt_sq dist_nonneg,
      Real.dist_eq]
  simp only [Fin.val_succ, Fin.val_castSucc, Nat.cast_add, Nat.cast_one]
  ring_nf
  simp [abs_of_pos ha]

variable {I R : Type} [Fintype I] [DecidableEq I] [Fintype R]

def delta (a : ℝ) (s : I → Site T W) (i : I) : ℝ :=
  let cap := min (((T:ℝ)+1)*a) (((W:ℝ)+2)*a) / 4
  (insert cap ((univ.erase i).image fun j => periodicDist a (s i) (s j))).min'
    (insert_nonempty _ _)

def exteriorMax (B : Finset (Site T W)) (u : Site T W) : ℝ :=
  (insert 0 ((univ \ B).image (green T W u))).max' (insert_nonempty _ _)

/-- Lattice Newton theorem at the physical periodic distance. Zero is
included in the maximum to cover an empty exterior and killed exits. -/
theorem newton_bound (ha : 0 < a) (s : I → Site T W) (q : I → EuclideanSpace ℝ R) :
    let B := balls (periodicDist a) a s (delta a s)
    let p := fun i => mu (laplacian T W) (B i) (s i)
    let E := fun i => spread (green T W) (p i) (p i)
    (-(∑ i, ‖q i‖ ^ 2 * E i) ≤
      ∑ i, ∑ j ∈ univ.erase i, ⟪q i, q j⟫ * green T W (s i) (s j)) ∧
    ∀ i, E i ≤ min (green T W (s i) (s i)) (exteriorMax (B i) (s i)) := by
  intro B p E
  have hr (i j : I) (hij : i ≠ j) : delta a s i ≤ periodicDist a (s i) (s j) :=
    Finset.min'_le _ _ (mem_insert_of_mem (mem_image_of_mem _
      (mem_erase.mpr ⟨hij.symm, mem_univ j⟩)))
  have he := lattice_newton (periodicDist a) ha (fun _ => dist_self _)
    (fun _ _ => dist_comm _ _) (fun _ _ _ => dist_triangle _ _ _)
    (time_bond ha) (space_bond ha) s (delta a s) hr q
  refine ⟨he.1, fun i => le_min (he.2 i).1 ((he.2 i).2 _ ?_ ?_)⟩
  · exact Finset.le_max' _ _ (mem_insert_self _ _)
  · intro y hy
    exact Finset.le_max' _ _ (mem_insert_of_mem (mem_image_of_mem _ (mem_sdiff.mpr ⟨mem_univ y,hy⟩)))

end Toda.Cylinder
