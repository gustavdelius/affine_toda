import UnitRadii

open Finset Toda.Cylinder Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster

variable {T W m : ℕ} {a D l : ℝ} {I : Type}

def sites (ha : 0 < a) (hD : 0 < D) (x : I → Site T W) : Geometry I where
  d i j := min D (periodicDist a (x i) (x j))
  a := a
  K := 3
  D := D
  mesh := ha
  sep := by norm_num
  diag i := by rw [periodicDist,dist_self,min_eq_right hD.le]
  symm i j := by rw [periodicDist,periodicDist,dist_comm]
  tri i j k := by
    have hh : periodicDist a (x i) (x k) ≤ periodicDist a (x i) (x j) + periodicDist a (x j) (x k) :=
      dist_triangle _ _ _
    have h1 : 0 ≤ periodicDist a (x i) (x j) := dist_nonneg
    have h2 : 0 ≤ periodicDist a (x j) (x k) := dist_nonneg
    grind
  cap _ _ := min_le_left _ _

def inflation (m : ℕ) : ℝ := 12^(m-1) * 12

theorem inflation_ge (m : ℕ) : 1 ≤ inflation m := by
  unfold inflation
  linarith [one_le_pow₀ (show (1:ℝ) ≤ 12 by norm_num) (n := m-1)]

theorem sites_factor (ha : 0 < a) (hD : 0 < D) (x : I → Site T W) (m : ℕ) :
    (sites ha hD x).factor m = inflation m := by
  simp only [Geometry.factor,sites,inflation,show (3:ℝ)*3+3 = 12 by norm_num]

variable [Fintype I] [DecidableEq I]

theorem sites_apart (ha : 0 < a) (hD : 0 < D) (x : I → Site T W) (hm : 1 ≤ m) (hl : 0 < l) :
    Apart a x ((sites ha hD x).partOf hm) ((sites ha hD x).radius l) := by
  intro i j h
  exact ((sites ha hD x).radius_apart hm hl i j h).imp_left (fun hh =>
    hh.trans_le (min_le_right _ _))

omit [DecidableEq I] in
theorem sites_separate (ha : 0 < a) (hD : 0 < D) (x : I → Site T W) (hm : 1 ≤ m)
    (i j : I) (hne : i ≠ j) (hd : D ≤ max (periodicDist a (x i) (x j)) a) :
    (sites ha hD x).partOf hm i ≠ (sites ha hD x).partOf hm j := by
  let g := sites ha hD x
  intro h
  have hi := (g.part_spec hm i).2
  have hj : j ∈ g.partOf hm i := by rw [h]; exact (g.part_spec hm j).2
  rcases (g.part_spec hm i).1.2.2.1 with hs|hs
  · exact hne (card_le_one.mp hs i hi j hj)
  have hh : 3*max (min D (periodicDist a (x i) (x j))) (2*a) ≤ D := (hs i hi j hj).1
  grind

theorem sites_close (ha : 0 < a) (hD : 0 < D) (x : I → Site T W) (hm : 1 ≤ m)
    (hc : inflation m * l ≤ D) (i : I) :
    let g := sites ha hD x
    let A := max (g.radius l (g.partOf hm i)) a
    A < l → ∃ s : Finset I, m ≤ s.card ∧ ∀ j ∈ s, j ≠ i ∧
      max (periodicDist a (x i) (x j)) a ≤ inflation m * A := by
  intro g A hi
  have hh : g.factor m = inflation m := sites_factor ha hD x m
  have he := g.close_labels hm (l := l) (by rw [hh]; exact hc) i hi
  refine ⟨_,he,?_⟩
  intro j hj
  obtain ⟨hn,hb⟩ := mem_filter.mp hj
  refine ⟨(mem_erase.mp hn).1,max_le ?_ ?_⟩
  · have hu : 0 < inflation m := one_pos.trans_le (inflation_ge _)
    have hd := (mul_lt_mul_of_pos_left hi hu).trans_le hc
    rw [hh] at hb
    change min D (periodicDist a (x i) (x j)) ≤ inflation m * A at hb
    exact (min_le_iff.mp hb).resolve_left (not_le.mpr hd)
  have h1 : a ≤ A := le_max_right _ _
  exact h1.trans (le_mul_of_one_le_left (ha.le.trans h1) (inflation_ge m))

end Toda.Cluster
