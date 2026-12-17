import SiteUnits

open Real Finset Equiv Toda.Cylinder Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster

variable {T W N M m : ℕ} {a r l : ℝ}

def before (p : Perm (Fin N)) : Labels N M → Labels N M → Prop
  | .inl j, .inl i => p j < p i
  | .inr _, .inl _ => True
  | _, .inr _ => False

def reg (a : ℝ) (x y : Site T W) := max (periodicDist a x y) a
def selfLog (a l r : ℝ) := log (max 1 (l / max r a))
def edgeLog (a l : ℝ) (m : ℕ) (x y : Site T W) := log (max 1 (inflation m*l / reg a x y))

theorem reg_pos (ha : 0 < a) (x y : Site T W) : 0 < reg a x y := ha.trans_le (le_max_right _ _)
theorem selfLog_nonneg (a l r : ℝ) : 0 ≤ selfLog a l r := log_nonneg (le_max_left _ _)

theorem selfLog_active (ha : 0 < a) (h : 0 < selfLog a l r) : max r a < l := by
  by_contra! hh
  rw [selfLog,max_eq_left ((div_le_one (ha.trans_le (le_max_right _ _))).mpr hh),log_one] at h
  exact lt_irrefl _ h

theorem selfLog_le (ha : 0 < a) (hl : 0 < l) (x y : Site T W)
    (h : reg a x y ≤ inflation m * max r a) :
    selfLog a l r ≤ edgeLog a l m x y := by
  apply log_le_log (one_pos.trans_le (le_max_left _ _))
  apply max_le_max le_rfl
  rw [div_le_div_iff₀ (ha.trans_le (le_max_right _ _)) (reg_pos ha x y)]
  linarith [mul_le_mul_of_nonneg_left h hl.le]

theorem pair_active (ha : 0 < a) (hr : r ≤ l) (m : ℕ) (x y : Site T W)
    (h : 0 < pairScale a r x y) :
    selfLog a l r + pairScale a r x y ≤ edgeLog a l m x y := by
  have hd := reg_pos ha x y
  have he : reg a x y < r := by
    by_contra! he
    have hh : 0 < log (max 1 (r/reg a x y)) := h.trans_le (pairScale_le ha r x y)
    rw [max_eq_left ((div_le_one hd).mpr he),log_one] at hh
    exact lt_irrefl _ hh
  have ht := hd.trans he
  have hh : a ≤ r := (le_max_right _ _).trans he.le
  refine (add_le_add_right (pairScale_le ha r x y) _).trans ?_
  change selfLog a l r + log (max 1 (r/reg a x y)) ≤ _
  have hl := ht.trans_le hr
  rw [selfLog,max_eq_left hh,max_eq_right ((one_le_div ht).mpr hr),
    max_eq_right ((one_le_div hd).mpr he.le),← log_mul (by positivity) (by positivity),
    div_mul_div_cancel₀ ht.ne']
  apply log_le_log (by positivity)
  exact (div_le_div_of_nonneg_right (le_mul_of_one_le_left (ht.le.trans hr) (inflation_ge m)) hd.le).trans
    (le_max_right _ _)

open scoped Classical in
def earlier (p : Perm (Fin N)) (i : Labels N M) := univ.filter (fun j => before p j i)

def score (a l : ℝ) (m : ℕ) (x : Labels N M → Site T W) (p : Perm (Fin N)) (i : Labels N M) :=
  (insert 0 ((earlier p i).image (fun j => edgeLog a l m (x i) (x j)))).max' (insert_nonempty _ _)

theorem score_nonneg (a l : ℝ) (m : ℕ) (x : Labels N M → Site T W)
    (p : Perm (Fin N)) (i : Labels N M) : 0 ≤ score a l m x p i :=
  le_max' _ _ (mem_insert_self _ _)

theorem score_lead (a l : ℝ) (m : ℕ) (x : Labels N M → Site T W)
    (p : Perm (Fin N)) (i j : Labels N M) (h : before p j i) :
    edgeLog a l m (x i) (x j) ≤ score a l m x p i := by
  classical
  unfold score
  apply le_max'
  exact mem_insert_of_mem (mem_image.mpr ⟨j,mem_filter.mpr ⟨mem_univ _,h⟩,rfl⟩)

theorem score_fixed (a l : ℝ) (m : ℕ) (x : Labels N M → Site T W)
    (p : Perm (Fin N)) (i : Fin M) : score a l m x p (.inr i) = 0 := by
  have he : earlier p (Sum.inr i) = ∅ := by
    ext j
    cases j <;> simp [earlier,before]
  simp [score,he]

end Toda.Cluster
