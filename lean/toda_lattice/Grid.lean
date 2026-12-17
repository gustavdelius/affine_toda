import Bins

open Set MeasureTheory Toda.Cylinder Filter Topology
set_option autoImplicit false
noncomputable section
namespace Toda.NN.Grid

variable {a P L : ℝ} {T W : ℕ} [Fact (0 < P)]

def center (P a : ℝ) (u : Site T W) : Point P :=
  (↑((u.1.val:ℝ)*a), ((u.2.val:ℝ)+1)*a)

omit [Fact (0 < P)] in
theorem metric_eq (x y : Point P) : distance x y =
    dist (WithLp.toLp 2 x) (WithLp.toLp 2 y) := by
  rw [WithLp.prod_dist_eq_of_L2]
  rfl

omit [Fact (0 < P)] in
theorem center_distance (ht : ((T:ℝ)+1)*a = P) (u v : Site T W) :
    distance (center P a u) (center P a v) = periodicDist a u v := by
  subst P
  unfold periodicDist
  rw [WithLp.prod_dist_eq_of_L2]
  rfl

theorem radius (ha : 0 < a) (u : Site T W) (x : Point P) (hx : x ∈ rect P a u) :
    distance x (center P a u) ≤ a := by
  have ht : rep P a x.1 ∈ bin a (-a/2) u.1 := hx.1
  have hw : x.2 ∈ bin a (a/2) u.2 := hx.2
  have ht' : dist x.1 (center P a u).1 ≤ a/2 := by
    let t := rep P a x.1
    have he : (t : AddCircle P) = x.1 := AddCircle.coe_equivIoc
    change dist x.1 (↑((u.1.val:ℝ)*a) : AddCircle P) ≤ _
    rw [← he, dist_eq_norm, ← AddCircle.coe_sub]
    refine (QuotientAddGroup.norm_mk_le_norm (m := t - (u.1.val:ℝ)*a)).trans ?_
    rw [Real.norm_eq_abs, abs_le]
    dsimp [t]
    constructor <;> linarith [ht.1,ht.2]
  have hw' : dist x.2 (center P a u).2 ≤ a/2 := by
    rw [Real.dist_eq, abs_le]
    simp only [center]
    constructor <;> linarith [hw.1,hw.2]
  apply (Real.sqrt_le_iff).mpr
  have h1 := pow_le_pow_left₀ dist_nonneg ht' 2
  have h2 := pow_le_pow_left₀ dist_nonneg hw' 2
  exact ⟨ha.le, by nlinarith⟩

theorem rect_close (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P)
    (u v : Site T W) (x y : Point P) (hx : x ∈ rect P a u) (hy : y ∈ rect P a v) :
    distance x y ≤ periodicDist a u v + 2*a := by
  have h := radius ha u x hx
  have k := radius ha v y hy
  rw [← center_distance ht, metric_eq, metric_eq]
  rw [metric_eq] at h k
  rw [dist_comm] at k
  exact (dist_triangle4 _ (WithLp.toLp 2 (center P a u))
    (WithLp.toLp 2 (center P a v)) _).trans (by linarith)

open scoped Classical in
def lookup (P a : ℝ) [Fact (0 < P)] (T W : ℕ) (x : Point P) : Site T W :=
  if h : ∃ u : Site T W, x ∈ rect P a u then h.choose else (0,0)

theorem lookup_eq (ha : 0 < a) (u : Site T W) (x : Point P) (hx : x ∈ rect P a u) :
    lookup P a T W x = u := by
  have h : ∃ u : Site T W, x ∈ rect P a u := ⟨u,hx⟩
  rw [lookup, dite_eq_left h]
  exact Prod.ext (bin_unique (x := rep P a x.1) (b := -a/2) ha _ _ h.choose_spec.1 hx.1)
    (bin_unique (x := x.2) (b := a/2) ha _ _ h.choose_spec.2 hx.2)

def square (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L) : Mesh P L where
  T := T
  W := W
  a := a
  pos := ha
  time := ht
  space := hw
  cell := rect P a
  locate := lookup P a T W
  unique := lookup_eq ha
  meas u := (arc_meas P a u.1).prod measurableSet_Ioc
  size := rect_size ha ht hw
  close := fun x y => rect_close ha ht _ _ x y

theorem covers {a : ℕ → ℝ} {T W : ℕ → ℕ} (ha : ∀ k, 0 < a k)
    (ht : ∀ k, ((T k:ℝ)+1)*a k = P) (hw : ∀ k, ((W k:ℝ)+2)*a k = L)
    (hz : Tendsto a atTop (𝓝 0)) :
    Covers (fun k => square (ha k) (ht k) (hw k)) := by
  intro x hx
  obtain ⟨hl,hr⟩ := hx
  filter_upwards [hz.eventually (gt_mem_nhds hl),
    hz.eventually (gt_mem_nhds (sub_pos.mpr hr))] with k hk hk'
  obtain ⟨u,hu⟩ := rect_cover (ht k) (hw k) x ⟨by linarith,by linarith⟩
  change x ∈ rect P (a k) (lookup P (a k) (T k) (W k) x)
  rwa [lookup_eq (ha k) u x hu]

end Toda.NN.Grid
