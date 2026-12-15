import Correlations

open Set MeasureTheory Toda.Cylinder
set_option autoImplicit false
noncomputable section
namespace Toda.NN.Grid

variable {a b x P L : ℝ} {n T W : ℕ}

def bin (a b : ℝ) (i : Fin n) : Set ℝ :=
  Ioc (b + i.val*a) (b + (i.val+1:ℝ)*a)

theorem bin_subset (ha : 0 < a) (i : Fin n) :
    bin a b i ⊆ Ioc b (b + n*a) := by
  apply Ioc_subset_Ioc
  · exact le_add_of_nonneg_right (by positivity)
  · exact add_le_add_right (mul_le_mul_of_nonneg_right
      (by exact_mod_cast i.isLt : (i.val:ℝ)+1 ≤ n) ha.le) _

theorem bin_cover (hx : x ∈ Ioc b (b + n*a)) : ∃ i : Fin n, x ∈ bin a b i := by
  induction n with
  | zero => simp at hx
  | succ n ih =>
    by_cases h : x ≤ b + n*a
    · obtain ⟨i,hi⟩ := ih ⟨hx.1,h⟩
      exact ⟨i.castSucc, hi⟩
    · refine ⟨Fin.last n, lt_of_not_ge h, ?_⟩
      simpa only [Nat.cast_succ, Fin.val_last] using hx.2

theorem bin_unique (ha : 0 < a) (i j : Fin n) (hi : x ∈ bin a b i)
    (hj : x ∈ bin a b j) : i = j := by
  have aux (k l : Fin n) (hk : x ∈ bin a b k) (hl : x ∈ bin a b l) : l ≤ k := by
    by_contra! h
    have he := mul_le_mul_of_nonneg_right
      (by exact_mod_cast h : (k.val:ℝ)+1 ≤ l.val) ha.le
    exact (not_lt_of_ge (hk.2.trans (add_le_add_right he b))) hl.1
  exact le_antisymm (aux j i hj hi) (aux i j hi hj)

theorem bin_size (a b : ℝ) (i : Fin n) : volume (bin a b i) = ENNReal.ofReal a := by
  rw [bin, Real.volume_Ioc]
  ring_nf

variable [Fact (0 < P)]

def rep (P a : ℝ) [Fact (0 < P)] (t : AddCircle P) : ℝ :=
  AddCircle.equivIoc P (-a/2) t

def arc (P a : ℝ) [Fact (0 < P)] (i : Time T) :=
  rep P a ⁻¹' bin a (-a/2) i

theorem arc_meas (P a : ℝ) [Fact (0 < P)] (i : Time T) : MeasurableSet (arc P a i) :=
  measurableSet_Ioc.preimage (measurable_subtype_coe.comp
    (AddCircle.measurableEquivIoc P (-a/2)).measurable)

theorem arc_size (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (i : Time T) :
    volume (arc P a i) = ENNReal.ofReal a := by
  rw [AddCircle.add_projection_respects_measure P (-a/2) (arc_meas _ _ _),
    ← bin_size a (-a/2) i]
  congr 1
  ext t
  have he (h : t ∈ Ioc (-a/2) (-a/2+P)) : rep P a (t : AddCircle P) = t := by
    rw [rep, AddCircle.equivIoc_coe_eq h]
  change (rep P a (t : AddCircle P) ∈ bin a (-a/2) i ∧ _) ↔ _
  constructor
  · rintro ⟨hx,hy⟩
    rwa [he hy] at hx
  · intro h
    have hh := bin_subset ha i h
    rw [Nat.cast_succ, ht] at hh
    exact ⟨by rwa [he hh],hh⟩

def rect (P a : ℝ) [Fact (0 < P)] (u : Site T W) :=
  arc P a u.1 ×ˢ bin a (a/2) u.2

theorem rect_size (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L)
    (u : Site T W) : (cylinder P L).real (rect P a u) = a^2 := by
  have hs : bin a (a/2) u.2 ⊆ Ioo 0 L := by
    intro x hx
    obtain ⟨hl,hr⟩ := bin_subset ha _ hx
    rw [Nat.cast_succ] at hr
    constructor <;> linarith
  rw [Measure.real, cylinder, rect, Measure.prod_prod, arc_size ha ht,
    Measure.restrict_apply (show MeasurableSet (bin a (a/2) u.2) from measurableSet_Ioc), inter_eq_self_of_subset_left hs, bin_size,
    ENNReal.toReal_mul, ENNReal.toReal_ofReal ha.le, sq]

theorem rect_cover (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L)
    (y : Point P) (hy : y.2 ∈ Ioc (a/2) (L-a/2)) : ∃ u : Site T W, y ∈ rect P a u := by
  have h : rep P a y.1 ∈ Ioc (-a/2) (-a/2 + ((T+1:ℕ):ℝ)*a) := by
    rw [Nat.cast_succ, ht]
    exact (AddCircle.equivIoc P (-a/2) y.1).property
  have hh : y.2 ∈ Ioc (a/2) (a/2 + ((W+1:ℕ):ℝ)*a) := by
    rw [Nat.cast_succ, show a/2 + ((W:ℝ)+1)*a = L-a/2 by linarith]
    exact hy
  obtain ⟨t,ht'⟩ := bin_cover h
  obtain ⟨i,hi⟩ := bin_cover hh
  exact ⟨(t,i),ht',hi⟩

end Toda.NN.Grid
