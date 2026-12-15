import Tail

open MeasureTheory Finset
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda.NN

variable {X : Type} [MetricSpace X] [MeasurableSpace X] {μ : Measure X}
  {d : X → X → ℝ} {A : ℝ≥0∞}

/-- d may be the Euclidean product metric even when the ambient metric
is the sup metric. The latter controls the area of the exceptional set. -/
structure Planar (μ : Measure X) (d : X → X → ℝ) : Prop where
  meas : Measurable (Function.uncurry d)
  lower : ∀ x y, dist x y ≤ d x y
  area : ∀ y r, 0 ≤ r → μ (Metric.closedBall y r) ≤ ENNReal.ofReal (4*r^2)

def kernel (d : X → X → ℝ) (x y : X) := (ENNReal.ofReal (d x y ^ 2))⁻¹
def scaled (d : X → X → ℝ) (n : ℕ) (x y : X) := kernel d x y / n

omit [MetricSpace X] [MeasurableSpace X] in
theorem high (x y : X) {n : ℕ} (hn : 0 < n) {t : ℝ} (ht : 0 < t)
    (hx : ENNReal.ofReal t < scaled d n x y) : d x y ^ 2 < t⁻¹ / n := by
  have hn' : 0 < (n : ℝ) := by exact_mod_cast hn
  unfold scaled kernel at hx
  rw [ENNReal.lt_div_iff_mul_lt (Or.inl (by positivity)) (Or.inl (by simp)),
      ← one_div, ENNReal.lt_div_iff_mul_lt (Or.inr (by finiteness)) (Or.inr (by positivity)),
      ← ENNReal.ofReal_natCast, ← ENNReal.ofReal_mul ht.le,
      ← ENNReal.ofReal_mul (by positivity), ← ENNReal.ofReal_one,
      ENNReal.ofReal_lt_ofReal_iff zero_lt_one] at hx
  rw [lt_div_iff₀ hn', ← one_div, lt_div_iff₀ ht]
  convert hx using 1
  ring

theorem large_set (h : Planar μ d) {n : ℕ} (hn : 0 < n) {t : ℝ} (ht : 0 < t)
    {I : Type} (s : Finset I) (y : I → X) :
    μ {x | ENNReal.ofReal t < s.sup (fun i => scaled d n x (y i))} ≤
      s.card * ENNReal.ofReal (4 * (t⁻¹ / n)) := by
  let r := Real.sqrt (t⁻¹ / n)
  have hr : r ^ 2 = t⁻¹ / n := Real.sq_sqrt (by positivity)
  have sub : {x | ENNReal.ofReal t < s.sup (fun i => scaled d n x (y i))} ⊆
      ⋃ i ∈ s, Metric.closedBall (y i) r := by
    intro x hx
    change ENNReal.ofReal t < s.sup (fun i => scaled d n x (y i)) at hx
    obtain ⟨i,hi,hi'⟩ := Finset.lt_sup_iff.mp hx
    refine Set.mem_iUnion.mpr ⟨i,Set.mem_iUnion.mpr ⟨hi, Metric.mem_closedBall.mpr ?_⟩⟩
    exact (h.lower x (y i)).trans (Real.le_sqrt_of_sq_le (high _ _ hn ht hi').le)
  refine ((measure_mono sub).trans (measure_biUnion_finset_le s _)).trans ?_
  have hb := Finset.sum_le_sum (s := s) (fun i _ => h.area (y i) r (Real.sqrt_nonneg _))
  simpa only [hr, sum_const, nsmul_eq_mul] using hb

theorem finite_sup (h : Planar μ d) {n : ℕ} (hn : 0 < n)
    {I : Type} (s : Finset I) (y : I → X) :
    ∀ᵐ x ∂μ, s.sup (fun i => scaled d n x (y i)) < ⊤ := by
  classical
  have hav : ∀ᵐ x ∂μ, ∀ i : s, x ≠ y i := by
    apply ae_all_iff.mpr
    intro i
    rw [ae_iff]
    simp only [not_not]
    apply le_zero_iff.mp
    have sub : {x | x = y i} ⊆ Metric.closedBall (y i) 0 := by
      intro x hx
      change x = y i at hx
      simp [hx]
    refine (measure_mono sub).trans ?_
    simpa using h.area (y i) 0 le_rfl
  filter_upwards [hav] with x hx
  apply (Finset.sup_lt_iff (by simp)).mpr
  intro i hi
  have hd := (dist_pos.mpr (hx ⟨i,hi⟩)).trans_le (h.lower x (y i))
  unfold scaled kernel
  apply ENNReal.div_lt_top
  · rw [ENNReal.inv_ne_top, ENNReal.ofReal_ne_zero_iff]; positivity
  · positivity

theorem scaled_meas (h : Planar μ d) (n : ℕ) : Measurable (Function.uncurry (scaled d n)) := by
  exact ((h.meas.pow_const (2:ℕ)).ennreal_ofReal.inv).div_const _

variable [IsFiniteMeasure μ]

theorem uniform_step (h : Planar μ d) {γ : ℝ} (hg : 0 ≤ γ) (hu : γ < 1)
    (ha : A ≠ ⊤) :
    ∃ C : ℝ, ∀ {J : Type} [Fintype J] (v : J → X) (N : ℕ),
      let k := scaled d (N + Fintype.card J + 1)
      Step μ (base A k v) k γ C N := by
  let K := μ Set.univ * A + 4
  have hk : K ≠ ⊤ := ENNReal.add_ne_top.mpr ⟨ENNReal.mul_ne_top (measure_ne_top _ _) ha, by norm_num⟩
  obtain ⟨C,hC⟩ := fractional μ hg hu K hk
  refine ⟨C, ?_⟩
  intro J _ v N k
  let n := N + Fintype.card J + 1
  have hn : 0 < n := Nat.succ_pos _
  have mk : Measurable (Function.uncurry k) := scaled_meas h n
  have mf {I : Type} (s : Finset I) (y : I → X) :
      Measurable (fun t => s.sup (fun i => k t (y i))) :=
    meas_sup s fun i => mk.comp (f := fun t => (t, y i)) (measurable_id.prodMk measurable_const)
  have mb : Measurable (base A k v) := measurable_const.sup (mf univ v)
  refine ⟨mb,mk,hg,?_⟩
  intro I s y hs
  apply hC _ (mb.sup (mf s y))
  · filter_upwards [finite_sup h hn univ v, finite_sup h hn s y] with x hv hy
    exact (max_lt (max_lt ha.lt_top hv) hy).ne
  intro t ht
  have ht0 : 0 < t := by linarith
  by_cases htA : ENNReal.ofReal t < A
  · apply (measure_mono (Set.subset_univ _)).trans
    rw [ENNReal.ofReal_inv_of_pos ht0]
    have hh := mul_le_mul_right htA.le (μ Set.univ)
    refine le_trans ?_ (mul_le_mul_left (hh.trans le_self_add) (ENNReal.ofReal t)⁻¹)
    rw [mul_assoc, ENNReal.mul_inv_cancel (by positivity) ENNReal.ofReal_ne_top, mul_one]
  · let U := {x | ENNReal.ofReal t < univ.sup (fun j => k x (v j))}
    let V := {x | ENNReal.ofReal t < s.sup (fun i => k x (y i))}
    have sub : {x | ENNReal.ofReal t < base A k v x ⊔ s.sup (fun i => k x (y i))} ⊆ U ∪ V := by
      intro x hx
      unfold base at hx
      simp only [Set.mem_ofPred_eq, _root_.lt_sup_iff, htA, false_or] at hx
      exact hx
    refine ((measure_mono sub).trans (measure_union_le U V)).trans ?_
    refine (add_le_add (large_set h hn ht0 univ v) (large_set h hn ht0 s y)).trans ?_
    rw [← add_mul, card_univ, ← Nat.cast_add]
    have hl : Fintype.card J + s.card ≤ n := by unfold n; omega
    refine (mul_le_mul_left (Nat.cast_le.mpr hl) _).trans ?_
    rw [ENNReal.ofReal_mul (by norm_num : (0:ℝ) ≤ 4), ENNReal.ofReal_div_of_pos (by positivity),
      ENNReal.ofReal_natCast, mul_left_comm, ENNReal.mul_div_cancel (by positivity) (by simp)]
    norm_num
    exact mul_le_mul_left (show (4:ℝ≥0∞) ≤ K from le_add_self) _

end Toda.NN
