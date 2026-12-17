import Kernel

open MeasureTheory Finset
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda.NN

variable {X J : Type} [MetricSpace X] [MeasurableSpace X] {μ : Measure X}
  {d : X → X → ℝ} {A D : ℝ≥0∞} {γ : ℝ} [Fintype J] {v : J → X}

def sep (A : ℝ≥0∞) (v : J → X) :=
  A ⊔ (univ : Finset (J × J)).sup (fun p =>
    ENNReal.ofReal (4 / dist (v p.1) (v p.2) ^ 2))

omit [MeasurableSpace X] in
theorem sep_finite (ha : A ≠ ⊤) (v : J → X) : sep A v ≠ ⊤ := by
  apply ne_of_lt
  exact max_lt ha.lt_top ((Finset.sup_lt_iff (by simp)).mpr
    (fun _ _ => ENNReal.ofReal_lt_top))

theorem close (h : Planar μ d) {n : ℕ} (hn : 0 < n) (hv : Function.Injective v)
    {i j : J} (hne : i ≠ j) (x : X) (hx : sep A v < scaled d n x (v i)) :
    2 * dist x (v i) < dist (v i) (v j) := by
  have hd := dist_pos.mpr (hv.ne hne)
  have he : ENNReal.ofReal (4 / dist (v i) (v j) ^ 2) ≤ sep A v :=
    le_sup_of_le_right (Finset.le_sup (f := fun p : J × J =>
      ENNReal.ofReal (4 / dist (v p.1) (v p.2) ^ 2)) (mem_univ (i,j)))
  have ht := high x (v i) hn (by positivity) (he.trans_lt hx)
  have hn' : 1 ≤ (n : ℝ) := by exact_mod_cast hn
  rw [inv_div] at ht
  have hu := ht.trans_le (div_le_self (by positivity) hn')
  have hl := h.lower x (v i)
  nlinarith [dist_nonneg (x := x) (y := v i)]

theorem sep_unique (h : Planar μ d) {n : ℕ} (hn : 0 < n) (hv : Function.Injective v)
    (x : X) (i j : J) (hi : sep A v < scaled d n x (v i))
    (hj : sep A v < scaled d n x (v j)) : i = j := by
  by_contra hnij
  have hu := close h hn hv hnij x hi
  have hw := close h hn hv (Ne.symm hnij) x hj
  rw [dist_comm (v j) (v i)] at hw
  linarith [dist_triangle_left (v i) (v j) x]

theorem fixed_pair (h : Planar μ d) (hv : Function.Injective v)
    {i j : J} (hne : i ≠ j) : kernel d (v i) (v j) ≤ sep A v := by
  by_contra! he
  have hi : sep A v < scaled d 1 (v i) (v j) := by simpa [scaled] using he
  have ht := close h (by decide : 0 < 1) hv hne.symm (v i) hi
  rw [dist_comm (v j) (v i)] at ht
  linarith [dist_nonneg (x := v i) (y := v j)]

/-- The reciprocal *squared* capped distance is the maximum of the
reciprocal squared cap and all the pair kernels. This also defines the
weight on coincidences by extended non-negative arithmetic. -/
def nearest {N : ℕ} [DecidableEq J] (A : ℝ≥0∞) (d : X → X → ℝ) (v : J → X)
    (γ : ℝ) (x : Fin N → X) :=
  (full (base A (kernel d) v) (kernel d) univ x *
    ∏ j, ((A ⊔ (univ.erase j).sup (fun l => kernel d (v j) (v l))) ⊔
      univ.sup (fun i => kernel d (x i) (v j)))) ^ (γ / 2)

omit [MetricSpace X] [MeasurableSpace X] in
theorem recover {n : ℕ} (hn : 0 < n) (x y : X) : kernel d x y = n * scaled d n x y :=
  (ENNReal.mul_div_cancel (by positivity : (n : ℝ≥0∞) ≠ 0) (by simp)).symm

omit [MetricSpace X] [MeasurableSpace X] in
theorem recover_sup {n : ℕ} (hn : 0 < n) {I : Type} (s : Finset I) (x : X) (y : I → X) :
    s.sup (fun i => kernel d x (y i)) ≤ n * s.sup (fun i => scaled d n x (y i)) := by
  apply Finset.sup_le
  intro i hi
  rw [recover hn]
  exact mul_le_mul_right (Finset.le_sup (f := fun j => scaled d n x (y j)) hi) _

theorem rescale [DecidableEq J] (h : Planar μ d) (hv : Function.Injective v) (hg : 0 ≤ γ)
    {N n : ℕ} (hn : 0 < n) (x : Fin N → X) :
    nearest A d v γ x ≤ ((n : ℝ≥0∞) ^ (N + Fintype.card J)) ^ (γ/2) *
      both (1 ⊔ A) (sep (1 ⊔ A) v) (scaled d n) v γ univ x := by
  let D := sep (1 ⊔ A) v
  let k := scaled d n
  have hn' : (1 : ℝ≥0∞) ≤ n := by exact_mod_cast hn
  have hb (t : X) : base A (kernel d) v t ≤ n * base (1 ⊔ A) k v t := by
    refine sup_le (le_trans (le_sup_of_le_left le_sup_right) (le_mul_of_one_le_left' hn')) ?_
    exact (recover_sup hn univ t v).trans (mul_le_mul_right le_sup_right _)
  have h1 : full (base A (kernel d) v) (kernel d) univ x ≤
      (n : ℝ≥0∞) ^ N * full (base (1 ⊔ A) k v) k univ x := by
    have hp : (n : ℝ≥0∞) ^ N = ∏ _ : Fin N, (n : ℝ≥0∞) := by simp
    rw [hp, full, full, ← prod_mul_distrib]
    apply Finset.prod_le_prod
    intro i _
    exact sup_le ((hb _).trans (mul_le_mul_right le_sup_left _))
      ((recover_sup hn (univ.erase i) (x i) x).trans (mul_le_mul_right le_sup_right _))
  have h2 : (∏ j, ((A ⊔ (univ.erase j).sup (fun l => kernel d (v j) (v l))) ⊔
        univ.sup (fun i => kernel d (x i) (v j)))) ≤
      (n : ℝ≥0∞) ^ Fintype.card J * fixed D k v univ x := by
    rw [show (n : ℝ≥0∞) ^ Fintype.card J = ∏ _ : J, (n : ℝ≥0∞) by simp, fixed, ← prod_mul_distrib]
    apply Finset.prod_le_prod
    intro j _
    have hp : (A ⊔ (univ.erase j).sup (fun l => kernel d (v j) (v l))) ≤ D :=
      sup_le (le_sup_of_le_left le_sup_right) (Finset.sup_le fun l hl =>
        fixed_pair h hv (mem_erase.mp hl).1.symm)
    refine sup_le (hp.trans (le_trans le_sup_left (le_mul_of_one_le_left' hn'))) (Finset.sup_le ?_)
    intro i hi
    rw [recover hn]
    exact mul_le_mul_right (le_sup_of_le_right
      (Finset.le_sup (f := fun l => k (x l) (v j)) hi)) _
  unfold nearest both
  rw [← ENNReal.mul_rpow_of_nonneg _ _ (by positivity), pow_add, mul_mul_mul_comm]
  exact ENNReal.rpow_le_rpow (mul_le_mul' h1 h2) (by positivity)

end Toda.NN
