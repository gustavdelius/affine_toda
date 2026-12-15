import Chain

/-! Two opposite integration orders. Each variable sees its nearest neighbour
in one of the orders. The other order pays for the fixed insertions. -/
open MeasureTheory Finset
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda.NN

variable {X I J : Type} [Fintype J] [DecidableEq J]
  {k : X → X → ℝ≥0∞} {v : J → X} {A D : ℝ≥0∞} {γ : ℝ}

def base (A : ℝ≥0∞) (k : X → X → ℝ≥0∞) (v : J → X) (t : X) :=
  A ⊔ univ.sup (fun j => k t (v j))

/-- The external-vertex factor with ceiling on the corresponding distances. -/
def fixed (D : ℝ≥0∞) (k : X → X → ℝ≥0∞) (v : J → X) (s : Finset I) (x : I → X) :=
  ∏ j, (D ⊔ s.sup (fun i => k (x i) (v j)))

omit [DecidableEq J] in
theorem fixed_le (ha : 1 ≤ A) (hd : 1 ≤ D)
    (uniq : ∀ t i j, D < k t (v i) → D < k t (v j) → i = j)
    (s : Finset I) (x : I → X) :
    fixed D k v s x ≤ D ^ Fintype.card J * ∏ i ∈ s, base A k v (x i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [fixed]
  | @insert i s hi ih =>
    have hb : 1 ≤ base A k v (x i) := ha.trans le_sup_left
    rw [prod_insert hi, mul_left_comm]
    refine le_trans ?_ (mul_le_mul_right ih _)
    by_cases hex : ∃ j, D < k (x i) (v j)
    · obtain ⟨j,hj⟩ := hex
      unfold fixed
      rw [← prod_erase_mul _ _ (mem_univ j), ← prod_erase_mul _ (fun m => D ⊔
          s.sup (fun l => k (x l) (v m))) (mem_univ j), mul_left_comm]
      apply mul_le_mul'
      · apply Finset.prod_le_prod
        intro m hm
        rw [sup_insert]
        exact sup_le le_sup_left (sup_le ((le_of_not_gt (fun h =>
          (mem_erase.mp hm).1 (uniq (x i) m j h hj))).trans le_sup_left) le_sup_right)
      · rw [sup_insert]
        refine sup_le (le_trans le_sup_left (le_mul_of_one_le_left' hb))
          (sup_le ?_ (le_trans le_sup_right (le_mul_of_one_le_left' hb)))
        have ht : k (x i) (v j) ≤ base A k v (x i) :=
          (le_sup (f := fun j => k (x i) (v j)) (mem_univ j)).trans le_sup_right
        exact ht.trans (le_mul_of_one_le_right' (hd.trans le_sup_left))
    · push Not at hex
      refine le_trans ?_ (le_mul_of_one_le_left' hb)
      apply Finset.prod_le_prod
      intro m _
      rw [sup_insert]
      exact sup_le le_sup_left (sup_le ((hex m).trans le_sup_left) le_sup_right)

variable [LinearOrder I]

def back (b : X → ℝ≥0∞) (k : X → X → ℝ≥0∞) (s : Finset I) (x : I → X) (i : I) :=
  b (x i) ⊔ (s.filter fun j => i < j).sup (fun j => k (x i) (x j))

def full (b : X → ℝ≥0∞) (k : X → X → ℝ≥0∞) (s : Finset I) (x : I → X) :=
  ∏ i ∈ s, (b (x i) ⊔ (s.erase i).sup (fun j => k (x i) (x j)))

theorem split_product (b : X → ℝ≥0∞) (k : X → X → ℝ≥0∞) (s : Finset I) (x : I → X) :
    full b k s x * (∏ i ∈ s, b (x i)) ≤
      (∏ i ∈ s, link b k s x i) * (∏ i ∈ s, back b k s x i) := by
  unfold full
  rw [← prod_mul_distrib, ← prod_mul_distrib]
  apply Finset.prod_le_prod
  intro i _
  let u := link b k s x i
  let w := back b k s x i
  have hu : b (x i) ≤ u := le_sup_left
  have hw : b (x i) ≤ w := le_sup_left
  have he : b (x i) ⊔ (s.erase i).sup (fun j => k (x i) (x j)) ≤ u ⊔ w := by
    refine sup_le (hu.trans le_sup_left) (Finset.sup_le ?_)
    intro j hj
    obtain ⟨hn,hj'⟩ := mem_erase.mp hj
    rcases lt_or_gt_of_ne hn with h | h
    · exact le_sup_of_le_left (le_sup_of_le_right
        (Finset.le_sup (f := fun l => k (x i) (x l)) (mem_filter.mpr ⟨hj',h⟩)))
    · exact le_sup_of_le_right (le_sup_of_le_right
        (Finset.le_sup (f := fun l : I => k (x i) (x l)) (mem_filter.mpr ⟨hj',h⟩)))
  refine (mul_le_mul_left he _).trans ?_
  change (u ⊔ w) * _ ≤ u * w
  rcases le_total u w with h | h
  · rw [sup_eq_right.mpr h, mul_comm]; exact mul_le_mul_left hu _
  · rw [sup_eq_left.mpr h]; exact mul_le_mul_right hw _

theorem half_prod (hg : 0 ≤ γ) (u w : ℝ≥0∞) :
    (u*w) ^ (γ/2) ≤ u ^ γ + w ^ γ := by
  have hs (a : ℝ≥0∞) : (a*a) ^ (γ/2) = a ^ γ := by
    rw [← sq, ← ENNReal.rpow_two, ← ENNReal.rpow_mul, show 2 * (γ / 2) = γ by ring]
  rcases le_total u w with h | h
  · exact (ENNReal.rpow_le_rpow (mul_le_mul_left h _) (div_nonneg hg (by norm_num))).trans
      ((hs w).le.trans le_add_self)
  · exact (ENNReal.rpow_le_rpow (mul_le_mul_right h _) (div_nonneg hg (by norm_num))).trans
      ((hs u).le.trans le_self_add)


/-- Squared inverse distances are used throughout, hence the exponent γ/2. -/
def both (A D : ℝ≥0∞) (k : X → X → ℝ≥0∞) (v : J → X) (γ : ℝ)
    (s : Finset I) (x : I → X) :=
  (full (base A k v) k s x * fixed D k v s x) ^ (γ/2)

omit [DecidableEq J] in
theorem forward_backward (ha : 1 ≤ A) (hd : 1 ≤ D) (hg : 0 ≤ γ)
    (uniq : ∀ t i j, D < k t (v i) → D < k t (v j) → i = j)
    (s : Finset I) (x : I → X) :
    both A D k v γ s x ≤ (D ^ Fintype.card J) ^ (γ/2) *
      (chain (base A k v) k γ s x + ∏ i ∈ s, back (base A k v) k s x i ^ γ) := by
  let b := base A k v
  have hh := mul_le_mul_right (fixed_le ha hd uniq s x) (full b k s x)
  rw [mul_left_comm] at hh
  have h2 := hh.trans (mul_le_mul_right (split_product b k s x) _)
  apply (ENNReal.rpow_le_rpow h2 (div_nonneg hg (by norm_num : (0:ℝ) ≤ 2))).trans
  rw [ENNReal.mul_rpow_of_nonneg _ _ (by positivity), chain, ENNReal.prod_rpow_of_nonneg hg,
    ENNReal.prod_rpow_of_nonneg hg]
  exact mul_le_mul_right (half_prod hg _ _) _

variable [MeasurableSpace X] {μ : Measure X} [IsFiniteMeasure μ] [Nonempty X] [Fintype I]

omit [DecidableEq J] in
theorem both_bound {C : ℝ} (h : Step μ (base A k v) k γ C (Fintype.card I))
    (ha : 1 ≤ A) (hd : 1 ≤ D) (hf : D ≠ ⊤)
    (uniq : ∀ t i j, D < k t (v i) → D < k t (v j) → i = j) :
    (∫⁻ x : I → X, both A D k v γ univ x ∂Measure.pi (fun _ => μ)) ≤
      ((D ^ Fintype.card J) ^ (γ/2) * 2) *
      ENNReal.ofReal C ^ Fintype.card I := by
  let b := base A k v
  let rev : (I → X) → ℝ≥0∞ := fun x => ∏ i, back b k univ x i ^ γ
  have aux {U : Type} [LinearOrder U] [Fintype U] (hU : Fintype.card U = Fintype.card I) :
      (∫⁻ x : U → X, chain b k γ univ x ∂Measure.pi (fun _ => μ)) ≤
      ENNReal.ofReal C ^ Fintype.card U := by
    obtain ⟨a⟩ := ‹Nonempty X›
    simpa only [lmarginal_univ, card_univ] using chain_bound h (univ : Finset U) (fun _ => a) (by simp [hU])
  have hr : (∫⁻ x : I → X, rev x ∂Measure.pi (fun _ => μ)) ≤
      ENNReal.ofReal C ^ Fintype.card I := aux (U := Iᵒᵈ) rfl
  have hfin := ENNReal.rpow_ne_top_of_nonneg (show 0 ≤ γ/2 by have := h.rate; positivity)
    (ENNReal.pow_ne_top (n := Fintype.card J) hf)
  refine (lintegral_mono (forward_backward ha hd h.rate uniq (univ : Finset I))).trans ?_
  rw [lintegral_const_mul' _ _ hfin, lintegral_add_left (chain_meas h _), mul_assoc, two_mul]
  exact mul_le_mul_right (add_le_add (aux (U := I) rfl) hr) _

end Toda.NN
