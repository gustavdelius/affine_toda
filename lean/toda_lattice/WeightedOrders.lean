import ScoreBudget

open Real Finset Equiv Toda.Cylinder Toda.Cylinder.Mode Toda.NN
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster

variable {N M T W m : ℕ} {a D l : ℝ} {x : Labels N M → Site T W}

theorem unit_fixed (ha : 0 < a) (hD : 0 < D) (hs : Spaced a D x) (hm : 1 ≤ m)
    (k : Labels N M) :
    ((block ((sites ha hD x).partOf hm) k).toRight).card ≤ 1 := by
  apply card_le_one.mpr
  intro i hi j hj
  have hi' := (mem_filter.mp (mem_toRight.mp hi)).2
  have hj' := (mem_filter.mp (mem_toRight.mp hj)).2
  by_contra he
  exact sites_separate ha hD x hm _ _ (fun h => he (Sum.inr.inj h)) (hs i j he) (hi'.trans hj'.symm)

theorem unit_residual (ha : 0 < a) (hD : 0 < D) (hs : Spaced a D x) (hm : 1 ≤ m)
    (l : ℝ) (p : Perm (Fin N)) :
    let g := sites ha hD x
    let r := fun i => g.radius l (g.partOf hm i)
    let u := fun i => selfLog a l (r i)
    ∀ i j, g.partOf hm i = g.partOf hm j → i ≠ j →
      pairScale a (r i) (x i) (x j) ≤
        max (residual a l m x u p i) (residual a l m x u p j) := by
  intro g r u i j hij hn
  have hp : before p j i ∨ before p i j := by
    cases i with
    | inl i =>
      cases j with
      | inl j =>
        have he : p i ≠ p j := fun he => hn (congrArg Sum.inl (p.injective he))
        exact (lt_or_gt_of_ne he).symm
      | inr => exact Or.inl trivial
    | inr i =>
      cases j with
      | inl => exact Or.inr trivial
      | inr j =>
        exact False.elim (sites_separate ha hD x hm _ _ hn
          (hs i j (fun he => hn (congrArg Sum.inr he))) hij)
  have hl (i) : r i ≤ l := min_le_left _ _
  rcases hp with h|h
  · exact (residual_pair ha r hl p m x i j h).trans (le_max_left _ _)
  have he : r i = r j := congrArg (g.radius l) hij
  rw [he,pairScale_symm]
  exact (residual_pair ha r hl p m x j i h).trans (le_max_right _ _)

end Toda.Cluster
open Real Finset Equiv Toda.Cylinder Toda.Cylinder.Mode Toda.NN
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster
variable {N M T W m : ℕ} {R : Type} [Fintype R] {P L a D l t e p Q : ℝ}

def Admissible (q : Labels N M → Field R) (p Q t e : ℝ) (m : ℕ) : Prop :=
  (∀ i, ‖q i‖ ≤ Q) ∧
  (∀ i, dimension p (q (.inl i)) ≤ t * ((m:ℝ)/(m+1))) ∧
  (∀ j, dimension p (q (.inr j)) ≤ e*m) ∧
  ∀ s : Finset (Labels N M), s.card ≤ m → s.toRight.card ≤ 1 → Subcritical s q p t

theorem self_split (hD : 0 < D) (hl : 0 < l) (ha : 0 < a) (r : ℝ) :
    log (D/max r a) ≤ log (D/l) + selfLog a l r := by
  have hm := ha.trans_le (le_max_right r a)
  rw [selfLog,← log_mul (by positivity) (by positivity)]
  apply log_le_log (by positivity)
  exact (div_mul_div_cancel₀ hl.ne').symm.le.trans
    (mul_le_mul_of_nonneg_left (le_max_right _ _) (by positivity))

theorem mean_majorant (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L)
    (hD : 0 < D) (hd : D ≤ 2*P+L) (hl : 0 < l) (hm : 1 ≤ m) (hc : inflation m*l ≤ D)
    (hp : 0 ≤ p) (hu : 0 ≤ t) (he : 0 ≤ e)
    (x : Labels N M → Site T W) (q : Labels N M → Field R)
    (hs : Spaced a D x) (hq : Admissible q p Q t e m) :
    p * log (wickInteraction (green T W) x q) ≤
      ((N:ℝ)+M) * stabilityCost P L p Q t m +
      (∑ i, dimension p (q i)) * log ((2*P+L)/l) +
      (t+M*e)*average (totalScore a l m x) := by
  let g := sites ha hD x
  let f := g.partOf hm
  let r := g.radius l
  let b := fun i => dimension p (q i)
  let u := fun i => selfLog a l (r (f i))
  let z := residual a l m x u
  let H := ((N:ℝ)+M) * stabilityCost P L p Q t m
  let S := (∑ i, b i) * log ((2*P+L)/l)
  have h1 : l ≤ 2*P+L := (le_mul_of_one_le_left hl.le (inflation_ge m)).trans (hc.trans hd)
  have hr (i) : 0 ≤ r (f i) := g.radius_nonneg hl.le _
  have hr' (i) : r (f i) ≤ 2*P+L := (min_le_left _ _).trans h1
  have hb (i) : Subcritical (block f i) q p t :=
    hq.2.2.2 _ (g.part_card hm i) (unit_fixed ha hD hs hm i)
  have h2 : (∑ i, b i * log ((2*P+L)/max (r (f i)) a)) ≤ S + ∑ i, b i*u i := by
    unfold S
    rw [sum_mul,← sum_add_distrib]
    apply sum_le_sum
    intro i _
    rw [← mul_add]
    exact mul_le_mul_of_nonneg_left (self_split (hD.trans_le hd) hl ha _)
      (by unfold b dimension; positivity)
  have h3 (σ : Perm (Fin N)) : p * log (wickInteraction (green T W) x q) - H - S -
      (∑ i, b i*u i) ≤ t * ∑ i, z σ i := by
    have hh := signed_majorant (z := z σ) ha ht hw x q f r hr hr' hq.1
      (sites_apart ha hD x hm hl) (g.part_card hm) hp hu hb
      (fun i => residual_nonneg σ i) (unit_residual ha hD hs hm l σ)
    simp only [Labels,Fintype.card_sum,Fintype.card_fin,Fintype.card_fin,Nat.cast_add] at hh
    change _ ≤ H + (∑ i, b i * log ((2*P+L)/max (r (f i)) a)) + t * ∑ i, z σ i at hh
    linarith
  have h4 := average_mono h3
  rw [average_const,average_mul] at h4
  have h5 : (∑ i, b i*u i) + t*average (fun σ => ∑ i, z σ i) ≤ (t+M*e)*average (totalScore a l m x) :=
    score_budget ha hc hs hu he (radius_close ha hD hl x hm hc) hq.2.1 hq.2.2.1
  change _ ≤ H + S + _
  linarith

end Toda.Cluster

open Real Finset Equiv Toda.Cylinder Toda.Cylinder.Mode Toda.NN
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster
variable {N M n T W m : ℕ} {a l : ℝ} {X : Type} {d : X → X → ℝ}

theorem edge_link (ha : 0 < a) (hl : 0 < l) (hn : 0 < n) (hc : n * (3 * inflation m * l)^2 ≤ 1)
    (u v : Site T W) (x y : X) (hd : 0 ≤ d x y) (he : d x y ≤ periodicDist a u v + 2*a) :
    ENNReal.ofReal (exp (2*edgeLog a l m u v)) ≤ 1 ⊔ scaled d n x y := by
  let A := reg a u v
  have hA : 0 < A := reg_pos ha _ _
  have hb : d x y ≤ 3*A := by
    have hh : periodicDist a u v ≤ A := le_max_left _ _
    have ha' : a ≤ A := le_max_right _ _
    linarith
  have hF : 0 < inflation m := one_pos.trans_le (inflation_ge _)
  change ENNReal.ofReal (exp (2*log (max 1 (inflation m*l/A)))) ≤ _
  rw [two_mul,exp_add,← sq,exp_log (by positivity)]
  rcases le_total (inflation m*l/A) 1 with h|h
  · rw [max_eq_left h,one_pow,ENNReal.ofReal_one]; exact le_sup_left
  rw [max_eq_right h]
  apply le_sup_of_le_right
  rw [scaled,Toda.NN.kernel,ENNReal.le_div_iff_mul_le (by left; positivity) (by left; simp),
    ← one_div,ENNReal.le_div_iff_mul_le (by right; simp) (by right; simp),
    ← ENNReal.ofReal_natCast,← ENNReal.ofReal_mul (by positivity),
    ← ENNReal.ofReal_mul (by positivity),← ENNReal.ofReal_one]
  apply ENNReal.ofReal_le_ofReal
  refine (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hd hb 2) (by positivity)).trans ?_
  rw [show (inflation m*l/A)^2*(n:ℝ)*(3*A)^2 = n*(3*inflation m*l)^2 by field_simp]
  exact hc

theorem score_link (ha : 0 < a) (hl : 0 < l) (hc : n * (3 * inflation m * l)^2 ≤ 1)
    (hn : 0 < n) (x : Fin N → X) (v : Fin M → X) (y : Labels N M → Site T W)
    (hd : ∀ i j, 0 ≤ d (Sum.elim x v i) (Sum.elim x v j))
    (he : ∀ i j, d (Sum.elim x v i) (Sum.elim x v j) ≤ periodicDist a (y i) (y j) + 2*a)
    (p : Perm (Fin N)) (i : Fin N) :
    ENNReal.ofReal (exp (2*score a l m y p (.inl i))) ≤
      orderedLink (base 1 (scaled d n) v) (scaled d n) x p i := by
  classical
  have hb : 1 ≤ orderedLink (base 1 (scaled d n) v) (scaled d n) x p i :=
    le_sup_of_le_left le_sup_left
  have hh : score a l m y p (.inl i) ∈ insert 0
      ((earlier p (.inl i)).image (fun j => edgeLog a l m (y (.inl i)) (y j))) := max'_mem _ _
  rcases mem_insert.mp hh with h|h
  · simpa only [h,mul_zero,exp_zero,ENNReal.ofReal_one] using hb
  obtain ⟨j,hj,h⟩ := mem_image.mp h
  rw [← h]
  refine (edge_link ha hl hn hc _ _ _ _ (hd (.inl i) j) (he (.inl i) j)).trans (sup_le hb ?_)
  cases j with
  | inl j =>
    exact le_sup_of_le_right (le_sup (f := fun k => scaled d n (x i) (x k))
      (mem_filter.mpr ⟨mem_univ j,(mem_filter.mp hj).2⟩))
  | inr j => exact le_sup_of_le_left (le_sup_of_le_right
      (le_sup (f := fun k => scaled d n (x i) (v k)) (mem_univ j)))

end Toda.Cluster

open Real Finset Equiv Toda.Cylinder Toda.Cylinder.Mode Toda.NN
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster

variable {B D l H s E : ℝ} {N M : ℕ}

def localLength (B : ℝ) (n : ℕ) := B/√(n:ℝ)

theorem length_properties (hB : 0 < B) (n : ℕ) (hn : 0 < n) :
    0 < localLength B n ∧ localLength B n ≤ B ∧
    ∀ F : ℝ, F * B ≤ 1 → 0 ≤ F → n * (F * localLength B n)^2 ≤ 1 := by
  have hp : (1:ℝ) ≤ n := by exact_mod_cast hn
  have h1 : 1 ≤ √(n:ℝ) := by simpa using sqrt_le_sqrt hp
  unfold localLength
  refine ⟨by positivity,div_le_self hB.le h1,?_⟩
  intro F hF hf
  rw [← mul_div_assoc, div_pow, sq_sqrt (by positivity),mul_div_cancel₀ _ (by positivity)]
  exact pow_le_one₀ (by positivity) hF

theorem log_factorial (N : ℕ) (n : ℝ) (hn : 0 < n) :
    (N:ℝ) * log n ≤ log (N.factorial:ℝ) + n := by
  have hf : 0 < (N.factorial:ℝ) := by exact_mod_cast N.factorial_pos
  have hh := log_le_log (by positivity) (pow_div_factorial_le_exp n hn.le N)
  rw [log_div (by positivity) hf.ne',log_pow,log_exp] at hh
  linarith

def coarse (H D B s E : ℝ) := |H| + (2*s+E)*log (D/B) + s + E/2

theorem coarse_bound (hB : 0 < B) (hd : B ≤ D) (hs : 0 ≤ s) (he : 0 ≤ E)
    (N M : ℕ) (H U : ℝ) (hU : U ≤ 2*s*N+E) :
    let n := N+M+1
    ((N:ℝ)+M)*H + U*log (D/localLength B n) ≤
      n * coarse H D B s E + s * log (N.factorial:ℝ) := by
  intro n
  have hn : 0 < n := Nat.succ_pos _
  have hN : 0 < (n:ℝ) := by positivity
  have h1 : (1:ℝ) ≤ n := by exact_mod_cast hn
  have h2 : (N:ℝ)+M+1 = n := by unfold n; push_cast; ring
  have h3 : (N:ℝ) ≤ n := by linarith [(Nat.cast_nonneg (α := ℝ) M)]
  have h4 : 0 ≤ log (D/B) := log_nonneg ((one_le_div hB).mpr hd)
  have h5 : 0 ≤ log (D/localLength B n) :=
    log_nonneg ((one_le_div (length_properties hB n hn).1).mpr
      ((length_properties hB n hn).2.1.trans hd))
  have h6 : 0 < D := hB.trans_le hd
  have h7 : log (D/localLength B n) = log (D/B) + log n / 2 := by
    rw [localLength,div_div_eq_mul_div,mul_div_right_comm,log_mul (by positivity)
      (by positivity),log_sqrt hN.le]
  have hh : ((N:ℝ)+M)*H ≤ n*|H| :=
    (mul_le_mul_of_nonneg_left (le_abs_self H) (by positivity : 0 ≤ (N:ℝ)+M)).trans
      (mul_le_mul_of_nonneg_right (by linarith) (abs_nonneg _))
  have hu : 2*s*(N:ℝ)+E ≤ n*(2*s+E) := by
    linarith [mul_le_mul_of_nonneg_left h3 hs, mul_le_mul_of_nonneg_right h1 he]
  have ht := mul_le_mul_of_nonneg_right hU h5
  rw [h7] at ht ⊢
  unfold coarse
  linarith [mul_le_mul_of_nonneg_right hu h4, mul_le_mul_of_nonneg_left (log_factorial N n hN) hs,
    mul_le_mul_of_nonneg_left (log_le_sub_one_of_pos hN) he]

end Toda.Cluster

open Real Finset Equiv Toda.Cylinder Toda.Cylinder.Mode Toda.NN
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster
variable {N M T W m : ℕ} {R X : Type} [Fintype R]
    {P L a D B s t e p Q : ℝ} {d : X → X → ℝ}

def normalizer (H s : ℝ) (M N : ℕ) :=
  exp ((↑(N+M+1:ℕ):ℝ)*H + s * log (N.factorial:ℝ))

def rate (P L B s p Q t e : ℝ) (m M : ℕ) :=
  coarse (stabilityCost P L p Q t m) (2*P+L) B s (M*(e*m))

theorem order_majorant (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P) (hw : ((W:ℝ)+2)*a = L)
    (hD : 0 < D) (hd : D ≤ 2*P+L) (hB : 0 < B) (hm : 1 ≤ m)
    (hc : inflation m*B ≤ D) (hB' : 3*inflation m*B ≤ 1)
    (hp : 0 ≤ p) (hu : 0 ≤ t) (he : 0 ≤ e) (hk : 0 ≤ s)
    (x : Fin N → X) (v : Fin M → X) (y : Labels N M → Site T W)
    (h0 : ∀ i j, 0 ≤ d (Sum.elim x v i) (Sum.elim x v j))
    (hy : ∀ i j, d (Sum.elim x v i) (Sum.elim x v j) ≤ periodicDist a (y i) (y j) + 2*a)
    (hs : Spaced a D y) (q : Labels N M → Field R) (hq : Admissible q p Q t e m)
    (hg : ∀ i, dimension p (q (.inl i)) ≤ 2*s) :
    let n := N+M+1
    let k := scaled d n
    ∃ f : Perm (Fin N) → ℝ,
      ENNReal.ofReal ((wickInteraction (green T W) y q)^p /
        normalizer (rate P L B s p Q t e m M) s M N) ≤ ENNReal.ofReal (exp (average f)) ∧
      ∀ σ, ENNReal.ofReal (exp (f σ)) ≤
        ∏ i, orderedLink (base 1 k v) k x σ i ^ ((t+M*e)/2) := by
  intro n k
  have hn : 0 < n := Nat.succ_pos _
  let l := localLength B n
  obtain ⟨hl,hl',hl''⟩ := length_properties hB n hn
  have hf : 0 ≤ inflation m := zero_le_one.trans (inflation_ge _)
  have hc' := (mul_le_mul_of_nonneg_left hl' hf).trans hc
  have hld := (le_mul_of_one_le_left hB.le (inflation_ge m)).trans (hc.trans hd)
  have h1 := mean_majorant ha ht hw hD hd hl hm hc' hp hu he y q hs hq
  have hsum : ∑ i, dimension p (q i) ≤ 2*s*N + M*(e*m) := by
    rw [Fintype.sum_sum_type]
    refine (add_le_add (sum_le_sum fun i _ => hg i) (sum_le_sum fun j _ => hq.2.2.1 j)).trans_eq ?_
    rw [sum_const,sum_const,card_univ,card_univ,Fintype.card_fin,Fintype.card_fin,
      nsmul_eq_mul,nsmul_eq_mul,mul_comm (N:ℝ)]
  have h2 := coarse_bound hB hld hk (by positivity) N M (stabilityCost P L p Q t m) _ hsum
  refine ⟨fun σ => (t+M*e)*totalScore a l m y σ,?_,?_⟩
  · have hpos : 0 < wickInteraction (green T W) y q := exp_pos _
    apply ENNReal.ofReal_le_ofReal
    rw [rpow_def_of_pos hpos,normalizer, ← exp_sub,exp_le_exp,average_mul,rate]
    unfold l
    unfold n at *
    linarith
  intro σ
  have hi := score_link ha hl (hl'' _ hB' (by positivity)) hn x v y h0 hy σ
  have ho := ordered_product (b := base 1 k v) (k := k) (by positivity : 0 ≤ (t+M*e)/2)
    x σ (fun i => 2*score a l m y σ (.inl i)) hi
  rw [← mul_sum, ← mul_assoc,div_mul_cancel₀ _ (by norm_num : (2:ℝ) ≠ 0)] at ho
  exact ho

end Toda.Cluster
