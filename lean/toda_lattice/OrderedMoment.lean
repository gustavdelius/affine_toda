import WeightedOrders

open Real Finset Equiv MeasureTheory Toda.Cylinder Toda.NN
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster

variable {P L : ℝ} [Fact (0 < P)] {N M : ℕ} {J R : Type} [Fintype R]
    {γ C D B s p : ℝ}

def domination (v : Fin M → Point P) (γ : ℝ) (x : Fin N → Point P) (w : ℝ) :=
  let k := scaled (distance (T := P)) (N+M+1)
  ∃ f : Perm (Fin N) → ℝ, ENNReal.ofReal w ≤ ENNReal.ofReal (exp (average f)) ∧
    ∀ σ, ENNReal.ofReal (exp (f σ)) ≤ ∏ i, orderedLink (base 1 k v) k x σ i ^ γ

omit [Fact (0 < P)] in
theorem zero_domination (v : Fin M → Point P) (x : Fin N → Point P) (γ : ℝ)
    (hg : 0 ≤ γ) : domination v γ x 0 := by
  let k := scaled (distance (T := P)) (N+M+1)
  refine ⟨fun _ => 0,by simp,?_⟩
  intro σ
  have h : ∀ i, ENNReal.ofReal (exp 0) ≤ orderedLink (base 1 k v) k x σ i := by
    intro i
    rw [exp_zero,ENNReal.ofReal_one]
    exact le_sup_of_le_left le_sup_left
  simpa using ordered_product (b := base 1 k v) (k := k) hg x σ (fun _ => 0) h

theorem integrate_orders (L : ℝ) (v : Fin M → Point P) (hg : 0 ≤ γ) (hu : γ < 1) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ (N : ℕ) (w : (Fin N → Point P) → ℝ),
      Integrable w (area P L N) → (∀ x, 0 ≤ w x) → (∀ x, domination v γ x (w x)) →
      (∫ x, w x ∂area P L N) ≤ C^N := by
  obtain ⟨C,h⟩ := uniform_step (flat (T := P) L) hg hu (by simp : (1:ℝ≥0∞) ≠ ⊤)
  refine ⟨(ENNReal.ofReal C).toReal,ENNReal.toReal_nonneg,?_⟩
  intro N w hw hn he
  let k := scaled (distance (T := P)) (N+M+1)
  have hs : Step (cylinder P L) (base 1 k v) k γ C (Fintype.card (Fin N)) := by
    simpa only [k,Fintype.card_fin] using h v N
  have hi := average_integral hs (fun x => ENNReal.ofReal (w x))
    (Filter.Eventually.of_forall he)
  unfold area at hw ⊢
  rw [Fintype.card_fin, ← ofReal_integral_eq_lintegral_ofReal hw (Filter.Eventually.of_forall hn)] at hi
  have hh := ENNReal.toReal_mono (ENNReal.pow_ne_top ENNReal.ofReal_ne_top) hi
  rwa [ENNReal.toReal_ofReal (integral_nonneg hn),ENNReal.toReal_pow] at hh

structure Parameters (g : GasData J R M) (s p : ℝ) where
  m : ℕ
  Q : ℝ
  t : ℝ
  e : ℝ
  count : 1 ≤ m
  power : 0 ≤ p
  exponent : 0 ≤ s
  positive : 0 ≤ t
  fixed : 0 ≤ e
  slack : t+M*e < 2
  admissible : ∀ {n : ℕ} (j : Fin n → J), Admissible (g.charges j) p Q t e m
  bulk : ∀ j, dimension p (g.charge j) ≤ 2*s

def weightCell (b : Mesh P L) (v : Fin M → Point P) (g : GasData J R M)
    (j : Fin N → J) (p H : ℝ) (x : Fin N → Point P) :=
  ∑ u : Fin N → Site b.T b.W, (b.box u).indicator (fun _ => g.weightAt j (b.pairs v u)^p/H) x

theorem weightCell_integral (b : Mesh P L) (v : Fin M → Point P) (g : GasData J R M)
    (j : Fin N → J) (p H : ℝ) :
    Integrable (weightCell b v g j p H) (area P L N) ∧
    (∫ x, weightCell b v g j p H x ∂area P L N) =
      (b.a^2)^N * (∑ u, g.weightAt j (b.pairs v u)^p)/H := by
  unfold weightCell
  have hi (u : Fin N → Site b.T b.W) (_ : u ∈ univ) :
      Integrable ((b.box u).indicator (fun _ => g.weightAt j (b.pairs v u)^p/H)) (area P L N) :=
    (integrable_const _).indicator (b.box_meas u)
  refine ⟨integrable_finsetSum _ hi,?_⟩
  rw [integral_finsetSum _ hi,mul_sum,sum_div]
  apply sum_congr rfl
  intro u _
  rw [integral_indicator_const _ (b.box_meas u),b.box_size,smul_eq_mul,mul_div_assoc]

end Toda.Cluster

open Real Finset Equiv MeasureTheory Toda.Cylinder Toda.NN
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster

variable {P L : ℝ} [Fact (0 < P)] {N M : ℕ} {J R : Type} [Fintype R]
    {D B s p : ℝ} {g : GasData J R M} {v : Fin M → Point P}

theorem weightCell_nonneg (b : Mesh P L) (v : Fin M → Point P) (g : GasData J R M)
    (j : Fin N → J) (p H : ℝ) (hh : 0 < H) (x : Fin N → Point P) :
    0 ≤ weightCell b v g j p H x := by
  apply sum_nonneg
  intro u _
  exact Set.indicator_nonneg (fun _ _ => div_nonneg (rpow_nonneg (exp_pos _).le _) hh.le) _

set_option maxHeartbeats 600000 in
theorem weightCell_bound (b : Mesh P L) (c : Parameters g s p)
    (hD : 0 < D) (hd : D ≤ 2*P+L) (hB : 0 < B) (hc : inflation c.m * B ≤ D)
    (hb : 3 * inflation c.m * B ≤ 1)
    (hv : ∀ i, v i ∈ b.cell (b.locate (v i))) (hs : ∀ i j, i ≠ j → 3*D ≤ distance (v i) (v j))
    (j : Fin N → J) (x : Fin N → Point P) :
    domination v ((c.t+M*c.e)/2) x
      (weightCell b v g j p (normalizer (rate P L B s p c.Q c.t c.e c.m M) s M N) x) := by
  unfold weightCell
  rw [sum_eq_single_of_mem (b.locate ∘ x) (mem_univ _)]
  · by_cases hx : x ∈ b.box (b.locate ∘ x)
    · rw [Set.indicator_of_mem hx]
      let y := Sum.elim (b.locate ∘ x) (b.locate ∘ v)
      let u := Sum.elim x v
      have hh (i) : y i = b.locate (u i) := by cases i <;> rfl
      have hu (i) : u i ∈ b.cell (b.locate (u i)) := by
        cases i with
        | inl k => exact Set.mem_univ_pi.mp hx k
        | inr k => exact hv k
      have hy (i k) : distance (u i) (u k) ≤ periodicDist b.a (y i) (y k) + 2*b.a := by
        rw [hh,hh]
        exact b.close _ _ (hu _) (hu _)
      have hsp : Spaced b.a D y := by
        intro i k hik
        have h1 : 3*D ≤ periodicDist b.a (y (.inr i)) (y (.inr k)) + 2*b.a :=
          (hs i k hik).trans (hy (.inr i) (.inr k))
        unfold reg
        linarith [le_max_left (periodicDist b.a (y (.inr i)) (y (.inr k))) b.a,
          le_max_right (periodicDist b.a (y (.inr i)) (y (.inr k))) b.a]
      exact order_majorant (d := distance (T := P)) b.pos b.time b.space hD hd hB c.count hc hb c.power c.positive c.fixed
        c.exponent x v y (fun _ _ => sqrt_nonneg _) hy hsp (g.charges j) (c.admissible j) (fun i => c.bulk (j i))
    rw [Set.indicator_of_notMem hx]
    exact zero_domination _ _ _ (div_nonneg (add_nonneg c.positive
      (mul_nonneg (by positivity) c.fixed)) (by norm_num))
  intro u _ hu
  apply Set.indicator_of_notMem
  intro hx
  exact hu (funext (fun i => (b.unique (u i) (x i) (Set.mem_univ_pi.mp hx i)).symm))

end Toda.Cluster
