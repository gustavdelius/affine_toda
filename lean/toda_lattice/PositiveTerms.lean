import FiniteVolume

open Filter Topology Finset MeasureTheory Toda.Cylinder
set_option autoImplicit false
noncomputable section
namespace Toda.NN

variable {J R : Type} [Fintype J] [Fintype R] {M : ℕ}
  {P L : ℝ} [Fact (0 < P)]

theorem area_pos (hL : 0 < L) (n : ℕ) : 0 < (area P L n) Set.univ := by
  rw [area,Measure.pi_univ]
  rw [pos_iff_ne_zero,prod_ne_zero_iff]
  intro i _
  have he : (Set.univ : Set (Point P)) =
      (Set.univ : Set (AddCircle P)) ×ˢ (Set.univ : Set ℝ) := by simp
  rw [he, cylinder, Measure.prod_prod, AddCircle.measure_univ,
    Measure.restrict_apply MeasurableSet.univ, Set.univ_inter, Real.volume_Ioo, sub_zero]
  exact mul_ne_zero (ENNReal.ofReal_pos.mpr Fact.out).ne' (ENNReal.ofReal_pos.mpr hL).ne'

theorem term_pos [Nonempty J] (hL : 0 < L) (g : GasData J R M)
    (h : ∀ j, 0 < g.activity j) (v : Fin M → Point P) (G : Point P → Point P → ℝ)
    (n : ℕ) (hi : Integrable (continuum g v G n) (area P L n)) :
    0 < term L (continuum g v G) n := by
  have hp (x) : 0 < continuum g v G n x := by
    unfold continuum GasData.density
    apply div_pos _ (by positivity)
    exact sum_pos (fun _ _ => mul_pos (prod_pos (fun _ _ => h _))
      (Real.exp_pos _)) univ_nonempty
  have he : Function.support (continuum g v G n) = Set.univ :=
    Set.eq_univ_of_forall fun x => (hp x).ne'
  apply (integral_pos_iff_support_of_nonneg (fun x => (hp x).le) hi).mpr
  rw [he]
  exact area_pos hL _

theorem term_bound {D K γ : ℝ} (hL : 0 < L)
    (hD : min P L / 4 ≤ D) (hK : 0 ≤ K) (hg : 0 ≤ γ) (hu : γ < 1)
    (g : GasData J R M) (hq : Small g γ) (v : Fin M → Point P) (hv : Function.Injective v) :
    ∃ A B : ℝ, 0 ≤ A ∧ 0 ≤ B ∧ ∀ m : Mesh P L,
      LogBound m.T m.W m.a D K → (∀ i, v i ∈ m.cell (m.locate (v i))) →
      ∀ n, m.latticeTerm g v n ≤ A * envelope M B (γ/2) n := by
  obtain ⟨C,hC,h⟩ := integral_bound P L hL hg hu
  obtain ⟨c,hc,hb⟩ := h M v hv
  have hp : 0 < P := Fact.out
  have hpref : 0 ≤ prefactor D K γ := by
    have hd := lt_of_lt_of_le (by positivity : 0 < min P L / 4) hD
    unfold prefactor
    positivity
  have hr : 0 ≤ rate g D K γ := mul_nonneg (sum_nonneg (fun _ _ => g.nonneg _)) hpref
  refine ⟨prefactor D K γ ^ M * c, rate g D K γ * C, by positivity, by positivity, ?_⟩
  intro m hm he n
  let b := prefactor D K γ ^ M * rate g D K γ ^ n / n.factorial
  have hh := norm_integral_le_of_norm_le ((hb n).2.1.const_mul b)
    ((ae_distinct hL v hv n).mono fun x hx => m.step_bound g v hL hD hK hm hq he x hx)
  rw [integral_const_mul] at hh
  rw [← m.integrate_step g v n]
  refine (le_trans (le_abs_self _) hh).trans ?_
  refine (mul_le_mul_of_nonneg_left (hb n).2.2 (by unfold b; positivity : 0 ≤ b)).trans_eq ?_
  simp only [envelope,b,mul_pow]
  ring

end Toda.NN
