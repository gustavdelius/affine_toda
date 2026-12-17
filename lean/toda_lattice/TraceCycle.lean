import OpenChain
open MeasureTheory ProbabilityTheory Filter Topology ContinuousLinearMap
open scoped ENNReal InnerProductSpace ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer.Factor
variable {D : Type} [Fintype D] (m : Factor D) {ν : Measure (Field D)} [IsProbabilityMeasure ν]

open ProbabilityTheory

theorem single (p q : Field D) :
    inner ℂ (m.bar.wave ν p) (m.wave ν q) =
      ∫ x, m.plane q x * conj (m.bar.plane p x) ∂ν := by
  rw [L2.inner_def]
  apply integral_congr_ae
  filter_upwards [m.bar.ae_wave ν p,m.ae_wave ν q] with x hx hy
  rw [hx,hy,RCLike.inner_apply]

theorem power_chain (n : ℕ) (p q : Field D) :
    inner ℂ (m.bar.wave ν p) (((m.pair ν).op^n) (m.wave ν q)) =
      ∫ x, m.chain p q x ∂pathMeasure ν n := by
  induction n generalizing q with
  | zero =>
    rw [pow_zero,one_apply_eq_self,single,path_cons]
    have hc : Continuous (fun x => m.plane q x * conj (m.bar.plane p x)) :=
      (m.cont.mul (continuous_vertex q)).mul (Complex.continuous_conj.comp
        (m.bar.cont.mul (continuous_vertex p)))
    have hi : Integrable (fun x => m.plane q x * conj (m.bar.plane p x)) ν :=
      (integrable_const (1 : ℝ)).mono' hc.aestronglyMeasurable
        (Eventually.of_forall fun x => by
          rw [norm_mul,RCLike.norm_conj]
          exact (mul_le_of_le_one_left (norm_nonneg _) (m.bound_plane _ _)).trans
            (m.bar.bound_plane _ _))
    have he (z : Field D × (Fin 0 → Field D)) :
        m.chain (n := 0) p q (Fin.cons z.1 z.2) = m.plane q z.1 * conj (m.bar.plane p z.1) := by
      simp [chain,links,show Fin.last 0 = 0 by decide]
    simp_rw [he]
    rw [integral_prod _ (hi.comp_fst (Measure.pi (fun _ : Fin 0 => ν)))]
    simp
  | succ n ih =>
    let μ := stdGaussian (Field D)
    let ρ := ν.prod (pathMeasure ν n)
    let B := fun (r : Field D) (z : Field D × (Fin (n+1) → Field D)) =>
      (m.plane q z.1 * conj (m.bar.plane r z.1)) * m.chain p r z.2
    have hi : Integrable B.uncurry (μ.prod ρ) := by
      refine (integrable_const (1:ℝ)).mono' ?_ (Eventually.of_forall fun z => ?_)
      · apply Continuous.aestronglyMeasurable
        have ha := m.cont
        have hb := m.bar.cont
        have hl := m.links_cont n
        unfold Function.uncurry B chain plane vertex
        fun_prop
      simp only [Function.uncurry,B,norm_mul,RCLike.norm_conj]
      refine (mul_le_of_le_one_right (by positivity) (m.chain_bound _ _ _)).trans ?_
      exact (mul_le_of_le_one_left (norm_nonneg _) (m.bound_plane _ _)).trans
        (m.bar.bound_plane _ _)
    have he (r : Field D) :
        inner ℂ ((m.pair ν).v r) (m.wave ν q) *
        inner ℂ (m.bar.wave ν p) (((m.pair ν).op^n) ((m.pair ν).u r)) =
        ∫ z, B r z ∂ρ := by
      change inner ℂ (m.bar.wave ν r) _ * inner ℂ _ (((m.pair ν).op^n) (m.wave ν r)) = _
      rw [single,ih,← integral_prod_mul]
    rw [pow_succ,Pair.element,path_cons]
    simp_rw [he]
    rw [integral_integral_swap hi]
    apply integral_congr_ae
    refine Eventually.of_forall fun z => ?_
    dsimp only [B,μ]
    rw [chain_cons]
    have hj (r : Field D) :
        m.plane q z.1 * conj (m.bar.plane r z.1) * m.chain p r z.2 =
        m.plane r (z.2 0) * conj (m.bar.plane r z.1) *
          (m.plane q z.1 * (m.links z.2 * conj (m.bar.plane p (z.2 (Fin.last n))))) := by
      unfold chain; ring
    simp_rw [hj]
    rw [integral_mul_const,kinetic]; rfl

def loop {n : ℕ} (x : Fin (n+1) → Field D) := m.kernel (x 0) (x (Fin.last n)) * m.links x

theorem trace_loop (ν : Measure (Field D)) [IsProbabilityMeasure ν] (n : ℕ) :
    tr ((m.pair ν).op^(n+1)) = ∫ x, m.loop x ∂pathMeasure ν n := by
  have hi : Integrable (Function.uncurry (fun p x => m.chain p p x))
      ((stdGaussian (Field D)).prod (pathMeasure ν n)) := by
    refine (integrable_const (1:ℝ)).mono' ?_ (Eventually.of_forall fun z => m.chain_bound _ _ _)
    exact ((m.chain_cont n).comp ((continuous_fst.prodMk continuous_fst).prodMk
      continuous_snd)).aestronglyMeasurable
  have hp : Fact ((2 : ℝ≥0∞) ≠ ∞) := ⟨by norm_num⟩
  have hs : MeasureTheory.IsSeparable ν := by infer_instance
  have hsc : SecondCountableTopology (Slice ν) := Lp.SecondCountableTopology (p := 2) (μ := ν) (E := ℂ)
  rw [Pair.tr_power]
  change (∫ p, inner ℂ (m.bar.wave ν p) (((m.pair ν).op^n) (m.wave ν p))
    ∂stdGaussian (Field D)) = _
  simp_rw [power_chain]
  rw [integral_integral_swap hi]
  apply integral_congr_ae
  refine Eventually.of_forall fun x => ?_
  dsimp only [chain,loop]
  simp_rw [mul_right_comm (m.plane _ _) (m.links _)]
  rw [integral_mul_const,kinetic]; rfl

end Toda.Transfer.Factor
