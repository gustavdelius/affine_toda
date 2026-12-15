module

public import TodaFredholm.AtomCoupling
public import TodaResolvent.RieszCompact
public import TodaResolvent.RieszContour
public import TodaSector.RectComparison

/-! The inverse relation of −K avoids any injectivity assumption on K.
The parameter of its resolvent is the scalar coupling in det(I + zK). -/
@[expose] public section
noncomputable section
namespace Toda.Mult
open Filter Topology

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
  [SecondCountableTopology E] {K : E →L[ℂ] E}

def invR (K : E →L[ℂ] E) (z : ℂ) : E →L[ℂ] E :=
  -((Ring.inverse (1 + z • K)).comp K)

theorem inv_meromorphic (h : Summable K.singularValue) (z : ℂ) :
    MeromorphicAt (invR K) z := by
  have a : AnalyticAt ℂ (fun y : ℂ => 1 + y • K) z :=
    analyticAt_const.add (analyticAt_id.smul analyticAt_const)
  have c := ContinuousLinearMap.isCompactOperator_of_nuclearENorm_ne_top
    (K.nuclearENorm_ne_top_iff_summable.mpr h)
  have p := Riesz.compact_inverse a (Fred.coupling_discrete h z).frequently
    (by rw [add_sub_cancel_left]; exact c.smul z)
  exact (Riesz.mer_product p.2 (MeromorphicAt.const K z)).neg

omit [CompleteSpace E] [SecondCountableTopology E] in
theorem inv_equation {w : ℂ} (a : IsUnit (1 + w • K)) (u v : E) :
    (1 + w • K) u = -K v ↔ invR K w v = u := by
  let S := 1 + w • K
  have l (x : E) : Ring.inverse S (S x) = x := DFunLike.congr_fun (Ring.inverse_mul_cancel S a) x
  have r (x : E) : S (Ring.inverse S x) = x := DFunLike.congr_fun (Ring.mul_inverse_cancel S a) x
  change S u = -K v ↔ -(Ring.inverse S (K v)) = u
  rw [← map_neg (Ring.inverse S)]
  exact ⟨fun e => by rw [← e,l],fun e => by rw [← e,r]⟩

theorem inv_resolves (h : Summable K.singularValue) (z : ℂ) :
    Riesz.Resolves (fun u v => u = -K (v + z • u)) (invR K) z := by
  filter_upwards [Fred.coupling_discrete h z] with w a
  intro u v
  rw [← inv_equation a,add_apply,one_apply_eq_self,smul_apply,
    map_add,map_sub,map_smul,map_smul,sub_smul,← eq_sub_iff_add_eq]
  rw [show -(K v - (w • K u - z • K u)) - w • K u = -(K v + z • K u) by abel]

omit [SecondCountableTopology E] in
theorem inv_bound (h : Summable K.singularValue) {w : ℂ} (a : IsUnit (1 + w • K)) :
    ∃ C : ℝ, ∀ᶠ y in 𝓝 w, (-invR K y).nuclearENorm.toReal ≤ C := by
  let S := fun y : ℂ => Ring.inverse (1 + y • K)
  have q : AnalyticAt ℂ Ring.inverse (1 + w • K) := analyticAt_inverse a.unit
  have c : ContinuousAt S w :=
    q.continuousAt.comp (f := fun y : ℂ => 1 + y • K) (x := w)
      (continuousAt_const.add (continuousAt_id.smul continuousAt_const))
  let M := ‖S w‖ + 1
  refine ⟨M^2 * K.nuclearENorm.toReal,?_⟩
  filter_upwards [c.norm.eventually (gt_mem_nhds (lt_add_one ‖S w‖))] with y hy
  have p : ‖(1 : E →L[ℂ] E)‖ ≤ M :=
    ContinuousLinearMap.norm_id_le.trans (le_add_of_nonneg_left (norm_nonneg _))
  have e := (Sector.sandwich hy.le p (K.nuclearENorm_ne_top_iff_summable.mpr h)).2
  rw [mul_one] at e
  rw [invR,neg_neg]
  exact e

end Toda.Mult
