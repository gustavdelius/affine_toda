import GroundForm
import VertexTotal
import Parity
open MeasureTheory Filter Toda.Transfer
open scoped ComplexConjugate RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine

variable {W : ℕ} {R : Type} [Fintype R] [DecidableEq R]

theorem packet_total {z : Slice (rowLaw W R)}
    (hz : ∀ v, inner ℂ z (packet v) = 0) : z = 0 := by
  let f := fun x => conj (z x) * (ground x : ℂ)
  have hf : Integrable f (rowLaw W R) := by
    refine (conj_int ((Lp.memLp z).integrable (by norm_num))).mul_bdd
      (Complex.continuous_ofReal.comp ground_cont).aestronglyMeasurable
      (c := 1) (Eventually.of_forall fun x => ?_)
    rw [Complex.norm_real,Real.norm_eq_abs,abs_of_pos (show 0 < ground x from Real.exp_pos _)]
    exact ground_bound x
  have he (p : Row W R) : (∫ x, f x * vertex p x ∂rowLaw W R) = 0 := by
    rw [← hz (B W R p),L2.inner_def]
    apply integral_congr_ae
    filter_upwards [packet_ae (B W R p)] with x hx
    rw [RCLike.inner_apply,hx,raw,vertex,vertex,LinearIsometryEquiv.inner_map_map]
    unfold f
    ring
  apply Lp.ext
  filter_upwards [vertex_unique hf he,Lp.coeFn_zero ℂ 2 (rowLaw W R)] with x hx hx'
  have hn : (ground x : ℂ) ≠ 0 :=
    Complex.ofReal_ne_zero.mpr (Real.exp_pos _).ne'
  have hh : conj (z x) = 0 := (mul_eq_zero.mp hx).resolve_right hn
  rw [hx']
  simpa using hh

def flip (W : ℕ) (R : Type) [Fintype R] [DecidableEq R] :=
  parity (even_free (field_pos R 0 W).posSemidef)

theorem packet_flip (v : Field (Index W R)) :
    flip W R (packet v) = packet (-v) := by
  let h := even_free (field_pos R 0 W).posSemidef
  apply Lp.ext
  filter_upwards [parity_ae h (packet v),h.quasiMeasurePreserving.ae_eq_comp (packet_ae v),
    packet_ae (-v)] with x hx he hv
  have hg : ground (-x) = ground x := by simp [ground,form,quad]
  change parity h (packet v) x = _
  rw [hx,he,hv]
  change raw v (-x) = _
  rw [raw,raw,hg,map_neg,vertex,vertex,inner_neg_left,inner_neg_right]

end Toda.Cylinder.Sine
