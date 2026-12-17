module

public import TodaSheet.Halves
public import TodaSheet.Schur

/-! Combine the one-sided weak equations to construct the bounded
free inverse with the prescribed pointwise Green kernel. -/
@[expose] public section
noncomputable section
namespace Toda.Kernel11
open Filter Topology MeasureTheory Set Complex Toda.Domain
variable {k : ℂ} {u v f g : ℝ → ℂ}

def response (k : ℂ) (f : ℝ → ℂ) (x : ℝ) :=
  (2*k)⁻¹ * (left k f x - right k f x)

def slope (k : ℂ) (f : ℝ → ℂ) (x : ℝ) :=
  -(1/2:ℂ) * left k f x + -(1/2:ℂ) * right k f x

theorem regular (hk : 0 < k.re) (hf : MemLp f 2 volume)
    (a : MemLp (left k f) 2 volume) (b : MemLp (right k f) 2 volume) :
    H2 (response k f) (slope k f) (fun x => k^2 * response k f x - f x) := by
  have nk : k ≠ 0 := by intro h; simp [h] at hk
  have u : MemLp (response k f) 2 volume := (a.sub b).const_mul _
  have v : MemLp (slope k f) 2 volume := (a.const_mul _).add (b.const_mul _)
  have w := linear (a.locallyIntegrable (by norm_num)) (b.locallyIntegrable (by norm_num))
    (((a.const_mul (-k)).add hf).locallyIntegrable (by norm_num))
    (((b.const_mul k).add hf).locallyIntegrable (by norm_num)) (weak_left hk hf) (weak_right hk hf)
  refine ⟨u,v,(u.const_mul _).sub hf,?_,?_⟩
  · convert w (2*k)⁻¹ (-(2*k)⁻¹) using 1
    · funext x
      unfold response
      ring
    · funext x
      simp only [slope,Pi.add_apply]
      field_simp
      ring
  · have e : (fun x => k^2 * response k f x - f x) =
        fun x => -(1/2:ℂ) * (-k * left k f x + f x) + -(1/2:ℂ) * (k * right k f x + f x) := by
      funext x
      unfold response
      field_simp
      ring
    rw [e]
    exact w (-(1/2)) (-(1/2))

theorem sum_kernel (k : ℂ) (x t : ℝ) (hx : t ≠ x) :
    Pais.green k x t = (2*k)⁻¹ * (Feature.F k x t + Feature.F k (-x) (-t)) := by
  rcases lt_or_gt_of_ne hx with p|p
  · simp [Pais.green,Feature.F,p.le,not_le.mpr p,abs_of_pos (sub_pos.mpr p),div_eq_mul_inv,mul_comm]
  · rw [Pais.green,abs_of_neg (sub_neg.mpr p)]
    simp [Feature.F,p.le,not_le.mpr p,div_eq_mul_inv,mul_comm]
    left
    ring_nf

theorem represents (hk : 0 < k.re) (hf : MemLp f 2 volume) (x : ℝ) :
    response k f x = ∫ t, Pais.green k x t * f t := by
  rw [response,left,right,sub_neg_eq_add,← integral_add (f := fun t => Feature.F k x t * f t)
    (g := fun t : ℝ => Feature.F k (-x) (-t) * f t) ((Feature.mem hk x).integrable_mul hf)
    ((reflected hk x).integrable_mul hf),← integral_const_mul]
  apply integral_congr_ae
  filter_upwards [show ∀ᵐ t : ℝ, t ≠ x from ae_iff.mpr (by simp)] with t ne
  rw [sum_kernel k _ _ ne,mul_assoc,add_mul]

abbrev H := Lp ℂ 2 (volume : Measure ℝ)

theorem solve (hk : 0 < k.re) :
    ∃ R : H →L[ℂ] H, (∀ f : H, R f =ᵐ[volume] fun x => ∫ t, Pais.green k x t * f t) ∧
      ∀ f : H, ∃ u v w : ℝ → ℂ, H2 u v w ∧ R f =ᵐ[volume] u ∧
        ∀ᵐ x, w x = k^2 * u x - f x := by
  obtain ⟨P,hp⟩ := Schur.forward hk
  obtain ⟨Q,hq⟩ := Schur.backward hk
  let R := (2*k)⁻¹ • (P+Q)
  have r (f : H) : R f =ᵐ[volume] response k f := by
    filter_upwards [Lp.coeFn_smul (2*k)⁻¹ (P f+Q f),Lp.coeFn_add (P f) (Q f),hp f,hq f]
      with x g s p q
    change ((2*k)⁻¹ • (P f+Q f) : H) x = _
    rw [g,Pi.smul_apply,smul_eq_mul,s,Pi.add_apply,p,q,response,left,right,sub_neg_eq_add]
  refine ⟨R,fun f => (r f).trans (Eventually.of_forall (represents hk (Lp.memLp f))),fun f => ?_⟩
  have a : MemLp (left k f) 2 volume := (Lp.memLp (P f)).ae_eq (hp f)
  have b : MemLp (right k f) 2 volume := ((Lp.memLp (Q f)).ae_eq (hq f)).neg
  exact ⟨_,_,_,regular hk (Lp.memLp f) a b,r f,Eventually.of_forall fun _ => rfl⟩

end Toda.Kernel11
