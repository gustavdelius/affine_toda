module

public import LeeYang.Boundary
public import LeeYang.Transmission

@[expose] public section

/-! Orders in rapidity. A zero contributes +1 and a pole contributes −1. -/
open Complex Filter Topology
open scoped Real
noncomputable section
namespace Toda.LeeYang

private theorem simple {f : ℂ → ℂ} {p a : ℂ} (hf : AnalyticAt ℂ f p)
    (hd : HasDerivAt f a p) (ha : a ≠ 0) :
    meromorphicOrderAt (fun z => sinh (f z)) p = if sinh (f p) = 0 then 1 else 0 := by
  have hs : AnalyticAt ℂ (fun z => sinh (f z)) p := analyticAt_sinh.comp hf
  rw [hs.meromorphicOrderAt_eq]
  split
  next h =>
    have hc : cosh (f p) ≠ 0 := by
      intro he
      simpa [he, h] using cosh_sq_sub_sinh_sq (f p)
    rw [hs.analyticOrderAt_eq_one_of_zero_deriv_ne_zero h
      (hd.csinh.deriv.symm ▸ mul_ne_zero hc ha)]
    simp
  next h =>
    rw [hs.analyticOrderAt_eq_zero.mpr h]
    simp

/-- Simultaneous numerator and denominator zeros cancel, including at x = 0,6. -/
theorem block_order (x p : ℂ) :
    meromorphicOrderAt (B x) p =
      (if sinh ((p+x*d)/2) = 0 then 1 else 0) -
      (if sinh ((p-x*d)/2) = 0 then 1 else 0) := by
  have hp : AnalyticAt ℂ (fun z => (z+x*d)/2) p :=
    (analyticAt_id.add analyticAt_const).div_const
  have hm : AnalyticAt ℂ (fun z => (z-x*d)/2) p :=
    (analyticAt_id.sub analyticAt_const).div_const
  have ap : AnalyticAt ℂ (fun z => sinh ((z+x*d)/2)) p := analyticAt_sinh.comp hp
  have am : AnalyticAt ℂ (fun z => sinh ((z-x*d)/2)) p := analyticAt_sinh.comp hm
  change meromorphicOrderAt ((fun z => sinh ((z+x*d)/2)) / (fun z => sinh ((z-x*d)/2))) p = _
  rw [meromorphicOrderAt_div ap.meromorphicAt am.meromorphicAt,
    simple hp (((hasDerivAt_id' p).add_const _).div_const _) (by norm_num),
    simple hm (((hasDerivAt_id' p).sub_const _).div_const _) (by norm_num)]

theorem bulk_order (p : ℂ) :
    meromorphicOrderAt S p = meromorphicOrderAt (B 2) p + meromorphicOrderAt (B 4) p := by
  rw [show S = -(B 2 * B 4) from funext S_blocks, ← meromorphicOrderAt_neg,
    meromorphicOrderAt_mul (block_meromorphic 2 p) (block_meromorphic 4 p)]

theorem boundary_order (b p : ℂ) :
    meromorphicOrderAt (K b) p =
      meromorphicOrderAt (Tbar b) p + meromorphicOrderAt KId p + meromorphicOrderAt (T b) p := by
  rw [show K b = Tbar b * KId * T b from funext fun z => (fusion b z).symm,
    meromorphicOrderAt_mul ((Tbar_meromorphic b p).mul (KId_meromorphic p)) (T_meromorphic b p),
    meromorphicOrderAt_mul (Tbar_meromorphic b p) (KId_meromorphic p)]

theorem bulk_poles : meromorphicOrderAt S (2*d) = -1 ∧ meromorphicOrderAt S (4*d) = -1 := by
  have h2 : sinh (2*d) ≠ 0 := by
    rw [sinh_two_d]
    exact mul_ne_zero (ofReal_ne_zero.mpr sin_third_ne) I_ne_zero
  have h4 : sinh (4*d) ≠ 0 := by
    rw [show 4*d = -(2*d)+π*I by unfold d; ring, sinh_add_pi_mul_I, sinh_neg, neg_neg]
    exact h2
  have h3 : sinh (3*d) ≠ 0 := by simpa using (show sinh (0+3*d) ≠ 0 by rw [half_add]; simp)
  have h1 : sinh d ≠ 0 := by
    intro h
    simp [sinh_two_mul, h] at h2
  rw [bulk_order, bulk_order]
  simp only [block_order, show (2*d+2*d)/2 = 2*d by ring,
    show (2*d+4*d)/2 = 3*d by ring, show (4*d+2*d)/2 = 3*d by ring,
    show (4*d+4*d)/2 = 4*d by ring, show (2*d-4*d)/2 = -d by ring,
    show (4*d-2*d)/2 = d by ring]
  simp [h1, h2, h3, h4, sinh_neg]

end Toda.LeeYang
