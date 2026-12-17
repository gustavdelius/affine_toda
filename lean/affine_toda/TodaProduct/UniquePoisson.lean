module

public import Mathlib.Analysis.Complex.Harmonic.MeanValue
public import Mathlib.Analysis.Complex.Harmonic.Poisson
public import Mathlib.Tactic.Linarith

@[expose] public section
noncomputable section
namespace Toda.ProdDet
open Filter Topology Set Metric InnerProductSpace Real
open scoped _root_.Classical

variable {f g h : ℂ → ℂ} {w : ℂ} {R M : ℝ}

theorem kernel_bounds (d : 2 * ‖w‖ < R) (z : ℂ) (hz : z ∈ sphere (0:ℂ) R) :
    let l := 1 - 2 * ‖w‖ / R
    let k := (herglotzRieszKernel 0 w z).re
    l ≤ k ∧ k ≤ l + 6 * ‖w‖ / R := by
  have p : 0 < R := by linarith [norm_nonneg w]
  have m : 0 < R - ‖w‖ := by linarith [norm_nonneg w]
  have u : w ∈ ball (0:ℂ) R := by simpa using sub_pos.mp m
  have lo := le_re_herglotzRieszKernel hz u
  have hi := re_herglotzRieszKernel_le hz u
  rw [← herglotzRieszKernel_def,sub_zero] at lo hi
  constructor
  · refine le_trans ?_ lo
    rw [le_div_iff₀ (by positivity)]
    field_simp
    nlinarith [sq_nonneg ‖w‖]
  · refine le_trans hi ?_
    rw [div_le_iff₀ m]
    field_simp
    nlinarith [mul_le_mul_of_nonneg_right d.le (norm_nonneg w)]

/-- Control the real harmonic function H by a boundary majorant M − G.
The constant part of the kernel cancels by the mean value property. -/
theorem harmonic_bound {H G : ℂ → ℝ} (d : 2 * ‖w‖ < R)
    (ha : HarmonicOnNhd H univ) (h0 : H 0 = 0) (gi : CircleIntegrable G 0 R)
    (gn : 0 ≤ circleAverage G 0 R)
    (small : ∀ z ∈ sphere (0:ℂ) R, G z ≤ M ∧ H z ≤ M - G z) :
    H w ≤ 6 * ‖w‖ / R * M := by
  have p : 0 < R := by linarith [norm_nonneg w]
  have t : ‖w‖ < R := by linarith [norm_nonneg w]
  have b : w ∈ ball (0:ℂ) R := by simpa using t
  have n : w ∉ sphere (0:ℂ) |R| := by simpa [abs_of_pos p] using t.ne
  let K := Complex.re ∘ herglotzRieszKernel 0 w
  let l := 1 - 2 * ‖w‖ / R
  let c := 6 * ‖w‖ / R
  have pc : 0 ≤ c := by unfold c; positivity
  have hi : CircleIntegrable H 0 R := (ha.continuousOn.mono (subset_univ _)).circleIntegrable'
  have ki : CircleIntegrable (K • H) 0 R :=
    hi.continuousOn_smul (Complex.continuous_re.comp_continuousOn
      (continuousOn_herglotzRieszKernel_sphere n))
  have avg : circleAverage (K • H - l • H) 0 R ≤
      circleAverage (c • ((fun _ => M) - G)) 0 R := by
    apply circleAverage_mono (ki.sub (hi.const_smul (a := l))) (((circleIntegrable_const M 0 R).sub gi).const_smul (a := c))
    intro z hz
    rw [abs_of_pos p] at hz
    obtain ⟨le,up⟩ := kernel_bounds d z hz
    obtain ⟨a,h⟩ := small z hz
    change K z * H z - l * H z ≤ c * (M - G z)
    rw [← sub_mul]
    exact (mul_le_mul_of_nonneg_left h (sub_nonneg.mpr le)).trans
      (mul_le_mul_of_nonneg_right (sub_le_iff_le_add'.mpr up) (sub_nonneg.mpr a))
  have j : circleAverage H 0 R = 0 :=
    (ha.mono (subset_univ _)).circleAverage_eq.trans h0
  have k : circleAverage (K • H) 0 R = H w :=
    (ha.mono (subset_univ _)).circleAverage_re_herglotzRieszKernel_smul b
  rw [circleAverage_sub ki (hi.const_smul (a := l)),circleAverage_smul (a := l),
    circleAverage_smul (a := c),
    circleAverage_sub (circleIntegrable_const M 0 R) gi,circleAverage_const,k,j,smul_zero,
    sub_zero,smul_eq_mul] at avg
  exact avg.trans (mul_le_mul_of_nonneg_left (sub_le_self _ gn) pc)

end Toda.ProdDet
