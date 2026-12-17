module

public import TodaProduct.UniqueExtension
public import TodaProduct.UniqueJensen
public import TodaProduct.UniquePoisson
public import TodaProduct.Growth
public import Mathlib.Analysis.Complex.Liouville

@[expose] public section
noncomputable section
namespace Toda.ProdDet
open Filter Topology Set Metric InnerProductSpace Real
open scoped _root_.Classical

variable {f g h : ℂ → ℂ} {w : ℂ} {R M : ℝ}

/-- On sufficiently large circles the growth constants can be absorbed into εR. -/
theorem log_ratio_nonpos (b : AnalyticOnNhd ℂ g univ) (v : g 0 = 1)
    (p : Minimal f) (q : Minimal g) (ha : AnalyticOnNhd ℂ h univ) (hn : ∀ z, h z ≠ 0)
    (h0 : h 0 = 1) (t : ∀ z, f z = h z * g z) (w : ℂ) : log ‖h w‖ ≤ 0 := by
  let H := fun z => log ‖h z‖
  have harm : HarmonicOnNhd H univ := fun z hz => (ha z hz).harmonicAt_log_norm (hn z)
  have zero : H 0 = 0 := by simp [H,h0]
  by_contra! d
  let ε := log ‖h w‖ / (12 * ‖w‖ + 1)
  have he : 0 < ε := div_pos d (by positivity)
  obtain ⟨C,c,bf⟩ := p ε he
  obtain ⟨D,dd,bg⟩ := q ε he
  obtain ⟨R,large,ng⟩ := clean_radius b v (max (2 * ‖w‖) ((C + D) / ε))
  obtain ⟨r,s⟩ := max_lt_iff.mp large
  have rp : 0 < R := by linarith [norm_nonneg w]
  have m := (div_lt_iff₀ he).mp s
  have i : CircleIntegrable (fun z => log ‖g z‖) 0 R :=
    (b.mono (subset_univ (sphere (0 : ℂ) |R|))).meromorphicOn.circleIntegrable_log_norm
  have bound : H w ≤ 6 * ‖w‖ / R * (2 * ε * R) := by
    apply harmonic_bound r harm zero i (positive_mean b v rp)
    intro z hz
    have zz : ‖z‖ = R := by simpa using mem_sphere.mp hz
    have ne := ng z hz
    have nf : f z ≠ 0 := by rw [t z]; exact mul_ne_zero (hn z) ne
    have gf := (log_le_iff_le_exp (norm_pos_iff.mpr ne)).mpr (bg z)
    have ff := (log_le_iff_le_exp (norm_pos_iff.mpr nf)).mpr (bf z)
    rw [zz] at gf ff
    rw [t z,norm_mul,log_mul (norm_ne_zero_iff.mpr (hn z)) (norm_ne_zero_iff.mpr ne)] at ff
    change log ‖g z‖ ≤ 2 * ε * R ∧ log ‖h z‖ ≤ 2 * ε * R - log ‖g z‖
    constructor <;> linarith
  have cancel : 6 * ‖w‖ / R * (2 * ε * R) = 12 * ‖w‖ * ε := by
    rw [mul_comm (2 * ε) R,← mul_assoc,div_mul_cancel₀ _ rp.ne']
    ring
  have eq : ε * (12 * ‖w‖ + 1) = log ‖h w‖ := div_mul_cancel₀ _ (by positivity)
  rw [cancel] at bound
  unfold H at bound
  linarith

/-- Two normalized entire functions of minimal exponential type coincide if
all their zeros agree with multiplicities. -/
theorem unique (a : AnalyticOnNhd ℂ f univ) (b : AnalyticOnNhd ℂ g univ)
    (u : f 0 = 1) (v : g 0 = 1)
    (e : ∀ z, meromorphicOrderAt f z = meromorphicOrderAt g z) (p : Minimal f)
    (q : Minimal g) : f = g := by
  obtain ⟨h,ha,hn,t⟩ := extend_ratio a b v e
  have h0 : h 0 = 1 := by simpa [u,v] using (t 0).symm
  have hb : Bornology.IsBounded (range h) := by
    apply (isBounded_closedBall (x := (0 : ℂ)) (r := 1)).subset
    rintro _ ⟨z,rfl⟩
    have d := (log_nonpos_iff (norm_nonneg _)).mp (log_ratio_nonpos b v p q ha hn h0 t z)
    simpa using d
  have df : Differentiable ℂ h := fun z => (ha z (mem_univ _)).differentiableAt
  funext z
  rw [t z,df.apply_eq_apply_of_bounded hb z 0,h0,one_mul]

end Toda.ProdDet
