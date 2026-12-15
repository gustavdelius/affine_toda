module

public import TodaContinuum.MinorBorder
public import TodaContinuum.MinorLimit

/-! The finite resolvent quotients are bounded uniformly in both arguments.
The only lower bound required is on the scalar denominator. -/
@[expose] public section
noncomputable section
namespace Toda.Minor
open Filter Topology MeasureTheory Toda.Fredholm
variable {α : Type*} {K : α → α → ℂ} {D : ℝ}

def upper (M D : ℝ) := ∑' k : ℕ, (Real.sqrt k)^k * (D*M)^k / k.factorial

theorem det_bound {n : ℕ} (s : Fin n → α) (w : Fin n → ℝ)
    {M : ℝ} (hm : 0 ≤ M) (hd : 0 ≤ D) (hw : ∀ i, 0 ≤ w i)
    (sum : ∑ i, w i ≤ M) (b : ∀ i j, ‖K i j‖ ≤ D) :
    ‖(matrix K s w).det‖ ≤ upper M D := by
  have u := Pais.majorant (mul_nonneg hd hm)
  have q := bound (sample K s) w hm hd hw sum (fun i j => b (s i) (s j))
  have l : Summable (fun k => ‖Pais.minors (weighted (sample K s) w) k‖) :=
    Summable.of_nonneg_of_le (fun _ => norm_nonneg _) q u
  have e : (matrix K s w).det = ∑' k, Pais.minors (weighted (sample K s) w) k := by
    simpa using! Pais.series (weighted (sample K s) w) 1
  rw [e]
  exact (norm_tsum_le_tsum_norm l).trans (l.tsum_le_tsum q u)

theorem border_bound (hd : 0 ≤ D) (b : ∀ i j, ‖K i j‖ ≤ D) (x y i j : α) :
    ‖border K x y i j‖ ≤ D + D*D := by
  refine (norm_add_le _ _).trans (add_le_add (b _ _) ?_)
  rw [norm_mul]
  exact mul_le_mul (b _ _) (b _ _) (norm_nonneg _) hd

variable [MeasurableSpace α] {μ : Measure α} [IsFiniteMeasure μ]
    {N : ℕ → ℕ} {x : ∀ n, Fin (N n) → α} {label : ∀ n, α → Fin (N n)}

theorem ratio_bound (hl : ∀ n, Measurable (label n)) (hd : 0 ≤ D) (b : ∀ i j, ‖K i j‖ ≤ D)
    (q : Tendsto (fun n => (matrix K (x n) (cell μ (label n))).det) atTop (𝓝 (det μ K)))
    (nz : det μ K ≠ 0) :
    ∃ G : ℝ, ∀ᶠ n in atTop, ∀ a t, ‖ratio K (x n) (cell μ (label n)) a t‖ ≤ G := by
  let d := ‖det μ K‖ / 2
  have p : 0 < d := half_pos (norm_pos_iff.mpr nz)
  refine ⟨1 + D + upper (μ.real Set.univ) (D+D*D) / d,?_⟩
  filter_upwards [q.norm.eventually (lt_mem_nhds (half_lt_self (norm_pos_iff.mpr nz)))]
    with n hn
  intro a t
  have l := det_bound (x n) (cell μ (label n)) measureReal_nonneg
    (add_nonneg hd (mul_nonneg hd hd)) (cell_nn μ _) (Fredholm.mass (hl n)).le (border_bound hd b a t)
  unfold ratio
  refine (norm_sub_le _ _).trans (add_le_add ?_ ?_)
  · exact (norm_add_le _ _).trans (add_le_add norm_one.le (b a t))
  · rw [norm_div]
    exact div_le_div₀ ((norm_nonneg _).trans l) l p (le_of_lt hn)

end Toda.Minor
