import CompactEnd
import ShortTime
open Filter Topology MeasureTheory Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Transfer
set_option autoImplicit false
noncomputable section
namespace Toda.OS
variable {P L : ℝ} [Fact (0 < P)] {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]
  {a : ℕ → ℝ} {T W : ℕ → ℕ}
  {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]

theorem normalized_compact (m : Mesh P L) (g : GasData J R 0) :
    IsCompactOperator (normalizedStep m g) :=
  ((halfRow m g).pair (rowLaw m.W R)).compact.smul (rowScale m g : ℂ)

variable (ha : ∀ k, 0 < a k) (ht : ∀ k, ((T k:ℝ)+1)*a k = P)
  (hw : ∀ k, ((W k:ℝ)+2)*a k = L) (hz : Tendsto a atTop (𝓝 0)) (hL : 0 < L)
  (g : GasData J R 0) (hq : ∀ j, ‖g.charge j‖^2 < 4*Real.pi)
  {e : ∀ i, Slice (rowLaw (W i) R) →L[ℂ] H} {p : ∀ i, H →L[ℂ] Slice (rowLaw (W i) R)}
  (he : ∀ i, ‖e i‖ ≤ 1) (hp : ∀ i, ‖p i‖ ≤ 1)
  (hf : FreeCompact e (fun i => reference (square (ha i) (ht i) (hw i)) R) a)
  {n : ℕ → ℕ} (hn : ∀ i, 0 < n i) {t : ℝ} (hpos : 0 < t)
  (hl : Tendsto (fun i => (n i:ℝ) * a i) atTop (𝓝 t))
include hz hL hq he hp hf hn hpos hl

set_option maxHeartbeats 800000 in
theorem wick_collective :
    Collective (liftSteps e p (fun i => normalizedStep (square (ha i) (ht i) (hw i)) g) n) := by
  obtain ⟨C,hC,hb⟩ := stable_steps ha ht hw hz hL g hq
  exact compact_end (E := fun i => Slice (rowLaw (W i) R)) (A := fun i => normalizedStep (square (ha i) (ht i) (hw i)) g) he hp ha (fun i => normalized_compact (square (ha i) (ht i) (hw i)) g) hf hC hb
    (short_time ha ht hw hz hL g hq) hn hpos hl

theorem wick_norm {U S : H →L[ℂ] H} (hi : Function.Involutive S)
    (hs : ∀ i x y, inner ℂ
        (liftSteps e p (fun i => normalizedStep (square (ha i) (ht i) (hw i)) g) n i x) (S y) =
      inner ℂ x (S (liftSteps e p (fun i => normalizedStep (square (ha i) (ht i) (hw i)) g) n i y)))
    (hm : ∀ x y, Tendsto (fun i => inner ℂ y
        (liftSteps e p (fun i => normalizedStep (square (ha i) (ht i) (hw i)) g) n i x))
      atTop (𝓝 (inner ℂ y (U x)))) :
    Tendsto (liftSteps e p (fun i => normalizedStep (square (ha i) (ht i) (hw i)) g) n)
      atTop (𝓝 U) :=
  (wick_collective ha ht hw hz hL g hq he hp hf hn hpos hl).norm_limit hi hs hm

end Toda.OS
