module

public import TodaFluctuation.ClosedWave

/-! Obstruction to cancellation after reconstructing the field and summing
all channels, including repeated positive exponents. -/
@[expose] public section
noncomputable section
namespace Toda.Pair
open Filter Topology MeasureTheory
open Toda.Probe
open Toda.Cyclic (correction)
variable {I : Type*} [Fintype I] {h : ℕ}

theorem no_sum {μ : ℝ} {r : ℝ → ℂ} {z d : ℂ}
    (hm : 0 < μ) (hd : d ≠ 0) (c : ZMod h → ℂ)
    (k : I → ℝ) (v : I → Profile h)
    (p : ∀ i, 0 < k i) (q : ∀ i, k i ≤ μ)
    (hv : ∀ i j, Term μ (k i) (c j) d (v i j)) (j : ZMod h)
    (hr : Tendsto r atTop (𝓝 z)) (nz : z ≠ 0) (w : I → ℂ) :
    ¬ MemLp (r + (∑ i, w i • (column (v i)).f) j) 2 volume := by
  unfold Term at hv
  choose A B F van eqn using hv
  let J (u : I × Bool) := if u.2 then j else j-1
  let W (u : I × Bool) := if u.2 then w u.1 else -w u.1
  let scale (L : I → ZMod h → ℂ) (u : I × Bool) := W u * L u.1 (J u)
  have t := Cyclic.no_correction (fun u : I × Bool => k u.1) (scale A) (scale B)
    (scale F) (fun u => c (J u)) (fun _ => d) hm (fun u => p u.1) (fun u => q u.1)
      (fun _ => hd) (fun u e => by simp [scale, (van u.1 (J u) e).1, (van u.1 (J u) e).2])
      hr nz
  intro hh
  apply t
  convert hh using 1
  funext x
  simp only [Fintype.sum_prod_type, Fintype.sum_bool, Pi.add_apply, Finset.sum_apply,
    Pi.smul_apply, smul_eq_mul, column, reconstruct, Pi.sub_apply, eqn]
  congr 1
  apply Finset.sum_congr rfl
  intro i _
  simp [correction, scale, J, W]
  ring

end Toda.Pair
