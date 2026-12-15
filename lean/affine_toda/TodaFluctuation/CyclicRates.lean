module

public import TodaFluctuation.CyclicTail

/-! At the folded threshold only the last closed channel can have
the maximal rate. Its numerator is constant at that energy. -/
@[expose] public section
noncomputable section
namespace Toda.Cyclic
open Toda.Folded Filter Topology MeasureTheory
variable {m : ℝ} {n a : ℕ}

theorem folded_rate {b : ℕ} {k : ℝ}
    (hm : 0 < m) (ha : 0 < a) (han : a < n) (hb : 0 < b) (hbn : b ≤ n)
    (hk : 0 < k) (disp : k^2 = mass m n b ^ 2 - mass m n (n-a)^2) :
    k ≤ mass m n a ∧ (k = mass m n a ↔ b = n) := by
  have s := (Toda.Folded.threshold han m).2
  have p : 0 < mass m n a := by
    have t := bounds ha han
    exact mul_pos (by positivity)
      (Real.sin_pos_of_pos_of_lt_pi t.1 (by linarith [t.2, Real.pi_pos]))
  rcases hbn.eq_or_lt with e|e
  · subst b
    have q : k = mass m n a := by nlinarith
    exact ⟨q.le,iff_of_true q rfl⟩
  · have v := below (a := 0) hm hb (show b < n-0 by simpa using e)
    rw [Nat.sub_zero] at v
    have q : k < mass m n a := (sq_lt_sq₀ hk.le p.le).mp (by linarith)
    exact ⟨q.le,iff_of_false q.ne e.ne⟩

theorem no_closed_correction {ι : Type*} [Fintype ι] {r : ℝ → ℂ} {z : ℂ}
    (b : ι → ℕ) (K : ι → ℝ) (A B C c d : ι → ℂ)
    (hm : 0 < m) (ha : 0 < a) (han : a < n)
    (hb : ∀ i, 0 < b i) (hbn : ∀ i, b i ≤ n) (hK : ∀ i, 0 < K i)
    (disp : ∀ i, K i ^ 2 = mass m n (b i) ^ 2 - mass m n (n-a)^2)
    (hd : ∀ i, d i ≠ 0) (last : ∀ i, b i = n → B i = 0 ∧ C i = 0)
    (hr : Tendsto r atTop (𝓝 z)) (hz : z ≠ 0) :
    ¬ MemLp (fun x => r x + ∑ i, correction (mass m n a) (K i)
      (A i) (B i) (C i) (c i) (d i) x) 2 volume := by
  have p : 0 < mass m n a := by
    have t := bounds ha han
    exact mul_pos (by positivity)
      (Real.sin_pos_of_pos_of_lt_pi t.1 (by linarith [t.2, Real.pi_pos]))
  have h i := folded_rate hm ha han (hb i) (hbn i) (hK i) (disp i)
  exact no_correction K A B C c d p hK (fun i => (h i).1) hd
    (fun i e => last i ((h i).2.mp e)) hr hz

end Toda.Cyclic
