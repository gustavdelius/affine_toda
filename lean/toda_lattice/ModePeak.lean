import FockVectors
open Real Filter Topology
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
variable {D : Type} [Fintype D]

def Vanishes (x : (D → ℕ) → ℂ) : Prop :=
  ∀ u : Field D, HasSum (fun n => (monomial u n:ℂ) * x n) 0

def tilt (k : ℕ) : ℝ := exp (-(k:ℝ))

theorem tilt_bounds (k : ℕ) : 0 < tilt k ∧ tilt k ≤ 1 :=
  ⟨exp_pos _,exp_le_one_iff.mpr (neg_nonpos.mpr (Nat.cast_nonneg _))⟩

def peak (m n : D → ℕ) := ∏ j, (1 - (tilt (n j) - tilt (m j))^2)

theorem peak_nonneg (n m : ℕ) : 0 ≤ 1 - (tilt n - tilt m)^2 := by
  obtain ⟨a,b⟩ := tilt_bounds n
  obtain ⟨c,d⟩ := tilt_bounds m
  nlinarith [mul_nonneg (by linarith : 0 ≤ 1-(tilt n-tilt m))
    (by linarith : 0 ≤ 1+(tilt n-tilt m))]

theorem peak_bounds (m n : D → ℕ) : 0 ≤ peak m n ∧ peak m n ≤ 1 :=
  ⟨Finset.prod_nonneg fun _ _ => peak_nonneg _ _,Finset.prod_le_one₀
    (fun _ _ => peak_nonneg _ _) (fun _ _ => sub_le_self _ (sq_nonneg _))⟩

theorem peak_lt {m n : D → ℕ} (h : n ≠ m) : peak m n < 1 := by
  classical
  obtain ⟨j,hj⟩ := Function.ne_iff.mp h
  have he : tilt (n j) ≠ tilt (m j) := by simpa [tilt] using hj
  rw [peak,← Finset.mul_prod_erase _ _ (Finset.mem_univ j)]
  have hu := Finset.prod_le_one₀ (s := Finset.univ.erase j)
    (f := fun i => 1 - (tilt (n i) - tilt (m i))^2)
    (fun _ _ => peak_nonneg _ _) (fun _ _ => sub_le_self _ (sq_nonneg _))
  exact (mul_le_of_le_one_right (peak_nonneg _ _) hu).trans_lt
    (sub_lt_self _ (sq_pos_of_ne_zero (sub_ne_zero.mpr he)))

variable {x : (D → ℕ) → ℂ}

theorem Vanishes.diff (h : Vanishes x) (j : D) (a : ℝ) :
    Vanishes (fun n => ((tilt (n j) - a : ℝ):ℂ) * x n) := by
  classical
  intro u
  let d := fun i : D => if i = j then exp (-1) else 1
  have hv (n : D → ℕ) : value d n = tilt (n j) := by
    rw [value,Finset.prod_eq_single j]
    · simp [d,tilt,← exp_nat_mul]
    · intro i _ hi
      simp [d,hi]
    · simp
  have ht (n : D → ℕ) : (monomial (times d u) n:ℂ) = (tilt (n j):ℂ) * (monomial u n:ℂ) := by
    have he := vector_times (Function.Embedding.refl _) d u n
    change coeff _ _ _ = _ * coeff _ _ _ at he
    rwa [coeff_on,coeff_on,hv] at he
  have hs := (h (times d u)).sub ((h u).mul_left (a:ℂ))
  rw [mul_zero,sub_zero] at hs
  refine hs.congr_fun fun n => ?_
  dsimp only
  rw [ht,Complex.ofReal_sub]
  ring

theorem Vanishes.focus (h : Vanishes x) (m : D → ℕ) :
    Vanishes (fun n => (peak m n:ℂ) * x n) := by
  classical
  suffices ∀ s : Finset D, Vanishes (fun n =>
      ((∏ j ∈ s, (1 - (tilt (n j) - tilt (m j))^2):ℝ):ℂ) * x n) from this Finset.univ
  intro s
  induction s using Finset.induction_on with
  | empty => simpa using h
  | @insert j s hj ih =>
    intro u
    have hs := (ih u).sub (((ih.diff j (tilt (m j))).diff j (tilt (m j))) u)
    rw [sub_zero] at hs
    refine hs.congr_fun fun n => ?_
    dsimp only
    rw [Finset.prod_insert hj,Complex.ofReal_mul,Complex.ofReal_sub,Complex.ofReal_one,
      Complex.ofReal_pow]
    ring

end Toda.Cylinder.Sine
