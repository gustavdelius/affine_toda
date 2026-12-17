import CoherentTests
open Filter Topology Real Toda.NN Toda.Transfer Toda.OS
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L : ℝ} {W : ℕ} {R : Type} [Fintype R] [DecidableEq R]

theorem test_inner (u v : Field (Index W R)) :
    inner ℂ (test u) (test v) = (exp (inner ℝ u v):ℂ) := by
  let m := model W R
  change inner ℂ (m.embed (coherent m.c u)) (m.embed (coherent m.c v)) = _
  rw [m.on_vector,m.on_vector,vector_inner]

theorem lift_test (m : Mesh 1 L) (v : Field (Index m.W R)) :
    lift m R (test v) = (‖reference m R‖:ℂ) • test (times r v) := by
  let b := model m.W R
  have hf : 0 < freeScale m R :=
    rpow_pos_of_pos (one_div_pos.mpr (freeTrace_spec m R).1) _
  have he : ‖reference m R‖ = freeScale m R * b.ρ := by
    rw [reference,norm_smul,Complex.norm_real,Real.norm_eq_abs,abs_of_pos hf,← b.norm_eq]
    rfl
  change inj m.W R (reference m R (proj m.W R (inj m.W R (coherent b.c v)))) = _
  rw [left,he,reference]
  change inj m.W R ((freeScale m R:ℂ) • K m.W R (coherent b.c v)) = _
  rw [b.act,map_smul,map_smul,smul_smul,Complex.ofReal_mul]
  rfl

theorem lift_test_power (m : Mesh 1 L) (v : Field (Index m.W R)) (k : ℕ) :
    (lift m R ^ k) (test v) = (↑(‖reference m R‖^k):ℂ) • test (times (fun j => r j ^ k) v) := by
  induction k with
  | zero =>
    rw [pow_zero,pow_zero,Complex.ofReal_one,one_smul,
      show times (fun j => r j ^ 0) v = v by ext; simp [times]]
    rfl
  | succ k ih =>
    rw [pow_succ',mul_apply_eq_comp,ih,map_smul,lift_test,smul_smul,
      pow_succ ‖reference m R‖,Complex.ofReal_mul]
    congr 2
    ext j
    change r j * (r j ^ k * v j) = r j ^ (k+1) * v j
    rw [pow_succ',mul_assoc]

theorem fill_times {D E : Type} (e : D ↪ E) (d : E → ℝ) (v : Field D) :
    times d (fill e v) = fill e (times (d ∘ e) v) := by
  ext j
  change d j * pad e v.ofLp j = pad e _ j
  by_cases h : j ∈ Set.range e
  · obtain ⟨i,rfl⟩ := h
    rw [pad_on,pad_on]; rfl
  · rw [pad_off _ _ h,pad_off _ _ h,mul_zero]

theorem test_matrix (m : Mesh 1 L) (hw : W ≤ m.W) (k : ℕ)
    (u v : Field (Index W R)) :
    inner ℂ (test u) ((lift m R ^ k) (test v)) =
      ((‖reference m R‖^k * exp (inner ℝ u (times (fun j => r (widen hw R j)^k) v)):ℝ):ℂ) := by
  rw [← test_widen hw v,lift_test_power,fill_times,test_widen]
  erw [inner_smul_right (𝕜 := ℂ) (test u),test_inner,
    Complex.ofReal_mul]
  rfl

end Toda.Cylinder.Sine
