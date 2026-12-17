import ShellPack
open Real Finset Filter Topology Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Cylinder.Mode
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster.Shell
variable {T W n k q N : ℕ} {P L a : ℝ}

theorem count_scale (ha : 0 < a) (hk : 0 < k) (n q : ℕ) (C : ℝ) :
    (∑ _ : Code n q k, (a^2)^(n+1) * (C * (1/(k*a))^(2*n))) = (q*a)^2*C := by
  rw [sum_const,card_univ,nsmul_eq_mul]
  simp only [Code,Fintype.card_prod,Fintype.card_fin,Fintype.card_fun,Nat.cast_mul,Nat.cast_pow]
  rw [pow_mul _ 2 n,one_div,inv_pow,mul_pow,inv_pow]
  field_simp
  ring

theorem count_shells (ha : 0 < a) (hn : 1 ≤ n) (ht : 2*q ≤ T+1) (hw : 4*q ≤ W+1)
    (hq : ∀ l : Fin N, (n+1)*(2*2^l.val) ≤ q) (C : ℝ)
    (f : (Fin (n+1) → Site T W) → ℝ) (hf : ∀ u, 0 ≤ f u)
    (hb : ∀ (l : Fin N) (p : Code n q (2^l.val)),
      C * (1/((2^l.val : ℕ)*a))^(2*n) ≤ f (pack ht hw hq ⟨l,p⟩)) :
    N*((q*a)^2*C) ≤ (a^2)^(n+1) * ∑ u, f u := by
  let g := pack ht hw hq
  have hi := pack_injective hn ht hw hq
  have he : (∑ z : Family n q N, f (g z)) ≤ ∑ u, f u := by
    rw [← sum_image (f := f) (g := g) hi.injOn]
    exact sum_le_sum_of_subset_of_nonneg (subset_univ _) (fun u _ _ => hf u)
  refine le_trans ?_ (mul_le_mul_of_nonneg_left he (by positivity))
  rw [Fintype.sum_sigma,mul_sum]
  have hconst : N*((q*a)^2*C) = ∑ _ : Fin N, (q*a)^2*C := by simp
  rw [hconst]
  refine sum_le_sum fun l _ => ?_
  rw [← count_scale ha (show 0 < (2:ℕ)^l.val by positivity) n q C,mul_sum]
  exact sum_le_sum fun p _ => mul_le_mul_of_nonneg_left (hb l p) (by positivity)

theorem fit_mesh {b : ℝ} (ha : 0 < a) (ht : ((T:ℝ)+1)*a = P)
    (hw : ((W:ℝ)+2)*a = L) (hb : 0 < b) (hp : 4*b ≤ P) (hl : 10*b ≤ L)
    (hs : ((n:ℝ)+1)*(2*(2:ℝ)^N)*a ≤ b) :
    ∃ q : ℕ, b ≤ q*a ∧ q*a ≤ 2*b ∧ 2*q ≤ T+1 ∧ 4*q ≤ W+1 ∧
      ∀ l : Fin N, (n+1)*(2*2^l.val) ≤ q := by
  let q := ⌊2*b/a⌋₊
  have hsm : a ≤ b := by
    have ho : (1:ℝ) ≤ 2^N := one_le_pow₀ (by norm_num)
    have hn : (1:ℝ) ≤ (n:ℝ)+1 := by simp
    exact (le_mul_of_one_le_left ha.le (one_le_mul_of_one_le_of_one_le hn (by linarith))).trans hs
  have hq : (q:ℝ)*a ≤ 2*b := (le_div_iff₀ ha).mp (Nat.floor_le (by positivity))
  have hq' : b ≤ (q:ℝ)*a := by
    have hu : 2*b < ((q:ℝ)+1)*a := (div_lt_iff₀ ha).mp (Nat.lt_floor_add_one _)
    linarith
  refine ⟨q,hq',hq,?_,?_,?_⟩
  · have : (2:ℝ)*q ≤ (T:ℝ)+1 := le_of_mul_le_mul_right (by linarith) ha
    exact_mod_cast this
  · have : (4:ℝ)*q ≤ (W:ℝ)+1 := le_of_mul_le_mul_right (by linarith) ha
    exact_mod_cast this
  intro l
  have h : ((n:ℝ)+1)*(2*(2:ℝ)^N) ≤ q := le_of_mul_le_mul_right (hs.trans hq') ha
  exact (Nat.mul_le_mul_left (n+1) (Nat.mul_le_mul_left 2 (Nat.pow_le_pow_right
    (by decide : 0 < 2) l.isLt.le))).trans (by exact_mod_cast h)

end Toda.Cluster.Shell
