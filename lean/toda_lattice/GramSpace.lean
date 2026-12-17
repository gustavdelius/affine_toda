import GramFactor
open Real Finset
open scoped ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.OS.Gram

abbrev Space := lp (fun _ : ℕ => ℂ) 2

def signImage (K : Kernel) (x : Space) : Space := by
  refine ⟨fun l => (polarity K l:ℂ) * x l, (lp.memℓp x).mono' ?_⟩
  intro i
  unfold polarity
  split <;> simp

theorem sign_apply (K : Kernel) (x : Space) (l : ℕ) :
    signImage K x l = polarity K l * x l := rfl

theorem sign_inner (K : Kernel) (x y : Space) :
    inner ℂ (signImage K x) (signImage K y) = inner ℂ x y := by
  rw [lp.inner_eq_tsum,lp.inner_eq_tsum]
  apply tsum_congr
  intro i
  rw [sign_apply,sign_apply]
  unfold polarity
  split <;> simp

def fundamental (K : Kernel) : Space →ₗᵢ[ℂ] Space where
  toFun := signImage K
  map_add' x y := by
    apply lp.ext
    funext l
    change (polarity K l:ℂ) * (x l+y l) = polarity K l*x l + polarity K l*y l
    ring
  map_smul' c x := by
    apply lp.ext
    funext l
    change (polarity K l:ℂ) * (c*x l) = c * (polarity K l*x l)
    ring
  norm_map' x := by
    have he := sign_inner K x x
    have hh := congrArg (RCLike.re : ℂ → ℝ) he
    simp only [inner_self_eq_norm_sq] at hh
    exact (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp hh

theorem fundamental_inv (K : Kernel) : Function.Involutive (fundamental K) := by
  intro x
  apply lp.ext
  funext l
  change signImage K (signImage K x) l = x l
  rw [sign_apply,sign_apply]
  unfold polarity
  split <;> simp

variable {K : Kernel} (h : ∀ i j, K i j = K j i)

def state (h : ∀ i j, K i j = K j i) (i : ℕ) : Space := by
  refine ⟨fun l => (entry K i l:ℂ),memℓp_gen ?_⟩
  refine summable_of_ne_finset_zero (s := range (2*i+2)) fun l hl => ?_
  have he := finite_row h i (k := l) (le_of_not_gt (mt mem_range.mpr hl))
  simp [he]

theorem apply_state (i l : ℕ) : state h i l = (entry K i l:ℂ) := rfl

theorem gram (i j : ℕ) :
    inner ℂ (state h i) (fundamental K (state h j)) = (K i j : ℂ) := by
  rw [lp.inner_eq_tsum]
  have he (l : ℕ) : inner ℂ (state h i l) (fundamental K (state h j) l) =
      ((polarity K l * entry K i l * entry K j l : ℝ) : ℂ) := by
    change inner ℂ (state h i l) (signImage K (state h j) l) = _
    rw [sign_apply,apply_state,apply_state,RCLike.inner_apply,Complex.conj_ofReal]
    push_cast
    ring
  simp_rw [he]
  rw [tsum_eq_sum (s := range (2*i+2)) (fun k hk => by
    rw [finite_row h i (le_of_not_gt (mt mem_range.mpr hk)),mul_zero,zero_mul,Complex.ofReal_zero]),
    ← Complex.ofReal_sum]
  have ht := telescope K i j (2*i+2)
  rw [row_zero h,zero_add] at ht
  exact congrArg Complex.ofReal ht

end Toda.OS.Gram
