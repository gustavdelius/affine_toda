module

public import TodaMatrices.TransmitPhase

/-! The A₂ fusion product on the embedded anti-vector. -/
@[expose] public section
noncomputable section
namespace Toda.Transmit
open Complex
open scoped Real

/-- Transfer of eᵢ−eⱼ to the defect at the rightmost transmission. -/
def transfer (q : ℂ) (n : Phase) (i j : Site) :=
  if i = j then n else incoming (incoming n q i) q⁻¹ j

/-- Ordered pair of vector transmissions with the right factor passing first. -/
def pair (q Y Z : ℂ) (n : Phase) (u v a b : Site) :=
  vector Z n v b * vector Y (transfer q n v b) u a

def embedding (t : ℂ) (i a b : Site) : ℂ :=
  if a = i+1 ∧ b = i+2 then 1 else if a = i+2 ∧ b = i+1 then t else 0

def fused (q t Y Z : ℂ) (n : Phase) (i a b : Site) :=
  pair q Y Z n (i+1) (i+2) a b + t * pair q Y Z n (i+2) (i+1) a b

private theorem three : ∀ i : Fin 3, i = 0 ∨ i = 1 ∨ i = 2 := by decide

theorem embedding_left_inverse (t : ℂ) (i j : Site) :
    embedding t i (j+1) (j+2) = if i = j then 1 else 0 := by
  rcases three i with rfl | rfl | rfl <;> rcases three j with rfl | rfl | rfl <;> simp [embedding]

set_option maxHeartbeats 2000000 in
theorem fusion {t q : ℂ} (ht : t ≠ 0) (hq : q = -t^3) {n : Phase} (hn : ∀ i, n i ≠ 0)
    (h : n 0 * n 1 * n 2 = 1) (X : ℂ) (i a b : Site) :
    fused q t (t*X) (X/t) n i a b =
      ∑ j, anti X n i j * embedding t j a b := by
  have h₀ := hn 0
  have h₁ := hn 1
  have h₂ : n 2 = 1 / (n 0 * n 1) := by
    rw [eq_div_iff (mul_ne_zero h₀ h₁), mul_comm, h]
  subst q
  rcases three i with rfl | rfl | rfl <;>
    rcases three a with rfl | rfl | rfl <;> rcases three b with rfl | rfl | rfl <;>
    simp [fused, pair, vector, transfer, incoming, Fin.sum_univ_three, anti, embedding, h₂]
  all_goals field_simp
  all_goals ring

def angle (ω : ℝ) := exp (-I*π*ω/3)

theorem fusion_physical (ω : ℝ) (θ θd : ℂ) {n : Phase} (hn : ∀ i, n i ≠ 0)
    (h : n 0 * n 1 * n 2 = 1) (i a b : Site) :
    fused (-exp (-I*π*ω)) (angle ω) (spectral ω (θ-I*π/3) θd)
      (spectral ω (θ+I*π/3) θd) n i a b =
      ∑ j, anti (spectral ω θ θd) n i j * embedding (angle ω) j a b := by
  have e : -exp (-I*π*ω) = -(angle ω)^3 := by
    rw [angle, ← Complex.exp_nat_mul]
    push_cast
    congr 2
    ring
  have u : spectral ω (θ-I*π/3) θd = angle ω * spectral ω θ θd := by
    rw [spectral, spectral, angle, ← exp_add]
    congr 1
    ring
  have v : spectral ω (θ+I*π/3) θd = spectral ω θ θd / angle ω := by
    rw [spectral, spectral, angle, ← exp_sub]
    congr 1
    ring
  rw [u, v]
  exact fusion (exp_ne_zero _) e hn h _ i a b

end Toda.Transmit
