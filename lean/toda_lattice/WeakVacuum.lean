import RefiningRows
open Filter Topology MeasureTheory Toda.NN Toda.Cylinder Toda.Transfer
set_option autoImplicit false
noncomputable section
namespace Toda.OS.Refinement
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L : ℝ} {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]
  {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  (b : Refinement L R H) (g : GasData J R 0)
  {U : ℝ → H →L[ℂ] H} {S : H →L[ℂ] H}

def freeCompact :=
  FreeCompact b.e (fun i => reference (b.m i) R) (fun i => dt (b.T i))

def elements (U : ℝ → H →L[ℂ] H) :=
  ∀ (f k : ℕ → ℕ) (t : ℝ), Tendsto f atTop atTop → (∀ j, 0 < k j) → 0 < t →
    Tendsto (fun j => (k j:ℝ) * dt (b.T (f j))) atTop (𝓝 t) →
    ∀ x y, Tendsto (fun j => inner ℂ y ((b.step g (f j)^k j) x)) atTop (𝓝 (inner ℂ y (U t x)))

theorem balance (hs : ∀ x y, inner ℂ x (S y) = inner ℂ (S x) y)
    (hp : ∀ i, (b.cut g i).compatible S) (i k : ℕ) (x y : H) :
    inner ℂ ((b.step g i^k) x) (S y) = inner ℂ x (S ((b.step g i^k) y)) := by
  have hb (u v : H) : inner ℂ (b.step g i u) (S v) = inner ℂ u (S (b.step g i v)) := by
    rw [step_eq]; exact (b.cut g i).block_balance S hs (hp i) _ _
  induction k generalizing y with
  | zero => simp
  | succ k ih =>
    calc
      _ = inner ℂ (b.step g i ((b.step g i^k) x)) (S y) := by rw [pow_succ']; rfl
      _ = inner ℂ x (S ((b.step g i^k) (b.step g i y))) := (hb _ _).trans (ih _)
      _ = _ := by rw [pow_succ]; rfl

variable [CompleteSpace H]
set_option maxHeartbeats 800000 in
theorem positive_times (hq : ∀ j, ‖g.charge j‖^2 < 4*Real.pi)
    (hs : ∀ x y, inner ℂ x (S y) = inner ℂ (S x) y) (hi : Function.Involutive S)
    (hp : ∀ i, (b.cut g i).compatible S)
    (hf : b.freeCompact) (hw : b.elements g U) : PositiveTimes (b.step g) b.T U := by
  intro f k t hfil hk ht hl
  have hc : Collective (fun j => b.step g (f j)^k j) := by
    have he : (fun j => b.step g (f j)^k j) =
        liftSteps (fun j => b.e (f j)) (fun j => b.p (f j))
          (fun j => normalizedStep (b.m (f j)) g) k := by
      funext j
      exact lifted_power (b.left (f j)) _ (hk j)
    rw [he]
    refine wick_collective (W := b.W ∘ f) (T := b.T ∘ f)
      (fun j => dt_pos (b.T (f j))) (fun j => b.period (f j)) (fun j => b.space (f j))
      (b.small.comp hfil) b.length g hq (fun j => b.he (f j)) (fun j => b.hp (f j)) ?_ hk ht hl
    intro s M h₁ h₂
    obtain ⟨K,hK,h⟩ := hf s M h₁ h₂
    exact ⟨K,hK,hfil.eventually h⟩
  exact hc.norm_limit hi (fun j => b.balance g hs hp (f j) (k j)) (hw f k t hfil hk ht hl)

theorem weak_vacuum [Nontrivial H] (hq : ∀ j, ‖g.charge j‖^2 < 4*Real.pi)
    (hs : ∀ x y, inner ℂ x (S y) = inner ℂ (S x) y) (hi : Function.Involutive S)
    (hp : ∀ i, (b.cut g i).compatible S)
    (hz : FreeZero b.base b.T) (hf : b.freeCompact) (h0 : U 0 = 1) (hw : b.elements g U) :
    Evolution U ∧ Reflects U S ∧
    ∃ (E₀ : ℝ) (v : H), ‖v‖ = 1 ∧
      Tendsto (fun i => -((b.T i:ℝ)+1) * Real.log (scaledRadius (b.m i) g)) atTop (𝓝 E₀) ∧
      (v,(E₀:ℂ) • v) ∈ (hamiltonian U).graph ∧
      ∀ (E : ℂ) (x : H), x ≠ 0 → (x,E • x) ∈ (hamiltonian U).graph → E₀ ≤ E.re := by
  have h := b.positive_times g hq hs hi hp hf hw
  have hu := h.grid b.grow (b.transfer_zero g hq hz) h0
  have hb (i : ℕ) (x y : H) : inner ℂ (b.step g i x) (S y) = inner ℂ x (S (b.step g i y)) := by
    rw [step_eq]; exact (b.cut g i).block_balance S hs (hp i) x y
  have hc (i) : IsCompactOperator (b.step g i) := by
    rw [step_eq]; exact (b.cut g i).spectral_data.1
  have hd (i) : Leading (b.step g i) (b.cut g i).radius := by
    rw [step_eq]
    obtain ⟨hk,hr,he⟩ := (b.cut g i).spectral_data
    exact ⟨hr,(hk.hasEigenvalue_iff_mem_spectrum (Complex.ofReal_ne_zero.mpr hr.ne')).mpr he,
      (b.cut g i).block_max⟩
  refine ⟨hu.evolution,hu.reflects hb,?_⟩
  simpa only [radius_eq] using hu.relative_vacuum hc hd (b.survive g hz) h.one

end Toda.OS.Refinement
