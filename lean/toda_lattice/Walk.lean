import LatticeNewton

/-! Identification of the Dirichlet solution with the finite first-step
equations for the killed simple walk. -/
open Matrix Finset Toda.Newton
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder

variable {T W : ℕ}

def leftValue (f : Site T W → ℝ) (t : Time T) (i : Fin (W+1)) :=
  Fin.cases (motive := fun _ => ℝ) 0 (fun j => f (t,j.castSucc)) i

def rightValue (f : Site T W → ℝ) (t : Time T) (i : Fin (W+1)) :=
  Fin.lastCases (motive := fun _ => ℝ) 0 (fun j => f (t,j.succ)) i

theorem temporal_sum (f : Site T W → ℝ) (t : Time T) (i : Fin (W+1)) :
    ∑ e : Site T W, gradient T W (.inl e) (t,i) * (gradient T W *ᵥ f) (.inl e) =
    (f (t,i) - f (t-1,i)) - (f (t+1,i) - f (t,i)) := by
  have he (e : Site T W) : gradient T W (.inl e) (t,i) =
      (if e = (t-1,i) then 1 else 0) - (if e = (t,i) then 1 else 0) := by
    rcases e with ⟨u,j⟩
    simp [gradient, Pi.single_apply, Prod.mk.injEq, eq_sub_iff_add_eq, eq_comm]
  simp_rw [he, sub_mul, ite_mul, one_mul, zero_mul, sum_sub_distrib]
  simp [temporal]

theorem spatial_sum (f : Site T W → ℝ) (t : Time T) (i : Fin (W+1)) :
    (∑ e : Site T W, gradient T W (.inr (.inl e)) (t,i) *
      (gradient T W *ᵥ f) (.inr (.inl e))) +
    (∑ u, gradient T W (.inr (.inr u)) (t,i) * (gradient T W *ᵥ f) (.inr (.inr u))) =
      (f (t,i) - leftValue f t i) + (f (t,i) - rightValue f t i) := by
  let g := gradient T W *ᵥ f
  have he (e : Site T W) : gradient T W (.inr (.inl e)) (t,i) =
      (if e = (t,i) then 1 else 0) - (if e = (t,i+1) ∧ i ≠ Fin.last W then 1 else 0) := by
    rcases e with ⟨u,j⟩
    cases j using Fin.cases with
    | zero =>
      cases i using Fin.lastCases <;> simp [gradient, Pi.single_apply, eq_comm]
    | succ j =>
      cases i using Fin.lastCases <;> simp [gradient, Pi.single_apply, eq_comm]
  have hi : g (.inr (.inl (t,i))) = f (t,i) - leftValue f t i := by
    cases i using Fin.cases <;> simp [g, left_wall, spatial, leftValue]
  have hr (u : Time T) : gradient T W (.inr (.inr u)) (t,i) =
      if u = t ∧ i = Fin.last W then 1 else 0 := by
    simp [gradient, Pi.single_apply, eq_comm]
  simp_rw [he, hr, sub_mul, ite_mul, one_mul, zero_mul, sum_sub_distrib]
  unfold g at hi
  rw [Finset.sum_ite_eq' _ (t,i), ite_eq_left (mem_univ _), hi]
  cases i using Fin.lastCases with
  | last => simp [right_wall, rightValue]
  | cast j => simp [spatial, rightValue]; ring

theorem laplacian_at (f : Site T W → ℝ) (t : Time T) (i : Fin (W+1)) :
    (laplacian T W *ᵥ f) (t,i) = 4 * f (t,i) -
      (f (t+1,i) + f (t-1,i) + leftValue f t i + rightValue f t i) := by
  rw [laplacian, ← mulVec_mulVec]
  change (∑ e, gradient T W e (t,i) * (gradient T W *ᵥ f) e) = _
  rw [Fintype.sum_sum_type, Fintype.sum_sum_type, temporal_sum, spatial_sum]
  ring


open Filter Topology

/-- One recursion step for first exit at y. Outside B the walk has
already stopped. In B it picks one of four directions uniformly. -/
def step (B : Finset (Site T W)) (y : Site T W) (f : Site T W → ℝ) (s : Site T W) :=
  if s ∈ B then
    (f (s.1+1,s.2) + f (s.1-1,s.2) + leftValue f s.1 s.2 + rightValue f s.1 s.2) / 4
  else if s = y then 1 else 0

theorem step_mono (B : Finset (Site T W)) (y : Site T W) : Monotone (step B y) := by
  intro f g h s
  unfold step
  split
  · have hl : leftValue f s.1 s.2 ≤ leftValue g s.1 s.2 := by
      cases s.2 using Fin.cases <;> simp [leftValue, h _]
    have hr : rightValue f s.1 s.2 ≤ rightValue g s.1 s.2 := by
      cases s.2 using Fin.lastCases <;> simp [rightValue, h _]
    exact div_le_div_of_nonneg_right (add_le_add (add_le_add (add_le_add (h _) (h _)) hl) hr)
      (by norm_num)
  · exact le_rfl

theorem step_continuous (B : Finset (Site T W)) (y : Site T W) :
    Continuous (step B y) := by
  apply continuous_pi
  rintro ⟨t,i⟩
  have hl : Continuous (fun f : Site T W → ℝ => leftValue f t i) := by
    cases i using Fin.cases <;> simp [leftValue] <;> fun_prop
  have hr : Continuous (fun f : Site T W → ℝ => rightValue f t i) := by
    cases i using Fin.lastCases <;> simp [rightValue] <;> fun_prop
  by_cases hi : (t,i) ∈ B
  · simp only [step, hi, ite_true]
    exact (((continuous_apply (t+1,i)).add (continuous_apply (t-1,i))).add hl |>.add hr).div_const 4
  · simp only [step, hi, ite_false]
    exact continuous_const

theorem step_iff (B : Finset (Site T W)) (y : Site T W) (f : Site T W → ℝ) :
    step B y f = f ↔ system (laplacian T W) B *ᵥ f =
        system (laplacian T W) B *ᵥ (fun s => mu (laplacian T W) B s y) := by
  rw [funext_iff, funext_iff]
  apply forall_congr'
  rintro ⟨t,i⟩
  rw [system_apply, exit_eq (network _ _), laplacian_at]
  simp only [step]
  split <;> constructor <;> intro h <;> linarith

theorem exit_fixed (B : Finset (Site T W)) (y : Site T W) :
    step B y (fun s => mu (laplacian T W) B s y) =
      (fun s => mu (laplacian T W) B s y) := (step_iff _ _ _).mpr rfl

/-- Exit at y in strictly fewer than n steps. Zero steps of recursion
leave no opportunity to exit. A starting point outside B exits at time 0. -/
def byTime (B : Finset (Site T W)) (y : Site T W) : ℕ → Site T W → ℝ
  | 0 => 0
  | n+1 => step B y (byTime B y n)

theorem limit_exit (B : Finset (Site T W)) (y : Site T W) :
    Tendsto (byTime B y) atTop (𝓝 (fun s => mu (laplacian T W) B s y)) := by
  have hm : Monotone (byTime B y) := by
    apply monotone_nat_of_le_succ
    intro n
    induction n with
    | zero =>
      intro s
      simp only [byTime, Pi.zero_apply, step]
      have hl : leftValue (0 : Site T W → ℝ) s.1 s.2 = 0 := by
        cases s.2 using Fin.cases <;> simp [leftValue]
      have hr : rightValue (0 : Site T W → ℝ) s.1 s.2 = 0 := by
        cases s.2 using Fin.lastCases <;> simp [rightValue]
      rw [hl,hr]
      split_ifs <;> norm_num
    | succ n ih => exact step_mono B y ih
  have hb : BddAbove (Set.range (byTime B y)) := by
    refine ⟨fun s => mu (laplacian T W) B s y, ?_⟩
    rintro _ ⟨n,rfl⟩
    induction n with
    | zero => exact fun s => exit_nonneg (network _ _) _ _ _
    | succ n ih => exact (step_mono B y ih).trans_eq (exit_fixed B y)
  let f := ⨆ n, byTime B y n
  have ht : Tendsto (byTime B y) atTop (𝓝 f) := tendsto_atTop_ciSup hm hb
  have hs : step B y f = f := tendsto_nhds_unique ((step_continuous B y).continuousAt.tendsto.comp ht)
    (ht.comp (tendsto_add_atTop_nat 1))
  have he := (step_iff B y f).mp hs
  have hf : f = fun s => mu (laplacian T W) B s y :=
    le_antisymm (system_mono (network T W) B he.le) (system_mono (network T W) B he.ge)
  rwa [hf] at ht

end Toda.Cylinder
