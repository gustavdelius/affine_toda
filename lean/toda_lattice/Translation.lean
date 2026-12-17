import Words
open Real Filter Topology MeasureTheory Finset Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.OS
variable {P : ℝ} {R J : Type} [Fintype R] [Fintype J] {M N : ℕ}

def move (t : AddCircle P) (x : Point P) : Point P := (t+x.1,x.2)
def shift (t : AddCircle P) (x : Fin N → Point P) := move t ∘ x
def translate (t : AddCircle P) (x : Word P R) : Word P R :=
  ⟨x.len,shift t x.loc,x.charge⟩

theorem green_translation (t : AddCircle P) (L : ℝ) (x y : Point P) :
    continuumGreen L (move t x) (move t y) = continuumGreen L x y := by
  unfold continuumGreen
  apply congrArg (fun f : ℕ → ℝ => limUnder atTop f)
  funext k
  simp [fourierPartial,fourierTerm,move,dist_add_left]

theorem joint_shift (t : AddCircle P) (x : Fin N → Point P) (v : Fin M → Point P)
    (i : Labels N M) :
    Sum.elim (shift t x) (shift t v) i = move t (Sum.elim x v i) := by
  cases i <;> rfl

variable [Fact (0 < P)]

theorem area_shift (t : AddCircle P) (L : ℝ) (N : ℕ) :
    MeasurePreserving (shift t) (area P L N) (area P L N) := by
  have h : MeasurePreserving (move t) (cylinder P L) (cylinder P L) :=
    (measurePreserving_add_left (volume : Measure (AddCircle P)) t).prod
      (MeasurePreserving.id (volume.restrict (Set.Ioo (0:ℝ) L)))
  exact measurePreserving_pi _ _ (f := fun _ => move t) (fun _ => h)

omit [Fact (0 < P)] in
theorem shift_embedding (t : AddCircle P) (N : ℕ) :
    MeasurableEmbedding (shift (N := N) t) := by
  have hm (s : AddCircle P) : Measurable (shift (N := N) s) := by
    unfold shift move Function.comp
    fun_prop
  exact (show (Fin N → Point P) ≃ᵐ (Fin N → Point P) from
    ⟨⟨shift t,shift (-t),by intro x; funext i; simp [shift,move],
     by intro x; funext i; simp [shift,move]⟩,hm _,hm _⟩).measurableEmbedding

theorem xi_translation (t : AddCircle P) (g : GasData J R M) (v : Fin M → Point P) (L : ℝ) :
    Xi L (continuum g (shift t v) (continuumGreen L)) =
    Xi L (continuum g v (continuumGreen L)) := by
  apply tsum_congr
  intro n
  unfold Toda.NN.term
  rw [← (area_shift t L n).integral_comp (shift_embedding t n)
    (continuum g (shift t v) (continuumGreen L) n)]
  simp only [continuum,joint_shift,green_translation]

omit [Fintype R] [Fact (0 < P)] in
theorem shift_positions (t : AddCircle P) (x y : Word P R) :
    shift t (positions (translate t x) y) = positions x (translate t y) := by
  funext i
  change Fin (x.len+y.len) at i
  obtain ⟨a,rfl⟩ := (finSumFinEquiv (m := x.len) (n := y.len)).surjective i
  change move t (Sum.elim (reverseAll (shift t x.loc)) y.loc (finSumFinEquiv.symm (finSumFinEquiv a))) = Sum.elim (reverseAll x.loc) (shift t y.loc) (finSumFinEquiv.symm (finSumFinEquiv a))
  rw [Equiv.symm_apply_apply]
  cases a <;> simp [move,reverseTime,reverseAll,shift]

theorem time_balance (t : AddCircle P) (L : ℝ) (g : GasData J R 0) (x y : Word P R) :
    correlator L g (translate t x) y = correlator L g x (translate t y) := by
  unfold correlator
  rw [← xi_translation t (data g (translate t x) y),shift_positions]
  rfl

end Toda.OS
