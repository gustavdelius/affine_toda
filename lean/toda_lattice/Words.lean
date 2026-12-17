import Relabel
open Real Filter Topology MeasureTheory Finset Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Cylinder.Mode
open scoped ComplexConjugate RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.OS
variable {P L : ℝ} {R J : Type} [Fintype R] [Fintype J] {M N : ℕ}

/-- A finite list of vertex insertions. Support and admissibility will
be imposed on pairs, so that the kernel is defined also on the empty list. -/
structure Word (P : ℝ) (R : Type) where
  len : ℕ
  loc : Fin len → Point P
  charge : Fin len → Field R

def join {X : Type} (x : Fin M → X) (y : Fin N → X) : Fin (M+N) → X :=
  Sum.elim x y ∘ finSumFinEquiv.symm

def exchange (M N : ℕ) : Fin (M+N) ≃ Fin (N+M) :=
  (finSumFinEquiv.symm.trans (Equiv.sumComm (Fin M) (Fin N))).trans finSumFinEquiv

theorem swap_join {X : Type} (x : Fin M → X) (y : Fin N → X) (i : Fin (M+N)) :
    join y x (exchange M N i) = join x y i := by
  obtain ⟨a,rfl⟩ := (finSumFinEquiv (m := M) (n := N)).surjective i
  cases a <;> simp [join,exchange]

def positions (x y : Word P R) := join (reverseAll x.loc) y.loc

omit [Fintype R] in
theorem swap_positions (x y : Word P R) (i : Fin (x.len+y.len)) :
    positions y x (exchange x.len y.len i) = reverseAll (positions x y) i := by
  unfold positions
  rw [swap_join]
  unfold reverseAll
  obtain ⟨a,rfl⟩ := (finSumFinEquiv (m := x.len) (n := y.len)).surjective i
  cases a <;> simp [join,reverseTime]

def data (g : GasData J R 0) (x y : Word P R) : GasData J R (x.len+y.len) :=
  ⟨g.activity,g.nonneg,g.charge,join x.charge y.charge⟩

variable [Fact (0 < P)]
def correlator (L : ℝ) (g : GasData J R 0) (x y : Word P R) : ℝ :=
  Xi L (continuum (data g x y) (positions x y) (continuumGreen L)) /
    Xi L (continuum g (Fin.elim0 : Fin 0 → Point P) (continuumGreen L))

theorem correlator_symm (L : ℝ) (g : GasData J R 0) (x y : Word P R) :
    correlator L g y x = correlator L g x y := by
  have h := relabel_xi (data g x y) (data g y x)
    (reverseAll (positions x y)) (positions y x) (exchange x.len y.len)
    rfl rfl (swap_join x.charge y.charge) (swap_positions x y) L
  unfold correlator
  rw [h,xi_reflection]

end Toda.OS
