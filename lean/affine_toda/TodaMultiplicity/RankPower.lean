module

public import TodaGeneration.GenMap
public import TodaResolvent.RieszContour
public import TauCeti.LinearAlgebra.LinearPMap.DomainPow

/-! Generalized eigenspaces of an unbounded operator. We use the kernels
of its shifted powers on their natural domains, without any extension of
the operator to vectors outside its domain. -/
@[expose] public section
noncomputable section
namespace Toda.Mult
open Toda.Generation (Realizes)

variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E]
  {A B : E →ₗ.[ℂ] E} {z : ℂ} {x : E} {H : E → E → Prop}

/-- The shifted physical operator when A generates the heat semigroup. -/
def shift (A : E →ₗ.[ℂ] E) (z : ℂ) : E →ₗ.[ℂ] E :=
  ((-z) • (LinearMap.id : E →ₗ[ℂ] E)) +ᵥ (-A)

def kerPower (B : E →ₗ.[ℂ] E) : ℕ → Submodule ℂ E
  | 0 => ⊥
  | n+1 => Submodule.map B.domain.subtype ((kerPower B n).comap B.toFun)

theorem kerPower_succ (n : ℕ) : x ∈ kerPower B (n+1) ↔
    ∃ hx : x ∈ B.domain, B ⟨x,hx⟩ ∈ kerPower B n := by
  rw [kerPower]
  constructor
  · rintro ⟨y,hy,rfl⟩
    exact ⟨y.2,hy⟩
  · rintro ⟨hx,h⟩
    exact ⟨⟨x,hx⟩,h,rfl⟩

theorem kerPower_mono (B : E →ₗ.[ℂ] E) : Monotone (kerPower B) := by
  apply monotone_nat_of_le_succ
  intro n
  induction n with
  | zero => exact bot_le
  | succ n ih =>
    intro x hx
    obtain ⟨d,k⟩ := (kerPower_succ n).mp hx
    exact (kerPower_succ (n+1)).mpr ⟨d,ih k⟩

/-- Iteration of B on the domain furnished by Tau Ceti. -/
def powerValue (B : E →ₗ.[ℂ] E) : (n : ℕ) → B.domainPow n → E
  | 0, x => x.val
  | n+1, x => powerValue B n ⟨_, LinearPMap.apply_mem_domainPow x.property⟩

theorem mem_kerPower (n : ℕ) : x ∈ kerPower B n ↔
    ∃ h : x ∈ B.domainPow n, powerValue B n ⟨x,h⟩ = 0 := by
  induction n generalizing x with
  | zero => simp [kerPower,powerValue]
  | succ n ih =>
    rw [kerPower_succ]
    constructor
    · rintro ⟨hx,k⟩
      obtain ⟨d,e⟩ := ih.mp k
      exact ⟨LinearPMap.mem_domainPow_succ.mpr ⟨hx,d⟩,e⟩
    · rintro ⟨hx,e⟩
      exact ⟨B.domainPow_succ_le_domain n hx,
        ih.mpr ⟨LinearPMap.apply_mem_domainPow hx,e⟩⟩

/-- Generalized eigenspace of the physical operator -A at z. -/
def rootSpace (A : E →ₗ.[ℂ] E) (z : ℂ) : Submodule ℂ E :=
  ⨆ n, kerPower (shift A z) n

theorem shift_graph (q : Realizes H A) (x y : E) :
    H x (y + z • x) ↔ ∃ hx : x ∈ (shift A z).domain, shift A z ⟨x,hx⟩ = y := by
  rw [q]
  change (∃ hx : x ∈ A.domain, A ⟨x,hx⟩ = -(y + z • x)) ↔
    ∃ hx : x ∈ A.domain, (-z) • x + -A ⟨x,hx⟩ = y
  apply exists_congr
  intro hx
  rw [neg_smul]
  constructor
  · intro h
    rw [h]
    abel
  · intro h
    rw [← h]
    abel

theorem tower_iff (q : Realizes H A) (n : ℕ) :
    x ∈ kerPower (shift A z) n ↔ Riesz.tower (fun u v => H u (v + z • u)) n x := by
  induction n generalizing x with
  | zero => simp [kerPower,Riesz.tower]
  | succ n ih =>
    rw [kerPower_succ,Riesz.tower]
    constructor
    · rintro ⟨hx,k⟩
      exact ⟨_,(shift_graph q _ _).mpr ⟨hx,rfl⟩,ih.mp k⟩
    · rintro ⟨y,g,k⟩
      obtain ⟨hx,rfl⟩ := (shift_graph q _ _).mp g
      exact ⟨hx,ih.mpr k⟩

theorem mem_rootSpace (q : Realizes H A) :
    x ∈ rootSpace A z ↔ ∃ n, Riesz.tower (fun u v => H u (v + z • u)) n x := by
  rw [rootSpace,Submodule.mem_iSup_of_directed _ (kerPower_mono _).directed_le]
  exact exists_congr fun n => tower_iff q n

end Toda.Mult
