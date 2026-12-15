module

public import TodaProof.Regularity
public import TodaProof.ClassSpan
public import TodaProof.Contraction

/-! The H² graph on L² equivalence classes and its generalized nullspace. -/
@[expose] public section
noncomputable section
namespace Toda.WeakDomain
open Filter MeasureTheory Toda.Domain Toda.Spectrum Toda.Control Submodule

abbrev State (ι : Type*) := ι → Lp ℂ 2 (volume : Measure ℝ)

variable {ι : Type*} [Fintype ι] {V : ℝ → ι → ι → ℂ} {z : ℂ}

/-- The graph of the shifted Schrödinger operator. Derivatives are weak
and the equation itself is imposed only almost everywhere. -/
def Graph (V : ℝ → ι → ι → ℂ) (z : ℂ) (u r : State ι) : Prop :=
  ∃ f g h : FieldVec ι, (∀ i, H2 (f i) (g i) (h i)) ∧
    (∀ i, u i =ᵐ[volume] f i) ∧
    ∀ i, ∀ᵐ x, h i x = applyV V f i x - z * f i x - r i x

def tower (V : ℝ → ι → ι → ℂ) (z : ℂ) : ℕ → State ι → Prop
  | 0, u => u = 0
  | n+1, u => ∃ v, Graph V z u v ∧ tower V z n v

def rootSpace (V : ℝ → ι → ι → ℂ) (z : ℂ) : Set (State ι) :=
  {u | ∃ n, tower V z n u}

omit [Fintype ι] in
theorem represents (f : admissible ι) (i : ι) : toClasses f i =ᵐ[volume] f.val i :=
  (f.property.2 i).coeFn_toLp

theorem realized (pot : Potential V) {u : State ι} (r : admissible ι)
    (a : Graph V z u (toClasses r)) :
    ∃ f : admissible ι, toClasses f = u ∧ op V z f.val = r.val := by
  obtain ⟨f,g,h,d,hf,e⟩ := a
  have t (i) : ∀ᵐ x, h i x = applyV V f i x - z * f i x - r.val i x := by
    filter_upwards [e i, represents r i] with x hx hr
    rw [hx, hr]
  obtain ⟨v,hv,con,eq⟩ := upgrade pot d (fun i => (r.property.1 i).1.continuous) t
  refine ⟨⟨v,hv⟩, ?_,eq⟩
  funext i
  exact Lp.ext ((represents ⟨v,hv⟩ i).trans ((hf i).trans (con i)).symm)

theorem included (pot : Potential V) (f r : admissible ι) (eq : op V z f.val = r.val) :
    Graph V z (toClasses f) (toClasses r) := by
  have d := graph_domain pot z (f := f.val) (fun i => (f.property.1 i).1)
    (fun i => (f.property.1 i).2.1) (fun i => (f.property.1 i).2.2)
    f.property.2 (eq.symm ▸ (show L2 r.val from r.property.2))
  refine ⟨f.val,_,_,d,represents f,fun i => ?_⟩
  filter_upwards [represents r i] with x hx
  rw [hx, ← eq, op, sub_sub_cancel]

theorem equivalence (pot : Potential V) : rootSpace V z = represented V z := by
  ext u
  constructor
  · rintro ⟨n,h⟩
    induction n generalizing u with
    | zero =>
      change u = 0 at h
      subst u
      refine ⟨0, ⟨?_, 0, rfl⟩, map_zero _⟩
      intro j
      have e : op V z 0 = 0 := by
        funext i x
        simp [op, applyV]
      change (op V z)^[j] 0 ∈ admissible ι
      rw [Function.iterate_fixed e]
      exact zero_mem _
    | succ n ih =>
      obtain ⟨v,hg,hv⟩ := h
      obtain ⟨r,⟨adm,m,zero⟩,rfl⟩ := ih v hv
      obtain ⟨f,hu,ef⟩ := realized pot r hg
      refine ⟨f,⟨?_,m+1,?_⟩,hu⟩
      · rintro (_|j)
        · exact f.property
        · rw [Function.iterate_succ_apply, ef]
          exact adm j
      · rw [Function.iterate_succ_apply, ef, zero]
  · rintro ⟨f,⟨adm,n,zero⟩,rfl⟩
    refine ⟨n, ?_⟩
    induction n generalizing f with
    | zero =>
      have e : f = 0 := Subtype.ext zero
      rw [e]
      exact map_zero _
    | succ n ih =>
      let r : admissible ι := ⟨op V z f.val, adm 1⟩
      exact ⟨toClasses r,included pot f r rfl,ih r (fun j => adm (j+1)) zero⟩

theorem jordan_chains {k : ι → ℂ} {p : Closed k → ℕ} {q : Closed k → ι → ℝ → Taylor}
    (pot : Potential V) (a : Exponential V z k) (hk : ∀ i, 0 ≤ (k i).re)
    (d : Channels V z p q) :
    rootSpace V z = (span ℂ (Set.range (classVector d)) : Set _) ∧
    LinearIndependent ℂ (classVector d) ∧
    Module.finrank ℂ (span ℂ (Set.range (classVector d))) = ∑ c, p c := by
  rw [equivalence pot]
  exact class_basis d (incoming_bound pot a hk)

end Toda.WeakDomain
