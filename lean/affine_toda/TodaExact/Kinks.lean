module

public import TodaExact.Faces
public import TodaExact.Signs
public import TodaExact.Metric

/-! Admissible A₂ kink blocks, with unshifted Dynkin labels. Braiding
unitarity is a hypothesis on the normalized scattering matrices. -/
@[expose] public section
noncomputable section
open Matrix
open scoped Real ComplexConjugate
namespace Toda.RSOS

/-- ε₁, ε₂, ε₃ have pairings with a+ρ given, up to a common
additive constant, by a₁+a₂+2, a₂+1, 0. -/
def pairing (a x y : Height) : ℕ :=
  if y.1 = x.1 + 1 then a.1 + a.2 + 2
  else if y.2 = x.2 + 1 then a.2 + 1 else 0

def channel (a b c : Height) : Option ℝ :=
  if pairing a a b = pairing a b c then none
  else some ((pairing a a b : ℝ) - pairing a b c)

def edge (bar : Bool) (a b : Height) := if bar then step b a else step a b

def Middle (p : ℕ) (A B : Bool) (a c : Height) :=
  {b : Height // allowed p b ∧ edge A a b ∧ edge B b c}

variable {p r : ℕ} {a c : Height} {A B : Bool}

instance : DecidableEq (Middle p A B a c) := Classical.typeDecidableEq _

instance : Fintype (Middle p A B a c) := by
  let f : Middle p A B a c → Fin p × Fin p := fun b =>
    have h : b.val.1 + b.val.2 + 3 ≤ p := b.property.1
    (⟨b.val.1, by omega⟩, ⟨b.val.2, by omega⟩)
  apply Fintype.ofInjective f
  intro x y h
  apply Subtype.ext
  exact Prod.ext (congrArg (fun z => z.1.val) h) (congrArg (fun z => z.2.val) h)

/-- Column b is the incoming path a → b → c. Row d is the outgoing
path a → d → c with species order reversed. -/
def scattering (p r : ℕ) (s : Height → ℂ) (σ : ℂ → ℂ) (A B : Bool)
    (a c : Height) (θ : ℂ) : Matrix (Middle p B A a c) (Middle p A B a c) ℂ :=
  Matrix.of fun d b => amplitude (π * r / p) s channel σ A B a b.val c d.val θ

variable {s : Height → ℂ} {σ τ : ℂ → ℂ}

theorem block_adjoint (hp : 4 ≤ p) (hr : Nat.Coprime r p) (hg : good p r)
    (ha : allowed p a) (hc : allowed p c) (hs : ∀ i, s i ^ 2 = (qdim p r i : ℂ))
    (A B : Bool) (θ : ℂ) (hσ : conj (σ θ) = τ (-conj θ)) :
    (scattering p r s σ A B a c θ)ᴴ = scattering p r s τ B A a c (-conj θ) := by
  apply Matrix.ext
  intro b d
  exact hermitian_analytic _ channel σ τ A B θ hσ hs (qdim_pos hp hr hg ha)
    (qdim_pos hp hr hg b.property.1) (qdim_pos hp hr hg hc) (qdim_pos hp hr hg d.property.1)

theorem kink_unitary (hp : 4 ≤ p) (hr : Nat.Coprime r p) (hg : good p r)
    (ha : allowed p a) (hc : allowed p c) (hs : ∀ i, s i ^ 2 = (qdim p r i : ℂ))
    (A B : Bool) (θ : ℝ) (hσ : conj (σ θ) = τ (-θ))
    (h₁ : scattering p r s τ B A a c (-θ) * scattering p r s σ A B a c θ = 1)
    (h₂ : scattering p r s σ A B a c θ * scattering p r s τ B A a c (-θ) = 1) :
    unitaryMap (scattering p r s σ A B a c θ) := by
  refine unitary_of_braiding ?_ h₁ h₂
  simpa using block_adjoint hp hr hg ha hc hs A B θ (τ := τ) (σ := σ) (by simpa using hσ)

/-- At every nonzero regular rapidity the same pair of endpoints works.
Weights may depend on both rapidities, independently on each side. -/
theorem kink_obstruction (hp : 4 ≤ p) (hr : Nat.Coprime r p) (hg : ¬ good p r)
    (hs : ∀ i, s i ^ 2 = (qdim p r i : ℂ)) :
    ∃ a c, allowed p a ∧ allowed p c ∧ Fintype.card (Middle p false false a c) = 2 ∧
      ∀ (θ : ℝ) (σ τ : ℂ → ℂ), θ ≠ 0 → σ θ ≠ 0 → conj (σ θ) = τ (-θ) →
      let S := scattering p r s σ false false a c θ
      let R := scattering p r s τ false false a c (-θ)
      ∀ x y : Middle p false false a c → ℝ, (∀ i, 0 < x i) → (∀ j, 0 < y j) →
        (Sᴴ * diagonal (fun j => (y j : ℂ)) ≠ diagonal (fun i => (x i : ℂ)) * R) ∧
        (S * R = 1 → Sᴴ * diagonal (fun j => (y j : ℂ)) * S ≠
          diagonal (fun i => (x i : ℂ))) := by
  obtain ⟨a, b, c, d, ⟨hne, ha, hb, hc, hd, ab, bc, ad, dc⟩, neg, paths⟩ := bad_block hp hr hg
  let i : Middle p false false a c := ⟨b, hb, ab, bc⟩
  let j : Middle p false false a c := ⟨d, hd, ad, dc⟩
  refine ⟨a, c, ha, hc, ?_, ?_⟩
  · have e : (Finset.univ : Finset (Middle p false false a c)) = {i, j} := by
      apply Finset.ext
      intro k
      rw [iff_true_intro (Finset.mem_univ k), true_iff, Finset.mem_insert, Finset.mem_singleton]
      rcases (paths k.val).mp k.property with h | h
      · exact Or.inl (Subtype.ext h)
      · exact Or.inr (Subtype.ext h)
    change (Finset.univ : Finset (Middle p false false a c)).card = 2
    rw [e, Finset.card_pair_eq_two_iff]
    exact fun h => hne (congrArg Subtype.val h)
  intro θ σ τ hθ hreg hσ S R x y hx hy
  have hγ : 0 < π * (r : ℝ) / p := by
    have rp : 0 < r := by
      by_contra! e
      obtain rfl : r = 0 := by omega
      simp at hr
      omega
    have pp : 0 < p := by omega
    positivity
  have e : conj (S j i) = -R i j ∧ S j i ≠ 0 :=
    bad_entry _ channel σ τ θ hσ hreg hγ (sin_den_ne hp hr) hθ hs neg hne
  constructor
  · intro he
    have f := congrArg (fun M : Matrix _ _ ℂ => M i j) he
    rw [Matrix.mul_diagonal, Matrix.diagonal_mul] at f
    exact no_positive_adjoint e.2 e.1 (hx i) (hy j) f
  · intro hSR
    exact metric_obstruction hSR i j e.2 e.1 x y hx hy

/-- The scalar factors cancel the common factor in a bare braiding equation. -/
theorem normalize_braiding {U V : Type*} [Fintype V] [DecidableEq U]
    {L : Matrix U V ℂ} {R : Matrix V U ℂ} {x y Δ : ℂ}
    (h : L * R = Δ • (1 : Matrix U U ℂ)) (hσ : x * y * Δ = 1) :
    (x • L) * (y • R) = 1 := by
  rw [Matrix.smul_mul, Matrix.mul_smul, h, smul_smul, smul_smul, hσ, one_smul]

theorem scattering_scale (p r : ℕ) (s : Height → ℂ) (σ : ℂ → ℂ)
    (A B : Bool) (a c : Height) (θ : ℂ) :
    scattering p r s σ A B a c θ = σ θ • scattering p r s (fun _ => 1) A B a c θ := by
  apply Matrix.ext
  intro i j
  simp [scattering, amplitude]

/-- For a family of scalar factors with the reversal law, one regular
nonzero rapidity in the 33 sector detects the complete congruence criterion. -/
theorem adjoint_iff {p' : ℕ} (hp : 4 ≤ p) (hlt : p < p') (hc : Nat.Coprime p p')
    (hs : ∀ i, s i ^ 2 = (qdim p (p'-p) i : ℂ))
    (f : Bool → Bool → ℂ → ℂ) (θ : ℝ) (hθ : θ ≠ 0)
    (hreg : f false false θ ≠ 0) (hf : ∀ A B, conj (f A B θ) = f B A (-θ)) :
    (∀ A B a c, allowed p a → allowed p c →
      (scattering p (p'-p) s (f A B) A B a c θ)ᴴ =
        scattering p (p'-p) s (f B A) B A a c (-θ)) ↔
      p' % p = 1 ∨ p' % p = p-1 := by
  rw [← (parameters hlt hc).2]
  constructor
  · intro allBlocks
    by_contra bad
    obtain ⟨a, c, ha, hca, _, h⟩ := kink_obstruction hp (parameters hlt hc).1 bad hs
    have ne := (h θ _ _ hθ hreg (hf false false) (fun _ => 1) (fun _ => 1)
      (fun _ => one_pos) (fun _ => one_pos)).1
    apply ne
    simp only [Complex.ofReal_one, diagonal_one, Matrix.mul_one, Matrix.one_mul]
    exact allBlocks false false a c ha hca
  · intro hg A B a c ha hca
    simpa using block_adjoint hp (parameters hlt hc).1 hg ha hca hs A B θ
      (τ := f B A) (σ := f A B) (by simpa using hf A B)

/-- The normalized braiding equations make unitarity equivalent to the
adjoint law and hence to the same two residues of p' modulo p. -/
theorem unitary_iff {p' : ℕ} (hp : 4 ≤ p) (hlt : p < p') (hc : Nat.Coprime p p')
    (hs : ∀ i, s i ^ 2 = (qdim p (p'-p) i : ℂ))
    (f : Bool → Bool → ℂ → ℂ) (θ : ℝ) (hθ : θ ≠ 0)
    (hreg : f false false θ ≠ 0) (hf : ∀ A B, conj (f A B θ) = f B A (-θ))
    (braid : ∀ A B a c, allowed p a → allowed p c →
      let S := scattering p (p'-p) s (f A B) A B a c θ
      let R := scattering p (p'-p) s (f B A) B A a c (-θ)
      R * S = 1 ∧ S * R = 1) :
    (∀ A B a c, allowed p a → allowed p c →
      unitaryMap (scattering p (p'-p) s (f A B) A B a c θ)) ↔
      p' % p = 1 ∨ p' % p = p-1 := by
  rw [← adjoint_iff hp hlt hc hs f θ hθ hreg hf]
  constructor
  · intro hu A B a c ha hca
    have h := (hu A B a c ha hca).1
    have e := (braid A B a c ha hca).2
    let S := scattering p (p'-p) s (f A B) A B a c θ
    let R := scattering p (p'-p) s (f B A) B A a c (-θ)
    calc
      Sᴴ = Sᴴ * (S * R) := by rw [e, Matrix.mul_one]
      _ = R := by rw [← Matrix.mul_assoc, h, Matrix.one_mul]
  · intro h A B a c ha hca
    obtain ⟨h₁, h₂⟩ := braid A B a c ha hca
    exact unitary_of_braiding (h A B a c ha hca) h₁ h₂

end Toda.RSOS
