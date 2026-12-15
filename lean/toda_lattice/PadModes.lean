import FockRow
open Function Finset
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine

variable {D E I A : Type} [Zero A]

def pad (e : D ↪ E) : (D → A) ↪ (E → A) where
  toFun f := extend e f 0
  inj' := by
    intro f g h
    funext i
    simpa only [e.injective.extend_apply] using congrFun h (e i)

theorem pad_on (e : D ↪ E) (f : D → A) (i : D) : pad e f (e i) = f i :=
  e.injective.extend_apply _ _ _

theorem pad_off (e : D ↪ E) (f : D → A) {j : E} (h : j ∉ Set.range e) :
    pad e f j = 0 := extend_apply' _ _ _ h

theorem pad_twice (e : D ↪ E) (b : E ↪ I) (f : D → A) :
    pad b (pad e f) = pad (e.trans b) f := by
  funext i
  by_cases hi : i ∈ Set.range b
  · obtain ⟨j,rfl⟩ := hi
    rw [pad_on]
    by_cases hj : j ∈ Set.range e
    · obtain ⟨k,rfl⟩ := hj
      exact (pad_on e f k).trans (pad_on (e.trans b) f k).symm
    · exact (pad_off e f hj).trans (pad_off _ _ (by
        rintro ⟨k,h⟩
        exact hj ⟨k,b.injective h⟩)).symm
  · rw [pad_off b _ hi,pad_off _ _ (by rintro ⟨k,rfl⟩; exact hi ⟨e k,rfl⟩)]

theorem pad_prod [Fintype D] [Fintype E] (e : D ↪ E) (f : D → A)
    (g : E → A → ℝ) (hg : ∀ j, g j 0 = 1) :
    ∏ j, g j (pad e f j) = ∏ i, g (e i) (f i) := by
  classical
  rw [← prod_subset (subset_univ (univ.map e)) (by
    intro j _ hj
    rw [pad_off e _ (by rintro ⟨i,rfl⟩; exact hj (mem_map.mpr ⟨i,mem_univ _,rfl⟩)),hg])]
  simp only [prod_map,pad_on]

variable {W V : ℕ} {R : Type}

abbrev Labels (R : Type) := ℕ × R → ℕ

def label (W : ℕ) (R : Type) : Index W R ↪ ℕ × R :=
  ⟨fun j => (j.1.val,j.2),by
    rintro ⟨i,r⟩ ⟨j,s⟩ h
    exact Prod.ext (Fin.ext (congrArg Prod.fst h)) (congrArg (fun k : ℕ × R => k.2) h)⟩

def widen (h : W ≤ V) (R : Type) : Index W R ↪ Index V R :=
  ⟨fun j => (j.1.castLE (Nat.succ_le_succ h),j.2),by
    rintro ⟨i,r⟩ ⟨j,s⟩ h
    exact Prod.ext (Fin.ext (congrArg (fun k : Index V R => k.1.val) h)) (congrArg (fun k : Index V R => k.2) h)⟩

abbrev tag (W : ℕ) (R : Type) : (Index W R → ℕ) ↪ Labels R := pad (label W R)

theorem tag_widen (h : W ≤ V) (n : Index W R → ℕ) :
    tag V R (pad (widen h R) n) = tag W R n := by
  rw [tag,pad_twice]
  rfl

theorem value_widen [Fintype R] (h : W ≤ V) (d : Index V R → ℝ) (n : Index W R → ℕ) :
    value d (pad (widen h R) n) = value (d ∘ widen h R) n :=
  pad_prod _ _ (fun j k => d j ^ k) (by simp)

end Toda.Cylinder.Sine
