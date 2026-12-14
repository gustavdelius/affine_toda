import NthIntegral
import Distinct

open Real Finset MeasureTheory
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda.NN

variable {X : Type} {N m : ℕ} {D γ : ℝ}

def outer (d : X → X → ℝ) (x : Fin N → X) (i : Fin N) (s : Finset (Fin N)) :=
  (insert 0 (s.image (fun j => d (x i) (x j)))).max' (insert_nonempty _ _)

/-- Capped m-th smallest distance. The minimum of the empty family is D. -/
def nthRadius (D : ℝ) (m : ℕ) (d : X → X → ℝ) (x : Fin N → X) (i : Fin N) :=
  (insert D (((univ.erase i).powersetCard m).image (outer d x i))).min' (insert_nonempty _ _)

theorem nth_enough (hD : 0 < D) (hm : 0 < m) (d : X → X → ℝ) (x : Fin N → X)
    (hd : ∀ i j, j ≠ i → 0 < d (x i) (x j)) (i : Fin N) :
    Enough D m d x i (nthRadius D m d x i) := by
  have hh : nthRadius D m d x i ∈
      insert D (((univ.erase i).powersetCard m).image (outer d x i)) := min'_mem _ _
  rcases mem_insert.mp hh with h|h
  · rw [h]
    exact ⟨hD,Or.inl le_rfl⟩
  obtain ⟨s,hs,he⟩ := mem_image.mp h
  obtain ⟨hs,hc⟩ := mem_powersetCard.mp hs
  have hn : i ∉ s := fun h => notMem_erase i _ (hs h)
  have hb (j : Fin N) (hj : j ∈ s) : d (x i) (x j) ≤ nthRadius D m d x i := by
    rw [← he]
    exact le_max' _ _ (mem_insert_of_mem (mem_image_of_mem (fun z => d (x i) (x z)) hj))
  obtain ⟨j,hj⟩ := card_pos.mp (show 0 < s.card by omega)
  refine ⟨(hd i j (mem_erase.mp (hs hj)).1).trans_le (hb j hj),
    Or.inr ⟨insert i s,mem_insert_self _ _,by rw [card_insert_of_notMem hn,hc]; omega,?_⟩⟩
  intro k hk hki
  exact hb k ((mem_insert.mp hk).resolve_left hki)

variable {P : ℝ} [Fact (0 < P)]

theorem cylinder_nth (L : ℝ) (hL : 0 < L) (hD : 0 < D) (hm : 0 < m)
    (hg : 0 ≤ γ) (hu : γ < 2*m/(m+1)) :
    ∃ C : ℝ≥0∞, C ≠ ⊤ ∧ ∀ N : ℕ,
      (∫⁻ x : Fin N → Point P, ∏ i, ENNReal.ofReal ((D/nthRadius D m distance x i)^γ)
        ∂area P L N) ≤ C ^ N * (N.factorial:ℝ≥0∞)^(γ/2) := by
  obtain ⟨C,hc,hh⟩ := nth_integral (flat (T := P) L) hD hm hg hu
  refine ⟨C,hc,fun N => hh N (nthRadius D m distance) ?_⟩
  filter_upwards [ae_distinct hL (Fin.elim0 : Fin 0 → Point P) (by
    intro i; exact Fin.elim0 i) N] with x hx
  exact nth_enough hD hm distance x (fun i j h => distance_pos (fun he =>
    h (Sum.inl.inj (hx (a₁ := Sum.inl j) (a₂ := Sum.inl i) he.symm))))

end Toda.NN
