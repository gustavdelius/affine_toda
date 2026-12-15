module

public import TodaMatrices.Intertwine

/-! A finite Sweedler expansion on each generator suffices, including for
bilateral defect modules. Both entries of every summand are in J. -/
@[expose] public section
noncomputable section
open TensorProduct
namespace Toda.Symmetry
variable {K J : Type} [Field K] {n : ℕ} (δ : J → Fin n → J × J)

def pair (X Y : Site K J) : Site K J where
  V := X.V ⊗[K] Y.V
  act j := ∑ i, TensorProduct.map (X.act (δ j i).1) (Y.act (δ j i).2)

theorem tensor_inter {X Y X' Y' : Site K J} {f : Arrow X X'} {g : Arrow Y Y'}
    (hf : Inter X X' f) (hg : Inter Y Y' g) :
    Inter (pair δ X Y) (pair δ X' Y') (TensorProduct.map f g) := by
  intro j x
  have e : (TensorProduct.map f g).comp
      (∑ i, TensorProduct.map (X.act (δ j i).1) (Y.act (δ j i).2)) =
      (∑ i, TensorProduct.map (X'.act (δ j i).1) (Y'.act (δ j i).2)).comp
        (TensorProduct.map f g) := by
    apply LinearMap.ext
    intro v
    simp only [LinearMap.comp_apply, LinearMap.sum_apply, map_sum]
    apply Finset.sum_congr rfl
    intro i _
    have a : f.comp (X.act (δ j i).1) = (X'.act (δ j i).1).comp f :=
      LinearMap.ext (hf _)
    have b : g.comp (Y.act (δ j i).2) = (Y'.act (δ j i).2).comp g :=
      LinearMap.ext (hg _)
    rw [TensorProduct.map_map, TensorProduct.map_map, a, b]
  exact DFunLike.congr_fun e x

abbrev tri (X Y Z : Site K J) := pair δ (pair δ X Y) Z

def reassoc (X Y Z : Site K J) :
    Arrow (tri δ X Y Z) (pair δ X (pair δ Y Z)) :=
  (TensorProduct.assoc K X.V Y.V Z.V).toLinearMap

def unassoc (X Y Z : Site K J) :
    Arrow (pair δ X (pair δ Y Z)) (tri δ X Y Z) :=
  (TensorProduct.assoc K X.V Y.V Z.V).symm.toLinearMap

/-- Coassociativity written on the modules, without identifying differently
parenthesized tensor products by definitional equality. -/
def Coassoc (K : Type) [Field K] :=
  ∀ X Y Z : Site K J, Inter (tri δ X Y Z) (pair δ X (pair δ Y Z)) (reassoc δ X Y Z)

theorem unassoc_inter (h : Coassoc δ K) (X Y Z : Site K J) :
    Inter (pair δ X (pair δ Y Z)) (tri δ X Y Z) (unassoc δ X Y Z) := by
  apply inverse_inter (h X Y Z)
  exact ⟨fun x => (TensorProduct.assoc K X.V Y.V Z.V).symm_apply_apply x,
    fun x => (TensorProduct.assoc K X.V Y.V Z.V).apply_symm_apply x⟩

abbrev Exchange (X Y : Site K J) := Arrow (pair δ X Y) (pair δ Y X)

def firstTwo (X Y Z : Site K J) (r : Exchange δ X Y) :
    Arrow (tri δ X Y Z) (tri δ Y X Z) :=
  TensorProduct.map r LinearMap.id

def lastTwo (X Y Z : Site K J) (r : Exchange δ Y Z) :
    Arrow (tri δ X Y Z) (tri δ X Z Y) :=
  (unassoc δ X Z Y).comp ((TensorProduct.map (LinearMap.id : Arrow X X) r).comp
    (reassoc δ X Y Z))

theorem first_inter (X Y Z : Site K J) {r : Exchange δ X Y}
    (hr : Inter (pair δ X Y) (pair δ Y X) r) :
    Inter (tri δ X Y Z) (tri δ Y X Z) (firstTwo δ X Y Z r) :=
  tensor_inter δ hr (identity_inter Z)

theorem last_two_inter (h : Coassoc δ K) (X Y Z : Site K J) {r : Exchange δ Y Z}
    (hr : Inter (pair δ Y Z) (pair δ Z Y) r) :
    Inter (tri δ X Y Z) (tri δ X Z Y) (lastTwo δ X Y Z r) :=
  chain (chain (h X Y Z) (tensor_inter δ (identity_inter X) hr)) (unassoc_inter δ h X Z Y)

/-- thm-t-triangle. D is the defect, X,Y the incoming particles. -/
theorem triangle (h : Coassoc δ K) (X Y D : Site K J)
    (r : Exchange δ X Y) (tx : Exchange δ X D) (ty : Exchange δ Y D)
    (hr : Inter (pair δ X Y) (pair δ Y X) r)
    (hx : Inter (pair δ X D) (pair δ D X) tx)
    (hy : Inter (pair δ Y D) (pair δ D Y) ty)
    (hd : Module.finrank K (homSpace (tri δ X Y D) (tri δ D Y X)) = 1) :
    let L := (lastTwo δ D X Y r).comp ((firstTwo δ X D Y tx).comp (lastTwo δ X Y D ty))
    let R := (firstTwo δ Y D X ty).comp ((lastTwo δ Y X D tx).comp (firstTwo δ X Y D r))
    ∀ ev : Arrow (tri δ X Y D) (tri δ D Y X) →ₗ[K] K, ev L = ev R → ev R ≠ 0 → L = R := by
  intro L R ev e ne
  have hL : Inter (tri δ X Y D) (tri δ D Y X) L :=
    chain (chain (last_two_inter δ h X Y D hy) (first_inter δ X D Y hx))
      (last_two_inter δ h D X Y hr)
  have hR : Inter (tri δ X Y D) (tri δ D Y X) R :=
    chain (chain (first_inter δ X Y D hr) (last_two_inter δ h Y X D hx))
      (first_inter δ Y D X hy)
  exact one_dimensional _ hd hL hR ev e ne

end Toda.Symmetry
