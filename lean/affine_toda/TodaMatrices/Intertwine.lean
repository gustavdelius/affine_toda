module

public import TodaMatrices.Coideal

/-! Pointwise intertwining at fixed generic parameters. The spaces can
be infinite-dimensional. Only the space of intertwiners has a rank
hypothesis in the triangle argument. -/
@[expose] public section
noncomputable section
namespace Toda.Symmetry
open TensorProduct

structure Site (K : Type) [Field K] (J : Type) where
  V : Type
  [group : AddCommGroup V]
  [moduleV : Module K V]
  act : J → V →ₗ[K] V

attribute [instance] Site.group Site.moduleV
variable {K J : Type} [Field K]

abbrev Arrow (X Y : Site K J) := X.V →ₗ[K] Y.V

def Inter (X Y : Site K J) (f : Arrow X Y) : Prop :=
  ∀ j x, f (X.act j x) = Y.act j (f x)

def homSpace (X Y : Site K J) : Submodule K (Arrow X Y) where
  carrier := {f | Inter X Y f}
  add_mem' := by
    intro f g hf hg j x
    simp only [LinearMap.add_apply, hf j x, hg j x, map_add]
  zero_mem' := by intro j x; simp
  smul_mem' := by
    intro c f hf j x
    simp only [LinearMap.smul_apply, hf j x, map_smul]

variable {X Y Z : Site K J} {f : Arrow X Y} {g : Arrow Y Z}

theorem identity_inter (U : Site K J) : Inter U U LinearMap.id := fun _ _ => rfl

theorem chain (hf : Inter X Y f) (hg : Inter Y Z g) : Inter X Z (g.comp f) := by
  intro j x
  simp only [LinearMap.comp_apply, hf j x, hg j (f x)]

/-- An explicit inverse of a composite suffices. -/
def Inverse (X Y : Site K J) (f : Arrow X Y) (u : Arrow Y X) : Prop :=
  (∀ x, u (f x) = x) ∧ ∀ y, f (u y) = y

theorem inverse_inter (hf : Inter X Y f) {u : Arrow Y X} (hi : Inverse X Y f u) :
    Inter Y X u := by
  intro j y
  calc
    _ = u (Y.act j (f (u y))) := by rw [hi.2]
    _ = _ := by rw [← hf, hi.1]

def scalarEnd (X : Site K J) : Prop :=
  ∀ w : Arrow X X, Inter X X w → ∃ c : K, ∀ x, w x = c • x

theorem proportional {L R : Arrow X Y} {u : Arrow Y X} (hL : Inter X Y L)
    (hR : Inter X Y R) (hr : Inverse X Y R u) (schur : scalarEnd X) :
    ∃ c : K, L = c • R := by
  obtain ⟨c, e⟩ := schur _ (chain hL (inverse_inter hR hr))
  refine ⟨c, ?_⟩
  apply LinearMap.ext
  intro x
  have h := congrArg R (e x)
  simpa only [LinearMap.comp_apply, hr.2, map_smul, LinearMap.smul_apply] using h

theorem normalized {L R : Arrow X Y} (h : ∃ c : K, L = c • R)
    (ev : Arrow X Y →ₗ[K] K) (e : ev L = ev R) (ne : ev R ≠ 0) : L = R := by
  obtain ⟨c, rfl⟩ := h
  rw [map_smul, smul_eq_mul] at e
  rw [mul_right_cancel₀ ne (e.trans (one_mul _).symm), one_smul]

structure Bulk (K : Type) [Field K] (J : Type) where
  b : Site K J
  u : J → b.V →ₗ[K] b.V
  k : J → b.V →ₗ[K] b.V

/-- Generator action Δ(bⱼ) = uⱼ ⊗ 1 + kⱼ ⊗ bⱼ. -/
def boundaryPair (P Q : Bulk K J) : Site K J where
  V := P.b.V ⊗[K] Q.b.V
  act j := TensorProduct.map (P.u j) LinearMap.id + TensorProduct.map (P.k j) (Q.b.act j)

def last (P : Bulk K J) {Q R : Bulk K J} (t : Arrow Q.b R.b) :
    Arrow (boundaryPair P Q) (boundaryPair P R) := TensorProduct.map LinearMap.id t

theorem last_inter (P : Bulk K J) {Q R : Bulk K J} {t : Arrow Q.b R.b}
    (h : Inter Q.b R.b t) :
    Inter (boundaryPair P Q) (boundaryPair P R) (last P (Q := Q) (R := R) t) := by
  intro j x
  have et : t.comp (Q.b.act j) = (R.b.act j).comp t := LinearMap.ext (h j)
  have e : (TensorProduct.map (LinearMap.id : P.b.V →ₗ[K] P.b.V) t).comp
      (TensorProduct.map (P.u j) LinearMap.id + TensorProduct.map (P.k j) (Q.b.act j)) =
      (TensorProduct.map (P.u j) LinearMap.id + TensorProduct.map (P.k j) (R.b.act j)).comp
        (TensorProduct.map LinearMap.id t) := by
    simp only [LinearMap.comp_add, LinearMap.add_comp, ← TensorProduct.map_comp,
      LinearMap.id_comp, LinearMap.comp_id, et]
  exact DFunLike.congr_fun e x

/-- The four bulk exchanges are restricted to the coideal. X' and Y'
are the reflected multiplets at inverse spectral parameters. -/
theorem reflection (X Y X' Y' : Bulk K J)
    (kx : Arrow X.b X'.b) (ky : Arrow Y.b Y'.b)
    (hx : Inter X.b X'.b kx) (hy : Inter Y.b Y'.b ky)
    (r : Arrow (boundaryPair X Y) (boundaryPair Y X))
    (s : Arrow (boundaryPair X Y') (boundaryPair Y' X))
    (t : Arrow (boundaryPair Y X') (boundaryPair X' Y))
    (v : Arrow (boundaryPair Y' X') (boundaryPair X' Y'))
    (hr : Inter (boundaryPair X Y) (boundaryPair Y X) r)
    (hs : Inter (boundaryPair X Y') (boundaryPair Y' X) s)
    (ht : Inter (boundaryPair Y X') (boundaryPair X' Y) t)
    (hv : Inter (boundaryPair Y' X') (boundaryPair X' Y') v)
    (schur : scalarEnd (boundaryPair X Y)) :
    let L := v.comp ((last Y' (Q := X) (R := X') kx).comp
      (s.comp (last X (Q := Y) (R := Y') ky)))
    let R := (last X' (Q := Y) (R := Y') ky).comp
      (t.comp ((last Y (Q := X) (R := X') kx).comp r))
    ∀ u : Arrow (boundaryPair X' Y') (boundaryPair X Y),
      Inverse (boundaryPair X Y) (boundaryPair X' Y') R u →
      ∀ ev : Arrow (boundaryPair X Y) (boundaryPair X' Y') →ₗ[K] K,
      ev L = ev R → ev R ≠ 0 → L = R := by
  intro L R u hi ev e ne
  have hL : Inter (boundaryPair X Y) (boundaryPair X' Y') L :=
    chain (chain (chain (last_inter X (Q := Y) (R := Y') hy) hs)
      (last_inter Y' (Q := X) (R := X') hx)) hv
  have hR : Inter (boundaryPair X Y) (boundaryPair X' Y') R :=
    chain (chain (chain hr (last_inter Y (Q := X) (R := X') hx)) ht)
      (last_inter X' (Q := Y) (R := Y') hy)
  exact normalized (proportional hL hR hi schur) ev e ne

end Toda.Symmetry
