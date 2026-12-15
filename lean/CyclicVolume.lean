import FiniteVolume
import TodaClassical.Coordinates

/-! Specialize the Part IX finite-volume theorem to the physical cyclic
charge space. See lean/README.md for the two project imports. -/
open Real Filter Topology Finset MeasureTheory Toda.Cylinder Toda.Cylinder.Mode
open Toda.Classical
noncomputable section
namespace Toda.NN.Grid

/-- Part IX finite-volume convergence in the physical h−1 dimensional field space. -/
theorem cyclic_finite_volume {h M : ℕ} [NeZero h] (hh : 2 ≤ h)
    {P L : ℝ} [Fact (0 < P)] {a : ℕ → ℝ} {T W : ℕ → ℕ}
    (ha : ∀ k, 0 < a k)
    (ht : ∀ k, ((T k:ℝ)+1)*a k = P) (hw : ∀ k, ((W k:ℝ)+2)*a k = L)
    (hz : Tendsto a atTop (𝓝 0)) (hL : 0 < L)
    (w : Fin M → Field (Fin (h-1))) (β z : ℝ)
    (hZ : 0 ≤ z) (hb : β^2 < 2*π)
    (he : ∀ i, β^2 * ‖w i‖ ^ 2 < 4*π)
    (v : Fin M → Point P) (hv : Function.Injective v) (hi : ∀ i, interiorPoint L (v i)) :
    let g := toda (chargeRoot (h := h)) w β z marks hZ (species_bounds hh).1
    let G := continuumGreen (P := P) L
    let m := fun k => square (ha k) (ht k) (hw k)
    let Z := Xi L (continuum (vacuum g) Fin.elim0 G)
    let Y := Xi L (continuum g v G)
    (∀ l, Integrable (continuum g v G l) (area P L l)) ∧
    (∀ l, Tendsto (fun k => (m k).latticeTerm g v l) atTop
      (𝓝 (term L (continuum g v G) l))) ∧
    Summable (term L (continuum g v G)) ∧
    Tendsto (fun k => latticeXi (m k) g v) atTop (𝓝 Y) ∧
    1 ≤ Z ∧ 0 ≤ Y ∧ Tendsto
      (fun k => latticeXi (m k) g v / latticeXi (m k) (vacuum g) Fin.elim0)
        atTop (𝓝 (Y / Z)) :=
  finite_volume ha ht hw hz hL chargeRoot w β z marks hZ
    (species_bounds hh).1 (species_bounds hh).2 hb he v hv hi

end Toda.NN.Grid
#print axioms Toda.NN.Grid.cyclic_finite_volume
