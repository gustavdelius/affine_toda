# Formal proofs by chapter

Each entry points to a **Formal proof.** paragraph in the book. The chapter link opens the Quarto source. Search for the statement identifier or for the first theorem in the entry. The source links lead to the Lean files. The [library guide](README.md) gives the build instructions and the axiom reports.

**Complete** refers to the printed statement. **Complete for …** narrows the claim to the indicated formula. **Partial** records a special case, an extra hypothesis or an intermediate result. The assignment of these descriptions is a reading of the mathematics, separate from the automated checks. Omitted topics carry no claim of formal coverage.

## Part I

### [Integrable quantum field theory in two dimensions](../../part1-background/02-integrable-qft.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| Lee–Yang scattering | Complete for Lee–Yang unitarity, crossing and the bootstrap | [`Toda.LeeYang.S_unitarity`](LeeYang/Bulk.lean), [`Toda.LeeYang.bulk_poles`](LeeYang/Orders.lean) |

### [Non-Hermitian quantum mechanics and non-unitary field theory](../../part1-background/04-non-hermitian.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| `prp-krein-spectrum` | Complete | [`Toda.Krein.multiplicity`](TodaSpectral/Krein.lean) |

## Part II

### [Affine Kac–Moody algebras](../../part2-algebra/06-affine-algebras.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| Untwisted affine marks | Complete for the untwisted marks | [`Toda.Classical.kac_labels`](TodaClassical/Affine.lean) |
| Folding to the C series | Partial | [`Toda.Classical.cn_restriction`](TodaClassical/Folding.lean) |

### [Quantum groups and quantum affine algebras](../../part2-algebra/07-quantum-groups.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| Six-vertex matrix | Complete for the six-vertex matrix at regular spectral parameters | [`Toda.Six.r_unitarity`](TodaMatrices/SixUnitary.lean), [`Toda.Six.ybe_braid`](TodaMatrices/SixBraid.lean), [`Toda.Six.jimbo`](TodaMatrices/SixJimbo.lean) |

## Part III

### [The affine Toda Lagrangian and its integrability](../../part3-classical/09-lagrangian.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| Real vacuum | Complete for the minimum | [`Toda.Classical.unique_vacuum`](TodaClassical/Potential.lean) |
| Masses and trace sum rule | Complete for the trace sum rule and the cyclic masses | [`Toda.Classical.mass_sum_rule`](TodaClassical/SumRule.lean), [`Toda.Classical.physical_basis`](TodaClassical/Spectrum.lean) |

### [Classical solitons](../../part3-classical/10-solitons.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| Moving soliton | Complete for the bilinear equation | [`Toda.Classical.moving_soliton`](TodaClassical/Hirota.lean) |
| Cyclic multi-soliton | Complete for the bilinear equation of the cyclic series with regular interaction factors | [`Toda.Waves.solution`](TodaProof/WavesBridge.lean) |

### [The classical theory: reality from $\Theta$](../../part3-classical/11-reality.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| `prp-hirota-energy` | Complete | [`Toda.Waves.regular_slice`](TodaProof/WavesBridge.lean) |
| `prp-theta-reality` | Complete | [`Toda.Theta.reality`](TodaSpectral/Theta.lean) |

## Part IV

### [Perturbation theory](../../part4-real-coupling/12-perturbation-theory.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| Tree-level couplings | Complete for the coupling formula | [`Toda.Classical.n_point_couplings`](TodaClassical/Potential.lean) |

### [Exact S-matrices of the simply-laced theories](../../part4-real-coupling/13-simply-laced.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| Cyclic particle amplitudes | Complete for unitarity, crossing and coupling duality of the cyclic amplitude | [`Toda.LeeYang.Particle.unitarity`](LeeYang/Particle.lean) |

### [Non-simply-laced theories and the floating Coxeter number](../../part4-real-coupling/14-non-simply-laced.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| Floating Coxeter number | Partial | [`Toda.Classical.floating_endpoints`](TodaClassical/Folding.lean) |

### [Affine Toda theories based on Lie superalgebras](../../part4-real-coupling/16-superalgebra-toda.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| Bosonic truncation | Partial | [`Toda.Classical.super_sinh_gordon_components`](TodaClassical/Potential.lean) |

## Part V

### [Complex saddles, Lefschetz thimbles and the counting rule](../../part5-semiclassics/18-thimbles.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| `prp-static-saddles` | Partial | [`Toda.Theta.phase_orbit`](TodaSpectral/ThetaOrbit.lean) |

### [Jordan chains and the transmission factors](../../part5-semiclassics/19-jordan-chains.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| `thm-jordan-chains` | Partial | [`Toda.WeakDomain.jordan_chains`](TodaProof/WeakRoots.lean), [`Toda.Domain.chain_neutral`](TodaAnalysis/Domain.lean), [`Toda.Modal.physical`](TodaContinuum/Jordan.lean) |
| `lem-wronskian` | Partial | [`Toda.Wronskian.transmission`](TodaSpectral/Wronskian.lean), [`Toda.Threshold.opposite`](TodaSpectral/Threshold.lean) |
| `prp-net-count` | Partial | [`Toda.ProdDet.chapter_product`](TodaProduct/Chapter.lean), [`Toda.Mult.chapter_count`](TodaMultiplicity/Result.lean), [`Toda.Fred.net_theorem`](TodaFredholm/Result.lean), [`Toda.ProdDet.determinant`](TodaProduct/Result.lean), [`Toda.Generation.soliton_exists`](TodaGeneration/Existence.lean), [`Toda.Generation.continuum`](TodaGeneration/Result.lean), [`Toda.Sheet.nonnegative`](TodaSheet/Spectrum.lean) |
| `thm-hirota-factorization` | Partial | [`Toda.Jost.factor`](TodaFluctuation/JostFactor.lean), [`Toda.Green.compact_frame`](TodaContinuum/GreenResult.lean), [`Toda.Det.fredholm`](TodaDet/Result.lean) |
| `prp-an-zeros` | Complete for regular cyclic one-solitons of every rank and species | [`Toda.Cyclic.bound_iff`](TodaFluctuation/CyclicSigns.lean), [`Toda.Cyclic.growing_pole`](TodaFluctuation/CyclicOrder.lean), [`Toda.Net.isolated_net_count`](TodaNet/Isolated.lean), [`Toda.Cyclic.a4_collision`](TodaFluctuation/CyclicEnergy.lean), [`Toda.Sheet.a4_spectrum`](TodaSheet/Levels.lean) |
| `prp-cn-threshold-blocks` | Partial | [`Toda.Folded.spectral_order`](TodaFluctuation/FoldThreshold.lean), [`Toda.Pair.threshold_block`](TodaFluctuation/ThresholdBlock.lean), [`Toda.Folded.profile_deriv`](TodaFluctuation/FoldProfile.lean), [`Toda.Folded.modeTangent_right`](TodaFluctuation/FoldMode.lean) |
| `prp-hirota-form` | Partial | [`Toda.Cyclic.scattering_solution`](TodaFluctuation/CyclicBridge.lean), [`Toda.Pair.solution`](TodaFluctuation/BridgePair.lean) |

## Part VI

### [The construction](../../part6-soliton-smatrices/22-construction.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| Rank-one crossing | Partial | [`Toda.Crossing.physical_crossing`](TodaMatrices/Crossing.lean), [`Toda.Crossing.two_crossing`](TodaMatrices/Normalized.lean) |

### [RSOS restriction and unitary subtheories](../../part6-soliton-smatrices/28-rsos.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| `prp-rsos-kinks` | Partial | [`Toda.RSOS.dimensions_iff`](TodaExact/Signs.lean), [`Toda.RSOS.unitary_iff`](TodaExact/Kinks.lean) |

## Part VII

### [Integrable scattering with a boundary](../../part7-half-line/29-boundary-scattering.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| `prp-ly-reflection` | Complete | [`Toda.LeeYang.reflection`](LeeYang/Regular.lean), [`Toda.LeeYang.K_zero`](LeeYang/Boundary.lean) |

### [Quantum-group symmetry on the half-line](../../part7-half-line/33-boundary-quantum-groups.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| `prp-coideal-left` | Partial | [`Toda.Symmetry.coproduct`](TodaMatrices/Coideal.lean) |
| `thm-k-reflection` | Partial | [`Toda.Symmetry.reflection`](TodaMatrices/Intertwine.lean) |
| `prp-sg-k-unique` | Partial | [`Toda.Boundary.sg_k_unique`](TodaMatrices/Boundary.lean), [`Toda.Boundary.unshifted_pointwise`](TodaMatrices/BoundaryExceptional.lean) |

### [Soliton reflection matrices](../../part7-half-line/34-soliton-reflection.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| `prp-boundary-fusion` | Partial | [`Toda.Boundary.fusion_intertwines`](TodaMatrices/BoundaryFusion.lean), [`Toda.Boundary.boundary_fusion`](TodaMatrices/BoundaryUnique.lean) |

### [Quantum symmetric pairs and universal K-matrices](../../part7-half-line/35-quantum-symmetric-pairs.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| `prp-serre-obstruction` | Complete | [`Toda.Serre.serre_obstruction`](TodaExact/Serre.lean) |
| `prp-one-dim-modules` | Partial | [`Toda.Serre.character_values`](TodaExact/Serre.lean) |

### [Breather and particle reflection amplitudes](../../part7-half-line/36-particle-reflection.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| `prp-breather-amplitude` | Partial | [`Toda.Breather.lowest`](TodaMatrices/Breather.lean) |

## Part VIII

### [Integrable scattering with a defect](../../part8-defects/37-defect-scattering.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| `prp-ly-transmission` | Complete for the amplitude identities | [`Toda.LeeYang.T_unitarity`](LeeYang/Bulk.lean), [`Toda.LeeYang.fusion`](LeeYang/Boundary.lean), [`Toda.LeeYang.transmission_phase`](LeeYang/Transmission.lean) |

### [Sine-Gordon and sinh-Gordon with a defect](../../part8-defects/38-defect-sine-gordon.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| `prp-sgd-odd-jump` | Complete | [`Toda.Jump.odd_linearization`](TodaExact/JumpLinear.lean), [`Toda.Jump.odd_modes`](TodaExact/Jump.lean), [`Toda.Jump.emission_tail`](TodaExact/JumpKink.lean) |

### [Classically integrable defects](../../part8-defects/39-defect-conditions.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| `prp-dc-types` | Partial | [`Toda.Defect.types`](TodaMatrices/DefectTypes.lean) |
| `prp-dc-gauge` | Partial | [`Toda.Defect.gauge_minus_iff`](TodaMatrices/DefectJets.lean), [`Toda.Defect.poly_all`](TodaMatrices/DefectPolynomial.lean) |

### [Solitons and particles through a defect](../../part8-defects/40-defect-solitons.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| `prp-an-defect-delay` | Partial | [`Toda.Defect.cyclic_delay`](TodaMatrices/DefectDelay.lean) |

### [Quantum groups, q-oscillators and defects](../../part8-defects/41-defect-quantum-groups.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| `thm-t-triangle` | Complete | [`Toda.Symmetry.triangle`](TodaMatrices/Triangle.lean) |

### [Soliton transmission matrices](../../part8-defects/42-soliton-transmission.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| `prp-transmission-crossing` | Partial | [`Toda.Transmit.crossing_I_product`](TodaMatrices/Transmit.lean), [`Toda.Transmit.fusion_physical`](TodaMatrices/TransmitFusion.lean), [`Toda.Transmit.physical_wrong_sign`](TodaMatrices/TransmitSign.lean), [`Toda.Transmit.scalar_recurrence`](TodaMatrices/TransmitScalar.lean) |

### [Defects meet boundaries](../../part8-defects/43-defects-and-boundaries.qmd)

| Book result | Scope | Lean sources |
|---|---|---|
| `prp-defect-fusion-k` | Partial | [`Toda.Boundary.dress_reflection`](TodaMatrices/BoundaryDress.lean), [`Toda.Boundary.sinh_fusion`](TodaMatrices/BoundarySinh.lean), [`Toda.Boundary.defect_fusion_k`](TodaMatrices/BoundaryDefect.lean) |
