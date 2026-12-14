# Part IX formalisation

- I. Lattice existence and positivity, 54 audited theorems in lean/toda_lattice at 556a3be5.
- II. Lattice Newton theorem and nearest-neighbour integral, 68 further audited theorems. Synced both chapters.
- II. Proved the small-charge square-mesh limit conditional on G1 and G2. AuditLimit covers 48 new theorems. Both Green estimates remain open in Lean.
- III. Overlap and signed nested integrals, conditional Vitali and series argument. AuditWindow covers 25 new theorems. Corrected the external prefactor at zero particles.
- IV. Trace normalization, operator symmetries and vacuum theorem conditional on the spectral trace identity and absolute summability. AuditTransfer covers 24 new theorems.
- II. Proved G1 and G2 by Fourier modes, specialized finite_volume to Toda charges, and identified the normalized Wick integral. AuditGreen covers 73 new theorems.
- III. Proved G3, G4, the partition into maximal tight units and the m-th neighbour estimate. Corrected the wall restriction in G5. AuditWall covers 31 new theorems.
- III. Proved the off-diagonal lower bound, G5, two-ball estimates and signed unit majorant for arbitrary finite partitions. AuditUnit covers 38 new theorems.
- III. Proved the full m-th-neighbour integral by averaging triangular integration orders. AuditNth covers 31 new theorems.
- III. Proved a signed reduction to one nonnegative scale per label under the subset collapse inequalities. AuditSigned covers 32 new theorems.
- III. Proved the reduction to triangular products including fixed charges and the factorial bound on coarse scales. AuditOrders covers 39 new theorems.
- III. Derived both cluster moments from strict collapse inequalities and proved finite_volume_window and toda_window, including the normalized Gaussian integral. AuditCollapse covers 25 new theorems.
- IV. Constructed the Gaussian slice operator, proved its kernel, compactness, trace bound, Krein symmetries and transfer_vacuum without spectral hypotheses. AuditKrein covers 56 new theorems.
- III. Derived the finite-volume existence theorem directly from the multiset threshold and external test. Proved attainment and the bounds on the threshold. AuditUV covers 13 new theorems.
- IV. Migrated Part IX to Lean 4.36.0. Proved cyclic_trace, step_basis and trace_positive with Tau Ceti while retaining the direct vacuum proof. Viking job 39516190 verified all 606 theorems, including 49 in AuditTrace.
- V. Derived the simply-laced and mixed thresholds from affine data and proved divergence at and above the minimum. Viking 39516547 checked 38 theorems.
- VI. Proved positivity of the free OS form and the twisted interacting identity in the two-cut representation. Viking 39517449 checked 18 theorems.
- VII. Proved continuum kernel symmetry, a nondegenerate completed Krein representation for countable families and convergence of the Wick pairings. Viking 39517636 checked 43 theorems.
