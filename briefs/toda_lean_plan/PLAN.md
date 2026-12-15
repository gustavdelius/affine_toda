# A Lean programme for Parts I–VIII of Affine Toda Field Theory

14 December 2026 · Codex (GPT-6) · Planning study

**Start with the Lee–Yang boundary and defect factors.** One block identity links two propositions currently marked [Numerical]. This tests the entire process from a formula in the book to a checked assertion for arbitrary parameters. Next prove the cyclic mass and one-soliton formulas in every rank. Make the first substantial target among the book's original results the sign criterion and obstruction in the $a_2^{(1)}$ RSOS theorem.

I used the [book at fc73246](https://github.com/gustavdelius/affine_toda/tree/fc73246fa824e42dce4abd6e230db8b2e4662b32), the local `origin/main` shared with the [Part IX project at eb3dd5f](https://github.com/gustavdelius/affine_toda/tree/eb3dd5fdbd5f3922d126ab48004472a31fc8c683/lean/toda_lattice). Parts I–VIII agree between these commits. The checkout at `18e9262` predates the superalgebra chapter and numbers Parts V–VIII one chapter earlier. Use the Quarto IDs to track results across editions.

## Scope and evidence

[The inventory](anchors.csv) links to 143 proposition, theorem, lemma and conjecture blocks, 291 numbered equations and six named hypotheses. It records distinct status labels within each statement. These are source locations. A single block can contain multiple claims, and some of the best targets appear only in prose.

| Part | Chapters | Statement blocks | Equations | First deliverable |
|---|---:|---:|---:|---|
| I | 1–4 | 3 | 28 | Scalar scattering identities and finite Krein geometry |
| II | 5–8 | 0 | 27 | Cyclic root data and six-vertex identities |
| III | 9–11 | 4 | 13 | All-rank mass formula and moving Hirota solution |
| IV | 12–16 | 4 | 33 | Block duality, crossing and finite products |
| V | 17–20 | 13 | 8 | Wronskian reciprocity and threshold cancellation |
| VI | 21–28 | 2 | 2 | RSOS signs, admissible witness and metric obstruction |
| VII | 29–36 | 58 | 101 | Lee–Yang reflection, then boundary Serre relation |
| VIII | 37–44 | 59 | 79 | Lee–Yang fusion, then odd jump and diagram reflections |

[Probe.lean](Probe.lean) contains five independent feasibility tests. I ran `lean +v4.35.0 -DwarningAsError=true Probe.lean`. All five passed with only `propext`, `Classical.choice` and `Quot.sound` in the axiom reports. They use Lean's core arithmetic classes. The mathlib imports and the physical interpretations below still need testing in a Lake project.

| Checked lemma | What it establishes | Next proof obligation |
|---|---|---|
| `shift` | Paired shift identity over a field | Identify the complex exponential parametrization and handle poles |
| `hirota` | Cyclic neighbour polynomial for nonzero phase | Differentiate the exponential and substitute the dispersion relation |
| `middle` | Four entries of the cleared six-vertex inverse product | Assemble the full matrix with valid denominators and prove Yang–Baxter |
| `oddDet` | Odd matching determinant on the mass shell | Derive the matching equations and classify the kernels |
| `rsosSteps` | Parity forces one of two endpoint residues for a sequence with unit or zero increments | Construct the floor sequence and prove the sine-sign correspondence |

## Milestone 1 · From a scalar block to defect fusion

**First change.** Define $B_x(\theta)$ as the parenthesis block of `eq-blocks`. Put $t=e^\theta$, $a=e^{i\pi x/h}$ and $u=e^{i\pi s/h}$. Multiplying the defining hyperbolic sines by the same exponential gives $B_x=(at-1)/(t-a)$. In this parametrization `shift` gives

$$
B_x(\theta+i\pi s/h)B_x(\theta-i\pi s/h)=B_{x+s}(\theta)B_{x-s}(\theta).
$$

Prove inversion in $x$ and in $\theta$, period $2h$, $B_0=1$, $B_h=-1$ and crossing $B_x(i\pi-\theta)=-B_{h-x}(\theta)$. Export ordinary equalities on the common regular domain and identities on punctured neighbourhoods for each fixed parameter. Lean defines division by zero. For example $B_0(0)$ as a raw quotient gives zero, while its removable extension is one. Prove that the exceptional points are isolated before cancelling factors. Use the order of a meromorphic germ for poles and zeros, including collisions.

**Second change.** At $h=6$ derive $S=f_{2/3}=-B_2B_4$ from `eq-fx-block` and `eq-lee-yang-smatrix`. Prove bulk crossing, unitarity and self-fusion with shifts $\pm i\pi/3$. Set $s=3-b$ in `eq-ly-transmission`. The two shifted copies of $S$ give, with both signs cancelling,

$$
\bar T_b T_b=B_{5-b} B_{b-1} B_{7-b} B_{1+b}
             =\frac{B_{1+b}B_{5-b}}{B_{1-b}B_{5+b}} .
$$

This is exactly the extra product multiplying $K_{\mathbb 1}=B_1B_3/B_4$ in `eq-ly-reflection`. The derivation uses $7-b=12-(5+b)$. It works symbolically for arbitrary $b$.

**Third change.** Verify the boundary equations once for $K_{\mathbb 1}$. Prove that dressing by the two shifted bulk factors preserves them. Derive defect unitarity, crossing and bootstrap by translating the bulk equations. Test $b=0,-2$ and prove that reversing the overall sign fails the boundary bootstrap at a regular nonzero value. This covers the algebra in `prp-ly-reflection` and the functional equations and fusion in `prp-ly-transmission`. Track the latter's pure phases, pole location and excited-defect shift $b\mapsto b+2$ separately. No historical attribution follows from the sign calculation.

**Reuse in Part IV.** For the brace block prove $B(\beta)\mapsto2-B(\beta)$ under $\beta\mapsto4\pi/\beta$ for $\beta>0$ (`eq-b-of-beta`), then invariance by exchanging the two denominator factors. Prove unitarity and duality of `eq-an-smatrix` by finite products. Do crossing first for $a_2^{(1)}$, then by reindexing the step-two product with the antiparticle $h-b$. Proving these identities leaves the identification of the physical S-matrix open.

## Milestone 2 · One cyclic model for roots, particles and solitons

1. **Parts II and III.** Work with $h\ge2$, indices modulo $h$, $\alpha_j=e_j-e_{j+1}$ and all marks one. Prove `eq-kac-labels` by telescoping, the squared norms two, and `eq-cartan-matrix` from dot products. Retain both neighbour contributions when $h=2$. First prove the mass trace sum rule of `sec-masses-couplings` for arbitrary finite data. Show that in this family the mass operator is $m^2(2I-S-S^{-1})$ for the cyclic shift $S$.
2. **Remove the spurious mode.** Identify the root span with the sum-zero hyperplane. Prove that the Fourier vectors for $1\le a<h$ form a complex basis there, with eigenvalues $4m^2\sin^2(\pi a/h)$. Account for degeneracies and the self-conjugate mode when $h$ is even. Deduce the positive masses for $m>0$. Test $h=2,3,4$.
3. **Reuse the same eigenvalue.** Write $w=e^{2\pi ia/h}$ and $y=w^j E$ from `eq-an-soliton`. The right side of `eq-hirota-bilinear` is $m^2(2-w-w^{-1})y$ by `hirota`. Differentiate the actual moving exponential in $x,t$ to get $m_a^2(\cosh^2\theta-\sinh^2\theta)y$ on the left. This proves the bilinear equation, even at a zero of a tau function. Reconstruction of a smooth field requires a separate domain and logarithm argument.
4. **Extend the model.** Prove the real potential has its unique minimum at zero from $e^x\ge1+x$, positive marks, spanning and balance. Derive the couplings in `eq-n-point-couplings` by differentiation. Check the $c_n^{(1)}$ folding and `eq-floating-h` with explicit root lengths. For `eq-ssg-components` first prove the bosonic truncation and mass $2m$ at $\alpha^2=1/2$. Graded fields and supersymmetry need additional algebra.
5. **Part IX interface.** [Gas.lean](https://github.com/gustavdelius/affine_toda/blob/eb3dd5fdbd5f3922d126ab48004472a31fc8c683/lean/toda_lattice/Gas.lean) defines `Toda.Field D` as `EuclideanSpace ℝ D`. Supply real coordinate vectors, cast marks and norm bounds to [finite_volume](https://github.com/gustavdelius/affine_toda/blob/eb3dd5fdbd5f3922d126ab48004472a31fc8c683/lean/toda_lattice/FiniteVolume.lean) in an optional adapter. Use an orthonormal identification of the hyperplane with rank $h-1$ coordinates for the physical theory. Keep the mesh, insertion and $\beta^2<2\pi$ hypotheses. This specialization adds no new convergence range.

## Milestone 3 · Exact results from Parts VI–VIII

These projects can start independently. Attempt them in the order below if working serially.

### RSOS unitarity in `prp-rsos-kinks`

* **Arithmetic.** Put $r=p'-p=kp+s$, $1\le s<p$ and $\gcd(s,p)=1$. For $1\le j<p$ prove the sine is nonzero and its sign is $(-1)^{kj+\lfloor sj/p\rfloor}$. The common denominator drops out of sign comparisons. For $f(j)=\lfloor sj/p\rfloor$, prove $f(1)=0$, $f(p-1)=s-1$ and increments zero or one. Equal signs two apart imply equal parity two apart, so `rsosSteps` forces $s=1$ or $p-1$. Prove the converse directly and substitute into the height dimensions.
* **Construct the bad face.** From a sign change take $2\le A\le p-2$ with $[A-1][A+1]<0$. Reflect $A$ to $p-A$ if necessary to ensure $A\le p-3$ ($p=4$ has no bad residue). Use heights $(A-1,0),(A,0),(A-1,1),(A-2,1)$ in cyclic order. Verify both fundamental paths and the alcove bound. Substitution gives the product of dimensions as $[A-1][A+1]\,([A][A+1][A+2]/[2])^2$. This supplies the missing link between a sign and an admissible matrix entry.
* **Metric obstruction.** At a regular rapidity with nonzero off-diagonal entry, show that the required ratio of positive incoming and outgoing weights would equal $-1$. Keep the rapidity dependence and vacuum-label restriction. On the good branch prove Hermitian analyticity for each of the four sectors using per-height square roots. Prove or explicitly assume braiding unitarity, track the book's scalar hypotheses and show products preserve unitarity. The sign lemma alone does not establish the scattering theorem or the field-theory identification.

### Odd sine-Gordon jump in `prp-sgd-odd-jump`

Differentiate `eq-sg-defect-conditions` at each vacuum. For the odd vacuum, write the two matching rows as $(\gamma+\kappa-m\sigma,-\gamma+\kappa-m\sigma)$ and $(\gamma-\kappa+m/\sigma,\gamma+\kappa-m/\sigma)$ with $m=m_0>0$. Use `oddDet` with $\sigma=e^{-\theta_d}$ to obtain $4\kappa(\kappa-m\cosh\theta_d)$. Require a nonzero pair of amplitudes, allow complex exponents and use $\Re\kappa>0$. Prove necessity **and** sufficiency, identify the surviving component at each sign, and show the kernel has dimension two at $\theta_d=0$. Repeat with the even sign to exclude localized modes. Connect to the emission and absorption limits via `eq-sg-kink` in a separate proof.

### Boundary Serre relation in `prp-serre-obstruction`

Use a noncommutative algebra over a field with central parameters. Specify the two-node Drinfeld–Jimbo relations, inverses and all scalar denominator hypotheses. For a single edge, expand the cubic separately against $e_j$, $c_j f_j k_j$ and $\hat\epsilon_j k_j$. Reorder the mixed terms by proved relations, retain the $k_i^2 k_j$ coefficient of `eq-serre-obstruction`, then cover nonadjacent nodes. Test the zero-parameter and vanishing-coefficient cases. The result should hold in every algebra satisfying the specified relations. A claim about vanishing of an algebra element also needs the relevant nontriviality and invertibility facts.

## Milestone 4 · Matrices, intertwiners and defects

| Sequence | Deliverable and dependencies |
|---|---|
| II → VI | Define `eq-six-vertex` on pairs of two-state indices. Lift `middle` to `eq-r-unitarity` for $z\ne0$, $q^2\ne z$, $zq^2\ne1$. Prove `eq-ybe-braid` at ratios $v,uv,u$ by total-weight sectors of sizes 1, 3, 3, 1. Establish `eq-jimbo` for the evaluation representation separately. |
| VI | Translate the opposite coproduct by $q\mapsto q^{-1}$ and record `eq-q-physical`. Distinguish $R$, $\check R$ and the flip. Handle the sign twist independently. For `sec-crossing-sign` and `sec-an-example` prove one fully normalized small-rank case. Keep the roots of unity in the RSOS project separate from generic representations. |
| VII and VIII | Prove that two elements in a one-dimensional intertwiner space agreeing under one nonzero evaluation agree everywhere. For `thm-t-triangle` prove membership of both composites. For `thm-k-reflection` derive proportionality using an invertible composite and scalar endomorphisms, as used in its proof. Record invertibility explicitly until derived. Check the tensor leg in `eq-coideal-coproduct`. |
| VII | Verify `prp-sg-k-unique`, then attempt `prp-boundary-fusion` and one specialization of `prp-breather-amplitude`. Keep the crossed boundary labels explicit. Use `prp-no-dirichlet` as a later test of general representation theory. |
| VIII | Use cyclic indices from milestone 2 for the two distinct diagram reflections of `prp-dc-types`. Prove `prp-an-defect-delay` first on regular one-soliton data. Derive `eq-dc-gauge` by Laurent coefficients for each type, separating the identity on an open region from its frozen time component. Then treat `prp-transmission-crossing` and `prp-defect-fusion-k` in small rank. |

Scale up only after recording elaboration time, memory and proof sizes for the three-state sectors. For Chapters 24–27 verify sparse weight blocks, exact scalar ratios and pole orders separately. A computer algebra system may propose factor lists or polynomial certificates. Lean must verify the identity and exceptional parameter set. Leave the physical identification of the exceptional amplitudes and `sec-f4-obstruction` tied to their actual one-loop inputs.

## Milestone 5 · Krein forms and semiclassical analysis

Begin the first two rows as soon as their prerequisites are ready. Reserve the last two for a dedicated analysis project.

| Target | Proof boundary |
|---|---|
| I and III | For `prp-krein-spectrum` reuse the identity in Part IX's [Transfer.lean](https://github.com/gustavdelius/affine_toda/blob/eb3dd5fdbd5f3922d126ab48004472a31fc8c683/lean/toda_lattice/Transfer.lean) to prove $(\bar\lambda-\mu)[x,y]=0$ and neutrality. Obtain equal algebraic multiplicities from similarity to the adjoint and characteristic polynomials, then prove preservation by the exponential. [Symmetry.lean](https://github.com/gustavdelius/affine_toda/blob/eb3dd5fdbd5f3922d126ab48004472a31fc8c683/lean/toda_lattice/Symmetry.lean) assumes a commuting antilinear involution. Do not silently add that hypothesis. In `prp-theta-reality` distinguish the short parity argument from convergence and dependence only on reduced data in `prp-hirota-energy`. |
| V from milestone 1 | Prove constancy of the bilinear Wronskian for symmetric potentials and evaluate both limits under explicit asymptotic hypotheses. From $X_b(k)X_{\bar b}(-k)=1$ in `lem-wronskian`, obtain opposite orders and cancellation by mass level. Prove the finite-product order step of `prp-net-count`, including a coincident zero and pole. |
| V from the cyclic model and Wronskian work | Derive the Jordan recursion by coefficient comparison in an analytic solution family. Under `hyp-R` prove decay, domain membership, independence and exhaustion of the root space before claiming `thm-jordan-chains`. Separately test `hyp-D` with exact polynomial solutions in a folded example and follow `prp-hirota-form` toward `hyp-H`. |
| V research | Split `thm-hirota-factorization` into the Wronskian formula and the Fredholm determinant comparison. Prove the multiplicity–order theorem before claiming a spectral count. Track `hyp-X1`, `hyp-X2` and `hyp-X3` independently. For `prp-one-loop-mass` retain rationality, location of zeros and poles, Born subtraction and convergence. For `prp-static-saddles` isolate the cyclic orbit count $h/\gcd(a,h)$ from the charge interpretation. Thimble intersection numbers remain open. |

Other long projects include the full CDD classification (`prp-cdd`), the analytic TBA in `sec-tba`, quantum field reconstruction, universal R-matrices and quantization of defect charges. Revisit each only with a precise intermediate theorem and a concrete consumer in the book.

## Library decisions and release checks

* **One sibling project.** Propose `lean/toda` with namespace `Toda` and qualified modules for roots, blocks, matrices, classical fields and spectral theory. Match [Part IX's pin](https://github.com/gustavdelius/affine_toda/blob/eb3dd5fdbd5f3922d126ab48004472a31fc8c683/lean/toda_lattice/lakefile.toml) at Lean 4.35.0 and mathlib `56a005855ea17e0b0958f73ec801ae140b0a1679`. Compile small import tests first. Keep adapters optional so Part IX builds independently.
* **Reuse selectively.** Check [root pairings](https://leanprover-community.github.io/mathlib4_docs/Mathlib/LinearAlgebra/RootSystem/Defs.html#RootPairing.pairing) and the [pinned Cartan definition](https://github.com/leanprover-community/mathlib4/blob/56a005855ea17e0b0958f73ec801ae140b0a1679/Mathlib/LinearAlgebra/RootSystem/CartanMatrix.lean#L49-L54). The book puts the coroot first, so compare against the transpose and test an unequal-length pair. Represent dependent affine vectors explicitly. For scattering use [meromorphic orders](https://github.com/leanprover-community/mathlib4/blob/56a005855ea17e0b0958f73ec801ae140b0a1679/Mathlib/Analysis/Meromorphic/Order.lean#L428-L446) and [Kronecker products](https://github.com/leanprover-community/mathlib4/blob/56a005855ea17e0b0958f73ec801ae140b0a1679/Mathlib/LinearAlgebra/Matrix/Kronecker.lean#L339-L345). Investigate [Hopf algebras](https://leanprover-community.github.io/mathlib4_docs/Mathlib/RingTheory/HopfAlgebra/Basic.html) only when concrete intertwiners need the abstraction.
* **Audit earlier defect work.** The separate checkout at `18e9262` contains `defect-integrability/structural_type_I/lean/Structural/` with polynomial jets, variational calculus and periodic evaluation on the same mathlib pin. Compare its derivative and quotient definitions before reusing it for `prp-spin-two`. Check actual analytic dependence of the exponential potentials and boundary fluxes. The older `lean/DefectIntegrability.lean` has abstract hypotheses. Neither project by itself settles `cnj-momentum-integrability`.
* **Track claims individually.** For each ID and clause record the book revision, mathematical statement, Lean declaration, extra assumptions, excluded cases, proof status and reviewer. Distinguish exact agreement, strengthened assumptions, special case, intermediate lemma, and open. Compare the actual quantified Lean type with the source. Include negative controls such as $h=2$, a cancelled pole and the reversed bootstrap sign.
* **Require a clean build.** Reproduce [Part IX's audit](https://github.com/gustavdelius/affine_toda/blob/eb3dd5fdbd5f3922d126ab48004472a31fc8c683/code/check_toda_lean.py) with warnings as errors, no placeholders or custom axioms, and `#print axioms` on every public result. Review hypotheses independently of the axiom report. Numerical scripts provide regression examples only. Keep editorial changes and status decisions separate.

**First review point.** Deliver the block module, the Lee–Yang proofs, a clause-by-clause comparison for the two [Numerical] propositions and the audit. If the meromorphic interface slows progress, release the regular-domain equalities with their explicit exclusions and continue the independent cyclic project. Estimate the cost of later stages from these builds.
