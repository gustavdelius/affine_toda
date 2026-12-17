# Formal proofs for Parts I–VIII of Affine Toda field theory

Start with the [chapter index](BOOK.md) to go from the book to a Lean declaration. The guides below follow the order of development. Their scope sections describe the results at each stage. Later milestones discharge some of the earlier hypotheses.

The comparison uses the [book before integration](https://github.com/gustavdelius/affine_toda/tree/fc73246fa824e42dce4abd6e230db8b2e4662b32). The project uses [Lean 4.36.0](lean-toolchain), [mathlib and Tau Ceti v4.36.0](lakefile.toml) and the ten revisions in the [manifest](lake-manifest.json). Counts refer to public theorem declarations. Several declarations can contribute to one book statement.

| Import | Guide | Theorems |
|---|---|---:|
| [LeeYang](LeeYang.lean) | [Scattering, reflection and transmission](LEE_YANG.md) | 91 |
| [TodaClassical](TodaClassical.lean) | [Roots, solitons, masses and folding](CLASSICAL.md) | 71 |
| [TodaExact](TodaExact.lean) | [RSOS kinks, boundary Serre relations and jump modes](EXACT.md) | 81 |
| [TodaMatrices](TodaMatrices.lean) | [Matrices, intertwiners and defects](MATRICES.md) | 154 |
| [TodaSpectral](TodaSpectral.lean) | [Krein forms and semiclassical analysis](SPECTRAL.md) | 90 |
| [TodaAnalysis](TodaAnalysis.lean) | [Hirota densities and the Jordan-chain domain](ANALYSIS.md) | 68 |
| [TodaProof](TodaProof.lean) | [N-soliton solutions and Jordan completeness](HIROTA_JORDAN.md) | 97 |
| [TodaFluctuation](TodaFluctuation.lean) | [Cyclic zeros, folded blocks and Wronskians](FLUCTUATIONS.md) | 254 |
| [TodaResolvent](TodaResolvent.lean) | [Regular channels, Jost–Pais and the Riesz projection](RESOLVENT_GUIDE.md) | 201 |
| [TodaContinuum](TodaContinuum.lean) | [Continuum limits and physical completeness](CONTINUUM_GUIDE.md) | 204 |
| [TodaNet](TodaNet.lean) | [The isolated net count for cyclic solitons](NET_GUIDE.md) | 109 |
| [TodaDet](TodaDet.lean) | [The cyclic Fredholm determinant](DETERMINANT_GUIDE.md) | 144 |
| [TodaSheet](TodaSheet.lean) | [Physical spectrum and Riesz projections](SHEET_GUIDE.md) | 101 |
| [TodaHeat](TodaHeat.lean) | [Relative heat trace](HEAT_GUIDE.md) | 215 |
| [TodaGeneration](TodaGeneration.lean) | [Heat semigroups and generators](GENERATION_GUIDE.md) | 67 |
| [TodaSchatten](TodaSchatten.lean) | [Trace class and the Hilbert trace](SCHATTEN_GUIDE.md) | 51 |
| [TodaSector](TodaSector.lean) | [Sectorial operators and the heat contour](SECTOR_GUIDE.md) | 83 |
| [TodaChannel](TodaChannel.lean) | [Rational channels and the relative heat trace](CHANNEL_GUIDE.md) | 75 |
| [TodaWell](TodaWell.lean) | [Real roots and reflectionless wells](WELL_GUIDE.md) | 92 |
| [TodaFredholm](TodaFredholm.lean) | [General Fredholm determinants](FREDHOLM_GUIDE.md) | 87 |
| [TodaMultiplicity](TodaMultiplicity.lean) | [General algebraic multiplicity](MULTIPLICITY_GUIDE.md) | 62 |
| [TodaProduct](TodaProduct.lean) | [General Fredholm eigenvalue product](#milestone-20) | 53 |
| **Total** | | **2450** |

## Milestone 20

[Chapter 19, the opening of the net count](https://github.com/gustavdelius/affine_toda/blob/fc73246fa824e42dce4abd6e230db8b2e4662b32/part5-semiclassics/19-jordan-chains.qmd#L115-L119) writes the Fredholm determinant as a convergent product over eigenvalues. [`Toda.ProdDet.determinant` and `fredholm_product`](TodaProduct/Result.lean) prove the general identity. For a trace-class operator $K$ on a separable complex Hilbert space and any $t\in\mathbb C$,

$$
D_K(t)=\det(I+tK)=\prod_{\mu\ne 0}(1+t\mu)^{m_K(\mu)},\qquad
m_K(\mu)=\dim\bigcup_{n\ge 1}\ker(K-\mu I)^n\quad(\mu\ne 0).
$$

Here $\mu$ runs over the distinct nonzero eigenvalues. A Jordan block of size $r$ contributes $r$ to this dimension. In Lean, [`mult`](TodaProduct/Growth.lean) sets the multiplicity of zero to zero. [`mult_iff`](TodaProduct/Application.lean) proves that the support is exactly the nonzero point spectrum. The proof works for nonnormal operators and allows Jordan chains. It requires only `Summable K.singularValue` in addition to the space assumptions. The determinant on the left is the [intrinsic determinant](TodaDet/Intrinsic.lean) used throughout the project.

The [theorem index](PRODUCT.md) lists source locations and sample Lean commands. `hasProd` proves convergence over finite subsets of $\mathbb C$ with exponents. `repeated` gives the product at $t=1$ indexed by pairs $(\mu,j)$ with $0\le j<m_K(\mu)$. This index type is countable, including the empty case. `locally_uniform` gives locally uniform convergence in $t$ for the repeated factors. The identities hold even at a zero of $D_K$.

### Proof

1. [Restrict $K$](TodaProduct/SumRoot.lean) to the invariant direct sum of any finite family of nonzero generalized eigenspaces. Each block has trace $m_K(\mu)\mu$ because its nilpotent part has zero trace. The trace norm bounds the modulus of every such sum. [Separate the signs of real and imaginary parts](TodaProduct/Sum.lean) to deduce $\sum_\mu m_K(\mu)|\mu|<\infty$.
2. [Construct the product](TodaProduct/Canonical.lean) with one factor for each copy. Absolute summability gives local uniform convergence and permits grouping. Removing the factors for one eigenvalue computes the zero order. [Milestone 19](TodaMultiplicity/Coupling.lean) computes the same order for $D_K$ at $t=-1/\mu$. [Both functions](TodaProduct/Match.lean) take value one at zero.
3. [Apply Hadamard’s inequality](TodaProduct/Hadamard.lean) to the columns of the [finite Schmidt determinants](TodaProduct/Schmidt.lean). The resulting bound is $\prod_{i\in S}(1+|t|\sigma_i)$ for summable positive Schmidt coefficients $\sigma_i$. [Splitting a finite initial set from a small tail](TodaProduct/Estimate.lean) bounds the limit by $\exp(C_\varepsilon+\varepsilon|t|)$ for every $\varepsilon>0$. The same estimate applies to the product of eigenvalue factors.
4. Matching zeros still permits a zero-free quotient. [Extend the quotient](TodaProduct/UniqueExtension.lean) across the common zeros. Its log modulus is harmonic and vanishes at zero. [Jensen’s formula](TodaProduct/UniqueJensen.lean) gives a nonnegative circle mean for the log modulus of the denominator. [Poisson’s formula](TodaProduct/UniquePoisson.lean) then bounds the log modulus of the quotient at any fixed $w$ by $12\varepsilon |w|$ using a sufficiently large circle. [Liouville’s theorem](TodaProduct/Unique.lean) makes the quotient constant, and normalization fixes it at one.

### Consequences

[`lidskii` and `log_derivative`](TodaProduct/Trace.lean) follow by [differentiating the locally uniform product](TodaProduct/CanonicalTrace.lean) and using the coupling trace identity. They give

$$
\operatorname{Tr} K=\sum_\mu m_K(\mu)\mu,\qquad
\frac{D_K'(t)}{D_K(t)}=\sum_\mu m_K(\mu)\frac{\mu}{1+t\mu}
\quad (D_K(t)\ne0).
$$

If there are no nonzero eigenvalues, `no_eigenvalues` gives $D_K\equiv1$ and trace zero. [`eigenProduct`](TodaProduct/Application.lean) supplies the product hypothesis of the [earlier spectral argument](TodaWell/SpectrumProduct.lean) for the intrinsic determinant.

### Chapter 19

[`chapter_product`](TodaProduct/Chapter.lean) takes $P=\mathcal A_0$ self-adjoint with lower bound $m^2$, $L=V_2$, $J=V_1$ and $Q(\lambda)=L(P-\lambda)^{-1}J$. The auxiliary space on which $Q$ acts is a separable complex Hilbert space. The [ideal hypotheses](TodaFredholm/Local.lean) at one free resolvent point require $Q$ trace class and both $L(P-\lambda)^{-1}$ and $(P-\lambda)^{-1}J$ Hilbert–Schmidt there. For every $\lambda\notin[m^2,\infty)$ the theorem proves absolute eigenvalue summability, convergence of the product to $d(\lambda)$ and analyticity of the product as a function of $\lambda$. It uses local equality with the analytic determinant and makes no choice of eigenvalue branches.

These hypotheses are separate from a model’s decay estimates. The transmission factorization $d=\prod_b X_b$ is a different identity, treated for the cyclic case in the [determinant guide](DETERMINANT_GUIDE.md). The [algebraic multiplicity guide](MULTIPLICITY_GUIDE.md) explains how that identity leads to the signed channel count.

## Reproduction

Use Python 3.11 or later, Git and elan. Run these commands from this directory. Keep the manifest in place.

```bash
lake exe cache get
lake build
python3 -u ../../code/check_affine_lean.py
```

To check the book links alone, run `python3 code/check_affine_lean.py --links-only` from the repository root. The book check compares names and source paths. Only the full build rechecks the proofs.

[verify.py](verify.py) checks the toolchain and all ten package revisions. It compiles the local libraries in dependency order into an empty directory, with one Lean thread per module and up to eight concurrent modules. Only that directory and the external packages are on the project import path. Auto-implicit variables are off and warnings count as errors.

The twenty-two `#print axioms` lists are checked against the declared public theorem names. The only permitted axioms are `propext`, `Classical.choice` and `Quot.sound`. The first two reports must match their saved text. The remaining reports must match their saved SHA-256 digests. Axiom checks concern the proofs of the Lean statements, including their explicit hypotheses.

[Lee–Yang report](audit.txt) · [Classical report](audit-classical.txt) · [Exact report](audit-exact.txt) · [Matrices report](audit-matrices.txt) · [Spectral report](audit-spectral.txt) · [Analysis report](audit-analysis.txt) · [Hirota and Jordan report](audit-proof.txt) · [Fluctuation report](audit-fluctuation.txt) · [Resolvent report](audit-resolvent.txt) · [Continuum report](audit-continuum.txt) · [Net count report](audit-net.txt) · [Determinant report](audit-det.txt) · [Spectrum report](audit-sheet.txt) · [Heat report](audit-heat.txt) · [Generation report](audit-generation.txt) · [Schatten report](audit-schatten.txt) · [Sector report](audit-sector.txt) · [Channel report](audit-channel.txt) · [Well report](audit-well.txt) · [Fredholm report](audit-fredholm.txt) · [Multiplicity report](audit-multiplicity.txt) · [Product report](audit-product.txt)
