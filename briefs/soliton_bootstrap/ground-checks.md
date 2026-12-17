# Stage 94 · Multiple poles from a folded diagram

> Use the `ground` group of the [runner](../soliton_bootstrap_scripts/README.md). Run code snippets from [the script directory](../soliton_bootstrap_scripts/ground).

15 December 2026 · Codex (GPT-6)

Start with the [rule, proof, assumptions and worked examples](ground.md). The [g₂ block test](block.md) follows a 512 through another scattering. Both physical presentations give order five and an 841-dimensional image. A first-singlet scalar accounts for their different leading coefficients. This stage continues the mathematical programme of [91](../soliton_bootstrap.md) after the [second singlets](second-checks.md) and the [f₄ quintics](quintic.md).

## Using the prediction

[rule.py](../soliton_bootstrap_scripts/ground/rule.py) uses only Python's standard library. From this folder run the following example.

```python
from rule import Model
f = Model("F")
z = f.names.index("Z")
print(f.family(z, z, 8, 0))
# [(None, 0, 3), (2, 2, 4), (4, 4, 5), (6, 6, 3), (8, None, 2)]
print(f.order(z, z, 8, 4), f.affine(z, z, 8, 4))
# 5 (('Z', 4, 0),)
```

Here $t=d\,w/2+\ell/(2e)$. The model uses zero-based path indices, with names ordered from short to long. The family intervals are inclusive on the progression of step `f.period(i,j)` in $\ell$, with `None` for infinity. `affine` uses the actual $\ell$ and returns tuples (name, slot, offset) relative to the low leg. The physical strip is a separate restriction. `Model("B",N)` describes $c_N^{(1)}$, and `Model("C",N)` describes $b_N^{(1)}$. Classical ranks are left in factorized form. `word` accepts lists of ((node, sheet), slot) for a single algebraic component of width less than $h$. See §6 of the report before applying this operation to scattering.

The machine-readable predictions [G.csv](../soliton_bootstrap_scripts/results/G-ground.csv) and [F.csv](../soliton_bootstrap_scripts/results/F-ground.csv) contain 56 and 308 constant-order intervals. Each interval uses residue modulo $2e$ to make the affine offsets unambiguous. For a numerical coupling retain only points with $0<t<T$. The rows describe both orientations. Every translate in that interval and the physical strip has the stated rank. The CSV field `n` is the right-tail count, set to zero beyond the terminal gap. Traces for individual examples are in [predict.py](../soliton_bootstrap_scripts/ground/predict.py).

## Evidence and limitations

| Script | Check |
|---|---|
| [predict.py](../soliton_bootstrap_scripts/ground/predict.py) | Rebuild the tables, compare interval cutoffs with pointwise evaluations and print intermediate reflection vectors. |
| [check.py](../soliton_bootstrap_scripts/ground/check.py) | [Exact checks](../soliton_bootstrap_scripts/ground/check.py) against ordinary ADE walks, interior mesh elimination, nonresonance, phase reversal, crossing, upper and lower tails, the peak formula and both classical paths through rank 12. The 1,489 ordered contacts in [34](../soliton_bootstrap_scripts/cluster) include $A_4,D_4,D_5,D_8,E_6,E_7,E_8$. |
| [check.py](../soliton_bootstrap_scripts/ground/check.py) | The [archived physical inventory](../soliton_bootstrap_scripts/divisors/sqrt11-poles.csv) gives 2,007 distinct open-strip positions after including crossing at $\sqrt{11}$. Equality of dictionaries checks absences too. Counts at orders 1 through 5 are 1,530, 361, 108, 4 and 4. I also summed the 217 measured weight sectors of [05](../soliton_bootstrap_scripts/data/f4_ranks.csv) and compared all ten ranks and the 60 [formal translates](../soliton_bootstrap_scripts/data/f4_orders.csv). Those are comparisons with earlier work. |
| [inverse.py](../soliton_bootstrap_scripts/ground/inverse.py) | [Inverse test](../soliton_bootstrap_scripts/ground/inverse.py) on the physical inventory. The calculation reads the two tails at fixed intercepts, assigns zeros at missing sites and uses only the $E_6$ graph and sheet convention. It recovers all 132 ordered denominator multiplicities and head labels in the cluster table without constructing $P$. The mesh and compatibility check also covers every four-letter multiset with repetitions in both components on $[0,h-1]$ for $D_4$ and $E_6$, respectively 2,730 and 164,502 tests. This last check is combinatorial. |
| [triality.py](../soliton_bootstrap_scripts/ground/triality.py) | [26 numerical tests](../soliton_bootstrap_scripts/ground/triality.py) of full $AA$ and $VA$ Laurent coefficients using the independently solved [8](../soliton_bootstrap_scripts/triality/generators.py) and its [scalar](../soliton_bootstrap_scripts/triality/fusion.py), at $w=\sqrt{17},\sqrt{23}$. No precomputed fused operators. |
| [affine.py](../soliton_bootstrap_scripts/ground/affine.py) | [Affine check](../soliton_bootstrap_scripts/ground/affine.py) repeats the 26 tests and additionally constructs intertwiners at $\ell=2$ for all three contacts at both couplings. |
| [cubics.py](../soliton_bootstrap_scripts/ground/cubics.py) | [Affine test](../soliton_bootstrap_scripts/ground/cubics.py) for two F $YY$ cubics at $w=\sqrt7,\exp(1)$. Uses the underlying [27](../soliton_bootstrap_scripts/first/braid.py) and the sparse matrix utilities of [92](second.md) and [93](quintic.md). |
| [block.py](../soliton_bootstrap_scripts/ground/block.py) | The [two presentations](block.md) of the G block at [$\sqrt{17}$](../soliton_bootstrap_scripts/ground/block.py) and [$\sqrt{23}$](../soliton_bootstrap_scripts/ground/block.py), including absolute scalar and two-sided order tests. |

### G matrix method

Fuse the rank-29 image of the checked $VV$ map at gap $w$, using an orthonormal basis of the image. Apply the two or four constituent braids to the embedded inputs before projecting. I integrated $\eta^p S(t+\eta)$ on a circle of radius $0.003$ with ten points and checked the next negative moment. The largest relative leakage after dividing by the radius was below $2.1\times10^{-9}$. Scaling the norms between displacements $10^{-4}$ and $10^{-5}$ gave exponents within $0.0011$ of the integer predictions. The singular spectra distinguish ranks 29, 512 and 64 across translates of different order.

For the additional affine tests, start with the unique maximal line of $10H_1+H_2$ in the proposed representation and in the measured image. Grow an orthonormal basis in the former using all $E_i,F_i$ and transport the same linear combinations in the latter. The full map must be nonsingular onto the measured image and intertwine every generator. All six intertwiners have relative residual below $4.1\times10^{-10}$. A uniform evaluation shift by $1/11$ gives error above 0.30 on the same maps. This checks the mixed orientation as well as the two cubic images. The wrong-shift controls test sensitivity of the equations, without claiming a classification of possible isomorphisms.

### F matrix method

Let $F:Y\hookrightarrow V(-w/2)\otimes V(w/2)$ be the measured embedding. At either $t=4w+1$ or $3w+1/2$, let $H,A,K$ be the first nonzero terms of the full $VV$ maps at $t+w,t,t-w$ respectively. The four checked crossings $H,A,A,K$ have signed orders $0,1,1,1$. Factor $A=LQ$ and align its affine image with the original 27 or 79. Work with
$$
 R=(Q\otimes Q)H_{23}(F\otimes F),\qquad
 D=(F^\dagger\otimes F^\dagger)K_{23}(L\otimes L).
$$
The leading candidate is $DR$. The middle space carries the two aligned modules at $\pm w/2$ relative to the mean. In the 79 case shift the first factor by $-1/2$ with its sign intertwiner, absorbing inverse changes of basis in $L,Q$. Its separation becomes $w+1/2$ and its centre becomes $-1/4$. Hence the tested middle submodule $E$ is the previously constructed $Y(0)$ or $Z(-1/4)$.

The rank argument follows [93, §2](quintic.md). Test that the annihilator of $E$ in the middle dual is invariant, generated by its top covector and killed by $R^{\mathsf T}$ on that generator. It follows that $R$ lands in $E$. Its transpose on the top functional of $E$ is nonzero. The corresponding weight line in the image of $R$ is simple and generates $E$, hence $R$ surjects there. On this line the unprojected left map lies in both external $Y$ embeddings and is nonzero. Cyclicity extends the inclusion to $E$. The top dual generates the dual module, so the projected map is injective there. These are numerical generation and intertwining tests in spaces up to $79^2$ in the middle. They avoid a dense $378^2$ square matrix.

The aligned affine errors were below $1.1\times10^{-12}$, while shifting the target by $1/8$ gave 0.765. The full four-parent map on a nonzero input column agreed with the factorization to $7\times10^{-14}$ relative error or better. The two-sided average of $\eta^3 S(t+\eta)$ at $\eta=\pm10^{-5}$ agrees with that column to $4\times10^{-8}$ or better. These checks determine the cubic order by factor counting, nonvanishing and scaling.
