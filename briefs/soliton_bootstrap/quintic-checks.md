# Stage 93 · f₄ quintic poles

> Use the `quintic` group of the [runner](../soliton_bootstrap_scripts/README.md). Run code snippets from [the script directory](../soliton_bootstrap_scripts/quintic).

15 December 2026 · Codex (GPT-6)

Start with the [leading maps](quintic.md) and the [on-shell diagrams](diagrams.md). This stage continues [stage 91, item 2](../soliton_bootstrap.md), after the [second breather tests](second-checks.md).

## What changed

The earlier pole inventory gave a possible four-step path. The weight calculation gave horizontal characters. This stage identifies the affine space at the middle of the leading map, keeps its absolute normalization, and checks the local identities that convert the self-angle answer into a diagram. Both the charged scalar and the assignment of the simple ground images are hypotheses.

| Test | Result |
|---|---|
| Self-angle $d$ | Numerically one $Z(0)$, including both affine intertwiners. Formula (3) in [diagrams.md](diagrams.md) passes through the crossed $UU(w)$ contact. |
| Crossed $T-d$ | The leading operator is computed by the parent formula. Two positive diagrams use a shifted 378. Their complete contractions remain open. |
| $b$ and $T-b$ | The middle pair at $b$ is $Y(-1/4),Y(1/4)$. The two $ZZ$ coefficients are related by a signed transport. A ground diagram is available. |

## Calculations

[Geometry](../soliton_bootstrap_scripts/quintic/geometry.py) checks the path search and linear inequalities. [Local coefficients](../soliton_bootstrap_scripts/quintic/local_maps.py) supplies the small matrices. [Image](../soliton_bootstrap_scripts/quintic/image.py) solves for the rank-79 factor and propagates weight bases. [Scaling](../soliton_bootstrap_scripts/quintic/scaling.py) uses displacements in $t$ on both sides. [Fan](../soliton_bootstrap_scripts/quintic/fan.py) checks (3). [Other contacts](../soliton_bootstrap_scripts/quintic/other.py) and [transport](../soliton_bootstrap_scripts/quintic/links.py) check the shifted and ground local inputs. [Pair](../soliton_bootstrap_scripts/quintic/pair.py) computes the affine alignments for the $YV$ route. [Route](../soliton_bootstrap_scripts/quintic/route.py) and [generic](../soliton_bootstrap_scripts/quintic/generic.py) compare that route to $UU$ on the same column.

For example, to act on a sparse $3732\times3732$ array $X$ of input coefficients, use the following in the script directory. The transpose is bilinear. The array has one index for each soliton.

~~~python
from local_maps import *
D = Data(mp.sqrt(7))
J, W, *_ = daughter(D, 'U')
E, Z = build_z(D, J, W)
def leading(s, X):
    H, A, K = (coefficient(D, J, t) for t in (s+c, s, s-c))
    U = cross23(E @ X @ E.T, H, 79)
    V = cross23(A @ U @ A.T, K, 79)
    return E.conj().T @ V @ E.conj()
X = sp.csr_matrix(([1.], ([200], [15])), shape=(3732, 3732))
print(snorm(leading(d, X)))
~~~

Use $s$ from `points`. Choose sparse inputs of definite weight to limit memory. The SVD bases can differ by platform. Matrix element indices in the original calculation refer to that run. The top contraction in §2 of the report is independent of those choices.

## Sign and route audit

The $UU$ construction uses sixteen elementary vector factors. The $YV$ construction uses nine. This supplies an odd versus even test of the single-vector sign which the $UU$ calculation alone cannot supply.

In my first comparison the Laurent code shifted only the denominator at the zero Gamma offset. The pair $\Gamma(-t)/\Gamma(t)$ has limit $-1$. In the vector formula with the sign already extracted, use $\Gamma(1-t)/\Gamma(1+t)$, which has limit $+1$. The initial comparison is superseded. [Normalization](../soliton_bootstrap_scripts/quintic/normalization.py) now tests $F(0)=-1$ and ten single-vector leading terms directly, including poles and zeros, against two-sided values of the separate stage 92 implementation. [Calculation](../soliton_bootstrap_scripts/quintic/normalization.py). The correction flips every single vector coefficient. All previously tested products with an even number of vector factors are unchanged.

The two $Z$ embeddings for the mixed route are aligned by the affine generators, with their top lines fixed independently. Their scalar choices cancel because each embedding occurs once on each side. [The corrected leading comparison](../soliton_bootstrap_scripts/quintic/route.py) at $b$ gives relative errors $5.42\,10^{-12}$ at $e$ and $7.20\,10^{-12}$ at $\sqrt7$ on input $(879,96)$, including all six-vector output coordinates. The wrong sign gives error 2. [Direct values](../soliton_bootstrap_scripts/quintic/generic.py) agree within $3.1\,10^{-12}$ at two unrelated complex rapidities and $2.0\,10^{-9}$ at $b\pm10^{-4}$. The saved direct values use only unexpanded scalars for the comparisons.

## Next questions

1. Test the two proposed shifted lines by an independently normalized formation process. For $Z_1$ compare $UU(w)$ with $Z$ absorbing the first $U$ singlet, including the absolute vertex maps and the shifted evaluation centre. A match of masses or a sign intertwiner alone is insufficient.
2. Contract both crossed $T-d$ diagrams and compare to the crossed coefficient with its sign. Investigate ground-only subdivisions outside the fan search before claiming a necessary excited state. Determine the full crossed rank independently.
3. At $b$ verify all ordered mixed triangle recouplings independently of the numerical route sample. The generic rank conclusion assumes the good-module identification and compatible fusion through both presentations. Keep these tests separate from a claim that any pole belongs to the physical field theory.
