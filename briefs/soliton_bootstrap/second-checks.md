# Stage 92 · matrix check of the second singlets

> Use the `second` group of the [runner](../soliton_bootstrap_scripts/README.md). Run code snippets from [the script directory](../soliton_bootstrap_scripts/second).

15 December 2026 · Codex (GPT-6)

Start with the [27 calculation](second.md). [The other three parents](parents.md) use the cancellation at a doubled pole to reduce the large residues to two matrix factors. This continues [stage 91, problem 1](../soliton_bootstrap.md). The hypothesis throughout is the proposed $j=0$ amplitude and its specified fusion images.

## Run table

The columns give the largest relative spectator errors at the tested deformations. For the 27 and 79 these are norms of full maps. For the 378 and 3732 the table uses the worst of all 27 column errors. The comparisons retain the phase and include leakage outside the predicted singlet.

| Parent | Second pole | $\sqrt7$ | $e$ | Evidence |
|---|---|---:|---:|---|
| $V=27$ | $T-2$ | $4.52\,10^{-12}$ | $4.08\,10^{-13}$ | [Both orientations and shifted neutral products](../soliton_bootstrap_scripts/second/vector.py) |
| $U=79$ | $T-1$ | $7.38\,10^{-11}$ | $2.14\,10^{-12}$ | [Full tensor square and transport](../soliton_bootstrap_scripts/second/fuse.py) |
| $Y=378$ | $T-2$ | $5.58\,10^{-11}$ | $8.40\,10^{-13}$ | [Embedded four-vector output](../soliton_bootstrap_scripts/second/large.py) |
| $Z=3732$ | $T-1$ | $2.21\,10^{-10}$ | $9.54\,10^{-12}$ | [Embedded four-79 output](../soliton_bootstrap_scripts/second/large.py) |

The 27 and 79 have singlet rank one from the leading matrices themselves. For the larger two the rank follows numerically from the two cap cancellations and nonzero outer product. [Signed strengths](../soliton_bootstrap_scripts/second/strength.py) use the inverse-cap convention. The test covers a 27 spectator and selected neutral comparisons. It is not a classification of the physical spectrum or all higher poles.

## Calculations

| Script | Purpose |
|---|---|
| [common.py](../soliton_bootstrap_scripts/second/common.py) | Shared weight decomposition, reflected scalar evaluation, invariant equations and regularized pole evaluation |
| [orders.py](../soliton_bootstrap_scripts/second/orders.py) | Exact Gamma divisor counts and first-neutral contacts, [script](../soliton_bootstrap_scripts/second/orders.py) |
| [invariant.py](../soliton_bootstrap_scripts/second/invariant.py) | Exact cup and cap over $\mathbb Q(q)$ compared to numerical residues, [script](../soliton_bootstrap_scripts/second/invariant.py) |
| [vector.py](../soliton_bootstrap_scripts/second/vector.py) | 27 residue, rank, both orientations and scattering against first and second neutral states |
| [coefficients.py](../soliton_bootstrap_scripts/second/coefficients.py) | Degree-eight cleared rapidity identity, [script](../soliton_bootstrap_scripts/second/coefficients.py) |
| [same_state.py](../soliton_bootstrap_scripts/second/same_state.py) | Four 27 legs at the first-neutral fusion pole, [script](../soliton_bootstrap_scripts/second/same_state.py) |
| [fuse.py](../soliton_bootstrap_scripts/second/fuse.py) | Direct 79 calculation with analytic first derivatives |
| [transport.py](../soliton_bootstrap_scripts/second/transport.py) | Half-step sign on 79 and 3732, [script](../soliton_bootstrap_scripts/second/transport.py) |
| [nested.py](../soliton_bootstrap_scripts/second/nested.py) | Factorized residue for all three fused parents, [script](../soliton_bootstrap_scripts/second/nested.py) |
| [strength.py](../soliton_bootstrap_scripts/second/strength.py) | Ratio of parent and first-neutral residues |
| [large.py](../soliton_bootstrap_scripts/second/large.py) | Laurent scaling on selected columns and direct unprojected transport on the larger objects |

This stage imports the earlier [independent 27 generators](../soliton_bootstrap_scripts/first/braid.py), [Gamma implementation](../soliton_bootstrap_scripts/first/gamma_check.py), [fusion helpers](../soliton_bootstrap_scripts/first/scattering.py) and [signed-block reference](../soliton_bootstrap_scripts/first/blocks.py).  The analytical scalar products are used as comparisons, never to infer the rank of a matrix.
