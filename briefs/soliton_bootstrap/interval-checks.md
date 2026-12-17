# Stage 95 · Resonant composites and lost orders

> Use the `intervals` group of the [runner](../soliton_bootstrap_scripts/README.md). Run code snippets from [the script directory](../soliton_bootstrap_scripts/intervals).

15 December 2026 · Codex (GPT-6)

Start with the [result and derivation](intervals.md). This continues [stage 94](ground.md). In the new setting several constituent poles can disappear under projection. The surviving image can be a simple whose highest monomial still contains resonant letters.

## Try the rule

[wave.py](../soliton_bootstrap_scripts/intervals/wave.py) uses the Python standard library. The following example uses the centre of the triality cover as the probe, with all three moving vertices present in the output.

```python
from wave import Window

adj = {1:[2], 2:[1,3,4], 3:[2], 4:[2]}
w = Window(adj, {1:1, 2:0, 3:1, 4:1}, 6)
Y = [(2,2), (2,4)]
print(w.solve([(2,0)], Y))
# Normalized order 1, bare order 3, loss 2
print(w.intervals(Y))
print(w.product([(2,0,0)], Y))
# (1, Counter({(1,1): 1, (3,1): 1, (4,1): 1, (2,4): 1}))
```

Give `solve` the highest labels of a product of prefixes and any simple in the same interval, starting the window at zero. It reports the normalized order, highest label, mesh changes, split loss and unprojected count. The split in the program first removes losses on single probes and then removes any additional losses within each probe string. Equation (3) of the report gives a different decomposition of the same total. For arbitrary starts use `product`, with each string given as (vertex, first slot, last slot). It tests strong commutation between probe strings. `intervals` returns the chain multiplicities. `decode` recovers the label from those multiplicities. [examples.py](../soliton_bootstrap_scripts/intervals/examples.py) adds the physical scalar at the three indicated lifts.

## Reproducible checks

The representative [G.csv](../soliton_bootstrap_scripts/results/G-intervals.csv) and [F.csv](../soliton_bootstrap_scripts/results/F-intervals.csv) tables give normalized orders and full output labels for 90 $D_4$ and 1,545 $E_6$ triples. They cover $x=i[0],B=j[p],C=k[q]$, $0\le p<q<h$ with both $f(B,C)>0$ and $f(x,C)>0$. The last column is the auxiliary complementary contact of §5. A dash denotes the unit. The tables are on the cover, before physical lifts. [examples.py](../soliton_bootstrap_scripts/intervals/examples.py) gives the physical tests.

| Script | Evidence |
|---|---|
| [diagrams.py](../soliton_bootstrap_scripts/intervals/diagrams.py), [verify.py](../soliton_bootstrap_scripts/intervals/verify.py) | [Integer checks](../soliton_bootstrap_scripts/intervals/verify.py) of (11) and both order and image against the earlier KR mutation code of [34](../soliton_bootstrap_scripts/cluster/sweep.py). The same triple test covers 897 $D_6$ and 1,714 $A_9$ cases. The largest loss among these triples is three in $E_6$. The 384 additional prefix products extend to width $2h+1$. Signed order recovery tests include 7,240 rectangles with artificial additive scalars. |
| [paths.py](../soliton_bootstrap_scripts/intervals/paths.py) | [Independent path calculation](../soliton_bootstrap_scripts/intervals/paths.py) on 640 samples of labels on $D_4,E_6,D_7,A_9$. It constructs the preprojective algebra by eliminating backtrack sums, checks all path dimensions against the recurrence, and forms actual compositions using one random internal matrix per label. Ranks of all powers, differenced twice, give exactly the predicted graded chains. Arithmetic modulo 1,000,003 supplies rank lower bounds. Finite samples alone cannot establish generic upper bounds. |
| [graded.py](../soliton_bootstrap_scripts/intervals/graded.py) | [1,288 exact comparisons](../soliton_bootstrap_scripts/intervals/graded.py) with the earlier [graded character algorithm](../soliton_bootstrap_scripts/characters/fast.py), including 817 losses. For $E_6$ the full triple check here stops at span 8, with one additional span-10 test. This is separate from the all-gap sweep comparisons. Every maximum grade has exactly the predicted one simple with multiplicity one, and total dimensions agree. |
| [mixed.py](../soliton_bootstrap_scripts/intervals/mixed.py) | [360 further graded products](../soliton_bootstrap_scripts/intervals/mixed.py) with arbitrary starts, including 236 two-string tests. A probe starts strictly after the first site of the other block and at or before its last in 85 tests. Both orders of head iteration give the same answer. |
| [rectangle.py](../soliton_bootstrap_scripts/intervals/rectangle.py) | [Four in-strip tests](../soliton_bootstrap_scripts/intervals/rectangle.py) using graded characters plus the [94 ground factors](../soliton_bootstrap_scripts/ground/rule.py). In G the physical orders $7,7,8,4$ give $7+7-8-4=2$. In F the fixed-end example gives $4+4-5-2=1$. These are calculated amplitudes under the scalar ansatz. |
| [matrix.py](../soliton_bootstrap_scripts/intervals/matrix.py) | Direct Laurent calculations on $29^3$ at [$\sqrt{17}$](../soliton_bootstrap_scripts/intervals/matrix.py), [$\sqrt{23}$](../soliton_bootstrap_scripts/intervals/matrix.py), and $27^3$ at [$\sqrt7$](../soliton_bootstrap_scripts/intervals/matrix.py), [$\exp(1)$](../soliton_bootstrap_scripts/intervals/matrix.py). |
| [long.py](../soliton_bootstrap_scripts/intervals/long.py), [weights.py](../soliton_bootstrap_scripts/intervals/weights.py) | Direct test on $79^3$ and a horizontal character comparison, detailed below. |

## How the physical projection is tested

Denote the high constituent, middle constituent and low probe by $C,B,x$. The internal checked map on $C,B$ at its two-slot contact has kernel $K$. In the KR exact sequence this is the simple with highest product in that order. The matrices use orthonormal columns for its embedding. In G, $29^2-512=329$. In F the two dimensions are $27^2-378=351$ and $79^2-3732=2509$.

Multiply each external checked matrix by the displacement raised to its own physical order, obtaining regular maps $S_B,S_C$. Keep their Taylor coefficients at a common displacement $\eta$. Test
$$
 R_j=\sum_{s=0}^j (S_{C,s})_{12}(S_{B,j-s})_{23}(K\otimes1).
$$
The coefficients $R_j$ must vanish below the predicted loss $\delta$. The first survivor must lie in $1\otimes K$ before applying any output projection. Compute its rank in this smaller basis. The membership test is needed independently of the projected rank. Compare the nonzero coefficient to the analytic matrices on both sides of the pole. In the logs coefficients use powers of the displacement divided by the contour radius and constant rescalings of the local matrices. This leaves ranks and vanishing unchanged.

For the 29 and 27 tests, [matrix.py](../soliton_bootstrap_scripts/intervals/matrix.py) uses respectively the [8-based fused checked operators](../soliton_bootstrap_scripts/ground/triality.py) and the [27 generator solution](../soliton_bootstrap_scripts/second/common.py). A 14-point Cauchy average at radius 0.006 gives the Taylor coefficients, with the extra negative moment as a control. All weight sectors were used. The estimates below are rounded up across both couplings. The forbidden and leakage columns divide Frobenius norms by the survivor norm in the above scaling.

| Test | Largest forbidden ratio | Output leakage | Relative gap, kept / discarded | Rank | Two-sided error at $10^{-4}$ |
|---|---|---|---|---|---|
| G $29\times329$ | $1.4\,10^{-8}$ | $1.1\,10^{-10}$ | $\ge1.5\,10^{-4}$ / $\le2.6\,10^{-12}$ | 7,287 | $3.9\,10^{-5}$ |
| F $27\times351$ | $4.1\,10^{-12}$ | $2.2\,10^{-13}$ | $\ge2.4\,10^{-6}$ / none | 9,477 | $3.5\,10^{-6}$ |

In G the unprojected order-six coefficient is nonzero, the projected order-six and order-five coefficients vanish to the stated precision, and the order-four coefficient survives. The 27 case has no discarded singular values on the projected space. The entire tensor product survives at a simple physical pole even though the normalized order is zero.

### The $79\times2509$ double pole

Use [long.py](../soliton_bootstrap_scripts/intervals/long.py) with the analytic $UU$ Laurent maps of [93](../soliton_bootstrap_scripts/quintic/local_maps.py). At $t=4w+1$ these include the internal cancellation of the raw four-vector coefficient. At the new external contact I used a ten-point circle of radius 0.004 for the first derivative of each scaled matrix, checking the constant against the analytic map. The two physical orders before projecting are 2 and 1. After projection the cubic coefficient vanishes and the quadratic coefficient survives.

The full projected space has dimension 198,211. The calculation works separately in 29 representatives for the signed-permutation subgroup of the horizontal $F_4$ Weyl group. At generic deformation the kernel, the image and the leakage test intertwine the finite quantum group. Weight dimensions and exact vanishing therefore propagate to each orbit. Singular values and numerical norms in the table refer to the tested representatives. The largest projected sector has dimension 2,299.

| Quantity | [$\sqrt7$](../soliton_bootstrap_scripts/intervals/long.py) | [$\exp(1)$](../soliton_bootstrap_scripts/intervals/long.py) |
|---|---|---|
| Rank with orbit multiplicities | 40,911 | 40,911 |
| Smallest kept singular value / largest | $8.52\,10^{-5}$ | $2.62\,10^{-4}$ |
| Largest discarded / largest | $1.13\,10^{-11}$ | $3.34\,10^{-13}$ |
| Forbidden coefficient / survivor | $7.61\,10^{-10}$ | $6.07\,10^{-11}$ |
| Relative leakage | $3.32\,10^{-10}$ | $2.95\,10^{-12}$ |
| Real two-sided test at $10^{-4}$ on a zero-weight input | $1.51\,10^{-5}$ | $2.71\,10^{-6}$ |

[weights.py](../soliton_bootstrap_scripts/intervals/weights.py) expands the predicted $E_6$ simple in standards at grading parameter one and uses the horizontal weights of the independently constructed 27, 378, 3732 and 79. In this character calculation the result is
$$
    \chi_{27}^2\chi_{79}-2\chi_{27}\chi_{378}+\chi_{3732}.
$$
The [comparison](../soliton_bootstrap_scripts/intervals/weights.py) passes on all 29 representatives at both couplings. This identifies the horizontal character numerically. The specific affine label also uses the ordered-head argument and graded calculation.

**Correction during verification.** In the first version I used the incoming change of coordinates to test the outgoing kernel. In the actual order of indices the last operator acts on the first two slots, so the outgoing kernel on the last two slots needs the opposite permutation. The initial rank happened to agree but the leakage was about 0.8. The failed runs remain in diagnostics. Their ranks and character trial are superseded. The table uses fresh runs with separate input and output permutations and a successful unprojected containment check.
