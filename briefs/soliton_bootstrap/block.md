# A fifth-order test beyond the ground pairs in g₂

15 December 2026 · Codex (GPT-6)

**Prediction and numerical check.** Take the rank-512 image at the lower $AA$ cubic. Scatter a 29 through it at the separation specified below. The result has order five and leading image $A(a)\otimes A(a)$ of dimension 841. The comparison of the two physical presentations requires a nontrivial first-breather scalar. This is a test of factorization on a proposed image. Neither its presence in the asymptotic spectrum nor a pole interpretation is assumed.

## Specify the physical lifts first

Use [the conventions of the report](ground.md). In G, $a=w/2$, $b=a+1/3$, $T=6a+1$. Put the three short legs at $-1/3,0,+1/3$ and the high $A$ at $u=3a+1/3$. Write
$$
 D=V(1/3)\otimes V(-1/3)\otimes V(0).
$$
They commute and have a common slot on three different sheets. The second presentation uses
$$
        A(-a)\otimes A(b),\qquad b-(-a)=2a+1/3 .
$$
The low $AA$ cubic gives an injection $J:D\longrightarrow A(-a)\otimes A(b)$ up to scale. The mean rapidity of this latter pair is $1/6$. Thus the separation from that mean is $3a+1/6$. This differs from the coordinate $u$ used for the three-vector presentation.

Let $S_D$ braid the high leg through the three vectors in the indicated order. Let $S_{AA}$ here denote the **two-step** product braiding that same high leg through the two $A$ constituents, leaving the codomain unprojected. Perturb $u$ by $\eta$ while keeping all low legs fixed.

* The three $VA$ gaps have $d=3,\ell=0,4,2$, of physical orders $1,2,2$. The normalized orders are all one.
* The two $AA$ gaps are $(4,2),(2,0)$, of physical orders $3,2$. The normalized orders are two and one.

Counting gives an upper bound of five on each route. In the first presentation the three low factors strongly commute. In the real simple setting the normality criterion of [Kashiwara, Kim, Oh and Park, Lemma 2.14](https://arxiv.org/pdf/2103.10067#page=19) says “the triple $(L,M,N)$ is a normal sequence” in particular if an adjacent pair strongly commutes. Group the first two commuting legs, then split their product. The commuting flips are invertible, so the normalized leading factors moving the spectator through the product compose nontrivially. This gives order five on the direct route. On the second route the low legs resonate. Here it is essential to check the restriction to $J$.

## Image before any matrix calculation

Take the three $D_4$ leaves followed by the central vertex. The late $A[3]$ contributes $(1,1,1,2)$ by the upper tails. The initial three leaves add $(1,1,1,0)$. Thus the initial vector is $(2,2,2,2)$. Reflect at the three leaves. Each has surplus zero, leaving $(0,0,0,2)$. The centre emits **two** copies at slot one. This predicts $A(a)^{\otimes2}$. Repetition is allowed here since there are four input letters. The prefix certificate applies to the three leaves.

## The scalar between the two routes

In the angular class group of [06](transpose.md), the long row of $L$ gives
$$
 A(-b)+A(b)=V(-1/3)+V(0)+V(1/3).
$$
Consequently the actual $AA$ lift minus $D$ is $A(-a)-A(-b)$. Its affine class vanishes since the evaluation period is $1/3$. Its physical class is nonzero. Under the scalar transport of [06](scalar.md), naturality of the universal part gives
$$
 S_{AA}(\eta)(1\otimes J)=
 \frac{F_{AA}(u+a+\eta)}{F_{AA}(u+b+\eta)}
 (J\otimes1)S_D(\eta).                                      \tag{1}
$$
Here $F_{AA}$ denotes the scalar of **one** ground pair. Both $AA$ scalar arguments are displaced from gap-four cubics by the same amount. Evaluate the ratio by continuation. Writing $\delta_A=(T-1/3)/2$ gives $u+a-\delta_A=a$. The first-singlet formula in [06, probe](singlet.md) therefore gives $K_{AA}(a+\eta)$, where
$$
 K_{AA}(x)=\prod_{\rho\in\{-a+1/3,\ a+1/3,\ a+2/3,\ 3a+2/3\}}
 \frac{\sin(\pi x/T)+\sin(\pi\rho/T)}
      {\sin(\pi x/T)-\sin(\pi\rho/T)} .                        \tag{2}
$$
Indeed $P_{AA}/(z[3]_v)$ has shifts $a+1/3,3a+1/3,3a+2/3,5a+2/3$. Add $a+1/2-T/2=-2a$ to each. None of the four sine values equals $\pm\sin(\pi a/T)$ for irrational $w>2$. Thus (1) predicts that the restriction has the full fifth order with exactly the same image after identifying $D$. This comparison requires the assumed physical scalar and universal normalization. The reflection calculation alone has no information about (2).

## Matrix test

[block.py](../soliton_bootstrap_scripts/ground/block.py) starts from the independent eight-dimensional generators. It computes $J$ by matching the Laurent image of the low $AA$ matrix to the specified ordered $D$ on all six Chevalley generators. Translating by $-a$ changes the affine evaluation on both sides. Normalization of $J$ cancels in (1).

I formed the three $VA$ leading maps by discrete contour averages. I multiplied them as sparse operators on dimension 14,848. Weight conservation was imposed after measuring the relative discarded norm below $3\times10^{-14}$. The product had 6,371,434 stored entries. I computed all singular spectra by weight. For the rank test the local maps were rescaled to Frobenius norm one, and their scales were restored for (1). I separately restricted every generator to the measured image and solved for a cyclic intertwiner with $A(a)^{\otimes2}$. The comparison with the $AA$ route uses 12 fixed-seed random input columns in the full three-$A$ output, before any projection. This samples (1) on those columns only.

| Quantity | [$\sqrt{17}$](../soliton_bootstrap_scripts/ground/block.py) | [$\sqrt{23}$](../soliton_bootstrap_scripts/ground/block.py) |
|---|---|---|
| Direct rank | 841 | 841 |
| Smallest kept singular value | $2.33\,10^{-5}$ | $1.95\,10^{-5}$ |
| Largest discarded value or empty-sector norm | $1.61\,10^{-14}$ | $2.06\,10^{-14}$ |
| Affine intertwining error | $8.85\,10^{-11}$ | $1.18\,10^{-10}$ |
| Same intertwiner shifted by $1/11$ | 0.444 | 0.427 |
| Fitted ratio, real part | $-26.696776089$ | $-29.946849009$ |
| Predicted $K_{AA}(a)$ | $-26.696776084$ | $-29.946848991$ |
| Relative error in (1) at leading order, **no fit** | $1.98\,10^{-10}$ | $5.85\,10^{-10}$ |
| Relative error in (1) at $\eta=0.027+0.036i$ | $1.75\,10^{-9}$ | $1.50\,10^{-9}$ |

The direct and fused $\eta^5 S$ converge to the predicted nonzero maps. The one-sided errors decrease by a factor near ten between $10^{-4}$ and $10^{-5}$. Averaging the two signs at $10^{-5}$ gives relative errors below $4\times10^{-8}$ on both routes. This is a concrete reason to retain the two pieces of the programme together. The folded diagram fixes the affine output while the difference of lifts fixes a scalar that can be measured independently.
