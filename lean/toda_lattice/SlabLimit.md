# The finite-interval covariance comparison

The target `Schedule.SlabDensities` from [SlabCriterion.lean](SlabCriterion.lean) is proved by `Schedule.all_densities` in [DensityLimit.lean](DensityLimit.lean). The verification uses [AuditInterval.lean](AuditInterval.lean). This account has not had independent review.

## Geometry and normalization

Use reference circumference one, $N=1/a$, $M=L/a$, interior spatial indices $1\le x<M$ and $d$ components. Take $t=1/(n+1)$ with $n\ge2$ and $k=\lfloor t/a\rfloor+1$. Eventually $k a\le1/2$ and $k<N$. The ket is at row zero and the bra at row $k$. Fix the two finite real mode vectors $v,u$ there. Pad by zeros for larger cutoffs.

For spatial mode $j=1,\ldots,M-1$ write
$$
 b_j(x)=\sqrt{2/M}\sin(\pi jx/M),\quad
 \omega_j=2\operatorname{arsinh}(\sin(\pi j/(2M))),\quad
 r_j=e^{-\omega_j},\quad \kappa_j=2\sinh\omega_j.
$$
These are the normalized columns of `Sine.basis`. Indeed the geometric sum of $e^{2\pi i jx/M}$ over $0\le x<M$ vanishes, so the sum of the squared sines is $M/2$. For a species with charge $q\in\mathbb R^d$ at $x$, its shift has components $p_j=b_j(x)q/\sqrt{\kappa_j}$. Put $D_h w=(r_j^h w_j)_j$ for integer $h\ge0$.

## Open and periodic covariances

The covariance from the free vacuum between two rows $h$ steps apart is
$$
 C_a(h;x,y)=\sum_j b_j(x)b_j(y)r_j^h/\kappa_j .
$$
In particular $\langle p,D_h p'\rangle=(q\cdot q')C_a(h;x,y)$. The periodic lattice Green function at separation $0\le h\le N$ is
$$
 G_a(h;x,y)=\sum_j\frac{b_j(x)b_j(y)}{\kappa_j}
       \frac{r_j^h+r_j^{N-h}}{1-r_j^N}.
$$
To verify the formula, the time operator at mode $j$ is $r_j+r_j^{-1}$ on the diagonal and subtracts both shifts. The displayed time factor without $1/\kappa_j$ solves the homogeneous recurrence for $0<h<N$. At the seam its image is
$$
 \frac{(r_j+r_j^{-1})(1+r_j^N)-2(r_j+r_j^{N-1})}{1-r_j^N}
 =\kappa_j.
$$
Completeness of the sine basis gives the inverse of the cylinder Laplacian. In particular the Wick diagonal used in `rowB` is the diagonal at every time.

Write $\Delta_a=G_a-C_a$. Its time numerator over the common denominator $1-r_j^N$ is $r_j^{N-h}+r_j^{N+h}$. For $0\le h\le k$ the absolute contribution of mode $j$ to $\Delta_a$ is bounded by
$$
 \frac{2e^{-j/(2L)}}{j(1-e^{-1/L})}.
$$
Indeed $\omega_j\ge a j/L$ gives $2/(M\kappa_j)\le1/j$, and $N-h\ge N/2$. This summable estimate includes $h=0$ and $x=y$. If $ah\to s$ and $ax,ay\to X,Y$, the limit of the summand is
$$
 \frac{\sin(\nu_jX)\sin(\nu_jY)}{L\nu_j}
 \frac{e^{-(1-s)\nu_j}+e^{-(1+s)\nu_j}}{1-e^{-\nu_j}},
 \qquad \nu_j=j\pi/L.
$$
This follows from $\omega_j/a\to\nu_j$ and $\kappa_j/a\to2\nu_j$. Extend absent modes by zero and use dominated convergence. The same estimates give $\|p_j\|\le\|q\|/\sqrt j$ and $p_j\to q\sin(\nu_jX)/\sqrt{L\nu_j}$ for fixed $j$. Only finitely many of these coordinates meet the endpoint vectors.

The Lean proofs use the weaker summable majorant obtained by dropping $1/j$ in the image bound. See [ImageIdentity.lean](ImageIdentity.lean), [DeltaLimit.lean](DeltaLimit.lean) and [ShiftLimit.lean](ShiftLimit.lean). The indices of modes in Lean start at zero. For finite lists, [ImageWick.lean](ImageWick.lean) proves the Wick substitution below and bounds the correction exponent, including the diagonal.

## Collecting a fixed Taylor order

For $l$ ordered particles at sites $(h_i,x_i)$ with charges $q_i$, shift vectors $p_i$ (now indexed by particle) and unrenormalized activities $\lambda_i$, put $\eta(h)=1$ for $0<h<k$, $\eta(0)=\eta(k)=1/2$, and zero elsewhere. Extend the integrand by zero whenever any $h_i$ lies outside $[0,k]$. For the remaining tuples let
$$
 \begin{aligned}
 A_a &= \|V_{a,0}\|^k\exp\langle u,D_kv\rangle,\\
 P_a &= \exp\left(-\sum_{i<j}(q_i\cdot q_j)G_a(|h_i-h_j|;x_i,x_j)\right),\\
 R_a &= \sum_i\bigl(\langle u,D_{k-h_i}p_i\rangle-
                         \langle v,D_{h_i}p_i\rangle\bigr)
       +\tfrac12\sum_{i,j}(q_i\cdot q_j)\Delta_a(|h_i-h_j|;x_i,x_j).
 \end{aligned}
$$
Then the desired density $f_a$ is the species sum of
$$
 \frac{A_a}{l!}\left(\prod_i\lambda_i\eta(h_i)\right) P_a e^{R_a}.
$$
The area factor $a^{2l}$ stays outside the sum over sites.

Here is the verification against `ordered`. Each of the $l$ differentiations chooses one half row, spatial site and species. In the list `blank k`, the two choices in step $r$ occur at $r,r+1$ for $0\le r<k$. Group by the actual time. The multiplicity for each particle is $2\eta(h_i)$, independently even for repeated choices. This cancels the $2^{-l}$ in `slabCoeff` up to the factors $\eta$. No ordering by time is imposed on the choices.

Process the resulting charges in increasing time. Just before particle $i$ the parameter is $D_{h_i}v+\sum_{j\text{ earlier}}D_{h_i-h_j}p_j$, by induction using $D_sD_t=D_{s+t}$. The shift formula subtracts its inner product with $p_i$ and also $\|p_i\|^2/2$ from the exponent. Two consecutive shifts at zero gap add exactly, by expanding the squared norm. Thus particles at equal times may be processed in any order. Pairing with the bra adds the positive $u$ terms. The total particle quadratic contribution is $-\frac12\sum_{i,j}(q_i\cdot q_j)C_a(|h_i-h_j|;x_i,x_j)$. Add $+\frac12\sum_i\|q_i\|^2G_a(0;x_i,x_i)$ from the Wick activities. Substitution of $C_a=G_a-\Delta_a$ gives exactly $P_a$ and the displayed correction, including its diagonal. This also checks the opposite signs of the two endpoint contributions.

## Passing to the limit

For fixed $l,u,v$ the estimates on $\Delta_a$ and $p_j$ bound $|R_a|$ by a constant depending only on these data, $L$ and the finite charge family. Also $A_a\le\exp(\|u\|\|v\|)$ and $0\le\eta\le1$. All terms are nonnegative. A mesh-independent constant therefore bounds the ratio to the periodic gas density wherever it is positive. When that density vanishes, every summand vanishes. This is the domination required in `dominated_slab`. Growth of the bound like $\exp(O(l^2))$ is harmless here. The separate Cauchy estimate in `half_bound` controls the Taylor tail.

At almost every tuple the points are distinct, spatially interior and off the two endpoint time slices. The latter have zero area by the Lebesgue representation of the time circle. The cell centres converge. Away from time zero, convergence on the circle gives convergence of representatives in $(0,1)$. Thus the time weights converge to the indicators of $(0,t)$. An excluded point eventually makes the density zero. Otherwise every pair of centres has time separation at most $ka$. The off-diagonal Green limit applies to $P_a$, the image estimate applies to all of $R_a$, and `test_limit` gives convergence of $A_a$. There are finitely many species assignments. This proves the required almost-everywhere convergence.

[SlabChange.lean](SlabChange.lean) and [SlabExpansion.lean](SlabExpansion.lean) prove the same exponent by induction on the list, adding one charge to any chosen half row. [OrderedSum.lean](OrderedSum.lean) and [IntervalSum.lean](IntervalSum.lean) give the quadrature including the multiplicities and the factorial. [RatioBound.lean](RatioBound.lean) and [IntervalPoint.lean](IntervalPoint.lean) prove the bounds and limits used above.

The comparison and cell limits hold for every finite charge family. The squared charge bound $4\pi$ enters when applying the integrable periodic majorant. The strict inequality holds for Toda charges when $\beta^2<2\pi$ and $\lVert\alpha_j\rVert^2\le2$. [FullHamiltonian.lean](FullHamiltonian.lean) gives the full-sequence limit and identifies the evolution across schedules at the same length by [interleaving](Interleave.lean). This argument does not identify thermal traces of the limiting interacting semigroup with periodic correlation functions.
