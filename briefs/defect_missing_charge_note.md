---
title: "Type-I defects and the missing topological charges of $a_3^{(1)}$"
author: Gustav Delius
date: 17 December 2026
geometry: margin=2.5cm
fontsize: 11pt
colorlinks: true
---

## Summary

For species 2 of $a_3^{(1)}$, a type-I defect connects the two classically reached topological charges with the four missing ones, but it does not create the missing states. Corrigan and Zambon suggested in 2007 and 2009 that defects may be part of the explanation of the missing charges; this note tests that suggestion on the first case where charges are missing.

- **Transmission.** In the fused transmission matrix of the $\mathbf 6$, every classically forbidden entry joins a reached charge to a missing one. None vanishes, and relative to the dominant entry each is exactly $e^{-\omega|\theta-\theta_d|}$.
- **Resonance.** The scalar factor has a ladder of resonance poles starting at $\theta_d - i\pi/(4\omega)$. The residue has rank 3, and on resonance the decay into missing charges is of order one for every $\omega$.
- **Classical pair.** A type-$\mathrm I_-$ and a type-$\mathrm I_+$ defect at $\theta_c \pm i\pi/2$, each with a class-1 jump, carry exactly the energy, momentum and topological class of a species-2 soliton, missing weights included. Unfrozen, the pair becomes two species-1 solitons at the fusing angle.
- **Reading.** The suppression $e^{-\omega|\theta-\theta_d|}$ is a tunnelling exponent onto the absorbed defect. It is not the action of a configuration that carries a missing charge.

## Setting and conventions

Species 2 of $a_3^{(1)}$ transforms in $\Lambda^2\mathbb C^4$, the $\mathbf 6$. Write its weight $e_a + e_b - \tfrac12(1,1,1,1)$ as $\{ab\}$. A single classical species-2 soliton carries only $\{13\}$ and $\{24\}$ (McGhee 1994). The four cyclically adjacent pairs $\{12\}$, $\{23\}$, $\{34\}$, $\{14\}$ are missing.

- **Coupling.** $\omega = 4\pi/\beta^2 - 1$ and $q = -e^{-i\pi\omega}$.
- **Defect.** The defect rapidity is $\theta_d$, with $\sigma = e^{-\theta_d}$, and $u = \theta - \theta_d$.
- **Vector solitons.** The type-$\mathrm I_-$ matrix of the vector solitons acts on $V \otimes W$, with $W$ the infinite-dimensional module of the defect. It has the two kinds of entry of Corrigan and Zambon (2009, eq. (5.8)), diagonal and one-step, the second weighted by
  $$
  X = e^{\omega(\theta-\theta_d-i\pi/2)} .
  $$
- **Numerics.** All runs use irrational $\omega$ ($\sqrt 2$, $e/2$ and shifts of them), so $q$ is never a root of unity.
- **Classical units.** $m = \beta = 1$, soliton masses $M_a = 2h\,m_a/\beta^2$, and the defect potential is normalized to vanish at zero fields.

## The transmission matrix of the $\mathbf 6$

The $\mathbf 6$ sits in $V(\theta - i\pi/4) \otimes V(\theta + i\pi/4)$, and its matrix is the product of two vector matrices restricted to that submodule. This is Robertson's fusion recipe (2014, eq. (3.5)); we have not found the $\mathbf 6$ written out before. The scalar factor is $g(\theta - i\pi/4)\,g(\theta + i\pi/4)$, and the crossing factor of the matrix part is $1 + q^2X^4$.

Each entry is $X^k$ times a phase, where $k$ counts the constituents rotated by the defect:

| Entry | $k$ | Modulus (real $\theta$, $\theta_d$) | Charges joined |
|:-----------|:-:|:-----------:|:----------------------------------|
| Diagonal (diag) | 0 | $1$ | charge kept |
| Hop (hop) | 1 | $\lvert X\rvert$ | reached $\leftrightarrow$ missing: $\{13\}\to\{12\},\{34\}$; $\{24\}\to\{14\},\{23\}$; each missing charge $\to$ one reached charge |
| Rotation (rot) | 2 | $\lvert X\rvert^2$ | $\{13\}\leftrightarrow\{24\}$; $\{12\}\to\{14\}\to\{34\}\to\{23\}\to\{12\}$ |

Every classically forbidden entry is a hop, and every hop changes the parity of the separation of the pair, so it joins the reached orbit to the missing one. Relative to the largest entry in its column, a hop has exactly the size

$$
\frac{|\mathrm{hop}|}{\max|\mathrm{column}|}=\frac{|X|}{\max\left(1,|X|^2\right)}=e^{-\omega|\theta-\theta_d|} .
$$

This holds at every $\omega$, not only asymptotically. At $\theta = \theta_d$ there is no suppression at all. Corrigan and Zambon (2007) expected the quantum matrix to have either zeros or "severely suppressed matrix elements"; for the $\mathbf 6$ it is the second.

- **Classical limit.** The diagonal dominates for $\theta < \theta_d$ and the rotation for $\theta > \theta_d$. This is the classical selection rule for a self-conjugate species.
- **Type $\mathrm I_+$.** The type-$\mathrm I_+$ matrix has the same structure, with raises in place of hops.
- **Not special to defects.** The bulk R-matrix of two $\mathbf 6$'s also connects $\{13\}\{24\}$ to the missing pairs, at rates $e^{-k\omega\theta_{12}}$ with $k = 1$ for $\{14\}\{23\}$ and $k = 3$ for $\{12\}\{34\}$.
- **Gauge.** The rate $\omega|\theta - \theta_d|$ and the zero pattern do not depend on the basis normalization. The crossover at $\theta_d$ holds in the normalization of $W$ in which every $f_j$ coefficient has the same modulus, the one whose classical limit gives the classical rule. Gauge-invariantly, $|\mathrm{hop}\cdot\mathrm{hop}/\mathrm{rot}| = 1$ on every cycle, so two hops through a missing state are as large as one rotation.

## The resonance at $\theta_d - i\pi/(4\omega)$

The scalar factor of the $\mathbf 6$ has simple poles on a ladder below $\theta_d$, and on resonance the defect turns reached into missing charges with order-one weight. The first pole is the species-2 pole of Corrigan and Zambon (2009, eq. (6.13)):

$$
\theta_n=\theta_d-\frac{i\pi(2n+1)}{4\omega},\qquad
\Gamma_n=2M_2\sinh\theta_d\,\sin\frac{\pi(2n+1)}{4\omega}\;\xrightarrow{\ \omega\to\infty\ }\;(2n+1)\,m_2\sinh\theta_d .
$$

- **Window.** For $\theta_d > 0$ the state at $\theta_0$ has $\operatorname{Re}E > 0$ and $\operatorname{Im}E < 0$ exactly when $\omega > 1/2$ ($\beta^2 < 8\pi/3$), so the window reaches the classical limit. There are no poles or zeros in $0 < \operatorname{Im}u < \pi$, hence no stable excited defect at real $\theta_d$.
- **Determinant and rank.** Every $6\times 6$ charge block has determinant $\left(q^2 + X^4\right)^3$, with a triple zero at each $\theta_n$. The residue has rank 3 in every sector, not rank 1 as in sine-Gordon theory.
- **Decay.** On resonance $|X| = 1$, so all 20 nonzero entries of each block of the residue have the same modulus. A resonance formed by a reached charge decays into missing charges with share $1/2$; one formed by a missing charge decays into reached charges with share $1/3$. The shares do not depend on $\omega$.
- **Bootstrap.** The image and the kernel of the residue are each mapped into themselves by the bulk R-matrix and the transmission matrix, so the excited defect has a consistent transmission matrix for vector solitons.

Classically, $\theta_0 \to \theta_d$ is the rapidity at which the defect absorbs a species-2 soliton at real rapidity. The absorbed state is the defect with a class-2 jump ($\sigma \to -\sigma$), of energy $M_2\cosh\theta_d$. Its linear mode grows at the rate $m_2\sinh\theta_d$, so the ladder $\Gamma_n$ is that of an inverted oscillator. At real rapidity this state re-emits only reached charges, so the quantum resonance breaks the classical rule most strongly at $\theta_d$.

The resonances that Corrigan and Zambon found without a classical counterpart (species $a > h/2$) are, in $a_3^{(1)}$, those of species 3, for $1/3 < \omega < 1$. Species 3 reaches all four of its charges, so they are unrelated to the missing charges.

## The classical side: a complex-conjugate pair of defects

A type-$\mathrm I_-$ and a type-$\mathrm I_+$ defect at complex-conjugate parameters, with jumps of the right class, form a frozen species-2 soliton that can carry a missing charge. Their combined delay of a species-$b$ soliton is $e^{2\pi i b/h}A_{cb}(\theta - \theta_c)$, with $A_{cb}$ the interaction coefficient of species $c$ and $b$, when the effective parameters are $\theta_c \pm i(\pi/2 + \pi c/h)$.

A jump of class $p$ shifts a defect's effective parameter by $\pm 2\pi i p/h$. If both jumps have class $p$ with $2p \equiv c \pmod h$, the actual parameters are $\theta_c \pm i\pi/2$. Then, for every $h$,

- the pair carries exactly $M_c(\cosh\theta_c, \sinh\theta_c)$, with the defect potential normalized to vanish at zero fields;
- its total jump has class $c$, the class of the species-$c$ charges;
- such a realization exists when $h$ is odd or $c$ is even, never for sine-Gordon theory.

For $a_3^{(1)}$ and $c = 2$ the jumps are $e_a - \tfrac14(1,1,1,1)$ and $e_b - \tfrac14(1,1,1,1)$ ($p = 1$), so the total jump $e_a + e_b - \tfrac12(1,1,1,1)$ can be any $\Lambda^2$ weight for $a \neq b$, missing ones included; for $a = b$ it is a $\mathrm{Sym}^2$ weight. We checked the full field configuration of both defects with a soliton of each species passing through. The realization with real $\sigma$ (both defects at $\theta_c$, $p = 2$) has total class 0, so it cannot carry a $\Lambda^2$ charge, and it carries twice the soliton's energy.

**Unfreezing.** The Bäcklund transformations of the vacuum by the two defects, combined by the Bianchi superposition, give two species-1 solitons at relative rapidity $i\pi/2$, the fusing angle. Because $A_{11}(i\pi/2) = \infty$, they appear in a degenerate form:

$$
\tau_j = 1 + \tilde c\, i^{\,j} E_1\!\left(\theta_c - \tfrac{i\pi}{4}\right) + \tilde c\,'(-1)^j E_1\!\left(\theta_c + \tfrac{i\pi}{4}\right) E_1\!\left(\theta_c - \tfrac{i\pi}{4}\right),
\qquad E_1(\theta) = e^{m_1(x\cosh\theta - t\sinh\theta)} .
$$

- **Energy and action.** Its energy is exactly $M_2\cosh\theta_c$, and its action over a period equals that of the static species-2 soliton wherever it is regular.
- **Charge.** The charge depends on the time slice. Regular members keep one reached charge. For $\tilde c\,'$ not real, singular members are complex-time translates of regular ones; on their real-time slices the charge passes through missing weights (all four occur in the family) and through $\mathrm{Sym}^2$ weights $2e_a - \tfrac12(1,1,1,1)$, changing only at singular instants.
- **Prior work.** The $\mathrm{Sym}^2$ weights agree with Harder, Iskandar and McGhee (1995): breather charges lie in the tensor product of the constituents' representations.
- **Emission.** Configurations of this form are what an absorbed (class-2) defect emits at real $\theta_d$. Its only real emission is the species-2 soliton itself, with a reached charge.

## What this says about the missing charges

Defects do not generate the missing states: these are members of the bulk species-2 multiplet and exist without any defect. A defect connects them to the reached states dynamically, with weight $e^{-\omega|\theta-\theta_d|}$ off resonance and of order one on resonance. Bulk scattering does the same, so the connection is not special to defects.

The exponent reads as tunnelling onto the absorbed defect, the top of an inverted-oscillator barrier. Two exact relations between the entries of the matrix support this:

$$
\left|\frac{\mathrm{rot}}{\mathrm{diag}}\right|=e^{2\omega(\theta-\theta_d)},\qquad |\mathrm{hop}|^2=|\mathrm{diag}|\,|\mathrm{rot}| .
$$

- **Kemble.** For a parabolic barrier of frequency $\Gamma_0$ (the width of $\theta_0$), transmitted and reflected amplitudes differ by $e^{\pi\Delta E/\Gamma_0}$, with $\Delta E = M_2(\cosh\theta - \cosh\theta_d)$. Since $\Gamma_0 \to m_2\sinh\theta_d$, this is $e^{2\omega u}$ to first order in $u$, at large $\omega$.
- **Complex delay.** The classical delay of species 2 is $z_2(u) = -\coth(u/2)$, and the semiclassical phase obeys $d\delta/d\theta = (M_2/m_2)\ln z_2$. The two reached outcomes lie on branches of $\arg z_2$ that differ by $\pi$. This gives $e^{(M_2/m_2)\pi u} = e^{2(\omega+1)u}$, at leading order in $1/\omega$ and for all $u$.
- **The hop.** The hop is the geometric mean of the two reached outcomes, half their exponent: the amplitude to reach the top of the barrier. From there the fusing-angle configurations carry the missing charge away at no further cost, as the order-one shares on resonance show. This step is a heuristic reading, not a derivation from a single complex solution.

So the suppression is not the action of a configuration that carries a missing charge. The configurations that do carry one, the fusing-angle bound states, cost no extra action. They are natural classical carriers of the missing charges. But they also reach $\mathrm{Sym}^2$ weights, which belong to no species-2 multiplet, and their charge depends on the time slice. A semiclassical account of the missing charges built on them must explain both.

## Status and open questions

All results are numerical, from our own code written from the definitions, at irrational $\omega$. Exact relations hold to $10^{-12}$ or better; the pole orders and the bulk rates are fits, good to $2\times10^{-4}$ and $2\times10^{-3}$. The one exception is the energy and class of the complex-conjugate pair, which follow in two lines from the class shift of the defect potential.

- **Normalization.** Moduli of entries, and so the decay shares, depend on the normalization of the states. Ours is the canonical one of $W$ and of the fused basis; rates and zero patterns do not depend on it. The matrices are not unitary for rank 2 and above, so the shares are not probabilities.
- **Not yet done.** The type-$\mathrm I_+$ resonance, other algebras such as $a_5^{(1)}$, and an independent computation of the pair's momentum.
- **Literature.** Checked through abstracts only; we have found no earlier treatment of the $\Lambda^2$ transmission matrix, of the decay shares, or of the complex-conjugate pair with class-1 jumps.

Questions for discussion:

1. Has the $\mathbf 6$ of $a_3^{(1)}$, or the $\mathrm I_-/\mathrm I_+$ pair at complex-conjugate parameters, appeared in work we have missed?
2. Does reading the species-2 resonance as the absorbed class-2 defect match your view of the unstable states in the 2009 paper?
3. Is there a natural rule that excludes the $\mathrm{Sym}^2$ charges of the fusing-angle configurations?

## References

- E. Corrigan and C. Zambon, On purely transmitting defects in affine Toda field theory, *JHEP* 0707 (2007), [arXiv:0705.1066](https://arxiv.org/abs/0705.1066).
- E. Corrigan and C. Zambon, Comments on defects in the $a_r$ Toda field theories, *J. Phys. A* 42 (2009), [arXiv:0902.1307](https://arxiv.org/abs/0902.1307).
- C. Robertson, Defect fusing rules in affine Toda field theory, *J. Phys. A* 47 (2014), [arXiv:1408.1960](https://arxiv.org/abs/1408.1960).
- W. A. McGhee, The topological charges of the $a_n^{(1)}$ affine Toda solitons, *Int. J. Mod. Phys. A* 9 (1994) 2645, [arXiv:hep-th/9307035](https://arxiv.org/abs/hep-th/9307035).
- U. Harder, A. A. Iskandar and W. A. McGhee, On the breathers of $a_n^{(1)}$ affine Toda field theory, *Int. J. Mod. Phys. A* 10 (1995) 1879, [arXiv:hep-th/9409035](https://arxiv.org/abs/hep-th/9409035).
