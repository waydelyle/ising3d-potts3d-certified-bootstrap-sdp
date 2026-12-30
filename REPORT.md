# Certified lattice-bootstrap SDP bounds for the 3D Ising and three-state Potts models

Wayde Lyle, Independent (Isle of Man)

## Abstract

We give computer-assisted bounds on correlation functions of two zero-field ferromagnets on the simple cubic lattice. For Ising, 45 nearest-neighbor intervals and 15 further moments have explicit dual semidefinite programming (SDP) witnesses. Against the digitized widths of Cho et al. [1], 26 of 27 are narrower beyond the stated display allowance and one ties. For Li and Zhou [2] we compare 17 of 25 digitized points. All 17 matched widths improve under the same comparison rule. These are comparisons with drawings, subject to display sensitivity. The new endpoints themselves follow from rational witnesses and interval arithmetic.

We give 20 nearest-neighbor intervals for the classical three-state Potts model. We also integrate certified bond bounds. Two Ising pressure intervals have lower upper endpoints than all the periodic strips tested here, at $J=0.20$ and at the rational near-critical reference $J_*=1108273/5000000$. They are $[0.758460850959,0.760367764536]$ and $[0.776647459820,0.780188820391]$, respectively. The strip comparison is numerical. The bounds apply at the specified couplings and do not determine a transition point.

## 1. Models and inequalities

### 1.1 States and reflection positivity

We follow Cho, Gabai, Lin, Rodriguez, Sandor and Yin [1] in using the spin-flip identities, first Griffiths inequality and site, link and diagonal-plane reflection positivity (RP) in the cubic Ising bootstrap. Further context includes the Ising hierarchy of Cho and Sun [3], Lawrence's SDP treatment of lattice systems [4] and the Yang-Mills bootstrap of Kazakov and Zheng [5, 6]. We work at dimensionless coupling $J\geq 0$ on $\mathbb Z^3$ with six neighbors per site and three undirected bonds per site.

Use free boxes and boxes with one fixed boundary spin or color, mixing that choice uniformly. Take the corresponding infinite-volume limits. For spins $s_x=\pm 1$ the bond weight is $\exp(Js_xs_y)$. For Potts colors $\sigma_x=0,1,2$ it is $\exp(J\delta_{\sigma_x,\sigma_y})$. Encode Potts spins as $z_x=\exp(2\pi i\sigma_x/3)$. A monomial assigns charges modulo $q$ to finitely many sites, with $q=2$ or $3$. Its expectation is a moment. In the symmetric states charged moments vanish by global symmetry. A pure ordered state can have nonzero charged moments.

Given the Fortuin-Kasteleyn (FK) clusters, independent uniform cluster colors make a neutral moment the probability that every cluster has total charge zero modulo $q$. With a fixed wired color this condition follows on the wired cluster once it holds on every other cluster. Merging clusters preserves the event. FK ordering therefore gives monotonicity and brackets periodic-box limits between the free and wired values for these observables. This reasoning uses increasing events in bond configurations. It requires no classification of all Gibbs states. The shape-independent free and wired limits inherit spatial symmetries, by domain monotonicity and exhaustion. Translation, signed axis permutations and simultaneous charge conjugation identify equivalent moments.

For a basis on a reflection half-space, use the matrix with entries $\langle f_a\overline{\theta f_b}\rangle$. The identity gives the ordinary Gram matrix. For the site plane $x=0$ and diagonal plane $x=y$, conditioning on the plane in symmetric boxes separates the two halves. Each quadratic form becomes an average of squared conditional means. For the link reflection $x\mapsto-1-x$, use boxes centered on the cut. Crossing Ising factors are $\cosh J+s_i s_j\sinh J$ and the Potts kernel is the all-ones matrix plus $(e^J-1)I$. Each has a nonnegative rank-one expansion. Passing to the same limits along these different boxes gives all cones simultaneously. We do not assume diagonal RP on an ordinary periodic cube, where the antipodal slice can be shifted by reflection.

### 1.2 Local identities and residual bounds

For an Ising monomial containing a pivot $i$, conditioning replaces $s_i$ by $\tanh(J\sum_{j\sim i}s_j)$. Walsh inversion over the 64 shell assignments leaves only subsets of sizes 1, 3 and 5. With $T_a=\tanh(aJ)$, the coefficients per subset are

$$
q_1=(T_6+4T_4+5T_2)/32,\quad q_3=(T_6-3T_2)/32,\quad q_5=(T_6-4T_4+5T_2)/32.
$$

Multiply by the spectators, cancel repeated sites and collect orbits. Write $C=\langle s_0s_{e_1}\rangle$. For a dual gauge parameter $K$ the replay evaluates $J=\operatorname{atanh}(e^{-2K})$ in Arb at the exact rational $K$.

For Potts let $m=\langle z_0\bar z_{e_1}\rangle$ and $e=(1+2m)/3$, the equal-color probability. Given neighbor colors $x$ with counts $n_a$, the pivot has probabilities proportional to $\exp(Jn_a)$. For charge one, Fourier inversion over $3^6=729$ assignments retains the 243 shell charges $u$ with $\sum u_i=1\bmod 3$. For each color $a$ multiply its probability by 2 if $a=u\cdot x\bmod 3$, and by $-1$ otherwise. Sum over $a,x$ and divide by 1458. Opposite assignments cancel the imaginary parts. Conjugating all charges handles a charge-two pivot. Reflection products subtract the reflected charges.

Every neutral moment lies in $[0,1]$. Dropping bonds outside a shortest path gives a pair lower bound $t^d$, with Manhattan distance $d$ and $t=\tanh J$ for Ising or $(e^J-1)/(e^J+2)$ for Potts. For even Ising sets, GKS-II applied to pairs gives $t$ raised to the minimum total matching length. For an upper bound on a spin product with source set $A$, choose $x\in A$. In the union of currents with sources $A$ and the empty set, the component of $x$ contains another source $y$. A union bound over $y$, switching the pair and dropping the connectivity restriction bounds the moment by $\sum_{y\ne x} m(\{x,y\})m(A\setminus\{x,y\})$. Cap each recursion at one.

When $5t<1$ the Ising replay can sharpen pair uppers. Extracting a simple path from the positive high-temperature expansion and relaxing exclusion bounds a pair by the sum over non-backtracking walks. The first step has six choices and later steps at most five. This also bounds boundary influence by a vanishing tail at large distance. Projection onto the periodic grid of side 48 adds walks. With adjacency matrix $A_{48}$ the walk generating function obeys

$$
[(1+5t^2)I-tA_{48}]G=(1-t^2)\delta_0 .
$$

The numerator corrects the immediate two-step returns. The row margin $(1-t)(1-5t)$ is positive, so the inverse is nonnegative by its geometric series. Each supplied supersolution is checked at all 2,925 symmetry representatives, including wrapped neighbor multiplicities.

### 1.3 Pressure through coexistence

We use the dimensionless pressure $f=\lim_{V\to\infty}\log Z_V/V$, or minus inverse temperature times Helmholtz free energy per site. Here $V$ counts sites. At zero coupling $f(0)=\log q$. In finite volume the first derivative gives the mean bond sum per site and the second its variance per site. Convexity and bounded slopes survive the limit and give absolute continuity on compact intervals.

The equilibrium variational principle makes each equilibrium bond density times three a supporting slope $g(J)\in\partial f(J)$. At differentiability points $f'=3C$ for Ising or $3e$ for Potts. At coexistence $f'_-(J)\leq g(J)\leq f'_+(J)$ and the one-sided derivatives can differ. For $a<u<b$, the supporting-line inequalities give $g(a)\leq g(u)\leq g(b)$ regardless of the choices at the endpoints. These slopes therefore enclose the derivative almost everywhere on the cell, even if there is a jump.

For a partition $0=J_0<\cdots<J_n$, take certified bounds $[L_i,U_i]$ on $C$ or $e$, with initial value 0 or $1/3$. Writing $\Delta_i=J_{i+1}-J_i$ and summing over $0\leq i<n$ gives

$$
\log q+3\sum_i\Delta_i\max_{j\leq i}L_j
\ \leq\ f(J_n)\ \leq\
\log q+3\sum_i\Delta_i U_{i+1}.
$$

Only the listed terminal knots carry pressure claims. Convexity permits an upper chord between upper endpoints. It gives no corresponding lower chord.

## 2. What the verification establishes

For sign $s=+1$ on a lower bound and $s=-1$ on an upper bound, subtract from the signed target $sO$ a linear combination of local identities and the traces of dual positive semidefinite matrices against the moment matrices. On physical moments this leaves a polynomial $r\leq sO$. The constant moment is one. Replace each nonconstant coefficient by its lower ball endpoint, then multiply by the moment lower bound for a nonnegative coefficient and the upper bound otherwise. The resulting lower bound on $r$ must reach $s$ times the rational claim. This accounts for every residual term without assuming solver convergence or optimality.

The [combined replay](scripts/replay.py) checks 346 Ising and 152 Potts dual records plus four pressure parents per model. Its [arithmetic routines](scripts/dual.py) reconstruct Ising Gram sums by integer matrix multiplication with nonnegative weights in units of $10^{-39}$. They prove positive pivots for the Potts integer matrices by 320-bit Arb Cholesky, with basis coefficients of magnitude $10^{-6}$. Orbit computation uses [integer geometry](scripts/orbits.cpp). The proof relies on the stated analytic inequalities and correct arithmetic and software implementations.

Replay rejects duplicate keys and noninteger JSON numbers in proof inputs. Rational fractions and decimals are encoded as strings. It checks dimension three, the model, target orbit, side, exact coupling and claims against the endpoint tables. For all 1,110 pressure child uses it binds the archive path, side, nearest-neighbor target and rational grid coupling. It checks the knot count, strict order and terminal coupling. It rounds the verified signed objectives down in units of $2^{-300}$ before reversing the sign for uppers, accumulates exact rational sums and adds the Arb enclosure of $\log q$. Substituting the looser printed child claims can widen the integrals. The [23 hostile controls](scripts/controls.py) alter dimensions, PSD data, identities, supports, couplings, scalar types, claims, sides, walk tests, knots and child references. They operate on private copies after the originals pass.

The separate [standalone checker](scripts/standalone.py) uses 256-bit Arb. It checks parsed exact scalars, local identities, PSD factors, residuals and objective inequalities. Its pressure branch reads unpacked children, checks result tags, increasing knots and coupling-ball overlap, and checks containment. It accepts multiple dimensions, does not enforce dimension three and the exact Ising nearest-neighbor target on every child, and does not establish rational identity by overlap. Its ordinary JSON loader does not globally reject floats. Printed diagnostics may round to nearest. Use the combined replay for the archive claims.

## 3. Correlation results

### 3.1 Published comparisons

Cho et al. [1] describe their truncated results as rigorous. We digitized their blue markers for region 15551 in Figure 11 of version 2. For Li and Zhou [2] we used the $L_{\max}=16$ region in Figure 5 of version 2. The gauge plaquette $u_P$ maps to $C=\cosh(2K)-\sinh(2K)u_P$ with reversed endpoints. All literature width ratios come from digitized figures. The [vector coordinates](ising3d/coordinates.csv) and [52 digitized pairs](ising3d/published_benchmarks_full.csv) allow offline replay of the axis calibration, dual conversion and comparisons.

For drawn endpoints $l,h$, a per-endpoint display allowance $a$ and certified width $w$, the ratio range is $[\max(0,h-l-2a)/w,(h-l+2a)/w]$. An endpoint win requires a gain above $a$, a width win above $2a$. A corresponding negative change gives a loss, otherwise the comparison ties. We use $a=0.00075$ for [1] and $0.00015$ for [2] in spin units. The former covers a half-unit coordinate shift on a 706.13-unit vertical scale. The latter is a sensitivity assumption. Neither controls solver error or gives a rigorous error bar for the published values.

| Digitized reference | Matched | Lower W/T/L | Upper W/T/L | Width W/T/L | Both ends win |
|---|---:|---:|---:|---:|---:|
| Cho et al. [1] | 27 of 27 | 26/1/0 | 14/13/0 | 26/1/0 | 13 |
| Li and Zhou [2] | 17 of 25 | 17/0/0 | 12/5/0 | 17/0/0 | 12 |

The 27 matched direct couplings run from 0.14 through 0.40 in steps of 0.01. At $J=0.40$ the drawn width 0.00141617 is below 0.00150, so the width ties. At $J=0.20$ the ratio range is [152, 160]. For [2] we used 17 of 25 digitized points, $K=0.550$ through 0.950 in steps of 0.025. The count of **0 losses excludes the other 8** at 0.400, 0.425, 0.450, 0.475, 0.500, 0.525, 0.975 and 1.000. These include low-$K$ widths at or below display resolution. At $K=0.750$ the ratio range is [1.64, 1.65].

Separately, 13 comparisons use our own [unpublished baseline seed](ising3d/unpublished_seed.csv). Both endpoints and width improve in all 13 against the intersections of those stored intervals. These checks use archived decimals and contribute nothing to the literature counts. Thus the 57 comparison tests comprise 44 published-figure comparisons and 13 internal numerical comparisons.

![Discrete Ising correlations and matched figure width ratios](figures/fig1_ising.png)

### 3.2 Ising at the reference coupling

The rational near-critical reference coupling $J_*=1108273/5000000=0.2216546$ lies **2.6e-8 below** the Monte Carlo estimate $J_c=0.221654626(5)$ of Ferrenberg, Xu and Landau [7]. The orange mark is evaluated at $J_*$. No result here identifies $J_*$ with $J_c$.

| Observable at the reference | Certified lower | Certified upper |
|---|---:|---:|
| Nearest pair (1,0,0) | 0.32263986398 | 0.37829868248 |
| Face diagonal (1,1,0) | 0.19858073809 | 0.27229863968 |
| Body diagonal (1,1,1) | 0.15208855774 | 0.23536717132 |
| Product on a unit square | 0.16981916678 | 0.21312719366 |

The [45 nearest-neighbor rows](ising3d/ising3d_nn_summary.csv) include the reference, direct couplings and dual parameters. The [15 additional intervals](ising3d/ising3d_higher_correlators.csv) cover the last three observables at 0.20, 0.22, the reference, 0.25 and 0.30.

![Ising moments at the rational reference and four pressure knots](figures/fig2_ising_reference.png)

### 3.3 Classical three-state Potts

The transition estimate $J_c=0.550565(10)$ of Janke and Villanova [8] applies to the bond weight $\exp(J\delta)$. Papers using $\exp(2J\delta)$ quote approximately 0.275283, for example 0.2752827(29) in [9]. These are numerical estimates. The [20 tested couplings](potts3d/potts3d_summary.csv) include 0.55 and 0.575. The broad intervals near the transition do not establish a latent heat.

| J | Certified character interval | Certified equal-color probability |
|---:|---|---|
| 0.05 | [0.016822489, 0.016822590] | [0.344548326, 0.344548393] |
| 0.20 | [0.070185090, 0.070185506] | [0.380123393, 0.380123671] |
| 0.55 | [0.282052463, 0.446336688] | [0.521368309, 0.630891125] |
| 0.575 | [0.354637005, 0.601932502] | [0.569758003, 0.734621668] |
| 1.00 | [0.983506367, 0.983508722] | [0.989004244, 0.989005815] |

These are, to our knowledge, the first certified lattice-bootstrap SDP bounds for the classical 3D 3-state Potts model. This assessment is limited to the literature located by December 2026. Berenstein and collaborators [15, 16] already treated the quantum three-state Potts chain with semidefinite methods.

The [simulation table](potts3d/potts3d_mc_reference.csv) and [bin records](potts3d/mc/mc_raw.txt) contain 52 heat-bath and 42 Swendsen-Wang chains. We used the larger of the binned and autocorrelation standard errors, pooled by inverse variance, and inflated the pooled error by the square root of reduced chi-squared when above one. The [statistical check](scripts/simulations.py) compares distances to the nearer endpoint, counting zero inside. Of 94 chains, 52 lie inside and the largest distance is about 2.29 standard errors. Of 21 pools, 14 lie inside and the largest distance is about 1.42 standard errors. The two starts at 0.55 on side 48 are pooled separately. The [side-64 transients](potts3d/mc/mc_transient.txt) show separated final bins at 0.5506. These finite-volume diagnostics cannot establish equilibration, infinite-volume coverage or a physical gap to an exact correlation.

![Potts character intervals and four pressure knots with elementary improvement at one](figures/fig3_potts.png)

## 4. Pressure benchmarks and limitations

### 4.1 All eight certified Darboux records

The [Ising](ising3d/ising3d_free_energy.csv) and [Potts](potts3d/potts3d_free_energy.csv) records below preserve the original claims for replay. Counts exclude the known zero endpoint. The six rows with a better strip estimate are secondary results.

| Model | J | Positive knots | Darboux lower | Darboux upper | Better numerical baseline |
|---|---:|---:|---:|---:|---|
| Ising | 0.20 | 82 | 0.758460850959 | 0.760367764536 | None tested |
| Ising | 0.2216546 | 97 | 0.776647459820 | 0.780188820391 | None tested |
| Ising | 0.25 | 103 | 0.810612335486 | 0.826386650452 | Strip upper |
| Ising | 0.30 | 113 | 0.915644407589 | 0.941062626723 | Strip upper and layer lower |
| Potts | 0.20 | 16 | 1.311486562 | 1.313247508 | Strip upper |
| Potts | 0.50 | 40 | 1.690596091 | 1.698559976 | Strip upper |
| Potts | 0.55 | 44 | 1.764467476 | 1.782677663 | Strip upper |
| Potts | 1.00 | 60 | 2.930911874 | 3.030955577 | Strip upper and elementary lower |

At Potts $J=1.00$ the raw lower endpoint 2.930911874 is weaker than the trivial ground-state lower bound $f\geq 3J=3$. Fix every spin on one sublattice to one color and sum over the other sublattice independently. The restricted partition sum gives

$$
f(J)\geq 3J+\tfrac12\log(1+2e^{-6J}).
$$

At one, replay checks that this exceeds 3.002472 with Arb. Intersecting gives the **improved certified interval [3.002472, 3.030955577]** shown in the Potts plot. Its upper endpoint still loses to the strip estimate.

### 4.2 Comparison baselines at every target

For a periodic $L\times L$ cross section, let $T$ be the symmetric layer transfer matrix with half the in-plane weight on each side of the interlayer kernel. For nonnegative couplings this is a diagonal congruence of a tensor product of positive semidefinite bond kernels. Its eigenvalues are nonnegative, so $(\operatorname{Tr} T^n)^{1/n}$ decreases with $n$ by monotonicity of sequence norms. Applying this in each direction bounds the bulk pressure above by $\log\lambda_{\max}(T)/L^2$ for the infinite strip.

The [strip calculation](scripts/strips.cpp) iterates a positive vector until the ratio of the largest to smallest componentwise quotient $(Tx)_i/x_i$ differs from one by less than $10^{-9}$. These are floating-point estimates of theoretical upper bounds. **No strip value is taken as a certified endpoint.** Similarly, the trial column displays rounded comparisons. The ground-state column is exact.

| Model | J | Ground state 3J | Trial lower | Strip 3 x 3 | Strip 4 x 4 | Strip 5 x 5 |
|---|---:|---:|---:|---:|---:|---:|
| Ising | 0.20 | 0.60 | 0.734531 | 0.769250 | 0.762240 | 0.760386 |
| Ising | 0.2216546 | 0.6649638 | 0.744385 | 0.793083 | 0.783814 | 0.780789 |
| Ising | 0.25 | 0.75 | 0.798224 | 0.834507 | 0.824901 | 0.822322 |
| Ising | 0.30 | 0.90 | 0.927244 | 0.938554 | 0.934824 | 0.934571 |
| Potts | 0.20 | 0.60 | 0.835748 | 1.312827 | 1.312390 | Not run |
| Potts | 0.50 | 1.50 | 1.547461 | 1.709569 | 1.698264 | Not run |
| Potts | 0.55 | 1.65 | 1.685586 | 1.795244 | 1.779616 | Not run |
| Potts | 1.00 | 3.00 | 3.002473 | 3.005331 | 3.005276 | Not run |

For Potts the trial is the sublattice expression above. At one the displayed trial rounds up. The rigorous lower endpoint uses 3.002472 instead. For Ising the trial is a product of independent square-lattice layers at auxiliary coupling $k$ with aligned positive phases where ordered. The Gibbs variational principle gives $f_2(k)+(J-k)f'_2(k)+Jm_2(k)^2$. The [layer calculation](scripts/layers.py) uses the exact pressure and magnetization formulas [19, 20], numerical integration and a finite difference, comparing the ordered branch with $k=J$. Even the best of these small strips is only about 0.000018 above our upper endpoint at Ising 0.20. Larger strips could change the ordering at either of the two surviving targets.

For readability the plots subtract the displayed six-decimal strip reference for each row and multiply by 1,000. This shifts the axis only. Each green bar represents one certified knot. No interpolated intervals are asserted.

## 5. Method, precedent and scope

1. **Ablation of an established constraint.** Cho et al. [1] already used diagonal RP. In a preliminary smaller-basis test at $J=0.22$, dropping it increased the Ising width from 0.12735792450 to 0.25461877057. Omitting global squares instead gave 0.12739276981. These exploratory measurements describe basis selection and are separate from the final certificate inventory.
2. **Larger searches.** A Schur-complement predictor-corrector method eliminated scalar orbits outside matrix cones and permitted radius-five reflection bases. Spatial symmetry reduction and independent selection of the two sides helped find witnesses. The validation makes no claim of optimality. Lyle's earlier IKKT releases [17, 18] are method precedents for dual certification in a different model.
3. **Different questions.** Qiu [10], Hübner [11] and Wang [12] study rigorous critical-coupling bounds. Hübner specifies binary64 assumptions for the lower certificate. Li, Li, Qi and Sun [13, Theorem 5.3, equation (5.23)] report a three-dimensional Ising pressure series with a zero-field truncation error bounded by $1/\sqrt{N}$ uniformly in temperature. Hübner [14] studies uniformly absolutely convergent high-field expansions for cubic Ising correlations. We use finite dual witnesses at selected couplings and a monotone integral. We do not rely on those series proofs or claim priority for rigorous Ising pressure bounds.
4. **Resolution.** The broad near-transition correlation intervals limit precision. Integrating from zero carries the accumulated uncertainty to later knots. Even at couplings with narrow local correlation bounds, the resulting pressure intervals can be substantially wider than elementary comparisons.

## 6. Reproduction

Follow the [offline replay instructions](README.md). The complete test uses the 506 archived certificates and deliberately rejects 23 altered inputs. The comparison checks reconstruct coordinates from stored measurements and recompute 57 comparisons. Statistical checks use the supplied bin data. No numerical optimizer, simulation run or online literature service is needed for certificate replay.

## 7. Bibliography

1. Minjae Cho, Barak Gabai, Ying-Hsuan Lin, Victor A. Rodriguez, Joshua Sandor, Xi Yin (2022). *Bootstrapping the Ising Model on the Lattice*. [arXiv:2206.12538](https://arxiv.org/abs/2206.12538).
2. Zhijin Li, Shutong Zhou (2024). *Bootstrapping the Abelian Lattice Gauge Theories*. [arXiv:2404.17071](https://arxiv.org/abs/2404.17071).
3. Minjae Cho, Xin Sun (2023). *Bootstrap, Markov Chain Monte Carlo, and LP/SDP Hierarchy for the Lattice Ising Model*. [arXiv:2309.01016](https://arxiv.org/abs/2309.01016).
4. Scott Lawrence (2021). *Bootstrapping Lattice Vacua*. [arXiv:2111.13007](https://arxiv.org/abs/2111.13007).
5. Vladimir Kazakov, Zechuan Zheng (2022). *Bootstrap for Lattice Yang-Mills theory*. [arXiv:2203.11360](https://arxiv.org/abs/2203.11360).
6. Vladimir Kazakov, Zechuan Zheng (2024). *Bootstrap for Finite N Lattice Yang-Mills Theory*. [arXiv:2404.16925](https://arxiv.org/abs/2404.16925).
7. Alan M. Ferrenberg, Jiahao Xu, David P. Landau (2018). *Pushing the Limits of Monte Carlo Simulations for the 3d Ising Model*. [arXiv:1806.03558](https://arxiv.org/abs/1806.03558).
8. Wolfhard Janke, Ramon Villanova (1997). *Three-dimensional 3-state Potts model revisited with new techniques*. [doi:10.1016/s0550-3213(96)00710-9](https://doi.org/10.1016/s0550-3213(96)00710-9).
9. Alexei Bazavov, Bernd A. Berg, Santosh Dubey (2008). *Phase Transition Properties of 3D Potts Models*. [arXiv:0804.1402](https://arxiv.org/abs/0804.1402).
10. Zhongpu Qiu (2026). *Upper and lower bounds for the critical point of the three-dimensional Ising model*. [arXiv:2611.31872](https://arxiv.org/abs/2611.31872).
11. K. Hübner (2026). *Two finite certificates for the critical coupling of the simple-cubic Ising model*. [Hexagon 2612.04854v1](https://hexagonmath.org/2612.04854v1).
12. Hanyong Wang (2026). *Bounds for the cubic Ising critical coupling and radial bootstrap certificates in three dimensions*. [doi:10.5281/zenodo.25156816](https://doi.org/10.5281/zenodo.25156816).
13. Jinzheng Li, Yuqi Li, Yidi Qi, Hao-Yu Sun (2026). *An exact solution to the three-dimensional Ising model: the arithmetic construction*. [arXiv:2612.31314](https://arxiv.org/abs/2612.31314).
14. K. Hübner (2026). *Uniform absolute convergence of high-field expansions for cubic Ising spin correlations*. [Hexagon 2612.05622v1](https://hexagonmath.org/2612.05622v1).
15. David Berenstein, George Hulsey, P. N. Thomas Lloyd (2024). *Numerical exploration of the bootstrap in spin chain models*. [arXiv:2406.17844](https://arxiv.org/abs/2406.17844).
16. David Berenstein, P. N. Thomas Lloyd (2026). *Successes and challenges of using Semidefinite Programming for the study of Spin Chain Hamiltonians*. [arXiv:2606.02013](https://arxiv.org/abs/2606.02013).
17. Wayde Lyle (2026). *Kappa-Free Exact-Rational Dual SDP Bounds for the Large-N Bosonic D-Matrix Yang-Mills (IKKT) Integral (D = 6 to 10)*. [doi:10.5281/zenodo.25777583](https://doi.org/10.5281/zenodo.25777583).
18. Wayde Lyle (2026). *Dual-Certified L_max = 14 Bootstrap Interval-Width Records for the Large-N Bosonic D-Matrix Yang-Mills (IKKT) Integral (D = 6 to 10)*. [doi:10.5281/zenodo.25772645](https://doi.org/10.5281/zenodo.25772645).
19. Lars Onsager (1944). *Crystal Statistics. I. A Two-Dimensional Model with an Order-Disorder Transition*. [doi:10.1103/physrev.65.117](https://doi.org/10.1103/physrev.65.117).
20. C. N. Yang (1952). *The Spontaneous Magnetization of a Two-Dimensional Ising Model*. [doi:10.1103/physrev.85.808](https://doi.org/10.1103/physrev.85.808).
