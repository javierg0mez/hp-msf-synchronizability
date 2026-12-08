# Diffusive Master Stability Functions of the Hastings-Powell system

This directory contains the numerical calculation of the seven diffusive Master Stability Functions (MSFs) of the Hastings-Powell (HP) system at the main working point $d_1=0.40$.

The purpose of this stage is to examine how the transverse stability of the synchronous solution depends on which populations migrate between ecological patches.

The chaotic dynamics used as the reference for these calculations were characterized in the [isolated HP system analysis](../01_isolated_hp/README.md).

---

## 1. Diffusive coupling and synchronous solution

Consider a network of $N$ identical HP systems, where

```math
\mathbf{x}_i=(x_i,y_i,z_i)^{\mathrm T}
```

denotes the state of ecological patch $i$. The network dynamics are described by

```math
\dot{\mathbf{x}}_i
=
\mathbf{f}(\mathbf{x}_i)
-
\sigma\sum_{j=1}^{N}L_{ij}
\mathbf{h}_m(\mathbf{x}_j),
\qquad i=1,\ldots,N,
```

where $\mathbf{f}$ is the vector field of the isolated HP system, $\sigma\geq 0$ is the coupling strength, and $L$ is the network Laplacian.

For an undirected network,

```math
L_{ij}=k_i\delta_{ij}-A_{ij},
\qquad
k_i=\sum_{j=1}^{N}A_{ij},
```

where $A_{ij}$ denotes the entries of the adjacency matrix and $\delta_{ij}$ is the Kronecker delta.

The function $\mathbf{h}_m$ specifies which populations migrate between connected patches.

### Migration configurations

For the diffusive coupling considered here,

```math
\mathbf{h}_m(\mathbf{x})=D_m\mathbf{x},
\qquad
D_m=\mathrm{diag}(\chi_x,\chi_y,\chi_z),
```

where each $\chi_\ell$ is equal to one if population $\ell$ migrates and zero otherwise.

Since the HP system contains three populations, seven non-empty migration configurations are possible:

| Migration $m$ | Migrating populations | Coupling matrix $D_m$ |
|---|---|---|
| $x$ | Basal prey | $\mathrm{diag}(1,0,0)$ |
| $y$ | Intermediate predator | $\mathrm{diag}(0,1,0)$ |
| $z$ | Top predator | $\mathrm{diag}(0,0,1)$ |
| $xy$ | Basal prey and intermediate predator | $\mathrm{diag}(1,1,0)$ |
| $xz$ | Basal prey and top predator | $\mathrm{diag}(1,0,1)$ |
| $yz$ | Intermediate and top predators | $\mathrm{diag}(0,1,1)$ |
| $xyz$ | All three populations | $\mathrm{diag}(1,1,1)$ |

The zero row sum of the Laplacian ensures the existence of the synchronous solution

```math
\mathbf{x}_1(t)=\cdots=\mathbf{x}_N(t)=\mathbf{s}(t),
```

where $\mathbf{s}(t)$ follows the isolated HP dynamics,

```math
\dot{\mathbf{s}}=\mathbf{f}(\mathbf{s}).
```

---

## 2. Master Stability Function

Writing the perturbations around the synchronous solution as

```math
\mathbf{x}_i(t)=\mathbf{s}(t)+\delta\mathbf{x}_i(t)
```

and retaining first-order terms gives

```math
\delta\dot{\mathbf{x}}_i
=
F(\mathbf{s}(t))\delta\mathbf{x}_i
-
\sigma\sum_{j=1}^{N}
L_{ij}G_m\delta\mathbf{x}_j,
```

where

```math
F(\mathbf{s})=D\mathbf{f}(\mathbf{s}),
\qquad
G_m=D\mathbf{h}_m=D_m.
```

Here, $F$ is the Jacobian of the isolated HP system evaluated along the synchronous trajectory, and $G_m$ is the Jacobian of the coupling function.

For a connected, undirected network, the Laplacian eigenvalues satisfy

```math
0=\gamma_1 \lt \gamma_2\leq\cdots\leq\gamma_N.
```

Writing the perturbations in the eigenvector basis of the Laplacian yields $N$ independent variational equations:

```math
\dot{\boldsymbol{\xi}}_k
=
\left[
F(\mathbf{s}(t))-\sigma\gamma_kG_m
\right]\boldsymbol{\xi}_k.
```

The mode associated with $\gamma_1=0$ describes perturbations along the synchronization manifold. The remaining modes describe transverse perturbations.

Introducing the effective coupling parameter

```math
r=\sigma\gamma_k,
```

we obtain the variational equation used in the numerical calculations:

```math
\dot{\boldsymbol{\xi}} = \left[F(\mathbf{s}(t))-rG_m\right]\boldsymbol{\xi}.
```

For each migration configuration, the MSF is defined as the largest Lyapunov exponent of this variational equation:

```math
\Lambda_m(r)
=
\max_{j=1,2,3}\lambda_j^{(m)}(r).
```

The synchronous solution is linearly transversely stable when

```math
\Lambda_m(\sigma\gamma_k) \lt 0, \qquad k=2,\ldots,N.
```

Thus, the negative regions of $\Lambda_m(r)$ determine the admissible combinations of coupling strength and Laplacian eigenvalues for transverse stability.

---

## 3. Numerical implementation

The calculations are contained in [`hp_diffusive_msf.ipynb`](hp_diffusive_msf.ipynb).

The notebook uses two shared numerical modules:

- [`src/hp_core.py`](../src/hp_core.py), which provides the HP equations, their analytical Jacobian, and numerical integration routines.
- [`src/msf_diffusive.py`](../src/msf_diffusive.py), which implements the diffusive variational equations and the calculation of their Lyapunov spectra.

### Physical parameters

All seven MSFs are calculated using

```math
a_1=5.0,\qquad
a_2=0.1,\qquad
b_1=3.0,\qquad
b_2=2.0,\qquad
d_1=0.40,\qquad
d_2=0.01.
```

The remaining working-point candidates examined in the isolated-system analysis are not included in the current MSF calculations.

### Numerical settings

| Numerical setting | Value |
|---|---:|
| Initial state | $(1,1,1)$ |
| Main integration step | $\Delta t=0.01$ |
| Transient time | 20,000 |
| Tangent-vector alignment time | 5,000 |
| Lyapunov averaging time | 100,000 |
| QR orthonormalization interval | 0.1 |
| Lyapunov block length | 250 |
| Number of blocks | 400 |
| Coupling values per migration configuration | 62 |
| Total variational systems in the main calculation | 434 |

The coupling grid contains $r=0$ and 61 logarithmically spaced values over

```math
10^{-4}\leq r\leq10^2.
```

Additional calculations use $\Delta t=0.005$, locally refined coupling grids, different initial conditions, and longer averaging intervals.

The complete configuration is available in [`hp_diffusive_msf_configuration.json`](data/hp_diffusive_msf_configuration.json).

### Integrating-factor RK4 method

The tangent dynamics are integrated using

```math
\dot{U}
=
\left[F(\mathbf{s}(t))-rG_m\right]U,
```

where the columns of $U\in\mathbb{R}^{3\times3}$ contain three evolving tangent vectors.

To treat the constant diagonal diffusive term, a local integrating-factor transformation is introduced at each integration step:

```math
U(t_n+\tau)=e^{-rG_m\tau}V(\tau),
\qquad 0\leq\tau\leq\Delta t.
```

The transformed tangent equation becomes

```math
\frac{dV}{d\tau}
=
e^{rG_m\tau}
F(\mathbf{s}(t_n+\tau))
e^{-rG_m\tau}V.
```

The isolated HP trajectory and the transformed tangent equations are advanced using the same intermediate RK4 states. At the end of each step, the original tangent matrix is recovered through

```math
U(t_{n+1})
=
e^{-rG_m\Delta t}V(\Delta t).
```

This procedure treats the constant diagonal damping through its exact exponential. The remaining evolution is integrated numerically.

Within each numerical batch, all coupling values share the same reference HP trajectory. The intermediate RK4 states are computed during the integration rather than reconstructed from previously stored trajectories.

### Lyapunov spectrum and uncertainty

The three transverse Lyapunov exponents are calculated through periodic QR orthonormalization of the tangent vectors.

In the main calculation, the averaging interval is divided into 400 non-overlapping blocks. Approximate 95% confidence intervals are calculated from Student's t-distribution for groups of 1, 2, and 4 consecutive blocks.

For each exponent, the largest half-width obtained from these groupings is retained as a conservative temporal uncertainty estimate.

These half-widths describe the finite-time Lyapunov estimates and are distinct from the uncertainties obtained by comparing threshold estimates across different initial conditions.

---

## 4. Numerical MSFs and stability regions

The seven numerical MSFs are shown below.

![Seven diffusive MSFs of the HP system](figures/hp_diffusive_msf_seven_d1_040.png)

[PDF version](figures/hp_diffusive_msf_seven_d1_040.pdf)

The numerical curves exhibit three different patterns of transverse stability.

| Migration | MSF type | Observed stability region |
|---|---|---|
| $x$ | I | No negative region |
| $y$ | II | Above a lower threshold |
| $z$ | II | Above a lower threshold |
| $xy$ | II | Above a lower threshold |
| $xz$ | III | Bounded stability interval |
| $yz$ | II | Above a lower threshold |
| $xyz$ | II | Above the isolated largest Lyapunov exponent |

The classification refers to the observed stability regions and zero crossings over the investigated coupling range, together with the analytical results available for the different configurations.

For migration of $x$ alone, the MSF remains positive throughout the numerical coupling grid. No region of transverse stability was found for this configuration.

For $y$, $z$, $xy$, and $yz$, the MSFs become negative after a single observed crossing.

Migration of $xz$ produces a bounded stability window. Increasing the coupling beyond its upper threshold leads to the loss of transverse stability.

For migration of all three populations, the exact identity

```math
\Lambda_{xyz}(r)=\lambda_1-r
```

follows from $G_{xyz}=I_3$, where $\lambda_1$ is the largest Lyapunov exponent of the isolated reference trajectory.

---

## 5. Stability thresholds

The six numerical zero crossings are refined using five initial conditions and an integration step of $\Delta t=0.005$.

The initial-condition ensemble contains $(1,1,1)$ and four additional states generated using NumPy's random number generator with seed `20261108`, with sampling bounds

```math
x_0\in[0.05,1],\qquad
y_0\in[0.01,0.5],\qquad
z_0\in[0.5,15].
```

For each crossing, additional coupling values are evaluated to reduce the width of the sign-changing interval.

The threshold is estimated by local interpolation between points with opposite MSF signs. The refinement criterion compares the width of the crossing interval with the coupling uncertainty inferred from the local MSF slope and the temporal block-based uncertainty.

### Normalized thresholds

To express the stability thresholds relative to the instability of the isolated HP system, the effective coupling threshold $r_c$ is normalized as

```math
\alpha_c=\frac{r_c}{\overline{\lambda}_1},
```

where $\overline{\lambda}_1$ is the mean largest Lyapunov exponent obtained from 16 isolated HP trajectories at $d_1=0.40$:

```math
\overline{\lambda}_1
=
0.006877524\pm0.000053874.
```

The following values correspond to the refined threshold estimates.

| Migration | $r_c$ | $\delta r_c$ | $\alpha_c$ | $\delta\alpha_c$ |
|---|---:|---:|---:|---:|
| $y$ | 0.021250 | 0.000457 | 3.0898 | 0.0650 |
| $z$ | 0.010592 | 0.000271 | 1.5401 | 0.0385 |
| $xy$ | 0.018739 | 0.000531 | 2.7247 | 0.0756 |
| $xz$ (lower) | 0.007862 | 0.000372 | 1.1431 | 0.0535 |
| $xz$ (upper) | 0.135827 | 0.000386 | 19.7495 | 0.1589 |
| $yz$ | 0.007437 | 0.000136 | 1.0814 | 0.0195 |

The reported uncertainties are approximate 95% confidence half-widths.

The uncertainties in $r_c$ are obtained from the five individual crossing estimates. The uncertainties in $\alpha_c$ also include the uncertainty of $\overline{\lambda}_1$, propagated through the first-order delta method with Welch-Satterthwaite effective degrees of freedom. Possible covariance between the two sets of calculations is neglected.

The complete results are available in [`hp_diffusive_msf_threshold_summary_d1_040.csv`](data/hp_diffusive_msf_threshold_summary_d1_040.csv).

![Diffusive MSF stability thresholds](figures/hp_diffusive_msf_thresholds_d1_040.png)

[PDF version](figures/hp_diffusive_msf_thresholds_d1_040.pdf)

### Analytical threshold for full migration

The $xyz$ configuration does not require numerical refinement of its zero crossing because

```math
r_c^{(xyz)}=\lambda_1.
```

For the reference trajectory used in the main MSF calculations, the numerical estimate is

```math
r_c^{(xyz)}
=
0.007137197\pm0.000530742.
```

The corresponding ensemble-based estimate is

```math
\overline{\lambda}_1
=
0.006877524\pm0.000053874.
```

The former uncertainty is obtained from the temporal blocks of one trajectory, whereas the latter describes the uncertainty of the mean over 16 trajectories.

When the same isolated-system exponent is used in the numerator and denominator, the normalized threshold for full migration is exactly

```math
\alpha_c^{(xyz)}=1.
```

### Bounded stability window for xz migration

For the $xz$ configuration, the estimated stability region is

```math
r_1 \lt r \lt r_2,
```

with

```math
r_1\approx0.007862,
\qquad
r_2\approx0.135827.
```

The corresponding condition for a connected, undirected network is

```math
r_1 \lt \sigma\gamma_k \lt r_2, \qquad k=2,\ldots,N.
```

For a given network, the admissible coupling interval is therefore

```math
\frac{r_1}{\gamma_2} \lt \sigma \lt \frac{r_2}{\gamma_N}.
```

Such an interval exists only if

```math
\frac{\gamma_N}{\gamma_2} \lt \frac{r_2}{r_1}.
```

Using the paired lower and upper threshold estimates from the five trajectories, the mean synchronizability ratio is

```math
\overline{\left(\frac{r_2}{r_1}\right)}
=
17.2963\pm0.8037.
```

The ratio is calculated separately for each trajectory before estimating its mean and approximate 95% confidence half-width.

---

## 6. Strong-coupling limits

The behavior of the MSFs for large $r$ can be examined through the conditional variational equations associated with the non-migrating populations.

Let $M$ and $R$ denote the migrating and non-migrating populations, respectively. Separating the corresponding perturbation components gives

```math
\begin{pmatrix}
\dot{\boldsymbol{\xi}}_M\\
\dot{\boldsymbol{\xi}}_R
\end{pmatrix}
=
\begin{pmatrix}
F_{MM}-rI & F_{MR}\\
F_{RM} & F_{RR}
\end{pmatrix}
\begin{pmatrix}
\boldsymbol{\xi}_M\\
\boldsymbol{\xi}_R
\end{pmatrix}.
```

In the strong-coupling limit, the migrating perturbation components are strongly damped. The remaining conditional dynamics are described by

```math
\dot{\boldsymbol{\xi}}_R
=
F_{RR}(\mathbf{s}(t))
\boldsymbol{\xi}_R.
```

The reduced Jacobian is evaluated along the complete three-dimensional HP trajectory. The conditional equations describe selected perturbation components, not an ecological system with fewer populations.

For positive trajectories whose logarithmic population changes grow sublinearly with time, the HP equations imply

```math
\left\langle F_{33}\right\rangle=0
```

and

```math
\left\langle F_{22}\right\rangle
=
\left\langle
\frac{a_2b_2yz}{(1+b_2y)^2}
\right\rangle.
```

The latter average is positive for the persistent positive dynamics considered here.

The analytical expressions and numerical estimates of the seven strong-coupling limits are summarized below.

| Migration | Strong-coupling limit | Value at $d_1=0.40$ |
|---|---|---:|
| $x$ | Largest conditional exponent of $yz$ | 0.094320 |
| $y$ | $\max(\langle F_{11}\rangle,\langle F_{33}\rangle)$ | 0 |
| $z$ | Largest conditional exponent of $xy$ | -0.019980 |
| $xy$ | $\langle F_{33}\rangle$ | 0 |
| $xz$ | $\langle F_{22}\rangle$ | 0.133402 |
| $yz$ | $\langle F_{11}\rangle$ | -0.589854 |
| $xyz$ | $\lim_{r\to\infty}(\lambda_1-r)$ | $-\infty$ |

The nonzero finite limits are numerical estimates. The zero limits for $y$ and $xy$ follow from the analytical identities under the stated assumptions and the negative numerical estimate of $\langle F_{11}\rangle$.

The positive limit of $\Lambda_{xz}(r)$ explains why sufficiently strong $xz$ coupling cannot maintain transverse stability.

The MSFs for $y$ and $xy$ approach zero from negative values over the large-coupling range investigated. Their zero limiting values do not establish the sign at every finite coupling value. No additional crossing was observed within the numerical range.

The corresponding numerical outputs are stored in [`hp_diffusive_msf_strong_coupling_d1_040.npz`](data/hp_diffusive_msf_strong_coupling_d1_040.npz).

---

## 7. Numerical validation and robustness

Several complementary checks are used to examine the numerical MSFs and their stability thresholds.

### Jacobian and analytical identities

The analytical HP Jacobian is checked against centered finite differences.

At zero coupling, the seven MSFs must coincide with the isolated largest Lyapunov exponent:

```math
\Lambda_m(0)=\lambda_1.
```

For full migration, all three Lyapunov exponents satisfy

```math
\lambda_j^{(xyz)}(r)=\lambda_j(0)-r,
\qquad j=1,2,3.
```

The maximum numerical discrepancy in this identity over the main coupling grid is approximately $7.1\times10^{-14}$.

The Lyapunov trace identity provides an additional consistency check:

```math
\sum_{j=1}^{3}\lambda_j^{(m)}(r)
=
\sum_{j=1}^{3}\lambda_j(0)
-
r\,\mathrm{tr}(G_m).
```

This identity is evaluated numerically using the finite-time Lyapunov spectra obtained along the same reference trajectory.

Of the 434 variational systems in the main calculation, 430 satisfy the trace-residual tolerance of $10^{-6}$.

The four exceptions occur at $r=100$ for the configurations $x$, $y$, $xz$, and $yz$. Halving the integration step reduces their trace residuals by a factor of approximately 33.

This reduction supports the interpretation that the residuals are associated with discretization errors. It does not, by itself, establish convergence of every individual Lyapunov exponent.

### Temporal convergence

The finite-time estimates are examined through temporal block statistics and comparisons between the first and second halves of the averaging interval. The stationarity diagnostic uses the estimated uncertainty of the difference between the two half-means, rather than the uncertainty of the mean over the complete interval.

The main audit identifies 18 temporal stationarity flags among the 434 variational systems. The largest ratio between the absolute difference of the two half-means and its estimated 95% threshold is approximately 1.30. In every flagged case, the magnitude of the estimated MSF exceeds its approximate 95% confidence half-width by a factor greater than 7.5.

Three grid points have approximate block-based confidence intervals that include zero, one each for $xy$, $xz$, and $yz$. All three are located near zero crossings and are examined further in the local threshold calculations.

The stationarity diagnostics support the reported signs at the flagged grid points, but do not establish convergence in the infinite-time limit.

### Threshold resolution and time-step dependence

The six numerical thresholds are estimated by local linear interpolation between neighboring coupling values $r_-$ and $r_+$ with opposite MSF signs:

```math
\widehat{r}_c
=
r_-
-
\Lambda_m(r_-)
\frac{r_+-r_-}{\Lambda_m(r_+)-\Lambda_m(r_-)}.
```

Writing $\Delta r=r_+-r_-$, the refinement criterion is

```math
\Delta r
\leq
\frac{
\max\left(\delta\Lambda_m(r_-),\delta\Lambda_m(r_+)\right)
}{
\left|
\frac{\Lambda_m(r_+)-\Lambda_m(r_-)}{\Delta r}
\right|
},
```

where $\delta\Lambda_m$ denotes the approximate temporal 95% confidence half-width. This criterion is satisfied for all six thresholds and all five initial conditions. The largest ratio between the bracket width and the uncertainty-based target is approximately 0.890.

Comparisons between $\Delta t=0.01$ and $\Delta t=0.005$ give mean threshold shifts whose approximate paired 95% confidence intervals include zero for all six crossings. The largest absolute mean shifts are approximately $3.19\times10^{-4}$ for $y$ and $2.84\times10^{-4}$ for the upper $xz$ threshold.

These comparisons assess the sensitivity of the threshold estimates to the integration step. They do not rule out residual discretization errors.

### Averaging-time dependence

Two selected threshold calculations are repeated with $T_{\mathrm{avg}}=200000$ to examine their sensitivity to the averaging interval.

| Threshold | Initial condition | $T_{\mathrm{avg}}=100000$ | $T_{\mathrm{avg}}=200000$ | Stationarity ratio for the longer run |
|---|---|---:|---:|---:|
| $xz$ (lower) | IC 01 | 0.008033528 | 0.007919009 | 0.418 |
| $z$ | IC 04 | 0.010598857 | 0.010818323 | 0.399 |

Both stationarity ratios are below one, the value used to flag differences between temporal halves.

The threshold uncertainties reported in Section 5 describe the finite-time variability among the five sampled trajectories. They do not explicitly include systematic errors associated with the integration step or the local interpolation. The time-step and averaging-time comparisons provide separate numerical checks of these effects.

The detailed threshold comparisons are available in [`threshold_comparison.csv`](data/threshold_checks/threshold_comparison.csv) and [`threshold_comparison.npz`](data/threshold_checks/threshold_comparison.npz).

Independent tests of the shared numerical routines are contained in [`test_suite.ipynb`](../test_suite.ipynb). The analytical identities and numerical comparisons support the reported MSFs and threshold estimates within the numerical settings examined.

---

## 8. Numerical data and figures

The numerical outputs are stored in [`data/`](data/), with additional threshold diagnostics in [`data/threshold_checks/`](data/threshold_checks/).

| File or file pattern | Contents |
|---|---|
| `hp_diffusive_msf_configuration.json` | Physical parameters, numerical settings, migration configurations, and provenance |
| `hp_diffusive_msf_<migration>_d1_040.npz` | Main MSF calculations for the seven migration configurations |
| `hp_diffusive_msf_high_r_dt_check_d1_040.npz` | Reduced-step checks at large coupling |
| `hp_diffusive_msf_threshold_anchors_ic*_d1_040.npz` | Initial coupling samples used in threshold calculations |
| `hp_diffusive_msf_threshold_points_ic*_d1_040.npz` | Additional coupling samples near the zero crossings |
| `hp_diffusive_msf_xz_local_ic*_d1_040.npz` | Local calculations for the bounded $xz$ stability window |
| `hp_diffusive_msf_xz_dt005_ic*_d1_040.npz` | Refined $xz$ calculations at $\Delta t=0.005$ |
| `hp_diffusive_msf_other_dt005_ic*_d1_040.npz` | Refined calculations for $y$, $z$, $xy$, and $yz$ at $\Delta t=0.005$ |
| `hp_diffusive_msf_threshold_summary_d1_040.csv` | Final numerical and normalized threshold estimates |
| `hp_diffusive_msf_threshold_summary_d1_040.npz` | Detailed threshold estimates and associated numerical diagnostics |
| `hp_diffusive_msf_strong_coupling_d1_040.npz` | Conditional Lyapunov exponents and strong-coupling estimates |
| `threshold_checks/threshold_comparison.csv` and `.npz` | Comparisons and validation of the refined thresholds |

In the main MSF file pattern, `<migration>` denotes one of `x`, `y`, `z`, `xy`, `xz`, `yz`, or `xyz`. The initial-condition index in the threshold files ranges from `00` to `04`.

The `threshold_checks/` directory also contains supplementary outputs from earlier refinement and extended-averaging calculations. The current notebook uses the consolidated datasets for its final threshold calculations.

The figures are available in PNG and PDF formats in [`figures/`](figures/):

| Figure | PNG | PDF |
|---|---|---|
| Seven diffusive MSFs | [PNG](figures/hp_diffusive_msf_seven_d1_040.png) | [PDF](figures/hp_diffusive_msf_seven_d1_040.pdf) |
| Stability thresholds | [PNG](figures/hp_diffusive_msf_thresholds_d1_040.png) | [PDF](figures/hp_diffusive_msf_thresholds_d1_040.pdf) |

---

## 9. Execution and reproducibility

The notebook [`hp_diffusive_msf.ipynb`](hp_diffusive_msf.ipynb) should be executed from the `02_diffusive_msf/` directory, using the Python environment described in the [main README](../README.md) and [`requirements.txt`](../requirements.txt).

The normalization of the thresholds uses the 16 isolated-system Lyapunov spectra stored in [`hp_d1_040_checks.csv`](../01_isolated_hp/01_chaos_characterization/data/hp_d1_040_checks.csv). This file is generated during the [working-point analysis](../01_isolated_hp/01_chaos_characterization/hp_working_points_checks.ipynb) and is already included in the repository.

The complete isolated-system NPY trajectories are not required for the diffusive MSF calculations. The reference HP trajectory and the corresponding variational equations are integrated together within each numerical batch.

The exported data and figures permit examination of the existing results without repeating the long integrations. Executing cells that generate numerical outputs may overwrite the corresponding files.

The seven diffusive MSFs at $d_1=0.40$ provide the reference results for the subsequent analysis of nonlinear pairwise couplings and higher-order interactions.
