# Isolated Hastings-Powell system

This directory contains the numerical analysis of the isolated Hastings-Powell (HP) system. The purpose of this stage is to characterize its chaotic dynamics and establish suitable working points for the subsequent study of synchronizability.

The calculations are organized into two parts: exploration of the parameter space and detailed analysis of the dynamics at the selected parameter values.

---

## Model and parameters

The isolated HP system describes a three-species food chain consisting of a basal prey population $x$, an intermediate predator population $y$, and a top predator population $z$.

The equations governing the population dynamics are

```math
\begin{aligned}
\dot{x} &= x(1-x)-\frac{a_1xy}{1+b_1x},\\
\dot{y} &= \frac{a_1xy}{1+b_1x}
           -\frac{a_2yz}{1+b_2y}-d_1y,\\
\dot{z} &= \frac{a_2yz}{1+b_2y}-d_2z.
\end{aligned}
```

Throughout the numerical analysis, the following parameters remain fixed:

```math
a_1=5.0,\qquad
a_2=0.1,\qquad
b_1=3.0,\qquad
b_2=2.0,\qquad
d_2=0.01.
```

The mortality parameter $d_1$ is varied to examine the different dynamical regimes of the system.

---

## Contents

```text
01_isolated_hp/
│
├── 01_chaos_characterization/
│   ├── hp_global_d1_scan.ipynb
│   ├── hp_fine_d1_scans.ipynb
│   ├── hp_working_points_checks.ipynb
│   ├── hp_continuation_robustness_checks.ipynb
│   ├── data/
│   └── figures/
│
├── 02_isolated_dynamics/
│   ├── hp_isolated_dynamics.ipynb
│   ├── data/
│   └── figures/
│
└── README.md
```

---

## 1. Chaos characterization

The calculations in [`01_chaos_characterization/`](01_chaos_characterization/) examine how the isolated dynamics change with $d_1$. Bifurcation information and Lyapunov spectra are used together to distinguish chaotic regimes from periodic windows and to investigate the dependence of the observed dynamics on the initial conditions.

The numerical analysis is distributed among four notebooks.

### `hp_global_d1_scan.ipynb`

[Open notebook](01_chaos_characterization/hp_global_d1_scan.ipynb)

Global exploration of the parameter interval

```math
0.3500\leq d_1\leq 0.5000
```

using a parameter step of $\Delta d_1=0.0005$.

The analysis includes the full Lyapunov spectrum, successive local maxima of $z$, and upward and downward continuation calculations. The continuation results are compared with those obtained from the fixed initial condition $(1,1,1)$.

Additional long integrations examine parameter values at which the different continuation histories lead to conflicting dynamical classifications.

### `hp_fine_d1_scans.ipynb`

[Open notebook](01_chaos_characterization/hp_fine_d1_scans.ipynb)

Higher-resolution exploration of selected parameter intervals identified in the global scan.

The calculations examine the neighborhoods of the working points and candidate values, as well as the periodic window around $d_1=0.45$.

Selected intervals are explored using three initialization histories: a fixed initial condition, upward continuation, and downward continuation.

### `hp_working_points_checks.ipynb`

[Open notebook](01_chaos_characterization/hp_working_points_checks.ipynb)

Detailed numerical checks at the main working point and the additional candidate values.

The analysis includes:

- Lyapunov spectra from different initial conditions.
- Time-step convergence checks.
- Temporal convergence and block-based uncertainty estimates.
- Distributions of successive maxima of $z$.
- Return maps constructed from successive maxima.
- Extended initial-condition screening and comparisons between candidate working points.

The calculations provide numerical evidence for the persistence of chaotic dynamics over the initial conditions and integration intervals examined.

### `hp_continuation_robustness_checks.ipynb`

[Open notebook](01_chaos_characterization/hp_continuation_robustness_checks.ipynb)

Additional calculations devoted to parameter regions where the global continuation results require closer examination.

These include the investigation of distinct periodic branches, extended initial-condition screening at conflicting parameter values, long Lyapunov integrations, temporal convergence diagnostics, and Kaplan-Yorke dimension estimates.

The purpose is to distinguish persistent chaotic dynamics from periodic behavior and long transients, and to examine the possible dependence of the asymptotic dynamics on the initial state.

### Working points

Four parameter values are considered in the detailed isolated-dynamics analysis:

| $d_1$ | Role in the current study |
|---:|---|
| 0.4000 | Confirmed main working point |
| 0.3800 | Historical candidate |
| 0.3770 | Additional candidate |
| 0.3530 | Additional candidate |

The value $d_1=0.4000$ is used in the current diffusive MSF calculations. The remaining values are retained for comparison and for the evaluation of a possible second working point.

A positive largest Lyapunov exponent along the examined trajectories does not, by itself, establish the absence of other attractors at the same parameter value.

The numerical outputs and figures are available in the corresponding [`data/`](01_chaos_characterization/data/) and [`figures/`](01_chaos_characterization/figures/) directories.

---

## 2. Isolated dynamics

The notebook [`hp_isolated_dynamics.ipynb`](02_isolated_dynamics/hp_isolated_dynamics.ipynb) examines the dynamics at the four parameter values in greater detail.

The numerical analysis includes:

- Population time series.
- Three-dimensional attractors and two-dimensional phase-space projections.
- Running and block-based Lyapunov exponents.
- Uncertainty estimates and temporal convergence diagnostics.
- Sensitivity to nearby initial conditions.
- Comparisons between single-trajectory and ensemble Lyapunov estimates.
- Kaplan-Yorke dimensions.
- Animations of the population dynamics and their trajectories in phase space.

### Numerical integration

The state and tangent dynamics are integrated using the fixed-step fourth-order Runge-Kutta method (RK4). The Lyapunov spectrum is calculated using Gram-Schmidt orthonormalization of the tangent vectors.

The main settings used in the detailed isolated-dynamics calculations are:

| Numerical setting | Value |
|---|---:|
| Initial state | $(1,1,1)$ |
| Integration step, $\Delta t$ | 0.01 |
| Transient time | 20,000 |
| Tangent-vector alignment time | 5,000 |
| Lyapunov averaging time | 200,000 |
| Orthonormalization interval | 1 |
| Lyapunov block length | 2,500 |
| Number of Lyapunov blocks | 80 |

These settings correspond to the detailed isolated-dynamics calculations. The Lyapunov runs are independent of the stored full numerical trajectories. The global and fine parameter scans use their own numerical configurations, documented in the corresponding notebooks and exported data files.

### Lyapunov spectrum

The Lyapunov exponents are ordered as

```math
\lambda_1\geq\lambda_2\geq\lambda_3.
```

The numerical spectrum of a chaotic attractor in the three-dimensional autonomous HP system is expected to satisfy

```math
\lambda_1>0,\qquad
\lambda_2=0,\qquad
\lambda_3<0.
```

The following table summarizes the single-trajectory estimates obtained from the initial state $(1,1,1)$.

| $d_1$ | $\lambda_1$ | $\lambda_2$ | $\lambda_3$ |
|---:|---:|---:|---:|
| 0.4000 | 0.00703935 | $-7.42\times10^{-6}$ | -0.464095 |
| 0.3800 | 0.01038804 | $-1.74\times10^{-7}$ | -0.465575 |
| 0.3770 | 0.01043117 | $6.58\times10^{-6}$ | -0.463488 |
| 0.3530 | 0.01276832 | $1.41\times10^{-6}$ | -0.459126 |

The computed values of $\lambda_2$ are retained as numerical estimates rather than being set artificially to zero.

For these four trajectories, the largest Lyapunov exponent is positive, the middle exponent is close to zero within the estimated numerical uncertainty, and the third exponent is negative.

The complete numerical results are available in [`hp_lyapunov_summary.csv`](02_isolated_dynamics/data/hp_lyapunov_summary.csv).

### Uncertainty and temporal convergence

The Lyapunov averaging interval is divided into non-overlapping time blocks. Approximate 95% confidence intervals are calculated using Student's t-distribution for blocks grouped in sets of 1, 2, and 4.

For each exponent, the largest half-width obtained from these groupings is retained as a conservative uncertainty estimate. These half-widths are not standard errors.

Temporal convergence is examined through running Lyapunov estimates, the evolution of the individual blocks, and comparisons between the first and second halves of the averaging interval. A two-sided Welch test at the 5% significance level is used as an additional diagnostic. Failure to reject equality of the half-means is not proof of stationarity.

As a numerical consistency check, the sum of the Lyapunov exponents is compared with the temporal mean of the trace of the Jacobian. The corresponding identity is

```math
\sum_{i=1}^{3}\lambda_i = \left\langle \mathrm{tr}\,F(\mathbf{s}(t)) \right\rangle_t,
```

where $F(\mathbf{s}(t))$ is the Jacobian of the HP system evaluated along the trajectory. The numerical estimates satisfy this identity to within approximately $1.5\times10^{-8}$ for all four trajectories.

### Comparison between initial-condition ensembles

The single-trajectory estimates are compared with ensembles of 16 Lyapunov spectra for each parameter value.

| $d_1$ | Ensemble mean of $\lambda_1$ | Approximate 95% interval half-width |
|---:|---:|---:|
| 0.4000 | 0.00687752 | 0.00005387 |
| 0.3800 | 0.01054617 | 0.00004853 |
| 0.3770 | 0.01042232 | 0.00005752 |
| 0.3530 | 0.01265494 | 0.00006276 |

The ensemble uncertainty describes the uncertainty of the ensemble mean estimated from the 16 spectrum calculations. It is distinct from the temporal block-based uncertainty of a single trajectory.

The initial-condition sampling and initialization protocols are not identical for all four parameter values. Their definitions and provenance are documented in [`hp_lyapunov_ensemble_comparison.csv`](02_isolated_dynamics/data/hp_lyapunov_ensemble_comparison.csv).

---

## 3. Numerical data and figures

The numerical outputs of the isolated-dynamics analysis are stored in [`02_isolated_dynamics/data/`](02_isolated_dynamics/data/).

The main files include:

| File or file pattern | Contents |
|---|---|
| `hp_lyapunov_summary.csv` | Single-trajectory Lyapunov spectra and numerical diagnostics |
| `hp_lyapunov_ensemble_comparison.csv` | Single-trajectory and ensemble comparison |
| `hp_d1_*_lyapunov_blocks.csv` | Individual Lyapunov time blocks |
| `hp_d1_*_lyapunov_grouped_errors.csv` | Uncertainty estimates for different block groupings |
| `hp_d1_*_lyapunov_running.npz` | Running Lyapunov estimates |
| `hp_d1_*_sensitivity.npz` | Nearby trajectories and their separation |
| `hp_experiment_metadata.json` | Physical parameters, numerical settings, software versions, and data provenance |

The corresponding static figures are provided in PNG and PDF formats in [`02_isolated_dynamics/figures/`](02_isolated_dynamics/figures/).

The population dynamics at each parameter value can also be examined through the following animations:

| $d_1$ | Animation |
|---:|---|
| 0.4000 | [GIF](02_isolated_dynamics/figures/hp_d1_040_dynamics.gif) |
| 0.3800 | [GIF](02_isolated_dynamics/figures/hp_d1_038_dynamics.gif) |
| 0.3770 | [GIF](02_isolated_dynamics/figures/hp_d1_0377_dynamics.gif) |
| 0.3530 | [GIF](02_isolated_dynamics/figures/hp_d1_0353_dynamics.gif) |

### Full numerical trajectories

The four complete post-transient trajectories are distributed separately through [GitHub Releases](https://github.com/javierg0mez/hp-msf-synchronizability/releases/tag/hp-trajectory-data-v1).

Each trajectory contains 20,000,001 states, stored as a NumPy array with shape

```text
(20000001, 3)
```

and data type `float64`.

The three columns correspond to $x$, $y$, and $z$, respectively. The stored trajectory covers the interval

```math
20000\leq t\leq 220000
```

with a sampling step of $\Delta t=0.01$.

| $d_1$ | Full trajectory |
|---:|---|
| 0.4000 | `hp_d1_040_full_trajectory.npy` |
| 0.3800 | `hp_d1_038_full_trajectory.npy` |
| 0.3770 | `hp_d1_0377_full_trajectory.npy` |
| 0.3530 | `hp_d1_0353_full_trajectory.npy` |

Each file occupies approximately 458 MiB. The integrity of the published files has been verified against the original numerical outputs using SHA-256 checksums.

The corresponding local directory is

```text
01_isolated_hp/02_isolated_dynamics/data/
```

The notebook generates these arrays directly on disk using NumPy memory mapping. Running the trajectory-generation cells recreates the corresponding NPY files, overwriting existing files with the same names. Downloaded trajectories may therefore be preserved separately when repeating the numerical experiments.

---

## 4. Suggested reading and execution order

The notebooks follow the numerical development of the isolated-system analysis:

```text
hp_global_d1_scan.ipynb
        ↓
hp_fine_d1_scans.ipynb
        ↓
hp_working_points_checks.ipynb
        ↓
hp_continuation_robustness_checks.ipynb
        ↓
hp_isolated_dynamics.ipynb
```

Each notebook should be executed from its containing directory.

The shared numerical routines are provided by [`src/hp_core.py`](../src/hp_core.py), which contains the HP equations, their analytical Jacobian, numerical integration routines, and Lyapunov-spectrum utilities.

The numerical dependencies are documented in [`requirements.txt`](../requirements.txt). The shared implementation can be examined and tested using [`test_suite.ipynb`](../test_suite.ipynb).

The exported data and figures are provided so that the results can be examined without repeating all the numerical integrations.

The chaotic dynamics at the confirmed main working point, $d_1=0.4000$, provide the reference for the [diffusive MSF analysis](../02_diffusive_msf/).
