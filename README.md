# HP-MSF Synchronizability

# UNDER CONSTRUCTION

This repository is currently under active development. Numerical implementations, results, figures, and documentation are incorporated progressively as the different stages of the project are completed.

---

## About this repository

This repository contains the numerical implementation and results of a study of **synchronizability in networks of Hastings-Powell (HP) ecological systems** within the **Master Stability Function (MSF)** framework.

The work begins with the characterization of the chaotic dynamics of the isolated HP system. These dynamics provide the reference trajectories for the subsequent study of the transverse stability of synchronous solutions under different coupling mechanisms.

The project is organized progressively as

```math
\text{Isolated HP system}
\longrightarrow
\text{Diffusive migration}
\longrightarrow
\text{Nonlinear pairwise couplings}
\longrightarrow
\text{Higher-order interactions}.
```

The numerical analysis of the isolated HP system and the calculation of the seven diffusive MSFs at the main working point are currently available in the repository.

---

## 1. Isolated HP system

The first stage is devoted to establishing and characterizing the chaotic dynamics of the isolated HP model before introducing interactions between ecological patches.

### 1.1 Chaos characterization

The dynamical behavior of the HP system is examined as the mortality parameter $d_1$ is varied.

The analysis combines bifurcation information and Lyapunov exponents to identify chaotic regimes, distinguish them from nearby periodic windows, and examine the dependence of the observed dynamics on the numerical settings and initial conditions.

The numerical work includes global and fine parameter scans, Lyapunov-spectrum calculations, continuation tests, and additional robustness checks.

Four working points are considered:

```math
d_1 \in \{0.40,\;0.38,\;0.3770,\;0.3530\}.
```

The value $d_1=0.40$ is used as the main working point for the diffusive MSF calculations.

The corresponding notebooks, numerical data, and figures are stored in [`01_isolated_hp/01_chaos_characterization/`](01_isolated_hp/01_chaos_characterization/).

### 1.2 Isolated dynamics

The dynamics at the four working points are examined through population time series, three-dimensional attractors, phase-space projections, Lyapunov-spectrum convergence, block-based uncertainty estimates, sensitivity to nearby initial conditions, and comparisons between initial-condition ensembles.

The corresponding notebook, numerical data, figures, and animations are stored in [`01_isolated_hp/02_isolated_dynamics/`](01_isolated_hp/02_isolated_dynamics/).

Further details are provided in the [isolated HP system documentation](01_isolated_hp/README.md).

---

## 2. Diffusive migration

The second stage applies the classical MSF formalism to networks of identical HP systems coupled through diffusive migration.

The HP system contains three populations: basal prey ($x$), intermediate predator ($y$), and top predator ($z$). Seven non-empty migration configurations are therefore possible:

```math
m \in \{x,\;y,\;z,\;xy,\;xz,\;yz,\;xyz\}.
```

For each configuration, the corresponding MSF $\Lambda_m(r)$ is calculated as the largest Lyapunov exponent of the variational equation

```math
\dot{\boldsymbol{\xi}}
=
\left[F(\mathbf{s}(t))-rG_m\right]
\boldsymbol{\xi},
```

where $F(\mathbf{s}(t))$ is the Jacobian of the isolated HP system evaluated along the synchronous trajectory, $G_m$ is the coupling Jacobian, and $r=\sigma\gamma_k$ is the effective coupling parameter.

For a connected, undirected network, linear transverse stability of the synchronous solution requires

```math
\Lambda_m(\sigma\gamma_k)<0,
\qquad k=2,\ldots,N.
```

The current calculations correspond to $d_1=0.40$ and include the seven diffusive MSFs, numerical estimates of their stability thresholds, and additional robustness checks involving initial conditions, integration steps, and averaging times.

The corresponding notebook, numerical data, and figures are stored in [`02_diffusive_msf/`](02_diffusive_msf/).

Further details are provided in the [diffusive MSF documentation](02_diffusive_msf/README.md).

---

## Repository structure

```text
hp-msf-synchronizability/
│
├── 01_isolated_hp/
│   ├── README.md
│   │
│   ├── 01_chaos_characterization/
│   │   ├── hp_global_d1_scan.ipynb
│   │   ├── hp_fine_d1_scans.ipynb
│   │   ├── hp_working_points_checks.ipynb
│   │   ├── hp_continuation_robustness_checks.ipynb
│   │   ├── data/
│   │   └── figures/
│   │
│   └── 02_isolated_dynamics/
│       ├── hp_isolated_dynamics.ipynb
│       ├── data/
│       └── figures/
│
├── 02_diffusive_msf/
│   ├── README.md
│   ├── hp_diffusive_msf.ipynb
│   ├── data/
│   │   └── threshold_checks/
│   └── figures/
│
├── src/
│   ├── hp_core.py
│   └── msf_diffusive.py
│
├── test_suite.ipynb
├── requirements.txt
├── README.md
└── .gitignore
```

---

## Numerical organization

The numerical implementation is centralized in two shared Python modules:

- [`src/hp_core.py`](src/hp_core.py): HP equations, analytical Jacobian, numerical integration, and Lyapunov-spectrum routines.
- [`src/msf_diffusive.py`](src/msf_diffusive.py): diffusive variational equations and the numerical routines used to calculate the corresponding Lyapunov spectra.

Jupyter notebooks organize the numerical experiments, analysis, and visualization of the results. Numerical outputs are stored in `data/`, while figures and animations are stored in `figures/`.

The notebook [`test_suite.ipynb`](test_suite.ipynb) contains numerical tests of the shared implementation.

Experiment configurations and metadata are included with the corresponding numerical results.

---

## Numerical environment and reproducibility

The numerical environment used for the isolated-dynamics and diffusive-MSF calculations is based on Python 3.14.4.

The numerical dependencies and their recorded versions are listed in [`requirements.txt`](requirements.txt).

The notebooks require a Jupyter-compatible environment with the corresponding Python kernel.

Each experimental notebook should be executed from its containing directory so that the relative paths to the shared numerical modules, data, and figures are resolved correctly. The test suite should be executed from the repository root.

Some calculations involve long integration and averaging intervals. The exported numerical results and figures are provided to allow their examination without repeating every simulation.

### Full numerical trajectories

The four complete trajectories of the isolated HP system are available as supplementary numerical data through [GitHub Releases](https://github.com/javierg0mez/hp-msf-synchronizability/releases/tag/hp-trajectory-data-v1).

| $d_1$ | File |
|---|---|
| $0.40$ | `hp_d1_040_full_trajectory.npy` |
| $0.38$ | `hp_d1_038_full_trajectory.npy` |
| $0.3770$ | `hp_d1_0377_full_trajectory.npy` |
| $0.3530$ | `hp_d1_0353_full_trajectory.npy` |

Each file contains approximately 458 MiB of numerical trajectory data. The SHA-256 checksums of the published files have been verified against the original numerical outputs.

These files are distributed separately from the Git history because of their size.

For use with the isolated-dynamics notebook, the downloaded files should be placed in

```text
01_isolated_hp/02_isolated_dynamics/data/
```

The notebook also contains the numerical routines required to regenerate the complete trajectories. Executing the trajectory-generation cells regenerates the corresponding NPY files.

---

## Next stages

The seven diffusive MSFs provide reference results for the subsequent study of more general coupling mechanisms.

The next stage will examine nonlinear and ecologically motivated pairwise couplings between HP systems.

The analysis will subsequently be extended to higher-order interactions, where the stability of synchronous solutions may depend on interactions involving more than two ecological patches.

---

## Current status

**UNDER CONSTRUCTION**

| Research stage | Status |
|---|---|
| Chaos characterization of the isolated HP system | Available |
| Isolated dynamics at four working points | Available |
| Seven diffusive MSFs at $d_1=0.40$ | Available |
| Nonlinear pairwise couplings | Planned |
| Higher-order interactions | Planned |
