<div align="center">

# Machine learning and physics-informed modelling for chemical and materials engineers

## Volume I: Foundations

**An open book of executed notebooks, from a first line of Python to regularized regression on molecular
graphs — with every method written out in NumPy and checked against an exact result.**

[![tests](https://github.com/ktwyw/engml-1-foundations/actions/workflows/tests.yml/badge.svg)](https://github.com/ktwyw/engml-1-foundations/actions/workflows/tests.yml)
[![book](https://github.com/ktwyw/engml-1-foundations/actions/workflows/book.yml/badge.svg)](https://ktwyw.github.io/engml-1-foundations/)
[![Python](https://img.shields.io/badge/python-3.10%2B-blue.svg)](pyproject.toml)
[![Notebooks](https://img.shields.io/badge/notebooks-36%20executed-brightgreen.svg)](#whats-inside)
[![Code: MIT](https://img.shields.io/badge/code-MIT-green.svg)](LICENSE)
[![Text: CC BY 4.0](https://img.shields.io/badge/text-CC%20BY%204.0-lightgrey.svg)](DATA_LICENSE.md)

<img src="docs/images/corresponding_states.gif" width="820" alt="Vapour-pressure curves of sixteen compounds against temperature, and the same curves in reduced variables, where they form one family ordered by the acentric factor">

<sub>Left: the vapour pressure of the 16 compounds of the course, from the Lee–Kesler correlation with tabulated critical constants. Right: the same curves in reduced variables, where they form one family ordered by a single number, the acentric factor. The symbols are the normal boiling points (Lecture 6). (<code>scripts/make_readme_animation.py</code>)</sub>

</div>

Machine learning in chemical and materials engineering starts from data that have units, obey
balances and come from molecules with a structure. A model that ignores these can fit a table and
still be wrong outside it. This volume teaches the foundations in that order: first computing with
quantities that have units, then the scaling laws that reduce a problem before any fitting
(dimensional analysis, corresponding states), then the description of a molecule by its graph, and
only then regression, with the tools that keep it honest (splits that test extrapolation,
diagnostics of collinearity, penalties and their selection). It has **18 lectures in four parts**,
each an executed notebook with **two figures and three exercises**, **worked solutions** in
[`solutions/`](solutions), a small tested Python package (**`engml_1_foundations`**) whose core needs NumPy alone,
and a list of **[suggested references](docs/references.md)**. No programming experience is assumed.

> **Start in 60 seconds:** open [Lecture 0](notebooks/part1_python/00_zero_to_python_variables_units_and_species_dicts.ipynb) here on GitHub (the notebooks are stored with
> their outputs): the ideal-gas law as a first Python function, a table of 16 compounds, and how
> large an error a forgotten unit conversion makes.

> **Status:** version 1.0.0. All 18 lectures are written, each with executed worked solutions.
> This is the first of three volumes; see the [roadmap](#roadmap).

## Why this book?

- **Physics before fitting.** Units, dimensional homogeneity and scaling come before the first
  regression, because they decide which features a model should be given.
- **No black boxes.** Every method (scalers, graph descriptors, least squares, ridge, lasso, elastic
  net, logistic regression) is written out in a few dozen lines of NumPy in the `engml_1_foundations` package, and
  each lecture prints the source of the function it uses.
- **Every method is checked.** Each lecture compares the library with a calculation done by hand in
  the notebook, and with an exact result where one exists: a theorem of graph theory, a closed form,
  a limit. The differences are printed.
- **Pictures beside the theory.** Two figures in every lecture, computed in the notebook.
- **Honest about what the data support.** The data sets are small, and several are synthetic and
  labelled so. Where a result is weaker than one would like (the capstone's branching feature does
  not improve the held-out error; a classifier's probabilities are set by its penalty), the lecture
  says so.

## What the checks show

<p align="center">
<img src="docs/images/checks_10.png" width="820" alt="Wiener index and algebraic connectivity of chains and stars of 3 to 12 atoms, computed by the library, on the curves of their exact formulas">
</p>

Graph descriptors computed by `engml_1_foundations.descriptors` (symbols) against their exact formulas (lines), for
chains and stars of 3 to 12 atoms (Lecture 10). The table collects checks of this kind from the
lectures, and, in its last rows, how well the fitted models predict compounds that were kept out
of the fits.

| Check | Computed | Reference | Agreement |
|---|---|---|---|
| Molar volume of an ideal gas at 273.15 K and 1 atm | `foundations.ideal_gas_molar_volume` | 22.413 969 545 L/mol (CODATA 2018) | 10⁻¹⁰ |
| Component balances of a three-column train | `np.linalg.solve` | the feed | 7 × 10⁻¹⁵ kmol/h |
| All-pairs squared distances | broadcasting | expansion through inner products | 3 × 10⁻¹⁴ |
| H···H distance in methane | from the coordinates | √(8/3) *r*<sub>CH</sub> | all printed digits |
| Re, Pr and Nu in SI and in CGS units | `verify_dimensional_homogeneity` | the same number in both | 2 × 10⁻¹⁶ |
| Null space of the dimensional matrix | SVD basis | **D B** = 0; Re, Pr, Nu rebuilt from the basis | 3 × 10⁻¹⁶; 6 × 10⁻¹⁶ |
| Lee–Kesler correlation | value at the critical point; definition of ω at *T*<sub>r</sub> = 0.7 | 1; ω | 5 × 10⁻⁵; 3 × 10⁻⁵ (rounding of the published coefficients) |
| Vapour pressure at the normal boiling point, 16 compounds | Lee–Kesler with tabulated *T*<sub>c</sub>, *P*<sub>c</sub>, ω | 1 atm | mean 0.8 % (hydrocarbons), 1.0 % (alcohols); largest 2.6 % |
| Wiener, Zagreb and Randić indices of chains and stars | `graph_topological_descriptors` | exact formulas | exact |
| Second Laplacian eigenvalue of a chain | the same | 2(1 − cos π/*N*) | 3 × 10⁻¹⁶ |
| Descriptors after renumbering the atoms | ten random permutations | the same values | 7 × 10⁻¹⁶ |
| Least squares | normal equations | QR and SVD solvers | 9 × 10⁻¹² |
| Leave-one-out errors | hat-matrix formula | eight separate fits | 9 × 10⁻¹² K |
| Variance inflation factors | diagonal of **R**⁻¹ | 1/(1 − *R*<sub>j</sub>²); 1/(1 − ρ²) for two features | 6 × 10⁻¹² |
| Effective degrees of freedom of ridge | trace of the hat matrix | 1 + Σ σ<sub>k</sub>²/(σ<sub>k</sub>² + λ) | all printed digits |
| Penalty chosen by GCV | `ridge_gcv_score` on a grid | exact leave-one-out (PRESS) | the same grid point |
| Lasso on an orthogonal design | coordinate descent | soft threshold of the least-squares weights | all printed digits |
| Lasso optimality conditions | correlation of each kept feature with the residual | the penalty α | equal; smaller for removed features |
| Elastic net limits | mixing parameter 1 and 0 | lasso; ridge | 0; 10⁻¹⁶ |
| Logistic regression | Newton's method | zero gradient at the solution | 10⁻¹⁵ |
| Boiling points of alkanes from size and branching | fit to 8 alkanes: 1.5 K | 4 isomers kept out of the fit | mean error 0.8 K, largest 1.5 K |
| Capstone: 16 compounds, 3 held out | four features, ridge with GCV | held-out *T*<sub>b</sub> and *T*<sub>c</sub> | *T*<sub>b</sub> within 4.6 K (mean 3.3 K); *T*<sub>c</sub> within 0.65 % |
| Capstone on isopentane, which is not in the database | predicted from the graph | measured values | *T*<sub>b</sub> 0.6 K high; *T*<sub>c</sub> 1.8 % low, which makes the vapour pressure 20 % high |

The 160 checks of the whole package, with their values, are listed in [docs/validation.md](docs/validation.md).

## Gallery

Each lecture has two figures; one from each is shown here.

| | |
|---|---|
| <img src="docs/images/gallery_00.png" width="400" alt="The 16 compounds of the course: Guldberg's rule, and what a hydroxyl group does to a boiling point"><br>The 16 compounds of the course: Guldberg's rule, and what a hydroxyl group does to a boiling point ([Lecture 0](notebooks/part1_python/00_zero_to_python_variables_units_and_species_dicts.ipynb)) | <img src="docs/images/gallery_01.png" width="400" alt="Three parallel reactions on a grid of temperatures, from one array expression"><br>Three parallel reactions on a grid of temperatures, from one array expression ([Lecture 1](notebooks/part1_python/01_vectorized_numpy_arrays_replacing_spreadsheets.ipynb)) |
| <img src="docs/images/gallery_02.png" width="400" alt="Two nearly identical streams: the condition number, and the digits it costs"><br>Two nearly identical streams: the condition number, and the digits it costs ([Lecture 2](notebooks/part1_python/02_matrix_operations_broadcasting_and_linear_solvers.ipynb)) | <img src="docs/images/gallery_03.png" width="400" alt="How many bad readings the mean and the median can take"><br>How many bad readings the mean and the median can take ([Lecture 3](notebooks/part1_python/03_exploratory_data_analysis_and_outlier_screening.ipynb)) |
| <img src="docs/images/gallery_04.png" width="400" alt="The dimensional matrix of convective heat transfer and three of its dimensionless groups"><br>The dimensional matrix of convective heat transfer and three of its dimensionless groups ([Lecture 4](notebooks/part2_scaling/04_physical_units_and_dimensional_homogeneity.ipynb)) | <img src="docs/images/gallery_05.png" width="400" alt="Scale-up from bench tubes to an industrial pipe, in dimensionless groups and in raw variables (synthetic data)"><br>Scale-up from bench tubes to an industrial pipe, in dimensionless groups and in raw variables (synthetic data) ([Lecture 5](notebooks/part2_scaling/05_buckingham_pi_theorem_and_nullspace_features.ipynb)) |
| <img src="docs/images/gallery_06.png" width="400" alt="The Lee–Kesler functions, and the normal boiling points of 16 species in reduced variables"><br>The Lee–Kesler functions, and the normal boiling points of 16 species in reduced variables ([Lecture 6](notebooks/part2_scaling/06_corresponding_states_and_thermodynamic_scaling.ipynb)) | <img src="docs/images/gallery_07.png" width="400" alt="Features that differ by eight orders of magnitude, before and after standardization"><br>Features that differ by eight orders of magnitude, before and after standardization ([Lecture 7](notebooks/part2_scaling/07_feature_standardization_and_zero_variance_guards.ipynb)) |
| <img src="docs/images/gallery_08.png" width="400" alt="Holding out the middle of a series tests interpolation; holding out its end tests extrapolation"><br>Holding out the middle of a series tests interpolation; holding out its end tests extrapolation ([Lecture 8](notebooks/part2_scaling/08_data_leakage_and_extrapolative_validation_splits.ipynb)) | <img src="docs/images/gallery_09.png" width="400" alt="The three pentanes as graphs, and their shortest-path distances"><br>The three pentanes as graphs, and their shortest-path distances ([Lecture 9](notebooks/part3_graphs/09_molecular_graphs_adjacency_and_shortest_paths.ipynb)) |
| <img src="docs/images/gallery_10.png" width="400" alt="The five hexanes: which descriptors order them as their boiling points"><br>The five hexanes: which descriptors order them as their boiling points ([Lecture 10](notebooks/part3_graphs/10_topological_and_spectral_graph_descriptors.ipynb)) | <img src="docs/images/gallery_11.png" width="400" alt="Boiling points of alkanes from size alone, and from size and branching"><br>Boiling points of alkanes from size alone, and from size and branching ([Lecture 11](notebooks/part3_graphs/11_ordinary_least_squares_and_qspr_modelling.ipynb)) |
| <img src="docs/images/gallery_12.png" width="400" alt="A polynomial of degree 9 through ten noisy points, and the error against the degree"><br>A polynomial of degree 9 through ten noisy points, and the error against the degree ([Lecture 12](notebooks/part4_regression/12_polynomial_regression_and_vandermonde_conditioning.ipynb)) | <img src="docs/images/gallery_13.png" width="400" alt="Collinear descriptors: inflation factors, and weights that trade against each other"><br>Collinear descriptors: inflation factors, and weights that trade against each other ([Lecture 13](notebooks/part4_regression/13_collinearity_diagnostics_vif_and_svd_spectrum.ipynb)) |
| <img src="docs/images/gallery_14.png" width="400" alt="The ridge path and the minimum of generalized cross-validation"><br>The ridge path and the minimum of generalized cross-validation ([Lecture 14](notebooks/part4_regression/14_ridge_regression_tikhonov_filters_and_gcv.ipynb)) | <img src="docs/images/gallery_15.png" width="400" alt="The lasso path: five noise features leave before the three descriptors"><br>The lasso path: five noise features leave before the three descriptors ([Lecture 15](notebooks/part4_regression/15_sparse_feature_selection_lasso_and_elastic_net.ipynb)) |
| <img src="docs/images/gallery_16.png" width="400" alt="Liquid or gas at room temperature from the molecular graph; a decision line for synthetic reactor data"><br>Liquid or gas at room temperature from the molecular graph; a decision line for synthetic reactor data ([Lecture 16](notebooks/part4_regression/16_linear_classification_for_phase_and_safety_regimes.ipynb)) | <img src="docs/images/gallery_17.png" width="400" alt="The capstone model on 13 training species and 3 held-out ones"><br>The capstone model on 13 training species and 3 held-out ones ([Lecture 17](notebooks/part4_regression/17_capstone_thermodynamic_property_and_isomer_qspr.ipynb)) |

## Installation

```bash
git clone https://github.com/ktwyw/engml-1-foundations.git
cd engml-1-foundations
pip install -e ".[book]"
jupyter lab
```

The distribution is called `engml-1-foundations` and is imported as `engml_1_foundations`; the
packages of Volumes II and III (`engml_2_applied`, `engml_3_frontier`) can be installed beside it.
The notebooks also run without installation: each one adds the repository root to the path if the
package is not installed, and installs it from GitHub when it is opened on Google Colab. The package
needs NumPy alone; Matplotlib is used for the figures.

## Quick start

```python
import numpy as np
from engml_1_foundations import constants, descriptors, foundations, linear_physics

# dimensional analysis: 7 variables of convective heat transfer, 4 base dimensions (Lecture 5)
D = np.array([[1, 0, 0, 1, 0, 1, 1],        # mass:        rho, u, D, mu, Cp, k, h
              [-3, 1, 1, -1, 2, 1, 0],      # length
              [0, -1, 0, -1, -2, -3, -3],   # time
              [0, 0, 0, 0, -1, -1, -1]])    # temperature
foundations.buckingham_pi_nullspace(D)["n_pi"]                       # 3 dimensionless groups

# corresponding states: vapour pressure of n-butane at T = 0.7 Tc (Lecture 6)
butane = constants.MOLECULES_DB["n-butane"]
butane["Pc"] * foundations.pitzer_vapor_pressure_reduced(0.7, butane["omega"])   # 0.239 MPa

# molecular graphs: n-pentane and neopentane have the same formula and different graphs (Lecture 10)
descriptors.graph_topological_descriptors(descriptors.path_graph_adjacency(5))["wiener_index"]   # 20.0
descriptors.graph_topological_descriptors(descriptors.star_graph_adjacency(5))["wiener_index"]   # 16.0

# ridge regression with the penalty chosen by generalized cross-validation (Lecture 14)
rng = np.random.default_rng(0)
X = np.column_stack([np.ones(30), rng.normal(size=(30, 3))])
y = X @ np.array([1.0, 2.0, 0.0, -1.0]) + 0.1 * rng.normal(size=30)
best = min((linear_physics.ridge_gcv_score(X, y, lam) for lam in np.logspace(-3, 2, 26)), key=lambda r: r["gcv"])
best["w"]                                                            # close to [1, 2, 0, -1]
```

## What's inside

**Part I. Scientific Python for engineers**

| Lecture | Topics | Checked against |
|---|---|---|
| [0. Zero to Python: variables, SI units and tables of species](notebooks/part1_python/00_zero_to_python_variables_units_and_species_dicts.ipynb) | variable names that carry units; the ideal-gas law as a first function; a dictionary of 16 compounds; guards against impossible inputs | CODATA molar volumes; molecular weights from the atom counts |
| [1. NumPy arrays in place of spreadsheets](notebooks/part1_python/01_vectorized_numpy_arrays_replacing_spreadsheets.ipynb) | array arithmetic, shapes and `axis`; mole fractions and `keepdims`; vapour-pressure curves and Arrhenius rates on grids | the same calculations by explicit loops |
| [2. Matrices, broadcasting and linear systems](notebooks/part1_python/02_matrix_operations_broadcasting_and_linear_solvers.ipynb) | component balances of a separation train; all-pairs distances by broadcasting; the geometry of methane; the condition number | the balances themselves; the exact tetrahedral distances |
| [3. Exploring laboratory data and screening outliers](notebooks/part1_python/03_exploratory_data_analysis_and_outlier_screening.ipynb) | mean and standard deviation against median and MAD; masking; modified Z-scores; the breakdown point | synthetic data with known spikes; the bound $(N-1)/\sqrt{N}$ on a Z-score |

**Part II. Dimensions, scaling and honest validation**

| Lecture | Topics | Checked against |
|---|---|---|
| [4. Dimensions, units and dimensional homogeneity](notebooks/part2_scaling/04_physical_units_and_dimensional_homogeneity.ipynb) | the dimensional matrix; $\mathbf{D}\boldsymbol{\alpha} = \mathbf{0}$ as a test of a power law; Re, Pr, Nu and Stanton groups | the same groups in SI and in CGS units |
| [5. The Buckingham Π theorem by linear algebra](notebooks/part2_scaling/05_buckingham_pi_theorem_and_nullspace_features.ipynb) | rank and null space of the dimensional matrix by SVD; four unit operations; scale-up in dimensionless groups | the classical groups rebuilt from the SVD basis |
| [6. Corresponding states and the acentric factor](notebooks/part2_scaling/06_corresponding_states_and_thermodynamic_scaling.ipynb) | reduced variables; the Lee–Kesler vapour-pressure correlation; what the acentric factor adds | the critical point and the definition of $\omega$; 1 atm at the normal boiling points |
| [7. Scaling features, and columns that never change](notebooks/part2_scaling/07_feature_standardization_and_zero_variance_guards.ipynb) | standardization and min–max scaling with exact inverses; condition numbers; nearest neighbours; dependence of a penalized fit on units | round trips; the same fit in five pressure units |
| [8. Data leakage and splits that test extrapolation](notebooks/part2_scaling/08_data_leakage_and_extrapolative_validation_splits.ipynb) | scaling with the training set only; holding out a chemical family or a size range; time-block splits | leaky and leak-free scaling side by side |

**Part III. Molecular graphs and structure–property models**

| Lecture | Topics | Checked against |
|---|---|---|
| [9. Molecules as graphs: adjacency and shortest paths](notebooks/part3_graphs/09_molecular_graphs_adjacency_and_shortest_paths.ipynb) | adjacency matrices of the pentane isomers; degrees; the Floyd–Warshall algorithm; chains, stars and rings | matrix powers of the adjacency matrix; exact mean distances |
| [10. Topological and spectral descriptors](notebooks/part3_graphs/10_topological_and_spectral_graph_descriptors.ipynb) | Wiener, Zagreb and Randić indices; the Laplacian and its second eigenvalue; invariance to atom numbering; the five hexanes | exact formulas for chains and stars; random renumberings |
| [11. Least squares and structure–property models](notebooks/part3_graphs/11_ordinary_least_squares_and_qspr_modelling.ipynb) | normal equations, QR and SVD; the hat matrix and leverages; boiling points of alkanes from size and branching | orthogonality of the residual; four isomers kept out of the fit; leave-one-out by refitting |

**Part IV. Regularized regression and classification**

| Lecture | Topics | Checked against |
|---|---|---|
| [12. Polynomial fits and their conditioning](notebooks/part4_regression/12_polynomial_regression_and_vandermonde_conditioning.ipynb) | the Vandermonde matrix; centring and scaling; oscillations at high degree; error at the data against error between them | Chebyshev polynomials; the Runge function |
| [13. Collinear features: VIF and singular values](notebooks/part4_regression/13_collinearity_diagnostics_vif_and_svd_spectrum.ipynb) | correlation matrices; variance inflation factors; noise amplification; normalizing a descriptor by size | $1/(1-R_j^2)$ and $1/(1-\rho^2)$; repeated fits with synthetic noise |
| [14. Ridge regression and generalized cross-validation](notebooks/part4_regression/14_ridge_regression_tikhonov_filters_and_gcv.ipynb) | why the intercept is not penalized; filter factors; effective degrees of freedom; choosing $\lambda$ by GCV | the trace of the hat matrix; exact leave-one-out (PRESS) |
| [15. Sparse models: lasso and elastic net](notebooks/part4_regression/15_sparse_feature_selection_lasso_and_elastic_net.ipynb) | the soft threshold; coordinate descent; correlated twins; the lasso path among noise features | the orthogonal design; the optimality conditions; the limits of the elastic net |
| [16. Logistic regression for phases and safety limits](notebooks/part4_regression/16_linear_classification_for_phase_and_safety_regimes.ipynb) | the logistic function; Newton's method; liquid or gas at room temperature from the graph; a decision line and what its probabilities mean | stationarity of the solution; least squares as a poor classifier |
| [17. Capstone: boiling point and critical temperature from the molecular graph](notebooks/part4_regression/17_capstone_thermodynamic_property_and_isomer_qspr.ipynb) | features for size, hydroxyl groups and branching; leak-free split; GCV; held-out species; coupling to the vapour-pressure correlation | three held-out species; an isomer outside the database |

Worked solutions: [Lecture 0](solutions/part1_python/00_solutions.ipynb) ·
[1](solutions/part1_python/01_solutions.ipynb) ·
[2](solutions/part1_python/02_solutions.ipynb) ·
[3](solutions/part1_python/03_solutions.ipynb) ·
[4](solutions/part2_scaling/04_solutions.ipynb) ·
[5](solutions/part2_scaling/05_solutions.ipynb) ·
[6](solutions/part2_scaling/06_solutions.ipynb) ·
[7](solutions/part2_scaling/07_solutions.ipynb) ·
[8](solutions/part2_scaling/08_solutions.ipynb) ·
[9](solutions/part3_graphs/09_solutions.ipynb) ·
[10](solutions/part3_graphs/10_solutions.ipynb) ·
[11](solutions/part3_graphs/11_solutions.ipynb) ·
[12](solutions/part4_regression/12_solutions.ipynb) ·
[13](solutions/part4_regression/13_solutions.ipynb) ·
[14](solutions/part4_regression/14_solutions.ipynb) ·
[15](solutions/part4_regression/15_solutions.ipynb) ·
[16](solutions/part4_regression/16_solutions.ipynb) ·
[17](solutions/part4_regression/17_solutions.ipynb).

A [14-week syllabus](docs/syllabus.md) maps the lectures onto a semester.

## The `engml_1_foundations` package

| Module | Purpose |
|---|---|
| `constants` | the gas, Boltzmann and Avogadro constants (CODATA 2018) and `MOLECULES_DB`, a table of 16 compounds: molecular weight, normal boiling point, critical temperature and pressure, acentric factor |
| `foundations` | ideal-gas molar volume with input checks; all-pairs squared distances; mean, standard deviation, median, IQR, MAD and modified Z-scores; test of dimensional homogeneity; null space of a dimensional matrix by SVD; the Lee–Kesler vapour-pressure correlation; a min–max scaler; scaling fitted to the training set only; splits by group |
| `descriptors` | adjacency matrices of chains and stars; shortest paths by the Floyd–Warshall algorithm; Wiener, first and second Zagreb and Randić indices and the Laplacian spectrum of a graph; a standardizing scaler with an exact inverse |
| `linear_physics` | least squares and ridge regression with an unpenalized intercept; the GCV score and effective degrees of freedom; the soft threshold, lasso and elastic net by coordinate descent; the Vandermonde matrix; variance inflation factors; logistic regression by Newton's method. It also holds functions that Volume II will teach: least squares with equality constraints, data reconciliation, monotone regression (pool-adjacent-violators and I-splines), Huber and quantile regression |
| `plotting` | the plotting style of the figures (Matplotlib) |
| `dim_reduction`, `clustering_phases`, `trees_ensembles`, `uncertainty` | methods of Volume II (principal components, clustering, trees and ensembles, conformal intervals). They are not used in this volume and are included with their tests; they are taught in Volume II, whose package is `engml_2_applied` |
| `kernels_gp`, `bo_active`, `neural_mlp`, `pinn`, `sindy_ude` | methods of Volume III (Gaussian processes, Bayesian optimization, a small differentiable network, collocation solvers, sparse identification of rate laws), not used in this volume and included with their tests; they are taught in Volume III, whose package is `engml_3_frontier` |

Run the tests with `pytest -q`. They include the 160 comparisons of the package with exact
identities, limits and reference values in `scripts/validate.py`, and checks that all 36 notebooks
are stored executed and free of errors.

## Repository layout

```
engml_1_foundations/         the Python package
notebooks/part1_python/      Lectures 0-3, executed
notebooks/part2_scaling/     Lectures 4-8
notebooks/part3_graphs/      Lectures 9-11
notebooks/part4_regression/  Lectures 12-17
solutions/                   worked solutions to the exercises, executed
tests/                       tests of the package and of the stored notebooks
docs/                        introduction, syllabus, notation, validation report and references; images
scripts/                     the plain-text sources of the notebooks and the script that builds them;
                             the validation report; the figures of this page
myst.yml                     Jupyter Book 2 configuration
```

The notebooks are built from plain-text sources: edit `scripts/lectures_*.py` or
`scripts/lecture_figures.py` and run `python scripts/build_notebooks.py`, which executes every
notebook in a fresh kernel. See [CONTRIBUTING.md](CONTRIBUTING.md).

## Suggested references

The notebooks are self-contained and do not follow any book. For further study, see the list in
[docs/references.md](docs/references.md), which starts with T. Hastie, R. Tibshirani and J. Friedman,
*The Elements of Statistical Learning*, 2nd ed. (Springer, 2009), which the authors make freely
available, and B. E. Poling, J. M. Prausnitz and J. P. O'Connell, *The Properties of Gases and
Liquids*, 5th ed. (McGraw-Hill, 2001).

## Companion books

- [engml-2-applied](https://github.com/ktwyw/engml-2-applied) and
  [engml-3-frontier](https://github.com/ktwyw/engml-3-frontier): Volumes II and III of this series.
- [engtransport](https://github.com/ktwyw/engtransport): heat and mass transfer through worked problems.
- [onsager-variational-methods](https://github.com/ktwyw/onsager-variational-methods): variational
  methods in soft matter.
- [error-analysis](https://github.com/ktwyw/error-analysis): evaluating, propagating and reporting
  uncertainty.
- [from-formulas-to-programs](https://github.com/ktwyw/from-formulas-to-programs): a first course in
  programming for engineers.

Also by the author: [engmath](https://github.com/ktwyw/engmath), [engstat](https://github.com/ktwyw/engstat),
[engnumeric](https://github.com/ktwyw/engnumeric), [engregress](https://github.com/ktwyw/engregress),
[engthermo](https://github.com/ktwyw/engthermo), [engbalance](https://github.com/ktwyw/engbalance),
[engreact](https://github.com/ktwyw/engreact), [engsep](https://github.com/ktwyw/engsep),
[fluidmech](https://github.com/ktwyw/fluidmech), [engrheo](https://github.com/ktwyw/engrheo),
[engcolloid](https://github.com/ktwyw/engcolloid), [polyphys](https://github.com/ktwyw/polyphys),
[engsim](https://github.com/ktwyw/engsim), [engmolines](https://github.com/ktwyw/engmolines),
[engstoch](https://github.com/ktwyw/engstoch), [englincontrol](https://github.com/ktwyw/englincontrol)
and [engdiscrete](https://github.com/ktwyw/engdiscrete).

## Scope and limitations

- **The data are few.** The course uses one table of 16 compounds (alkanes up to decane, two branched
  alkanes, four alcohols) and literature boiling points of a few isomers. This keeps every calculation
  small enough to follow by hand, and it means that the fitted models are illustrations of method and
  must not be used to estimate properties. Held-out sets of three or four compounds indicate the size
  of an error; they do not measure it precisely.
- **The property values** in `engml_1_foundations/constants.py` are rounded literature values, given for teaching.
  Check them against a primary source before any design use.
- **Several data sets are synthetic** and labelled so in the lectures: the thermocouple and calorimeter
  readings (Lecture 3), the bench heat-transfer data, generated from the Dittus–Boelter law without
  noise (Lecture 5), the conversion record (Lecture 8), the heat-capacity points (Lecture 12), the
  regression data of Lecture 14 and the reactor operating points of Lecture 16. Arrhenius parameters
  and stream compositions are assumed values.
- **Lecture 5** shows scale-up with data that obey the fitted law exactly, so the dimensionless model
  is exact by construction. Measured data would limit the extrapolation by their noise and by the
  range over which one power law holds.
- **Lecture 6** uses the Lee–Kesler correlation as it stands, including for the alcohols; it is tested
  only at the normal boiling point, close to where the acentric factor is defined. No vapour-pressure
  measurements at other temperatures are included.
- **Lectures 9 to 11 and 17** describe a molecule by the graph of its heavy atoms. Chains and stars are
  built by the package; other skeletons are entered by hand as lists of bonds. Oxygen is treated as one
  more node, and stereochemistry, rings beyond one example and heteroatoms other than oxygen are outside
  the scope.
- **Lecture 11** keeps the exponent 2/3 of the size feature for its physical argument; the eight boiling
  points fit slightly better with 1/2 and cannot decide between the two.
- **Lecture 16** fits classifiers to data whose classes do not overlap. The decisions are then exact and
  the probabilities are set by the small penalty, so they are not calibrated probabilities.
- **Lecture 17** has one branched compound in its training set; its branching feature improves the fit
  and does not improve the error on the three held-out compounds.
- **The solvers** are written to be read. They use dense linear algebra and plain loops, and are meant
  for problems with tens to thousands of rows, not as replacements for production libraries.

## Roadmap

Version 1.0.0 is the complete first volume. The two further volumes are separate repositories
with the same layout. [Volume II](https://github.com/ktwyw/engml-2-applied) covers applied and
physics-constrained modelling: conservation as an equality constraint, data reconciliation, monotone
and robust regression, chemometrics, clustering, tree ensembles and conformal intervals.
[Volume III](https://github.com/ktwyw/engml-3-frontier) covers Gaussian processes, Bayesian optimization, a differentiable network, physics-informed collocation, the identification of rate laws and hybrid reactor models. Planned for this volume: a larger table of compounds with cited sources, and measured
vapour-pressure data for Lecture 6. Corrections and suggestions are welcome through the
[issue tracker](https://github.com/ktwyw/engml-1-foundations/issues).

## Author

**Yanwei Wang**, Department of Chemical and Materials Engineering, School of Engineering, Nazarbayev
University, Astana, Kazakhstan · yanwei.wang@nu.edu.kz ·
ORCID [0000-0002-8488-9833](https://orcid.org/0000-0002-8488-9833)

## Citing

Please cite the material using the metadata in [`CITATION.cff`](CITATION.cff).

## License

Code (`engml_1_foundations/`, `tests/`, `scripts/` and the code cells of the notebooks):
[MIT](LICENSE). Text, figures and notebook outputs: [CC BY 4.0](DATA_LICENSE.md).
