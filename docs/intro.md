# Machine learning and physics-informed modelling for chemical and materials engineers. Volume I: Foundations

*From a first line of Python to regularized regression on molecular graphs, with every method
written out in NumPy and checked against an exact result.*

Data in chemical and materials engineering have units, obey balances and come from molecules
with a structure. A regression that ignores these can reproduce a table and still be wrong
outside it: it may depend on the units in which a pressure was recorded, give two isomers the
same boiling point, or look accurate only because the test data were neighbours of the training
data. This volume teaches the foundations that prevent such errors, in the order in which a
careful analysis uses them.

Each lecture is an executed Jupyter notebook of about one hour. It states the principle and its
equations, works through four short demonstrations, and then opens the function of the package
that it has used and repeats the calculation by hand, to show that there is nothing hidden in it.
The notebooks share a small Python package, `engml_1_foundations`, written to be read as much as to be used;
its core needs NumPy alone. Each lecture has two numbered figures and ends with three exercises:
one that verifies a result, one that looks for a way in which the method fails, and one that asks
the reader to write a function. A worked solution to every exercise is given in the *Solutions*
part of the book.

The level is that of the second or third year of an engineering degree. The lectures assume
first-year calculus, general chemistry with some thermodynamics, and the basic operations of
matrix algebra. No programming experience is assumed: Part I starts from variables and arrays.
Symbols are collected in [Notation and conventions](notation.md), a plan for a semester in the
[syllabus](syllabus.md), the checks of the package in the [validation report](validation.md), and
books and articles for further study in [Suggested references](references.md).

## Part I. Scientific Python for engineers

| Lecture | Topics |
|---|---|
| [0. Zero to Python: variables, SI units and tables of species](../notebooks/part1_python/00_zero_to_python_variables_units_and_species_dicts.ipynb) | variable names that carry units; the ideal-gas law as a first function; a dictionary of 16 compounds; guards against impossible inputs |
| [1. NumPy arrays in place of spreadsheets](../notebooks/part1_python/01_vectorized_numpy_arrays_replacing_spreadsheets.ipynb) | array arithmetic, shapes and `axis`; mole fractions and `keepdims`; vapour-pressure curves and Arrhenius rates on grids |
| [2. Matrices, broadcasting and linear systems](../notebooks/part1_python/02_matrix_operations_broadcasting_and_linear_solvers.ipynb) | component balances of a separation train; all-pairs distances by broadcasting; the geometry of methane; the condition number |
| [3. Exploring laboratory data and screening outliers](../notebooks/part1_python/03_exploratory_data_analysis_and_outlier_screening.ipynb) | mean and standard deviation against median and MAD; masking; modified Z-scores; the breakdown point |

## Part II. Dimensions, scaling and honest validation

| Lecture | Topics |
|---|---|
| [4. Dimensions, units and dimensional homogeneity](../notebooks/part2_scaling/04_physical_units_and_dimensional_homogeneity.ipynb) | the dimensional matrix; $\mathbf{D}\boldsymbol{\alpha} = \mathbf{0}$ as a test of a power law; Re, Pr, Nu and Stanton groups |
| [5. The Buckingham Π theorem by linear algebra](../notebooks/part2_scaling/05_buckingham_pi_theorem_and_nullspace_features.ipynb) | rank and null space of the dimensional matrix by SVD; four unit operations; scale-up in dimensionless groups |
| [6. Corresponding states and the acentric factor](../notebooks/part2_scaling/06_corresponding_states_and_thermodynamic_scaling.ipynb) | reduced variables; the Lee–Kesler vapour-pressure correlation; what the acentric factor adds |
| [7. Scaling features, and columns that never change](../notebooks/part2_scaling/07_feature_standardization_and_zero_variance_guards.ipynb) | standardization and min–max scaling with exact inverses; condition numbers; nearest neighbours; dependence of a penalized fit on units |
| [8. Data leakage and splits that test extrapolation](../notebooks/part2_scaling/08_data_leakage_and_extrapolative_validation_splits.ipynb) | scaling with the training set only; holding out a chemical family or a size range; time-block splits |

## Part III. Molecular graphs and structure–property models

| Lecture | Topics |
|---|---|
| [9. Molecules as graphs: adjacency and shortest paths](../notebooks/part3_graphs/09_molecular_graphs_adjacency_and_shortest_paths.ipynb) | adjacency matrices of the pentane isomers; degrees; the Floyd–Warshall algorithm; chains, stars and rings |
| [10. Topological and spectral descriptors](../notebooks/part3_graphs/10_topological_and_spectral_graph_descriptors.ipynb) | Wiener, Zagreb and Randić indices; the Laplacian and its second eigenvalue; invariance to atom numbering; the five hexanes |
| [11. Least squares and structure–property models](../notebooks/part3_graphs/11_ordinary_least_squares_and_qspr_modelling.ipynb) | normal equations, QR and SVD; the hat matrix and leverages; boiling points of alkanes from size and branching |

## Part IV. Regularized regression and classification

| Lecture | Topics |
|---|---|
| [12. Polynomial fits and their conditioning](../notebooks/part4_regression/12_polynomial_regression_and_vandermonde_conditioning.ipynb) | the Vandermonde matrix; centring and scaling; oscillations at high degree; error at the data against error between them |
| [13. Collinear features: VIF and singular values](../notebooks/part4_regression/13_collinearity_diagnostics_vif_and_svd_spectrum.ipynb) | correlation matrices; variance inflation factors; noise amplification; normalizing a descriptor by size |
| [14. Ridge regression and generalized cross-validation](../notebooks/part4_regression/14_ridge_regression_tikhonov_filters_and_gcv.ipynb) | why the intercept is not penalized; filter factors; effective degrees of freedom; choosing $\lambda$ by GCV |
| [15. Sparse models: lasso and elastic net](../notebooks/part4_regression/15_sparse_feature_selection_lasso_and_elastic_net.ipynb) | the soft threshold; coordinate descent; correlated twins; the lasso path among noise features |
| [16. Logistic regression for phases and safety limits](../notebooks/part4_regression/16_linear_classification_for_phase_and_safety_regimes.ipynb) | the logistic function; Newton's method; liquid or gas at room temperature from the graph; a decision line and what its probabilities mean |
| [17. Capstone: boiling point and critical temperature from the molecular graph](../notebooks/part4_regression/17_capstone_thermodynamic_property_and_isomer_qspr.ipynb) | features for size, hydroxyl groups and branching; leak-free split; GCV; held-out species; coupling to the vapour-pressure correlation |

## Where to start

| If you are… | Read |
|---|---|
| new to Python | Lectures 0 to 3, in order |
| a programmer new to chemical engineering data | Lectures 4 to 6, then 8 |
| interested in molecular descriptors | Lectures 9 to 11 |
| fitting models to correlated features | Lectures 7, 13, 14 and 15 |
| short of time | Lectures 5, 8, 11 and 14 |

## The three volumes

This is the first of three volumes. [Volume II](https://github.com/ktwyw/engml-2-applied), on applied
and physics-constrained modelling, and [Volume III](https://github.com/ktwyw/engml-3-frontier), on
Gaussian processes, Bayesian optimization, physics-informed collocation and the identification of
rate laws, are separate repositories with the same layout.
Each volume has its own package (`engml_1_foundations`, `engml_2_applied`, `engml_3_frontier`), so the three can be
installed side by side. The package of this volume also contains, with their tests, functions
that the later volumes teach; they are not used here.

## Companion books

- [engtransport](https://github.com/ktwyw/engtransport): heat and mass transfer through worked problems.
- [onsager-variational-methods](https://github.com/ktwyw/onsager-variational-methods): variational methods in soft matter.
- [error-analysis](https://github.com/ktwyw/error-analysis): evaluating, propagating and reporting uncertainty.
- [from-formulas-to-programs](https://github.com/ktwyw/from-formulas-to-programs): a first course in programming for engineers.
