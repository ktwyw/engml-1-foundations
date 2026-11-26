# Changelog

## 1.0.0 (2026-11-26)

First release. An open book of 18 executed lectures in four parts, each with four
demonstrations, two figures, three exercises and executed worked solutions, and the `engml_1_foundations`
package underneath.

### The book

- **Part I. Scientific Python for engineers** (Lectures 0 to 3): variables with units and a
  table of 16 compounds; NumPy arrays, shapes and axes; matrices, broadcasting and linear
  systems; exploratory analysis with robust statistics.
- **Part II. Dimensions, scaling and honest validation** (Lectures 4 to 8): the dimensional
  matrix and dimensional homogeneity; the Buckingham Π theorem by SVD; corresponding states
  and the Lee–Kesler vapour-pressure correlation; scaling of features; data leakage and
  splits by group and by time.
- **Part III. Molecular graphs and structure–property models** (Lectures 9 to 11): adjacency
  matrices and shortest paths; Wiener, Zagreb and Randić indices and the Laplacian spectrum;
  least squares and a model of alkane boiling points that separates isomers.
- **Part IV. Regularized regression and classification** (Lectures 12 to 17): polynomial
  fits and conditioning; variance inflation factors; ridge regression and generalized
  cross-validation; lasso and elastic net; logistic regression; a capstone that predicts
  boiling points and critical temperatures from molecular graphs.
- Every lecture compares the library with a calculation by hand and, where one exists, with an
  exact result. The statements in the text are those of the stored outputs: every number quoted
  in a lecture can be found in the output above it.
- A book site (Jupyter Book 2) with an introduction, a 14-week syllabus, notation, the
  validation report and suggested references.

### The package

- `engml_1_foundations` 1.0.0 (distribution name `engml-1-foundations`): `constants`, `foundations`, `descriptors`, `linear_physics` and `plotting`
  are used in this volume. The modules for Volumes II and III (`dim_reduction`,
  `clustering_phases`, `trees_ensembles`, `uncertainty`, `kernels_gp`, `bo_active`,
  `neural_mlp`, `pinn`, `sindy_ude`) are included with their tests; each later volume has its own package
  (`engml_2_applied`, `engml_3_frontier`).
- 160 checks of the package against exact identities, limits and reference values
  (`scripts/validate.py`, reported in `docs/validation.md`), run by `pytest` together with
  checks that all 36 notebooks are stored executed and free of errors.
- `pinn.solve_linear_bvp_pinn` solves its least-squares problem by SVD. The normal equations
  squared the condition number of the Gaussian basis, and the result then depended on the
  version of the linear-algebra library.
