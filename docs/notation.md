# Notation and conventions

## Conventions

- **Units.** All quantities are in SI units unless a symbol says otherwise. The table of compounds
  gives the critical pressure in MPa and the molecular weight in g/mol, as is usual in such tables,
  and the lectures convert where needed. In code, a variable that holds a dimensional quantity
  carries its unit in its name (`T_K`, `P_Pa`, `Psat_MPa`).
- **Lectures** are numbered from 0 to 17. Equations are numbered within a lecture, (1.1), (1.2), …,
  and figures by lecture, Figure 6.1, Figure 6.2.
- **Vectors and matrices.** Bold lower-case letters are column vectors, bold capitals are matrices.
  Rows of a data matrix are samples (compounds, readings) and columns are features.
- **The intercept.** A design matrix $\mathbf{X}$ has a first column of ones, and the first weight
  $w_0$ is the intercept. Penalties act on the other weights, written $\mathbf{w}_{1:}$.
- **Indices in code** start at 0, as in Python; atoms of a molecular graph are numbered from 0.
- **Synthetic data** are generated in the notebooks with a fixed seed and are labelled as synthetic.
  Assumed parameters are labelled as assumed.

## Symbols

| Symbol | Meaning | Unit |
|---|---|---|
| $T$, $P$ | absolute temperature, absolute pressure | K, Pa |
| $R$ | gas constant, 8.314 462 618 | J mol⁻¹ K⁻¹ |
| $V_m$ | molar volume | m³ mol⁻¹ |
| $M_w$ | molecular weight | g mol⁻¹ |
| $T_b$ | normal boiling point (at 1 atm) | K |
| $T_c$, $P_c$ | critical temperature and pressure | K, MPa |
| $T_r = T/T_c$, $P_r = P/P_c$ | reduced temperature and pressure | – |
| $P^{\mathrm{sat}}$ | vapour pressure | MPa |
| $\omega$ | acentric factor, $-\log_{10} P_r^{\mathrm{sat}}(T_r = 0.7) - 1$ | – |
| $n_{\mathrm{C}}$, $n_{\mathrm{H}}$, $n_{\mathrm{O}}$ | numbers of carbon, hydrogen and oxygen atoms | – |
| $N_{\mathrm{heavy}}$ | number of atoms other than hydrogen | – |
| $\mathbf{D}$ (Lectures 4, 5) | dimensional matrix: rows are base dimensions, columns are variables | – |
| $\boldsymbol{\alpha}$ | exponents of a product of powers $\prod_j q_j^{\alpha_j}$ | – |
| $n_\Pi$ | number of independent dimensionless groups, $n - \mathrm{rank}(\mathbf{D})$ | – |
| Re, Pr, Nu, Pe, St, Eu, Sc, Sh | Reynolds, Prandtl, Nusselt, Péclet, Stanton, Euler, Schmidt and Sherwood numbers | – |
| $\mathbf{A}$ | adjacency matrix of a molecular graph | – |
| $d_i$ | degree of atom $i$: its number of heavy-atom neighbours | – |
| $\mathbf{D}$ (Lectures 9, 10) | matrix of shortest-path distances between atoms | bonds |
| $W$ | Wiener index, $\tfrac{1}{2}\sum_{i,j} D_{ij}$ | – |
| $M_1$, $M_2$ | first and second Zagreb indices | – |
| $\chi$ | Randić index, $\sum_{(i,j)} (d_i d_j)^{-1/2}$ over the bonds | – |
| $\mathbf{L}$, $\lambda_2$ | graph Laplacian and its second-smallest eigenvalue (algebraic connectivity) | – |
| $P_N$, $S_N$, $C_N$ | chain, star and ring of $N$ atoms | – |
| $N$, $d$ | number of samples; number of columns of the design matrix | – |
| $\mathbf{X}$, $\mathbf{y}$, $\mathbf{w}$ | design matrix, targets, weights | – |
| $\mathbf{r} = \mathbf{y} - \mathbf{X}\mathbf{w}$ | residual | – |
| $\mathbf{H}$, $H_{ii}$ | hat matrix and its diagonal (leverages) | – |
| $\sigma_k$ | singular values of a matrix | – |
| $\kappa$ | condition number, $\sigma_{\max}/\sigma_{\min}$ | – |
| $\mathrm{VIF}_j$ | variance inflation factor of feature $j$, $1/(1 - R_j^2)$ | – |
| $\lambda$ | ridge penalty | – |
| $f_k(\lambda)$ | filter factor, $\sigma_k^2/(\sigma_k^2 + \lambda)$ | – |
| $\mathrm{df}_{\mathrm{eff}}$ | effective degrees of freedom, $\mathrm{Tr}\,\mathbf{H}_\lambda$ | – |
| GCV | generalized cross-validation score | – |
| $\alpha$ (Lecture 15) | penalty of the lasso and the elastic net | units of $\mathbf{y}$ |
| $S(z, \gamma)$ | soft threshold, $\mathrm{sign}(z)\max(\lvert z\rvert - \gamma, 0)$ | – |
| $\sigma(z)$ (Lecture 16) | logistic function, $1/(1 + e^{-z})$ | – |
| MAD | median absolute deviation | – |
| RMSE, MAE | root-mean-square error, mean absolute error | – |

The symbol $\mathbf{D}$ is used for two different matrices, the dimensional matrix of Part II and
the distance matrix of Part III; the lectures never use both at once.
