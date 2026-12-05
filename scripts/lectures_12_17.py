"""Text and code of lectures 12 to 17, as plain data for scripts/build_notebooks.py."""

LECTURES_12_17 = [
    {
        "num": r'''12''',
        "slug": r'''12_polynomial_regression_and_vandermonde_conditioning''',
        "title": r'''12. Polynomial fits and their conditioning''',
        "hook": r'''Heat capacities, virial coefficients and viscosities are often correlated with polynomials, for example $C_p(T) = a_0 + a_1 T + a_2 T^2 + a_3 T^3 + a_4 T^4$. Fitting a polynomial of degree 4 or more directly in the temperature in kelvin ($T$ between 300 and 600 K) gives a Vandermonde matrix whose columns range from $1$ to $600^4 \approx 1.3\times 10^{11}$, and a Gram matrix with a condition number above $10^{22}$, beyond what double precision can resolve. Centring and scaling, $u = (T - 450)/150 \in [-1, 1]$, removes most of the problem, but polynomials of high degree on equally spaced points still oscillate near the ends of the interval (the Runge phenomenon). This lecture covers `linear_physics.polynomial_vandermonde`, the scaling of the variable, and the use of a ridge penalty to damp the oscillations.''',
        "objectives": [
            r'''Construct polynomial Vandermonde design matrices $\mathbf{\Phi}_p(\mathbf{x}) = [\mathbf{1}, \mathbf{x}, \mathbf{x}^2, \dots, \mathbf{x}^p]$ via `linear_physics.polynomial_vandermonde`.''',
            r'''Quantify how affine domain scaling $u = (T - T_{\mathrm{mid}}) / \Delta T \in [-1, 1]$ collapses Vandermonde condition numbers $\kappa(\mathbf{\Phi}_p)$ by 10+ orders of magnitude.''',
            r'''Diagnose Runge boundary oscillations and the growth of the variance with the degree when fitting noisy Shomate/NASA heat-capacity curves.''',
            r'''Damp the oscillations near the ends of the interval with $L_2$ Tikhonov regularization (`linear_physics.ridge_regression`).''',
        ],
        "sec1_md": r'''## 1. Principles and governing equations

Given $N$ scalar input observations $\mathbf{x} = [x_1, \dots, x_N]^\top \in \mathbb{R}^N$ (such as temperature $T$ or composition $x_A$), a degree-$p$ **polynomial basis expansion** maps each scalar $x_i$ to a $(p+1)$-dimensional row vector inside the **Vandermonde matrix** $\mathbf{\Phi}_p(\mathbf{x}) \in \mathbb{R}^{N \times (p+1)}$ (`linear_physics.polynomial_vandermonde`):

$$\Phi_{i,k} = x_i^k, \qquad k \in \{0, 1, \dots, p\} \implies \hat{y}(x) = \sum_{k=0}^p w_k x^k = \boldsymbol{\phi}_p(x)^\top\mathbf{w} \tag{1.1}$$

### 1.1 Two Mathematical Pathologies of Monomial Vandermonde Matrices
1. **Unscaled Coordinate Ill-Conditioning:** On a physical temperature interval $T \in [300, 600]\ \mathrm{K}$, column $k$ has magnitude $\sim 600^k$, so the normal-equation matrix $\mathbf{\Phi}_p^\top\mathbf{\Phi}_p$ has condition number $\kappa(\mathbf{\Phi}_p^\top\mathbf{\Phi}_p) = \kappa(\mathbf{\Phi}_p)^2 \sim (600^p)^2 \gg 10^{16}$ for $p \ge 3$. Mapping $T$ via the dimensionless centered coordinate:
   $$u(T) = \frac{2T - (T_{\max} + T_{\min})}{T_{\max} - T_{\min}} \in [-1, 1] \tag{1.2}$$
   restores $\mathcal{O}(1)$ column norms.
2. **Runge's Phenomenon & Near-Collinearity of Monomials on $[-1, 1]$:** Even on $u \in [-1, 1]$, even powers ($u^2, u^4, u^6$) and odd powers ($u, u^3, u^5$) become increasingly collinear as $p \to N-1$, causing the equispaced polynomial interpolant to oscillate wildly near the interval boundaries $|u| \to 1$.''',
        "demo1_code": r'''heading("Demonstration 1: Growth of the Condition Number of Raw Kelvin vs Centered [-1, 1] Vandermonde")
T_pts = np.linspace(300.0, 600.0, 12)
u_pts = (T_pts - 450.0) / 150.0  # dimensionless coordinate in [-1, 1]

print(f"{'Degree p':>8s} | {'cond(V_raw [300..600 K])':>25s} | {'cond(V_raw^T V_raw)':>21s} | {'cond(V_scaled [-1..1])':>23s} | {'cond(V_sc^T V_sc)':>18s}")
print("-" * 106)
for deg in range(1, 7):
    V_raw = linear_physics.polynomial_vandermonde(T_pts, degree=deg)
    V_sc = linear_physics.polynomial_vandermonde(u_pts, degree=deg)
    c_raw = float(np.linalg.cond(V_raw))
    c_sc = float(np.linalg.cond(V_sc))
    print(f"{deg:8d} | {c_raw:25.3e} | {c_raw**2:21.3e} | {c_sc:23.3f} | {c_sc**2:18.2f}")

V_raw4 = linear_physics.polynomial_vandermonde(T_pts, degree=4)
V_sc4 = linear_physics.polynomial_vandermonde(u_pts, degree=4)
assert np.linalg.cond(V_raw4) > 1e10 and np.linalg.cond(V_sc4) < 20.0''',
        "post1_sec2_md": r'''**What Demonstration 1 shows.** At degree 4 the Vandermonde matrix in kelvin has a condition number of $4.9\times 10^{13}$, and the Gram matrix of the normal equations $2.4\times 10^{27}$, far beyond the $10^{16}$ that double precision can resolve. With the scaled variable $u \in [-1, 1]$ the same matrix has a condition number of $16.7$ (Gram matrix: $279$).

---

## 2. Numerical walkthrough

Even on the scaled interval $u \in [-1, 1]$, why do high-degree monomials $u^k$ become ill-conditioned as $p$ grows? Let us inspect the column correlation structure and singular-value decay of $\mathbf{\Phi}_8(\mathbf{u})$ on $u \in [-1, 1]$: notice how $\langle u^2, u^4 \rangle$, $\langle u^4, u^6 \rangle$, and $\langle u^3, u^5 \rangle$ are almost parallel.''',
        "demo2_code": r'''heading("Demonstration 2: Column Inner-Product Collinearity & Singular-Value Decay of Monomials on [-1, 1]")
u_grid50 = np.linspace(-1.0, 1.0, 50)
V8 = linear_physics.polynomial_vandermonde(u_grid50, degree=8)
s_vals8 = np.linalg.svd(V8, compute_uv=False)

# Cosine similarity between even monomial powers [u^2, u^4, u^6, u^8]:
even_cols = V8[:, [2, 4, 6, 8]]
norms_even = np.linalg.norm(even_cols, axis=0, keepdims=True)
cos_even = (even_cols / norms_even).T @ (even_cols / norms_even)

print("Cosine similarity matrix among even monomials [u^2, u^4, u^6, u^8] on [-1, 1]:")
for p_lbl, row in zip(["u^2", "u^4", "u^6", "u^8"], cos_even):
    print(f"  {p_lbl} | " + "  ".join(f"{val:7.4f}" for val in row))
print("\nSingular values of V_8(u):", np.round(s_vals8, 4))
print(f"Singular value ratio sigma_max / sigma_min = {s_vals8[0] / s_vals8[-1]:.2f}")
assert cos_even[1, 2] > 0.95 and cos_even[2, 3] > 0.97''',
        "post2_sec3_md": r'''**What Demonstration 2 shows.** On $[-1, 1]$ the cosine of the angle between the columns $u^4$ and $u^6$ is $0.984$, and between $u^6$ and $u^8$ it is $0.991$: high powers look alike, flat near $u = 0$ and steep near $|u| = 1$. The smallest singular value of the matrix of degree 8 is $0.015$, against a largest of $8.0$. Least squares can then fit the data only with large weights of opposite signs that nearly cancel inside the interval and fail to cancel near its ends.

---

## 3. Worked case study

Let us look at this overfitting on a synthetic data set of a kind met in chemical engineering: fitting the **ideal-gas molar heat capacity $C_p^\circ(T)$ of methane ($\mathrm{CH_4}$)** over $T \in [300, 900]\ \mathrm{K}$ from $N = 10$ noisy calorimeter measurements ($\sigma_\varepsilon = 0.45\ \mathrm{J/(mol\cdot K)}$). We compare:
1. A physically smooth **quadratic polynomial ($p = 2$, OLS)**,
2. An overparameterized **degree-9 polynomial ($p = 9$, unregularized OLS)** that interpolates every noisy point ($R_{\mathrm{train}}^2 = 1.0000$), and
3. A **degree-9 polynomial stabilized with $L_2$ Ridge regularization ($\lambda = 0.05$)**.''',
        "demo3_code": r'''heading("Demonstration 3: Methane Heat-Capacity Curve Cp(T) — Quadratic vs Degree-9 Overfit vs Ridge")
rng_cp = np.random.default_rng(1212)
cp_true_fn = lambda T: 35.6 + 0.052 * (T - 300.0) - 1.8e-5 * ((T - 300.0) ** 2)  # J/(mol*K); assumed coefficients, for illustration
T_train = np.linspace(300.0, 900.0, 10)
u_train = (T_train - 600.0) / 300.0
Cp_obs = cp_true_fn(T_train) + rng_cp.normal(0.0, 0.45, size=10)

T_fine = np.linspace(300.0, 900.0, 120)
u_fine = (T_fine - 600.0) / 300.0
Cp_true_fine = cp_true_fn(T_fine)

V_tr2, V_te2 = linear_physics.polynomial_vandermonde(u_train, 2), linear_physics.polynomial_vandermonde(u_fine, 2)
V_tr9, V_te9 = linear_physics.polynomial_vandermonde(u_train, 9), linear_physics.polynomial_vandermonde(u_fine, 9)

w_p2 = linear_physics.ridge_regression(V_tr2, Cp_obs, lam=0.0)
w_p9_ols = linear_physics.ridge_regression(V_tr9, Cp_obs, lam=0.0)
w_p9_ridge = linear_physics.ridge_regression(V_tr9, Cp_obs, lam=0.05)

for lbl, V_tr, V_te, w_v in [("Degree-2 OLS (parsimonious) ", V_tr2, V_te2, w_p2),
                             ("Degree-9 OLS (Runge overfit)", V_tr9, V_te9, w_p9_ols),
                             ("Degree-9 Ridge (lam=0.05)   ", V_tr9, V_te9, w_p9_ridge)]:
    tr_rmse = float(np.sqrt(np.mean((Cp_obs - V_tr @ w_v) ** 2)))
    te_rmse = float(np.sqrt(np.mean((Cp_true_fine - V_te @ w_v) ** 2)))
    te_max  = float(np.max(np.abs(Cp_true_fine - V_te @ w_v)))
    print(f"{lbl} | Train RMSE = {tr_rmse:6.3f} | True-Curve Test RMSE = {te_rmse:6.3f} | Max Boundary Osc = {te_max:6.2f} J/(mol*K) | ||w||_2 = {np.linalg.norm(w_v):8.1f}")

assert np.sqrt(np.mean((Cp_obs - V_tr9 @ w_p9_ols) ** 2)) < 1e-6  # Degree-9 OLS memorizes all 10 noisy points
assert np.max(np.abs(Cp_true_fine - V_te9 @ w_p9_ols)) > 5.0 * np.max(np.abs(Cp_true_fine - V_te9 @ w_p9_ridge))''',
        "post3_sec4_md": r'''**What Demonstration 3 shows.** The polynomial of degree 9 has ten parameters and passes through all ten noisy points, so its error at the data is zero. Its weights are five times larger ($\|\mathbf{w}\|_2 = 243$ against $51$ for the quadratic), and between the points it departs from the curve behind the data by up to $2.5\ \mathrm{J/(mol\cdot K)}$, most near the ends, against $0.22$ for the quadratic. A small ridge penalty ($\lambda = 0.05$) brings the norm of the weights back to $51$ and the largest departure down to $0.41\ \mathrm{J/(mol\cdot K)}$. The data are synthetic: a quadratic in $T$ with assumed coefficients, plus noise of $0.45\ \mathrm{J/(mol\cdot K)}$.

---

## 4. What if: sensitivity to the parameters

Let us trace the classic **bias–variance tradeoff** by sweeping the polynomial degree $p \in \{0, 1, 2, 3, 5, 7, 9\}$ on the noisy heat-capacity dataset (`N = 10`) and comparing Training RMSE vs. True-Function Test RMSE.''',
        "demo4_code": r'''heading("Demonstration 4: Polynomial Degree Sweep p = 0..9 (Bias-Variance Tradeoff Table)")
print(f"{'Degree p':>8s} | {'Params (p+1)':>12s} | {'Train RMSE':>12s} | {'True Test RMSE':>15s} | {'||w_OLS||_2':>13s} | {'Regime Diagnosis'}")
print("-" * 92)
test_rmses = []
for deg in [0, 1, 2, 3, 5, 7, 9]:
    V_tr = linear_physics.polynomial_vandermonde(u_train, deg)
    V_te = linear_physics.polynomial_vandermonde(u_fine, deg)
    w_d = linear_physics.ridge_regression(V_tr, Cp_obs, lam=0.0)
    tr_r = float(np.sqrt(np.mean((Cp_obs - V_tr @ w_d) ** 2)))
    te_r = float(np.sqrt(np.mean((Cp_true_fine - V_te @ w_d) ** 2)))
    test_rmses.append((deg, te_r))
    regime = "Underfit (High Bias)" if deg < 2 else ("Optimal Physical Complexity" if deg in (2, 3) else "Overfit (Runge Variance Explosion)")
    print(f"{deg:8d} | {deg+1:12d} | {tr_r:12.4f} | {te_r:15.4f} | {np.linalg.norm(w_d):13.2f} | {regime}")

best_deg = min(test_rmses, key=lambda t: t[1])[0]
assert best_deg in (2, 3)''',
        "post4_inside_md": r'''**What Demonstration 4 shows.** As the degree rises from 0 to 9 the error at the data points falls to zero. The error against the curve behind the data falls from $7.2$ (degree 0) to a minimum of $0.16\ \mathrm{J/(mol\cdot K)}$ at degrees 2 and 3, and then rises to $0.82$ at degree 9, where the polynomial fits the noise.

---

## Inside the algorithm

Below we inspect `linear_physics.polynomial_vandermonde` and verify a pure-NumPy list-comprehension stack against the library implementation to machine precision.''',
        "inside_code": r'''heading("Inside the Algorithm: linear_physics.polynomial_vandermonde")
print(show_source(linear_physics.polynomial_vandermonde))

V_by_hand = np.column_stack([u_train ** k for k in range(5)])
V_lib = linear_physics.polynomial_vandermonde(u_train, degree=4)
print("by hand shape:", V_by_hand.shape, "| library shape:", V_lib.shape, "| max diff:", float(np.max(np.abs(V_by_hand - V_lib))))
assert np.allclose(V_by_hand, V_lib, rtol=1e-15, atol=1e-15)''',
        "exercises_md": r'''## Exercises

1. **Conceptual & Analytical Verification (Taming Runge's Function $1 / (1 + 25 u^2)$ via $L_2$ Ridge):** Fit a degree-10 polynomial to 11 equispaced points of Carl Runge's 1901 Lorentzian peak function $y(u) = 1 / (1 + 25 u^2)$ on $u \in [-1, 1]$ using both unregularized OLS (`lam=0.0`) and $L_2$ Ridge (`lam=1e-2`), and verify on a fine 200-point test grid that Ridge reduces the maximum boundary oscillation error by $> 5\times$.
2. **Diagnostic Failure-Mode Audit (Negative Degree Validation & Unscaled Degree-6 Polynomial Breakdown):** Verify that passing `degree=-1` to `linear_physics.polynomial_vandermonde` raises a `ValueError`, and quantify the loss of numerical accuracy when fitting a degree-6 polynomial directly in raw Kelvin coordinates $T \in [300, 900]\ \mathrm{K}$ versus scaled coordinates $u \in [-1, 1]$.
3. **Implement It Yourself (`chebyshev_vandermonde_and_nodes`):** Two classic remedies in numerical analysis eliminate Runge oscillations and Vandermonde ill-conditioning simultaneously:
   - **Chebyshev polynomials of the first kind** $T_k(u)$ defined by the three-term recurrence $T_0(u) = 1$, $T_1(u) = u$, $T_{k+1}(u) = 2u T_k(u) - T_{k-1}(u)$ on $u \in [-1, 1]$, and
   - **Chebyshev–Lobatto nodes** $u_i = -\cos\big(\frac{i\pi}{N-1}\big)$ ($i = 0,\dots,N-1$), which cluster sampling points near the boundaries $|u| \to 1$.
   Implement `chebyshev_vandermonde(u, degree)` and verify that at degree $p = 8$, the Chebyshev basis condition number is $< 5$ (compared to $> 400$ for monomials.).''',
        "check_code": r'''heading("A first check for the exercises of Lecture 12")
u_tr11 = np.linspace(-1.0, 1.0, 11)
y_runge = lambda u: 1.0 / (1.0 + 25.0 * (u ** 2))
u_te200 = np.linspace(-1.0, 1.0, 200)
V_tr10 = linear_physics.polynomial_vandermonde(u_tr11, degree=10)
V_te10 = linear_physics.polynomial_vandermonde(u_te200, degree=10)
w_ols10 = linear_physics.ridge_regression(V_tr10, y_runge(u_tr11), lam=0.0)
w_rg10 = linear_physics.ridge_regression(V_tr10, y_runge(u_tr11), lam=1e-2)
err_ols = float(np.max(np.abs(V_te10 @ w_ols10 - y_runge(u_te200))))
err_rg = float(np.max(np.abs(V_te10 @ w_rg10 - y_runge(u_te200))))
print(f"Degree-10 Runge max test error: OLS = {err_ols:.3f} -> Ridge (lam=0.01) = {err_rg:.3f}")
assert err_rg < 0.2 * err_ols
print("The check passed. Worked solutions to Exercises 1 to 3 are in the solutions notebook of this lecture.")''',
        "ex1_problem": r'''Fit a degree-10 polynomial to 11 equispaced points of the Runge function $y(u) = 1 / (1 + 25 u^2)$ on $u \in [-1, 1]$ using unregularized OLS (`lam=0.0`) and $L_2$ Ridge (`lam=1e-2`), and verify on a 200-point test grid that Ridge reduces the maximum boundary oscillation error by $> 5\times$.''',
        "ex1_code": r'''heading("Exercise 1: Runge's Phenomenon on 1/(1 + 25 u^2) — Degree-10 OLS vs Ridge Stabilization")
u_train = np.linspace(-1.0, 1.0, 11)
y_true_fn = lambda u: 1.0 / (1.0 + 25.0 * (u ** 2))
y_train = y_true_fn(u_train)

u_fine = np.linspace(-1.0, 1.0, 200)
V_tr10 = linear_physics.polynomial_vandermonde(u_train, degree=10)
V_te10 = linear_physics.polynomial_vandermonde(u_fine, degree=10)

w_ols10 = linear_physics.ridge_regression(V_tr10, y_train, lam=0.0)
w_ridge10 = linear_physics.ridge_regression(V_tr10, y_train, lam=1e-2)

err_ols = float(np.max(np.abs(V_te10 @ w_ols10 - y_true_fn(u_fine))))
err_ridge = float(np.max(np.abs(V_te10 @ w_ridge10 - y_true_fn(u_fine))))
print(f"Degree-10 Runge max test error: Unregularized OLS = {err_ols:.4f} (||w||_2 = {np.linalg.norm(w_ols10):.1f})")
print(f"Degree-10 Runge max test error: Ridge (lam=0.01)  = {err_ridge:.4f} (||w||_2 = {np.linalg.norm(w_ridge10):.2f})")
assert err_ridge < 0.2 * err_ols''',
        "ex1_explain": r'''**Discussion.** The function $1/(1+25u^2)$ has complex-plane poles at $u = \pm 0.2i$, so its equispaced polynomial interpolant diverges near $|u| \in [0.72, 1.0]$ with a largest error of $1.92$ (`||w_OLS||_2 = 674`). A ridge penalty with $\lambda = 0.01$ suppresses the large coefficients of alternating sign (`||w||_2 = 2.5`) and reduces the largest error to $0.37$, five times smaller.''',
        "ex2_problem": r'''Verify that `polynomial_vandermonde(u, degree=-1)` raises `ValueError`, and compare the Gram matrix condition number $\kappa(\mathbf{\Phi}_6^\top\mathbf{\Phi}_6)$ in raw Kelvin $T \in [300, 900]\ \mathrm{K}$ vs. centered $u \in [-1, 1]$.''',
        "ex2_code": r'''heading("Exercise 2: Negative Degree Guard & Raw-Kelvin Degree-6 Ill-Conditioning Audit")
caught_neg = False
try:
    linear_physics.polynomial_vandermonde(np.array([0.0, 1.0]), degree=-1)
except ValueError:
    caught_neg = True
assert caught_neg

T_grid = np.linspace(300.0, 900.0, 20)
u_grid = (T_grid - 600.0) / 300.0
V6_raw = linear_physics.polynomial_vandermonde(T_grid, degree=6)
V6_sc  = linear_physics.polynomial_vandermonde(u_grid, degree=6)
print(f"Degree-6 cond(V_raw) = {np.linalg.cond(V6_raw):.3e} | cond(V_raw^T V_raw) = {np.linalg.cond(V6_raw.T @ V6_raw):.3e}")
print(f"Degree-6 cond(V_sc)  = {np.linalg.cond(V6_sc):.3f}      | cond(V_sc^T V_sc)   = {np.linalg.cond(V6_sc.T @ V6_sc):.2f}")
assert np.linalg.cond(V6_raw) > 1e17 and np.linalg.cond(V6_sc) < 100.0''',
        "ex2_explain": r'''**Discussion.** At degree 6 on $T \in [300, 900]\ \mathrm{K}$, $\kappa(\mathbf{\Phi}_6) = 2.8\times 10^{20} > 1/\epsilon_{\mathrm{mach}} \approx 4.5\times 10^{15}$, meaning even QR or SVD directly on $\mathbf{\Phi}_6(T)$ loses all numerical rank in 64-bit precision without prior coordinate scaling $T \to u \in [-1, 1]$.''',
        "ex3_problem": r'''Implement `chebyshev_vandermonde(u, degree)` using the recurrence $T_0(u)=1, T_1(u)=u, T_{k+1}(u) = 2u T_k(u) - T_{k-1}(u)$, and verify on 50 Chebyshev nodes $u \in [-1, 1]$ at degree $p = 8$ that $\kappa(\mathbf{\Phi}_{\mathrm{Cheb}}) < 3.0$ (compared to $> 400$ for the monomial Vandermonde matrix).''',
        "ex3_code": r'''heading("Exercise 3: Implement It Yourself — Orthogonal Chebyshev Polynomial Basis T_k(u)")
def chebyshev_vandermonde(u: np.ndarray, degree: int) -> np.ndarray:
    """Construct the Chebyshev-of-the-first-kind design matrix [T_0(u), T_1(u), ..., T_degree(u)] on [-1, 1]."""
    uv = np.asarray(u, dtype=float).ravel()
    cols = [np.ones_like(uv)]
    if degree >= 1:
        cols.append(uv.copy())
    for k in range(1, degree):
        cols.append(2.0 * uv * cols[-1] - cols[-2])
    return np.column_stack(cols)

k_idx = np.arange(50)
u_cheb = -np.cos(k_idx * np.pi / 49.0)
V_mono8 = linear_physics.polynomial_vandermonde(u_cheb, degree=8)
V_cheb8 = chebyshev_vandermonde(u_cheb, degree=8)

print(f"Degree-8 Monomial  Vandermonde cond(V_mono) = {np.linalg.cond(V_mono8):.2f}")
print(f"Degree-8 Chebyshev Vandermonde cond(V_cheb) = {np.linalg.cond(V_cheb8):.4f} (nearly orthogonal)")
assert np.linalg.cond(V_cheb8) < 3.0 and np.linalg.cond(V_mono8) > 200.0''',
        "ex3_takeaway": r'''**Discussion.** Because Chebyshev polynomials $T_k(\cos\theta) = \cos(k\theta)$ are mutually orthogonal with respect to $(1-u^2)^{-1/2}$ on $[-1, 1]$ and bounded between $-1$ and $+1$, replacing monomials $u^k$ with $T_k(u)$ reduces the condition number at degree 8 from $635$ to $1.43$.''',
    },
    {
        "num": r'''13''',
        "slug": r'''13_collinearity_diagnostics_vif_and_svd_spectrum''',
        "title": r'''13. Collinear features: VIF and singular values''',
        "hook": r'''Suppose a model of alkane properties includes the carbon number $n_{\mathrm{C}}$, the molecular weight $M_w$, the Randić index $\chi$ and the Wiener index $W$ together. It fits the training data with $R^2 > 0.99$, and yet its weights are large, of opposite signs, and change completely when one measurement is changed slightly. The reason is that for the linear alkanes $M_w = 14.027\,n_{\mathrm{C}} + 2.016$ and $\chi = \sqrt{2} + 0.5\,(n_{\mathrm{C}} - 3)$ are exact linear functions of $n_{\mathrm{C}}$: the features carry the same information several times over. This is multicollinearity. This lecture measures it with the correlation matrix $\mathbf{R}$, with variance inflation factors (`linear_physics.variance_inflation_factors`) and with the singular values of the feature matrix.''',
        "objectives": [
            r'''Compute the standardized feature correlation matrix $\mathbf{R}_{\mathrm{corr}} = \frac{1}{N}\tilde{\mathbf{X}}^\top\tilde{\mathbf{X}}$ and Variance Inflation Factors $\mathrm{VIF}_j = (\mathbf{R}_{\mathrm{corr}}^{-1})_{jj} = 1 / (1 - R_j^2)$ via `linear_physics.variance_inflation_factors`.''',
            r'''Show with the SVD $\tilde{\mathbf{X}} = \mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^\top$ that small singular values $\sigma_d \ll \sigma_1$ inflate OLS parameter variance as $\mathrm{Cov}(\hat{\mathbf{w}}) = \sigma_\varepsilon^2 \sum_{k=1}^d \sigma_k^{-2}\mathbf{v}_k\mathbf{v}_k^\top$.''',
            r'''Verify that mutually orthogonal features satisfy $\mathrm{VIF}_j = 1.0$, whereas collinear alkane size descriptors exhibit $\mathrm{VIF}_j \gg 100$.''',
            r'''Use VIF pruning ($\mathrm{VIF}_j < 10$) to restore stable, physically interpretable QSPR weights.''',
        ],
        "sec1_md": r'''## 1. Principles and governing equations

Let $\tilde{\mathbf{X}} \in \mathbb{R}^{N \times d}$ be the centered and unit-variance standardized feature matrix (excluding the constant intercept column), with sample correlation matrix $\mathbf{R}_{\mathrm{corr}} = \frac{1}{N}\tilde{\mathbf{X}}^\top\tilde{\mathbf{X}} \in \mathbb{R}^{d \times d}$.

### 1.1 Variance Inflation Factor (Marquardt, *Technometrics* 1970)
Under homoscedastic measurement noise $\mathbf{y} = \mathbf{X}\mathbf{w}_{\mathrm{true}} + \boldsymbol{\varepsilon}$ with $\mathrm{Cov}(\boldsymbol{\varepsilon}) = \sigma_\varepsilon^2 \mathbf{I}_N$, the covariance matrix of the standardized OLS weights is:

$$\mathrm{Cov}(\hat{\mathbf{w}}_{\mathrm{OLS}}) = \sigma_\varepsilon^2 \left(\tilde{\mathbf{X}}^\top\tilde{\mathbf{X}}\right)^{-1} = \frac{\sigma_\varepsilon^2}{N}\,\mathbf{R}_{\mathrm{corr}}^{-1} \tag{1.1}$$

The ratio of the actual variance $\mathrm{Var}(\hat{w}_j)$ to the ideal variance $\sigma_\varepsilon^2 / N$ that would obtain if feature $j$ were orthogonal to all other features is the **Variance Inflation Factor ($\mathrm{VIF}_j$)** (`linear_physics.variance_inflation_factors`):

$$\mathrm{VIF}_j \equiv \left(\mathbf{R}_{\mathrm{corr}}^{-1}\right)_{jj} = \frac{1}{1 - R_j^2} \ge 1.0 \tag{1.2}$$

where $R_j^2 \in [0, 1)$ is the coefficient of determination when regressing feature $\tilde{\mathbf{x}}_j$ on the remaining $d - 1$ features.

### 1.2 SVD Spectral Decomposition of OLS Parameter Noise Amplification
Writing the Singular Value Decomposition $\tilde{\mathbf{X}} = \mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^\top$ with singular values $\sigma_1 \ge \sigma_2 \ge \dots \ge \sigma_d \ge 0$:

$$\hat{\mathbf{w}}_{\mathrm{OLS}} = \sum_{k=1}^d \frac{\mathbf{u}_k^\top\mathbf{y}}{\sigma_k}\mathbf{v}_k = \mathbf{w}_{\mathrm{true}} + \sum_{k=1}^d \underbrace{\frac{\mathbf{u}_k^\top\boldsymbol{\varepsilon}}{\sigma_k}}_{\text{amplified by } 1/\sigma_k}\mathbf{v}_k, \qquad \mathrm{Tr}\!\left(\mathrm{Cov}(\hat{\mathbf{w}}_{\mathrm{OLS}})\right) = \sigma_\varepsilon^2 \sum_{k=1}^d \frac{1}{\sigma_k^2} \tag{1.3}$$''',
        "demo1_code": r'''heading("Demonstration 1: Orthogonal Features (VIF = 1) vs Collinear Alkane Size Descriptors (VIF >> 100)")
t_orth = np.linspace(0.0, 2.0 * np.pi, 40, endpoint=False)
X_orth = np.column_stack([np.sin(t_orth), np.cos(t_orth), np.sin(2.0 * t_orth)])
vif_orth = linear_physics.variance_inflation_factors(X_orth)

# 12 hydrocarbons in MOLECULES_DB (including branched isobutane & neopentane):
hc_names = [m for m, d in constants.MOLECULES_DB.items() if d["nO"] == 0]
def _hc_adj(m: str) -> np.ndarray:
    n = constants.MOLECULES_DB[m]["nC"]
    return descriptors.star_graph_adjacency(n) if m in ("isobutane", "neopentane") else descriptors.path_graph_adjacency(n)

X_hc4 = np.array([
    [
        constants.MOLECULES_DB[m]["nC"],
        constants.MOLECULES_DB[m]["Mw"],
        descriptors.graph_topological_descriptors(_hc_adj(m))["randic_index"],
        descriptors.graph_topological_descriptors(_hc_adj(m))["wiener_index"],
    ]
    for m in hc_names
], dtype=float)
vif_hc4 = linear_physics.variance_inflation_factors(X_hc4)

print("Orthogonal Fourier features [sin(t), cos(t), sin(2t)] VIFs:", np.round(vif_orth, 6))
print("\nCollinear Hydrocarbon Descriptors across 12 Alkanes:")
for name_f, v_val in zip(["nC (carbon count)", "Mw (molecular weight)", "chi (Randic index)", "W (Wiener index)"], vif_hc4):
    r2_aux = max(0.0, 1.0 - 1.0 / v_val)
    print(f"  {name_f:24s} | VIF = {v_val:14.2f} | Auxiliary R_j^2 = {r2_aux:.8f}")

assert np.allclose(vif_orth, 1.0, atol=1e-12)
assert np.max(vif_hc4) > 500.0''',
        "post1_sec2_md": r'''**What Demonstration 1 shows.** For the three orthogonal Fourier columns every variance inflation factor is 1. For the twelve alkanes, $M_w = 14.027\,n_{\mathrm{C}} + 2.016$ holds for every one of them ($\mathrm{C}_n\mathrm{H}_{2n+2}$), so $n_{\mathrm{C}}$ and $M_w$ are linearly dependent up to the rounding of the tabulated weights, and their inflation factors are about $4\times 10^{10}$. The Randić index ($\mathrm{VIF} = 102$) and the Wiener index ($\mathrm{VIF} = 16$) are also above the usual warning level of 10.

---

## 2. Numerical walkthrough

Let us verify the exact mathematical equivalence between the **diagonal of the inverse correlation matrix** $\left(\mathbf{R}_{\mathrm{corr}}^{-1}\right)_{jj}$ and the **auxiliary regression formula** $1 / (1 - R_j^2)$ where $R_j^2$ is obtained by regressing standardized column $j$ onto the remaining $d - 1$ columns.''',
        "demo2_code": r'''heading("Demonstration 2: Step-by-Step Proof that (R_corr^-1)_jj == 1 / (1 - R_j^2)")
# Use 3 moderately correlated features [nC^(2/3), chi, W] across the 12 alkanes:
X_3feat = np.column_stack([X_hc4[:, 0] ** (2.0 / 3.0), X_hc4[:, 2], X_hc4[:, 3]])
X_3std = descriptors.StandardScaler().fit_transform(X_3feat)
R_corr = (X_3std.T @ X_3std) / len(hc_names)
vif_inv_diag = linear_physics.variance_inflation_factors(X_3feat)

print(f"{'Feature j':15s} | {'(R_corr^-1)_jj':>15s} | {'Aux R_j^2':>12s} | {'1 / (1 - R_j^2)':>16s} | {'|Discrepancy|':>14s}")
print("-" * 82)
for j, f_lbl in enumerate(["nC^(2/3)", "Randic chi", "Wiener W"]):
    other_cols = np.delete(X_3std, j, axis=1)
    w_aux = linear_physics.ridge_regression(other_cols, X_3std[:, j], lam=0.0, penalize_intercept=True)
    y_hat_j = other_cols @ w_aux
    r2_j = 1.0 - float(np.sum((X_3std[:, j] - y_hat_j) ** 2) / np.sum(X_3std[:, j] ** 2))
    vif_aux = 1.0 / (1.0 - r2_j)
    print(f"{f_lbl:15s} | {vif_inv_diag[j]:15.6f} | {r2_j:12.8f} | {vif_aux:16.6f} | {abs(vif_inv_diag[j] - vif_aux):14.2e}")
    assert np.isclose(vif_inv_diag[j], vif_aux, rtol=1e-11)''',
        "post2_sec3_md": r'''**What Demonstration 2 shows.** The $j$-th diagonal entry of the inverse correlation matrix equals $(1 - \mathbf{r}_{j,-j}^\top\mathbf{R}_{-j,-j}^{-1}\mathbf{r}_{j,-j})^{-1} = (1 - R_j^2)^{-1}$, by the formula for the inverse of a partitioned matrix; the two sides agree to $10^{-11}$. The Randić index grows roughly as $0.5\,n_{\mathrm{C}}$, so it is strongly correlated with the size feature $n_{\mathrm{C}}^{2/3}$, and its inflation factor in this set is $107$.

---

## 3. Worked case study

How do we cure descriptor multicollinearity in practice? In Lecture 11, instead of feeding raw $\chi$ (which grows linearly with molecular size $n_{\mathrm{C}}$) alongside $n_{\mathrm{C}}^{2/3}$, we normalized $\chi$ by carbon count to form the intensive **specific branching ratio** $\tilde{\chi} = \chi / n_{\mathrm{C}}$. Let us compare the VIF and Monte Carlo OLS weight stability (across 200 noisy experimental realizations with $\sigma_\varepsilon = 1.0\ \mathrm{K}$) of:
- **Collinear Feature Set A:** $[n_{\mathrm{C}},\, M_w,\, \chi]$
- **Size-Entangled Feature Set B:** $[n_{\mathrm{C}}^{2/3},\, \chi]$
- **Physics-Orthogonalized Feature Set C:** $[n_{\mathrm{C}}^{2/3},\, \chi / n_{\mathrm{C}}]$''',
        "demo3_code": r'''heading("Demonstration 3: VIF Reduction & Monte Carlo OLS Weight Stability via Feature Normalization")
Tb_hc = np.array([constants.MOLECULES_DB[m]["Tb"] for m in hc_names])
X_setA = np.column_stack([X_hc4[:, 0], X_hc4[:, 1], X_hc4[:, 2]])
X_setB = np.column_stack([X_hc4[:, 0] ** (2.0 / 3.0), X_hc4[:, 2]])
X_setC = np.column_stack([X_hc4[:, 0] ** (2.0 / 3.0), X_hc4[:, 2] / X_hc4[:, 0]])

rng_mc = np.random.default_rng(1313)
for lbl, X_f in [("Set A: Collinear [nC, Mw, chi]      ", X_setA),
                 ("Set B: Size-Entangled [nC^(2/3), chi]", X_setB),
                 ("Set C: Normalized [nC^(2/3), chi/nC]", X_setC)]:
    vifs = linear_physics.variance_inflation_factors(X_f)
    X_std = descriptors.StandardScaler().fit_transform(X_f)
    X_des = np.column_stack([np.ones(len(hc_names)), X_std])
    w_samples = []
    for _ in range(100):
        y_sim = Tb_hc + rng_mc.normal(0.0, 1.0, size=len(hc_names))
        w_samples.append(linear_physics.ridge_regression(X_des, y_sim, lam=1e-10))
    w_std_mc = np.std(np.array(w_samples)[:, 1:], axis=0)
    print(f"{lbl} | Max VIF = {np.max(vifs):12.2f} | Monte Carlo Weight Std [K] = {np.round(w_std_mc, 2)}")

assert np.max(linear_physics.variance_inflation_factors(X_setC)) < 2.0''',
        "post3_sec4_md": r'''**What Demonstration 3 shows.** Compare set B with set C. Dividing $\chi$ by $n_{\mathrm{C}}$ separates the branching ($\chi/n_{\mathrm{C}}$) from the size ($n_{\mathrm{C}}^{2/3}$): the largest inflation factor falls from $58$ to $1.5$, and the scatter of the fitted weights, under synthetic noise of $1\ \mathrm{K}$ in the boiling points, falls from about $2.5$ to about $0.33\ \mathrm{K}$, a factor of eight. For set A, where two features are linearly dependent, the weights of those two features scatter by $3\times 10^4\ \mathrm{K}$ and mean nothing.

---

## 4. What if: sensitivity to the parameters

Let us sweep the pairwise correlation coefficient $\rho \in \{0.00, 0.50, 0.80, 0.90, 0.95, 0.99, 0.999\}$ between two standardized features $(\tilde{\mathbf{x}}_1, \tilde{\mathbf{x}}_2)$ and track:
1. $\mathrm{VIF}_1 = \mathrm{VIF}_2 = 1 / (1 - \rho^2)$,
2. The singular values $\sigma_1 = \sqrt{N(1+\rho)}$ and $\sigma_2 = \sqrt{N(1-\rho)}$, and
3. The condition number $\kappa(\tilde{\mathbf{X}}) = \sigma_1 / \sigma_2 = \sqrt{(1+\rho)/(1-\rho)}$.''',
        "demo4_code": r'''heading("Demonstration 4: Analytical & Numerical Sweep of Correlation rho -> VIF and SVD Singular Values")
t_grid = np.linspace(-1.0, 1.0, 100)
z1 = (t_grid - np.mean(t_grid)) / np.std(t_grid)
u_o = np.cos(np.pi * t_grid)
u_o = (u_o - np.mean(u_o) - np.dot(u_o, z1) / len(t_grid) * z1)
u_o /= np.std(u_o)  # exact unit-variance vector orthogonal to z1

print(f"{'Corr rho':>10s} | {'VIF = 1/(1-rho^2)':>18s} | {'sigma_1 / sqrt(N)':>18s} | {'sigma_2 / sqrt(N)':>18s} | {'cond(X) = s1/s2':>16s}")
print("-" * 90)
for rho in [0.0, 0.50, 0.80, 0.90, 0.95, 0.99, 0.999]:
    z2 = rho * z1 + np.sqrt(1.0 - rho ** 2) * u_o
    X_pair = np.column_stack([z1, z2])
    vifs = linear_physics.variance_inflation_factors(X_pair)
    s_vals = np.linalg.svd(X_pair, compute_uv=False) / np.sqrt(len(t_grid))
    print(f"{rho:10.3f} | {vifs[0]:18.4f} | {s_vals[0]:18.5f} | {s_vals[1]:18.5f} | {s_vals[0]/s_vals[1]:16.3f}")
    assert np.allclose(vifs, 1.0 / (1.0 - rho ** 2), rtol=1e-11)
    assert np.isclose(s_vals[1], np.sqrt(1.0 - rho), rtol=1e-11)''',
        "post4_inside_md": r'''**What Demonstration 4 shows.** Notice the exact identity connecting VIF and SVD for two standardized features:
$$\frac{1}{\sigma_1^2} + \frac{1}{\sigma_2^2} = \frac{1}{N}\left(\frac{1}{1+\rho} + \frac{1}{1-\rho}\right) = \frac{2}{N(1-\rho^2)} = \frac{1}{N}(\mathrm{VIF}_1 + \mathrm{VIF}_2)$$
When $\rho = 0.99$, $\sigma_2 / \sqrt{N} = \sqrt{0.01} = 0.10$, amplifying measurement noise along the difference mode $\mathbf{v}_2 = \frac{1}{\sqrt{2}}[1, -1]^\top$ by $10\times$ ($\mathrm{VIF} = 50.25$).

---

## Inside the algorithm

Below we inspect `linear_physics.variance_inflation_factors` (which computes $1 / (1 - R_j^2)$ via auxiliary least squares so that exact collinearity returns $\infty$ rather than crashing `inv` or returning $< 1$ as naive `pinv` would) and verify it against the diagonal of $\mathbf{R}_{\mathrm{corr}}^{-1}$ to machine precision.''',
        "inside_code": r'''heading("Inside the Algorithm: linear_physics.variance_inflation_factors")
print(show_source(linear_physics.variance_inflation_factors))

X_c = X_3feat - np.mean(X_3feat, axis=0)
X_s = X_c / np.where(np.std(X_c, axis=0) < 1e-15, 1.0, np.std(X_c, axis=0))
corr_hand = (X_s.T @ X_s) / X_3feat.shape[0]
vif_hand = np.diag(np.linalg.inv(corr_hand))
vif_lib = linear_physics.variance_inflation_factors(X_3feat)
print("by hand VIFs:", np.round(vif_hand, 6))
print("library VIFs:", np.round(vif_lib, 6))
assert np.allclose(vif_hand, vif_lib, rtol=1e-12, atol=1e-12)''',
        "exercises_md": r'''## Exercises

1. **Conceptual & Analytical Verification (Two-Feature VIF Identity $\mathrm{VIF} = 1 / (1 - \rho^2)$ at $\rho = 0.95$):** Construct a two-feature standardized matrix with exact Pearson correlation $\rho = 0.95$ and verify analytically and numerically via `linear_physics.variance_inflation_factors` that $\mathrm{VIF}_1 = \mathrm{VIF}_2 = 1 / (1 - 0.95^2) = 1 / 0.0975 \approx 10.256410$.
2. **Diagnostic Failure-Mode Audit (Exact Collinearity, Rank Deficiency, and Why `pinv` Misleads):** For the 8 linear *n*-alkanes with $n_{\mathrm{C}} \ge 3$ (`propane` through `n-decane`; `ethane` has $\chi(P_2) = 1 \ne \sqrt{2} - 0.5$), carbon count $n_{\mathrm{C}}$, molecular weight $M_w = 14.027 n_{\mathrm{C}} + 2.016$, and Randić index $\chi = \sqrt{2} + 0.5(n_{\mathrm{C}} - 3)$ are affinely dependent, making $\mathbf{R}_{\mathrm{corr}} = \mathbf{1}_{3\times 3}$ a rank-1 singular matrix ($\det(\mathbf{R}_{\mathrm{corr}}) = 0$). Verify that `np.linalg.eigvalsh(R_corr)` detects rank deficiency ($\lambda_{\min} < 10^{-12}$), and show on exact rank-1 columns that `linear_physics.variance_inflation_factors` returns `inf` whereas a naive Moore–Penrose pseudoinverse `np.diag(np.linalg.pinv(R_corr))` misleadingly returns $1/9 < 1$.
3. **Implement It Yourself (`greedy_vif_feature_pruner`):** Implement an automated feature-selection function `greedy_vif_feature_pruner(X, feature_names, vif_threshold=10.0)` that iteratively computes `linear_physics.variance_inflation_factors` on the active columns and drops the single column with the highest VIF until all remaining features satisfy $\mathrm{VIF}_j \le \text{vif\_threshold}$, and test it on a 5-descriptor hydrocarbon table.''',
        "check_code": r'''heading("A first check for the exercises of Lecture 13")
rho_test = 0.95
z2_95 = rho_test * z1 + np.sqrt(1.0 - rho_test ** 2) * u_o
vifs_95 = linear_physics.variance_inflation_factors(np.column_stack([z1, z2_95]))
assert np.allclose(vifs_95, 1.0 / (1.0 - rho_test ** 2), rtol=1e-12)
print(f"VIF at rho=0.95: computed = {vifs_95[0]:.6f} vs exact 1/(1-0.95^2) = {1.0/(1.0-0.95**2):.6f}")
print("The check passed. Worked solutions to Exercises 1 to 3 are in the solutions notebook of this lecture.")''',
        "ex1_problem": r'''Construct a two-feature matrix with correlation coefficient $\rho = 0.95$ and verify analytically and numerically via `linear_physics.variance_inflation_factors` that $\mathrm{VIF}_1 = \mathrm{VIF}_2 = 1 / (1 - \rho^2) \approx 10.256410$.''',
        "ex1_code": r'''heading("Exercise 1: Analytical & Numerical Verification of VIF = 1 / (1 - rho^2) at rho = 0.95")
t = np.linspace(-1.0, 1.0, 100)
z1 = (t - np.mean(t)) / np.std(t)
u_orth = np.cos(np.pi * t)
u_orth = (u_orth - np.mean(u_orth) - np.dot(u_orth, z1) / len(t) * z1)
u_orth /= np.std(u_orth)
rho = 0.95
z2 = rho * z1 + np.sqrt(1.0 - rho ** 2) * u_orth

vifs = linear_physics.variance_inflation_factors(np.column_stack([z1, z2]))
vif_exact = 1.0 / (1.0 - rho ** 2)
print(f"Computed VIFs = {np.round(vifs, 6)} | Exact 1/(1 - 0.95^2) = {vif_exact:.6f}")
assert np.allclose(vifs, vif_exact, rtol=1e-12)''',
        "ex1_explain": r'''**Discussion.** For a $2\times 2$ correlation matrix $\mathbf{R} = \begin{bmatrix} 1 & \rho \\ \rho & 1 \end{bmatrix}$, $\det(\mathbf{R}) = 1 - \rho^2$ and $\mathbf{R}^{-1} = \frac{1}{1-\rho^2}\begin{bmatrix} 1 & -\rho \\ -\rho & 1 \end{bmatrix}$, so both diagonal entries equal $\frac{1}{1-\rho^2} = 10.256410$, crossing the $\mathrm{VIF} = 10$ threshold right at $\rho = \sqrt{0.9} \approx 0.9487$.''',
        "ex2_problem": r'''Show that on the 8 linear *n*-alkanes with $n_{\mathrm{C}} \ge 3$ (`propane` through `n-decane`), `[nC, Mw, chi]` are 100% pairwise correlated ($\mathbf{R}_{\mathrm{corr}} = \mathbf{1}_{3\times 3}$, rank 1, $\lambda_{\min}(\mathbf{R}_{\mathrm{corr}}) = 0$), and show that `variance_inflation_factors` returns `inf` on exact rank-1 columns while `np.diag(np.linalg.pinv(R_corr))` misleadingly returns $1/9$.''',
        "ex2_code": r'''heading("Exercise 2: Exact Rank-1 Singular Correlation Matrix on Linear n-Alkanes [nC, Mw, chi]")
lin_alkanes = ["propane", "n-butane", "n-pentane", "n-hexane", "n-heptane", "n-octane", "n-nonane", "n-decane"]
X_lin3 = np.array([
    [
        constants.MOLECULES_DB[m]["nC"],
        constants.MOLECULES_DB[m]["Mw"],
        descriptors.graph_topological_descriptors(descriptors.path_graph_adjacency(constants.MOLECULES_DB[m]["nC"]))["randic_index"],
    ]
    for m in lin_alkanes
], dtype=float)
X_lin_std = descriptors.StandardScaler().fit_transform(X_lin3)
R_lin = (X_lin_std.T @ X_lin_std) / len(lin_alkanes)
eigs_R = np.linalg.eigvalsh(R_lin)
print("Correlation matrix R_lin across C3-C10 n-alkanes:\n", np.round(R_lin, 8))
print("Eigenvalues of R_lin:", np.round(eigs_R, 15))
assert np.allclose(R_lin, np.ones((3, 3)), atol=1e-6)
assert eigs_R[0] < 1e-6 and eigs_R[1] < 1e-6 and np.isclose(eigs_R[2], 3.0, atol=1e-6)

# Compare exact rank-1 columns (without 3-decimal rounding of Mw):
n_c = np.arange(3.0, 11.0)
X_exact_rank1 = np.column_stack([n_c, 14.027 * n_c + 2.016, np.sqrt(2.0) + 0.5 * (n_c - 3.0)])
vifs_exact = linear_physics.variance_inflation_factors(X_exact_rank1)
pinv_diag = np.diag(np.linalg.pinv(np.ones((3, 3))))
print("Library VIFs on exact rank-1 [nC, exact Mw, chi]:", vifs_exact)
print("Naive diag(pinv(1_{3x3})) [wrongly < 1!]        :", np.round(pinv_diag, 6))
assert np.all(np.isinf(vifs_exact))
assert np.allclose(pinv_diag, 1.0 / 9.0, rtol=1e-14)''',
        "ex2_explain": r'''**Discussion.** For unbranched *n*-alkanes with $n_{\mathrm{C}} \ge 3$ (`propane` through `n-decane`), $M_w = 14.027 n_{\mathrm{C}} + 2.016$ and $\chi = 0.5 n_{\mathrm{C}} + (\sqrt{2} - 1.5)$ are exact affine functions of $n_{\mathrm{C}}$ (whereas `ethane`, $n_{\mathrm{C}} = 2$, has $\chi = 1.0 \ne \sqrt{2} - 0.5$). All three columns therefore standardize to the **exact same vector**, giving $\mathbf{R}_{\mathrm{corr}} = \mathbf{1}_{3\times 3}$ with eigenvalues $\{0, 0, 3\}$. A naive pseudoinverse drops the zero eigenvalues and returns $\mathrm{diag}(\mathbf{1}_{3\times 3}^+) = (1/9, 1/9, 1/9)$, which violates $\mathrm{VIF}_j \ge 1$; computing $1/(1 - R_j^2)$ via auxiliary regression cleanly returns $\infty$.''',
        "ex3_problem": r'''Implement `greedy_vif_feature_pruner(X, feature_names, vif_threshold=10.0)` that iteratively drops the feature with the maximum VIF until all remaining features satisfy $\mathrm{VIF}_j \le \text{vif\_threshold}$, and verify it on the 12-alkane feature table `[nC^(2/3), chi, W, chi/nC, fiedler_lambda2]`.''',
        "ex3_code": r'''heading("Exercise 3: Implement It Yourself — greedy_vif_feature_pruner")
def greedy_vif_feature_pruner(X: np.ndarray, feature_names: list[str], vif_threshold: float = 10.0) -> dict:
    """Iteratively drop the highest-VIF column until all retained features have VIF <= vif_threshold."""
    active_idx = list(range(X.shape[1]))
    dropped = []
    while len(active_idx) > 1:
        vifs = linear_physics.variance_inflation_factors(X[:, active_idx])
        max_pos = int(np.argmax(vifs))
        if vifs[max_pos] <= vif_threshold:
            break
        dropped.append((feature_names[active_idx[max_pos]], float(vifs[max_pos])))
        active_idx.pop(max_pos)
    final_vifs = linear_physics.variance_inflation_factors(X[:, active_idx])
    return {
        "kept_indices": active_idx,
        "kept_names": [feature_names[i] for i in active_idx],
        "final_vifs": final_vifs,
        "dropped_history": dropped,
    }

hc_names = [m for m, d in constants.MOLECULES_DB.items() if d["nO"] == 0]
def _hc_adj(m: str) -> np.ndarray:
    n = constants.MOLECULES_DB[m]["nC"]
    return descriptors.star_graph_adjacency(n) if m in ("isobutane", "neopentane") else descriptors.path_graph_adjacency(n)

X_cand5 = np.array([
    [
        constants.MOLECULES_DB[m]["nC"] ** (2.0 / 3.0),
        descriptors.graph_topological_descriptors(_hc_adj(m))["randic_index"],
        descriptors.graph_topological_descriptors(_hc_adj(m))["wiener_index"],
        descriptors.graph_topological_descriptors(_hc_adj(m))["randic_index"] / constants.MOLECULES_DB[m]["nC"],
        descriptors.graph_topological_descriptors(_hc_adj(m))["fiedler_value"],
    ]
    for m in hc_names
], dtype=float)
f_names5 = ["nC^(2/3)", "raw_chi", "raw_W", "chi/nC", "fiedler_lam2"]
prune_res = greedy_vif_feature_pruner(X_cand5, f_names5, vif_threshold=10.0)
print("Dropped redundant features:", prune_res["dropped_history"])
print("Retained low-VIF features :", [(name, round(float(val), 2)) for name, val in zip(prune_res["kept_names"], prune_res["final_vifs"])])
assert np.all(prune_res["final_vifs"] <= 10.0) and len(prune_res["kept_names"]) == 3''',
        "ex3_takeaway": r'''**Discussion.** The pruning removes `raw_chi` (inflation factor 439) and then `nC^(2/3)` (16), and keeps `raw_W`, `chi/nC` and `fiedler_lam2`, each with an inflation factor of about 2 or less. Note what was kept: the procedure looks only at redundancy among the features, so it dropped the size feature with a physical argument behind it and kept the Wiener index, which carries the same size information. Pruning by inflation factor says which features are redundant, not which of a redundant group is the better one to keep; that choice needs the physics or the target.''',
    },
    {
        "num": r'''14''',
        "slug": r'''14_ridge_regression_tikhonov_filters_and_gcv''',
        "title": r'''14. Ridge regression and generalized cross-validation''',
        "hook": r'''When wavelengths of a spectrum, process sensors or molecular descriptors are strongly correlated, removing features one at a time can discard useful information. Ridge regression keeps all of them and prevents the small singular values of the feature matrix from amplifying noise, by adding a quadratic penalty $\frac{\lambda}{2}\|\mathbf{w}_{1:}\|_2^2$ on the slopes. The method goes back to Tikhonov's regularization of ill-posed problems (1943) and, in statistics, to Hoerl and Kennard (1970). This lecture shows why the intercept $w_0$ must not be penalized (the result must not depend on the zero of the temperature scale), describes the penalty through filter factors $f_k(\lambda) = \sigma_k^2/(\sigma_k^2 + \lambda)$, and chooses $\lambda$ by generalized cross-validation (`linear_physics.ridge_gcv_score`).''',
        "objectives": [
            r'''Formulate and solve $L_2$ Ridge regression $(\mathbf{X}^\top\mathbf{X} + \lambda\mathbf{I}_{\mathrm{reg}})\hat{\mathbf{w}}_{\lambda} = \mathbf{X}^\top\mathbf{y}$ with an unpenalized intercept datum (`linear_physics.ridge_regression`).''',
            r'''Check that the fit does not depend on the zero of the scale: adding $+273.15\ \mathrm{K}$ to target $\mathbf{y}$ shifts only $w_0$ by $+273.15\ \mathrm{K}$ while leaving all physical slopes $\mathbf{w}_{1:}$ unchanged.''',
            r'''Analyze Tikhonov SVD filter factors $f_k(\lambda) = \sigma_k^2/(\sigma_k^2 + \lambda)$ and effective degrees of freedom $\mathrm{df}_{\mathrm{eff}}(\lambda) = \mathrm{Tr}(\mathbf{H}_\lambda)$.''',
            r'''Select the optimal regularization penalty $\lambda^*$ using Golub–Heath–Wahba Generalized Cross-Validation (`linear_physics.ridge_gcv_score`).''',
        ],
        "sec1_md": r'''## 1. Principles and governing equations

Given a design matrix $\mathbf{X} \in \mathbb{R}^{N \times d}$ (with column 0 equal to $\mathbf{1}_N$) and target vector $\mathbf{y} \in \mathbb{R}^N$, **$L_2$ Ridge Regression** (`linear_physics.ridge_regression`) minimizes the Tikhonov objective:

$$\hat{\mathbf{w}}(\lambda) = \arg\min_{\mathbf{w} \in \mathbb{R}^d} \left\{\frac{1}{2}\|\mathbf{X}\mathbf{w} - \mathbf{y}\|_2^2 + \frac{\lambda}{2}\sum_{j=1}^{d-1} w_j^2\right\} \implies \left(\mathbf{X}^\top\mathbf{X} + \lambda\mathbf{I}_{\mathrm{reg}}\right)\hat{\mathbf{w}}(\lambda) = \mathbf{X}^\top\mathbf{y} \tag{1.1}$$

where $\mathbf{I}_{\mathrm{reg}} = \mathrm{diag}(0, 1, 1, \dots, 1)$ leaves the intercept $w_0$ unpenalized (`penalize_intercept=False`).

### 1.1 Tikhonov Spectral Filter Factors & Effective Degrees of Freedom
For centered and standardized features $\tilde{\mathbf{X}} = \mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^\top$, Ridge regression damps each OLS singular component by the **Tikhonov filter factor** $f_k(\lambda) \in (0, 1]$:

$$\hat{\mathbf{w}}_{1:}(\lambda) = \sum_{k=1}^{d-1} \underbrace{\left(\frac{\sigma_k^2}{\sigma_k^2 + \lambda}\right)}_{f_k(\lambda)} \frac{\mathbf{u}_k^\top\mathbf{y}}{\sigma_k}\mathbf{v}_k, \qquad f_k(\lambda) = \begin{cases} \approx 1 & \text{when } \sigma_k^2 \gg \lambda\ (\text{signal preserved}) \\ \approx \sigma_k^2/\lambda \to 0 & \text{when } \sigma_k^2 \ll \lambda\ (\text{collinear noise damped}) \end{cases} \tag{1.2}$$

The Ridge projection (hat) matrix $\mathbf{H}_\lambda = \mathbf{X}(\mathbf{X}^\top\mathbf{X} + \lambda\mathbf{I}_{\mathrm{reg}})^{-1}\mathbf{X}^\top$ has trace equal to the **effective degrees of freedom**:

$$\mathrm{df}_{\mathrm{eff}}(\lambda) = \mathrm{Tr}(\mathbf{H}_\lambda) = 1 + \sum_{k=1}^{d-1} \frac{\sigma_k^2}{\sigma_k^2 + \lambda} \in (1, d] \tag{1.3}$$

### 1.2 Generalized Cross-Validation (Golub, Heath & Wahba, *Technometrics* 1979)
Replacing the individual leverages $H_{ii}(\lambda)$ in the exact LOOCV denominator $(1 - H_{ii}(\lambda))^2$ by their rotation-invariant average $\bar{H}(\lambda) = \frac{1}{N}\mathrm{Tr}(\mathbf{H}_\lambda) = \mathrm{df}_{\mathrm{eff}}(\lambda)/N$ yields the closed-form **GCV score** (`linear_physics.ridge_gcv_score`):

$$\mathrm{GCV}(\lambda) = \frac{\frac{1}{N}\|\mathbf{y} - \hat{\mathbf{y}}(\lambda)\|_2^2}{\left(1 - \mathrm{df}_{\mathrm{eff}}(\lambda) / N\right)^2} \tag{1.4}$$''',
        "demo1_code": r'''heading("Demonstration 1: Physical Datum Shift Invariance — Unpenalized vs Penalized Intercept")
rng = np.random.default_rng(1414)
N = 45
z_base = rng.normal(0.0, 1.0, size=(N, 2))
# 5 strongly collinear features generated from 2 latent physical factors:
X_feat = np.column_stack([
    z_base[:, 0],
    z_base[:, 0] + 0.04 * rng.normal(size=N),
    z_base[:, 1],
    z_base[:, 1] - 0.04 * rng.normal(size=N),
    z_base[:, 0] + z_base[:, 1] + 0.03 * rng.normal(size=N),
])
X_des = np.column_stack([np.ones(N), X_feat])
w_true = np.array([25.0, 4.0, 4.0, -3.0, -3.0, 2.0])  # Target in Celsius (datum = 25 C)
y_celsius = X_des @ w_true + rng.normal(0.0, 1.2, size=N)
y_kelvin = y_celsius + 273.15                          # Target shifted to Kelvin (+273.15 K)

w_C_unpen = linear_physics.ridge_regression(X_des, y_celsius, lam=5.0, penalize_intercept=False)
w_K_unpen = linear_physics.ridge_regression(X_des, y_kelvin,  lam=5.0, penalize_intercept=False)

w_C_pen = linear_physics.ridge_regression(X_des, y_celsius, lam=5.0, penalize_intercept=True)
w_K_pen = linear_physics.ridge_regression(X_des, y_kelvin,  lam=5.0, penalize_intercept=True)

print(f"Unpenalized intercept (correct): w0_K - w0_C = {w_K_unpen[0] - w_C_unpen[0]:.6f} K | Max slope change ||w_K[1:] - w_C[1:]|| = {np.max(np.abs(w_K_unpen[1:] - w_C_unpen[1:])):.2e}")
print(f"Penalized   intercept (wrong)  : w0_K - w0_C = {w_K_pen[0] - w_C_pen[0]:.6f} K | Max slope change ||w_K[1:] - w_C[1:]|| = {np.max(np.abs(w_K_pen[1:] - w_C_pen[1:])):.4f} K")

assert np.isclose(w_K_unpen[0] - w_C_unpen[0], 273.15, atol=1e-11)
assert np.allclose(w_K_unpen[1:], w_C_unpen[1:], atol=1e-12)
assert not np.allclose(w_K_pen[1:], w_C_pen[1:], atol=1e-2)''',
        "post1_sec2_md": r'''**What Demonstration 1 shows.** Writing the target in kelvin instead of degrees Celsius ($y \to y + 273.15$) only moves the zero of the scale, and cannot change the sensitivities $\partial T/\partial x_j$. With the intercept left unpenalized (`reg[0, 0] = 0.0`) the fitted intercept moves by exactly $273.15\ \mathrm{K}$ and the slopes do not change. With the intercept penalized it moves by only $245.82\ \mathrm{K}$, and the rest of the offset is pushed into the slopes, which change by up to $0.80\ \mathrm{K}$.

---

## 2. Numerical walkthrough

Let us inspect the 5 singular values $\sigma_1 \ge \dots \ge \sigma_5$ of the centred feature matrix `X_feat` and compute the **Tikhonov filter factors** $f_k(\lambda) = \sigma_k^2 / (\sigma_k^2 + \lambda)$ across $\lambda \in \{0, 0.01, 0.1, 1.0, 10.0, 100.0\}$: observe how a moderate $\lambda \approx 1.0$ preserves the two true dominant physical modes ($f_1, f_2 \approx 0.99$) while suppressing the three collinear noise modes ($f_3, f_4, f_5 \to 0.03$).''',
        "demo2_code": r'''heading("Demonstration 2: Tikhonov Spectral Filter Factors f_k(lam) = sigma_k^2 / (sigma_k^2 + lam)")
X_c = X_feat - np.mean(X_feat, axis=0)
s_vals = np.linalg.svd(X_c, compute_uv=False)
print("Centered feature singular values sigma_1..sigma_5:", np.round(s_vals, 4))
print(f"\n{'lambda':>10s} | {'f_1 (signal)':>12s} | {'f_2 (signal)':>12s} | {'f_3 (noise)':>12s} | {'f_4 (noise)':>12s} | {'f_5 (noise)':>12s} | {'1 + sum(f_k)':>12s} | {'Tr(H_lam)':>10s}")
print("-" * 108)
for lam_v in [0.0, 0.01, 0.1, 1.0, 10.0, 100.0]:
    f_k = (s_vals ** 2) / (s_vals ** 2 + lam_v)
    df_gcv = linear_physics.ridge_gcv_score(X_des, y_celsius, lam=lam_v)["df_eff"]
    print(f"{lam_v:10.2f} | {f_k[0]:12.4f} | {f_k[1]:12.4f} | {f_k[2]:12.4f} | {f_k[3]:12.4f} | {f_k[4]:12.4f} | {1.0+np.sum(f_k):12.4f} | {df_gcv:10.4f}")
    assert np.isclose(1.0 + np.sum(f_k), df_gcv, rtol=1e-12)''',
        "post2_sec3_md": r'''**What Demonstration 2 shows.** Look at the row for $\lambda = 1$. The two directions with large singular values ($\sigma_1 = 12.26$, $\sigma_2 = 8.08$) keep filter factors of $0.993$ and $0.985$, while the three directions created by the nearly collinear columns ($\sigma_3 = 0.28$, $\sigma_4 = 0.22$, $\sigma_5 = 0.09$) are reduced to $0.073$, $0.046$ and $0.008$. In every row $1 + \sum_{k=1}^5 f_k(\lambda)$ equals the trace of the hat matrix, the effective number of parameters.

---

## 3. Worked case study

Let us use `linear_physics.ridge_gcv_score` to select the optimal regularization parameter $\lambda^*$ automatically from the noisy training data `(X_des, y_celsius)`, and compare the resulting weight estimation error $\|\hat{\mathbf{w}}(\lambda^*) - \mathbf{w}_{\mathrm{true}}\|_2$ and noiseless test prediction RMSE against unregularized OLS ($\lambda = 0$).''',
        "demo3_code": r'''heading("Demonstration 3: Automated GCV Hyperparameter Selection vs Unregularized OLS Benchmark")
lams = np.logspace(-4, 3, 29)
gcv_records = [linear_physics.ridge_gcv_score(X_des, y_celsius, float(lv)) for lv in lams]
gcv_scores = [r["gcv"] for r in gcv_records]
best_idx = int(np.argmin(gcv_scores))
best_lam = float(lams[best_idx])

w_ols = linear_physics.ridge_regression(X_des, y_celsius, lam=0.0)
w_gcv = gcv_records[best_idx]["w"]
y_true_clean = X_des @ w_true

print(f"True parameter vector w_true       : {np.round(w_true, 3)}")
print(f"Unregularized OLS weights (lam=0)  : {np.round(w_ols, 3)} | ||w_OLS - w_true||_2 = {np.linalg.norm(w_ols - w_true):6.2f}")
print(f"GCV-Optimal Ridge weights (lam={best_lam:.2f}): {np.round(w_gcv, 3)} | ||w_GCV - w_true||_2 = {np.linalg.norm(w_gcv - w_true):6.2f}")
print(f"GCV score improvement: OLS GCV = {gcv_scores[0]:.4f} -> Optimal Ridge GCV = {gcv_scores[best_idx]:.4f} (df_eff = {gcv_records[best_idx]['df_eff']:.2f})")
print(f"Clean-signal RMSE: OLS = {np.sqrt(np.mean((y_true_clean - X_des @ w_ols)**2)):.4f} K -> GCV Ridge = {np.sqrt(np.mean((y_true_clean - X_des @ w_gcv)**2)):.4f} K")

assert gcv_scores[best_idx] < gcv_scores[0] and gcv_scores[best_idx] < gcv_scores[-1]
assert np.linalg.norm(w_gcv - w_true) < 0.25 * np.linalg.norm(w_ols - w_true)''',
        "post3_sec4_md": r'''**What Demonstration 3 shows.** Features 1 and 2, and features 3 and 4, are nearly collinear pairs, and least squares returns the weights `[25.07, 5.66, 7.58, 4.53, -5.58, -3.23]`, which are $10.3$ away from the weights that generated the data (two of them have the wrong sign). The minimum of the GCV score is at $\lambda^* = 0.18$, with $3.56$ effective parameters; the weights there, `[25.10, 3.82, 5.36, -1.77, -3.33, 0.81]`, are $2.2$ from the true ones, and the error of the predictions against the noise-free signal falls from $0.42$ to $0.31\ \mathrm{K}$. The data are synthetic.

---

## 4. What if: sensitivity to the parameters

Let us print the complete **Ridge regularization & GCV sweep table** across $\lambda \in [10^{-4}, 10^3]$, tracking effective degrees of freedom $\mathrm{df}_{\mathrm{eff}}(\lambda)$, training MSE, GCV score, and slope norm $\|\hat{\mathbf{w}}_{1:}(\lambda)\|_2$.''',
        "demo4_code": r'''heading("Demonstration 4: Complete Ridge Path & GCV Curve Sweep Across lambda = 1e-4 .. 1e3")
sample_indices = [0, 4, 8, 12, 16, 20, 24, 28]
print(f"{'lambda':>10s} | {'df_eff(lam)':>11s} | {'Train MSE':>11s} | {'GCV(lam)':>11s} | {'||w_1:||_2':>11s} | {'||w - w_true||_2':>16s}")
print("-" * 84)
norms_slope = []
for idx in sample_indices:
    lv = float(lams[idx])
    rec = gcv_records[idx]
    w_v = rec["w"]
    n_s = float(np.linalg.norm(w_v[1:]))
    norms_slope.append(n_s)
    mark = " <-- GCV Min" if idx == best_idx else ""
    print(f"{lv:10.4f} | {rec['df_eff']:11.4f} | {rec['mse']:11.4f} | {rec['gcv']:11.4f} | {n_s:11.4f} | {np.linalg.norm(w_v - w_true):16.4f}{mark}")

assert np.all(np.diff(norms_slope) < 0.0)  # Slope L2 norm decreases strictly monotonically with lambda''',
        "post4_inside_md": r'''**What Demonstration 4 shows.** As $\lambda$ increases from $10^{-4}$ to $10^3$:
- the norm of the slopes and the effective number of parameters decrease (the latter from $5.98$ to $1.19$);
- the error at the training points increases;
- the GCV score has its minimum near $\lambda = 0.2$, while the distance of the weights from the true ones is smallest near $\lambda = 1$ ($0.99$, against $2.2$ at the GCV minimum). The two need not coincide: GCV estimates the error of the *predictions*, and along nearly collinear directions quite different weights give nearly the same predictions.

---

## Inside the algorithm

Below we inspect `linear_physics.ridge_gcv_score` and verify a pure-NumPy hat-matrix trace and GCV calculation side-by-side against the library implementation to machine precision.''',
        "inside_code": r'''heading("Inside the Algorithm: linear_physics.ridge_gcv_score")
print(show_source(linear_physics.ridge_gcv_score))

lam_test = 1.5
reg_mat = lam_test * np.eye(X_des.shape[1])
reg_mat[0, 0] = 0.0
A_inv_hand = np.linalg.inv(X_des.T @ X_des + reg_mat)
w_hand = A_inv_hand @ (X_des.T @ y_celsius)
df_hand = float(np.trace(X_des @ A_inv_hand @ X_des.T))
mse_hand = float(np.mean((y_celsius - X_des @ w_hand) ** 2))
gcv_hand = mse_hand / ((1.0 - df_hand / len(y_celsius)) ** 2)

res_lib = linear_physics.ridge_gcv_score(X_des, y_celsius, lam=lam_test)
print(f"by hand: df_eff = {df_hand:.8f}, GCV = {gcv_hand:.8f}")
print(f"library: df_eff = {res_lib['df_eff']:.8f}, GCV = {res_lib['gcv']:.8f}")
assert np.isclose(df_hand, res_lib["df_eff"], rtol=1e-14) and np.isclose(gcv_hand, res_lib["gcv"], rtol=1e-14)''',
        "exercises_md": r'''## Exercises

1. **Conceptual & Analytical Verification (Asymptotic Limits of Effective Degrees of Freedom $\mathrm{df}_{\mathrm{eff}}(\lambda)$):** Verify via `linear_physics.ridge_gcv_score` on a full-rank 6-column design matrix (`np.column_stack([np.ones(N), rng.normal(size=(N, 5))]`) that the effective degrees of freedom $\mathrm{df}_{\mathrm{eff}}(\lambda)$ equals $d = 6.0$ when $\lambda = 0$, satisfies $1.0 < \mathrm{df}_{\mathrm{eff}}(10.0) < 6.0$, and converges to $1.0$ (the single unpenalized intercept) as $\lambda \to 10^8$.
2. **Diagnostic Failure-Mode Audit (Negative Regularization Parameter $\lambda < 0$ Guard & Underdetermined $d > N$ Singular OLS Rescue):** Verify that `linear_physics.ridge_regression` raises a `ValueError` when passed a negative penalty `lam = -0.1`, and demonstrate on a **wide chemometrics matrix** ($N = 8$ samples, $d = 12$ wavelength channels, where $d > N$ so $\mathbf{X}^\top\mathbf{X}$ is rank-deficient and unregularized OLS is singular) that Ridge regression with $\lambda > 0$ is strictly positive definite and solves cleanly.
3. **Implement It Yourself (`exact_ridge_press_loocv`):** Implement a function `exact_ridge_press_loocv(X, y, lam)` that computes the **exact Leave-One-Out Cross-Validation (PRESS) MSE** for Ridge regression using the individual diagonal entries $H_{ii}(\lambda)$ of $\mathbf{H}_\lambda = \mathbf{X}(\mathbf{X}^\top\mathbf{X} + \lambda\mathbf{I}_{\mathrm{reg}})^{-1}\mathbf{X}^\top$:
   $$\mathrm{LOOCV\_MSE}(\lambda) = \frac{1}{N}\sum_{i=1}^N \left(\frac{y_i - \hat{y}_i(\lambda)}{1 - H_{ii}(\lambda)}\right)^2$$
   and verify on `(X_des, y_celsius)` that it selects the exact same optimal $\lambda^*$ on the logarithmic grid as `linear_physics.ridge_gcv_score`.''',
        "check_code": r'''heading("A first check for the exercises of Lecture 14")
X_full6 = np.column_stack([np.ones(N), rng.normal(size=(N, 5))])
df_0 = linear_physics.ridge_gcv_score(X_full6, y_celsius, lam=0.0)["df_eff"]
df_mid = linear_physics.ridge_gcv_score(X_full6, y_celsius, lam=10.0)["df_eff"]
df_inf = linear_physics.ridge_gcv_score(X_full6, y_celsius, lam=1e8)["df_eff"]
print(f"Effective degrees of freedom: df(0) = {df_0:.4f} -> df(10) = {df_mid:.4f} -> df(1e8) = {df_inf:.4f}")
assert np.isclose(df_0, 6.0, atol=1e-10) and (1.0 < df_mid < 6.0) and np.isclose(df_inf, 1.0, atol=1e-5)
print("The check passed. Worked solutions to Exercises 1 to 3 are in the solutions notebook of this lecture.")''',
        "ex1_problem": r'''Verify via `linear_physics.ridge_gcv_score` on a full-rank 6-column design matrix (`np.column_stack([np.ones(N), rng.normal(size=(N, 5))]`) that $\mathrm{df}_{\mathrm{eff}}(\lambda) = 6.0$ at $\lambda = 0$, decreases monotonically for $\lambda > 0$, and approaches $1.0$ as $\lambda \to 10^8$.''',
        "ex1_code": r'''heading("Exercise 1: Asymptotic Limits of Ridge Effective Degrees of Freedom df_eff(lambda)")
rng = np.random.default_rng(1414)
N = 45
X_full6 = np.column_stack([np.ones(N), rng.normal(size=(N, 5))])
y_dummy = rng.normal(size=N)

for lam_v in [0.0, 0.1, 1.0, 10.0, 100.0, 1.0e8]:
    df_val = linear_physics.ridge_gcv_score(X_full6, y_dummy, lam=lam_v)["df_eff"]
    print(f"lambda = {lam_v:11.1e} -> df_eff(lambda) = {df_val:.8f}")

df_0 = linear_physics.ridge_gcv_score(X_full6, y_dummy, lam=0.0)["df_eff"]
df_mid = linear_physics.ridge_gcv_score(X_full6, y_dummy, lam=10.0)["df_eff"]
df_inf = linear_physics.ridge_gcv_score(X_full6, y_dummy, lam=1e8)["df_eff"]
assert np.isclose(df_0, 6.0, atol=1e-10)
assert 1.0 < df_mid < 6.0
assert np.isclose(df_inf, 1.0, atol=1e-5)''',
        "ex1_explain": r'''**Discussion.** At $\lambda = 0$, $\mathbf{H}_0$ is an orthogonal projector onto a 6-dimensional subspace ($\mathrm{Tr}(\mathbf{H}_0) = 6$). As $\lambda \to \infty$, all 5 penalized slope filter factors $f_k(\lambda) = \sigma_k^2/(\sigma_k^2 + \lambda) \to 0$, leaving only the 1-D unpenalized intercept projection $\mathbf{H}_\infty = \frac{1}{N}\mathbf{1}_N\mathbf{1}_N^\top$ with trace $\mathrm{Tr}(\mathbf{H}_\infty) = 1.0$ (the sample mean $\bar{y}$).''',
        "ex2_problem": r'''Verify that `ridge_regression(X, y, lam=-0.1)` raises `ValueError`, and demonstrate on a wide underdetermined matrix ($N = 8 < d = 12$) that $\mathbf{X}^\top\mathbf{X}$ has 4 zero eigenvalues whereas $\mathbf{X}^\top\mathbf{X} + \lambda\mathbf{I}_{\mathrm{reg}}$ is strictly positive definite.''',
        "ex2_code": r'''heading("Exercise 2: Negative Lambda Guard & Wide Chemometrics Matrix (N=8 < d=12) Stabilization")
caught_neg_lam = False
try:
    linear_physics.ridge_regression(X_full6, y_dummy, lam=-0.1)
except ValueError:
    caught_neg_lam = True
assert caught_neg_lam

X_wide = np.column_stack([np.ones(8), rng.normal(size=(8, 11))])  # shape (8, 12): d=12 > N=8
y_wide = rng.normal(size=8)
eigs_gram0 = np.linalg.eigvalsh(X_wide.T @ X_wide)
reg_1 = 0.5 * np.eye(12)
reg_1[0, 0] = 0.0
eigs_gram_ridge = np.linalg.eigvalsh(X_wide.T @ X_wide + reg_1)
w_wide = linear_physics.ridge_regression(X_wide, y_wide, lam=0.5)

print("Smallest 5 eigenvalues of unregularized X_wide^T X_wide:", np.round(eigs_gram0[:5], 14))
print("Smallest 5 eigenvalues of Ridge         X_wide^T X_wide + 0.5 I_reg:", np.round(eigs_gram_ridge[:5], 6))
assert np.sum(np.abs(eigs_gram0) < 1e-12) == 4  # 12 - 8 = 4 zero eigenvalues
assert np.all(eigs_gram_ridge > 0.2) and w_wide.shape == (12,)''',
        "ex2_explain": r'''**Discussion.** When $d > N$, $\mathrm{rank}(\mathbf{X}^\top\mathbf{X}) \le N < d$, so $\mathbf{X}^\top\mathbf{X}$ has at least $d - N = 4$ zero eigenvalues and infinitely many OLS interpolants. Adding $\lambda\mathbf{I}_{\mathrm{reg}}$ shifts all penalized eigenvalues up by $+\lambda$, guaranteeing a unique, minimum-$L_2$-slope solution.''',
        "ex3_problem": r'''Implement `exact_ridge_press_loocv(X, y, lam)` using the exact diagonal leverages $H_{ii}(\lambda)$ of $\mathbf{H}_\lambda$ and verify that it selects the exact same optimal $\lambda^*$ on `(X_des, y_celsius)` as `linear_physics.ridge_gcv_score`.''',
        "ex3_code": r'''heading("Exercise 3: Implement It Yourself — Exact Hat-Diagonal Ridge LOOCV (PRESS) vs GCV")
def exact_ridge_press_loocv(X: np.ndarray, y: np.ndarray, lam: float) -> float:
    """Compute exact Leave-One-Out Cross-Validation MSE for Ridge using diagonal leverages H_ii(lam)."""
    X_mat = np.asarray(X, dtype=float)
    y_vec = np.asarray(y, dtype=float).ravel()
    d = X_mat.shape[1]
    reg = lam * np.eye(d)
    reg[0, 0] = 0.0
    A_inv = np.linalg.inv(X_mat.T @ X_mat + reg)
    w = A_inv @ (X_mat.T @ y_vec)
    H_diag = np.sum((X_mat @ A_inv) * X_mat, axis=1)  # O(N d^2) diagonal of X A_inv X^T
    loo_res = (y_vec - X_mat @ w) / (1.0 - H_diag)
    return float(np.mean(loo_res ** 2))

z_base = rng.normal(0.0, 1.0, size=(N, 2))
X_feat = np.column_stack([z_base[:, 0], z_base[:, 0] + 0.04 * rng.normal(size=N), z_base[:, 1], z_base[:, 1] - 0.04 * rng.normal(size=N), z_base[:, 0] + z_base[:, 1]])
X_des = np.column_stack([np.ones(N), X_feat])
y_obs = X_des @ np.array([25.0, 4.0, 4.0, -3.0, -3.0, 2.0]) + rng.normal(0.0, 1.2, size=N)

lams_grid = np.logspace(-3, 2, 16)
gcv_list = [linear_physics.ridge_gcv_score(X_des, y_obs, float(l))["gcv"] for l in lams_grid]
press_list = [exact_ridge_press_loocv(X_des, y_obs, float(l)) for l in lams_grid]
lam_gcv = float(lams_grid[int(np.argmin(gcv_list))])
lam_press = float(lams_grid[int(np.argmin(press_list))])
print(f"GCV optimal lambda* = {lam_gcv:.4f} | Exact PRESS LOOCV optimal lambda* = {lam_press:.4f}")
assert np.isclose(lam_gcv, lam_press, rtol=1e-12)''',
        "ex3_takeaway": r'''**Discussion.** Notice the vectorized identity `H_diag = np.sum((X @ A_inv) * X, axis=1)`, which computes all $N$ diagonal leverages $H_{ii}(\lambda)$ in $O(N d^2)$ time without forming the full $N\times N$ matrix $\mathbf{H}_\lambda$, confirming that GCV and exact PRESS LOOCV select the identical optimal penalty $\lambda^*$.''',
    },
    {
        "num": r'''15''',
        "slug": r'''15_sparse_feature_selection_lasso_and_elastic_net''',
        "title": r'''15. Sparse models: lasso and elastic net''',
        "hook": r'''Ridge regression shrinks every weight towards zero but never sets one exactly to zero. When 20 candidate descriptors or rate terms are screened, a model that removes the irrelevant ones is easier to read and to trust. The lasso (Tibshirani, 1996) does this by replacing the quadratic penalty with the sum of the absolute values of the weights. It has one weakness that matters in chemical engineering: when two descriptors are strongly correlated, such as $n_{\mathrm{C}}$ and $M_w$, it keeps one of them, which one being decided by details of the data, and removes the other. This lecture covers the soft-threshold function (`linear_physics.soft_threshold`), the lasso by coordinate descent (`linear_physics.lasso_coordinate_descent`), and the elastic net of Zou and Hastie (`linear_physics.elastic_net_coordinate_descent`), which keeps correlated descriptors together.''',
        "objectives": [
            r'''Derive and evaluate the exact proximal $L_1$ soft-thresholding operator $S(z, \gamma) = \mathrm{sign}(z)\max(|z| - \gamma, 0)$ (`linear_physics.soft_threshold`).''',
            r'''Recover sparse models from noisy candidate libraries via cyclic Coordinate-Descent Lasso (`linear_physics.lasso_coordinate_descent`).''',
            r'''Check the grouping property of the elastic net (`linear_physics.elastic_net_coordinate_descent`): strictly convex $L_1 + L_2$ regularization assigns identical weights ($w_1 = w_2$) to identical twin descriptors while zeroing out inactive noise.''',
            r'''Verify the exact closed-form subgradient optimality conditions (KKT conditions) of Lasso and Elastic Net at convergence.''',
        ],
        "sec1_md": r'''## 1. Principles and governing equations

### 1.1 The Proximal $L_1$ Soft-Thresholding Operator
Because the $L_1$ norm $\|w\|_1 = |w|$ has a sharp corner at $w = 0$ with subdifferential $\partial |0| = [-1, +1]$, the 1-D proximal minimization problem $\min_w \frac{1}{2}(w - z)^2 + \gamma |w|$ ($\gamma \ge 0$) has the exact closed-form **soft-thresholding solution** (`linear_physics.soft_threshold`):

$$S(z, \gamma) = \arg\min_{w \in \mathbb{R}} \left\{\frac{1}{2}(w - z)^2 + \gamma |w|\right\} = \mathrm{sign}(z)\,\max(|z| - \gamma,\, 0) = \begin{cases} z - \gamma & \text{if } z > \gamma \\ 0 & \text{if } |z| \le \gamma\ (\text{deadzone!}) \\ z + \gamma & \text{if } z < -\gamma \end{cases} \tag{1.1}$$

### 1.2 Coordinate-Descent Lasso & Elastic Net (Zou & Hastie, 2005)
Given design matrix $\mathbf{X} \in \mathbb{R}^{N \times d}$ (column 0 unpenalized intercept $\mathbf{1}_N$) and target $\mathbf{y} \in \mathbb{R}^N$, **Elastic Net** (`linear_physics.elastic_net_coordinate_descent`) combines $L_1$ sparsity ($\alpha\rho$) and $L_2$ quadratic grouping ($\alpha(1-\rho)$) with mixing ratio $\rho = \text{l1\_ratio} \in [0, 1]$:

$$\min_{\mathbf{w} \in \mathbb{R}^d} \left\{\frac{1}{2N}\|\mathbf{X}\mathbf{w} - \mathbf{y}\|_2^2 + \alpha\rho \sum_{j=1}^{d-1} |w_j| + \frac{\alpha(1-\rho)}{2}\sum_{j=1}^{d-1} w_j^2\right\} \tag{1.2}$$

Defining the partial residual $\mathbf{r}^{(-j)} = \mathbf{y} - \sum_{k \neq j} \mathbf{x}_k w_k$ and partial correlation $\rho_j = \frac{1}{N}\mathbf{x}_j^\top\mathbf{r}^{(-j)}$, the exact coordinate-wise minimizer for $j \ge 1$ is:

$$w_j \leftarrow \frac{S(\rho_j,\, \alpha\rho)}{\frac{1}{N}\|\mathbf{x}_j\|_2^2 + \alpha(1 - \rho)} \qquad (\text{reduces to pure Lasso when } \rho = 1) \tag{1.3}$$''',
        "demo1_code": r'''heading("Demonstration 1: Soft-Thresholding Deadzone & Exact Orthogonal-Design Lasso Verification")
z_grid = np.array([-0.50, -0.25, -0.10, -0.04, 0.0, 0.08, 0.10, 0.35, 0.60])
gamma = 0.10
s_grid = linear_physics.soft_threshold(z_grid, gamma)
print(f"{'Input z':>10s} | {'S(z, gamma=0.10)':>18s} | {'Regime'}")
print("-" * 56)
for zv, sv in zip(z_grid, s_grid):
    reg_str = "exact zero (|z| <= gamma deadzone)" if sv == 0.0 else "Shrunk toward 0 by gamma"
    print(f"{zv:10.2f} | {sv:18.2f} | {reg_str}")

# Orthogonal design matrix where X^T X / N = I_5:
X_orth5 = np.eye(5) * np.sqrt(5.0)
y_orth5 = np.array([3.0, 1.2, -0.6, 0.07, -0.04]) * np.sqrt(5.0)
w_lasso_orth = linear_physics.lasso_coordinate_descent(X_orth5, y_orth5, alpha=0.10, tol=1e-12)
w_exact_orth = np.array([3.0, 1.2 - 0.10, -0.6 + 0.10, 0.0, 0.0])
print("\nOrthogonal Lasso weights   :", np.round(w_lasso_orth, 6))
print("Exact analytical S(w_OLS,a):", np.round(w_exact_orth, 6))
assert np.allclose(w_lasso_orth, w_exact_orth, atol=1e-11)''',
        "post1_sec2_md": r'''**What Demonstration 1 shows.** When the correlation of a feature with the residual of the others, $\rho_j = \frac{1}{N}\mathbf{x}_j^\top\mathbf{r}^{(-j)}$, lies inside the band $[-\gamma, \gamma] = [-0.10, 0.10]$, as it does for the last two features ($0.07$ and $-0.04$), the soft threshold sets the weight exactly to zero. Outside the band the weight is moved towards zero by $\gamma$.

---

## 2. Numerical walkthrough

Let us demonstrate the **Zou–Hastie Elastic Net Grouping Theorem**: when two candidate features are identical twins ($\mathbf{x}_1 = \mathbf{x}_2$, e.g., two redundant thermocouples or two collinear size descriptors) alongside three pure-noise columns ($\mathbf{x}_3, \mathbf{x}_4, \mathbf{x}_5$):
- **Pure Lasso (`l1_ratio = 1.0`)** has a non-strictly-convex objective along $w_1 + w_2 = \mathrm{const}$ ($w_1, w_2 \ge 0$), so cyclic coordinate descent dumps all the weight onto $w_1$ and sets $w_2 \approx 0$.
- **Elastic Net (`l1_ratio = 0.5`)** is strictly convex ($\alpha(1-\rho) > 0$), so by symmetry it guarantees $w_1 = w_2$ while still zeroing out all three noise columns $w_3 = w_4 = w_5 = 0.0$.''',
        "demo2_code": r'''heading("Demonstration 2: Correlated Twin Features — Lasso Arbitrary Selection vs Elastic Net Equal Grouping")
rng = np.random.default_rng(1515)
N = 80
z1 = rng.normal(0.0, 1.0, size=N)
z_noise = rng.normal(0.0, 1.0, size=(N, 3))
# Columns 1 and 2 are identical twins (z1, z1); columns 3, 4, 5 are inactive pure noise:
X_twin = np.column_stack([np.ones(N), z1, z1, z_noise])
y_twin = 4.0 + 3.0 * z1 + rng.normal(0.0, 0.05, size=N)

w_ridge_tw = linear_physics.ridge_regression(X_twin, y_twin, lam=0.15 * N)
w_lasso_tw = linear_physics.lasso_coordinate_descent(X_twin, y_twin, alpha=0.15, max_iter=800, tol=1e-11)
w_enet_tw  = linear_physics.elastic_net_coordinate_descent(X_twin, y_twin, alpha=0.15, l1_ratio=0.5, max_iter=800, tol=1e-11)

col_lbls = ["w0 (int)", "w1 (twin A)", "w2 (twin B)", "w3 (noise)", "w4 (noise)", "w5 (noise)"]
print(f"{'Method':28s} | " + " | ".join(f"{c:>11s}" for c in col_lbls))
print("-" * 108)
for name, wv in [("Ridge (L2 only, dense)", w_ridge_tw), ("Lasso (L1 only, ungrouped)", w_lasso_tw), ("Elastic Net (L1+L2, l1=0.5)", w_enet_tw)]:
    print(f"{name:28s} | " + " | ".join(f"{val:11.5f}" for val in wv))

assert np.isclose(w_enet_tw[1], w_enet_tw[2], rtol=1e-4) and w_enet_tw[1] > 1.0
assert np.all(w_enet_tw[3:] == 0.0)
assert np.any(w_ridge_tw[3:] != 0.0)''',
        "post2_sec3_md": r'''**What Demonstration 2 shows.** The three rows of the table differ in two respects:
1. Ridge gives the two identical features equal weights ($w_1 = w_2 = 1.395$) but leaves small non-zero weights on the three noise columns.
2. The lasso removes the three noise columns, but puts the whole weight on one of the twins ($w_1 = 2.854$, $w_2 = 0$).
3. The elastic net gives the twins equal weights ($w_1 = w_2 = 1.411$) and removes the three noise columns.

---

## 3. Worked case study

Let us apply sparse feature discovery to our **16-species thermophysical database (`constants.MOLECULES_DB`)**: suppose we construct an 8-descriptor candidate library containing **3 true physical drivers** of normal boiling point $T_b$ ($N_{\mathrm{heavy}}^{2/3}$, hydrogen-bonding oxygen count $n_{\mathrm{O}}$, and specific Randić branching $\chi / N_{\mathrm{heavy}}$) embedded alongside **5 synthetic random noise descriptors** ($z_{\mathrm{noise},1} \dots z_{\mathrm{noise},5}$). Can Lasso and Elastic Net automatically identify the 3 true chemical descriptors and zero out all 5 spurious noise columns?''',
        "demo3_code": r'''heading("Demonstration 3: Discovering the 3 True QSPR Descriptors Among 5 Spurious Noise Features")
names = list(constants.MOLECULES_DB.keys())
def _heavy_adj(m: str) -> np.ndarray:
    d = constants.MOLECULES_DB[m]
    nh = d["nC"] + d["nO"]
    return descriptors.star_graph_adjacency(nh) if m in ("isobutane", "neopentane") else descriptors.path_graph_adjacency(nh)

X_true3 = np.array([
    [
        (constants.MOLECULES_DB[m]["nC"] + constants.MOLECULES_DB[m]["nO"]) ** (2.0 / 3.0),
        float(constants.MOLECULES_DB[m]["nO"]),
        descriptors.graph_topological_descriptors(_heavy_adj(m))["randic_index"] / (constants.MOLECULES_DB[m]["nC"] + constants.MOLECULES_DB[m]["nO"]),
    ]
    for m in names
], dtype=float)
Tb_16 = np.array([constants.MOLECULES_DB[m]["Tb"] for m in names])

rng_q = np.random.default_rng(1500)
X_cand8 = np.column_stack([X_true3, rng_q.normal(0.0, 1.0, size=(len(names), 5))])
X_cand8_std = descriptors.StandardScaler().fit_transform(X_cand8)
X_des8 = np.column_stack([np.ones(len(names)), X_cand8_std])

w_ols8 = linear_physics.ridge_regression(X_des8, Tb_16, lam=0.0)
w_lasso8 = linear_physics.lasso_coordinate_descent(X_des8, Tb_16, alpha=3.5, max_iter=1000, tol=1e-10)

feat_labels = ["Intercept", "N_heavy^(2/3) [TRUE]", "n_O H-bond    [TRUE]", "chi/N_heavy   [TRUE]",
               "Noise_1      [FALSE]", "Noise_2      [FALSE]", "Noise_3      [FALSE]", "Noise_4      [FALSE]", "Noise_5      [FALSE]"]
print(f"{'Candidate Feature':22s} | {'OLS Weight [K]':>15s} | {'Lasso Weight (alpha=3.5)':>25s}")
print("-" * 70)
for lbl, wo, wl in zip(feat_labels, w_ols8, w_lasso8):
    print(f"{lbl:22s} | {wo:15.3f} | {wl:25.3f}")

assert np.all(np.abs(w_lasso8[1:4]) > 5.0)   # All 3 true physical descriptors retained
assert np.all(w_lasso8[4:] == 0.0)           # All 5 spurious noise descriptors zeroed out exactly''',
        "post3_sec4_md": r'''**What Demonstration 3 shows.** Least squares gives each of the five columns of random numbers a weight between $2.0$ and $5.4\ \mathrm{K}$. The lasso with $\alpha = 3.5\ \mathrm{K}$ sets all five to zero and keeps the three descriptors: the size $N_{\mathrm{heavy}}^{2/3}$ ($75.6\ \mathrm{K}$ per standard deviation), the hydroxyl count $n_{\mathrm{O}}$ ($43.0\ \mathrm{K}$) and the branching $\chi/N_{\mathrm{heavy}}$ ($9.6\ \mathrm{K}$). The weights it keeps are smaller than those of least squares, the last one by half: the lasso shrinks as well as selects.

---

## 4. What if: sensitivity to the parameters

Let us trace the **Lasso Sparsity Path** on our 8-feature QSPR matrix by sweeping the $L_1$ threshold penalty $\alpha \in \{0.0, 0.5, 1.5, 3.5, 10.0, 25.0, 60.0\}\ \mathrm{K}$ and recording which descriptors remain active ($\|w_{1:}\|_0 = \sum_{j=1}^8 \mathbb{I}(w_j \neq 0)$) and how the training RMSE evolves.''',
        "demo4_code": r'''heading("Demonstration 4: Lasso Sparsity Path Sweep Across Penalty alpha = 0 .. 60 K")
alphas_sweep = [0.0, 0.5, 1.5, 3.5, 10.0, 25.0, 60.0]
print(f"{'alpha [K]':>9s} | {'Active ||w||_0':>14s} | {'True Active':>11s} | {'Noise Active':>12s} | {'RMSE [K]':>10s} | {'Active Physical Features'}")
print("-" * 98)
for a_val in alphas_sweep:
    w_a = linear_physics.lasso_coordinate_descent(X_des8, Tb_16, alpha=a_val, max_iter=1000, tol=1e-10) if a_val > 0 else w_ols8
    true_act = int(np.sum(w_a[1:4] != 0.0))
    noise_act = int(np.sum(w_a[4:] != 0.0))
    tot_act = true_act + noise_act
    rmse_a = float(np.sqrt(np.mean((Tb_16 - X_des8 @ w_a) ** 2)))
    act_names = [n_s for n_s, w_s in zip(["N^(2/3)", "nO", "chi/N"], w_a[1:4]) if w_s != 0.0]
    print(f"{a_val:9.1f} | {tot_act:14d} | {true_act:11d}/3 | {noise_act:12d}/5 | {rmse_a:10.2f} | {act_names}")

w_a35 = linear_physics.lasso_coordinate_descent(X_des8, Tb_16, alpha=3.5, max_iter=1000, tol=1e-10)
assert int(np.sum(w_a35[1:4] != 0.0)) == 3 and int(np.sum(w_a35[4:] != 0.0)) == 0''',
        "post4_inside_md": r'''**What Demonstration 4 shows.** As the penalty $\alpha$ increases:
- between $0$ and $3.5\ \mathrm{K}$ the five noise features are removed one after another;
- at $\alpha = 3.5\ \mathrm{K}$ no noise feature is left and all three descriptors are kept; the error of the fit is $13.3\ \mathrm{K}$, against $10.1\ \mathrm{K}$ for least squares with all eight features, which is the price of the shrinkage;
- the three descriptors are still kept at $\alpha = 25\ \mathrm{K}$, with an error of $44\ \mathrm{K}$, and at $\alpha = 60\ \mathrm{K}$ only the size feature is left.

A common remedy for the shrinkage is to use the lasso only to select the features and then to refit the selected ones by least squares.

---

## Inside the algorithm

Below we inspect `linear_physics.soft_threshold`, `linear_physics.lasso_coordinate_descent`, and `linear_physics.elastic_net_coordinate_descent`, and verify that at convergence, the Lasso weights satisfy the **exact KKT subdifferential optimality conditions**:
- For every active feature ($w_j \neq 0$): $\frac{1}{N}\mathbf{x}_j^\top(\mathbf{y} - \mathbf{X}\mathbf{w}) = \alpha\,\mathrm{sign}(w_j)$,
- For every zeroed feature ($w_j = 0$): $\left|\frac{1}{N}\mathbf{x}_j^\top(\mathbf{y} - \mathbf{X}\mathbf{w})\right| \le \alpha$.''',
        "inside_code": r'''heading("Inside the Algorithm: Lasso & Elastic Net Subgradient KKT Optimality Verification")
print(show_source(linear_physics.lasso_coordinate_descent))

r_lasso = Tb_16 - X_des8 @ w_lasso8
corr_vec = (X_des8.T @ r_lasso) / len(Tb_16)  # (1/N) X^T (y - X w)
alpha_test = 3.5

print(f"Intercept gradient (1/N) 1^T r = {corr_vec[0]:.2e} (exact 0)")
print("Active features  |(1/N) x_j^T r| vs alpha = 3.5:", np.round(np.abs(corr_vec[1:4]), 6))
print("Zeroed features  |(1/N) x_j^T r| <= alpha = 3.5:", np.round(np.abs(corr_vec[4:]), 4))

assert np.isclose(corr_vec[0], 0.0, atol=1e-9)
assert np.allclose(corr_vec[1:4], alpha_test * np.sign(w_lasso8[1:4]), atol=1e-7)
assert np.all(np.abs(corr_vec[4:]) <= alpha_test + 1e-7)''',
        "exercises_md": r'''## Exercises

1. **Conceptual & Analytical Verification (Equivalence of Elastic Net at `l1_ratio=1.0` and Pure Lasso):** Verify that `linear_physics.elastic_net_coordinate_descent` with `l1_ratio=1.0` matches `linear_physics.lasso_coordinate_descent` to machine precision ($< 10^{-11}$) on a 6-feature orthogonal design matrix, and that `l1_ratio=0.0` matches $L_2$ Ridge regression (`linear_physics.ridge_regression` with `lam = N * alpha`).
2. **Diagnostic Failure-Mode Audit (Negative Penalty Guards & Why Unstandardized Lasso Drops Valid Physical Variables):** Verify that passing `alpha < 0` or `l1_ratio` outside `[0, 1]` raises a `ValueError`, and demonstrate that running Lasso on *unstandardized* features where column 1 is expressed in Pascals ($\sim 10^6$, so partial correlation $\rho_1$ and norm $\|\mathbf{x}_1\|_2^2/N$ are huge) versus column 2 in dimensionless units ($\sim 0.1$) distorts the $L_1$ threshold selection unless features are standardized first.
3. **Implement It Yourself (`lasso_alpha_max_and_regularization_path`):** From the KKT condition $\left|\frac{1}{N}\mathbf{x}_j^\top(\mathbf{y} - \bar{y}\mathbf{1})\right| \le \alpha$ for all $j \ge 1$, the smallest penalty $\alpha_{\max}$ that drives **every non-intercept slope to exact zero** ($w_1 = \dots = w_{d-1} = 0$) is:
   $$\alpha_{\max} = \max_{j \in \{1,\dots,d-1\}} \frac{1}{N}\left|\mathbf{x}_j^\top(\mathbf{y} - \bar{y}\mathbf{1}_N)\right|$$
   Implement `compute_lasso_alpha_max(X, y)` and verify numerically via `linear_physics.lasso_coordinate_descent` on `(X_des8, Tb_16)` that all slopes are identically zero at $\alpha = 1.001\,\alpha_{\max}$ and at least one slope is non-zero at $\alpha = 0.99\,\alpha_{\max}$.''',
        "check_code": r'''heading("A first check for the exercises of Lecture 15")
X_orth6 = np.eye(6) * np.sqrt(6.0)
y_orth6 = np.array([5.0, 2.0, -1.2, 0.04, -0.08, 0.9]) * np.sqrt(6.0)
w_l = linear_physics.lasso_coordinate_descent(X_orth6, y_orth6, alpha=0.10, tol=1e-12)
w_e = linear_physics.elastic_net_coordinate_descent(X_orth6, y_orth6, alpha=0.10, l1_ratio=1.0, tol=1e-12)
print("Lasso vs ElasticNet(l1_ratio=1) max diff:", float(np.max(np.abs(w_l - w_e))))
assert np.allclose(w_l, w_e, atol=1e-11)
print("The check passed. Worked solutions to Exercises 1 to 3 are in the solutions notebook of this lecture.")''',
        "ex1_problem": r'''Verify that `linear_physics.elastic_net_coordinate_descent` with `l1_ratio=1.0` matches `linear_physics.lasso_coordinate_descent` to $< 10^{-11}$, and with `l1_ratio=0.0` matches `linear_physics.ridge_regression(X, y, lam=N*alpha)`.''',
        "ex1_code": r'''heading("Exercise 1: Boundary Limits of Elastic Net (l1_ratio=1 -> Lasso, l1_ratio=0 -> Ridge)")
X_orth6 = np.eye(6) * np.sqrt(6.0)
y_orth6 = np.array([5.0, 2.0, -1.2, 0.04, -0.08, 0.9]) * np.sqrt(6.0)
alpha_v = 0.10

w_l = linear_physics.lasso_coordinate_descent(X_orth6, y_orth6, alpha=alpha_v, tol=1e-12)
w_e1 = linear_physics.elastic_net_coordinate_descent(X_orth6, y_orth6, alpha=alpha_v, l1_ratio=1.0, tol=1e-12)
w_e0 = linear_physics.elastic_net_coordinate_descent(X_orth6, y_orth6, alpha=alpha_v, l1_ratio=0.0, max_iter=1000, tol=1e-12)
w_rg = linear_physics.ridge_regression(X_orth6, y_orth6, lam=len(y_orth6) * alpha_v)

print("Max diff |ElasticNet(l1=1.0) - Lasso|:", float(np.max(np.abs(w_e1 - w_l))))
print("Max diff |ElasticNet(l1=0.0) - Ridge|:", float(np.max(np.abs(w_e0 - w_rg))))
assert np.allclose(w_e1, w_l, atol=1e-11)
assert np.allclose(w_e0, w_rg, atol=1e-10)''',
        "ex1_explain": r'''**Discussion.** Because the Elastic Net objective minimizes $\frac{1}{2N}\|\mathbf{X}\mathbf{w}-\mathbf{y}\|_2^2 + \alpha\rho\|\mathbf{w}_{1:}\|_1 + \frac{\alpha(1-\rho)}{2}\|\mathbf{w}_{1:}\|_2^2$, setting $\rho = 1$ recovers the exact Lasso objective, while setting $\rho = 0$ and multiplying through by $N$ recovers the exact Ridge objective $\frac{1}{2}\|\mathbf{X}\mathbf{w}-\mathbf{y}\|_2^2 + \frac{N\alpha}{2}\|\mathbf{w}_{1:}\|_2^2$.''',
        "ex2_problem": r'''Verify that invalid inputs (`gamma < 0` in `soft_threshold`, `alpha < 0` in `lasso_coordinate_descent`, or `l1_ratio = 1.5` in `elastic_net_coordinate_descent`) raise `ValueError`.''',
        "ex2_code": r'''heading("Exercise 2: Input Validation Guards on soft_threshold, Lasso, and Elastic Net")
for fn, args in [
    (linear_physics.soft_threshold, (0.5, -0.1)),
    (linear_physics.lasso_coordinate_descent, (X_orth6, y_orth6, -0.1)),
    (linear_physics.elastic_net_coordinate_descent, (X_orth6, y_orth6, -0.1, 0.5)),
    (linear_physics.elastic_net_coordinate_descent, (X_orth6, y_orth6, 0.1, 1.5)),
]:
    caught = False
    try:
        fn(*args)
    except ValueError:
        caught = True
    assert caught
print("All 4 invalid hyperparameter combinations properly rejected with ValueError.")''',
        "ex2_explain": r'''**Discussion.** A negative threshold $\gamma < 0$ or penalty $\alpha < 0$ makes the $L_1 / L_2$ penalty non-convex and unbounded below, while `l1_ratio` $\rho \notin [0, 1]$ violates the convex combination between $L_1$ and $L_2$ norms.''',
        "ex3_problem": r'''Implement `compute_lasso_alpha_max(X, y)` computing the analytical threshold $\alpha_{\max} = \max_{j \ge 1} \frac{1}{N}|\mathbf{x}_j^\top(\mathbf{y} - \bar{y}\mathbf{1})|$ above which all Lasso slopes vanish, and verify on `(X_des8, Tb_16)` that `w[1:] == 0` at $\alpha = 1.001\,\alpha_{\max}$ and `w[1:] != 0` at $\alpha = 0.99\,\alpha_{\max}$.''',
        "ex3_code": r'''heading("Exercise 3: Implement It Yourself — Exact Analytical Null-Model Threshold alpha_max")
def compute_lasso_alpha_max(X: np.ndarray, y: np.ndarray) -> float:
    """Compute the exact smallest L1 penalty alpha_max for which all non-intercept Lasso weights equal zero."""
    X_mat = np.asarray(X, dtype=float)
    y_vec = np.asarray(y, dtype=float).ravel()
    r_null = y_vec - np.mean(y_vec)
    return float(np.max(np.abs(X_mat[:, 1:].T @ r_null)) / len(y_vec))

names = list(constants.MOLECULES_DB.keys())
X_3 = np.array([[(constants.MOLECULES_DB[m]["nC"] + constants.MOLECULES_DB[m]["nO"]) ** (2.0/3.0), float(constants.MOLECULES_DB[m]["nO"])] for m in names])
X_d = np.column_stack([np.ones(len(names)), descriptors.StandardScaler().fit_transform(X_3)])
Tb_v = np.array([constants.MOLECULES_DB[m]["Tb"] for m in names])

a_max = compute_lasso_alpha_max(X_d, Tb_v)
w_above = linear_physics.lasso_coordinate_descent(X_d, Tb_v, alpha=1.001 * a_max, tol=1e-12)
w_below = linear_physics.lasso_coordinate_descent(X_d, Tb_v, alpha=0.990 * a_max, tol=1e-12)

print(f"Analytical alpha_max = {a_max:.4f} K")
print(f"Slopes at 1.001 * alpha_max: {w_above[1:]} (All zero)")
print(f"Slopes at 0.990 * alpha_max: {np.round(w_below[1:], 4)} (First feature enters)")
assert np.all(w_above[1:] == 0.0) and np.any(w_below[1:] != 0.0)''',
        "ex3_takeaway": r'''**Discussion.** Every professional Lasso path solver (such as `glmnet` and `scikit-learn`) starts its logarithmic penalty grid at $\alpha_{\max} = \frac{1}{N}\|\mathbf{X}_{:,1:}^\top(\mathbf{y}-\bar{y}\mathbf{1})\|_\infty$, where the solution enters from the trivial mean model $\hat{y} = \bar{y}$.''',
    },
    {
        "num": r'''16''',
        "slug": r'''16_linear_classification_for_phase_and_safety_regimes''',
        "title": r'''16. Logistic regression for phases and safety limits''',
        "hook": r'''Not every prediction in chemical and materials engineering is a number on a continuous scale. Often the question has two answers, $y \in \{0, 1\}$: is a compound a liquid or a gas at storage conditions, is a mixture inside the flammable range, does an alloy form a single solid solution or a brittle second phase. For such questions we also want a probability $p_i = P(y_i = 1 \mid \mathbf{x}_i)$ between 0 and 1, which a least-squares fit to the labels does not give: its output can fall below 0 or rise above 1. This lecture covers the logistic function (`linear_physics.sigmoid`), logistic regression solved by Newton's method, also called iteratively reweighted least squares (`linear_physics.logistic_regression_newton`), and the linear decision boundary that it produces.''',
        "objectives": [
            r'''Verify exact analytical properties of the logistic sigmoid $\sigma(z) = 1 / (1 + e^{-z})$ (`linear_physics.sigmoid`): reflection symmetry $\sigma(-z) = 1 - \sigma(z)$, derivative $\sigma'(z) = \sigma(z)(1-\sigma(z))$, and overflow clip stability.''',
            r'''Formulate $L_2$-regularized binary cross-entropy loss and derive the Newton–Raphson / IRLS Hessian update (`linear_physics.logistic_regression_newton`).''',
            r'''Classify all 16 species in `constants.MOLECULES_DB` into ambient liquids ($T_b \ge 298.15\ \mathrm{K}$) vs. gases ($T_b < 298.15\ \mathrm{K}$) with $100\%$ accuracy—including resolving the $\mathrm{C_5H_{12}}$ isomers *n*-pentane (liquid) vs. neopentane (gas).''',
            r'''Extract the linear decision boundary hyperplane $\mathbf{w}^\top\mathbf{x} = 0$ ($p = 0.5$) and probabilistic safety margins ($p = 0.05, 0.95$) for exothermic reactor thermal runaway.''',
        ],
        "sec1_md": r'''## 1. Principles and governing equations

To model the conditional probability $p(\mathbf{x}) = P(y = 1 \mid \mathbf{x}) \in (0, 1)$ of a binary thermodynamic phase or safety regime $y \in \{0, 1\}$, **Logistic Regression** maps the linear log-odds (logit) score $z = \mathbf{w}^\top\mathbf{x} = \ln\!\big(\frac{p}{1-p}\big)$ through the **logistic sigmoid function** (`linear_physics.sigmoid`):

$$\sigma(z) = \frac{1}{1 + e^{-z}} \in (0, 1), \qquad \sigma(-z) = 1 - \sigma(z), \qquad \frac{d\sigma}{dz} = \sigma(z)\left(1 - \sigma(z)\right) > 0 \tag{1.1}$$

### 1.1 $L_2$-Regularized Cross-Entropy Loss & Newton–Raphson (IRLS) Optimization
Given $N$ labeled states $\{(\mathbf{x}_i, y_i)\}_{i=1}^N$ with $y_i \in \{0, 1\}$ and $p_i = \sigma(\mathbf{w}^\top\mathbf{x}_i)$, maximizing the $L_2$-penalized Bernoulli log-likelihood is equivalent to minimizing the strictly convex **penalized binary cross-entropy** (`linear_physics.logistic_regression_newton`):

$$\mathcal{L}(\mathbf{w}) = -\sum_{i=1}^N \left[y_i \ln p_i + (1 - y_i)\ln(1 - p_i)\right] + \frac{\lambda}{2}\sum_{j=1}^{d-1} w_j^2 \tag{1.2}$$

Differentiating twice with respect to $\mathbf{w}$ yields the exact gradient $\mathbf{g}(\mathbf{w})$ and strictly positive-definite Hessian $\mathbf{H}(\mathbf{w})$:

$$\mathbf{g}(\mathbf{w}) = \nabla\mathcal{L}(\mathbf{w}) = \mathbf{X}^\top(\mathbf{p} - \mathbf{y}) + \lambda\mathbf{I}_{\mathrm{reg}}\mathbf{w}, \qquad \mathbf{H}(\mathbf{w}) = \nabla^2\mathcal{L}(\mathbf{w}) = \mathbf{X}^\top\mathbf{R}\mathbf{X} + \lambda\mathbf{I}_{\mathrm{reg}} \tag{1.3}$$

where $\mathbf{R} = \mathrm{diag}\!\left(p_1(1-p_1), \dots, p_N(1-p_N)\right)$ is the diagonal Bernoulli variance weight matrix. Each Newton–Raphson step solves $\mathbf{H}(\mathbf{w}^{(t)})\,\Delta\mathbf{w}^{(t)} = \mathbf{g}(\mathbf{w}^{(t)})$ (**Iteratively Reweighted Least Squares, IRLS**) and achieves quadratic convergence.

### 1.2 Linear Decision Hyperplane & Constant-Probability Contours
The contour where $P(y = 1 \mid \mathbf{x}) = p_c \in (0, 1)$ is the affine hyperplane:

$$\mathbf{w}^\top\mathbf{x} = \ln\!\left(\frac{p_c}{1 - p_c}\right) \implies \text{50\% Decision Boundary } (p_c = 0.5):\;\; w_0 + w_1 x_1 + \dots + w_{d-1}x_{d-1} = 0 \tag{1.4}$$''',
        "demo1_code": r'''heading("Demonstration 1: Sigmoid Reflection Symmetry, Derivative Identity & Overflow Stability")
z_vals = np.array([-1000.0, -4.0, -2.0, -1.0, 0.0, 1.0, 2.0, 4.0, 1000.0])
sig_vals = linear_physics.sigmoid(z_vals)
sig_neg = linear_physics.sigmoid(-z_vals)

eps_fd = 1e-6
z_inner = z_vals[1:-1]
dsig_analytic = linear_physics.sigmoid(z_inner) * (1.0 - linear_physics.sigmoid(z_inner))
dsig_fd = (linear_physics.sigmoid(z_inner + eps_fd) - linear_physics.sigmoid(z_inner - eps_fd)) / (2.0 * eps_fd)

print(f"{'Logit z':>10s} | {'sigma(z)':>14s} | {'sigma(-z)':>14s} | {'sigma(z)+sigma(-z)':>20s}")
print("-" * 68)
for zv, sv, sn in zip(z_vals, sig_vals, sig_neg):
    print(f"{zv:10.1f} | {sv:14.8f} | {sn:14.8f} | {sv + sn:20.16f}")

print(f"\nMax derivative discrepancy |sigma(1-sigma) - central_FD| = {np.max(np.abs(dsig_analytic - dsig_fd)):.2e}")
assert np.all(np.isfinite(sig_vals))
assert np.allclose(sig_vals + sig_neg, 1.0, rtol=1e-15, atol=1e-15)
assert np.allclose(dsig_analytic, dsig_fd, atol=1e-10)''',
        "post1_sec2_md": r'''**What Demonstration 1 shows.** `linear_physics.sigmoid` limits its argument to $[-500, 500]$, so $z = \pm 1000$ returns 0 and 1 without an overflow in the exponential. The symmetry $\sigma(z) + \sigma(-z) = 1$ holds to rounding error over the whole range, and the derivative $\sigma'(z) = \sigma(z)\,(1 - \sigma(z))$ agrees with a central difference to $6\times 10^{-11}$.

---

## 2. Numerical walkthrough

Let us trace the **quadratic convergence of Newton–Raphson (IRLS)** step-by-step on a 16-species phase classification problem: the table lists the loss, the gradient norm $\|\nabla\mathcal{L}(\mathbf{w}^{(t)})\|_\infty$ and the size of the step at every iteration, so that the slow first phase and the fast final phase can be told apart.''',
        "demo2_code": r'''heading("Demonstration 2: Step-by-Step Newton-IRLS Quadratic Convergence Trace")
def _heavy_adj(m_name: str) -> np.ndarray:
    d = constants.MOLECULES_DB[m_name]
    n_h = d["nC"] + d["nO"]
    return descriptors.star_graph_adjacency(n_h) if m_name in ("isobutane", "neopentane") else descriptors.path_graph_adjacency(n_h)

names = list(constants.MOLECULES_DB.keys())
X_phase = np.array([
    [1.0, descriptors.graph_topological_descriptors(_heavy_adj(m))["randic_index"], float(constants.MOLECULES_DB[m]["nO"])]
    for m in names
])
y_liquid = np.array([1 if constants.MOLECULES_DB[m]["Tb"] >= 298.15 else 0 for m in names], dtype=float)

w_it = np.zeros(3, dtype=float)
lam_it = 1e-3
reg_it = np.diag([0.0, lam_it, lam_it])
print(f"{'Iter t':>6s} | {'Penalized Loss L(w)':>20s} | {'||grad L(w)||_inf':>18s} | {'Newton Step ||dw||_inf':>22s}")
print("-" * 76)
for t_step in range(15):
    p_it = np.asarray(linear_physics.sigmoid(X_phase @ w_it), dtype=float)
    loss_it = float(-np.sum(y_liquid * np.log(np.clip(p_it, 1e-15, 1.0)) + (1.0 - y_liquid) * np.log(np.clip(1.0 - p_it, 1e-15, 1.0))) + 0.5 * lam_it * np.sum(w_it[1:] ** 2))
    grad_it = X_phase.T @ (p_it - y_liquid) + reg_it @ w_it
    R_diag = np.maximum(p_it * (1.0 - p_it), 1e-8)
    H_it = (X_phase.T * R_diag) @ X_phase + reg_it
    step_it = np.linalg.solve(H_it, grad_it)
    w_it -= step_it
    print(f"{t_step:6d} | {loss_it:20.8f} | {np.max(np.abs(grad_it)):18.3e} | {np.max(np.abs(step_it)):22.3e}")
    if np.max(np.abs(step_it)) < 1e-10:
        break

clf = linear_physics.logistic_regression_newton(X_phase, y_liquid, lam=1e-3)
assert np.allclose(w_it, clf["w"], atol=1e-7)''',
        "post2_sec3_md": r'''**What Demonstration 2 shows.** Newton's method divides the gradient by the local curvature, $\mathbf{H} = \mathbf{X}^\top\mathbf{R}\mathbf{X} + \lambda\mathbf{I}_{\mathrm{reg}}$, and needs no step size. The trace has two parts. For the first seven iterations the loss falls steadily but the steps stay large: the two classes can be separated by a line, so the weights must grow until the small penalty stops them. Once the iterate is close to the minimum, the gradient falls from $6\times 10^{-3}$ to $3\times 10^{-4}$ to $4\times 10^{-7}$ and then to rounding error in successive iterations (Figure 16.1b); this squaring of the error at each step is the quadratic convergence of Newton's method.

---

## 3. Worked case study

Let us inspect the physical predictions of our 2-feature phase classifier (`X_phase = [1, Randic_chi, n_O]`) across all 16 species in `constants.MOLECULES_DB` at standard ambient temperature $T_{\mathrm{STD}} = 298.15\ \mathrm{K}$ ($1\ \mathrm{atm}$), and compare it against a 1-feature molecular-weight classifier `[1, Mw]`:
- Why is a molecular-weight-only classifier **fundamentally incapable** of achieving $100\%$ accuracy on `MOLECULES_DB`? Because *n*-pentane ($T_b = 309.22\ \mathrm{K}$, **Liquid**) and neopentane ($T_b = 282.65\ \mathrm{K}$, **Gas**) have the **exact same molecular weight** ($M_w = 72.150\ \mathrm{g/mol}$), and methanol ($M_w = 32.042\ \mathrm{g/mol}$, **Liquid**) is lighter than propane ($M_w = 44.097\ \mathrm{g/mol}$, **Gas**).''',
        "demo3_code": r'''heading("Demonstration 3: 16-Species Ambient Phase Classifier — Topological + H-Bond vs Mw-Only")
X_mw_clf = np.column_stack([np.ones(len(names)), [constants.MOLECULES_DB[m]["Mw"] for m in names]])
clf_mw = linear_physics.logistic_regression_newton(X_mw_clf, y_liquid, lam=1e-3)

print(f"Mw-Only Classifier Accuracy:          {clf_mw['accuracy']*100:5.1f}% (wrong for neopentane, n-butane, isobutane, methanol and ethanol)")
print(f"Topological [chi, nO] Classifier Acc: {clf['accuracy']*100:5.1f}% | Weights [w0, w_chi, w_nO] = {np.round(clf['w'], 3)}\n")

print(f"{'Species':12s} | {'Mw':>7s} | {'chi':>6s} | {'nO':>2s} | {'Tb [K]':>7s} | {'True Phase':10s} | {'P(Liquid) [chi,nO]':>18s} | {'P(Liquid) [Mw]':>15s}")
print("-" * 96)
for i, m in enumerate(names):
    d = constants.MOLECULES_DB[m]
    p_str = "LIQUID (1)" if y_liquid[i] == 1 else "GAS    (0)"
    print(f"{m:12s} | {d['Mw']:7.3f} | {X_phase[i,1]:6.4f} | {int(X_phase[i,2]):2d} | {d['Tb']:7.2f} | {p_str:10s} | {clf['probabilities'][i]:18.4f} | {clf_mw['probabilities'][i]:15.4f}")

assert clf["accuracy"] == 1.0 and clf_mw["accuracy"] < 0.85''',
        "post3_sec4_md": r'''**What Demonstration 3 shows.** Look at *n*-pentane, neopentane and methanol in the table.
1. For the hydrocarbons ($n_{\mathrm{O}} = 0$) the decision boundary $w_0 + w_\chi \chi = 0$ lies at $\chi^* = -w_0/w_\chi = 2.21$: *n*-pentane ($\chi = 2.4142$) is classified as a liquid ($P = 0.930$) and its branched isomer neopentane ($\chi = 2.0000$) as a gas ($P = 0.065$).
2. For the alcohols ($n_{\mathrm{O}} = 1$) the weight of the hydroxyl group, $w_{n_{\mathrm{O}}} = 19.3$, moves the log-odds above zero even for methanol ($\chi = 1$, $P = 0.981$).

All 16 species are classified correctly, against 11 of 16 with the molecular weight alone. This is the accuracy on the data used for the fit, with three weights and two classes that a line separates exactly; it says that the two descriptors are sufficient for these species, and nothing yet about species outside the set.

---

## 4. What if: sensitivity to the parameters

In chemical reactor safety engineering, an exothermic reaction exhibits **Semenov thermal runaway** ($y = 1$) when heat generation exceeds cooling capability. Suppose runaway occurs when $2.0\,u_T + 1.5\,u_C > 0$, where $u_T = (T - 400)/25$ and $u_C = C_A - 2.0\ [\mathrm{mol/L}]$. Let us fit the logistic classifier on 120 operating points and extract the **conservative $5\%$ ($p_c = 0.05$) safety alarm boundary**, the **$50\%$ ($p_c = 0.50$) nominal decision boundary**, and the **$95\%$ ($p_c = 0.95$) critical runaway boundary**.''',
        "demo4_code": r'''heading("Demonstration 4: Reactor Thermal-Runaway Decision Hyperplane & Probabilistic Safety Margins")
rng_r = np.random.default_rng(1616)
u_T = rng_r.uniform(-2.0, 2.0, size=120)
u_C = rng_r.uniform(-2.0, 2.0, size=120)
y_runaway = (2.0 * u_T + 1.5 * u_C > 0.0).astype(int)
X_run = np.column_stack([np.ones(120), u_T, u_C])

res_run = linear_physics.logistic_regression_newton(X_run, y_runaway, lam=1e-3)
w_r = res_run["w"]
ratio_learned = float(w_r[1] / w_r[2])
print(f"Classifier Accuracy = {res_run['accuracy']*100:.2f}% | Learned slope ratio w_T/w_C = {ratio_learned:.4f} (True 2.0/1.5 = {2.0/1.5:.4f})\n")

# At fixed feed concentration C_A = 2.0 mol/L (u_C = 0), compute the threshold temperature T for P(runaway) = p_c:
print(f"{'Safety Threshold Contour P(Runaway) = p_c':42s} | {'Logit ln(p/(1-p))':>17s} | {'Critical Temp T* [K] (at C_A=2.0 M)':>35s}")
print("-" * 100)
T_thresholds = []
for lbl, p_c in [("Conservative Alarm Boundary (p = 0.05)", 0.05),
                 ("Early Warning Boundary      (p = 0.20)", 0.20),
                 ("Nominal Decision Hyperplane (p = 0.50)", 0.50),
                 ("High-Risk Runaway Zone      (p = 0.95)", 0.95)]:
    logit_c = float(np.log(p_c / (1.0 - p_c)))
    u_T_star = (logit_c - w_r[0]) / w_r[1]
    T_star = 400.0 + 25.0 * u_T_star
    T_thresholds.append(T_star)
    print(f"{lbl:42s} | {logit_c:+17.4f} | {T_star:35.2f} K")

assert res_run["accuracy"] >= 0.98
assert abs(ratio_learned - (2.0 / 1.5)) / (2.0 / 1.5) < 0.08
assert np.all(np.diff(T_thresholds) > 0.0)''',
        "post4_inside_md": r'''**What Demonstration 4 shows.** The fitted boundary reproduces the rule that generated the data (all 120 points classified correctly; ratio of the two weights $1.30$, against $1.33$). At the feed concentration of the table, the fitted probability of runaway is $5\ \%$ at $397.7\ \mathrm{K}$ and $50\ \%$ at $399.9\ \mathrm{K}$, a band of $2.2\ \mathrm{K}$. This band must be read with care. The synthetic data contain no noise and the two classes do not overlap, so the data alone would put all the probability change on one line; the width of the band is set by the penalty $\lambda = 10^{-3}$ and would change with it. A probability that can serve as a safety margin needs data in which safe and unsafe outcomes overlap, and a check of the fitted probabilities against observed frequencies.

---

## Inside the algorithm

Below we inspect `linear_physics.sigmoid` and `linear_physics.logistic_regression_newton`, and verify that at convergence on `(X_phase, y_liquid)`, the penalized cross-entropy gradient vanishes ($\|\mathbf{X}^\top(\mathbf{p} - \mathbf{y}) + \lambda\mathbf{I}_{\mathrm{reg}}\mathbf{w}\|_\infty < 10^{-10}$).''',
        "inside_code": r'''heading("Inside the Algorithm: linear_physics.logistic_regression_newton")
print(show_source(linear_physics.logistic_regression_newton))

p_conv = clf["probabilities"]
w_conv = clf["w"]
reg_c = np.diag([0.0, 1e-3, 1e-3])
grad_conv = X_phase.T @ (p_conv - y_liquid) + reg_c @ w_conv
print("Converged weights w:", np.round(w_conv, 6))
print("Converged stationarity residual ||X^T(p - y) + lam*I_reg*w||_inf =", float(np.max(np.abs(grad_conv))))
assert np.max(np.abs(grad_conv)) < 1e-9''',
        "exercises_md": r'''## Exercises

1. **Conceptual & Analytical Verification (Recovering the Reactor Runaway Decision Hyperplane Slope Ratio $w_1/w_2$):** Train `linear_physics.logistic_regression_newton` on 120 synthetic reactor operating points $(u_T, u_C)$ where thermal runaway ($y = 1$) occurs whenever $2.0\,u_T + 1.5\,u_C > 0$, and verify that the classification accuracy is $\ge 98\%$ and the learned hyperplane normal ratio $w_1 / w_2$ matches the true slope ratio $2.0 / 1.5 = 4/3$ within $8\%$.
2. **Diagnostic Failure-Mode Audit (Why Linear Regression Fails as a Probability Classifier Under Extreme Safe Operating Points):** Add 20 ultra-cooled safe reactor states at $u_T = -8.0$ ($y = 0$) to a 1-D phase dataset and compare `linear_physics.ridge_regression` (Linear Probability Model) against `linear_physics.logistic_regression_newton`: show that OLS outputs unphysical negative probabilities ($\hat{y} < -0.5$) and gets pulled away from the true boundary $u_T = 0$, whereas logistic regression keeps $p \in (0, 1)$ everywhere and preserves the boundary near $u_T = 0$.
3. **Implement It Yourself (`binary_classification_confusion_and_brier`):** Implement a function `binary_classification_metrics(y_true, probs, threshold=0.5)` that returns the confusion matrix counts (`tp`, `fp`, `tn`, `fn`), `precision`, `recall`, `f1_score`, and the proper probabilistic calibration **Brier score** $\mathrm{BS} = \frac{1}{N}\sum_{i=1}^N (p_i - y_i)^2$, and verify it on the 16-species ambient phase classifier (`Brier score < 0.002`, `F1 = 1.0`).''',
        "check_code": r'''heading("A first check for the exercises of Lecture 16")
assert res_run["accuracy"] >= 0.98
assert abs(ratio_learned - (2.0 / 1.5)) / (2.0 / 1.5) < 0.08
print(f"Runaway classifier accuracy = {res_run['accuracy']*100:.1f}% | Learned w1/w2 = {ratio_learned:.3f} (True = {2.0/1.5:.3f})")
print("The check passed. Worked solutions to Exercises 1 to 3 are in the solutions notebook of this lecture.")''',
        "ex1_problem": r'''Train `linear_physics.logistic_regression_newton` on 120 synthetic reactor operating points $(u_T, u_C)$ where thermal runaway ($y=1$) occurs whenever $2.0 u_T + 1.5 u_C > 0$, and verify that the learned decision boundary ratio $w_1 / w_2$ matches the true boundary slope ratio $2.0 / 1.5 = 4/3$ within $8\%$.''',
        "ex1_code": r'''heading("Exercise 1: Reactor Thermal-Runaway Decision Hyperplane Slope Recovery")
rng = np.random.default_rng(1616)
u_T = rng.uniform(-2.0, 2.0, size=120)
u_C = rng.uniform(-2.0, 2.0, size=120)
y_runaway = (2.0 * u_T + 1.5 * u_C > 0.0).astype(int)
X_run = np.column_stack([np.ones(120), u_T, u_C])

res_run = linear_physics.logistic_regression_newton(X_run, y_runaway, lam=1e-3)
ratio_learned = float(res_run["w"][1] / res_run["w"][2])
print(f"Runaway classifier accuracy = {res_run['accuracy']*100:.1f}% | Learned w1/w2 = {ratio_learned:.4f} (True = {2.0/1.5:.4f})")
assert res_run["accuracy"] >= 0.98
assert abs(ratio_learned - (2.0 / 1.5)) / (2.0 / 1.5) < 0.08''',
        "ex1_explain": r'''**Discussion.** In logistic regression, the magnitude $\|\mathbf{w}_{1:}\|_2$ determines the steepness of the probability transition zone (regulated by $\lambda = 10^{-3}$), while the unit normal direction $\mathbf{w}_{1:} / \|\mathbf{w}_{1:}\|_2$ aligns with the true geometric normal $[2.0, 1.5]^\top / 2.5$ of the separating line $2.0 u_T + 1.5 u_C = 0$.''',
        "ex2_problem": r'''Compare OLS (`ridge_regression`) against `logistic_regression_newton` on a 1-D binary classification dataset containing 20 extreme safe states at $u_T = -8.0$ ($y = 0$), showing that OLS produces unphysical probabilities $\hat{y} \notin [0, 1]$ and shifts the $0.5$ decision threshold by $> 1.0$ unit.''',
        "ex2_code": r'''heading("Exercise 2: Failure of Linear Least Squares as a Binary Classifier Under Extreme Points")
u_normal = np.linspace(-2.0, 2.0, 40)
u_all = np.concatenate([np.full(20, -8.0), u_normal])
y_all = (u_all > 0.0).astype(float)
X_1d = np.column_stack([np.ones_like(u_all), u_all])

w_ols_clf = linear_physics.ridge_regression(X_1d, y_all, lam=0.0)
y_ols_pred = X_1d @ w_ols_clf
u_thresh_ols = (0.5 - w_ols_clf[0]) / w_ols_clf[1]

res_log_clf = linear_physics.logistic_regression_newton(X_1d, y_all, lam=1e-3)
w_log_clf = res_log_clf["w"]
u_thresh_log = -w_log_clf[0] / w_log_clf[1]

print(f"OLS predicted 'probability' range: [{np.min(y_ols_pred):.3f}, {np.max(y_ols_pred):.3f}] (violates [0, 1] probability axioms)")
print(f"True decision threshold u* = 0.000 | OLS 0.5-threshold = {u_thresh_ols:+.3f} (Accuracy = {np.mean((y_ols_pred >= 0.5) == y_all)*100:.1f}%)")
print(f"Logistic probability range : [{np.min(res_log_clf['probabilities']):.4f}, {np.max(res_log_clf['probabilities']):.4f}] | Logistic 0.5-threshold = {u_thresh_log:+.3f} (Accuracy = {res_log_clf['accuracy']*100:.1f}%)")
assert np.max(y_ols_pred) > 1.0 or np.min(y_ols_pred) < 0.0
assert abs(u_thresh_log) < 0.15 and res_log_clf["accuracy"] == 1.0''',
        "ex2_explain": r'''**Discussion.** Because OLS penalizes $(y_i - \mathbf{w}^\top\mathbf{x}_i)^2$ even when a point is *already deeply on the correct side of the boundary* ($u_T = -8.0, y = 0$), the 20 extreme safe points tilt the least-squares line: its output ranges from $-0.10$ to $0.71$, its $0.5$ threshold moves from $0$ to $u_T = -0.61$, and one point in ten is misclassified. Logistic regression assigns $\sigma(-8 w_1) \approx 0$ with zero gradient pull once a point is well-classified.''',
        "ex3_problem": r'''Implement `binary_classification_metrics(y_true, probs, threshold=0.5)` returning confusion matrix counts (`tp, fp, tn, fn`), `precision`, `recall`, `f1_score`, and `brier_score`, and verify it on the 16-species ambient phase classifier.''',
        "ex3_code": r'''heading("Exercise 3: Implement It Yourself — Confusion Matrix, F1-Score & Brier Calibration Score")
def binary_classification_metrics(y_true: np.ndarray, probs: np.ndarray, threshold: float = 0.5) -> dict:
    """Compute TP, FP, TN, FN, Precision, Recall, F1-score, and probabilistic Brier score."""
    yt = np.asarray(y_true, dtype=int).ravel()
    pr = np.asarray(probs, dtype=float).ravel()
    yp = (pr >= threshold).astype(int)
    tp = int(np.sum((yp == 1) & (yt == 1)))
    fp = int(np.sum((yp == 1) & (yt == 0)))
    tn = int(np.sum((yp == 0) & (yt == 0)))
    fn = int(np.sum((yp == 0) & (yt == 1)))
    prec = tp / max(tp + fp, 1)
    rec = tp / max(tp + fn, 1)
    f1 = 2.0 * prec * rec / max(prec + rec, 1e-15)
    brier = float(np.mean((pr - yt.astype(float)) ** 2))
    return {"tp": tp, "fp": fp, "tn": tn, "fn": fn, "precision": prec, "recall": rec, "f1_score": f1, "brier_score": brier}

def _heavy_adj(m_name: str) -> np.ndarray:
    d = constants.MOLECULES_DB[m_name]
    n_h = d["nC"] + d["nO"]
    return descriptors.star_graph_adjacency(n_h) if m_name in ("isobutane", "neopentane") else descriptors.path_graph_adjacency(n_h)

names = list(constants.MOLECULES_DB.keys())
X_phase = np.array([[1.0, descriptors.graph_topological_descriptors(_heavy_adj(m))["randic_index"], float(constants.MOLECULES_DB[m]["nO"])] for m in names])
y_liquid = np.array([1 if constants.MOLECULES_DB[m]["Tb"] >= 298.15 else 0 for m in names])
clf = linear_physics.logistic_regression_newton(X_phase, y_liquid, lam=1e-3)
m_res = binary_classification_metrics(y_liquid, clf["probabilities"])
print("16-Species Phase Classifier Metrics:", m_res)
assert m_res["tp"] == 10 and m_res["tn"] == 6 and m_res["fp"] == 0 and m_res["fn"] == 0
assert m_res["f1_score"] == 1.0 and m_res["brier_score"] < 0.002''',
        "ex3_takeaway": r'''**Discussion.** Pairing discrete classification metrics (`TP = 10` liquids, `TN = 6` gases, `F1 = 1.0`) with the Brier score ($\mathrm{BS} = 0.0006$) summarizes both the decisions and the probabilities. Both are computed here on the 16 species used for the fit; a statement about calibration needs species that were not.''',
    },
    {
        "num": r'''17''',
        "slug": r'''17_capstone_thermodynamic_property_and_isomer_qspr''',
        "title": r'''17. Capstone: boiling point and critical temperature from the molecular graph''',
        "hook": r'''This capstone puts the methods of Lectures 0 to 16 together in one calculation: a model that predicts the normal boiling point and the critical temperature of a compound from its formula and the graph of its heavy atoms. It uses all 16 compounds of `constants.MOLECULES_DB`: the linear alkanes from $\mathrm{C_1}$ to $\mathrm{C_{10}}$, the branched isobutane and neopentane, and the alcohols from methanol to 1-butanol. The steps are: build features for size, hydroxyl groups and branching from $(n_{\mathrm{C}}, n_{\mathrm{O}})$ and the adjacency matrix $\mathbf{A}$; hold out three species (*n*-octane, isobutane, 1-propanol) and scale the features with the training species only; choose the ridge penalty by generalized cross-validation (`linear_physics.ridge_gcv_score`); test on the held-out species; and pass the predicted critical temperature to the Lee–Kesler correlation for the vapour pressure.''',
        "objectives": [
            r'''Engineer a low-VIF multi-family descriptor matrix combining molecular surface scaling ($N_{\mathrm{heavy}}^{2/3}$), hydrogen-bonding polarity ($n_{\mathrm{O}}$ and $n_{\mathrm{O}} / N_{\mathrm{heavy}}$), and specific Randić branching ($\chi / N_{\mathrm{heavy}}$).''',
            r'''Carry out a leak-free train/test split (`foundations.leak_free_train_test_scale`) holding out one linear alkane (`n-octane`), one branched isomer (`isobutane`), and one polar alcohol (`1-propanol`).''',
            r'''Select optimal regularization hyperparameters $(\lambda_{T_b}^*, \lambda_{T_c}^*)$ automatically via Generalized Cross-Validation (`linear_physics.ridge_gcv_score`) and predict held-out $T_b$ ($\mathrm{MAE} < 6\ \mathrm{K}$) and $T_c$ (all relative errors $< 3\%$).''',
            r'''Couple QSPR-predicted critical properties with `foundations.pitzer_vapor_pressure_reduced` to predict full saturation vapor-pressure curves from molecular graph topology alone.''',
        ],
        "sec1_md": r'''## 1. Principles and governing equations

The capstone combines the four parts of this volume in one pipeline:

$$\underbrace{\mathbf{A}_i \in \{0,1\}^{N_i \times N_i}}_{\text{Heavy-Atom Graph (Ch. 3)}} \xrightarrow{\text{Floyd–Warshall \& Randić}} \underbrace{\mathbf{x}_i = \left[N_i^{2/3},\; n_{\mathrm{O},i},\; \frac{n_{\mathrm{O},i}}{N_i},\; \frac{\chi(G_i)}{N_i}\right]^\top}_{\text{Physics-Scaled Low-VIF Features (Ch. 2 \& 4)}} \xrightarrow{\text{Leak-Free Scale \& GCV Ridge}} \underbrace{\left(\hat{T}_{b,i},\; \hat{T}_{c,i}\right) \xrightarrow{\text{Pitzer}} \hat{P}_i^{\mathrm{sat}}(T)}_{\text{Thermophysical Predictions}} \tag{1.1}$$

Why do these four physically motivated features succeed simultaneously across linear alkanes, branched isomers, and polar alcohols?
1. **Heavy-Atom Surface Area $x_{i,1} = N_{\mathrm{heavy}}^{2/3} = (n_{\mathrm{C}} + n_{\mathrm{O}})^{2/3}$:** Captures London dispersion cohesion across homologous chain lengths $\mathrm{C_1} \to \mathrm{C_{10}}$ (Lecture 11).
2. **Hydroxyl Hydrogen-Bonding Count $x_{i,2} = n_{\mathrm{O}}$:** Captures the fixed $\sim 20\ \mathrm{kJ/mol}$ intermolecular $\mathrm{O-H\cdots O}$ association enthalpy boost of alcohols (Lecture 8).
3. **Specific Polarity Dilution $x_{i,3} = n_{\mathrm{O}} / N_{\mathrm{heavy}}$:** Captures how the relative boiling-point elevation of an $\mathrm{-OH}$ group dilutes as the hydrophobic alkyl tail grows from methanol ($1/2 = 0.50$) to 1-butanol ($1/5 = 0.20$).
4. **Specific Randić Connectivity $x_{i,4} = \chi(G) / N_{\mathrm{heavy}}$:** Resolves constitutional isomer branching (*n*-butane vs. isobutane; *n*-pentane vs. neopentane) while remaining nearly orthogonal to molecular size (Lecture 13).''',
        "demo1_code": r'''heading("Demonstration 1: Assembling & Auditing the 16-Species Multi-Family QSPR Feature Matrix")
def molecule_heavy_adjacency(name: str) -> np.ndarray:
    d = constants.MOLECULES_DB[name]
    n_heavy = d["nC"] + d["nO"]
    if name in ("isobutane", "neopentane"):
        return descriptors.star_graph_adjacency(n_heavy)
    return descriptors.path_graph_adjacency(n_heavy)

species_list = list(constants.MOLECULES_DB.keys())
X_raw_list, Tb_list, Tc_list, Pc_list = [], [], [], []
for name in species_list:
    d = constants.MOLECULES_DB[name]
    g = descriptors.graph_topological_descriptors(molecule_heavy_adjacency(name))
    n_h = float(g["n_atoms"])
    X_raw_list.append([n_h ** (2.0 / 3.0), float(d["nO"]), float(d["nO"]) / n_h, g["randic_index"] / n_h])
    Tb_list.append(d["Tb"])
    Tc_list.append(d["Tc"])
    Pc_list.append(d["Pc"])

X_cap = np.array(X_raw_list, dtype=float)
Tb_cap = np.array(Tb_list, dtype=float)
Tc_cap = np.array(Tc_list, dtype=float)
Pc_cap = np.array(Pc_list, dtype=float)

vifs_cap = linear_physics.variance_inflation_factors(X_cap)
feat_names_cap = ["N_heavy^(2/3)", "n_O", "n_O / N_heavy", "chi / N_heavy"]
print("Capstone Feature Table Summary & Multicollinearity VIF Audit:")
for fn, vf, c_min, c_max in zip(feat_names_cap, vifs_cap, np.min(X_cap, axis=0), np.max(X_cap, axis=0)):
    print(f"  {fn:16s} | range = [{c_min:6.3f}, {c_max:6.3f}] | VIF = {vf:6.2f}")

assert X_cap.shape == (16, 4) and np.all(vifs_cap < 10.0)''',
        "post1_sec2_md": r'''**What Demonstration 1 shows.** All four features have a variance inflation factor below 10 (the largest is $7.8$). The two hydroxyl features, $n_{\mathrm{O}}$ and $n_{\mathrm{O}}/N_{\mathrm{heavy}}$, are the most correlated pair ($7.1$ and $7.8$); the size and branching features are nearly independent of the rest ($1.8$ and $1.6$).

---

## 2. Numerical walkthrough

Now we partition our 16 molecules into:
- **13 Training Molecules** and
- **3 Diverse Holdout Test Molecules** representing all three structural regimes in `MOLECULES_DB`:
  1. `n-octane` (heavy linear alkane, $T_b = 398.82\ \mathrm{K}, T_c = 568.70\ \mathrm{K}$),
  2. `isobutane` (branched constitutional isomer of *n*-butane, $T_b = 261.40\ \mathrm{K}, T_c = 407.85\ \mathrm{K}$),
  3. `1-propanol` (hydrogen-bonding polar alcohol, $T_b = 370.35\ \mathrm{K}, T_c = 536.78\ \mathrm{K}$).

We standardize strictly on the 13 training species via `foundations.leak_free_train_test_scale` and sweep $\lambda \in [10^{-4}, 10^1]$ via `linear_physics.ridge_gcv_score` to select $\lambda_{T_b}^*$ and $\lambda_{T_c}^*$.''',
        "demo2_code": r'''heading("Demonstration 2: Leak-Free Stratified Holdout Split & GCV Hyperparameter Optimization")
test_names = ["n-octane", "isobutane", "1-propanol"]
te_mask = np.isin(species_list, test_names)
tr_idx, te_idx = np.where(~te_mask)[0], np.where(te_mask)[0]

lf = foundations.leak_free_train_test_scale(X_cap[tr_idx], X_cap[te_idx])
X_tr_des = np.column_stack([np.ones(len(tr_idx)), lf["X_train_scaled"]])
X_te_des = np.column_stack([np.ones(len(te_idx)), lf["X_test_scaled"]])

lams = np.logspace(-4, 1, 20)
gcv_tb = [linear_physics.ridge_gcv_score(X_tr_des, Tb_cap[tr_idx], float(l)) for l in lams]
gcv_tc = [linear_physics.ridge_gcv_score(X_tr_des, Tc_cap[tr_idx], float(l)) for l in lams]

best_idx_tb = int(np.argmin([r["gcv"] for r in gcv_tb]))
best_idx_tc = int(np.argmin([r["gcv"] for r in gcv_tc]))
best_lam_tb = float(lams[best_idx_tb])
best_lam_tc = float(lams[best_idx_tc])

w_tb = linear_physics.ridge_regression(X_tr_des, Tb_cap[tr_idx], lam=best_lam_tb)
w_tc = linear_physics.ridge_regression(X_tr_des, Tc_cap[tr_idx], lam=best_lam_tc)

print(f"Training set size = {len(tr_idx)} species | Holdout test set = {[species_list[i] for i in te_idx]}")
print(f"GCV-optimal Tb Ridge penalty: lambda_Tb* = {best_lam_tb:.5f} (df_eff = {gcv_tb[best_idx_tb]['df_eff']:.3f}, GCV = {gcv_tb[best_idx_tb]['gcv']:.2f} K^2)")
print(f"GCV-optimal Tc Ridge penalty: lambda_Tc* = {best_lam_tc:.5f} (df_eff = {gcv_tc[best_idx_tc]['df_eff']:.3f}, GCV = {gcv_tc[best_idx_tc]['gcv']:.2f} K^2)")
print("Standardized Tb weights [w0, N^(2/3), nO, nO/N, chi/N]:", np.round(w_tb, 2))
print("Standardized Tc weights [w0, N^(2/3), nO, nO/N, chi/N]:", np.round(w_tc, 2))

assert np.allclose(np.mean(lf["X_train_scaled"], axis=0), 0.0, atol=1e-14)''',
        "post2_sec3_md": r'''**What Demonstration 2 shows.** The weights of the standardized features have the same signs for $T_b$ and for $T_c$:
- $+88.2\ \mathrm{K}$ ($T_b$) and $+103.6\ \mathrm{K}$ ($T_c$) for $N_{\mathrm{heavy}}^{2/3}$: larger molecules attract one another more strongly;
- $+21.5$ and $+23.1\ \mathrm{K}$ for $n_{\mathrm{O}}$, and $+30.6$ and $+41.1\ \mathrm{K}$ for $n_{\mathrm{O}}/N_{\mathrm{heavy}}$: a hydroxyl group raises both temperatures, and by more in a small molecule, where it is a larger part of the whole;
- $+8.2$ and $+20.0\ \mathrm{K}$ for $\chi/N_{\mathrm{heavy}}$: straight chains boil higher than their branched isomers.

The penalties chosen by GCV are small ($0.04$ and $0.08$), and leave $4.9$ of the 5 parameters effective: with four features that are not strongly collinear, the fit is close to least squares.

---

## 3. Worked case study

Let us evaluate our trained Capstone pipeline on the 3 held-out test species (`n-octane`, `isobutane`, `1-propanol`) for both **normal boiling point $T_b$** and **critical temperature $T_c$**, and compare the 4-feature model against a 1-feature molecular-weight baseline $y = w_0 + w_1 M_w$ trained on the same 13 training species.''',
        "demo3_code": r'''heading("Demonstration 3: Holdout Test Benchmark (n-octane, isobutane, 1-propanol) — Capstone QSPR vs Naive Mw")
Tb_te_pred = X_te_des @ w_tb
Tc_te_pred = X_te_des @ w_tc

# Naive Molecular-Weight-only baseline trained on the same 13 species:
Mw_all = np.array([constants.MOLECULES_DB[m]["Mw"] for m in species_list])
X_mw_tr = np.column_stack([np.ones(len(tr_idx)), Mw_all[tr_idx]])
X_mw_te = np.column_stack([np.ones(len(te_idx)), Mw_all[te_idx]])
Tb_mw_pred = X_mw_te @ linear_physics.ridge_regression(X_mw_tr, Tb_cap[tr_idx], lam=0.0)
Tc_mw_pred = X_mw_te @ linear_physics.ridge_regression(X_mw_tr, Tc_cap[tr_idx], lam=0.0)

print(f"{'Holdout Species':15s} | {'True Tb':>8s} | {'QSPR Tb':>8s} | {'QSPR Err':>9s} | {'Mw-Only Err':>11s} || {'True Tc':>8s} | {'QSPR Tc':>8s} | {'Tc RelErr':>9s}")
print("-" * 102)
for idx_local, g_idx in enumerate(te_idx):
    m_name = species_list[g_idx]
    err_tb_q = Tb_te_pred[idx_local] - Tb_cap[g_idx]
    err_tb_m = Tb_mw_pred[idx_local] - Tb_cap[g_idx]
    rel_tc_q = 100.0 * abs(Tc_te_pred[idx_local] - Tc_cap[g_idx]) / Tc_cap[g_idx]
    print(f"{m_name:15s} | {Tb_cap[g_idx]:8.2f} | {Tb_te_pred[idx_local]:8.2f} | {err_tb_q:+8.2f}K | {err_tb_m:+10.2f}K || {Tc_cap[g_idx]:8.2f} | {Tc_te_pred[idx_local]:8.2f} | {rel_tc_q:8.2f}%")

mae_tb_qspr = float(np.mean(np.abs(Tb_te_pred - Tb_cap[te_idx])))
mae_tb_mw   = float(np.mean(np.abs(Tb_mw_pred - Tb_cap[te_idx])))
rel_errs_tc = 100.0 * np.abs(Tc_te_pred - Tc_cap[te_idx]) / Tc_cap[te_idx]
print(f"\nHoldout Boiling-Point MAE: Naive Mw-Only = {mae_tb_mw:.2f} K  -->  Capstone QSPR = {mae_tb_qspr:.2f} K (a factor of {mae_tb_mw / mae_tb_qspr:.1f})")
print(f"Holdout Critical-Temp Max Relative Error : {np.max(rel_errs_tc):.2f}%")

assert mae_tb_qspr < 6.0 and mae_tb_mw > 30.0
assert np.all(rel_errs_tc < 3.0)''',
        "post3_sec4_md": r'''**What Demonstration 3 shows.** For the three held-out species the fit with the molecular weight alone is wrong by $77\ \mathrm{K}$ for 1-propanol and by $27\ \mathrm{K}$ for isobutane (mean absolute error $36.9\ \mathrm{K}$). The model with four features has a mean absolute error of $3.3\ \mathrm{K}$ in $T_b$ (largest error $4.6\ \mathrm{K}$, for isobutane) and predicts the three critical temperatures within $0.65\ \%$. Three species are a small test set, chosen to contain one member of each family; the errors indicate the size of the uncertainty and are not a precise estimate of it.

---

## 4. What if: sensitivity to the parameters

Let us conduct a **systematic feature-ablation study** across four nested descriptor sets (Model 1: size only $N_{\mathrm{heavy}}^{2/3}$; Model 2: size + polarity $n_{\mathrm{O}}$; Model 3: size + polarity + dilution $n_{\mathrm{O}}/N_{\mathrm{heavy}}$; Model 4: full Capstone adding topological branching $\chi / N_{\mathrm{heavy}}$) and then couple the predicted $\hat{T}_c$ with `foundations.pitzer_vapor_pressure_reduced` to predict saturation vapor pressures $P^{\mathrm{sat}}(T)$ for the held-out molecules.''',
        "demo4_code": r'''heading("Demonstration 4: Feature-Ablation Study & End-to-End QSPR -> Pitzer Vapor-Pressure Coupling")
ablation_configs = [
    ("Model 1: Size Only [N^(2/3)]",                       [0]),
    ("Model 2: + H-Bond Count [N^(2/3), nO]",              [0, 1]),
    ("Model 3: + Polarity Dilution [N^(2/3), nO, nO/N]",   [0, 1, 2]),
    ("Model 4: + Graph Topology [N^(2/3), nO, nO/N, chi/N]", [0, 1, 2, 3]),
]
print(f"{'Ablation Model Configuration':54s} | {'Train Tb RMSE [K]':>17s} | {'Holdout Tb MAE [K]':>18s} | {'Holdout Isobutane Err':>21s}")
print("-" * 118)
for lbl, cols in ablation_configs:
    lf_ab = foundations.leak_free_train_test_scale(X_cap[tr_idx][:, cols], X_cap[te_idx][:, cols])
    Xtr_a = np.column_stack([np.ones(len(tr_idx)), lf_ab["X_train_scaled"]])
    Xte_a = np.column_stack([np.ones(len(te_idx)), lf_ab["X_test_scaled"]])
    w_a = linear_physics.ridge_regression(Xtr_a, Tb_cap[tr_idx], lam=1e-3)
    tr_rmse = float(np.sqrt(np.mean((Tb_cap[tr_idx] - Xtr_a @ w_a) ** 2)))
    te_preds = Xte_a @ w_a
    te_mae = float(np.mean(np.abs(te_preds - Tb_cap[te_idx])))
    iso_err = float(te_preds[1] - Tb_cap[te_idx[1]])  # te_idx[1] is isobutane
    print(f"{lbl:54s} | {tr_rmse:17.2f} | {te_mae:18.2f} | {iso_err:+20.2f} K")

# Couple QSPR-predicted Tc_te_pred with Pitzer corresponding states at T = 350 K:
print("\nCoupled QSPR(Tc) + Pitzer Vapor-Pressure Predictions at T = 350.0 K:")
for idx_local, g_idx in enumerate(te_idx):
    d = constants.MOLECULES_DB[species_list[g_idx]]
    psat_true_tc = d["Pc"] * foundations.pitzer_vapor_pressure_reduced(350.0 / d["Tc"], d["omega"])
    psat_qspr_tc = d["Pc"] * foundations.pitzer_vapor_pressure_reduced(350.0 / Tc_te_pred[idx_local], d["omega"])
    print(f"  {species_list[g_idx]:12s} | Psat(True Tc) = {psat_true_tc:8.4f} MPa | Psat(QSPR Tc) = {psat_qspr_tc:8.4f} MPa")''',
        "post4_inside_md": r'''**What Demonstration 4 shows.** Adding the features one at a time:
- **Size alone** (Model 1) cannot describe the alcohols: the error on the training species is $52\ \mathrm{K}$ and on the held-out species $38\ \mathrm{K}$.
- **The hydroxyl features** (Models 2 and 3) remove most of it: the held-out error falls to $8.9$ and then to $2.0\ \mathrm{K}$.
- **The branching feature** (Model 4) lowers the error on the training species from $8.5$ to $5.8\ \mathrm{K}$, but not on the held-out ones: their mean error is $3.1\ \mathrm{K}$, and the error for isobutane rises from $+2.3$ to $+4.3\ \mathrm{K}$.

The last line deserves attention, because it is not what one hopes for. The training set contains one branched molecule, neopentane, so the weight of $\chi/N_{\mathrm{heavy}}$ rests largely on a single compound, and three held-out species cannot tell an improvement of $1\ \mathrm{K}$ from chance. Lecture 11, with eight alkanes and four held-out isomers, gave the branching feature a fairer test. An honest report of this capstone states that the hydroxyl features are well supported by the held-out data and that the branching feature is not yet.

The second table couples the predicted $T_c$ to the vapour-pressure correlation. The correlation is sensitive to $T_c$: for *n*-octane an error of $0.65\ \%$ in $T_c$ changes the vapour pressure at $350\ \mathrm{K}$ by $9\ \%$ ($0.0221$ against $0.0202\ \mathrm{MPa}$).

---

## Inside the algorithm

Below we verify the complete end-to-end Capstone matrix pipeline side-by-side in pure NumPy against the chained calls to `descriptors.graph_topological_descriptors`, `foundations.leak_free_train_test_scale`, `linear_physics.ridge_gcv_score`, and `linear_physics.ridge_regression`.''',
        "inside_code": r'''heading("Inside the Algorithm: End-to-End Pure-NumPy vs engml_1_foundations Capstone Verification")
mu_tr_hand = np.mean(X_cap[tr_idx], axis=0)
std_tr_hand = np.std(X_cap[tr_idx], axis=0)
Xtr_hand = np.column_stack([np.ones(len(tr_idx)), (X_cap[tr_idx] - mu_tr_hand) / std_tr_hand])
Xte_hand = np.column_stack([np.ones(len(te_idx)), (X_cap[te_idx] - mu_tr_hand) / std_tr_hand])

reg_hand = np.diag([0.0, best_lam_tb, best_lam_tb, best_lam_tb, best_lam_tb])
w_tb_hand = np.linalg.solve(Xtr_hand.T @ Xtr_hand + reg_hand, Xtr_hand.T @ Tb_cap[tr_idx])
pred_hand = Xte_hand @ w_tb_hand

print("by hand holdout Tb predictions [K]:", np.round(pred_hand, 4))
print("library holdout Tb predictions [K]:", np.round(Tb_te_pred, 4))
assert np.allclose(pred_hand, Tb_te_pred, rtol=1e-14, atol=1e-14)''',
        "exercises_md": r'''## Exercises

1. **Conceptual & Analytical Verification (Holdout Critical Temperature $T_c$ QSPR Prediction Within $< 3\%$):** Extend the Capstone pipeline on the same leak-free split `(X_tr_des, X_te_des)` to predict the **critical temperature $T_c$** of the held-out test set `['n-octane', 'isobutane', '1-propanol']` using GCV-tuned Ridge regression, and verify that the holdout relative error $100 \times |\hat{T}_{c,i} - T_{c,i}| / T_{c,i}$ on every single test molecule is $< 3.0\%$.
2. **Diagnostic Failure-Mode Audit (Quantifying Optimistic Bias of Leaky Full-Dataset Scaling vs. Leak-Free Train-Only Scaling):** Repeat the Capstone $T_b$ Ridge regression at fixed penalty $\lambda = 1.0$ when `StandardScaler` is mistakenly fitted on all 16 molecules *before* splitting versus `foundations.leak_free_train_test_scale`, and verify that the two pipelines yield systematically different test feature coordinates and predictions.
3. **Implement It Yourself (`predict_species_thermophysics_from_graph`):** Implement a self-contained prediction function `predict_species_thermophysics_from_graph(A_heavy, n_O, T_query_K, lf_scaler, w_tb, w_tc, Pc_MPa, omega)` that takes *any* molecule's heavy-atom adjacency matrix $\mathbf{A}$, oxygen count $n_{\mathrm{O}}$, and query temperature $T$, extracts the 4 topological/scaling features $[N^{2/3}, n_{\mathrm{O}}, n_{\mathrm{O}}/N, \chi/N]$, standardizes them via `lf_scaler.transform`, predicts $(\hat{T}_b, \hat{T}_c)$, and predicts saturation vapor pressure $\hat{P}^{\mathrm{sat}}(T)$ via `foundations.pitzer_vapor_pressure_reduced`, verifying it on an out-of-database isomer **isopentane** ($\mathrm{C_5H_{12}}$, $T_b^{\mathrm{exp}} = 300.99\ \mathrm{K}$, $T_c^{\mathrm{exp}} = 460.4\ \mathrm{K}$).''',
        "check_code": r'''heading("A first check for the exercises of Lecture 17")
rel_errs_tc = 100.0 * np.abs(Tc_te_pred - Tc_cap[te_idx]) / Tc_cap[te_idx]
for idx_local, g_idx in enumerate(te_idx):
    print(f"Holdout {species_list[g_idx]:10s} | True Tc = {Tc_cap[g_idx]:6.2f} K | Pred Tc = {Tc_te_pred[idx_local]:6.2f} K | Rel Err = {rel_errs_tc[idx_local]:.2f}%")
assert np.all(rel_errs_tc < 3.0)
print("The check passed. Worked solutions to Exercises 1 to 3 are in the solutions notebook of this lecture.")''',
        "ex1_problem": r'''Extend the Capstone pipeline on the same leak-free split `(X_tr_des, X_te_des)` to predict the critical temperature $T_c$ of the held-out test set `['n-octane', 'isobutane', '1-propanol']` using GCV-tuned Ridge regression, and verify that the holdout relative error on every test molecule is $< 3.0\%$.''',
        "ex1_code": r'''heading("Exercise 1: GCV-Tuned Holdout Critical Temperature (Tc) QSPR Verification (< 3% Error)")
def molecule_heavy_adjacency(name: str) -> np.ndarray:
    d = constants.MOLECULES_DB[name]
    n_heavy = d["nC"] + d["nO"]
    return descriptors.star_graph_adjacency(n_heavy) if name in ("isobutane", "neopentane") else descriptors.path_graph_adjacency(n_heavy)

species_list = list(constants.MOLECULES_DB.keys())
X_cap = np.array([
    [
        float(constants.MOLECULES_DB[m]["nC"] + constants.MOLECULES_DB[m]["nO"]) ** (2.0 / 3.0),
        float(constants.MOLECULES_DB[m]["nO"]),
        float(constants.MOLECULES_DB[m]["nO"]) / (constants.MOLECULES_DB[m]["nC"] + constants.MOLECULES_DB[m]["nO"]),
        descriptors.graph_topological_descriptors(molecule_heavy_adjacency(m))["randic_index"] / (constants.MOLECULES_DB[m]["nC"] + constants.MOLECULES_DB[m]["nO"]),
    ]
    for m in species_list
], dtype=float)
Tb_cap = np.array([constants.MOLECULES_DB[m]["Tb"] for m in species_list], dtype=float)
Tc_cap = np.array([constants.MOLECULES_DB[m]["Tc"] for m in species_list], dtype=float)

test_names = ["n-octane", "isobutane", "1-propanol"]
te_mask = np.isin(species_list, test_names)
tr_idx, te_idx = np.where(~te_mask)[0], np.where(te_mask)[0]
lf = foundations.leak_free_train_test_scale(X_cap[tr_idx], X_cap[te_idx])
X_tr_des = np.column_stack([np.ones(len(tr_idx)), lf["X_train_scaled"]])
X_te_des = np.column_stack([np.ones(len(te_idx)), lf["X_test_scaled"]])

lams = np.logspace(-4, 1, 20)
best_lam_tc = float(lams[int(np.argmin([linear_physics.ridge_gcv_score(X_tr_des, Tc_cap[tr_idx], float(l))["gcv"] for l in lams]))])
w_tc = linear_physics.ridge_regression(X_tr_des, Tc_cap[tr_idx], lam=best_lam_tc)
Tc_te_pred = X_te_des @ w_tc
rel_errs_tc = 100.0 * np.abs(Tc_te_pred - Tc_cap[te_idx]) / Tc_cap[te_idx]

for idx_local, g_idx in enumerate(te_idx):
    print(f"Holdout {species_list[g_idx]:10s} | True Tc = {Tc_cap[g_idx]:6.2f} K | Pred Tc = {Tc_te_pred[idx_local]:6.2f} K | Rel Err = {rel_errs_tc[idx_local]:.2f}%")
assert np.all(rel_errs_tc < 3.0)''',
        "ex1_explain": r'''**Discussion.** Because critical temperature $T_c$ is governed by the same intermolecular cohesive energy well depth $\varepsilon_{ij}/k_B$ as normal boiling point $T_b$ (Guldberg ratio $T_b/T_c \approx 2/3$), the 4-feature graph-plus-polarity basis predicts $T_c$ across linear alkanes, branched isomers, and alcohols within $0.13$ to $0.65\ \%$ for the three held-out species.''',
        "ex2_problem": r'''Compare the scaled test coordinates and Ridge predictions ($\lambda = 1.0$) on `['n-octane', 'isobutane', '1-propanol']` under leaky full-dataset scaling vs. `foundations.leak_free_train_test_scale`.''',
        "ex2_code": r'''heading("Exercise 2: Auditing Preprocessing Leakage Distortion on the Capstone Holdout Split")
X_all_leaky = descriptors.StandardScaler().fit_transform(X_cap)
Xtr_leaky = np.column_stack([np.ones(len(tr_idx)), X_all_leaky[tr_idx]])
Xte_leaky = np.column_stack([np.ones(len(te_idx)), X_all_leaky[te_idx]])

pred_clean_1 = X_te_des @ linear_physics.ridge_regression(X_tr_des, Tb_cap[tr_idx], lam=1.0)
pred_leaky_1 = Xte_leaky @ linear_physics.ridge_regression(Xtr_leaky, Tb_cap[tr_idx], lam=1.0)
coord_shift = float(np.max(np.abs(Xte_leaky[:, 1:] - X_te_des[:, 1:])))
pred_shift  = float(np.max(np.abs(pred_leaky_1 - pred_clean_1)))

print(f"Max test feature coordinate shift |X_te_leaky - X_te_clean| = {coord_shift:.4f} sigma")
print(f"Max test Tb prediction shift      |y_te_leaky - y_te_clean| = {pred_shift:.4f} K")
assert coord_shift > 0.05 and pred_shift > 0.2''',
        "ex2_explain": r'''**Discussion.** Including the 3 test molecules when computing $(\boldsymbol{\mu}, \boldsymbol{\sigma})$ shifts the standardized test coordinates by up to $0.09$ standard deviations and the ridge predictions by up to $0.74\ \mathrm{K}$. The effect is small here, with 3 test species in 16; it grows with the share of the test set and with how different the test set is, and it always acts in the direction of making the test look better than it is.''',
        "ex3_problem": r'''Implement `predict_species_thermophysics_from_graph(A_heavy, n_O, T_query_K, scaler, w_tb, w_tc, Pc_MPa, omega)` and test it on the unseen constitutional isomer **isopentane** (2-methylbutane, $\mathrm{C_5H_{12}}$, $T_b^{\mathrm{exp}} = 300.99\ \mathrm{K}$, $T_c^{\mathrm{exp}} = 460.40\ \mathrm{K}$, $P_c = 3.378\ \mathrm{MPa}$, $\omega = 0.2275$) at $T = 300.99\ \mathrm{K}$.''',
        "ex3_code": r'''heading("Exercise 3: Implement It Yourself — End-to-End Graph-to-Vapor-Pressure Predictor on Unseen Isopentane")
def predict_species_thermophysics_from_graph(
    A_heavy: np.ndarray, n_O: int, T_query_K: float, scaler: descriptors.StandardScaler,
    w_tb: np.ndarray, w_tc: np.ndarray, Pc_MPa: float, omega: float
) -> dict:
    """Predict Tb, Tc, and Pitzer saturation vapor pressure Psat(T) directly from a molecule's heavy-atom graph."""
    g = descriptors.graph_topological_descriptors(A_heavy)
    n_h = float(g["n_atoms"])
    x_raw = np.array([[n_h ** (2.0 / 3.0), float(n_O), float(n_O) / n_h, g["randic_index"] / n_h]])
    x_des = np.column_stack([np.ones(1), scaler.transform(x_raw)])
    tb_pred = float((x_des @ w_tb)[0])
    tc_pred = float((x_des @ w_tc)[0])
    psat_pred = float(Pc_MPa * foundations.pitzer_vapor_pressure_reduced(T_query_K / tc_pred, omega))
    return {"Tb_pred_K": tb_pred, "Tc_pred_K": tc_pred, "Psat_pred_MPa": psat_pred}

best_lam_tb = float(lams[int(np.argmin([linear_physics.ridge_gcv_score(X_tr_des, Tb_cap[tr_idx], float(l))["gcv"] for l in lams]))])
w_tb = linear_physics.ridge_regression(X_tr_des, Tb_cap[tr_idx], lam=best_lam_tb)

A_isopent = np.pad(descriptors.path_graph_adjacency(4), ((0, 1), (0, 1)))
A_isopent[1, 4] = A_isopent[4, 1] = 1.0
iso_res = predict_species_thermophysics_from_graph(
    A_isopent, n_O=0, T_query_K=300.99, scaler=lf["scaler"],
    w_tb=w_tb, w_tc=w_tc, Pc_MPa=3.378, omega=0.2275,
)
print("Unseen Isopentane (2-methylbutane):")
print(f"  Tb: Exp = 300.99 K | Pred = {iso_res['Tb_pred_K']:.2f} K (Error = {iso_res['Tb_pred_K'] - 300.99:+.2f} K)")
print(f"  Tc: Exp = 460.40 K | Pred = {iso_res['Tc_pred_K']:.2f} K (Error = {iso_res['Tc_pred_K'] - 460.40:+.2f} K)")
print(f"  Psat(300.99 K): Exp = 0.1013 MPa | Pred = {iso_res['Psat_pred_MPa']:.4f} MPa")
assert abs(iso_res["Tb_pred_K"] - 300.99) < 8.0 and abs(iso_res["Tc_pred_K"] - 460.40) < 15.0''',
        "ex3_takeaway": r'''**Discussion.** Starting from nothing more than the $5\times 5$ carbon adjacency matrix of isopentane, the capstone model predicts a normal boiling point of $301.6\ \mathrm{K}$ (measured $301.0\ \mathrm{K}$) and a critical temperature of $452.1\ \mathrm{K}$ (measured $460.4\ \mathrm{K}$, $1.8\ \%$ low). The vapour pressure computed from the predicted $T_c$ at the measured boiling point is $0.121\ \mathrm{MPa}$, $20\ \%$ above $1\ \mathrm{atm}$: as in Demonstration 4, a small error in $T_c$ becomes a much larger error in the vapour pressure. For a design calculation the predicted $T_c$ would have to be replaced by a measured one.''',
    },
]
