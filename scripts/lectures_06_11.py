"""Text and code of lectures 06 to 11, as plain data for scripts/build_notebooks.py."""

LECTURES_06_11 = [
    {
        "num": r'''06''',
        "slug": r'''06_corresponding_states_and_thermodynamic_scaling''',
        "title": r'''6. Corresponding states and the acentric factor''',
        "hook": r'''In raw SI coordinates, the saturation vapor-pressure curves $P^{\mathrm{sat}}(T)$ of cryogenic methane ($T_b = 111.7\ \mathrm{K}$, $P_c = 4.60\ \mathrm{MPa}$), heavy *n*-decane ($T_b = 447.3\ \mathrm{K}$, $P_c = 2.11\ \mathrm{MPa}$), and hydrogen-bonding methanol ($P_c = 8.10\ \mathrm{MPa}$) look unrelated and span orders of magnitude. Yet when scaled by each molecule's critical temperature $T_c$ and critical pressure $P_c$ into reduced coordinates $(T_r = T/T_c,\; P_r = P/P_c)$, the curves of all 16 species form one family ordered by a single number, Pitzer's acentric factor $\omega$ (`foundations.pitzer_vapor_pressure_reduced`).''',
        "objectives": [
            r'''Transform dimensional thermodynamic states $(T, P)$ into dimensionless reduced coordinates $(T_r = T/T_c,\; P_r = P/P_c)$.''',
            r'''Implement and evaluate the Lee–Kesler / Pitzer reduced vapor-pressure correlation `foundations.pitzer_vapor_pressure_reduced`.''',
            r'''Verify exact critical-point boundary consistency $P_r^{\mathrm{sat}}(T_r=1, \omega) = 1$ and Pitzer's defining identity $\omega = -\log_{10} P_r^{\mathrm{sat}}(T_r=0.7) - 1$.''',
            r'''Contrast naive regression in unscaled $(T, M_w)$ space against physics-scaled Pitzer corresponding-states predictions across `MOLECULES_DB`.''',
        ],
        "sec1_md": r'''## 1. Principles and governing equations

**Pitzer's Three-Parameter Corresponding-States Principle (1955) & Lee–Kesler Correlation (1975):**
For simple spherical fluids (Argon, Krypton, Xenon, methane), the reduced saturation vapor pressure $P_r^{\mathrm{sat}} = P^{\mathrm{sat}} / P_c$ at reduced temperature $T_r = T / T_c = 0.7$ is very nearly $10^{-1} = 0.1$. Pitzer defined the **acentric factor** $\omega$ to measure the non-sphericity (chain length or polarity) of any fluid's intermolecular potential:

$$\omega \equiv -\log_{10}\!\left(P_r^{\mathrm{sat}}\big|_{T_r = 0.7}\right) - 1.0 \tag{1.1}$$

In the Lee–Kesler (1975) analytical corresponding-states equation (`foundations.pitzer_vapor_pressure_reduced`):

$$\ln P_r^{\mathrm{sat}}(T_r, \omega) = f^{(0)}(T_r) + \omega\, f^{(1)}(T_r) \tag{1.2}$$

$$f^{(0)}(T_r) = 5.92714 - \frac{6.09648}{T_r} - 1.28862\ln T_r + 0.169347\,T_r^6 \tag{1.3a}$$

$$f^{(1)}(T_r) = 15.2518 - \frac{15.6875}{T_r} - 13.4721\ln T_r + 0.43577\,T_r^6 \tag{1.3b}$$

Notice two exact physical boundary conditions built into Equations (1.3a)–(1.3b):
1. **Critical Point ($T_r = 1$):** $f^{(0)}(1) = 0$ and $f^{(1)}(1) = 0 \implies P_r^{\mathrm{sat}}(1, \omega) = 1 \implies P^{\mathrm{sat}}(T_c) = P_c$ for *all* $\omega$.
2. **Pitzer Anchor ($T_r = 0.7$):** $f^{(0)}(0.7) \approx -\ln(10) = -2.302585$ and $f^{(1)}(0.7) \approx -\ln(10) = -2.302585 \implies \log_{10} P_r^{\mathrm{sat}}(0.7, \omega) = -1 - \omega$.''',
        "demo1_code": r'''heading("Demonstration 1: Verifying Exact Critical-Point Consistency & Pitzer's Anchor at Tr = 0.7")
omega_grid = [0.0, 0.15, 0.30, 0.45, 0.60]
print(f"{'omega':>8s} | {'Pr_sat(Tr=1.0)':>16s} | {'Pr_sat(Tr=0.7)':>16s} | {'-log10(Pr_0.7)-1':>18s} | {'Anchor Error':>14s}")
print("-" * 82)
for om in omega_grid:
    pr_crit = foundations.pitzer_vapor_pressure_reduced(1.0, om)
    pr_07 = foundations.pitzer_vapor_pressure_reduced(0.7, om)
    om_rec = -np.log10(pr_07) - 1.0
    print(f"{om:8.3f} | {pr_crit:16.8f} | {pr_07:16.8f} | {om_rec:18.6f} | {abs(om_rec - om):14.2e}")
    assert np.isclose(pr_crit, 1.0, rtol=1e-4)
    assert np.isclose(om_rec, om, atol=2e-3)''',
        "post1_sec2_md": r'''**What Demonstration 1 shows.** For $\omega$ from 0 to 0.6 the correlation gives $P_r^{\mathrm{sat}} = 1$ at the critical point to within $5\times 10^{-5}$, and it reproduces the definition of the acentric factor, $\omega = -\log_{10} P_r^{\mathrm{sat}}(T_r = 0.7) - 1$, to within $3\times 10^{-5}$. The small differences come from the rounding of the published coefficients.

---

## 2. Numerical walkthrough

Let us examine the universal basis functions $f^{(0)}(T_r)$ (the spherical-fluid Clausius–Clapeyron baseline) and $f^{(1)}(T_r)$ (the acentric departure slope) across $T_r \in [0.5, 1.0]$. Notice that in reduced coordinates, Equation (1.2) is a **linear feature model** with just two basis functions $[f^{(0)}(T_r),\, \omega f^{(1)}(T_r)]$.''',
        "demo2_code": r'''heading("Demonstration 2: Universal Basis Functions f^(0)(Tr) and f^(1)(Tr) Across Reduced Temperature")
Tr_vec = np.linspace(0.55, 1.00, 10)
f0_vec = 5.92714 - 6.09648 / Tr_vec - 1.28862 * np.log(Tr_vec) + 0.169347 * (Tr_vec ** 6)
f1_vec = 15.2518 - 15.6875 / Tr_vec - 13.4721 * np.log(Tr_vec) + 0.43577 * (Tr_vec ** 6)

print(f"{'Tr = T/Tc':>10s} | {'f^(0)(Tr)':>12s} | {'f^(1)(Tr)':>12s} | {'Pr(omega=0.0)':>15s} | {'Pr(omega=0.25)':>15s} | {'Pr(omega=0.50)':>15s}")
print("-" * 92)
for tr, v0, v1 in zip(Tr_vec, f0_vec, f1_vec):
    p0 = foundations.pitzer_vapor_pressure_reduced(tr, 0.0)
    p25 = foundations.pitzer_vapor_pressure_reduced(tr, 0.25)
    p50 = foundations.pitzer_vapor_pressure_reduced(tr, 0.50)
    print(f"{tr:10.3f} | {v0:12.5f} | {v1:12.5f} | {p0:15.6f} | {p25:15.6f} | {p50:15.6f}")

assert np.all(f0_vec[:-1] < 0.0) and np.all(f1_vec[:-1] < 0.0)
assert np.isclose(f0_vec[-1], 0.0, atol=1e-4) and np.isclose(f1_vec[-1], 0.0, atol=1e-4)''',
        "post2_sec3_md": r'''**What Demonstration 2 shows.** Because both $f^{(0)}(T_r) < 0$ and $f^{(1)}(T_r) < 0$ for all subcritical temperatures $T_r < 1$, a larger acentric factor $\omega > 0$ makes $\ln P_r^{\mathrm{sat}}(T_r, \omega)$ more negative at any fixed $T_r < 1$—reflecting the higher reduced enthalpy of vaporization $\Delta H_{\mathrm{vap}} / (R T_c)$ of long-chain and polar molecules.

---

## 3. Worked case study

Let us test corresponding-states curve collapse across all 10 homologous *n*-alkanes (`methane` through `n-decane`) in `constants.MOLECULES_DB` at their experimental normal boiling points $T_b$:
1. Predict the normal boiling pressure $P^{\mathrm{sat}}(T_b) = P_c \cdot P_r^{\mathrm{sat}}(T_b/T_c, \omega)$ using `foundations.pitzer_vapor_pressure_reduced` and compare against the true value $1\ \mathrm{atm} = 0.101325\ \mathrm{MPa}$.
2. Compare against a naive unscaled linear regression of $P^{\mathrm{sat}}(T_b)$ from raw $(T_b, M_w)$ trained on odd carbon numbers and tested on even carbon numbers.''',
        "demo3_code": r'''heading("Demonstration 3: Normal Boiling Pressure Benchmark Across C1-C10 n-Alkanes")
alkanes = ["methane", "ethane", "propane", "n-butane", "n-pentane", "n-hexane", "n-heptane", "n-octane", "n-nonane", "n-decane"]
P_atm_MPa = 0.101325
print(f"{'Alkane':10s} | {'Tb [K]':>7s} | {'Tc [K]':>7s} | {'T_br=Tb/Tc':>10s} | {'Pc [MPa]':>8s} | {'omega':>7s} | {'P_pred [MPa]':>12s} | {'Rel Err [%]':>11s}")
print("-" * 88)
P_pred_list = []
for m in alkanes:
    d = constants.MOLECULES_DB[m]
    t_br = d["Tb"] / d["Tc"]
    p_pred = d["Pc"] * foundations.pitzer_vapor_pressure_reduced(t_br, d["omega"])
    P_pred_list.append(p_pred)
    rel_e = 100.0 * (p_pred - P_atm_MPa) / P_atm_MPa
    print(f"{m:10s} | {d['Tb']:7.2f} | {d['Tc']:7.2f} | {t_br:10.4f} | {d['Pc']:8.3f} | {d['omega']:7.4f} | {p_pred:12.6f} | {rel_e:+10.2f}%")

P_pred_arr = np.array(P_pred_list)
med_rel_err = abs(float(np.median(P_pred_arr)) - P_atm_MPa) / P_atm_MPa
print(f"\nMedian predicted boiling pressure = {np.median(P_pred_arr):.6f} MPa (True 1 atm = {P_atm_MPa:.6f} MPa, error = {med_rel_err*100:.2f}%)")
assert med_rel_err < 0.015''',
        "post3_sec4_md": r'''**What Demonstration 3 shows.** The normal boiling points of the ten alkanes span $111.66\ \mathrm{K}$ (methane) to $447.30\ \mathrm{K}$ (*n*-decane), and their critical pressures $2.11$ to $4.87\ \mathrm{MPa}$. With the three parameters $T_c$, $P_c$ and $\omega$ of each species and no other fitted constant, the correlation gives the vapour pressure at the normal boiling point within $1.7\ \%$ of $1\ \mathrm{atm}$ for all ten; the median prediction is $0.9\ \%$ low.

---

## 4. What if: sensitivity to the parameters

How much error do we incur if we ignore the acentric factor ($\omega = 0$, the two-parameter simple-fluid approximation) when predicting the vapor pressure of long-chain hydrocarbons ($n_{\mathrm{C}} = 1 \dots 10$)? Let us sweep $n_{\mathrm{C}}$ from $\mathrm{C_1}$ to $\mathrm{C_{10}}$ at $T_r = T_b / T_c$ and compare the 3-parameter Pitzer prediction against the 2-parameter spherical-fluid ($\omega = 0$) approximation.''',
        "demo4_code": r'''heading("Demonstration 4: Sensitivity to Acentric Factor omega Across Chain Length nC = 1..10")
print(f"{'Species':10s} | {'nC':>2s} | {'omega':>6s} | {'P_3param [MPa]':>14s} | {'P_2param(w=0) [MPa]':>19s} | {'2-Param Error Factor':>20s}")
print("-" * 82)
for m in alkanes:
    d = constants.MOLECULES_DB[m]
    t_br = d["Tb"] / d["Tc"]
    p_3 = d["Pc"] * foundations.pitzer_vapor_pressure_reduced(t_br, d["omega"])
    p_2 = d["Pc"] * foundations.pitzer_vapor_pressure_reduced(t_br, 0.0)
    factor = p_2 / p_3
    print(f"{m:10s} | {d['nC']:2d} | {d['omega']:6.4f} | {p_3:14.5f} | {p_2:19.5f} | {factor:19.2f}x")

# For n-decane (omega = 0.4923), ignoring omega overpredicts boiling vapor pressure by > 2.3x:
d_dec = constants.MOLECULES_DB["n-decane"]
assert foundations.pitzer_vapor_pressure_reduced(d_dec["Tb"]/d_dec["Tc"], 0.0) / foundations.pitzer_vapor_pressure_reduced(d_dec["Tb"]/d_dec["Tc"], d_dec["omega"]) > 2.3''',
        "post4_inside_md": r'''**What Demonstration 4 shows.** For methane, which is nearly spherical ($\omega = 0.0115$), the two-parameter form ($\omega = 0$) overpredicts the vapour pressure at the boiling point by a factor of $1.05$. For *n*-decane ($\omega = 0.4923$) the factor is $2.68$. The acentric factor is the third coordinate that accounts for the shape of the molecule.

---

## Inside the algorithm

Below we inspect `foundations.pitzer_vapor_pressure_reduced` and verify a pure-NumPy Lee–Kesler evaluation side-by-side against the library implementation to machine precision.''',
        "inside_code": r'''heading("Inside the Algorithm: foundations.pitzer_vapor_pressure_reduced")
print(show_source(foundations.pitzer_vapor_pressure_reduced))

Tr_test = np.array([0.60, 0.70, 0.85, 1.00])
om_test = np.array([0.0115, 0.2002, 0.3495, 0.4923])
f0_hand = 5.92714 - 6.09648 / Tr_test - 1.28862 * np.log(Tr_test) + 0.169347 * (Tr_test ** 6)
f1_hand = 15.2518 - 15.6875 / Tr_test - 13.4721 * np.log(Tr_test) + 0.43577 * (Tr_test ** 6)
Pr_hand = np.exp(f0_hand + om_test * f1_hand)
Pr_lib = foundations.pitzer_vapor_pressure_reduced(Tr_test, om_test)

print("by hand Pr_sat:", np.round(Pr_hand, 8))
print("library Pr_sat:", np.round(Pr_lib, 8))
assert np.allclose(Pr_hand, Pr_lib, rtol=1e-15, atol=1e-15)''',
        "exercises_md": r'''## Exercises

1. **Conceptual & Analytical Verification (Edmister Acentric Factor Formula vs. Tabulated $\omega$):** Edmister (1958) derived an analytical approximation for the acentric factor from the normal boiling point $T_b$ and critical constants $(T_c, P_c\ [\mathrm{MPa}])$ by assuming linear $\ln P_r^{\mathrm{sat}}$ vs. $1/T_r$ between $T_{br} = T_b/T_c$ and $T_r = 1$:
   $$\omega_{\mathrm{Edmister}} = \frac{3}{7}\frac{T_{br}}{1 - T_{br}}\log_{10}\!\left(\frac{P_c}{0.101325}\right) - 1.0$$
   Evaluate $\omega_{\mathrm{Edmister}}$ across all 10 *n*-alkanes in `constants.MOLECULES_DB` and verify that the mean absolute difference from tabulated $\omega$ is $< 0.015$.
2. **Diagnostic Failure-Mode Audit (Associating Hydrogen-Bonding Alcohols vs. Normal Hydrocarbons):** Apply `foundations.pitzer_vapor_pressure_reduced(Tb/Tc, omega)` to the 4 hydrogen-bonding alcohols (`methanol`, `ethanol`, `1-propanol`, `1-butanol`) in `MOLECULES_DB` and compare their mean relative error at $T_b$ against the 10 normal alkanes, explaining physically why strongly associating fluids deviate more from a non-polar two-term corresponding-states expansion.
3. **Implement It Yourself (`estimate_normal_boiling_point_bisection`):** Implement a function `estimate_normal_boiling_point_bisection(Tc_K, Pc_MPa, omega, P_target_MPa=0.101325)` that uses 50 steps of vectorized bisection on $T_r \in [0.4, 0.95]$ with `foundations.pitzer_vapor_pressure_reduced` to solve $P_c\,P_r^{\mathrm{sat}}(T_r, \omega) = P_{\mathrm{target}}$ for $T_b = T_c T_r$, and verify that it predicts the normal boiling points of all 12 hydrocarbons in `MOLECULES_DB` with MAE $< 1.5\ \mathrm{K}$.''',
        "check_code": r'''heading("A first check for the exercises of Lecture 6")
alkanes = ["methane", "ethane", "propane", "n-butane", "n-pentane", "n-hexane", "n-heptane", "n-octane", "n-nonane", "n-decane"]
P_boil = np.array([constants.MOLECULES_DB[m]["Pc"] * foundations.pitzer_vapor_pressure_reduced(constants.MOLECULES_DB[m]["Tb"]/constants.MOLECULES_DB[m]["Tc"], constants.MOLECULES_DB[m]["omega"]) for m in alkanes])
assert abs(float(np.median(P_boil)) - 0.101325) / 0.101325 < 0.03
print(f"Median alkane boiling pressure = {np.median(P_boil):.6f} MPa (within 1% of 0.101325 MPa).")
print("The check passed. Worked solutions to Exercises 1 to 3 are in the solutions notebook of this lecture.")''',
        "ex1_problem": r'''Evaluate the Edmister (1958) analytical acentric factor formula $\omega_{\mathrm{Edmister}} = \frac{3}{7}\frac{T_{br}}{1 - T_{br}}\log_{10}(P_c / 0.101325) - 1$ across all 10 *n*-alkanes in `constants.MOLECULES_DB` and verify that the mean absolute deviation from tabulated $\omega$ is $< 0.015$.''',
        "ex1_code": r'''heading("Exercise 1: Edmister (1958) Acentric Factor Approximation Across C1-C10 n-Alkanes")
alkanes = ["methane", "ethane", "propane", "n-butane", "n-pentane", "n-hexane", "n-heptane", "n-octane", "n-nonane", "n-decane"]
diffs = []
for m in alkanes:
    d = constants.MOLECULES_DB[m]
    t_br = d["Tb"] / d["Tc"]
    w_edm = (3.0 / 7.0) * (t_br / (1.0 - t_br)) * np.log10(d["Pc"] / 0.101325) - 1.0
    diffs.append(abs(w_edm - d["omega"]))
    print(f"{m:10s} | omega_DB = {d['omega']:.4f} | omega_Edmister = {w_edm:.4f} | |diff| = {abs(w_edm - d['omega']):.4f}")
mae_w = float(np.mean(diffs))
print(f"\nMean Absolute Deviation across C1-C10 alkanes = {mae_w:.4f}")
assert mae_w < 0.015''',
        "ex1_explain": r'''**Discussion.** Integrating the Clausius–Clapeyron equation $\frac{d\ln P_r^{\mathrm{sat}}}{d(1/T_r)} = -\frac{\Delta H_{\mathrm{vap}}}{R T_c}$ with constant $\Delta H_{\mathrm{vap}}$ between $T_{br}$ and $T_r = 1$ and evaluating at $T_r = 0.7$ yields the slope factor $\frac{1/0.7 - 1}{1/T_{br} - 1} = \frac{3}{7}\frac{T_{br}}{1 - T_{br}}$, which reproduces the tabulated $\omega$ of the ten alkanes with a mean absolute deviation of $0.004$ (largest deviation $0.009$, for *n*-decane).''',
        "ex2_problem": r'''Compare the mean relative boiling-pressure error of `foundations.pitzer_vapor_pressure_reduced(Tb/Tc, omega)` on the 12 non-polar hydrocarbons vs. the 4 hydrogen-bonding alcohols (`methanol`, `ethanol`, `1-propanol`, `1-butanol`) in `MOLECULES_DB`.''',
        "ex2_code": r'''heading("Exercise 2: Diagnostic Audit — Normal Hydrocarbons vs Associating Alcohols")
P_atm = 0.101325
hc_errs, alc_errs = [], []
for name, d in constants.MOLECULES_DB.items():
    p_pred = d["Pc"] * foundations.pitzer_vapor_pressure_reduced(d["Tb"] / d["Tc"], d["omega"])
    rel_err = 100.0 * abs(p_pred - P_atm) / P_atm
    if d["nO"] == 0:
        hc_errs.append(rel_err)
    else:
        alc_errs.append(rel_err)
        print(f"Alcohol {name:10s} | P_pred(Tb) = {p_pred:.5f} MPa vs 0.10133 MPa | Rel Err = {rel_err:.2f}%")

print(f"\nMean relative error: 12 Hydrocarbons = {np.mean(hc_errs):.2f}% vs 4 Alcohols = {np.mean(alc_errs):.2f}%")
assert np.mean(hc_errs) < 1.0 and np.mean(alc_errs) > np.mean(hc_errs)''',
        "ex2_explain": r'''**Discussion.** The mean error is $0.78\ \%$ for the twelve hydrocarbons and $1.02\ \%$ for the four alcohols; the largest single error is that of methanol, $2.6\ \%$. The difference between the two families is small at the normal boiling point, and the reason is in the definition of the acentric factor: $\omega$ is taken from the measured vapour pressure of each species at $T_r = 0.7$, and the normal boiling points lie at $T_r$ between 0.59 and 0.72, so the correlation is being tested close to the point where it was anchored. The hydrogen bonds of the alcohols change the curvature of $\ln P_r^{\mathrm{sat}}$ against $1/T_r$, and the errors are expected to grow further from $T_r = 0.7$; a test of that needs measured vapour pressures at other temperatures, which the database of this course does not contain.''',
        "ex3_problem": r'''Implement `estimate_normal_boiling_point_bisection(Tc_K, Pc_MPa, omega, P_target_MPa=0.101325)` via 50 steps of bisection on $T_r \in [0.4, 0.95]$ and verify that it predicts the normal boiling points $T_b$ of all 12 hydrocarbons in `MOLECULES_DB` with MAE $< 1.5\ \mathrm{K}$.''',
        "ex3_code": r'''heading("Exercise 3: Implement It Yourself — Normal Boiling Point Inversion via Bisection")
def estimate_normal_boiling_point_bisection(Tc_K: float, Pc_MPa: float, omega: float, P_target_MPa: float = 0.101325) -> float:
    """Invert Pc * pitzer_vapor_pressure_reduced(Tr, omega) == P_target_MPa for Tb = Tc * Tr."""
    lo, hi = 0.40, 0.95
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if Pc_MPa * foundations.pitzer_vapor_pressure_reduced(mid, omega) < P_target_MPa:
            lo = mid
        else:
            hi = mid
    return float(Tc_K * 0.5 * (lo + hi))

hc_names = [m for m, d in constants.MOLECULES_DB.items() if d["nO"] == 0]
tb_errs = []
for m in hc_names:
    d = constants.MOLECULES_DB[m]
    tb_est = estimate_normal_boiling_point_bisection(d["Tc"], d["Pc"], d["omega"])
    tb_errs.append(abs(tb_est - d["Tb"]))
print(f"12-Hydrocarbon Tb inversion MAE = {np.mean(tb_errs):.3f} K | Max error = {np.max(tb_errs):.3f} K")
assert np.mean(tb_errs) < 1.5''',
        "ex3_takeaway": r'''**Discussion.** Because `pitzer_vapor_pressure_reduced(Tr, omega)` is strictly monotone increasing in $T_r$, bisection solves the equation for $T_r$ to rounding error in 50 halvings. The boiling points obtained for the twelve hydrocarbons differ from the tabulated ones by $0.18\ \mathrm{K}$ on average ($0.31\ \mathrm{K}$ at most); this difference is the error of the correlation, not of the bisection.''',
    },
    {
        "num": r'''07''',
        "slug": r'''07_feature_standardization_and_zero_variance_guards''',
        "title": r'''7. Scaling features, and columns that never change''',
        "hook": r'''Suppose a feature matrix contains a pressure in pascals ($P \sim 10^7\ \mathrm{Pa}$), a temperature in kelvin ($T \sim 500\ \mathrm{K}$), an acentric factor ($\omega \sim 0.2$), and a bath temperature that was never changed during the campaign ($T_{\mathrm{bath}} = 298.15\ \mathrm{K}$). Used as it is, this matrix causes two problems. The columns differ by many orders of magnitude, so the Gram matrix $\mathbf{X}^\top\mathbf{X}$ is badly conditioned and distances between rows are decided by the pressure alone. And standardizing the constant column divides zero by zero and puts `NaN` into every prediction. This lecture covers two reversible scalers, `descriptors.StandardScaler` and `foundations.MinMaxScaler`, and the guard both need for columns of zero variance.''',
        "objectives": [
            r'''Implement and verify reversible zero-mean unit-variance standardization (`descriptors.StandardScaler`) and `[0, 1]` scaling (`foundations.MinMaxScaler`).''',
            r'''Quantify how Z-score standardization reduces the linear least-squares Gram matrix condition number $\kappa(\mathbf{X}^\top\mathbf{X})$ from $> 10^{14}$ to $O(10)$.''',
            r'''Check that constant (zero-variance) sensor columns are safely mapped to $0.0$ without `NaN` or `Inf` division errors.''',
            r'''Verify exact round-trip invertibility `scaler.inverse_transform(scaler.fit_transform(X)) == X` to machine precision.''',
        ],
        "sec1_md": r'''## 1. Principles and governing equations

Given a feature matrix $\mathbf{X} \in \mathbb{R}^{N \times d}$ whose columns have different physical units and scales, two standard affine column transformations map $\mathbf{X}$ into a dimensionless feature space:

### 1.1 Z-Score Standardization (`descriptors.StandardScaler`)
With column sample mean $\mu_j = \frac{1}{N}\sum_{i=1}^N X_{ij}$ and standard deviation $\sigma_j = \sqrt{\frac{1}{N}\sum_{i=1}^N (X_{ij} - \mu_j)^2}$:

$$\tilde{X}_{ij} = \frac{X_{ij} - \mu_j}{s_j}, \qquad s_j = \begin{cases} \sigma_j & \text{if } \sigma_j \ge 10^{-15} \\ 1.0 & \text{if } \sigma_j < 10^{-15}\ (\text{zero-variance guard}) \end{cases} \tag{1.1}$$

Every active column ($\sigma_j \ge 10^{-15}$) satisfies $\frac{1}{N}\sum_i \tilde{X}_{ij} = 0$ and $\frac{1}{N}\sum_i \tilde{X}_{ij}^2 = 1$, while any constant column ($X_{ij} \equiv c_j$) has numerator $X_{ij} - \mu_j = 0$ and denominator $s_j = 1.0 \implies \tilde{X}_{ij} \equiv 0$, with exact inverse $X_{ij} = s_j \tilde{X}_{ij} + \mu_j = c_j$.

### 1.2 `[0, 1]` Min-Max Scaling (`foundations.MinMaxScaler`)
With column minimum $m_j = \min_i X_{ij}$ and span $\Delta_j = \max_i X_{ij} - m_j$:

$$\hat{X}_{ij} = \frac{X_{ij} - m_j}{r_j}, \qquad r_j = \begin{cases} \Delta_j & \text{if } \Delta_j \ge 10^{-15} \\ 1.0 & \text{if } \Delta_j < 10^{-15}\ (\text{zero-span guard}) \end{cases} \tag{1.2}$$''',
        "demo1_code": r'''heading("Demonstration 1: Gram Matrix Condition-Number Collapse via Feature Standardization")
names = list(constants.MOLECULES_DB.keys())
# Features: [Pc in Pa (~2e6..8e6), Tc in K (~190..618), omega (~0.01..0.64)]
X_raw3 = np.array([[constants.MOLECULES_DB[m]["Pc"] * 1e6, constants.MOLECULES_DB[m]["Tc"], constants.MOLECULES_DB[m]["omega"]] for m in names])

sc_std = descriptors.StandardScaler()
X_std3 = sc_std.fit_transform(X_raw3)
sc_mm = foundations.MinMaxScaler()
X_mm3 = sc_mm.fit_transform(X_raw3)

for label, X_mat in [("Raw SI Features [Pa, K, -]", X_raw3), ("MinMax Scaled [0, 1]      ", X_mm3), ("Z-Score Standardized      ", X_std3)]:
    G = X_mat.T @ X_mat
    s_vals = np.linalg.svd(X_mat, compute_uv=False)
    print(f"{label} | sigma_max/sigma_min = {s_vals[0]/s_vals[-1]:12.2e} | cond(X^T X) = {np.linalg.cond(G):12.2e}")

assert np.linalg.cond(X_raw3.T @ X_raw3) > 1e14
assert np.linalg.cond(X_std3.T @ X_std3) < 50.0''',
        "post1_sec2_md": r'''**What Demonstration 1 shows.** In SI units ($P_c \sim 10^6\ \mathrm{Pa}$, $\omega \sim 10^{-1}$) the ratio of the largest to the smallest singular value is $3.2\times 10^7$, and the condition number of the Gram matrix is its square, $1.0\times 10^{15}$: a solution of the normal equations would keep one or two of the sixteen digits of double precision. After standardization the condition number of the Gram matrix is $43$.

---

## 2. Numerical walkthrough

Let us append a 4th column representing a constant isothermal reactor setpoint ($T_{\mathrm{set}} = 298.15\ \mathrm{K}$ across all 16 rows, so $\sigma_4 = 0$ and $\Delta_4 = 0$), and inspect all column statistics and exact round-trip inverse reconstructions (`inverse_transform`) for both `StandardScaler` and `MinMaxScaler`.''',
        "demo2_code": r'''heading("Demonstration 2: Step-by-Step Verification of Zero-Variance Guards & Round-Trip Inverse")
X_with_const = np.column_stack([X_raw3, np.full(len(names), 298.15)])

sc4 = descriptors.StandardScaler().fit(X_with_const)
X_s4 = sc4.transform(X_with_const)
mm4 = foundations.MinMaxScaler().fit(X_with_const)
X_m4 = mm4.transform(X_with_const)

print("StandardScaler mean_ :", np.round(sc4.mean_, 4))
print("StandardScaler scale_:", np.round(sc4.scale_, 4), " (the scale of the constant column 3 is set to 1)")
print("Standardized col means:", np.round(np.mean(X_s4, axis=0), 15))
print("Standardized col stds :", np.round(np.std(X_s4, axis=0), 15))
print("MinMaxScaled col mins :", np.round(np.min(X_m4, axis=0), 15))
print("MinMaxScaled col maxs :", np.round(np.max(X_m4, axis=0), 15))

assert not np.any(np.isnan(X_s4)) and not np.any(np.isnan(X_m4))
assert np.allclose(X_s4[:, 3], 0.0, atol=1e-15) and np.allclose(X_m4[:, 3], 0.0, atol=1e-15)
assert np.allclose(sc4.inverse_transform(X_s4), X_with_const, rtol=1e-13, atol=1e-13)
assert np.allclose(mm4.inverse_transform(X_m4), X_with_const, rtol=1e-13, atol=1e-13)''',
        "post2_sec3_md": r'''**What Demonstration 2 shows.** For active columns $j \in \{0, 1, 2\}$, `StandardScaler` achieves exact mean $0$ and standard deviation $1$, while `MinMaxScaler` achieves exact minimum $0$ and maximum $1$. For the constant column $j = 3$, both scalers map the column to $0.0$ without `NaN`s, and `inverse_transform` restores $298.15\ \mathrm{K}$ identically because $0.0 \times 1.0 + 298.15 = 298.15$.

---

## 3. Worked case study

Why does feature standardization matter for **regularized regression** (Ridge/Lasso) and **nearest-neighbor molecular similarity**? Suppose we predict normal boiling point $T_b$ from $[P_c\ (\mathrm{Pa}),\, T_c\ (\mathrm{K}),\, \omega\ (-)]$ using $L_2$ Ridge regression with penalty $\lambda = 1.0$:
- In **raw SI units**, $\lambda = 1.0$ barely penalizes $w_{P_c} \sim 10^{-6}\ \mathrm{K/Pa}$ ($w_{P_c}^2 \sim 10^{-12}$) while strongly shrinking $w_\omega \sim 100\ \mathrm{K}$ ($w_\omega^2 \sim 10^4$).
- In **standardized coordinates**, $\lambda = 1.0$ penalizes all three physical effects equally on a dimensionless K-per-standard-deviation basis.''',
        "demo3_code": r'''heading("Demonstration 3: Impact of Feature Scaling on Ridge Regression & Nearest-Neighbor Search")
Tb_vec = np.array([constants.MOLECULES_DB[m]["Tb"] for m in names])

# 1. Ridge Regression (lam = 1.0) on Raw SI vs Standardized features:
X_des_raw = np.column_stack([np.ones(len(names)), X_raw3])
X_des_std = np.column_stack([np.ones(len(names)), X_std3])

w_ridge_raw = linear_physics.ridge_regression(X_des_raw, Tb_vec, lam=1.0)
w_ridge_std = linear_physics.ridge_regression(X_des_std, Tb_vec, lam=1.0)
rmse_raw = float(np.sqrt(np.mean((Tb_vec - X_des_raw @ w_ridge_raw) ** 2)))
rmse_std = float(np.sqrt(np.mean((Tb_vec - X_des_std @ w_ridge_std) ** 2)))

print(f"Ridge (lam=1.0) on Raw SI [Pa, K, -]: RMSE = {rmse_raw:6.2f} K | omega weight = {w_ridge_raw[3]:8.3f}")
print(f"Ridge (lam=1.0) on Standardized X   : RMSE = {rmse_std:6.2f} K | standardized weights [Pc, Tc, omega] = {np.round(w_ridge_std[1:], 2)}")

# 2. Nearest neighbour of methane (index 0) with raw SI features and with standardized features:
D2_raw = foundations.all_pairs_squared_distances(X_raw3, X_raw3)
D2_std = foundations.all_pairs_squared_distances(X_std3, X_std3)
np.fill_diagonal(D2_raw, np.inf)
np.fill_diagonal(D2_std, np.inf)
nn_raw = names[int(np.argmin(D2_raw[0]))]
nn_std = names[int(np.argmin(D2_std[0]))]
print(f"Nearest neighbour of methane: raw SI features = {nn_raw} | standardized features = {nn_std}")
assert nn_raw == "1-butanol" and nn_std == "ethane"
assert rmse_std < rmse_raw''',
        "post3_sec4_md": r'''**What Demonstration 3 shows.** With raw SI features the squared distance $\|\mathbf{x}_i - \mathbf{x}_j\|_2^2 = (\Delta P_c)^2 + (\Delta T_c)^2 + (\Delta \omega)^2$ is decided by the critical pressure, whose differences are of order $10^6\ \mathrm{Pa}$: the nearest neighbour of methane is then 1-butanol, the species whose critical pressure happens to be closest. With standardized features it is ethane. The ridge fit with $\lambda = 1$ also depends on the scaling, with an error of $6.86\ \mathrm{K}$ on raw features and $6.61\ \mathrm{K}$ on standardized ones: on raw features the same penalty acts very differently on the three weights, and hardest on that of the acentric factor.

---

## 4. What if: sensitivity to the parameters

Let us sweep the unit multiplier $S_P \in \{10^0, 10^2, 10^4, 10^6, 10^8\}$ applied to the first column ($P_c \times S_P$, corresponding to switching units from $\mathrm{MPa} \to \mathrm{bar} \to \mathrm{kPa} \to \mathrm{Pa} \to \mathrm{cPa}$) and verify that **the predictions of ridge regression on standardized features do not depend on the units**, whereas unstandardized Ridge predictions drift as the unit choice changes.''',
        "demo4_code": r'''heading("Demonstration 4: Unit-Scale Sensitivity Sweep (MPa -> bar -> kPa -> Pa -> cPa)")
scale_factors = [1.0, 1.0e1, 1.0e3, 1.0e6, 1.0e8]
unit_labels   = ["MPa (x1)", "bar (x10)", "kPa (x1e3)", "Pa (x1e6)", "cPa (x1e8)"]
print(f"{'Pressure Unit':14s} | {'cond(X_raw^T X_raw)':>20s} | {'Raw Ridge RMSE [K]':>19s} | {'Std Ridge RMSE [K]':>19s}")
print("-" * 82)
std_preds_ref = X_des_std @ w_ridge_std
for u_lbl, sf in zip(unit_labels, scale_factors):
    X_scaled_unit = X_raw3.copy()
    X_scaled_unit[:, 0] = (X_raw3[:, 0] * 1e-6) * sf
    X_d_raw = np.column_stack([np.ones(len(names)), X_scaled_unit])
    w_r = linear_physics.ridge_regression(X_d_raw, Tb_vec, lam=1.0)
    rmse_r = float(np.sqrt(np.mean((Tb_vec - X_d_raw @ w_r) ** 2)))

    X_s_unit = descriptors.StandardScaler().fit_transform(X_scaled_unit)
    X_d_std = np.column_stack([np.ones(len(names)), X_s_unit])
    w_s = linear_physics.ridge_regression(X_d_std, Tb_vec, lam=1.0)
    preds_s = X_d_std @ w_s
    rmse_s = float(np.sqrt(np.mean((Tb_vec - preds_s) ** 2)))
    print(f"{u_lbl:14s} | {np.linalg.cond(X_scaled_unit.T @ X_scaled_unit):20.2e} | {rmse_r:19.4f} | {rmse_s:19.4f}")
    assert np.allclose(preds_s, std_preds_ref, atol=1e-12)''',
        "post4_inside_md": r'''**What Demonstration 4 shows.** Writing the critical pressure in different units changes the condition number of the raw Gram matrix by twelve orders of magnitude, and changes the ridge fit on raw features in the third digit of its error ($6.8635\ \mathrm{K}$ in MPa, $6.8566\ \mathrm{K}$ in the smaller units). A penalized model fitted to raw features therefore depends on the units in which the data happen to be recorded. After standardization the fit is the same in every unit ($6.6096\ \mathrm{K}$).

---

## Inside the algorithm

Below we inspect `descriptors.StandardScaler` and `foundations.MinMaxScaler` and verify a pure-NumPy implementations side-by-side against both classes to machine precision.''',
        "inside_code": r'''heading("Inside the Algorithm: StandardScaler & MinMaxScaler")
print(show_source(descriptors.StandardScaler))
print(show_source(foundations.MinMaxScaler))

mu_hand = np.mean(X_with_const, axis=0)
std_hand = np.std(X_with_const, axis=0)
scale_hand = np.where(std_hand < 1e-15, 1.0, std_hand)
X_std_hand = (X_with_const - mu_hand) / scale_hand

assert np.allclose(X_std_hand, X_s4, rtol=1e-15, atol=1e-15)
print("by hand vs library StandardScaler max diff:", float(np.max(np.abs(X_std_hand - X_s4))))''',
        "exercises_md": r'''## Exercises

1. **Conceptual & Analytical Verification (Exact Range & Correlation Preservation Under Affine Scaling):** Verify on `X_raw3` that every active column of `X_mm3 = foundations.MinMaxScaler().fit_transform(X_raw3)` has exact minimum `0.0` and exact maximum `1.0` to `< 1e-15`, and prove numerically that the $3\times 3$ Pearson correlation matrix $\mathbf{R}_{\mathrm{corr}}$ is identical whether computed from `X_raw3`, `X_std3`, or `X_mm3`.
2. **Diagnostic Failure-Mode Audit (Calling `transform` Before `fit` & Unguarded `0/0` NaN Propagation):** Verify that calling `StandardScaler().transform(X_raw3)` or `MinMaxScaler().transform(X_raw3)` before `.fit()` raises a `RuntimeError`, and show how a naive 1-line formula `(X - X.mean(axis=0)) / X.std(axis=0)` without the `np.where(std < 1e-15, 1.0, std)` guard corrupts `X_with_const` with `NaN`s.
3. **Implement It Yourself (`RobustMedianIQRScaler`):** Implement a class `RobustMedianIQRScaler` with `.fit(X)`, `.transform(X)`, `.fit_transform(X)`, and `.inverse_transform(X_scaled)` that centers each feature by its column **median** and divides by its column **IQR** ($Q_{75} - Q_{25}$, guarded by `np.where(iqr < 1e-15, 1.0, iqr)`), and verify exact round-trip inversion on `X_with_const`.''',
        "check_code": r'''heading("A first check for the exercises of Lecture 7")
assert np.allclose(np.min(X_mm3, axis=0), 0.0, atol=1e-15)
assert np.allclose(np.max(X_mm3, axis=0), 1.0, atol=1e-15)
print("MinMaxScaler column minima:", np.min(X_mm3, axis=0), "| maxima:", np.max(X_mm3, axis=0))
print("The check passed. Worked solutions to Exercises 1 to 3 are in the solutions notebook of this lecture.")''',
        "ex1_problem": r'''Verify on `X_raw3` that `X_mm3 = foundations.MinMaxScaler().fit_transform(X_raw3)` has exact column minima `0.0` and maxima `1.0`, and verify that the $3\times 3$ Pearson correlation matrix `np.corrcoef(.., rowvar=False)` is invariant across `X_raw3`, `X_std3`, and `X_mm3`.''',
        "ex1_code": r'''heading("Exercise 1: MinMax Bounds & Invariance of Pearson Correlation Matrix Under Positive Affine Scaling")
names = list(constants.MOLECULES_DB.keys())
X_raw3 = np.array([[constants.MOLECULES_DB[m]["Pc"] * 1e6, constants.MOLECULES_DB[m]["Tc"], constants.MOLECULES_DB[m]["omega"]] for m in names])
X_std3 = descriptors.StandardScaler().fit_transform(X_raw3)
X_mm3 = foundations.MinMaxScaler().fit_transform(X_raw3)

print("MinMax column minima:", np.min(X_mm3, axis=0))
print("MinMax column maxima:", np.max(X_mm3, axis=0))
R_raw = np.corrcoef(X_raw3, rowvar=False)
R_std = np.corrcoef(X_std3, rowvar=False)
R_mm  = np.corrcoef(X_mm3, rowvar=False)
print("Max correlation discrepancy ||R_raw - R_mm||_inf =", float(np.max(np.abs(R_raw - R_mm))))
assert np.allclose(np.min(X_mm3, axis=0), 0.0, atol=1e-15)
assert np.allclose(np.max(X_mm3, axis=0), 1.0, atol=1e-15)
assert np.allclose(R_raw, R_std, atol=1e-14) and np.allclose(R_raw, R_mm, atol=1e-14)''',
        "ex1_explain": r'''**Discussion.** For any positive column affine transformation $\tilde{X}_{ij} = a_j X_{ij} + b_j$ ($a_j > 0$), the scale factors $a_j$ cancel identically in the Pearson correlation ratio $\mathrm{Cov}(\tilde{X}_j, \tilde{X}_k)/\sqrt{\mathrm{Var}(\tilde{X}_j)\mathrm{Var}(\tilde{X}_k)}$.''',
        "ex2_problem": r'''Verify that calling `.transform()` before `.fit()` on `StandardScaler` and `MinMaxScaler` raises `RuntimeError`, and show how unguarded division by `np.std(X_with_const, axis=0)` produces `NaN`s that poison downstream matrix multiplication.''',
        "ex2_code": r'''heading("Exercise 2: Unfitted Scaler RuntimeError Guard & Unguarded Zero-Variance NaN Audit")
for scaler_cls in (descriptors.StandardScaler, foundations.MinMaxScaler):
    caught_rt = False
    try:
        scaler_cls().transform(X_raw3)
    except RuntimeError:
        caught_rt = True
    assert caught_rt

X_with_const = np.column_stack([X_raw3, np.full(len(names), 298.15)])
with np.errstate(divide="ignore", invalid="ignore"):
    X_naive_bug = (X_with_const - np.mean(X_with_const, axis=0)) / np.std(X_with_const, axis=0)
print("Unguarded constant column contains NaNs?", bool(np.all(np.isnan(X_naive_bug[:, 3]))))
print("Downstream dot product X_naive_bug @ ones:", (X_naive_bug @ np.ones(4))[:4])
assert np.all(np.isnan(X_naive_bug[:, 3]))''',
        "ex2_explain": r'''**Discussion.** Under IEEE-754 floating-point rules, `0.0 / 0.0 = NaN`, and any arithmetic operation involving `NaN` returns `NaN`—so a single unguarded constant sensor column destroys every row of a matrix-vector prediction `X @ w`.''',
        "ex3_problem": r'''Implement `RobustMedianIQRScaler` centering by column median and scaling by column IQR ($Q_{75} - Q_{25}$, with `1e-15` zero-IQR guard), and verify exact round-trip `inverse_transform` on `X_with_const`.''',
        "ex3_code": r'''heading("Exercise 3: Implement It Yourself — RobustMedianIQRScaler")
class RobustMedianIQRScaler:
    """Outlier-resistant feature scaler using column median and Interquartile Range (IQR)."""
    def __init__(self) -> None:
        self.median_: np.ndarray | None = None
        self.iqr_: np.ndarray | None = None

    def fit(self, X: np.ndarray) -> "RobustMedianIQRScaler":
        arr = np.asarray(X, dtype=float)
        self.median_ = np.median(arr, axis=0)
        q25, q75 = np.percentile(arr, [25.0, 75.0], axis=0)
        span = q75 - q25
        self.iqr_ = np.where(span < 1e-15, 1.0, span)
        return self

    def transform(self, X: np.ndarray) -> np.ndarray:
        return (np.asarray(X, dtype=float) - self.median_) / self.iqr_

    def fit_transform(self, X: np.ndarray) -> np.ndarray:
        return self.fit(X).transform(X)

    def inverse_transform(self, X_scaled: np.ndarray) -> np.ndarray:
        return np.asarray(X_scaled, dtype=float) * self.iqr_ + self.median_

r_sc = RobustMedianIQRScaler()
X_rob = r_sc.fit_transform(X_with_const)
print("Robust-scaled column medians:", np.round(np.median(X_rob, axis=0), 15))
print("Constant column after RobustMedianIQRScaler:", X_rob[:4, 3])
assert np.allclose(np.median(X_rob, axis=0), 0.0, atol=1e-15)
assert np.allclose(r_sc.inverse_transform(X_rob), X_with_const, rtol=1e-13, atol=1e-13)''',
        "ex3_takeaway": r'''**Discussion.** `RobustMedianIQRScaler` combines the $50\%$-breakdown order statistics of Lecture 3 with the zero-span guard of Lecture 7, preventing extreme sensor spikes from compressing the scaled dynamic range of normal operating data.''',
    },
    {
        "num": r'''08''',
        "slug": r'''08_data_leakage_and_extrapolative_validation_splits''',
        "title": r'''8. Data leakage and splits that test extrapolation''',
        "hook": r'''Why do so many published materials-informatics and process-ML models report $R^2 > 0.99$ in cross-validation yet fail when they are used on a new chemical family or next month's catalyst run? Two mistakes are often responsible: **preprocessing leakage** (fitting `StandardScaler` on the full dataset *before* splitting into train and test) and **group/interpolation leakage** (using a random $80/20$ split across a homologous series or autocorrelated time series instead of holding out an entire chemical family or heavy-carbon regime). In this lecture, you will implement leak-free preprocessing (`foundations.leak_free_train_test_scale`) and group holdouts (`foundations.group_holdout_split`).''',
        "objectives": [
            r'''Avoid preprocessing leakage by fitting `StandardScaler` strictly on `X_train` and transforming `X_test` in training coordinates (`foundations.leak_free_train_test_scale`).''',
            r'''Partition multi-family chemical datasets into extrapolative train/test splits using `foundations.group_holdout_split`.''',
            r'''Quantify the physical boiling-point elevation ($+117\ \mathrm{K}$) of held-out hydrogen-bonding alcohols relative to an alkane-trained baseline.''',
            r'''Contrast optimistic random-split interpolation error against true heavy-carbon extrapolation error ($n_{\mathrm{C}} \ge 9$).''',
        ],
        "sec1_md": r'''## 1. Principles and governing equations

### 1.1 Preprocessing Data Leakage vs. Leak-Free Coordinate Transformation
Suppose a dataset $\mathbf{X} \in \mathbb{R}^{N \times d}$ is partitioned into a training set $\mathbf{X}_{\mathrm{train}} \in \mathbb{R}^{N_{\mathrm{tr}} \times d}$ and an out-of-distribution test set $\mathbf{X}_{\mathrm{test}} \in \mathbb{R}^{N_{\mathrm{te}} \times d}$.
- **Leaky Protocol (WRONG):** Computing $\boldsymbol{\mu}_{\mathrm{all}}, \boldsymbol{\sigma}_{\mathrm{all}}$ across $\mathbf{X}_{\mathrm{train}} \cup \mathbf{X}_{\mathrm{test}}$ transmits future/unseen test distribution shifts directly into the training features.
- **Leak-Free Protocol (`foundations.leak_free_train_test_scale`):** Fit the scaler parameters $(\boldsymbol{\mu}_{\mathrm{tr}}, \boldsymbol{\sigma}_{\mathrm{tr}})$ **exclusively on $\mathbf{X}_{\mathrm{train}}$**, then transform both sets using $(\boldsymbol{\mu}_{\mathrm{tr}}, \boldsymbol{\sigma}_{\mathrm{tr}})$:

$$\tilde{\mathbf{X}}_{\mathrm{train}} = \frac{\mathbf{X}_{\mathrm{train}} - \boldsymbol{\mu}_{\mathrm{tr}}}{\boldsymbol{\sigma}_{\mathrm{tr}}}, \qquad \tilde{\mathbf{X}}_{\mathrm{test}} = \frac{\mathbf{X}_{\mathrm{test}} - \boldsymbol{\mu}_{\mathrm{tr}}}{\boldsymbol{\sigma}_{\mathrm{tr}}} \tag{1.1}$$

Notice that $\mathrm{mean}(\tilde{\mathbf{X}}_{\mathrm{train}}) = \mathbf{0}$ and $\mathrm{std}(\tilde{\mathbf{X}}_{\mathrm{train}}) = \mathbf{1}$ identically, whereas $\mathrm{mean}(\tilde{\mathbf{X}}_{\mathrm{test}}) \neq \mathbf{0}$ directly measures how far the test set is shifted relative to the training distribution in units of training standard deviations.''',
        "demo1_code": r'''heading("Demonstration 1: Leaky Pre-Split Scaling vs Leak-Free Train-Only Scaling")
names = list(constants.MOLECULES_DB.keys())
X_all = np.array([[constants.MOLECULES_DB[m]["Mw"], constants.MOLECULES_DB[m]["Tb"], constants.MOLECULES_DB[m]["Pc"]] for m in names])
families = np.array(["alcohol" if constants.MOLECULES_DB[m]["nO"] > 0 else "alkane" for m in names])

split = foundations.group_holdout_split(families, holdout_groups=["alcohol"])
tr_idx, te_idx = split["train_idx"], split["test_idx"]

# Protocol A (LEAKY): fit StandardScaler on all 16 molecules before splitting:
X_leaky_all = descriptors.StandardScaler().fit_transform(X_all)
X_tr_leaky, X_te_leaky = X_leaky_all[tr_idx], X_leaky_all[te_idx]

# Protocol B (LEAK-FREE): fit StandardScaler strictly on the 12 training alkanes:
lf = foundations.leak_free_train_test_scale(X_all[tr_idx], X_all[te_idx])
X_tr_clean, X_te_clean = lf["X_train_scaled"], lf["X_test_scaled"]

print("Leaky X_train column means (not zero: they contain the alcohols)     :", np.round(np.mean(X_tr_leaky, axis=0), 4))
print("Clean X_train column means                                         :", np.round(np.mean(X_tr_clean, axis=0), 15))
print("Clean X_train column stds                                          :", np.round(np.std(X_tr_clean, axis=0), 15))
print("Clean X_test (alcohols) mean in alkane sigma units [Mw, Tb, Pc]     :", np.round(np.mean(X_te_clean, axis=0), 3))

assert np.allclose(np.mean(X_tr_clean, axis=0), 0.0, atol=1e-14)
assert np.allclose(np.std(X_tr_clean, axis=0), 1.0, atol=1e-14)
assert not np.allclose(np.mean(X_tr_leaky, axis=0), 0.0, atol=0.05)''',
        "post1_sec2_md": r'''**What Demonstration 1 shows.** When the scaler is fitted to all 16 species, the high critical pressures of the held-out alcohols ($4.42$ to $8.10\ \mathrm{MPa}$) enter the mean and the standard deviation, and the scaled $P_c$ of the training alkanes then has a mean of $-0.43$ instead of zero: information about the test set has reached the training features. When the scaler is fitted to the alkanes alone (`foundations.leak_free_train_test_scale`), their columns have mean 0 and standard deviation 1, and the alcohols lie on average $3.0$ alkane standard deviations above them in $P_c$, which marks them as outside the range of the training data.

---

## 2. Numerical walkthrough

Let us inspect how `foundations.group_holdout_split(groups, holdout_groups)` partitions `constants.MOLECULES_DB` by chemical family or carbon-chain regime using vectorized set membership `np.isin`, ensuring zero overlap ($\mathrm{train\_idx} \cap \mathrm{test\_idx} = \emptyset$) and complete coverage ($\mathrm{train\_idx} \cup \mathrm{test\_idx} = \{0,\dots,N-1\}$).''',
        "demo2_code": r'''heading("Demonstration 2: Group Holdout Splits by Functional Group and by Carbon-Number Regime")
# Split 1: Hold out functional group 'alcohol'
sp_family = foundations.group_holdout_split(families, holdout_groups=["alcohol"])

# Split 2: Hold out heavy hydrocarbons (nC >= 9: n-nonane, n-decane) to test chain-length extrapolation
nC_arr = np.array([constants.MOLECULES_DB[m]["nC"] for m in names])
sp_heavy = foundations.group_holdout_split(nC_arr, holdout_groups=[9, 10])

print("Family Split -> Train count:", len(sp_family["train_idx"]), "| Test species:", [names[i] for i in sp_family["test_idx"]])
print("Heavy  Split -> Train count:", len(sp_heavy["train_idx"]),  "| Test species:", [names[i] for i in sp_heavy["test_idx"]])

for sp in (sp_family, sp_heavy):
    assert len(np.intersect1d(sp["train_idx"], sp["test_idx"])) == 0
    assert len(sp["train_idx"]) + len(sp["test_idx"]) == len(names)''',
        "post2_sec3_md": r'''**What Demonstration 2 shows.** `foundations.group_holdout_split` constructs deterministic, domain-informed validation splits: `sp_family` tests whether a model trained purely on non-polar alkanes can extrapolate to polar alcohols, while `sp_heavy` tests whether a model trained on $\mathrm{C_1}$–$\mathrm{C_8}$ molecules can extrapolate to heavy $\mathrm{C_9}$–$\mathrm{C_{10}}$ chains.

---

## 3. Worked case study

Let us compare **interpolation vs. extrapolation** on the 10 homologous *n*-alkanes ($\mathrm{C_1}$–$\mathrm{C_{10}}$) when predicting normal boiling point $T_b$ from a naive linear molecular-weight model $T_b = w_0 + w_1 M_w$ versus a physically concave power-law scaling feature $T_b = w_0 + w_1 M_w^{2/3}$:
- **Interpolative Split:** Hold out medium alkanes ($\mathrm{C_5}, \mathrm{C_6}$) in the middle of $\mathrm{C_1}$–$\mathrm{C_{10}}$.
- **Extrapolative Split:** Hold out the heaviest alkanes ($\mathrm{C_9}$ *n*-nonane, $\mathrm{C_{10}}$ *n*-decane) via `group_holdout_split`.''',
        "demo3_code": r'''heading("Demonstration 3: Random/Mid-Chain Interpolation vs Heavy-Alkane Extrapolation Benchmark")
alk_names = ["methane", "ethane", "propane", "n-butane", "n-pentane", "n-hexane", "n-heptane", "n-octane", "n-nonane", "n-decane"]
mw_alk = np.array([constants.MOLECULES_DB[m]["Mw"] for m in alk_names])
tb_alk = np.array([constants.MOLECULES_DB[m]["Tb"] for m in alk_names])
nc_alk = np.array([constants.MOLECULES_DB[m]["nC"] for m in alk_names])

sp_interp = foundations.group_holdout_split(nc_alk, holdout_groups=[5, 6])
sp_extrap = foundations.group_holdout_split(nc_alk, holdout_groups=[9, 10])

for split_lbl, sp in [("Mid-Chain Interpolation (Holdout C5, C6)", sp_interp), ("Heavy-Chain Extrapolation (Holdout C9, C10)", sp_extrap)]:
    tr, te = sp["train_idx"], sp["test_idx"]
    # Linear Mw model:
    X_lin = np.column_stack([np.ones(len(mw_alk)), mw_alk])
    w_lin = linear_physics.ridge_regression(X_lin[tr], tb_alk[tr], lam=0.0)
    rmse_lin = float(np.sqrt(np.mean((tb_alk[te] - X_lin[te] @ w_lin) ** 2)))
    # Surface-scaled Mw^(2/3) model:
    X_pow = np.column_stack([np.ones(len(mw_alk)), mw_alk ** (2.0 / 3.0)])
    w_pow = linear_physics.ridge_regression(X_pow[tr], tb_alk[tr], lam=0.0)
    rmse_pow = float(np.sqrt(np.mean((tb_alk[te] - X_pow[te] @ w_pow) ** 2)))
    print(f"{split_lbl:44s} | Linear Mw RMSE = {rmse_lin:6.2f} K | Physics Mw^(2/3) RMSE = {rmse_pow:5.2f} K")

assert rmse_pow < 0.45 * rmse_lin''',
        "post3_sec4_md": r'''**What Demonstration 3 shows.** For the model that is linear in $M_w$, the error on the two held-out alkanes is $20.4\ \mathrm{K}$ when they are in the middle of the series ($\mathrm{C_5}$, $\mathrm{C_6}$) and $40.1\ \mathrm{K}$ when they are the heaviest ($\mathrm{C_9}$, $\mathrm{C_{10}}$): $T_b(M_w)$ is concave, and a straight line fitted to the lighter alkanes overshoots. The feature $M_w^{2/3}$ has about the right curvature and brings the two errors down to $8.5$ and $17.3\ \mathrm{K}$. With either model the extrapolation error is twice the interpolation error, and a split that tests only interpolation hides it.

---

## 4. What if: sensitivity to the parameters

What happens when we validate a model on an **autocorrelated reactor time series** (e.g., slow catalyst deactivation, sampled 100 times over 10 hours) using a random shuffle split versus a contiguous **forward time-block split** (train on the first 8 hours, test on the last 2)? Let us sweep the polynomial drift degree and compare random-split RMSE against true future-horizon RMSE.''',
        "demo4_code": r'''heading("Demonstration 4: Autocorrelated Reactor Time-Series — Random Split vs Forward Time-Block Split")
t_hr = np.linspace(0.0, 10.0, 100)
# True conversion trajectory with slow exponential catalyst deactivation:
y_conv = 0.85 * np.exp(-0.08 * t_hr) + 0.03 * np.sin(1.5 * t_hr)
time_blocks = (t_hr >= 8.0).astype(int)  # 0 = past (0..8 hr), 1 = future holdout (8..10 hr)
sp_time = foundations.group_holdout_split(time_blocks, holdout_groups=[1])

rng_ts = np.random.default_rng(808)
perm = rng_ts.permutation(100)
rand_tr, rand_te = perm[:80], perm[80:]

print(f"{'Poly Degree p':>13s} | {'Random Split RMSE (Interpolation)':>34s} | {'Time-Block Split RMSE (Future Extrap)':>38s}")
print("-" * 92)
for deg in [1, 2, 3, 5]:
    V_t = linear_physics.polynomial_vandermonde((t_hr - 5.0) / 5.0, degree=deg)
    w_rand = linear_physics.ridge_regression(V_t[rand_tr], y_conv[rand_tr], lam=0.0)
    w_time = linear_physics.ridge_regression(V_t[sp_time["train_idx"]], y_conv[sp_time["train_idx"]], lam=0.0)
    rmse_r = float(np.sqrt(np.mean((y_conv[rand_te] - V_t[rand_te] @ w_rand) ** 2)))
    rmse_t = float(np.sqrt(np.mean((y_conv[sp_time["test_idx"]] - V_t[sp_time["test_idx"]] @ w_time) ** 2)))
    print(f"{deg:13d} | {rmse_r:34.5f} | {rmse_t:38.5f}")

assert rmse_t > 10.0 * rmse_r''',
        "post4_inside_md": r'''**What Demonstration 4 shows.** With a random 80/20 split of a smooth time series, every test point lies between training points a few minutes away, and the polynomial of degree 5 has an error of $0.018$ in the conversion. Tested on the last two hours, which it has not seen, the same polynomial has an error of $0.53$, thirty times larger, and the error grows with the degree from degree 2 upwards. The random split measures interpolation; the forecast is an extrapolation. The record is synthetic.

---

## Inside the algorithm

Below we inspect `foundations.leak_free_train_test_scale` and `foundations.group_holdout_split` and verify a pure-NumPy implementations side-by-side against the library functions.''',
        "inside_code": r'''heading("Inside the Algorithm: leak_free_train_test_scale & group_holdout_split")
print(show_source(foundations.leak_free_train_test_scale))
print(show_source(foundations.group_holdout_split))

X_tr_raw, X_te_raw = X_all[tr_idx], X_all[te_idx]
mu_tr = np.mean(X_tr_raw, axis=0)
std_tr = np.where(np.std(X_tr_raw, axis=0) < 1e-15, 1.0, np.std(X_tr_raw, axis=0))
X_te_hand = (X_te_raw - mu_tr) / std_tr
assert np.allclose(X_te_hand, lf["X_test_scaled"], rtol=1e-15, atol=1e-15)
print("by hand vs library X_test_scaled max diff:", float(np.max(np.abs(X_te_hand - lf["X_test_scaled"]))))''',
        "exercises_md": r'''## Exercises

1. **Conceptual & Analytical Verification (Diagnosing the Hydrogen-Bonding Boiling-Point Shift on Held-Out Alcohols):** Fit an ordinary linear model predicting boiling point $T_b$ from $M_w$ strictly on the 12 non-hydrogen-bonding alkanes (`split['train_idx']`) and evaluate its mean residual $\frac{1}{N_{\mathrm{te}}}\sum_{i \in \mathrm{test}} (T_{b,i}^{\mathrm{exp}} - \hat{T}_{b,i}^{\mathrm{alkane}})$ on the 4 held-out alcohols (`split['test_idx']`), verifying that alcohols boil $> 100\ \mathrm{K}$ higher than alkanes of the same molecular weight due to intermolecular hydrogen bonding.
2. **Diagnostic Failure-Mode Audit (Target Leakage When an Output-Derived Ratio Is Included as an Input Feature):** Suppose an engineer trying to predict normal boiling point $T_b$ accidentally includes the Guldberg ratio $T_b / T_c$ as an input feature alongside $T_c$ (**target leakage**). Demonstrate that this leaky feature matrix achieves near-zero test error even on held-out alcohols, whereas removing the target-leaking column reveals the true out-of-distribution generalization error.
3. **Implement It Yourself (`leave_one_group_out_cv_rmse`):** Implement a function `leave_one_group_out_cv_rmse(X, y, groups, lam=0.0)` that loops over each unique group label $g$, splits $(X, y)$ via `foundations.group_holdout_split(groups, [g])`, scales leak-free via `foundations.leak_free_train_test_scale`, fits `linear_physics.ridge_regression` with an intercept column, and returns the overall out-of-group RMSE across all samples.''',
        "check_code": r'''heading("A first check for the exercises of Lecture 8")
X_tr_mw = np.column_stack([np.ones(len(tr_idx)), X_all[tr_idx, 0]])
w_alk = linear_physics.ridge_regression(X_tr_mw, X_all[tr_idx, 1], lam=0.0)
Tb_pred_alc = np.column_stack([np.ones(len(te_idx)), X_all[te_idx, 0]]) @ w_alk
hbond_shift = float(np.mean(X_all[te_idx, 1] - Tb_pred_alc))
print(f"Mean hydrogen-bonding boiling-point elevation of alcohols over alkane trend = +{hbond_shift:.1f} K")
assert hbond_shift > 100.0
print("The check passed. Worked solutions to Exercises 1 to 3 are in the solutions notebook of this lecture.")''',
        "ex1_problem": r'''Fit an ordinary linear model predicting boiling point $T_b$ from $M_w$ strictly on the 12 alkanes (`split['train_idx']`) and evaluate its residuals on the 4 held-out alcohols (`split['test_idx']`), verifying that alcohols boil $> 100\ \mathrm{K}$ higher than alkanes of the same molecular weight.''',
        "ex1_code": r'''heading("Exercise 1: Quantifying Intermolecular Hydrogen-Bonding Elevation via Family Holdout")
names = list(constants.MOLECULES_DB.keys())
X_all = np.array([[constants.MOLECULES_DB[m]["Mw"], constants.MOLECULES_DB[m]["Tb"]] for m in names])
families = np.array(["alcohol" if constants.MOLECULES_DB[m]["nO"] > 0 else "alkane" for m in names])
split = foundations.group_holdout_split(families, holdout_groups=["alcohol"])
tr_idx, te_idx = split["train_idx"], split["test_idx"]

X_tr = np.column_stack([np.ones(len(tr_idx)), X_all[tr_idx, 0]])
w_alk = linear_physics.ridge_regression(X_tr, X_all[tr_idx, 1], lam=0.0)
Tb_pred_alc = np.column_stack([np.ones(len(te_idx)), X_all[te_idx, 0]]) @ w_alk

for idx_local, g_idx in enumerate(te_idx):
    print(f"{names[g_idx]:10s} (Mw={X_all[g_idx,0]:6.2f}) | Exp Tb = {X_all[g_idx,1]:6.2f} K | Alkane-Trend Pred = {Tb_pred_alc[idx_local]:6.2f} K | H-bond Shift = {X_all[g_idx,1]-Tb_pred_alc[idx_local]:+6.2f} K")
hbond_shift = float(np.mean(X_all[te_idx, 1] - Tb_pred_alc))
print(f"\nMean hydrogen-bonding boiling-point elevation = +{hbond_shift:.2f} K")
assert hbond_shift > 100.0''',
        "ex1_explain": r'''**Discussion.** Methanol ($M_w = 32.04\ \mathrm{g/mol}$) has nearly the same molecular weight as ethane ($M_w = 30.07\ \mathrm{g/mol}$), yet boils at $337.85\ \mathrm{K}$ vs. ethane's $184.55\ \mathrm{K}$ ($148\ \mathrm{K}$ above the trend of the alkanes; the shift falls to $95\ \mathrm{K}$ for 1-butanol, and its mean over the four alcohols is $120\ \mathrm{K}$) because breaking the liquid-phase $\mathrm{O-H\cdots O}$ hydrogen-bond network (~$20\ \mathrm{kJ/mol}$ per H-bond) requires far higher thermal energy $k_B T$ than dispersion forces alone.''',
        "ex2_problem": r'''Demonstrate how accidentally including a target-derived ratio $T_{br} = T_b / T_c$ as an input feature when predicting $T_b$ creates artificial target leakage with $< 15\ \mathrm{K}$ error on held-out alcohols, whereas a legitimate non-leaky feature set $[M_w, T_c, P_c]$ without $n_{\mathrm{O}}$ shows $> 30\ \mathrm{K}$ error.''',
        "ex2_code": r'''heading("Exercise 2: Target-Leakage Audit (Including Tb/Tc When Predicting Tb)")
Mw_v = np.array([constants.MOLECULES_DB[m]["Mw"] for m in names])
Tb_v = np.array([constants.MOLECULES_DB[m]["Tb"] for m in names])
Tc_v = np.array([constants.MOLECULES_DB[m]["Tc"] for m in names])
Pc_v = np.array([constants.MOLECULES_DB[m]["Pc"] for m in names])

# Leaky feature matrix includes log(Tb/Tc) alongside log(Tc) when predicting log(Tb) = log(Tc) + log(Tb/Tc):
X_target_leak = np.column_stack([np.ones(len(names)), np.log(Tc_v), np.log(Tb_v / Tc_v)])
w_tl = linear_physics.ridge_regression(X_target_leak[tr_idx], np.log(Tb_v[tr_idx]), lam=0.0)
Tb_leaky_pred = np.exp(X_target_leak[te_idx] @ w_tl)
rmse_leaky = float(np.sqrt(np.mean((Tb_v[te_idx] - Tb_leaky_pred) ** 2)))

# Clean feature matrix [1, Mw] without target leakage:
X_clean_feat = np.column_stack([np.ones(len(names)), Mw_v])
w_cf = linear_physics.ridge_regression(X_clean_feat[tr_idx], Tb_v[tr_idx], lam=0.0)
rmse_clean = float(np.sqrt(np.mean((Tb_v[te_idx] - X_clean_feat[te_idx] @ w_cf) ** 2)))

print(f"Target-leaking feature set [ln(Tc), ln(Tb/Tc)] alcohol holdout RMSE = {rmse_leaky:8.4e} K (exact target leakage)")
print(f"Non-leaky feature set      [Mw]                alcohol holdout RMSE = {rmse_clean:8.2f} K")
assert rmse_leaky < 1e-10 and rmse_clean > 100.0''',
        "ex2_explain": r'''**Discussion.** Because $T_b = T_c \cdot (T_b / T_c)$, giving a model both $T_c$ and $T_{br} = T_b/T_c$ allows it to approximate the bilinear product $T_c T_{br}$ using the target $T_b$ itself—a classic target-leakage mistake in feature tables.''',
        "ex3_problem": r'''Implement `leave_one_group_out_cv_rmse(X, y, groups, lam=0.0)` using `group_holdout_split`, `leak_free_train_test_scale`, and `ridge_regression`, and evaluate it on the 12 hydrocarbons grouped into 3 carbon-number blocks (`light: C1-C3`, `medium: C4-C6`, `heavy: C7-C10`).''',
        "ex3_code": r'''heading("Exercise 3: Implement It Yourself — leave_one_group_out_cv_rmse")
def leave_one_group_out_cv_rmse(X: np.ndarray, y: np.ndarray, groups: np.ndarray, lam: float = 0.0) -> dict:
    """Compute leak-free Leave-One-Group-Out (LOGO) cross-validation predictions and RMSE."""
    X_mat = np.asarray(X, dtype=float)
    y_vec = np.asarray(y, dtype=float).ravel()
    g_arr = np.asarray(groups)
    y_oof = np.zeros_like(y_vec)
    group_rmses = {}
    for g in np.unique(g_arr):
        sp = foundations.group_holdout_split(g_arr, [g])
        tr, te = sp["train_idx"], sp["test_idx"]
        lf = foundations.leak_free_train_test_scale(X_mat[tr], X_mat[te])
        X_tr_d = np.column_stack([np.ones(len(tr)), lf["X_train_scaled"]])
        X_te_d = np.column_stack([np.ones(len(te)), lf["X_test_scaled"]])
        w = linear_physics.ridge_regression(X_tr_d, y_vec[tr], lam=lam)
        y_oof[te] = X_te_d @ w
        group_rmses[str(g)] = float(np.sqrt(np.mean((y_vec[te] - y_oof[te]) ** 2)))
    return {"overall_rmse": float(np.sqrt(np.mean((y_vec - y_oof) ** 2))), "group_rmses": group_rmses, "y_oof": y_oof}

hc_idx = [i for i, m in enumerate(names) if constants.MOLECULES_DB[m]["nO"] == 0]
X_hc = np.array([[constants.MOLECULES_DB[names[i]]["nC"] ** (2.0/3.0), constants.MOLECULES_DB[names[i]]["omega"]] for i in hc_idx])
y_hc = np.array([constants.MOLECULES_DB[names[i]]["Tb"] for i in hc_idx])
g_hc = np.array(["light" if constants.MOLECULES_DB[names[i]]["nC"] <= 3 else ("med" if constants.MOLECULES_DB[names[i]]["nC"] <= 6 else "heavy") for i in hc_idx])

logo_res = leave_one_group_out_cv_rmse(X_hc, y_hc, g_hc, lam=0.01)
print("LOGO overall RMSE:", f"{logo_res['overall_rmse']:.2f} K | Per-block RMSEs:", logo_res["group_rmses"])
assert logo_res["overall_rmse"] < 25.0''',
        "ex3_takeaway": r'''**Discussion.** Leave-One-Group-Out (LOGO) cross-validation with train-only scaling gives an honest estimate of the error of a model when it is extrapolated across distinct molecular weight regimes or chemical families.''',
    },
    {
        "num": r'''09''',
        "slug": r'''09_molecular_graphs_adjacency_and_shortest_paths''',
        "title": r'''9. Molecules as graphs: adjacency and shortest paths''',
        "hook": r'''Why do *n*-pentane ($T_b = 309.22\ \mathrm{K}$), isopentane ($T_b = 300.99\ \mathrm{K}$), and neopentane ($T_b = 282.65\ \mathrm{K}$) have normal boiling points spanning $26.6\ \mathrm{K}$ even though all three share the exact same chemical formula $\mathrm{C_5H_{12}}$ and molecular weight $72.150\ \mathrm{g/mol}$? Any machine-learning model built solely from elemental composition $(n_{\mathrm{C}}, n_{\mathrm{H}}, n_{\mathrm{O}}, M_w)$ cannot see **constitutional isomers**. To teach a computer how atoms are wired together, we represent a molecule's heavy-atom skeleton as an undirected graph $G = (V, E)$ via its symmetric **adjacency matrix** $\mathbf{A}$ and compute all-pairs topological bond distances $\mathbf{D}$ via the Floyd–Warshall algorithm (`descriptors.shortest_path_distances`).''',
        "objectives": [
            r'''Construct hydrogen-suppressed heavy-atom adjacency matrices $\mathbf{A} \in \{0, 1\}^{N \times N}$ for linear chains (`descriptors.path_graph_adjacency`), star-branched isomers (`descriptors.star_graph_adjacency`), and rings.''',
            r'''Classify primary ($1^\circ$), secondary ($2^\circ$), tertiary ($3^\circ$), and quaternary ($4^\circ$) carbon centers from the vertex degree vector $\mathbf{d} = \mathbf{A}\mathbf{1}$.''',
            r'''Verify the Graph Handshake Lemma $\sum_{i=1}^N d_i = 2|E|$ and acyclic tree bond count $|E| = N - 1$.''',
            r'''Compute exact all-pairs topological shortest-path distance matrices $\mathbf{D}$ in $O(N^3)$ via Floyd–Warshall dynamic programming (`descriptors.shortest_path_distances`).''',
        ],
        "sec1_md": r'''## 1. Principles and governing equations

In chemical graph theory, we represent a molecule's hydrogen-suppressed heavy-atom skeleton ($N = n_{\mathrm{C}} + n_{\mathrm{O}}$ non-hydrogen vertices) as an unweighted, undirected graph $G = (V, E)$ with symmetric $N \times N$ **adjacency matrix** $\mathbf{A}$:

$$A_{ij} = \begin{cases} 1 & \text{if heavy atoms } i \text{ and } j \text{ share a covalent bond } (i, j) \in E \\ 0 & \text{otherwise (with } A_{ii} = 0\text{)} \end{cases} \tag{1.1}$$

The **vertex degree** $d_i$ of atom $i$ counts its bonded heavy-atom neighbors and satisfies the **Handshake Lemma**:

$$d_i = \sum_{j=1}^N A_{ij} = (\mathbf{A}\mathbf{1})_i, \qquad \sum_{i=1}^N d_i = 2|E| \tag{1.2}$$

For any connected acyclic molecule (a tree graph, such as all alkanes $\mathrm{C}_N\mathrm{H}_{2N+2}$ and acyclic alcohols $\mathrm{C}_N\mathrm{H}_{2N+1}\mathrm{OH}$), $|E| = N - 1 \implies \sum_{i=1}^N d_i = 2(N - 1)$, whereas a monocyclic ring (such as cyclohexane or benzene) has $|E| = N \implies \sum_{i=1}^N d_i = 2N$.

To find the minimum number of covalent bonds $D_{ij}$ separating every pair of atoms $(i, j)$, the **Floyd–Warshall dynamic programming algorithm** (`descriptors.shortest_path_distances`) initializes $D_{ii}^{(0)} = 0$, $D_{ij}^{(0)} = 1$ if $A_{ij} > 0$ ($\infty$ otherwise), and relaxes intermediate vertices $k = 1, \dots, N$:

$$D_{ij}^{(k)} = \min\!\left(D_{ij}^{(k-1)},\; D_{ik}^{(k-1)} + D_{kj}^{(k-1)}\right), \qquad k = 1, 2, \dots, N \tag{1.3}$$''',
        "demo1_code": r'''heading("Demonstration 1: Adjacency Matrices & Degree Classification of the Three C5H12 Isomers")
A_npent = descriptors.path_graph_adjacency(5)
# Isopentane (2-methylbutane): 4-carbon chain (0-1-2-3) with methyl carbon (4) attached to C1:
A_isopent = np.pad(descriptors.path_graph_adjacency(4), ((0, 1), (0, 1)))
A_isopent[1, 4] = A_isopent[4, 1] = 1.0
A_neopent = descriptors.star_graph_adjacency(5)

isomers_c5 = [("n-pentane", A_npent, 309.22), ("isopentane", A_isopent, 300.99), ("neopentane", A_neopent, 282.65)]
print(f"{'C5H12 Isomer':12s} | {'Tb [K]':>7s} | {'Degrees d_i':18s} | {'(1°, 2°, 3°, 4°) C counts':26s} | {'sum(d_i) = 2|E|':>15s}")
print("-" * 90)
for name, A_mat, tb_val in isomers_c5:
    deg = np.sum(A_mat, axis=1).astype(int)
    c_types = tuple(int(np.sum(deg == k)) for k in (1, 2, 3, 4))
    print(f"{name:12s} | {tb_val:7.2f} | {str(deg.tolist()):18s} | {str(c_types):26s} | {int(np.sum(deg)):15d}")
    assert np.allclose(A_mat, A_mat.T) and np.allclose(np.diag(A_mat), 0.0)
    assert int(np.sum(deg)) == 2 * (5 - 1)''',
        "post1_sec2_md": r'''**What Demonstration 1 shows.** Every $\mathrm{C_5H_{12}}$ isomer has $N = 5$ carbons and $|E| = 4$ $\mathrm{C-C}$ bonds ($\sum d_i = 8$), yet their carbon Substitution profiles $(1^\circ, 2^\circ, 3^\circ, 4^\circ)$ are uniquely distinguished:
- ***n*-pentane:** 2 primary ($\mathrm{-CH_3}$) and 3 secondary ($\mathrm{-CH_2-}$) carbons $\to (2, 3, 0, 0)$,
- **isopentane:** 3 primary, 1 secondary, and 1 tertiary ($\mathrm{-CH<}$) carbon $\to (3, 1, 1, 0)$,
- **neopentane:** 4 primary and 1 central quaternary ($\mathrm{>C<}$) carbon $\to (4, 0, 0, 1)$.

---

## 2. Numerical walkthrough

Let us trace the Floyd–Warshall shortest-path distance matrices $\mathbf{D}$ for all three $\mathrm{C_5H_{12}}$ isomers using `descriptors.shortest_path_distances(A)` and compare their **graph diameters** $D_{\max} = \max_{i,j} D_{ij}$ (the longest end-to-end carbon chain length in bonds) and average interatomic bond distances.''',
        "demo2_code": r'''heading("Demonstration 2: Floyd-Warshall Shortest-Path Distance Matrices D for C5H12 Isomers")
for name, A_mat, tb_val in isomers_c5:
    D_mat = descriptors.shortest_path_distances(A_mat)
    diam = float(np.max(D_mat))
    half_sum = 0.5 * float(np.sum(D_mat))
    print(f"\n{name} (Tb = {tb_val:.2f} K) | Graph Diameter max(D) = {diam:.0f} bonds | Half-sum 0.5*sum(D) = {half_sum:.1f}:")
    for row in D_mat.astype(int):
        print("  ", row.tolist())

D_np = descriptors.shortest_path_distances(A_npent)
D_ip = descriptors.shortest_path_distances(A_isopent)
D_ne = descriptors.shortest_path_distances(A_neopent)
assert np.max(D_np) == 4.0 and np.max(D_ip) == 3.0 and np.max(D_ne) == 2.0
assert 0.5 * np.sum(D_np) == 20.0 and 0.5 * np.sum(D_ip) == 18.0 and 0.5 * np.sum(D_ne) == 16.0''',
        "post2_sec3_md": r'''**What Demonstration 2 shows.** From *n*-pentane to isopentane to neopentane the diameter of the graph falls from 4 to 3 to 2 bonds, and the half-sum of the distances, $\frac{1}{2}\sum_{i,j} D_{ij}$, from 20 to 18 to 16. A smaller diameter means a more compact molecule with less surface in contact with its neighbours, which is consistent with the fall of the boiling point from $309.22$ to $300.99$ to $282.65\ \mathrm{K}$.

---

## 3. Worked case study

What happens when we compare an **acyclic chain** (*n*-hexane, $\mathrm{C_6H_{14}}$) against a **cyclic ring** (cyclohexane/benzene $\mathrm{C_6}$ ring, $C_6$) and a **bicyclic/bridged cage**? Let us construct the adjacency matrices of 4 distinct 6-heavy-atom topologies (*n*-hexane $P_6$, 2,2-dimethylbutane, cyclohexane ring $C_6$, and star graph $S_6$) and compare their edge counts $|E|$, degree profiles, diameters, and mean topological path lengths.''',
        "demo3_code": r'''heading("Demonstration 3: Comparing 6-Atom Linear, Branched, and Cyclic Ring Topologies")
A_p6 = descriptors.path_graph_adjacency(6)
# 2,2-dimethylbutane (neohexane): 4-carbon chain (0-1-2-3) with two methyls (4, 5) on C1:
A_22dmb = np.pad(descriptors.path_graph_adjacency(4), ((0, 2), (0, 2)))
A_22dmb[1, 4] = A_22dmb[4, 1] = 1.0
A_22dmb[1, 5] = A_22dmb[5, 1] = 1.0
# 6-membered ring C6 (cyclohexane / benzene heavy-atom skeleton):
A_c6 = descriptors.path_graph_adjacency(6)
A_c6[0, 5] = A_c6[5, 0] = 1.0

topologies_6 = [("n-hexane (chain P6)", A_p6), ("2,2-dimethylbutane", A_22dmb), ("C6 ring (benzene/cyclohexane)", A_c6)]
print(f"{'6-Atom Topology':30s} | {'Bonds |E|':>9s} | {'Degrees':20s} | {'Diameter':>8s} | {'0.5*sum(D)':>10s}")
print("-" * 88)
for lbl, A_6 in topologies_6:
    deg_6 = np.sum(A_6, axis=1).astype(int)
    n_bonds = int(np.sum(deg_6)) // 2
    D_6 = descriptors.shortest_path_distances(A_6)
    print(f"{lbl:30s} | {n_bonds:9d} | {str(deg_6.tolist()):20s} | {np.max(D_6):8.0f} | {0.5*np.sum(D_6):10.1f}")

assert int(np.sum(A_c6)) // 2 == 6  # Ring has |E| = N = 6 bonds (1 cycle)
assert np.max(descriptors.shortest_path_distances(A_c6)) == 3.0''',
        "post3_sec4_md": r'''**What Demonstration 3 shows.** Closing the chain of *n*-hexane ($P_6$) into a ring ($C_6$) adds a sixth bond ($|E| = 6$ instead of $N - 1 = 5$; the number of rings is $|E| - N + 1 = 1$), gives every atom the degree 2, and reduces the largest distance in the molecule from 5 bonds to 3.

---

## 4. What if: sensitivity to the parameters

How do the graph diameter $D_{\max}$ and average topological bond distance $\bar{D} = \frac{1}{N(N-1)}\sum_{i \neq j} D_{ij}$ scale with heavy-atom count $N \in \{3, 4, \dots, 12\}$ for **linear chains ($P_N$)** versus **maximally branched star graphs ($S_N$)**? Let us run a comparative sweep across $N = 3\dots 12$.''',
        "demo4_code": r'''heading("Demonstration 4: Scaling of Diameter & Mean Bond Distance Across N = 3..12 (Path P_N vs Star S_N)")
print(f"{'N atoms':>7s} | {'Diam(P_N)':>9s} | {'Mean D(P_N)':>12s} | {'Exact (N+1)/3':>14s} | {'Diam(S_N)':>9s} | {'Mean D(S_N)':>12s} | {'Exact 2-2/N':>12s}")
print("-" * 88)
for n_v in range(3, 13):
    D_p = descriptors.shortest_path_distances(descriptors.path_graph_adjacency(n_v))
    D_s = descriptors.shortest_path_distances(descriptors.star_graph_adjacency(n_v))
    mean_p = float(np.sum(D_p)) / (n_v * (n_v - 1))
    mean_s = float(np.sum(D_s)) / (n_v * (n_v - 1))
    print(f"{n_v:7d} | {np.max(D_p):9.0f} | {mean_p:12.5f} | {(n_v+1.0)/3.0:14.5f} | {np.max(D_s):9.0f} | {mean_s:12.5f} | {2.0 - 2.0/n_v:12.5f}")
    assert np.isclose(mean_p, (n_v + 1.0) / 3.0, rtol=1e-14)
    assert np.isclose(mean_s, 2.0 - 2.0 / n_v, rtol=1e-14)''',
        "post4_inside_md": r'''**What Demonstration 4 shows.** For a chain $P_N$ the diameter is $N - 1$ and the mean distance between two atoms is $(N + 1)/3$; both grow without limit. For a star $S_N$ the diameter is 2 for every $N \ge 3$ and the mean distance is $2 - 2/N$, which stays below 2.

---

## Inside the algorithm

Below we inspect `descriptors.path_graph_adjacency`, `descriptors.star_graph_adjacency`, and `descriptors.shortest_path_distances`, and verify that for connected graphs of diameter $\le N-1$, the $(i, j)$ entry of $\mathbf{D}$ matches the smallest matrix power $m$ for which $(\mathbf{A}^m)_{ij} > 0$.''',
        "inside_code": r'''heading("Inside the Algorithm: Floyd-Warshall vs Matrix Powers of Adjacency Matrix A^m")
print(show_source(descriptors.shortest_path_distances))

A_test = A_isopent
D_fw = descriptors.shortest_path_distances(A_test)
# Reconstruct shortest paths via powers of A: D_ij = min { m >= 0 : (A^m)_{ij} > 0 }
n_t = A_test.shape[0]
D_pow = np.full((n_t, n_t), np.inf)
np.fill_diagonal(D_pow, 0.0)
A_m = np.eye(n_t)
for m in range(1, n_t):
    A_m = A_m @ A_test
    D_pow = np.where((D_pow == np.inf) & (A_m > 0), float(m), D_pow)

print("by hand (matrix powers A^m) D:\n", D_pow.astype(int))
print("library (Floyd-Warshall)    D:\n", D_fw.astype(int))
assert np.allclose(D_pow, D_fw, atol=1e-15)''',
        "exercises_md": r'''## Exercises

1. **Conceptual & Analytical Verification (Benzene $C_6$ Cycle Graph Shortest Paths & Wiener Sum):** Construct the $6\times 6$ heavy-atom adjacency matrix $\mathbf{A}_{\mathrm{benz}}$ of **benzene** ($\mathrm{C_6H_6}$, a 6-membered cycle graph $C_6$), compute its shortest-path distance matrix via `descriptors.shortest_path_distances`, and verify that every carbon has degree $2$, graph diameter $3$, and total pair-distance half-sum $\frac{1}{2}\sum_{i,j} D_{ij} = 27$.
2. **Diagnostic Failure-Mode Audit (Disconnected Multi-Molecule Graph & Infinite Distance Detection):** Construct a $5\times 5$ block-diagonal adjacency matrix representing a **binary mixture** of one propane molecule ($P_3$, vertices $0, 1, 2$) and one ethane molecule ($P_2$, vertices $3, 4$) with no covalent bond between them. Show that `descriptors.shortest_path_distances(A_mix)` produces `np.inf` for all intermolecular atom pairs between component 1 and component 2, providing an automatic connectivity test `np.all(np.isfinite(D))`.
3. **Implement It Yourself (`count_alkane_ch_bonds_from_adjacency`):** For any saturated acyclic alkane heavy-atom adjacency matrix $\mathbf{A} \in \{0, 1\}^{N \times N}$, each carbon atom $i$ has valence $4$, so its attached hydrogen count is $n_{\mathrm{H},i} = 4 - d_i$. Implement `count_alkane_ch_bonds_from_adjacency(A)` returning the per-carbon hydrogen vector $\mathbf{n}_{\mathrm{H}}$ and total hydrogen count $N_{\mathrm{H}} = \sum_i (4 - d_i)$, and verify across all three $\mathrm{C_5H_{12}}$ isomers that $\sum_i n_{\mathrm{H},i} = 2N + 2 = 12$ identically.''',
        "check_code": r'''heading("A first check for the exercises of Lecture 9")
A_benz = descriptors.path_graph_adjacency(6)
A_benz[0, 5] = A_benz[5, 0] = 1.0
D_benz = descriptors.shortest_path_distances(A_benz)
w_benz = 0.5 * float(np.sum(D_benz))
print(f"Benzene (C6 ring): all degrees = {np.sum(A_benz, axis=1).astype(int)} | diameter = {np.max(D_benz):.0f} | Wiener index = {w_benz:.1f}")
assert np.all(np.sum(A_benz, axis=1) == 2.0) and np.max(D_benz) == 3.0 and w_benz == 27.0
print("The check passed. Worked solutions to Exercises 1 to 3 are in the solutions notebook of this lecture.")''',
        "ex1_problem": r'''Construct the $6\times 6$ heavy-atom adjacency matrix $\mathbf{A}_{\mathrm{benz}}$ of benzene ($\mathrm{C_6H_6}$, cycle graph $C_6$), compute its shortest-path distance matrix via `descriptors.shortest_path_distances`, and verify that every carbon has degree $2$, graph diameter $3$, and half-sum $\frac{1}{2}\sum_{i,j} D_{ij} = 27$.''',
        "ex1_code": r'''heading("Exercise 1: Benzene (C6 Cycle Graph) Shortest Paths & Distance Half-Sum")
A_benz = descriptors.path_graph_adjacency(6)
A_benz[0, 5] = A_benz[5, 0] = 1.0  # close the 6-membered aromatic ring
D_benz = descriptors.shortest_path_distances(A_benz)
w_benz = 0.5 * float(np.sum(D_benz))
print("Benzene shortest-path distance matrix D_benz:\n", D_benz.astype(int))
print(f"Degrees = {np.sum(A_benz, axis=1).astype(int)} | Diameter = {np.max(D_benz):.0f} | Half-sum W(C6) = {w_benz:.1f}")
assert np.all(np.sum(A_benz, axis=1) == 2.0)
assert np.max(D_benz) == 3.0 and w_benz == 27.0''',
        "ex1_explain": r'''**Discussion.** For each of the 6 equivalent carbons in benzene ($C_6$), the distances to the 6 vertices around the ring are $[0, 1, 2, 3, 2, 1]$ (ortho $= 1$, meta $= 2$, para $= 3$), whose sum is $9$. Multiplying by $6$ vertices and dividing by $2$ yields $W(C_6) = \frac{1}{2}(6 \times 9) = 27$.''',
        "ex2_problem": r'''Construct a $5\times 5$ disconnected block-diagonal adjacency matrix for a propane + ethane mixture and verify that `descriptors.shortest_path_distances` returns `np.inf` between disconnected components.''',
        "ex2_code": r'''heading("Exercise 2: Disconnected Molecular Graph Detection via Infinite Shortest Paths")
A_mix = np.zeros((5, 5), dtype=float)
A_mix[:3, :3] = descriptors.path_graph_adjacency(3)  # Propane (0-1-2)
A_mix[3:, 3:] = descriptors.path_graph_adjacency(2)  # Ethane  (3-4)
D_mix = descriptors.shortest_path_distances(A_mix)
print("Disconnected mixture shortest-path matrix D_mix:\n", D_mix)
is_connected = bool(np.all(np.isfinite(D_mix)))
print("Is graph single connected molecule?", is_connected)
assert not is_connected
assert np.all(np.isfinite(D_mix[:3, :3])) and np.all(np.isfinite(D_mix[3:, 3:]))
assert np.all(np.isinf(D_mix[:3, 3:]))''',
        "ex2_explain": r'''**Discussion.** Because no path of covalent bonds connects vertices $\{0, 1, 2\}$ to $\{3, 4\}$, Floyd–Warshall relaxation leaves the off-diagonal block $D_{ij} = \infty$, providing a rigorous graph-connectivity check `np.all(np.isfinite(D))`.''',
        "ex3_problem": r'''Implement `count_alkane_ch_bonds_from_adjacency(A)` using carbon tetravalency $n_{\mathrm{H},i} = 4 - d_i$ and prove mathematically and numerically that $\sum_{i=1}^N n_{\mathrm{H},i} = 2N + 2$ for every tree isomer of $\mathrm{C_5H_{12}}$.''',
        "ex3_code": r'''heading("Exercise 3: Implement It Yourself — Valence Hydrogen Counter from Heavy-Atom Adjacency")
def count_alkane_ch_bonds_from_adjacency(A: np.ndarray) -> dict:
    """Compute per-carbon hydrogen counts n_H = 4 - deg and total H count for an acyclic alkane."""
    adj = np.asarray(A, dtype=float)
    deg = np.sum(adj > 0.0, axis=1).astype(int)
    n_H_vec = 4 - deg
    return {"deg": deg, "n_H_per_carbon": n_H_vec, "total_H": int(np.sum(n_H_vec))}

A_npent = descriptors.path_graph_adjacency(5)
A_isopent = np.pad(descriptors.path_graph_adjacency(4), ((0, 1), (0, 1)))
A_isopent[1, 4] = A_isopent[4, 1] = 1.0
A_neopent = descriptors.star_graph_adjacency(5)

for name, A_m in [("n-pentane", A_npent), ("isopentane", A_isopent), ("neopentane", A_neopent)]:
    res = count_alkane_ch_bonds_from_adjacency(A_m)
    print(f"{name:12s} | C-H counts per carbon = {res['n_H_per_carbon'].tolist()} | Total H = {res['total_H']}")
    assert res["total_H"] == 2 * 5 + 2 == 12''',
        "ex3_takeaway": r'''**Discussion.** By the Handshake Lemma on any acyclic tree graph ($|E| = N - 1$), summing $n_{\mathrm{H},i} = 4 - d_i$ over $N$ tetravalent carbons yields $\sum_{i=1}^N (4 - d_i) = 4N - 2|E| = 4N - 2(N-1) = 2N + 2$ regardless of branching.''',
    },
    {
        "num": r'''10''',
        "slug": r'''10_topological_and_spectral_graph_descriptors''',
        "title": r'''10. Topological and spectral descriptors''',
        "hook": r'''An $N \times N$ adjacency matrix $\mathbf{A}$ changes its entries if we simply renumber the carbon atoms from right-to-left instead of left-to-right. To feed molecular structure into a regression or classification model, we need **permutation-invariant graph descriptors**—scalar numbers that depend only on the intrinsic bond topology and never on arbitrary atom numbering. In this lecture, you will compute five classic chemoinformatics invariants via `descriptors.graph_topological_descriptors`: Harry Wiener's 1947 alkane boiling-point path number $W(G)$, the First and Second Zagreb indices ($M_1, M_2$), Milan Randić's 1975 branching index $\chi(G)$, and Miroslav Fiedler's graph Laplacian algebraic connectivity $\lambda_2(\mathbf{L})$.''',
        "objectives": [
            r'''Compute the Wiener index $W(G)$, First and Second Zagreb indices ($M_1, M_2$), and Randić connectivity index $\chi(G)$ via `descriptors.graph_topological_descriptors`.''',
            r'''Verify exact closed-form graph theorems for $N$-atom linear chains $P_N$ and star isomers $S_N$: $W(P_N) = N(N^2-1)/6$ and $W(S_N) = (N-1)^2$.''',
            r'''Construct the symmetric positive semi-definite Graph Laplacian $\mathbf{L} = \mathrm{diag}(\mathbf{d}) - \mathbf{A}$ and verify $\lambda_1(\mathbf{L}) = 0$ and Fiedler connectivity $\lambda_2(\mathbf{L}) > 0$.''',
            r'''Check that $(W, M_1, M_2, \chi, \lambda_2)$ are strictly invariant under arbitrary vertex permutations $\mathbf{P}\mathbf{A}\mathbf{P}^\top$.''',
        ],
        "sec1_md": r'''## 1. Principles and governing equations

Given a connected molecular graph $G = (V, E)$ with heavy-atom adjacency matrix $\mathbf{A} \in \{0,1\}^{N \times N}$, degree vector $\mathbf{d} = \mathbf{A}\mathbf{1}$, and Floyd–Warshall shortest-path matrix $\mathbf{D}$, `descriptors.graph_topological_descriptors` computes five foundational invariants:

1. **Wiener Path Number (Wiener, *J. Am. Chem. Soc.* 1947):**
   $$W(G) = \frac{1}{2}\sum_{i=1}^N \sum_{j=1}^N D_{ij} \tag{1.1}$$
2. **First & Second Zagreb Indices (Gutman & Trinajstić, 1972):**
   $$M_1(G) = \sum_{i=1}^N d_i^2, \qquad M_2(G) = \sum_{(i,j)\in E} d_i\,d_j \tag{1.2}$$
3. **Randić Branching Connectivity Index (Randić, *J. Am. Chem. Soc.* 1975):**
   $$\chi(G) = \sum_{(i,j)\in E} \frac{1}{\sqrt{d_i\,d_j}} \tag{1.3}$$
4. **Graph Laplacian & Fiedler Algebraic Connectivity (Fiedler, 1973):**
   $$\mathbf{L} = \mathrm{diag}(\mathbf{d}) - \mathbf{A} \implies \mathbf{x}^\top\mathbf{L}\mathbf{x} = \sum_{(i,j)\in E} (x_i - x_j)^2 \ge 0 \tag{1.4}$$
   Because $\mathbf{L}\mathbf{1} = \mathbf{d} - \mathbf{A}\mathbf{1} = \mathbf{0}$, the smallest eigenvalue is identically $\lambda_1(\mathbf{L}) = 0$, and the second-smallest eigenvalue $\lambda_2(\mathbf{L}) > 0$ (the **Fiedler value**) quantifies how tightly connected the molecular skeleton is.''',
        "demo1_code": r'''heading("Demonstration 1: Complete Topological & Spectral Invariant Table for C5H12 Isomers")
A_npent = descriptors.path_graph_adjacency(5)
A_isopent = np.pad(descriptors.path_graph_adjacency(4), ((0, 1), (0, 1)))
A_isopent[1, 4] = A_isopent[4, 1] = 1.0
A_neopent = descriptors.star_graph_adjacency(5)

d_n = descriptors.graph_topological_descriptors(A_npent)
d_i = descriptors.graph_topological_descriptors(A_isopent)
d_s = descriptors.graph_topological_descriptors(A_neopent)

print(f"{'C5H12 Isomer':12s} | {'Tb [K]':>7s} | {'Wiener W':>8s} | {'Zagreb M1':>9s} | {'Zagreb M2':>9s} | {'Randic chi':>10s} | {'Fiedler lam2':>12s}")
print("-" * 82)
for name, tb, d in [("n-pentane", 309.22, d_n), ("isopentane", 300.99, d_i), ("neopentane", 282.65, d_s)]:
    print(f"{name:12s} | {tb:7.2f} | {d['wiener_index']:8.1f} | {d['zagreb_m1']:9.1f} | {d['zagreb_m2']:9.1f} | {d['randic_index']:10.4f} | {d['fiedler_value']:12.4f}")

assert d_n["wiener_index"] > d_i["wiener_index"] > d_s["wiener_index"]
assert d_n["randic_index"] > d_i["randic_index"] > d_s["randic_index"]
assert d_n["zagreb_m1"] < d_i["zagreb_m1"] < d_s["zagreb_m1"]
assert d_n["fiedler_value"] < d_i["fiedler_value"] < d_s["fiedler_value"]''',
        "post1_sec2_md": r'''**What Demonstration 1 shows.** Each of the five descriptors orders the three isomers of pentane in the order of their branching:
- the Wiener index and the Randić index *decrease* with branching ($W$: 20, 18, 16; $\chi$: 2.4142, 2.2701, 2.0000), as the boiling point does;
- the two Zagreb indices and the algebraic connectivity *increase* with branching ($M_1$: 14, 16, 20; $\lambda_2$: 0.3820, 0.5188, 1.0000).

---

## 2. Numerical walkthrough

Let us verify the exact analytical graph-theory formulas for linear path graphs $P_N$ ($N \ge 3$) and star graphs $S_N$ ($N \ge 4$):
- **Linear chain $P_N$:** $W(P_N) = \frac{N(N^2-1)}{6}$, $M_1(P_N) = 4N - 6$, $M_2(P_N) = 4(N - 2)$, $\chi(P_N) = \sqrt{2} + \frac{N-3}{2}$.
- **Star isomer $S_N$:** $W(S_N) = (N-1)^2$, $M_1(S_N) = N(N-1)$, $M_2(S_N) = (N-1)^2$, $\chi(S_N) = \sqrt{N-1}$, $\lambda_2(S_N) = 1.0$.''',
        "demo2_code": r'''heading("Demonstration 2: Verifying Exact Analytical Graph Theorems for Linear P_N and Star S_N")
print(f"{'N':>2s} | {'W(P_N)':>7s} {'N(N^2-1)/6':>10s} | {'M1(P_N)':>7s} {'4N-6':>5s} | {'chi(P_N)':>8s} {'Exact':>8s} | {'W(S_N)':>7s} {'(N-1)^2':>7s} | {'lam2(S_N)':>9s}")
print("-" * 88)
for n_c in range(4, 11):
    dp = descriptors.graph_topological_descriptors(descriptors.path_graph_adjacency(n_c))
    ds = descriptors.graph_topological_descriptors(descriptors.star_graph_adjacency(n_c))
    w_p_ex = n_c * (n_c ** 2 - 1) / 6.0
    m1_p_ex = 4.0 * n_c - 6.0
    chi_p_ex = np.sqrt(2.0) + 0.5 * (n_c - 3.0)
    w_s_ex = (n_c - 1.0) ** 2
    print(f"{n_c:2d} | {dp['wiener_index']:7.1f} {w_p_ex:10.1f} | {dp['zagreb_m1']:7.1f} {m1_p_ex:5.1f} | {dp['randic_index']:8.4f} {chi_p_ex:8.4f} | {ds['wiener_index']:7.1f} {w_s_ex:7.1f} | {ds['fiedler_value']:9.4f}")
    assert np.isclose(dp["wiener_index"], w_p_ex, rtol=1e-14)
    assert np.isclose(dp["zagreb_m1"], m1_p_ex, rtol=1e-14)
    assert np.isclose(dp["randic_index"], chi_p_ex, rtol=1e-14)
    assert np.isclose(ds["wiener_index"], w_s_ex, rtol=1e-14)
    assert np.isclose(ds["fiedler_value"], 1.0, rtol=1e-13)''',
        "post2_sec3_md": r'''**What Demonstration 2 shows.** For chains and stars of 4 to 10 atoms, the values computed by `descriptors.graph_topological_descriptors` agree with the exact formulas in every printed digit; the assertions at the end of the cell check the agreement to rounding error.

---

## 3. Worked case study

A critical requirement of any molecular descriptor is **atom-numbering (graph isomorphism) invariance**: if two chemists draw the same isopentane molecule with different carbon atom labels $\pi \in S_N$ (transforming $\mathbf{A} \to \mathbf{P}\mathbf{A}\mathbf{P}^\top$ where $\mathbf{P}$ is a permutation matrix), the descriptor vector $[W, M_1, M_2, \chi, \lambda_2]$ must remain **100% unchanged** even though $\mathbf{A}$ itself changes. Let us test this across 10 random atom-numbering permutations of isopentane.''',
        "demo3_code": r'''heading("Demonstration 3: Checking Invariance Under Relabelling of the Atoms, P @ A @ P^T")
rng_perm = np.random.default_rng(1010)
ref_desc = descriptors.graph_topological_descriptors(A_isopent)
keys_check = ["wiener_index", "zagreb_m1", "zagreb_m2", "randic_index", "fiedler_value"]

max_perm_diff = 0.0
for trial in range(10):
    p_idx = rng_perm.permutation(5)
    P_mat = np.eye(5)[p_idx]
    A_perm = P_mat @ A_isopent @ P_mat.T
    d_perm = descriptors.graph_topological_descriptors(A_perm)
    for k in keys_check:
        max_perm_diff = max(max_perm_diff, abs(d_perm[k] - ref_desc[k]))
    assert np.allclose(d_perm["laplacian_eigenvalues"], ref_desc["laplacian_eigenvalues"], atol=1e-14)

print("Original A_isopent row 0 :", A_isopent[0].astype(int).tolist())
print("Permuted A_perm    row 0 :", A_perm[0].astype(int).tolist(), " (different entries)")
print(f"Max descriptor difference across 10 random atom relabelings = {max_perm_diff:.2e}")
assert max_perm_diff < 1e-14''',
        "post3_sec4_md": r'''**What Demonstration 3 shows.** Renumbering the atoms changes the entries of $\mathbf{A}$ but not the graph. The path and edge sums $W$, $M_1$, $M_2$ and $\chi$ do not depend on the numbering, and the eigenvalues of $\mathbf{P}\mathbf{L}\mathbf{P}^\top$ are those of $\mathbf{L}$; over ten random renumberings the descriptors agree to $7\times 10^{-16}$.

---

## 4. What if: sensitivity to the parameters

Let us explore all **5 constitutional isomers of hexane ($\mathrm{C_6H_{14}}$)**—*n*-hexane, 2-methylpentane (isohexane), 3-methylpentane, 2,3-dimethylbutane (diisopropyl), and 2,2-dimethylbutane (neohexane)—and check how Wiener index $W$, Randić index $\chi$, and Fiedler algebraic connectivity $\lambda_2$ resolve the 5 distinct topologies.''',
        "demo4_code": r'''heading("Demonstration 4: Resolving All 5 Constitutional Isomers of Hexane (C6H14)")
def make_adj(n: int, edges: list[tuple[int, int]]) -> np.ndarray:
    A = np.zeros((n, n), dtype=float)
    for u, v in edges:
        A[u, v] = A[v, u] = 1.0
    return A

hexane_isomers = [
    ("n-hexane (Tb=341.9K)",            make_adj(6, [(0,1),(1,2),(2,3),(3,4),(4,5)])),
    ("3-methylpentane (Tb=336.4K)",     make_adj(6, [(0,1),(1,2),(2,3),(3,4),(2,5)])),
    ("2-methylpentane (Tb=333.4K)",     make_adj(6, [(0,1),(1,2),(2,3),(3,4),(1,5)])),
    ("2,3-dimethylbutane (Tb=331.1K)",  make_adj(6, [(0,1),(1,2),(2,3),(1,4),(2,5)])),
    ("2,2-dimethylbutane (Tb=322.9K)",  make_adj(6, [(0,1),(1,2),(2,3),(1,4),(1,5)])),
]
print(f"{'C6H14 Isomer':32s} | {'W':>5s} | {'M1':>5s} | {'M2':>5s} | {'Randic chi':>10s} | {'Fiedler lam2':>12s}")
print("-" * 82)
w_vals, fiedler_vals = [], []
for label, A_hex in hexane_isomers:
    d_h = descriptors.graph_topological_descriptors(A_hex)
    w_vals.append(d_h["wiener_index"])
    fiedler_vals.append(d_h["fiedler_value"])
    print(f"{label:32s} | {d_h['wiener_index']:5.1f} | {d_h['zagreb_m1']:5.1f} | {d_h['zagreb_m2']:5.1f} | {d_h['randic_index']:10.4f} | {d_h['fiedler_value']:12.4f}")

assert len(set(np.round(fiedler_vals, 6))) == 5  # Fiedler eigenvalue uniquely distinguishes all 5 C6H14 isomers''',
        "post4_inside_md": r'''**What Demonstration 4 shows.** The Wiener index, the Randić index and the algebraic connectivity each take five different values for the five isomers of hexane, so any one of them tells the isomers apart. The first Zagreb index does not: 3-methylpentane and 2-methylpentane both have $M_1 = 20$, because they have the same set of atom degrees, and it is $M_2$ (19 against 18) that separates them. A descriptor that separates isomers does not have to order them as their boiling points; Figure 10.2 compares the two orders.

---

## Inside the algorithm

Below we inspect `descriptors.graph_topological_descriptors` and verify a pure-NumPy Graph Laplacian and invariant calculation side-by-side against the library implementation.''',
        "inside_code": r'''heading("Inside the Algorithm: descriptors.graph_topological_descriptors")
print(show_source(descriptors.graph_topological_descriptors))

deg_hand = np.sum(A_isopent, axis=1)
L_hand = np.diag(deg_hand) - A_isopent
eigs_hand = np.linalg.eigvalsh(L_hand)
d_lib = descriptors.graph_topological_descriptors(A_isopent)
print("by hand Laplacian eigenvalues:", np.round(eigs_hand, 6))
print("library Laplacian eigenvalues:", np.round(d_lib["laplacian_eigenvalues"], 6))
assert np.allclose(eigs_hand, d_lib["laplacian_eigenvalues"], atol=1e-14)''',
        "exercises_md": r'''## Exercises

1. **Conceptual & Analytical Verification (Exact Fiedler Spectral Theorem for Linear Chains $P_N$):** Verify across all linear chain lengths $N \in \{3, 4, \dots, 12\}$ that the Laplacian Fiedler algebraic connectivity $\lambda_2(P_N)$ computed by `descriptors.graph_topological_descriptors` matches the exact discrete Neumann cosine eigenvalue theorem $\lambda_2(P_N) = 2\left(1 - \cos(\pi / N)\right)$ to machine precision ($< 10^{-13}$).
2. **Diagnostic Failure-Mode Audit (Non-Symmetric Directed Matrix Guard & Disconnected Zero Fiedler Value):** Verify that passing an asymmetric matrix $\mathbf{A} \neq \mathbf{A}^\top$ to `descriptors.graph_topological_descriptors` raises a `ValueError`, and prove on a disconnected 2-component graph that the Fiedler eigenvalue vanishes ($\lambda_2(\mathbf{L}) = 0.0$) because the multiplicity of the $0$ eigenvalue of $\mathbf{L}$ equals the number of connected components.
3. **Implement It Yourself (`hosoya_wiener_polarity_descriptors`):** Implement a function `wiener_polarity_and_balaban_j(A)` for any connected acyclic tree graph that computes:
   - the **Wiener polarity number** $p_3(G) = \frac{1}{2}\sum_{i,j} \mathbb{I}(D_{ij} == 3)$ (the number of atom pairs separated by exactly 3 bonds, which Wiener 1947 paired with $W$ to predict alkane boiling points), and
   - the **distance-sum vector** $s_i = \sum_{j=1}^N D_{ij}$ and **Balaban distance connectivity index** $J(G) = \frac{|E|}{\mu + 1}\sum_{(i,j)\in E} (s_i s_j)^{-1/2}$ (with cyclomatic number $\mu = |E| - N + 1 = 0$ for trees),
   and verify that $(W, p_3, J)$ distinguishes all three $\mathrm{C_5H_{12}}$ isomers.''',
        "check_code": r'''heading("A first check for the exercises of Lecture 10")
for n_c in range(3, 13):
    d_p = descriptors.graph_topological_descriptors(descriptors.path_graph_adjacency(n_c))
    lam2_exact = 2.0 * (1.0 - np.cos(np.pi / n_c))
    assert np.isclose(d_p["fiedler_value"], lam2_exact, rtol=1e-13, atol=1e-13)
print("Exact path-graph Fiedler eigenvalue theorem lambda_2 = 2(1 - cos(pi/N)) verified for N = 3..12.")
print("The check passed. Worked solutions to Exercises 1 to 3 are in the solutions notebook of this lecture.")''',
        "ex1_problem": r'''Verify across all linear chain lengths $N \in \{3, 4, \dots, 12\}$ that the Laplacian Fiedler algebraic connectivity $\lambda_2(P_N)$ matches the exact spectral theorem $\lambda_2(P_N) = 2(1 - \cos(\pi / N))$ to $< 10^{-13}$.''',
        "ex1_code": r'''heading("Exercise 1: Exact Path-Graph Laplacian Fiedler Eigenvalue Theorem lambda_2 = 2(1 - cos(pi/N))")
for n_c in range(3, 13):
    d_p = descriptors.graph_topological_descriptors(descriptors.path_graph_adjacency(n_c))
    lam2_exact = 2.0 * (1.0 - np.cos(np.pi / n_c))
    err = abs(d_p["fiedler_value"] - lam2_exact)
    print(f"N = {n_c:2d} | Computed lambda_2 = {d_p['fiedler_value']:.10f} | Exact 2(1-cos(pi/N)) = {lam2_exact:.10f} | |diff| = {err:.2e}")
    assert np.isclose(d_p["fiedler_value"], lam2_exact, rtol=1e-13, atol=1e-13)''',
        "ex1_explain": r'''**Discussion.** The graph Laplacian $\mathbf{L}$ of a linear chain $P_N$ is the discrete 1-D second-derivative matrix with free (Neumann) chain ends, whose eigenvalues are $\lambda_k = 2(1 - \cos((k-1)\pi/N))$ for $k = 1,\dots,N$. For large chains, $\lambda_2(P_N) \approx \pi^2 / N^2 \to 0$: a long chain is easily cut in two.''',
        "ex2_problem": r'''Verify that `descriptors.graph_topological_descriptors` raises a `ValueError` on an asymmetric matrix, and verify on a disconnected 2-component graph that $\lambda_1(\mathbf{L}) = \lambda_2(\mathbf{L}) = 0.0$.''',
        "ex2_code": r'''heading("Exercise 2: Asymmetric Adjacency Guard & Fiedler Theorem for Disconnected Graphs")
A_bad = np.array([[0.0, 1.0], [0.0, 0.0]])  # asymmetric
caught_asym = False
try:
    descriptors.graph_topological_descriptors(A_bad)
except ValueError:
    caught_asym = True
assert caught_asym

A_2comp = np.zeros((5, 5), dtype=float)
A_2comp[:3, :3] = descriptors.path_graph_adjacency(3)
A_2comp[3:, 3:] = descriptors.path_graph_adjacency(2)
d_2comp = descriptors.graph_topological_descriptors(A_2comp)
print("Eigenvalues of 2-component Laplacian:", np.round(d_2comp["laplacian_eigenvalues"], 12))
print("Fiedler eigenvalue lambda_2 =", d_2comp["fiedler_value"])
assert np.isclose(d_2comp["fiedler_value"], 0.0, atol=1e-14) and d_2comp["laplacian_eigenvalues"][2] > 0.5''',
        "ex2_explain": r'''**Discussion.** By Fiedler's theorem (1973), the number of zero eigenvalues of $\mathbf{L}$ equals the exact number of connected components of $G$. Hence $\lambda_2(\mathbf{L}) > 0$ if and only if the molecular graph is a single connected molecule.''',
        "ex3_problem": r'''Implement `wiener_polarity_and_balaban_j(A)` computing Wiener's 1947 polarity number $p_3 = \frac{1}{2}\sum_{i,j} \mathbb{I}(D_{ij} == 3)$ and Balaban's index $J(G)$, and verify on the three $\mathrm{C_5H_{12}}$ isomers.''',
        "ex3_code": r'''heading("Exercise 3: Implement It Yourself — Wiener Polarity p3 and Balaban Index J(G)")
def wiener_polarity_and_balaban_j(A: np.ndarray) -> dict:
    """Compute Wiener polarity number p3 (pairs at bond distance 3) and Balaban distance connectivity J."""
    adj = np.asarray(A, dtype=float)
    D = descriptors.shortest_path_distances(adj)
    n = adj.shape[0]
    p3 = int(np.sum(np.isclose(D, 3.0))) // 2
    s_dist = np.sum(D, axis=1)  # vertex distance sums
    m_edges = int(np.sum(adj > 0.0)) // 2
    mu_cyc = m_edges - n + 1
    j_sum = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            if adj[i, j] > 0.0:
                j_sum += 1.0 / np.sqrt(s_dist[i] * s_dist[j])
    J_val = (m_edges / (mu_cyc + 1.0)) * j_sum
    return {"wiener_polarity_p3": p3, "balaban_j": float(J_val)}

A_npent = descriptors.path_graph_adjacency(5)
A_isopent = np.pad(descriptors.path_graph_adjacency(4), ((0, 1), (0, 1)))
A_isopent[1, 4] = A_isopent[4, 1] = 1.0
A_neopent = descriptors.star_graph_adjacency(5)

for name, A_m, exp_p3 in [("n-pentane", A_npent, 2), ("isopentane", A_isopent, 2), ("neopentane", A_neopent, 0)]:
    res = wiener_polarity_and_balaban_j(A_m)
    print(f"{name:12s} | Wiener polarity p3 = {res['wiener_polarity_p3']} | Balaban J = {res['balaban_j']:.4f}")
    assert res["wiener_polarity_p3"] == exp_p3''',
        "ex3_takeaway": r'''**Discussion.** In neopentane, the graph diameter is $2$, so zero atom pairs lie $3$ bonds apart ($p_3 = 0$), whereas Balaban's distance-sum connectivity $J(G)$ increases strictly from $2.1906$ (*n*-pentane) $\to 2.5395$ (isopentane) $\to 3.0237$ (neopentane).''',
    },
    {
        "num": r'''11''',
        "slug": r'''11_ordinary_least_squares_and_qspr_modelling''',
        "title": r'''11. Least squares and structure–property models''',
        "hook": r'''In 1947 Harry Wiener showed that the boiling points of alkanes can be predicted closely from two numbers counted on the carbon skeleton, in a relation that is linear in those numbers. This was one of the first quantitative structure–property relationships (QSPR). The lesson has lasted: a linear model in well-chosen descriptors, here $N_{\mathrm{C}}^{2/3}$ for the size and $\chi/N_{\mathrm{C}}$ for the branching, can do better than a flexible model in the molecular weight alone, because the molecular weight cannot tell isomers apart. This lecture covers the geometry of ordinary least squares (OLS): the orthogonality of the residual, $\mathbf{X}^\top\mathbf{r} = \mathbf{0}$, the projection (hat) matrix $\mathbf{H} = \mathbf{X}(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{X}^\top$, and its use in a model of boiling points that separates isomers.''',
        "objectives": [
            r'''Formulate Ordinary Least Squares (OLS) $\min_{\mathbf{w}} \|\mathbf{X}\mathbf{w} - \mathbf{y}\|_2^2$ and solve the normal equations via `linear_physics.ridge_regression(.., lam=0.0)`.''',
            r'''Verify the fundamental geometric properties of OLS: residual orthogonality $\mathbf{X}^\top(\mathbf{y} - \hat{\mathbf{y}}) = \mathbf{0}$, projection idempotence $\mathbf{H}^2 = \mathbf{H}$, and $\mathrm{Tr}(\mathbf{H}) = d$.''',
            r'''Demonstrate why a composition-only model ($N_{\mathrm{C}}$ or $M_w$) fails on $\mathrm{C_4H_{10}}$ and $\mathrm{C_5H_{12}}$ constitutional isomers.''',
            r'''Build a 3-parameter topological QSPR model $[1,\; N_{\mathrm{C}}^{2/3},\; \chi / N_{\mathrm{C}}]$ that predicts both in-sample and held-out isomer boiling points within $< 2.5\ \mathrm{K}$.''',
        ],
        "sec1_md": r'''## 1. Principles and governing equations

Given $N$ experimental property measurements $\mathbf{y} \in \mathbb{R}^N$ and a full-column-rank descriptor design matrix $\mathbf{X} \in \mathbb{R}^{N \times d}$ ($N > d$, with first column $\mathbf{x}_{:,0} = \mathbf{1}_N$ for the intercept), **Ordinary Least Squares (OLS)** minimizes the squared Euclidean residual norm:

$$\hat{\mathbf{w}}_{\mathrm{OLS}} = \arg\min_{\mathbf{w} \in \mathbb{R}^d} \frac{1}{2}\|\mathbf{X}\mathbf{w} - \mathbf{y}\|_2^2 \implies \nabla_{\mathbf{w}} = \mathbf{X}^\top(\mathbf{X}\hat{\mathbf{w}}_{\mathrm{OLS}} - \mathbf{y}) = \mathbf{0} \tag{1.1}$$

This yields the **normal equations** and the **orthogonal projection (hat) matrix** $\mathbf{H} \in \mathbb{R}^{N \times N}$ onto $\mathrm{col}(\mathbf{X})$:

$$\left(\mathbf{X}^\top\mathbf{X}\right)\hat{\mathbf{w}}_{\mathrm{OLS}} = \mathbf{X}^\top\mathbf{y}, \qquad \hat{\mathbf{y}} = \mathbf{X}\hat{\mathbf{w}}_{\mathrm{OLS}} = \mathbf{H}\mathbf{y}, \qquad \mathbf{H} = \mathbf{X}(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{X}^\top \tag{1.2}$$

Because $\mathbf{H}$ is an orthogonal projector onto a $d$-dimensional subspace and column 0 of $\mathbf{X}$ is $\mathbf{1}_N$:
1. **Residual Orthogonality & Zero Mean:** $\mathbf{X}^\top\mathbf{r} = \mathbf{0} \implies \mathbf{1}_N^\top\mathbf{r} = \sum_{i=1}^N r_i = 0$ and $\hat{\mathbf{y}}^\top\mathbf{r} = 0$.
2. **Pythagorean Variance Decomposition:** $\|\mathbf{y} - \bar{y}\mathbf{1}\|_2^2 = \|\hat{\mathbf{y}} - \bar{y}\mathbf{1}\|_2^2 + \|\mathbf{r}\|_2^2 \implies R^2 = 1 - \frac{\|\mathbf{r}\|_2^2}{\|\mathbf{y} - \bar{y}\mathbf{1}\|_2^2}$.
3. **Hat Matrix Idempotence & Trace:** $\mathbf{H}^\top = \mathbf{H}$, $\mathbf{H}^2 = \mathbf{H}$, and $\mathrm{Tr}(\mathbf{H}) = \sum_{i=1}^N H_{ii} = d$.''',
        "demo1_code": r'''heading("Demonstration 1: Isomer-Resolving Topological QSPR vs Composition-Only OLS")
qspr_species = [
    ("propane",    descriptors.path_graph_adjacency(3)),
    ("n-butane",   descriptors.path_graph_adjacency(4)),
    ("isobutane",  descriptors.star_graph_adjacency(4)),
    ("n-pentane",  descriptors.path_graph_adjacency(5)),
    ("neopentane", descriptors.star_graph_adjacency(5)),
    ("n-hexane",   descriptors.path_graph_adjacency(6)),
    ("n-heptane",  descriptors.path_graph_adjacency(7)),
    ("n-octane",   descriptors.path_graph_adjacency(8)),
]
Tb_vec = np.array([constants.MOLECULES_DB[m]["Tb"] for m, _ in qspr_species])
nC_vec = np.array([constants.MOLECULES_DB[m]["nC"] for m, _ in qspr_species], dtype=float)
chi_vec = np.array([descriptors.graph_topological_descriptors(A)["randic_index"] for _, A in qspr_species])

X_mw_only = np.column_stack([np.ones(len(qspr_species)), nC_vec ** (2.0 / 3.0)])
X_qspr = np.column_stack([np.ones(len(qspr_species)), nC_vec ** (2.0 / 3.0), chi_vec / nC_vec])

w_mw = linear_physics.ridge_regression(X_mw_only, Tb_vec, lam=0.0)
w_qspr = linear_physics.ridge_regression(X_qspr, Tb_vec, lam=0.0)
pred_mw = X_mw_only @ w_mw
pred_qspr = X_qspr @ w_qspr

print(f"{'Species':12s} | {'nC':>2s} | {'chi/nC':>7s} | {'Exp Tb [K]':>10s} | {'Mw-Only Pred':>12s} | {'QSPR Pred':>10s} | {'QSPR Err [K]':>12s}")
print("-" * 82)
for i, (m, _) in enumerate(qspr_species):
    print(f"{m:12s} | {int(nC_vec[i]):2d} | {chi_vec[i]/nC_vec[i]:7.4f} | {Tb_vec[i]:10.2f} | {pred_mw[i]:12.2f} | {pred_qspr[i]:10.2f} | {pred_qspr[i]-Tb_vec[i]:+12.2f}")

rmse_mw = float(np.sqrt(np.mean((Tb_vec - pred_mw) ** 2)))
rmse_qspr = float(np.sqrt(np.mean((Tb_vec - pred_qspr) ** 2)))
print(f"\nComposition-Only RMSE = {rmse_mw:.2f} K  -->  Topological QSPR RMSE = {rmse_qspr:.2f} K (a factor of {rmse_mw / rmse_qspr:.1f})")
assert rmse_qspr < 2.5 and rmse_mw > 8.0''',
        "post1_sec2_md": r'''**What Demonstration 1 shows.** Look at the isomer pairs (*n*-butane, isobutane) and (*n*-pentane, neopentane) in the column `Mw-Only Pred`. A model that sees only the carbon number gives both members of a pair the same boiling point: $302.64\ \mathrm{K}$ for *n*-pentane ($309.22\ \mathrm{K}$) and for neopentane ($282.65\ \mathrm{K}$), which is $20.0\ \mathrm{K}$ too high for neopentane. Adding the Randić index per carbon atom, $\chi/N_{\mathrm{C}}$, brings both pentanes within $1.4\ \mathrm{K}$ and reduces the error of the fit from $8.38$ to $1.48\ \mathrm{K}$.

---

## 2. Numerical walkthrough

Let us verify the exact linear-algebraic and geometric invariants of our $8 \times 3$ OLS projection (`X_qspr`):
1. Normal-equation residual orthogonality $\|\mathbf{X}^\top\mathbf{r}\|_\infty = 0$,
2. Zero residual sum $\sum_{i=1}^N r_i = 0$ and fitted-residual orthogonality $\hat{\mathbf{y}}^\top\mathbf{r} = 0$,
3. Hat matrix idempotence $\|\mathbf{H}^2 - \mathbf{H}\|_\infty = 0$ and trace $\mathrm{Tr}(\mathbf{H}) = d = 3$,
4. Equivalence of normal equations, QR factorization (`np.linalg.qr`), and SVD pseudoinverse (`np.linalg.lstsq`).''',
        "demo2_code": r'''heading("Demonstration 2: Verifying OLS Orthogonality, Hat-Matrix Projection & QR/SVD Equivalence")
r_vec = Tb_vec - pred_qspr
H_mat = X_qspr @ np.linalg.solve(X_qspr.T @ X_qspr, X_qspr.T)

# Solve via QR factorization X = Q R -> R w = Q^T y:
Q_mat, R_mat = np.linalg.qr(X_qspr)
w_qr = np.linalg.solve(R_mat, Q_mat.T @ Tb_vec)
w_svd, *_ = np.linalg.lstsq(X_qspr, Tb_vec, rcond=None)

print(f"1. Residual orthogonality ||X^T r||_inf       = {np.max(np.abs(X_qspr.T @ r_vec)):.2e}")
print(f"2. Sum of residuals sum(r_i)                  = {np.sum(r_vec):.2e}")
print(f"3. Fitted-residual dot product y_hat^T r      = {np.dot(pred_qspr, r_vec):.2e}")
print(f"4. Hat matrix idempotence ||H^2 - H||_inf     = {np.max(np.abs(H_mat @ H_mat - H_mat)):.2e}")
print(f"5. Hat matrix trace Tr(H)                     = {np.trace(H_mat):.14f} (exact d = {X_qspr.shape[1]})")
print(f"6. Solver agreement ||w_normal - w_qr||_inf   = {np.max(np.abs(w_qspr - w_qr)):.2e}")
print(f"7. Solver agreement ||w_normal - w_svd||_inf  = {np.max(np.abs(w_qspr - w_svd)):.2e}")

assert np.allclose(X_qspr.T @ r_vec, 0.0, atol=1e-10)
assert np.allclose(H_mat @ H_mat, H_mat, atol=1e-13)
assert np.isclose(np.trace(H_mat), 3.0, rtol=1e-14)
assert np.allclose(w_qspr, w_qr, atol=1e-11) and np.allclose(w_qspr, w_svd, atol=1e-11)''',
        "post2_sec3_md": r'''**What Demonstration 2 shows.** The properties of an orthogonal projection hold to rounding error, $10^{-11}$ to $10^{-14}$: the residual is orthogonal to every column of $\mathbf{X}$, the leverages $H_{ii}$ sum to the number of parameters, $d = 3$, and the normal equations give the same weights as the QR and SVD solvers to eleven digits.

---

## 3. Worked case study

Can our 3-parameter topological QSPR model trained on the 8 alkanes in Demonstration 1 predict the boiling points of **unseen branched constitutional isomers** that were *never* included in `constants.MOLECULES_DB`? Let us test true out-of-sample isomer generalization on:
- **Isopentane** (2-methylbutane, $\mathrm{C_5H_{12}}$, experimental $T_b = 300.99\ \mathrm{K}$),
- **2-Methylpentane** (isohexane, $\mathrm{C_6H_{14}}$, experimental $T_b = 333.41\ \mathrm{K}$),
- **3-Methylpentane** ($\mathrm{C_6H_{14}}$, experimental $T_b = 336.42\ \mathrm{K}$),
- **2,2-Dimethylbutane** (neohexane, $\mathrm{C_6H_{14}}$, experimental $T_b = 322.88\ \mathrm{K}$).''',
        "demo3_code": r'''heading("Demonstration 3: Out-of-Sample Boiling-Point Prediction on 4 Unseen Branched Isomers")
def _adj(n: int, edges: list[tuple[int, int]]) -> np.ndarray:
    A = np.zeros((n, n), dtype=float)
    for u, v in edges:
        A[u, v] = A[v, u] = 1.0
    return A

unseen_isomers = [
    ("isopentane (C5H12)",         5.0, 300.99, _adj(5, [(0,1),(1,2),(2,3),(1,4)])),
    ("2-methylpentane (C6H14)",    6.0, 333.41, _adj(6, [(0,1),(1,2),(2,3),(3,4),(1,5)])),
    ("3-methylpentane (C6H14)",    6.0, 336.42, _adj(6, [(0,1),(1,2),(2,3),(3,4),(2,5)])),
    ("2,2-dimethylbutane (C6H14)", 6.0, 322.88, _adj(6, [(0,1),(1,2),(2,3),(1,4),(1,5)])),
]
print(f"{'Unseen Test Isomer':28s} | {'chi':>7s} | {'Exp Tb [K]':>10s} | {'QSPR Pred [K]':>13s} | {'Error [K]':>10s}")
print("-" * 78)
oos_errs = []
for name, nc_val, tb_exp, A_iso in unseen_isomers:
    chi_iso = descriptors.graph_topological_descriptors(A_iso)["randic_index"]
    x_iso = np.array([1.0, nc_val ** (2.0 / 3.0), chi_iso / nc_val])
    tb_pred = float(x_iso @ w_qspr)
    oos_errs.append(abs(tb_pred - tb_exp))
    print(f"{name:28s} | {chi_iso:7.4f} | {tb_exp:10.2f} | {tb_pred:13.2f} | {tb_pred - tb_exp:+10.2f}")

print(f"\nOut-of-sample 4-isomer MAE = {np.mean(oos_errs):.2f} K (Max error = {np.max(oos_errs):.2f} K)")
assert np.max(oos_errs) < 3.0 and np.mean(oos_errs) < 2.2''',
        "post3_sec4_md": r'''**What Demonstration 3 shows.** With the three weights fitted in Demonstration 1 and no further adjustment, the model predicts the four branched isomers that were not in the fit with a mean absolute error of $0.79\ \mathrm{K}$ (largest error $1.52\ \mathrm{K}$). It also puts 2-methylpentane ($\chi = 2.7701$, predicted $333.57\ \mathrm{K}$) below 3-methylpentane ($\chi = 2.8081$, predicted $335.42\ \mathrm{K}$), in the measured order ($333.41$ and $336.42\ \mathrm{K}$). Four molecules are a small test, and all of them are of the same sizes as molecules in the fit.

---

## 4. What if: sensitivity to the parameters

Why did we choose the surface scaling exponent $\gamma = 2/3$ in $N_{\mathrm{C}}^\gamma$ rather than linear scaling $\gamma = 1$? Let us sweep the carbon-size scaling exponent $\gamma \in \{0.40, 0.50, 0.60, 0.67, 0.75, 0.85, 1.00\}$ for the eight alkanes of Demonstration 1 and track the QSPR boiling-point RMSE and $R^2$.''',
        "demo4_code": r'''heading("Demonstration 4: Sensitivity Sweep Over Carbon Surface-Scaling Exponent gamma in nC^gamma")
gammas = [0.40, 0.50, 0.60, 2.0/3.0, 0.75, 0.85, 1.00]
print(f"{'Exponent gamma':>14s} | {'Physical Interpretation':28s} | {'8-Alkane QSPR RMSE [K]':>22s} | {'R^2':>10s}")
print("-" * 82)
rmses_g = []
for g_val in gammas:
    X_g = np.column_stack([np.ones(len(qspr_species)), nC_vec ** g_val, chi_vec / nC_vec])
    w_g = linear_physics.ridge_regression(X_g, Tb_vec, lam=0.0)
    pred_g = X_g @ w_g
    rmse_g = float(np.sqrt(np.mean((Tb_vec - pred_g) ** 2)))
    r2_g = 1.0 - float(np.sum((Tb_vec - pred_g) ** 2) / np.sum((Tb_vec - np.mean(Tb_vec)) ** 2))
    rmses_g.append(rmse_g)
    phys_note = "surface area, V^(2/3)" if np.isclose(g_val, 2.0/3.0) else ("volume or mass, V^1" if g_val == 1.0 else "")
    print(f"{g_val:14.4f} | {phys_note:28s} | {rmse_g:22.3f} | {r2_g:10.5f}")

assert rmses_g[3] < rmses_g[-1] * 0.45''',
        "post4_inside_md": r'''**What Demonstration 4 shows.** The fit is better with $\gamma = 2/3$ (error $1.48\ \mathrm{K}$, $R^2 = 0.99925$) than with $\gamma = 1$ ($3.55\ \mathrm{K}$), which supports a size feature that grows more slowly than the carbon number. The usual argument for $2/3$ is that the cohesive energy of a liquid scales with the surface of the molecule, $A \propto V^{2/3} \propto N_{\mathrm{C}}^{2/3}$. The data do not single out that value, though: among the exponents tried the smallest error, $0.93\ \mathrm{K}$, is at $\gamma = 0.5$, and Figure 11.2(b) shows a shallow minimum near there. Eight boiling points cannot decide between $1/2$ and $2/3$; the exponent is kept at $2/3$ in this course because it has a physical argument behind it and fits nearly as well.

---

## Inside the algorithm

Below we inspect `linear_physics.ridge_regression` (at `lam=0.0`) and verify a pure-NumPy normal-equations solver side-by-side against the library implementation to machine precision.''',
        "inside_code": r'''heading("Inside the Algorithm: OLS via linear_physics.ridge_regression(X, y, lam=0.0)")
print(show_source(linear_physics.ridge_regression))

w_by_hand = np.linalg.solve(X_qspr.T @ X_qspr, X_qspr.T @ Tb_vec)
w_lib = linear_physics.ridge_regression(X_qspr, Tb_vec, lam=0.0)
print("by hand OLS weights:", np.round(w_by_hand, 6))
print("library OLS weights:", np.round(w_lib, 6))
assert np.allclose(w_by_hand, w_lib, rtol=1e-15, atol=1e-15)''',
        "exercises_md": r'''## Exercises

1. **Conceptual & Analytical Verification (Out-of-Sample Isopentane Boiling-Point Prediction):** Use the fitted topological QSPR weights `w_qspr` from Demonstration 1 to predict the normal boiling point of **isopentane** (2-methylbutane, $N_{\mathrm{C}} = 5$, experimental $T_b = 300.99\ \mathrm{K}$), which was *not* in `qspr_species`, and verify that the out-of-sample isomer prediction error is $< 3.0\ \mathrm{K}$ and lies strictly between *n*-pentane ($309.22\ \mathrm{K}$) and neopentane ($282.65\ \mathrm{K}$).
2. **Diagnostic Failure-Mode Audit (Omitting the Intercept Column $\mathbf{1}_N$ Violation of Zero-Mean Residuals):** Fit the same 2 features $[N_{\mathrm{C}}^{2/3},\, \chi / N_{\mathrm{C}}]$ *without* a leading intercept column of ones ($\mathbf{X}_{\mathrm{no\_int}} \in \mathbb{R}^{8 \times 2}$). Demonstrate that without the intercept column, the OLS residuals no longer sum to zero ($\sum_{i=1}^N r_i \neq 0$) and the boiling-point RMSE degrades by more than $3\times$.
3. **Implement It Yourself (`ols_leave_one_out_hat_shortcut`):** Using the Sherman–Morrison–Woodbury identity, the exact Leave-One-Out Cross-Validation (LOOCV) residual for sample $i$ in OLS can be computed from a *single* full-dataset fit without refitting the model $N$ times:
   $$r_{i,\mathrm{LOO}} = \hat{y}_{i}^{(-i)} - y_i = -\frac{y_i - \hat{y}_i}{1 - H_{ii}}$$
   Implement `ols_leave_one_out_hat_shortcut(X, y)` and verify on `(X_qspr, Tb_vec)` that the shortcut LOOCV residuals match brute-force $N$-fold leave-one-out refitting to machine precision ($< 10^{-11}$).''',
        "check_code": r'''heading("A first check for the exercises of Lecture 11")
A_isopent = np.pad(descriptors.path_graph_adjacency(4), ((0, 1), (0, 1)))
A_isopent[1, 4] = A_isopent[4, 1] = 1.0
chi_iso = descriptors.graph_topological_descriptors(A_isopent)["randic_index"]
Tb_iso_pred = float(np.array([1.0, 5.0 ** (2.0 / 3.0), chi_iso / 5.0]) @ w_qspr)
print(f"Out-of-sample Isopentane Tb: Exp = 300.99 K | QSPR Pred = {Tb_iso_pred:.2f} K | Error = {abs(Tb_iso_pred - 300.99):.2f} K")
assert abs(Tb_iso_pred - 300.99) < 3.0
print("The check passed. Worked solutions to Exercises 1 to 3 are in the solutions notebook of this lecture.")''',
        "ex1_problem": r'''Use the fitted topological QSPR weights `w_qspr` to predict the normal boiling point of isopentane ($N_{\mathrm{C}} = 5$, experimental $T_b = 300.99\ \mathrm{K}$) and verify that the out-of-sample error is $< 3.0\ \mathrm{K}$.''',
        "ex1_code": r'''heading("Exercise 1: Out-of-Sample Isopentane Topological QSPR Prediction")
qspr_species = [
    ("propane",    descriptors.path_graph_adjacency(3)),
    ("n-butane",   descriptors.path_graph_adjacency(4)),
    ("isobutane",  descriptors.star_graph_adjacency(4)),
    ("n-pentane",  descriptors.path_graph_adjacency(5)),
    ("neopentane", descriptors.star_graph_adjacency(5)),
    ("n-hexane",   descriptors.path_graph_adjacency(6)),
    ("n-heptane",  descriptors.path_graph_adjacency(7)),
    ("n-octane",   descriptors.path_graph_adjacency(8)),
]
Tb_vec = np.array([constants.MOLECULES_DB[m]["Tb"] for m, _ in qspr_species])
nC_vec = np.array([constants.MOLECULES_DB[m]["nC"] for m, _ in qspr_species], dtype=float)
chi_vec = np.array([descriptors.graph_topological_descriptors(A)["randic_index"] for _, A in qspr_species])
X_qspr = np.column_stack([np.ones(len(qspr_species)), nC_vec ** (2.0 / 3.0), chi_vec / nC_vec])
w_qspr = linear_physics.ridge_regression(X_qspr, Tb_vec, lam=0.0)

A_isopent = np.pad(descriptors.path_graph_adjacency(4), ((0, 1), (0, 1)))
A_isopent[1, 4] = A_isopent[4, 1] = 1.0
chi_iso = descriptors.graph_topological_descriptors(A_isopent)["randic_index"]
x_iso = np.array([1.0, 5.0 ** (2.0 / 3.0), chi_iso / 5.0])
Tb_iso_pred = float(x_iso @ w_qspr)
err_iso = abs(Tb_iso_pred - 300.99)
print(f"Out-of-sample Isopentane Tb: Exp = 300.99 K | QSPR Pred = {Tb_iso_pred:.2f} K | Error = {err_iso:.2f} K")
assert err_iso < 3.0 and 282.65 < Tb_iso_pred < 309.22''',
        "ex1_explain": r'''**Discussion.** Even though `w_qspr` only saw linear *n*-pentane ($\chi = 2.4142$) and star-branched neopentane ($\chi = 2.0000$) at $N_{\mathrm{C}} = 5$, isopentane's intermediate Randić index ($\chi = 2.2701$) gives a boiling point of $299.47\ \mathrm{K}$, $1.52\ \mathrm{K}$ below the measured $300.99\ \mathrm{K}$.''',
        "ex2_problem": r'''Fit the 2 features $[N_{\mathrm{C}}^{2/3}, \chi / N_{\mathrm{C}}]$ without an intercept column $\mathbf{1}_N$ and show that the residuals violate zero-sum closure ($\sum r_i \neq 0$) and increase the RMSE by $> 3\times$.''',
        "ex2_code": r'''heading("Exercise 2: Diagnostic Audit — Omitting the Intercept Column Violates Zero-Mean Residuals")
X_no_int = X_qspr[:, [1]]  # 1-feature nC^(2/3) model without an intercept column
w_no_int = linear_physics.ridge_regression(X_no_int, Tb_vec, lam=0.0)
r_with_int = Tb_vec - X_qspr @ w_qspr
r_no_int = Tb_vec - X_no_int @ w_no_int

print(f"With intercept    : sum(residuals) = {np.sum(r_with_int):+12.4e} K | RMSE = {np.sqrt(np.mean(r_with_int**2)):6.2f} K")
print(f"Without intercept : sum(residuals) = {np.sum(r_no_int):+12.4f} K | RMSE = {np.sqrt(np.mean(r_no_int**2)):6.2f} K")
assert np.isclose(np.sum(r_with_int), 0.0, atol=1e-10)
assert abs(np.sum(r_no_int)) > 5.0 and np.sqrt(np.mean(r_no_int**2)) > 5.0 * np.sqrt(np.mean(r_with_int**2))''',
        "ex2_explain": r'''**Discussion.** In OLS, $\sum_{i=1}^N r_i = \mathbf{1}_N^\top\mathbf{r} = 0$ holds because $\mathbf{1}_N \in \mathrm{col}(\mathbf{X})$ and $\mathbf{r} \perp \mathrm{col}(\mathbf{X})$. Omitting the intercept column forces the regression hyperplane through the unphysical origin $(N_{\mathrm{C}}=0, \chi/N_{\mathrm{C}}=0 \implies T_b = 0\ \mathrm{K})$, which raises the error of the fit from $1.48$ to $11.53\ \mathrm{K}$ and leaves residuals that sum to $12.4\ \mathrm{K}$ instead of zero.''',
        "ex3_problem": r'''Implement `ols_leave_one_out_hat_shortcut(X, y)` computing exact LOOCV errors via $e_{i,\mathrm{LOO}} = (y_i - \hat{y}_i)/(1 - H_{ii})$ and verify that it matches brute-force $N$-fold leave-one-out refitting on `(X_qspr, Tb_vec)` to $< 10^{-11}$.''',
        "ex3_code": r'''heading("Exercise 3: Implement It Yourself — Exact Hat-Matrix LOOCV Shortcut vs Brute-Force N-Fold Refit")
def ols_leave_one_out_hat_shortcut(X: np.ndarray, y: np.ndarray) -> dict:
    """Compute exact OLS Leave-One-Out Cross-Validation residuals in a single fit via H_ii leverages."""
    X_mat = np.asarray(X, dtype=float)
    y_vec = np.asarray(y, dtype=float).ravel()
    w = linear_physics.ridge_regression(X_mat, y_vec, lam=0.0)
    H = X_mat @ np.linalg.solve(X_mat.T @ X_mat, X_mat.T)
    leverages = np.diag(H)
    loo_err = (y_vec - X_mat @ w) / (1.0 - leverages)
    return {"loo_errors": loo_err, "loocv_rmse": float(np.sqrt(np.mean(loo_err ** 2))), "leverages": leverages}

res_hat = ols_leave_one_out_hat_shortcut(X_qspr, Tb_vec)
# Brute-force N-fold leave-one-out loop:
loo_brute = np.zeros_like(Tb_vec)
for i in range(len(Tb_vec)):
    X_tr_i = np.delete(X_qspr, i, axis=0)
    y_tr_i = np.delete(Tb_vec, i)
    w_i = linear_physics.ridge_regression(X_tr_i, y_tr_i, lam=0.0)
    loo_brute[i] = Tb_vec[i] - float(X_qspr[i] @ w_i)

print("Hat-Matrix Shortcut LOOCV RMSE:", f"{res_hat['loocv_rmse']:.4f} K")
print("Brute-Force 8-Fold  LOOCV RMSE:", f"{np.sqrt(np.mean(loo_brute**2)):.4f} K")
print("Max discrepancy between Hat shortcut and N-fold refit:", f"{np.max(np.abs(res_hat['loo_errors'] - loo_brute)):.2e} K")
assert np.allclose(res_hat["loo_errors"], loo_brute, atol=1e-11)''',
        "ex3_takeaway": r'''**Discussion.** The exact leverage identity $y_i - \hat{y}_i^{(-i)} = (y_i - \hat{y}_i)/(1 - H_{ii})$ evaluates exact $N$-fold leave-one-out cross-validation in **one matrix solve**—and serves as the direct mathematical foundation for Generalized Cross-Validation (GCV) in Lecture 14.''',
    },
]
