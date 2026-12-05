"""Text and code of lectures 00 to 05, as plain data for scripts/build_notebooks.py."""

LECTURES_00_05 = [
    {
        "num": r'''00''',
        "slug": r'''00_zero_to_python_variables_units_and_species_dicts''',
        "title": r'''0. Zero to Python: variables, SI units and tables of species''',
        "hook": r'''In chemical and materials engineering, a single unit-conversion ambiguity—such as passing gauge pressure in bar instead of absolute pressure in Pascals, or Celsius instead of Kelvin—can invalidate a reactor design or cause a pressure-vessel safety miscalculation. Before writing any machine-learning model, we set up sound habits for computing in Python: explicit SI base-unit variable naming (`T_K`, `P_Pa`, `Vm_m3_per_mol`), defensive positivity assertions, and structured pure-component thermophysical dictionaries (`constants.MOLECULES_DB`). In this opening lecture you will move from calculator work to reproducible Python scripts that check themselves, using a table of 16 hydrocarbons and alcohols.''',
        "objectives": [
            r'''Adopt strict SI base-unit variable naming conventions (`T_K`, `P_Pa`, `Vm_m3_per_mol`) and defensive positivity guards in Python.''',
            r'''Implement and verify the ideal-gas molar volume equation of state `foundations.ideal_gas_molar_volume` across standard and industrial operating conditions.''',
            r'''Query, filter, and audit nested pure-component chemical dictionaries (`constants.MOLECULES_DB`) using list and dictionary comprehensions.''',
            r'''Verify exact stoichiometric molecular weights $M_w$ from elemental carbon, hydrogen, and oxygen atom counts $(n_{\mathrm{C}}, n_{\mathrm{H}}, n_{\mathrm{O}})$.''',
        ],
        "sec1_md": r'''## 1. Principles and governing equations

Every physically meaningful computation in chemical and materials engineering rests on **dimensional consistency** in the International System of Units (SI). For an ideal gas at absolute temperature $T\ [\mathrm{K}]$ and absolute pressure $P\ [\mathrm{Pa}]$, the molar volume $V_m\ [\mathrm{m^3/mol}]$ and mass density $\rho\ [\mathrm{kg/m^3}]$ obey:

$$P V_m = R T \implies V_m(T, P) = \frac{R T}{P} \quad \left[\frac{\mathrm{J/(mol\cdot K)}\cdot \mathrm{K}}{\mathrm{Pa}} = \frac{\mathrm{N\cdot m/mol}}{\mathrm{N/m^2}} = \mathrm{m^3/mol}\right] \tag{1.1}$$

$$\rho(T, P, M_w) = \frac{M_w \times 10^{-3}}{V_m(T, P)} = \frac{P M_w \times 10^{-3}}{R T} \quad [\mathrm{kg/m^3}] \tag{1.2}$$

where $R = 8.314462618\ \mathrm{J/(mol\cdot K)}$ is the exact CODATA 2018 universal gas constant and $M_w\ [\mathrm{g/mol}]$ is the species molecular weight ($M_w \times 10^{-3}\ [\mathrm{kg/mol}]$). At standard ambient temperature and pressure ($T_{\mathrm{STD}} = 298.15\ \mathrm{K}$, $P_{\mathrm{STD}} = 10^5\ \mathrm{Pa} = 1\ \mathrm{bar}$), Equation (1.1) yields $V_m = 0.02478957\ \mathrm{m^3/mol} = 24.78957\ \mathrm{L/mol}$.''',
        "demo1_code": r'''heading("Demonstration 1: SI Ideal-Gas Molar Volume & Density Benchmark Table")
conditions = [
    ("IUPAC STP (273.15 K, 1.0 bar)",     273.15, 1.00000e5),
    ("Normal STP (273.15 K, 1.0 atm)",    273.15, 1.01325e5),
    ("Standard Ambient (298.15 K, 1 bar)", constants.T_STD, constants.P_STD),
    ("Methanol Synthesis (523.15 K, 50 bar)", 523.15, 5.00000e6),
]
Mw_CH4_kg = constants.MOLECULES_DB["methane"]["Mw"] * 1e-3
print(f"{'Condition':38s} | {'T [K]':>7s} | {'P [MPa]':>8s} | {'Vm [L/mol]':>11s} | {'rho_CH4 [kg/m3]':>15s}")
print("-" * 92)
for label, T_K, P_Pa in conditions:
    Vm_m3 = foundations.ideal_gas_molar_volume(T_K, P_Pa)
    rho_ch4 = Mw_CH4_kg / Vm_m3
    print(f"{label:38s} | {T_K:7.2f} | {P_Pa*1e-6:8.5f} | {Vm_m3*1e3:11.5f} | {rho_ch4:15.4f}")

Vm_std = foundations.ideal_gas_molar_volume(constants.T_STD, constants.P_STD)
assert np.isclose(Vm_std, 0.02478957029602388, rtol=1e-14)
assert np.isclose(foundations.ideal_gas_molar_volume(273.15, 101325.0) * 1e3, 22.413969545, rtol=1e-10)''',
        "post1_sec2_md": r'''**What Demonstration 1 shows.** At $273.15\ \mathrm{K}$ and $1\ \mathrm{atm}$ ($101\,325\ \mathrm{Pa}$), we recover the familiar textbook molar volume $22.4140\ \mathrm{L/mol}$, whereas at IUPAC standard pressure ($1\ \mathrm{bar} = 10^5\ \mathrm{Pa}$) and $298.15\ \mathrm{K}$, $V_m = 24.7896\ \mathrm{L/mol}$. Compressing methane to $50\ \mathrm{bar}$ at $523.15\ \mathrm{K}$ shrinks $V_m$ to $0.870\ \mathrm{L/mol}$ and raises the ideal-gas mass density to $18.44\ \mathrm{kg/m^3}$.

---

## 2. Numerical walkthrough

In Python, chemical species metadata are naturally organized as a **nested dictionary** `constants.MOLECULES_DB` mapping each species name to its elemental composition $(n_{\mathrm{C}}, n_{\mathrm{H}}, n_{\mathrm{O}})$ and experimental thermophysical properties:
- `Mw` $[\mathrm{g/mol}]$: molecular weight,
- `Tb` $[\mathrm{K}]$: normal boiling point at $1\ \mathrm{atm}$,
- `Tc` $[\mathrm{K}]$: critical temperature,
- `Pc` $[\mathrm{MPa}]$: critical pressure,
- `omega` $[-]$: Pitzer acentric factor $\omega$.

Let us audit all 16 species in `constants.MOLECULES_DB` by extracting a structured property table and verifying the empirical Guldberg rule $T_b / T_c \approx 2/3$.''',
        "demo2_code": r'''heading("Demonstration 2: Auditing the 16-Species Thermophysical Database (MOLECULES_DB)")
print(f"{'Species':12s} | {'Formula':8s} | {'Mw [g/mol]':>10s} | {'Tb [K]':>8s} | {'Tc [K]':>8s} | {'Tb/Tc [-]':>9s} | {'Pc [MPa]':>8s} | {'omega':>6s}")
print("-" * 86)
tb_tc_ratios = []
for name, d in constants.MOLECULES_DB.items():
    formula = f"C{d['nC']}H{d['nH']}" + (f"O{d['nO']}" if d["nO"] > 0 else "")
    ratio = d["Tb"] / d["Tc"]
    tb_tc_ratios.append(ratio)
    print(f"{name:12s} | {formula:8s} | {d['Mw']:10.3f} | {d['Tb']:8.2f} | {d['Tc']:8.2f} | {ratio:9.4f} | {d['Pc']:8.3f} | {d['omega']:6.4f}")

tb_tc_arr = np.array(tb_tc_ratios)
print(f"\nGuldberg ratio Tb/Tc range across 16 species: {np.min(tb_tc_arr):.4f} to {np.max(tb_tc_arr):.4f} (Mean = {np.mean(tb_tc_arr):.4f})")
assert len(constants.MOLECULES_DB) == 16
assert np.all((tb_tc_arr > 0.55) & (tb_tc_arr < 0.75))''',
        "post2_sec3_md": r'''**What Demonstration 2 shows.** Across all 16 molecules—spanning methane ($T_b = 111.66\ \mathrm{K}$) to *n*-decane ($T_b = 447.30\ \mathrm{K}$), branched isomers (isobutane, neopentane), and hydrogen-bonding alcohols (methanol through 1-butanol)—the reduced normal boiling point $T_{br} = T_b / T_c$ clusters tightly between $0.586$ and $0.724$ around the classical Guldberg estimate of $2/3 \approx 0.667$.

---

## 3. Worked case study

Suppose a process engineer needs to classify which pure species in `constants.MOLECULES_DB` exist as **vapors** versus **liquids** at standard ambient temperature ($T_{\mathrm{STD}} = 298.15\ \mathrm{K}$, $1\ \mathrm{atm}$) and quantify how raw unit bugs (using $T$ in $^\circ\mathrm{C}$ or $P$ in $\mathrm{MPa}$ instead of $\mathrm{Pa}$) corrupt gas-volume calculations.''',
        "demo3_code": r'''heading("Demonstration 3: Ambient Phase Classification & Unit-Error Audit")
gases_298K = [name for name, d in constants.MOLECULES_DB.items() if d["Tb"] < constants.T_STD]
liquids_298K = [name for name, d in constants.MOLECULES_DB.items() if d["Tb"] >= constants.T_STD]
print(f"Gases at 298.15 K ({len(gases_298K)} species):   {gases_298K}")
print(f"Liquids at 298.15 K ({len(liquids_298K)} species): {liquids_298K}")

# Isomer spotlight: C5H12 n-pentane vs neopentane at 298.15 K:
tb_npent = constants.MOLECULES_DB["n-pentane"]["Tb"]
tb_neopent = constants.MOLECULES_DB["neopentane"]["Tb"]
print(f"\nC5H12 Isomer Phase Split at 298.15 K: n-pentane Tb = {tb_npent:.2f} K (liquid) vs neopentane Tb = {tb_neopent:.2f} K (gas)")

# Unit-error audit at T = 25 C (298.15 K), P = 2.0 MPa (2.0e6 Pa):
Vm_correct_SI = foundations.ideal_gas_molar_volume(298.15, 2.0e6)
Vm_wrong_C_MPa = constants.R * 25.0 / 2.0  # Bug: T in Celsius and P in MPa
rel_error_factor = Vm_wrong_C_MPa / Vm_correct_SI
print(f"Correct SI Vm (298.15 K, 2e6 Pa) = {Vm_correct_SI:.6e} m^3/mol")
print(f"Unconverted C/MPa formula result = {Vm_wrong_C_MPa:.6e} -> too large by a factor of {rel_error_factor:,.1f}")
assert len(gases_298K) == 6 and len(liquids_298K) == 10
assert "neopentane" in gases_298K and "n-pentane" in liquids_298K
assert rel_error_factor > 8.0e4''',
        "post3_sec4_md": r'''**What Demonstration 3 shows.** *n*-Pentane and neopentane have the same formula ($\mathrm{C_5H_{12}}$) and the same molecular weight ($72.150\ \mathrm{g/mol}$), but the compact, branched neopentane boils $26.57\ \mathrm{K}$ lower, on the other side of $298.15\ \mathrm{K}$: at room temperature *n*-pentane is a volatile liquid and neopentane is a gas. The unit error is far larger than any such effect: with the temperature in $^\circ\mathrm{C}$ and the pressure in $\mathrm{MPa}$, the same formula returns a number about $84\,000$ times too large.

---

## 4. What if: sensitivity to the parameters

Let us perform a 2-D parameter sensitivity sweep of the ideal-gas molar volume $V_m(T, P)$ across temperatures $T \in \{250, 350, 500, 750\}\ \mathrm{K}$ and pressures $P \in \{0.1, 1.0, 5.0, 20.0\}\ \mathrm{MPa}$, and verify that `foundations.ideal_gas_molar_volume` rejects non-positive temperatures ($T \le 0$) or pressures ($P \le 0$).''',
        "demo4_code": r'''heading("Demonstration 4: 2-D Parameter Sensitivity Sweep Vm(T, P) & Defensive Guard Verification")
T_sweep = np.array([250.0, 350.0, 500.0, 750.0])
P_sweep_MPa = np.array([0.1, 1.0, 5.0, 20.0])
Vm_grid_L = foundations.ideal_gas_molar_volume(T_sweep[:, None], (P_sweep_MPa * 1e6)[None, :]) * 1e3

header = "T [K] \\ P [MPa] | " + " | ".join(f"{p:10.1f}" for p in P_sweep_MPa)
print(header)
print("-" * len(header))
for i, t_val in enumerate(T_sweep):
    row_str = " | ".join(f"{Vm_grid_L[i, j]:10.4f}" for j in range(len(P_sweep_MPa)))
    print(f"{t_val:15.1f} | {row_str}   [L/mol]")

# Verify defensive ValueError guards on non-positive T or P:
caught_zero_T = False
try:
    foundations.ideal_gas_molar_volume(0.0, 1.0e5)
except ValueError:
    caught_zero_T = True
assert caught_zero_T
assert np.allclose(Vm_grid_L[:, 0] / Vm_grid_L[:, 1], 10.0, rtol=1e-14)''',
        "post4_inside_md": r'''**What Demonstration 4 shows.** Along every isothermal row, increasing pressure $10\times$ from $0.1\ \mathrm{MPa}$ to $1.0\ \mathrm{MPa}$ contracts $V_m$ by an exact factor of $10$ (Boyle's law), while along every isobaric column, tripling absolute temperature from $250\ \mathrm{K}$ to $750\ \mathrm{K}$ triples $V_m$ (Charles's law).

---

## Inside the algorithm

Below we inspect the exact implementation of `foundations.ideal_gas_molar_volume` and verify a pure-NumPy implementation side-by-side against the library function to machine precision ($< 10^{-15}$).''',
        "inside_code": r'''heading("Inside the Algorithm: Pure-NumPy vs engml_1_foundations.foundations.ideal_gas_molar_volume")
print(show_source(foundations.ideal_gas_molar_volume))

T_test = np.array([273.15, 298.15, 450.0, 673.15])
P_test = np.array([1.01325e5, 1.0e5, 2.5e6, 1.0e7])

Vm_by_hand = (8.314462618 * T_test) / P_test
Vm_library = foundations.ideal_gas_molar_volume(T_test, P_test)
max_diff = float(np.max(np.abs(Vm_by_hand - Vm_library)))
print("by hand (pure NumPy) Vm [m^3/mol]:", np.round(Vm_by_hand, 8))
print("library (engml_1_foundations)      Vm [m^3/mol]:", np.round(Vm_library, 8))
print(f"Max discrepancy = {max_diff:.2e}")
assert np.allclose(Vm_by_hand, Vm_library, rtol=1e-15, atol=1e-15)''',
        "exercises_md": r'''## Exercises

1. **Conceptual & Analytical Verification (Stoichiometric Molecular Weight Closure):** For all 16 species in `constants.MOLECULES_DB`, compute the exact stoichiometric molecular weight from IUPAC standard atomic weights $M_w^{\mathrm{calc}} = 12.011\,n_{\mathrm{C}} + 1.008\,n_{\mathrm{H}} + 15.999\,n_{\mathrm{O}}$ and verify that every single entry in `MOLECULES_DB` agrees with $M_w^{\mathrm{calc}}$ within $0.02\ \mathrm{g/mol}$.
2. **Diagnostic Failure-Mode Audit (Gauge vs. Absolute Pressure & Celsius vs. Kelvin Bugs):** An engineer computes the molar volume of an atmospheric nitrogen purge stream at $T = 0\ ^\circ\mathrm{C}$ and gauge pressure $P_g = 0\ \mathrm{barg}$ by passing `(0.0, 0.0)` into an unguarded formula, and then passes $(T = 25\ ^\circ\mathrm{C}, P = 1.0\ \mathrm{bar})$ without converting to Kelvin or Pascals. Quantify the exact relative error of the unguarded Celsius calculation at $25\ ^\circ\mathrm{C}$ and verify that `foundations.ideal_gas_molar_volume` raises a `ValueError` when given $T \le 0$ or $P \le 0$.
3. **Implement It Yourself (`ideal_gas_mass_density_table`):** Implement a function `ideal_gas_mass_density_table(species_names, T_K, P_Pa)` that returns a NumPy array of ideal-gas mass densities $\rho_i = P M_{w,i}\times 10^{-3} / (R T)\ [\mathrm{kg/m^3}]$ for any list of species in `MOLECULES_DB`, and verify on `["methane", "ethane", "propane", "n-butane"]` at $298.15\ \mathrm{K}$ and $10^5\ \mathrm{Pa}$ that $\rho_i / \rho_{\mathrm{methane}} = M_{w,i} / M_{w,\mathrm{methane}}$ to machine precision.''',
        "check_code": r'''heading("A first check for the exercises of Lecture 0")
# Baseline check for Exercise 1:
mw_diffs = [abs(12.011 * d["nC"] + 1.008 * d["nH"] + 15.999 * d["nO"] - d["Mw"]) for d in constants.MOLECULES_DB.values()]
print(f"Max stoichiometric Mw discrepancy across 16 species = {max(mw_diffs):.4f} g/mol")
assert max(mw_diffs) < 0.02
print("The check passed. Worked solutions to Exercises 1 to 3 are in the solutions notebook of this lecture.")''',
        "ex1_problem": r'''For all 16 species in `constants.MOLECULES_DB`, compute the exact stoichiometric molecular weight from IUPAC standard atomic weights $M_w^{\mathrm{calc}} = 12.011\,n_{\mathrm{C}} + 1.008\,n_{\mathrm{H}} + 15.999\,n_{\mathrm{O}}$ and verify that every single entry in `MOLECULES_DB` agrees with $M_w^{\mathrm{calc}}$ within $0.02\ \mathrm{g/mol}$.''',
        "ex1_code": r'''heading("Exercise 1: Stoichiometric Molecular Weight Closure Across 16 Species")
max_mw_diff = 0.0
for name, d in constants.MOLECULES_DB.items():
    mw_calc = 12.011 * d["nC"] + 1.008 * d["nH"] + 15.999 * d["nO"]
    diff = abs(mw_calc - d["Mw"])
    max_mw_diff = max(max_mw_diff, diff)
    print(f"{name:12s} | Mw_DB = {d['Mw']:8.3f} g/mol | Mw_calc = {mw_calc:8.3f} g/mol | |diff| = {diff:.4f} g/mol")
print(f"\nMaximum stoichiometric molecular-weight discrepancy = {max_mw_diff:.4f} g/mol")
assert max_mw_diff < 0.02''',
        "ex1_explain": r'''**Discussion.** Every molecule in `constants.MOLECULES_DB` satisfies exact atomic mass conservation $M_w = \sum_e A_e n_e$ to within $0.001\ \mathrm{g/mol}$, the rounding of the tabulated molecular weights to three decimals. A check of this kind catches typing errors in a table of properties.''',
        "ex2_problem": r'''Quantify the exact relative error when one enters $T = 25\ ^\circ\mathrm{C}$ instead of $298.15\ \mathrm{K}$ into the ideal-gas law at $P = 10^5\ \mathrm{Pa}$, and verify programmatically that `foundations.ideal_gas_molar_volume` raises a `ValueError` for $T = 0\ ^\circ\mathrm{C}$ ($0.0$) or gauge pressure $P_g = 0\ \mathrm{barg}$ ($0.0$).''',
        "ex2_code": r'''heading("Exercise 2: Diagnostic Failure-Mode Audit of Celsius & Gauge-Pressure Bugs")
Vm_true = foundations.ideal_gas_molar_volume(298.15, 1.0e5)
Vm_celsius_bug = foundations.ideal_gas_molar_volume(25.0, 1.0e5)
rel_err_celsius = abs(Vm_celsius_bug - Vm_true) / Vm_true
print(f"True Vm at 298.15 K = {Vm_true*1e3:.4f} L/mol | Buggy Vm at '25' = {Vm_celsius_bug*1e3:.4f} L/mol | Relative Error = {rel_err_celsius*100:.2f}%")
assert np.isclose(rel_err_celsius, (298.15 - 25.0) / 298.15, rtol=1e-14)

for bad_T, bad_P in [(0.0, 1.0e5), (298.15, 0.0), (-15.0, 1.0e5)]:
    raised = False
    try:
        foundations.ideal_gas_molar_volume(bad_T, bad_P)
    except ValueError:
        raised = True
    assert raised, f"Expected ValueError for (T={bad_T}, P={bad_P})"
print("All non-positive temperature/pressure calls properly rejected with ValueError.")''',
        "ex2_explain": r'''**Discussion.** Plugging $T = 25$ instead of $298.15\ \mathrm{K}$ underpredicts the gas molar volume by $(298.15 - 25)/298.15 = 91.615\%$, while $0\ ^\circ\mathrm{C}$ or $0\ \mathrm{barg}$ produces zero or division-by-zero—demonstrating why strict `_K` and `_Pa` suffixes and positivity assertions are mandatory.''',
        "ex3_problem": r'''Implement `ideal_gas_mass_density_table(species_names, T_K, P_Pa)` returning an array of ideal-gas mass densities $\rho_i = P M_{w,i}\times 10^{-3} / (R T)\ [\mathrm{kg/m^3}]$, and verify on `['methane', 'ethane', 'propane', 'n-butane']` at $298.15\ \mathrm{K}$ and $10^5\ \mathrm{Pa}$ that $\rho_i / \rho_{\mathrm{methane}} = M_{w,i} / M_{w,\mathrm{methane}}$ to machine precision.''',
        "ex3_code": r'''heading("Exercise 3: Implement It Yourself — ideal_gas_mass_density_table")
def ideal_gas_mass_density_table(species_names: list[str], T_K: float, P_Pa: float) -> np.ndarray:
    """Compute ideal-gas mass densities rho [kg/m^3] for a list of species in MOLECULES_DB."""
    Vm = foundations.ideal_gas_molar_volume(T_K, P_Pa)
    mw_kg = np.array([constants.MOLECULES_DB[s]["Mw"] * 1e-3 for s in species_names], dtype=float)
    return mw_kg / Vm

light_alkanes = ["methane", "ethane", "propane", "n-butane"]
rho_vec = ideal_gas_mass_density_table(light_alkanes, constants.T_STD, constants.P_STD)
mw_vec = np.array([constants.MOLECULES_DB[s]["Mw"] for s in light_alkanes])
for s, r_val, m_val in zip(light_alkanes, rho_vec, mw_vec):
    print(f"{s:10s} | Mw = {m_val:6.3f} g/mol | rho(298.15 K, 1 bar) = {r_val:.5f} kg/m^3")

assert np.allclose(rho_vec / rho_vec[0], mw_vec / mw_vec[0], rtol=1e-15)''',
        "ex3_takeaway": r'''**Discussion.** Because all ideal gases occupy the same molar volume $V_m(T,P) = RT/P$ at fixed $(T,P)$ (Avogadro's principle), their mass densities scale in exact proportion to their molecular weights $\rho_i / \rho_j = M_{w,i} / M_{w,j}$.''',
    },
    {
        "num": r'''01''',
        "slug": r'''01_vectorized_numpy_arrays_replacing_spreadsheets''',
        "title": r'''1. NumPy arrays in place of spreadsheets''',
        "hook": r'''In industrial process engineering and high-throughput materials screening, datasets routinely contain thousands of time snapshots across dozens of sensors or chemical species. Evaluating thermodynamic correlations or mass-balance closures cell-by-cell in a spreadsheet—or via nested Python `for` loops—is slow, opaque, and prone to copy-paste indexing errors. NumPy replaces explicit loops with vectorized contiguous C-array arithmetic and directional axis reductions (`axis=0` down rows vs. `axis=1` across columns). This lecture covers 1-D and 2-D array vectorization, broadcasting with `keepdims=True`, and vectorized Arrhenius reaction-rate grids.''',
        "objectives": [
            r'''Replace cell-by-cell spreadsheet formulas and Python `for` loops with vectorized `np.ndarray` expressions.''',
            r'''Distinguish `axis=0` (down rows / per-feature time-averaging) from `axis=1` (across columns / per-snapshot mole-fraction closure).''',
            r'''Use `keepdims=True` and 2-D array broadcasting (`(N, 1) * (1, M)`) to evaluate multi-reaction Arrhenius rate surfaces without loops.''',
            r'''Verify exact stoichiometric mole-fraction closure $\sum_{j=1}^d x_{i,j} = 1$ across multi-sensor reactor datasets.''',
        ],
        "sec1_md": r'''## 1. Principles and governing equations

Consider a multi-species chemical reactor dataset represented as a 2-D matrix of molar concentrations $\mathbf{C} \in \mathbb{R}^{N \times d}$, where row $i \in \{1,\dots,N\}$ is a time snapshot and column $j \in \{1,\dots,d\}$ is a chemical species ($C_{i,j}$ in $\mathrm{mol/m^3}$):

1. **Row-Wise Reduction (`axis=1`) — Total Molar Concentration & Mole-Fraction Closure:**
   $$C_{\mathrm{tot},i} = \sum_{j=1}^d C_{i,j}, \qquad x_{i,j} = \frac{C_{i,j}}{C_{\mathrm{tot},i}} \implies \sum_{j=1}^d x_{i,j} = 1 \quad \forall i \in \{1,\dots,N\} \tag{1.1}$$
2. **Column-Wise Reduction (`axis=0`) — Time-Averaged Species Concentration:**
   $$\bar{C}_j = \frac{1}{N}\sum_{i=1}^N C_{i,j} \quad \forall j \in \{1,\dots,d\} \tag{1.2}$$
3. **2-D Broadcasted Arrhenius Rate Grid** across $N_T$ temperatures $\mathbf{T} \in \mathbb{R}^{N_T \times 1}$ and $M$ parallel reactions with pre-exponential factors $\mathbf{A} \in \mathbb{R}^{1 \times M}$ and activation energies $\mathbf{E}_a \in \mathbb{R}^{1 \times M}$:
   $$k_{i,m} = A_m \exp\!\left(-\frac{E_{a,m}}{R T_i}\right) \in \mathbb{R}^{N_T \times M} \tag{1.3}$$''',
        "demo1_code": r'''heading("Demonstration 1: Vectorized Pitzer Vapor-Pressure Curve Across 16 Species x 4 Temperatures")
T_grid_K = np.array([250.0, 300.0, 350.0, 400.0])  # shape (4,)
species_names = list(constants.MOLECULES_DB.keys())
Tc_vec = np.array([constants.MOLECULES_DB[s]["Tc"] for s in species_names])[:, None]     # shape (16, 1)
Pc_vec = np.array([constants.MOLECULES_DB[s]["Pc"] for s in species_names])[:, None]     # shape (16, 1)
om_vec = np.array([constants.MOLECULES_DB[s]["omega"] for s in species_names])[:, None]  # shape (16, 1)

Tr_mat = T_grid_K[None, :] / Tc_vec  # broadcasted shape (16, 4)
Psat_MPa = Pc_vec * foundations.pitzer_vapor_pressure_reduced(Tr_mat, om_vec)
Psat_MPa = np.where(Tr_mat <= 1.0, Psat_MPa, np.nan)   # no vapour pressure above the critical temperature

print(f"{'Species':12s} | " + " | ".join(f"Psat({t:.0f}K) [MPa]" for t in T_grid_K))
print("-" * 86)
for idx in [0, 3, 4, 11, 12, 13]:
    row_vals = " | ".join(f"{Psat_MPa[idx, j]:15.5f}" for j in range(len(T_grid_K)))
    print(f"{species_names[idx]:12s} | {row_vals}")

assert Psat_MPa.shape == (16, 4)
dP = np.diff(Psat_MPa, axis=1)
assert np.all(dP[np.isfinite(dP)] > 0.0)  # vapour pressure increases with T for every species below its critical point
print("nan: the temperature is above the critical temperature of the species")''',
        "post1_sec2_md": r'''**What Demonstration 1 shows.** One array expression, with no Python loop over species or temperatures, evaluated the correlation on a grid of $16 \times 4 = 64$ states. Where the temperature is above the critical temperature of the species (methane in every column of the table) there is no vapour pressure, and the entry is set to `nan`; the correlation itself would return a large, meaningless number there. Along every row the vapour pressure increases with temperature, as it must.

---

## 2. Numerical walkthrough

The most common array bug in scientific Python is confusing `axis=0` and `axis=1`, or omitting `keepdims=True` when dividing a matrix `(N, d)` by its row sums `(N, 1)`. Let us trace the exact array shapes step by step on a 25-snapshot, 4-species reactor concentration matrix $\mathbf{C} \in \mathbb{R}^{25 \times 4}$.''',
        "demo2_code": r'''heading("Demonstration 2: Step-by-Step Shape & Axis-Reduction Walkthrough (keepdims=True)")
rng = np.random.default_rng(101)
C_mol_m3 = rng.uniform(0.5, 4.0, size=(25, 4))  # 25 snapshots, 4 species [A, B, C, D]

C_tot_row = np.sum(C_mol_m3, axis=1, keepdims=True)  # shape (25, 1)
C_mean_col = np.mean(C_mol_m3, axis=0)               # shape (4,)
x_frac = C_mol_m3 / C_tot_row                        # (25, 4) / (25, 1) -> (25, 4)

row_sums = np.sum(x_frac, axis=1)
col_means = np.mean(x_frac, axis=0)
print(f"C_mol_m3.shape   = {C_mol_m3.shape}")
print(f"C_tot_row.shape  = {C_tot_row.shape}  (axis=1 with keepdims=True)")
print(f"C_mean_col.shape = {C_mean_col.shape}     (axis=0 per-species time average)")
print(f"Mole-fraction row-sum range: [{np.min(row_sums):.16f}, {np.max(row_sums):.16f}]")
print(f"Time-averaged mole fractions: {np.round(col_means, 4)} (sum = {np.sum(col_means):.16f})")

assert C_tot_row.shape == (25, 1) and C_mean_col.shape == (4,)
assert np.allclose(row_sums, 1.0, atol=1e-15)
assert np.isclose(np.sum(col_means), 1.0, atol=1e-15)''',
        "post2_sec3_md": r'''**What Demonstration 2 shows.** Retaining the singleton dimension via `keepdims=True` gives `C_tot_row` shape `(25, 1)`, so `C_mol_m3 / C_tot_row` divides each snapshot's concentrations by *that snapshot's* total molar concentration. Both every instantaneous snapshot and the time-averaged mole-fraction vector satisfy exact stoichiometric closure $\sum_{j=1}^4 x_j = 1.0000000000000000$.

---

## 3. Worked case study

Let us compare a correct row-normalized mole-fraction matrix (`axis=1, keepdims=True`) against the common mistake of normalizing by `axis=0` (column sums), and then compute the mixture-averaged molecular weight $\bar{M}_{w,i} = \sum_{j=1}^4 x_{i,j} M_{w,j}$ via matrix-vector multiplication `x_frac @ Mw_species`.''',
        "demo3_code": r'''heading("Demonstration 3: Mixture Molecular Weight & Diagnosing the axis=0 Normalization Bug")
species_4 = ["methane", "ethane", "propane", "n-butane"]
Mw_4 = np.array([constants.MOLECULES_DB[s]["Mw"] for s in species_4])  # shape (4,)

# Correct mixture molecular weight at each of the 25 snapshots via matrix-vector product:
Mw_mix = x_frac @ Mw_4  # (25, 4) @ (4,) -> (25,)

# Buggy normalization across axis=0 (normalizes columns across time instead of species at fixed time):
x_buggy_axis0 = C_mol_m3 / np.sum(C_mol_m3, axis=0, keepdims=True)
buggy_row_sums = np.sum(x_buggy_axis0, axis=1)

print(f"True mixture Mw range across 25 snapshots: {np.min(Mw_mix):.2f} to {np.max(Mw_mix):.2f} g/mol (bounds: [{Mw_4[0]:.2f}, {Mw_4[-1]:.2f}])")
print(f"Correct axis=1 row sums min/max: {np.min(row_sums):.6f} / {np.max(row_sums):.6f}")
print(f"Buggy   axis=0 row sums min/max: {np.min(buggy_row_sums):.6f} / {np.max(buggy_row_sums):.6f} (not mole fractions)")

assert np.all((Mw_mix >= Mw_4[0]) & (Mw_mix <= Mw_4[-1]))
assert not np.allclose(buggy_row_sums, 1.0, atol=1e-2)''',
        "post3_sec4_md": r'''**What Demonstration 3 shows.** Each row of `x_frac` sums to one, so the molecular weight of the mixture lies between those of pure methane ($16.043\ \mathrm{g/mol}$) and pure *n*-butane ($58.123\ \mathrm{g/mol}$): here between $29.5$ and $45.2\ \mathrm{g/mol}$. Dividing by the sums along `axis=0` instead runs without an error and gives rows that sum to between $0.09$ and $0.21$, which is not a composition. Only a check of the row sums reveals the mistake.

---

## 4. What if: sensitivity to the parameters

How does reaction selectivity shift with temperature across a parallel reaction network? Consider 3 competing reactions ($m = 1, 2, 3$) with pre-exponential factors $A = [10^7,\, 5\times 10^8,\, 2\times 10^{10}]\ \mathrm{s^{-1}}$ and activation energies $E_a = [45,\, 58,\, 72]\ \mathrm{kJ/mol}$. Let us sweep $T \in [300, 500]\ \mathrm{K}$ using 2-D broadcasting and track the instantaneous selectivity $S_m(T) = k_m(T) / \sum_{l=1}^3 k_l(T)$.''',
        "demo4_code": r'''heading("Demonstration 4: Broadcasted 2-D Arrhenius Rate & Selectivity Sweep Across T = 300..500 K")
T_sweep = np.linspace(300.0, 500.0, 9)[:, None]         # shape (9, 1)
A_vec = np.array([[1.0e7, 5.0e8, 2.0e10]])              # shape (1, 3)
Ea_J = np.array([[45.0e3, 58.0e3, 72.0e3]])             # shape (1, 3)

k_grid = A_vec * np.exp(-Ea_J / (constants.R * T_sweep))  # shape (9, 3)
S_grid = k_grid / np.sum(k_grid, axis=1, keepdims=True)   # selectivity fractions summing to 1

print(f"{'T [K]':>7s} | {'k1 [1/s]':>11s} | {'k2 [1/s]':>11s} | {'k3 [1/s]':>11s} | {'S1':>7s} | {'S2':>7s} | {'S3':>7s} | {'Dominant Rxn':>12s}")
print("-" * 92)
for i in range(len(T_sweep)):
    dom = int(np.argmax(S_grid[i])) + 1
    print(f"{T_sweep[i,0]:7.1f} | {k_grid[i,0]:11.4e} | {k_grid[i,1]:11.4e} | {k_grid[i,2]:11.4e} | {S_grid[i,0]:7.3f} | {S_grid[i,1]:7.3f} | {S_grid[i,2]:7.3f} | {'Reaction ' + str(dom):>12s}")

assert k_grid.shape == (9, 3)
assert np.allclose(np.sum(S_grid, axis=1), 1.0, atol=1e-15)
assert np.argmax(S_grid[0]) == 0 and np.argmax(S_grid[-1]) == 2''',
        "post4_inside_md": r'''**What Demonstration 4 shows.** At $300\ \mathrm{K}$ the reaction with the lowest activation energy (Reaction 1, $45\ \mathrm{kJ/mol}$) takes $76\ \%$ of the conversion. Its share falls as the temperature rises: Reaction 2 is the largest between $400$ and $450\ \mathrm{K}$, and above about $460\ \mathrm{K}$ the reaction with the highest activation energy (Reaction 3, $72\ \mathrm{kJ/mol}$) is the largest, with $49\ \%$ at $500\ \mathrm{K}$. The Arrhenius parameters are assumed values chosen for illustration.

---

## Inside the algorithm

Below we verify that our vectorized pure-NumPy 2-D Arrhenius evaluation and ideal-gas molar volume grid match explicit element-by-element loop evaluation to machine precision ($< 10^{-15}$).''',
        "inside_code": r'''heading("Inside the Algorithm: Vectorized Broadcasting vs Explicit Double For-Loop")
k_loop = np.zeros_like(k_grid)
for i in range(T_sweep.shape[0]):
    for m in range(A_vec.shape[1]):
        k_loop[i, m] = A_vec[0, m] * np.exp(-Ea_J[0, m] / (constants.R * T_sweep[i, 0]))

max_rel_diff = float(np.max(np.abs(k_grid - k_loop) / k_loop))
print("by hand (vectorized broadcasting) row 0:", k_grid[0])
print("reference (explicit double loop)  row 0:", k_loop[0])
print(f"Maximum relative difference across (9 x 3) grid = {max_rel_diff:.2e}")
assert np.allclose(k_grid, k_loop, rtol=1e-15, atol=1e-15)''',
        "exercises_md": r'''## Exercises

1. **Conceptual & Analytical Verification (Exact Arrhenius Crossover Temperature):** Derive and compute the exact analytical crossover temperature $T_{13}^* = (E_{a,3} - E_{a,1}) / [R \ln(A_3 / A_1)]$ where Reaction 3 ($A_3 = 2\times 10^{10}\ \mathrm{s^{-1}}, E_{a,3} = 72\ \mathrm{kJ/mol}$) overtakes Reaction 1 ($A_1 = 10^7\ \mathrm{s^{-1}}, E_{a,1} = 45\ \mathrm{kJ/mol}$), and verify numerically that $k_1(T_{13}^*) = k_3(T_{13}^*)$ to $< 10^{-14}$ relative error.
2. **Diagnostic Failure-Mode Audit (Missing `keepdims=True` Shape Broadcast Error):** Demonstrate that attempting to normalize a `(25, 4)` concentration matrix `C_mol_m3` by `np.sum(C_mol_m3, axis=1)` *without* `keepdims=True` raises a `ValueError` due to incompatible trailing shapes `(25, 4)` vs. `(25,)`, and show how `keepdims=True` or `[:, None]` resolves it cleanly.
3. **Implement It Yourself (`vectorized_ideal_gas_density_grid`):** Implement a function `vectorized_ideal_gas_density_grid(Mw_g_mol, T_grid_K, P_grid_Pa)` using 3-D array broadcasting (`Mw[:, None, None]`, `T[None, :, None]`, `P[None, None, :]`) that computes the `(n_species, n_T, n_P)` ideal-gas mass density tensor in one line without loops, and verify its shape and values on 4 alkanes $\times$ 5 temperatures $\times$ 3 pressures.''',
        "check_code": r'''heading("A first check for the exercises of Lecture 1")
T_cross_13 = (72.0e3 - 45.0e3) / (constants.R * np.log(2.0e10 / 1.0e7))
k1_star = 1.0e7 * np.exp(-45.0e3 / (constants.R * T_cross_13))
k3_star = 2.0e10 * np.exp(-72.0e3 / (constants.R * T_cross_13))
print(f"Exact Arrhenius crossover T_13* = {T_cross_13:.4f} K | k1(T*) = {k1_star:.6f} s^-1 | k3(T*) = {k3_star:.6f} s^-1")
assert np.isclose(k1_star, k3_star, rtol=1e-14)
print("The check passed. Worked solutions to Exercises 1 to 3 are in the solutions notebook of this lecture.")''',
        "ex1_problem": r'''Derive and compute the exact analytical crossover temperature $T_{13}^* = (E_{a,3} - E_{a,1}) / [R \ln(A_3 / A_1)]$ where Reaction 3 ($A_3 = 2\times 10^{10}\ \mathrm{s^{-1}}, E_{a,3} = 72\ \mathrm{kJ/mol}$) overtakes Reaction 1 ($A_1 = 10^7\ \mathrm{s^{-1}}, E_{a,1} = 45\ \mathrm{kJ/mol}$), and verify numerically that $k_1(T_{13}^*) = k_3(T_{13}^*)$ to $< 10^{-14}$ relative error.''',
        "ex1_code": r'''heading("Exercise 1: Exact Analytical Arrhenius Crossover Temperature Verification")
A1, Ea1 = 1.0e7, 45.0e3
A3, Ea3 = 2.0e10, 72.0e3
T_cross_exact = (Ea3 - Ea1) / (constants.R * np.log(A3 / A1))
k1_at_cross = A1 * np.exp(-Ea1 / (constants.R * T_cross_exact))
k3_at_cross = A3 * np.exp(-Ea3 / (constants.R * T_cross_exact))
print(f"Analytical crossover temperature T_13* = {T_cross_exact:.4f} K")
print(f"k1(T*) = {k1_at_cross:.8f} s^-1 | k3(T*) = {k3_at_cross:.8f} s^-1 | Rel diff = {abs(k1_at_cross - k3_at_cross)/k1_at_cross:.2e}")
assert 420.0 < T_cross_exact < 435.0
assert np.isclose(k1_at_cross, k3_at_cross, rtol=1e-14)''',
        "ex1_explain": r'''**Discussion.** Setting $A_1 \exp(-E_{a,1}/RT^*) = A_3 \exp(-E_{a,3}/RT^*)$ and taking natural logarithms yields $T^* = (E_{a,3}-E_{a,1})/[R\ln(A_3/A_1)] = 427.23\ \mathrm{K}$, confirming the exact temperature where the high-activation-energy pathway overtakes the low-activation-energy pathway.''',
        "ex2_problem": r'''Demonstrate that normalizing a `(25, 4)` matrix `C_mol_m3` by `np.sum(C_mol_m3, axis=1)` without `keepdims=True` raises a `ValueError`, and verify that `keepdims=True` restores exact row-wise broadcasting.''',
        "ex2_code": r'''heading("Exercise 2: Diagnostic Failure-Mode Audit of Missing keepdims=True")
rng = np.random.default_rng(101)
C_mat = rng.uniform(0.5, 4.0, size=(25, 4))
row_sum_1d = np.sum(C_mat, axis=1)  # shape (25,)
caught_bcast_err = False
try:
    _ = C_mat / row_sum_1d  # (25, 4) / (25,) -> trailing dimensions 4 vs 25 clash
except ValueError as exc:
    caught_bcast_err = True
    print(f"Caught expected broadcasting ValueError: {exc}")

x_valid = C_mat / np.sum(C_mat, axis=1, keepdims=True)
assert caught_bcast_err
assert np.allclose(np.sum(x_valid, axis=1), 1.0, atol=1e-15)
print("keepdims=True shape (25, 1) broadcasts cleanly across (25, 4).")''',
        "ex2_explain": r'''**Discussion.** NumPy aligns array shapes from the **rightmost (trailing) dimension**. Dividing `(25, 4)` by `(25,)` compares trailing axes `4` and `25` and fails; `keepdims=True` preserves shape `(25, 1)` so trailing axis `1` broadcasts across `4` species.''',
        "ex3_problem": r'''Implement `vectorized_ideal_gas_density_grid(Mw_g_mol, T_grid_K, P_grid_Pa)` using 3-D broadcasting to return an `(n_species, n_T, n_P)` density tensor in $\mathrm{kg/m^3}$, and verify on 4 alkanes $\times$ 5 temperatures $\times$ 3 pressures.''',
        "ex3_code": r'''heading("Exercise 3: Implement It Yourself — 3-D Broadcasted Ideal-Gas Density Tensor")
def vectorized_ideal_gas_density_grid(Mw_g_mol: np.ndarray, T_grid_K: np.ndarray, P_grid_Pa: np.ndarray) -> np.ndarray:
    """Return 3-D tensor rho[i_species, j_T, k_P] in kg/m^3 via 3-D broadcasting."""
    mw_kg = np.asarray(Mw_g_mol, dtype=float)[:, None, None] * 1e-3
    Vm_tp = foundations.ideal_gas_molar_volume(
        np.asarray(T_grid_K, dtype=float)[None, :, None],
        np.asarray(P_grid_Pa, dtype=float)[None, None, :],
    )
    return mw_kg / Vm_tp

mw_4 = np.array([constants.MOLECULES_DB[s]["Mw"] for s in ["methane", "ethane", "propane", "n-butane"]])
t_5 = np.linspace(250.0, 450.0, 5)
p_3 = np.array([1.0e5, 5.0e5, 2.0e6])
rho_3d = vectorized_ideal_gas_density_grid(mw_4, t_5, p_3)
print("3-D density tensor shape:", rho_3d.shape)
print("Propane density at 350 K, 5 bar =", f"{rho_3d[2, 2, 1]:.4f} kg/m^3")
assert rho_3d.shape == (4, 5, 3)
assert np.isclose(rho_3d[2, 2, 1], (mw_4[2] * 1e-3) * 5.0e5 / (constants.R * 350.0), rtol=1e-15)''',
        "ex3_takeaway": r'''**Discussion.** 3-D singleton-axis slicing (`[:, None, None]`, `[None, :, None]`, `[None, None, :]`) generalizes 2-D tables to arbitrary-rank thermodynamic property tensors without a single Python loop.''',
    },
    {
        "num": r'''02''',
        "slug": r'''02_matrix_operations_broadcasting_and_linear_solvers''',
        "title": r'''2. Matrices, broadcasting and linear systems''',
        "hook": r'''Steady-state multi-unit mass balances, reaction stoichiometry networks, and molecular distance kernels all reduce to two fundamental linear algebra operations: solving linear systems $\mathbf{A}\mathbf{x} = \mathbf{b}$ and computing all-pairs squared Euclidean distance matrices $D_{ij}^{(2)} = \|\mathbf{x}_i - \mathbf{x}_j\|_2^2$. Many beginners mistakenly write `np.linalg.inv(A) @ b` instead of `np.linalg.solve(A, b)` or write slow double `for` loops to compute pairwise distances. In this lecture, you will formulate multi-column distillation balances as linear systems and build loop-free all-pairs distance matrices via 3-D broadcasting (`foundations.all_pairs_squared_distances`).''',
        "objectives": [
            r'''Formulate multi-stream chemical component mass balances as linear systems $\mathbf{A}\mathbf{f} = \mathbf{b}$ and solve them via LU factorization (`np.linalg.solve`).''',
            r'''Compute all-pairs squared Euclidean distance matrices $D_{ij}^{(2)} = \|\mathbf{x}_{1,i} - \mathbf{x}_{2,j}\|_2^2$ in one vectorized expression using `foundations.all_pairs_squared_distances`.''',
            r'''Verify exact mathematical properties of distance matrices: symmetry ($D_{ij} = D_{ji}$), zero diagonal ($D_{ii} = 0$), and the Gram matrix identity.''',
            r'''Quantify why `np.linalg.solve(A, b)` is superior to explicit matrix inversion `np.linalg.inv(A) @ b` on ill-conditioned systems.''',
        ],
        "sec1_md": r'''## 1. Principles and governing equations

### 1.1 Steady-State Multi-Unit Component Mass Balances
For a separation train partitioning a feed vector $\mathbf{b} \in \mathbb{R}^{C}$ ($C$ chemical components in $\mathrm{kmol/h}$) into $S = C$ product streams with molar flow rates $\mathbf{f} \in \mathbb{R}^{S}$ and known stream mole-fraction composition matrix $A_{c,s}$ (component $c$ in stream $s$, with $\sum_{c=1}^C A_{c,s} = 1$), steady-state component conservation requires:

$$\sum_{s=1}^S A_{c,s} f_s = b_c \quad \Longleftrightarrow \quad \mathbf{A}\mathbf{f} = \mathbf{b} \tag{1.1}$$

Summing Equation (1.1) over all components $c = 1,\dots,C$ automatically enforces overall molar closure $\sum_{s=1}^S f_s = \sum_{c=1}^C b_c = F_{\mathrm{tot}}$.

### 1.2 All-Pairs Squared Euclidean Distance Matrix
Given two point clouds $\mathbf{X}_1 \in \mathbb{R}^{N_1 \times d}$ and $\mathbf{X}_2 \in \mathbb{R}^{N_2 \times d}$ (e.g., 3-D atomic coordinates in $\mathrm{\AA}$ or standardized process states), the all-pairs squared Euclidean distance matrix $\mathbf{D}^{(2)} \in \mathbb{R}^{N_1 \times N_2}$ is:

$$D_{ij}^{(2)} = \|\mathbf{x}_{1,i} - \mathbf{x}_{2,j}\|_2^2 = \sum_{k=1}^d (X_{1,ik} - X_{2,jk})^2 = \|\mathbf{x}_{1,i}\|_2^2 + \|\mathbf{x}_{2,j}\|_2^2 - 2\mathbf{x}_{1,i}^\top\mathbf{x}_{2,j} \tag{1.2}$$''',
        "demo1_code": r'''heading("Demonstration 1: 3-Column BTX Distillation Train Component Mass Balance (A @ f = b)")
# Components: [Benzene, Toluene, p-Xylene]; Streams: [Distillate D, Side-draw S, Bottoms B]
A_comp = np.array([
    [0.90, 0.15, 0.02],  # Benzene mole fractions
    [0.09, 0.78, 0.10],  # Toluene mole fractions
    [0.01, 0.07, 0.88],  # p-Xylene mole fractions
])
b_feed = np.array([40.0, 35.0, 25.0])  # Feed component flows [kmol/h] (Total = 100 kmol/h)

f_streams = np.linalg.solve(A_comp, b_feed)
residual_inf = float(np.max(np.abs(A_comp @ f_streams - b_feed)))

for s_name, f_val in zip(["Distillate (D)", "Side-Draw  (S)", "Bottoms    (B)"], f_streams):
    print(f"{s_name:16s} = {f_val:10.4f} kmol/h")
print(f"Total product flow sum(f) = {np.sum(f_streams):.6f} kmol/h vs Total feed = {np.sum(b_feed):.6f} kmol/h")
print(f"Component balance residual ||A @ f - b||_inf = {residual_inf:.2e} kmol/h")

assert np.allclose(np.sum(A_comp, axis=0), 1.0, atol=1e-15)
assert np.allclose(A_comp @ f_streams, b_feed, atol=1e-13)
assert np.isclose(np.sum(f_streams), np.sum(b_feed), rtol=1e-14)''',
        "post1_sec2_md": r'''**What Demonstration 1 shows.** Because each column of $\mathbf{A}$ sums to $1.0$ ($\mathbf{1}^\top\mathbf{A} = \mathbf{1}^\top$), multiplying $\mathbf{A}\mathbf{f} = \mathbf{b}$ on the left by $\mathbf{1}^\top$ guarantees $\mathbf{1}^\top\mathbf{f} = \mathbf{1}^\top\mathbf{b} = 100.000000\ \mathrm{kmol/h}$, and `np.linalg.solve` satisfies all three component balances to $7.1\times 10^{-15}\ \mathrm{kmol/h}$.

---

## 2. Numerical walkthrough

How does `foundations.all_pairs_squared_distances(X1, X2)` compute all $N_1 \times N_2$ pairwise squared distances without loops? By inserting singleton axes:
- `X1[:, None, :]` has shape `(N1, 1, d)`
- `X2[None, :, :]` has shape `(1, N2, d)`
- Their difference `diff = X1[:, None, :] - X2[None, :, :]` broadcasts to shape `(N1, N2, d)`
- Summing squares along the last axis `np.sum(diff ** 2, axis=-1)` collapses axis `-1` (`d`) to yield `(N1, N2)`.

Let us verify this 3-D broadcasting identity against the Gram-matrix inner-product expansion (Equation 1.2).''',
        "demo2_code": r'''heading("Demonstration 2: 3-D Broadcasting All-Pairs Distance Matrix vs Gram Matrix Identity")
rng = np.random.default_rng(202)
X_pts = rng.normal(0.0, 2.0, size=(30, 4))

D2_bcast = foundations.all_pairs_squared_distances(X_pts, X_pts)
sq_norms = np.sum(X_pts ** 2, axis=1)
D2_gram = sq_norms[:, None] + sq_norms[None, :] - 2.0 * (X_pts @ X_pts.T)

print(f"X_pts.shape = {X_pts.shape} -> D2_bcast.shape = {D2_bcast.shape}")
print(f"Max discrepancy ||D2_bcast - D2_gram||_inf = {np.max(np.abs(D2_bcast - D2_gram)):.2e}")
print(f"Symmetry residual ||D2 - D2.T||_inf        = {np.max(np.abs(D2_bcast - D2_bcast.T)):.2e}")
print(f"Diagonal residual ||diag(D2)||_inf         = {np.max(np.abs(np.diag(D2_bcast))):.2e}")

assert np.allclose(D2_bcast, D2_gram, atol=1e-13)
assert np.allclose(D2_bcast, D2_bcast.T, atol=1e-15)
assert np.allclose(np.diag(D2_bcast), 0.0, atol=1e-15)''',
        "post2_sec3_md": r'''**What Demonstration 2 shows.** The broadcast differences and the expansion through inner products agree to $3\times 10^{-14}$. The broadcast form is exactly symmetric with exact zeros on the diagonal, because `X_pts[i] - X_pts[i]` is computed as a difference of equal numbers; the expanded form subtracts large, nearly equal numbers when two points are close and can lose digits there.

---

## 3. Worked case study

In molecular modelling and radial basis function (RBF) force fields, we compute all-pairs interatomic distances $r_{ij} = \sqrt{D_{ij}^{(2)}}$ from 3-D Cartesian atomic coordinates $\mathbf{R} \in \mathbb{R}^{N_{\mathrm{atoms}} \times 3}$. Let us construct the exact tetrahedral 3-D geometry of a **methane ($\mathrm{CH_4}$) molecule** with $\mathrm{C-H}$ bond length $r_{\mathrm{CH}} = 1.090\ \mathrm{\AA}$ and verify the $\mathrm{H\cdots H}$ non-bonded distance $r_{\mathrm{HH}} = \sqrt{8/3}\,r_{\mathrm{CH}} \approx 1.780\ \mathrm{\AA}$.''',
        "demo3_code": r'''heading("Demonstration 3: Tetrahedral Methane (CH4) Interatomic Distance Matrix in Angstroms")
r_CH = 1.090  # C-H bond length in Angstroms
s_tet = r_CH / np.sqrt(3.0)
R_CH4 = np.array([
    [ 0.0,    0.0,    0.0  ],  # Atom 0: central Carbon
    [ s_tet,  s_tet,  s_tet],  # Atom 1: H1
    [ s_tet, -s_tet, -s_tet],  # Atom 2: H2
    [-s_tet,  s_tet, -s_tet],  # Atom 3: H3
    [-s_tet, -s_tet,  s_tet],  # Atom 4: H4
])
D_CH4 = np.sqrt(foundations.all_pairs_squared_distances(R_CH4, R_CH4))
atom_labels = ["C ", "H1", "H2", "H3", "H4"]
print("Interatomic distance matrix D_ij [Angstrom]:")
for i, lbl in enumerate(atom_labels):
    print(f"  {lbl} | " + "  ".join(f"{D_CH4[i, j]:6.4f}" for j in range(5)))

r_HH_exact = np.sqrt(8.0 / 3.0) * r_CH
print(f"\nComputed C-H bond lengths = {D_CH4[0, 1:]}")
print(f"Computed H..H distance = {D_CH4[1, 2]:.6f} A vs exact tetrahedral sqrt(8/3)*r_CH = {r_HH_exact:.6f} A")
assert np.allclose(D_CH4[0, 1:], r_CH, rtol=1e-15)
assert np.allclose(D_CH4[1:, 1:] + np.eye(4) * r_HH_exact, r_HH_exact, rtol=1e-15)''',
        "post3_sec4_md": r'''**What Demonstration 3 shows.** In one call to `foundations.all_pairs_squared_distances`, the $5\times 5$ interatomic distance matrix recovers all four $\mathrm{C-H}$ covalent bond lengths ($1.0900\ \mathrm{\AA}$) in row/column 0 and all six equal tetrahedral $\mathrm{H\cdots H}$ distances ($1.7800\ \mathrm{\AA}$, corresponding to the tetrahedral bond angle $\arccos(-1/3) = 109.47^\circ$) in the $4\times 4$ hydrogen block.

---

## 4. What if: sensitivity to the parameters

What happens to a distillation mass-balance linear system $\mathbf{A}(\varepsilon)\mathbf{f} = \mathbf{b}$ when two product streams have nearly identical compositions (separated by a small composition difference $\varepsilon \to 0$)? Let us sweep $\varepsilon \in \{10^{-1}, 10^{-3}, 10^{-6}, 10^{-9}, 10^{-12}\}$ and track the matrix condition number $\kappa(\mathbf{A})$ and forward solution accuracy.''',
        "demo4_code": r'''heading("Demonstration 4: Near-Collinear Stream Compositions & Condition Number Sweep")
eps_list = [1e-1, 1e-3, 1e-6, 1e-9, 1e-12]
f_true = np.array([45.0, 30.0, 25.0])
print(f"{'eps':>10s} | {'cond(A)':>14s} | {'||f_solve - f_true||':>20s} | {'||f_inv - f_true||':>18s}")
print("-" * 72)
for eps in eps_list:
    A_eps = np.array([
        [0.80, 0.80 - eps, 0.05],
        [0.15, 0.15 + eps, 0.15],
        [0.05, 0.05,       0.80],
    ])
    b_eps = A_eps @ f_true
    f_solve = np.linalg.solve(A_eps, b_eps)
    f_inv = np.linalg.inv(A_eps) @ b_eps
    err_solve = float(np.linalg.norm(f_solve - f_true))
    err_inv = float(np.linalg.norm(f_inv - f_true))
    print(f"{eps:10.1e} | {np.linalg.cond(A_eps):14.3e} | {err_solve:20.3e} | {err_inv:18.3e}")

assert np.linalg.cond(A_eps) > 1e11''',
        "post4_inside_md": r'''**What Demonstration 4 shows.** When two product streams have nearly the same composition ($\varepsilon \to 10^{-12}$), two columns of $\mathbf{A}$ are nearly parallel and the condition number grows as $1/\varepsilon$, to $1.4\times 10^{12}$. The error in the solved flows grows with it, from $10^{-14}$ to $10^{-3}\ \mathrm{kmol/h}$: about twelve of the sixteen digits of double precision are lost. Collinear features in a regression cause the same loss, which is the subject of Lectures 13 and 14.

---

## Inside the algorithm

Below we inspect `foundations.all_pairs_squared_distances` and verify a pure-NumPy 3-D broadcasting calculation against the library implementation to machine precision.''',
        "inside_code": r'''heading("Inside the Algorithm: foundations.all_pairs_squared_distances")
print(show_source(foundations.all_pairs_squared_distances))

X1_test = rng.normal(size=(12, 3))
X2_test = rng.normal(size=(8, 3))
D2_by_hand = np.sum((X1_test[:, None, :] - X2_test[None, :, :]) ** 2, axis=-1)
D2_lib = foundations.all_pairs_squared_distances(X1_test, X2_test)
print(f"by hand shape: {D2_by_hand.shape} | library shape: {D2_lib.shape} | max diff = {np.max(np.abs(D2_by_hand - D2_lib)):.2e}")
assert np.allclose(D2_by_hand, D2_lib, rtol=1e-15, atol=1e-15)''',
        "exercises_md": r'''## Exercises

1. **Conceptual & Analytical Verification (Distillation Feed Perturbation & Mass Closure):** For the 3-column BTX distillation matrix `A_comp` from Demonstration 1, solve $\mathbf{A}_{\mathrm{comp}}\mathbf{f} = \mathbf{b}$ across 5 different feed vectors $\mathbf{b}^{(k)}$ and verify that for every feed vector, total mass balance $\sum_{s=1}^3 f_s = \sum_{c=1}^3 b_c$ holds to `< 1e-13` because $\mathbf{1}^\top\mathbf{A}_{\mathrm{comp}} = \mathbf{1}^\top$.
2. **Diagnostic Failure-Mode Audit (Gram Expansion Cancellation at Tiny Separations):** Construct two points in $\mathbb{R}^3$ at large coordinates $\mathbf{x}_1 = [10^8, 10^8, 10^8]$ and $\mathbf{x}_2 = \mathbf{x}_1 + [10^{-2}, 0, 0]$ (true squared distance $10^{-4}$), and show that the expanded Gram formula $\|\mathbf{x}_1\|_2^2 + \|\mathbf{x}_2\|_2^2 - 2\mathbf{x}_1^\top\mathbf{x}_2$ loses all significant digits due to floating-point cancellation ($10^{16} - 10^{16}$), whereas `foundations.all_pairs_squared_distances` recovers $10^{-4}$ accurately.
3. **Implement It Yourself (`gaussian_rbf_similarity_matrix`):** Using `foundations.all_pairs_squared_distances(X1, X2)`, implement `gaussian_rbf_similarity_matrix(X1, X2, length_scale)` computing $K_{ij} = \exp\!\left(-D_{ij}^{(2)} / (2\ell^2)\right)$, and verify on `R_CH4` that $\mathbf{K}(\mathbf{R}_{\mathrm{CH_4}}, \mathbf{R}_{\mathrm{CH_4}})$ is symmetric positive definite with unit diagonal $K_{ii} = 1$.''',
        "check_code": r'''heading("A first check for the exercises of Lecture 2")
x_far1 = np.array([[1.0e8, 1.0e8, 1.0e8]])
x_far2 = x_far1 + np.array([[1.0e-2, 0.0, 0.0]])
d2_direct = float(foundations.all_pairs_squared_distances(x_far1, x_far2)[0, 0])
print(f"Direct 3-D broadcasting squared distance at 1e8 offset = {d2_direct:.6e} (exact = 1.000000e-04)")
assert np.isclose(d2_direct, 1.0e-4, rtol=1e-6)
print("The check passed. Worked solutions to Exercises 1 to 3 are in the solutions notebook of this lecture.")''',
        "ex1_problem": r'''Solve $\mathbf{A}_{\mathrm{comp}}\mathbf{f} = \mathbf{b}$ across 5 different BTX feed vectors $\mathbf{b}^{(k)}$ and verify that total molar flow conservation $\sum_{s=1}^3 f_s = \sum_{c=1}^3 b_c$ and component closure $\|\mathbf{A}_{\mathrm{comp}}\mathbf{f} - \mathbf{b}\|_\infty < 10^{-13}$ hold for all 5 feeds.''',
        "ex1_code": r'''heading("Exercise 1: Multi-Feed BTX Distillation Mass Closure Verification")
A_comp = np.array([
    [0.90, 0.15, 0.02],
    [0.09, 0.78, 0.10],
    [0.01, 0.07, 0.88],
])
B_feeds = np.array([
    [40.0, 35.0, 25.0],
    [50.0, 30.0, 20.0],
    [25.0, 50.0, 25.0],
    [60.0, 25.0, 15.0],
    [30.0, 30.0, 40.0],
]).T  # shape (3, 5): 5 feed columns

F_sol = np.linalg.solve(A_comp, B_feeds)  # solves all 5 right-hand sides simultaneously
print("Feed totals:   ", np.sum(B_feeds, axis=0))
print("Product totals:", np.sum(F_sol, axis=0))
assert np.allclose(A_comp @ F_sol, B_feeds, atol=1e-13)
assert np.allclose(np.sum(F_sol, axis=0), np.sum(B_feeds, axis=0), rtol=1e-14)''',
        "ex1_explain": r'''**Discussion.** Passing a 2-D matrix `B_feeds` of shape `(3, 5)` to `np.linalg.solve(A_comp, B_feeds)` reuses a single LU factorization of `A_comp` to solve all 5 operating cases simultaneously with exact component and total molar conservation.''',
        "ex2_problem": r'''Compare direct 3-D broadcasting (`foundations.all_pairs_squared_distances`) against the expanded Gram formula $\|\mathbf{x}_1\|_2^2 + \|\mathbf{x}_2\|_2^2 - 2\mathbf{x}_1^\top\mathbf{x}_2$ for $\mathbf{x}_1 = [10^8, 10^8, 10^8]$ and $\mathbf{x}_2 = \mathbf{x}_1 + [10^{-2}, 0, 0]$ (true squared distance $10^{-4}$).''',
        "ex2_code": r'''heading("Exercise 2: Catastrophic Cancellation in Gram Distance Formula vs Direct Broadcasting")
x1 = np.array([[1.0e8, 1.0e8, 1.0e8]])
x2 = x1 + np.array([[1.0e-2, 0.0, 0.0]])

d2_bcast = float(foundations.all_pairs_squared_distances(x1, x2)[0, 0])
d2_gram_cancel = float(np.sum(x1**2) + np.sum(x2**2) - 2.0 * (x1 @ x2.T)[0, 0])
print("Exact squared distance               = 1.000000e-04")
print(f"Direct broadcasting (x1 - x2)^2      = {d2_bcast:.6e}")
print(f"Expanded Gram ||x1||^2+||x2||^2-2x1x2 = {d2_gram_cancel:.6e} (catastrophic cancellation)")
assert np.isclose(d2_bcast, 1.0e-4, rtol=1e-6)
assert d2_gram_cancel == 0.0 and abs(d2_gram_cancel - 1.0e-4) >= 1.0e-4''',
        "ex2_explain": r'''**Discussion.** Because $\|\mathbf{x}_1\|_2^2 = 3\times 10^{16}$ and IEEE-754 double precision has 53 bits ($\approx 16$ decimal digits) of mantissa, the $10^{-4}$ perturbation ($20$ orders of magnitude smaller than $3\times 10^{16}$) is completely rounded off in $\|\mathbf{x}_1\|_2^2 + \|\mathbf{x}_2\|_2^2 - 2\mathbf{x}_1^\top\mathbf{x}_2$, whereas subtracting $\mathbf{x}_1 - \mathbf{x}_2$ first cancels the $10^8$ offset before squaring.''',
        "ex3_problem": r'''Implement `gaussian_rbf_similarity_matrix(X1, X2, length_scale)` using `foundations.all_pairs_squared_distances`, and verify on the 5-atom methane coordinates `R_CH4` with $\ell = 1.5\ \mathrm{\AA}$ that $\mathbf{K}$ is symmetric positive definite with unit diagonal.''',
        "ex3_code": r'''heading("Exercise 3: Implement It Yourself — gaussian_rbf_similarity_matrix")
def gaussian_rbf_similarity_matrix(X1: np.ndarray, X2: np.ndarray, length_scale: float = 1.0) -> np.ndarray:
    """Compute the Gaussian RBF kernel matrix K_ij = exp(-||x1_i - x2_j||_2^2 / (2 * ell^2))."""
    D2 = foundations.all_pairs_squared_distances(X1, X2)
    return np.exp(-0.5 * D2 / (length_scale ** 2))

r_CH = 1.090
s_tet = r_CH / np.sqrt(3.0)
R_CH4 = np.array([[0, 0, 0], [s_tet, s_tet, s_tet], [s_tet, -s_tet, -s_tet], [-s_tet, s_tet, -s_tet], [-s_tet, -s_tet, s_tet]], dtype=float)
K_ch4 = gaussian_rbf_similarity_matrix(R_CH4, R_CH4, length_scale=1.5)
eigs_K = np.linalg.eigvalsh(K_ch4)
print("Methane RBF similarity matrix eigenvalues:", np.round(eigs_K, 6))
assert np.allclose(np.diag(K_ch4), 1.0, atol=1e-15)
assert np.all(eigs_K > 0.0)''',
        "ex3_takeaway": r'''**Discussion.** Exponentiating the negated all-pairs squared distance matrix immediately constructs a strictly positive definite Gaussian Radial Basis Function (RBF) kernel matrix—the foundational building block of kernel regression and Gaussian Process surrogates.''',
    },
    {
        "num": r'''03''',
        "slug": r'''03_exploratory_data_analysis_and_outlier_screening''',
        "title": r'''3. Exploring laboratory data and screening outliers''',
        "hook": r'''Real chemical plant historians and materials characterization logs are never clean Gaussian samples: thermocouples suffer intermittent electrical ground loops, gas chromatographs experience baseline spikes, and manual data entry occasionally shifts a decimal point. A single corrupted sensor spike inflates the classical sample standard deviation $s$ so severely that a standard $3\sigma$ Z-score filter fails to flag the very outlier that corrupted it (**outlier masking**). In this lecture, you will implement order-statistic exploratory data analysis (median, interquartile range IQR, Median Absolute Deviation MAD) and Iglewicz–Hoaglin modified Z-scores via `foundations.robust_eda_summary`.''',
        "objectives": [
            r'''Contrast non-robust moment estimators (sample mean $\bar{y}$, sample standard deviation $s$) with robust order-statistic estimators (median $\tilde{y}$, IQR, MAD).''',
            r'''Explain why the scaling factor $0.6745 = \Phi^{-1}(0.75)$ makes $\mathrm{MAD} / 0.6745$ a consistent estimator of $\sigma$ for Gaussian noise.''',
            r'''Detect and isolate gross experimental sensor spikes using Iglewicz–Hoaglin modified Z-scores (`foundations.robust_eda_summary`).''',
            r'''Demonstrate the breakdown and masking failure of classical $3\sigma$ Z-scores when several faulty readings, or very large ones, occur.''',
        ],
        "sec1_md": r'''## 1. Principles and governing equations

Given $N$ experimental measurements $\mathbf{y} = [y_1, y_2, \dots, y_N]^\top$, classical parametric summary statistics are the sample mean and unbiased sample standard deviation:

$$\bar{y} = \frac{1}{N}\sum_{i=1}^N y_i, \qquad s = \sqrt{\frac{1}{N-1}\sum_{i=1}^N (y_i - \bar{y})^2}, \qquad Z_{\mathrm{class},i} = \frac{|y_i - \bar{y}|}{s} \tag{1.1}$$

Because a single arbitrarily large outlier $y_k \to \infty$ pulls both $\bar{y} \to \infty$ and $s \to \infty$, $\bar{y}$ and $s$ have a **breakdown point of $0\%$** ($1/N$), and the classical Z-score $Z_{\mathrm{class},k}$ is strictly bounded above by $(N-1)/\sqrt{N}$.

To achieve a **$50\%$ breakdown point**, we replace $\bar{y}$ with the sample **median** $\tilde{y} = \mathrm{median}(\mathbf{y})$ and $s$ with the **Median Absolute Deviation (MAD)** (used in the modified Z-score of Iglewicz and Hoaglin):

$$\mathrm{MAD} = \mathrm{median}_{i}\!\left(|y_i - \tilde{y}|\right), \qquad Z_{\mathrm{mod},i} = \frac{0.6745\,|y_i - \tilde{y}|}{\mathrm{MAD}} \tag{1.2}$$

For a normal distribution $\mathcal{N}(\mu, \sigma^2)$, $P(|Y - \mu| \le \mathrm{MAD}) = 0.5 \implies \mathrm{MAD} = \Phi^{-1}(0.75)\,\sigma \approx 0.67448975\,\sigma$. Any measurement with $Z_{\mathrm{mod},i} > 3.5$ is flagged as a gross outlier.''',
        "demo1_code": r'''heading("Demonstration 1: Classical Mean/Std vs Robust Median/IQR/MAD on Reactor Thermocouple Data")
rng = np.random.default_rng(303)
y_clean = rng.normal(loc=350.0, scale=1.5, size=40)
y_spiked = y_clean.copy()
y_spiked[17] = 520.0  # a spike of +170 K at sample 17

s_clean = foundations.robust_eda_summary(y_clean, z_threshold=3.5)
s_spike = foundations.robust_eda_summary(y_spiked, z_threshold=3.5)

print(f"{'Statistic':22s} | {'Clean Data (N=40)':>18s} | {'With 1 Spike (+170 K)':>22s} | {'Shift':>12s}")
print("-" * 82)
for key, label in [("mean", "Sample Mean [K]"), ("std", "Sample Std s [K]"), ("median", "Robust Median [K]"), ("iqr", "Robust IQR [K]"), ("mad", "Robust MAD [K]")]:
    v0, v1 = s_clean[key], s_spike[key]
    print(f"{label:22s} | {v0:18.4f} | {v1:22.4f} | {v1 - v0:+12.4f}")

print("Detected outlier indices (Z_mod > 3.5):", s_spike["outlier_indices"])
assert list(s_spike["outlier_indices"]) == [17]
assert s_spike["std"] > 15.0 * s_clean["std"]
assert abs(s_spike["median"] - s_clean["median"]) < 0.15''',
        "post1_sec2_md": r'''**What Demonstration 1 shows.** One spike of $+170\ \mathrm{K}$ at sample 17 multiplies the sample standard deviation by 16 (from $1.66$ to $26.96\ \mathrm{K}$) and moves the mean by $+4.23\ \mathrm{K}$. The median does not move at all, and the MAD changes by $0.06\ \mathrm{K}$. The data are synthetic: 40 values drawn from a normal distribution with mean $350\ \mathrm{K}$ and standard deviation $1.5\ \mathrm{K}$.

---

## 2. Numerical walkthrough

Let us trace the step-by-step calculation of `modified_z` vs. the classical Z-score `|y - mean| / std` on a small 9-measurement lab batch containing two simultaneous sensor glitches, to show how **outlier masking** defeats the classical $3\sigma$ rule.''',
        "demo2_code": r'''heading("Demonstration 2: Step-by-Step Outlier Masking Audit (Classical Z vs Modified Z)")
y_batch = np.array([350.1, 349.8, 350.4, 349.5, 350.0, 350.2, 349.9, 445.0, 450.0])  # 2 spikes at indices 7, 8
eda_b = foundations.robust_eda_summary(y_batch, z_threshold=3.5)
z_classical = np.abs(y_batch - eda_b["mean"]) / eda_b["std"]

print(f"Batch Mean = {eda_b['mean']:.2f} K, Sample Std = {eda_b['std']:.2f} K | Median = {eda_b['median']:.2f} K, MAD = {eda_b['mad']:.2f} K\n")
print(f"{'Idx':>3s} | {'y_i [K]':>9s} | {'|y_i - med|':>11s} | {'Classical Z':>12s} | {'Modified Z':>12s} | {'Classical >3?':>14s} | {'Robust >3.5?':>12s}")
print("-" * 88)
for i in range(len(y_batch)):
    c_flag = "FLAG" if z_classical[i] > 3.0 else "miss"
    r_flag = "FLAG" if eda_b["modified_z"][i] > 3.5 else "ok"
    print(f"{i:3d} | {y_batch[i]:9.2f} | {abs(y_batch[i]-eda_b['median']):11.2f} | {z_classical[i]:12.3f} | {eda_b['modified_z'][i]:12.3f} | {c_flag:>14s} | {r_flag:>12s}")

assert np.max(z_classical) < 3.0  # Classical 3-sigma completely misses both 100 K spikes
assert list(eda_b["outlier_indices"]) == [7, 8]''',
        "post2_sec3_md": r'''**What Demonstration 2 shows.** Look at rows 7 and 8 ($445.0$ and $450.0\ \mathrm{K}$). The two spikes raise $s$ to $43.02\ \mathrm{K}$ and $\bar{y}$ to $371.66\ \mathrm{K}$, so their classical Z-scores are only $1.71$ and $1.82$, and a $3\sigma$ filter passes both. This is called masking. Their modified Z-scores, from the median and the MAD, are $213$ and $225$.

---

## 3. Worked case study

Let us apply `foundations.robust_eda_summary` as an automated data-cleaning gate prior to fitting a linear temperature-vs-time heating ramp on a corrupted laboratory calorimeter dataset: comparing an uncleaned fit against a MAD-filtered fit.''',
        "demo3_code": r'''heading("Demonstration 3: Automated MAD Outlier Filtering Before Calorimeter Ramp Regression")
t_min = np.linspace(0.0, 20.0, 40)
T_true_ramp = 300.0 + 2.5 * t_min
rng_cal = np.random.default_rng(3030)
T_meas = T_true_ramp + rng_cal.normal(0.0, 0.4, size=40)
T_meas[[10, 28]] += np.array([85.0, -90.0])  # Two gross telemetry glitches

# Screen first differences dT = np.diff(T_meas) with robust_eda_summary:
X_time = np.column_stack([np.ones_like(t_min), t_min])
w_uncleaned = linear_physics.ridge_regression(X_time, T_meas, lam=0.0)

# Iteratively screen residuals from median trend using robust_eda_summary:
res_prelim = T_meas - (np.median(T_meas) + 2.5 * (t_min - np.median(t_min)))
eda_res = foundations.robust_eda_summary(res_prelim, z_threshold=3.5)
keep_mask = eda_res["modified_z"] <= 3.5
w_cleaned = linear_physics.ridge_regression(X_time[keep_mask], T_meas[keep_mask], lam=0.0)

print("True Calorimeter Ramp:      T0 = 300.000 K, slope = 2.5000 K/min")
print(f"Uncleaned OLS Estimate:     T0 = {w_uncleaned[0]:7.3f} K, slope = {w_uncleaned[1]:6.4f} K/min (RMSE vs true = {np.sqrt(np.mean((X_time @ w_uncleaned - T_true_ramp)**2)):.3f} K)")
print(f"MAD-Cleaned OLS Estimate:   T0 = {w_cleaned[0]:7.3f} K, slope = {w_cleaned[1]:6.4f} K/min (RMSE vs true = {np.sqrt(np.mean((X_time @ w_cleaned - T_true_ramp)**2)):.3f} K)")
print(f"Flagged glitch indices: {[int(i) for i in eda_res['outlier_indices']]}")

assert list(eda_res["outlier_indices"]) == [10, 28]
assert abs(w_cleaned[1] - 2.5) < 0.02''',
        "post3_sec4_md": r'''**What Demonstration 3 shows.** Removing the two readings flagged by the modified Z-score (samples 10 and 28) reduces the error of the fitted ramp against the true ramp from $3.46$ to $0.11\ \mathrm{K}$, a factor of about 30, and the fitted heating rate moves from $1.92$ to $2.49\ \mathrm{K/min}$ (true value $2.50$).

---

## 4. What if: sensitivity to the parameters

How large can the fraction of corrupted sensors $f_{\mathrm{corrupt}} = k / N$ grow before `robust_eda_summary` breaks down? Let us sweep the number of corrupted measurements $k \in \{1, 3, 5, 10, 15, 22\}$ out of $N = 40$ total sensors (all spiked to $+500\ \mathrm{K}$) and track the classical mean $\bar{y}$, sample std $s$, robust median $\tilde{y}$, and MAD.''',
        "demo4_code": r'''heading("Demonstration 4: Breakdown-Point Sensitivity Sweep (Number of Spiked Sensors k / 40)")
k_sweep = [0, 1, 3, 5, 10, 15, 22]
print(f"{'k spikes':>8s} | {'% Corrupt':>9s} | {'Mean [K]':>10s} | {'Std s [K]':>10s} | {'Median [K]':>10s} | {'MAD [K]':>10s} | {'Spikes Flagged':>14s}")
print("-" * 86)
for k_bad in k_sweep:
    y_test = y_clean.copy()
    if k_bad > 0:
        y_test[:k_bad] = 500.0
    st = foundations.robust_eda_summary(y_test, z_threshold=3.5)
    print(f"{k_bad:8d} | {100.0*k_bad/40.0:8.1f}% | {st['mean']:10.2f} | {st['std']:10.2f} | {st['median']:10.2f} | {st['mad']:10.2f} | {len(st['outlier_indices']):14d}")

# Verify that at k=10 (25% corruption), all 10 spikes are still caught and median is < 352 K:
st_10 = foundations.robust_eda_summary(np.concatenate([np.full(10, 500.0), y_clean[10:]]), z_threshold=3.5)
assert len(st_10["outlier_indices"]) == 10 and st_10["median"] < 352.0''',
        "post4_inside_md": r'''**What Demonstration 4 shows.** With $25\ \%$ or $37.5\ \%$ of the readings replaced by $500\ \mathrm{K}$ ($k = 10$ or $15$ of 40), the median stays at $351.0$ to $351.4\ \mathrm{K}$ and every replaced reading is flagged. With $k = 22$, more than half of the sample is corrupted: the median is $500\ \mathrm{K}$, the MAD is zero, and it is the 18 good readings that are flagged. No estimator can do better than this $50\ \%$ breakdown point.

---

## Inside the algorithm

Below we inspect `foundations.robust_eda_summary` and verify a pure-NumPy order-statistic calculation side-by-side against the library function to machine precision.''',
        "inside_code": r'''heading("Inside the Algorithm: foundations.robust_eda_summary")
print(show_source(foundations.robust_eda_summary))

med_hand = float(np.median(y_spiked))
mad_hand = float(np.median(np.abs(y_spiked - med_hand)))
z_mod_hand = 0.6745 * np.abs(y_spiked - med_hand) / max(mad_hand, 1e-15)
res_lib = foundations.robust_eda_summary(y_spiked, z_threshold=3.5)

print("by hand max Z_mod:", float(np.max(z_mod_hand)), "| library max Z_mod:", float(np.max(res_lib["modified_z"])))
assert np.allclose(z_mod_hand, res_lib["modified_z"], rtol=1e-15, atol=1e-15)''',
        "exercises_md": r'''## Exercises

1. **Conceptual & Analytical Verification (Exact Recovery of Uncorrupted Statistics After MAD Filtering):** Filter out all points with `modified_z > 3.5` from `y_spiked` (Demonstration 1), recompute the sample mean and sample standard deviation (`ddof=1`) on the 39 remaining points, and verify that they match the uncorrupted array `np.delete(y_clean, 17)` to machine precision ($< 10^{-14}$).
2. **Diagnostic Failure-Mode Audit (Upper Bound on Classical Z-Score $(N-1)/\sqrt{N}$):** Prove numerically that as a single outlier $y_0 \to 10^9$ in a sample of size $N = 10$, its classical Z-score $|y_0 - \bar{y}|/s$ converges to the theoretical ceiling $(N-1)/\sqrt{N} = 9/\sqrt{10} \approx 2.84605 < 3.0$ (so a classical $3\sigma$ test *can never detect any single outlier in a sample of size $N \le 10$*, regardless of how gigantic it is.), whereas `modified_z` exceeds $10^8$.
3. **Implement It Yourself (`parity_residual_diagnostics`):** Implement a function `parity_residual_diagnostics(y_true, y_pred, z_threshold=3.5)` that returns a dictionary containing `rmse`, `mae`, `r2`, `bias` ($\frac{1}{N}\sum(\hat{y}_i - y_i)$), and `outlier_indices` from applying `foundations.robust_eda_summary` to the residual vector $\mathbf{r} = \mathbf{y}_{\mathrm{pred}} - \mathbf{y}_{\mathrm{true}}$, and verify it on a synthetic parity benchmark.''',
        "check_code": r'''heading("A first check for the exercises of Lecture 3")
keep_mask = s_spike["modified_z"] <= 3.5
y_filtered = y_spiked[keep_mask]
assert len(y_filtered) == 39
assert np.isclose(np.mean(y_filtered), np.mean(np.delete(y_clean, 17)), rtol=1e-14)
print(f"Cleaned mean = {np.mean(y_filtered):.4f} K | Cleaned std = {np.std(y_filtered, ddof=1):.4f} K")
print("The check passed. Worked solutions to Exercises 1 to 3 are in the solutions notebook of this lecture.")''',
        "ex1_problem": r'''Filter out all points with `modified_z > 3.5` from `y_spiked`, recompute the sample mean and sample standard deviation (`ddof=1`) on the cleaned array, and verify that they match the uncorrupted 39-sample statistics to $< 10^{-14}$.''',
        "ex1_code": r'''heading("Exercise 1: Exact Recovery of Clean Sample Mean & Std via MAD Filtering")
rng = np.random.default_rng(303)
y_clean = rng.normal(loc=350.0, scale=1.5, size=40)
y_spiked = y_clean.copy()
y_spiked[17] = 520.0

summary = foundations.robust_eda_summary(y_spiked, z_threshold=3.5)
y_filtered = y_spiked[summary["modified_z"] <= 3.5]
y_ref = np.delete(y_clean, 17)

print(f"Filtered N = {len(y_filtered)} | Mean = {np.mean(y_filtered):.8f} K vs Ref = {np.mean(y_ref):.8f} K")
print(f"Filtered Std = {np.std(y_filtered, ddof=1):.8f} K vs Ref = {np.std(y_ref, ddof=1):.8f} K")
assert len(y_filtered) == 39
assert np.isclose(np.mean(y_filtered), np.mean(y_ref), rtol=1e-14)
assert np.isclose(np.std(y_filtered, ddof=1), np.std(y_ref, ddof=1), rtol=1e-14)''',
        "ex1_explain": r'''**Discussion.** Because `modified_z > 3.5` identifies index 17 with zero false positives and zero false negatives, boolean masking `y_spiked[summary['modified_z'] <= 3.5]` excises the exact corrupted measurement and restores the true sample mean and variance identically.''',
        "ex2_problem": r'''Demonstrate on a sample of size $N = 10$ with one extreme outlier $y_0 = 10^9$ that the classical Z-score $|y_0 - \bar{y}|/s$ cannot exceed $(N-1)/\sqrt{N} = 9/\sqrt{10} \approx 2.84605 < 3.0$, whereas the MAD modified Z-score exceeds $10^8$.''',
        "ex2_code": r'''heading("Exercise 2: Mathematical Ceiling (N-1)/sqrt(N) on Classical Z-Score for N = 10")
y_10 = np.array([1.0e9, 300.1, 299.8, 300.3, 299.9, 300.0, 300.2, 299.7, 300.1, 299.9])
eda_10 = foundations.robust_eda_summary(y_10, z_threshold=3.5)
z_class_0 = abs(y_10[0] - eda_10["mean"]) / eda_10["std"]
z_ceiling = 9.0 / np.sqrt(10.0)
print(f"Classical Z-score of 10^9 spike (N=10) = {z_class_0:.6f} vs analytical ceiling 9/sqrt(10) = {z_ceiling:.6f} (< 3.0)")
print(f"Modified  Z-score of 10^9 spike (N=10) = {eda_10['modified_z'][0]:.3e} (> 3.5 -> caught)")
assert np.isclose(z_class_0, z_ceiling, rtol=1e-6) and z_class_0 < 3.0
assert eda_10["modified_z"][0] > 1.0e8''',
        "ex2_explain": r'''**Discussion.** By the Cauchy–Schwarz inequality, for any sample of size $N$, $\max_i |y_i - \bar{y}|/s \le (N-1)/\sqrt{N}$. When $N \le 10$, $(N-1)/\sqrt{N} \le 2.846 < 3$, so that a $3\sigma$ rule **cannot flag single outliers in small laboratory batches ($N \le 10$)**.''',
        "ex3_problem": r'''Implement `parity_residual_diagnostics(y_true, y_pred, z_threshold=3.5)` returning `rmse`, `mae`, `r2`, `bias`, and `outlier_indices` from `foundations.robust_eda_summary(y_pred - y_true)`, and verify it on a 50-point parity benchmark with 1 corrupted prediction.''',
        "ex3_code": r'''heading("Exercise 3: Implement It Yourself — parity_residual_diagnostics")
def parity_residual_diagnostics(y_true: np.ndarray, y_pred: np.ndarray, z_threshold: float = 3.5) -> dict:
    """Compute parity error metrics (RMSE, MAE, R^2, bias) and MAD-based residual outlier indices."""
    yt = np.asarray(y_true, dtype=float).ravel()
    yp = np.asarray(y_pred, dtype=float).ravel()
    res = yp - yt
    ss_res = float(np.sum(res ** 2))
    ss_tot = float(np.sum((yt - np.mean(yt)) ** 2))
    eda = foundations.robust_eda_summary(res, z_threshold=z_threshold)
    return {
        "rmse": float(np.sqrt(np.mean(res ** 2))),
        "mae": float(np.mean(np.abs(res))),
        "r2": 1.0 - ss_res / max(ss_tot, 1e-15),
        "bias": float(np.mean(res)),
        "outlier_indices": eda["outlier_indices"],
    }

y_t = np.linspace(300.0, 500.0, 50)
y_p = y_t + np.sin(np.linspace(0.0, 6.0, 50)) * 0.5
y_p[25] += 40.0  # single outlier prediction
diag = parity_residual_diagnostics(y_t, y_p)
print("Parity diagnostics:", {k: (round(float(v), 4) if isinstance(v, float) else [int(i) for i in v]) for k, v in diag.items()})
assert list(diag["outlier_indices"]) == [25] and diag["r2"] > 0.98''',
        "ex3_takeaway": r'''**Discussion.** Combining parity $R^2$, RMSE, and MAE with MAD residual screening (`outlier_indices`) immediately distinguishes global model bias from isolated bad experimental data points.''',
    },
    {
        "num": r'''04''',
        "slug": r'''04_physical_units_and_dimensional_homogeneity''',
        "title": r'''4. Dimensions, units and dimensional homogeneity''',
        "hook": r'''Before fitting any machine-learning regression or empirical power-law correlation to transport or thermodynamic data, an engineer must guarantee that the proposed equation obeys **dimensional homogeneity**: you cannot add a pressure to a velocity, nor can a valid physical power law change its form when an observer switches from meters to millimeters. By representing the fundamental SI dimensions $[\mathsf{M}, \mathsf{L}, \mathsf{T}, \mathsf{\Theta}]$ of $n$ physical variables as an $m \times n$ dimensional matrix $\mathbf{D}$, checking dimensional validity reduces to a single linear-algebra assertion $\mathbf{D}\boldsymbol{\alpha} = \mathbf{0}$ (`foundations.verify_dimensional_homogeneity`).''',
        "objectives": [
            r'''Encode the dimensions of any thermo-fluid or transport variable as an exponent column vector in the SI base basis $[\mathsf{M}, \mathsf{L}, \mathsf{T}, \mathsf{\Theta}]$.''',
            r'''Verify dimensional homogeneity of power-law products $\Pi = \prod_{j=1}^n q_j^{\alpha_j}$ via matrix-vector multiplication $\mathbf{D}\boldsymbol{\alpha} = \mathbf{0}$ (`foundations.verify_dimensional_homogeneity`).''',
            r'''Check by computation that Reynolds ($\mathrm{Re}$), Prandtl ($\mathrm{Pr}$), Nusselt ($\mathrm{Nu}$), Peclet ($\mathrm{Pe}$), and Stanton ($\mathrm{St}$) numbers lie in $\mathrm{null}(\mathbf{D})$.''',
            r'''Reject dimensionally inconsistent candidate correlations before any data fitting takes place.''',
        ],
        "sec1_md": r'''## 1. Principles and governing equations

In thermo-fluid and materials transport systems, every derived physical variable $q_j$ ($j = 1, \dots, n$) has a fundamental dimension in the 4-element mechanical-thermal SI basis $[\mathsf{M}\ (\text{mass}), \mathsf{L}\ (\text{length}), \mathsf{T}\ (\text{time}), \mathsf{\Theta}\ (\text{temperature})]$:

$$[q_j] = \mathsf{M}^{D_{1j}}\,\mathsf{L}^{D_{2j}}\,\mathsf{T}^{D_{3j}}\,\mathsf{\Theta}^{D_{4j}} \tag{1.1}$$

Assembling the exponent column vectors of $n$ variables side-by-side forms the **dimensional matrix** $\mathbf{D} \in \mathbb{R}^{4 \times n}$. For any multiplicative power-law combination $\Pi(\boldsymbol{\alpha}) = \prod_{j=1}^n q_j^{\alpha_j}$ with exponent vector $\boldsymbol{\alpha} = [\alpha_1, \dots, \alpha_n]^\top \in \mathbb{R}^n$:

$$[\Pi(\boldsymbol{\alpha})] = \prod_{i=1}^4 \mathsf{Dim}_i^{\sum_{j=1}^n D_{ij}\alpha_j} = \mathsf{M}^{(\mathbf{D}\boldsymbol{\alpha})_1}\,\mathsf{L}^{(\mathbf{D}\boldsymbol{\alpha})_2}\,\mathsf{T}^{(\mathbf{D}\boldsymbol{\alpha})_3}\,\mathsf{\Theta}^{(\mathbf{D}\boldsymbol{\alpha})_4} \tag{1.2}$$

Therefore, $\Pi(\boldsymbol{\alpha})$ is **dimensionless** ($[\Pi] = 1$) if and only if $\boldsymbol{\alpha}$ lies in the **nullspace** of $\mathbf{D}$:

$$\mathbf{D}\boldsymbol{\alpha} = \mathbf{0} \quad \Longleftrightarrow \quad \|\mathbf{D}\boldsymbol{\alpha}\|_\infty = 0 \tag{1.3}$$''',
        "demo1_code": r'''heading("Demonstration 1: Constructing the 4x7 Dimensional Matrix D for Convective Heat Transfer")
# Rows: [M, L, T, Theta]
# Cols: [rho (kg/m^3), u (m/s), D (m), mu (Pa*s = kg/(m*s)), Cp (J/(kg*K) = m^2/(s^2*K)), k (W/(m*K) = kg*m/(s^3*K)), h (W/(m^2*K) = kg/(s^3*K))]
var_names = ["rho", "u", "D", "mu", "Cp", "k", "h"]
dim_names = ["M (mass)   ", "L (length) ", "T (time)   ", "Theta (temp)"]
D_conv = np.array([
    [ 1,  0, 0,  1,  0,  1,  1],  # M
    [-3,  1, 1, -1,  2,  1,  0],  # L
    [ 0, -1, 0, -1, -2, -3, -3],  # T
    [ 0,  0, 0,  0, -1, -1, -1],  # Theta
], dtype=float)

print("Dimensional Matrix D_conv (4 base dimensions x 7 physical variables):")
print("Dimension    | " + " | ".join(f"{v:>5s}" for v in var_names))
print("-" * 68)
for r_lbl, row in zip(dim_names, D_conv):
    print(f"{r_lbl:12s} | " + " | ".join(f"{int(val):5d}" for val in row))

assert D_conv.shape == (4, 7)''',
        "post1_sec2_md": r'''**What Demonstration 1 shows.** Every column of $\mathbf{D}_{\mathrm{conv}}$ encodes the base-unit physics of a transport property: for example, thermal conductivity $k\ [\mathrm{W/(m\cdot K)} = \mathrm{J/(s\cdot m\cdot K)} = \mathrm{kg\cdot m/(s^3\cdot K)}]$ has column vector $[1, 1, -3, -1]^\top$, whereas heat-transfer coefficient $h\ [\mathrm{W/(m^2\cdot K)} = \mathrm{kg/(s^3\cdot K)}]$ differs by one power of length $\mathsf{L}^{-1}$ ($[1, 0, -3, -1]^\top$).

---

## 2. Numerical walkthrough

Let us test candidate exponent vectors $\boldsymbol{\alpha} \in \mathbb{R}^7$ using `foundations.verify_dimensional_homogeneity(D_conv, alpha)` for:
- Reynolds number $\mathrm{Re} = \rho^1 u^1 D^1 \mu^{-1} \implies \boldsymbol{\alpha}_{\mathrm{Re}} = [1, 1, 1, -1, 0, 0, 0]^\top$,
- Prandtl number $\mathrm{Pr} = \mu^1 C_p^1 k^{-1} \implies \boldsymbol{\alpha}_{\mathrm{Pr}} = [0, 0, 0, 1, 1, -1, 0]^\top$,
- Nusselt number $\mathrm{Nu} = D^1 k^{-1} h^1 \implies \boldsymbol{\alpha}_{\mathrm{Nu}} = [0, 0, 1, 0, 0, -1, 1]^\top$,
- Peclet number $\mathrm{Pe} = \mathrm{Re}\cdot\mathrm{Pr} = \rho^1 u^1 D^1 C_p^1 k^{-1} \implies \boldsymbol{\alpha}_{\mathrm{Pe}} = [1, 1, 1, 0, 1, -1, 0]^\top$,
- An illegal product $\rho u D$ (missing $\mu^{-1}$).''',
        "demo2_code": r'''heading("Demonstration 2: Verifying Classical Transport Groups & Catching Dimensional Errors")
alpha_Re = np.array([1, 1, 1, -1, 0, 0, 0], dtype=float)
alpha_Pr = np.array([0, 0, 0,  1, 1, -1, 0], dtype=float)
alpha_Nu = np.array([0, 0, 1,  0, 0, -1, 1], dtype=float)
alpha_Pe = alpha_Re + alpha_Pr
alpha_bad = np.array([1, 1, 1,  0, 0,  0, 0], dtype=float)  # rho * u * D (missing 1/mu)

candidates = [("Re = rho*u*D/mu", alpha_Re), ("Pr = mu*Cp/k", alpha_Pr), ("Nu = h*D/k", alpha_Nu), ("Pe = Re*Pr", alpha_Pe), ("BAD: rho*u*D", alpha_bad)]
print(f"{'Candidate Group':18s} | {'D @ alpha [M, L, T, Theta]':28s} | {'||D @ alpha||_inf':>17s} | {'Dimensionless?':>14s}")
print("-" * 86)
for lbl, a_vec in candidates:
    res = foundations.verify_dimensional_homogeneity(D_conv, a_vec)
    r_str = str(res["residual_vector"].astype(int).tolist())
    print(f"{lbl:18s} | {r_str:28s} | {res['max_residual']:17.2e} | {str(res['is_dimensionless']):>14s}")

assert foundations.verify_dimensional_homogeneity(D_conv, alpha_Re)["is_dimensionless"]
assert foundations.verify_dimensional_homogeneity(D_conv, alpha_Pr)["is_dimensionless"]
assert foundations.verify_dimensional_homogeneity(D_conv, alpha_Nu)["is_dimensionless"]
assert foundations.verify_dimensional_homogeneity(D_conv, alpha_Pe)["is_dimensionless"]
assert not foundations.verify_dimensional_homogeneity(D_conv, alpha_bad)["is_dimensionless"]''',
        "post2_sec3_md": r'''**What Demonstration 2 shows.** For $\mathrm{Re}$, $\mathrm{Pr}$, $\mathrm{Nu}$ and $\mathrm{Pe}$ the residual $\mathbf{D}\boldsymbol{\alpha}$ is zero in every dimension. For the incomplete product $\rho u D$ it is $[1, -1, -1, 0]^\top$: the product is left with the dimensions $\mathsf{M}\,\mathsf{L}^{-1}\mathsf{T}^{-1}$, that is $\mathrm{kg/(m\cdot s)} = \mathrm{Pa\cdot s}$, which are those of the viscosity that is missing from it.

---

## 3. Worked case study

Suppose an automated symbolic-regression or ML feature-generation script proposes 4 empirical power-law correlations for the convective heat-transfer coefficient $h$:
$$\frac{h D^a \dots}{k \dots} = C \implies \boldsymbol{\alpha}_{\mathrm{corr}} = \boldsymbol{\alpha}_{\mathrm{LHS}} - \boldsymbol{\alpha}_{\mathrm{RHS}}$$
Let us screen 4 candidate heat-transfer laws—Dittus–Boelter turbulent flow, Sieder–Tate laminar developing flow, Stanton-number correlation, and a corrupted ML power-law candidate—using `foundations.verify_dimensional_homogeneity`.''',
        "demo3_code": r'''heading("Demonstration 3: Screening Candidate Heat-Transfer Power Laws for Dimensional Validity")
# Every valid power law Nu = C * Re^a * Pr^b has net exponent vector alpha = alpha_Nu - a*alpha_Re - b*alpha_Pr:
laws = [
    ("Dittus-Boelter (Nu = 0.023 Re^0.8 Pr^0.4)",      alpha_Nu - 0.8 * alpha_Re - 0.4 * alpha_Pr, True),
    ("Laminar Graetz (Nu = 1.86 Re^(1/3) Pr^(1/3))",   alpha_Nu - (1.0/3.0) * alpha_Re - (1.0/3.0) * alpha_Pr, True),
    ("Stanton Group  (St = Nu / (Re * Pr))",           alpha_Nu - 1.0 * alpha_Re - 1.0 * alpha_Pr, True),
    ("Corrupted ML Fit (h ~ rho^0.8 u^0.8 D^0.8 k^0.6)", np.array([-0.8, -0.8, -0.8, 0.0, 0.0, -0.6, 1.0]), False),
]
for name, a_vec, expected_valid in laws:
    chk = foundations.verify_dimensional_homogeneity(D_conv, a_vec)
    print(f"{name:48s} | Valid = {str(chk['is_dimensionless']):5s} | Residual = {np.round(chk['residual_vector'], 3)}")
    assert chk["is_dimensionless"] == expected_valid''',
        "post3_sec4_md": r'''**What Demonstration 3 shows.** The null space of $\mathbf{D}$ is a linear subspace, so any combination $\boldsymbol{\alpha} = \boldsymbol{\alpha}_{\mathrm{Nu}} - a\boldsymbol{\alpha}_{\mathrm{Re}} - b\boldsymbol{\alpha}_{\mathrm{Pr}}$ satisfies $\mathbf{D}\boldsymbol{\alpha} = \mathbf{0}$ for any real exponents $a$ and $b$: every power law between dimensionless groups is dimensionally valid, whatever its exponents. The fourth candidate, a power law in $\rho$, $u$, $D$ and $k$ that leaves out the viscosity and the heat capacity, has the residual $[-0.4, 0.2, -0.4, -0.4]^\top$ and is not.

---

## 4. What if: sensitivity to the parameters

Let us verify this subspace invariance across a 2-D grid of turbulent Reynolds exponents $a \in [0.5, 1.0]$ and Prandtl exponents $b \in [0.3, 0.5]$, and confirm that changing units from SI ($\mathrm{m, kg, s, K}$) to CGS ($\mathrm{cm, g, s, K}$) leaves all dimensionless groups $\mathrm{Re}, \mathrm{Pr}, \mathrm{Nu}$ unchanged.''',
        "demo4_code": r'''heading("Demonstration 4: Unit-System Invariance (SI vs CGS) & Exponent Grid Nullspace Check")
# Physical state of liquid water in a 2.5 cm tube at 1.5 m/s:
# [rho (kg/m3), u (m/s), D (m), mu (Pa*s), Cp (J/(kg*K)), k (W/(m*K)), h (W/(m2*K))]
q_SI = np.array([997.0, 1.5, 0.025, 8.9e-4, 4184.0, 0.607, 4500.0])
# Convert to CGS base units: 1 kg = 1000 g (M_scale=1e3), 1 m = 100 cm (L_scale=1e2), T_scale=1, Theta_scale=1:
base_scales = np.array([1.0e3, 1.0e2, 1.0, 1.0])  # [g/kg, cm/m, s/s, K/K]
# Each variable q_j scales by prod_i base_scales[i]^(D_{ij}):
var_scales = np.prod(base_scales[:, None] ** D_conv, axis=0)
q_CGS = q_SI * var_scales

for lbl, a_vec in [("Re", alpha_Re), ("Pr", alpha_Pr), ("Nu", alpha_Nu)]:
    pi_SI = float(np.prod(q_SI ** a_vec))
    pi_CGS = float(np.prod(q_CGS ** a_vec))
    print(f"{lbl:4s} | Value in SI = {pi_SI:12.4f} | Value in CGS = {pi_CGS:12.4f} | Rel diff = {abs(pi_SI - pi_CGS)/pi_SI:.2e}")
    assert np.isclose(pi_SI, pi_CGS, rtol=1e-14)''',
        "post4_inside_md": r'''**What Demonstration 4 shows.** When the base units are rescaled by factors $\boldsymbol{\lambda} = [\lambda_{\mathsf{M}}, \lambda_{\mathsf{L}}, \lambda_{\mathsf{T}}, \lambda_{\mathsf{\Theta}}]^\top$, the value of a product $\Pi = \prod_j q_j^{\alpha_j}$ changes by the factor $\prod_i \lambda_i^{(\mathbf{D}\boldsymbol{\alpha})_i}$, which is one when $\mathbf{D}\boldsymbol{\alpha} = \mathbf{0}$. The three groups have the same values in SI and in CGS units, to rounding error.

---

## Inside the algorithm

Below we inspect `foundations.verify_dimensional_homogeneity` and verify a pure-NumPy matrix-vector residual check against the library function to machine precision.''',
        "inside_code": r'''heading("Inside the Algorithm: foundations.verify_dimensional_homogeneity")
print(show_source(foundations.verify_dimensional_homogeneity))

alpha_test = alpha_Nu - 0.8 * alpha_Re - 0.33 * alpha_Pr
res_by_hand = D_conv @ alpha_test
res_lib = foundations.verify_dimensional_homogeneity(D_conv, alpha_test)
print("by hand D @ alpha:", res_by_hand)
print("library D @ alpha:", res_lib["residual_vector"])
assert np.allclose(res_by_hand, res_lib["residual_vector"], atol=1e-15) and res_lib["is_dimensionless"]''',
        "exercises_md": r'''## Exercises

1. **Conceptual & Analytical Verification (Dittus–Boelter & Chilton–Colburn Heat/Momentum Analogy):** Verify via `foundations.verify_dimensional_homogeneity` that both the Dittus–Boelter exponent vector $\boldsymbol{\alpha}_{\mathrm{DB}} = \boldsymbol{\alpha}_{\mathrm{Nu}} - 0.8\boldsymbol{\alpha}_{\mathrm{Re}} - 0.4\boldsymbol{\alpha}_{\mathrm{Pr}}$ and the Chilton–Colburn $j_H$-factor exponent vector $\boldsymbol{\alpha}_{j_H} = \boldsymbol{\alpha}_{\mathrm{Nu}} - \boldsymbol{\alpha}_{\mathrm{Re}} - \frac{1}{3}\boldsymbol{\alpha}_{\mathrm{Pr}}$ ($j_H = \mathrm{St}\cdot\mathrm{Pr}^{2/3}$) satisfy $\|\mathbf{D}_{\mathrm{conv}}\boldsymbol{\alpha}\|_\infty < 10^{-14}$.
2. **Diagnostic Failure-Mode Audit (Automatic Repair of Missing Variable Exponent):** Suppose a student writes the incomplete Reynolds group $u^1 D^1 \mu^{-1}$ ($\boldsymbol{\alpha}_{\mathrm{inc}} = [0, 1, 1, -1, 0, 0, 0]^\top$, forgetting density $\rho$). Show that the dimensional residual $\mathbf{r} = \mathbf{D}_{\mathrm{conv}}\boldsymbol{\alpha}_{\mathrm{inc}} = [-1, 3, 0, 0]^\top$ is the exact negative of column 0 ($\mathbf{D}_{:,0} = [1, -3, 0, 0]^\top$, density $\rho$), automatically diagnosing that multiplying by $\rho^{+1}$ restores dimensional homogeneity.
3. **Implement It Yourself (`check_mass_transfer_sh_re_sc`):** Construct the $3\times 6$ dimensional matrix $\mathbf{D}_{\mathrm{mass}}$ over $[\mathsf{M}, \mathsf{L}, \mathsf{T}]$ for convective mass transfer with variables $[\rho\ (\mathrm{kg/m^3}),\, u\ (\mathrm{m/s}),\, D_{\mathrm{pipe}}\ (\mathrm{m}),\, \mu\ (\mathrm{kg/(m\cdot s)}),\, \mathcal{D}_{AB}\ (\mathrm{m^2/s}),\, k_c\ (\mathrm{m/s})]$, and verify using `foundations.verify_dimensional_homogeneity` that the Schmidt number $\mathrm{Sc} = \mu / (\rho\mathcal{D}_{AB})$, Sherwood number $\mathrm{Sh} = k_c D_{\mathrm{pipe}} / \mathcal{D}_{AB}$, and Gilliland correlation $\mathrm{Sh} = 0.023\,\mathrm{Re}^{0.83}\,\mathrm{Sc}^{0.44}$ are all dimensionless.''',
        "check_code": r'''heading("A first check for the exercises of Lecture 4")
alpha_dittus = alpha_Nu - 0.8 * alpha_Re - 0.4 * alpha_Pr
res_db = foundations.verify_dimensional_homogeneity(D_conv, alpha_dittus)
print("Dittus-Boelter max dimensional residual =", res_db["max_residual"])
assert res_db["is_dimensionless"] and res_db["max_residual"] < 1e-14
print("The check passed. Worked solutions to Exercises 1 to 3 are in the solutions notebook of this lecture.")''',
        "ex1_problem": r'''Verify via `foundations.verify_dimensional_homogeneity` that both the Dittus–Boelter exponent vector $\boldsymbol{\alpha}_{\mathrm{DB}} = \boldsymbol{\alpha}_{\mathrm{Nu}} - 0.8\boldsymbol{\alpha}_{\mathrm{Re}} - 0.4\boldsymbol{\alpha}_{\mathrm{Pr}}$ and the Chilton–Colburn $j_H$-factor exponent vector $\boldsymbol{\alpha}_{j_H} = \boldsymbol{\alpha}_{\mathrm{Nu}} - \boldsymbol{\alpha}_{\mathrm{Re}} - \frac{1}{3}\boldsymbol{\alpha}_{\mathrm{Pr}}$ satisfy $\|\mathbf{D}_{\mathrm{conv}}\boldsymbol{\alpha}\|_\infty < 10^{-14}$.''',
        "ex1_code": r'''heading("Exercise 1: Dittus-Boelter & Chilton-Colburn j_H Dimensional Verification")
D_conv = np.array([
    [ 1,  0, 0,  1,  0,  1,  1],
    [-3,  1, 1, -1,  2,  1,  0],
    [ 0, -1, 0, -1, -2, -3, -3],
    [ 0,  0, 0,  0, -1, -1, -1],
], dtype=float)
alpha_Re = np.array([1, 1, 1, -1, 0, 0, 0], dtype=float)
alpha_Pr = np.array([0, 0, 0,  1, 1, -1, 0], dtype=float)
alpha_Nu = np.array([0, 0, 1,  0, 0, -1, 1], dtype=float)

alpha_db = alpha_Nu - 0.8 * alpha_Re - 0.4 * alpha_Pr
alpha_jH = alpha_Nu - 1.0 * alpha_Re - (1.0 / 3.0) * alpha_Pr
res_db = foundations.verify_dimensional_homogeneity(D_conv, alpha_db)
res_jH = foundations.verify_dimensional_homogeneity(D_conv, alpha_jH)
print("Dittus-Boelter exponents:", np.round(alpha_db, 4), "| Max residual =", res_db["max_residual"])
print("Chilton-Colburn j_H exp :", np.round(alpha_jH, 4), "| Max residual =", res_jH["max_residual"])
assert res_db["is_dimensionless"] and res_jH["is_dimensionless"]''',
        "ex1_explain": r'''**Discussion.** Both correlations are linear combinations of the basis nullspace vectors $\{\boldsymbol{\alpha}_{\mathrm{Re}}, \boldsymbol{\alpha}_{\mathrm{Pr}}, \boldsymbol{\alpha}_{\mathrm{Nu}}\}$, so linearity of matrix multiplication $\mathbf{D}(c_1\boldsymbol{\alpha}_1 + c_2\boldsymbol{\alpha}_2 + c_3\boldsymbol{\alpha}_3) = \mathbf{0}$ guarantees exact dimensional homogeneity.''',
        "ex2_problem": r'''Diagnose the missing variable in the incomplete Reynolds expression $u D / \mu$ ($\boldsymbol{\alpha}_{\mathrm{inc}} = [0, 1, 1, -1, 0, 0, 0]^\top$) by matching $-\mathbf{D}_{\mathrm{conv}}\boldsymbol{\alpha}_{\mathrm{inc}}$ against the columns of $\mathbf{D}_{\mathrm{conv}}$.''',
        "ex2_code": r'''heading("Exercise 2: Automated Diagnosis & Repair of Missing Density Factor in u*D/mu")
alpha_inc = np.array([0, 1, 1, -1, 0, 0, 0], dtype=float)
chk_inc = foundations.verify_dimensional_homogeneity(D_conv, alpha_inc)
needed_dim_col = -chk_inc["residual_vector"]
matching_col_idx = int(np.where(np.all(np.isclose(D_conv, needed_dim_col[:, None]), axis=0))[0][0])
var_names = ["rho", "u", "D", "mu", "Cp", "k", "h"]
print("Incomplete residual D @ alpha_inc =", chk_inc["residual_vector"])
print(f"Required compensating column -r = {needed_dim_col} -> matches column {matching_col_idx} ('{var_names[matching_col_idx]}')")

alpha_repaired = alpha_inc.copy()
alpha_repaired[matching_col_idx] += 1.0
assert foundations.verify_dimensional_homogeneity(D_conv, alpha_repaired)["is_dimensionless"]
print("Repaired exponent vector:", alpha_repaired, "is now dimensionless")''',
        "ex2_explain": r'''**Discussion.** Because $u D / \mu$ has dimension $\mathsf{M}^{-1}\mathsf{L}^3 = 1/[\rho]$ (specific volume per unit mass), its residual vector $[-1, 3, 0, 0]^\top$ is the exact additive inverse of column 0 ($\rho$, $[+1, -3, 0, 0]^\top$).''',
        "ex3_problem": r'''Construct the $3\times 6$ dimensional matrix $\mathbf{D}_{\mathrm{mass}}$ over $[\mathsf{M}, \mathsf{L}, \mathsf{T}]$ for convective mass transfer variables $[\rho, u, D_{\mathrm{pipe}}, \mu, \mathcal{D}_{AB}, k_c]$ and verify that $\mathrm{Sc} = \mu/(\rho\mathcal{D}_{AB})$, $\mathrm{Sh} = k_c D_{\mathrm{pipe}}/\mathcal{D}_{AB}$, and $\mathrm{Sh}\cdot\mathrm{Re}^{-0.83}\cdot\mathrm{Sc}^{-0.44}$ are all dimensionless.''',
        "ex3_code": r'''heading("Exercise 3: Implement It Yourself — Convective Mass Transfer Dimensional Matrix (Re, Sc, Sh)")
# Rows: [M, L, T]; Cols: [rho (M L^-3), u (L T^-1), D_pipe (L), mu (M L^-1 T^-1), D_AB (L^2 T^-1), k_c (L T^-1)]
D_mass = np.array([
    [ 1,  0, 0,  1,  0,  0],  # M
    [-3,  1, 1, -1,  2,  1],  # L
    [ 0, -1, 0, -1, -1, -1],  # T
], dtype=float)
a_Re_m = np.array([ 1, 1, 1, -1,  0, 0], dtype=float)
a_Sc_m = np.array([-1, 0, 0,  1, -1, 0], dtype=float)  # mu / (rho * D_AB)
a_Sh_m = np.array([ 0, 0, 1,  0, -1, 1], dtype=float)  # k_c * D_pipe / D_AB
a_gill = a_Sh_m - 0.83 * a_Re_m - 0.44 * a_Sc_m

for name, vec in [("Re", a_Re_m), ("Sc = mu/(rho*D_AB)", a_Sc_m), ("Sh = k_c*D/D_AB", a_Sh_m), ("Gilliland Sh/(Re^0.83 Sc^0.44)", a_gill)]:
    res = foundations.verify_dimensional_homogeneity(D_mass, vec)
    print(f"{name:32s} | is_dimensionless = {res['is_dimensionless']} | max_residual = {res['max_residual']:.2e}")
    assert res["is_dimensionless"]''',
        "ex3_takeaway": r'''**Discussion.** The heat-mass transfer analogy ($\mathrm{Nu} \leftrightarrow \mathrm{Sh}$, $\mathrm{Pr} \leftrightarrow \mathrm{Sc}$) is a direct consequence of $\mathcal{D}_{AB}\ [\mathsf{L}^2\mathsf{T}^{-1}]$ and thermal diffusivity $\alpha = k/(\rho C_p)\ [\mathsf{L}^2\mathsf{T}^{-1}]$ sharing identical fundamental dimensions.''',
    },
    {
        "num": r'''05''',
        "slug": r'''05_buckingham_pi_theorem_and_nullspace_features''',
        "title": r'''5. The Buckingham Π theorem by linear algebra''',
        "hook": r'''Suppose you want to train a data-driven heat-transfer surrogate for $h = f(\rho, u, D, \mu, C_p, k)$ across liquids, gases, and supercritical fluids. Sampling 10 levels across each of the 6 independent dimensional inputs would require $10^6 = 1\,000\,000$ experiments. No laboratory has that budget. Buckingham's $\Pi$ theorem (1914), which follows from the rank–nullity theorem of linear algebra, states that this 7-variable space collapses onto $n_\Pi = n - \mathrm{rank}(\mathbf{D}) = 7 - 4 = 3$ universal dimensionless groups ($\mathrm{Re}, \mathrm{Pr}, \mathrm{Nu}$), cutting the experimental and machine-learning sample complexity from $10^6$ down to $10^2 = 100$ points.''',
        "objectives": [
            r'''Apply the Rank–Nullity Theorem $n_\Pi = n - \mathrm{rank}(\mathbf{D})$ to determine the exact number of independent dimensionless $\Pi$ groups.''',
            r'''Extract an orthonormal basis $\mathbf{B}_{\mathrm{null}} \in \mathbb{R}^{n \times n_\Pi}$ for the Buckingham $\Pi$ nullspace via Singular Value Decomposition (`foundations.buckingham_pi_nullspace`).''',
            r'''Check that any classical set of dimensionless groups ($\{\mathrm{Re}, \mathrm{Pr}, \mathrm{Nu}\}$ or $\{\mathrm{Re}, \mathrm{Eu}\}$) spans the exact same subspace as the SVD nullspace basis.''',
            r'''Quantify how Buckingham $\Pi$ feature compression eliminates scale-up extrapolation error between bench-scale and industrial reactors.''',
        ],
        "sec1_md": r'''## 1. Principles and governing equations

**Buckingham's $\Pi$ Theorem (1914) & Rank–Nullity Formulation:**
Let a physical process be governed by an equation $f(q_1, q_2, \dots, q_n) = 0$ connecting $n$ physical variables whose $m \times n$ dimensional matrix $\mathbf{D}$ has rank $r = \mathrm{rank}(\mathbf{D}) \le \min(m, n)$. By the **Fundamental Theorem of Linear Algebra (Rank–Nullity Theorem)**:

$$\mathrm{rank}(\mathbf{D}) + \mathrm{nullity}(\mathbf{D}) = n \implies n_\Pi \equiv \dim\!\left(\mathrm{null}(\mathbf{D})\right) = n - \mathrm{rank}(\mathbf{D}) \tag{1.1}$$

Computing the full Singular Value Decomposition $\mathbf{D} = \mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^\top$ with singular values $\sigma_1 \ge \dots \ge \sigma_r > 0 = \sigma_{r+1} = \dots = \sigma_{\min(m,n)}$, the last $n - r$ columns of $\mathbf{V}$ (rows $r+1 \dots n$ of $\mathbf{V}^\top$) form an **orthonormal basis** $\mathbf{B}_{\mathrm{null}} \in \mathbb{R}^{n \times n_\Pi}$ for the Buckingham $\Pi$ space:

$$\mathbf{D}\mathbf{B}_{\mathrm{null}} = \mathbf{0}, \qquad \mathbf{B}_{\mathrm{null}}^\top\mathbf{B}_{\mathrm{null}} = \mathbf{I}_{n_\Pi} \tag{1.2}$$''',
        "demo1_code": r'''heading("Demonstration 1: SVD Buckingham Pi Nullspace Extraction for Convective Heat Transfer (n=7, r=4)")
D_conv = np.array([
    [ 1,  0, 0,  1,  0,  1,  1],  # M: [rho, u, D, mu, Cp, k, h]
    [-3,  1, 1, -1,  2,  1,  0],  # L
    [ 0, -1, 0, -1, -2, -3, -3],  # T
    [ 0,  0, 0,  0, -1, -1, -1],  # Theta
], dtype=float)

pi_res = foundations.buckingham_pi_nullspace(D_conv)
B_null = pi_res["nullspace_basis"]
print(f"Number of dimensional variables n = {pi_res['n_vars']}")
print(f"Rank of dimensional matrix rank(D) = {pi_res['rank']}")
print(f"Number of independent Pi groups n_Pi = n - rank(D) = {pi_res['n_pi']}")
print(f"Max nullspace residual ||D @ B_null||_inf = {pi_res['max_residual']:.2e}")
print(f"Orthonormality residual ||B_null^T B_null - I||_inf = {np.max(np.abs(B_null.T @ B_null - np.eye(3))):.2e}")

assert pi_res["rank"] == 4 and pi_res["n_pi"] == 3
assert pi_res["max_residual"] < 1e-14
assert np.allclose(B_null.T @ B_null, np.eye(3), atol=1e-13)''',
        "post1_sec2_md": r'''**What Demonstration 1 shows.** `foundations.buckingham_pi_nullspace` confirms that $\mathrm{rank}(\mathbf{D}_{\mathrm{conv}}) = 4$ (all four fundamental dimensions $\mathsf{M}, \mathsf{L}, \mathsf{T}, \mathsf{\Theta}$ are independent), leaving exactly $n_\Pi = 7 - 4 = 3$ independent dimensionless groups, and returns an orthonormal $7\times 3$ basis matrix $\mathbf{B}_{\mathrm{null}}$ satisfying $\|\mathbf{D}\mathbf{B}_{\mathrm{null}}\|_\infty < 10^{-14}$.

---

## 2. Numerical walkthrough

Because the SVD nullspace basis $\mathbf{B}_{\mathrm{null}}$ is orthonormal ($\mathbf{B}_{\mathrm{null}}^\top\mathbf{B}_{\mathrm{null}} = \mathbf{I}_3$), the orthogonal projection of *any* vector $\boldsymbol{\alpha} \in \mathbb{R}^7$ onto $\mathrm{null}(\mathbf{D})$ is simply:
$$\mathbf{P}_{\mathrm{null}}\boldsymbol{\alpha} = \mathbf{B}_{\mathrm{null}}\left(\mathbf{B}_{\mathrm{null}}^\top\boldsymbol{\alpha}\right)$$
Let us verify that the classical textbook vectors $\boldsymbol{\alpha}_{\mathrm{Re}}, \boldsymbol{\alpha}_{\mathrm{Pr}}, \boldsymbol{\alpha}_{\mathrm{Nu}}$ satisfy $\mathbf{P}_{\mathrm{null}}\boldsymbol{\alpha} = \boldsymbol{\alpha}$ identically and that the $3\times 3$ change-of-basis matrix $\mathbf{C} = \mathbf{B}_{\mathrm{null}}^\top [\boldsymbol{\alpha}_{\mathrm{Re}}, \boldsymbol{\alpha}_{\mathrm{Pr}}, \boldsymbol{\alpha}_{\mathrm{Nu}}]$ is invertible ($\det(\mathbf{C}) \neq 0$).''',
        "demo2_code": r'''heading("Demonstration 2: Orthogonal Projection & Basis Equivalence of {Re, Pr, Nu} vs SVD Nullspace")
alpha_Re = np.array([1, 1, 1, -1, 0, 0, 0], dtype=float)
alpha_Pr = np.array([0, 0, 0,  1, 1, -1, 0], dtype=float)
alpha_Nu = np.array([0, 0, 1,  0, 0, -1, 1], dtype=float)
A_classical = np.column_stack([alpha_Re, alpha_Pr, alpha_Nu])  # shape (7, 3)

# Project classical vectors onto SVD nullspace B_null:
C_coords = B_null.T @ A_classical          # 3x3 change-of-basis matrix
A_reconstructed = B_null @ C_coords        # reconstructed 7x3 matrix

print("3x3 Change-of-Basis Matrix C = B_null^T @ [alpha_Re, alpha_Pr, alpha_Nu]:")
print(np.round(C_coords, 4))
print(f"det(C) = {np.linalg.det(C_coords):.4f} (non-zero => { '{Re, Pr, Nu}' } spans the exact same 3-D subspace)")
print(f"Max reconstruction error ||B_null @ C - A_classical||_inf = {np.max(np.abs(A_reconstructed - A_classical)):.2e}")

assert abs(np.linalg.det(C_coords)) > 1.0
assert np.allclose(A_reconstructed, A_classical, atol=1e-13)''',
        "post2_sec3_md": r'''**What Demonstration 2 shows.** In the space of the logarithms $\ln \mathbf{q} \in \mathbb{R}^7$, the features from the SVD, $\ln \boldsymbol{\Pi}_{\mathrm{SVD}} = \mathbf{B}_{\mathrm{null}}^\top \ln \mathbf{q}$, and the classical ones, $\ln \boldsymbol{\Pi}_{\mathrm{class}} = [\ln \mathrm{Re}, \ln \mathrm{Pr}, \ln \mathrm{Nu}]^\top = \mathbf{A}_{\mathrm{class}}^\top \ln \mathbf{q}$, are related by an invertible $3\times 3$ matrix, $\ln \boldsymbol{\Pi}_{\mathrm{class}} = \mathbf{C}^\top \ln \boldsymbol{\Pi}_{\mathrm{SVD}}$. An unpenalized linear model in the logarithms therefore gives the same predictions with either set. (A ridge penalty would not: it is not invariant under a change of basis that is not orthogonal.)

---

## 3. Worked case study

Let us test this on a scale-up problem with synthetic data: predicting the heat-transfer coefficient $h$ in a **large industrial heat exchanger** ($D = 0.25\ \mathrm{m}$, pressurized gas) using a model trained exclusively on **small laboratory bench-tube data** ($D \in [0.005, 0.020]\ \mathrm{m}$, liquid water & oils). We compare a naive regression on raw dimensional features $[\rho, u, D, \mu, C_p, k]$ against a Buckingham-$\Pi$ regression on $[\ln \mathrm{Re}, \ln \mathrm{Pr}]$.''',
        "demo3_code": r'''heading("Demonstration 3: Bench-to-Industrial Scale-Up — Raw Dimensional ML vs Buckingham-Pi ML")
rng_b = np.random.default_rng(505)
N_bench = 40
# Bench-scale lab tubes: D in 5..20 mm, liquids
rho_b = rng_b.uniform(750.0, 1050.0, N_bench)
u_b   = rng_b.uniform(0.5, 3.0, N_bench)
D_b   = rng_b.uniform(0.005, 0.020, N_bench)
mu_b  = rng_b.uniform(5.0e-4, 5.0e-3, N_bench)
Cp_b  = rng_b.uniform(2000.0, 4200.0, N_bench)
k_b   = rng_b.uniform(0.15, 0.65, N_bench)
# True physical law: Dittus-Boelter Nu = 0.023 * Re^0.8 * Pr^0.4
Re_b = rho_b * u_b * D_b / mu_b
Pr_b = mu_b * Cp_b / k_b
h_b  = 0.023 * (k_b / D_b) * (Re_b ** 0.8) * (Pr_b ** 0.4)

# Industrial test point: a 250 mm pipe (12.5 times the largest bench tube), high-pressure gas at u = 18 m/s
rho_ind, u_ind, D_ind, mu_ind, Cp_ind, k_ind = 45.0, 18.0, 0.250, 2.2e-5, 2200.0, 0.045
Re_ind = rho_ind * u_ind * D_ind / mu_ind
Pr_ind = mu_ind * Cp_ind / k_ind
h_ind_true = 0.023 * (k_ind / D_ind) * (Re_ind ** 0.8) * (Pr_ind ** 0.4)

# Model A: Raw dimensional linear regression h ~ [1, rho, u, D, mu, Cp, k]
X_raw_b = np.column_stack([np.ones(N_bench), rho_b, u_b, D_b, mu_b, Cp_b, k_b])
w_raw = linear_physics.ridge_regression(X_raw_b, h_b, lam=1e-6)
h_ind_raw = float(np.array([1.0, rho_ind, u_ind, D_ind, mu_ind, Cp_ind, k_ind]) @ w_raw)

# Model B: Buckingham-Pi dimensionless log regression ln(Nu) ~ [1, ln(Re), ln(Pr)]
X_pi_b = np.column_stack([np.ones(N_bench), np.log(Re_b), np.log(Pr_b)])
w_pi = linear_physics.ridge_regression(X_pi_b, np.log(h_b * D_b / k_b), lam=0.0)
Nu_ind_pi = float(np.exp(np.array([1.0, np.log(Re_ind), np.log(Pr_ind)]) @ w_pi))
h_ind_pi = Nu_ind_pi * k_ind / D_ind

print(f"Industrial Scale-Up True h (D=0.25 m, gas) = {h_ind_true:10.2f} W/(m^2*K)")
print(f"Raw Dimensional Model Prediction           = {h_ind_raw:10.2f} W/(m^2*K)")
print(f"Buckingham-Pi Dimensionless Prediction     = {h_ind_pi:10.2f} W/(m^2*K)")
assert np.isclose(h_ind_pi, h_ind_true, rtol=1e-12)
assert abs(h_ind_raw - h_ind_true) / h_ind_true > 5.0''',
        "post3_sec4_md": r'''**What Demonstration 3 shows.** The diameter of the industrial pipe ($0.25\ \mathrm{m}$), the density of the gas ($45\ \mathrm{kg/m^3}$) and its velocity ($18\ \mathrm{m/s}$) are all outside the ranges of the bench data, and its Reynolds number, $9.2\times 10^6$, is far above theirs ($\mathrm{Pr} = 1.08$). The model in dimensionless groups predicts $h = 1588\ \mathrm{W/(m^2\cdot K)}$, the value of the law that generated the data; the linear model in the raw variables predicts $11\,764\ \mathrm{W/(m^2\cdot K)}$, seven times too large. The comparison is idealized: the bench data are synthetic, generated from the Dittus–Boelter law without noise, so the model in $\ln \mathrm{Re}$ and $\ln \mathrm{Pr}$ contains the true law and recovers it exactly. With measured data the agreement would be limited by the noise and by how well the law holds over five decades of Reynolds number.

---

## 4. What if: sensitivity to the parameters

What happens if the rows of the dimensional matrix $\mathbf{D}$ are *not* linearly independent—for instance, when force and energy variables only enter in the combination $\mathsf{M}\mathsf{L}^2\mathsf{T}^{-2}$? Let us compare the rank, nullity $n_\Pi$, and sample complexity $10^{n_\Pi - 1}$ across four classic chemical engineering unit operations.''',
        "demo4_code": r'''heading("Demonstration 4: Buckingham Pi Dimension Reduction Across 4 Unit Operations")
# 1. Isothermal Pipe Pressure Drop: [rho, u, D, mu, dP] over [M, L, T]
D_pipe = np.array([[1, 0, 0, 1, 1], [-3, 1, 1, -1, -1], [0, -1, 0, -1, -2]], dtype=float)
# 2. Stirred-Tank Power Draw: [rho, N_rps, D_imp, mu, g, P_power] over [M, L, T]
D_stir = np.array([[1, 0, 0, 1, 0, 1], [-3, 0, 1, -1, 1, 2], [0, -1, 0, -1, -2, -3]], dtype=float)
# 3. Tubular Reactor 1st-Order Conversion: [u, L_reactor, D_ax, k_rxn, C_A / C_A0] over [L, T]
D_rxn = np.array([[1, 1, 2, 0], [-1, 0, -1, -1]], dtype=float)

systems = [
    ("Isothermal Pipe Flow [rho, u, D, mu, dP]",       D_pipe, "Re, Eu"),
    ("Stirred Tank Power   [rho, N, D, mu, g, P]",     D_stir, "Re_imp, Fr, N_p"),
    ("Convective Heat Xfer [rho, u, D, mu, Cp, k, h]", D_conv, "Re, Pr, Nu"),
    ("Tubular Reactor      [u, L, D_ax, k_1]",         D_rxn,  "Pe_L, Da_I"),
]
print(f"{'System':46s} | {'n_vars':>6s} | {'rank(D)':>7s} | {'n_Pi':>4s} | {'Grid 10^(n-1) -> 10^(n_Pi-1)':>28s} | {'Classical Groups'}")
print("-" * 116)
for name, D_mat, groups in systems:
    res = foundations.buckingham_pi_nullspace(D_mat)
    n_v, r_v, n_p = res["n_vars"], res["rank"], res["n_pi"]
    grid_str = f"10^{n_v-1} -> 10^{n_p-1} ({10**(n_v-n_p):,d}x fewer)"
    print(f"{name:46s} | {n_v:6d} | {r_v:7d} | {n_p:4d} | {grid_str:>28s} | {groups}")
    assert res["max_residual"] < 1e-14''',
        "post4_inside_md": r'''**What Demonstration 4 shows.** In each of the four unit operations the number of independent variables falls by the rank of $\mathbf{D}$, which is 2, 3 or 4. An experimental grid with ten levels of each independent variable shrinks by a factor of $100$ for the tubular reactor (Péclet number $\mathrm{Pe} = uL/\mathcal{D}_{\mathrm{ax}}$ and Damköhler number $\mathrm{Da}_{\mathrm{I}} = k_1 L/u$) and by $10\,000$ for convective heat transfer ($\mathrm{Re}$, $\mathrm{Pr}$, $\mathrm{Nu}$).

---

## Inside the algorithm

Below we inspect `foundations.buckingham_pi_nullspace` and verify a pure-NumPy SVD rank-nullity extraction against the library implementation to machine precision.''',
        "inside_code": r'''heading("Inside the Algorithm: foundations.buckingham_pi_nullspace")
print(show_source(foundations.buckingham_pi_nullspace))

_, s_hand, vt_hand = np.linalg.svd(D_conv, full_matrices=True)
rank_hand = int(np.sum(s_hand > 1e-10))
null_hand = vt_hand[rank_hand:, :].T
res_lib = foundations.buckingham_pi_nullspace(D_conv)
print("by hand rank:", rank_hand, "n_pi:", D_conv.shape[1] - rank_hand)
print("library rank:", res_lib["rank"], "n_pi:", res_lib["n_pi"])
assert np.allclose(null_hand, res_lib["nullspace_basis"], atol=1e-15)''',
        "exercises_md": r'''## Exercises

1. **Conceptual & Analytical Verification (Isothermal Pipe Flow Nullspace — Reynolds & Euler Numbers):** For the $3\times 5$ pipe-flow dimensional matrix $\mathbf{D}_{\mathrm{pipe}}$ over $[\mathsf{M}, \mathsf{L}, \mathsf{T}]$ with variables $[\rho, u, D, \mu, \Delta P]$, verify via `foundations.buckingham_pi_nullspace` that $\mathrm{rank}(\mathbf{D}_{\mathrm{pipe}}) = 3$ and $n_\Pi = 2$, and confirm that both the Reynolds number vector $\boldsymbol{\alpha}_{\mathrm{Re}} = [1, 1, 1, -1, 0]^\top$ and Euler number vector $\boldsymbol{\alpha}_{\mathrm{Eu}} = [-1, -2, 0, 0, 1]^\top$ ($\mathrm{Eu} = \Delta P / (\rho u^2)$) equal their orthogonal projections $\mathbf{B}_{\mathrm{null}}\mathbf{B}_{\mathrm{null}}^\top\boldsymbol{\alpha}$ onto the SVD nullspace to $< 10^{-13}$.
2. **Diagnostic Failure-Mode Audit (Rank-Deficient Dimensional Matrix When Rows Are Redundant):** Construct a $4\times 4$ dimensional matrix for a purely mechanical pendulum $[m\ (\mathsf{M}),\, L\ (\mathsf{L}),\, g\ (\mathsf{L}\mathsf{T}^{-2}),\, \tau\ (\mathsf{T})]$ where the 4th row $\mathsf{\Theta}$ (temperature) is all zeros. Show that assuming $n_\Pi = n - m = 4 - 4 = 0$ fails because row 4 is zero ($\mathrm{rank}(\mathbf{D}) = 3 < 4$), and verify that `foundations.buckingham_pi_nullspace` correctly identifies $\mathrm{rank}(\mathbf{D}) = 3$ and $n_\Pi = 4 - 3 = 1$ ($\Pi_1 = \tau \sqrt{g/L}$).
3. **Implement It Yourself (`project_to_pi_nullspace`):** Implement a function `project_to_pi_nullspace(D_matrix, alpha_candidate)` that uses `foundations.buckingham_pi_nullspace(D_matrix)["nullspace_basis"]` to return the closest dimensionless exponent vector $\boldsymbol{\alpha}_{\mathrm{proj}} = \mathbf{B}_{\mathrm{null}}(\mathbf{B}_{\mathrm{null}}^\top\boldsymbol{\alpha}_{\mathrm{candidate}})$ in the $L_2$ sense, and verify that $\mathbf{D}\boldsymbol{\alpha}_{\mathrm{proj}} = \mathbf{0}$ for any arbitrary input vector.''',
        "check_code": r'''heading("A first check for the exercises of Lecture 5")
pipe_pi = foundations.buckingham_pi_nullspace(D_pipe)
B_pipe = pipe_pi["nullspace_basis"]
for v in [np.array([1.0, 1.0, 1.0, -1.0, 0.0]), np.array([-1.0, -2.0, 0.0, 0.0, 1.0])]:
    assert np.allclose(B_pipe @ (B_pipe.T @ v), v, atol=1e-13)
print("Pipe flow Buckingham Pi nullspace verified: rank = 3, n_Pi = 2 (Re and Eu).")
print("The check passed. Worked solutions to Exercises 1 to 3 are in the solutions notebook of this lecture.")''',
        "ex1_problem": r'''For the $3\times 5$ pipe-flow dimensional matrix $\mathbf{D}_{\mathrm{pipe}}$ over $[\mathsf{M}, \mathsf{L}, \mathsf{T}]$ with variables $[\rho, u, D, \mu, \Delta P]$, verify via `foundations.buckingham_pi_nullspace` that $\mathrm{rank}(\mathbf{D}_{\mathrm{pipe}}) = 3$ and $n_\Pi = 2$, and confirm that $\boldsymbol{\alpha}_{\mathrm{Re}} = [1, 1, 1, -1, 0]^\top$ and $\boldsymbol{\alpha}_{\mathrm{Eu}} = [-1, -2, 0, 0, 1]^\top$ lie identically in the SVD nullspace.''',
        "ex1_code": r'''heading("Exercise 1: Pipe Flow Buckingham Pi Nullspace (Re and Eu Basis Equivalence)")
D_pipe = np.array([
    [ 1,  0, 0,  1,  1],  # M: [rho, u, D, mu, dP]
    [-3,  1, 1, -1, -1],  # L
    [ 0, -1, 0, -1, -2],  # T
], dtype=float)
pipe_pi = foundations.buckingham_pi_nullspace(D_pipe)
B_null = pipe_pi["nullspace_basis"]
a_Re = np.array([1.0, 1.0, 1.0, -1.0, 0.0])
a_Eu = np.array([-1.0, -2.0, 0.0, 0.0, 1.0])

for name, v in [("Re = rho*u*D/mu", a_Re), ("Eu = dP/(rho*u^2)", a_Eu)]:
    proj = B_null @ (B_null.T @ v)
    err = float(np.max(np.abs(proj - v)))
    print(f"{name:20s} | Projection error ||B B^T v - v||_inf = {err:.2e}")
    assert np.allclose(proj, v, atol=1e-13)
assert pipe_pi["rank"] == 3 and pipe_pi["n_pi"] == 2''',
        "ex1_explain": r'''**Discussion.** Because $\mathbf{B}_{\mathrm{null}}\mathbf{B}_{\mathrm{null}}^\top$ is the orthogonal projector onto $\mathrm{null}(\mathbf{D}_{\mathrm{pipe}})$, $\|\mathbf{B}_{\mathrm{null}}\mathbf{B}_{\mathrm{null}}^\top\mathbf{v} - \mathbf{v}\|_\infty = 0$ proves that $\boldsymbol{\alpha}_{\mathrm{Re}}$ and $\boldsymbol{\alpha}_{\mathrm{Eu}}$ span the exact 2-D Buckingham $\Pi$ subspace of isothermal pipe flow.''',
        "ex2_problem": r'''Construct the $4\times 4$ dimensional matrix over $[\mathsf{M}, \mathsf{L}, \mathsf{T}, \mathsf{\Theta}]$ for a simple pendulum $[m, L, g, \tau]$ where the temperature row $\mathsf{\Theta}$ is zero, and show that `foundations.buckingham_pi_nullspace` correctly finds $\mathrm{rank}(\mathbf{D}) = 3 < 4$ and $n_\Pi = 1$ ($\Pi_1 = \tau\sqrt{g/L}$).''',
        "ex2_code": r'''heading("Exercise 2: Rank-Deficient Dimensional Matrix Audit (n - rank(D) vs n - m)")
# Cols: [m (M), L (L), g (L T^-2), tau (T)]; Rows: [M, L, T, Theta]
D_pend = np.array([
    [1, 0,  0, 0],  # M
    [0, 1,  1, 0],  # L
    [0, 0, -2, 1],  # T
    [0, 0,  0, 0],  # Theta (all zero for purely mechanical system)
], dtype=float)
res_p = foundations.buckingham_pi_nullspace(D_pend)
b_vec = res_p["nullspace_basis"][:, 0]
# Normalize so exponent on period tau (index 3) is +1:
alpha_pend = b_vec / b_vec[3]
print(f"Naive n - m = {D_pend.shape[1]} - {D_pend.shape[0]} = 0 (wrong) | True SVD rank = {res_p['rank']} => n_Pi = {res_p['n_pi']}")
print("Normalized pendulum Pi exponent vector [m, L, g, tau]:", np.round(alpha_pend, 4), "=> tau * g^(1/2) * L^(-1/2)")
assert res_p["rank"] == 3 and res_p["n_pi"] == 1
assert np.allclose(alpha_pend, [0.0, -0.5, 0.5, 1.0], atol=1e-13)''',
        "ex2_explain": r'''**Discussion.** Naive textbook rules that state $n_\Pi = n - m$ fail whenever the fundamental dimensions are not all active or independent. The SVD formulation $n_\Pi = n - \mathrm{rank}(\mathbf{D})$ always yields the exact number of dimensionless groups ($n_\Pi = 1$: $\Pi = \tau\sqrt{g/L}$, proving that pendulum period is independent of mass $m$.).''',
        "ex3_problem": r'''Implement `project_to_pi_nullspace(D_matrix, alpha_candidate)` returning the orthogonal projection $\boldsymbol{\alpha}_{\mathrm{proj}} = \mathbf{B}_{\mathrm{null}}(\mathbf{B}_{\mathrm{null}}^\top\boldsymbol{\alpha}_{\mathrm{candidate}})$, and verify that $\mathbf{D}\boldsymbol{\alpha}_{\mathrm{proj}} = \mathbf{0}$ for any arbitrary vector in $\mathbb{R}^7$.''',
        "ex3_code": r'''heading("Exercise 3: Implement It Yourself — project_to_pi_nullspace")
def project_to_pi_nullspace(D_matrix: np.ndarray, alpha_candidate: np.ndarray) -> np.ndarray:
    """Orthogonally project an arbitrary exponent vector onto the dimensionless Buckingham Pi nullspace."""
    B = foundations.buckingham_pi_nullspace(D_matrix)["nullspace_basis"]
    v = np.asarray(alpha_candidate, dtype=float).ravel()
    return B @ (B.T @ v)

rng_p = np.random.default_rng(55)
alpha_noisy = np.array([1.0, 1.0, 1.0, -1.0, 0.0, 0.0, 0.0]) + rng_p.normal(0.0, 0.2, size=7)
alpha_clean = project_to_pi_nullspace(D_conv, alpha_noisy)
chk_clean = foundations.verify_dimensional_homogeneity(D_conv, alpha_clean)
print("Noisy candidate D @ alpha_noisy =", np.round(D_conv @ alpha_noisy, 4))
print("Projected       D @ alpha_clean =", chk_clean["residual_vector"], "| is_dimensionless =", chk_clean["is_dimensionless"])
assert chk_clean["is_dimensionless"] and chk_clean["max_residual"] < 1e-14''',
        "ex3_takeaway": r'''**Discussion.** Orthogonal projection onto $\mathbf{B}_{\mathrm{null}}$ acts as an exact dimensional-homogeneity filter: it strips away any dimensionally illegal component from noisy empirical power-law exponents while preserving the closest valid dimensionless combination.''',
    },
]
