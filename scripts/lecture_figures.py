"""Figure cells of the 18 lectures.

``FIGURES[num]`` is a list of ``(after, code, caption)``: the code cell is placed after the
demonstration named by ``after`` (``"demo1"`` ... ``"demo4"``) and uses the variables that
the demonstrations have defined; the caption is written below the figure.
"""

FAMILY_CODE = r'''
alkanes  = [s for s, d in constants.MOLECULES_DB.items() if d["nO"] == 0 and s.startswith(("n-", "meth", "eth", "prop"))]
branched = ["isobutane", "neopentane"]
alcohols = [s for s, d in constants.MOLECULES_DB.items() if d["nO"] == 1]
families = [("n-alkanes", alkanes, "o", "C0"), ("branched alkanes", branched, "s", "C2"), ("1-alcohols", alcohols, "^", "C3")]
'''

FIGURES = {}

FIGURES["00"] = [
    ("demo2", FAMILY_CODE + r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
for label, names, marker, color in families:
    Tb = np.array([constants.MOLECULES_DB[s]["Tb"] for s in names])
    Tc = np.array([constants.MOLECULES_DB[s]["Tc"] for s in names])
    Mw = np.array([constants.MOLECULES_DB[s]["Mw"] for s in names])
    ax1.plot(Tc, Tb, marker, color=color, label=label)
    ax2.plot(Mw, Tb, marker, color=color, label=label)
Tc_line = np.array([150.0, 650.0])
ax1.plot(Tc_line, 2.0 / 3.0 * Tc_line, "k--", lw=1.0, label=r"$T_b = \frac{2}{3}\,T_c$")
ax1.set_xlabel(r"critical temperature $T_c$ (K)"); ax1.set_ylabel(r"normal boiling point $T_b$ (K)")
ax1.legend(loc="lower right"); panel_label(ax1, "(a)")
ax2.axhline(constants.T_STD, color="0.5", lw=1.0, ls=":")
ax2.text(12.0, constants.T_STD + 5.0, "298.15 K", ha="left", va="bottom", color="0.4", fontsize=9)
ax2.set_xlabel(r"molecular weight $M_w$ (g/mol)"); ax2.set_ylabel(r"normal boiling point $T_b$ (K)")
ax2.legend(loc="lower right"); panel_label(ax2, "(b)", x=0.9)
plt.show()
''',
     "The 16 species of `MOLECULES_DB`. (a) The normal boiling point against the critical temperature, with "
     "Guldberg's rule as the dashed line. (b) The normal boiling point against the molecular weight: at equal "
     "weight the alcohols boil about 100 K or more above the alkanes, and the branched alkanes slightly below the "
     "straight chains. Species below the dotted line are gases at 298.15 K."),
    ("demo4", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
P_line = np.logspace(5, 7.3, 60)                       # Pa
for T_iso in T_sweep:
    ax1.loglog(P_line * 1e-6, foundations.ideal_gas_molar_volume(T_iso, P_line) * 1e3, label=f"{T_iso:.0f} K")
ax1.set_xlabel(r"pressure $P$ (MPa)"); ax1.set_ylabel(r"molar volume $V_m$ (L/mol)")
ax1.legend(title="isotherm"); panel_label(ax1, "(a)", x=0.03, y=0.12)
T_line = np.linspace(250.0, 750.0, 60)
for gas in ["methane", "propane", "n-butane"]:
    rho = constants.MOLECULES_DB[gas]["Mw"] * 1e-3 / foundations.ideal_gas_molar_volume(T_line, 1.0e5)
    ax2.plot(T_line, rho, label=gas)
ax2.set_xlabel(r"temperature $T$ (K)"); ax2.set_ylabel(r"ideal-gas density at 1 bar (kg/m$^3$)")
ax2.legend(); panel_label(ax2, "(b)", x=0.03, y=0.12)
plt.show()
''',
     "The ideal-gas law on a grid. (a) Molar volume against pressure on logarithmic axes: every isotherm is a "
     "straight line of slope −1 (Boyle's law), and the lines are shifted in proportion to the temperature. "
     "(b) Ideal-gas density at 1 bar for three gases; at a given state the densities are in the ratio of the "
     "molecular weights."),
]

FIGURES["01"] = [
    ("demo1", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
for idx in [0, 3, 4, 11, 12, 13]:
    Tc_i, Pc_i, om_i = Tc_vec[idx, 0], Pc_vec[idx, 0], om_vec[idx, 0]
    T_line = np.linspace(0.55 * Tc_i, Tc_i, 80)                     # one array per species
    P_line = Pc_i * foundations.pitzer_vapor_pressure_reduced(T_line / Tc_i, om_i)
    ax1.semilogy(T_line, P_line, label=species_names[idx])
    ax2.semilogy(1000.0 / T_line, P_line, label=species_names[idx])
ax1.plot(Tc_vec[[0, 3, 4, 11, 12, 13], 0], Pc_vec[[0, 3, 4, 11, 12, 13], 0], "k.", ms=6)
ax1.set_xlabel(r"temperature $T$ (K)"); ax1.set_ylabel(r"vapour pressure $P^{\mathrm{sat}}$ (MPa)")
ax1.legend(fontsize=8.5, loc="lower right"); panel_label(ax1, "(a)")
ax2.set_xlabel(r"$1000/T$ (1/K)"); ax2.set_ylabel(r"vapour pressure $P^{\mathrm{sat}}$ (MPa)")
panel_label(ax2, "(b)", x=0.9)
plt.show()
''',
     "Vapour-pressure curves of six species from the Lee–Kesler correlation, each computed by one array "
     "expression from $0.55\\,T_c$ to the critical point (dots). (a) Against temperature. (b) Against $1000/T$: "
     "the curves are nearly straight, which is the Clausius–Clapeyron behaviour."),
    ("demo4", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
T_fine = np.linspace(300.0, 500.0, 201)[:, None]                 # shape (201, 1)
k_fine = A_vec * np.exp(-Ea_J / (constants.R * T_fine))          # shape (201, 3)
S_fine = k_fine / np.sum(k_fine, axis=1, keepdims=True)
for j in range(3):
    ax1.semilogy(1000.0 / T_fine[:, 0], k_fine[:, j], label=f"reaction {j + 1}, $E_a$ = {Ea_J[0, j] / 1e3:.0f} kJ/mol")
    ax2.plot(T_fine[:, 0], S_fine[:, j], label=f"reaction {j + 1}")
ax1.set_xlabel(r"$1000/T$ (1/K)"); ax1.set_ylabel(r"rate constant $k$ (1/s)")
ax1.legend(fontsize=8.5, loc="lower left"); panel_label(ax1, "(a)", x=0.9)
ax2.set_xlabel(r"temperature $T$ (K)"); ax2.set_ylabel("selectivity fraction $S_j$")
ax2.set_ylim(0.0, 1.0); ax2.legend(loc="center right"); panel_label(ax2, "(b)")
plt.show()
''',
     "Three parallel first-order reactions with assumed Arrhenius parameters. (a) Arrhenius plot: straight lines "
     "whose slopes are $-E_a/R$. (b) Selectivity fractions from one broadcast expression on 201 temperatures; "
     "the reaction with the largest activation energy gains as the temperature rises."),
]

FIGURES["02"] = [
    ("demo3", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 4.0))
K_CH4 = np.exp(-0.5 * D_CH4**2 / 1.0**2)                           # Gaussian similarity, length scale 1 angstrom
for ax, M, title, cmap in [(ax1, D_CH4, r"distance $D_{ij}$ ($\mathrm{\AA}$)", "viridis"),
                           (ax2, K_CH4, r"similarity $\exp(-D_{ij}^2/2\ell^2)$, $\ell = 1\ \mathrm{\AA}$", "magma")]:
    im = ax.imshow(M, cmap=cmap)
    for i in range(5):
        for j in range(5):
            ax.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=9,
                    color="w" if M[i, j] < 0.6 * M.max() else "k")
    ax.set_xticks(range(5)); ax.set_yticks(range(5))
    ax.set_xticklabels([s.strip() for s in atom_labels]); ax.set_yticklabels([s.strip() for s in atom_labels])
    ax.minorticks_off(); ax.set_title(title)
    fig.colorbar(im, ax=ax, shrink=0.85)
plt.show()
''',
     "Methane from one broadcast expression. Left: the matrix of interatomic distances; the four C–H bonds "
     "(1.09 Å) and the six H···H distances (1.78 Å) are the only two values off the diagonal. Right: the same "
     "matrix passed through a Gaussian, which turns distance into a similarity between 0 and 1."),
    ("demo4", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
eps_fine = np.logspace(-13, -1, 49)
cond_fine, err_solve_fine, err_inv_fine = [], [], []
for eps in eps_fine:
    A_eps = np.array([[0.80, 0.80 - eps, 0.05], [0.15, 0.15 + eps, 0.15], [0.05, 0.05, 0.80]])
    b_eps = A_eps @ f_true
    cond_fine.append(np.linalg.cond(A_eps))
    err_solve_fine.append(np.linalg.norm(np.linalg.solve(A_eps, b_eps) - f_true))
    err_inv_fine.append(np.linalg.norm(np.linalg.inv(A_eps) @ b_eps - f_true))
ax1.loglog(eps_fine, cond_fine)
ax1.set_xlabel(r"difference between two streams, $\varepsilon$"); ax1.set_ylabel(r"condition number $\kappa(\mathbf{A})$")
panel_label(ax1, "(a)", x=0.9)
ax2.loglog(cond_fine, np.where(np.array(err_solve_fine) > 0, err_solve_fine, np.nan), "o", ms=3.5, label="np.linalg.solve")
ax2.loglog(cond_fine, np.where(np.array(err_inv_fine) > 0, err_inv_fine, np.nan), "s", ms=3.5, mfc="none", label="np.linalg.inv(A) @ b")
ax2.loglog(cond_fine, 2.2e-16 * np.array(cond_fine) * np.linalg.norm(f_true), "k--", lw=1.0, label=r"$\kappa\,\epsilon_{\mathrm{mach}}\,\|\mathbf{f}\|$")
ax2.set_xlabel(r"condition number $\kappa(\mathbf{A})$"); ax2.set_ylabel(r"error in the flows, $\|\mathbf{f} - \mathbf{f}_{\mathrm{true}}\|$ (mol/s)")
ax2.legend(loc="lower right"); panel_label(ax2, "(b)")
plt.show()
''',
     "Two product streams of nearly the same composition. (a) The condition number of the balance matrix grows "
     "as $1/\\varepsilon$. (b) The error in the solved flows grows in proportion to the condition number "
     "(dashed line: condition number times the rounding error of double precision), for both ways of solving."),
]

FIGURES["03"] = [
    ("demo2", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
idx_all = np.arange(len(y_spiked))
ax1.plot(idx_all, y_spiked, "o", ms=4, color="C0", label="readings")
ax1.axhline(s_spike["mean"], color="C3", label=f"mean = {s_spike['mean']:.1f} K")
ax1.axhline(s_spike["median"], color="k", ls="--", label=f"median = {s_spike['median']:.1f} K")
ax1.set_yscale("log"); ax1.set_yticks([350, 400, 450, 500]); ax1.set_yticklabels(["350", "400", "450", "500"]); ax1.minorticks_off()
ax1.set_xlabel("sample number"); ax1.set_ylabel("thermocouple reading (K)")
ax1.legend(loc="center right"); panel_label(ax1, "(a)")
pos = np.arange(len(y_batch)); width = 0.38
ax2.bar(pos - width / 2, z_classical, width, label="classical $|y-\\bar{y}|/s$")
ax2.bar(pos + width / 2, eda_b["modified_z"], width, label="modified, from median and MAD")
ax2.axhline(3.0, color="C0", ls=":", lw=1.2); ax2.axhline(3.5, color="C1", ls=":", lw=1.2)
ax2.set_yscale("log"); ax2.set_xticks(pos); ax2.tick_params(axis="x", which="minor", bottom=False, top=False)
ax2.set_xlabel("sample number in the batch of nine"); ax2.set_ylabel("Z-score")
ax2.legend(loc="upper left"); panel_label(ax2, "(b)", x=0.03, y=0.72)
plt.show()
''',
     "Synthetic thermocouple data. (a) Forty readings with one spike of 520 K: the mean moves by more than "
     "4 K, the median hardly at all. (b) The batch of nine readings with two spikes (samples 7 and 8): their "
     "classical Z-scores stay below the usual limit of 3 (dotted), because the spikes inflate the standard "
     "deviation, while their modified Z-scores are far above the limit of 3.5."),
    ("demo4", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
k_all = np.arange(0, 25)
stats = []
for k_bad in k_all:
    y_test = y_clean.copy(); y_test[:k_bad] = 500.0
    stats.append(foundations.robust_eda_summary(y_test))
frac = 100.0 * k_all / len(y_clean)
ax1.plot(frac, [s["mean"] for s in stats], "o-", ms=3.5, label="mean")
ax1.plot(frac, [s["median"] for s in stats], "s-", ms=3.5, label="median")
ax1.axvline(50.0, color="0.5", ls=":", lw=1.0)
ax1.set_xlabel("corrupted readings (%)"); ax1.set_ylabel("estimate of the temperature (K)")
ax1.legend(loc="upper left"); panel_label(ax1, "(a)", x=0.9, y=0.12)
ax2.semilogy(frac, [s["std"] for s in stats], "o-", ms=3.5, label="standard deviation $s$")
ax2.semilogy(frac, [1.4826 * s["mad"] if s["mad"] > 0 else np.nan for s in stats], "s-", ms=3.5, label=r"$1.4826 \times \mathrm{MAD}$")
ax2.axvline(50.0, color="0.5", ls=":", lw=1.0)
ax2.set_xlabel("corrupted readings (%)"); ax2.set_ylabel("estimate of the spread (K)")
ax2.legend(loc="lower right"); panel_label(ax2, "(b)", x=0.03, y=0.95)
ax2.set_ylim(1.0, 300.0)
plt.show()
''',
     "Breakdown of the estimators as more of the 40 synthetic readings are replaced by 500 K. (a) The mean "
     "moves with the first corrupted reading; the median stays near 350 K until half of the data are corrupted "
     "(dotted line), after which it is 500 K. (b) The standard deviation is inflated at once; the scaled MAD "
     "rises slowly, by a factor of four when 45 % of the readings are corrupted, and fails only at 50 % "
     "(beyond that it is zero, because more than half of the readings are equal)."),
]

FIGURES["04"] = [
    ("demo2", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.8, 3.6), gridspec_kw={"width_ratios": [1.0, 1.0]})
def show_matrix(ax, M, rows, cols, fmt):
    ax.imshow(M, cmap="RdBu_r", vmin=-4.5, vmax=4.5, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            ax.text(j, i, fmt(M[i, j]), ha="center", va="center", fontsize=10)
    ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols)
    ax.set_yticks(range(len(rows))); ax.set_yticklabels(rows); ax.minorticks_off()
    ax.tick_params(length=0)
symbols = [r"$\rho$", "$u$", "$D$", r"$\mu$", "$C_p$", "$k$", "$h$"]
show_matrix(ax1, D_conv, ["M", "L", "T", r"$\Theta$"], symbols, lambda v: f"{int(v):d}")
ax1.set_title(r"(a) dimensional matrix $\mathbf{D}$")
groups = np.vstack([alpha_Re, alpha_Pr, alpha_Nu])
show_matrix(ax2, groups, ["Re", "Pr", "Nu"], symbols, lambda v: f"{int(v):d}")
ax2.set_title(r"(b) exponents $\boldsymbol{\alpha}$ of three groups")
plt.show()
print("D @ alpha for Re, Pr, Nu:", (D_conv @ groups.T).T.tolist())
''',
     "(a) The dimensional matrix of convective heat transfer: one column for each variable, one row for each "
     "base dimension. (b) The exponent vectors of the Reynolds, Prandtl and Nusselt numbers. Each of these rows, "
     "multiplied by the matrix in (a), gives zero in every dimension."),
    ("demo3", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
short = ["Dittus–Boelter", "laminar entry", "Stanton", "corrupted fit"]
pos = np.arange(4); width = 0.2
for i, dim in enumerate(["M", "L", "T", r"$\Theta$"]):
    ax1.bar(pos + (i - 1.5) * width, [(D_conv @ a_vec)[i] for _, a_vec, _ in laws], width, label=dim)
ax1.axhline(0.0, color="k", lw=0.8)
ax1.set_xticks(pos); ax1.set_xticklabels(short, fontsize=9); ax1.tick_params(axis="x", which="minor", bottom=False, top=False)
ax1.set_ylabel(r"residual exponent, $\mathbf{D}\boldsymbol{\alpha}$"); ax1.legend(title="dimension", ncol=2, loc="lower left")
panel_label(ax1, "(a)")
scale = np.logspace(0, 3, 31)                      # length unit made `scale` times smaller (m -> mm at 1000)
for (name, a_vec, _), lbl, ls in zip(laws, short, ["-", "--", "-.", "-"]):
    ax2.semilogx(scale, scale ** (D_conv @ a_vec)[1], ls, label=lbl)
ax2.set_xlabel("number of new length units in one metre"); ax2.set_ylabel("numerical value of the product (relative)")
ax2.legend(loc="center left"); panel_label(ax2, "(b)")
plt.show()
''',
     "(a) The residual exponents of four candidate power laws. The three classical laws have no residual in any "
     "dimension; the corrupted fit has residuals in all four. (b) What this means: when the unit of length is "
     "changed from the metre to the millimetre, the three dimensionless products keep their value, and the "
     "corrupted product, whose residual exponent of length is 0.2, changes by a factor of $1000^{0.2} = 4.0$."),
]

FIGURES["05"] = [
    ("demo3", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
ax1.loglog(Re_b, h_b * D_b / k_b / Pr_b**0.4, "o", ms=4, label="bench tubes (synthetic)")
ax1.loglog(Re_ind, h_ind_true * D_ind / k_ind / Pr_ind**0.4, "*", ms=13, color="C3", label="industrial pipe")
Re_line = np.logspace(2.5, 7, 50)
ax1.loglog(Re_line, np.exp(w_pi[0]) * Re_line**w_pi[1], "k--", lw=1.0, label=f"fit: {np.exp(w_pi[0]):.3f} Re$^{{{w_pi[1]:.2f}}}$")
ax1.set_xlabel("Reynolds number Re"); ax1.set_ylabel(r"Nu / Pr$^{0.4}$")
ax1.legend(loc="lower right"); panel_label(ax1, "(a)")
models = ["true", "dimensionless\nmodel", "raw-variable\nmodel"]
values = [h_ind_true, h_ind_pi, h_ind_raw]
ax2.bar(models, values, color=["0.5", "C0", "C3"], width=0.55)
ax2.axhline(0.0, color="k", lw=0.8)
ax2.tick_params(axis="x", which="minor", bottom=False, top=False)
ax2.set_ylabel(r"$h$ of the industrial pipe (W m$^{-2}$ K$^{-1}$)")
panel_label(ax2, "(b)")
plt.show()
''',
     "Scale-up from bench tubes to an industrial pipe, with synthetic data generated from the Dittus–Boelter "
     "law. (a) In dimensionless variables the bench data fall on one line, and the industrial pipe lies on its "
     "extension. (b) The heat transfer coefficient predicted for the industrial pipe: the model in dimensionless "
     "groups returns the law that generated the data, and the linear model in the raw variables does not."),
    ("demo4", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
names_short = ["pipe flow", "stirred tank", "heat transfer", "tubular reactor"]
results = [foundations.buckingham_pi_nullspace(D_mat) for _, D_mat, _ in systems]
pos = np.arange(4); width = 0.27
ax1.bar(pos - width, [r["n_vars"] for r in results], width, label="variables $n$")
ax1.bar(pos, [r["rank"] for r in results], width, label=r"rank of $\mathbf{D}$")
ax1.bar(pos + width, [r["n_pi"] for r in results], width, label=r"groups $n_\Pi$")
ax1.set_xticks(pos); ax1.set_xticklabels(names_short, fontsize=9); ax1.tick_params(axis="x", which="minor", bottom=False, top=False)
ax1.set_ylabel("count"); ax1.set_ylim(0, 9.5); ax1.legend(ncol=3, fontsize=8.5, loc="upper left")
panel_label(ax1, "(a)", x=0.9, y=0.80)
for (name, D_mat, _), lbl, marker in zip(systems, names_short, "os^D"):
    s_vals = np.linalg.svd(D_mat, compute_uv=False)
    ax2.semilogy(np.arange(1, len(s_vals) + 1), s_vals, marker + "-", label=lbl)
ax2.set_xticks([1, 2, 3, 4]); ax2.tick_params(axis="x", which="minor", bottom=False, top=False)
ax2.set_ylim(0.1, 10.0)
ax2.set_xlabel("index of the singular value"); ax2.set_ylabel(r"singular value of $\mathbf{D}$")
ax2.legend(loc="lower left"); panel_label(ax2, "(b)", x=0.9)
plt.show()
''',
     "The Buckingham Π theorem for four unit operations. (a) The number of variables, the rank of the dimensional "
     "matrix and their difference, the number of dimensionless groups. (b) The singular values of each "
     "dimensional matrix: all are of order one, so the rank is unambiguous."),
]

FIGURES["06"] = [
    ("demo2", FAMILY_CODE + r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
Tr_fine = np.linspace(0.45, 1.0, 200)
f0_fine = 5.92714 - 6.09648 / Tr_fine - 1.28862 * np.log(Tr_fine) + 0.169347 * Tr_fine**6
f1_fine = 15.2518 - 15.6875 / Tr_fine - 13.4721 * np.log(Tr_fine) + 0.43577 * Tr_fine**6
ax1.plot(Tr_fine, f0_fine, label=r"$f^{(0)}(T_r)$")
ax1.plot(Tr_fine, f1_fine, "--", label=r"$f^{(1)}(T_r)$")
ax1.axvline(0.7, color="0.5", ls=":", lw=1.0)
ax1.set_xlabel(r"reduced temperature $T_r = T/T_c$"); ax1.set_ylabel("basis function")
ax1.legend(loc="lower right"); panel_label(ax1, "(a)")
for om, ls in [(0.0, "-"), (0.25, "--"), (0.5, "-.")]:
    ax2.plot(1.0 / Tr_fine, np.log10(foundations.pitzer_vapor_pressure_reduced(Tr_fine, om)), "k" + ls, lw=1.1, label=rf"$\omega$ = {om:g}")
for label, group, marker, color in families:
    d = [constants.MOLECULES_DB[s] for s in group]
    ax2.plot([x["Tc"] / x["Tb"] for x in d], [np.log10(0.101325 / x["Pc"]) for x in d], marker, color=color, label=label)
ax2.set_xlabel(r"$1/T_r$"); ax2.set_ylabel(r"$\log_{10} P_r^{\mathrm{sat}}$")
ax2.legend(fontsize=8.5, loc="lower left"); panel_label(ax2, "(b)", x=0.9)
plt.show()
''',
     "(a) The two functions of the Lee–Kesler correlation. Both vanish at the critical point; the dotted line "
     "marks $T_r = 0.7$, where the acentric factor is defined. (b) The reduced vapour pressure against $1/T_r$ "
     "for three acentric factors (lines), with the normal boiling points of the 16 species (symbols, at 1 atm). "
     "The points do not fall on one curve: the larger the acentric factor of a species, the further its point "
     "lies below the line for $\\omega = 0$."),
    ("demo4", FAMILY_CODE + r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
nC_alk = np.array([constants.MOLECULES_DB[m]["nC"] for m in alkanes])
p3 = np.array([constants.MOLECULES_DB[m]["Pc"] * foundations.pitzer_vapor_pressure_reduced(constants.MOLECULES_DB[m]["Tb"] / constants.MOLECULES_DB[m]["Tc"], constants.MOLECULES_DB[m]["omega"]) for m in alkanes])
p2 = np.array([constants.MOLECULES_DB[m]["Pc"] * foundations.pitzer_vapor_pressure_reduced(constants.MOLECULES_DB[m]["Tb"] / constants.MOLECULES_DB[m]["Tc"], 0.0) for m in alkanes])
ax1.semilogy(nC_alk, p3, "o-", label=r"three parameters ($T_c$, $P_c$, $\omega$)")
ax1.semilogy(nC_alk, p2, "s--", label=r"two parameters ($\omega = 0$)")
ax1.axhline(P_atm_MPa, color="k", lw=0.9, ls=":")
ax1.set_xlabel(r"carbon number of the $n$-alkane"); ax1.set_ylabel(r"predicted $P^{\mathrm{sat}}$ at $T_b$ (MPa)")
ax1.set_ylim(0.07, 0.4)
ax1.legend(loc="upper left", fontsize=9); panel_label(ax1, "(a)", x=0.9, y=0.12)
pos = 0
for label, group, marker, color in families:
    err = [100.0 * (constants.MOLECULES_DB[s]["Pc"] * foundations.pitzer_vapor_pressure_reduced(constants.MOLECULES_DB[s]["Tb"] / constants.MOLECULES_DB[s]["Tc"], constants.MOLECULES_DB[s]["omega"]) / P_atm_MPa - 1.0) for s in group]
    ax2.bar(np.arange(pos, pos + len(group)), err, color=color, label=label)
    pos += len(group)
ax2.axhline(0.0, color="k", lw=0.8)
ax2.set_xticks([]); ax2.set_xlabel("species, in the order of the database")
ax2.set_ylabel(r"error of predicted $P^{\mathrm{sat}}(T_b)$ (%)")
ax2.legend(loc="lower left"); panel_label(ax2, "(b)")
plt.show()
''',
     "The vapour pressure predicted at the normal boiling point, which should be 1 atm (dotted line). (a) With "
     "the acentric factor the prediction stays near 1 atm for all ten $n$-alkanes; without it the error grows "
     "with chain length. (b) The error of the three-parameter prediction for all 16 species. It is within 3 % "
     "for every one of them, the alcohols included: the acentric factor is itself defined from the vapour "
     "pressure at $T_r = 0.7$, and the normal boiling points lie at $T_r$ between 0.59 and 0.72."),
]

FIGURES["07"] = [
    ("demo1", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
feature_labels = [r"$P_c$ (Pa)", r"$T_c$ (K)", r"$\omega$"]
for j in range(3):
    ax1.plot([j, j], [np.min(np.abs(X_raw3[:, j])), np.max(np.abs(X_raw3[:, j]))], "-", lw=7, color="C0", solid_capstyle="butt")
    ax1.plot([j + 0.3, j + 0.3], [max(np.min(np.abs(X_std3[:, j])), 1e-3), np.max(np.abs(X_std3[:, j]))], "-", lw=7, color="C1", solid_capstyle="butt")
ax1.plot([], [], "-", lw=7, color="C0", label="raw SI values"); ax1.plot([], [], "-", lw=7, color="C1", label="standardized")
ax1.set_yscale("log"); ax1.set_xticks([0.15, 1.15, 2.15]); ax1.set_xticklabels(feature_labels)
ax1.tick_params(axis="x", which="minor", bottom=False, top=False); ax1.set_xlim(-0.5, 2.8)
ax1.set_ylabel("range of absolute values"); ax1.legend(loc="upper right"); panel_label(ax1, "(a)", x=0.03, y=0.12)
for label, X_mat, marker in [("raw SI values", X_raw3, "o-"), ("min–max scaled", X_mm3, "^-"), ("standardized", X_std3, "s-")]:
    ax2.semilogy([1, 2, 3], np.linalg.svd(X_mat, compute_uv=False), marker, label=label)
ax2.set_xticks([1, 2, 3]); ax2.tick_params(axis="x", which="minor", bottom=False, top=False)
ax2.set_xlabel("index of the singular value"); ax2.set_ylabel(r"singular value of $\mathbf{X}$")
ax2.legend(loc="center right"); panel_label(ax2, "(b)", x=0.9)
plt.show()
''',
     "Three features of the 16 species. (a) In SI units their magnitudes differ by eight orders; after "
     "standardization all three are of order one. (b) The singular values of the feature matrix: the ratio of "
     "the largest to the smallest, which is the condition number, falls from about $10^{7}$ to less than 10."),
    ("demo4", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
sf_fine = np.logspace(0, 8, 33)
cond_raw, rmse_raw, rmse_std = [], [], []
for sf in sf_fine:
    X_u = X_raw3.copy(); X_u[:, 0] = X_raw3[:, 0] * 1e-6 * sf
    X_d = np.column_stack([np.ones(len(names)), X_u])
    cond_raw.append(np.linalg.cond(X_u.T @ X_u))
    rmse_raw.append(np.sqrt(np.mean((Tb_vec - X_d @ linear_physics.ridge_regression(X_d, Tb_vec, lam=1.0)) ** 2)))
    X_s = np.column_stack([np.ones(len(names)), descriptors.StandardScaler().fit_transform(X_u)])
    rmse_std.append(np.sqrt(np.mean((Tb_vec - X_s @ linear_physics.ridge_regression(X_s, Tb_vec, lam=1.0)) ** 2)))
ax1.loglog(sf_fine, cond_raw)
ax1.set_xlabel("pressure unit: number of units in 1 MPa"); ax1.set_ylabel(r"$\kappa(\mathbf{X}^\top\mathbf{X})$, raw features")
panel_label(ax1, "(a)")
ax2.semilogx(sf_fine, rmse_raw, "o-", ms=3.5, label="ridge on raw features")
ax2.semilogx(sf_fine, rmse_std, "s-", ms=3.5, label="ridge on standardized features")
ax2.set_xlabel("pressure unit: number of units in 1 MPa"); ax2.set_ylabel(r"RMSE of the fitted $T_b$ (K)")
ax2.legend(loc="center right"); panel_label(ax2, "(b)")
plt.show()
''',
     "The same data with the critical pressure written in different units, from MPa (1) through bar, kPa and Pa "
     "to hundredths of a pascal ($10^8$). (a) The condition number of the raw Gram matrix depends on the unit. "
     "(b) The ridge fit with $\\lambda = 1$. On raw features its error changes slightly with the unit of "
     "pressure and is larger than on standardized features, mainly because the penalty acts hardest on the "
     "weight of the feature with the smallest numbers, the acentric factor; the fit on standardized features "
     "is the same in every unit."),
]

FIGURES["08"] = [
    ("demo3", r'''
fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.9), sharey=True)
mw_line = np.linspace(10.0, 150.0, 100)
for ax, sp, title, tag in [(axes[0], sp_interp, "hold out C5 and C6 (interpolation)", "(a)"),
                           (axes[1], sp_extrap, "hold out C9 and C10 (extrapolation)", "(b)")]:
    tr, te = sp["train_idx"], sp["test_idx"]
    w_l = linear_physics.ridge_regression(np.column_stack([np.ones(len(tr)), mw_alk[tr]]), tb_alk[tr], lam=0.0)
    w_p = linear_physics.ridge_regression(np.column_stack([np.ones(len(tr)), mw_alk[tr] ** (2.0 / 3.0)]), tb_alk[tr], lam=0.0)
    ax.plot(mw_alk[tr], tb_alk[tr], "o", color="C0", label="training")
    ax.plot(mw_alk[te], tb_alk[te], "*", ms=11, color="C3", label="held out")
    ax.plot(mw_line, w_l[0] + w_l[1] * mw_line, "--", color="0.4", label=r"linear in $M_w$")
    ax.plot(mw_line, w_p[0] + w_p[1] * mw_line ** (2.0 / 3.0), "-", color="k", lw=1.1, label=r"linear in $M_w^{2/3}$")
    ax.set_xlabel(r"molecular weight $M_w$ (g/mol)"); ax.set_title(title, fontsize=10); panel_label(ax, tag)
axes[0].set_ylabel(r"normal boiling point $T_b$ (K)"); axes[1].legend(loc="lower right")
plt.show()
''',
     "Two ways of holding out two of the ten $n$-alkanes. (a) Holding out the middle of the series tests "
     "interpolation, and both models pass. (b) Holding out the heaviest two tests extrapolation: the straight "
     "line in $M_w$ overshoots, and the model with the right curvature stays close."),
    ("demo4", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
tr_t, te_t = sp_time["train_idx"], sp_time["test_idx"]
ax1.plot(t_hr[tr_t], y_conv[tr_t], "o", ms=3, color="C0", label="past (training)")
ax1.plot(t_hr[te_t], y_conv[te_t], "o", ms=3, color="C3", label="future (held out)")
degs = np.arange(1, 8); rmse_rand, rmse_time = [], []
for deg in degs:
    V_t = linear_physics.polynomial_vandermonde((t_hr - 5.0) / 5.0, degree=int(deg))
    w_time = linear_physics.ridge_regression(V_t[tr_t], y_conv[tr_t], lam=0.0)
    w_rand = linear_physics.ridge_regression(V_t[rand_tr], y_conv[rand_tr], lam=0.0)
    rmse_time.append(np.sqrt(np.mean((y_conv[te_t] - V_t[te_t] @ w_time) ** 2)))
    rmse_rand.append(np.sqrt(np.mean((y_conv[rand_te] - V_t[rand_te] @ w_rand) ** 2)))
    if deg in (1, 3, 5):
        ax1.plot(t_hr, V_t @ w_time, lw=1.1, label=f"degree {deg}, fitted to the past")
ax1.axvline(8.0, color="0.5", ls=":", lw=1.0); ax1.set_ylim(0.2, 0.95)
ax1.set_xlabel("time on stream (h)"); ax1.set_ylabel("conversion"); ax1.legend(fontsize=8.5, loc="upper right")
panel_label(ax1, "(a)", x=0.03, y=0.12)
ax2.semilogy(degs, rmse_rand, "o-", label="random split")
ax2.semilogy(degs, rmse_time, "s-", label="time-block split (future)")
ax2.set_xlabel("polynomial degree"); ax2.set_ylabel("RMSE on the held-out points")
ax2.legend(loc="center right"); panel_label(ax2, "(b)")
plt.show()
''',
     "A synthetic conversion record of a deactivating catalyst. (a) Polynomials fitted to the first eight hours "
     "and continued into the last two. (b) The error on held-out points: with a random split it falls steadily "
     "with the degree, because every held-out point has neighbours in the training set; with the last two hours "
     "held out, it is larger at every degree and grows beyond degree 2."),
]

DRAW_GRAPH_CODE = r'''
def draw_graph(ax, A, xy, x0=0.0, label=None):
    """Draw a molecular graph with nodes at xy (shifted by x0); the colour shows the degree."""
    xy = np.asarray(xy, dtype=float) + np.array([x0, 0.0])
    deg = np.sum(A, axis=1).astype(int)
    for i in range(len(A)):
        for j in range(i + 1, len(A)):
            if A[i, j] > 0:
                ax.plot(xy[[i, j], 0], xy[[i, j], 1], "-", color="0.3", lw=1.5, zorder=1)
    colors = {0: "0.8", 1: "C0", 2: "C2", 3: "C1", 4: "C3"}
    ax.scatter(xy[:, 0], xy[:, 1], s=230, c=[colors[d] for d in deg], edgecolors="k", zorder=2)
    for i, (x, y) in enumerate(xy):
        ax.text(x, y, str(i), ha="center", va="center", fontsize=9, color="w", zorder=3)
    if label:
        ax.text(np.mean(xy[:, 0]), np.min(xy[:, 1]) - 0.55, label, ha="center", va="top", fontsize=9.5)
'''

FIGURES["09"] = [
    ("demo2", DRAW_GRAPH_CODE + r'''
fig, axes = plt.subplots(2, 2, figsize=(9.2, 7.4))
ax = axes[0, 0]
draw_graph(ax, A_npent, [(0, 0), (1, 0.5), (2, 0), (3, 0.5), (4, 0)], 0.0, "n-pentane")
draw_graph(ax, A_isopent, [(0, 0), (1, 0.5), (2, 0), (3, 0.5), (1, 1.6)], 5.6, "isopentane")
draw_graph(ax, A_neopent, [(1, 0.55), (0, 0.55), (2, 0.55), (1, 1.6), (1, -0.5)], 10.4, "neopentane")
for d, c, x in [(1, "C0", 0.0), (2, "C2", 3.3), (3, "C1", 6.6), (4, "C3", 9.9)]:
    ax.scatter([x], [3.1], s=110, c=c, edgecolors="k"); ax.text(x + 0.35, 3.1, f"degree {d}", va="center", fontsize=9)
ax.set_xlim(-1.0, 13.6); ax.set_ylim(-2.2, 3.8); ax.set_xticks([]); ax.set_yticks([]); ax.set_title("(a) heavy-atom graphs", fontsize=10.5)
for ax, (name, A_mat, tb_val), tag in zip([axes[0, 1], axes[1, 0], axes[1, 1]], isomers_c5, ["(b)", "(c)", "(d)"]):
    D_mat = descriptors.shortest_path_distances(A_mat)
    im = ax.imshow(D_mat, cmap="YlGnBu", vmin=0, vmax=4)
    for i in range(5):
        for j in range(5):
            ax.text(j, i, f"{int(D_mat[i, j])}", ha="center", va="center", color="w" if D_mat[i, j] >= 3 else "k")
    ax.set_xticks(range(5)); ax.set_yticks(range(5)); ax.minorticks_off(); ax.tick_params(length=0)
    ax.set_title(f"{tag} {name}: distances, sum/2 = {int(np.sum(D_mat) / 2)}", fontsize=10.5)
plt.show()
''',
     "The three isomers of pentane. (a) Their graphs: one node for each carbon atom, numbered as in the "
     "adjacency matrices, coloured by the number of carbon neighbours. (b)–(d) The matrices of shortest-path "
     "distances, in bonds. The more compact the molecule, the smaller the distances: their half-sum falls from "
     "20 to 18 to 16."),
    ("demo4", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
N_all = np.arange(3, 13)
mean_p, mean_s, diam_p, diam_s = [], [], [], []
for n_v in N_all:
    D_p = descriptors.shortest_path_distances(descriptors.path_graph_adjacency(int(n_v)))
    D_s = descriptors.shortest_path_distances(descriptors.star_graph_adjacency(int(n_v)))
    mean_p.append(np.sum(D_p) / (n_v * (n_v - 1))); mean_s.append(np.sum(D_s) / (n_v * (n_v - 1)))
    diam_p.append(np.max(D_p)); diam_s.append(np.max(D_s))
N_line = np.linspace(3, 12, 50)
ax1.plot(N_all, mean_p, "o", label="chain $P_N$"); ax1.plot(N_line, (N_line + 1) / 3, "-", color="C0", lw=1.0, label="$(N+1)/3$")
ax1.plot(N_all, mean_s, "s", color="C3", label="star $S_N$"); ax1.plot(N_line, 2 - 2 / N_line, "-", color="C3", lw=1.0, label="$2 - 2/N$")
ax1.set_xlabel("number of atoms $N$"); ax1.set_ylabel("mean distance between two atoms (bonds)")
ax1.legend(loc="center right", fontsize=9); panel_label(ax1, "(a)")
ax2.plot(N_all, diam_p, "o-", label="chain $P_N$"); ax2.plot(N_all, diam_s, "s-", color="C3", label="star $S_N$")
ax2.set_xlabel("number of atoms $N$"); ax2.set_ylabel("diameter of the graph (bonds)")
ax2.legend(loc="center right"); panel_label(ax2, "(b)")
plt.show()
''',
     "A chain and a star of $N$ atoms, the two extremes of branching. (a) The mean distance between two atoms "
     "grows in proportion to $N$ in a chain and stays below 2 in a star; the lines are the exact formulas. "
     "(b) The diameter, the largest distance in the graph: $N - 1$ for the chain and 2 for the star."),
]

FIGURES["10"] = [
    ("demo2", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
N_all = np.arange(3, 13); N_line = np.linspace(3, 12, 100)
dP = [descriptors.graph_topological_descriptors(descriptors.path_graph_adjacency(int(n))) for n in N_all]
dS = [descriptors.graph_topological_descriptors(descriptors.star_graph_adjacency(int(n))) for n in N_all]
ax1.semilogy(N_all, [d["wiener_index"] for d in dP], "o", label="chain $P_N$")
ax1.semilogy(N_line, N_line * (N_line**2 - 1) / 6, "-", color="C0", lw=1.0, label="$N(N^2-1)/6$")
ax1.semilogy(N_all, [d["wiener_index"] for d in dS], "s", color="C3", label="star $S_N$")
ax1.semilogy(N_line, (N_line - 1) ** 2, "-", color="C3", lw=1.0, label="$(N-1)^2$")
ax1.set_xlabel("number of atoms $N$"); ax1.set_ylabel("Wiener index $W$")
ax1.legend(loc="lower right", fontsize=9); panel_label(ax1, "(a)")
ax2.plot(N_all, [d["fiedler_value"] for d in dP], "o", label="chain $P_N$")
ax2.plot(N_line, 4 * np.sin(np.pi / (2 * N_line)) ** 2, "-", color="C0", lw=1.0, label=r"$4\sin^2(\pi/2N)$")
ax2.plot(N_all, [d["fiedler_value"] for d in dS], "s", color="C3", label="star $S_N$")
ax2.axhline(1.0, color="C3", lw=1.0)
ax2.set_xlabel("number of atoms $N$"); ax2.set_ylabel(r"algebraic connectivity $\lambda_2$")
ax2.set_ylim(0.0, 1.25); ax2.legend(loc="center right", fontsize=9); panel_label(ax2, "(b)", x=0.9)
plt.show()
''',
     "Two invariants computed by the library (symbols) against their exact formulas (lines). (a) The Wiener "
     "index grows as $N^3$ for a chain and as $N^2$ for a star. (b) The second eigenvalue of the Laplacian: a "
     "long chain is easy to cut in two and its value tends to zero, while for a star it is 1 for every $N$."),
    ("demo4", r'''
import re
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
tb_hex = np.array([float(re.search(r"Tb=([\d.]+)K", label).group(1)) for label, _ in hexane_isomers])
desc_hex = [descriptors.graph_topological_descriptors(A_hex) for _, A_hex in hexane_isomers]
short_hex = ["n-hexane", "3-methylpentane", "2-methylpentane", "2,3-dimethylbutane", "2,2-dimethylbutane"]
for ax, key, xlabel, tag in [(ax1, "wiener_index", "Wiener index $W$", "(a)"), (ax2, "randic_index", r"Randić index $\chi$", "(b)")]:
    for k, (d, tb, name) in enumerate(zip(desc_hex, tb_hex, short_hex)):
        ax.plot(d[key], tb, "o^sDv"[k], color=f"C{k}", ms=7, label=name)
    ax.set_xlabel(xlabel); panel_label(ax, tag)
ax1.set_ylabel(r"normal boiling point $T_b$ (K)"); ax2.legend(loc="lower right", fontsize=8.5)
plt.show()
''',
     "The five isomers of hexane: the same atoms and the same molecular weight, with boiling points 19 K apart. "
     "(a) The Wiener index gives each isomer a different value and orders four of the five as their boiling "
     "points; 3-methylpentane and 2-methylpentane are in the opposite order. (b) The Randić index also "
     "separates the five, and for these isomers it increases with the boiling point without exception."),
]

FIGURES["11"] = [
    ("demo1", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
lims = [220.0, 410.0]
ax1.plot(lims, lims, "k-", lw=0.9)
ax1.plot(Tb_vec, pred_mw, "s", mfc="none", color="C3", label=f"size only, RMSE {rmse_mw:.1f} K")
ax1.plot(Tb_vec, pred_qspr, "o", color="C0", label=f"size and branching, RMSE {rmse_qspr:.1f} K")
ax1.set_xlabel(r"measured $T_b$ (K)"); ax1.set_ylabel(r"fitted $T_b$ (K)"); ax1.set_xlim(lims); ax1.set_ylim(lims)
ax1.legend(loc="lower right", fontsize=9); panel_label(ax1, "(a)")
pos = np.arange(len(qspr_species)); width = 0.38
ax2.bar(pos - width / 2, pred_mw - Tb_vec, width, color="C3", label="size only")
ax2.bar(pos + width / 2, pred_qspr - Tb_vec, width, color="C0", label="size and branching")
ax2.axhline(0.0, color="k", lw=0.8)
ax2.set_xticks(pos); ax2.set_xticklabels([m for m, _ in qspr_species], rotation=40, ha="right", fontsize=8.5)
ax2.tick_params(axis="x", which="minor", bottom=False, top=False)
ax2.set_ylabel(r"fitted minus measured $T_b$ (K)"); ax2.legend(loc="upper left", fontsize=9); panel_label(ax2, "(b)", x=0.9)
plt.show()
''',
     "Least-squares fits of the boiling points of eight alkanes. (a) Fitted against measured values for a model "
     "with the carbon number alone and for a model that adds the Randić index per carbon atom. (b) The "
     "residuals. With size alone, an isomer pair such as $n$-pentane and neopentane gets one fitted value, so "
     "the two residuals have opposite signs; the branching descriptor removes most of that error."),
    ("demo4", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
lims = [220.0, 410.0]
ax1.plot(lims, lims, "k-", lw=0.9)
ax1.plot(Tb_vec, pred_qspr, "o", color="C0", label="eight alkanes used in the fit")
tb_new = np.array([tb for _, _, tb, _ in unseen_isomers])
pred_new = np.array([np.array([1.0, nc ** (2.0 / 3.0), descriptors.graph_topological_descriptors(A)["randic_index"] / nc]) @ w_qspr
                     for _, nc, _, A in unseen_isomers])
ax1.plot(tb_new, pred_new, "*", ms=11, color="C3", label="four isomers not used in the fit")
ax1.set_xlabel(r"measured $T_b$ (K)"); ax1.set_ylabel(r"predicted $T_b$ (K)"); ax1.set_xlim(lims); ax1.set_ylim(lims)
ax1.legend(loc="lower right", fontsize=9); panel_label(ax1, "(a)")
g_fine = np.linspace(0.3, 1.2, 91); rmse_fine = []
for g_val in g_fine:
    X_g = np.column_stack([np.ones(len(qspr_species)), nC_vec ** g_val, chi_vec / nC_vec])
    rmse_fine.append(np.sqrt(np.mean((Tb_vec - X_g @ linear_physics.ridge_regression(X_g, Tb_vec, lam=0.0)) ** 2)))
ax2.plot(g_fine, rmse_fine); ax2.axvline(2.0 / 3.0, color="0.5", ls=":", lw=1.0)
ax2.set_xlabel(r"exponent $\gamma$ of the size feature $N_\mathrm{C}^{\gamma}$"); ax2.set_ylabel("RMSE of the fit (K)")
panel_label(ax2, "(b)", x=0.9)
print(f"smallest RMSE {min(rmse_fine):.2f} K at gamma = {g_fine[int(np.argmin(rmse_fine))]:.2f}; at gamma = 2/3: {np.interp(2/3, g_fine, rmse_fine):.2f} K")
plt.show()
''',
     "(a) The fitted model applied to four branched isomers that were not used in the fit (stars), with the "
     "eight alkanes of the fit (circles). (b) The error of the fit against the exponent of the size feature; "
     "the dotted line marks $\\gamma = 2/3$, used in the lecture. The smallest error is near $\\gamma = 0.5$."),
]

FIGURES["12"] = [
    ("demo1", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
deg_all = np.arange(1, 11)
ax1.semilogy(deg_all, [np.linalg.cond(linear_physics.polynomial_vandermonde(T_pts, int(d))) for d in deg_all], "o-", label="powers of $T$ in kelvin")
ax1.semilogy(deg_all, [np.linalg.cond(linear_physics.polynomial_vandermonde(u_pts, int(d))) for d in deg_all], "s-", label=r"powers of $u \in [-1, 1]$")
ax1.axhline(1.0 / np.finfo(float).eps, color="0.5", ls=":", lw=1.0)
ax1.set_xlabel("polynomial degree $p$"); ax1.set_ylabel(r"condition number of $\mathbf{\Phi}_p$")
ax1.legend(loc="center right"); panel_label(ax1, "(a)")
u_line = np.linspace(-1.0, 1.0, 200)
for k in range(1, 7):
    ax2.plot(u_line, u_line**k, label=f"$u^{k}$")
ax2.set_xlabel("$u$"); ax2.set_ylabel("monomial $u^k$"); ax2.legend(ncol=2, fontsize=9, loc="lower right")
panel_label(ax2, "(b)", x=0.45)
plt.show()
''',
     "(a) The condition number of the Vandermonde matrix on twelve temperatures between 300 and 600 K. With "
     "powers of the temperature in kelvin it passes $1/\\epsilon_{\\mathrm{mach}}$ (dotted line) at a low "
     "degree; with the centred variable $u$ it grows far more slowly. (b) Why it still grows: on $[-1, 1]$ the "
     "even powers resemble one another, and so do the odd powers, so the columns become nearly parallel."),
    ("demo4", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
ax1.plot(T_train, Cp_obs, "ko", ms=5, label="synthetic data")
ax1.plot(T_fine, Cp_true_fine, "-", color="0.6", lw=3, label="curve behind the data")
ax1.plot(T_fine, V_te2 @ w_p2, "-", color="C0", label="degree 2")
ax1.plot(T_fine, V_te9 @ w_p9_ols, "-", color="C3", lw=1.1, label="degree 9")
ax1.plot(T_fine, V_te9 @ w_p9_ridge, "--", color="C2", label=r"degree 9, ridge $\lambda = 0.05$")
ax1.set_xlabel("temperature $T$ (K)"); ax1.set_ylabel(r"$C_p$ (J mol$^{-1}$ K$^{-1}$)")
ax1.set_ylim(33.0, 64.0); ax1.legend(loc="lower right", fontsize=8.5); panel_label(ax1, "(a)")
deg_all = np.arange(0, 10); tr_all, te_all = [], []
for deg in deg_all:
    V_tr = linear_physics.polynomial_vandermonde(u_train, int(deg)); V_te = linear_physics.polynomial_vandermonde(u_fine, int(deg))
    w_d = linear_physics.ridge_regression(V_tr, Cp_obs, lam=0.0)
    tr_all.append(max(np.sqrt(np.mean((Cp_obs - V_tr @ w_d) ** 2)), 1e-6)); te_all.append(np.sqrt(np.mean((Cp_true_fine - V_te @ w_d) ** 2)))
ax2.semilogy(deg_all, tr_all, "o-", label="at the ten data points")
ax2.semilogy(deg_all, te_all, "s-", label="against the curve behind the data")
ax2.set_xlabel("polynomial degree $p$"); ax2.set_ylabel(r"RMSE (J mol$^{-1}$ K$^{-1}$)")
ax2.set_ylim(1e-3, 30.0); ax2.legend(loc="lower left", fontsize=9); panel_label(ax2, "(b)", x=0.9)
plt.show()
''',
     "Polynomial fits to ten noisy synthetic heat-capacity points. (a) The quadratic follows the curve behind "
     "the data; the polynomial of degree 9 passes through every point and oscillates between them, most near "
     "the ends; a small ridge penalty removes most of the oscillation. (b) The error at the data points falls "
     "with the degree and reaches zero at degree 9 (drawn at the lower edge), while the error against the curve "
     "behind the data is smallest at a low degree and then rises."),
]

FIGURES["13"] = [
    ("demo3", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
sets = [("A: $n_{\\mathrm{C}}$, $M_w$, $\\chi$", X_setA), ("B: $n_{\\mathrm{C}}^{2/3}$, $\\chi$", X_setB), ("C: $n_{\\mathrm{C}}^{2/3}$, $\\chi/n_{\\mathrm{C}}$", X_setC)]
ax1.bar([s[0] for s in sets], [np.max(linear_physics.variance_inflation_factors(X_f)) for _, X_f in sets], color=["C3", "C1", "C0"], width=0.55)
ax1.axhline(10.0, color="k", ls=":", lw=1.0)
ax1.set_yscale("log"); ax1.set_ylabel("largest variance inflation factor")
ax1.tick_params(axis="x", which="minor", bottom=False, top=False, labelsize=9); panel_label(ax1, "(a)", x=0.9)
rng_fig = np.random.default_rng(13)
for (label, X_f), color, marker in zip(sets[1:], ["C1", "C0"], ["s", "o"]):
    X_d = np.column_stack([np.ones(len(hc_names)), descriptors.StandardScaler().fit_transform(X_f)])
    w_s = np.array([linear_physics.ridge_regression(X_d, Tb_hc + rng_fig.normal(0.0, 1.0, size=len(hc_names)), lam=1e-10) for _ in range(200)])
    ax2.plot(w_s[:, 1] - np.mean(w_s[:, 1]), w_s[:, 2] - np.mean(w_s[:, 2]), marker, ms=3, color=color, alpha=0.6, label="set " + label)
ax2.set_xlabel("weight of the first feature, minus its mean (K)"); ax2.set_ylabel("weight of the second feature, minus its mean (K)")
ax2.legend(loc="upper right", fontsize=9); panel_label(ax2, "(b)", x=0.03, y=0.12)
plt.show()
''',
     "Three choices of features for the boiling points of the hydrocarbons. (a) The largest variance inflation "
     "factor of each set; the dotted line is the usual warning level of 10. (b) Least-squares weights of the "
     "standardized features in 200 repetitions with synthetic noise of 1 K added to the boiling points. "
     "With collinear features (set B) the two weights scatter widely along a line, because an increase in one "
     "can be traded for a decrease in the other; with the normalized features (set C) they are well determined."),
    ("demo4", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
rho_pts = np.array([0.0, 0.50, 0.80, 0.90, 0.95, 0.99, 0.999]); rho_line = 1.0 - np.logspace(-3.2, 0, 200)
vif_pts, s_pts = [], []
for rho in rho_pts:
    X_pair = np.column_stack([z1, rho * z1 + np.sqrt(1.0 - rho**2) * u_o])
    vif_pts.append(linear_physics.variance_inflation_factors(X_pair)[0])
    s_pts.append(np.linalg.svd(X_pair, compute_uv=False) / np.sqrt(len(t_grid)))
s_pts = np.array(s_pts)
ax1.loglog(1.0 - rho_line, 1.0 / (1.0 - rho_line**2), "-", color="0.4", lw=1.1, label=r"$1/(1-\rho^2)$")
ax1.loglog(1.0 - rho_pts[1:], vif_pts[1:], "o", label="library")
ax1.set_xlabel(r"$1 - \rho$"); ax1.set_ylabel("variance inflation factor"); ax1.legend(loc="upper right"); panel_label(ax1, "(a)", x=0.03, y=0.12)
ax2.semilogx(1.0 - rho_line, np.sqrt(1.0 + rho_line), "-", color="C0", lw=1.1, label=r"$\sqrt{1+\rho}$")
ax2.semilogx(1.0 - rho_line, np.sqrt(1.0 - rho_line), "-", color="C3", lw=1.1, label=r"$\sqrt{1-\rho}$")
ax2.semilogx(1.0 - rho_pts[1:], s_pts[1:, 0], "o", color="C0"); ax2.semilogx(1.0 - rho_pts[1:], s_pts[1:, 1], "s", color="C3")
ax2.set_xlabel(r"$1 - \rho$"); ax2.set_ylabel(r"singular values of $\mathbf{X}/\sqrt{N}$"); ax2.legend(loc="center right"); panel_label(ax2, "(b)")
plt.show()
''',
     "Two standardized features with correlation coefficient $\\rho$, plotted against $1 - \\rho$ so that the "
     "approach to perfect correlation is at the left. (a) The variance inflation factor from the library "
     "(symbols) and the formula $1/(1-\\rho^2)$. (b) The two singular values of the feature matrix: one tends "
     "to $\\sqrt{2}$ and the other to zero, and the small one is what amplifies noise in the weights."),
]

FIGURES["14"] = [
    ("demo2", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
lam_line = np.logspace(-4, 4, 200)
for k, s_k in enumerate(s_vals, start=1):
    ax1.semilogx(lam_line, s_k**2 / (s_k**2 + lam_line), label=rf"$\sigma_{k}$ = {s_k:.3g}")
ax1.set_xlabel(r"penalty $\lambda$"); ax1.set_ylabel(r"filter factor $f_k = \sigma_k^2/(\sigma_k^2+\lambda)$")
ax1.legend(loc="lower left", fontsize=8.5); panel_label(ax1, "(a)", x=0.9)
df_line = [linear_physics.ridge_gcv_score(X_des, y_celsius, lam=float(lv))["df_eff"] for lv in lam_line]
ax2.semilogx(lam_line, df_line, label="trace of the hat matrix")
ax2.semilogx(lam_line[::10], [1.0 + np.sum(s_vals**2 / (s_vals**2 + lv)) for lv in lam_line[::10]], "o", ms=4, mfc="none", label=r"$1 + \sum_k f_k$")
ax2.set_xlabel(r"penalty $\lambda$"); ax2.set_ylabel("effective degrees of freedom")
ax2.legend(loc="upper right"); panel_label(ax2, "(b)", x=0.03, y=0.12)
plt.show()
''',
     "Ridge regression seen through the singular values of the centred feature matrix. (a) Each direction is "
     "multiplied by a filter factor that falls from 1 to 0 as the penalty passes $\\sigma_k^2$; the directions "
     "with small singular values are switched off first. (b) The effective number of parameters, computed as "
     "the trace of the hat matrix and as one (for the intercept, which is not penalized) plus the sum of the "
     "filter factors."),
    ("demo4", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
W_path = np.array([r["w"] for r in gcv_records])
for j in range(1, W_path.shape[1]):
    ax1.semilogx(lams, W_path[:, j], label=f"$w_{j}$")
    ax1.plot(lams[0] * 0.75 ** j, w_true[j], "<", color=f"C{j - 1}", ms=6, clip_on=False)
ax1.axvline(best_lam, color="0.5", ls=":", lw=1.0)
ax1.set_xlim(lams[0] * 0.15, lams[-1] * 1.5)
ax1.set_xlabel(r"penalty $\lambda$"); ax1.set_ylabel("slope weights"); ax1.legend(ncol=2, fontsize=9, loc="upper right")
panel_label(ax1, "(a)", x=0.03, y=0.12)
ax2.loglog(lams, gcv_scores, "o-", ms=3.5)
ax2.plot(best_lam, gcv_scores[best_idx], "*", ms=13, color="C3", label=rf"minimum at $\lambda$ = {best_lam:.2g}")
ax2.set_xlabel(r"penalty $\lambda$"); ax2.set_ylabel("GCV score (K$^2$)"); ax2.legend(loc="upper left"); panel_label(ax2, "(b)", x=0.9, y=0.12)
plt.show()
''',
     "The ridge path for the synthetic data of this lecture. (a) The slope weights against the penalty; the "
     "triangles at the left edge mark the weights used to generate the data, and the dotted line the penalty "
     "chosen by generalized cross-validation. (b) The GCV score, which needs one fit per value of the penalty "
     "and no held-out data."),
]

FIGURES["15"] = [
    ("demo1", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
z_line = np.linspace(-0.6, 0.6, 241)
ax1.plot(z_line, z_line, ":", color="0.5", label="no penalty")
ax1.plot(z_line, linear_physics.soft_threshold(z_line, gamma), "-", color="C0", label=rf"soft threshold, $\gamma$ = {gamma}")
ax1.plot(z_line, z_line / (1.0 + 1.0), "--", color="C2", label="ridge shrinkage by a factor of 2")
ax1.plot(z_grid, s_grid, "o", color="C0", ms=4.5)
ax1.axvspan(-gamma, gamma, color="0.9", zorder=0)
ax1.set_xlabel("least-squares coefficient $z$"); ax1.set_ylabel("penalized coefficient")
ax1.legend(loc="lower right", fontsize=9); panel_label(ax1, "(a)")
pos = np.arange(5); width = 0.38
ax2.bar(pos - width / 2, y_orth5 / np.sqrt(5.0), width, color="0.6", label="least squares")
ax2.bar(pos + width / 2, w_lasso_orth, width, color="C0", label=r"lasso, $\alpha$ = 0.10")
ax2.axhline(0.0, color="k", lw=0.8)
ax2.set_xticks(pos); ax2.set_xticklabels([f"$w_{j}$" for j in range(5)]); ax2.tick_params(axis="x", which="minor", bottom=False, top=False)
ax2.set_ylabel("weight"); ax2.legend(loc="upper right"); panel_label(ax2, "(b)", x=0.45)
plt.show()
''',
     "(a) The soft-threshold function. Coefficients inside the shaded band are set exactly to zero and the "
     "others are moved towards zero by $\\gamma$; ridge regression, for comparison, scales every coefficient "
     "and sets none to zero. The symbols are the values of the table above. (b) Lasso on an orthogonal design, "
     "where it reduces to the soft threshold. The first weight is the intercept, which is not penalized; the "
     "next two are reduced by 0.10 and the two small ones are removed."),
    ("demo4", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
alpha_line = np.logspace(-1, 2, 31)
W_l = np.array([linear_physics.lasso_coordinate_descent(X_des8, Tb_16, alpha=float(a), max_iter=2000, tol=1e-10) for a in alpha_line])
true_labels = [r"$N^{2/3}$", r"$n_\mathrm{O}$", r"$\chi/N$"]
for j in range(1, 4):
    ax1.semilogx(alpha_line, W_l[:, j], "-", label=true_labels[j - 1])
for j in range(4, 9):
    ax1.semilogx(alpha_line, W_l[:, j], "--", color="0.55", lw=1.0, label="five noise features" if j == 4 else None)
ax1.axvline(3.5, color="0.5", ls=":", lw=1.0)
ax1.set_xlabel(r"penalty $\alpha$ (K)"); ax1.set_ylabel("weight of the standardized feature (K)")
ax1.legend(loc="upper right", fontsize=9); panel_label(ax1, "(a)", x=0.03, y=0.45)
ax2.semilogx(alpha_line, np.sum(W_l[:, 1:4] != 0.0, axis=1), "o-", ms=3.5, label="descriptors kept (of 3)")
ax2.semilogx(alpha_line, np.sum(W_l[:, 4:] != 0.0, axis=1), "s--", ms=3.5, color="0.45", label="noise features kept (of 5)")
ax2.set_xlabel(r"penalty $\alpha$ (K)"); ax2.set_ylabel("number of non-zero weights"); ax2.set_ylim(-0.3, 5.9)
ax3 = ax2.twinx(); ax3.semilogx(alpha_line, np.sqrt(np.mean((Tb_16[None, :] - W_l @ X_des8.T) ** 2, axis=1)), "-", color="C3", lw=1.2)
ax3.set_ylabel("RMSE of the fit (K)", color="C3"); ax3.tick_params(axis="y", colors="C3")
ax2.legend(loc="upper center", fontsize=9); panel_label(ax2, "(b)", x=0.03, y=0.12)
plt.show()
''',
     "The lasso path for the boiling points of the 16 species, with three descriptors and five columns of "
     "random numbers as candidate features. (a) The weights against the penalty; the dotted line is the "
     "penalty used in Demonstration 3. (b) The number of descriptors and of noise features with non-zero "
     "weights (left axis), and the error of the fit (right axis, red)."),
]

FIGURES["16"] = [
    ("demo2", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
z_line = np.linspace(-8.0, 8.0, 200); sig = linear_physics.sigmoid(z_line)
ax1.plot(z_line, sig, label=r"$\sigma(z)$"); ax1.plot(z_line, sig * (1.0 - sig), "--", label=r"$\sigma'(z) = \sigma(1-\sigma)$")
ax1.axhline(0.5, color="0.6", ls=":", lw=1.0); ax1.axvline(0.0, color="0.6", ls=":", lw=1.0)
ax1.set_xlabel("$z = \\mathbf{w}^\\top\\mathbf{x}$"); ax1.set_ylabel("probability"); ax1.legend(loc="center right"); panel_label(ax1, "(a)")
w_tr = np.zeros(3); steps, grads = [], []
for _ in range(25):
    p_tr = np.asarray(linear_physics.sigmoid(X_phase @ w_tr), dtype=float)
    g_tr = X_phase.T @ (p_tr - y_liquid) + reg_it @ w_tr
    H_tr = (X_phase.T * np.maximum(p_tr * (1.0 - p_tr), 1e-8)) @ X_phase + reg_it
    step_tr = np.linalg.solve(H_tr, g_tr); w_tr -= step_tr
    steps.append(np.max(np.abs(step_tr))); grads.append(np.max(np.abs(g_tr)))
    if steps[-1] < 1e-10:
        break
ax2.semilogy(np.arange(1, len(steps) + 1), steps, "o-", label="largest change of a weight")
ax2.semilogy(np.arange(1, len(grads) + 1), grads, "s--", label="largest component of the gradient")
ax2.set_xlabel("Newton iteration"); ax2.set_ylabel("magnitude"); ax2.legend(loc="lower left", fontsize=9); panel_label(ax2, "(b)", x=0.9)
plt.show()
''',
     "(a) The logistic function and its derivative, which is largest, 1/4, at the decision boundary $z = 0$. "
     "(b) Newton's method for the phase classifier of the 16 species: the size of the step and of the gradient "
     "at each iteration. The steps stay large while the weights grow, and the convergence becomes quadratic "
     "from the eighth iteration."),
    ("demo4", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 4.0))
p_liq = np.asarray(linear_physics.sigmoid(X_phase @ clf["w"]), dtype=float)
Tb_all = np.array([constants.MOLECULES_DB[m]["Tb"] for m in names])
is_alc = np.array([constants.MOLECULES_DB[m]["nO"] for m in names]) > 0
ax1.plot(Tb_all[~is_alc], p_liq[~is_alc], "o", label="alkanes"); ax1.plot(Tb_all[is_alc], p_liq[is_alc], "^", color="C3", label="alcohols")
ax1.axvline(298.15, color="0.5", ls=":", lw=1.0); ax1.axhline(0.5, color="0.5", ls=":", lw=1.0)
ax1.set_xlabel(r"normal boiling point $T_b$ (K)"); ax1.set_ylabel("predicted probability of a liquid at 298.15 K")
ax1.legend(loc="center right"); ax1.set_title("(a)", loc="left", fontweight="bold")
ax2.plot(u_T[y_runaway == 0], u_C[y_runaway == 0], "o", ms=4, color="C0", label="safe")
ax2.plot(u_T[y_runaway == 1], u_C[y_runaway == 1], "s", ms=4, color="C3", label="runaway")
u_line = np.array([-2.0, 2.0])
for p_c, ls in [(0.05, "--"), (0.5, "-"), (0.95, "--")]:
    ax2.plot(u_line, (np.log(p_c / (1.0 - p_c)) - w_r[0] - w_r[1] * u_line) / w_r[2], "k" + ls, lw=1.1,
             label="fitted boundary, $p$ = 0.5" if p_c == 0.5 else ("$p$ = 0.05 and 0.95" if p_c == 0.05 else None))
ax2.set_xlim(-2, 2); ax2.set_ylim(-2, 2)
ax2.set_xlabel("scaled temperature $u_T$"); ax2.set_ylabel("scaled concentration $u_C$")
ax2.legend(loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=2, fontsize=8.5, columnspacing=1.0); ax2.set_title("(b)", loc="left", fontweight="bold")
plt.show()
''',
     "(a) The phase classifier of Demonstration 3: the predicted probability that a species is a liquid at "
     "298.15 K, against its boiling point, which the classifier is not given. Species to the right of the "
     "vertical line are liquids. (b) The synthetic reactor data of Demonstration 4 with the fitted decision "
     "line and the lines of 5 % and 95 % probability. The classes do not overlap, so the fitted probabilities "
     "change from 0 to 1 over a narrow band whose width is set by the penalty."),
]

FIGURES["17"] = [
    ("demo3", r'''
fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.9))
for ax, y_all, w_fit, mw_pred, lims, sym, tag in [(axes[0], Tb_cap, w_tb, Tb_mw_pred, [100.0, 470.0], "T_b", "(a)"),
                                                  (axes[1], Tc_cap, w_tc, Tc_mw_pred, [180.0, 640.0], "T_c", "(b)")]:
    ax.plot(lims, lims, "k-", lw=0.9)
    ax.plot(y_all[tr_idx], X_tr_des @ w_fit, "o", color="C0", label="13 training species")
    ax.plot(y_all[te_idx], X_te_des @ w_fit, "*", ms=12, color="C3", label="3 held-out species")
    ax.plot(y_all[te_idx], mw_pred, "s", mfc="none", color="0.3", label=r"held out, $M_w$ alone")
    ax.set_xlabel(rf"database ${sym}$ (K)"); ax.set_ylabel(rf"predicted ${sym}$ (K)"); ax.set_xlim(lims); ax.set_ylim(lims)
    panel_label(ax, tag)
axes[1].legend(loc="lower right", fontsize=9)
plt.show()
''',
     "The capstone model against the database values. (a) Normal boiling points. (b) Critical temperatures. "
     "Circles: the 13 species used in the fit. Stars: the three held-out species, $n$-octane, isobutane and "
     "1-propanol. Open squares: the same three predicted from the molecular weight alone."),
    ("demo4", r'''
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))
tr_ab, te_ab = [], []
for lbl, cols in ablation_configs:
    lf_ab = foundations.leak_free_train_test_scale(X_cap[tr_idx][:, cols], X_cap[te_idx][:, cols])
    Xtr_a = np.column_stack([np.ones(len(tr_idx)), lf_ab["X_train_scaled"]]); Xte_a = np.column_stack([np.ones(len(te_idx)), lf_ab["X_test_scaled"]])
    w_a = linear_physics.ridge_regression(Xtr_a, Tb_cap[tr_idx], lam=1e-3)
    tr_ab.append(np.sqrt(np.mean((Tb_cap[tr_idx] - Xtr_a @ w_a) ** 2))); te_ab.append(np.mean(np.abs(Xte_a @ w_a - Tb_cap[te_idx])))
pos = np.arange(4); width = 0.38
ax1.bar(pos - width / 2, tr_ab, width, color="C0", label="RMSE, 13 training species")
ax1.bar(pos + width / 2, te_ab, width, color="C3", label="MAE, 3 held-out species")
ax1.set_xticks(pos); ax1.set_xticklabels(["size", "+ $n_\\mathrm{O}$", "+ $n_\\mathrm{O}/N$", "+ $\\chi/N$"])
ax1.tick_params(axis="x", which="minor", bottom=False, top=False)
ax1.set_xlabel("features in the model"); ax1.set_ylabel(r"error in $T_b$ (K)"); ax1.legend(loc="upper right", fontsize=9); panel_label(ax1, "(a)", x=0.45, y=0.6)
for k, g_idx in enumerate(te_idx):
    d = constants.MOLECULES_DB[species_list[g_idx]]
    T_line = np.linspace(0.6 * d["Tc"], 0.98 * min(d["Tc"], Tc_te_pred[k]), 80)
    ax2.semilogy(T_line, d["Pc"] * foundations.pitzer_vapor_pressure_reduced(T_line / d["Tc"], d["omega"]), "-", color=f"C{k}", label=species_list[g_idx])
    ax2.semilogy(T_line, d["Pc"] * foundations.pitzer_vapor_pressure_reduced(T_line / Tc_te_pred[k], d["omega"]), "--", color=f"C{k}")
ax2.set_xlabel("temperature $T$ (K)"); ax2.set_ylabel(r"vapour pressure $P^{\mathrm{sat}}$ (MPa)")
ax2.legend(loc="lower right", fontsize=9); panel_label(ax2, "(b)")
plt.show()
''',
     "(a) The error in the boiling point as features are added one at a time: the error on the training "
     "species falls with every feature, and the error on the three held-out species does not fall with the "
     "last one. (b) Vapour-pressure curves of "
     "the three held-out species from the Lee–Kesler correlation, with the critical temperature of the database "
     "(solid) and with the critical temperature predicted by the capstone model (dashed); the critical pressure "
     "and the acentric factor are those of the database in both. On this logarithmic scale the two sets of "
     "curves are close; the largest difference is for $n$-octane, about 9 % at 350 K."),
]
