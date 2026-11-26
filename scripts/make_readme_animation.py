"""Animation at the top of README.md: vapour-pressure curves in dimensional and in reduced variables.

Left: the vapour pressure of the 16 species of the course against temperature, from the
Lee-Kesler correlation with the tabulated critical constants and acentric factors.
Right: the same curves in reduced variables, where they form a one-parameter family
ordered by the acentric factor.  The symbols are the normal boiling points (1 atm).

Run from the repository root:  python scripts/make_readme_animation.py
Output: docs/images/corresponding_states.gif
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter

root = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, root)

from engml_1_foundations import constants, foundations  # noqa: E402
from engml_1_foundations.plotting import use_style  # noqa: E402

use_style()
names = sorted(constants.MOLECULES_DB, key=lambda s: constants.MOLECULES_DB[s]["omega"])
cmap = plt.get_cmap("viridis")
omega_max = max(d["omega"] for d in constants.MOLECULES_DB.values())

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 4.0))
ax1.set_xlim(90.0, 640.0); ax1.set_ylim(3e-3, 12.0); ax1.set_yscale("log")
ax1.set_xlabel(r"temperature $T$ (K)"); ax1.set_ylabel(r"vapour pressure $P^{\mathrm{sat}}$ (MPa)")
ax2.set_xlim(1.0, 2.0); ax2.set_ylim(-3.6, 0.1)
ax2.set_xlabel(r"$T_c/T$"); ax2.set_ylabel(r"$\log_{10}\,(P^{\mathrm{sat}}/P_c)$")
ax1.set_title("vapour pressure of 16 species", fontsize=10.5); ax2.set_title("the same curves in reduced variables", fontsize=10.5)
sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0.0, omega_max))
fig.colorbar(sm, ax=ax2, label=r"acentric factor $\omega$", pad=0.02)

curves = []
for name in names:
    d = constants.MOLECULES_DB[name]
    T = np.linspace(0.5 * d["Tc"], d["Tc"], 120)
    P = d["Pc"] * foundations.pitzer_vapor_pressure_reduced(T / d["Tc"], d["omega"])
    colour = cmap(d["omega"] / omega_max)
    line1, = ax1.plot([], [], color=colour, lw=1.5)
    line2, = ax2.plot([], [], color=colour, lw=1.5)
    dot1, = ax1.plot([], [], "o", color=colour, ms=4.5, mec="k", mew=0.5)
    dot2, = ax2.plot([], [], "o", color=colour, ms=4.5, mec="k", mew=0.5)
    curves.append((d, T, P, line1, line2, dot1, dot2))

n_draw, n_hold = 3 * len(names), 14


def update(frame):
    shown = min(len(names), frame // 3 + 1)
    for k, (d, T, P, line1, line2, dot1, dot2) in enumerate(curves):
        if k < shown:
            line1.set_data(T, P); line2.set_data(d["Tc"] / T, np.log10(P / d["Pc"]))
            if frame >= n_draw:
                dot1.set_data([d["Tb"]], [0.101325]); dot2.set_data([d["Tc"] / d["Tb"]], [np.log10(0.101325 / d["Pc"])])
    return []


anim = FuncAnimation(fig, update, frames=n_draw + n_hold, interval=160)
out = os.path.join(root, "docs", "images", "corresponding_states.gif")
anim.save(out, writer=PillowWriter(fps=6), dpi=88)
print("wrote", os.path.normpath(out))
