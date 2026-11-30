#!/usr/bin/env python3
"""Figure of the rigid-translation test of cp2k/cp2k#6706 (600 Ry): energy and sum of forces of master and the PR
against the displacement, with he-zilong's master energies from the PR comment. Usage: plot_translation.py results.txt out.pdf"""
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MultipleLocator

HARTREE_IN_MEV = 27211.386245988
STEP_IN_MILLIANGSTROM = 1662.459231 / 600**0.5 / 16
GRID_SPACING_IN_MILLIANGSTROM = 10000.0 / 150
HE_ZILONG_E_MINUS_E_AVG_IN_MEV = [-0.7889, -0.6841, -0.4601, -0.1634, 0.1578, 0.4571, 0.6922, 0.8309, 0.8557,
                                  0.7639, 0.5670, 0.2904, -0.0283, -0.3437, -0.6062, -0.7661, -0.7740]

rows = [line.split() for line in open(sys.argv[1]) if line[0].isdigit() and line.split()[0] == "600"]
series = {}
for binary in ("master", "PR"):
    selected = sorted((int(r[2]), r) for r in rows if r[1] == binary)
    energies = [float(r[3]) for _, r in selected]
    e_avg = sum(energies) / len(energies)
    series[binary] = {
        "dz": [i * STEP_IN_MILLIANGSTROM for i, _ in selected],
        "e": [(e - e_avg) * HARTREE_IN_MEV for e in energies],
        "f_sum_z": [float(r[9]) for _, r in selected],
        "active": [int(r[5]) > 0 and abs(float(r[3]) - float(m[3])) > 0 for (_, r), (_, m) in
                   zip(selected, sorted((int(q[2]), q) for q in rows if q[1] == "master"))],
    }

plt.rcParams.update({"font.family": "Liberation Sans", "font.size": 10, "mathtext.fontset": "custom",
                     "mathtext.it": "Liberation Sans:italic", "mathtext.rm": "Liberation Sans"})
legend_style = dict(frameon=True, fancybox=False, edgecolor="black", facecolor="white", framealpha=1)
fig, axes = plt.subplots(3, 1, figsize=(6.5, 7.5), sharex=True)
master, pr = series["master"], series["PR"]

ax = axes[0]
ax.plot(master["dz"], master["e"], "o-", color="black", label="master")
ax.plot(pr["dz"], pr["e"], "s--", color="tab:red", mfc="none", ms=8, label="this PR")
ax.plot(master["dz"], HE_ZILONG_E_MINUS_E_AVG_IN_MEV, "x", color="tab:blue", ms=9, mew=1.5,
        label="master, he-zilong (PR comment)")
ax.set_ylabel(r"$E - E_\mathrm{avg}$ (meV)")
ax.set_ylim(-2.5, 1.5)
ax.yaxis.set_major_locator(MultipleLocator(1))
ax.yaxis.set_minor_locator(MultipleLocator(0.2))
ax.legend(loc="lower center", **legend_style)

ax = axes[1]
ax.plot(master["dz"], master["f_sum_z"], "o-", color="black", label="master")
ax.plot(pr["dz"], pr["f_sum_z"], "s--", color="tab:red", mfc="none", ms=8, label="this PR")
ax.set_ylabel(r"$\sum_I F_{I,z}$ (meV/Å)")
ax.set_ylim(-100, 150)
ax.yaxis.set_major_locator(MultipleLocator(50))
ax.yaxis.set_minor_locator(MultipleLocator(10))
ax.legend(loc="upper right", **legend_style)

ax = axes[2]
difference = [p - m for p, m in zip(pr["f_sum_z"], master["f_sum_z"])]
ax.plot(master["dz"], difference, "o-", color="tab:red")
ax.set_ylabel(r"$\sum_I F_{I,z}$: PR $-$ master (meV/Å)")
ax.set_ylim(-4, 2)
ax.yaxis.set_major_locator(MultipleLocator(1))
ax.set_xlabel(r"rigid displacement $\Delta z$ of the molecule (mÅ)")
ax.xaxis.set_major_locator(MultipleLocator(10))
ax.xaxis.set_minor_locator(MultipleLocator(2))
ax.set_xlim(-2, 72)

for ax, label in zip(axes, "abc"):
    ax.grid(True, color="0.85", lw=0.6)
    for z_grid in (0.0, GRID_SPACING_IN_MILLIANGSTROM):
        ax.axvline(z_grid, color="0.4", ls=":", lw=1.2)
    for dz, active in zip(pr["dz"], pr["active"]):
        if active:
            ax.axvspan(dz - 1.0, dz + 1.0, color="tab:red", alpha=0.12, lw=0)
    ax.text(0.015, 0.95, f"({label})", transform=ax.transAxes, va="top", ha="left", fontweight="bold",
            bbox=dict(facecolor="white", edgecolor="none", pad=1))
axes[2].legend(handles=[
    Patch(facecolor="tab:red", alpha=0.12, label=r"PR sets $\nabla\rho = 0$ at the grid point next to O" "\n" r"(O nucleus less than 5 mÅ from a grid point)"),
    Line2D([], [], color="0.4", ls=":", lw=1.2, label="O nucleus exactly on a grid point")],
    loc="lower right", **legend_style)
fig.tight_layout()
fig.savefig(sys.argv[2])
fig.savefig(sys.argv[2].replace(".pdf", ".png"), dpi=200)
