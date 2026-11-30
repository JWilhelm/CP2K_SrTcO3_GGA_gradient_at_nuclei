#!/usr/bin/env python3
"""Energies, forces, SCF steps and number of grid points with the gradient set to zero for the
rigid-translation test of cp2k/cp2k#6706. Usage: parse_results.py <run dir> > results.txt"""
import re
import sys
from pathlib import Path

HARTREE_PER_BOHR_IN_MEV_PER_ANGSTROM = 27211.386245988 / 0.529177210903

print("# cutoff binary shift  E_tot/Ha  SCF_steps  zeroed_points  F_O_z  F_sum_x F_sum_y F_sum_z (meV/A)")
for out in sorted(Path(sys.argv[1]).glob("cut*/*/shift_*/run.out")):
    text = out.read_text(errors="replace")
    energy = re.findall(r"ENERGY\| Total FORCE_EVAL \( QS \) energy \[hartree\]\s+(\S+)", text)
    steps = re.findall(r"\*\*\* SCF run converged in\s+(\d+) steps", text)
    zeroed = re.findall(r"XC\| Grid points with rho ~ 0 at a nucleus, gradient set to zero\s+(\d+)", text)
    forces = [[float(v) for v in f] for f in re.findall(r"^ FORCES\|\s+\d+\s+(\S+)\s+(\S+)\s+(\S+)\s+\S+\s*$", text, re.M)]
    if not energy or not steps or len(forces) != 3:
        print(f"# INCOMPLETE {out}")
        continue
    cutoff, binary, shift = out.parts[-4][3:], out.parts[-3], int(out.parts[-2][6:])
    f_o_z = forces[0][2] * HARTREE_PER_BOHR_IN_MEV_PER_ANGSTROM
    f_sum = [sum(f[c] for f in forces) * HARTREE_PER_BOHR_IN_MEV_PER_ANGSTROM for c in range(3)]
    print(f"{cutoff} {binary:6s} {shift:2d} {float(energy[-1]):.10f} {steps[-1]:>3s} "
          f"{max(map(int, zeroed)) if zeroed else 0:3d} {f_o_z:9.3f} {f_sum[0]:8.3f} {f_sum[1]:8.3f} {f_sum[2]:8.3f}")
