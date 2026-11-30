#!/usr/bin/env python3
"""Inputs for the rigid-translation (egg-box) test asked for by he-zilong in cp2k/cp2k#6706.

The H2O input of docs/getting-started/h2o.inp (PBE, DZVP-MOLOPT-GTH, 10 A cell, MT Poisson solver,
EPS_SCF 1e-6) is translated rigidly along z in steps of h/d, h = pi bohr / sqrt(CUTOFF / Ry), as in
he-zilong's shift.py; RUN_TYPE ENERGY_FORCE so that forces are printed.
Usage: make_inputs.py <run dir> <cutoff in Ry> <d> <binary name> [<binary name> ...]
"""
import math
import sys
from pathlib import Path

run_dir, cutoff, n_div = Path(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
binaries = sys.argv[4:]
step_in_angstrom = 1.662459231 / math.sqrt(cutoff) / n_div
atoms = [("O", 5.0, 5.0, 5.0), ("H", 5.7586, 5.0, 5.5043), ("H", 4.2414, 5.0, 5.5043)]

for binary in binaries:
    for i in range(n_div + 1):
        dz = i * step_in_angstrom
        coords = "\n".join(f"      {s}  {x:16.10f}  {y:16.10f}  {z + dz:16.10f}" for s, x, y, z in atoms)
        directory = run_dir / f"cut{cutoff}" / binary / f"shift_{i:02d}"
        directory.mkdir(parents=True, exist_ok=True)
        (directory / "run.inp").write_text(f"""&GLOBAL
  PROJECT h2o
  RUN_TYPE ENERGY_FORCE
  PRINT_LEVEL HIGH
&END GLOBAL
&FORCE_EVAL
  METHOD Quickstep
  &DFT
    BASIS_SET_FILE_NAME BASIS_MOLOPT
    POTENTIAL_FILE_NAME GTH_POTENTIALS
    &MGRID
      CUTOFF {cutoff}
      REL_CUTOFF 50
    &END MGRID
    &POISSON
      PERIODIC NONE
      PSOLVER MT
    &END POISSON
    &SCF
      EPS_SCF 1.0E-6
      MAX_SCF 50
    &END SCF
    &XC
      &XC_FUNCTIONAL PBE
      &END XC_FUNCTIONAL
    &END XC
  &END DFT
  &SUBSYS
    &CELL
      ABC 10.0 10.0 10.0
      PERIODIC NONE
    &END CELL
    &COORD
{coords}
    &END COORD
    &KIND O
      BASIS_SET DZVP-MOLOPT-GTH
      POTENTIAL GTH-PBE-q6
    &END KIND
    &KIND H
      BASIS_SET DZVP-MOLOPT-GTH
      POTENTIAL GTH-PBE-q1
    &END KIND
  &END SUBSYS
  &PRINT
    &FORCES ON
    &END FORCES
  &END PRINT
&END FORCE_EVAL
""")
print(f"step {step_in_angstrom:.6f} A, {n_div + 1} positions x {len(binaries)} binaries")
