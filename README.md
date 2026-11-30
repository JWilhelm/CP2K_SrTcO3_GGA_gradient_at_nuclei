# CP2K: SrTcO3 calculations for the GGA density gradient at nuclei

This repository contains the CP2K input and output files of the SrTcO3 calculations behind the SrTcO3 example of the CP2K pull request "XC: no density gradient at grid points with rho ~ 0 at a nucleus". All calculations are ground-state calculations of antiferromagnetic (G-type) SrTcO3 with PBE, the TZV2P-MOLOPT-PBE-GTH basis sets, GTH-PBE pseudopotentials, 6x6x6 k-points and Broyden mixing (EPS_SCF 1.0E-7).

## Folders

- `0224_srtco3_master_vs_rule`: the calculations of the table in the pull request, CUTOFF 800 Ry, 12 runs. `original_*`: original geometry, in which the O nuclei lie on grid points of the plane-wave grid. `shifted_*`: all atoms shifted rigidly by (0.013, 0.027, 0.041) Å, so that no nucleus lies on a grid point. Each of the two geometries was run three times with identical input (`r1`, `r2`, `r3`) with master and with the change.
- `0226_srtco3_shift_cutoff_scan`: CUTOFF 600 to 3200 Ry combined with a rigid shift of all atoms, 129 runs. Folders `c<cutoff>_t<t>_*`: shift by t times the body diagonal of one cell of the real-space grid (t = 0: nuclei on grid points, t = 1: equivalent position on the next grid point). Folders `c<cutoff>_s0224_*`: the shift (0.013, 0.027, 0.041) Å of `0224_srtco3_master_vs_rule`. CUTOFF 600 to 2000 Ry was run with master and with the change, CUTOFF 1800, 2400 and 3200 Ry only with the change. The script `make_srtco3_shift_cutoff_scan.py` generated the inputs.

Every run folder contains the input `run.inp` and the output `run.out`. The `.sbatch` files are the Slurm job scripts that were used.

## Code versions

- Folders `*_master`: CP2K master at commit e70887f5ca.
- Folders `*_rule`: with the change, i.e. the same commit plus the density-gradient change of the pull request. This is the first version of the change; the later additions of the pull request (the correction of the GGA kernel and the two NaN corrections in functionals) do not enter these ground-state PBE calculations.

## Results

`results.txt` lists the number of SCF steps and the total energy (Hartree) of every run.

## Basis set and pseudopotential files

`BASIS_MOLOPT_UZH` and `POTENTIAL_UZH` from the CP2K data directory (`cp2k/data`).

## `h2o_rigid_translation`

H2O of `docs/getting-started/h2o.inp` (PBE, DZVP-MOLOPT-GTH, 10 Å cell) translated rigidly along z in 16 steps of h/16,
h = π bohr / sqrt(CUTOFF/Ry), at CUTOFF 600 and 400 Ry, with CP2K master e70887f5ca and this PR (`make_inputs.py`).
`results.txt`: total energy, SCF steps, number of grid points with ∇ρ set to zero, force on O and sum of forces (meV/Å).
`fig_translation_600Ry.png`: energy and sum of forces against the displacement at 600 Ry (`plot_translation.py`).
