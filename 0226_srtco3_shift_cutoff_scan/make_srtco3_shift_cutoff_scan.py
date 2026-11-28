#!/usr/bin/env python3
"""SrTcO3 G-AFM (input of 0224_srtco3_master_vs_rule): total energy against a rigid shift of all atoms and
against CUTOFF, for GitHub master and master + density-hole rule.

Shift direction: (A+B+C)/N, the body diagonal of one cell of the finest real-space grid (N grid points per
lattice vector), so that shift fraction t = 1 puts every atom on the equivalent grid point again.
Also the shift (0.013, 0.027, 0.041) A of 0224 at every cutoff, and REL_CUTOFF 120 at 800 Ry.
Second set ("more_cutoffs_and_lda"): CUTOFF 1800, 2400, 3200 Ry (N = 144, 180, 192, all divisible by 4 as
96, 108, 120, 160, so that at t = 0 every nucleus is on a grid point) with the master + rule binary, and LDA (PADE) instead of PBE
at 800 and 1200 Ry with master.
Third set ("density_cube"): 3200 Ry, t = 0.5, master + rule binary, total density written as cube file (profile n(r) near
the nuclei).

usage: make_srtco3_shift_cutoff_scan.py <0224 original run.inp> <output dir> [more_cutoffs_and_lda | density_cube]
writes <output dir>/c<cutoff>_<shift label>_<master|rule>/run.inp, list_<master|rule|more_cutoffs_and_lda|density_cube>.txt, shifts*.txt
"""
import math
import os
import sys

BOHR = 0.529177210544
A_CUBIC = 3.95  # A; lattice vectors (a,a,0), (a,0,a), (0,a,a)
SHIFT_0224 = (0.013, 0.027, 0.041)  # A
FFT_SIZES = sorted(2**i * 3**j * 5**k for i in range(9) for j in range(6) for k in range(4))


def grid_points_per_lattice_vector(cutoff_ry):
    """Smallest FFT size (factors 2, 3, 5) >= 2 floor(|A| sqrt(E_cut) / (2 pi)) + 1, as CP2K chooses it
    (90, 96, 108, 120, 135, 144, 160, 180, 192 for 600, 800, 1000, 1200, 1600, 1800, 2000, 2400, 3200 Ry)."""
    n_min = 2 * math.floor(A_CUBIC * math.sqrt(2.0) / BOHR * math.sqrt(cutoff_ry) / (2.0 * math.pi)) + 1
    return next(n for n in FFT_SIZES if n >= n_min)


def input_with(template, cutoff, rel_cutoff, shift, functional="PBE", density_cube=False):
    out, in_coord = [], False
    for line in template:
        words = line.split()
        if words[:1] == ["&MULLIKEN"] and density_cube:
            out.append("      &E_DENSITY_CUBE\n        STRIDE 1 1 1\n      &END E_DENSITY_CUBE\n")
        if words[:1] == ["&XC_FUNCTIONAL"]:
            line = f"      &XC_FUNCTIONAL {functional}\n"
        elif words[:1] == ["CUTOFF"]:
            line = f"      CUTOFF {cutoff}\n"
        elif words[:1] == ["REL_CUTOFF"]:
            line = f"      REL_CUTOFF {rel_cutoff}\n"
        elif words[:1] == ["&COORD"]:
            in_coord = True
        elif words[:2] == ["&END", "COORD"]:
            in_coord = False
        elif in_coord:
            xyz = [float(w) + s for w, s in zip(words[1:4], shift)]
            line = f"      {words[0]:6s} {xyz[0]:18.12f} {xyz[1]:18.12f} {xyz[2]:18.12f}\n"
        out.append(line)
    return out


def shift_along_grid_cell_diagonal(cutoff, t):
    s = 2.0 * A_CUBIC * t / grid_points_per_lattice_vector(cutoff)
    return (s, s, s)


def main():
    template = open(sys.argv[1]).readlines()
    target = sys.argv[2]
    runs = []  # (cutoff, rel_cutoff, functional, label, shift vector, codes)
    if sys.argv[3:] == ["more_cutoffs_and_lda"]:
        list_names = ("more_cutoffs_and_lda",)
        for cutoff in (3200, 2400, 1800):
            for t in (0.0, 0.25, 0.5):
                runs.append((cutoff, 60, "PBE", f"t{t:4.2f}", shift_along_grid_cell_diagonal(cutoff, t), ("rule",)))
        for cutoff in (1200, 800):
            for t in (0.0, 0.1, 0.25, 0.5):
                runs.append((cutoff, 60, "PADE", f"t{t:4.2f}_lda", shift_along_grid_cell_diagonal(cutoff, t), ("master",)))
    elif sys.argv[3:] == ["density_cube"]:
        list_names = ("density_cube",)
        runs.append((3200, 60, "PBE", "t0.50_cube", shift_along_grid_cell_diagonal(3200, 0.5), ("rule",)))
    else:
        list_names = ("master", "rule")
        fine = [i / 10 for i in range(11)]
        coarse = [0.0, 0.25, 0.5, 0.75, 1.0]
        for cutoff, fractions in ((2000, coarse), (1600, coarse), (1200, fine), (1000, fine), (800, fine), (600, fine)):
            # hanging candidates (nuclei on grid points) first
            for t in sorted(fractions, key=lambda t: (t not in (0.0, 1.0), t)):
                runs.append((cutoff, 60, "PBE", f"t{t:4.2f}", shift_along_grid_cell_diagonal(cutoff, t), ("master", "rule")))
            runs.append((cutoff, 60, "PBE", "s0224", SHIFT_0224, ("master", "rule")))
        for t in (0.0, 0.25, 0.5):
            runs.append((800, 120, "PBE", f"t{t:4.2f}_rel120", shift_along_grid_cell_diagonal(800, t), ("rule",)))

    names = []
    with open(os.path.join(target, f"shifts_{'_'.join(list_names)}.txt"), "w") as table:
        table.write("# folder cutoff(Ry) rel_cutoff(Ry) functional N_expected shift_x shift_y shift_z (A)\n")
        for cutoff, rel_cutoff, functional, label, shift, codes in runs:
            for code in codes:
                name = f"c{cutoff:04d}_{label}_{code}"
                os.makedirs(os.path.join(target, name))
                with open(os.path.join(target, name, "run.inp"), "w") as f:
                    f.writelines(input_with(template, cutoff, rel_cutoff, shift, functional, "cube" in label))
                names.append(name)
                table.write(f"{name} {cutoff} {rel_cutoff} {functional} {grid_points_per_lattice_vector(cutoff)} "
                            f"{shift[0]:.12f} {shift[1]:.12f} {shift[2]:.12f}\n")
    for list_name in list_names:
        selected = [n for n in names if len(list_names) == 1 or n.endswith(list_name)]
        with open(os.path.join(target, f"list_{list_name}.txt"), "w") as f:
            f.write("\n".join(selected) + "\n")
        print(list_name, len(selected))


if __name__ == "__main__":
    main()
