"""Recompute the first five H Lyman groups before reading the experimental data."""
import argparse
import csv
import math
from pathlib import Path
from statistics import mean
import subprocess

HERE = Path(__file__).resolve().parent
BASIS = HERE.parents[1] / "HartreeFock" / "hydrogen-et.nw"
# Independent checks of the project conventions in Vibrations.cpp,
# Constants.h and ElectronicTransition.h. These never enter the client.
MASS = 1.00782503223 * 1822.88848628 - 1
MU = MASS / (MASS + 1)
CM_PER_EH = 219474.63136314


def groups(exe, *flags):
    output = subprocess.check_output([exe, "H", BASIS, "0", *flags], text=True)
    lines = [r for r in csv.DictReader(output.splitlines()) if float(r["upper_total_Eh"]) < 0][:5]
    if len(lines) != 5 or any(int(r["components"]) != 3 for r in lines):
        raise ValueError("Expected five bound p manifolds with three components each")
    if any(float(a["cm_inv"]) >= float(b["cm_inv"]) for a, b in zip(lines, lines[1:])):
        raise ValueError("Unordered Lyman groups")
    return lines


def close(value, expected, tolerance, label):
    if not math.isclose(value, expected, rel_tol=0, abs_tol=tolerance):
        raise ValueError(f"{label} gave {value}, expected {expected}")


def calculate(exe):
    fixed = groups(exe)
    finite = groups(exe, "--finite-mass")
    with (HERE / "hydrogen-lines.csv").open(newline="", encoding="ascii") as stream:
        observations = list(csv.DictReader(stream))
    if [int(r["n"]) for r in observations] != list(range(2, 7)):
        raise ValueError("Unexpected Lyman observations")
    rows = []
    for obs, a, b in zip(observations, fixed, finite):
        n = int(obs["n"])
        if a["first_root"] != b["first_root"]:
            raise ValueError(f"Inconsistent root for n={n}")
        sigma, u = float(obs["observed_cm_inv"]), float(obs["uncertainty_cm_inv"])
        observed = 1e7 / sigma
        # Convert the two endpoints separately since wavelength is reciprocal.
        row = dict(n=n, observed_cm_inv=sigma, uncertainty_cm_inv=u, observed_nm=observed,
                   low_pm=1000 * (1e7 / (sigma + u) - observed),
                   high_pm=1000 * (1e7 / (sigma - u) - observed))
        for key, line in (("fixed", a), ("finite", b)):
            cm, nm = float(line["cm_inv"]), float(line["vacuum_nm"])
            close(nm, 1e7 / cm, 1e-8, f"wavelength n={n}")
            row[key + "_cm_inv"] = cm
            row[key + "_nm"] = nm
            row[key + "_error_pm"] = 1000 * (nm - observed)
            row[key + "_f"] = float(line["oscillator_strength"])
        close(row["fixed_nm"], float(obs["extra_basis_nm"]), 1e-6, "Historical wavelength")
        close(row["fixed_f"], float(obs["extra_basis_f"]), 1e-7, "Historical strength")
        close(row["finite_cm_inv"], MU * row["fixed_cm_inv"], 1e-5, "Reduced-mass gap")
        close(row["finite_f"], row["fixed_f"] / MU, 1e-8, "Reduced-mass strength")
        close(float(b["upper_total_Eh"]), MU * float(a["upper_total_Eh"]), 1e-10, "Upper level")
        # Exact two-body Coulomb limit for this model, independent of the basis.
        row["coulomb_nm"] = 1e7 / (CM_PER_EH * MU * .5 * (1 - 1 / n**2))
        row["finite_minus_coulomb_pm"] = 1000 * (row["finite_nm"] - row["coulomb_nm"])
        rows.append(row)
    for name in ("fixed", "finite"):
        errors = [abs(r[name + "_error_pm"]) for r in rows]
        print(f"H   {name:14s} mean absolute error {mean(errors):.4f} pm, "
              f"largest error {max(errors):.4f} pm")
    return rows


def check(exe):
    rows = calculate(exe)
    with (HERE / "lyman.csv").open(newline="", encoding="ascii") as stream:
        saved = list(csv.DictReader(stream))
    if len(saved) != len(rows):
        raise ValueError("Missing Lyman comparison data")
    for row, expected in zip(rows, saved):
        for key, value in row.items():
            tolerance = 1e-5 if key.endswith(("_pm", "_inv")) else 1e-7
            close(value, float(expected[key]), tolerance, f"n={row['n']} {key}")


def draw(folder):
    # Separate x scales keep the reported measurement uncertainties visible.
    script = r"""
set encoding utf8
set terminal pngcairo size 1680,740 font 'Segoe UI,16' noenhanced
set output 'lyman.png'
set datafile separator ','
set datafile columnheaders
set key off
set border 0
set tics scale 0 textcolor rgb '#415671'
set grid xtics lc rgb '#E1E7EE' lw 1.2
set yrange [6.55:1.45]
set ytics ('Ly α' 2, 'Ly β' 3, 'Ly γ' 4, 'Ly δ' 5, 'Ly ε' 6) offset -1,0
set tmargin at screen .77
set bmargin at screen .17
set multiplot
set label 1 'Hydrogen Lyman series' at screen .045,.928 font 'Segoe UI Bold,26' tc rgb '#173451'
set label 2 'Calculated minus observed vacuum wavelength in picometres' at screen .045,.853 font 'Segoe UI,17' tc rgb '#415671'
set label 3 'Fixed nucleus' at screen .108,.796 font 'Segoe UI Bold,17' tc rgb '#AD482B'
set label 4 'Finite nuclear mass' at screen .563,.796 font 'Segoe UI Bold,17' tc rgb '#00786C'
set label 5 'Gray bars show the reported measurement uncertainties. The two panels have different horizontal scales.' at screen .045,.055 font 'Segoe UI,15' tc rgb '#415671'
set lmargin at screen .108
set rmargin at screen .492
set xrange [-80:4]
set xtics -80,20,0
set arrow 1 from 0,graph 0 to 0,graph 1 nohead lw 2 lc rgb '#657B93' back
plot 'lyman.csv' using 9:1:(-$9):(0) with vectors nohead lw 2 lc rgb '#E2B097', \
     '' using 9:1 with points pt 7 ps 1.75 lc rgb '#AD482B', \
     '' using 9:1:(sprintf('%+.2f', $9)) with labels right offset -1,0 font 'Segoe UI Bold,14' tc rgb '#8B3E29'
unset label
set lmargin at screen .563
set rmargin at screen .966
set xrange [-10:6]
set xtics -10,2,6
plot 'lyman.csv' using (0):1:5:6 with xerrorbars lw 2.5 lc rgb '#8093A8' pt 0, \
     '' using 13:1 with points pt 7 ps 1.75 lc rgb '#00786C', \
     '' using 13:1:($13>0 ? sprintf('%+.2f', $13) : '') with labels left offset 1,.32 font 'Segoe UI Bold,14' tc rgb '#006257', \
     '' using 13:1:($13<0 ? sprintf('%+.2f', $13) : '') with labels right offset -1,.32 font 'Segoe UI Bold,14' tc rgb '#006257'
unset multiplot
"""
    subprocess.run(["gnuplot"], cwd=folder, input=script.encode("utf-8"), check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("--out", type=Path, help="write a fresh comparison CSV and plot (requires gnuplot)")
    args = parser.parse_args()
    if args.out:
        results = calculate(args.exe.resolve())
        args.out.mkdir(parents=True, exist_ok=True)
        with (args.out / "lyman.csv").open("w", newline="", encoding="ascii") as stream:
            writer = csv.DictWriter(stream, fieldnames=results[0].keys(), lineterminator="\n")
            writer.writeheader()
            writer.writerows(results)
        draw(args.out)
    else:
        check(args.exe.resolve())
