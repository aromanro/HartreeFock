"""Test first-order Herman–Wallis intensities against full radial HF at 373.15 K."""
import argparse
import csv
import math
from pathlib import Path
from statistics import mean
import subprocess

HERE = Path(__file__).resolve().parent
T = 373.15
# km/mol -> cm^-2 atm^-1 for an ideal gas at the experimental temperature.
PER_ATM = 1.e5 * 101325. / (8.31446261815324 * T * 1.e6)
KM_PER_MOL = math.pi * 6.02214076e23 * 2.8179403205e-15 / 3000.
METHODS = ("angular", "absorption", "radial", "radial_without_factor", "herman_wallis")
CASES = (("hf-ccsd-spherical-curve.csv", "rotational-parent.csv"),
         ("hf-ccsd-dipole-curve.csv", "rotational.csv"))


def check_response(curve, rotor):
    """Compare the C++ projected solve to an independent sum over box states."""
    import numpy as np

    r, potential, dipole = np.loadtxt(HERE / curve, delimiter=",", skiprows=1).T
    mass = 1822.88848628 / (1. / 1.00782503223 + 1. / 18.99840316273)
    n = len(r) - 2
    k = np.arange(1, n+1)
    sine = np.sqrt(2. / (n+1)) * np.sin(np.pi * np.outer(k, k) / (n+1))
    kinetic = (np.pi * k / (r[-1] - r[0]))**2 / (2.*mass)
    h = (sine * kinetic) @ sine.T + np.diag(potential[1:-1] - min(potential))
    energy, states = np.linalg.eigh(h)
    b = states.T @ (states / (2.*mass*r[1:-1, None]**2))
    d = states.T @ (states * dipole[1:-1, None])

    def coefficients(count):
        return [sum(b[v, i] * d[i, 1-v] / (energy[v] - energy[i])
                    for i in range(count) if i != v) / d[1, 0] for v in (0, 1)]

    lower, upper = coefficients(n)
    for count in (2, 3, 5, n):
        a, b1 = coefficients(count)
        print(f"HF response sum over {count:2d} box states  {a:+.10f}  {b1:+.10f}")
    for line in rotor.values():
        j, u = int(line["lower_J"]), int(line["upper_J"])
        ratio = (1. + lower*j*(j+1) + upper*u*(u+1))**2
        actual = float(line["herman_wallis_km_mol"]) / float(line["absorption_km_mol"])
        if not math.isclose(ratio, actual, abs_tol=1.e-10, rel_tol=1.e-10):
            raise ValueError(f"Incorrect centrifugal response at {line['line']}")


def fundamental(exe, curve, *options):
    basis = HERE.parents[1] / "HartreeFock/6-31+g_st__st_.1.nw"
    output = subprocess.check_output(
        [exe, "HF", basis, "saved", HERE / curve, str(T), *options], text=True)
    lines = list(csv.DictReader(output.splitlines()))
    indexed = {line["line"]: line for line in lines}
    if len(lines) != 27 or len(indexed) != 27:
        raise ValueError("Incomplete HF fundamental")
    return indexed


def calculate(exe, curve, verify=False):
    rotor, radial = fundamental(exe, curve, "--rotor"), fundamental(exe, curve)
    if rotor.keys() != radial.keys():
        raise ValueError("Different branch assignments")
    if verify:
        check_response(curve, rotor)
    total = sum(float(r["angular_km_mol"]) for r in rotor.values())
    kt = T * 8.617333262145e-5 / 27.211386245981 * 219474.63136314
    def photon(line):
        nu = float(line["cm_inv"])
        return nu * -math.expm1(-nu/kt)

    expected = {key: float(r["angular_km_mol"]) * photon(r) for key, r in rotor.items()}
    for label, w in expected.items():
        if not math.isclose(float(rotor[label]["absorption_km_mol"]),
                            w * total / sum(expected.values()), rel_tol=1.e-11):
            raise ValueError(f"Incorrect frequency factor at {label}")
    hw = sum(float(r["herman_wallis_km_mol"]) for r in rotor.values())
    full = KM_PER_MOL * sum(float(r["weight"]) for r in radial.values())
    print(f"HF band totals in km/mol  fixed {total:.6f}, first order {hw:.6f}, radial {full:.6f}")
    # The radial solver already includes the factor. Remove it only for a
    # diagnostic, preserving the total radial intensity over all 27 lines.
    raw = {key: float(r["weight"]) / photon(r) for key, r in radial.items()}
    scale = sum(float(r["weight"]) for r in radial.values()) / sum(raw.values())
    # Read the measurement only after calculating all intensities. Match by
    # quantum labels even if the calculated centers differ from experiment.
    result = []
    with (HERE / "hf-lines.csv").open(newline="", encoding="ascii") as fp:
        for obs in csv.DictReader(fp):
            key = obs["line"]
            strength = obs["observed_strength_cm-2_atm-1_373K"]
            if not strength:
                continue
            r = rotor[key]
            row = dict(line=key, observed_cm_inv=float(obs["observed_cm_inv"]),
                       rotor_cm_inv=float(r["cm_inv"]), radial_cm_inv=float(radial[key]["cm_inv"]),
                       observed=float(strength))
            for name in ("angular", "absorption"):
                row[name] = PER_ATM * float(r[name + "_km_mol"])
            row["radial"] = PER_ATM * KM_PER_MOL * float(radial[key]["weight"])
            row["radial_without_factor"] = PER_ATM * KM_PER_MOL * raw[key] * scale
            row["herman_wallis"] = PER_ATM * float(r["herman_wallis_km_mol"])
            result.append(row)
    if len(result) != 14:
        raise ValueError("Expected 14 measured HF intensities")

    # Report shape independently from the absolute intensity error.
    for name in ("observed", *METHODS):
        peak = max(row[name] for row in result)
        for row in result:
            row[name + "_pct"] = 100. * (row[name] / peak)
        if name != "observed":
            mae = mean(abs(r[name]-r["observed"]) for r in result)
            relative = mean(abs(r[name+"_pct"]-r["observed_pct"]) for r in result)
            print(f"HF  {name:14s} MAE {mae:.5f} cm^-2 atm^-1, peak-relative MAE {relative:.5f} pp")
    for name in ("absorption", "herman_wallis"):
        delta = [abs(r[name]-r["radial"]) for r in result]
        print(f"HF  {name:14s} vs full radial  MAE {mean(delta):.5f}, max {max(delta):.5f} cm^-2 atm^-1")
    return result


def check(exe, verify=False):
    for curve, reference in CASES:
        actual = calculate(exe, curve, verify)
        with (HERE / reference).open(newline="", encoding="ascii") as fp:
            expected = list(csv.DictReader(fp))
        if len(actual) != len(expected):
            raise ValueError(f"Incomplete {reference}")
        for row, saved in zip(actual, expected):
            if row["line"] != saved["line"] or any(
                not math.isclose(row[key], float(saved[key]), rel_tol=0., abs_tol=1.e-7)
                for key in row if key != "line"
            ):
                raise ValueError(f"Changed {reference} at {row['line']}")


def draw(folder, rows):
    script = r"""
set terminal pngcairo size 1620,854 enhanced font 'Segoe UI,14'
set encoding utf8
set output 'rotational.png'
set datafile separator ','
set datafile columnheaders
set multiplot
set border 0
set tics scale 0 textcolor rgb '#415671'
set xtics rotate by 40 right
set grid ytics lc rgb '#E1E7EE' lw 1.2
set xrange [-.6:13.6]
set yrange [0:53]
set ytics 0,10,50
set tmargin at screen .663
set bmargin at screen .18
set key at screen .501,.811 center top vertical maxrows 1 samplen 3 spacing 1.2 textcolor rgb '#173451'
set label 1 'Hydrogen fluoride   /   the effect of rotation on line strengths' at screen .045,.93 font 'Segoe UI Bold,26' tc rgb '#173451'
set label 2 '¹H¹⁹F fundamental band at 373.15 K   ·   Spherical CCSD energies and finite-field CCSD dipoles' at screen .045,.863 font 'Segoe UI,17' tc rgb '#415671'
set label 3 'Integrated strength  (cm⁻² atm⁻¹)' at screen .061,.711 font 'Segoe UI Bold,18' tc rgb '#173451'
set label 4 'Calculated − measured  (cm⁻² atm⁻¹)' at screen .548,.711 font 'Segoe UI Bold,18' tc rgb '#173451'
set label 8 'Mean absolute error across 14 measured lines' at screen .045,.055 font 'Segoe UI Bold,15' tc rgb '#173451'
set label 9 'Fixed dipole  @absorption@      Herman–Wallis  @herman_wallis@      Full radial  @radial@  cm⁻² atm⁻¹' at screen .95,.055 right font 'Segoe UI,15' tc rgb '#415671'
set style line 1 lc rgb '#B7522F' lw 2.8 pt 6 ps 1.05 dt 2
set style line 2 lc rgb '#00786C' lw 3.7 pt 7 ps .9
set style line 3 lc rgb '#6774B5' lw 2.3 pt 4 ps 1.55
set style line 4 lc rgb '#173451' pt 7 ps 1.1
set arrow 1 from first 5.5,graph 0 to first 5.5,graph 1 nohead back lw 1.5 lc rgb '#C6D3E1' dt 3
set lmargin at screen .061
set rmargin at screen .476
plot 'rotational.csv' using 0:7:xticlabels(1) with linespoints ls 1 title 'Fixed dipole', '' using 0:15 with linespoints ls 2 title 'First-order Herman–Wallis', '' using 0:8 with points ls 3 title 'Full radial', '' using 0:5 with points ls 4 title 'Measured'
unset label
set key off
set yrange [-4:10]
set ytics -3,3,9
set xzeroaxis lw 1.5 lc rgb '#8F9DAF'
set lmargin at screen .548
set rmargin at screen .963
plot 'rotational.csv' using 0:($7-$5):xticlabels(1) with linespoints ls 1, '' using 0:($15-$5) with linespoints ls 2, '' using 0:($8-$5) with points ls 3
unset multiplot
"""
    for key in ("absorption", "herman_wallis", "radial"):
        error = mean(abs(r[key]-r["observed"]) for r in rows)
        script = script.replace(f"@{key}@", f"{error:.2f}")
    subprocess.run(["gnuplot"], cwd=folder, input=script.encode("utf-8"), check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("--out", type=Path, help="write new CSV files and plot (requires gnuplot)")
    parser.add_argument("--verify-response", action="store_true",
                        help="independently sum over all virtual states (requires NumPy)")
    args = parser.parse_args()
    if args.out:
        args.out.mkdir(parents=True, exist_ok=True)
        for curve, reference in CASES:
            rows = calculate(args.exe.resolve(), curve, args.verify_response)
            with (args.out / reference).open("w", newline="", encoding="ascii") as fp:
                fields = [k for k in rows[0] if not k.startswith("herman_wallis")]
                writer = csv.DictWriter(fp, fieldnames=fields+["herman_wallis", "herman_wallis_pct"], lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
            if reference == "rotational.csv":
                draw(args.out, rows)
    else:
        check(args.exe.resolve(), args.verify_response)
