"""Compare calculated 296 K water self widths against an independent table.

See collisions.md for column names and the source. Never used by the solvers.
"""

import argparse
import csv
import math
from pathlib import Path
from statistics import mean
import subprocess

HERE = Path(__file__).resolve().parent


def plot(groups, destination):
    bands = {'010': 'Bend', '100': 'Symmetric stretch', '001': 'Asymmetric stretch'}
    bounds = [x for points in groups.values() for row in points for x in row]
    lo, hi = math.floor(10 * min(bounds)) / 10, math.ceil(10 * max(bounds)) / 10
    script = f"""
set encoding utf8
set term pngcairo size 1700,800 font 'Segoe UI,17' noenhanced background '#ffffff'
set output 'widths.png'
set multiplot
set key off
set border 3 lc rgb '#aebfcd' lw 1.4
set tics scale 0 nomirror textcolor rgb '#41596b' font 'Segoe UI,15'
set grid xtics ytics back lc rgb '#dce5eb'
set xrange [{lo}:{hi}]
set yrange [{lo}:{hi}]
set xtics 0.1
set ytics 0.1
set label 1 'Water self broadening at 296 K' at screen .043,.933 font 'Segoe UI Semibold,29' tc rgb '#102f45'
set label 2 'Rotational lines matched by quantum number' at screen .962,.933 right tc rgb '#41596b'
set arrow 1 from screen .043,.868 to screen .962,.868 nohead lw 1.5 lc rgb '#c2d2dd'
set label 3 'Calculated HWHM (cm⁻¹/atm)' rotate by 90 at screen .027,.469 center font 'Segoe UI,18' tc rgb '#41596b'
set label 4 'Measured HWHM (cm⁻¹/atm)' at screen .517,.097 center font 'Segoe UI,18' tc rgb '#41596b'
set label 5 'Measurements    Ptashnik et al. (2016), Table 2' at screen .043,.033 font 'Segoe UI,15' tc rgb '#41596b'
set label 6 'Dashed line    Equal measured and calculated half-widths' at screen .962,.033 right font 'Segoe UI,15' tc rgb '#41596b'
set tmargin at screen .758
set bmargin at screen .190
"""
    for i, (band, name) in enumerate(bands.items()):
        rows = groups[band]
        left = .075 + .31*i
        right = left + .267
        color = ('#08776e', '#b85117', '#344da1')[i]
        mape = 100*mean(abs(p-m)/m for m,p in rows)
        script += '$points << EOD\n' + ''.join(f'{m} {p}\n' for m,p in rows) + 'EOD\n'
        script += f"""
set lmargin at screen {left}
set rmargin at screen {right}
set label 7 '{name}' at screen {left},.822 font 'Segoe UI Semibold,20' tc rgb '{color}'
set label 8 '{len(rows)} lines' at screen {right},.822 right font 'Segoe UI,16' tc rgb '#41596b'
set label 9 'Mean absolute percentage error   {mape:.2f}%' at graph .045,.945 font 'Segoe UI,14' tc rgb '#41596b' front
plot x with lines dt (4,4) lw 2 lc rgb '#627688', $points using 1:2 with points pt 7 ps 1.2 lc rgb '{color}'
unset label
unset arrow
"""
    destination.mkdir(parents=True, exist_ok=True)
    subprocess.run(['gnuplot'], input=(script + 'unset multiplot\nunset output\n').encode('utf-8'),
                   cwd=destination, check=True)


def check(table, predictions, destination):
    with predictions.open(newline="") as src:
        rates = {(r["J"], r["Ka"], r["Kc"]): float(r["capture_cm_atm"]) + float(r["loss_cm_atm"])
                 for r in csv.DictReader(src)}
    groups = {}
    with table.open(newline="", encoding="utf-8-sig") as src:
        for r in csv.DictReader(src):
            lower, upper = [tuple(r[f"{end}_{q}"] for q in ("J", "Ka", "Kc"))
                            for end in ("lower", "upper")]
            calculated = (rates[lower] + rates[upper]) * .5
            measured = float(r["hwhm_cm_atm"])
            if not (0 < measured < math.inf and 0 < calculated < math.inf):
                raise ValueError(f"Invalid width for {lower} to {upper}")
            groups.setdefault(r["band"], []).append((measured, calculated))
    if not groups:
        raise ValueError("No reference widths found")
    print("Band  Count    Measured  Calculated     Bias      MAE      RMS    MAPE")
    for band, rows in [*sorted(groups.items()), ("All", sum(groups.values(), []))]:
        observed, predicted = zip(*rows)
        errors = [p - m for m, p in rows]
        print(f"{band:>4} {len(rows):6d} {mean(observed):11.5f} {mean(predicted):11.5f}"
              f" {mean(errors):+8.5f} {mean(map(abs, errors)):8.5f}"
              f" {math.sqrt(mean(e*e for e in errors)):8.5f}"
              f" {100*mean(abs(p-m)/m for m,p in rows):6.2f}%")
    if destination:
        plot(groups, destination)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", type=Path)
    parser.add_argument("--predictions", type=Path, default=HERE / "losses-296.csv")
    parser.add_argument("--plot", type=Path, help="Draw all three bands with gnuplot in this directory")
    args = parser.parse_args()
    check(args.table, args.predictions, args.plot)
