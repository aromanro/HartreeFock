"""Compare the two published cell lengths with the SAME molecular calculation.

Use the 0.01 cm^-1 work files made by dz_correction.py (or full_zeta.py
with --previous-only). No line list, scale factor or baseline is inferred
from the observation. Requires NumPy and gnuplot with pngcairo.
"""
import argparse
import io
from pathlib import Path

import numpy as np

import cell
from compare import WINDOWS, render

# Independently specified by Dammann et al. and the DTU instrument drawing.
PATHS = {'paper_cm': .3028, 'cell_mm': .03028}
REGIONS = [*WINDOWS[1:], (4600, 5400, 'Weak bands near 2 µm')]


def compare(work, archive, dest, previous_only=False):
    x, observed = cell.measured(archive)
    dest.mkdir(parents=True, exist_ok=True)
    models, linear, errors = {}, {}, {}
    for model in (['full_cc'] if previous_only else ['full_cc', 'dz_cc']):
        for label, path in PATHS.items():
            name = model+'_'+label
            models[name], linear[name], errors[name] = cell.predict(work, model, x, path_m=path)
        np.testing.assert_allclose(linear[model+'_paper_cm'], 10*linear[model+'_cell_mm'],
                                   rtol=1e-10, atol=1e-10)
        if np.any(models[model+'_paper_cm'] > models[model+'_cell_mm']+1e-8):
            raise ValueError('Transmission increased with column')
    cell.write_scores(dest / 'path-scores.csv', x, observed, models, linear, errors)
    # Isolate the length effect on the earlier published calculation.
    draw(dest, x, 1-observed, 1-models['full_cc_paper_cm'], 1-models['full_cc_cell_mm'])


def draw(dest, x, observed, long_path, short_path):
    gp = f"""
set encoding utf8
set term pngcairo size 1700,1430 font 'Segoe UI,17' noenhanced background '#ffffff'
set output 'path-comparison.png'
set multiplot
set key off
set border 1 lc rgb '#acbecd' lw 1.5
set tics scale 0 nomirror textcolor rgb '#41596b' font 'Segoe UI,15'
set grid ytics back lc rgb '#dce5eb'
set lmargin at screen .085
set rmargin at screen .957
set label 1 'CO₂ absorption    /    Effect of the optical path' at screen .049,.953 font 'Segoe UI Semibold,26' tc rgb '#102f45'
set label 2 '{cell.TEMPERATURE:g} K    ·    {cell.PRESSURE_PA/1e5:g} bar    ·    Pure CO₂' at screen .957,.951 right tc rgb '#41596b'
set arrow 1 from screen .086,.897 to screen .121,.897 nohead lw 5 lc rgb '#007a76'
set label 3 'Measured, Dammann et al. (2024)' at screen .13,.897 tc rgb '#006f6c'
set arrow 2 from screen .427,.897 to screen .462,.897 nohead lw 4 dt (7,4) lc rgb '#cf531d'
set label 4 '30.28 cm    ·    Paper' at screen .471,.897 tc rgb '#ac4110'
set arrow 3 from screen .69,.897 to screen .725,.897 nohead lw 5 lc rgb '#2d4d93'
set label 5 '30.28 mm    ·    Cell design' at screen .734,.897 tc rgb '#23478d'
set label 6 'Wavenumber (cm⁻¹)' at screen .957,.065 right tc rgb '#41596b' font 'Segoe UI,15'
set label 7 'Both predictions use full MP2/aug-cc-pVTZ with the previous 6-31+G* correction. Only the gas path changes.' at screen .049,.026 tc rgb '#41596b' font 'Segoe UI,15'
"""
    for i, (lo, hi, title) in enumerate(REGIONS):
        use = (x >= lo) & (x <= hi)
        y = np.stack([observed, long_path, short_path])[:, use]
        area = ((y[:, 1:] + y[:, :-1]) * np.diff(x[use]) * .5).sum(axis=1)
        detail = f'Area (cm⁻¹)      Measured  {area[0]:.2f}        Paper  {area[1]:.2f}        Cell design  {area[2]:.2f}'
        table = io.StringIO()
        np.savetxt(table, np.column_stack([x[use], y.T]), fmt='%.10g')
        top = .804 - .262*i
        ymax = 1 if i < 2 else .6
        gp += f"""
set label 8 '{title}' at screen .085,{top+.035} font 'Segoe UI Semibold,21' tc rgb '#102f45'
set label 9 '{detail}' at screen .957,{top+.035} right font 'Segoe UI,15' tc rgb '#41596b'
set tmargin at screen {top}
set bmargin at screen {top-.166}
set xrange [{lo}:{hi}]
set ytics 0,{25 if i < 2 else 15},{100*ymax}
set yrange [-1:{100*ymax+2}]
set format y '%g%%'
set xtics {lo},{[20, 25, 50][i]},{hi}
$band{i} << EOD
{table.getvalue()}EOD
plot $band{i} using 1:(100*$2) with filledcurves y1=0 fc rgb '#d5efeb' fs solid 1 noborder, \
 '' using 1:(100*$2) with lines lc rgb '#007a76' lw 3, \
 '' using 1:(100*$4) with lines lc rgb '#2d4d93' lw 3.6, \
 '' using 1:(100*$3) with lines lc rgb '#cf531d' lw 3 dt (7,4)
unset label
unset arrow
"""
    render(dest, gp + 'unset multiplot\nunset output\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('work', type=Path)
    parser.add_argument('archive', type=Path)
    parser.add_argument('dest', type=Path)
    parser.add_argument('--previous-only', action='store_true')
    args = parser.parse_args()
    compare(args.work, args.archive, args.dest, args.previous_only)
