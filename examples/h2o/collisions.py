"""Compare H2O collision models on the measured DLR bend grid without alignment."""
import argparse
import csv
import io
from pathlib import Path
import subprocess

import numpy as np

from compare import HERE, read, score


MODELS = ('capture', 'state', 'mixed')


def spectra(measured, predictions):
    ref = read(measured / 'bend.csv', 'cm_inv,T')
    pred = read(predictions / 'collisions.csv', 'cm_inv,T_capture,T_state,T_mixed')
    x = np.arange(1200, 2001)
    if not np.array_equal(ref[:, 0], x) or not np.array_equal(pred[:, 0], x):
        raise ValueError('Expected DLR and computed transmission at 1200–2000 cm^-1, step 1')
    return x, np.column_stack((ref[:, 1], pred[:, 1:]))


def scores(x, transmission):
    rows = list(score('bend', x, 1 - transmission, MODELS))
    for i in range(1, len(rows)):
        # Positive changes mean more light absorbed. Take differences before
        # rounding either spectrum or its integrated area for the report.
        change = transmission[:, i] - transmission[:, i+1]
        peak = np.argmax(abs(change))
        rows[i].update(change_from=MODELS[i-1],
                       change_rms_pp=100*np.sqrt(np.mean(change**2)),
                       change_mae_pp=100*np.mean(abs(change)),
                       change_area_cm_inv=np.sum(np.diff(x)*(change[1:]+change[:-1])*.5),
                       max_abs_change_pp=100*abs(change[peak]),
                       signed_change_at_max_pp=100*change[peak],
                       max_abs_change_cm_inv=x[peak] if change[peak] else '')
    return rows


def draw(dest, x, transmission, rows):
    absorbed = 100*(1 - transmission)
    residuals = 100*(transmission[:, [0]] - transmission[:, 1:])
    delta = 100*(transmission[:, 2] - transmission[:, 3])
    peak = np.max(abs(delta))
    # Keep very small changes legible without altering the scored units.
    exponent = int(np.floor(np.log10(peak))) if 0 < peak < .01 else 0
    scale = 10.**exponent
    unit = 'pp' if not exponent else '×10' + str(exponent).translate(
        str.maketrans('-0123456789', '⁻⁰¹²³⁴⁵⁶⁷⁸⁹')) + ' pp'
    if peak:
        effect = (f"Most affected sample   {rows[-1]['max_abs_change_cm_inv']} cm⁻¹"
                  f"     ·     {rows[-1]['signed_change_at_max_pp']/scale:+.3g} {unit}")
    else:
        effect = 'No change at the saved precision'
    limit = np.ceil(peak / scale * 100) / 100 if peak else 1.
    area = f"Equivalent width (cm⁻¹)      DLR  {rows[0]['measured_area_cm_inv']:.2f}"
    rms = 'RMS error (pp)'
    for row, name in zip(rows, ['Capture', 'State', 'Mixed']):
        area += f"      {name}  {row['predicted_area_cm_inv']:.2f}"
        rms += f"      {name}  {row['rmse_pp']:.3f}"
    buf = io.StringIO()
    np.savetxt(buf, np.column_stack((x, absorbed, residuals, delta/scale)), fmt='%.13g')
    gp = '$data << EOD\n' + buf.getvalue() + 'EOD\n'
    gp += f"""
set encoding utf8
set term pngcairo size 1880,1470 font 'Segoe UI,17' noenhanced background '#ffffff'
set output 'collisions.png'
set multiplot
set key off
set border 0
set lmargin at screen .075
set rmargin at screen .960
set xrange [1200:2000]
set xtics 1200,50,2000
set format x ''
set tics scale 0 nomirror textcolor rgb '#41596b' font 'Segoe UI,15'
set grid xtics ytics back lc rgb '#dce5eb' dt 1 lw 1
set xzeroaxis lc rgb '#a2b3c0' lw 1.5
set style line 1 lc rgb '#08776e' lw 2.8
set style line 2 lc rgb '#b85117' lw 2.6
set style line 3 lc rgb '#304a9d' lw 3.1 dt (4,3)
set style line 4 lc rgb '#a43272' lw 2.8
set label 1 'Water vapor    /    Pressure broadening and line mixing' at screen .044,.957 font 'Segoe UI Semibold,27' tc rgb '#102f45'
set label 2 '294.2 K     ·     3.013 mbar     ·     14.5677 m' at screen .960,.957 right font 'Segoe UI,18' tc rgb '#41596b'
set arrow 1 from screen .045,.905 to screen .082,.905 nohead ls 1
set label 3 'Measured (DLR)' at screen .093,.905 tc rgb '#00675e'
set arrow 2 from screen .254,.905 to screen .291,.905 nohead ls 2
set label 4 'Capture width' at screen .302,.905 tc rgb '#a0420f'
set arrow 3 from screen .469,.905 to screen .506,.905 nohead ls 3
set label 5 'State-dependent widths' at screen .517,.905 tc rgb '#264292'
set arrow 4 from screen .750,.905 to screen .787,.905 nohead ls 4
set label 6 'With line mixing' at screen .798,.905 tc rgb '#8b2461'
set arrow 5 from screen .044,.875 to screen .960,.875 nohead lw 1.5 lc rgb '#c2d2dd'
set label 7 'Bend    /    Incident light absorbed (%)' at screen .044,.837 font 'Segoe UI Semibold,21' tc rgb '#102f45'
set label 8 '{area}' at screen .960,.837 right font 'Segoe UI,16' tc rgb '#41596b'
set label 9 'Wavenumber (cm⁻¹)' at screen .517,.062 center font 'Segoe UI,17' tc rgb '#41596b'
set label 10 'Spherical MP2/aug-cc-pVTZ + ΔCCSD(T)/aug-cc-pVDZ     ·     8 cm⁻¹ Gaussian' at screen .044,.022 font 'Segoe UI,15' tc rgb '#41596b'
set label 11 'pp = percentage points of incident light' at screen .960,.022 right font 'Segoe UI,15' tc rgb '#41596b'
set tmargin at screen .793
set bmargin at screen .516
set yrange [{-.02*absorbed.max()}:{1.05*absorbed.max()}]
plot $data using 1:2 with filledcurves y1=0 fc rgb '#d6efeb' fs solid 1 noborder, '' using 1:2 with lines ls 1, '' using 1:3 with lines ls 2, '' using 1:5 with lines ls 4, '' using 1:4 with lines ls 3
unset label
unset arrow
set label 1 'Prediction − measurement (pp)' at screen .044,.470 font 'Segoe UI Semibold,20' tc rgb '#102f45'
set label 2 '{rms}' at screen .960,.470 right font 'Segoe UI,16' tc rgb '#41596b'
set tmargin at screen .431
set bmargin at screen .292
set yrange [{min(0., residuals.min())-0.8}:{max(0., residuals.max())+0.8}]
plot $data using 1:6 with lines ls 2, '' using 1:8 with lines ls 4, '' using 1:7 with lines ls 3
unset label
set label 1 'Mixing alone    /    Mixed − state-dependent ({unit})' at screen .044,.247 font 'Segoe UI Semibold,20' tc rgb '#102f45'
set label 2 '{effect}' at screen .960,.247 right font 'Segoe UI,16' tc rgb '#41596b'
set tmargin at screen .208
set bmargin at screen .115
set format x '%.0f'
set yrange [{-1.05*limit}:{1.05*limit}]
set ytics {-limit},{limit},{limit}
plot $data using 1:9 with filledcurves y1=0 fc rgb '#f5ddeb' fs solid 1 noborder, '' using 1:9 with lines ls 4
unset multiplot
unset output
"""
    subprocess.run(['gnuplot'], input=gp.encode('utf-8'), cwd=dest, check=True)


def main(measured, predictions, dest):
    x, transmission = spectra(measured, predictions)
    rows = scores(x, transmission)
    dest.mkdir(parents=True, exist_ok=True)
    with (dest / 'collision-scores.csv').open('w', newline='') as fp:
        out = csv.DictWriter(fp, fieldnames=rows[-1].keys(), lineterminator='\n')
        out.writeheader()
        out.writerows(rows)
    draw(dest, x, transmission, rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('measured', type=Path, help='Directory produced by measurement.py')
    parser.add_argument('--predictions', type=Path, default=HERE)
    parser.add_argument('--dest', type=Path, default=HERE)
    args = parser.parse_args()
    main(args.measured, args.predictions, args.dest)
