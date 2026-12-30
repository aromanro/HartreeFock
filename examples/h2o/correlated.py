"""Compare collision moments with the same H2O optical lines and DLR transmission."""
import argparse
import csv
import io
from pathlib import Path
import subprocess

import numpy as np

import collisions
import generalized
from compare import HERE, read, score


def compare(measured, predictions, baselines):
    x, water = collisions.spectra(measured, baselines)
    generalized.check_published(collisions.scores(x, water))
    rhf = read(baselines / 'generalized.csv',
               'cm_inv,T_capture,T_state,T_mixed,T_mixed_composite_mu')
    new = read(predictions / 'correlated.csv',
               'cm_inv,T_mp2_state,T_mp2_mixed,T_composite_state,T_composite_mixed')
    if not all(np.array_equal(x, grid) for grid in (rhf[:, 0], new[:, 0])):
        raise ValueError('Expected every spectrum at 1200–2000 cm^-1 by 1 cm^-1')

    transmission = dict(dlr=water[:, 0], water_state=water[:, 2], water_mixed=water[:, 3],
                        rhf_state=rhf[:, 2], rhf_mixed=rhf[:, 3], rhf_mixed_field_mu=rhf[:, 4],
                        mp2_state=new[:, 1], mp2_mixed=new[:, 2],
                        composite_state=new[:, 3], composite_mixed=new[:, 4])
    models = list(transmission)[1:]
    # Do not clip instrumental noise in the DLR trace.
    if any(np.any((transmission[key] < 0) | (transmission[key] > 1)) for key in models):
        raise ValueError('Predicted transmission out of range')
    absorbed = 1 - np.column_stack(list(transmission.values()))
    rows = list(score('bend', x, absorbed, models))
    for i, row in enumerate(rows, 1):
        # Compare widths with widths, mixed spectra with mixed spectra.
        baseline = 'rhf_state' if row['model'].endswith('_state') else 'rhf_mixed'
        delta = 100 * (transmission[baseline] - transmission[row['model']])
        peak = np.argmax(abs(delta))
        error = absorbed[:, i] - absorbed[:, 0]
        for name, part in [('excess', np.maximum(error, 0.)), ('deficit', np.minimum(error, 0.))]:
            row[name + '_cm_inv'] = np.sum(np.diff(x) * (part[1:] + part[:-1]) * .5)
        row.update(reference=baseline, rms_change_pp=np.sqrt(np.mean(delta**2)),
                   largest_signed_change_pp=delta[peak],
                   largest_change_cm_inv=x[peak] if delta[peak] else '')
    return x, {key: 100 * (1 - y) for key, y in transmission.items()}, rows


def draw(dest, x, absorbed, rows):
    data = {row['model']: row for row in rows}
    old, full = data['rhf_mixed'], data['composite_mixed']
    observed, rhf, composite = [absorbed[k] for k in ('dlr', 'rhf_mixed', 'composite_mixed')]
    residuals = np.column_stack((rhf - observed, composite - observed))
    changes = np.column_stack([absorbed[k] - rhf for k in
                               ('water_mixed', 'mp2_mixed', 'composite_mixed')])
    padding = max(.01, np.max(abs(changes)) * .10)
    measured_peak = full['measured_peak_cm_inv']
    model_peak = full['predicted_peak_cm_inv']
    area = (f"Equivalent width (cm⁻¹)      DLR  {full['measured_area_cm_inv']:.2f}"
            f"      RHF  {old['predicted_area_cm_inv']:.2f}"
            f"      Composite  {full['predicted_area_cm_inv']:.2f}")
    rms = (f"RMS error (pp)      RHF  {old['rmse_pp']:.4f}"
           f"      Composite  {full['rmse_pp']:.4f}")
    buf = io.StringIO()
    np.savetxt(buf, np.column_stack((x, observed, rhf, composite, residuals, changes)), fmt='%.13g')
    gp = '$data << EOD\n' + buf.getvalue() + 'EOD\n'
    gp += f"""
set encoding utf8
set term pngcairo size 1880,1440 font 'Segoe UI,17' noenhanced background '#ffffff'
set output 'correlated.png'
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
set style line 2 lc rgb '#b85117' lw 3.1 dt (4,3)
set style line 3 lc rgb '#304a9d' lw 3
set style line 4 lc rgb '#a43272' lw 3 dt (5,3)
set style line 5 lc rgb '#238189' lw 2.6
set label 1 'Water vapor    /    Collision moments' at screen .044,.957 font 'Segoe UI Semibold,28' tc rgb '#102f45'
set label 2 '294.2 K     ·     3.013 mbar     ·     14.5677 m' at screen .960,.957 right font 'Segoe UI,18' tc rgb '#41596b'
set arrow 1 from screen .045,.905 to screen .082,.905 nohead ls 1
set label 3 'Measured (DLR)' at screen .093,.905 tc rgb '#00675e'
set arrow 2 from screen .245,.905 to screen .282,.905 nohead ls 2
set label 4 'RHF' at screen .293,.905 tc rgb '#a0420f'
set arrow 3 from screen .374,.905 to screen .411,.905 nohead ls 3
set label 5 'Composite' at screen .422,.905 tc rgb '#264292'
set label 6 'Same VCI lines     ·     State widths and line mixing' at screen .960,.905 right font 'Segoe UI,16' tc rgb '#41596b'
set arrow 4 from screen .044,.875 to screen .960,.875 nohead lw 1.5 lc rgb '#c2d2dd'
set label 7 'Bend    /    Incident light absorbed (%)' at screen .044,.837 font 'Segoe UI Semibold,21' tc rgb '#102f45'
set label 8 '{area}' at screen .960,.837 right font 'Segoe UI,16' tc rgb '#41596b'
set label 9 'Wavenumber (cm⁻¹)' at screen .517,.062 center font 'Segoe UI,17' tc rgb '#41596b'
set label 10 'Composite = MP2/aug-cc-pVTZ + ΔCCSD(T)/aug-cc-pVDZ     ·     8 cm⁻¹ Gaussian' at screen .044,.022 font 'Segoe UI,15' tc rgb '#41596b'
set label 11 'pp = percentage points of incident light' at screen .960,.022 right font 'Segoe UI,15' tc rgb '#41596b'
set tmargin at screen .793
set bmargin at screen .512
set yrange [{observed.min()-.35}:{1.18*max(observed.max(),rhf.max(),composite.max())}]
set label 12 'Measured peak   {measured_peak} cm⁻¹' at {measured_peak},graph .945 center font 'Segoe UI Semibold,15' tc rgb '#00675e'
set label 13 'Composite peak   {model_peak} cm⁻¹' at {model_peak},graph .945 center font 'Segoe UI Semibold,15' tc rgb '#264292'
set ytics 5
plot $data using 1:2 with filledcurves y1=0 fc rgb '#d6efeb' fs solid 1 noborder, '' using 1:2 with lines ls 1, '' using 1:3 with lines ls 2, '' using 1:4 with lines ls 3
unset label
unset arrow
set label 1 'Prediction − measurement (pp)' at screen .044,.467 font 'Segoe UI Semibold,20' tc rgb '#102f45'
set label 2 '{rms}' at screen .960,.467 right font 'Segoe UI,16' tc rgb '#41596b'
set tmargin at screen .427
set bmargin at screen .292
set yrange [{residuals.min()-.8}:{residuals.max()+.8}]
plot $data using 1:6 with filledcurves y1=0 fc rgb '#e5e9f8' fs solid 1 noborder, '' using 1:5 with lines ls 2, '' using 1:6 with lines ls 3
unset label
set label 1 'Change from RHF (pp)' at screen .044,.247 font 'Segoe UI Semibold,20' tc rgb '#102f45'
set arrow 1 from screen .420,.247 to screen .456,.247 nohead ls 5
set label 2 'MP2' at screen .467,.247 tc rgb '#186571'
set arrow 2 from screen .558,.247 to screen .594,.247 nohead ls 3
set label 3 'Composite' at screen .605,.247 tc rgb '#264292'
set arrow 3 from screen .747,.247 to screen .783,.247 nohead ls 4
set label 4 'Water model' at screen .794,.247 tc rgb '#8b2461'
set tmargin at screen .207
set bmargin at screen .115
set format x '%.0f'
set yrange [{changes.min()-padding}:{changes.max()+padding}]
set ytics .4
plot $data using 1:8 with lines ls 5, '' using 1:9 with lines ls 3, '' using 1:7 with lines ls 4
unset multiplot
unset output
"""
    subprocess.run(['gnuplot'], input=gp.encode('utf-8'), cwd=dest, check=True)


def main(measured, predictions, baselines, dest):
    x, absorbed, rows = compare(measured, predictions, baselines)
    dest.mkdir(parents=True, exist_ok=True)
    with (dest / 'correlated-scores.csv').open('w', newline='') as fp:
        writer = csv.DictWriter(fp, fieldnames=rows[0].keys(), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    draw(dest, x, absorbed, rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('measured', type=Path, help='Directory produced by measurement.py')
    parser.add_argument('--predictions', type=Path, default=HERE, help='Directory with correlated.csv')
    parser.add_argument('--baselines', type=Path, default=HERE, help='Directory with collisions.csv and generalized.csv')
    parser.add_argument('--dest', type=Path, default=HERE)
    args = parser.parse_args()
    main(args.measured, args.predictions, args.baselines, args.dest)
