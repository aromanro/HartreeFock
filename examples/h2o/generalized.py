"""Compare general and water-specific collisions on the same DLR transmission grid."""
import argparse
import csv
import io
from pathlib import Path
import subprocess

import numpy as np

import collisions
from compare import HERE, read, score


def check_published(rows):
    """Reproduce the original detector scores before comparing collision models."""
    with (HERE / 'collision-scores.csv').open(newline='') as source:
        published = list(csv.DictReader(source))
    if len(published) != len(rows):
        raise AssertionError('Expected one published water score per collision stage')
    for row, original in zip(rows, published):
        for name, value in original.items():
            result = row.get(name, '')
            # The original summary statistics have six decimal places.
            if isinstance(result, str):
                matches = result == value
            else:
                matches = np.isclose(result, float(value), rtol=0., atol=1.e-6)
            if not matches:
                raise AssertionError(f"Water {row['model']} {name}: {result} vs published {value}")


def compare(measured, predictions):
    x, water = collisions.spectra(measured, predictions)
    check_published(collisions.scores(x, water))
    general = read(predictions / 'generalized.csv',
                   'cm_inv,T_capture,T_state,T_mixed,T_mixed_composite_mu')
    if not np.array_equal(x, general[:, 0]):
        raise ValueError('Expected general-model samples at 1200–2000 cm^-1, step 1')
    models = collisions.MODELS
    rows = []
    for family, data, stages in [('water', water, models),
                                 ('general', general, (*models, 'mixed_composite_mu'))]:
        spectra = np.column_stack((water[:, 0], data[:, 1:]))
        for i, row in enumerate(score('bend', x, 1 - spectra, stages), 1):
            # Integrate each sign of the absorption residual separately.
            error = water[:, 0] - data[:, i]
            for name, part in [('excess', np.maximum(error, 0.)), ('deficit', np.minimum(error, 0.))]:
                row[name + '_cm_inv'] = np.sum(np.diff(x) * (part[1:] + part[:-1]) * .5)
            if family == 'general':
                # The dipole sensitivity check also uses the mixed water baseline.
                baseline = 3 if row['model'] == 'mixed_composite_mu' else i
                delta = 100 * (water[:, baseline] - data[:, i])
                peak = np.argmax(abs(delta))
                row.update(rms_difference_vs_water_pp=np.sqrt(np.mean(delta**2)),
                           largest_signed_difference_vs_water_pp=delta[peak],
                           largest_difference_cm_inv=x[peak] if delta[peak] else '')
            rows.append(dict(family=family, **row))
    return x, np.column_stack((water[:, 0], water[:, 3], general[:, 3])), rows


def draw(dest, x, transmission, rows):
    water, general = [r for r in rows if r['model'] == 'mixed']
    absorbed = 100 * (1 - transmission)
    residuals = absorbed[:, 1:] - absorbed[:, [0]]
    delta = absorbed[:, 2] - absorbed[:, 1]
    padding = max(abs(delta)) * .08 or 1.
    peak = general['largest_difference_cm_inv']
    effect = (f"Largest change   {general['largest_signed_difference_vs_water_pp']:+.3f} pp"
              f"   at   {peak} cm⁻¹" if peak else 'Identical at the saved precision')
    area = (f"Equivalent width (cm⁻¹)      DLR  {water['measured_area_cm_inv']:.2f}"
            f"      Water  {water['predicted_area_cm_inv']:.2f}"
            f"      General  {general['predicted_area_cm_inv']:.2f}")
    rms = (f"RMS error (pp)      Water  {water['rmse_pp']:.3f}"
           f"      General  {general['rmse_pp']:.3f}")
    observed = water['measured_peak_cm_inv']
    predicted = general['predicted_peak_cm_inv']
    label = 'Peak of both models' if predicted == water['predicted_peak_cm_inv'] else 'General model peak'
    buf = io.StringIO()
    np.savetxt(buf, np.column_stack((x, absorbed, residuals, delta)), fmt='%.13g')
    gp = '$data << EOD\n' + buf.getvalue() + 'EOD\n'
    gp += f"""
set encoding utf8
set term pngcairo size 1880,1440 font 'Segoe UI,17' noenhanced background '#ffffff'
set output 'generalized.png'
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
set style line 2 lc rgb '#a43272' lw 3.2 dt (5,3)
set style line 3 lc rgb '#304a9d' lw 2.8
set label 1 'Water vapor    /    Two collision models' at screen .044,.957 font 'Segoe UI Semibold,28' tc rgb '#102f45'
set label 2 '294.2 K     ·     3.013 mbar     ·     14.5677 m' at screen .960,.957 right font 'Segoe UI,18' tc rgb '#41596b'
set arrow 1 from screen .045,.905 to screen .082,.905 nohead ls 1
set label 3 'Measured (DLR)' at screen .093,.905 tc rgb '#00675e'
set arrow 2 from screen .245,.905 to screen .282,.905 nohead ls 2
set label 4 'Water model' at screen .293,.905 tc rgb '#8b2461'
set arrow 3 from screen .438,.905 to screen .475,.905 nohead ls 3
set label 5 'General model' at screen .486,.905 tc rgb '#264292'
set label 6 'State-dependent widths and line mixing' at screen .960,.905 right font 'Segoe UI,16' tc rgb '#41596b'
set arrow 4 from screen .044,.875 to screen .960,.875 nohead lw 1.5 lc rgb '#c2d2dd'
set label 7 'Bend    /    Incident light absorbed (%)' at screen .044,.837 font 'Segoe UI Semibold,21' tc rgb '#102f45'
set label 8 '{area}' at screen .960,.837 right font 'Segoe UI,16' tc rgb '#41596b'
set label 9 'Wavenumber (cm⁻¹)' at screen .517,.062 center font 'Segoe UI,17' tc rgb '#41596b'
set label 10 'Spherical MP2/aug-cc-pVTZ + ΔCCSD(T)/aug-cc-pVDZ     ·     8 cm⁻¹ Gaussian' at screen .044,.022 font 'Segoe UI,15' tc rgb '#41596b'
set label 11 'pp = percentage points of incident light' at screen .960,.022 right font 'Segoe UI,15' tc rgb '#41596b'
set tmargin at screen .793
set bmargin at screen .512
set yrange [{absorbed.min()-.35}:{1.16*absorbed.max()}]
set label 12 'Measured peak   {observed} cm⁻¹' at {observed},graph .945 center font 'Segoe UI Semibold,15' tc rgb '#00675e'
set label 13 '{label}   {predicted} cm⁻¹' at {predicted},graph .945 center font 'Segoe UI Semibold,15' tc rgb '#264292'
set ytics 5
plot $data using 1:2 with filledcurves y1=0 fc rgb '#d6efeb' fs solid 1 noborder, '' using 1:2 with lines ls 1, '' using 1:4 with lines ls 3, '' using 1:3 with lines ls 2
unset label
unset arrow
set label 1 'Prediction − measurement (pp)' at screen .044,.467 font 'Segoe UI Semibold,20' tc rgb '#102f45'
set label 2 '{rms}' at screen .960,.467 right font 'Segoe UI,16' tc rgb '#41596b'
set tmargin at screen .427
set bmargin at screen .292
set yrange [{residuals.min()-.8}:{residuals.max()+.8}]
plot $data using 1:6 with filledcurves y1=0 fc rgb '#e5e9f8' fs solid 1 noborder, '' using 1:6 with lines ls 3, '' using 1:5 with lines ls 2
unset label
set label 1 'General − water model (pp)' at screen .044,.247 font 'Segoe UI Semibold,20' tc rgb '#102f45'
set label 2 '{effect}' at screen .960,.247 right font 'Segoe UI,16' tc rgb '#41596b'
set tmargin at screen .207
set bmargin at screen .115
set format x '%.0f'
set yrange [{min(0.,delta.min())-padding}:{max(0.,delta.max())+padding}]
set ytics .4
plot $data using 1:7 with filledcurves y1=0 fc rgb '#dee3f8' fs solid 1 noborder, '' using 1:7 with lines ls 3
unset multiplot
unset output
"""
    subprocess.run(['gnuplot'], input=gp.encode('utf-8'), cwd=dest, check=True)


def main(measured, predictions, dest):
    x, transmission, rows = compare(measured, predictions)
    dest.mkdir(parents=True, exist_ok=True)
    with (dest / 'generalized-scores.csv').open('w', newline='') as fp:
        out = csv.DictWriter(fp, fieldnames=rows[-1].keys(), lineterminator='\n')
        out.writeheader()
        out.writerows(rows)
    draw(dest, x, transmission, rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('measured', type=Path, help='Directory produced by measurement.py')
    parser.add_argument('--predictions', type=Path, default=HERE,
                        help='Directory containing collisions.csv and generalized.csv')
    parser.add_argument('--dest', type=Path, default=HERE)
    args = parser.parse_args()
    main(args.measured, args.predictions, args.dest)
