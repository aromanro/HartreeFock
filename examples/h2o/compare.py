"""Compare saved spherical H2O predictions with DLR and NIST/EPA measurements."""
import argparse
import csv
import io
from pathlib import Path
import subprocess

import numpy as np


HERE = Path(__file__).resolve().parent
MODELS = ('mp2', 'composite')


def read(path, header):
    with path.open(encoding='utf-8-sig') as source:
        if source.readline().strip() != header:
            raise ValueError(f'Expected {header} in {path}')
        data = np.loadtxt(source, delimiter=',', ndmin=2)
    if data.shape[1] != len(header.split(',')) or not np.isfinite(data).all():
        raise ValueError(f'Invalid spectrum in {path}')
    return data


def spectra(measured, predictions, band, *, prefix='', models=MODELS):
    bend = band == 'bend'
    grid = np.arange(1200, 2001) if bend else np.arange(3202, 3899, 4)
    ref = read(measured / (band + '.csv'), 'cm_inv,T' if bend else 'cm_inv,absorbance')
    unit = 'T' if bend else 'I'
    pred = read(predictions / (prefix + band + '.csv'),
                'cm_inv,' + ','.join(f'{unit}_{model}' for model in models))
    ref = ref[(ref[:, 0] >= grid[0]) & (ref[:, 0] <= grid[-1])]
    if not np.array_equal(grid, ref[:, 0]) or not np.array_equal(grid, pred[:, 0]):
        raise ValueError(f'Expected both {band} spectra on the original comparison grid')
    y = np.column_stack((ref[:, 1], pred[:, 1:]))
    if bend:
        y = 1 - y
    else:
        if np.any(y.max(axis=0) <= 0):
            raise ValueError('Each stretch trace needs a positive peak')
        y /= y.max(axis=0)
    return grid, y


def score(band, x, y, models=MODELS):
    area = np.sum(np.diff(x)[:, None] * (y[1:] + y[:-1]) * .5, axis=0)
    peak = y.argmax(axis=0)
    for i, model in enumerate(models, 1):
        diff = 100 * (y[:, i] - y[:, 0])
        yield dict(band=band, model=model, scale='absorbed' if band == 'bend' else 'peak_normalized',
                   samples=len(x), rmse_pp=round(np.sqrt(np.mean(diff**2)), 6),
                   mae_pp=round(np.mean(abs(diff)), 6),
                   measured_area_cm_inv=round(area[0], 6), predicted_area_cm_inv=round(area[i], 6),
                   measured_peak_cm_inv=x[peak[0]], predicted_peak_cm_inv=x[peak[i]],
                   measured_peak_pct=round(100*y[peak[0], 0], 6),
                   predicted_peak_pct=round(100*y[peak[i], i], 6),
                   predicted_at_measured_peak_pct=round(100*y[peak[0], i], 6))


def draw(dest, bands, scores, *, coupled=False, herman_wallis=False, coupled_top=False):
    if coupled_top:
        output = "coupled-top.png"
        title = "Water vapor with the general top solver"
        context = "Same electronic surfaces"
        left_model, right_model = "First-order Herman–Wallis", "Coupled rotation and vibration with Coriolis"
        labels = ("First order", "Coupled")
    elif herman_wallis:
        output = "hw-comparison.png"
        title = "Water vapor with the general rotational model"
        context = "Equilibrium rotor"
        left_model, right_model = "Fixed dipoles", "Herman–Wallis intensity correction"
        labels = ("Fixed dipoles", "Herman–Wallis")
    elif coupled:
        output = "coupled.png"
        title = "Water vapor with rotation–vibration coupling"
        context = "Bend with state widths only"
        left_model, right_model = "Independent rotors", "Coupled rotation and vibration"
        labels = ("Independent", "Coupled")
    else:
        output = "comparison.png"
        title = "Infrared absorption of water vapor"
        context = "Spherical basis sets"
        left_model, right_model = "MP2/aug-cc-pVTZ", "MP2/aug-cc-pVTZ + ΔCCSD(T)/aug-cc-pVDZ"
        labels = ("MP2", "MP2 + correction")
    gp = f"""
set encoding utf8
set term pngcairo size 1900,1330 font 'Segoe UI,17' noenhanced background '#ffffff'
set output '{output}'
set multiplot
set key off
set border 1 lc rgb '#aebfcd' lw 1.5
set tics scale 0 nomirror textcolor rgb '#41596b' font 'Segoe UI,15'
set grid ytics back lc rgb '#dce5eb'
set style line 1 lc rgb '#08776e' lw 2.8
set style line 2 lc rgb '#b85117' lw 2.7
set style line 3 lc rgb '#344da1' lw 2.7
set label 1 '{title}' at screen .043,.953 font 'Segoe UI Semibold,29' tc rgb '#102f45'
set label 2 '{context}     ·     8 cm⁻¹ resolution' at screen .963,.953 right font 'Segoe UI,18' tc rgb '#41596b'
set arrow 1 from screen .045,.897 to screen .082,.897 nohead ls 1
set label 3 'Measured' at screen .093,.897 tc rgb '#00675e'
set arrow 2 from screen .263,.897 to screen .300,.897 nohead ls 2
set label 4 '{left_model}' at screen .311,.897 tc rgb '#a0420f'
set arrow 3 from screen .542,.897 to screen .579,.897 nohead ls 3
set label 5 '{right_model}' at screen .590,.897 tc rgb '#264292'
set arrow 4 from screen .043,.863 to screen .963,.863 nohead lw 1.5 lc rgb '#c2d2dd'
set label 6 'Wavenumber (cm⁻¹)' at screen .51,.028 center font 'Segoe UI,17' tc rgb '#41596b'
"""
    for band, (x, y) in bands.items():
        bend = band == 'bend'
        buf = io.StringIO()
        np.savetxt(buf, np.column_stack((x, 100*y)), fmt='%.10g')
        gp += '$data << EOD\n' + buf.getvalue() + 'EOD\n'
        title = ('Bend    /    Incident light absorbed (%)' if bend else
                 'Stretches    /    Percent of each spectrum’s peak')
        context = ('DLR     ·     294.2 K     ·     3.013 mbar     ·     14.5677 m' if bend else
                   'NIST/EPA     ·     Absorbance compared with optically thin intensity')
        left, right = (1200, 2000) if bend else (3200, 3900)
        top = .732 if bend else .337
        step = 5 if bend else 25
        ymax = step * np.ceil(100*y.max()/step)
        gp += f"""
set label 7 '{title}' at screen .043,{top+.085} font 'Segoe UI Semibold,21' tc rgb '#102f45'
set label 8 '{context}' at screen .963,{top+.085} right font 'Segoe UI,16' tc rgb '#41596b'
set tmargin at screen {top}
set bmargin at screen {top-.245}
set yrange [{-.02*ymax}:{1.04*ymax}]
set ytics 0,{step},{ymax}
set xrange [{left}:{right}]
set xtics {left},100,{right}
"""
        for i, row in enumerate(scores[band]):
            lo, hi = (.070, .481) if i == 0 else (.552, .963)
            label, color = labels[i], ('#a0420f', '#264292')[i]
            stats = f"RMS error   {row['rmse_pp']:.2f} pp"
            if bend:
                stats += f"      ·      Area   {row['predicted_area_cm_inv']:.2f} vs {row['measured_area_cm_inv']:.2f} cm⁻¹ measured"
            gp += f"""
set lmargin at screen {lo}
set rmargin at screen {hi}
set label 9 '{label}' at screen {lo},{top+.036} font 'Segoe UI Semibold,16' tc rgb '{color}'
set label 10 '{stats}' at screen {hi},{top+.036} right font 'Segoe UI,15' tc rgb '#41596b'
plot $data using 1:2 with filledcurves y1=0 fc rgb '#d6efeb' fs solid 1 noborder, '' using 1:2 with lines ls 1, '' using 1:{i+3} with lines ls {i+2}
unset label
unset arrow
"""
    gp += 'unset multiplot\nunset output\n'
    subprocess.run(['gnuplot'], input=gp.encode('utf-8'), cwd=dest, check=True)


def main(measured, predictions, dest):
    dest.mkdir(parents=True, exist_ok=True)
    bands = {name: spectra(measured, predictions, name) for name in ('bend', 'stretch')}
    scores = {name: list(score(name, *data)) for name, data in bands.items()}
    with (dest / 'scores.csv').open('w', newline='') as fp:
        out = csv.DictWriter(fp, fieldnames=scores['bend'][0].keys(), lineterminator='\n')
        out.writeheader()
        for rows in scores.values():
            out.writerows(rows)
    draw(dest, bands, scores)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('measured', type=Path, help='Directory produced by measurement.py with --nist')
    parser.add_argument('--predictions', type=Path, default=HERE)
    parser.add_argument('--dest', type=Path, default=HERE)
    args = parser.parse_args()
    main(args.measured, args.predictions, args.dest)
