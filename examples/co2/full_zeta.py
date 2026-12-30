"""Compare full and hybrid MP2/aug-cc-pVTZ CO2 spectra.

Supply the Release hartreefock_co2 binary, the Dammann et al. supplementary
ZIP and an output directory. With --nist, also compare the NIST/EPA bend.
Requires NumPy and gnuplot with pngcairo.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import io
import math
from pathlib import Path
import subprocess

import numpy as np

import cell
from compare import HERE, WINDOWS, reference, render
import triple_zeta as hybrid
from triple_zeta import rows

FULL = HERE / 'mp2-avtz-full.field'
DELTA = HERE / 'ccsd-t-minus-mp2-631plus-avtz.field'
CASES = {'mp2': hybrid.CASES['mp2'], 'mp2_tz': hybrid.CASES['mp2_tz'],
         'full': (FULL, '-'), 'diffuse_tz': hybrid.CASES['diffuse_tz'],
         'full_cc': (FULL, DELTA)}
PAIRS = [('mp2_tz', 'full', 'MP2'), ('diffuse_tz', 'full_cc', 'MP2 + ΔCCSD(T) / 6-31+G*')]


def check_fields():
    hybrid.check_fields()
    if (not FULL.read_text().startswith('CO2-mp2-v1 ') or
            not DELTA.read_text().startswith('CO2-delta-mu-v1 ')):
        raise ValueError('Expected full MP2 and potential plus dipole correction')
    old, full, old_delta, delta = (np.loadtxt(path, skiprows=1)
                                   for path in (hybrid.TZ, FULL, hybrid.DELTA, DELTA))
    if (full.shape != (24,) or delta.shape != (24,) or not np.isfinite([full, delta]).all()
            or full[-1] != 0 or abs(delta[0]-full[0]) > 1e-8):
        raise ValueError('Expected correction centered at the MP2 minimum')
    # First element is R. Check the two groups independently, without
    # assuming identical finite-difference curvatures in the two runs.
    potential = [1, 2, 4, 5, 6, 13, 14, 15, 21]
    dipole = [*range(7, 12), *range(16, 21)]
    for group in (potential, dipole):
        if (np.array_equal(old[1:][group], full[1:][group]) or
                np.array_equal(old_delta[1:][group], delta[1:][group]) or not delta[1:][group].any()):
            raise ValueError('Missing fresh higher derivatives or dipoles')


def compute(exe, work, jobs, with_bend):
    check_fields()
    dispersion, = rows(HERE / 'cell-dispersion.csv')
    width = cell.collision_width(float(dispersion['c6_au']))
    print(f'Fixed self HWHM {width:.8g} cm^-1/atm', flush=True)
    grid = work / 'fine-grid.txt'
    n = round((cell.STOP-cell.START)/cell.STEP)
    np.savetxt(grid, cell.START + np.arange(n+1)*cell.STEP, fmt='%.2f')

    def run(name):
        base, correction = CASES[name]
        prefix = work / name
        with prefix.with_suffix('.log').open('w') as log:
            subprocess.run([exe, 'diagnose', base, prefix, correction], stderr=log, check=True)
            # Zero instrument width here. cell.predict applies the FTIR
            # response to the transmitted intensity after saturation.
            subprocess.run([exe, 'spectrum', base, prefix, correction, str(cell.TEMPERATURE), '0',
                            str(cell.PRESSURE_PA/cell.ATM_PA), str(width), str(cell.COLUMN),
                            '--grid', grid], stderr=log, check=True)
            if with_bend:
                subprocess.run([exe, 'spectrum', base, work / ('nist-'+name), correction,
                                '296', '8'], stderr=log, check=True)
        print(f'{name} finished', flush=True)

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(run, CASES))


def diagnostics(work, dest):
    previous = {(r['model'], r['band']): r for r in rows(HERE / 'tz-bands.csv')}
    with (dest / 'full-harmonic.csv').open('w', newline='') as h, \
            (dest / 'full-bands.csv').open('w', newline='') as b:
        modes, bands = (csv.writer(f, lineterminator='\n') for f in (h, b))
        keys = ['isotope', 'r_A', 'bend_quadratic_au', 'bend_x_cm', 'bend_y_cm', 'sym_cm', 'asym_cm']
        modes.writerow(['model', *keys, 'B_e_cm'])
        bands.writerow(['model', 'isotope', 'band', 'harmonic_ordered_cm', 'vci7_cm', 'vci8_cm',
                        'vci7_km_mol', 'vci8_km_mol', 'vci8_minus_harmonic_cm', 'vci8_minus_vci7_cm'])
        for name in CASES:
            rotors = {r['isotope']: r for r in rows(work / f'{name}-rotors.csv')}
            if (set(rotors) != {'626', '636', '628', '627'} or
                    not math.isclose(sum(float(r['fraction']) for r in rotors.values()), 1.)):
                raise ValueError(f'Incomplete isotopic mixture for {name}')
            m, = [r for r in rows(work / f'{name}-harmonic.csv') if float(r['bend_scale']) == 1]
            if m['bend_x_cm'] != m['bend_y_cm'] or m['r_A'] != rotors['626']['r_A']:
                raise ValueError(f'Inconsistent modes or geometry for {name}')
            modes.writerow([name, *(m[k] for k in keys), rotors['626']['B_e']])
            cold = {(int(r['cutoff']), r['band']): r for r in rows(work / f'{name}-bands.csv')
                    if r['isotope'] == '626'}
            diag = {r['band']: r for r in rows(work / f'{name}-bend.csv')}
            for label in ('bend', 'asym', 'dyad1', 'dyad2', 'low', 'high'):
                r = diag[label]
                p, q = (float(cold[n, label]['cm_inv']) for n in (7, 8))
                if not (p > 0 and abs(q-p) < 1 and abs(float(r['vci_cm'])-q) < 1e-7):
                    raise ValueError(f'Inconsistent VCI assignment for {name} {label}')
                for n in (7, 8):
                    area = float(cold[n, label]['km_mol'])
                    if not (0 <= area < 1e-10 if label.startswith('dyad') else 0 < area < math.inf):
                        raise ValueError(f'Unexpected strength for {name} {label}')
                    if name in hybrid.CASES:
                        old = previous[name, label]
                        if not (abs(float(old[f'vci{n}_cm'])-float(cold[n, label]['cm_inv'])) < 1e-6
                                and abs(float(old[f'vci{n}_km_mol'])-area) < 1e-6):
                            raise ValueError(f'Changed control for {name} {label} VCI{n}')
                bands.writerow([name, '626', label, r['harmonic_ordered_cm'], p, q,
                                cold[7, label]['km_mol'], cold[8, label]['km_mol'],
                                r['anharmonic_cm'], f'{q-p:.10g}'])


def compare(dest, archive):
    work = dest / 'full-work'
    diagnostics(work, dest)
    x, observed = cell.measured(archive)
    models, linear, errors = {}, {}, {}
    for name in CASES:
        models[name], linear[name], errors[name] = cell.predict(work, name, x)
    cell.write_scores(dest / 'full-scores.csv', x, observed, models, linear, errors)
    use = (x >= 1900) & (x <= 6600)
    np.savetxt(dest / 'full-predictions.csv', np.column_stack([x, *models.values()])[use],
               fmt='%.10g', delimiter=',', comments='',
               header=','.join(['cm_inv', *('T_'+m for m in models)]))
    for filename, (old, new, method) in zip(('mp2', 'cc'), PAIRS):
        panels = [(region, 1-observed, 1-models[old], 1-models[new]) for region in WINDOWS[1:]]
        draw(dest, filename, x, panels, 'CO₂ absorption    /    '+method)


def bend(dest, jcamp):
    # The NIST trace lacks the absolute column. Only the shape comparison
    # divides each series by its own peak, after recording raw predictions.
    observed = reference(jcamp)
    lo, hi, _ = WINDOWS[0]
    x = np.array(sorted(k for k in observed if lo <= k <= hi))
    y = np.array([observed[k] for k in x])
    if not np.isfinite(y).all() or y.max() <= 0:
        raise ValueError('Invalid NIST/EPA bend')
    y /= y.max()
    raw, norm = {}, {}
    with (dest / 'full-bend-scores.csv').open('w', newline='') as fp:
        table = csv.writer(fp, lineterminator='\n')
        table.writerow(['model', 'samples', 'rms_percent_of_peak'])
        for name in CASES:
            work = dest / 'full-work'
            a, b = (rows(work / f'{prefix}{name}-bands.csv') for prefix in ('nist-', ''))
            if len(a) != len(b) or any(
                    any(u[k] != v[k] for k in ('isotope', 'band', 'cutoff')) or
                    any(not abs(float(u[k])-float(v[k])) < 1e-7 for k in ('cm_inv', 'km_mol'))
                    for u, v in zip(a, b)):
                raise ValueError(f'Cold bands changed between measurements for {name}')
            values = {float(r['cm_inv']): float(r['km_mol_per_cm_inv'])
                      for r in rows(work / f'nist-{name}-spectrum.csv')}
            v = np.array([values[k] for k in x])
            if values.keys() != observed.keys() or not np.isfinite(v).all() or v.min() < 0 or v.max() <= 0:
                raise ValueError(f'Invalid NIST/EPA grid or spectrum for {name}')
            raw[name], norm[name] = v, v/v.max()
            table.writerow([name, len(x), round(100*np.sqrt(np.mean((norm[name]-y)**2)), 6)])
    np.savetxt(dest / 'full-bend.csv', np.column_stack([x, *raw.values()]), fmt='%.10g',
               header=','.join(['cm_inv', *(k+'_km_mol_per_cm_inv' for k in CASES)]),
               delimiter=',', comments='')
    panels = [((lo, hi, method), y, norm[old], norm[new]) for old, new, method in PAIRS]
    draw(dest, 'bend', x, panels, 'CO₂ bend    /    Peak-normalized absorbance')


def draw(dest, filename, x, panels, title):
    nist = filename == 'bend'
    source = 'NIST/EPA' if nist else 'Dammann et al. (2024)'
    conditions = '296 K    ·    8 cm⁻¹ Gaussian' if nist else f'296.75 K    ·    1.02 bar    ·    {1000*cell.LENGTH_M:g} mm'
    caption = {
        'mp2': 'The hybrid uses aug-cc-pVDZ for cubic and quartic terms and dipoles. Full MP2 uses aug-cc-pVTZ throughout.',
        'cc': 'The hybrid uses the original correction at 1.18 Å. Full MP2 uses a fresh correction at its equilibrium geometry.',
        'bend': 'Each curve is divided by its own peak. Only the lower panel includes the original and recentered corrections.',
    }[filename]
    gp = f"""
set encoding utf8
set term pngcairo size 1700,1160 font 'Segoe UI,17' noenhanced background '#ffffff'
set output 'full-{filename}.png'
set multiplot
set key off
set border 1 lc rgb '#acbecd' lw 1.5
set tics scale 0 nomirror textcolor rgb '#41596b' font 'Segoe UI,15'
set grid ytics back lc rgb '#dce5eb'
set ytics ('0' 0, '25' .25, '50' .5, '75' .75, '100%%' 1)
set yrange [-.01:1.04]
set lmargin at screen .085
set rmargin at screen .957
set label 1 '{title}' at screen .049,.949 font 'Segoe UI Semibold,26' tc rgb '#102f45'
set label 2 '{conditions}' at screen .957,.946 right tc rgb '#41596b'
set arrow 1 from screen .086,.875 to screen .121,.875 nohead lw 5 lc rgb '#007a76'
set label 3 'Measured, {source}' at screen .13,.875 tc rgb '#006f6c'
set arrow 2 from screen .44,.875 to screen .475,.875 nohead lw 4 dt (7,4) lc rgb '#cf531d'
set label 4 'Hybrid aug-cc-pVTZ' at screen .484,.875 tc rgb '#ac4110'
set arrow 3 from screen .706,.875 to screen .741,.875 nohead lw 5 lc rgb '#2d4d93'
set label 5 'Full aug-cc-pVTZ' at screen .75,.875 tc rgb '#23478d'
set label 6 'Wavenumber (cm⁻¹)' at screen .957,.083 right tc rgb '#41596b' font 'Segoe UI,15'
set label 7 '{caption}' at screen .049,.035 tc rgb '#41596b' font 'Segoe UI,15'
"""
    for i, ((lo, hi, label), measured, old, new) in enumerate(panels):
        use = (x >= lo) & (x <= hi)
        table = io.StringIO()
        np.savetxt(table, np.column_stack([x, measured, old, new])[use], fmt='%.10g')
        rms = [100*np.sqrt(np.mean((v[use]-measured[use])**2)) for v in (old, new)]
        unit = '% of peak' if nist else 'pp'
        detail = f'RMS error      Hybrid  {rms[0]:.1f} {unit}       Full  {rms[1]:.1f} {unit}'
        top = .758 - .38*i
        style = 'linespoints pt 7 ps .7' if nist else 'lines'
        gp += f"""
set label 8 '{label}' at screen .085,{top+.042} font 'Segoe UI Semibold,21' tc rgb '#102f45'
set label 9 '{detail}' at screen .957,{top+.042} right font 'Segoe UI,15' tc rgb '#41596b'
set tmargin at screen {top}
set bmargin at screen {top-.248}
set xrange [{lo}:{hi}]
set xtics {lo},{25 if hi == 3850 else 20},{hi}
$band{i} << EOD
{table.getvalue()}EOD
plot $band{i} using 1:2 with filledcurves y1=0 fc rgb '#d5efeb' fs solid 1 noborder, \
 '' using 1:2 with {style} lc rgb '#007a76' lw 3, \
 '' using 1:4 with lines lc rgb '#2d4d93' lw 3.6, \
 '' using 1:3 with lines lc rgb '#cf531d' lw 3 dt (7,4)
unset label
unset arrow
"""
    render(dest, gp + 'unset multiplot\nunset output\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('archive', type=Path)
    parser.add_argument('dest', type=Path)
    parser.add_argument('--nist', type=Path, help='NIST/EPA JCAMP-DX for a separate bend comparison')
    parser.add_argument('--jobs', choices=range(1, len(CASES)+1), type=int, default=1)
    parser.add_argument('--compare-only', action='store_true', help='reuse spectra from DEST/full-work')
    args = parser.parse_args()
    if not args.compare_only:
        work = args.dest / 'full-work'
        work.mkdir(parents=True, exist_ok=True)
        compute(args.executable.resolve(), work, args.jobs, args.nist is not None)
    compare(args.dest, args.archive)
    if args.nist:
        bend(args.dest, args.nist)
