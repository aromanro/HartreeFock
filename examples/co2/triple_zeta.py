"""Compare two MP2 harmonic bases in the Dammann et al. gas cell.

Run with the Release hartreefock_co2 executable, JQSRT supplementary ZIP
and an output directory. NumPy and gnuplot with pngcairo are required.
The hybrid retains the aug-cc-pVDZ higher derivatives and dipole surface.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import io
import itertools
import math
from pathlib import Path
import subprocess

import numpy as np

import cell
from compare import HERE, MODELS, WINDOWS, reference, render

DZ, DELTA = (HERE / f for f in MODELS['diffuse'])
TZ = HERE / 'mp2-avtz.field'
CASES = {'mp2': (DZ, '-'), 'mp2_tz': (TZ, '-'),
         'diffuse': (DZ, DELTA), 'diffuse_tz': (TZ, DELTA)}


def rows(path):
    with path.open() as fp:
        return list(csv.DictReader(fp))


def check_fields():
    # Only the geometry and three independent quadratic terms may change.
    # Coefficients here are in physical mass-weighted displacements.
    if not TZ.read_text().startswith('CO2-hybrid-v1 '):
        raise ValueError('Expected a hybrid MP2 field')
    dz, tz = (np.loadtxt(path, skiprows=2) for path in (DZ, TZ))
    keep = np.delete(np.arange(23), [0, 3, 12])
    if (dz.shape != (23,) or tz.shape != (23,) or tz[22] != 0
            or not np.array_equal(dz[keep], tz[keep])):
        raise ValueError('Hybrid changed a transferred derivative')
    # Reconstruct the coefficients directly from the saved final energies.
    points = np.loadtxt(HERE / 'mp2-avtz-points.csv', delimiter=',', skiprows=1)
    last = points[points[:, 0] == points[-1, 0]]
    if (len(last) != 17 or not np.all(np.isfinite(last))
            or not np.all(last[:, 1] == float(TZ.read_text().splitlines()[1]))):
        raise ValueError('Inconsistent final geometry')
    for column, index in [(2, 3), (3, 0), (4, 12)]:
        others = [j for j in (2, 3, 4) if j != column]
        energies = {r[column]: r[5] for r in last if not r[others].any()}

        def half_curvature(h):
            def even(x):
                return .5*((energies[x]-energies[0]) + (energies.get(-x, energies[x])-energies[0]))
            # Sixth-order central difference with arguments h, 2h, 4h.
            return (1024*even(h) - 80*even(2*h) + even(4*h))/(720*h*h)

        if abs(half_curvature(3)-tz[index]) > 1e-16:
            raise ValueError('Quadratic term inconsistent with energy grid')
        w, fine = (math.sqrt(2*half_curvature(h))*219474.63 for h in (3, 1.5))
        if abs(w-fine) > .01:
            raise ValueError('Unstable harmonic curvature under step halving')
        if column == 3:
            def odd(h):
                return energies[h]-energies[-h]
            ds = 1 / math.sqrt(2*15.99491461957*1822.88848628)
            grad = (256*odd(3) - 40*odd(6) + odd(12)) / (360*3*2*ds)
            if abs(grad) >= 2e-7:
                raise ValueError('Large residual force at equilibrium')


def contributions(exe, work, jobs):
    """Isolate the four changes without using measured positions or intensities."""
    dz, tz = (np.loadtxt(path, skiprows=1) for path in (DZ, TZ))
    # First entry is R, the rest are the Taylor coefficients.
    inputs = {'radius': 0, 'bend': 4, 'symmetric': 1, 'asymmetric': 13}
    labels = ['bend', 'asym', 'dyad1', 'dyad2', 'low', 'high']

    def run(mask):
        if mask in (0, 15):
            prefix = work / ('mp2' if not mask else 'mp2_tz')
        else:
            prefix = work / f'partial-{mask}'
            field = prefix.with_suffix('.field')
            v = dz.copy()
            for bit, index in enumerate(inputs.values()):
                if mask & (1 << bit):
                    v[index] = tz[index]
            np.savetxt(field, v, fmt='%.17g', header='CO2-hybrid-v1 "cartesian diagnostic only"', comments='')
            subprocess.run([exe, 'diagnose', field, prefix], check=True, stderr=subprocess.DEVNULL)
        values = {r['band']: float(r['vci_cm']) for r in rows(work / (prefix.name+'-bend.csv'))}
        return np.array([values[k] for k in labels])

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        levels = list(pool.map(run, range(16)))
    changes = np.zeros((len(labels), 4))
    # Average the incremental shifts over all 24 orders of substitution.
    for order in itertools.permutations(range(4)):
        mask = 0
        for i in order:
            after = mask | (1 << i)
            changes[:, i] += (levels[after]-levels[mask])/24
            mask = after
    total = levels[-1]-levels[0]
    np.testing.assert_allclose(changes.sum(axis=1), total, atol=1e-9)
    with (work.parent / 'tz-shifts.csv').open('w', newline='') as fp:
        table = csv.writer(fp, lineterminator='\n')
        table.writerow(['band', *(k+'_cm' for k in inputs), 'total_cm'])
        for name, shift, delta in zip(labels, changes, total):
            table.writerow([name, *(f'{x:.8f}' for x in [*shift, delta])])


def compute(exe, work, jobs, with_bend):
    check_fields()
    dispersion, = rows(HERE / 'cell-dispersion.csv')
    width = cell.collision_width(float(dispersion['c6_au']))
    print(f'Fixed self HWHM {width:.8g} cm^-1/atm', flush=True)
    grid = work / 'fine-grid.txt'
    n = round((cell.STOP-cell.START)/cell.STEP)
    np.savetxt(grid, cell.START + np.arange(n+1)*cell.STEP, fmt='%.2f')

    def run(name):
        base, delta = CASES[name]
        prefix = work / name
        # cell.predict applies the instrument to transmission after saturation.
        with prefix.with_suffix('.log').open('w') as log:
            subprocess.run([exe, 'diagnose', base, prefix, delta], stderr=log, check=True)
            subprocess.run([exe, 'spectrum', base, prefix, delta, str(cell.TEMPERATURE), '0',
                            str(cell.PRESSURE_PA/cell.ATM_PA), str(width), str(cell.COLUMN),
                            '--grid', grid], stderr=log, check=True)
            if with_bend:
                # The earlier, separate NIST/EPA shape comparison at 296 K.
                subprocess.run([exe, 'spectrum', base, work / ('nist-'+name), delta,
                                '296', '8'], stderr=log, check=True)
        print(f'{name} finished', flush=True)

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(run, CASES))
    contributions(exe, work, jobs)


def diagnostics(work, dest):
    with (dest / 'tz-harmonic.csv').open('w', newline='') as h, \
            (dest / 'tz-bands.csv').open('w', newline='') as b:
        modes, bands = (csv.writer(f, lineterminator='\n') for f in (h, b))
        keys = ['isotope', 'r_A', 'bend_quadratic_au', 'bend_x_cm', 'bend_y_cm', 'sym_cm', 'asym_cm']
        modes.writerow(['model', *keys, 'B_e_cm'])
        bands.writerow(['model', 'isotope', 'band', 'harmonic_ordered_cm', 'vci7_cm', 'vci8_cm',
                        'vci7_km_mol', 'vci8_km_mol', 'vci8_minus_harmonic_cm'])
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
                a, b8 = cold[7, label], cold[8, label]
                p, q = float(a['cm_inv']), float(b8['cm_inv'])
                if not (p > 0 and abs(q-p) < 1 and abs(float(r['vci_cm'])-q) < 1e-7):
                    raise ValueError(f'Inconsistent VCI assignment for {name} {label}')
                for state in (a, b8):
                    area = float(state['km_mol'])
                    if not (0 <= area < 1e-10 if label.startswith('dyad') else 0 < area < math.inf):
                        raise ValueError(f'Unexpected strength for {name} {label}')
                bands.writerow([name, '626', label, r['harmonic_ordered_cm'], a['cm_inv'],
                                b8['cm_inv'], a['km_mol'], b8['km_mol'], r['anharmonic_cm']])


def compare(dest, archive):
    work = dest / 'tz-work'
    diagnostics(work, dest)
    x, observed = cell.measured(archive)
    models, linear, errors = {}, {}, {}
    for name in CASES:
        models[name], linear[name], errors[name] = cell.predict(work, name, x)
    # Reuse the original windows, metrics and integration limits. Save the
    # predictions over the entire scored range, without the measurement.
    cell.write_scores(dest / 'tz-scores.csv', x, observed, models, linear, errors)
    use = (x >= 1900) & (x <= 6600)
    np.savetxt(dest / 'tz-predictions.csv', np.column_stack([x, *models.values()])[use],
               fmt='%.10g', delimiter=',', comments='',
               header=','.join(['cm_inv', *('T_'+m for m in models)]))
    for case in ('mp2', 'diffuse'):
        draw(dest, case, x, observed, models[case], models[case+'_tz'])


def draw(dest, case, x, observed, dz, tz):
    method = 'MP2' if case == 'mp2' else 'MP2 + ΔCCSD(T) / 6-31+G*'
    gp = f"""
set encoding utf8
set term pngcairo size 1700,1160 font 'Segoe UI,17' noenhanced background '#ffffff'
set output 'tz-{case}.png'
set multiplot
set key off
set border 1 lc rgb '#acbecd' lw 1.5
set tics scale 0 nomirror textcolor rgb '#41596b' font 'Segoe UI,15'
set grid ytics back lc rgb '#dce5eb'
set ytics ('0' 0, '25' .25, '50' .5, '75' .75, '100%%' 1)
set yrange [-.01:1.04]
set lmargin at screen .085
set rmargin at screen .957
set label 1 'CO₂ absorption    /    {method}' at screen .049,.949 font 'Segoe UI Semibold,27' tc rgb '#102f45'
set label 2 '296.75 K    ·    1.02 bar    ·    {1000*cell.LENGTH_M:g} mm' at screen .957,.946 right tc rgb '#41596b'
set arrow 1 from screen .086,.875 to screen .121,.875 nohead lw 5 lc rgb '#007a76'
set label 3 'Measured, Dammann et al. (2024)' at screen .13,.875 tc rgb '#006f6c'
set arrow 2 from screen .44,.875 to screen .475,.875 nohead lw 4 dt (7,4) lc rgb '#cf531d'
set label 4 'aug-cc-pVDZ' at screen .484,.875 tc rgb '#ac4110'
set arrow 3 from screen .691,.875 to screen .726,.875 nohead lw 5 lc rgb '#2d4d93'
set label 5 'aug-cc-pVTZ hybrid' at screen .735,.875 tc rgb '#23478d'
set label 6 'Wavenumber (cm⁻¹)' at screen .957,.083 right tc rgb '#41596b' font 'Segoe UI,15'
set label 7 'Only the MP2 geometry and harmonic terms change. Both curves use the same collision width and gas column.' at screen .049,.035 tc rgb '#41596b' font 'Segoe UI,15'
"""
    for i, (lo, hi, band) in enumerate(WINDOWS[1:]):
        use = (x >= lo) & (x <= hi)
        table = io.StringIO()
        np.savetxt(table, np.column_stack([x[use], 1-observed[use], 1-dz[use], 1-tz[use]]), fmt='%.10g')
        rms = [100*np.sqrt(np.mean((y[use]-observed[use])**2)) for y in (dz, tz)]
        detail = f'RMS error      DZ  {rms[0]:.1f} pp       TZ hybrid  {rms[1]:.1f} pp'
        top = .758 - .38*i
        gp += f"""
set label 8 '{band}' at screen .085,{top+.042} font 'Segoe UI Semibold,21' tc rgb '#102f45'
set label 9 '{detail}' at screen .957,{top+.042} right font 'Segoe UI,15' tc rgb '#41596b'
set tmargin at screen {top}
set bmargin at screen {top-.248}
set xrange [{lo}:{hi}]
set xtics {lo},{[20,25][i]},{hi}
$band{i} << EOD
{table.getvalue()}EOD
plot $band{i} using 1:2 with filledcurves y1=0 fc rgb '#d5efeb' fs solid 1 noborder, \
 '' using 1:2 with lines lc rgb '#007a76' lw 3, \
 '' using 1:3 with lines lc rgb '#cf531d' lw 3.2 dt (7,4), \
 '' using 1:4 with lines lc rgb '#2d4d93' lw 3.2
unset label
unset arrow
"""
    render(dest, gp + 'unset multiplot\nunset output\n')


def bend(dest, jcamp):
    # This independent spectrum lacks a calibrated gas column. Normalize
    # each trace only here, after the absolute gas-cell comparison.
    observed = reference(jcamp)
    lo, hi, _ = WINDOWS[0]
    x = sorted(k for k in observed if lo <= k <= hi)
    profiles = [np.array([observed[k] for k in x])]
    for name in CASES:
        values = {float(r['cm_inv']): float(r['km_mol_per_cm_inv']) for r in
                  rows(dest / 'tz-work' / f'nist-{name}-spectrum.csv')}
        profiles.append(np.array([values[k] for k in x]))
    norm = [v/v.max() for v in profiles]
    rms = [100*np.sqrt(np.mean((v-norm[0])**2)) for v in norm[1:]]
    np.savetxt(dest / 'tz-bend.csv', np.column_stack([x, *profiles[1:]]), fmt='%.10g',
               header=','.join(['cm_inv', *(k+'_km_mol_per_cm_inv' for k in CASES)]),
               delimiter=',', comments='')
    table = io.StringIO()
    np.savetxt(table, np.column_stack([x, *norm]), fmt='%.10g')
    gp = f"""
set encoding utf8
set term pngcairo size 1700,800 font 'Segoe UI,17' noenhanced background '#ffffff'
set output 'tz-bend.png'
set multiplot
set key off
set border 1 lc rgb '#acbecd' lw 1.5
set tics scale 0 nomirror textcolor rgb '#41596b' font 'Segoe UI,14'
set grid ytics back lc rgb '#dce5eb'
set ytics ('0' 0, '0.25' .25, '0.50' .5, '0.75' .75, '1' 1)
set yrange [-.01:1.04]
set xrange [{lo}:{hi}]
set xtics {lo},20,{hi}
set label 1 'CO₂ bend    /    Peak-normalized absorbance' at screen .049,.938 font 'Segoe UI Semibold,26' tc rgb '#102f45'
set arrow 1 from screen .086,.835 to screen .121,.835 nohead lw 5 lc rgb '#007a76'
set label 2 'Measured, NIST/EPA' at screen .13,.835 tc rgb '#006f6c'
set arrow 2 from screen .385,.835 to screen .42,.835 nohead lw 4 dt (7,4) lc rgb '#cf531d'
set label 3 'aug-cc-pVDZ' at screen .429,.835 tc rgb '#ac4110'
set arrow 3 from screen .656,.835 to screen .691,.835 nohead lw 5 lc rgb '#2d4d93'
set label 4 'aug-cc-pVTZ hybrid' at screen .7,.835 tc rgb '#23478d'
set label 5 'Wavenumber (cm⁻¹)' at screen .958,.121 right tc rgb '#41596b' font 'Segoe UI,15'
set label 6 'Separate NIST/EPA gas spectrum. Calculations assume 296 K and 8 cm⁻¹ resolution. Each curve is divided by its own peak.' at screen .05,.045 tc rgb '#41596b' font 'Segoe UI,15'
set tmargin at screen .658
set bmargin at screen .207
$bend << EOD
{table.getvalue()}EOD
"""
    for i, method in enumerate(['MP2', 'MP2 + ΔCCSD(T) / 6-31+G*']):
        left = .08 + .48*i
        gp += f"""
set label 7 '{method}' at screen {left},.731 font 'Segoe UI Semibold,20' tc rgb '#102f45'
set lmargin at screen {left}
set rmargin at screen {left+.394}
plot $bend using 1:2 with filledcurves y1=0 fc rgb '#d5efeb' fs solid 1 noborder, \
 '' using 1:2 with linespoints lc rgb '#007a76' lw 2 pt 7 ps .7, \
 '' using 1:{3+2*i} with lines lc rgb '#cf531d' lw 3.2 dt (7,4), \
 '' using 1:{4+2*i} with lines lc rgb '#2d4d93' lw 3.2
unset label
unset arrow
"""
    render(dest, gp + 'unset multiplot\nunset output\n')
    print('NIST/EPA bend RMS (% of peak)', dict(zip(CASES, map(float, rms))))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('archive', type=Path)
    parser.add_argument('dest', type=Path)
    parser.add_argument('--nist', type=Path, help='NIST/EPA JCAMP-DX for a separate bend comparison')
    parser.add_argument('--jobs', choices=range(1, len(CASES)+1), type=int, default=1)
    parser.add_argument('--compare-only', action='store_true', help='reuse spectra from DEST/tz-work')
    args = parser.parse_args()
    if not args.compare_only:
        work = args.dest / 'tz-work'
        work.mkdir(parents=True, exist_ok=True)
        compute(args.executable.resolve(), work, args.jobs, args.nist is not None)
    compare(args.dest, args.archive)
    if args.nist:
        bend(args.dest, args.nist)
