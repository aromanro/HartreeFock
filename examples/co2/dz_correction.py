"""Compare two CCSD(T) minus MP2 corrections to full MP2/aug-cc-pVTZ CO2.

Supply hartreefock_co2, the Dammann et al. supplementary ZIP and an output
directory. Optionally supply the NIST/EPA JCAMP-DX file for a bend shape
comparison. Requires NumPy and gnuplot with pngcairo.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import io
from pathlib import Path
import subprocess

import numpy as np

import cell
from check_full import validate
from compare import HERE, WINDOWS, reference, render
from full_zeta import FULL, DELTA
from triple_zeta import rows

DZ = HERE / 'ccsd-t-minus-mp2-avdz.field'
CASES = {'full': '-', 'full_cc': DELTA, 'dz_cc': DZ}
PLOTTED = ('full_cc', 'dz_cc')


def check_fields():
    base, old, new = (np.loadtxt(path, skiprows=1) for path in (FULL, DELTA, DZ))
    for data, path, basis in [(old, DELTA, '6-31+g'), (new, DZ, 'aug-cc-pvdz')]:
        header = path.read_text().splitlines()[0]
        if (not header.startswith('CO2-delta-mu-v1 ') or basis not in header.lower()
                or data.shape != (24,) or not np.isfinite(data).all()
                or abs(data[0]-base[0]) > 1e-8):
            raise ValueError(f'Expected potential and dipole correction at the MP2 minimum in {path}')
    # First element is R. Both the potential and the two dipole components
    # must come from the new grid.
    for group in ([0, 3, 12], slice(7, 12), slice(16, 21)):
        if not new[1:][group].any() or np.array_equal(old[1:][group], new[1:][group]):
            raise ValueError('Missing or unchanged correction coefficients')


def compute(exe, work, jobs, with_bend):
    check_fields()
    dispersion, = rows(HERE / 'cell-dispersion.csv')
    width = cell.collision_width(float(dispersion['c6_au']))
    print(f'Fixed self HWHM {width:.8g} cm^-1/atm', flush=True)
    grid = work / 'fine-grid.txt'
    n = round((cell.STOP-cell.START)/cell.STEP)
    np.savetxt(grid, cell.START + np.arange(n+1)*cell.STEP, fmt='%.2f')

    def run(name):
        prefix = work / name
        correction = CASES[name]
        with prefix.with_suffix('.log').open('w') as log:
            subprocess.run([exe, 'diagnose', FULL, prefix, correction], stderr=log, check=True)
            # Apply the FTIR response in cell.predict after saturation.
            subprocess.run([exe, 'spectrum', FULL, prefix, correction, str(cell.TEMPERATURE), '0',
                            str(cell.PRESSURE_PA/cell.ATM_PA), str(width), str(cell.COLUMN),
                            '--grid', grid], stderr=log, check=True)
            if with_bend:
                subprocess.run([exe, 'spectrum', FULL, work / ('nist-'+name), correction,
                                '296', '8'], stderr=log, check=True)
        print(f'{name} finished', flush=True)

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(run, CASES))


def diagnostics(work, dest):
    controls = {(r['model'], r['band']): r for r in rows(HERE / 'full-bands.csv')}
    with (dest / 'dzcc-harmonic.csv').open('w', newline='') as h, \
            (dest / 'dzcc-bands.csv').open('w', newline='') as b:
        modes, bands = (csv.writer(f, lineterminator='\n') for f in (h, b))
        keys = ['isotope', 'r_A', 'bend_quadratic_au', 'bend_x_cm', 'bend_y_cm', 'sym_cm', 'asym_cm']
        modes.writerow(['model', *keys, 'B_e_cm'])
        bands.writerow(['model', 'isotope', 'band', 'harmonic_ordered_cm', 'vci7_cm', 'vci8_cm',
                        'vci7_km_mol', 'vci8_km_mol', 'vci8_minus_harmonic_cm', 'vci8_minus_vci7_cm'])
        for name in CASES:
            rotors = {r['isotope']: r for r in rows(work / f'{name}-rotors.csv')}
            m, = [r for r in rows(work / f'{name}-harmonic.csv') if float(r['bend_scale']) == 1]
            if (set(rotors) != {'626', '636', '628', '627'} or m['bend_x_cm'] != m['bend_y_cm']
                    or m['r_A'] != rotors['626']['r_A']
                    or abs(sum(float(r['fraction']) for r in rotors.values())-1) > 1e-10):
                raise ValueError(f'Inconsistent modes or isotopic mixture for {name}')
            modes.writerow([name, *(m[k] for k in keys), rotors['626']['B_e']])
            cold = {(int(r['cutoff']), r['band']): r for r in rows(work / f'{name}-bands.csv')
                    if r['isotope'] == '626'}
            diag = {r['band']: r for r in rows(work / f'{name}-bend.csv')}
            for label in ('bend', 'asym', 'dyad1', 'dyad2', 'low', 'high'):
                r = diag[label]
                p, q = (float(cold[n, label]['cm_inv']) for n in (7, 8))
                a, b8 = (float(cold[n, label]['km_mol']) for n in (7, 8))
                if not (p > 0 and abs(q-p) < 1 and abs(float(r['vci_cm'])-q) < 1e-7):
                    raise ValueError(f'Inconsistent VCI assignment for {name} {label}')
                if not all(0 <= v < 1e-10 if label.startswith('dyad') else 0 < v < np.inf
                           for v in (a, b8)):
                    raise ValueError(f'Unexpected strength for {name} {label}')
                if name != 'dz_cc':
                    old = controls[name, label]
                    expected = [float(old[k]) for k in ('vci7_cm', 'vci8_cm', 'vci7_km_mol', 'vci8_km_mol')]
                    np.testing.assert_allclose([p, q, a, b8], expected, atol=1e-6, rtol=0,
                                               err_msg=f'Changed control for {name} {label}')
                bands.writerow([name, '626', label, r['harmonic_ordered_cm'], p, q, a, b8,
                                r['anharmonic_cm'], f'{q-p:.10g}'])


def convergence(exe, work, dest):
    """Reconstruct both electronic surfaces and vary the derivative steps and VCI cutoff."""
    radius, fine, fine_delta = validate(DZ)

    def save(name, field, kind):
        path = work / (name+'.field')
        np.savetxt(path, [radius, *field], header=f'CO2-{kind}-v1 "cartesian grid check"', fmt='%.17g', comments='')
        return path

    mp = save('half-step', fine, 'mp2')
    cc = save('unextrapolated', fine_delta, 'delta-mu')
    # Keep the new potential but switch the dipole correction back to its
    # previous basis to separate the electrical and wavefunction effects.
    potential = np.loadtxt(DZ, skiprows=2)
    previous = np.loadtxt(DELTA, skiprows=2)
    for j in (7, 16):
        potential[j:j+5] = previous[j:j+5]
    control = save('old-dipole', potential, 'delta-mu')
    cases = [('dz_cc', FULL, DZ), ('mp2_half_step', mp, DZ),
             ('cc_no_extrapolation', FULL, cc), ('old_dipole', FULL, control)]
    with (dest / 'dzcc-checks.csv').open('w', newline='') as fp:
        table = csv.writer(fp, lineterminator='\n')
        table.writerow(['case', 'cutoff', 'band', 'cm_inv', 'km_mol'])
        for case, base, correction in cases:
            for n in ((8, 10, 12) if case == 'dz_cc' else (8,)):
                path = work / f'{case}-{n}.csv'
                subprocess.run([exe, 'origins', base, path, correction, str(n)], check=True)
                data = rows(path)
                if len(data) != 6:
                    raise ValueError('Missing VCI assignment')
                if case == 'dz_cc' and n == 8:
                    reference_origins = {r['band']: float(r['cm_inv']) for r in data}
                for r in data:
                    if case == 'old_dipole':
                        np.testing.assert_allclose(float(r['cm_inv']), reference_origins[r['band']],
                                                   atol=1e-7, rtol=0)
                    table.writerow([case, n, r['band'], r['cm_inv'], r['km_mol']])


def strengths(work, dest):
    """Compare integrated intensities before rotational splitting, pressure and saturation."""
    with (dest / 'dzcc-strengths.csv').open('w', newline='') as fp:
        table = csv.writer(fp, lineterminator='\n')
        table.writerow(['model', 'region', 'population', 'km_mol', 'cm_molecule'])
        for name in CASES:
            weights = {r['isotope']: float(r['fraction']) for r in rows(work / f'{name}-rotors.csv')}
            warm = [(r['isotope'], int(r['lower']), float(r['origin_cm']),
                     weights[r['isotope']]*float(r['km_mol']))
                    for r in rows(work / f'{name}-transitions.csv')]
            for r in rows(work / f'{name}-bands.csv'):
                if r['isotope'] != '626' or int(r['cutoff']) != 8 or r['band'].startswith('dyad'):
                    continue
                area = sum(v for iso, level, nu, v in warm if iso == '626' and level == 0
                           and abs(nu-float(r['cm_inv'])) < 1e-6)
                if not area > 0:
                    raise ValueError('Missing thermally populated ground-state band')
                table.writerow([name, r['band'], '626_ground_weighted', area, area*1e5/6.02214076e23])
            for lo, hi, title in WINDOWS[1:] + [(4600, 5400, '2 micrometre')]:
                area = sum(v for _, _, nu, v in warm if lo <= nu <= hi)
                table.writerow([name, title, 'mixture_all', area, area*1e5/6.02214076e23])


def prediction_table(path, x, header, models=None):
    """Use the same exported prediction columns for normal and plot-only runs."""
    header = ','.join(['cm_inv', *(header.format(name) for name in CASES)])
    if models is not None:
        np.savetxt(path, np.column_stack([x, *(models[k] for k in CASES)]), delimiter=',',
                   fmt='%.10g', comments='', header=header)
    with path.open() as fp:
        if fp.readline().strip() != header:
            raise ValueError(f'Unexpected prediction columns in {path}')
        data = np.loadtxt(fp, delimiter=',')
    if data.shape != (len(x), len(CASES)+1) or not np.isfinite(data).all():
        raise ValueError(f'Invalid prediction table in {path}')
    np.testing.assert_allclose(data[:, 0], x, atol=1e-6, rtol=0)
    return dict(zip(CASES, data[:, 1:].T))


def compare(dest, archive, plot_only):
    work = dest / 'dzcc-work'
    x, observed = cell.measured(archive)
    use = (x >= 1900) & (x <= 6600)
    curves = None
    if not plot_only:
        diagnostics(work, dest)
        strengths(work, dest)
        models, linear, errors = {}, {}, {}
        for name in CASES:
            models[name], linear[name], errors[name] = cell.predict(work, name, x)
        cell.write_scores(dest / 'dzcc-scores.csv', x, observed, models, linear, errors)
        curves = {k: v[use] for k, v in models.items()}
    curves = prediction_table(dest / 'dzcc-predictions.csv', x[use], 'T_{}', curves)
    draw(dest, x[use], 1-observed[use], {k: 1-v for k, v in curves.items()}, False)


def bend(dest, jcamp, plot_only):
    observed = reference(jcamp)
    lo, hi, _ = WINDOWS[0]
    x = np.array(sorted(k for k in observed if lo <= k <= hi))
    raw = None
    if not plot_only:
        raw = {}
        for name in CASES:
            work = dest / 'dzcc-work'
            a, b = (rows(work / f'{prefix}{name}-bands.csv') for prefix in ('nist-', ''))
            if len(a) != len(b) or any(
                    any(u[k] != v[k] for k in ('isotope', 'band', 'cutoff')) or
                    any(not abs(float(u[k])-float(v[k])) < 1e-7 for k in ('cm_inv', 'km_mol'))
                    for u, v in zip(a, b)):
                raise ValueError(f'Cold bands changed between measurements for {name}')
            values = {float(r['cm_inv']): float(r['km_mol_per_cm_inv'])
                      for r in rows(work / f'nist-{name}-spectrum.csv')}
            if values.keys() != observed.keys():
                raise ValueError(f'Unexpected NIST/EPA comparison grid for {name}')
            raw[name] = np.array([values[k] for k in x])
    raw = prediction_table(dest / 'dzcc-bend.csv', x, '{}_km_mol_per_cm_inv', raw)
    # Only the independent NIST/EPA comparison has an unknown column.
    y = np.array([observed[k] for k in x])
    if not np.isfinite(y).all() or y.max() <= 0 or any(v.min() < 0 or v.max() <= 0 for v in raw.values()):
        raise ValueError('Invalid bend profile')
    y /= y.max()
    curves = {k: v/v.max() for k, v in raw.items()}
    if not plot_only:
        with (dest / 'dzcc-bend-scores.csv').open('w', newline='') as fp:
            table = csv.writer(fp, lineterminator='\n')
            table.writerow(['model', 'samples', 'rms_percent_of_peak'])
            for k, v in curves.items():
                table.writerow([k, len(x), round(100*np.sqrt(np.mean((v-y)**2)), 6)])
    draw(dest, x, y, curves, True)


def draw(dest, x, observed, models, nist):
    if nist:
        filename, height, legend = 'bend', 810, .833
        title, source = 'CO₂ bend    /    Peak-normalized absorbance', 'NIST/EPA'
        conditions = '296 K    ·    8 cm⁻¹ Gaussian'
        caption = 'Both corrections use the same MP2/aug-cc-pVTZ base. Each trace is divided by its own peak.'
    else:
        filename, height, legend = 'cell', 1160, .875
        title, source = 'CO₂ absorption    /    CCSD(T) correction', 'Dammann et al. (2024)'
        conditions = f'{cell.TEMPERATURE:g} K    ·    {cell.PRESSURE_PA/1e5:g} bar    ·    {cell.LENGTH_M*1000:g} mm'
        caption = 'Both curves use MP2/aug-cc-pVTZ. The correction adds CCSD(T) minus MP2 energies and dipoles in the indicated basis.'
    gp = f"""
set encoding utf8
set term pngcairo size 1700,{height} font 'Segoe UI,17' noenhanced background '#ffffff'
set output 'dzcc-{filename}.png'
set multiplot
set key off
set border 1 lc rgb '#acbecd' lw 1.5
set tics scale 0 nomirror textcolor rgb '#41596b' font 'Segoe UI,15'
set grid ytics back lc rgb '#dce5eb'
set ytics ('0' 0, '25' .25, '50' .5, '75' .75, '100%%' 1)
set yrange [-.01:1.04]
set lmargin at screen .085
set rmargin at screen .957
set label 1 '{title}' at screen .049,.94 font 'Segoe UI Semibold,26' tc rgb '#102f45'
set label 2 '{conditions}' at screen .957,.938 right tc rgb '#41596b'
set arrow 1 from screen .086,{legend} to screen .121,{legend} nohead lw 5 lc rgb '#007a76'
set label 3 'Measured, {source}' at screen .13,{legend} tc rgb '#006f6c'
set arrow 2 from screen .422,{legend} to screen .457,{legend} nohead lw 4 dt (7,4) lc rgb '#cf531d'
set label 4 'ΔCCSD(T) / 6-31+G*' at screen .466,{legend} tc rgb '#ac4110'
set arrow 3 from screen .686,{legend} to screen .721,{legend} nohead lw 5 lc rgb '#2d4d93'
set label 5 'ΔCCSD(T) / aug-cc-pVDZ' at screen .73,{legend} tc rgb '#23478d'
set label 6 'Wavenumber (cm⁻¹)' at screen .957,{.119 if nist else .083} right tc rgb '#41596b' font 'Segoe UI,15'
set label 7 '{caption}' at screen .049,{.047 if nist else .035} tc rgb '#41596b' font 'Segoe UI,15'
"""
    regions = WINDOWS[:1] if nist else WINDOWS[1:]
    for i, (lo, hi, label) in enumerate(regions):
        use = (x >= lo) & (x <= hi)
        table = io.StringIO()
        np.savetxt(table, np.column_stack([x, observed, *(models[k] for k in PLOTTED)])[use], fmt='%.10g')
        rms = [100*np.sqrt(np.mean((models[k][use]-observed[use])**2)) for k in PLOTTED]
        unit = '% of peak' if nist else 'pp'
        detail = f'RMS error      6-31+G*  {rms[0]:.1f} {unit}       aug-cc-pVDZ  {rms[1]:.1f} {unit}'
        top = .665 if nist else .758 - .38*i
        heading = top + (.064 if nist else .042)
        style = 'linespoints pt 7 ps .7' if nist else 'lines'
        gp += f"""
set label 8 '{label}' at screen .085,{heading} font 'Segoe UI Semibold,21' tc rgb '#102f45'
set label 9 '{detail}' at screen .957,{heading} right font 'Segoe UI,15' tc rgb '#41596b'
set tmargin at screen {top}
set bmargin at screen {.203 if nist else top-.248}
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
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--compare-only', action='store_true', help='rescore spectra from DEST/dzcc-work')
    mode.add_argument('--plot-only', action='store_true', help='redraw PNGs from exported predictions')
    args = parser.parse_args()
    if not args.compare_only and not args.plot_only:
        work = args.dest / 'dzcc-work'
        work.mkdir(parents=True, exist_ok=True)
        compute(args.executable.resolve(), work, args.jobs, args.nist is not None)
        convergence(args.executable.resolve(), work, args.dest)
    compare(args.dest, args.archive, args.plot_only)
    if args.nist:
        bend(args.dest, args.nist, args.plot_only)
