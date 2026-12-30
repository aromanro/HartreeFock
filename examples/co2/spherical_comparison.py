"""Compare native Cartesian and spherical CO2 spectra against the DTU and NIST traces.

This client never sends measured samples, band positions or line lists to the
solvers. Both conventions use the same predicted self width and detector model.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import io
from pathlib import Path
import subprocess

import numpy as np

import cell
from compare import HERE, WINDOWS, reference, render
from check_full import reconstruct, extrapolate
from triple_zeta import rows


def verify_grids(folder):
    """Check stationarity and reconstruct both fields from independent square systems."""
    opt = np.loadtxt(folder / 'optimization.csv', delimiter=',', skiprows=1)
    radius = opt[-1, 1]
    np.testing.assert_array_equal(opt[-5:, 1], np.full(5, radius))
    np.testing.assert_array_equal(opt[-5:, 2], np.arange(-2, 3)*1.5)
    gradient = opt[-5:, 3] @ [1, -8, 0, 8, -1] / 18
    if abs(gradient) >= 1e-9:
        raise ValueError('Nonstationary geometry')
    data = np.genfromtxt(folder / 'mp2-points.csv', delimiter=',', skip_header=1)
    probes = np.loadtxt(folder / 'delta-probes.csv', delimiter=',', skiprows=1)
    if (data.shape != (34, 7) or probes.shape != (59, 7)
            or np.any(data[:, 0] != radius) or np.any(probes[:, 0] != radius)
            or not np.isfinite(probes).all() or not np.isfinite(data[:32]).all()):
        raise ValueError('Inconsistent electronic grids')
    mp = {tuple(p[1:4]): p[4:] for p in data}
    raw = {tuple(p[1:6]): p[6] for p in probes}
    if len(mp) != 34 or len(raw) != 59:
        raise ValueError('Repeated points')
    h = .0005
    fields = np.loadtxt(folder / 'field-check.csv', delimiter=',', skiprows=1)
    if fields.shape != (8,7) or np.any(fields[:,0] != radius):
        raise ValueError('Incorrect finite-field test')
    electric = {tuple(p[1:6]): p[6] for p in fields}
    for axis in (1, 2):
        def energy(f):
            return electric[6,0,6,f if axis == 1 else 0,f if axis == 2 else 0]
        numeric = (energy(2*h)-energy(-2*h)+8*(energy(-h)-energy(h)))/(12*h)
        analytic = mp[6,0,6][axis]
        print(f'MP2 dipole, component {axis}, response {analytic:.11f}, field {numeric:.11f} au')
        np.testing.assert_allclose(analytic, numeric, atol=1e-6, rtol=0)
    cc = {}
    for (b, s, a, x, z), e in raw.items():
        if x or z:
            continue
        mx = (raw[b,s,a,-h,0]-raw[b,s,a,h,0]) / (2*h) if b else 0.
        mz = (raw[b,s,a,0,-h]-raw[b,s,a,0,h]) / (2*h) if a else 0.
        cc[b,s,a] = (e, mx, mz)
    for name, grid, basis in [('mp2', mp, 'aug-cc-pvtz'), ('delta', cc, 'aug-cc-pvdz')]:
        path = folder / (name+'.field')
        if 'spherical '+basis not in path.read_text().splitlines()[0]:
            raise ValueError(f'Unexpected basis in {path}')
        coarse, fine = (reconstruct(grid, step) for step in (6., 3.))
        t = extrapolate(coarse, fine)
        if name == 'mp2':
            if abs(t[22]) >= 2e-9:
                raise ValueError('Excess MP2 slope')
            t[22] = 0.
        np.testing.assert_allclose(np.r_[radius, t], np.loadtxt(path, skiprows=1), atol=2e-16, rtol=2e-9)
    dispersion, = rows(folder / 'dispersion.csv')
    c6 = float(dispersion['c6_au'])
    np.testing.assert_allclose([float(dispersion[k]) for k in ('c6_sum_au', 'c6_256_au')],
                               [c6, c6], rtol=1e-8)
    return cell.collision_width(c6)


def calculate(exe, folder, work, dest, jobs):
    width = verify_grids(folder)
    mp, delta = (folder / f'{name}.field' for name in ('mp2', 'delta'))
    models = {
        'cartesian': (HERE / 'mp2-avtz-full.field', HERE / 'ccsd-t-minus-mp2-avdz.field'),
        'mp2': (mp, '-'),
        'spherical': (mp, delta),
    }
    grid = work / 'fine-grid.txt'
    np.savetxt(grid, cell.START + np.arange(round((cell.STOP-cell.START)/cell.STEP)+1)*cell.STEP, fmt='%.2f')

    def run(name):
        base, correction = models[name]
        prefix = work / name
        with prefix.with_suffix('.log').open('w') as log:
            def invoke(*args):
                subprocess.run([exe, *args], check=True, stderr=log)
            invoke('diagnose', base, prefix, correction)
            invoke('spectrum', base, prefix, correction, str(cell.TEMPERATURE), '0',
                   str(cell.PRESSURE_PA/cell.ATM_PA), str(width), str(cell.COLUMN), '--grid', grid)
            invoke('spectrum', base, work / ('nist-'+name), correction, '296', '8')
        print(f'{name} prediction complete', flush=True)

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(run, models))
    subprocess.run([exe, 'preset', HERE.parents[1] / 'HartreeFock' / 'aug-cc-pvtz.1.nw',
                    mp, delta, work / 'preset.csv', '--spherical'], check=True)
    sample, absorbed = np.loadtxt(work / 'preset.csv', delimiter=',', skiprows=1, unpack=True)
    trans, _, _ = cell.predict(work, 'spherical', sample)
    np.testing.assert_allclose(absorbed, 1-trans, rtol=0, atol=1e-7)
    print(f'Maximum UI vs independent mesh difference {np.max(abs(absorbed+trans-1)):.3g}')
    with (dest / 'origins.csv').open('w', newline='') as fp:
        table = csv.writer(fp, lineterminator='\n')
        table.writerow(['model','cutoff','band','cm_inv','km_mol'])
        for name, (base, correction) in models.items():
            for r in rows(work / f'{name}-bands.csv'):
                if r['isotope'] == '626':
                    table.writerow([name, r['cutoff'], r['band'], r['cm_inv'], r['km_mol']])
        for name, basis, base, correction in [
            ('spherical',12,mp,delta),
            ('half_mp2_step',8,folder / 'mp2-fine.field',delta),
            ('unextrapolated_cc',8,mp,folder / 'delta-fine.field')]:
            path = work / 'test.csv'
            subprocess.run([exe, 'origins', base, path, correction, str(basis)], check=True)
            for r in rows(path):
                table.writerow([name, basis, r['band'], r['cm_inv'], r['km_mol']])
    with (dest / 'harmonic.csv').open('w', newline='') as fp:
        table = csv.writer(fp, lineterminator='\n')
        table.writerow(['model','r_A','bend_x_cm','bend_y_cm','sym_cm','asym_cm'])
        for name in models:
            r, = [v for v in rows(work / f'{name}-harmonic.csv') if float(v['bend_scale']) == 1.]
            table.writerow([name, *(r[k] for k in ('r_A','bend_x_cm','bend_y_cm','sym_cm','asym_cm'))])


def score(work, archive, jcamp, dest):
    x, observed = cell.measured(archive)
    use = (x >= 1900) & (x <= 6600)
    names = ['cartesian','mp2','spherical']
    models, tau, mesh = {}, {}, {}
    for name in names:
        for path, suffix in [(cell.LENGTH_M, ''), (10*cell.LENGTH_M, '_long')]:
            key = name+suffix
            models[key], tau[key], mesh[key] = cell.predict(work, name, x, path_m=path)
    cell.write_scores(dest / 'scores.csv', x, observed, models, tau, mesh)
    np.savetxt(dest / 'transmission.csv', np.column_stack([x, *models.values()])[use],
               delimiter=',', fmt='%.10g', comments='',
               header='cm_inv,'+','.join('T_'+name for name in models))
    nist = reference(jcamp)
    bx = np.array([nu for nu in sorted(nist) if WINDOWS[0][0] <= nu <= WINDOWS[0][1]])
    by = np.array([nist[nu] for nu in bx])
    by /= by.max()
    shapes = {}
    with (dest / 'bend-scores.csv').open('w', newline='') as fp:
        table = csv.writer(fp, lineterminator='\n')
        table.writerow(['model','samples','rmse_percent_of_peak'])
        for name in names:
            spectrum = {float(r['cm_inv']):float(r['km_mol_per_cm_inv'])
                        for r in rows(work / f'nist-{name}-spectrum.csv')}
            y = np.array([spectrum[nu] for nu in bx])
            shapes[name] = y/y.max()
            table.writerow([name,len(bx),round(100*np.sqrt(np.mean((shapes[name]-by)**2)),6)])
    np.savetxt(dest / 'bend.csv', np.column_stack([bx, *shapes.values()]), delimiter=',',
               fmt='%.10g', comments='', header='cm_inv,'+','.join(names))
    draw(dest, [(bx, by, shapes)] + [(x, 1-observed, {k:1-v for k,v in models.items()})]*2)


def draw(dest, panels):
    gp = """
set encoding utf8
set term pngcairo size 1700,1480 font 'Segoe UI,17' noenhanced background '#ffffff'
set output 'comparison.png'
set multiplot
set key off
set border 1 lc rgb '#acbecd' lw 1.5
set tics scale 0 nomirror textcolor rgb '#41596b' font 'Segoe UI,15'
set grid ytics back lc rgb '#dce5eb'
set ytics ('0' 0, '25' .25, '50' .5, '75' .75, '100%%' 1)
set yrange [-.01:1.04]
set lmargin at screen .085
set rmargin at screen .957
set label 1 'CO₂ infrared absorption' at screen .049,.958 font 'Segoe UI Semibold,26' tc rgb '#102f45'
set label 2 'MP2 / aug-cc-pVTZ  +  ΔCCSD(T) / aug-cc-pVDZ' at screen .957,.956 right tc rgb '#41596b'
set arrow 1 from screen .086,.908 to screen .121,.908 nohead lw 5 lc rgb '#007a76'
set label 3 'Measured' at screen .13,.908 tc rgb '#006f6c'
set arrow 2 from screen .325,.908 to screen .360,.908 nohead lw 4 dt (7,4) lc rgb '#ba5725'
set label 4 'Cartesian' at screen .37,.908 tc rgb '#ac4110'
set arrow 3 from screen .568,.908 to screen .603,.908 nohead lw 5 lc rgb '#2d4d93'
set label 5 'Spherical' at screen .614,.908 tc rgb '#23478d'
set label 6 'Wavenumber (cm⁻¹)' at screen .957,.908 right tc rgb '#41596b'
set label 7 'Bend    NIST/EPA, normalized by each peak.     Other bands    Dammann et al. (2024), pure CO₂, 296.75 K, 1.02 bar, assumed 30.28 mm.' at screen .049,.028 tc rgb '#41596b' font 'Segoe UI,15'
"""
    for i, ((lo, hi, title), (x, y, curves)) in enumerate(zip(WINDOWS, panels)):
        use = (x >= lo) & (x <= hi)
        values = [curves[k] for k in ('cartesian','spherical')]
        rms = [100*np.sqrt(np.mean((v[use]-y[use])**2)) for v in values]
        unit = '% of peak' if i == 0 else 'pp'
        detail = f'RMS error      Cartesian  {rms[0]:.1f} {unit}       Spherical  {rms[1]:.1f} {unit}'
        table = io.StringIO()
        np.savetxt(table, np.column_stack([x,y,*values])[use], fmt='%.10g')
        top = .825 - .272*i
        style = 'linespoints pt 7 ps .7' if not i else 'lines'
        gp += f"""
set label 8 '{title}   /   {"relative absorbance" if not i else "fraction absorbed"}' at screen .085,{top+.032} font 'Segoe UI Semibold,20' tc rgb '#102f45'
set label 9 '{detail}' at screen .957,{top+.032} right font 'Segoe UI,15' tc rgb '#41596b'
set tmargin at screen {top}
set bmargin at screen {top-.185}
set xrange [{lo}:{hi}]
set xtics {lo},{25 if i==2 else 20},{hi}
$band{i} << EOD
{table.getvalue()}EOD
plot $band{i} using 1:2 with filledcurves y1=0 fc rgb '#d5efeb' fs solid 1 noborder, '' using 1:2 with {style} lc rgb '#007a76' lw 3, '' using 1:3 with lines lc rgb '#ba5725' lw 3 dt (7,4), '' using 1:4 with lines lc rgb '#2d4d93' lw 3.6
unset label
unset arrow
"""
    render(dest, gp + 'unset multiplot\nunset output\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path)
    parser.add_argument('archive', type=Path)
    parser.add_argument('jcamp', type=Path)
    parser.add_argument('dest', type=Path)
    parser.add_argument('--fields', type=Path, default=HERE / 'spherical')
    parser.add_argument('--jobs', type=int, choices=[1, 2, 3], default=1)
    parser.add_argument('--rescore', action='store_true')
    args = parser.parse_args()
    work = args.dest / 'work'
    work.mkdir(parents=True, exist_ok=True)
    if not args.rescore:
        calculate(args.exe.resolve(), args.fields, work, args.dest, args.jobs)
    score(work, args.archive, args.jcamp, args.dest)
