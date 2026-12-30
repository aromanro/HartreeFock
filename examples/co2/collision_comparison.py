"""Compute three independent CO2 transmission curves before opening the measured spectrum."""
import argparse
import csv
from pathlib import Path
import shutil
import subprocess
import numpy as np

import cell
from compare import HERE, WINDOWS

CASES = {'constant': [], 'rotational': ['--j-widths'], 'mixed': ['--mixing']}
FIELDS = HERE / 'spherical'
BASE, CORRECTION = (FIELDS / n for n in ('mp2.field', 'delta.field'))


def run(exe, work, dest):
    grid = work / 'grid.txt'
    np.savetxt(grid, cell.START + np.arange(round((cell.STOP-cell.START)/cell.STEP)+1)*cell.STEP, fmt='%.2f')
    dispersion = np.genfromtxt(FIELDS / 'dispersion.csv', delimiter=',', names=True)
    capture = cell.collision_width(float(dispersion['c6_au']))
    for case, flags in CASES.items():
        print('Computing', case, flush=True)
        args = [exe, 'spectrum', BASE, work / case, CORRECTION, str(cell.TEMPERATURE), '0',
                str(cell.PRESSURE_PA/cell.ATM_PA), str(capture), str(cell.COLUMN), '--grid', grid, *flags]
        with (work / f'{case}.log').open('w') as log:
            subprocess.run(args, check=True, stderr=log)
    shutil.copyfile(work/'mixed-widths.csv', dest/'widths.csv')
    subprocess.run([exe, 'bend', BASE, CORRECTION, dest / 'bend'], check=True)
    subprocess.run([exe, 'preset', HERE.parents[1]/'HartreeFock'/'aug-cc-pvtz.1.nw',
                    BASE, CORRECTION, work/'preset.csv', '--spherical', '--mixing'], check=True)
    bend_cell(exe, work, dest)


def bend_cell(exe, work, dest):
    """Prediction for a continuation of the gas cell below the measurement window."""
    data = []
    for case, flags in CASES.items():
        file = work / f'bend-{case}.csv'
        subprocess.run([exe, 'preset', HERE.parents[1]/'HartreeFock'/'aug-cc-pvtz.1.nw',
                        BASE, CORRECTION, file, '560', '740', '--spherical', *flags], check=True)
        grid, y = np.loadtxt(file, delimiter=',', skiprows=1, unpack=True)
        if not data:
            data.append(grid)
        np.testing.assert_array_equal(grid, data[0])
        data.append(y)
    np.savetxt(dest/'bend-cell.csv',np.column_stack(data), delimiter=',',fmt='%.10g',
               comments='',header='cm_inv,'+','.join('absorbed_'+k for k in CASES))


def score(archive, work, dest):
    sample, absorbed = np.loadtxt(work / 'preset.csv', delimiter=',', skiprows=1, unpack=True)
    check, _, _ = cell.predict(work, 'mixed', sample)
    print(f'Desktop absorption vs independent convolution: {np.max(abs(1-check-absorbed)):.4g}')
    np.testing.assert_allclose(absorbed, 1-check, atol=1e-7, rtol=0)
    widths = np.genfromtxt(dest/'widths.csv', delimiter=',', names=True)
    print('Max width change with double quadrature order', np.max(abs(widths['R_width_finer']-widths['R_width'])))
    x, measured = cell.measured(archive)
    models, tau, mesh = {}, {}, {}
    for case in CASES:
        models[case], tau[case], mesh[case] = cell.predict(work, case, x)
    use = (x >= 1900) & (x <= 6600)
    prev = np.genfromtxt(FIELDS/'transmission.csv', delimiter=',', names=True)
    np.testing.assert_allclose(models['constant'][use],prev['T_spherical'],rtol=0,atol=1.e-7)
    cell.write_scores(dest/'scores.csv', x, measured, models, tau, mesh)
    # Compare every curve at each peak's actual sample. The individual
    # minima in scores.csv need not occur at the same wavenumber.
    lo, hi, _ = next(w for w in WINDOWS if w[2] == 'Combination bands')
    region = (x >= lo) & (x <= hi)
    absorption = 100 * (1 - np.column_stack([measured, *models.values()])[region])
    print('Combination peaks (% absorbed): cm_inv measured', *models)
    for i in np.unique(absorption.argmax(axis=0)):
        print(f'{x[region][i]:.6f}', *(f'{value:.4f}' for value in absorption[i]))
    np.savetxt(dest/'transmission.csv', np.column_stack([x,*models.values()])[use], delimiter=',',
               fmt='%.10g', comments='', header='cm_inv,'+','.join('T_'+name for name in models))
    with (dest/'scores.csv').open() as fp:
        for r in csv.DictReader(fp):
            print(r['region'],r['case'],r['rmse_pp'],r['calculated_ew_cm_inv'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path)
    parser.add_argument('archive', type=Path)
    parser.add_argument('work', type=Path)
    parser.add_argument('--dest', type=Path, default=HERE / 'collisions')
    parser.add_argument('--rescore', action='store_true')
    parser.add_argument('--jcamp',type=Path,help="Also render both figures with the NIST/EPA bend")
    args = parser.parse_args()
    args.work.mkdir(exist_ok=True, parents=True)
    args.dest.mkdir(exist_ok=True, parents=True)
    if not args.rescore:
        run(args.exe.resolve(), args.work, args.dest)
    score(args.archive, args.work, args.dest)
    if args.jcamp:
        from collision_figure import draw
        draw(args.dest, args.archive, args.jcamp)
