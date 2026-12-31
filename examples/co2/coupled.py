"""Change only the optical rotor in the four composite-moment CO2 gas cells."""
import argparse
import csv
import filecmp
from pathlib import Path
import subprocess

import numpy as np

import bend_cell as bend
import cell
import correlated
import generalized
from collision_comparison import BASE, CORRECTION, FIELDS
from compare import HERE, WINDOWS

PREVIOUS = HERE / 'correlated'
OUTPUT = HERE / 'coupled'
# Two smaller contractions test the sensitivity to the number of VCI states.
# The two widths-only runs separate the optical change from line mixing.
MODELS = {'previous_widths': 0, 'previous_mixed': 0, 'coupled120_mixed': 120,
          'coupled320_mixed': 320, 'centrifugal_mixed': 495, 'coupled_widths': 495, 'coupled_mixed': 495}


def predict(exe, work, models=MODELS):
    """All detector grids here are independent of measured transmissions."""
    c6 = float(np.genfromtxt(FIELDS/'dispersion.csv', delimiter=',', names=True)['c6_au'])
    for case in ['pure', *bend.GAS]:
        if case == 'pure':
            temp, pressure = cell.TEMPERATURE, cell.PRESSURE_PA/cell.ATM_PA
            column = cell.COLUMN
            x = cell.START + np.arange(round((cell.STOP-cell.START)/cell.STEP)+1)*cell.STEP
            gas = []
        else:
            temp, pressure, length, n = bend.GAS[case]
            column = bend.column(temp, pressure, length)
            x = np.arange(570*n, 780*n+1)/n
            gas = ['--n2-fraction', str(1-bend.X_CO2)]
        grid = work/f'{case}-grid.txt'
        np.savetxt(grid, x, fmt='%.6f')
        for name, states in models.items():
            prefix = work/f'{case}-{name}'
            print('Predicting', prefix.name, flush=True)
            prefix.with_suffix('.ok').unlink(missing_ok=True)
            cmd = [exe, 'spectrum', BASE, prefix, CORRECTION, str(temp), '0', str(pressure),
                   str(cell.collision_width(c6, temp)), str(column), '--grid', grid,
                   '--molecular', PREVIOUS/'parameters-composite.csv', *gas]
            if states:
                cmd.extend(['--coupled', str(states)])
            if name == 'centrifugal_mixed':
                cmd.append('--no-coriolis')
            cmd.append('--mixing' if name.endswith('_mixed') else '--j-widths')
            with prefix.with_suffix('.log').open('w') as log:
                subprocess.run(cmd, check=True, stderr=log)
            prefix.with_suffix('.ok').write_text(str(states))


def verify(work, case):
    """Keep the electronic fields, thermal VCI problem and impact model fixed."""
    for model, count in MODELS.items():
        prefix = f'{case}-{model}'
        if (work/f'{prefix}.ok').read_text() != str(count):
            raise ValueError(f'Incomplete spectrum for {prefix}')
        if not filecmp.cmp(work/f'{case}-previous_mixed-bands.csv', work/f'{prefix}-bands.csv', shallow=False):
            raise ValueError(f'VCI origins changed for {prefix}')
        if model.endswith('_widths'):
            # Labels and origins must agree exactly. Independent dense solves
            # can differ by roundoff in the last printed strength digits.
            a, b = [np.loadtxt(work/f'{key}-transitions.csv', delimiter=',', skiprows=1)
                    for key in (prefix, prefix.replace('_widths', '_mixed'))]
            np.testing.assert_array_equal(a[:,:4], b[:,:4])
            np.testing.assert_allclose(a[:,4], b[:,4], atol=1.e-14, rtol=1.e-8)
        # The largest retained J may differ. Compare the shared ladder.
        a, b = [np.loadtxt(work/f'{case}-{name}-widths.csv', delimiter=',', skiprows=1)
                for name in ('previous_mixed', model)]
        n = min(len(a), len(b))
        np.testing.assert_allclose(a[:n], b[:n], atol=1.e-9, rtol=0.)


def compare_previous(dest):
    for filename in ['transmission.csv', 'bend/prediction.csv']:
        old, new = [np.genfromtxt(d/filename, delimiter=',', names=True) for d in (PREVIOUS, dest)]
        np.testing.assert_array_equal(old['cm_inv'], new['cm_inv'])
        if 'case' in old.dtype.names:
            np.testing.assert_array_equal(old['case'], new['case'])
        for key in ('widths', 'mixed'):
            np.testing.assert_allclose(old['T_composite_'+key], new['T_previous_'+key],
                                       atol=1.e-7, rtol=0.)


def changes(writer, case, region, x, curves):
    for key in ['previous_mixed', 'coupled120_mixed', 'coupled320_mixed', 'centrifugal_mixed']:
        diff = 100*(curves[key]-curves['coupled_mixed'])
        peak = np.argmax(abs(diff))
        writer.writerow([case, region, len(x), key, np.sqrt(np.mean(diff**2)), diff[peak], x[peak]])


def strengths(work, dest):
    """Collect both bend components and keep only the designated J=0 parents."""
    origins = np.genfromtxt(work/'pure-previous_mixed-bands.csv', delimiter=',', names=True,
                            encoding='utf-8', dtype=None)
    with (dest/'strengths.csv').open('w', newline='') as fp:
        out = csv.writer(fp, lineterminator='\n')
        out.writerow(['model', 'isotope', 'band', 'origin_cm_inv', 'ground_band_km_mol'])
        for model in MODELS:
            if model.endswith('_widths'):
                continue
            lines = np.genfromtxt(work/f'pure-{model}-transitions.csv', delimiter=',', names=True)
            for isotope, cutoff, band, nu, _ in origins:
                if cutoff != 8 or band not in ('bend', 'asym', 'low', 'high'):
                    continue
                sel = (lines['isotope']==isotope)&(lines['lower']==0)&(abs(lines['origin_cm']-nu)<1.e-6)
                if not sel.any():
                    raise ValueError(f'Check the {model} assignment for {isotope} {band}')
                out.writerow([model, isotope, band, nu, lines['km_mol'][sel].sum()])


def score(archive, work, dest):
    dest.mkdir(exist_ok=True, parents=True)
    (dest/'bend').mkdir(exist_ok=True)
    curves, tau, errors = {}, {}, {}
    verify(work, 'pure')
    x, observed = cell.measured(archive)
    for model in MODELS:
        curves[model], tau[model], errors[model] = cell.predict(work, 'pure-'+model, x)
    cell.write_scores(dest/'scores.csv', x, observed, curves, tau, errors)
    lo, hi, _ = WINDOWS[2]
    pair = (x>=lo)&(x<=hi)
    absorbed = 100*(1-np.column_stack([observed, *curves.values()])[pair])
    peaks = np.unique(absorbed.argmax(axis=0))
    np.savetxt(dest/'combination-peaks.csv', np.column_stack([x[pair], absorbed])[peaks],
               fmt='%.8f', delimiter=',', comments='',
               header='cm_inv,measured_pct,'+','.join(k+'_pct' for k in MODELS))
    keep = (x>=1900)&(x<=6600)
    header = 'cm_inv,'+','.join('T_'+name for name in MODELS)
    np.savetxt(dest/'transmission.csv', np.column_stack([x, *curves.values()])[keep],
               fmt='%.12g', delimiter=',', comments='', header=header)
    meshes = {'pure': errors}
    tables = []
    with (dest/'changes.csv').open('w', newline='') as fp:
        out = csv.writer(fp, lineterminator='\n')
        out.writerow(['cell','region','samples','reference','rms_delta_pp','largest_signed_delta_pp','at_cm_inv'])
        for lo, hi, title in WINDOWS[1:] + [(4600,5400,'2 micrometre'), (1900,6600,'Full range')]:
            mask = (x>=lo)&(x<=hi)
            changes(out, 'pure', title, x[mask], {k: v[mask] for k, v in curves.items()})
        for case, (_, _, _, n) in bend.GAS.items():
            verify(work, case)
            meshes[case] = {}
            curves = {}
            for model in MODELS:
                z, a = np.loadtxt(work/f'{case}-{model}-spectrum.csv', delimiter=',',
                                  skiprows=1, usecols=(0,1), unpack=True)
                np.testing.assert_allclose(z, np.arange(570*n,780*n+1)/n, rtol=0., atol=1.e-10)
                if not np.all(np.isfinite(a) & (a>=0.)):
                    raise ValueError('Invalid absorbance')
                t = 10.**(-a)
                y = curves[model] = bend.response(z, t, bend.PIXELS)
                coarse = bend.response(z[::2], t[::2], bend.PIXELS)
                meshes[case][model] = np.max(abs(y-coarse))
                if meshes[case][model] >= 1.e-4:
                    raise ValueError('Refine the bend grid')
            tables.append(np.column_stack([np.full_like(bend.PIXELS,case), bend.PIXELS, *curves.values()]))
            changes(out, case, 'Bend grid', bend.PIXELS, curves)
    np.savetxt(dest/'bend'/'prediction.csv', np.vstack(tables), delimiter=',', fmt='%.12g',
               header='case,'+header, comments='')
    bend.compare(dest/'bend', MODELS, 'coupled_mixed', digits=10)
    with (dest/'checks.csv').open('w', newline='') as fp:
        out = csv.writer(fp, lineterminator='\n')
        out.writerow(['cell','model','max_mesh_delta_T','max_R_width_delta_cm_inv_atm'])
        for case, mesh in meshes.items():
            for model, error in mesh.items():
                out.writerow([case, model, error, generalized.widths(work, case, model)])
    compare_previous(dest)
    strengths(work, dest)
    generalized.draw(dest, archive, keys=('T_previous_mixed', 'T_coupled_mixed'), labels=('Previous', 'Coupled'))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path)
    parser.add_argument('archive', type=Path)
    parser.add_argument('work', type=Path)
    parser.add_argument('--dest', type=Path, default=OUTPUT)
    parser.add_argument('--check-property', action='store_true',
                        help='Repeat the coupled pure gas with the desktop preset and Auto moments')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--rescore', action='store_true', help='Use completed raw spectra in work')
    mode.add_argument('--predict-only', action='store_true', help='Stop before reading measurements')
    args = parser.parse_args()
    if args.dest.resolve() == PREVIOUS.resolve():
        raise ValueError('Keep the previous predictions separate from this comparison')
    if not args.rescore:
        args.work.mkdir(exist_ok=True, parents=True)
        predict(args.exe.resolve(), args.work)
    if args.check_property:
        correlated.check_property(args.exe, args.work, coupled=True)
    if not args.predict_only:
        score(args.archive, args.work, args.dest)
