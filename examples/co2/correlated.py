"""Repeat the four CO2 gas cells with calculated MP2 and composite permanent moments."""
import argparse
import csv
from pathlib import Path
import subprocess

import numpy as np

import bend_cell as bend
import cell
import generalized
from collision_figure import block
from compare import HERE, WINDOWS, render

PREVIOUS = HERE / 'generalized'
OUTPUT = HERE / 'correlated'
METHODS = ('mp2', 'composite')
MODELS = [*generalized.MODELS, *(m+'_'+s for m in METHODS for s in ('widths', 'mixed'))]


def read(path):
    return np.genfromtxt(path, delimiter=',', names=True, dtype=None, encoding='utf-8')


def responses(cache):
    """Keep the geometry, rotor and TDHF terms fixed across moment methods."""
    tables = {m: cache/f'parameters-{m}.csv' for m in METHODS}
    old = read(PREVIOUS/'parameters.csv')
    for path in tables.values():
        new = read(path)
        np.testing.assert_array_equal(new['species'], old['species'])
        for key in ('bond_bohr', 'mass_u', 'B_cm_inv', 'alpha_au', 'C6_self_au', 'C6_cross_au', 'states'):
            np.testing.assert_allclose(new[key], old[key], atol=1.e-8, rtol=0.)
    # Cross-check against independent energy derivatives. Neither value
    # replaces the relaxed MP2 tensor supplied to the collision code.
    finite_field = [read(HERE/'collisions'/'quadrupole.csv')['mp2_Q_au'][0],
                    float(read(HERE/'bend-cell'/'n2.csv')['N2_mp2_Q_au'])]
    mp2 = read(tables['mp2'])['Q_zz_au']
    np.testing.assert_allclose(mp2, finite_field, rtol=0., atol=1.e-5)
    print('MP2 minus finite-field Qzz (au)', mp2-finite_field, flush=True)
    return tables


def validate(dest):
    """Compare every previously published column on its original detector grid."""
    for filename in ['transmission.csv', 'bend/prediction.csv']:
        previous, current = read(PREVIOUS/filename), read(dest/filename)
        for key in previous.dtype.names:
            np.testing.assert_allclose(current[key], previous[key], rtol=0., atol=1.e-7, err_msg=key)
        difference = np.max(abs(current['T_mp2_mixed'] - current['T_general_mp2_Q']))
        print(filename, 'max change in T using automatic MP2 moments', difference)
        if not difference < 1.e-5:
            raise ArithmeticError('Check the automatic and finite-field MP2 comparison')


def changes(dest, panels):
    with (dest/'changes.csv').open('w', encoding='utf-8', newline='') as fp:
        out = csv.writer(fp, lineterminator='\n')
        out.writerow(['region', 'case', 'samples', 'model', 'reference',
                      'rms_change_pp', 'largest_signed_change_pp', 'at_cm_inv'])
        for label, case, _, _, _, _, x, _, sample, _ in panels:
            for name, reference in [('general_mixed', 'special_mixed'),
                                    ('mp2_mixed', 'special_mixed'),
                                    ('composite_mixed', 'special_mixed'),
                                    ('composite_mixed', 'general_mixed'),
                                    ('composite_mixed', 'mp2_mixed'),
                                    ('mp2_mixed', 'general_mp2_Q')]:
                delta = 100*(sample['T_'+reference] - sample['T_'+name])
                peak = np.argmax(abs(delta))
                out.writerow([label, case, len(x), name, reference,
                              np.sqrt(np.mean(delta**2)), delta[peak], x[peak]])


def data(dest, archive):
    x, observed = cell.measured(archive)
    pure = read(dest/'transmission.csv')
    pure_panels = []
    for lo, hi, name in [WINDOWS[2], WINDOWS[1], (4600, 5400, 'Weak bands near 2 µm')]:
        sel = (x>=lo)&(x<=hi)
        grid = pure[(pure['cm_inv']>=lo)&(pure['cm_inv']<=hi)]
        np.testing.assert_allclose(grid['cm_inv'], x[sel], rtol=0., atol=1.e-6)
        top, step = {3500:(100,50), 2240:(100,40), 4600:(12,100)}[lo]
        pure_panels.append((name, 'pure', lo, hi, top, step, x[sel], observed[sel], grid, grid))
    sample = read(dest/'bend'/'comparison.csv')
    grid = read(dest/'bend'/'prediction.csv')
    cells = []
    for case, (temp, atm, length, _) in bend.GAS.items():
        s, g = sample[sample['case']==case], grid[grid['case']==case]
        name = f'Cell {case}    /    {temp} K    /    {atm:g} atm    /    {length:g} m'
        cells.append((name, case, 580, 770, 60 if case==11 else 100, 20,
                      s['cm_inv'], s['T_measured'], s, g))
    return pure_panels, cells


def figure(dest, filename, title, caption, panels):
    gp = f"""
set encoding utf8
set term pngcairo size 1880,1830 font 'Segoe UI,17' noenhanced background '#ffffff'
set output '{filename}.png'
set multiplot
set key off
set border 0
set tics scale 0 nomirror textcolor rgb '#41596b' font 'Segoe UI,15'
set grid xtics ytics back lc rgb '#dce5eb' dt 1
set xzeroaxis lc rgb '#a2b3c0' lw 1.5
set lmargin at screen .082
set rmargin at screen .963
set label 1 '{title}' at screen .043,.968 font 'Segoe UI Semibold,28' tc rgb '#102f45'
set label 2 '{caption}' at screen .963,.966 right tc rgb '#41596b'
set style line 1 lc rgb '#08776e' lw 3
set style line 2 lc rgb '#a43272' lw 3 dt (6,3)
set style line 3 lc rgb '#687c8e' lw 2.8
set style line 4 lc rgb '#bb560e' lw 2.8 dt (2,2)
set style line 5 lc rgb '#304a9d' lw 3
set label 8 'With line mixing' at screen .963,.927 right tc rgb '#41596b'
set label 9 'Wavenumber (cm⁻¹)' at screen .525,.024 center tc rgb '#41596b'
"""
    for i, (name, loc) in enumerate([('Measured', .045), ('Specialized', .197),
                                     ('General RHF', .356), ('General MP2', .524),
                                     ('General composite', .691)], 1):
        gp += f"""
set arrow {i} from screen {loc},.927 to screen {loc+.033},.927 nohead ls {i}
set label {i+2} '{name}' at screen {loc+.043},.927 tc rgb '#102f45'
"""
    models = ['T_'+m+'_mixed' for m in ['special', 'general', *METHODS]]
    for i, (name, case, lo, hi, top, step, x, obs, sample, grid) in enumerate(panels):
        special, rhf, mp2, corrected = (100*(1-grid[m]) for m in models)
        change = [mp2-special, corrected-special]
        peak = np.max(np.abs(change))
        decade = 10.**np.floor(np.log10(peak)) if peak else 1.
        scale = next(v*decade for v in (1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10) if v*decade>=peak)
        measured = 'l ls 1' if case == 'pure' else 'p ls 1 pt 7 ps 1.2'
        rms = [100*np.sqrt(np.mean((sample[key]-obs)**2)) for key in models]
        stats = (f'RMS error (pp)    Specialized  {rms[0]:.3f}     RHF  {rms[1]:.3f}'
                 f'     MP2  {rms[2]:.3f}     Composite  {rms[3]:.3f}')
        y = .878-.28*i
        gp += block('measured', x, 100*(1-obs))
        gp += block('model', grid['cm_inv'], special, rhf, mp2, corrected, *change)
        gp += f"""
set label 11 '{name}' at screen .043,{y} tc rgb '#102f45' font 'Segoe UI Semibold,19'
set label 12 '{stats}' at screen .963,{y} right tc rgb '#41596b' font 'Segoe UI,16'
set tmargin at screen {y-.019}
set bmargin at screen {y-.147}
set xrange [{lo}:{hi}]
set yrange [{-.02*top}:{1.04*top}]
set ylabel 'Absorbed (%)' tc rgb '#41596b'
set ytics 0,{top/4},{top}
set xtics {step} nomirror scale 0
set format x ''
plot $model u 1:3 w l ls 3, '' u 1:5 w l ls 5, '' u 1:2 w l ls 2, '' u 1:4 w l ls 4, $measured u 1:2 w {measured}
unset label
unset arrow
unset ylabel
set label 13 'MP2 and composite − specialized (pp)' at screen .963,{y-.161} right font 'Segoe UI,14' tc rgb '#41596b'
set tmargin at screen {y-.174}
set bmargin at screen {y-.225}
set format x '%.0f'
set yrange [{-1.08*scale}:{1.08*scale}]
set ytics {-scale},{scale},{scale}
plot $model u 1:7 w l ls 5, '' u 1:6 w l ls 4
unset label
"""
    render(dest, gp+'unset multiplot\n')


def check_property(exe, work, *, coupled=False):
    """Run Auto on the saved optical grid using the desktop property workflow."""
    app = HERE.parents[1]/'HartreeFock'
    path = work/('ui-coupled.csv' if coupled else 'ui-composite.csv')
    flags = ['--coupled'] if coupled else []
    subprocess.run([exe.resolve(), 'preset', app/'aug-cc-pvtz.1.nw', generalized.BASE,
                    generalized.CORRECTION, path, '--moment-correction', app/'aug-cc-pvdz.1.nw',
                    *flags, '--spherical', '--mixing'], check=True)
    x, y = np.loadtxt(path, skiprows=1, delimiter=',', unpack=True)
    if len(x)!=19585 or not np.all(np.diff(x)>0):
        raise ValueError('Unexpected desktop detector grid')
    t, _, _ = cell.predict(work, 'pure-coupled_mixed' if coupled else 'pure-composite_mixed', x)
    print('Maximum difference from desktop absorption', np.max(abs(y-(1-t))))
    np.testing.assert_allclose(y, 1-t, atol=1.e-7, rtol=0.)


def main(args):
    args.work.mkdir(exist_ok=True, parents=True)
    args.dest.mkdir(exist_ok=True, parents=True)
    if args.dest.resolve() == PREVIOUS.resolve():
        raise ValueError('Keep the original RHF predictions separate from the correlated results')
    tables = responses(args.cache)
    if not args.rescore:
        generalized.predict(args.exe.resolve(), args.work, PREVIOUS, tables)
    if args.check_property:
        check_property(args.exe, args.work)
    if args.predict_only:
        return
    generalized.score(args.archive, args.work, args.dest, MODELS)
    validate(args.dest)
    pure, cells = data(args.dest, args.archive)
    changes(args.dest, pure + cells)
    figure(args.dest, 'pure', 'Pure CO₂ absorption', '296.75 K    /    1.02 bar    /    30.28 mm', pure)
    figure(args.dest, 'bend', 'CO₂ bend in nitrogen', '1% CO₂    /    99% N₂    /    Bulanin measurements', cells)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path)
    parser.add_argument('archive', type=Path)
    parser.add_argument('work', type=Path)
    parser.add_argument('--cache', type=Path, default=OUTPUT)
    parser.add_argument('--dest', type=Path, default=OUTPUT)
    parser.add_argument('--check-property', action='store_true', help='Repeat through the CO2 preset with Auto')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--rescore', action='store_true', help='Reuse completed raw spectra in work')
    mode.add_argument('--predict-only', action='store_true', help='Stop before reading measurements')
    main(parser.parse_args())
