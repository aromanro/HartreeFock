"""General vs dedicated impact models on unchanged spherical CO2 line lists."""
import argparse
import csv
from pathlib import Path
import filecmp
import subprocess
import numpy as np

import bend_cell as bend
import cell
from collision_comparison import BASE, CORRECTION, FIELDS
from compare import HERE, WINDOWS, render
from collision_figure import block

MODELS = ['special_widths', 'general_widths', 'special_mixed', 'general_mixed', 'general_mp2_Q']

# No experimental spectra are read by the solver. These inputs are two
# independent electronic calculations of the permanent quadrupoles.
def predict(exe, work, cache, extra_tables=None):
    nitrogen = np.genfromtxt(HERE/'bend-cell'/'n2.csv', delimiter=',', names=True)
    b, q, cross = (float(nitrogen[k]) for k in ('N2_Be_cm_inv', 'N2_mp2_Q_au', 'CO2_N2_C6_au'))
    qco = np.genfromtxt(HERE/'collisions'/'quadrupole.csv', delimiter=',', names=True)['mp2_Q_au'][0]
    c6 = float(np.genfromtxt(FIELDS/'dispersion.csv', delimiter=',', names=True)['c6_au'])
    for case in ['pure', *bend.GAS]:
        pure = case == 'pure'
        if pure:
            temp, pressure = cell.TEMPERATURE, cell.PRESSURE_PA/cell.ATM_PA
            column = cell.COLUMN
            x = cell.START + np.arange(round((cell.STOP-cell.START)/cell.STEP)+1)*cell.STEP
        else:
            temp, pressure, length, n = bend.GAS[case]
            column = bend.column(temp,pressure,length)
            x = np.arange(570*n,780*n+1)/n
        grid = work/f'{case}-grid.txt'
        np.savetxt(grid, x, fmt='%.6f')
        specialized = [] if pure else ['--nitrogen',str(1-bend.X_CO2),str(b),str(abs(q)),str(cross)]
        general = ['--molecular', cache]
        if not pure:
            general += ['--n2-fraction',str(1-bend.X_CO2)]
        control = general + ['--mp2-moments',str(abs(qco)),str(abs(q))]
        variants = {'general_mixed':general+['--mixing'],
                    'general_widths':general+['--j-widths'],
                    'general_mp2_Q':control+['--mixing'],
                    'special_mixed':specialized+['--mixing'],
                    'special_widths':specialized+['--j-widths']}
        if pure:
            variants.update(general_capture=general, special_capture=[])
        for label, table in (extra_tables or {}).items():
            flags = ['--molecular', table]
            if not pure:
                flags += ['--n2-fraction',str(1-bend.X_CO2)]
            variants[label+'_mixed'] = flags + ['--mixing']
            variants[label+'_widths'] = flags + ['--j-widths']
        for name, flags in variants.items():
            prefix = work/f'{case}-{name}'
            print('Predicting',prefix.name,flush=True)
            prefix.with_suffix('.ok').unlink(missing_ok=True)
            cmd = [exe,'spectrum',BASE,prefix,CORRECTION,str(temp),'0',str(pressure),
                   str(cell.collision_width(c6,temp)),str(column),'--grid',grid,*flags]
            with prefix.with_suffix('.log').open('w') as log:
                subprocess.run(cmd,check=True,stderr=log)
            prefix.with_suffix('.ok').touch()


def verify_inputs(work, case, models):
    for model in models:
        if not (work/f'{case}-{model}.ok').exists():
            raise ValueError(f'Incomplete calculation for {case}-{model}')
        for table in ('rotors', 'bands', 'transitions'):
            if not filecmp.cmp(work/f'{case}-{model}-{table}.csv',
                               work/f'{case}-special_mixed-{table}.csv', shallow=False):
                raise ValueError(f'Changed {table} for {case}-{model}')


def widths(work, case, model):
    table = np.genfromtxt(work/f'{case}-{model}-widths.csv', names=True, delimiter=',')
    delta = np.max(abs(table['R_width']-table['R_width_finer']))
    if not delta < 1.e-4:
        raise ArithmeticError('Check collision quadrature convergence')
    return delta


def pure_cell(archive, work, dest, models=MODELS):
    names = ['special_capture','general_capture',*models]
    verify_inputs(work, 'pure', names)
    x, observed = cell.measured(archive)
    curves, tau, errors = {}, {}, {}
    for name in names:
        curves[name], tau[name], errors[name] = cell.predict(work, 'pure-'+name, x)
    use = (x>=1900)&(x<=6600)
    prev = np.loadtxt(HERE/'collisions'/'transmission.csv', delimiter=',', skiprows=1)
    np.testing.assert_allclose(x[use], prev[:,0], atol=1e-5, rtol=0.)
    for i, key in enumerate(('special_capture','special_widths','special_mixed'),1):
        np.testing.assert_allclose(curves[key][use], prev[:,i], atol=1e-7, rtol=0.)
    cell.write_scores(dest/'scores.csv', x, observed, curves, tau, errors)
    lo, hi, _ = WINDOWS[2]
    region = (x>=lo)&(x<=hi)
    mixed = [name for name in models if name.endswith('_mixed') or name=='general_mp2_Q']
    absorption = 100*(1-np.column_stack([observed,*(curves[k] for k in mixed)])[region])
    peaks = np.unique(absorption.argmax(axis=0))
    np.savetxt(dest/'combination-peaks.csv', np.column_stack([x[region],absorption])[peaks],
               fmt='%.8f', delimiter=',', comments='',
               header='cm_inv,measured_pct,'+','.join(k+'_pct' for k in mixed))
    j_widths = [np.genfromtxt(work/f'pure-{name}-widths.csv', names=True, delimiter=',') for name in mixed]
    j = j_widths[1]['J']
    for r in j_widths:
        np.testing.assert_array_equal(j, r['J'][:len(j)])
    np.savetxt(dest/'R-widths.csv', np.column_stack([j,*(r['R_width'][:len(j)] for r in j_widths)]),
               fmt='%.12g', delimiter=',', comments='',
               header='J,'+','.join(k+'_cm_inv_atm' for k in mixed))
    np.savetxt(dest/'transmission.csv', np.column_stack([x,*curves.values()])[use],
               fmt='%.12g', delimiter=',', comments='', header='cm_inv,'+','.join('T_'+n for n in names))
    return errors


def bend_cells(work, dest, models=MODELS):
    dest.mkdir(exist_ok=True)
    prev = np.loadtxt(HERE/'bend-cell'/'prediction.csv', delimiter=',', skiprows=1)
    results, errors = [], {}
    for case, (_, _, _, n) in bend.GAS.items():
        verify_inputs(work, case, models)
        old = prev[prev[:,0]==case]
        np.testing.assert_array_equal(bend.PIXELS, old[:,1])
        cols = [old[:,0], bend.PIXELS]
        errors[case] = {}
        for name in models:
            x, absorbance = np.loadtxt(work/f'{case}-{name}-spectrum.csv', delimiter=',',
                                       skiprows=1, usecols=(0,1), unpack=True)
            np.testing.assert_allclose(x, np.arange(570*n,780*n+1)/n, rtol=0., atol=1.e-10)
            if not np.all(np.isfinite(absorbance) & (absorbance>=0)):
                raise ValueError('Invalid absorbance')
            t = 10.**(-absorbance)
            y = bend.response(x,t,bend.PIXELS)
            coarse = bend.response(x[::2],t[::2],bend.PIXELS)
            errors[case][name] = np.max(abs(y-coarse))
            if not errors[case][name] < 1.e-4:
                raise ArithmeticError('Check opacity grid convergence')
            if name.startswith('special_'):
                np.testing.assert_allclose(y,old[:,2 if name=='special_widths' else 3],atol=1.e-7,rtol=0.)
            cols.append(y)
        results.append(np.column_stack(cols))
    np.savetxt(dest/'prediction.csv', np.vstack(results), delimiter=',', fmt='%.12g', comments='',
               header='case,cm_inv,'+','.join('T_'+name for name in models))
    bend.compare(dest, models, 'composite_mixed' if 'composite_mixed' in models else 'general_mixed', digits=10)
    return errors


def score(archive, work, dest, models=MODELS):
    mesh = {'pure':pure_cell(archive,work,dest,models), **bend_cells(work,dest/'bend',models)}
    with (dest/'checks.csv').open('w',newline='') as f:
        out = csv.writer(f, lineterminator='\n')
        out.writerow(['cell','model','max_mesh_delta_T','max_R_width_delta_cm_inv_atm'])
        for case, errors in mesh.items():
            for name, error in errors.items():
                check = not name.startswith('special_') and name!='general_capture'
                out.writerow([case,name,f'{error:.6g}',f'{widths(work,case,name):.6g}' if check else ''])


def figure(dest, filename, title, caption, panels, *,
           keys=('T_special_mixed', 'T_general_mixed'), labels=('Specialized', 'General')):
    gp = f"""
set encoding utf8
set term pngcairo size 1700,1650 font 'Segoe UI,16' noenhanced background '#ffffff'
set output '{filename}.png'
set multiplot
set key off
set border 1 lc rgb '#acbecd' lw 1.5
set tics scale 0 nomirror textcolor rgb '#41596b' font 'Segoe UI,14'
set grid ytics back lc rgb '#dce5eb'
set lmargin at screen .082
set rmargin at screen .968
set label 1 '{title}' at screen .042,.966 font 'Segoe UI Semibold,26' tc rgb '#102f45'
set label 2 '{caption}' at screen .968,.964 right tc rgb '#41596b'
set style line 1 lc rgb '#08776e' lw 3
set style line 2 lc rgb '#a43272' lw 3 dt (5,3)
set style line 3 lc rgb '#304a9d' lw 3
set style line 4 lc rgb '#52667b' lw 2
set arrow 1 from screen .082,.921 to screen .119,.921 nohead ls 1
set label 3 'Measured' at screen .13,.921 tc rgb '#08776e'
set arrow 2 from screen .31,.921 to screen .347,.921 nohead ls 2
set label 4 '{labels[0]}' at screen .358,.921 tc rgb '#a43272'
set arrow 3 from screen .55,.921 to screen .587,.921 nohead ls 3
set label 5 '{labels[1]}' at screen .598,.921 tc rgb '#304a9d'
set label 6 'Both with line mixing' at screen .968,.921 right tc rgb '#41596b'
set label 7 'Wavenumber (cm⁻¹)' at screen .525,.025 center tc rgb '#41596b'
"""
    for i, (name, lo, hi, top, step, x, obs, sample, curves, dots) in enumerate(panels):
        a = 100*(1-obs)
        b, c = (100*(1-curves[key]) for key in keys)
        d = c-b
        z = curves['cm_inv']
        delta = np.max(abs(d[(z>=lo)&(z<=hi)]))
        decade = 10.**np.floor(np.log10(delta)) if delta else 1.
        scale = next(v*decade for v in [1,2,3,4,5,8,10] if v*decade>=delta)
        measured = 'p ls 1 pt 7 ps 1.25' if dots else 'l ls 1'
        rms = [100*np.sqrt(np.mean((sample[key]-obs)**2)) for key in keys]
        y = .879-.28*i
        gp += block('source',x,a)+block('model',z,b,c,d)
        gp += f"""
set label 11 '{name}' at screen .082,{y} tc rgb '#102f45' font 'Segoe UI Semibold,18'
set label 12 'RMS error (pp)     {labels[0]}  {rms[0]:.3f}      {labels[1]}  {rms[1]:.3f}' at screen .968,{y} right tc rgb '#41596b'
set tmargin at screen {y-.017}
set bmargin at screen {y-.154}
set xrange [{lo}:{hi}]
set yrange [{-.02*top}:{1.04*top}]
set ylabel 'Absorbed (%)' tc rgb '#41596b'
set ytics 0,{top/4},{top}
unset xtics
plot $model u 1:3 w l ls 3, '' u 1:2 w l ls 2, $source u 1:2 w {measured}
unset label
unset arrow
unset ylabel
set label 13 '{labels[1]} − {labels[0].lower()} (pp)' at screen .968,{y-.165} right font 'Segoe UI,13' tc rgb '#52667b'
set tmargin at screen {y-.18}
set bmargin at screen {y-.224}
set xtics {step} nomirror scale 0 tc rgb '#41596b' font 'Segoe UI,14'
set yrange [{-1.08*scale}:{1.08*scale}]
set ytics {float(-scale)},{float(scale)},{float(scale)}
plot 0 lc rgb '#acbecd', $model u 1:4 w l ls 4
unset label
"""
    render(dest, gp+'unset multiplot\n')


def draw(dest, archive, **style):
    x,t = cell.measured(archive)
    pure = np.genfromtxt(dest/'transmission.csv', delimiter=',', names=True)
    panels = []
    for lo,hi,name in [WINDOWS[2],WINDOWS[1],(4600,5400,'Weak bands near 2 µm')]:
        sel = (x>=lo)&(x<=hi)
        p = pure[(pure['cm_inv']>=lo)&(pure['cm_inv']<=hi)]
        np.testing.assert_allclose(p['cm_inv'],x[sel],rtol=0.,atol=1.e-6)
        top,step = {3500:(100,50),2240:(100,40),4600:(12,100)}[lo]
        panels.append((name,lo,hi,top,step,x[sel],t[sel],p,p,False))
    figure(dest,'pure','Pure CO₂ absorption','296.75 K    /    1.02 bar    /    30.28 mm',panels, **style)
    sample = np.genfromtxt(dest/'bend'/'comparison.csv', delimiter=',', names=True)
    curves = np.genfromtxt(dest/'bend'/'prediction.csv', delimiter=',', names=True)
    panels = []
    for case,(temp,atm,length,_) in bend.GAS.items():
        s,p = sample[sample['case']==case],curves[curves['case']==case]
        name = f'Cell {case}    /    {temp} K    /    {atm:g} atm    /    {length:g} m'
        panels.append((name,580,770,60 if case==11 else 100,20,s['cm_inv'],s['T_measured'],s,p,True))
    figure(dest,'bend','CO₂ bend in nitrogen','1% CO₂    /    99% N₂    /    Bulanin measurements',panels, **style)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path)
    parser.add_argument('archive', type=Path)
    parser.add_argument('work', type=Path)
    parser.add_argument('--cache', type=Path, default=HERE/'generalized')
    parser.add_argument('--dest', type=Path, default=HERE/'generalized')
    parser.add_argument('--rescore', action='store_true', help='Use completed raw spectra in work')
    args = parser.parse_args()
    args.work.mkdir(exist_ok=True, parents=True)
    args.dest.mkdir(exist_ok=True, parents=True)
    if not args.rescore:
        predict(args.exe.resolve(), args.work, args.cache)
    score(args.archive, args.work, args.dest)
    draw(args.dest, args.archive)
