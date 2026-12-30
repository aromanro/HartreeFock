"""Absolute CO2 bend comparison with Bulanin's 1% in nitrogen measurements.

Only the gas conditions, electronic calculations and the instrument response
enter predict(). The measured transmissions are first read inside compare().
"""
import argparse
import csv
from pathlib import Path
import subprocess

import numpy as np

from cell import ATM_PA, GAS_CONSTANT, collision_width
from collision_comparison import BASE, CORRECTION, FIELDS
from compare import HERE

# NASA TM-75102 Appendix 1. ID -> K, atm, m, fine grid points per cm^-1.
GAS = {2: (213, .1976, 4.97, 500), 11: (293, .0100, 48.74, 4000), 7: (293, 1.003, 48.74, 200)}
X_CO2 = .01
MODELS = {'rotational': '--j-widths', 'mixed': '--mixing'}
PIXELS = np.arange(580., 770.125, .25)
WINDOWS = {'P side': (645, 662), 'central': (662, 674), 'R side': (674, 690),
           'bend': (645, 690), 'full': (580, 770)}


def column(T, pressure, length):
    return X_CO2 * pressure * ATM_PA * length / (GAS_CONSTANT * T * 1e4)


def response(x, transmission, samples):
    """HARTCODE section III, variable Gaussian HWHM and a six-HWHM span."""
    result = np.empty_like(samples, dtype=float)
    step = (x[-1] - x[0]) / (x.size - 1)
    for i, nu in enumerate(samples):
        h = .00537*nu - 1.64 if nu < 637 else .00402*nu - 1.345
        if not (x[0] < nu-3*h and nu+3*h < x[-1]):
            raise ValueError('Insufficient padding for instrument convolution')
        # Midpoint cells. Give each end cell only its overlap with the aperture.
        a, b = (nu-3*h-x[0])/step, (nu+3*h-x[0])/step
        left, right = round(a), round(b)
        s = slice(left, right+1)
        w = np.exp(-np.log(2.)*((x[s]-nu)/h)**2)
        w[0] *= left+.5-a
        w[-1] *= b+.5-right
        result[i] = np.sum(w*transmission[s])/w.sum()
    return result


def predict(exe, work, dest):
    partner = np.genfromtxt(HERE/'bend-cell'/'n2.csv', delimiter=',', names=True)
    b, q, c6 = (float(partner[k]) for k in ('N2_Be_cm_inv', 'N2_mp2_Q_au', 'CO2_N2_C6_au'))
    self_c6 = float(np.genfromtxt(FIELDS/'dispersion.csv', delimiter=',', names=True)['c6_au'])
    # For the CLI's separate rigid-rotor control only. The reported spectrum
    # uses individually calculated widths and transfers for every transition.
    mu_ratio = .5*(1+44.0095/(2*float(partner['N_mass_u'])))
    curves, checks, controls = [], [], []
    for case, (T, atm, length, n) in GAS.items():
        amount = column(T, atm, length)
        common = (X_CO2*collision_width(self_c6, T)
                  + (1-X_CO2)*np.sqrt(mu_ratio)*collision_width(c6, T))
        grid = work / f'grid-{case}.txt'
        np.savetxt(grid, np.arange(570*n, 780*n+1)/n, fmt='%.6f')
        columns = [np.full(PIXELS.shape, case), PIXELS]
        for name, flag in MODELS.items():
            prefix = f'{case}-{name}'
            print('Predicting', prefix, 'at', T, 'K,', atm, 'atm,', amount, 'mol/cm²', flush=True)
            args = [exe, 'spectrum', BASE, work/prefix, CORRECTION, str(T), '0', str(atm),
                    str(common), str(amount), '--grid', grid, '--nitrogen', str(1-X_CO2),
                    str(b), str(abs(q)), str(c6)]
            if name == 'mixed':
                args.append('--branches')
            args.append(flag)
            with (work/f'{prefix}.log').open('w') as log:
                subprocess.run(args, check=True, stderr=log)
            x, absorbance = np.loadtxt(work/f'{prefix}-spectrum.csv', delimiter=',', skiprows=1,
                                       usecols=(0, 1), unpack=True)
            np.testing.assert_allclose(x, np.arange(570*n, 780*n+1)/n, rtol=0., atol=1e-10)
            transmission = 10.**(-absorbance)
            if not np.all((0 <= transmission) & (transmission <= 1)):
                raise ArithmeticError('Unphysical transmission')
            calculated = response(x, transmission, PIXELS)
            if name == 'mixed':
                z, ap, aq, ar = np.loadtxt(work/f'{prefix}-branches.csv', delimiter=',',
                                          skiprows=1, unpack=True)
                np.testing.assert_array_equal(x, z)
                # Check that splitting into three independent relaxation
                # matrices reconstructs the original monochromatic transmission.
                np.testing.assert_allclose(10.**(-(ap+aq+ar)), transmission, atol=1e-6, rtol=0.)
                # Remove the specified branch *before* Beer-Lambert and the
                # instrument. These absorption changes need not be additive.
                tests = [response(x, 10.**(-a), PIXELS) for a in (aq+ar, ap+ar, ap+aq, aq)]
                controls.append(np.column_stack([*columns[:2], calculated, *tests]))
            coarse = response(x[::2], transmission[::2], PIXELS)
            error = np.max(np.abs(calculated-coarse))
            widths = np.genfromtxt(work/f'{prefix}-n2-widths.csv', names=True, delimiter=',')
            delta = np.max(abs(widths['R_width']-widths['R_width_finer']))
            print('Max change in transmission on mesh doubling', error, 'width change', delta, flush=True)
            if error > 1e-4 or delta > 1e-4:
                raise ArithmeticError('Check grid and collision convergence')
            checks.append([case, name, T, atm, length, X_CO2, amount, 1/n, error, delta])
            columns.append(calculated)
        curves.append(np.column_stack(columns))
    np.savetxt(dest/'prediction.csv', np.vstack(curves), delimiter=',', fmt='%.11g',
               header='case,cm_inv,T_rotational,T_mixed', comments='')
    np.savetxt(dest/'branches.csv', np.vstack(controls), delimiter=',', fmt='%.11g',
               header='case,cm_inv,T_mixed,T_without_P,T_without_Q,T_without_R,T_Q_only', comments='')
    with (dest/'checks.csv').open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['case','model','T_K','pressure_atm','length_m','x_CO2','mol_cm2',
                         'step_cm_inv','max_T_grid_change','max_R_width_change_cm_inv_per_atm'])
        writer.writerows(checks)


def compare(dest, models=MODELS, summary='mixed', digits=7):
    observed = np.genfromtxt(HERE/'bend-cell'/'experiment.csv', names=True, delimiter=',')
    prediction = np.loadtxt(dest/'prediction.csv', delimiter=',', skiprows=1)
    scores, pairs = [], []
    for case in GAS:
        mask = np.isfinite(observed[f'T{case}'])
        x, t = observed['cm_inv'][mask], observed[f'T{case}'][mask]
        if not (np.all(np.diff(x)>0) and np.all((0 <= t) & (t <= 1))):
            raise ValueError('Check measurement table')
        p = prediction[prediction[:,0]==case]
        idx = np.searchsorted(p[:,1], x)
        np.testing.assert_array_equal(x, p[idx,1])
        pairs.append(np.column_stack([p[idx,:2], t, p[idx,2:]]))
        for window, (lo, hi) in WINDOWS.items():
            use = (x>=lo)&(x<=hi)
            z = x[use]
            if z[0]!=lo or z[-1]!=hi:
                raise ValueError('Missing window boundary')
            def area(y):
                return np.sum(.5*(y[1:]+y[:-1])*np.diff(z))
            data = 1-t[use]
            for k, model in enumerate(models):
                calc = 1-p[idx[use],k+2]
                rmse = np.sqrt(np.mean((calc-data)**2))*100
                vals = [area(data), area(calc), 100*area(data)/(hi-lo), 100*area(calc)/(hi-lo),
                        100*area(calc-data)/(hi-lo), rmse, z[data.argmax()], z[calc.argmax()],
                        100*data.max(), 100*calc.max()]
                scores.append([case,window,lo,hi,z.size,model,*[f'{v:.{digits}g}' for v in vals]])
                if model==summary:
                    print(case, window, 'absorbed % measured vs', summary, 'bias, RMS (pp)',
                          *[round(v, 3) for v in vals[2:6]])
    np.savetxt(dest/'comparison.csv', np.vstack(pairs), delimiter=',', fmt='%.11g', comments='',
               header='case,cm_inv,T_measured,'+','.join('T_'+model for model in models))
    with (dest/'scores.csv').open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['case','region','from_cm_inv','to_cm_inv','points','model','EW_meas_cm_inv',
                         'EW_calc_cm_inv','mean_meas_pct','mean_calc_pct','bias_pp','rmse_pp',
                         'max_meas_cm_inv','max_calc_cm_inv','max_meas_pct','max_calc_pct'])
        writer.writerows(scores)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path)
    parser.add_argument('work', type=Path)
    parser.add_argument('--dest', type=Path, default=HERE/'bend-cell')
    parser.add_argument('--rescore', action='store_true')
    parser.add_argument('--predict-only', action='store_true')
    args = parser.parse_args()
    args.work.mkdir(exist_ok=True, parents=True)
    args.dest.mkdir(exist_ok=True, parents=True)
    if not args.rescore:
        predict(args.exe.resolve(), args.work, args.dest)
    if not args.predict_only:
        compare(args.dest)
        from bend_figure import draw
        draw(args.dest)
