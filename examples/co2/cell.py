"""Cartesian aug-cc-pVDZ transmission for Dammann et al. (2024), condition 1.

Run with the Release hartreefock_co2 binary, the publisher's supplementary
ZIP and a work directory. Requires NumPy and gnuplot. No measured strengths,
positions, widths, calibration offsets or line lists enter the calculation.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import io
import math
from pathlib import Path
import subprocess
import zipfile

import numpy as np

from compare import HERE, MODELS, WINDOWS, render

TEMPERATURE = 296.75
PRESSURE_PA = 1.02e5
MOLE_FRACTION = 1.0
# Assume the DTU instrument's 30.28 mm absorption path. Dammann et al.
# (2024) print cm, conflicting with Christiansen et al. (2016), Fig. 1,
# and Westlye et al. (2022), Sec. 2.1. See cell.md for the source checks.
LENGTH_M = .03028
GAS_CONSTANT = 8.31446261815324
COLUMN = MOLE_FRACTION * PRESSURE_PA * LENGTH_M / (GAS_CONSTANT * TEMPERATURE) / 1e4
ATM_PA = 101325.
STEP = .01
START, STOP = 1400, 7100
SOURCE = ('supplementary_material/transmissivity_spectra/'
          'Dammann2024_DTU_CHEC_HTPGC_transmissivity_spectrum_1.txt')
ARCHIVE_SHA256 = '5c665e3489ed139e68c2f9830cc290ccbf245292ff2101d06ffbef355132d132'
CASES = {'mp2': ('mp2', 1.), 'composite': ('composite', 1.), 'diffuse': ('diffuse', 1.),
         'half_width': ('mp2', .5), 'double_width': ('mp2', 2.)}
CONTROL_WINDOWS = [(2000, 2700), (3200, 4100)]
DOPPLER_STEP = .00025


def capture_coefficient(c6, temperature=TEMPERATURE):
    """Thermal average of v_rel * sigma in m³/s. C6 in Eh a0^6.

    Isotropic -C6/r^6 capture with complete loss of phase on capture.
    At relative energy E the centrifugal barrier gives
    sigma(E) = 3 pi (C6 / (4 E))^(1/3). Average v*sigma over Maxwell
    relative energies. This is a model of dephasing, not a scattering
    calculation of the individual rotational line widths.
    """
    if not (math.isfinite(c6) and c6 > 0 and math.isfinite(temperature) and temperature > 0):
        raise ValueError('Expected positive finite dispersion coefficient and temperature')
    kT = 1.380649e-23 * temperature
    mu = .5 * .0440095 / 6.02214076e23  # relative mass, kg
    c6_si = c6 * 4.3597447222060e-18 * (5.29177210544e-11)**6
    return (3 * math.pi * (c6_si / (4*kT))**(1/3) * math.sqrt(2*kT/mu)
            * math.gamma(5/3) / math.gamma(3/2))


def collision_width(c6, temperature=TEMPERATURE):
    """Estimate a common CO2 self HWHM in cm^-1/atm."""
    coefficient = capture_coefficient(c6, temperature)
    density = ATM_PA/(1.380649e-23 * temperature)
    return density * coefficient / (2 * math.pi * 29979245800.)


def encounter_distance(c6, temperature=TEMPERATURE, pressure_pa=PRESSURE_PA):
    """Mean distance in metres between model captures of one CO2 molecule.

    The collision rate uses relative speeds. The distance traveled by the
    molecule uses the mean single-particle speed. This does not set LENGTH_M.
    """
    if not math.isfinite(pressure_pa) or pressure_pa <= 0:
        raise ValueError('Expected positive finite gas pressure')
    coefficient = capture_coefficient(c6, temperature)
    kT = 1.380649e-23 * temperature
    mass = .0440095 / 6.02214076e23
    return math.sqrt(8*kT/(math.pi*mass)) / ((pressure_pa/kT)*coefficient)


def compute(exe, dest, jobs):
    base = HERE / MODELS['mp2'][0]
    dispersion = dest / 'cell-dispersion.csv'
    subprocess.run([exe, 'dispersion', HERE.parent.parent / 'HartreeFock' / 'aug-cc-pvdz.1.nw',
                    base, dispersion, '--cartesian'], check=True)
    with dispersion.open() as fp:
        c6 = float(next(csv.DictReader(fp))['c6_au'])
    width = collision_width(c6)
    print(f'C6 {c6:.8f} a.u., gamma {width:.8f} cm^-1/atm, column {COLUMN:.10g} mol/cm^2', flush=True)
    print(f'Mean distance between captures {1e9*encounter_distance(c6):.2f} nm, '
          f'optical path {1000*LENGTH_M:g} mm', flush=True)
    grid = dest / 'fine-grid.txt'
    np.savetxt(grid, START + np.arange(round((STOP-START)/STEP)+1)*STEP, fmt='%.2f')

    def run(name):
        model, scale = CASES[name]
        fields = MODELS[model]
        delta = HERE / fields[1] if len(fields) > 1 else '-'
        if scale == 1:
            subprocess.run([exe, 'diagnose', base, dest / name, delta], check=True)
        # Zero instrumental width here. Apply the measured sinc-squared
        # response below to transmitted intensity on the fine mesh.
        cmd = [exe, 'spectrum', base, dest / name, delta, str(TEMPERATURE), '0',
               str(PRESSURE_PA / ATM_PA), str(width * scale), str(COLUMN), '--grid', grid]
        with (dest / (name + '.log')).open('w') as log:
            subprocess.run(cmd, check=True, stderr=log)
        print(f'{name} finished', flush=True)

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(run, CASES))
    doppler_control(exe, dest)


def doppler_control(exe, dest):
    """Same MP2 lines and column, setting only collisional broadening to zero."""
    for lo, hi in CONTROL_WINDOWS:
        prefix = dest / f'doppler-{lo}'
        grid = prefix.with_suffix('.txt')
        np.savetxt(grid, lo + np.arange(round((hi-lo)/DOPPLER_STEP))*DOPPLER_STEP,
                   fmt='%.5f')
        cmd = [exe, 'spectrum', HERE / MODELS['mp2'][0], prefix, '-', str(TEMPERATURE),
               '0', str(PRESSURE_PA / ATM_PA), '0', str(COLUMN), '--grid', grid]
        with prefix.with_suffix('.log').open('w') as log:
            subprocess.run(cmd, check=True, stderr=log)
        print(f'Doppler control {lo} to {hi} finished', flush=True)


def measured(archive):
    if hashlib.sha256(archive.read_bytes()).hexdigest() != ARCHIVE_SHA256:
        raise ValueError('Expected the original JQSRT 109121 supplementary ZIP')
    with zipfile.ZipFile(archive) as z:
        raw = z.read(SOURCE)
    if b'condition 1 (100% CO2 at 1.02 bar and 296.75 K)' not in raw.splitlines()[0]:
        raise ValueError('Unexpected cell conditions')
    x, transmission = np.loadtxt(io.BytesIO(raw), unpack=True)
    if (len(x) != 19500 or not np.isfinite(transmission).all() or
            not np.allclose(np.diff(x), .241058, atol=2e-6) or
            not (1899 < x[0] < 1900 and 6600 < x[-1] < 6601)):
        raise ValueError('Unexpected measured transmission data')
    return x, transmission


def instrument(values, dx):
    """Nonperiodic sinc² convolution, with zero outside the calculation.

    Pass absorbed fraction (1-T) or optical depth. The kernel has unit
    integral, with first zero at 1 cm^-1 (triangular apodisation).
    """
    n = len(values)
    size = 1 << (2*n-1).bit_length()
    k = np.arange(size)
    h = dx * np.sinc(dx * np.minimum(k, size-k))**2
    return np.fft.irfft(np.fft.rfft(values, size) * np.fft.rfft(h), size)[:n]


def sample(y, x, dx):
    """Four-point polynomial interpolation of the smoothed prediction only."""
    q = (x - START)/dx
    i = np.floor(q).astype(int)
    f = q - i
    if i.min() < 1 or i.max()+2 >= len(y):
        raise ValueError('Insufficient padding for detector grid')
    return (-f*(f-1)*(f-2)*y[i-1] + 3*(f+1)*(f-1)*(f-2)*y[i]
            - 3*(f+1)*f*(f-2)*y[i+1] + (f+1)*f*(f-1)*y[i+2])/6


def predict(dest, name, x, *, path_m=LENGTH_M):
    """Read the nominal-column mesh. A second path changes opacity before saturation."""
    if not math.isfinite(path_m) or path_m <= 0:
        raise ValueError('Expected positive finite optical path length')
    nu, a = np.loadtxt(dest / (name+'-spectrum.csv'), delimiter=',', skiprows=1,
                       usecols=(0, 1), unpack=True)
    if (len(nu) != 1+round((STOP-START)/STEP) or
            np.max(np.abs(nu - (START + STEP*np.arange(len(nu))))) > 1e-8 or
            not np.isfinite(a).all() or a.min() < 0):
        raise ValueError('Invalid fine mesh or absorbance')
    tau = math.log(10)*a
    # Independent check on units, including the decadic-to-Napierian
    # conversion. A few wings and rotational components cross the edges.
    with (dest / (name+'-rotors.csv')).open() as fp:
        weights = {r['isotope']: float(r['fraction']) for r in csv.DictReader(fp)}
    with (dest / (name+'-transitions.csv')).open() as fp:
        total = sum(weights[r['isotope']] * float(r['km_mol']) for r in csv.DictReader(fp)
                    if START <= float(r['origin_cm']) < STOP)
    if not math.isclose(STEP * tau.sum(), 1e5 * COLUMN * total, rel_tol=1e-4):
        raise ValueError('Integrated optical depth disagrees with thermal strengths')
    tau *= path_m/LENGTH_M
    loss = -np.expm1(-tau)
    y = sample(instrument(loss, STEP), x, STEP)
    coarse = sample(instrument(loss[::2], 2*STEP), x, 2*STEP)
    linear = sample(instrument(tau, STEP), x, STEP)
    if y.min() < -1e-8 or y.max() > 1+1e-8 or np.any(y > -np.expm1(-linear)+1e-7):
        raise ValueError('Unphysical convolution or violation of Jensen inequality')
    error = np.max(np.abs(y-coarse))
    print(f'{name} max change from halving mesh: {error:.3g}')
    if error > 1e-4:
        raise ValueError('Refine the opacity grid')
    return 1-y, linear, error


def doppler_prediction(dest, x):
    """Resolve narrow cores before depositing absorbed flux on the FTIR mesh."""
    fine, coarse = (np.zeros(round((STOP-START)/STEP)+1) for _ in range(2))
    for lo, hi in CONTROL_WINDOWS:
        nu, a = np.loadtxt(dest / f'doppler-{lo}-spectrum.csv', delimiter=',',
                           skiprows=1, usecols=(0, 1), unpack=True)
        if (len(a) != round((hi-lo)/DOPPLER_STEP) or np.any(a < 0) or
                not np.isfinite(a).all() or
                np.max(np.abs(nu - (lo + DOPPLER_STEP*np.arange(len(a))))) > 1e-8):
            raise ValueError('Invalid Doppler mesh')
        absorbed = -np.expm1(-math.log(10)*a)
        for result, stride in [(fine, 1), (coarse, 2)]:
            count = round(STEP/(stride*DOPPLER_STEP))
            bins = absorbed[::stride].reshape(-1, count)
            # Preserve the integrated loss and first moment in every bin.
            i = round((lo-START)/STEP)
            frac = np.arange(count)/count
            result[i:i+len(bins)] += (bins @ (1-frac))/count
            result[i+1:i+1+len(bins)] += (bins @ frac)/count
    y = sample(instrument(fine, STEP), x, STEP)
    test = sample(instrument(coarse, STEP), x, STEP)
    error = np.max(np.abs(y-test))
    print(f'Doppler control max change from halving mesh: {error:.3g}')
    if error > 1e-4 or y.min() < -1e-8 or y.max() > 1+1e-8:
        raise ValueError('Check Doppler resolution')
    return 1-y, error


def write_scores(path, x, observed, models, linear, errors):
    bands = WINDOWS[1:] + [(4600, 5400, '2 micrometre'), (1900, 6600, 'Full range')]
    with path.open('w', newline='') as fp:
        out = csv.writer(fp, lineterminator='\n')
        out.writerow(['region', 'case', 'samples', 'rmse_pp', 'mae_pp', 'measured_ew_cm_inv',
                      'calculated_ew_cm_inv', 'integral_tau_cm_inv', 'min_measured_T',
                      'min_calculated_T', 'max_mesh_change_T'])
        for lo, hi, title in bands:
            use = (x >= lo) & (x <= hi)
            def area(y):
                return np.sum(np.diff(x[use]) * (y[use][1:] + y[use][:-1]) * .5)
            for name, y in models.items():
                if name == 'doppler' and (lo, hi, title) not in WINDOWS[1:]:
                    continue
                err = 100*(y[use] - observed[use])
                vals = [np.sqrt(np.mean(err**2)), np.mean(np.abs(err)),
                        area(1-observed), area(1-y)]
                out.writerow([title, name, use.sum(), *(round(v, 6) for v in vals),
                              round(area(linear[name]), 6) if name in linear else '',
                              f'{observed[use].min():.8g}', f'{y[use].min():.8g}',
                              f'{errors[name]:.5g}'])


def score(dest, x, observed, models, linear, errors):
    write_scores(dest / 'cell-scores.csv', x, observed, models, linear, errors)
    use = np.logical_or.reduce([(x >= lo) & (x <= hi) for lo, hi, _ in WINDOWS[1:]])
    np.savetxt(dest / 'cell-predictions.csv',
               np.column_stack([x, *models.values(), linear['mp2']])[use], delimiter=',',
               fmt='%.10g', comments='',
               header=','.join(['cm_inv', *('T_'+m for m in models), 'mp2_smoothed_tau']))


def diagnostics(dest):
    with (dest / 'cell-bend.csv').open('w', newline='') as fp:
        out = csv.writer(fp, lineterminator='\n')
        out.writerow(['model', 'r_A', 'band', 'harmonic_ordered_cm', 'vci_cm', 'anharmonic_cm',
                      'dvci_cm_per_percent', 'dvci_per_harmonic_bend'])
        for model in ['mp2', 'composite', 'diffuse']:
            with (dest / (model+'-harmonic.csv')).open() as f:
                modes = list(csv.DictReader(f))
            with (dest / (model+'-bands.csv')).open() as f:
                cold = {r['band']: float(r['cm_inv']) for r in csv.DictReader(f)
                        if r['isotope']=='626' and r['cutoff']=='8'}
            w = float(modes[1]['bend_x_cm'])
            for m in modes:
                if (not math.isclose(float(m['bend_x_cm']), w*math.sqrt(float(m['bend_scale'])))
                        or m['bend_x_cm'] != m['bend_y_cm'] or
                        any(m[k]!=modes[1][k] for k in ('r_A', 'sym_cm', 'asym_cm'))):
                    raise ValueError('Bend curvature perturbation changed another coordinate')
            with (dest / (model+'-bend.csv')).open() as f:
                for r in csv.DictReader(f):
                    if not math.isclose(float(r['vci_cm']), cold[r['band']], abs_tol=1e-7):
                        raise ValueError('Sensitivity calculation changed the original prediction')
                    out.writerow([model, modes[1]['r_A'], r['band'], r['harmonic_ordered_cm'],
                                  r['vci_cm'], r['anharmonic_cm'], r['dvci_cm_per_percent'],
                                  r['dvci_per_harmonic_bend']])


def compare(dest, archive):
    # Keep the electronic and line calculations independent of the experiment.
    # Only the smoothed predictions are interpolated onto the reported grid.
    diagnostics(dest)
    x, observed = measured(archive)
    models, linear, errors = {}, {}, {}
    for name in CASES:
        models[name], linear[name], errors[name] = predict(dest, name, x)
    models['doppler'], errors['doppler'] = doppler_prediction(dest, x)
    score(dest, x, observed, models, linear, errors)
    draw(dest, x, observed, models)


def draw(dest, x, observed, models):
    for control in [False, True]:
        filename = 'cell-pressure' if control else 'cell-comparison'
        title = 'CO₂    /    Pressure broadening' if control else 'CO₂    /    Light absorbed in a gas cell'
        third = 'doppler' if control else 'diffuse'
        third_name = 'MP2, Doppler only' if control else 'MP2 + ΔCCSD(T) / 6-31+G*'
        second_name = 'MP2, Doppler + collisions' if control else 'MP2 / aug-cc-pVDZ'
        caption = ('Both MP2 curves use the same gas column and include saturation. '
                   'The dashed curve sets the collision width to zero.' if control else
                   'Both predictions include collisions and saturation. No peak normalization, frequency shifts or fitted parameters.')
        gp = f"""
set encoding utf8
set term pngcairo size 1700,1160 font 'Segoe UI,17' noenhanced background '#ffffff'
set output '{filename}.png'
set multiplot
set key off
set border 1 lc rgb '#acbecd' lw 1.5
set tics scale 0 nomirror textcolor rgb '#41596b' font 'Segoe UI,15'
set grid ytics back lc rgb '#dce5eb'
set ytics ('0' 0, '25' .25, '50' .5, '75' .75, '100%%' 1)
set yrange [-.01:1.04]
set lmargin at screen .085
set rmargin at screen .957
set label 1 '{title}' at screen .049,.949 font 'Segoe UI Semibold,29' tc rgb '#102f45'
set label 2 'Pure CO₂   ·   296.75 K   ·   1.02 bar   ·   Assumed path {1000*LENGTH_M:.2f} mm' at screen .957,.946 right tc rgb '#41596b'
set arrow 1 from screen .086,.875 to screen .121,.875 nohead lw 5 lc rgb '#007a76'
set label 3 'Measured, Dammann et al. (2024)' at screen .13,.875 tc rgb '#006f6c'
set arrow 2 from screen .411,.875 to screen .446,.875 nohead lw 5 lc rgb '#cf531d'
set label 4 '{second_name}' at screen .455,.875 tc rgb '#ac4110'
set arrow 3 from screen .701,.875 to screen .736,.875 nohead lw 4 dt (7,4) lc rgb '#2d4d93'
set label 5 '{third_name}' at screen .745,.875 tc rgb '#23478d'
set label 6 'Wavenumber (cm⁻¹)' at screen .957,.083 right tc rgb '#41596b' font 'Segoe UI,15'
set label 7 '{caption}' at screen .049,.035 tc rgb '#41596b' font 'Segoe UI,15'
"""
        for i, (lo, hi, band) in enumerate(WINDOWS[1:]):
            use = (x >= lo) & (x <= hi)
            table = io.StringIO()
            np.savetxt(table, np.column_stack([x[use], 1-observed[use], 1-models['mp2'][use],
                                                1-models[third][use]]), fmt='%.10g')
            rms = [100*np.sqrt(np.mean((models[key][use]-observed[use])**2))
                   for key in ['mp2', third]]
            first, second = ('Voigt', 'Doppler') if control else ('MP2', 'With correction')
            detail = f'RMS error      {first}  {rms[0]:.1f} pp       {second}  {rms[1]:.1f} pp'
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
 '' using 1:3 with lines lc rgb '#cf531d' lw 3.2, \
 '' using 1:4 with lines lc rgb '#2d4d93' lw 3.2 dt (7,4)
unset label
unset arrow
"""
        render(dest, gp + 'unset multiplot\nunset output\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('archive', type=Path)
    parser.add_argument('dest', type=Path)
    parser.add_argument('--jobs', choices=range(1, len(CASES)+1), type=int, default=1)
    args = parser.parse_args()
    args.dest.mkdir(exist_ok=True, parents=True)
    compute(args.executable.resolve(), args.dest, args.jobs)
    compare(args.dest, args.archive)
