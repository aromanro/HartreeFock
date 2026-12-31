"""Check the coupled diatomic solver against the independent HF radial calculation and experiment."""
import argparse
import csv
import math
from pathlib import Path
from statistics import mean
import subprocess

from rotational import HERE, KM_PER_MOL, PER_ATM, fundamental


def calculate(exe):
    curve = 'hf-ccsd-dipole-curve.csv'
    rotor = fundamental(exe, curve, '--rotor')
    radial = fundamental(exe, curve)
    units = PER_ATM * KM_PER_MOL
    convergence = []
    for n in (2, 3, 5, 10, 29):
        coupled = fundamental(exe, curve, '--coupled', str(n))
        if not radial.keys() == rotor.keys() == coupled.keys():
            raise ValueError('Different HF transitions')
        shifts = [abs(float(coupled[k]['cm_inv']) - float(r['cm_inv'])) for k, r in radial.items()]
        change = [units * abs(float(coupled[k]['weight']) - float(r['weight'])) for k, r in radial.items()]
        convergence.append(dict(states=n, max_shift_cm_inv=max(shifts), max_strength_difference=max(change)))
        print(f'{n:2d} states vs radial   max shift {max(shifts):.4g} cm^-1   '
              f'max strength difference {max(change):.4g} cm^-2 atm^-1')
    if not (max(shifts) < 1.e-7 and max(change) < 1.e-7):
        raise ValueError('Full contracted calculation disagrees with direct radial solution')

    # Match the measured lines by label after making all predictions.
    result = []
    with (HERE / 'hf-lines.csv').open(newline='', encoding='ascii') as fp:
        for obs in csv.DictReader(fp):
            k = obs['line']
            value = obs['observed_strength_cm-2_atm-1_373K']
            result.append(dict(line=k, observed_cm_inv=float(obs['observed_cm_inv']),
                               rotor_cm_inv=float(rotor[k]['cm_inv']), coupled_cm_inv=float(coupled[k]['cm_inv']),
                               observed=float(value) if value else '',
                               herman_wallis=PER_ATM * float(rotor[k]['herman_wallis_km_mol']),
                               coupled=units * float(coupled[k]['weight'])))
    measured = [r for r in result if r['observed'] != '']
    if len(result) != 21 or len(measured) != 14:
        raise ValueError('Incomplete HF reference data')
    for rows, ref, methods in ((result, 'observed_cm_inv', ('rotor_cm_inv', 'coupled_cm_inv')),
                               (measured, 'observed', ('herman_wallis', 'coupled'))):
        for method in methods:
            print(f"{method}   MAE {mean(abs(r[method]-r[ref]) for r in rows):.6f}")
    return result, convergence


def check(exe):
    for rows, name in zip(calculate(exe), ('coupled', 'coupled-convergence')):
        with (HERE / (name + '.csv')).open(newline='', encoding='ascii') as fp:
            expected = list(csv.DictReader(fp))
        if len(rows) != len(expected):
            raise ValueError(f'Incomplete {name} example')
        for row, saved in zip(rows, expected):
            for key, value in row.items():
                if isinstance(value, str):
                    same = value == saved[key]
                else:
                    same = math.isclose(value, float(saved[key]), rel_tol=0., abs_tol=1.e-7)
                if not same:
                    raise ValueError(f'Changed {name} result for {key}')


def draw(dest, rows):
    # Suppress the missing observations entirely in the strength panel.
    data = '\n'.join(f"{r['line']} {r['herman_wallis']-r['observed']} {r['coupled']-r['observed']}"
                     for r in rows if r['observed'] != '')
    gp = f"""
set encoding utf8
set terminal pngcairo size 1820,810 noenhanced font 'Segoe UI,15'
set output 'coupled.png'
set multiplot
set border 0
set tics scale 0 textcolor rgb '#415671'
set xtics rotate by 50 right
set grid ytics lc rgb '#E1E7EE' lw 1.2
set xzeroaxis lw 1.5 lc rgb '#8F9DAF'
set tmargin at screen .645
set bmargin at screen .166
set key at screen .502,.789 center top horizontal maxrows 1 samplen 4 textcolor rgb '#173451'
set label 1 'Hydrogen fluoride   /   Rotational coupling in the fundamental band' at screen .045,.928 font 'Segoe UI Bold,26' tc rgb '#173451'
set label 2 '¹H¹⁹F at 373.15 K    ·    Calculated minus measured    ·    Spherical CCSD energies and finite-field CCSD dipoles' at screen .045,.856 font 'Segoe UI,17' tc rgb '#415671'
set label 3 'Position error   (cm⁻¹)' at screen .060,.702 font 'Segoe UI Bold,19' tc rgb '#173451'
set label 4 'Strength error   (cm⁻² atm⁻¹)' at screen .570,.702 font 'Segoe UI Bold,19' tc rgb '#173451'
set label 5 '21 measured positions' at screen .502,.702 right tc rgb '#415671'
set label 6 '14 measured strengths' at screen .966,.702 right tc rgb '#415671'
set style line 1 lc rgb '#B7522F' lw 3 pt 6 ps 1.05 dt 2
set style line 2 lc rgb '#00786C' lw 3.4 pt 7 ps .9
set arrow 1 from first 9.5,graph 0 to first 9.5,graph 1 nohead back lw 1.5 lc rgb '#C6D3E1' dt 3
set xrange [-.6:20.6]
set yrange [-.3:12.5]
set ytics 0,2,12
set lmargin at screen .060
set rmargin at screen .502
set datafile separator ','
plot 'coupled.csv' skip 1 using 0:($3-$2):xticlabels(1) with linespoints ls 1 title 'First-order Herman–Wallis', '' skip 1 using 0:($4-$2) with linespoints ls 2 title 'Coupled calculation with 29 vibrational states'
unset label
set key off
set arrow 1 from first 5.5,graph 0 to first 5.5,graph 1 nohead back lw 1.5 lc rgb '#C6D3E1' dt 3
set xrange [-.6:13.6]
set yrange [-1.2:4.1]
set ytics -1,1,4
set lmargin at screen .570
set rmargin at screen .966
set datafile separator whitespace
$strength << EOD
{data}
EOD
plot $strength using 0:2:xticlabels(1) with linespoints ls 1, '' using 0:3 with linespoints ls 2
unset multiplot
"""
    subprocess.run(['gnuplot'], input=gp.encode('utf-8'), cwd=dest, check=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path)
    parser.add_argument('--out', type=Path, help='Write prediction tables and plot (requires gnuplot)')
    args = parser.parse_args()
    if args.out:
        args.out.mkdir(parents=True, exist_ok=True)
        lines, convergence = calculate(args.exe.resolve())
        for rows, name in ((lines, 'coupled'), (convergence, 'coupled-convergence')):
            with (args.out / (name + '.csv')).open('w', newline='', encoding='ascii') as fp:
                writer = csv.DictWriter(fp, fieldnames=rows[0], lineterminator='\n')
                writer.writeheader()
                writer.writerows(rows)
        draw(args.out, lines)
    else:
        check(args.exe.resolve())
