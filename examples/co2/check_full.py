"""Verify the electronic grids, VCI convergence and origin shifts without a measured spectrum."""
import argparse
import csv
from pathlib import Path
import subprocess

import numpy as np

from compare import HERE
from triple_zeta import TZ, rows
from full_zeta import FULL, DELTA

Q = [(0, 0, 0), (0, 1, 0), (0, -1, 0), (0, 2, 0), (0, -2, 0),
     (1, 0, 0), (2, 0, 0), (1, 1, 0), (1, -1, 0), (0, 0, 1),
     (0, 0, 2), (0, 1, 1), (0, -1, 1), (1, 0, 1)]
HARTREE_CM = 219474.63


def reconstruct(points, step):
    """Interpolate the 14 calculated points in the symmetry-allowed basis.

    This independent square system checks the explicit difference formulas
    in CO2Field.h. Subtract the center before solving for the energy terms.
    """
    samples = np.array([points[tuple(step*np.array(k))] for k in Q])
    b, s, a = np.array(Q, dtype=float).T
    terms = [s*s, s**3, s**4, b*b, b**4, b*b*s, b*b*s*s,
             a*a, a**4, a*a*s, a*a*s*s, b*b*a*a, s]
    powers = np.array([2, 3, 4, 2, 4, 3, 4, 2, 4, 3, 4, 4, 1])
    t = np.zeros(23)
    values = np.linalg.solve(np.array(terms).T[1:], samples[1:, 0]-samples[0, 0])
    t[[0, 1, 2, 3, 4, 5, 6, 12, 13, 14, 15, 21, 22]] = values / step**powers
    for axis, offset, x, y in [(1, 7, b, a), (2, 16, a, b)]:
        mu = np.column_stack([x, x**3, x*s, x*s*s, x*y*y])
        values = np.linalg.solve(mu[x != 0], samples[x != 0, axis])
        t[offset:offset+5] = values / step**np.array([1, 3, 2, 3, 3])
    return t


def extrapolate(coarse, fine):
    order = np.full(23, 4.)
    order[[0, 3, 7, 12, 16, 22]] = 16.
    return (order*fine-coarse)/(order-1)


def read_probes(radius, correction=DELTA):
    raw = np.genfromtxt(HERE / 'mp2-avtz-full-points.csv', delimiter=',', skip_header=1)
    corr = np.loadtxt(correction.with_name(correction.stem+'-probes.csv'), delimiter=',', skiprows=1)
    field = np.loadtxt(HERE / 'mp2-avtz-field-check.csv', delimiter=',', skiprows=1)
    for data, count in [(raw, 34), (corr, 59), (field, 8)]:
        if data.shape != (count, 7) or not np.all(data[:, 0] == radius):
            raise ValueError('Incorrect grid or inconsistent equilibrium geometry')
    mp = {tuple(r[1:4]): r[4:] for r in raw}
    cc = {tuple(r[1:6]): r[6] for r in corr}
    delta = {}
    for (b, s, a, fx, fz), e in cc.items():
        if fx or fz:
            continue
        x = z = 0.
        h = .0005
        if b:
            x = (cc[b, s, a, -h, 0]-cc[b, s, a, h, 0]) / (2*h)
        if a:
            z = (cc[b, s, a, 0, -h]-cc[b, s, a, 0, h]) / (2*h)
        delta[b, s, a] = e, x, z
    if (len(mp), len(cc), len(delta)) != (34, 59, 23):
        raise ValueError('Duplicate or missing probes')
    # Test the analytic moment against a numerical energy derivative.
    e = {tuple(r[1:6]): r[6] for r in field}
    for axis in (1, 2):
        def energy(f):
            return e[6, 0, 6, f if axis == 1 else 0, f if axis == 2 else 0]
        h = .0005
        numeric = (8*(energy(-h)-energy(h)) - (energy(-2*h)-energy(2*h))) / (12*h)
        analytic = mp[6, 0, 6][axis]
        print(f'Dipole component {axis}: analytic {analytic:.11f}, field {numeric:.11f} au')
        np.testing.assert_allclose(analytic, numeric, atol=1e-6, rtol=0)
    return mp, delta


def validate(correction=DELTA):
    radius, *mp = np.loadtxt(FULL, skiprows=1)
    center, *delta = np.loadtxt(correction, skiprows=1)
    if radius != center:
        raise ValueError('The MP2 and correction surfaces have different centers')
    points, probes = read_probes(radius, correction)
    small, mid, large = (reconstruct(points, h) for h in (1.5, 3., 6.))
    fine, primary = extrapolate(mid, small), extrapolate(large, mid)
    if abs(primary[22]) > 2e-9:
        raise ValueError('Nonstationary center')
    fine[22] = primary[22] = 0.
    cc_fine = reconstruct(probes, 1.5)
    cc = extrapolate(reconstruct(probes, 3.), cc_fine)
    np.testing.assert_allclose(primary, mp, rtol=1e-9, atol=1e-16)
    np.testing.assert_allclose(cc, delta, rtol=1e-9, atol=1e-16)
    for b in (18, 30):
        actual = points[b, 0, 0][0]-points[0, 0, 0][0]
        polynomial = mp[3]*b*b + mp[4]*b**4
        print(f'Bend Q={b}, electronic minus quartic energy = {(actual-polynomial)*HARTREE_CM:.4f} cm^-1')
    return radius, fine, cc_fine


def diagnostics(exe, dest):
    radius, fine, cc_fine = validate()
    work = dest / 'full-work'
    work.mkdir(parents=True, exist_ok=True)

    def save(name, t, kind='mp2'):
        path = work / (name+'.field')
        np.savetxt(path, [radius, *t], header=f'CO2-{kind}-v1 "cartesian grid check"', fmt='%.17g', comments='')
        return path

    fine_grid = save('half-step', fine)
    cc_grid = save('unextrapolated', cc_fine, 'delta-mu')
    # Hold the electronic potential fixed and update only the dipole surface.
    transfer = np.loadtxt(FULL, skiprows=2)
    old = np.loadtxt(TZ, skiprows=2)
    for i in (7, 16):
        transfer[i:i+5] = old[i:i+5]
    controls = [('new_force_only', save('old-dipole', transfer), '-'),
                ('hybrid_new_delta', TZ, DELTA),
                ('full_half_step', fine_grid, '-'),
                ('cc_half_step', fine_grid, DELTA),
                ('cc_no_extrapolation', FULL, cc_grid)]
    with (dest / 'full-checks.csv').open('w', newline='') as fp:
        table = csv.writer(fp, lineterminator='\n')
        table.writerow(['case', 'cutoff', 'band', 'cm_inv', 'km_mol'])
        for case, base, correction in [('full', FULL, '-'), ('full_cc', FULL, DELTA), *controls]:
            for n in ((8, 10, 12) if case in ('full', 'full_cc') else (8,)):
                path = work / f'{case}-{n}.csv'
                subprocess.run([exe, 'origins', base, path, correction, str(n)], check=True)
                data = rows(path)
                if len(data) != 6:
                    raise ValueError('Missing VCI assignment')
                for r in data:
                    table.writerow([case, n, r['band'], r['cm_inv'], r['km_mol']])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('dest', type=Path)
    args = parser.parse_args()
    diagnostics(args.executable.resolve(), args.dest)
