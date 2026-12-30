"""Recompute the spherical control points with the project's own RHF/MP2.

Input reference CSV files carry geometry and displacement information.
The energies are used only to assess agreement after the calculation.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path
import subprocess

from compare import HERE
from triple_zeta import rows


def run(exe, folder, zeta, dest, jobs):
    ref = rows(folder / f'{zeta}_pure.csv')
    if len(ref) != (32 if zeta == 'd' else 23):
        raise ValueError('Expected a complete grid of spherical MP2 control points')
    basis = HERE.parents[1] / 'HartreeFock' / f'aug-cc-pv{zeta}z.1.nw'
    def point(item):
        i,r = item
        path = dest / f'{zeta}-point-{i:02d}.csv'
        coordinates = ['r_bohr','bend','sym','asym']
        subprocess.run([exe,'spherical-point',basis,path,*(r[k] for k in coordinates)],check=True)
        p, = rows(path)
        keys = [*coordinates,'nao','rhf_hartree','mp2_corr_hartree','total_hartree']
        if not all(abs(float(p[k])-float(r[k])) < 2.e-8 for k in keys):
            raise ValueError(f'Check native spherical point {path}')
        print(path.name, p['total_hartree'], flush=True)
        return p
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        output = list(pool.map(point, enumerate(ref)))
    with (dest / f'{zeta}_native.csv').open('w',newline='') as fp:
        table = csv.DictWriter(fp,fieldnames=output[0].keys(),lineterminator='\n')
        table.writeheader()
        table.writerows(output)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe',type=Path)
    parser.add_argument('reference',type=Path)
    parser.add_argument('dest',type=Path)
    parser.add_argument('--jobs',type=int,default=2)
    args = parser.parse_args()
    args.dest.mkdir(exist_ok=True,parents=True)
    for z in ('t','d'):
        run(args.exe.resolve(),args.reference,z,args.dest,args.jobs)
