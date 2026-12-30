"""Independent Cartesian vs spherical CO2 energy audit using PySCF 2.15.1.

Use the bundled NWChem basis files and the same mass-weighted axes as
CO2Field.h. No empirical frequencies, forces or spectral strengths enter
this script. Only energies are needed to check the band origins.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from pathlib import Path
import time

import numpy as np
from pyscf import gto, scf, mp, cc, lib, __version__

HERE = Path(__file__).resolve().parent
BASIS = HERE.parents[1] / 'HartreeFock'
O, C, AU, BOHR = 15.99491461957, 12., 1822.88848628, .529177210544
DS = 1/np.sqrt(2*O*AU)
DO = np.sqrt(.5*C/(2*O+C)/(O*AU))
DC = np.sqrt(2*O/(2*O+C)/(C*AU))
Q = [(0, 0, 0), (0, 1, 0), (0, -1, 0), (0, 2, 0), (0, -2, 0),
     (1, 0, 0), (2, 0, 0), (1, 1, 0), (1, -1, 0), (0, 0, 1),
     (0, 0, 2), (0, 1, 1), (0, -1, 1), (1, 0, 1)]
COLUMNS = ['r_bohr','bend','sym','asym','nao','rhf_hartree','mp2_corr_hartree','total_hartree','delta_hartree']


def geometry(r, b, s, a):
    dr = r + s*DS
    return [('O', (DO*b, 0, -dr+DO*a)), ('C', (-DC*b, 0, -DC*a)),
            ('O', (DO*b, 0, dr+DO*a))]


def basis_file(z):
    return BASIS / (f'aug-cc-pcv{z[-1]}z.0.nw' if z.startswith('c') else f'aug-cc-pv{z}z.1.nw')


def energy(z, cart, core, r, b=0., s=0., a=0., delta=False):
    file = basis_file(z)
    basis = {sym: gto.basis.load(str(file), sym) for sym in ['C','O']}
    mol = gto.M(atom=geometry(r,b,s,a), basis=basis, unit='Bohr', cart=cart,
                verbose=0, max_memory=6500)
    expected = {'d': (69,75), 't': (138,165), 'cd': (81,87), 'ct': (177,207)}
    if mol.nao != expected[z][cart]:
        raise ValueError('Unexpected basis dimension')
    hf = scf.RHF(mol)
    hf.conv_tol = 1.e-12
    hf.conv_tol_grad = 1.e-9
    hf.direct_scf_tol = 1.e-15
    hf.max_cycle = 100
    hf.kernel()
    if not hf.converged:
        raise ValueError('SCF did not converge')
    calc = mp.MP2(hf, frozen=core)
    calc.kernel(with_t2=False)
    correction = ''
    if delta:
        solver = cc.CCSD(hf, frozen=core)
        solver.conv_tol = 1.e-11
        solver.conv_tol_normt = 1.e-9
        solver.max_cycle = 100
        solver.kernel()
        if not solver.converged:
            raise ValueError('CCSD did not converge')
        correction = solver.e_corr + solver.ccsd_t() - calc.e_corr
    return [r,b,s,a,mol.nao,hf.e_tot,calc.e_corr,calc.e_tot,correction]


def radius(z):
    path = HERE / ('mp2-avdz.field' if z=='d' else 'mp2-avtz-full.field')
    return float(path.read_text().splitlines()[1])


def optimize(z, cart, core, r):
    # Newton iterations in the symmetric normal coordinate. Its only
    # nonzero linear contribution at a linear, symmetric structure is dE/ds.
    h = 1.5
    for _ in range(6):
        e = np.array([energy(z,cart,core,r,s=k*h)[7] for k in (-2,-1,0,1,2)])
        grad = (e[0]-e[4]+8*(e[3]-e[1]))/(12*h)
        k = (16*(e[3]+e[1])-30*e[2]-e[0]-e[4])/(12*h*h)
        if not k > 0:
            raise ValueError('Unstable symmetric stretch')
        if abs(grad/(2*DS)) < 1.e-7:
            return r
        r -= DS*grad/k
    raise ValueError('Bond search did not converge')


def calculate(name, dest):
    start = time.monotonic()
    z = ('c' if 'cv' in name else '') + name[0]
    cart = 'cart' in name
    core = 3 if 'fc' in name else 0
    check = name.endswith('_check')
    r = radius(z[-1])
    if not check:
        r = optimize(z,cart,core,r)
    print(name, 'R (A)', r*BOHR, flush=True)
    steps = (3.,6.) if z.endswith('t') else (1.5,3.)
    if name == 'd_pure':
        steps = (1.5,3.,6.)  # Test cancellation in fourth differences against the native grid.
    jobs = [(name, z, False, steps)]
    if z.endswith('t') and not check:
        jobs.append((name+'_delta', z[:-1]+'d', True, (1.5,3.)))
    for label, basis, delta, steps in jobs:
        if check:
            grid = [(0,0,0), (3,0,0), (6,0,0), (12,0,0), (0,3,0), (0,-3,0), (0,0,3)]
        else:
            grid = sorted(set(tuple(h*x for x in q) for q in Q for h in steps))
        with (dest / f'{label}.csv').open('w',newline='') as fp:
            out = csv.writer(fp,lineterminator='\n')
            out.writerow(COLUMNS)
            for i, q in enumerate(grid,1):
                out.writerow(energy(basis,cart,core,r,*q,delta=delta))
                fp.flush()
                if i%5 == 0 or i == len(grid):
                    print(label, i, '/',len(grid),'after',round(time.monotonic()-start),'s',flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dest',type=Path)
    parser.add_argument('cases',nargs='+',choices=['d_cart_check','t_cart_check','d_pure','t_pure',
                                                  't_cart_fc','t_pure_fc','d_pure_fc','d_cart_fc',
                                                  't_cv_pure','d_cv_pure'])
    parser.add_argument('--jobs',type=int,default=2)
    args = parser.parse_args()
    args.dest.mkdir(exist_ok=True,parents=True)
    print('PySCF',__version__,'threads per job',lib.num_threads(),flush=True)
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        futures = [pool.submit(calculate,case,args.dest) for case in args.cases]
        for fut in futures:
            fut.result()
