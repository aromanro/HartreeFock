"""One-shell-at-a-time controls for the CO2 bending curvature, PySCF 2.15.1.

Use complete Cartesian shells, selectively project d and/or f onto harmonic
polynomials, and compute the electronic curvature at constant C-O length.
The oxygens keep the same basis as one another. Only the angular space
changes. No state-specific spectra or reference frequencies are used.
"""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag, solve_triangular
from pyscf import gto, mp, scf

from basis_audit import basis_file, DO, DC, DS, geometry, radius

CASES = ['cart', 'pure_d', 'pure_c_d', 'pure_o_d', 'pure_f', 'pure_c_f', 'pure_o_f',
         'pure_c_diffuse_f', 'pure_c_tight_f', 'all_projected', 'spherical']


def projected_basis(mol, overlap, mode):
    blocks = []
    for i in range(mol.nbas):
        l = mol.bas_angular(i)
        carbon = mol.atom_symbol(mol.bas_atom(i)) == 'C'
        diffuse = l == 3 and mol.bas_exp(i)[0] < .4
        project = (mode == 'all_projected' or (l == 2 and (mode == 'pure_d'
                                or (carbon and mode == 'pure_c_d') or (not carbon and mode == 'pure_o_d'))) or
                   (l == 3 and (mode == 'pure_f' or (carbon and mode == 'pure_c_f')
                                or (not carbon and mode == 'pure_o_f')
                                or (carbon and diffuse and mode == 'pure_c_diffuse_f')
                                or (carbon and not diffuse and mode == 'pure_c_tight_f'))))
        n = (l+1)*(l+2)//2
        block = gto.cart2sph(l, normalized='sp') if project else np.eye(n)
        blocks.extend([block]*mol.bas_nctr(i))
    p = block_diag(*blocks)
    chol = np.linalg.cholesky(p.T@overlap@p)
    x = solve_triangular(chol, p.T, lower=True).T
    if np.linalg.norm(x.T@overlap@x-np.eye(x.shape[1])) > 1e-7:
        raise ValueError('Inaccurate angular projector')
    return x


def core_pairs(hf, calc):
    """Partition canonical MP2 by occupied pairs, grouping the two O 1s orbitals."""
    e = hf.mo_energy
    no = calc.nocc
    if not (e[1] < -15 < e[2] < -7 < e[3]):
        raise ValueError('Check the assignment of the O and C core orbitals')
    # t_ijab = (ia|jb)/(eps_i+eps_j-eps_a-eps_b) for real canonical RHF.
    diff = e[:no,None] - e[None,no:]
    t = calc.t2
    g = t*(diff[:,None,:,None]+diff[None,:,None,:])
    pairs = np.einsum('ijab,ijab->ij',g,2*t-t.swapaxes(2,3))
    np.testing.assert_allclose(pairs.sum(),calc.e_corr,rtol=0,atol=2e-10)
    return (pairs[3:,3:].sum(), pairs[:2,:2].sum(), pairs[2,2],
            pairs[2,:2].sum()+pairs[:2,2].sum(),
            pairs[:2,3:].sum()+pairs[3:,:2].sum(),pairs[2,3:].sum()+pairs[3:,2].sum())


def one(case):
    z, mode, b = case
    r = radius('t')
    # The transverse normal coordinate increases each bond at second order.
    # Compensate exactly, so the radial gradient at this common R cancels.
    s = (np.sqrt(r*r-((DO+DC)*b)**2)-r)/DS
    basis = {e:gto.basis.load(str(basis_file(z)),e) for e in ('O','C')}
    mol = gto.M(atom=geometry(r,b,s,0),basis=basis,unit='Bohr',cart=mode!='spherical',
                verbose=0,max_memory=6400)
    hf = scf.RHF(mol)
    if mode not in ('cart','spherical'):
        # The same rectangular X is used for diagonalization and DIIS.
        hf.check_linear_dependency = lambda overlap, log: projected_basis(mol,overlap,mode)
    hf.conv_tol, hf.conv_tol_grad, hf.direct_scf_tol = 1.e-12, 1.e-9, 1.e-15
    hf.max_cycle = 100
    hf.kernel()
    if not hf.converged:
        raise ValueError(f'SCF convergence failure {case}')
    energies = []
    for frozen in (3,0):
        calc = mp.MP2(hf,frozen=frozen)
        calc.kernel(with_t2=frozen==0)
        energies.append(calc.e_tot)
    pairs = core_pairs(hf,calc)
    np.testing.assert_allclose(hf.e_tot+pairs[0],energies[0],rtol=0,atol=2e-10)
    return z, mode, r, b, s, hf.mo_coeff.shape[1], hf.e_tot, *energies, *pairs


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    parser.add_argument('--jobs',type=int,default=3)
    args = parser.parse_args()
    cases = [(z,mode,b) for z in ('d','t','cd','ct') for mode in
             (CASES if z == 't' else ['cart','spherical']) for b in (0.,3.,6.,12.)]
    with args.output.open('w',newline='') as fp, ProcessPoolExecutor(args.jobs) as pool:
        out = csv.writer(fp,lineterminator='\n')
        out.writerow(['zeta','angular','r_bohr','bend','sym','rank','rhf','frozen','all',
                      'vv','oo','cc','oc','ov','cv'])
        for row in pool.map(one,cases):
            out.writerow(row)
            fp.flush()
            if row[3] == 12:
                print(row[0], row[1],row[5],flush=True)
