"""Reconstruct CO2 potential grids and compare band positions without fitting.

Only NumPy and the project executable are needed to analyze the saved data.
basis_audit.py and shell_audit.py produce independent electronic controls.
native_audit.py recomputes the two pure MP2 surfaces with the C++ example.
"""
import argparse
import csv
from pathlib import Path
import subprocess

import numpy as np

from check_full import reconstruct, extrapolate
from compare import HERE
from triple_zeta import rows

A = 219474.63136314  # Spectral::wavenumberPerHartree
BANDS = ('bend','asym','dyad1','dyad2','low','high')
CASES = ('d_cart','d_cart_fc','d_pure','d_pure_fc','d_cv_pure',
         't_cart','t_cart_fc','t_pure','t_pure_fc','t_cv_pure')
MP2 = {'d': HERE / 'mp2-avdz.field', 't': HERE / 'mp2-avtz-full.field'}


def surfaces(source, name, delta=False, small_step=False):
    """Solve for the energy polynomial independently of the C++ stencil."""
    data = rows(source / (name+'.csv'))
    r, = set(float(v['r_bohr']) for v in data)
    key = 'delta_hartree' if delta else 'total_hartree'
    points = {tuple(float(v[k]) for k in ('bend','sym','asym')): (float(v[key]),0.,0.) for v in data}
    size = 32 if name in ('d_native','d_pure') else 23
    if len(points) != size or len(data) != size:
        raise ValueError(f'Incomplete grid for {name}')
    h = 1.5 if delta or small_step or (name.startswith('d') and size == 23) else 3.
    t = extrapolate(reconstruct(points,2*h),reconstruct(points,h))
    if not np.isfinite(t).all():
        raise ValueError('Nonfinite derivatives')
    if not delta:
        if abs(t[22]) > 2e-9:
            raise ValueError(f'Nonstationary geometry for {name}')
        t[22] = 0.
        # Reuse the archived MP2 dipoles solely to identify the two
        # fundamentals. They do not enter the Hamiltonian. The resulting
        # intensities are not predictions for these new potentials.
        original = np.loadtxt(MP2[name[0]],skiprows=2)
        for i in (7,16):
            t[i:i+5] = original[i:i+5]
    return r,t


def compare_electronic(source,work):
    with (work / 'electronic-checks.csv').open('w',newline='') as fp:
        out = csv.writer(fp,lineterminator='\n')
        out.writerow(['zeta','angular','samples','max_total_Eh','max_rhf_Eh','max_corr_Eh','bend_native_cm','bend_reference_cm'])
        for z,path in MP2.items():
            raw = rows(source / f'{z}_cart_check.csv')
            grid = {tuple(float(v[k]) for k in ('bend','sym','asym')):float(v['total_hartree']) for v in raw}
            ref = np.loadtxt(path,skiprows=1)
            np.testing.assert_allclose([float(r['r_bohr']) for r in raw],ref[0],rtol=0,atol=1e-14)
            if z == 't':
                original = rows(HERE / 'mp2-avtz-full-points.csv')
                other = {tuple(float(v[k]) for k in ('bend','sym','asym')):float(v['energy_hartree']) for v in original}
                worst = max(abs(other[q]-e) for q,e in grid.items())
                if worst>1e-8:
                    raise ValueError('Cartesian triple-zeta energies disagree')
            else:
                worst = ''  # Raw Cartesian DZ points were not archived.
            def curvature(h):
                return (16*(grid[h,0,0]-grid[0,0,0])-(grid[2*h,0,0]-grid[0,0,0]))/(6*h*h)
            w = A*np.sqrt((16*curvature(3)-curvature(6))/15)
            if abs(w-A*np.sqrt(2*ref[4]))>.02:
                raise ValueError('Cartesian bend disagrees with PySCF')
            out.writerow([z,'cartesian',len(grid),worst,'','',A*np.sqrt(2*ref[4]),w])
            native,control = [rows(source/f'{z}_{label}.csv') for label in ('native','pure')]
            if len(native)!=(32 if z=='d' else 23) or len(control)!=len(native):
                raise ValueError('Incomplete spherical check')
            for k in ('r_bohr','bend','sym','asym','nao'):
                np.testing.assert_allclose([float(r[k]) for r in native],[float(r[k]) for r in control],atol=1e-14,rtol=0)
            diffs = [max(abs(float(n[k])-float(c[k])) for n,c in zip(native,control))
                     for k in ('total_hartree','rhf_hartree','mp2_corr_hartree')]
            if max(diffs)>2e-8:
                raise ValueError('Spherical energies disagree')
            bends = [A*np.sqrt(2*surfaces(source,z+'_'+label)[1][3]) for label in ('native','pure')]
            out.writerow([z,'spherical',len(native),*diffs,*bends])


def angular(source,work):
    """Compare curvature contributions at the same fixed bond length."""
    raw = rows(source/'shells.csv')
    result = {}
    with (work / 'shell-curvatures.csv').open('w',newline='') as fp:
        out = csv.writer(fp,lineterminator='\n')
        out.writerow(['zeta','angular','rank','rhf_k','valence_correlation_k','core_increment_k',
                      'total_k','rhf_cm','frozen_cm','all_cm','fine_minus_extrapolated_cm',
                      'oxygen_core_pair_k','carbon_core_pair_k','mixed_core_pair_k',
                      'oxygen_core_valence_k','carbon_core_valence_k'])
        for key in dict.fromkeys((v['zeta'],v['angular']) for v in raw):
            data = [v for v in raw if (v['zeta'],v['angular']) == key]
            if [float(v['bend']) for v in data] != [0.,3.,6.,12.]:
                raise ValueError('Missing fixed-bond energies')
            e = np.array([[float(v[k]) for k in ('rhf','frozen','all','vv','oo','cc','oc','ov','cv')]
                          for v in data])
            fine = (16*(e[1]-e[0])-(e[2]-e[0]))/54
            coarse = (16*(e[2]-e[0])-(e[3]-e[0]))/216
            k = (16*fine-coarse)/15
            np.testing.assert_allclose(k[1]-k[0], k[3], rtol=0, atol=1e-10)
            np.testing.assert_allclose(k[2]-k[1], k[4:].sum(), rtol=0, atol=1e-10)
            result[key] = e
            out.writerow([*key,data[0]['rank'],k[0],k[1]-k[0],k[2]-k[1],k[2],
                          *list(A*np.sqrt(k[:3])),A*(np.sqrt(fine[2])-np.sqrt(k[2])),*k[4:]])
    np.testing.assert_allclose(result['t','all_projected'],result['t','spherical'],atol=1e-9,rtol=0)


def calculate(exe,source,work):
    work.mkdir(parents=True,exist_ok=True)
    compare_electronic(source,work)
    angular(source,work)
    with (work/'positions.csv').open('w',newline='') as fp:
        out = csv.writer(fp,lineterminator='\n')
        out.writerow(['model','cutoff','r_A','harm_b','harm_s','harm_a',*BANDS])
        for case in (*CASES,'d_native','t_native','d_native_fine','d_pure_fine'):
            # Label the convention of the energy surface. The dipoles used
            # only to identify the modes remain the original Cartesian ones.
            convention = 'cartesian' if '_cart' in case else 'spherical'
            if case in ('d_cart','t_cart'):
                base = MP2[case[0]]
            else:
                r,t = surfaces(source,case.removesuffix('_fine'),small_step=case.endswith('_fine'))
                base = work/(case+'.field')
                np.savetxt(base,[r,*t],fmt='%.17g',
                           header=f'CO2-mp2-v1 "{convention} {case} energy audit only"',comments='')
            options = [('-',case)]
            if case.startswith('t'):
                if case=='t_cart':
                    delta = HERE/'ccsd-t-minus-mp2-avdz.field'
                else:
                    label = ('t_pure' if case=='t_native' else case)+'_delta'
                    delta = work/(label+'.field')
                    rd,dt = surfaces(source,label,True)
                    if abs(r-rd)>1.e-12:
                        raise ValueError('Delta center differs from MP2')
                    np.savetxt(delta,[rd,*dt],fmt='%.17g',
                               header=f'CO2-delta-v1 "{convention} {label} energy audit only"',comments='')
                options.append((delta,case+'_cc'))
            for delta,label in options:
                prefix = work/label
                subprocess.run([exe,'diagnose',base,prefix,delta],check=True)
                m, = [v for v in rows(work/(label+'-harmonic.csv')) if float(v['bend_scale'])==1]
                bands = {v['band']:float(v['vci_cm']) for v in rows(work/(label+'-bend.csv'))}
                modes = [m[k] for k in ('r_A','bend_x_cm','sym_cm','asym_cm')]
                out.writerow([label,8,*modes,*(bands[k] for k in BANDS)])
                print(label,' '.join(f'{float(v):.2f}' for v in [*modes[1:],*(bands[k] for k in BANDS)]),flush=True)
                if label.endswith('_cc'):
                    path = work/(label+'-12.csv')
                    subprocess.run([exe,'origins',base,path,delta,'12'],check=True)
                    levels = {v['band']:float(v['cm_inv']) for v in rows(path)}
                    out.writerow([label,12,*modes,*(levels[k] for k in BANDS)])


def compare_positions(work):
    # Reference term values are only used after computing all VCI levels.
    # Sources for the mixed Raman pair and the combinations are in basis-audit.md.
    ref = np.array([667.38,2349.16,1285.40,1388.15,3612.84,3714.78])
    levels = {(r['model'],int(r['cutoff'])):np.array([float(r[k]) for k in BANDS])
              for r in rows(work/'positions.csv')}
    for z in ('d','t'):
        for suffix in (('','_cc') if z=='t' else ('',)):
            np.testing.assert_allclose(levels[z+'_native'+suffix,8],levels[z+'_pure'+suffix,8],
                                       rtol=0,atol=.05)
    with (work/'combination-errors.csv').open('w',newline='') as fp:
        out = csv.writer(fp,lineterminator='\n')
        out.writerow(['model','cutoff','partner','origin_error','asym_error','raman_error',
                      'nonadditivity_error','pair_midpoint_error','pair_separation_error'])
        for (case,n), values in levels.items():
            e = values-ref
            for i in (0,1):
                out.writerow([case,n,BANDS[i+4],e[i+4],e[1],e[i+2],e[i+4]-e[1]-e[i+2],
                              (e[4]+e[5])/2,e[5]-e[4]])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe',type=Path)
    parser.add_argument('dest',type=Path)
    parser.add_argument('--source',type=Path,default=HERE/'audit')
    args = parser.parse_args()
    calculate(args.exe.resolve(),args.source,args.dest)
    compare_positions(args.dest)
