"""Reproduce the water VCI origins and isolate truncation of the coordinate transform.

The direct calculation evaluates the archived *local* internal-coordinate sextic
exactly at each Gauss-Hermite node. The primary pair retains the same second-order
J=0 Watson operator. A separate sensitivity check varies the inverse inertia.
No measured frequencies enter the calculations.
"""
import argparse
import csv
from itertools import product
from math import comb
from pathlib import Path
import shlex

import numpy as np


HERE = Path(__file__).resolve().parent
CM = 219474.63136314
MASS = np.array([15.99491461957, 1.00782503223, 1.00782503223])*1822.88848628
LABELS = ('010', '020', '100', '001', '110', '011', '101')


def load(name):
    with (HERE/(name+'.field')).open() as fp:
        header = shlex.split(fp.readline())
        if header[:4] != ['H2O-2', 'spherical', name, 'richardson']:
            raise ValueError(f'Unexpected water field {name}')
        origin = np.array(header[-2:], dtype=float)
        energy = {}
        for line in fp:
            component, a, b, c, value = line.split()
            if component == '0':
                key = (int(a), int(b), int(c))
                if key in energy:
                    raise ValueError('Duplicate potential term')
                energy[key] = float(value)
    expected = {p for p in product(range(7), repeat=3) if sum(p)<=6 and p[2]%2==0}
    if energy.keys() != expected or not np.isfinite(list(energy.values())).all():
        raise ValueError('Expected every sixth-degree potential coefficient')
    return origin, energy


def recenter():
    origin, mp = load('mp2')
    other, cc = load('delta')
    np.testing.assert_array_equal(origin, other)
    x = y = 0.
    for _ in range(10):
        coeff = dict.fromkeys(mp, 0.)
        for (i,j,k), e in mp.items():
            for a in range(i+1):
                for b in range(j+1):
                    coeff[a,b,k] += (e+cc[i,j,k])*comb(i,a)*x**(i-a)*comb(j,b)*y**(j-b)
        h = np.array([[2*coeff[2,0,0], coeff[1,1,0], 0.],
                      [coeff[1,1,0], 2*coeff[0,2,0], 0.],
                      [0., 0., 2*coeff[0,0,2]]])
        grad = np.array([coeff[1,0,0], coeff[0,1,0]])
        if np.linalg.norm(grad) < 1.e-13:
            # Remove the common potential zero before evaluating small changes.
            return origin+[x,y], h, {p:v for p,v in coeff.items() if sum(p)>=2}
        x, y = np.array([x,y]) - np.linalg.solve(h[:2,:2], grad)
    raise ArithmeticError('No nearby symmetric minimum')


def modes(geometry, h):
    x, y = geometry
    # Each row differentiates one body coordinate w.r.t. Ox, Oy, H1x, ...
    jac = np.array([[0, 0, .5, 0, -.5, 0], [0, -1, 0, .5, 0, .5],
                    [-1, 0, .5, .5*y/x, .5, -.5*y/x]])
    root = np.sqrt(np.repeat(MASS, 2))[:, None]
    hessian = (jac.T@h@jac)/(root*root.T)
    ev, vec = np.linalg.eigh(hessian)
    np.testing.assert_allclose(ev[:3], 0., atol=1.e-16)
    omega, u = np.sqrt(ev[3:]), vec[:, 3:]
    shift = u / root / np.sqrt(omega)
    # Only the perpendicular axis has nonzero vibrational angular momentum.
    cross = u[::2].T @ u[1::2]
    zeta = cross-cross.T
    inertia_x = 2*MASS[1]*MASS[0]*y*y/MASS.sum()
    inertia_y = 2*MASS[1]*x*x
    rotation = CM/(2*np.array([inertia_x, inertia_y, inertia_x+inertia_y]))
    return CM*omega, shift, zeta, rotation


def potentials(grid, geometry, shift, coeff):
    """Direct potential and sixth-degree expansion along each displacement ray."""
    x, y = geometry
    ox, oy, ax, ay, bx, by = shift @ grid.reshape(3, -1)
    dx, dy = .5*(ax-bx), .5*(ay-by)  # displacement of half H-H vector
    vx, vy = .5*(ax+bx)-ox, .5*(ay+by)-oy  # displacement of midpoint relative to O
    radius = np.hypot(x+dx, dy)
    cosine, sine = (x+dx)/radius, dy/radius
    u = radius-x
    v = (y+vy)*cosine-vx*sine-y
    w = vx*cosine+(y+vy)*sine
    powers = [[z**i for i in range(7)] for z in (u,v,w)]
    direct = sum(e*powers[0][i]*powers[1][j]*powers[2][k] for (i,j,k), e in coeff.items())

    # Independent reference expansion in t, multiplying every normal displacement
    # by t. Obtain r(t) from r², then the altitude and offset by series division.
    r = [x, dx, dy**2/(2*x)]
    for n in range(3,7):
        r.append(-sum(r[i]*r[n-i] for i in range(1,n))/(2*x))

    def divide(numerator):
        series = []
        for n in range(7):
            term = numerator[n] if n<len(numerator) else 0.
            series.append((term-sum(r[i]*series[n-i] for i in range(1,n+1)))/x)
        return series

    height = divide([x*y, dx*y+x*vy, dx*vy-vx*dy])
    offset = divide([0., vx*x+y*dy, vx*dx+vy*dy])
    # The recentered arguments all start at degree one. Cache monomials
    # by powers, storing only coefficients t^d through t^6 for degree d.
    series = (r, height, offset)
    terms = {(0,0,0): [1.]}

    def monomial(p):
        if p not in terms:
            mode = next(i for i, count in enumerate(p) if count)
            parent = list(p)
            parent[mode] -= 1
            a, b = monomial(tuple(parent)), series[mode]
            terms[p] = [sum(a[i]*b[n+1-i] for i in range(min(n+1, len(a))))
                        for n in range(7-sum(p))]
        return terms[p]

    harmonic = sum(e*monomial(p)[0] for p,e in coeff.items() if sum(p)==2)
    sextic = sum(e*sum(monomial(p)) for p,e in coeff.items())
    return tuple(CM*z.reshape(grid.shape[1:]) for z in (harmonic, sextic, direct))


def states(cutoff):
    return [(i, n-i-k, k) for n in range(cutoff+1)
            for i in range(n+1) for k in range(n-i+1)]


def angular_momentum(basis, freq, zeta):
    # Keep both extra shells before taking L.T @ L, as in Anharmonic.cpp.
    intermediate = {p:i for i,p in enumerate(states(max(map(sum, basis))+2))}
    angular = np.zeros((len(intermediate), len(basis)))
    for col, p in enumerate(basis):
        for i,j in product(range(3), repeat=2):
            if i==j:
                continue
            factor = zeta[i,j]*np.sqrt(freq[j]/freq[i])
            for a,b in product((-1,1), repeat=2):
                q = list(p)
                q[i] += a
                q[j] += b
                if min(q) >= 0:
                    value = -.5*b*np.sqrt(max(p[i],q[i])*max(p[j],q[j]))
                    angular[intermediate[tuple(q)],col] += factor*value
    return angular


def watson_change(grid, geometry, shift, rotation, degree):
    """Local expansion of the changes in the perpendicular coefficient and trace.

    The inverse inertia is singular at linear configurations. Integrating a
    local polynomial avoids putting a pole in a harmonic product basis.
    """
    x, y = geometry
    ox,oy,ax,ay,bx,by = (shift @ grid.reshape(3,-1)).reshape(6,*grid.shape[1:])
    dx,dy = .5*(ax-bx), .5*(ay-by)
    mx,my = .5*(ax+bx)-ox, .5*(ay+by)-oy
    u, v = 2*MASS[1], 2*MASS[1]*MASS[0]/MASS.sum()
    inertia = u*x*x+v*y*y
    dot = u*x*dx + v*y*my
    length2 = u*(dx*dx+dy*dy) + v*(mx*mx+my*my)

    def inverse_square(alpha,beta):
        # [t^n] (1 + alpha t + beta t²)^(-2) from the differentiated identity.
        c = [1., -2*alpha]
        for n in range(2,degree+1):
            c.append(-((n+1)*alpha*c[-1]+(n+2)*beta*c[-2])/n)
        return c

    # Z uses the effective Eckart inertia. In plane there are no angular
    # couplings. The inverse trace there is trace(I_xy) / det(I_xy).
    bz = rotation[2]*sum(inverse_square(dot/inertia, 0.))
    r = inverse_square(dx/x+my/y, (dx*my-dy*mx)/(x*y))
    trace_xy = CM*.5*(inertia*sum(r)+2*dot*sum(r[:-1])+length2*sum(r[:-2]))/(u*v*x*x*y*y)
    return bz-rotation[2], bz+trace_xy-rotation.sum()


def quadrature(order, cutoff):
    x, weights = np.polynomial.hermite.hermgauss(order)
    psi = np.polynomial.hermite.hermvander(x, cutoff)
    psi /= np.sqrt(np.sqrt(np.pi)*np.cumprod([1., *(2*np.arange(1,cutoff+1))]))
    np.testing.assert_allclose(psi.T @ (weights[:,None]*psi), np.eye(cutoff+1), atol=1.e-12)
    left, right = np.tril_indices(cutoff+1)
    pairs = weights[:,None]*psi[:,left]*psi[:,right]
    return np.array(np.meshgrid(x,x,x,indexing='ij')), pairs


def project(values, pairs, basis):
    # Contract the three quadratures successively, retaining one copy of
    # each oscillator product ψ_m ψ_n = ψ_n ψ_m for a given axis.
    matrix = np.einsum('ijk,ia,jb,kc->abc', values, pairs, pairs, pairs, optimize=True)
    indices = []
    for p in np.array(basis).T:
        hi, lo = np.maximum.outer(p,p), np.minimum.outer(p,p)
        indices.append(hi*(hi+1)//2+lo)
    return matrix[tuple(indices)]


def solve(matrix, basis):
    labels = {'000', *LABELS}
    results = {}
    for parity in (0,1):
        keep = np.array([p[2]%2==parity for p in basis])
        sub = [p for p, yes in zip(basis,keep) if yes]
        energies, vectors = np.linalg.eigh(matrix[np.ix_(keep,keep)])
        if energies[0] <= 0.:
            raise ArithmeticError('Local surface has produced unphysical low levels')
        for label in sorted(labels):
            symmetric, bend, asymmetric = map(int, label)
            if asymmetric%2 != parity:
                continue
            idx = sub.index((bend, symmetric, asymmetric))
            root = np.argmax(abs(vectors[idx]))
            if np.argmax(abs(vectors[:,root]))!=idx or (label=='000' and root!=0):
                raise ArithmeticError(f'Ambiguous assignment for {label}')
            results[label] = (energies[root], vectors[idx,root]**2, vectors[:,root])
    return results


def audit(order, cutoffs):
    geometry, h, coeff = recenter()
    freq, shift, zeta, rotation = modes(geometry, h)
    highest = max(cutoffs)
    if order < highest+10:
        raise ValueError('Quadrature must integrate products through degree 2(N+2)+14')
    grid, pairs = quadrature(order, highest+2)
    harmonic, sextic, direct = potentials(grid, geometry, shift, coeff)
    np.testing.assert_allclose(harmonic, .5*np.einsum('i,ijkl->jkl',freq,grid**2), atol=1.e-7, rtol=0.)
    basis, intermediate = states(highest), states(highest+2)
    angular = angular_momentum(basis,freq,zeta)
    common = np.diag((np.array(basis)+.5)@freq-.25*rotation.sum())
    common += rotation[2]*(angular.T@angular)
    h6 = common + project(sextic-harmonic, pairs, basis)
    full = common + project(direct-harmonic, pairs, basis)
    variants = []
    for degree in (10,14):
        db, dt = watson_change(grid, geometry, shift, rotation, degree)
        kinetic = angular.T @ project(db,pairs,intermediate) @ angular
        variants.append(full + kinetic - .25*project(dt,pairs,basis))
    for cutoff in cutoffs:
        n = len(states(cutoff))
        old, new, w10, w14 = (solve(m[:n,:n], basis[:n]) for m in (h6,full,*variants))
        for code in LABELS:
            e6 = old[code][0]-old['000'][0]
            e = new[code][0]-new['000'][0]
            overlap = (old[code][2]@new[code][2])**2
            if min(overlap, (new[code][2]@w14[code][2])**2) < .95:
                raise ArithmeticError(f'Low overlap for {code}')
            yield dict(cutoff=cutoff, nodes_per_mode=order, band=code,
                       sextic_cm_inv=e6, direct_cm_inv=e, change_cm_inv=e-e6,
                       sextic_character=old[code][1], direct_character=new[code][1], overlap_sq=overlap,
                       direct_watson10_cm_inv=w10[code][0]-w10['000'][0],
                       direct_watson14_cm_inv=w14[code][0]-w14['000'][0])


def tails():
    """Show why indefinite growth of this local basis is unsafe."""
    geometry, h, coeff = recenter()
    freq, shift, zeta, rotation = modes(geometry,h)
    grid, pairs = quadrature(30,21)
    harmonic, _, direct = potentials(grid, geometry, shift, coeff)
    even = [q for q in states(21) if q[2]%2==0]
    angular = angular_momentum(even,freq,zeta)
    hamiltonian = np.diag((np.array(even)+.5)@freq-.25*rotation.sum())
    hamiltonian += rotation[2]*(angular.T@angular)+project(direct-harmonic,pairs,even)
    print('cutoff  lowest even root (cm^-1)  weight of 000  local level (cm^-1)')
    for cutoff in (18,19,20,21):
        n = sum(sum(p)<=cutoff for p in even)
        e, v = np.linalg.eigh(hamiltonian[:n,:n])
        print(f'{cutoff:6d}  {e[0]:23.5f}  {v[0,0]**2:13.6g}  {e[np.argmax(abs(v[0]))]:19.5f}')


def main(output):
    rows = []
    for order in (28, 32):
        rows.extend(audit(order, [8,10,12,14,16,18]))
    with (HERE/'origins.csv').open() as fp:
        native = {(int(r['cutoff']), r['v1']+r['v2']+r['v3']): r
                  for r in csv.DictReader(fp) if r['model']=='composite'}
    for r in rows:
        if r['cutoff']<=12:
            expected = native[r['cutoff'],r['band']]
            np.testing.assert_allclose(r['sextic_cm_inv'], float(expected['cm_inv']), atol=1.e-6, rtol=0.)
            np.testing.assert_allclose(r['sextic_character'], float(expected['character']), atol=1.e-7, rtol=0.)
    for a,b in zip(rows[:len(rows)//2], rows[len(rows)//2:]):
        for key in ('sextic_cm_inv', 'direct_cm_inv', 'direct_watson10_cm_inv', 'direct_watson14_cm_inv'):
            np.testing.assert_allclose(a[key], b[key], atol=1.e-6, rtol=0.)
    with output.open('w', newline='') as fp:
        writer = csv.DictWriter(fp, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k:f'{v:.12g}' if isinstance(v,float) else v for k,v in row.items()})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=HERE/'potential-audit.csv')
    parser.add_argument('--tails', action='store_true', help='Also check for spurious roots at larger cutoffs')
    args = parser.parse_args()
    main(args.output)
    if args.tails:
        tails()
