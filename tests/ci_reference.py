"""Independent PySCF references for the CI regression tests. Run from the repository root."""
import sys
import numpy as np
from pyscf import gto, scf, fci, mcscf, lib, __version__

lib.num_threads(2)
print("PySCF", __version__)
np.set_printoptions(precision=12)


def reference(geometry, spin=0):
    mol = gto.M(atom=geometry, basis="sto-3g", cart=True, spin=spin, unit="Bohr", verbose=0)
    mf = scf.RHF(mol)
    mf.conv_tol = 1e-13
    mf.kernel()
    assert mf.converged
    print(geometry, "HF", mf.e_tot)
    return mf


def check_ci(mf, k, ne, roots=4):
    ci = mcscf.CASCI(mf, k, ne)
    ci.fcisolver.nroots = roots
    ci.fcisolver.conv_tol = 1e-13
    ci.fcisolver.pspace_size = 1000  # exact diagonalization for the small reference sectors
    ci.canonicalization = False
    ci.kernel()
    assert np.all(ci.converged)
    coeff = ci.mo_coeff[:, ci.ncore:ci.ncore+k]
    pos = np.einsum("xpq,pi,qj->xij", mf.mol.intor("int1e_r", comp=3), coeff, coeff)
    print("CAS", ci.nelecas, k)
    for i, state in enumerate(ci.ci):
        ss = ci.fcisolver.spin_square(state, k, ci.nelecas)[0]
        dm = ci.fcisolver.trans_rdm1(ci.ci[0], state, k, ci.nelecas)
        mu = np.einsum("xij,ji->x", pos, dm)
        osc = 2/3*(ci.e_tot[i]-ci.e_tot[0])*mu.dot(mu)
        print(f"{i}  E={ci.e_tot[i]:.12f}  S2={ss:.7f}  f={osc:.12f}")
    print("occupations", np.linalg.eigvalsh(ci.fcisolver.make_rdm1(ci.ci[0], k, ci.nelecas))[::-1])


def optimize(mf, average):
    mc = mcscf.CASSCF(mf, 2, 2)
    mc.fcisolver = fci.direct_spin0.FCISolver(mf.mol)
    if average:
        mc.state_average_([0.5, 0.5])
    mc.conv_tol = 1e-12
    mc.conv_tol_grad = 1e-7
    mc.max_cycle_macro = 150
    mc.kernel()
    assert mc.converged
    print("SA" if average else "SS", mc.e_tot, mc.e_states if average else "", mc.converged)
    if average:
        c = mc.mo_coeff[:, 1:3]
        pos = np.einsum("xpq,pi,qj->xij", mf.mol.intor("int1e_r", comp=3), c, c)
        dm = fci.direct_spin1.trans_rdm1(mc.ci[0], mc.ci[1], 2, (1, 1))
        mu = np.einsum("xij,ji->x", pos, dm)
        print("SA f", 2/3*(mc.e_states[1]-mc.e_states[0])*mu.dot(mu))


def check_gradients():
    """Finite differences of the four-orbital test in the guide, using PySCF CASCI."""
    h = np.array([[-2., .1, .2, .3], [.1, -.2, 0., -.4],
                  [.2, 0., .2, .5], [.3, -.4, .5, 2.]])
    eri = np.zeros((4, 4, 4, 4))
    pairs = [(1, 2), (1, 3), (2, 3)]
    table = np.array([[.3, .1, .2], [.1, .3, 0.], [.2, 0., .3]])
    for i, (p, q) in enumerate(pairs):
        for j, (r, s) in enumerate(pairs):
            for a, b in ((p, q), (q, p)):
                for c, d in ((r, s), (s, r)):
                    eri[a, b, c, d] = table[i, j]
    # One doubly occupied inactive orbital, two active and one external.
    # A dummy four-electron center provides the electron count and zero
    # nuclear repulsion. All integrals are supplied by the synthetic fixture.
    basis = {"Be": [[0, [a, 1.]] for a in (8., 4., 2., 1.)]}
    mf = scf.RHF(gto.M(atom="Be 0 0 0", basis=basis, verbose=0))
    mf.get_hcore = lambda *args: h
    mf.get_ovlp = lambda *args: np.eye(4)
    mf._eri = eri
    mc = mcscf.CASCI(mf, 2, 2)
    mc.canonicalization = False
    mc.fcisolver.nroots = 4
    mc.fcisolver.conv_tol = 1e-14

    def energies(t, p, theta):
        c = np.eye(4)
        c[p, p] = c[t, t] = np.cos(theta)
        c[t, p] = np.sin(theta)
        c[p, t] = -np.sin(theta)
        e = mc.kernel(c)[0]
        return np.array([e[0], (e[0]+e[2])/2, (e[0]+e[1])/2])

    planes = [(1, 0), (2, 0), (3, 0), (3, 1), (3, 2)]
    step = 1e-5
    g = np.array([(energies(t, p, step)-energies(t, p, -step))/(2*step)
                  for t, p in planes]).T
    print("SS, SA singlets and SA mixed-spin gradients", g)
    np.testing.assert_allclose(g, [[.04, .72, 1.2, -1.68, .08],
                                   [.12, .56, 1.2, -1.04, .64],
                                   [.12, .56, 1.2, -1.44, .44]], rtol=0., atol=1e-7)


if "--benchmark" in sys.argv:
    for n in (6, 8, 10):
        chain = reference("; ".join(f"H 0 0 {i*1.8}" for i in range(n)))
        solver = fci.FCI(chain)
        solver.conv_tol = 1e-13
        energy, _ = solver.kernel()
        assert solver.converged
        print(f"H{n} FCI {energy:.14f}")
    sys.exit(0)

check_gradients()
check_ci(reference("H 0 0 0; H 0 0 1.4"), 2, 2)
check_ci(reference("Li 0 0 0", 1), 5, (2, 1))
h4 = reference("H 0 0 0; H 1.6 .2 -.3; H -.4 2 .7; H .6 .4 1.8")
check_ci(h4, 4, 4)
optimize(h4, False)
check_ci(reference("O 0 -.143225816552 0; H 1.638036840407 1.136548822547 0; "
                   "H -1.638036840407 1.136548822547 0"), 7, 10)
for z in (3., 3.1):
    rhf = reference(f"Li 0 0 0; H 0 0 {z}")
    check_ci(rhf, 6, 4)
    check_ci(rhf, 2, 2)
    optimize(rhf, False)
    optimize(rhf, True)
