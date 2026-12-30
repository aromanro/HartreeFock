"""Independent PySCF references for the corrected LiH scan and mixed dipoles."""
import numpy as np
from pyscf import gto, scf, mcscf, fci, mrpt, lib, __version__

lib.num_threads(2)
print("PySCF", __version__)
for R in (3., 3.05, 3.1):
    mol = gto.M(atom=f"Li 0 0 0; H 0 0 {R}", basis="sto-3g", unit="Bohr",
                cart=True, symmetry=False, verbose=0)
    mf = scf.RHF(mol)
    mf.conv_tol = 1e-13
    mf.kernel()
    assert mf.converged
    sa = mcscf.CASSCF(mf, 2, 2)
    sa.fcisolver = fci.direct_spin0.FCISolver(mol)
    sa.state_average_([.5, .5])
    sa.conv_tol = 1e-12
    sa.conv_tol_grad = 1e-7
    sa.max_cycle_macro = 150
    sa.kernel()
    assert sa.converged
    c = sa.mo_coeff[:, 1:3]
    pos = np.einsum("xpq,pi,qj->xij", mol.intor("int1e_r", comp=3), c, c)
    dm = fci.direct_spin1.trans_rdm1(sa.ci[0], sa.ci[1], 2, (1, 1))
    mu = np.einsum("xij,ji->x", pos, dm)
    totals = []
    for root in (0, 1):
        # NEVPT may canonicalize its input. Rebuild the spin-resolved
        # parent on the saved orbitals separately for each root.
        ci = mcscf.CASCI(mf, 2, 2)
        ci.fcisolver = fci.direct_spin0.FCISolver(mol)
        ci.fcisolver.nroots = 2
        ci.fcisolver.conv_tol = 1e-14
        ci.canonicalization = False
        ci.kernel(sa.mo_coeff.copy())
        assert np.all(ci.converged)
        np.testing.assert_allclose(ci.e_tot, sa.e_states, rtol=0., atol=1e-9)
        corr = mrpt.NEVPT(ci, root=root).kernel()
        totals.append(sa.e_states[root] + corr)
        print(f"R={R}  S{root}  parent={sa.e_states[root]:.12f}  "
              f"correction={corr:.12f}  total={totals[-1]:.12f}")
    gap = totals[1] - totals[0]
    print(f"gap={gap:.12f}  f={2/3*gap*mu.dot(mu):.12f}")
