"""Reproduce the external checks in HartreeFock/RelativityTests.cpp in atomic units."""
import numpy as np
from pyscf import __version__, gto, mcscf

from derivative_reference import molecule, reference

ALPHA = 7.2973525643e-3


def soc(mol, atom):
    with mol.with_rinv_origin(mol.atom_coord(atom)):
        return mol.intor("int1e_prinvxp", comp=3)


def sodium():
    # The C++ CAS uses one common set of spatial orbitals from UHF alpha.
    mol = molecule([("Na", (0, 0, 0))], 0, spin=1)
    hf = reference(mol)
    c = hf.mo_coeff[0]
    cas = mcscf.CASCI(hf.to_rhf(), 4, (1, 0))
    cas.canonicalization = False
    cas.fcisolver.nroots = 4
    cas.kernel(c)
    assert np.all(cas.converged)
    print("Na CAS(1,4) totals", cas.e_tot)
    state_orbitals = c[:, 5:] @ np.stack([x.ravel() for x in cas.ci], axis=1)
    k = 11 * np.einsum("xpq,pi,qj->xij", soc(mol, 0), state_orbitals, state_orbitals)
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    h = np.diag(np.repeat(cas.e_tot - cas.e_tot[0], 2))
    hso = -1j * ALPHA**2 / 4 * sum(np.kron(a, s) for a, s in zip(k, pauli))
    levels = np.linalg.eigvalsh(h + hso)
    print("Na bare-charge splitting, cm^-1", (levels[4] - levels[2]) * 219474.63136314)


def scalar():
    mol = molecule([("Li", (0, 0, 0)), ("H", (0, 0, 3))])
    dm = reference(mol).make_rdm1()
    mv = -ALPHA**2 / 8 * np.trace(dm @ mol.intor("int1e_p4"))
    chi = mol.eval_gto("GTOval_cart", mol.atom_coords())
    d1 = np.pi * ALPHA**2 / 2 * np.dot(mol.atom_charges(), (chi @ dm @ chi.T).diagonal())
    print("LiH mass-velocity and Darwin", mv, d1)


if __name__ == "__main__":
    print("PySCF", __version__, "Cartesian functions, bohr")
    np.set_printoptions(precision=13, suppress=True)
    test = gto.M(atom=[("H1", (0, 0, 0)), ("H2", (.37, -.29, 1.14))],
                 basis={"H1": [[1, [1., 1.]]], "H2": [[0, [.8, 1.]]]},
                 cart=True, unit="Bohr", verbose=0)
    for i in range(2):
        k = soc(test, i)
        print("unit center", i, "Kz(px,py)", k[2, 0, 1], "K(px,s)", k[:, 0, 3])
    sodium()
    scalar()
