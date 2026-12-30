"""Reproduce derivative, CIS and spherical/Cartesian energy fixtures with PySCF."""
from pathlib import Path

import numpy as np
from pyscf import __version__, gto, lib, mp, scf, tdscf

lib.num_threads(2)
sto = Path(__file__).resolve().parents[1] / "HartreeFock" / "sto3g.txt"


def molecule(geometry, charge=0, spin=None):
    basis = {symbol: gto.basis.load(str(sto), symbol) for symbol, _ in geometry}
    return gto.M(atom=geometry, basis=basis, unit="Bohr", charge=charge,
                 spin=charge if spin is None else spin,
                 cart=True, verbose=0)


def reference(mol):
    hf = scf.UHF(mol) if mol.spin else scf.RHF(mol)
    hf.conv_tol = 1e-12
    hf.conv_tol_grad = 1e-9
    hf.kernel()
    assert hf.converged
    return hf


def ground(geometry, charge=0):
    hf = reference(molecule(geometry, charge))
    print(geometry, "charge", charge, "energy", hf.e_tot)
    print("gradient", hf.nuc_grad_method().kernel().ravel())
    d = 3 * len(geometry)
    hess = hf.Hessian().kernel().transpose(0, 2, 1, 3).reshape(d, d)
    assert np.max(abs(hess - hess.T)) < 1e-9
    print("upper Hessian", hess[np.triu_indices(d)])


def angular_basis():
    # S and P alone cannot distinguish the conventions. The two D shells
    # on fluorine in this file each have five or six functions.
    path = sto.with_name("aug-cc-pvdz.1.nw")
    basis = {s: gto.basis.load(str(path), s) for s in ("H", "F")}
    for cart in (False, True):
        mol = gto.M(atom="H 0 0 0; F 0 0 1.75", basis=basis, unit="Bohr",
                    cart=cart, verbose=0)
        hf = reference(mol)
        corr, _ = mp.MP2(hf, frozen=0).kernel()
        print("HF aug-cc-pVDZ", "Cartesian" if cart else "spherical", mol.nao_nr(),
              "RHF", hf.e_tot, "MP2 correlation", corr)


def excited(geometry):
    hf = reference(molecule(geometry))
    cis = tdscf.TDA(hf)
    cis.singlet = True
    cis.nstates = 1
    cis.conv_tol = 1e-12
    cis.kernel()
    assert cis.converged[0]
    print(geometry, "state 1 total energy", hf.e_tot + cis.e[0])
    print("CIS gradient", cis.nuc_grad_method().kernel(state=1).ravel())


if __name__ == "__main__":
    print("PySCF", __version__, "Cartesian STO-3G in atomic units")
    np.set_printoptions(precision=12, suppress=True, linewidth=108)
    ground([("H", (0, 0, 0)), ("H", (0, 0, 1.4))])
    water = [("H", (.15, 1.33, -1.23)), ("H", (.24, -1.5, -1.1)), ("O", (0, 0, 0))]
    ground(water)
    ground(water, 1)
    excited([("Li", (0, 0, 0)), ("H", (0, 0, 3))])
    excited([("O", (0, 0, 0)), ("H", (.1, 1.3, -1.2)), ("H", (.4, -1.5, -1.1))])
    angular_basis()
