"""Regenerate the small MRPT2 reference values with an independent OpenMolcas.

Run 'python3 tests/openmolcas_reference.py' with pymolcas on PATH.
Use --caspt2-only for 23.10 (no CAS-based SC/PC in that version).
Only --verify-ae also requires NumPy, SciPy and PySCF.
All input and scratch files are generated in a new temporary directory.

These checks verify the external reference values. The native numerical
tests use the same molecules and compare their own outputs to references.
"""
import argparse
import os
from pathlib import Path
import re
import subprocess
import tempfile


# Hartree. The 26.10 CASPT2 module gives both SC (SCPF=MERGE) and PC results.
# C1 without Cholesky. CAS(2,2) except the two CAS(4,4) checks.
# key             parent           SC               PC             CASPT2
CASES = {
    "lih":   (-7.8812143431, -0.0007493910, -0.0007494470, -0.0010969688),
    "h4":    (-1.8783229347, -0.0158241142, -0.0158359444, -0.0178638846),
    "h4tripci": (-1.7818470378, -0.0279448639, -0.0281140991, -0.0336744512),
    "h4trip":   (-1.8040239606, -0.0167785075, -0.0168100512, -0.0180127598),
    "lihci": (-7.8625044775, -0.0101804746, -0.0101847903, -0.0127277800),
    "h6ci":  (-3.1702287331, -0.0559385668, -0.0559399083, -0.0526580652),
    "h6":    (-3.1766557820, -0.0378653092, -0.0379264867, -0.0439002376),
    "h6largeci": (-3.2050437930, -0.0320728304, -0.0324216950, -0.0296836410),
    "h8ci":  (-4.2400122318, -0.0595592061, -0.0601324586, -0.0562909349),
}
# Before OpenMolcas !992 the A-E block of the projected operator was
# multiplied by sqrt(2). These values identify the old executable only.
LEGACY_AE = {"h4tripci": -0.0336771354, "h6ci": -0.0526584124, "h8ci": -0.0562910353}
# Real shift +0.1 projected and variational E2, then frozen-core unshifted E2.
EXTRA = {
    "lih": (-0.0010001034, -0.0010872652, -0.0008707498),
    "h4":  (-0.0169891121, -0.0178187701, -0.0005660422),
}


def run(driver, tag, deck, save_orbitals=False):
    with tempfile.TemporaryDirectory(prefix="hf-pt2-") as directory:
        path = Path(directory) / (tag + ".input")
        path.write_text(deck, encoding="ascii")
        env = dict(os.environ, MOLCAS_WORKDIR=directory, MOLCAS_OUTPUT=directory,
                   MOLCAS_NPROCS="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
        proc = subprocess.run([driver, "-new", path.name], cwd=directory, env=env,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              text=True, errors="replace", timeout=180)
        if proc.returncode or "Happy landing!" not in proc.stdout:
            raise RuntimeError(f"{tag} failed\n{proc.stdout[-2500:]}")
        if save_orbitals:
            return proc.stdout, path.with_suffix(".RasOrb").read_text()
        return proc.stdout


def read(block, label):
    match = re.search(re.escape(label) + r":\s*([-+0-9.Ee]+)", block)
    if not match:
        raise ValueError(f"Missing {label} in OpenMolcas result")
    return float(match.group(1))


def verify_ae(name, orbitals, block, mode):
    """Rebuild the two equations with the same orbitals, CI state and source."""
    import numpy as np
    from mrpt2_reference import gto, scf, mcscf, h4, linked_system

    # C1 STO-3G hydrogen has one AO per atom in input order. RasOrb
    # writes one MO at a time. Preserve its phases and active rotation.
    n = {"h4tripci": 4, "h6ci": 6, "h8ci": 8}[name]
    k = 4 if n == 8 else 2
    geom = h4 if n == 4 else "; ".join(f"H 0 0 {1.8*i}" for i in range(n))
    mol = gto.M(atom=geom, basis="sto-3g", unit="Bohr", cart=True, symmetry=False, verbose=0)
    body = orbitals.split("#ORB\n", 1)[1].split("#OCC", 1)[0]
    values = [float(t) for line in body.splitlines() if not line.startswith("*") for t in line.split()]
    C = np.array(values).reshape(n, n).T.copy()
    mf = scf.RHF(mol)
    np.testing.assert_allclose(C.T @ mf.get_ovlp() @ C, np.eye(n), atol=1e-12, rtol=0)
    ci = mcscf.CASCI(mf, k, k)
    ci.canonicalization = False
    ci.fcisolver.conv_tol = 1e-14
    if n == 4:
        ci.fcisolver.nroots = 4
    ci.kernel(C)
    if n == 4:
        # Select the M_S = 0 member of the triplet.
        j = next(i for i, v in enumerate(ci.ci)
                 if abs(ci.fcisolver.spin_square(v, k, k)[0] - 2.) < 1e-8)
        ci.e_tot, ci.ci = ci.e_tot[j], ci.ci[j]
        ci.fcisolver.nroots = 1
    np.testing.assert_allclose(ci.e_tot, read(block, "Reference energy"), atol=1e-9, rtol=0)
    F, U, src, strings = linked_system(mf, ci)
    occ = (strings[:, None] >> np.arange(n)) & 1
    h = ci.ncore - occ[:, :ci.ncore].sum(axis=1)
    p = occ[:, ci.ncore+k:].sum(axis=1)
    holes, parts = np.add.outer(h, h).ravel(), np.add.outer(p, p).ravel()
    a = (holes == 1) & (parts == 0)
    e = (holes == 2) & (parts == 1)
    # Isolate A -> E in determinant order before projecting. The SVD
    # basis can mix classes, so scaling retained columns would be wrong.
    ae = U[e].T @ (F[e][:, a] @ U[a])
    A, b = U.T @ (F @ U), U.T @ src
    for kind, factor, target in [("projected", 1., CASES[name][3]),
                                 ("legacy", np.sqrt(2.), LEGACY_AE[name])]:
        t = np.linalg.solve(A + (factor - 1.) * (ae + ae.T), -b)
        sectors = np.bincount(holes, weights=src * (U @ t))[:3]
        print(f"  {kind:9s} E2 {b @ t:.12f}  hole contributions",
              np.array2string(sectors, precision=12))
        np.testing.assert_allclose(b @ t, target, atol=1e-10, rtol=0)
        if mode == kind:
            labels = ("Active & Virtual Only", "One Inactive Excited", "Two Inactive Excited")
            np.testing.assert_allclose(sectors, [read(block, label) for label in labels],
                                       atol=1e-10, rtol=0)


def check(log, name, method, parent, e2, projected=None):
    if method == "SC-NEVPT2" and not re.search(
            r"Perturber functions for SC-NEVPT2\s+Merge", log, re.I):
        raise ValueError(f"{name} did not use merged spin couplings")
    marker = f"FINAL {method} RESULT:"
    if marker not in log:
        raise ValueError(f"{name} missing {marker}")
    block = log.split(marker, 1)[1].split("Contributions", 1)[0]

    labels = ("Reference energy", "E2 (Non-variational)", "E2 (Variational)",
              "Total energy", "Residual norm")
    values = tuple(read(block, label) for label in labels)
    reference = (parent, e2 if projected is None else projected, e2, parent + e2, 0)
    print(f"{name:14s} {method:11s}", *(f"{value:14.10f}" for value in values))
    if not all(abs(v - r) < 1e-8 for v, r in zip(values, reference)):
        raise ValueError(f"{name} {method} expected {reference}, obtained {values}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--caspt2-only", action="store_true")
    parser.add_argument("--ae", choices=("auto", "projected", "legacy"), default="auto",
                        help="Require a particular A-E normalization or detect once from triplet H4")
    parser.add_argument("--verify-ae", action="store_true",
                        help="Use PySCF to test both normalizations on the actual RasOrb frames")
    parser.add_argument("--driver", default="pymolcas", help="executable on PATH or absolute path")
    args = parser.parse_args()
    mode = args.ae
    print("case           method              parent   projected E2 variational E2          total       residual")
    for name, (parent, sc, pc, cas) in CASES.items():
        molecule = name.removesuffix("ci").removesuffix("large").removesuffix("trip")
        if name == "h8ci":
            molecule = "h6"
        path = Path(__file__).with_name("openmolcas") / (molecule + ".input")
        deck = path.read_text(encoding="ascii").replace("  CIonly\n", "")
        if name.endswith("ci"):
            deck = deck.replace("&RASSCF\n", "&RASSCF\n  CIonly\n")
        if name == "h4tripci":
            deck = deck.replace("CIonly\n  Spin = 1", "CIonly\n  Spin = 3")
        if name == "h4trip":
            deck = deck.replace("&RASSCF\n  Spin = 1", "&RASSCF\n  Spin = 3")
        if name == "h6largeci":
            deck = (deck.replace("Inactive = 2", "Inactive = 1")
                    .replace("NActEl = 2", "NActEl = 4").replace("Ras2 = 2", "Ras2 = 4"))
        if name == "h8ci":
            deck = (deck.replace("  End Of Basis", "  H7 0 0 10.8\n  H8 0 0 12.6\n  End Of Basis")
                    .replace("NActEl = 2", "NActEl = 4").replace("Ras2 = 2", "Ras2 = 4"))
        if not args.caspt2_only:
            nev = deck.split("&CASPT2")[0] + (
                "&CASPT2\n  Multistate = 1 1\n  Frozen = 0\n  Deleted = 0\n"
                "  SCNEvpt2\n  SCPF = MERGE\n  SCTH = 1d-14\n")
            log = run(args.driver, name + "_nev", nev)
            check(log, name, "SC-NEVPT2", parent, sc)
            check(log, name, "PC-NEVPT2", parent, pc)
        verify = args.verify_ae and name in LEGACY_AE
        result = run(args.driver, name + "_cas", deck, save_orbitals=verify)
        log, orbitals = result if verify else (result, None)
        if name in LEGACY_AE:
            block = log.split("FINAL CASPT2 RESULT:")[-1]
            actual = read(block, "E2 (Variational)")
            if mode == "auto":
                mode = "legacy" if abs(actual - LEGACY_AE[name]) < 1e-10 else "projected"
            target = LEGACY_AE[name] if mode == "legacy" else cas
            print(f"  {name} A-E normalization {mode}, E2 minus projected {actual-cas:+.3e} Eh")
            if not abs(actual - target) < 1e-10:
                raise ValueError(f"{name} expected {mode} A-E value {target}, obtained {actual}")
            if verify:
                verify_ae(name, orbitals, block, mode)
            cas = target
        check(log, name, "CASPT2", parent, cas)
        if name in EXTRA:
            projected, variational, frozen = EXTRA[name]
            log = run(args.driver, name + "_real", deck + "  Shift = 0.1\n")
            check(log, name + " shift", "CASPT2", parent, variational, projected)
            log = run(args.driver, name + "_frozen", deck.replace("Frozen = 0", "Frozen = 1"))
            check(log, name + " frozen", "CASPT2", parent, frozen)


if __name__ == "__main__":
    main()
