# OpenMolcas reference jobs

Run the following command from the repository root with Python 3.9 or later and `pymolcas` on PATH.

```sh
python3 tests/openmolcas_reference.py
```

The [runner](../openmolcas_reference.py) uses fresh temporary directories and checks the parent energy, both second-order estimates, the total and residual. The standard run needs only the Python standard library and OpenMolcas. The three standalone decks also run directly under `pymolcas` in a scratch directory.

The full run was checked with OpenMolcas 26.10, both as released and with the [A–E correction](#fixed-orbital-caspt2-and-the-ae-coupling) below. On 23.10, use `--caspt2-only` because its separate NEVPT2 driver requires a DMRG reference. Only the original subset was checked with 23.10.

- Each deck embeds the [project STO-3G basis](../../HartreeFock/sto3g.txt) with Cartesian coordinates in bohr, no symmetry generators (C1), conventional integrals and a singlet CAS(2,2). All jobs use the first root. The [LiH](lih.input) and [H₄](h4.input) decks optimize the orbitals. The [H₆](h6.input) deck uses `CIonly` on the RHF orbitals. The runner also swaps the optimization choice on LiH and H₆.
- The [OpenMolcas CASPT2 module](https://molcas.gitlab.io/OpenMolcas/sphinx/users.guide/programs/caspt2.html) computes both NEVPT2 energies with `SCNEvpt2`, `SCPF = MERGE` and `SCTH = 1d-14`. This combines the external spin couplings within a spatial pattern. The runner checks that the output says `Merge`.
- CASPT2 uses zero IPEA and no shifts. Extra LiH and H₄ checks use either a real shift of 0.1 hartree or one frozen inactive orbital. The real-shift check compares both the projected and shift-corrected Hylleraas estimates. OpenMolcas's imaginary shift is not used as a target for exact spectral regularization.

## Reference energies

All values below are in hartree. The three method columns are corrections to the indicated parent. The CASPT2 column uses the corrected A–E coupling. For the optimized LiH and H₄ states the active natural occupations were (1.956848, 0.043152) and (1.797585, 0.202415), respectively.

| Parent | Energy | SC-NEVPT2 | PC-NEVPT2 | CASPT2 |
|---|---:|---:|---:|---:|
| LiH CASCI | −7.8625044775 | −0.0101804746 | −0.0101847903 | −0.0127277800 |
| LiH CASSCF | −7.8812143431 | −0.0007493910 | −0.0007494470 | −0.0010969688 |
| H₄ CASSCF | −1.8783229347 | −0.0158241142 | −0.0158359444 | −0.0178638846 |
| H₄ triplet CASCI on singlet RHF orbitals | −1.7818470378 | −0.0279448639 | −0.0281140991 | −0.0336744512 |
| H₄ triplet CASSCF | −1.8040239606 | −0.0167785075 | −0.0168100512 | −0.0180127598 |
| H₆ CASCI | −3.1702287331 | −0.0559385668 | −0.0559399083 | −0.0526580652 |
| H₆ CASSCF | −3.1766557820 | −0.0378653092 | −0.0379264867 | −0.0439002376 |
| H₆ CASCI(4,4) | −3.2050437930 | −0.0320728304 | −0.0324216950 | −0.0296836410 |
| H₈ CASCI(4,4) | −4.2400122318 | −0.0595592061 | −0.0601324586 | −0.0562909349 |

The last two rows use the H₆ input with the active space expanded. For H₈ the runner appends two more atoms at the same spacing.

| Optimized parent | Real shift, projected | Real shift, Hylleraas | Frozen, unshifted |
|---|---:|---:|---:|
| LiH | −0.0010001034 | −0.0010872652 | −0.0008707498 |
| H₄ | −0.0169891121 | −0.0178187701 | −0.0005660422 |

## Fixed-orbital CASPT2 and the A–E coupling

OpenMolcas 26.10 multiplies the A–E block of the CASPT2 equations by an extra √2. This accounts for all three differences. The upstream fix covers both the energy and density routines. [OpenMolcas !992](https://gitlab.com/Molcas/OpenMolcas/-/merge_requests/992) and [commit 83b23fb2](https://gitlab.com/Molcas/OpenMolcas/-/commit/83b23fb23a1efca34c20fd2187f27b9c443fb348) give the source changes.

We rebuilt an isolated copy of 26.10 with only the four energy coefficients in `src/caspt2/sgm.F90` changed. For `KOD=4` (A–E⁺), the two `VAL1` entries at lines 257–258 change from (1, √2) to (1/√2, 1). For `KOD=5` (A–E⁻), lines 291–292 change from (−√3, √3) to (−√(3/2), √(3/2)). The comparison tests energies only. The separate `offdns.F90` changes were outside this test.

| Fixed-orbital CASPT2 correction (hartree) | Released 26.10 | Corrected 26.10 | C++ reference and streamed |
|---|---:|---:|---:|
| H₄ triplet CAS(2,2) on singlet RHF orbitals | −0.0336771354 | −0.0336744512 | −0.033674451207 |
| H₆ singlet CAS(2,2) | −0.0526584124 | −0.0526580652 | −0.052658065230 |
| H₈ singlet CAS(4,4) | −0.0562910353 | −0.0562909349 | −0.056290934943 |

Both C++ backends agree with the corrected build to all ten printed decimals. The other six unshifted CASPT2 corrections were unchanged at that precision.

### Why the orbital choice matters

Class A has one inactive hole and no virtual particle. Class E has two inactive holes and one virtual particle. A single substitution from inactive orbital *i* to virtual orbital *a* connects the two classes through the Fock element *F*ₐᵢ. Optimizing a single CASSCF state drives this element to zero when that rotation is free. Fixed CASCI orbitals need not satisfy this condition. The same issue can arise for the Fock matrix of one state on state-averaged orbitals.

For H₆ CAS(2,2), the parent, squared source norm (0.1152027127) and rank (72) agreed even before the fix. With `MaxIter = 0`, OpenMolcas gave −0.0526429448 hartree. Removing the couplings between spatial patterns in the independent determinant operator gave −0.052642944816. This localized the difference to the coupled equations.

The [C++ solver](../../HartreeFock/CASPT2.cpp) projects the one-body Fock operator directly. The [analytic test](../../HartreeFock/MRPT2Tests.cpp) isolates one A and one E determinant with a shared inactive hole. Their matrix has diagonal entries 2 and 6, off-diagonal entries 1/2 and source (1, 1). Both backends must give amplitudes (−22, −6)/47 and correction −28/47.

### Reproducing the comparison

By default, `--ae auto` identifies the normalization from the H₄ triplet and requires the same convention for H₆ and H₈. The tolerance on these three corrections is 10⁻¹⁰ hartree. To require a specific build, run the matching command with its `pymolcas` on PATH or specify `--driver`.

```sh
# OpenMolcas with the upstream correction
python3 tests/openmolcas_reference.py --ae projected --verify-ae
# Unmodified OpenMolcas 26.10
python3 tests/openmolcas_reference.py --ae legacy --verify-ae
```

The optional `--verify-ae` check requires NumPy, SciPy and PySCF. It reads each OpenMolcas `.RasOrb` file and solves CASCI in that orbital frame. The [independent projection](../mrpt2_reference.py) uses PySCF spin-string links to build the Fock operator. It solves twice with the same parent, source and contracted space. Scaling just the A→E block and its transpose by √2 reproduces the released energies. Unit scaling reproduces the corrected energies. For the selected executable the check also compares the contributions with zero, one and two inactive holes individually. Running the projection on independently converged PySCF orbitals can change the last few digits.
