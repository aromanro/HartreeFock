# Why the calculated CO₂ bend and combination bands moved

**Update** — The library and desktop app now support spherical shells. See the [complete spherical calculation and experimental comparison](spherical.md). This earlier audit describes the original Cartesian implementation and the diagnostic tests that motivated the change.

**The largest source of the high bend is how the Cartesian aug-cc-pVTZ basis describes correlation of oxygen 1s electrons.** The original calculation is reproducible with a second electronic structure code. The basis files specify spherical functions, and the original calculation used all the Cartesian functions. Switching to spherical functions removes most of the excess curvature. Giving the core electrons a dedicated basis also removes the large curvature increment.

![Controlled changes to the bend and the resulting errors in four band positions](basis-audit.png)

## Is there a bug?

There was a mismatch in basis handling. Both [aug-cc-pVDZ](../../HartreeFock/aug-cc-pvdz.1.nw) and [aug-cc-pVTZ](../../HartreeFock/aug-cc-pvtz.1.nw) specify `SPHERICAL`. The original [Basis.cpp](../../HartreeFock/Basis.cpp) skipped the basis header, and [PrimitiveShell.cpp](../../HartreeFock/PrimitiveShell.cpp) generated all Cartesian monomials. The original CO₂ calculations used 75 and 165 functions. The spherical bases have 69 and 138.

I found no corresponding arithmetic error in the original energies. Independent all-electron PySCF 2.15.1 calculations using the same basis files, masses, geometries and Cartesian convention reproduce seven archived triple-zeta energies within 2.9 × 10⁻¹¹ hartree. They reproduce both original harmonic bends within 0.001 cm⁻¹. A new [project-native spherical RHF/MP2 diagnostic](SphericalCheck.h) agrees with independent spherical calculations within 4.4 × 10⁻¹¹ hartree across 32 double-zeta and 23 triple-zeta points. See the [energy checks](audit/electronic-checks.csv).

### Where the extra curvature enters

The six Cartesian d functions contain five d harmonics and an extra s-like combination proportional to (x² + y² + z²) times the radial Gaussian. The ten Cartesian f functions contain seven f harmonics and three extra p-like combinations. These additional radial functions can affect the core correlation energy differently as the molecule bends. An overall decrease in the energy of the molecule does not guarantee a more accurate second derivative.

To isolate this effect I held both C–O distances fixed at 1.16392804 Å, the original Cartesian triple-zeta MP2 minimum. A transverse normal displacement alone would stretch the bonds slightly, so each bent geometry includes a compensating symmetric displacement. The table shows each resulting mass-weighted curvature converted to cm⁻¹. These are **common-geometry diagnostics**. Only a stationary potential gives an equilibrium harmonic frequency.

| MP2 basis and angular space | Frozen 1s shells | All electrons | Change |
|---|---:|---:|---:|
| aug-cc-pVDZ, Cartesian | 671.12 | 686.19 | +15.07 |
| aug-cc-pVTZ, Cartesian | 675.46 | 713.50 | +38.04 |
| aug-cc-pVTZ, only oxygen d spherical | 671.02 | 668.73 | −2.30 |
| aug-cc-pVTZ, only carbon d spherical | 673.97 | 709.41 | +35.45 |
| aug-cc-pVTZ, only f spherical | 666.83 | 718.73 | +51.90 |
| aug-cc-pVTZ, spherical | 668.64 | 670.73 | +2.09 |
| aug-cc-pCVTZ, Cartesian | 674.86 | 675.22 | +0.36 |
| aug-cc-pCVTZ, spherical | 667.52 | 666.75 | −0.77 |

Three controls identify the cause.

1. For the original Cartesian calculation, changing the bond from the double-zeta minimum to the triple-zeta minimum raises the fixed-bond bending scale from 664.80 to 686.19 cm⁻¹ on the double-zeta surface. Changing basis there raises it another 27.31 cm⁻¹. About 85% of **this fixed-geometry increase in curvature** comes from terms involving core electrons. This partition depends on the order of the two changes.
2. In Cartesian aug-cc-pVTZ, the oxygen core–core pairs alone supply 88% of the 1.097 × 10⁻⁶ atomic-unit increase in curvature on correlating the core. Projecting just the oxygen d functions changes this pair contribution to −0.053 × 10⁻⁶. Replacing just the f functions actually raises the bend. These interventions interact and should not be added together.
3. Aug-cc-pVTZ was designed for valence correlation. Aug-cc-pCVTZ adds tight functions for core and core–valence correlation. [Woon and Dunning, J. Chem. Phys. 103, 4572 (1995)](https://doi.org/10.1063/1.470645) The very large effect of correlating the core disappears in that independent control. This is evidence for an unbalanced finite basis, with no need to change the collision model or fit a frequency.

The [raw angular controls](audit/shells.csv) contain RHF energies, independent frozen-core and all-electron MP2 totals and canonical occupied-pair sums. The [curvature decomposition](audit/shell-curvatures.csv) groups both oxygen 1s orbitals together. Individual orbital contributions depend on the orbital representation. The total core increment is the difference of the two correlated calculations. Transforming all Cartesian d and f shells to spherical functions reproduces the direct spherical calculation.

## What happens to the combination bands?

Here each MP2 potential has its **own optimized bond length and cubic and quartic derivatives**. For the composite cases, I added CCSD(T) minus MP2 evaluated in the matching double-zeta basis about that MP2 minimum, minimized the combined polynomial and recentered the tensors. The same project vibrational configuration interaction (VCI) solver through eight total quanta was used throughout.

| Model for ¹²C¹⁶O₂ | Harmonic bend | Bend | Asymmetric stretch | Lower combination | Upper combination |
|---|---:|---:|---:|---:|---:|
| Spectroscopic reference | ≈672 | 667.38 | 2349.16 | 3612.84 | 3714.78 |
| MP2/aug-cc-pVDZ, Cartesian | 664.80 | 659.04 | 2350.35 | 3598.33 | 3682.48 |
| MP2/aug-cc-pVTZ, Cartesian | 713.50 | 692.78 | 2397.90 | 3679.65 | 3782.34 |
| MP2/aug-cc-pVDZ, spherical | 656.21 | 651.18 | 2345.97 | 3582.46 | 3673.71 |
| MP2/aug-cc-pVTZ, spherical | 667.89 | 666.59 | 2385.63 | 3652.65 | 3750.18 |
| Cartesian TZ + ΔDZ | 716.78 | 695.70 | 2359.63 | 3645.25 | 3747.88 |
| **Spherical TZ + ΔDZ** | **671.40** | **669.49** | **2343.83** | **3614.17** | **3711.30** |
| Spherical TZ + ΔDZ, frozen core | 662.51 | 658.79 | 2320.00 | 3571.87 | 3666.09 |
| Spherical core–valence TZ + ΔDZ | 665.08 | 661.43 | 2328.39 | 3585.62 | 3680.40 |

Units are cm⁻¹. The reference harmonic comes from [NIST CCCBDB](https://cccbdb.nist.gov/exp2x.asp?casno=124389&charge=0), the fundamentals and mixed Raman states from [NIST WebBook](https://webbook.nist.gov/cgi/cbook.cgi?ID=B4000020&Mask=800), and the combinations from [Table 1, upper levels in rows 15b and 20a](https://www.mdpi.com/1420-3049/29/21/5103). These values enter only the comparison.

**Why both combinations were high.** Each transition contains one asymmetric-stretch excitation plus a mixture of the symmetric stretch and bending overtone. The other two mixed states, without the asymmetric excitation, are observed in Raman spectra at 1285.40 and 1388.15 cm⁻¹. Subtract the asymmetric stretch and the corresponding Raman state from each combination to measure the departure from additivity. The following is an exact accounting of the errors. The last term includes the change in mixing and anharmonic interactions when the asymmetric stretch is excited.

| Model and partner | Stretch error | Mixed Raman level error | Nonadditivity error | Total error |
|---|---:|---:|---:|---:|
| Cartesian, lower | +10.47 | +17.42 | +4.52 | +32.41 |
| Cartesian, upper | +10.47 | +28.52 | −5.89 | +33.10 |
| Spherical, lower | −5.33 | +0.83 | +5.83 | +1.33 |
| Spherical, upper | −5.33 | +4.68 | −2.84 | −3.48 |

The midpoint error drops from +32.75 to −1.08 cm⁻¹. The separation error changes from +0.70 to −4.81 cm⁻¹. The spherical calculation improves the positions while losing some accuracy in the splitting. The remaining small position errors partly reflect cancellation between the three columns. The core–valence and frozen-core controls show that **the close spherical result is not evidence of convergence**. In the core–valence composite the asymmetric stretch alone is 20.77 cm⁻¹ too low. A further improvement should check the size of the double-zeta correlation correction and the range of the local potential, with the angular convention kept consistent.

### Scope and numerical checks

* [Saved positions](audit/positions.csv) include a 12-quanta check. For the spherical composite the change is below 0.001 cm⁻¹ for the two fundamentals and below 0.10 cm⁻¹ for the combinations. [Individual error terms](audit/combination-errors.csv) use unrounded levels.
* The original Cartesian MP2 and correction are the project's own calculations. For the spherical valence rows the project recomputed all MP2 energies at geometries specified by an independent PySCF bond search. The spherical CCSD(T) energy correction and the extra frozen-core and core–valence controls use PySCF 2.15.1 with the project's basis files. The label `t_native_cc` denotes the native MP2 grid plus the independent spherical correction. The program does not yet support general spherical CCSD(T).
* Solving an independent polynomial interpolation problem gives the force constants. The main spherical MP2 grids use displacements of 3 and 6 in mass-weighted atomic units. At double-zeta, smaller steps of 1.5 and 3 amplify cancellation in fourth differences. The maximum difference between native and PySCF double-zeta combination origins falls from 0.273 to 0.003 cm⁻¹ or less with the wider steps. The correction grids use 1.5 and 3. The original Cartesian comparison is unchanged.
* This investigation is about band positions. The energy-only controls reuse earlier MP2 dipoles solely to select the fundamentals. Dipoles do not enter the vibrational Hamiltonian. No new intensities or transmission curves are claimed. Pressure, optical path and detector resolution cannot cause the changes in these calculated energy levels.

## What general spherical support would require

No new primitive Gaussian integral formulas are needed. For a shell let the columns of **T** express real spherical functions in the existing normalized Cartesian basis. A d shell uses a 6 × 5 matrix and an f shell a 10 × 7 matrix. The example constructs the harmonic subspace as the null space of the polynomial Laplacian. This is a linear combination of Cartesian components. Simply dropping one d monomial would give orientation-dependent results.

For the energy diagnostic, [SphericalCheck.h](SphericalCheck.h) projects the overlap and Fock matrices, diagonalizes in the reduced space and uses rectangular orbital coefficients for MP2. It handles separate s, p, d and f shells in closed-shell CO₂. It checks convergence and the final projector but does not perform the main solver's general orbital-stability search. The standard GUI and library used their original Cartesian convention at the time of this audit.

For the full application, transform the operators at the integral boundary so the existing post-HF solvers can keep square coefficient matrices.

1. Preserve the requested angular convention when loading and saving basis sets. Support explicit Cartesian reproduction of older runs. Track both the Cartesian functions for integral evaluation and the active orbitals for matrix dimensions and indexing.
2. Use fixed, normalized real harmonics with a documented ordering and phase. Transform one-electron integrals as Tᵀ A T and apply a shell transformation to each of the four electron-repulsion indices before packing. This avoids keeping two full integral tables. The RHF, MP2 and coupled-cluster correlation equations stay the same.
3. Transform cross-geometry overlaps on each side. For orbital plots and Cartesian derivative contractions, lift orbitals and densities with T C and T D Tᵀ. The angular transform is independent of the nuclear positions in fixed axes. The usual overlap derivative and orbital response terms still apply.
4. Check equal s/p results, pure d/f ranks, atom ordering and rigid rotations, independent energies, dipoles against finite-field derivatives, and analytical forces against displaced energies. Include the convention in caches and saved results.

## Reproduction

Follow the [example build instructions](README.md#reproduce-from-the-saved-calculations). The saved grids let the project reproduce the position tables without an electronic structure package. Use Python 3 with NumPy and optionally gnuplot with pngcairo for the figure.

```powershell
cmake --build obj/co2-build --config Release --target hartreefock_co2
$exe = './obj/co2-build/examples/co2/Release/hartreefock_co2.exe'
python -B examples/co2/audit_results.py $exe obj/audit-results
python -B examples/co2/audit_plot.py obj/audit-results obj/audit-results
```

To recompute the 55 spherical MP2 energies with the project, the next command uses the archived geometries and checks energies only after each solve. Each worker needs several GB of memory. For one point, arguments after the filename are radius in bohr and the bend, symmetric and antisymmetric displacements in mass-weighted atomic units.

```powershell
python -B examples/co2/native_audit.py $exe examples/co2/audit obj/native-bend --jobs 3
& $exe spherical-point HartreeFock/aug-cc-pvtz.1.nw obj/linear.csv '2.203098637844855' 0 0 0
```

To regenerate the independent controls, use a Linux or WSL environment with PySCF 2.15.1, SciPy and NumPy from the repository root. Both scripts load the bundled NWChem basis files directly. Reduce the number of workers if memory is limited.

```sh
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=2
python -B examples/co2/basis_audit.py obj/bend-audit d_cart_check t_cart_check d_cart_fc d_pure d_pure_fc t_pure t_cart_fc t_pure_fc d_cv_pure t_cv_pure --jobs 2
python -B examples/co2/shell_audit.py obj/bend-audit/shells.csv --jobs 2
```

Then rerun the native control on the same grids and pass that directory to the analysis.

```powershell
python -B examples/co2/native_audit.py $exe obj/bend-audit obj/bend-audit --jobs 3
python -B examples/co2/audit_results.py $exe obj/audit-results --source obj/bend-audit
```

The raw files live in [audit](audit). In the tables, `d` and `t` denote double- and triple-zeta, `cv` denotes core–valence basis sets, `fc` freezes the three 1s orbitals, `pure` denotes spherical functions, and `cc` adds the energy correction. The MP2 pair columns `vv, oo, cc, oc, ov, cv` in [shells.csv](audit/shells.csv) denote valence–valence, oxygen core–core, carbon core–core, mixed core–core, oxygen core–valence and carbon core–valence contributions in hartree.
