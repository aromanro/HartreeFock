# Predicting the gas-phase CO₂ infrared spectrum

**[Absolute comparison of the bend in nitrogen](bend-cell.md)** tests the P and R shoulders and the central Q feature against three measured transmissions from 580 to 770 cm⁻¹. It includes a new calculation of the nitrogen collision partner, a check with each branch removed and a comparison with and without line mixing.

**[Rotationally dependent self broadening and line mixing](collisions.md)** compares three line shapes in the 30.28 mm gas cell, breaks down the bend into P, Q, R and hot-band contributions, and documents progress and parallel execution.

**[Spherical MP2/aug-cc-pVTZ with the CCSD(T)/aug-cc-pVDZ correction](spherical.md)** gives the electronic calculation, Windows preset instructions and reproducible calculations. Both combination bands are now within 4 cm⁻¹ of their observed positions. The earlier studies below explain how we got there.

**Why the combination bands moved** — [Spherical versus Cartesian functions and the role of core electrons](basis-audit.md) checks the source of the triple-zeta bend error using independent electronic calculations, a spherical MP2 diagnostic in the project and the same vibrational solver. The original spectra below use Cartesian shells.

**CCSD(T) with aug-cc-pVDZ** — [Changing the correction basis and checking the optical path](dz-correction.md) isolates the change in the energy and dipole corrections on full MP2/aug-cc-pVTZ. It also examines the unusually strong absorption in the original comparison.

**Full aug-cc-pVTZ** — [Anharmonic force constants, dipoles and a recentered CCSD(T) correction](full-zeta.md) compares the new calculation with the hybrid, separately testing the effect of replacing the higher derivatives and moving the correction grid.

**Geometry and force constants** — [The aug-cc-pVTZ comparison](triple-zeta.md) recomputes the MP2 equilibrium and harmonic curvatures, isolates the changes in the combination bands and repeats the absolute gas-cell and NIST/EPA bend comparisons.

**Gas-cell comparison** — [Absolute transmission, pressure broadening and saturation](cell.md) compares the same calculations with an independent FTIR measurement of pure CO₂ at 296.75 K and 1.02 bar. It documents the evidence for a 30.28 mm gas path and examines how the bending force constant affects the combination bands.

**Follow-up** — [Larger CCSD(T) correction bases](basis-study.md) compares the original 6-31G\* correction with 6-31+G\* and a separate 6-311G\* band-position check. All three corrections use the same MP2/aug-cc-pVDZ base.

**The larger MP2 calculation reproduces the strong asymmetric stretch much better.** Its origin is 1.19 cm⁻¹ high and the two main rotational peaks now sit near the measured band. The low-frequency wing is still too narrow. The bend remains 8.34 cm⁻¹ low, and the two weak combination bands move farther from their measured positions.

The calculation uses the project's electronic structure, dipole, vibrational and rotational solvers. It takes no observed band centers, borrowed harmonic frequencies, empirical line lists or fitted spectral parameters. The original MP2/6-31+G\* result is a historical comparison. Both new models are reported in full. No bands are swapped between models.

![Measured CO₂ with the previous four-band calculation and the new thermal MP2 result, enlarged by region](mp2.png)

The green points are measured samples. The dashed curve reproduces the old calculation with the original electronic model, a single isotope and a rigid rotor. The orange curve uses MP2/aug-cc-pVDZ, thermal VCI transitions, four isotopologues and vibration-dependent rotation. Each region has its own normalization to make the weaker bands visible. The following view keeps the strengths of all regions on the same scale within each trace.

![All 880 samples with a single normalization per spectrum, including the composite calculation](overview.png)

## How close are the calculated band origins?

These are vibrational energies for ¹²C¹⁶O₂ in cm⁻¹. A rotational branch maximum can lie well away from its band origin. The experimental fundamentals and the IR-inactive Raman pair are [NIST gas-phase assignments](https://webbook.nist.gov/cgi/cbook.cgi?ID=B4000020&Mask=800). The two weak combination centers are approximate values from a separate gas-phase control at 195 K. [Figure 4a and accompanying text](https://pmc.ncbi.nlm.nih.gov/articles/PMC7610226/)

| Transition | Measured | Original MP2 | Larger MP2 | With CCSD(T) correction |
|---|---:|---:|---:|---:|
| Bend ν₂ | 667.38 | 641.76 | 659.04 | 661.24 |
| Asymmetric stretch ν₃ | 2349.16 | 2381.54 | 2350.35 | 2302.97 |
| Mean absolute error of the two fundamentals | | **29.00** | **4.76** | **26.16** |
| Lower combination | ≈3612 | 3609.88 | 3598.33 | 3552.84 |
| Upper combination | ≈3714 | 3708.94 | 3682.48 | 3635.87 |
| Lower Raman level | 1285.40 | 1245.73 | 1260.96 | 1267.74 |
| Upper Raman level | 1388.15 | 1346.68 | 1355.03 | 1360.66 |

The two Raman levels mix the symmetric stretch and the bending overtone. The weak IR bands involve these same motions together with the asymmetric stretch. The old calculation placed both Raman levels about 40 cm⁻¹ too low and the asymmetric stretch about 32 cm⁻¹ too high. The errors partly canceled in the combination bands. The larger MP2 basis removes most of the stretch error but leaves the Raman levels 24 and 33 cm⁻¹ too low. This helps explain why the combination pair looks worse.

The extra correlation correction moves the stretch down by **47.37 cm⁻¹** and improves both fundamental intensities. Its harmonic stretch of 2350.75 cm⁻¹ happens to be near the measured fundamental. The calculated anharmonic effect takes that prediction down to 2302.97 cm⁻¹. All reported models include the anharmonic calculation.

![Measured CO₂ compared with the original calculation and the composite CCSD(T) correction](composite.png)

## Which changes made the difference?

The table reports RMS differences as percentages of the peak, using all measured samples in each region. Lower values are better. The rigid and thermal rows at the same electronic level separate the effect of the new line model from the change in electronic structure. [All scores](scores.csv)

| Electronic calculation | Contour | Bend | Stretch | Combination pair | Full spectrum |
|---|---|---:|---:|---:|---:|
| Original MP2/6-31+G\* | Rigid | 31.01 | 37.18 | 23.57 | 9.95 |
| Original MP2/6-31+G\* | Thermal | 30.57 | 35.15 | 25.19 | 9.43 |
| MP2/aug-cc-pVDZ | Rigid | 28.39 | 15.85 | 32.94 | 4.63 |
| MP2/aug-cc-pVDZ | Thermal | 28.06 | 13.57 | 31.84 | 4.10 |
| Composite | Rigid | 28.77 | 38.26 | 40.92 | 10.21 |
| Composite | Thermal | 28.22 | 37.75 | 39.07 | 10.07 |

Most of the improvement comes from changing the electronic basis. At the larger MP2 level, the thermal treatment further reduces the stretch error from 15.85% to 13.57%. For the main isotope, 91.86% of the retained vibrational population is in the ground state at 296 K. Transitions starting in excited vibrational levels account for 11.7% of the integrated area with origins in 560–740 cm⁻¹, 8.1% in 2240–2480 cm⁻¹ and 8.5% in 3500–3850 cm⁻¹.

### Independent intensity check

The cold band strengths are in km/mol. The bend sums both degenerate components. The reference strengths come from a separate [NIST CCCBDB compilation](https://cccbdb.nist.gov/exp2x.asp?casno=124389&charge=0). They were never used to rescale the predictions.

| Band | Reference | Original MP2 | Larger MP2 | With CCSD(T) correction |
|---|---:|---:|---:|---:|
| Bend | 54.2 | 49.47 | 41.54 | 49.90 |
| Asymmetric stretch | 665.0 | 552.12 | 557.86 | 620.90 |

The larger MP2 model underestimates the two areas by 23.4% and 16.1%. With the correction these shortfalls fall to 7.9% and 6.6%. The agreement of the larger MP2 stretch frequency alone therefore overstates the accuracy of the entire molecular model.

### Numerical checks and remaining uncertainty

- Going from seven to eight VCI quanta changes the new fundamental origins by less than 0.009 cm⁻¹ and the two combination origins by less than 0.15 cm⁻¹. The omitted thermal population within the eight-quanta basis is below 0.0014% for all four species in both new models.
- Repeating the two new predictions with just the 1.5-step fields, before extrapolation, changes the fundamentals by less than 0.014 cm⁻¹ and the combinations by less than 0.016 cm⁻¹. These tests check numerical convergence within a local quartic model. They do not bound electronic-structure error or higher derivatives.
- The large change on adding the small-basis CCSD(T) correction makes its basis dependence a priority for further study. A larger, consistent basis for both correlation methods and an independent gas spectrum with known pressure, temperature and column would test two different sources of error. The current trace cannot establish how much of the remaining envelope difference comes from the measurement conditions.

The numerical tables are available for the [original calculation](old-bands.csv), [larger MP2 calculation](mp2-bands.csv) and [composite calculation](composite-bands.csv), with [MP2 rotor constants](mp2-rotors.csv) and [composite rotor constants](composite-rotors.csv). Extra digits support reproducibility checks.

## What the simulation computes

1. [CO2Field.h](../../HartreeFock/CO2Field.h) solves for the MP2 equilibrium C–O distance along the symmetric stretch. It uses the repository's RHF reference, MP2 total energies and relaxed MP2 dipoles. This original calculation uses Cartesian basis functions with six components per d shell. It has 75 atomic orbitals in aug-cc-pVDZ. The spherical calculation has 69.
2. Cylindrical symmetry reduces each electronic grid to 14 geometries. Displacements of 3 and 1.5 in mass-weighted atomic units give a quartic potential and cubic dipole surface by finite differences and Richardson extrapolation. The energy is even in the bending radius and the asymmetric stretch. The two components of the bend remain exactly degenerate.
3. For the composite model the calculation adds **[CCSD(T) − MP2] / 6-31G\*** to **MP2 / aug-cc-pVDZ**. It applies the difference to both the potential and the dipole before solving the vibrational problem. The correction grid is centered at 1.18 Å. The code translates the two potentials into common coordinates, minimizes their sum, and recenters both the energy and dipole polynomials there. The two grids use 28 paired energies and 40 signed field probes. Reusing shared points reduces this to 23 distinct zero-field and 36 finite-field calculations. Each probe uses the same RHF determinant for the two correlation methods. The field derivative is a two-point difference at ±0.0005 atomic units. Only the nuclear displacement step is extrapolated. The small-basis correction assumes that the correlation difference transfers between bases. It is not a full large-basis CCSD(T) calculation.
4. [main.cpp](main.cpp) diagonalizes the four-mode vibrational configuration interaction (VCI) Hamiltonian at eight total quanta, giving 495 basis functions. Cold positions and strengths use the vibrational ground state. The assignment uses wavefunction projections, including the radial bend overtone in the two Fermi pairs. The thermal calculation admits populated levels through three assigned quanta and final levels through six. It includes stimulated emission.
5. The program recomputes modes, couplings and dipole tensors for ¹⁶O¹²C¹⁶O, ¹⁶O¹³C¹⁶O, ¹⁶O¹²C¹⁸O and ¹⁶O¹²C¹⁷O on the same electronic surfaces. Masses and representative abundances come from NIST's [carbon](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=C&ascii=html&isotype=some) and [oxygen](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=O&ascii=html&isotype=some) tables. The four weights are renormalized after accounting for both end positions of a single heavy oxygen.
6. The [rotation and measurement models](../../VIBRATIONS.md#carbon-dioxide-rovibrational-ir) resolve allowed P, Q and R branches, nuclear exchange, vibration-dependent rotational constants, centrifugal distortion and leading bending angular momentum doubling. Each vibrational transition retains its VCI area. The code checks the total after dropping components below 10⁻¹⁰ km/mol per isotopologue, requiring a relative loss below 10⁻⁶. The model omits higher-order rotation–vibration coupling and the dependence of transition dipoles on rotational excitation.

## Measurement and scoring

The [NIST/EPA CO₂ trace](https://webbook.nist.gov/cgi/cbook.cgi?ID=C124389&Index=0&Type=IR-SPEC) comes from Sadtler Research Labs under US EPA contract, NIST Standard Reference Data Program collection © 2018. It has 880 absorbance samples at 4 cm⁻¹ intervals. NIST standardized the library to 8 cm⁻¹ resolution. The archive lacks dependable analytical conditions and molar absorbance. [NIST SRD 35](https://www.nist.gov/srd/nist-standard-reference-database-35)

All curves use **296 K**, mass-dependent Doppler widths and a **Gaussian with 8 cm⁻¹ FWHM** to approximate the instrument. The temperature and Gaussian shape are assumptions. We use the optically thin limit and omit pressure broadening because the gas column, pressure and collision parameters are unknown. No sample-specific parameters were inferred from the trace. The measurement API also supports a known gas column, pressure and Lorentz half-width, in which case it convolves transmission before taking the negative base-10 logarithm.

For each window, divide each curve by its own highest sampled value. The score is 100 times the root mean square of the pointwise differences on the original grid. The full-range score uses a single peak per curve over 450–3966 cm⁻¹. It preserves relative heights across bands but gives considerable weight to nearly empty regions. No shifts, baseline subtraction, amplitude optimization or interpolation are applied. The comparison program computes the spectra and verifies model consistency before opening the JCAMP file.

## Reproduce from the saved calculations

Use a Visual Studio x64 developer environment with MFC, CMake, Eigen, Python 3 and gnuplot with pngcairo. From the repository root in PowerShell, adjust the Eigen path for your machine.

```powershell
cmake -S . -B obj/co2-build -A x64 -DEIGEN3_INCLUDE_DIR=C:/LIBs/eigen
cmake --build obj/co2-build --config Release --target hartreefock_co2
$exe = './obj/co2-build/examples/co2/Release/hartreefock_co2.exe'
Invoke-WebRequest -Uri 'https://webbook.nist.gov/cgi/cbook.cgi?Index=0&JCAMP=C124389&Type=IR' -OutFile obj/co2-nist.jdx
python -B examples/co2/compare.py $exe obj/co2-nist.jdx obj/co2-output
```

[compare.py](compare.py) runs the executable using the saved `.field` files. [predictions.csv](predictions.csv) contains only calculated intensity densities in (km/mol)/(cm⁻¹). Columns beginning with `old`, `mp2` and `composite` identify the three electronic models above. The `diffuse` columns use the 6-31+G\* correction from the [basis study](basis-study.md). The `rigid` columns reproduce the original contour treatment of four cold bands with one isotope and the equilibrium rotor. The `thermal` columns include hot bands, four isotopologues and state-dependent rotation. [scores.csv](scores.csv) records all eight comparisons. Each complete model also writes band assignments, rotational parameters, thermal vibrational transitions and a sampled spectrum under its own prefix.

## Recompute from electronic energies

These commands need no spectrum or network access. The last argument of each electronic run is the number of geometries or probes evaluated concurrently. The default is one. Increase it up to 14 if memory permits. The large-basis grids and coupled-cluster runs can take substantial time. The `dipole` command augments the energy correction file in place.

```powershell
& $exe mp2 'HartreeFock/aug-cc-pvdz.1.nw' obj/avdz.field 4
& $exe delta 'HartreeFock/6-31g_st_.1.nw' obj/cc.field 4
& $exe dipole 'HartreeFock/6-31g_st_.1.nw' obj/cc.field 4
& $exe spectrum obj/avdz.field obj/mp2
& $exe spectrum obj/avdz.field obj/composite obj/cc.field
& $exe mp2 'HartreeFock/6-31+g_st_.1.nw' obj/original.field 4
& $exe spectrum obj/original.field obj/old
```

The optional arguments after the correction file or `-` are temperature in K and instrumental FWHM in cm⁻¹. Three further arguments together specify pressure in atm, Lorentz HWHM in cm⁻¹ per atm and column in mol/cm². A positive column changes the output to decadic absorbance and can be much slower because the quadrature resolves individual lines. The example uses fixed VCI cutoffs and rejects excessive omitted thermal population. For a single-method, single-isotope calculation in the desktop app see [the CO₂ dialog instructions](../../VIBRATIONS.md#carbon-dioxide-rovibrational-ir).

Trailing `--grid path` reads one nonnegative wavenumber per line, optionally headed `cm_inv`, and preserves sample order. With a positive column, `--thin` adds a linearized absorbance column for comparison. For a nonzero Gaussian FWHM and column, `--mesh-step value` caps the quadrature panel size in cm⁻¹. The [gas-cell example](cell.md) uses zero Gaussian width and applies the instrument's triangular apodization to the transmission separately.
