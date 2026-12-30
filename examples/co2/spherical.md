# Spherical CO₂ spectra from the project solvers

**The two combination bands are now 1.26 cm⁻¹ high and 3.55 cm⁻¹ low.** With Cartesian shells both were over 32 cm⁻¹ high. The asymmetric stretch has moved from 10.47 cm⁻¹ high to 5.32 cm⁻¹ low. The upper combination band is now stronger than its lower partner. The new spectrum still underestimates their combined absorption.

![Measured CO₂ spectra and native calculations with both angular conventions](spherical/comparison.png)

The [follow-up collision study](collisions.md) keeps this electronic model and adds rotationally dependent widths and line mixing. The settings below reproduce the uniform-width reference.

## In the desktop app

1. Open **Computation → Structure and spectroscopy** and click **CO2 preset**. This fills the form with the spherical calculation and the gas cell. The status shows whether the precomputed fields are available.
2. With the bundled fields selected, press **Calculate** to solve the vibrational problem and plot absorption. To inspect the two combination bands, enter `3500, 3850` in **Range** and press **Replot**. Try `2240, 2480` for the asymmetric stretch or `560, 740` for the bend.
3. **IR options** changes pressure, temperature, absorber fraction, path, pressure width, instrument and signal. **Replot** reuses the electronic fields. The [gas-cell controls](../../VIBRATIONS.md#gas-cell-spectra) also work on other molecules with an appropriate broadening coefficient.
4. To recompute the preset from scratch, clear **Use saved fields** and leave both basis selectors unchanged. That keeps spherical MP2/aug-cc-pVTZ and the aug-cc-pVDZ correction without extra diffuse layers. Changing the MP2 basis or angular convention restores the **Auto diffuse** setting for the MP2 basis. To reproduce the Cartesian control, turn **Auto diffuse** off and choose **Cartesian**. Check the title bar before pressing **Calculate**. The electronic grid uses independent SCF solves, a fixed finite-difference protocol and all four modes. Each correction worker can use several GB of RAM. To compare with MP2 alone, clear the correction or omit its saved file.

The saved fields are [MP2](spherical/mp2.field) and [CCSD(T) minus MP2](spherical/delta.field). The previous Cartesian files are [MP2](mp2-avtz-full.field) and [its correction](ccsd-t-minus-mp2-avdz.field). An archived field fixes its own electronic model. The `spectrum`, `origins`, `diagnose` and `bend` commands read that convention from the field headers. Pair each MP2 field with a correction in the same convention. To change the electronic basis, choose another archive or recompute the fields.

## Positions and strengths

The spherical run started from linear O–C–O with two 1.16 Å bonds. All 22 electrons were correlated. The program optimized the geometry, computed every harmonic, cubic and quartic force constant and the dipole through third order, and recomputed the correction at the new minimum. The energy and dipole at each geometry use

```text
MP2/aug-cc-pVTZ + [CCSD(T) − MP2]/aug-cc-pVDZ.
```

All electronic energies, dipoles, dispersion coefficients and spectra in this comparison come from the project. The new run uses neither the external calculations from the [earlier audit](basis-audit.md) nor the experimental spectrum as input. The Cartesian control reuses the project's [previously calculated grids](dz-correction.md) and reruns the spectra at the same width as the spherical prediction. No frequency shifts, intensity scales, line lists, experimental widths or baseline corrections enter the absolute predictions.

The table gives cold ¹²C¹⁶O₂ band origins in cm⁻¹ at a vibrational configuration interaction (VCI) cutoff of eight total quanta. Reference energies come from [NIST gas fundamentals](https://webbook.nist.gov/cgi/cbook.cgi?ID=B4000020&Mask=800) and [Table 1, upper levels in rows 15b and 20a](https://www.mdpi.com/1420-3049/29/21/5103). These are energy differences. A maximum in the warm rotational contour can occur at a different wavenumber.

| Band | Reference | Cartesian + Δ | Spherical MP2 | Spherical + Δ | Final error |
|---|---:|---:|---:|---:|---:|
| Bend | 667.38 | 695.70 | 666.59 | 669.45 | +2.07 |
| Asymmetric stretch | 2349.16 | 2359.63 | 2385.63 | 2343.84 | −5.32 |
| Lower combination | 3612.84 | 3645.25 | 3652.65 | 3614.10 | +1.26 |
| Upper combination | 3714.78 | 3747.88 | 3750.18 | 3711.23 | −3.55 |

The lower and upper partners mix the symmetric stretch and bending overtone, each combined with the asymmetric stretch. Their midpoint is now 1.15 cm⁻¹ low. Their splitting, 97.13 cm⁻¹ versus 101.94 observed, is less accurate than the Cartesian 102.64. The cold intensities change from 10.00 and 7.52 to 7.15 and 9.87 km/mol. The shift in intensity toward the upper partner is visible in the measured spectrum.

The main bend improvement starts in the electronic potential. At MP2, the harmonic bend drops from 713.50 to 667.89 cm⁻¹ when the extra Cartesian trace functions are removed. A pure d shell has five components and omits the s-like radial polynomial x²+y²+z². A pure f shell has seven components and omits three p-like traces. The [earlier controlled tests](basis-audit.md) identified oxygen d shells interacting with oxygen core correlation as the dominant source here. The corrected spherical harmonic bend is 671.40 cm⁻¹. Anharmonic mixing lowers that to 669.45. Plain spherical MP2 happens to be closer for this one bend. The Δ correction improves the other three bands substantially. This single composite result does not establish convergence of core correlation or of the basis set.

## Asymmetric stretch strength

The [historical comparisons](cartesian-mp2.md) and the [later thermal comparison](dz-correction.md#checking-strengths-independently-of-the-gas-path) use different references. Both concern the fundamental near 2349 cm⁻¹. Neither value sets the intensity scale of our spectra.

| Comparison | Reference | Spherical MP2 + correction | Difference from reference |
|---|---:|---:|---:|
| Fundamental intensity (km/mol), using our cold ¹²C¹⁶O₂ result | 665.0 | 622.03 | −6.46% |
| ¹²C¹⁶O₂ ground-band sum at 296 K, including natural abundance (10⁻¹⁸ cm/molecule) | 92.0 | 93.81 | +1.97% |

The first row uses the [NIST CCCBDB tabulation](https://cccbdb.nist.gov/exp2x.asp?casno=124389&charge=0), which cites [Davies and Orville-Thomas (1969)](https://doi.org/10.1016/0022-2860(69)80052-9). The entry supplies no temperature, integration window or intensity uncertainty. The second row compares directly with the **calculated** sum of 129 lines in the 00011–00001 band in [Zak et al., Table 1](https://arxiv.org/pdf/1601.05334#page=24). It excludes hot bands starting in excited vibrational states.

At 296 K our [cold strength](spherical/origins.csv) of 622.0285 km/mol becomes 574.0072 km/mol before isotope weighting. The ratio 0.922799 includes the ground-state population and stimulated emission. For this comparison we use [Zak et al.'s ¹²C¹⁶O₂ fraction](https://arxiv.org/pdf/1601.05334#page=35) of 0.98420. Multiplying 574.0072 by 0.98420 and by 10⁵ cm/km, then dividing by Avogadro's constant, gives 9.381 × 10⁻¹⁷ cm/molecule. The gas-cell calculation keeps its usual four-isotope mixture.

Converting Zak's sum back with the same thermal factor gives an **estimated cold strength of 610 km/mol**, about **8.3% below** the CCCBDB value. This estimate uses our thermal populations. The published tabulation lacks the detail needed to attribute the remaining difference to a particular cause. The sign of our apparent error therefore depends on which reference we use.

To reproduce the 296 K check after [building the example](README.md#reproduce-from-the-saved-calculations), run the following from the repository root. Read the `626` transition from lower level 0 at 2343.8382 cm⁻¹ in `obj/stretch-transitions.csv`. The corresponding cold value is in `obj/stretch-bands.csv` under `626,8,asym`. The 8 cm⁻¹ plotting width has no effect on either intensity.

```powershell
& $exe spectrum examples/co2/spherical/mp2.field obj/stretch examples/co2/spherical/delta.field 296 8 --spherical
```

## Absolute absorption

[Dammann et al. (2024), condition 1](https://backend.orbit.dtu.dk/ws/portalfiles/portal/383911439/1-s2.0-S0022407324002280-main.pdf#page=4) measured nominally pure CO₂ at 296.75 K and 1.02 bar. Their paper prints 30.28 cm. [Westlye et al. (2022)](https://backend.orbit.dtu.dk/ws/portalfiles/portal/269336342/1_s2.0_S0022407322000267_main_1_.pdf#page=3) describe a 30.28 mm absorption path in the DTU cell. The short path is an assumption supported by the [instrument drawing and earlier documentation](cell.md). Both lengths are evaluated independently. The gas column is calculated from the specified pressure, temperature, composition and path.

The program sums Voigt lines for four isotopologues, with thermal VCI populations, rotational structure, Doppler broadening and a common calculated CO₂ self half-width of 0.05615463 cm⁻¹/atm. The [spherical TDHF/aug-cc-pVTZ calculation](spherical/dispersion.csv) gives C₆ = 142.53282 atomic units at the MP2 minimum. Imaginary-frequency integration and a sum over 1,397 singlet excitations agree within 5 × 10⁻¹² atomic units. The [capture model](cell.py) estimates loss of phase on a collision. It omits line mixing, pressure shifts and the dependence of widths on rotational state. The calculation applies Beer–Lambert saturation on a 0.01 cm⁻¹ mesh before the 1 cm⁻¹ sinc² instrument response.

RMS errors are percentage points of incident light. The first three predictions assume 30.28 mm. The final column uses the printed 30.28 cm.

| Region (cm⁻¹) | Cartesian + Δ | Spherical MP2 | Spherical + Δ | Spherical + Δ, long path |
|---|---:|---:|---:|---:|
| Stretch, 2240–2480 | 21.11 | 46.35 | 11.07 | 26.96 |
| Combinations, 3500–3850 | 29.99 | 31.51 | 10.91 | 31.29 |
| Weak bands, 4600–5400 | 1.40 | 1.64 | 0.79 | 7.05 |
| All 19,498 samples, 1900–6600 | 9.50 | 13.57 | 3.93 | 11.31 |

At the assumed short path the equivalent width, the integral of 1 − transmission, is 117.39 cm⁻¹ for the stretch against 120.22 measured. For the combinations it is 69.80 cm⁻¹ against 83.62 measured, a 16.5% shortfall. Agreement of positions is better than agreement of the saturated contours.

The gas cell does not cover the bend. The top panel uses the [NIST/EPA gas spectrum](https://webbook.nist.gov/cgi/cbook.cgi?ID=C124389&Index=0&Type=IR-SPEC) as a separate shape check. Its temperature and column are unknown. Only this panel uses independent peak normalization, with a 296 K calculation and 8 cm⁻¹ Gaussian instrument response. Both peaks now fall at the same sampled wavenumber. The predicted wings remain too weak. RMS error falls from 28.52% to 21.79% of peak.

## Checks and reproducibility

* [MP2 bond search](spherical/optimization.csv) converged to 1.16582955 Å. Relaxing the combined polynomial gives 1.16322487 Å. The [34 MP2 points](spherical/mp2-points.csv) cover three nested grids and two additional bend displacements. The [eight finite-field energies](spherical/field-check.csv) check both relaxed MP2 dipole components at a mixed bend and stretch, with discrepancies below 2 × 10⁻⁹ atomic units.
* The [59 correction energies](spherical/delta-probes.csv) include 23 zero-field values and 36 signed field values at ±0.0005 atomic units. The main spherical MP2 and correction grids both use nuclear steps 3 and 6 in mass-weighted atomic units. The earlier Cartesian Δ used 1.5 and 3. The wider steps were selected from the [derivative noise checks](basis-audit.md). Independent polynomial reconstruction verifies both archived fields.
* [VCI energies and intensities](spherical/origins.csv) include a cutoff-12 check. Increasing the cutoff from 8 to 12 moves the four bright origins by at most 0.094 cm⁻¹. Halving the MP2 grid steps moves them by less than 0.024 cm⁻¹. Using the finer correction grid alone changes them by less than 0.004 cm⁻¹.
* The desktop property job's calculated absorbed fraction agrees with an independent convolution and detector sampling of the same line model within 3 × 10⁻¹⁰. Halving the transmission mesh from 0.02 to 0.01 cm⁻¹ changes detector transmission by less than 2 × 10⁻⁷. The tests measure numerical consistency.
* Other outputs include [harmonic data](spherical/harmonic.csv), [absolute transmissions](spherical/transmission.csv), [scores and areas](spherical/scores.csv), [bend shapes](spherical/bend.csv) and [bend scores](spherical/bend-scores.csv). Experimental files remain separate.

Follow the [build instructions](README.md#reproduce-from-the-saved-calculations) and [data download instructions](triple-zeta.md#numerical-checks-and-reproduction). From the repository root in PowerShell, with NumPy and gnuplot installed, regenerate the comparisons from the archived fields.

```powershell
cmake --build obj/co2-build --config Release --target hartreefock_co2 hartreefock_boundary_tests
ctest --test-dir obj/co2-build -C Release --output-on-failure
$exe = './obj/co2-build/examples/co2/Release/hartreefock_co2.exe'
python -B examples/co2/spherical_comparison.py $exe obj/jqsrt-co2.zip obj/co2-nist.jdx obj/spherical-compare --jobs 3
```

For a fresh calculation use an empty folder. The worker counts below are examples. Reduce them to one for lower peak memory. The example uses its own 6 GiB CC workspace estimate per worker. The CO₂ CLI retains its Cartesian default even for a basis file marked `SPHERICAL`. Pass `--spherical` for every electronic step, including the geometry search. The probe runner supplies `--spherical --probe-step 3` for both generation and assembly.

```powershell
$d = 'obj/spherical-new'
New-Item -ItemType Directory -Path $d
$tz = 'HartreeFock/aug-cc-pvtz.1.nw'
& $exe optimize $tz "$d/optimization.csv" 3 --spherical
$geometry = "$d/optimization.csv.minimum"
& $exe full $tz $geometry "$d/mp2" 3 --spherical
& $exe check-field $tz $geometry "$d/field-check.csv" 2 --spherical
& $exe dispersion $tz $geometry "$d/dispersion.csv" --spherical
python -B examples/co2/spherical_grid.py $exe $geometry $d --jobs 2
python -B examples/co2/spherical_comparison.py $exe obj/jqsrt-co2.zip obj/co2-nist.jdx obj/spherical-compare --fields $d
```

The [probe runner](spherical_grid.py) supports `--resume` with the same inputs and executable. Alternatively run `& $exe correction HartreeFock/aug-cc-pvdz.1.nw $geometry "$d/delta" 2 --spherical --probe-step 3` for the same 59 energies within one process.
