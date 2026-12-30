# CO₂ with an aug-cc-pVTZ geometry and harmonic force constants

The [basis audit](basis-audit.md) now separates the effects of Cartesian shells and inner-shell correlation on the bending curvature.

**The larger basis overshoots.** The bend goes from 8.34 cm⁻¹ below the gas-phase reference to 40.70 cm⁻¹ above it. The asymmetric stretch loses its earlier agreement. Both combination bands shift up by more than 120 cm⁻¹. The nearly correct spacing of the new pair hides a large error in its center.

I changed only the MP2 equilibrium geometry and harmonic force constants. The calculations retain the [previous aug-cc-pVDZ field](mp2-avdz.field) for the cubic and quartic derivatives and the dipole surface. Here **DZ** means the original calculation and **TZ** means this hybrid. The two Δ calculations apply the same [6-31+G* CCSD(T) minus MP2 correction](ccsd-t-minus-mp2-631plus.field) to their respective bases and relax the combined potential. No observed band positions, line lists, frequency scaling, fitted widths or intensity adjustments enter the predictions.

## What changed in the spectrum

These are eight-quanta vibrational configuration interaction (VCI) band origins for ¹²C¹⁶O₂ in cm⁻¹. The references come from [NIST gas fundamentals and Raman levels](https://webbook.nist.gov/cgi/cbook.cgi?ID=B4000020&Mask=800) and [Table 1, upper levels in rows 15b and 20a](https://www.mdpi.com/1420-3049/29/21/5103). The band origins are independent of rotational structure and the gas-cell line profile.

| Transition | Reference | MP2 DZ | MP2 TZ | DZ + Δ | TZ + Δ |
|---|---:|---:|---:|---:|---:|
| Bend | 667.38 | 659.04 | 708.08 | 660.56 | 710.05 |
| Asymmetric stretch | 2349.16 | 2350.35 | 2409.83 | 2306.34 | 2372.16 |
| Lower combination | 3612.84 | 3598.33 | 3723.53 | 3556.51 | 3689.94 |
| Upper combination | 3714.78 | 3682.48 | 3822.94 | 3640.40 | 3788.49 |
| Lower Raman level | 1285.40 | 1260.96 | 1322.23 | 1267.84 | 1331.27 |
| Upper Raman level | 1388.15 | 1355.03 | 1436.88 | 1361.37 | 1442.81 |

The MP2 combination separation improves from 84.15 to **99.41 cm⁻¹**, close to the reference 101.94 cm⁻¹. The midpoint changes from 23.41 cm⁻¹ low to **109.42 cm⁻¹ high**. In the new calculation the lower band at 3723.53 nearly overlaps the measured *upper* band at 3714.78. Counting that overlap as a successful prediction would misidentify the transition.

The Δ correction brings the TZ stretch error down from +60.67 to +23.00 cm⁻¹. The corrected combination origins remain 77.10 and 73.71 cm⁻¹ high. This comparison has additional uncertainty. The saved Δ polynomial is centered at 1.18 Å and its widest symmetric displacements cover about ±0.013 Å. The new corrected equilibrium of 1.16082 Å requires extrapolation. The uncorrected MP2 result does not depend on this polynomial.

## Why the bend and combination bands moved

The new minimum is **1.163928 Å** per bond, down from 1.176267 Å. The table gives second derivatives in mass-weighted atomic units and harmonic frequencies in cm⁻¹. The two perpendicular bends have the same curvature by symmetry. The rounded spectroscopic harmonic estimates are [from NIST CCCBDB](https://cccbdb.nist.gov/exp2x.asp?casno=124389&charge=0).

| Mode | DZ curvature | TZ curvature | DZ harmonic | TZ harmonic | Spectroscopic harmonic |
|---|---:|---:|---:|---:|---:|
| Bend, each component | 9.175270 × 10⁻⁶ | 1.056877 × 10⁻⁵ | 664.80 | 713.50 | ≈672 |
| Symmetric stretch | 3.559744 × 10⁻⁵ | 3.796962 × 10⁻⁵ | 1309.46 | 1352.39 | ≈1351 |
| Asymmetric stretch | 1.183538 × 10⁻⁴ | 1.238154 × 10⁻⁴ | 2387.68 | 2442.15 | ≈2396 |

The bending curvature increases by **15.2%**. Shortening the bond at fixed angular stiffness would increase the harmonic bend by only about 7 cm⁻¹, because the frequency then varies as 1/R. The actual increase is 48.70 cm⁻¹. The effective angular stiffness, proportional to curvature times R² for fixed masses, rises by about 12.8%. The anharmonic change is similar in both calculations, −5.77 and −5.43 cm⁻¹. Most of the new error is already present in the quadratic potential. The comparison alone cannot establish how much comes from the MP2 approximation, the Cartesian basis or the transfer of higher derivatives.

The bending overtone and symmetric stretch mix through Fermi resonance. The mixed pair also occurs with one quantum of asymmetric stretch. To separate the effects, I calculated all 16 combinations of old and new geometry and curvatures, then averaged each input's incremental shift over all 24 orders of replacement. The entries below add to the total shift, up to rounding. These intermediate calculations are diagnostics only.

| MP2 shift in cm⁻¹ | Explicit geometry | Bend curvature | Symmetric curvature | Asymmetric curvature | Total |
|---|---:|---:|---:|---:|---:|
| Bend | +0.02 | +49.00 | −0.15 | +0.17 | +49.04 |
| Asymmetric stretch | +0.03 | +0.94 | +2.59 | +55.92 | +59.48 |
| Lower combination | +0.07 | +36.11 | +32.18 | +56.85 | +125.20 |
| Upper combination | +0.08 | +65.61 | +17.51 | +57.25 | +140.46 |

The geometry column isolates the explicit dependence of the vibrational calculation on R with mass-weighted curvatures held fixed. The effect of evaluating the electronic curvature at the new minimum is already in the curvature columns.

## What the measured traces show

The [Dammann et al. gas cell, condition 1](https://doi.org/10.1016/j.jqsrt.2024.109121) contained nominally pure CO₂ at 296.75 K and 1.02 bar. These results use the 30.28 mm path from the instrument design. The [absolute transmission model](cell.md) documents the conflicting units in the paper. It includes four isotopologues, thermal transitions, Doppler broadening and the existing calculated self width of 0.0560182 cm⁻¹/atm. The model exponentiates the summed optical depth before applying the 1 cm⁻¹ instrument response. This includes saturation. Its single collision width and untruncated Voigt wings remain approximations.

![Absolute absorption of the measured gas column compared to the two MP2 models](tz-mp2.png)

| RMS transmission error in percentage points | MP2 DZ | MP2 TZ | DZ + Δ | TZ + Δ |
|---|---:|---:|---:|---:|
| Stretch, 2240–2480 cm⁻¹ | 6.92 | 63.74 | 44.09 | 35.09 |
| Combinations, 3500–3850 cm⁻¹ | 27.51 | 29.49 | 37.38 | 34.67 |
| Entire measured range, 1900–6600 cm⁻¹ | 7.71 | 16.53 | 14.74 | 12.36 |

![Same gas cell with the 6-31+G* correction applied to each field](tz-diffuse.png)

The corrected TZ curve improves the combination-window RMS error relative to corrected DZ. Its lower combination overlaps part of the observed upper band. The window also cuts off part of the uncorrected TZ upper band. The errors in the table score the entire trace inside each fixed window, including saturation and the wings.

The gas cell does not cover the bend. The [NIST/EPA gas spectrum](https://webbook.nist.gov/cgi/cbook.cgi?ID=C124389&Index=0&Type=IR-SPEC) is a separate shape check. Its temperature and gas column are unspecified. As in the [original comparison](cartesian-mp2.md#measurement-and-scoring), I assumed 296 K and an 8 cm⁻¹ Gaussian response, and divided each bend trace by its own peak for this plot only. The MP2 shape RMS error increases from 28.06% to 33.13% of peak. The absolute gas-cell scores above use no normalization.

![Peak-normalized NIST/EPA bend and calculated contours, with and without the correction](tz-bend.png)

## Numerical checks and reproduction

This all-electron restricted MP2 calculation uses **165 Cartesian basis functions** for aug-cc-pVTZ, including six d and ten f components per shell. The [spherical calculation](spherical.md) uses 138 functions. The MP2/aug-cc-pVDZ base here has 75 Cartesian functions. For linear O–C–O, symmetry fixes all four mass-weighted displacement directions. The search therefore optimizes one bond length and differentiates the energy along three independent directions. Both bends use the same second derivative.

The [27 MP2 energies](mp2-avtz-points.csv) include two Newton updates and a final grid at the stationary geometry. The final extrapolated gradient per oxygen is −2.52 × 10⁻⁸ hartree/bohr. For the quadratic coefficients I used centered differences at mass-weighted displacements of 3, 6 and 12 atomic units. In the bend and asymmetric stretch the negative displacements are equivalent by symmetry. Repeating the calculation at 1.5, 3 and 6 changes every harmonic frequency by less than 0.002 cm⁻¹ and every reported TZ band origin by less than 0.003 cm⁻¹. Increasing the VCI cutoff from seven to eight quanta changes the TZ origins by at most 0.10 cm⁻¹. These are numerical checks, separate from the accuracy of the electronic model.

The [saved hybrid field](mp2-avtz.field) retains physical Taylor coefficients about the respective minima. The coefficients of the squared symmetric stretch, bend and asymmetric stretch are half their curvatures. The program rebuilds the dimensionless potential and dipole tensors with the new frequencies and recalculates rotation, isotope shifts and VCI mixing. The comparison script reconstructs all three changed coefficients from the raw energies, checks the remaining coefficients against DZ and verifies that the two bends agree.

Use the [build instructions](README.md#reproduce-from-the-saved-calculations) with Python 3, NumPy and gnuplot with pngcairo. From the repository root in PowerShell, run the following to reproduce the plots from the saved fields. The scripts read measured intensities after computing the spectra.

```powershell
cmake --build obj/co2-build --config Release --target hartreefock_co2 hartreefock_boundary_tests
ctest --test-dir obj/co2-build -C Release -R large-basis --output-on-failure
$exe = './obj/co2-build/examples/co2/Release/hartreefock_co2.exe'
Invoke-WebRequest -Uri 'https://ars.els-cdn.com/content/image/1-s2.0-S0022407324002280-mmc1.zip' -OutFile obj/jqsrt-co2.zip
Invoke-WebRequest -Uri 'https://webbook.nist.gov/cgi/cbook.cgi?Index=0&JCAMP=C124389&Type=IR' -OutFile obj/co2-nist.jdx
python -B examples/co2/test_cell.py
python -B examples/co2/triple_zeta.py $exe obj/jqsrt-co2.zip obj/tz-study --nist obj/co2-nist.jdx --jobs 3
```

The `--cartesian` option keeps the new harmonic terms in the same convention as the archived double-zeta field. The `4` before it requests four simultaneous energies. Choose 1 to 8 jobs or omit the count to run serially. Each job requires several GB of available memory.

```powershell
& $exe harmonic HartreeFock/aug-cc-pvtz.1.nw examples/co2/mp2-avdz.field obj/mp2-avtz 4 --cartesian
& $exe diagnose obj/mp2-avtz.field obj/tz
& $exe diagnose obj/mp2-avtz-fine.field obj/tz-fine
& $exe diagnose obj/mp2-avtz.field obj/tz-cc examples/co2/ccsd-t-minus-mp2-631plus.field
```

The large-basis test checks shell integrals against scalar and independent Hermite evaluations, compares packed and direct Fock matrices, compares the occupied–virtual and full MP2 transforms, and verifies rotation invariance on CO. The integral recurrence reverses tightly imbalanced Gaussian pairs in high-angular-momentum bases to suppress cancellation. This change made the bond search converge at the stated force tolerance.

### Results files

- [Harmonic frequencies and geometries](tz-harmonic.csv), [VCI energies and intensities](tz-bands.csv) and [contributions to the shifts](tz-shifts.csv)
- [Predicted gas-cell transmission at 19,498 wavenumbers](tz-predictions.csv) and [errors, equivalent widths and grid checks](tz-scores.csv)
- [Unnormalized calculated bend spectra on the NIST/EPA grid](tz-bend.csv)
