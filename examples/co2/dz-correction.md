# CO₂ with a CCSD(T) correction in aug-cc-pVDZ

The [basis audit](basis-audit.md) tests why these Cartesian calculations overestimate the bend and the combination frequencies. It includes a separate spherical calculation of band positions.

**Changing the correction basis helps the asymmetric stretch and both combination bands slightly. It worsens the bend.** The large excess absorption in the previous plots has a separate explanation. The gas path printed in the experimental paper is ten times the distance shown in the instrument drawing. The comparisons below keep these two changes separate.

![Absolute absorption for the two correction bases at a common 30.28 mm gas path](dzcc-cell.png)

## What changes when the correction basis changes?

I kept the [full MP2/aug-cc-pVTZ potential and dipole surface](full-zeta.md) fixed. Both calculations add the CCSD(T) minus MP2 difference for energies and dipoles, using a common RHF reference for each difference. The previous correction used 6-31+G\* and the new one uses aug-cc-pVDZ. The calculation uses all 22 electrons and Cartesian basis functions, 165 for the MP2 base and 75 for the new correction. No measured frequencies, intensities, fitted widths, empirical line lists or baseline adjustments enter the predictions.

These are ground-state band origins for ¹²C¹⁶O₂ in cm⁻¹, from vibrational configuration interaction (VCI) through eight total quanta. Reference values come from [NIST gas fundamentals](https://webbook.nist.gov/cgi/cbook.cgi?ID=B4000020&Mask=800) and [the upper levels in Table 1, rows 15b and 20a](https://www.mdpi.com/1420-3049/29/21/5103). The last column is calculated minus reference.

| Band | Reference | MP2 alone | Δ6-31+G\* | Δaug-cc-pVDZ | New error |
|---|---:|---:|---:|---:|---:|
| Bend | 667.38 | 692.78 | 693.36 | 695.70 | +28.32 |
| Asymmetric stretch | 2349.16 | 2397.90 | 2361.81 | 2359.63 | +10.47 |
| Lower combination | 3612.84 | 3679.65 | 3646.85 | 3645.25 | +32.41 |
| Upper combination | 3714.78 | 3782.34 | 3749.51 | 3747.88 | +33.10 |

**Why the bend gets worse.** The MP2 base already gives a high harmonic bend. At the relaxed composite minimum, the new correction increases the bending curvature by 0.92% relative to the previous correction. The harmonic bend rises from 713.53 to 716.78 cm⁻¹. The anharmonic shift becomes more negative, from −20.16 to −21.08 cm⁻¹, cancelling only part of that increase. The net result is a further 2.34 cm⁻¹ increase in the fundamental.

**Why the combinations still move down.** Each includes an asymmetric stretch plus an excitation shared between the symmetric stretch and the bending overtone through Fermi resonance. The asymmetric stretch falls by 2.18 cm⁻¹. The two spacings above it increase by only 0.57 and 0.55 cm⁻¹, so both combinations move down. Their separation is now 102.64 cm⁻¹ versus 101.94 observed. The midpoint remains 32.75 cm⁻¹ too high. Subtracting the asymmetric-stretch error leaves 21.93 and 22.63 cm⁻¹ of excess energy in the two mixed excitations.

The absolute gas-cell measurement starts at 1900 cm⁻¹. The separate [NIST/EPA bend](https://webbook.nist.gov/cgi/cbook.cgi?ID=C124389&Index=0&Type=IR-SPEC) lacks a known gas column and temperature. For this shape check only, I used 296 K, an 8 cm⁻¹ Gaussian response and independent peak normalization. Its error rises from 27.27% to 28.52% of peak.

![NIST/EPA bend with the two corrected predictions](dzcc-bend.png)

## Absolute transmission

The same [cell model](cell.md) is used for all three calculations. It includes four isotopologues, thermal populations, rotational structure, Doppler broadening and a common calculated CO₂ self half-width of 0.0560182 cm⁻¹/atm. I summed the optical depths at 0.01 cm⁻¹ spacing, applied Beer–Lambert saturation, then applied the 1 cm⁻¹ sinc² instrument response to transmitted intensity. The gas-cell spectra have no peak normalization. These errors are RMS percentage points of incident light for the **30.28 mm path**.

| Region | Full MP2 | Δ6-31+G\* | Δaug-cc-pVDZ |
|---|---:|---:|---:|
| Asymmetric stretch | 55.44 | 23.85 | 21.11 |
| Combination bands | 35.91 | 30.57 | 29.98 |
| Weak bands near 2 µm | 1.80 | 1.44 | 1.40 |
| Full range, 19,498 samples | 15.93 | 9.96 | 9.49 |

The new stretch has 118.40 cm⁻¹ of integrated absorption against 120.22 measured. Its displaced edges still produce a large pointwise error. The combination bands have only 70.76 cm⁻¹ against 83.62 measured. The [earlier MP2/aug-cc-pVDZ calculation](cell.md) still gives a smaller overall error of 7.71 percentage points. A larger electronic basis has not brought all parts of this calculation closer to experiment.

## Why the original absorption looked so strong

I used the 30.28 cm measuring path printed in [Dammann et al. (2024), section 2.1](https://orbit.dtu.dk/files/383911439/1-s2.0-S0022407324002280-main.pdf#page=4) for the previous comparison. The authors identify the DTU high-temperature, high-pressure cell by reference 20. The [drawing of that cell, Christiansen et al. (2016), Fig. 1](https://backend.orbit.dtu.dk/ws/portalfiles/portal/125120884/605209_DTU_PhD_Thomine_samlet_enkeltsider_PhD_thesis_fra_trykkeri.pdf#page=95) shows **30.28 mm** between the sapphire windows and an overall assembly length of 285.16 mm. [Westlye et al. (2022), section 2.1](https://backend.orbit.dtu.dk/ws/portalfiles/portal/269336342/1_s2.0_S0022407322000267_main_1_.pdf#page=3) explicitly give a 30.28 mm effective absorption path for the same design. This suggests a unit error in the 2024 paper. I have no independent confirmation that the particular measurement used an unmodified cell. I use the dimension from the drawing as the working assumption and report both predictions.

At 296.75 K and 1.02 bar, pure CO₂ has an ideal-gas density of 2.49 × 10²⁵ molecules/m³. Pressure and temperature alone leave the window spacing undetermined. The 30.28 mm path corresponds to 7.54 × 10¹⁹ molecules/cm². The [mean distance a molecule travels between collisions](cell.md) is a separate quantity. Our capture model estimates about 36 nm.

![Original molecular model at both lengths, compared with measured absorption](path-comparison.png)

This test holds **the previous full MP2/aug-cc-pVTZ plus Δ6-31+G\* molecular model** fixed. The area is equivalent width, the integral of the fraction of light absorbed over wavenumber. All areas are in cm⁻¹.

| Window | Measured | Paper, 30.28 cm | Cell design, 30.28 mm |
|---|---:|---:|---:|
| Stretch, 2240–2480 | 120.22 | 170.62 | 118.50 |
| Combinations, 3500–3850 | 83.62 | 174.63 | 70.45 |
| Weak bands, 4600–5400 | 4.76 | 28.62 | 4.18 |

The longer path multiplies optical depth by ten. Absorption is bounded by 100%, so the strong band mostly grows wider and the gaps fill in. The weaker bands show the error more directly. I applied the path change to each fine-mesh optical depth before exponentiation and instrumental averaging. This reproduced both previous-model transmission runs to within 5.1 × 10⁻¹¹ at all 19,498 measured points. The shorter path removes the widespread excess, while the positions of the molecular transitions stay fixed.

[Scores for both lengths and both corrections](path-scores.csv) include a check on the change in transmission when halving the mesh step. Neither candidate path was obtained by optimizing agreement with the data.

## Checking strengths independently of the gas path

The [thermal transition strengths](dzcc-strengths.csv) can be checked before applying a gas column or instrument function. As an independent comparison, [Zak et al., Table 1](https://arxiv.org/pdf/1601.05334#page=24) give room-temperature line-list sums for the most abundant isotopologue. The following numbers are in 10⁻¹⁸ cm/molecule, including natural abundance and the population of the vibrational ground state. The reference uses 296 K and our model uses 296.75 K. The reference strengths only enter this comparison.

The [comparison of stretch references](spherical.md#asymmetric-stretch-strength) converts the 296 K line sum to an approximate cold intensity and explains the residual difference from the older CCCBDB value.

| Band | Independent calculation | Δ6-31+G\* | Δaug-cc-pVDZ |
|---|---:|---:|---:|
| Asymmetric stretch | 92.0 | 94.78 | 94.62 |
| Bend | 7.97 | 7.70 | 7.71 |
| Lower combination | 1.01 | 1.45 | 1.52 |
| Upper combination | 1.53 | 1.22 | 1.15 |
| Combination sum | 2.54 | 2.67 | 2.67 |

The two combination strengths add up to within about 5% of the independent result, but the model puts **57% in the lower partner** against about 40% in the reference. The stronger member is reversed. Changing the correction basis makes this imbalance slightly larger. As a separate check, [a published absorption measurement of the 2.7 µm band](https://doi.org/10.1016/0022-4073(86)90074-9) gives 76.0 ± 0.6 cm⁻¹/(atm·cm) at STP, about 17.0 km/mol after conversion with the ideal gas law. The new calculation sums to 17.57 km/mol for the mixture including thermally excited transitions with origins in 3500–3850 cm⁻¹. Different window and temperature conventions limit the precision of this check.

The saturated area depends on how that intensity is distributed across lines. Accuracy of the sum therefore does not guarantee the right area or band shape. The common pressure width assumes complete loss of phase on capture. Rotationally dependent widths, line mixing and deviations from Voigt far wings remain unmodeled.

## Electronic and numerical checks

* The CCSD(T) grid uses the MP2 minimum at 1.16392804 Å. Its 23 zero-field points determine the potential and 36 signed field points give 18 central dipole differences at ±0.0005 atomic units. Both grids use nuclear steps of 1.5 and 3 in mass-weighted atomic units. After adding the correction, the code minimizes the combined surface and translates both tensors. The equilibrium C–O length is 1.161153 Å, compared with 1.160827 Å for the previous correction.
* At the common MP2 geometry the two corrected first dipole derivatives differ by just 0.05% for the bend and 0.12% for the asymmetric stretch. Keeping the new potential and substituting the previous electrical correction leaves the origins unchanged. The two cold combination strengths then change from 10.00 and 7.52 to 9.97 and 7.53 km/mol. Most of the redistribution relative to the previous model follows from the vibrational wavefunctions.
* [Convergence checks](dzcc-checks.csv) show that raising the VCI cutoff from 8 to 12 changes the bend and asymmetric stretch by less than 0.002 cm⁻¹ and the two combinations by 0.077 and 0.131 cm⁻¹. Using only the finer CCSD(T) step changes the four origins by less than 0.003 cm⁻¹. Halving the MP2 finite-difference steps changes them by at most 0.38 cm⁻¹. These tests assess numerical convergence, not the physical accuracy of the truncated potential.
* The integrated optical depth agrees with the thermal strengths to within 0.01%. Halving the opacity grid spacing from 0.02 to 0.01 cm⁻¹ changes detector transmission by less than 2 × 10⁻⁷ in both corrected models at either path.

The saved results include [harmonic constants](dzcc-harmonic.csv), [VCI energies and intensities](dzcc-bands.csv), [absolute predictions](dzcc-predictions.csv), [scores](dzcc-scores.csv), [bend spectra](dzcc-bend.csv) and [bend scores](dzcc-bend-scores.csv). The experimental samples stay in their source archives.

## Reproduce the comparison

Follow the [build instructions](README.md#reproduce-from-the-saved-calculations) and [experimental data downloads](triple-zeta.md#numerical-checks-and-reproduction). The [measurement protocol](cell.md) identifies the original supplementary archive and record. From the project root in PowerShell, use Python with NumPy and gnuplot with pngcairo. The following commands reuse the archived electronic energies and regenerate the spectra and diagnostics.

```powershell
cmake --build obj/co2-build --config Release --target hartreefock_co2
$exe = './obj/co2-build/examples/co2/Release/hartreefock_co2.exe'
python -B examples/co2/test_cell.py
python -B examples/co2/dz_correction.py $exe obj/jqsrt-co2.zip obj/dzcc-study --nist obj/co2-nist.jdx --jobs 3
python -B examples/co2/path_check.py obj/dzcc-study/dzcc-work obj/jqsrt-co2.zip obj/dzcc-study
```

To rebuild the Cartesian correction, pair it with the [Cartesian MP2 field](full-zeta.md). The [spherical calculation](spherical.md#checks-and-reproducibility) uses a different minimum and probe spacing. Each simultaneous energy calculation needs several GB of memory. The example allows a 6144 MiB estimated workspace per solve, leaving library defaults unchanged. The job count below is optional and defaults to one.

```powershell
$basis = 'HartreeFock/aug-cc-pvdz.1.nw'
$mp = 'examples/co2/mp2-avtz-full.field'
& $exe correction $basis $mp obj/delta-avdz 4 --cartesian
& $exe origins $mp obj/delta-avdz-12.csv obj/delta-avdz.field 12
```

For long runs the example also accepts individual zero-based probe indices. Use `& $exe probe $basis $mp obj/point23.csv 23 --cartesian` for one point. Indices 0–22 are field-free and 23–58 include an electric field. To combine separate jobs, concatenate the 59 rows in index order under a single header in `obj/delta-avdz-probes.csv`, then run `& $exe assemble $basis $mp obj/delta-avdz --cartesian`. Keep the same basis for all points. The CSV header distinguishes Cartesian and spherical probes but omits the basis filename. To replay the supplied Cartesian probes without any electronic solve, run the following commands.

```powershell
Copy-Item examples/co2/ccsd-t-minus-mp2-avdz-probes.csv obj/replay-probes.csv
& $exe assemble $basis $mp obj/replay --cartesian
Get-FileHash obj/replay.field, examples/co2/ccsd-t-minus-mp2-avdz.field
```

The assembler checks all displacements, field directions, signs and centers. I used the batch command for the field-free points and separate workers for the electric fields. The reassembled energy coefficients matched the batch result exactly. An independent interpolation in Python checks the [59 energy differences](ccsd-t-minus-mp2-avdz-probes.csv) against the [combined potential and dipole correction](ccsd-t-minus-mp2-avdz.field).
