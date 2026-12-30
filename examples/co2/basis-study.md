# CO₂ with a larger CCSD(T) correction basis

**The larger correction did not preserve the asymmetric stretch.** Adding diffuse functions to the correction recovered 3.37 cm⁻¹ of the previous stretch error. That still leaves the origin 42.82 cm⁻¹ below experiment. The two combination bands move up by 3.67 and 4.53 cm⁻¹, and the bend moves down by 0.69 cm⁻¹.

![CO₂ gas-phase IR spectra from the same MP2 base with two correction bases](basis-comparison.png)

The green points show the [NIST/EPA gas-phase spectrum](https://webbook.nist.gov/cgi/cbook.cgi?ID=C124389&Index=0&Type=IR-SPEC). The orange curve is MP2/aug-cc-pVDZ. Both ΔCCSD(T) curves include this same MP2 calculation. The dotted purple curve adds the old correction in 6-31G\*, and the solid blue curve adds the new one in 6-31+G\*. Neither the potential nor the dipole is scaled. The normalization is solely for comparing the envelopes.

## What changed

The composite potential is

```text
V = V(MP2, aug-cc-pVDZ) + V(CCSD(T), B) − V(MP2, B)
```

The same expression applies to the dipole. Each correction is computed in a common basis B, on the same displaced geometries and RHF determinants for both correlation methods. The sum is relaxed before solving the four-mode vibrational problem. The [original calculation](cartesian-mp2.md#what-the-simulation-computes) describes the potential, thermal populations, isotope mixture, rotation and instrument model. No measured frequencies, intensities, widths or rotational parameters were optimized.

| Role | Basis | Cartesian functions | What was calculated |
|---|---|---:|---|
| Fixed MP2 base | aug-cc-pVDZ | 75 | Potential and dipole |
| Earlier correction | 6-31G\* | 45 | Potential and dipole |
| Diffuse correction | 6-31+G\* | 57 | Potential and dipole |
| Valence check | 6-311G\* | 57 | Potential only |

6-31+G\* adds diffuse s and p functions on carbon and both oxygen atoms. The second 57-function calculation uses a triple-split valence basis with polarization. It tests a different kind of basis expansion at the same function count. Its potential determines the band origins independently of the dipole. It is excluded from all intensity and shape comparisons.

## Band origins

Values in cm⁻¹ for ¹²C¹⁶O₂ use the VCI basis through eight total harmonic quanta. The experimental fundamentals and two IR-inactive Raman levels are [NIST assignments](https://webbook.nist.gov/cgi/cbook.cgi?ID=B4000020&Mask=800). The two weak IR centers are approximate values from a separate 195 K gas-phase control. [Figure 4a](https://pmc.ncbi.nlm.nih.gov/articles/PMC7610226/)

| Band | Measured | MP2 base | Δ 6-31G\* | Δ 6-31+G\* | Δ 6-311G\* |
|---|---:|---:|---:|---:|---:|
| Bend ν₂ | 667.38 | 659.04 | 661.24 | 660.56 | 660.85 |
| Asymmetric stretch ν₃ | 2349.16 | 2350.35 | 2302.97 | 2306.34 | 2298.27 |
| Lower combination | ≈3612 | 3598.33 | 3552.84 | 3556.51 | 3545.81 |
| Upper combination | ≈3714 | 3682.48 | 3635.87 | 3640.40 | 3629.76 |
| Lower Raman level | 1285.40 | 1260.96 | 1267.74 | 1267.84 | 1265.05 |
| Upper Raman level | 1388.15 | 1355.03 | 1360.66 | 1361.37 | 1359.22 |
| Mean absolute error, two fundamentals | | 4.76 | 26.16 | 24.82 | 28.71 |

The larger diffuse correction places the bend **6.82 cm⁻¹ low**, compared with 8.34 cm⁻¹ low for MP2 alone. The stretch error changes from +1.19 to −42.82 cm⁻¹. Of the 44.01 cm⁻¹ downward change in that band, 34.11 cm⁻¹ comes from the harmonic frequency and 9.90 cm⁻¹ from the change in the anharmonic contribution.

Both weak bands share the asymmetric stretch excitation. Their predicted separations above it are 1250.17 and 1334.06 cm⁻¹. The reference separations are approximately 1263 and 1365 cm⁻¹. The common stretch error therefore accounts for about 43 cm⁻¹ of both deficits, with another 13 and 31 cm⁻¹ arising from underestimated separations. This is a diagnostic subtraction. The plotted frequencies are unchanged.

The valence check gives an even lower stretch at 2298.27 cm⁻¹. The three correction bases all lower the stretch by 44–52 cm⁻¹ relative to MP2. This suggests that the near agreement of the original MP2 stretch may involve error cancellation. These results cannot establish the large-basis CCSD(T) limit. A calculation with the base and the correction in the same correlation-consistent basis would test the transfer approximation directly.

## Band shapes and strengths

The envelope scores are RMS differences in percent of peak on the original 4 cm⁻¹ sampling grid. The three panels use separate peak normalizations. The full range uses one peak per curve over all 880 points. These are relative shape comparisons. The archive lacks dependable gas column and pressure data. As before, the model assumes 296 K and optically thin gas with Doppler broadening, using an 8 cm⁻¹ Gaussian FWHM to approximate the archive resolution. [NIST SRD 35](https://www.nist.gov/srd/nist-standard-reference-database-35)

| Calculation | Bend | Stretch | Combination pair | Full range |
|---|---:|---:|---:|---:|
| MP2 base | 28.06 | 13.57 | 31.84 | 4.10 |
| Δ 6-31G\* | 28.22 | 37.75 | 39.07 | 10.07 |
| Δ 6-31+G\* | 28.30 | 36.21 | 38.79 | 9.68 |

The bend's origin moves closer to experiment relative to MP2 alone, but the bend remains visibly too narrow and the window RMS error increases slightly. The corrected combinations show four branch peaks displaced to lower wavenumbers. At the same time the dipole correction improves the two integrated fundamental strengths compared with MP2. The independent experimental strengths come from [NIST CCCBDB](https://cccbdb.nist.gov/exp2x.asp?casno=124389&charge=0).

The stretch errors here depend on the older tabulated intensity. See the [comparison with the 296 K line sum](spherical.md#asymmetric-stretch-strength).

| Integrated strength in km/mol | Reference | MP2 base | Δ 6-31G\* | Δ 6-31+G\* |
|---|---:|---:|---:|---:|
| Bend, both components | 54.2 | 41.54 | 49.90 | 50.36 |
| Asymmetric stretch | 665.0 | 557.86 | 620.90 | 611.30 |
| Lower combination | | 6.07 | 7.93 | 7.70 |
| Upper combination | | 7.53 | 9.69 | 9.76 |

## Numerical checks

- The two displacement grids share five zero-field geometries and four signed field probes. Together they require 23 distinct zero-field CCSD(T) and MP2 pairs plus 36 field pairs for the diffuse run. The two-point electric-field step is ±0.0005 atomic units. The geometry grids at 3 and 1.5 mass-weighted atomic units are extrapolated independently of the electric-field derivative.
- Using only the finer nuclear step changes the four diffuse-correction IR origins by less than 0.010 cm⁻¹ compared with extrapolation. Raising the VCI cutoff from seven to eight changes the fundamentals by less than 0.009 cm⁻¹ and the combinations by less than 0.14 cm⁻¹ for both larger corrections. Neither test quantifies the remaining basis error or the truncation of the local potential.
- At a displaced geometry with a transverse field, a direct determinant sum and the new spin-blocked implementation gave the same triples contribution to within 10⁻¹⁴ hartree. The [numerical test](../../HartreeFock/NumericsBoundaryTests.cpp) also checks the residual, Jacobian action, transpose and triples correction against the original contractions on polarized water.
- The [band origins](origins.csv), [diffuse model strengths](diffuse-bands.csv), [rotational constants](diffuse-rotors.csv), [sampled predictions](predictions.csv) and [all scores](scores.csv) retain extra digits for numerical checks. The `valence` rows in the origins file use the 6-311G\* potential.

## Reproduce the comparison

Follow the [build and plotting commands](cartesian-mp2.md#reproduce-from-the-saved-calculations). The comparison script reads the saved electronic fields, calculates all curves and band positions, then opens the experimental trace for scoring. The original MP2 field uses Cartesian functions. To regenerate its two corrections in the same convention, use the Release executable from the repository root.

```powershell
$exe = './obj/co2-build/examples/co2/Release/hartreefock_co2.exe'
& $exe delta 'HartreeFock/6-31+g_st_.1.nw' obj/diffuse.field 4 --cartesian
& $exe dipole 'HartreeFock/6-31+g_st_.1.nw' obj/diffuse.field 4 --cartesian
& $exe spectrum examples/co2/mp2-avdz.field obj/diffuse obj/diffuse.field
& $exe delta 'HartreeFock/6-311g_st_.0.nw' obj/valence.field 4 --cartesian
& $exe spectrum examples/co2/mp2-avdz.field obj/valence obj/valence.field
```

The `4` before `--cartesian` sets the requested concurrency. The CO₂ client allows an estimated 6 GiB of CC workspace per solve on x64, plus the memory needed for the reference and integrals. The `dipole` step updates its input file. For the valence run use the band positions only, since the dipole correction was omitted.
