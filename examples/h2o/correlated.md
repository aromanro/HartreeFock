# Water vapor with correlated collision moments

**Including electron correlation in the collision moments barely changes the pointwise error.** With line mixing, replacing RHF collision moments with the composite moments reduces the RMS error from 2.1585 to 2.1543 percentage points. The integrated absorption moves farther from the measurement, from 0.06% low to 5.42% low.

These results use independent rotors for the optical lines. Clear **Coupled H2O rotation** in **IR options** to reproduce them. The [coupled calculation](coupled.md) shows how the earlier line strengths underestimate the low-frequency side of the bend and overestimate the high-frequency side. The two errors partly cancel in the total area.

![Measured water bend compared with the RHF and composite predictions. The middle panel shows residuals and the lower panel compares changes from RHF for MP2, composite and water-specific collisions.](correlated.png)

The measured envelope peaks at **1508 cm⁻¹**, where 18.81% of incident light is absorbed. The RHF prediction absorbs 11.70% there, MP2 11.14% and the composite 11.06%. All three predictions peak at **1697 cm⁻¹**. There the composite calculation lowers the prediction from 19.50% to 18.43%, closer to the measured 15.67%. Both the improvement at one peak and the deterioration at the other come from weakening the absorption.

| Collision moments or model | Area, widths only (cm⁻¹) | Area with mixing (cm⁻¹) | RMS, widths only (pp) | RMS with mixing (pp) |
|---|---:|---:|---:|---:|
| Water-specific | 37.1071 | 37.0754 | 2.156105 | 2.157449 |
| General, RHF | 39.6539 | 39.6154 | 2.158290 | 2.158494 |
| General, relaxed MP2 | 37.8094 | 37.7771 | 2.150696 | 2.151550 |
| General, MP2 + ΔCCSD(T) | 37.5217 | 37.4903 | 2.153383 | 2.154314 |

The measured equivalent width is **39.6382 cm⁻¹**. This area integrates the absorbed fraction, 1 − T, from 1200 to 2000 cm⁻¹. All calculations use state-dependent widths. The [scores](correlated-scores.csv) include RMS and mean absolute errors in percentage points of incident light over 801 samples. The last digits are useful for reproducing the computation. They do not establish that the small differences between methods are significant.

For the mixed composite spectrum the excess absorption integrates to +5.10 cm⁻¹ and the deficit to −7.25 cm⁻¹. The [near agreement of the original RHF area](generalized.md) came from closer cancellation between these two errors. The largest change in the composite spectrum from turning on line mixing is 0.126 percentage points at 1826 cm⁻¹.

## What changes in the calculation

The [general collision model](../../MOLECULAR_COLLISIONS.md) uses each molecule’s permanent dipole and quadrupole to compute rotational transfer. In water vapor both colliding molecules are water, so changing the electronic method changes the moments of **both** partners. The dipole also enters the induction and orientation contributions to capture.

Here we compute relaxed MP2 moments in spherical aug-cc-pVTZ at the [corrected equilibrium geometry](geometry.csv). The composite calculation adds the difference between CCSD(T) and MP2 in spherical aug-cc-pVDZ at this same geometry. The [calculated tensors](correlated-parameters.txt) use the center of mass as origin. All three general calculations retain the same TDHF/aug-cc-pVTZ response for isotropic polarizability and dispersion.

| Method | Dipole along b (D) | Θaa (au) | Θbb (au) | Θcc (au) |
|---|---:|---:|---:|---:|
| [RHF baseline](generalized-parameters.txt) | 1.987472 | 1.895350 | −0.095161 | −1.800189 |
| Relaxed MP2 | 1.858741 | 1.942718 | −0.100654 | −1.842064 |
| CCSD(T) − MP2 correction | −0.019293 | −0.039001 | +0.002555 | +0.036446 |
| Composite | 1.839448 | 1.903717 | −0.098099 | −1.805619 |

The a axis runs along H–H, b bisects the H–O–H angle and c is normal to the plane. Symmetry makes all other components zero. The [electronic calculation](../../HartreeFock/CollisionParameters.cpp) uses Θᵢⱼ = ∑ q(3rᵢrⱼ − δᵢⱼr²)/2. It differentiates the CCSD(T)−MP2 energy difference using signed perturbations of ±0.0002 au for the dipole and ±0.00001 au for the two independent diagonal quadrupole components. The third follows from the zero trace. The composite dipole agrees with the value interpolated from the [archived field](geometry.csv) within 4 × 10⁻⁸ D.

The change from RHF to composite reduces the line-strength-weighted mean half-width from 0.51030 to 0.45007 cm⁻¹/atm across the full line list. Saturated lines absorb less light in their wings as they narrow. The earlier [dipole-only substitution](generalized.md) kept the RHF quadrupole and gave 37.4886 cm⁻¹ with mixing. The fully recomputed result differs by just 0.0017 cm⁻¹. This comparison tests the effect of **changing** the quadrupole at these conditions. It leaves quadrupole transfer enabled throughout.

The [water-specific model](collisions.md) is a separate reference. It uses the archived composite dipole, dipole–dipole transfer and ground-state VCI rotational constants. The general model uses equilibrium rotational constants for the collision calculation and includes quadrupole channels. Changing its moments leaves these choices intact.

## What stays fixed

Every prediction uses the [same composite optical calculation](README.md) with 165,882 rotational components, three-mode VCI through ten quanta, vibration-dependent moments of inertia and 1:3 para/ortho spin weights. The code checks the optical line centers and strengths before broadening and after reordering for line mixing. All predictions assign the entire water column to H₂¹⁶O.

[DLR measurement 4](https://doi.org/10.5281/zenodo.14756766) used pure water vapor at 294.2 K and 3.013 mbar over 14.5677 m. We compare the [measured transmission](measurement.md) and each calculated transmission after smoothing with an 8 cm⁻¹ FWHM Gaussian. In the calculation Beer–Lambert attenuation precedes smoothing. The measured spectrum enters only the comparison. No frequencies, intensities or widths are fitted.

## Reproduce the comparison

Follow the [DLR extraction instructions](measurement.md#reproduce-the-extraction). From the repository root, score the [saved predictions](correlated.csv) with Python, NumPy and gnuplot.

```powershell
python -B examples/h2o/correlated.py obj/h2o-data
```

To recompute both sets of collision moments, [build the water example](README.md#reproduce-from-the-command-line). The last argument gives the worker count. Zero requests automatic selection.

```powershell
$exe = './build-cmake/examples/h2o/Release/hartreefock_h2o.exe'
$tz = 'HartreeFock/aug-cc-pvtz.1.nw'
$dz = 'HartreeFock/aug-cc-pvdz.1.nw'
$work = 'obj/h2o-correlated'
& $exe correlated $tz $dz examples/h2o $work 3
python -B examples/h2o/correlated.py obj/h2o-data --predictions $work --dest $work
```

Append `--check-property` to the executable command to repeat the calculation through the desktop property workflow. It selects MP2 explicitly for one calculation and checks that Auto selects the composite method for the corrected optical grid. It compares all 801 transmissions for each method with mixing off and on. A discrepancy above 10⁻⁹ in fractional transmission or wavenumber (cm⁻¹) fails the check. For the archived comparison all 3,204 transmissions matched exactly.

The [client](main.cpp) reads the archived [MP2](mp2.field) and [correction](delta.field) fields to reconstruct the optical spectrum. It computes the collision moments separately, without reading measured spectra. The [scoring script](correlated.py) uses the earlier [water](collisions.csv) and [RHF](generalized.csv) predictions as references. To supply freshly [recomputed references](generalized.md#reproduce-the-comparison), add `--baselines` followed by their directory.
