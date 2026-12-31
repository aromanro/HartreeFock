# Predicting the gas-phase CO₂ infrared spectrum

The current comparison uses **spherical MP2/aug-cc-pVTZ with a CCSD(T) minus MP2 correction in spherical aug-cc-pVDZ**. Both weak combination bands fall within 4 cm⁻¹ of their reference positions. The asymmetric stretch is 5.32 cm⁻¹ low. **The agreement partly reflects error cancellation.** The [basis audit](basis-audit.md) found that changing the treatment of core electrons moved the combination bands by tens of cm⁻¹. Basis-set convergence remains unproven.

The electronic energies, dipoles, vibrational levels and rotational contours come from this project, with no adjustment to measured frequencies or intensities.

The [coupled rotation and vibration comparison](coupled.md) repeats the four gas cells with all 495 VCI levels. In pure CO₂ the RMS transmission error for the combination pair falls from 9.08 to 8.42 percentage points with composite collision moments and line mixing. The highest sampled peak remains 7.47 cm⁻¹ low and the integrated area moves slightly farther from the measurement.

The [comparison of general and specialized collision models](generalized.md) uses the same optical lines in four gas cells. With RHF moments the general model predicts too much absorption in the combination bands. The [correlated collision comparison](correlated.md) repeats the measurements with relaxed MP2 and CCSD(T)-corrected quadrupoles calculated for both CO₂ and N₂.

![Measured CO₂ spectra compared with the Cartesian and spherical calculations in three spectral regions](spherical/comparison.png)

## What the simulation computes

These are cold ¹²C¹⁶O₂ band origins in cm⁻¹, computed with a four-mode VCI cutoff of eight quanta. Both corrected calculations use the same named basis sets and separately optimized force fields. The [calculation notes and experimental sources](spherical.md) describe the finite-difference grids and numerical checks. The [complete results](spherical/origins.csv) also include the Raman pair and the cutoff study.

| Band | Reference | Cartesian + correction | Spherical MP2 | Spherical + correction | Final error |
|---|---:|---:|---:|---:|---:|
| Bend | 667.38 | 695.70 | 666.59 | 669.45 | +2.07 |
| Asymmetric stretch | 2349.16 | 2359.63 | 2385.63 | 2343.84 | −5.32 |
| Lower combination | 3612.84 | 3645.25 | 3652.65 | 3614.10 | +1.26 |
| Upper combination | 3714.78 | 3747.88 | 3750.18 | 3711.23 | −3.55 |

The bend is closer at spherical MP2 alone. Adding the correction improves the stretch and both combination bands. The [basis audit](basis-audit.md) traces most of the high Cartesian bend to oxygen d functions and core correlation.

The cold asymmetric-stretch strength is 6.5% below the older tabulation for the fundamental. At 296 K the ground-band sum is about 2% above an independent calculation at that temperature. The [strength comparison](spherical.md#asymmetric-stretch-strength) explains the different conventions and the remaining discrepancy.

## Gas cells and rotational structure

The first figure compares the bend with the NIST/EPA trace after normalizing each bend curve to its own peak. The following two studies compare absolute absorption using the experimental conditions. Rotational branches shift the maxima of these warm spectra away from the cold origins above.

**Pure CO₂ at 296.75 K and 1.02 bar.** The [collision study](collisions.md) assumes a **30.28 mm** path, based on the [cell design](cell.md). Rotational-state-dependent widths give the lowest RMS transmission error. Adding line mixing brings the combination-band equivalent width closer to the measured 83.62 cm⁻¹, from 84.02 to 83.76 cm⁻¹. It also raises the RMS error from 8.99 to 9.06 percentage points over the pair and from 3.49 to 3.62 over the full spectrum.

![Comparison of CO₂ collision models for the combination pair, asymmetric stretch and bend](collisions/comparison.png)

**CO₂ in nitrogen.** The [bend study](bend-cell.md) uses three measured transmissions from 580 to 770 cm⁻¹. The P and R branches form the shoulders around the central Q feature. The calculated shoulders are slightly low in the 213 K cell and slightly high in the low-pressure 293 K cell.

![Measured and computed bending-band absorption in two nitrogen mixtures](bend-cell/shoulders.png)

## Reproduce from the saved calculations

In the Windows application choose **Computation → Structure and spectroscopy → CO2 preset → Calculate**. Keep the saved fields selected. For the collision model enable **J-dependent widths** and **Line mixing** in **IR options**. See the [desktop instructions](spherical.md#in-the-desktop-app) and [gas-cell controls](../../VIBRATIONS.md#gas-cell-spectra).

For command-line calculations, follow the [build requirements](../../BUILDING.md#cmake-and-ctest). Run these commands from the repository root in PowerShell, adjusting the Eigen path if necessary. The first two calculations use the bundled fields and need no experimental downloads.

```powershell
cmake -S . -B obj/co2-build -A x64 -DEIGEN3_INCLUDE_DIR=C:/LIBs/eigen
cmake --build obj/co2-build --config Release --target hartreefock_co2
$exe = './obj/co2-build/examples/co2/Release/hartreefock_co2.exe'
$d = 'examples/co2'
& $exe origins "$d/spherical/mp2.field" obj/spherical.csv "$d/spherical/delta.field" 8 --spherical
& $exe origins "$d/mp2-avtz-full.field" obj/cartesian.csv "$d/ccsd-t-minus-mp2-avdz.field" 8 --cartesian
python -B examples/co2/test_angular.py $exe
```

The last command checks all six origins and intensities in both conventions, including the Raman levels. It also checks that incompatible archives are rejected.

- For **new electronic calculations**, append `--spherical` or `--cartesian`. The CO₂ command-line program defaults to Cartesian for compatibility. The [full spherical workflow](spherical.md#checks-and-reproducibility) sets the angular convention on the geometry, MP2 field, dipoles and correction probes.
- For **saved fields**, the header fixes the convention. The optional switch checks the header. A switch cannot convert an existing calculation. The MP2 and correction fields must use the same convention, although their basis sizes can differ.
- To regenerate the figures with Python, NumPy and gnuplot, follow the [experimental data downloads](triple-zeta.md#numerical-checks-and-reproduction) and the scripts in the [spherical](spherical.md#checks-and-reproducibility), [collision](collisions.md) and [nitrogen](bend-cell.md) studies.

## Historical Cartesian calculations

The original figures and numerical tables remain available. These studies used different basis sets, correction grids and measurement models.

| Study | What it tested |
|---|---|
| [Early RHF and MP2 comparisons](cartesian/README.md) | Seven method and basis combinations, symmetry reduction and a general force-field check |
| [Larger MP2 calculation](cartesian-mp2.md) | Thermal populations, isotope mixtures and the first CCSD(T) correction |
| [Correction basis study](basis-study.md) | 6-31G\*, 6-31+G\* and 6-311G\* corrections |
| [Gas-cell comparison](cell.md) | Absolute transmission, saturation, pressure broadening and the optical path |
| [Triple-zeta geometry and harmonic field](triple-zeta.md) | Effect of the optimized geometry and harmonic curvatures on the combination bands |
| [Full triple-zeta field](full-zeta.md) | Higher derivatives, dipoles and a correction grid centered at the new minimum |
| [Double-zeta correction](dz-correction.md) | Cartesian aug-cc-pVDZ correction on the full MP2/aug-cc-pVTZ calculation |
