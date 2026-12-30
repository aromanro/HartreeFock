# Historical Cartesian CO₂ spectra

This first study used Cartesian Gaussian shells for every calculation. See the [current spherical comparison](../README.md) for the later MP2/aug-cc-pVTZ field, coupled-cluster correction and gas-cell spectra. The [original results](co2-models.csv) and overlay below retain the early approximations and reference positions.

The grid column in the CSV distinguishes the general normal-mode force field (`Cartesian`) from the symmetry-reduced calculations (`half` and `extrapolated`). All three used the Cartesian electronic basis.

The numerical library calculated the two IR-active fundamentals and a pair of weaker combination bands of ¹²C¹⁶O₂. The figure uses **MP2 / 6-31+G\* with anharmonic VCI**. The calculated C–O distance is 1.17968 Å. The calculation uses no empirical shifts or frequency scaling.

![Gas-phase CO₂. The calculated bend is below the measured center and the calculated asymmetric stretch is above it.](co2.png)

## Band positions

Values and signed errors (calculated minus measured) are in cm⁻¹. The two perpendicular bending motions have the same frequency and make one band. The two main experimental centers have uncertainties of at most 1 cm⁻¹ in the [NIST Chemistry WebBook](https://webbook.nist.gov/cgi/cbook.cgi?ID=B4000020&Mask=800). The two weaker centers are approximate values from a separate 195 K gas-phase FTIR measurement. [Figure 4a and accompanying text](https://pmc.ncbi.nlm.nih.gov/articles/PMC7610226/pdf/#page=6)

| Band | Measured | Harmonic | VCI | VCI error | Relative error |
|---|---:|---:|---:|---:|---:|
| Bend ν₂ | 667.38 | 649.78 | 641.77 | −25.61 | −3.8% |
| Asymmetric stretch ν₃ | 2349.16 | 2419.50 | 2381.53 | +32.37 | +1.4% |
| Lower combination | ≈3612 | — | 3609.9 | ≈−2.1 | ≈−0.1% |
| Upper combination | ≈3714 | — | 3708.9 | ≈−5.1 | ≈−0.1% |

For the two fundamentals, the mean absolute error changes from **43.97 cm⁻¹** in the harmonic calculation to **28.99 cm⁻¹** with VCI. The bend is too low and the stretch too high, so one common frequency scale cannot improve both. The two weak bands mix ν₁ + ν₃ and 2ν₂ + ν₃. The table lists them in frequency order.

The symmetric stretch ν₁ interacts with the bend overtone 2ν₂ through Fermi resonance. The two mixed levels are IR inactive in the calculation. As a separate check, their calculated spacings are 1245.74 and 1346.68 cm⁻¹, compared with gas-phase **Raman** values of 1285.40 and 1388.15 cm⁻¹. [NIST vibrational assignments](https://webbook.nist.gov/cgi/cbook.cgi?ID=B4000020&Mask=800)

The close match for the combination pair partly reflects **cancellation of errors**. Relative to the two Raman spacings, the calculated levels lie 39.66 and 41.47 cm⁻¹ too low. The asymmetric stretch lies 32.37 cm⁻¹ too high. The opposite errors largely cancel in the sums, with a further contribution from anharmonic coupling.

## Integrated intensities

The experimental intensities come from [NIST CCCBDB](https://cccbdb.nist.gov/exp2x.asp?casno=124389&charge=0). The table sums both degenerate bend components and compares band areas in km/mol. The tabulation gives no uncertainty for these two intensities. See the [stretch reference comparison](../spherical.md#asymmetric-stretch-strength) for the discrepancy with the later 296 K line sum.

| Band | Experimental | Calculated | Relative error |
|---|---:|---:|---:|
| Bend | 54.2 | 49.47 | −8.7% |
| Asymmetric stretch | 665.0 | 552.12 | −17.0% |

The asymmetric stretch carries **11.16 times** the integrated strength of the bend, compared with **12.27 times** experimentally. The lower and upper combination bands have calculated strengths of 2.65 and 10.69 km/mol.

## Sensitivity to the electronic calculation

Each row uses the same four-mode VCI cutoff at its own optimized geometry. The first three numerical columns are in cm⁻¹. The mean absolute error (MAE) weights the two fundamentals equally. The last two columns are integrated strengths in km/mol.

| Method | Basis | Bend | Stretch | MAE | Bend strength | Stretch strength |
|---|---|---:|---:|---:|---:|---:|
| RHF | STO-3G | 564.48 | 2470.09 | 111.91 | 65.14 | 327.53 |
| RHF | 6-31G\* | 743.51 | 2536.19 | 131.58 | 135.85 | 946.37 |
| MP2 | 3-21G | 555.79 | 2312.99 | 73.88 | 29.48 | 259.56 |
| MP2 | 6-31G\* | 639.30 | 2416.85 | 47.89 | 49.67 | 440.09 |
| MP2 | 6-31+G\* | 641.77 | 2381.53 | 28.99 | 49.47 | 552.12 |
| MP2 | 6-311G\* | 634.64 | 2394.45 | 39.02 | 49.12 | 484.07 |
| MP2 | 6-311+G\* | 630.29 | 2376.03 | 31.98 | 47.03 | 583.24 |

The overlay shows MP2/6-31+G\* because it gave the lowest two-band MAE in this set. This ranking uses just two measurements on one molecule. Adding diffuse functions to 6-31G\* at MP2 reduces the stretch error from +67.69 to +32.37 cm⁻¹ and raises its integrated intensity from 440 to 552 km/mol. The bend changes by only 2.47 cm⁻¹.

The largest basis, 6-311+G\*, gives a smaller stretch error (+26.87 cm⁻¹) and a better strength ratio (12.40). The bend error grows to −37.09 cm⁻¹. The combination centers move to 3597.0 and 3715.2 cm⁻¹, so the very close match of the lower band with 6-31+G\* is sensitive to basis choice.

## How to read the overlay

The green line is the [NIST/EPA gas-phase spectrum](https://webbook.nist.gov/cgi/cbook.cgi?ID=C124389&Index=0&Type=IR-SPEC), measured by Sadtler Research Labs for the US EPA, from the NIST Standard Reference Data Program collection © 2018. It contains 880 absorbance samples spaced 4 cm⁻¹ apart. The published reference centers marked on the plot come from the separate measurements linked above. A branch maximum may lie well away from a band origin.

The orange curve uses `RotationalBands` for four calculated transitions out of the vibrational ground state. This is a separate plotting step. The anharmonic solver supplies vibrational band centers and integrated intensities. The contour uses a 296 K rigid rotor with the optimized equilibrium geometry for both levels and even lower J only, consistent with the two equivalent spin-zero oxygen nuclei. [HITRAN compilation](https://lweb.cfa.harvard.edu/hitran/Download/AFCRL73.pdf#page=17)

- The bend has a central Q branch (ΔJ = 0) as well as P and R branches (ΔJ = −1 and +1). The parallel bands have P and R branches only. The client checks the allowed branches and conservation of integrated strength.
- The figure uses an illustrative Gaussian width of 8 cm⁻¹ at half maximum. The calculation omits hot bands, other isotopologues, pressure-dependent line profiles, centrifugal distortion and changes in rotational constants upon excitation.
- Each trace has its own normalization within each window. The combination pair shares a window so their relative heights remain visible. The NIST trace lacks the concentration needed to infer molar absorptivity. The heights in this plot illustrate the envelopes only. In particular, in the combination window the peak of the lower band reaches 65% of the upper peak in the NIST trace and about 25% in the simulation. The exact height ratio depends on line shape and resolution.

## Calculation and checks

The [CO₂-specific client](compare.cpp) optimizes the common C–O distance starting at 1.16 Å. Linear symmetry fixes the four mass-weighted normal directions for ¹²C¹⁶O₂. It calls the repository’s `EvaluateSurface` for electronic energies and moments, with relaxed MP2 dipoles where symmetry permits a nonzero moment. It samples 14 geometries at each of two step sizes (3 and 1.5 in mass-weighted atomic units), uses symmetry to complete the quartic potential and cubic dipole expansion, and extrapolates the derivatives to zero step. No experimental frequency or intensity enters the calculation.

The library supplies `SetVibrationalAngularMomentum` and `AnharmonicInfrared`. The main result uses vibrational configuration interaction (VCI) with all four modes, at most eight total harmonic quanta (495 basis states) and transitions through three assigned quanta. [The model table](co2-models.csv) includes harmonic results, VCI cutoffs 6, 7 and 8, and diagnostic VPT2 runs. Several VPT2 runs report resonance partners beyond the four-quanta basis, so the comparison excludes VPT2. The table reports combination or symmetric-stretch pairs only when both partners can be identified in the output through 4100 cm⁻¹. Blank fields mean no complete assignment.

- The study checked the symmetry reduction against the library’s [general calculation](compare.cpp) with analytical RHF derivatives. For each of STO-3G and 6-31G\*, both VCI8 fundamentals agree within 0.02 cm⁻¹ and both band intensities within 0.004 km/mol. The 6-31G\* combination pair also agrees within 0.04 cm⁻¹. A rerun of the STO-3G symmetry calculation changed the fundamentals by at most 0.011 cm⁻¹. Extra digits in the CSV allow numerical checks.
- Some initial general Cartesian trials failed to converge at displaced geometries. Only completed calculations are reported. The symmetry client retries failed electronic iterations with different convergence settings and stops if those fail. The Cartesian cross-check is at RHF only.
- For the plotted MP2 model, raising the VCI cutoff from seven to eight changed the fundamentals by less than 0.004 cm⁻¹ and the two combination bands by less than 0.09 cm⁻¹. Going from the half-step grid to the extrapolated field changed the fundamentals by less than 0.015 cm⁻¹. These shifts are small compared with the deviations from experiment.

## Reproducing the historical calculation

The [client](compare.cpp) now uses the same [CO₂ field implementation](../../../HartreeFock/CO2Field.h) as the current example. Its `symmetry` mode uses the linear molecule and two displacement steps. The `general` and `extrapolate` modes use the full molecular Hessian and normal-mode displacements, with step halving enabled for `extrapolate`.

Follow the [build instructions](../README.md#reproduce-from-the-saved-calculations) to configure CMake. From the repository root in PowerShell, use Python 3 and gnuplot with pngcairo to regenerate the overlay under `obj/` from the original CSV and NIST trace.

```powershell
cmake --build obj/co2-build --config Release --target hartreefock_co2_baseline
$client = './obj/co2-build/examples/co2/Release/hartreefock_co2_baseline.exe'
$here = 'examples/co2/cartesian'
Invoke-WebRequest -Uri 'https://webbook.nist.gov/cgi/cbook.cgi?Index=0&JCAMP=C124389&Type=IR' -OutFile obj/co2-nist.jdx
python -B "$here/co2_plot.py" $client obj/co2-nist.jdx '6-31+G*' obj/co2-baseline
```

To recompute the plotted model and the separate general RHF check, run the following. The client reports its own optimized distance and angular convention. The summary script adds the display name for the basis.

```powershell
& $client 'HartreeFock/6-31+g_st_.1.nw' MP2 symmetry 3 --cartesian | Set-Content -Encoding ascii obj/co2-mp2.csv
python -B "$here/summarize_co2.py" '6-31+G*' obj/co2-mp2.csv
& $client HartreeFock/sto3g.txt RHF extrapolate 0.15 --cartesian | Set-Content -Encoding ascii obj/co2-rhf.csv
python -B "$here/summarize_co2.py" STO-3G obj/co2-rhf.csv
```

The current solver gives 641.764, 2381.540, 3609.883 and 3708.942 cm⁻¹ for the Cartesian MP2/6-31+G\* bend, stretch and combination pair. Each is within 0.012 cm⁻¹ of the archived VCI8 value. The plot uses the original table.

The other symmetry runs used the same step. The basis files are `sto3g.txt`, `3-21g.1.nw`, `6-31g_st_.1.nw`, `6-31+g_st_.1.nw`, `6-311g_st_.0.nw` and `6-311+g_st_.0.nw` in `HartreeFock/`. The general RHF/6-31G\* check used `general 0.1 --cartesian`. For a fresh spherical calculation, replace `--cartesian` with `--spherical` and save the output separately from the historical CSV.
