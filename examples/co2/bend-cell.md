# How strong are the CO₂ bending shoulders?

**The shoulders are a little low in the 213 K cell and a little high in the low-pressure 293 K cell.** The most conspicuous error in both is the horizontal displacement of the central feature. On the experimental grid the calculation peaks at 670 cm⁻¹, the measurement at 669 cm⁻¹. Moving the curves into alignment would hide part of the error.

![Measured points and predictions with and without mixing in two unsaturated cells, with the two shoulder windows shaded](bend-cell/shoulders.png)

## Reading the comparison

The [general molecular calculation](generalized.md#bend-in-nitrogen) and [correlated moments](correlated.md#bend-in-nitrogen) repeat these three measurements with the same optical lines and detector response. This page uses the specialized CO₂ model.

The vertical axis gives **100 × (1 − T)**, the percentage of incoming light absorbed. A reading of 50% means half the light gets through the cell. The lower plot has a shorter axis. Neither curve has been divided by its peak. In the [earlier NIST/EPA bend figure](collisions.md#why-the-bend-has-wings) a reading of 50% meant half of that spectrum's own largest sampled absorbance or calculated intensity density. The NIST record lacked the gas column needed for an absolute prediction.

Each entry below gives **measured → calculated** mean absorption in percent. We integrated by trapezoids over the same irregular measurement points and divided by window width. The windows are fixed for every pressure and both calculations. They identify regions where branches overlap, so they cannot isolate a single branch's intensity.

| Spectrum | P side, 645–662 cm⁻¹ | Center, 662–674 cm⁻¹ | R side, 674–690 cm⁻¹ |
|---|---:|---:|---:|
| 2 · 213 K | 44.52 → 42.52 | 58.31 → 58.61 | 45.93 → 44.41 |
| 11 · 293 K, low pressure | 7.57 → 8.70 | 20.21 → 21.04 | 7.34 → 7.85 |
| 7 · 293 K, high pressure | 99.92 → 100.00 | 99.68 → 100.00 | 99.89 → 100.00 |

* **Rotation.** At 657 cm⁻¹ in spectrum 2, removing the P branch reduces calculated absorption from 45.23% to 3.91%. At 680 cm⁻¹ removing R reduces it from 48.48% to 0.76%. The shoulder at 650 cm⁻¹ is more complicated. Removing P still leaves 25.03% absorption, with 24.54% from Q alone. The calculated ¹⁶O–¹³C–¹⁶O bend origin lies at 650.42 cm⁻¹. [The branch controls](bend-cell/branches.csv) retain all four isotopologues and hot bands. Each control omits lines before saturation and detector averaging. The changes in absorption are not additive.
* **Position.** Central peak heights are 87.3% measured and 89.7% calculated in spectrum 2, 48.7% and 49.4% in spectrum 11. The offset makes the error much larger on the steep sides. At 668 cm⁻¹ in spectrum 2 we get 59.4% instead of 82.7%, and at 671 cm⁻¹ we get 83.8% instead of 59.3%. The sampled maximum differs from a vibrational origin. Our [cold 626 origin](spherical.md) is 669.45 cm⁻¹. Rotation, line shape and sampling affect the position of the envelope. The [original comparison, sections 4–5](https://ntrs.nasa.gov/api/citations/19780016457/downloads/19780016457.pdf#page=10) reports frequency registration uncertainty up to 1 cm⁻¹ and discusses possible registration errors near the center. We use the original table with no correction.
* **Uncertainty.** [Table 4](https://ntrs.nasa.gov/api/citations/19780016457/downloads/19780016457.pdf#page=15) gives errors in absolute transmission of about 1.6 percentage points for spectrum 2 and 3.5 points for the 293 K long cell around the center. These are pointwise scales. The measurements do not supply a covariance matrix for window means. A consistent large deficit in the P and R strengths is unsupported. In the most opaque cell both shoulders are essentially black, so even substantially different line strengths could give the same reading.

## The full measured interval

![Absolute absorption between 580 and 770 inverse centimeters for all three gas conditions](bend-cell/comparison.png)

| Spectrum | Measured equivalent width (cm⁻¹) | J widths only | J widths + mixing | RMS error, widths only → mixed (percentage points) |
|---|---:|---:|---:|---:|
| 2 | 29.78 | 29.54 | 29.33 | 6.53 → 6.83 |
| 11 | 7.43 | 8.01 | 7.99 | 7.01 → 7.03 |
| 7 | 140.76 | 145.58 | 144.50 | 8.17 → 7.84 |

Equivalent width is the integral of 1 − T on the measured grid. RMS weights each tabulated sample equally, giving the finely sampled center more influence. Line mixing makes little difference to the shoulders at the lower pressures and slightly worsens the pointwise error. It improves the high-pressure result over 580–770 cm⁻¹. The satellite features near 618 and 720 cm⁻¹ still have visible position errors. See [measurements and model at the same frequencies](bend-cell/comparison.csv), [all scores](bend-cell/scores.csv) and [the prediction at 0.25 cm⁻¹ intervals](bend-cell/prediction.csv).

## Measurement provenance

The [laboratory transmission table](https://ntrs.nasa.gov/api/citations/19780016457/downloads/19780016457.pdf#page=18) is Appendix 1 of NASA TM-75102, a 1978 translation of the Soviet-American meteorology report. Section 4 explicitly identifies these as measurements. The [gas conditions in Table 3](https://ntrs.nasa.gov/api/citations/19780016457/downloads/19780016457.pdf#page=14) and the appendix header agree for these three columns. [Miskolczi, HARTCODE §III, Table III-1 and following page](https://www.researchgate.net/publication/287994595_HIGH_RESOLUTION_ATMOSPHERIC_RADIATIVE_TRANSFER_CODE_H_A_R_T_C_O_D_E_Version_No_01) identifies the matching Bulanin measurements as **1% CO₂ by volume**, and supplies the Gaussian response. We take the remaining 99% as N₂ from [Feigelson et al., Figure 3 and Table 2](https://www.gfdl.noaa.gov/bibliography/related_files/emf9101.pdf#page=5), which identifies a 1:99 CO₂/N₂ mixture for the same experimental series. That paper selects other conditions. The NASA appendix does not independently specify the balance gas.

| NASA column | HARTCODE ID | Temperature | Total pressure | Path | CO₂ molecules/cm² from ideal gas law |
|---|---:|---:|---:|---:|---:|
| 2 | 6 | 213 K | 0.1976 atm | 4.97 m | 3.384 × 10¹⁹ |
| 11 | 10 | 293 K | 0.010 atm | 48.74 m | 1.221 × 10¹⁹ |
| 7 | 8 | 293 K | 1.003 atm | 48.74 m | 1.224 × 10²¹ |

The 30.28 mm path belongs to the [separate DTU experiment](collisions.md). The pressure of spectrum 2 rounds to 0.198 atm in HARTCODE. We used the extra digit in the original table. Calculated molecular columns agree with the reported ones within 0.3%.

Two independent readings of the [transcribed data](bend-cell/experiment.csv) were checked against the scan. Empty cells indicate unresolved digits at 598 cm⁻¹ in spectra 2 and 7 and 640 and 720 cm⁻¹ in spectrum 11. Scores skip them in both traces and integrate between the remaining points. We retain 71, 70 and 71 samples for spectra 2, 11 and 7. At 668 cm⁻¹ in spectrum 11 we read 0.526. The last digit is faint, with 0.525 a possible alternative. This affects neither shoulder window. The source PDF has SHA-256 `88ae86c636b439be44f7df7f848d0fc37e5990af1c312ec0837f641fcea8a90a`.

## Calculation

The [comparison program](bend_cell.py) computes every spectrum before reading experimental transmission. No fitted widths, line lists, frequency shifts, peak factors or baseline corrections enter the model.

1. Reuse the project's [spherical MP2/aug-cc-pVTZ field](spherical/mp2.field) and [CCSD(T) minus MP2/aug-cc-pVDZ field](spherical/delta.field). Recompute thermal VCI with eight basis quanta, lower and final cutoffs of three and six, four natural isotopologues, rotational lines and Doppler widths. The sample's isotope composition is assumed natural.
2. [Compute the partner](n2.cpp) with spherical all-electron MP2/aug-cc-pVTZ. The N₂ bond is 1.109664 Å and its equilibrium rigid-rotor constant is 1.955332 cm⁻¹. The finite-field quadrupole is −1.171481 ea₀². Integrating the product of the two isotropic TDHF polarizabilities on the imaginary frequency axis gives CO₂–N₂ C₆ = 102.900463 Eₕa₀⁶. The [independent sum over excited states](bend-cell/n2.csv) agrees within 3 × 10⁻¹² atomic units.
3. [Compute collision rates](../../HartreeFock/CO2Collisions.cpp) separately for each partner. The [self model](collisions.md#collision-calculation) uses the CO₂ rotational spacing for both partners. For nitrogen we use the CO₂–N₂ reduced mass, both quadrupoles, the cross dispersion and the N₂ rotational energies with even/odd ¹⁴N₂ spin weights 6 and 3. Add the relaxation matrices with weights 0.01 and 0.99 and multiply by **total** pressure. Only CO₂ absorbs. Its ideal-gas column uses **partial** pressure. The model approximates glancing collisions by straight trajectories and transfers coherence only within a branch. It omits pressure shifts, speed dependence of line profiles and interbranch mixing.
4. Calculate monochromatic transmission by Beer–Lambert on 570–780 cm⁻¹. Average **transmission** with the reported instrument response. At detector wavenumber ν the Gaussian HWHM is h = 0.00537ν − 1.64 below 637 cm⁻¹ and 0.00402ν − 1.345 above. We take the upper expression at the breakpoint. Weights are proportional to exp[−ln(2) (Δν/h)²] on ±3h and have unit sum. The resulting FWHM near 667 cm⁻¹ is 2.67 cm⁻¹. Normalizing the detector weights preserves a constant incident signal.
5. [Grid checks](bend-cell/checks.csv) use fine steps of 0.002, 0.00025 and 0.005 cm⁻¹ respectively. Doubling these spacings changes transmission by less than 3 × 10⁻⁸. Doubling the nitrogen collision quadrature order changes tested R widths by less than 1.5 × 10⁻⁷ cm⁻¹/atm. Summing the separate P, Q and R monochromatic absorbances reproduces the full transmission to 3 × 10⁻¹³.

## Reproduction

In the desktop **CO2 preset → IR options**, select **Natural CO2**, **Calculated CO2 widths**, **J-dependent widths**, **N2 balance gas** and **Line mixing**. For spectrum 2 enter 213 K, 0.2002182 bar, 0.01 absorber fraction, 4970 mm and a Gaussian FWHM of 2.67 cm⁻¹. Choose absorbed fraction, 0.25 cm⁻¹ sample spacing and a range of 580–770 cm⁻¹. The desktop Gaussian width is fixed at its approximate value near the bend. The script below implements the laboratory's varying resolution across the full interval.

From a [configured build](README.md#reproduce-from-the-saved-calculations), with NumPy and gnuplot installed, run the following in PowerShell. The dedicated `hartreefock_co2_n2` executable uses spherical functions for both molecules and checks that the saved MP2 field uses the same spherical basis. It needs no angular flag. Skip this step to reuse the supplied partner CSV. The archived CO₂ fields can be regenerated via the [electronic calculation](spherical.md#checks-and-reproducibility).

```powershell
cmake --build obj/co2-build --config Release --target hartreefock_co2 hartreefock_co2_n2 hartreefock_boundary_tests
$bin = './obj/co2-build/examples/co2/Release'
& "$bin/hartreefock_co2_n2.exe" HartreeFock/aug-cc-pvtz.1.nw examples/co2/spherical/mp2.field examples/co2/bend-cell/n2.csv
python -B examples/co2/bend_cell.py "$bin/hartreefock_co2.exe" obj/bend-run --dest obj/bend-run/results
python -B examples/co2/test_cell.py
ctest --test-dir obj/co2-build -C Release -R 'vibrations|anharmonic|properties' --output-on-failure
```
