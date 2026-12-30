# CO₂ with a full aug-cc-pVTZ MP2 force field

**The updated corrected calculation moves all four band origins closer to experiment.** It predicts the spacing of the combination bands within 0.72 cm⁻¹, yet both bands are still about 34 cm⁻¹ too high. The earlier uncorrected MP2/aug-cc-pVDZ calculation still has the smallest errors in all four band positions and the lowest overall gas-cell RMS error of these five models.

![Measured CO₂ absorption, previous corrected hybrid and full MP2 with recentered CCSD(T) correction](full-cc.png)

## Band origins

These are eight-quanta vibrational configuration interaction (VCI) results for ¹²C¹⁶O₂ in cm⁻¹. The references come from [NIST gas fundamentals and Raman levels](https://webbook.nist.gov/cgi/cbook.cgi?ID=B4000020&Mask=800) and [Table 1, upper levels in rows 15b and 20a](https://www.mdpi.com/1420-3049/29/21/5103). The last two columns include the coupled-cluster correction.

| Transition | Reference | MP2 DZ | Hybrid TZ | Full TZ | Hybrid + old Δ | Full + new Δ |
|---|---:|---:|---:|---:|---:|---:|
| Bend | 667.38 | 659.04 | 708.08 | 692.78 | 710.05 | 693.36 |
| Asymmetric stretch | 2349.16 | 2350.35 | 2409.83 | 2397.90 | 2372.16 | 2361.81 |
| Lower combination | 3612.84 | 3598.33 | 3723.53 | 3679.65 | 3689.94 | 3646.85 |
| Upper combination | 3714.78 | 3682.48 | 3822.94 | 3782.34 | 3788.49 | 3749.51 |
| Lower Raman level | 1285.40 | 1260.96 | 1322.23 | 1294.92 | 1331.27 | 1302.28 |
| Upper Raman level | 1388.15 | 1355.03 | 1436.88 | 1409.50 | 1442.81 | 1415.88 |

The corrected pair is separated by **102.66 cm⁻¹** compared with 101.94 cm⁻¹ observed. The midpoint is 34.37 cm⁻¹ high. About 12.65 cm⁻¹ of that error is shared with the asymmetric stretch. Subtracting the asymmetric stretch from both combinations leaves errors of +21.36 and +22.08 cm⁻¹ in the excitation energies of the two mixed levels. The symmetric stretch and bending overtone mix through Fermi resonance, so assigning the whole residual to the bend would overstate what this comparison establishes.

### Which changes mattered?

1. **Higher derivatives.** The MP2 harmonic bend remains 713.50 cm⁻¹. The calculated anharmonic shift changes from −5.43 to −20.72 cm⁻¹. This brings the fundamental down by 15.30 cm⁻¹. Both combination origins fall by more than 40 cm⁻¹ at the same MP2 geometry. The new potential accounts for the change in energy levels.
2. **Dipoles.** Repeating the full MP2 calculation with the old dipole derivatives leaves the band origins unchanged. Updating the dipoles raises the cold bend strength from 41.62 to 43.90 km/mol and the two combination strengths from 7.95 and 5.98 to 8.17 and 6.14 km/mol. The rest of the intensity changes also reflect the different vibrational wavefunctions.
3. **Correction center.** Applying the new Δ grid to the previous hybrid changes the bend by +0.19, the asymmetric stretch by +0.10 and the two combinations by +0.53 and +0.77 cm⁻¹. All four changes are small compared with the improvement from the new MP2 potential. For full TZ, adding the recentered correction lowers the stretch by 36.09 cm⁻¹ and the two combinations by about 32.8 cm⁻¹. It raises the bend by 0.58 cm⁻¹. The corrected C–O bond length is 1.160827 Å, inside the new grid.

## Absolute absorption

| RMS error in percentage points | MP2 DZ | Hybrid TZ | Full TZ | Hybrid + old Δ | Full + new Δ |
|---|---:|---:|---:|---:|---:|
| Asymmetric stretch, 2240–2480 cm⁻¹ | 6.92 | 63.74 | 55.44 | 35.09 | 23.85 |
| Combinations, 3500–3850 cm⁻¹ | 27.51 | 29.49 | 35.91 | 34.67 | 30.57 |
| All 19,498 samples, 1900–6600 cm⁻¹ | 7.71 | 16.53 | 15.93 | 12.36 | 9.96 |

The uncorrected MP2 combination origins improve while the trace error increases. More of the upper band enters the comparison window and the strengths change. With the recentered correction, the integrated absorbed fraction over the combination window is **70.45 cm⁻¹** versus 83.62 cm⁻¹ measured. In the stretch window the corresponding values are 118.50 and 120.22 cm⁻¹. The stretch has nearly the right area but its displaced center still causes a large transmission error. The [optical path comparison](dz-correction.md) isolates the excess absorption in the original plots.

![Measured gas-cell absorption and the uncorrected hybrid and full MP2 calculations](full-mp2.png)

The gas cell does not cover the bend. The [NIST/EPA gas spectrum](https://webbook.nist.gov/cgi/cbook.cgi?ID=C124389&Index=0&Type=IR-SPEC) lacks a known gas column and temperature. For this shape comparison alone, each trace is divided by its own peak and the calculations assume 296 K and an 8 cm⁻¹ Gaussian instrument response. The corrected bend RMS error drops from 32.95% to 27.27% of peak even though its origin is still 25.98 cm⁻¹ high.

![NIST/EPA bend compared with the hybrid and full predictions](full-bend.png)

The [geometries and harmonic modes](full-harmonic.csv), [VCI positions and intensities](full-bands.csv), [absolute scores](full-scores.csv), [gas-cell transmissions](full-predictions.csv), [bend spectra](full-bend.csv) and [bend scores](full-bend-scores.csv) include all five calculations. The measured samples stay in their source archives.

## What was calculated

The [previous hybrid](triple-zeta.md) used MP2/aug-cc-pVTZ for geometry and the three independent harmonic force constants. Its cubic and quartic potential and dipole derivatives came from aug-cc-pVDZ. **Full TZ** uses the project's all-electron MP2 calculation with 165 Cartesian aug-cc-pVTZ functions for all those terms. Both models have the same MP2 equilibrium bond length of 1.163928 Å. The new field reads only the equilibrium radius from the old field.

The corrected models add CCSD(T) minus MP2 evaluated with the same 6-31+G* basis as before. I calculated the difference again around the new MP2 minimum, including the electric-field response. The previous correction was centered at 1.18 Å. The composite calculation minimizes the sum of the two potentials, translates the tensors to its own equilibrium and recomputes rotation and vibrational mixing. The triple-zeta designation applies to the MP2 part.

None of the electronic or spectroscopic calculations use observed line positions, strengths, scale factors, baseline offsets or an empirical line list. For the [Dammann et al. measurement, condition 1](https://www.sciencedirect.com/science/article/pii/S0022407324002280), the gas is nominally pure CO₂ at 296.75 K and 1.02 bar. The revised [gas-cell protocol](cell.md) assumes the 30.28 mm gas path from the cell design and documents the conflicting units in the paper. The calculation uses four isotopologues, thermal transitions, Doppler broadening and the prior calculated self width of 0.0560182 cm⁻¹/atm. The instrument response at 1 cm⁻¹ acts on transmitted intensity after saturation. A single collision width and the untruncated Voigt wings remain approximations.

## Electronic and numerical checks

* The [MP2 grid](mp2-avtz-full-points.csv) contains 32 distinct geometries shared by three displacement grids. Two additional bend geometries test the potential away from equilibrium. Blank dipole entries denote these energy-only checks. The [primary field](mp2-avtz-full.field) extrapolates the derivatives from steps of 3 and 6 in mass-weighted atomic units. A separate calculation uses 1.5 and 3. Larger steps reduce the effect of roundoff on fourth derivatives.
* The closed-shell analytical MP2 dipole path transforms integrals with at least one occupied index, sums the two spin contributions analytically and solves for the relaxed density. It avoids storing the full virtual integral tensor. Small-system tests compare against the original spin-orbital implementation and direct energy differences. At a mixed bend and asymmetric stretch displacement of 6 in each mode, [eight finite-field energies](mp2-avtz-field-check.csv) at ±0.0005 and ±0.001 atomic units give both dipole components within 9 × 10⁻⁹ atomic units of the analytical values.
* The [new correction](ccsd-t-minus-mp2-631plus-avtz.field) uses [23 zero-field and 36 signed field probes](ccsd-t-minus-mp2-631plus-avtz-probes.csv) with nuclear steps of 1.5 and 3 and electric fields of ±0.0005 atomic units. Each energy difference uses one common RHF reference in the same field.
* [check_full.py](check_full.py) independently reconstructs the Taylor coefficients from the raw points using square interpolation systems. It checks the gradient, dipoles and local bend potential, then recalculates the origins and intensities with alternate grids, dipoles, corrections and VCI cutoffs. The additional calculations are diagnostics only. [Numerical results](full-checks.csv)

For the four IR bands, halving the MP2 displacement changes the full and corrected origins by at most 0.36 cm⁻¹. Using the finer correction grid alone changes them by less than 0.009 cm⁻¹. Increasing the VCI cutoff from eight to twelve quanta changes them by less than 0.13 cm⁻¹. These checks cover numerical convergence within the local model.

**The quartic expansion has a limited range.** The coefficient of the pure fourth-order bend changes sign from positive at DZ to negative at TZ. At the two independent bend displacements of 18 and 30 mass-weighted atomic units, the actual electronic energy exceeds the quartic prediction by 0.99 and 13.84 cm⁻¹. The polynomial describes a neighborhood of the minimum. The VCI check cannot establish its accuracy at larger amplitudes.

## Reproduction

Use the [build instructions](README.md#reproduce-from-the-saved-calculations) and the [experimental data downloads](triple-zeta.md#numerical-checks-and-reproduction). The commands below run from the project root in PowerShell. The first block uses the saved electronic calculations.

```powershell
cmake --build obj/co2-build --config Release --target hartreefock_co2 hartreefock_boundary_tests
ctest --test-dir obj/co2-build -C Release --output-on-failure
$exe = './obj/co2-build/examples/co2/Release/hartreefock_co2.exe'
python -B examples/co2/test_cell.py
python -B examples/co2/check_full.py $exe obj/full-study
python -B examples/co2/full_zeta.py $exe obj/jqsrt-co2.zip obj/full-study --nist obj/co2-nist.jdx --jobs 3
```

To regenerate these Cartesian fields, use the same Cartesian MP2 minimum for all three electronic calculations. Each job requires several GB of available memory. Omit the `4` before `--cartesian` to run one point at a time. The saved files in this directory stay unchanged. For the spherical model, [optimize its geometry first](spherical.md#checks-and-reproducibility).

```powershell
$minimum = 'examples/co2/mp2-avtz.field'
& $exe full HartreeFock/aug-cc-pvtz.1.nw $minimum obj/mp2-avtz-full 4 --cartesian
& $exe check-field HartreeFock/aug-cc-pvtz.1.nw $minimum obj/mp2-avtz-field-check.csv 4 --cartesian
& $exe correction 'HartreeFock/6-31+g_st_.1.nw' $minimum obj/ccsd-t-minus-mp2-631plus-avtz 4 --cartesian
& $exe origins obj/mp2-avtz-full.field obj/vci12.csv obj/ccsd-t-minus-mp2-631plus-avtz.field 12
```
