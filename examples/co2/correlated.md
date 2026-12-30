# CO₂ spectra with correlated collision moments

**Relaxed MP2 closes most of the gap between the general and specialized collision calculations in pure CO₂.** Adding the CCSD(T) correction gives an intermediate result. In nitrogen the difference is much smaller. Neither change fixes the visibly displaced CO₂ peaks.

## Pure CO₂

![Measured pure CO₂ absorption and four predictions with line mixing. The strips below each overlay show the general MP2 and composite spectra minus the specialized result.](correlated/pure.png)

For [Dammann et al., condition 1](collisions.md#what-changed) we used 296.75 K, 1.02 bar and the [assumed 30.28 mm path](cell.md). The authors print a length ten times larger. This comparison keeps the earlier instrument-based choice and the sinc² response with first zero at 1 cm⁻¹.

The table gives equivalent widths in cm⁻¹ with line mixing. This is the integral of the absorbed fraction, 1 − T. The last row gives RMS errors in percentage points of incident light over 19,498 measured samples.

| Region | Measured | Specialized | General RHF | General MP2 | General composite |
|---|---:|---:|---:|---:|---:|
| Combination bands, 3500–3850 cm⁻¹ | 83.621 | 83.762 | 87.696 | 83.752 | 84.381 |
| Asymmetric stretch, 2240–2480 cm⁻¹ | 120.225 | 121.434 | 122.595 | 121.411 | 121.598 |
| Weak bands, 4600–5400 cm⁻¹ | 4.759 | 4.211 | 4.234 | 4.211 | 4.215 |
| Full range, 1900–6600 cm⁻¹ | 210.480 | 213.626 | 218.795 | 213.611 | 214.436 |
| Full-range RMS error (pp) | | 3.620 | 3.706 | 3.617 | 3.627 |

The general model's [R(20) half-width](correlated/R-widths.csv) for ¹²C¹⁶O₂ falls from 0.13341 cm⁻¹/atm at RHF to 0.10990 at MP2 and 0.11334 with the correction. Narrower lines absorb less in the gaps between saturated cores. In the combination bands the area error falls from +4.87% to +0.16% and +0.91%, respectively. The [strongest sampled peak](correlated/combination-peaks.csv) remains at 3722.17 cm⁻¹ in all four calculations, 7.47 cm⁻¹ below the measured maximum. The line centers stay fixed and the impact model omits pressure shifts.

**Line mixing changes the conclusion depending on the metric.** With composite moments, mixing improves the calculated full-range area from 220.510 to 214.436 cm⁻¹ but raises the RMS error from 3.499 to 3.627 pp. The corresponding MP2 RMS errors are 3.493 and 3.617 pp. See the [scores](correlated/scores.csv) and [transmission curves](correlated/transmission.csv) for all controls. The smaller RMS error with MP2 here does not establish that its moments are intrinsically more accurate.

## Bend in nitrogen

![Measured CO₂ bend in three nitrogen cells and four predictions. The lower strips resolve sub-percentage-point differences between the collision models.](correlated/bend.png)

The [Bulanin measurements](bend-cell.md#measurement-provenance) contain 1% CO₂. As before we assume 99% N₂ and use the original wavenumber-dependent Gaussian instrument response. Each entry below gives the RMS error over the [tabulated samples](correlated/bend/comparison.csv) from 580 to 770 cm⁻¹, in percentage points. All four predictions include mixing.

| Cell | Specialized | General RHF | General MP2 | General composite |
|---|---:|---:|---:|---:|
| 2 · 213 K, 0.1976 atm, 4.97 m | 6.828 | 6.798 | 6.781 | 6.792 |
| 11 · 293 K, 0.010 atm, 48.74 m | 7.034 | 7.021 | 7.036 | 7.026 |
| 7 · 293 K, 1.003 atm, 48.74 m | 7.842 | 7.855 | 7.861 | 7.857 |

Replacing RHF moments by the composite moments [changes absorption](correlated/changes.csv) by at most 0.087 pp here, compared with 4.013 pp in the pure-gas combination bands. Cells 2 and 11 retain the 670 cm⁻¹ calculated peak against 669 cm⁻¹ measured. The [registration uncertainty](bend-cell.md#reading-the-comparison) is comparable to this separation. Cell 7 is saturated through the center. The [full scores](correlated/bend/scores.csv) include both shoulders and the widths-only controls. The [denser predictions](correlated/bend/prediction.csv) supply the curves between measurements.

## What changed

We repeated the [four-cell comparison](generalized.md) with two additional calculations of the permanent multipoles in the [general collision model](../../MOLECULAR_COLLISIONS.md). **MP2** uses relaxed all-electron MP2/aug-cc-pVTZ moments. **Composite** adds CCSD(T) minus MP2 in aug-cc-pVDZ. Both use spherical functions and the same MP2/aug-cc-pVTZ equilibrium geometries as the earlier RHF calculation. Each method applies to **both** collision partners.

| Permanent moments | CO₂ Qzz | N₂ Qzz | CO₂ × CO₂ | CO₂ × N₂ |
|---|---:|---:|---:|---:|
| [RHF](generalized/parameters.csv) | −3.82507 | −0.89369 | 14.6312 | 3.4184 |
| [Relaxed MP2](correlated/parameters-mp2.csv) | −3.07436 | −1.17148 | 9.4517 | 3.6016 |
| [Composite](correlated/parameters-composite.csv) | −3.18202 | −1.09967 | 10.1253 | 3.4992 |

Both permanent dipoles vanish by symmetry. The table gives axial quadrupoles and their products in atomic units. The leading rotational transfer interaction depends on the product. Going from RHF to composite reduces that product by 31% for CO₂ self collisions but changes it by only 2.4% for CO₂–N₂. The two molecules' changes largely cancel in the mixture. The rates depend nonlinearly on these products.

The [calculation](../../HartreeFock/CollisionParameters.cpp) contracts the relaxed MP2 density with the quadrupole operator. For the correction it differentiates the CCSD(T) minus MP2 energy using opposite axial field gradients of magnitude 10⁻⁵ au. The relaxed MP2 moments agree with the independent [CO₂](collisions/quadrupole.csv) and [N₂](bend-cell/n2.csv) finite-field values to within 2.4 × 10⁻⁸ au. All three methods use the same [TDHF dispersion](correlated/oscillators.csv). Only the permanent moments change in the general solver.

## Comparison protocol

All models use the same [spherical MP2 field](spherical/mp2.field) and [CCSD(T) correction](spherical/delta.field) for the optical calculation. This includes the RHF collision control. The calculation uses four isotopologues, VCI through eight basis quanta, lower and final cutoffs of three and six, thermal rotational populations, Doppler profiles and Beer–Lambert attenuation before the detector. No measured line positions, fitted widths, shifts or intensity scales enter the predictions.

“Specialized” is the [original CO₂ collision model](collisions.md). It uses the independent MP2 moments with its own rotation and transfer approximations. The [comparison script](correlated.py) replays it and the earlier RHF and finite-field controls. It checks identical optical bands, rotor constants and thermal transition tables for every model in a cell. The earlier detector predictions reproduce at the saved precision. Switching from independent finite-field to relaxed MP2 moments within the general solver changes the mixed transmission by less than 1.7 × 10⁻⁹. See also the [mesh and collision quadrature checks](correlated/checks.csv).

## Reproduce

Follow the [build](README.md#reproduce-from-the-saved-calculations) and [DTU archive](triple-zeta.md#numerical-checks-and-reproduction) instructions. The [bend measurements](bend-cell/experiment.csv) are included. Run from the repository root with Python, NumPy and gnuplot. These commands recompute the two electronic responses and the spectra in a separate directory.

~~~powershell
cmake --build obj/co2-build --config Release --target hartreefock_co2 hartreefock_co2_response
$bin = './obj/co2-build/examples/co2/Release'
$out = 'obj/correlated-co2/results'
& "$bin/hartreefock_co2_response.exe" HartreeFock/aug-cc-pvtz.1.nw examples/co2/spherical/optimization.csv.minimum examples/co2/bend-cell/n2.csv $out --composite HartreeFock/aug-cc-pvdz.1.nw 3
python -B examples/co2/correlated.py "$bin/hartreefock_co2.exe" obj/jqsrt-co2.zip obj/correlated-co2 --cache $out --dest $out
~~~

The final integer limits electronic jobs. Zero selects automatically. To use the archived response, skip the executable invocation and omit `--cache $out`. The script performs 38 native spectrum calculations. Use `--predict-only` to stop before reading measured transmissions and `--rescore` to reuse completed spectra in the same work directory.

Add `--check-property` to the Python command to run the pure cell through the desktop property workflow as well. This repeats the electronic response, verifies that Auto chooses the CCSD(T) correction and compares all 19,585 detector points with an independent convolution of the composite opacity. The maximum difference in absorbed fraction was 2.44 × 10⁻¹⁰ or less.
