# Water vapor with two collision models

**The general model gets the total absorption within 0.06% of the measurement, yet the pointwise error remains almost unchanged.** With line mixing, its excess absorption integrates to +6.249 cm⁻¹ and its deficit to −6.271 cm⁻¹. Their near cancellation leaves an area error of only −0.023 cm⁻¹. Splitting the [mixed spectrum](generalized.csv) at 1590.361 cm⁻¹ gives 15.96 cm⁻¹ below and 23.65 cm⁻¹ above, compared with 19.42 and 20.22 cm⁻¹ measured.

These results use independent rotors for the optical lines. Clear **Coupled H2O rotation** in **IR options** to reproduce them. The [coupled calculation](coupled.md) shows how the earlier line strengths underestimate the low-frequency side of the bend and overestimate the high-frequency side. The two errors partly cancel in the total area.

![Measured water bend and two predictions including line mixing, with residuals and the difference between predictions](generalized.png)

At the measured maximum of 1508 cm⁻¹ the general model improves the predicted absorption from 10.89% to 11.70%, still well below 18.81% measured. Both models peak at 1697 cm⁻¹, where the general prediction increases from 18.33% to 19.50% against 15.67% measured. These are maxima of the smoothed envelope. The line centers are the same in both calculations.

| Collision model | Equivalent width (cm⁻¹) | RMS error (pp) | Mean absolute error (pp) |
|---|---:|---:|---:|
| Measured | 39.6382 | | |
| Water, common capture width | 18.1753 | 4.0586 | 2.8037 |
| General, common capture width | 19.7587 | 3.8408 | 2.6347 |
| Water, state widths | 37.1071 | 2.1561 | 1.5375 |
| General, state widths | 39.6539 | 2.1583 | 1.5646 |
| Water, state widths and mixing | 37.0754 | 2.1574 | 1.5376 |
| General, state widths and mixing | 39.6154 | 2.1585 | 1.5640 |

Equivalent width integrates the absorbed fraction, 1 − T, from 1200 to 2000 cm⁻¹. Errors use percentage points of incident light over 801 samples. The [scores](generalized-scores.csv) include signed areas and differences between the model predictions. Rotational transfer accounts for most of the improvement over a common width. At this pressure and resolution adding line mixing changes either RMS error by less than 0.002 pp.

## What stays fixed

Both predictions assign the entire water column to H₂¹⁶O. Minor isotopologues in the measured sample can contribute to the residual. The [NIST/EPA stretch trace](measurement.md) lacks the gas column and pressure needed to test absolute collisional absorption, so we retain its original optically thin shape comparison.

Both calculations use the [same H₂¹⁶O line list](README.md) from spherical MP2/aug-cc-pVTZ + ΔCCSD(T)/aug-cc-pVDZ. The optical frequencies and line strengths include three-mode VCI through ten quanta, vibration-dependent rotation and 1:3 para/ortho spin weights. Only the collision calculation changes.

[DLR measurement 4](https://doi.org/10.5281/zenodo.14756766) used pure water vapor at 294.2 K and 3.013 mbar over 14.5677 m. We compare transmitted light after applying an 8 cm⁻¹ FWHM Gaussian to the [measurement](measurement.md) and each prediction. In the calculation, attenuation precedes smoothing. No line shift, peak scaling, baseline correction or fitting enters the comparison.

The [water model](collisions.md) uses the corrected equilibrium dipole and ground-state VCI rotational constants. The [general model](../../MOLECULAR_COLLISIONS.md) calculates RHF dipole and quadrupole moments and the TDHF response with spherical aug-cc-pVTZ at the [corrected equilibrium geometry](geometry.csv). It uses the equilibrium rotor for collisions. It includes dispersion and induction in capture and quadrupole channels in rotational transfer. This controlled comparison retains the water calculation's optical line list even though the ordinary general VCI workflow uses an equilibrium rotor for the spectrum.

**Dipole sensitivity.** In a separate calculation we changed only the general model's permanent dipole magnitude from 1.98747 D (RHF) to 1.83945 D (the corrected field). Both values are [computed](generalized-parameters.txt). The mixed equivalent width falls to 37.4886 cm⁻¹ while the RMS error falls slightly to 2.1543 pp. Most of the difference in area between the two models thus depends on the dipole used in the collision calculation. The near match in total area alone gives little evidence about individual line widths.

The [correlated moment comparison](correlated.md) goes further and recomputes both the dipole and the quadrupole with relaxed MP2 and a CCSD(T)−MP2 correction. It keeps these RHF predictions as a reference.

## Reproduce the comparison

From the repository root, follow the [measurement instructions](measurement.md#reproduce-the-extraction) for DLR. With Python, NumPy and gnuplot, score the [water](collisions.csv) and [general](generalized.csv) predictions.

```powershell
python -B examples/h2o/generalized.py obj/h2o-data
```

The [script](generalized.py) verifies the original [water scores](collision-scores.csv) and checks that every spectrum uses the same 801 wavenumbers. To regenerate both predictions from the saved fields, [build the water example](README.md#reproduce-from-the-command-line), then run these commands.

```powershell
$exe = './build-cmake/examples/h2o/Release/hartreefock_h2o.exe'
$tz = 'HartreeFock/aug-cc-pvtz.1.nw'
$work = 'obj/h2o-models'
New-Item -ItemType Directory -Force $work | Out-Null
& $exe spectra $tz examples/h2o $work
& $exe generalized $tz examples/h2o $work
python -B examples/h2o/generalized.py obj/h2o-data --predictions $work --dest $work
```
