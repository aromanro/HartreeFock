# CO₂ with general and specialized collision models

**The specialized model is closer for the strong pure-gas bands. The two models give nearly the same bend in nitrogen.** Changing just the general model’s quadrupoles to our independently calculated MP2 values removes almost all the difference in pure CO₂. Neither model fixes the displacement of the combination bands.

Here “general” uses RHF moments. The [correlated moment comparison](correlated.md) adds automatically calculated relaxed MP2 and CCSD(T)-corrected moments to both gas calculations.

## Pure CO₂

![Measured and predicted absorbed light in three CO₂ windows with the difference between the two predictions below each overlay](generalized/pure.png)

We used [Dammann et al., condition 1](collisions.md#what-changed) at 296.75 K and 1.02 bar, with the **30.28 mm** optical path assumed for the DTU cell. All curves show absolute absorption, 100 × (1 − T). The table gives equivalent widths, the integral of 1 − T in cm⁻¹, and root mean square errors in percentage points of incident light. Both predictions include state-dependent widths and line mixing. The strips below the overlays show **general minus specialized absorption**, each on its own scale.

| Window (cm⁻¹) | Measured area | Specialized area | General area | Specialized RMS | General RMS |
|---|---:|---:|---:|---:|---:|
| Combination bands, 3500–3850 | 83.621 | 83.762 | 87.696 | 9.063 | 9.309 |
| Asymmetric stretch, 2240–2480 | 120.225 | 121.434 | 122.595 | 11.443 | 11.686 |
| Weak bands, 4600–5400 | 4.759 | 4.211 | 4.234 | 0.769 | 0.760 |
| Full range, 1900–6600 | 210.480 | 213.626 | 218.795 | 3.620 | 3.706 |

The general model overestimates the combination area by **4.87%**, compared with **0.17%** for the specialized one. The largest change in absorbed light is 4.76 percentage points. At the two [peak locations](generalized/combination-peaks.csv), comparing all curves at the same wavenumber shows why extra absorption helps in one place and hurts in another.

| Wavenumber (cm⁻¹) | Measured | Specialized | General | General with MP2 quadrupoles |
|---:|---:|---:|---:|---:|
| 3722.17 | 70.26% | **85.32%** | **87.85%** | **85.28%** |
| 3729.64 | **85.54%** | 76.42% | 80.01% | 76.41% |

All three calculations place the strongest sampled peak **7.47 cm⁻¹ low**. Their optical line positions are identical. These impact models omit pressure shifts. Broadening can change the envelope maximum but cannot correct the underlying vibrational frequencies.

**Effect of line mixing.** In the general model, adding mixing brings the combination area from 88.08 to 87.70 cm⁻¹ and the stretch area from 127.53 to 122.59 cm⁻¹. Pointwise RMS errors rise from 9.20 to 9.31 and from 10.85 to 11.69 pp respectively. Over the full spectrum, the common capture width, individual widths and mixed lines give RMS errors of 3.925, 3.571 and 3.706 pp. The corresponding specialized results are 3.925, 3.495 and 3.620 pp. [All scores](generalized/scores.csv) and [predictions at the 19,498 measured wavenumbers](generalized/transmission.csv) include these controls.

## Bend in nitrogen

![Three CO₂ bend measurements with calculated curves and differences between the two models](generalized/bend.png)

The [Bulanin measurements](bend-cell.md#measurement-provenance) contain 1% CO₂. We assume N₂ for the other 99% as in the original comparison. The table uses 580–770 cm⁻¹, with the same area and error units as above. RMS gives each tabulated sample equal weight. Trapezoidal areas account for the irregular spacing. The plotted curves also include calculations between the measured points.

| Cell and conditions | Measured area | Specialized area | General area | Specialized RMS | General RMS |
|---|---:|---:|---:|---:|---:|
| 2 · 213 K, 0.1976 atm, 4.97 m | 29.777 | 29.334 | 29.277 | 6.828 | 6.798 |
| 11 · 293 K, 0.010 atm, 48.74 m | 7.425 | 7.995 | 7.974 | 7.034 | 7.021 |
| 7 · 293 K, 1.003 atm, 48.74 m | 140.763 | 144.502 | 144.425 | 7.842 | 7.855 |

The models differ by at most **0.365 pp** at the [measured wavenumbers](generalized/bend/comparison.csv). In cells 2 and 11 the measured maximum is at 669 cm⁻¹ and both predictions peak at 670 cm⁻¹. The [reported registration uncertainty](bend-cell.md#reading-the-comparison) is comparable to this separation. In cell 2 the general model still underestimates the mean absorption in the two [shoulder windows](generalized/bend/scores.csv), giving 42.38% and 44.25% against 44.52% and 45.93%. In cell 11 it still overestimates both. Cell 7 is saturated through the center, so the wings and satellite bands carry more information.

## Why the models differ

The [general model](../../MOLECULAR_COLLISIONS.md) recomputes RHF permanent moments and TDHF response with spherical aug-cc-pVTZ at the same MP2 equilibrium distances as the [specialized collision calculation](collisions.md#collision-calculation). The new [response](generalized/parameters.csv) and [oscillator strengths](generalized/oscillators.csv) give dispersion coefficients of 142.533 for CO₂–CO₂ and 102.900 for CO₂–N₂ in atomic units. These agree with the independent [self](spherical/dispersion.csv) and [cross](bend-cell/n2.csv) calculations to better than 2 × 10⁻¹¹ atomic units.

| Quadrupole Qzz (atomic units) | General RHF | Project MP2 |
|---|---:|---:|
| [CO₂](collisions/quadrupole.csv) | −3.82507 | −3.07436 |
| [N₂](bend-cell/n2.csv) | −0.89369 | −1.17148 |

The leading quadrupole interaction depends on the product of the partners’ moments. Its magnitude increases by about 55% for CO₂–CO₂ with the RHF moments. For CO₂–N₂ the opposite changes largely cancel, reducing the product by about 5%. The rate calculation is nonlinear. For instance, the [626 R(20) half-width](generalized/R-widths.csv) changes from 0.10995 to 0.13341 cm⁻¹/atm in pure CO₂. Broader lines absorb more in the gaps between saturated cores even when integrated optical depth hardly changes.

**Controlled check.** Replacing only the general model’s permanent quadrupoles with our finite-field MP2 values gives 0.10990 cm⁻¹/atm for R(20). The mixed combination and stretch areas become 83.752 and 121.411 cm⁻¹, with RMS errors of 9.061 and 11.426 pp. Across the pure-gas spectrum the maximum change relative to the specialized result falls from 4.76 to 0.25 pp. This calculation uses no experimental parameters. It isolates the role of the moments without assuming that either electronic approximation gives exact line widths.

Other differences remain. The general collision model uses each isotopologue’s mass and equilibrium rotational constant, while the specialized model uses a common CO₂ collision mass and ground vibrational rotational constants. In the general calculation the self bath uses the absorbing isotopologue, with even J for equivalent spin-zero ends. Nitrogen has 6:3 even/odd weights. The general solver includes ΔJ = ±1 losses in excited bending ladders and angular recoupling in coherence transfer. The [linear molecule routine](../../HartreeFock/MolecularCollisions.cpp) restricts mixing to the same vibrational pair, branch, bending angular momenta, e/f labels and total parity. It omits transfer between e/f partners. These are approximate impact calculations.

## Reproduction and checks

We held the [spherical MP2/aug-cc-pVTZ and ΔCCSD(T)/aug-cc-pVDZ fields](spherical.md#checks-and-reproducibility) fixed. Both solvers use the same four isotopologues, VCI cutoffs, thermal populations, optical transition strengths, Doppler profiles and columns. The models act on the specialized optical lists to isolate the collision calculation. Neither a shift nor an intensity scale was fitted. The calculation applies Beer–Lambert attenuation before the original detector responses, a sinc² with first zero at 1 cm⁻¹ in the pure cell and the varying Gaussian in the [bend cells](bend-cell.md).

Follow the [build](README.md#reproduce-from-the-saved-calculations) and [DTU archive](triple-zeta.md#numerical-checks-and-reproduction) instructions. The [bend measurements](bend-cell/experiment.csv) are included. From the repository root with Python, NumPy and gnuplot, run the following commands.

~~~powershell
cmake --build obj/co2-build --config Release --target hartreefock_co2 hartreefock_co2_response
$bin = './obj/co2-build/examples/co2/Release'
$out = 'obj/general-co2/results'
& "$bin/hartreefock_co2_response.exe" HartreeFock/aug-cc-pvtz.1.nw examples/co2/spherical/optimization.csv.minimum examples/co2/bend-cell/n2.csv $out
python -B examples/co2/generalized.py "$bin/hartreefock_co2.exe" obj/jqsrt-co2.zip obj/general-co2 --cache $out --dest $out
~~~

The [script](generalized.py) runs 22 calculations before opening any measured spectrum. Use `--rescore` to reuse completed raw spectra in the same work directory. The script checks identical band, rotor and thermal transition tables across models and reproduces the previous specialized transmission curves to within 10⁻⁷. The [mesh checks](generalized/checks.csv) give changes below 1.7 × 10⁻⁷ in transmission on doubling the step. Doubling the general collision quadrature order from 8 to 16 changes the tested R half-widths by less than 2.5 × 10⁻⁶ cm⁻¹/atm. The [water comparison](../h2o/generalized.md) tests the same solver on a polar asymmetric rotor.
