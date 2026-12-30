# Water self broadening and line mixing

**Adding rotational energy transfer increases the calculated equivalent width.** For the same H₂¹⁶O line list, a single capture width gives 45.9% of the measured area. Adding dipole-driven transfer gives 93.6%. With line mixing the result is 93.5%. There is still a large local error around 1508 cm⁻¹.

These results use independent rotors for the optical lines. Clear **Coupled H2O rotation** in **IR options** to reproduce them. The [coupled calculation](coupled.md) shows how the earlier line strengths underestimate the low-frequency side of the bend and overestimate the high-frequency side. The two errors partly cancel in the total area.

![Water bend with one common width, calculated state widths, and line mixing. The two lower panels show residuals and the mixing contribution.](collisions.png)

## What changes in the spectrum

See the [comparison of both models](generalized.md) for a repeat of this experiment with the general molecular solver. This page covers the specialized water model.

All three curves use the [same spherical MP2/aug-cc-pVTZ + ΔCCSD(T)/aug-cc-pVDZ calculation](README.md). [DLR measurement 4](https://doi.org/10.5281/zenodo.14756766) used pure water vapor at 294.2 K, 3.013 mbar and 14.5677 m. The [measurement notes](measurement.md) describe the source files and processing. The instrument convolution acts on transmitted intensity after saturation. No peak normalization, frequency alignment or adjusted widths enter this comparison.

| Model | Equivalent width (cm⁻¹) | RMS error (pp) | Mean absolute error (pp) | Absorbed at 1508 cm⁻¹ |
|---|---:|---:|---:|---:|
| Measured | 39.6382 | | | 18.812% |
| Common capture width | 18.1753 | 4.0586 | 2.8037 | 5.201% |
| State-dependent widths | 37.1071 | 2.1561 | 1.5375 | 10.902% |
| State-dependent widths and mixing | 37.0754 | 2.1574 | 1.5376 | 10.895% |

Equivalent width is the integral of 1 − T from 1200 to 2000 cm⁻¹. Errors are percentage points of incident light over 801 samples. The native [predictions](collisions.csv) store fractional transmission. The [scores](collision-scores.csv) also report peak positions and the change between successive models.

Line mixing redistributes absorption and preserves total line strength before saturation. It changes the equivalent width by −0.0317 cm⁻¹ and the RMS error by +0.00134 pp. The largest change in absorption is −0.1213 pp at 1826 cm⁻¹. At this low pressure and after 8 cm⁻¹ Gaussian smoothing the two new curves nearly coincide. The bottom panel isolates their difference. The effect can depend strongly on pressure, column and resolution.

The improved area does not establish accuracy of every line. The mixed calculation peaks at 1697 cm⁻¹. It underestimates much of the lower-wavenumber side of the band. The electronic and vibrational model, approximate rotation, collision dynamics and omissions such as minor isotopologues and continuum absorption all remain possible sources of error. The zero-pressure vibrational band origins are unchanged. The separate NIST/EPA stretch comparison remains optically thin because the pressure and gas column are unknown.

## Calculation

The [collision solver](../../HartreeFock/WaterCollisions.cpp) uses a semiclassical impact approximation. The electronic input is the equilibrium dipole of the selected MP2 or corrected grid. Rotation uses the computed VCI ground-state A, B and C for collision rates and phases. For the corrected grid these are 27.62025, 14.51360 and 9.27361 cm⁻¹ and the dipole is 1.839448 D. The optical frequencies and line strengths retain the vibration-dependent rotor from the [water spectrum calculation](../../HartreeFock/WaterRotation.cpp).

### Rotational transfer

1. **Rotor states.** [Diagonalize the asymmetric top](../../HartreeFock/Vibrations.cpp) by J and symmetry. For every state labeled by J, Kₐ and K<sub>c</sub>, compute the permanent-dipole transition amplitudes to all allowed states at ΔJ = −1, 0 or +1. The squared amplitudes include the average over the initial magnetic sublevels. They sum to one per source state for a unit dipole. In ordinary water the permanent dipole is along b, so both ΔKₐ and ΔK<sub>c</sub> must be odd. Ortho and para water never interconvert here.
2. **Perturber.** Populate the partner's ground-vibrational rotational states at the gas temperature. Multiply Boltzmann factors by 2J + 1 and proton spin multiplicities 1 or 3. Include shells through the ceiling of √(36 kT/C) with kT and C in cm⁻¹. A separate guard shell provides reverse rates at the highest optical J.
3. **Capture.** Approximate the orientation-averaged dipole free energy by −C₆/R⁶ with C₆ = μ⁴/(3 kT) in atomic units. Assume phase loss inside the classical capture area 3π(C₆/4E)¹ᐟ³. Its Maxwell average gives 0.0781 cm⁻¹/atm for the corrected field at 294.2 K. The common-width control uses the example's rounded composite dipole. The state model uses the selected field's full dipole for both capture and transfer.
4. **Glancing collisions.** Outside capture, use straight trajectories R = (b, 0, vt). For each pair of rotational jumps the first-order transition probability depends on the sum of their signed energy changes. Nearly opposite jumps transfer energy efficiently. The orientation-averaged Fourier power of the dipole–dipole tensor is evaluated using modified Bessel functions. For x = |ΔE₁ + ΔE₂| b/v in atomic units, put A = x² K₀(x) and B = x K₁(x). The power factor is 4[(A+B)² + B² + A² + 2x²B²]/9 with limit 8/9 at resonance. Multiply by μ⁴/(v²b⁴), both squared rotor amplitudes and the partner population.
5. **Finite rates.** Sum over the thermal partner channels first. For total outgoing probability P in this approximation, use 1 − exp(−P) distributed in proportion to channel weights. This bounds the number of transfers counted per encounter. Integrate over impact area and the relative Maxwell distribution. Independent source states run in parallel. Reduce the excess direction of each pair so forward and reverse equilibrium population fluxes match. Proton spin weights cancel within a connected pair.
6. **Widths.** Each isolated Lorentz half-width per atmosphere is the capture contribution plus half the sum of the lower and upper state's outgoing rates. The corrected calculation gives 0.0799 to 0.5410 cm⁻¹/atm across the full thermal line list. The [bend widths](widths.csv) list 798 ground-state bend components in the plotted window with strengths of at least 10⁻⁵ km/mol. This reporting cutoff does not filter the gas-cell calculation.

### Line mixing

The model includes a sparse set of coherent transfers. Lines must share their vibrational transition, spin species and P, Q or R branch. A dipole jump must connect both lower states, and a second jump must connect both upper states. This includes the types of near-resonant P and R pairs studied in [Line mixing in self- and foreign-broadened water vapor at 6 μm](https://www.sciencedirect.com/science/article/pii/S0022286005000669). No measured coupling parameter or list of pairs is supplied to the solver.

In symmetrized line space the transfer magnitude starts from the fourth root of the product of the four directional rates, forward and reverse on each end. The angular factor comes from a sum over magnetic projections of four Clebsch–Gordan coefficients. The product of two optical and two collision amplitudes determines the relative sign, independent of eigenvector phase. The approximation assumes a common collision channel for these paired jumps.

To limit the relaxation matrix to chains, the algorithm considers pairs for which both rotor indices increase, including allowed transfers within the same J. Each line proposes the strongest coupling divided by absolute frequency separation. Each destination retains its strongest proposal. This uses at most one incoming and one outgoing link per line. Unused rates still contribute to the width. The corrected thermal spectrum has 127,280 links across 165,882 rotational components, including transitions outside the plot window.

The [pole solver](../../HartreeFock/InfraredPoles.cpp) checks positive definiteness and integrated strength while diagonalizing each complex symmetric frequency and relaxation block. [Gas-cell integration](../../HartreeFock/InfraredMeasurement.cpp) includes the resulting absorptive and dispersive terms, Doppler broadening and nonlinear transmission. The sparse approximation omits other potentially relevant channels, including cross-branch coupling. The calculation does not include pressure shifts, speed-dependent optical profiles, vibrational dependence of the transfer rates or a full water dimer interaction potential.

## Independent checks

**Integration.** Repeating both collision integrals with 12 instead of 8 Gauss–Legendre nodes per panel changes the reported bend widths by at most 2.5 × 10⁻⁷ cm⁻¹/atm and the [mixed detector signal](refined.csv) by less than 0.000002 percentage points. This checks integration accuracy within the model. The [numerical tests](../../HartreeFock/WaterCollisionTests.cpp) also check detailed balance, spin, worker count, cancellation, interference signs, zero pressure and conserved area. The [rotor tests](../../HartreeFock/WaterRotationTests.cpp) check angular amplitudes and recoupling.

**Measured self widths.** As a separate validation, compute [state losses at 296 K](losses-296.csv) and compare with all 205 entries of [Ptashnik et al., Table 2, pp. 103–105](https://centaur.reading.ac.uk/55564/7/1-s2.0-S0022407315302004-main.pdf#page=14). Match lower and upper states by quantum numbers. No measured line positions are used to find the nearest predicted peak. The reference reports Voigt half-widths, so this check uses our isolated diagonal widths before mixing.

| Band | Lines | Measured mean | Calculated mean | Mean absolute error | Mean absolute percentage error |
|---|---:|---:|---:|---:|---:|
| 010 bend | 73 | 0.41967 | 0.43328 | 0.02363 | 5.89% |
| 100 symmetric stretch | 26 | 0.43512 | 0.41850 | 0.04477 | 10.05% |
| 001 asymmetric stretch | 106 | 0.38952 | 0.40558 | 0.02759 | 7.31% |
| All | 205 | 0.40604 | 0.41708 | 0.02836 | 7.15% |

Widths are in cm⁻¹/atm. Each line receives equal weight. The table covers selected strong lines. It provides limited evidence about weak lines and high rotational states.

![Independent water self-width measurements versus predictions for the bend and two stretches](widths.png)

To reproduce this independent check, prepare a local CSV from Table 2 using the following column names. The paper lists the **upper** quantum numbers first. Put the **lower** triple first in the CSV. Preserve three-digit band labels and use the measured self-width column headed γ₀ fit.

```text
band,lower_J,lower_Ka,lower_Kc,upper_J,upper_Ka,upper_Kc,hwhm_cm_atm
```

Run `python -B examples/h2o/check_widths.py path/to/table.csv --plot obj/h2o-check`. The [validation script](check_widths.py) reads only the reference table and the calculated 296 K losses. It never writes to the model. Omit `--plot obj/h2o-check` for a text-only report.

## Reproduce the comparison

Follow the [water example](README.md#reproduce-from-the-command-line) to build the executable and regenerate the predictions. After [extracting the DLR measurement](measurement.md#reproduce-the-extraction), run the following command for the distributed fields.

```powershell
python -B examples/h2o/collisions.py obj/h2o-data
```

In the desktop app use **H2O preset**, clear **Coupled H2O rotation** in **IR options** and choose **Calculate**. Clear **Line mixing** in **IR options** and choose **Replot** to keep only the state-dependent widths. Clear **State-dependent widths** for the common capture control. These changes reuse the existing electronic calculation.

### Extending to other gases

The detector, Voigt profiles, relaxation poles and impact integration approach can be reused. The automatic rates here are for pure H₂¹⁶O. Generalizing to another gas requires the relevant multipoles of both molecules, reduced mass, allowed rotor transitions, isotope spin statistics and a short-range interaction model. Geometry, inertia and permanent dipoles can be calculated from the electronic structure. Higher multipoles, polarizabilities and two-molecule energies can supply additional interaction terms. Nonpolar molecules need different leading interactions. Reusing the numerical water rates for another species would give incorrect widths.
