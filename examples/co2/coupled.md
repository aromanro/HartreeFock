# Coupled rotation and vibration in CO₂

**Coupling reduces the point-by-point error in both the combination bands and the asymmetric stretch.** The strongest peak of the combination pair stays 7.47 cm⁻¹ below its measured position.

## Pure CO₂

![Measured pure CO₂ absorption, the previous linear calculation and the coupled calculation with line mixing. The strips show the change in calculated absorption.](coupled/pure.png)

The [DTU cell](collisions.md#what-changed) is at 296.75 K and 1.02 bar. We use the [assumed 30.28 mm path](cell.md) and a sinc² detector response with first zero at 1 cm⁻¹. The table gives RMS errors in percentage points of incident intensity. All three calculations use the same composite collision model with line mixing.

| Region (cm⁻¹) | Samples | Previous | Coupled without J-dependent Coriolis | Coupled |
|---|---:|---:|---:|---:|
| Combination pair, 3500–3850 | 1,452 | 9.078 | 8.443 | 8.417 |
| Asymmetric stretch, 2240–2480 | 995 | 11.463 | 12.595 | 11.236 |
| Weak bands, 4600–5400 | 3,319 | 0.768 | 0.772 | 0.754 |
| Full range, 1900–6600 | 19,498 | 3.627 | 3.706 | 3.466 |

The J-dependent Coriolis term matters most to the stretch error. In the combination pair, adding it changes the curve by 2.69 percentage points RMS but barely changes its error against the experiment. Both the previous and coupled calculations put the [highest sampled peak](coupled/combination-peaks.csv) at 3722.17 cm⁻¹. At the measured maximum of 3729.64 cm⁻¹, predicted absorption rises from 77.00% to 79.83%, closer to the observed 85.54%. The underlying VCI origins stay fixed.

For ¹²C¹⁶O₂ the [ground-state band strengths](coupled/strengths.csv) of the lower and upper combination partners change from 6.590 and 9.101 to 6.682 and 9.005 km/mol at 296.75 K. The equivalent width of the whole pair changes from 84.381 to 84.431 cm⁻¹, slightly farther from the measured 83.621. The full-range area also moves farther away, from 214.436 to 214.742 cm⁻¹ against 210.480. With line mixing off, coupling still lowers the full-range RMS error from 3.499 to 3.344 percentage points. The resulting area, 220.783 cm⁻¹, is farther from the measurement. See the [scores](coupled/scores.csv) and [detector transmissions](coupled/transmission.csv).

## Bend in nitrogen

![Measured CO₂ bend, previous and coupled predictions with line mixing in three nitrogen mixtures. The strips show the change in calculated absorption.](coupled/bend.png)

The [Bulanin cells](bend-cell.md#measurement-provenance) contain 1% CO₂ with nitrogen assumed for the remaining 99%. The table gives RMS errors in percentage points on the [measured samples](coupled/bend/comparison.csv) between 580 and 770 cm⁻¹ with the original wavenumber-dependent Gaussian instrument response. All three calculations include line mixing.

| Cell | Temperature | Pressure | Path | Previous | Coupled without J-dependent Coriolis | Coupled |
|---|---:|---:|---:|---:|---:|---:|
| 2 | 213 K | 0.1976 atm | 4.97 m | 6.792 | 6.866 | 6.758 |
| 11 | 293 K | 0.010 atm | 48.74 m | 7.026 | 7.319 | 7.140 |
| 7 | 293 K | 1.003 atm | 48.74 m | 7.857 | 7.493 | 7.151 |

The largest improvement occurs in the wings of cell 7. Its center is saturated. The calculated absorption changes most near 720 cm⁻¹ on the [dense grid](coupled/bend/prediction.csv). For the two lower-pressure cells, both predictions still peak at 670 cm⁻¹ on the measurement grid, against 669 observed. The agreement gets slightly worse in cell 11. The [regional scores](coupled/bend/scores.csv) separate the two shoulders and the central feature.

## How many vibrational levels matter?

We report all **495 levels**, the full eight-quanta VCI space for each isotope. With only 120 coupled levels the combination error looks smaller at 8.075 percentage points, yet its spectrum differs from the full result by **4.058 percentage points RMS**. With 320 coupled levels that difference drops to **0.0066**. Both smaller calculations keep whole degenerate multiplets and fall back to the previous solver for bands outside the contraction. The [differences](coupled/changes.csv) test the size of the coupled space within this VCI basis. The force field, dipole surface, VCI basis cutoff and collision approximations remain sources of error.

## What changed in the calculation

Both predictions use the [spherical MP2/aug-cc-pVTZ field](spherical/mp2.field) and the [CCSD(T) minus MP2 correction in aug-cc-pVDZ](spherical/delta.field). We used all four vibrational modes and every product state through eight total quanta, giving 495 VCI levels. The lower and upper vibrational cutoffs remain three and six quanta. The natural mixture includes ¹²C¹⁶O₂, ¹³C¹⁶O₂, ¹⁶O¹²C¹⁸O and ¹⁶O¹²C¹⁷O. The calculations use no measured line positions, intensities, widths or adjustments to the wavenumber scale.

The [previous linear solver](../../HartreeFock/LinearRovibrational.cpp) already included centrifugal distortion, changes in the rotational constants with vibration and splitting of the two bending ladders. It treated the stretch–bend Coriolis interaction perturbatively and normalized each rotational contour to its VCI band strength.

The [coupled linear solver](../../HartreeFock/CoupledLinear.cpp) diagonalizes the rotational and vibrational Hamiltonian at each J. It keeps the axial rotational projection equal to the vibrational angular momentum along the molecular axis. The calculation separates e and f parity and enforces exchange symmetry for equivalent spin-zero oxygen ends. The inverse inertia expansion goes through eighth order. A common partition sum gives the populations of all allowed mixed levels assigned to thermally populated parents. The signed dipole operator connects the resulting eigenstates. Squaring these matrix elements can change the total band strength. The line list retains VCI parent transitions with |Δℓ| ≤ 1, so it can miss intensity borrowed into otherwise forbidden bands.

The “centrifugal” control removes only the J-dependent Coriolis term from this calculation. The vibrational angular momentum terms in the original J = 0 VCI calculation are common to all runs. The difference between the two curves in each figure includes **all** changes in the rotational treatment.

The [collision calculation](correlated.md) uses the same computed composite quadrupoles and TDHF dispersion for both CO₂ and N₂ as before. Rotational relaxation rates still use the parent rotational ladders. The comparison includes Doppler broadening, state-dependent pressure widths and, where indicated, line mixing within each branch. We applied Beer–Lambert attenuation before the detector response. All curves show absolute absorption.

## Reproduce

For the pure cell in the desktop app, load the **CO2 preset** with the saved optical fields. In **Anharmonic IR settings**, enable **Couple rotation and vibration** and **Include Coriolis coupling**. Leave **Coupled levels** at zero for automatic selection and **Max lower J** blank. Keep **Resolve rotation** on. In **IR options**, select **Calculate molecular widths**, **State-dependent widths**, **Line mixing** and **Auto** moments. Choose **Calculate** to compute the collision response. To compare the optical treatments using the same response, change the coupling settings and choose **Replot**.

Follow the [build](README.md#reproduce-from-the-saved-calculations) and [DTU archive](triple-zeta.md#numerical-checks-and-reproduction) instructions. The [bend measurements](bend-cell/experiment.csv) are included. From the repository root in PowerShell, with Python, NumPy and gnuplot installed, run

~~~powershell
cmake --build obj/co2-build --config Release --target hartreefock_co2
$exe = './obj/co2-build/examples/co2/Release/hartreefock_co2.exe'
python -B examples/co2/coupled.py $exe obj/jqsrt-co2.zip obj/co2-coupled --dest obj/co2-coupled/results
~~~

The [script](coupled.py) runs seven variants per cell. The native `spectrum` command accepts `--coupled 495` for the full vibrational basis here, with an optional `--no-coriolis` for the diagnostic. Omitting `--coupled` reproduces the previous treatment. The raw `-rotors.csv` retains the perturbative constants and VCI populations as diagnostics. In coupled runs `-transitions.csv` records the summed rotational strengths by VCI parent and its original vibrational gap.

Append `--predict-only` to the Python command to stop before reading the experimental traces, or `--rescore` to score and plot completed predictions in the same work directory. The script checks the earlier predictions against both [pure CO₂](correlated/transmission.csv) and [CO₂ in nitrogen](correlated/bend/prediction.csv). It also checks the cold band origins, the common width ladder, integrated optical depth, [opacity grid and collision quadrature](coupled/checks.csv).

Add `--check-property` to repeat the coupled pure gas through the desktop property workflow. This recomputes the electronic collision response, checks the selected moment method and compares the absorption on the 19,585-point desktop grid with the independent detector convolution. The maximum absolute difference in absorbed fraction was 2.63 × 10⁻¹⁰.
