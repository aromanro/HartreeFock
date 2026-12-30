# How rotation moves strength across the H₂O bend

**The coupled calculation puts the strongest absorption on the measured side of the bend.** The maximum moves from 1697 to 1536 cm⁻¹. The measurement peaks at 1508 cm⁻¹. The calculated band origin is still 4.39 cm⁻¹ too low, and individual features remain displaced. The mean absolute error falls slightly while the RMS error rises slightly.

![Measured water absorption against independent and coupled rotor calculations. Coupling strengthens the low-wavenumber side of the bend.](coupled.png)

Both columns use the [same electronic data and J = 0 calculation](README.md#band-origins), spherical MP2/aug-cc-pVTZ with a CCSD(T)−MP2/aug-cc-pVDZ correction. The upper panels use the same [calculated state-dependent widths](collisions.md) without line mixing. No measured origin, strength or width enters either prediction.

## From line strengths to absorbed light

The ground-to-bend transition has a zero-temperature vibrational strength of 70.9716 km/mol. The [thermal line sums](branches.csv) below use 294.2 K and split the **fundamental alone** at the calculated origin of 1590.361 cm⁻¹. The first two columns are restricted to 1200–2000 cm⁻¹. A frequency split includes all contributing rotational branches on each side.

| Optical model | Below | Above | Outside window | All lines (km/mol) |
|---|---:|---:|---:|---:|
| Independent asymmetric rotors | 24.548 | 45.545 | 0.819 | 70.912 |
| Coupled rotation and vibration | 32.354 | 34.161 | 0.107 | 66.623 |
| Coupled, permanent dipole omitted from optical operator | 24.909 | 47.438 | 0.514 | 72.861 |

The old calculation gave each vibration its own rotational constants but forced each band to retain the vibrational area. In the coupled calculation, rotation changes the vibrational composition of both states. The permanent dipole can then contribute to a vibrational transition. Its amplitude adds to the transition dipole on one side and partly cancels it on the other. Removing just that constant term almost restores the old imbalance. This rotation dependence of transition strength is a [Herman–Wallis effect](https://iopscience.iop.org/article/10.1088/0067-0049/210/2/23). It occurs before a collision profile is applied.

The gas-cell calculation includes **all retained bands**, including hot bands and weak components. The [DLR measurement](measurement.md) uses pure water vapor at 294.2 K and 3.013 mbar over 14.5677 m. Both calculations assume H₂¹⁶O, include Doppler broadening and Beer–Lambert saturation, then smooth transmission with the same 8 cm⁻¹ Gaussian used for the measurement. The equivalent width integrates 1 − T over 1200–2000 cm⁻¹. Errors are percentage points over 801 samples.

| Optical model and collisions | Peak (cm⁻¹) | Absorbed at 1508 cm⁻¹ | Equivalent width (cm⁻¹) | Mean absolute error | RMS error |
|---|---:|---:|---:|---:|---:|
| Measured | 1508 | 18.81% | 39.638 | | |
| Independent, state widths | 1697 | 10.90% | 37.107 | 1.538 | 2.156 |
| Coupled, state widths | 1536 | 13.95% | 36.380 | 1.528 | 2.214 |
| Independent, state widths and line mixing | 1697 | 10.89% | 37.075 | 1.538 | 2.157 |
| Coupled, state widths and line mixing | 1536 | 13.94% | 36.296 | 1.526 | 2.214 |

Without mixing, coupling lowers the equivalent width by 1.96%. With mixing, the change is 2.10%. The table splits the absorption at the same calculated origin, linearly interpolating between the two adjacent samples.

| Equivalent width with line mixing (cm⁻¹) | Below | Above | Total |
|---|---:|---:|---:|
| Measured | 19.42 | 20.22 | 39.64 |
| Independent | 14.94 | 22.14 | 37.08 |
| Coupled | 17.84 | 18.46 | 36.30 |

Both sides move closer to the measurement, yet the total moves farther away. The large deficit on the low side previously canceled part of the excess on the high side. Integrated area alone cannot establish the accuracy of the collision model. See the [bend transmissions](coupled-bend.csv) and [scores](coupled-scores.csv).

The [stretch comparison](coupled-stretch.csv) uses the NIST/EPA gas spectrum, an assumed 296 K and an optically thin calculation. With the column unknown, we normalize each trace to its own peak over 3202–3898 cm⁻¹. Coupling lowers RMS error from 21.52 to 21.25 percentage points. The mismatch on the low-frequency side persists.

### Why some smaller RMS errors are possible

The [width audit](widths.csv) contains just 798 fundamental components within the window above its reporting threshold. Passing only those lines through the detector gives 2.185 points RMS and 10.72% absorption at 1508 cm⁻¹. The complete independent-rotor spectrum gives 2.156 and 10.90%.

In a separate sensitivity check with the earlier 20-state basis, substituting the measured 1594.75 cm⁻¹ origin for the calculated 1590.361 cm⁻¹ origin gives about 1.85 points RMS for that subset and 0.82 for the corresponding coupled subset. The shift uses experimental information. The app, example spectra, chart and score files all retain the calculated origin.

## Scope of the coupled calculation

* The [rotational solver](../../HartreeFock/WaterCoupling.cpp) diagonalizes each J in four symmetry blocks. It uses up to 40 of the lowest VCI levels as a basis. For this cell the coupled calculation includes transitions from lower J ≤ 20 and solves through upper J = 21. It preserves proton exchange symmetry, the 1:3 spin weights and the magnetic degeneracy. Independent J calculations can run in parallel.
* The [operator projection](../../HartreeFock/Anharmonic.cpp) expands the inverse Eckart inertia through degree eight. We use the J-dependent terms of the [Watson Hamiltonian, Eq. 4.1](https://cce.caltech.edu/documents/7793/rampubs_381.pdf#page=7). For planar water these are $A J_a^2 + B J_b^2 + C J_c^2$, the mixed in-plane term $B_{ab}(J_aJ_b + J_bJ_a)$ and the Coriolis term $-J_c(C\pi_c + \pi_c C)$. The coefficients are matrices in the vibrational basis. J = 0 already includes equilibrium vibrational angular momentum and scalar Watson terms. The [potential and kinetic energy audit](potential-audit.md) separately tests that approximation.
* The first four excited levels in the corrected example are the bend, its overtone and the two stretches. For transitions to these levels from the ground state, the solver uses the signed permanent dipole and its derivatives through cubic order between mixed states. It sums absolute strengths with rotational populations, line frequencies and stimulated emission. It retains the VCI population of the parent vibrational ground state. Other bands keep the earlier independent rotors. The weak high-J tail uses diagonal inertia averages for the low levels.
* The solver assigns parent labels by overlap with independent rotor states within each symmetry block. Collision rates still use those labels. Mixing includes sign changes relative to the parent optical amplitudes. Components without a corresponding rigid transition receive widths alone. Labels can become ambiguous near strong resonances.
* Raising the basis from 40 to 60 vibrational levels and the coupled upper J from 21 to 23 changes either in-window sum by less than 0.0001 km/mol. Increasing the inertia expansion from degree six to eight changes each by less than 0.014 km/mol. These are checks on the bend for this cell.

## Asymmetric stretch convergence

The bend areas changed very little at 20 states, but this concealed a larger error in individual stretch lines. To test the vibrational basis used for rotation, we hold the electronic fields, ten-quanta VCI calculation and eighth-degree inertia expansion fixed. The reference keeps all 286 VCI states in the coupled calculation through upper J = 7. The table follows the strongest calculated asymmetric-stretch line for each lower J at 296 K. Errors are calculated minus reference, in cm⁻¹.

| Branch | 286-state position | 20 states | 32 states | 40 states |
|---|---:|---:|---:|---:|
| R(0) | 3774.1330 | +0.0233 | +0.0024 | +0.0003 |
| R(1) | 3796.0105 | +0.0798 | +0.0080 | +0.0012 |
| R(2) | 3810.6806 | +0.1958 | +0.0192 | +0.0031 |
| R(3) | 3832.3307 | +0.3346 | +0.0322 | +0.0052 |
| R(4) | 3846.6442 | +0.5343 | +0.0502 | +0.0086 |
| R(5) | 3864.5837 | +0.7725 | +0.0703 | +0.0121 |
| R(6) | 3880.1593 | +1.0560 | +0.0928 | +0.0167 |

For the strongest R(6) component, 6₁₆ → 7₁₇, adding just the 21st vibrational state lowers the position by 0.908 cm⁻¹. Higher vibrational levels can mix into a rotating state even when their thermal populations are negligible. At 40 states the largest absolute deviation among the [54 strong components](stretch-convergence.csv) is 0.0194 cm⁻¹ or less. The file includes components with at least 1% of the strongest reference line at the same lower J.

This tests numerical convergence within the chosen Hamiltonian. Against the measurements, going from 20 to 40 states with the revised rotational cutoff increases the peak-normalized stretch RMS error from 21.06 to 21.25 percentage points and the bend error with mixing from 2.200 to 2.214. The calculated band origins are unchanged. No measured line positions enter the calculation.

## Hot water and the rotational cutoff

The previous implementation coupled levels through J = 19 and used independent levels starting at J = 20. A transition connecting them subtracted energies and combined dipoles from different models. At 1000 K the strengths of the 19 → 20 and 20 → 19 transitions added up to 1.182 km/mol across the four ground-state bands. Moving the old cutoff just moved the problem to another J.

The solver now chooses the model by **lower J**. The population and both endpoints of every P, Q and R component use that model. It retains one extra coupled shell for the last R branch and keeps independent energies and eigenvectors available for the tail. Each lower shell enters the partition sum once.

For positive temperature, the last coupled lower J is the ceiling of $\sqrt{16 k_B T/C_e}$, restricted to 20–48, with the equilibrium rotational constant and thermal energy both expressed in cm⁻¹. This uses the low end of the rigid rotational energies to estimate when a shell becomes weak. The upper limit bounds the cost of the dense solves. The C++ option `WaterCoupling::maxJ` overrides the estimate for convergence tests.

| Temperature (K) | Last coupled lower J | 19 ↔ 20 (km/mol) | Four bands (km/mol) |
|---:|---:|---:|---:|
| 294.2 | 20 | 0.0000011 | 114.359 |
| 600 | 27 | 0.00583 | 110.942 |
| 1000 | 35 | 0.12794 | 96.286 |
| 2000 | 48 | 0.70888 | 55.656 |

The [thermal checks](hot-rotation.csv) also isolate the cutoff change. With the old 20-state basis the corrected 1000 K pair sums to 0.12817 km/mol. At 2000 K the four-band total with 20 states falls from 69.905 to 55.699 km/mol. At 40 states, lowering the cutoff from 48 to 38 changes that total by less than 0.001 km/mol.

These are optical line strengths for just the four transitions out of the vibrational ground state. They exclude hot bands, collisions and saturation. The 2000 K run is a numerical stress test. The state-dependent water collision model remains limited to 100–1000 K. More excited vibrational levels contribute at high temperatures, and these checks do not establish the accuracy of their spectra.

## Reproduce

The **H2O preset** enables **Coupled H2O rotation**. In **IR options** clear **Line mixing** to see the upper-right calculation. Clear **Coupled H2O rotation** for the upper-left control. **Replot** uses the saved electronic fields for both.

[Build the example](README.md#reproduce-from-the-command-line) and [prepare both measurements](measurement.md#reproduce-the-extraction). From the repository root run

```powershell
$exe = './build-cmake/examples/h2o/Release/hartreefock_h2o.exe'
$work = 'obj/h2o-run'
$tz = 'HartreeFock/aug-cc-pvtz.1.nw'
& $exe spectra $tz examples/h2o $work
& $exe coupled $tz examples/h2o $work
& $exe rotation $tz examples/h2o $work
python -B examples/h2o/coupled.py obj/h2o-data --predictions $work --dest $work
```

The [offline regression](check.py) also checks the coupled spectra, the permanent-dipole control and the convergence tests without reading measurements.
