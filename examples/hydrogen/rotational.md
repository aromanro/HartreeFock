# Rotational line strengths in hydrogen fluoride

Rotation changes how strongly ¹H¹⁹F absorbs light. Including this change to first order reduces the **mean absolute error from 3.56 to 1.15 cm⁻² atm⁻¹** across 14 measured lines at 373.15 K. The full radial calculation gives 1.21 cm⁻² atm⁻¹. All three calculations use the same spherical CCSD potential and finite-field CCSD dipole curve. No measured values enter the predictions.

![Measured and calculated HF line strengths and residuals. The first-order correction brings the R branch close to the full radial calculation.](rotational.png)

The improvement comes mainly from the R branch. Its mean absolute error falls from 5.04 to 0.68 cm⁻² atm⁻¹. The P branch error rises from 1.58 to 1.78. For the strongest line, R(2), the fixed transition dipole gives 48.71, the first-order calculation 40.84 and the full radial calculation 41.04 cm⁻² atm⁻¹. The measurement is 41.70.

## What changed

For each rotational line the [general solver](../../HartreeFock/Vibrations.cpp) multiplies the angular strength and lower-state population by

**F(ν,T) = ν [1 − exp(−hcν/kT)]**

where ν is the calculated positive wavenumber in cm⁻¹. At zero temperature F is ν. With a fixed transition dipole, distributing the input band area in proportion to these weights shifts intensity from P to R. This makes the initial overestimate of the R branch worse.

The **Herman–Wallis effect** changes the transition dipole itself. Centrifugal stretching perturbs the radial wavefunctions differently in the lower and upper rotational levels. The [example client](FluorideRotor.h) calculates their first-order responses to the centrifugal operator B(R) = 1/(2μR²) in atomic units, with μ the reduced nuclear-motion mass. Write X = J(J+1), X′ = J′(J′+1) and d₁₀ = ⟨1|d(R)|0⟩ at J = 0. The transition amplitude becomes

**d₁₀ [1 + a₀ X + a₁ X′]**.

The two signed coefficients are a₀ = ⟨1|d|δ0⟩ / d₁₀ and a₁ = ⟨δ1|d|0⟩ / d₁₀. For each v, the first-order response |δv⟩ solves (Eᵥ − H₀)|δv⟩ = (B − ⟨v|B|v⟩)|v⟩ with ⟨v|δv⟩ = 0. The full dipole curve includes the permanent dipole. An arbitrary sign change of either eigenvector leaves both ratios unchanged.

The calculated values **a₀ = +0.01410035** and **a₁ = −0.01408108** increase P strengths and decrease R strengths. The general rotor squares the corrected amplitude using the original frequency normalization. The total over all 27 lines changes from 102.297 to 96.982 km/mol. The [full radial solver](../../HartreeFock/Vibronic.cpp) gives 97.697 km/mol by solving each J separately and integrating each transition dipole. It also includes higher-order changes to energies and populations. Applying the correction to those radial results again would count it twice.

The ratio **R(3)/P(3)** compares lines starting in the same rotational state. The measured ratio is **1.083**. The angular ratio is 4/3 and the line frequency factor raises it to **1.428**. The first-order correction gives **0.9561**, close to the full radial value of **0.9556**. Both calculations still underestimate the measured ratio.

## Comparison at 373.15 K

The table gives mean absolute errors over the 14 measured integrated strengths, P(6) through P(1) and R(0) through R(7). It separates the effect of the line factor from a second calculation that replaces the approximate parent RHF dipoles with dipoles from CCSD energy derivatives. Both use spherical CCSD/6-31+G\*\* energies.

| Line calculation | Absolute error, RHF dipole | Absolute error, CCSD dipole | Shape error, RHF dipole | Shape error, CCSD dipole |
|---|---:|---:|---:|---:|
| General rotor, angular weights only | 19.00 | 2.91 | 5.48 | 5.48 |
| General rotor, line factor and fixed dipole | 19.02 | 3.56 | 6.76 | 6.76 |
| General rotor, line factor and first-order response | 17.26 | **1.15** | 1.93 | 3.30 |
| Radial, factor removed for comparison | 17.48 | 1.72 | 3.38 | 4.95 |
| Radial, full calculation | 17.53 | 1.21 | 2.02 | 3.39 |

Absolute errors are in cm⁻² atm⁻¹. The figure and absolute errors use the predicted strengths directly. For the separate shape errors in percentage points, each series is divided by its own strongest line, R(2). This explains why the original radial calculation can reproduce the relative shape well while overestimating the absolute strength. R(2) measures **41.70 cm⁻² atm⁻¹**. The radial calculation gives **73.03** with RHF dipoles and **41.04** with CCSD dipoles.

With the CCSD dipoles, first order reduces the mean absolute difference from the full radial calculation from 4.174 to 0.152 cm⁻² atm⁻¹ over these 14 lines. All 14 corrected strengths lie slightly below the radial strengths. This offsets some of the remaining P branch error against experiment. The slightly lower experimental error of the approximation can therefore reflect error cancellation. The full radial calculation remains the reference for nuclear motion on this grid.

For the radial control without F, the [comparison script](rotational.py) divides each predicted strength by F and restores the original *calculated* total over the 27 lines. The other absolute results use no such rescaling.

The [observations](hf-lines.csv) come from [Lovell and Herget, Table I](https://opg.optica.org/josa/abstract.cfm?uri=josa-52-12-1374) at 100 °C. See also [NASA's discussion in section 3.2](https://ntrs.nasa.gov/api/citations/19820014949/downloads/19820014949.pdf?attachment=true#page=14). We interpret the reported strengths as integrated optical depth, using the natural logarithm, per path in cm and HF pressure in atmospheres at the cell temperature. For an ideal gas the conversion from km/mol is 10⁵ × 101325 / (10⁶ RT), with R in J mol⁻¹ K⁻¹. We match lines by branch and lower J. No measured centers, strengths or empirical scale factors enter either solver.

## Checks on CO₂ and water

The [general-rotor water comparison](../h2o/herman-wallis.md) tests the new response using VCI states and the derivatives of all three principal moments, including off-diagonal inertia terms. It keeps the same line centers and detector response in both calculations.

We repeated the gas-cell comparisons from the saved spherical electronic calculations to check for double counting. The [CO₂ spectra with composite collision moments and line mixing](../co2/correlated.md) reproduced the previous RMS errors of 3.627 percentage points for the pure cell (30.28 mm) and 6.792, 7.026 and 7.857 for the three nitrogen mixtures. The [coupled water bend with line mixing](../h2o/coupled-scores.csv) reproduced the previous RMS error of 2.214 percentage points. These specialized optical solvers apply the line factor themselves.

## Calculation and data

- The [parent RHF dipole curve](hf-ccsd-spherical-curve.csv) and [finite-field CCSD dipole curve](hf-ccsd-dipole-curve.csv) use 31 separations from 1 to 2.9 bohr. The largest difference between their zero-field energies is 3.2 × 10⁻¹² hartree. The finite-field calculation uses symmetric fields of 0.001 and 0.0005 atomic units on each axis and Richardson extrapolation. The largest change in a dipole component on halving the field was 6.04 × 10⁻⁶ atomic units.
- The J = 0 radial solutions give a vibrational gap of 3967.905 cm⁻¹ and rotational constants B₀ = 20.24873 and B₁ = 19.47498 cm⁻¹ from the expectation of 1/(2μR²) in atomic units. Here μ is the reduced mass calculated from the neutral ¹H and ¹⁹F isotope masses and R is the internuclear distance. Only v = 0 is populated, both spin weights are one and the maximum lower J is 13.
- The [CCSD dipole results](rotational.csv) and [RHF dipole results](rotational-parent.csv) contain the measured and calculated centers, absolute strengths and peak percentages. All general-rotor variants use identical centers. The RHF dipole gives a fixed band area of 175.297 km/mol, a first-order area of 168.113 km/mol and a full radial area of 169.349 km/mol.
- The response solve uses the full 29-dimensional space of the sine discrete variable representation (DVR) on the interior points. Only the two physical levels need to pass the solver's confinement and grid checks. An independent NumPy sum over intermediate box states gives (a₀, a₁) = (+0.01410611, −0.01407687) using the lowest three states and (+0.01410038, −0.01408105) using five. The full sum reproduces the first-order intensity ratios to within 10⁻¹⁰ for both dipole curves. This checks the algebra on the chosen grid. High-energy box states serve as intermediate functions and need not represent bound levels.

## Reproduce the comparison

Follow the [build instructions](README.md#build-and-run-the-numerical-client) to set `$exe` and `$basis`. The first two commands use saved electronic data. The optional `--verify-response` check requires NumPy. The third command recalculates both original CCSD curves and the finite-field dipoles, then checks all 27 radial transitions against each saved curve. The last command writes the comparison tables and plot to a separate directory and requires gnuplot with pngcairo.

```powershell
& $exe HF $basis saved examples/hydrogen/hf-ccsd-dipole-curve.csv 373.15 --rotor
python -B examples/hydrogen/rotational.py $exe --verify-response
python -B examples/hydrogen/check.py $exe --jobs 8 --verify-field
python -B examples/hydrogen/rotational.py $exe --out obj/hf-comparison
```

To save a fresh electronic curve and print all three general-rotor distributions, run

```powershell
& $exe HF $basis CCSD 31 373.15 --spherical --jobs 8 --finite-field --save-curve obj/hf-field.csv --rotor
```

In the application, follow the [HF radial instructions](README.md#hf-infrared-band) with **Spherical**, **Finite-field dipole**, a field step of **0.001** and **IR (km/mol)**. The application uses the full radial solver for **Diatomic radial IR**. The `--rotor` comparison feeds the same J = 0 states to the general solver. Its response uses the full radial potential and dipole curve, so these numbers apply specifically to the radial example.
