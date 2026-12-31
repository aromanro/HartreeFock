# Predicting the gas-phase H₂O infrared spectrum

**The [coupled water preset](coupled.md) predicts the strongest bend sample at 1536 cm⁻¹, on the same side of the band as the measurement at 1508 cm⁻¹.** With line mixing, it gives 13.94% absorption at the measured peak, up from 10.89% with independent rotors. The measurement gives 18.81%. The full-window RMS error increases slightly from 2.157 to 2.214 percentage points.

The project computes the geometry, energy and dipole surfaces, vibrational levels, rotational components and line profiles. No measured frequencies, line lists, strengths or pressure widths enter the prediction. The bend calculation uses the experimental cell conditions. Only the stretch panel uses peak normalization.

Spherical MP2/aug-cc-pVTZ predicts the O–H bond length to about 0.001 Å and the angle to 0.21°. Adding a spherical CCSD(T)−MP2 correction in aug-cc-pVDZ improves the angle and all three fundamental frequencies. It makes the bond a little longer. The maximum fundamental error of 5.33 cm⁻¹ depends on truncating the transformed potential. [Evaluating the saved surface directly](potential-audit.md) increases that error to 7.21 cm⁻¹ at the same VCI cutoff.

Earlier collision comparisons hold the optical lines fixed at the independent-rotor calculation. The [water-specific model](collisions.md) recovers 93.5% of the measured bend area. The [general model with RHF moments](generalized.md) comes within 0.06% and [correlated moments](correlated.md) leave the area 5.42% low. These totals hide too little absorption below the origin and too much above it. The [split areas](coupled.md#from-line-strengths-to-absorbed-light) show why the agreement cannot be attributed to the widths alone.

The [rotational convergence checks](coupled.md#asymmetric-stretch-convergence) compare strong asymmetric-stretch lines against all 286 vibrational levels and test the transition to independent rotors at temperatures up to 2000 K.

The [general rotor comparison](herman-wallis.md) holds the equilibrium rotational constants fixed to isolate the effect of the Herman–Wallis intensity correction on the bend and stretches.

The [general coupled solver](coupled-top.md) predicts both line positions and intensities. The comparison includes a control with the Coriolis cross term off, followed by [rotational splittings in HDO, D₂O and HD¹⁸O](isotopes.md) using the same electronic surfaces.

## Equilibrium geometry

The [NIST CCCBDB water geometry](https://cccbdb.nist.gov/exp2x.asp?casno=7732185&charge=0) gives the equilibrium angle and lists the O–H distance to four decimals in its distance matrix. The comparison is to the minimum of the potential, before vibrational averaging. Load [h2o.xyz](h2o.xyz) in ångströms to inspect the corrected equilibrium structure.

| Geometry | O–H (Å) | Error (Å) | H–O–H | Error |
|---|---:|---:|---:|---:|
| Experimental reference | 0.9578 | | 104.4776° | |
| MP2/aug-cc-pVTZ | 0.958794 | +0.00099 | 104.2696° | −0.2080° |
| MP2 + correction | 0.959362 | +0.00156 | 104.3208° | −0.1568° |

The [optimization](optimization.csv) starts from O at the origin and H at (±1.4, 1.1, 0) bohr. C₂ᵥ symmetry leaves two independent parameters. Four Newton iterations using nine independent MP2 energies per iteration give 0.95879430 Å and 104.269632°. Recentering the extrapolated MP2 polynomial changes the length by about 0.00000011 Å. The [composite minimum](geometry.csv) is the stationary point of the summed surfaces sampled about the same MP2 geometry. It is an approximation to a larger-basis coupled-cluster calculation.

## Band origins

The reference values are empirical J = 0 term differences for H₂¹⁶O from [Tennyson et al., Table 6, p. 45](https://planetary.aeronomie.be/ProjectDir/Publications/Tennyson_13.pdf#page=17). They are distinct from the maxima of a warm gas spectrum. The table uses the dominant harmonic assignment in spectroscopic order (v₁, v₂, v₃), meaning symmetric stretch, bend, asymmetric stretch. The desktop report instead orders quanta by increasing harmonic frequency (v₂, v₁, v₃) for these fields.

| Band | Reference | MP2 | MP2 + correction | Signed error | Corrected strength (km/mol) |
|---|---:|---:|---:|---:|---:|
| 010 bend | 1594.75 | 1574.01 | 1590.36 | −4.39 | 70.972 |
| 020 bend overtone | 3151.63 | 3111.57 | 3143.81 | −7.82 | 0.438 |
| 100 symmetric stretch | 3657.05 | 3679.92 | 3657.63 | +0.57 | 1.837 |
| 001 asymmetric stretch | 3755.93 | 3790.53 | 3750.60 | −5.33 | 48.959 |
| 110 symmetric stretch + bend | 5234.98 | 5233.52 | 5228.10 | −6.88 | 0.066 |
| 011 asymmetric stretch + bend | 5331.27 | 5343.77 | 5319.81 | −11.46 | 4.013 |
| 101 both stretches | 7249.82 | 7329.60 | 7258.15 | +8.34 | 3.268 |

Positions and errors are in cm⁻¹. Errors use unrounded positions. Strengths are cold integrated intensities from the ground state. The [complete results](origins.csv) cover levels below 8000 cm⁻¹ and include the squared weight of the dominant component. Mixed states can have ambiguous assignments.

The combination frequencies depend on the cross terms in the potential. For 110, the calculated origin is 19.89 cm⁻¹ below the sum of the two calculated fundamentals, compared with 16.82 cm⁻¹ in the reference. The correction worsens 110 even though both parent fundamentals improve. For 011, the parent errors already add to −9.72 cm⁻¹, accounting for most of its −11.46 cm⁻¹ error.

## Measured and calculated spectra

The [current preset comparison](coupled.md) isolates the optical effect of coupling on the bend and stretches. The comparison below keeps the earlier independent rotors to isolate the electronic correction. To reproduce it in **IR options**, clear **Coupled H2O rotation**.

![Water vapor absorption compared with DLR and NIST/EPA data, before and after the electronic correction](comparison.png)

**Bend.** [DLR measurement 4](https://doi.org/10.5281/zenodo.14756766) used pure water vapor at 294.2 K and 3.013 mbar over 14.5677 m. The model assigns the entire water column to H₂¹⁶O. It applies Doppler and pressure broadening, Beer–Lambert saturation and then an 8 cm⁻¹ FWHM Gaussian to the transmitted light. We smooth the experimental transmission by the same Gaussian. No trace is shifted or rescaled. The measured maximum occurs at 1508 cm⁻¹.

| 1200–2000 cm⁻¹ | Integrated 1 − T (cm⁻¹) | Absorbed at 1508 cm⁻¹ | RMS error (percentage points) |
|---|---:|---:|---:|
| Measured | 39.64 | 18.81% | |
| MP2 with state widths and mixing | 38.22 | 8.82% | 3.066 |
| MP2 + correction, common capture width | 18.18 | 5.20% | 4.059 |
| MP2 + correction, state widths | 37.11 | 10.90% | 2.156 |
| MP2 + correction, state widths and mixing | 37.08 | 10.89% | 2.157 |

With the new collision model the electronic correction improves pointwise RMS error, although MP2 alone gives the closer area. The remaining discrepancy near the measured peak is substantial. The strongest computed sample is at 1697 cm⁻¹ for the corrected spectrum.

**Collision effects.** At the same column and temperature the [Doppler-only control](bend-doppler.csv) gives an area of 7.03 cm⁻¹. Strong lines already absorb almost all light at their centers. Broadening moves opacity into more transparent wings, increasing integrated absorption. The new model adds rotational energy transfer from the dipole–dipole interaction to the short-range capture estimate. State-dependent widths account for nearly all the improvement. Line mixing slightly increases the error here.

[Compare the collision models](collisions.md) for a plot of their separate effects, the numerical checks, and independent validation of 205 calculated line widths.

**Stretches.** The [NIST/EPA gas spectrum](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7732185&Index=0&Type=IR-SPEC) lacks a documented temperature and column. We assume 296 K and an optically thin gas, include Doppler broadening and use an 8 cm⁻¹ Gaussian. Each trace is divided by its own peak over 3202–3898 cm⁻¹. On this relative scale RMS error falls from 25.27 to 21.52 percentage points. The reference has more absorption on the low-frequency side. Saturation and baseline differences could affect this comparison. The record also ends partway through the high-frequency wing.

[Measurement details and attribution](measurement.md) describe both sources and the processing. The [scores](scores.csv) give errors and maxima for the [bend](bend.csv) and [stretches](stretch.csv) on the same grids as the references.

## Numerical checks

1. **Electronic surfaces.** The [water calculation](../../HartreeFock/WaterField.cpp) uses 92 spherical functions for MP2 and 41 for the correction. It samples half the H–H separation, the altitude of the oxygen above the H–H line and the offset along that line. Proton exchange fixes the parity of the energy and dipole components. The [151 MP2 points](mp2-points.csv) use relaxed dipoles. The [251 correction points](delta-points.csv) include signed fields of 0.0005 au for the dipole correction. All displacements are in bohr and energies in hartree. The correction subtracts MP2 from CCSD(T) in the same smaller basis at each geometry and field.
2. **Displacements.** Central differences and Richardson extrapolation use steps of 0.015 and 0.030 bohr, doubled for orders five and six. The `fine` rows repeat the calculation using the smaller step alone for each order. Compared with extrapolation, the bend changes by −1.18 cm⁻¹, the symmetric stretch by +0.06 and the asymmetric stretch by −0.27. These differences test step sensitivity only.
3. **Potential order.** The code transforms the surface and dipole vectors to the equilibrium Eckart frame and dimensionless normal coordinates. VCI uses all three modes, a local sixth-degree potential and a cubic dipole. Dropping the fifth- and sixth-degree normal-coordinate terms at the same corrected minimum gives 1585.17, 3693.75 and 3790.76 cm⁻¹. The extra terms matter particularly for O–H stretching. The `quartic` rows are this control.
4. **VCI basis.** The preset diagonalizes 286 states through ten total quanta. Increasing the cutoff to twelve moves the three corrected fundamentals by less than 0.014 cm⁻¹ and 110 and 011 by less than 0.07 cm⁻¹. The fifth bend excitation still moves by about 21 cm⁻¹. The local expansion is unreliable for some higher states. These checks do not establish electronic basis convergence or rule out error cancellation.
5. **Rotation.** The [independent rotors](../../HartreeFock/WaterRotation.cpp) average the inverse Eckart inertia through second order in displacement over each VCI state. [State-specific constants](rotors.csv) determine the branch positions. This splitting preserves the integrated strength of each band and omits the redistribution of strength by rotation–vibration coupling. The [coupled solver](coupled.md#scope-of-the-coupled-calculation) includes centrifugal and Coriolis mixing in the lowest bands. Both calculations apply 1:3 proton spin weights for exchange-symmetric and antisymmetric spatial states. The preset retains final states through five quanta and populated initial states through two.

## Run in the desktop app

Choose **Computation → Structure and spectroscopy → H2O preset → Calculate**. By default the app reads [mp2.field](mp2.field) and [delta.field](delta.field) from `examples/h2o` beside the executable and calculates the corrected bend spectrum. **IR options** lets you remove the correction or clear **Use saved fields** for new electronic calculations. Use **Replot** after changing the temperature, pressure, path, instrument or plot window. To see the stretches without the gas cell, clear **Measure a gas spectrum**, select a Gaussian of FWHM 8 cm⁻¹, 296 K and `3200, 3900` cm⁻¹. The [desktop guide](../../VIBRATIONS.md#water-rovibrational-ir) covers additional controls.

## Reproduce from the command line

Follow the [build guide](../../BUILDING.md) to configure CMake. In PowerShell from the repository root, build the [example](main.cpp) and check the saved fields without downloading experimental data.

```powershell
cmake --build build-cmake --config Release --target hartreefock_h2o
$exe = './build-cmake/examples/h2o/Release/hartreefock_h2o.exe'
python -B examples/h2o/check.py $exe
```

To start from the electronic structure, choose a worker count appropriate to available memory. Zero selects automatically. A new output directory keeps the distributed results intact.

```powershell
$work = 'obj/h2o-run'
New-Item -ItemType Directory -Force $work | Out-Null
$tz = 'HartreeFock/aug-cc-pvtz.1.nw'
$dz = 'HartreeFock/aug-cc-pvdz.1.nw'
$jobs = 0
& $exe optimize $tz "$work/optimization.csv" $jobs
& $exe mp2 $tz "$work/optimization.csv" $jobs "$work/mp2"
& $exe delta $dz "$work/optimization.csv" $jobs "$work/delta"
& $exe origins $tz $work $work
& $exe spectra $tz $work $work
& $exe coupled $tz $work $work
& $exe rotation $tz $work $work
```

The `origins` command also reads [mp2-fine.field](mp2-fine.field) and [delta-fine.field](delta-fine.field). To replay the archived fields directly, replace the first `$work` argument after `$tz` in the last four commands with `examples/h2o`.

Use the [extraction instructions](measurement.md#reproduce-the-extraction) for both DLR and NIST. Then generate the chart and scores with NumPy and gnuplot.

```powershell
python -B examples/h2o/compare.py obj/h2o-data --predictions $work --dest $work
python -B examples/h2o/collisions.py obj/h2o-data --predictions $work --dest $work
python -B examples/h2o/coupled.py obj/h2o-data --predictions $work --dest $work
```
