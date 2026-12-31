# Rotational splittings in deuterated water

The [general coupled solver](../../HartreeFock/CoupledRotation.cpp) reduces the mean absolute position error over eight measured lines from **40.10 to 15.54 GHz** (1.34 to 0.52 cm⁻¹). These are small energy differences between rotational levels in the ground vibrational state. Several errors still exceed 10% of the measured frequency. The calculation is far from the precision needed for microwave line identification.

Replacing just one hydrogen by deuterium breaks the exchange symmetry assumed by the dedicated H₂O rotor. Both in-plane principal axes can then carry dipole intensity. Replacing both hydrogens restores exchange symmetry, with different spin statistics. The test compares positions only. It also checks the HDO vibrational origins independently of the rotational calculation.

## Measured rotational transitions

We used all eight laboratory frequencies in the SUMIRE column of [Watanabe et al., Table 2](https://academic.oup.com/pasj/article/73/2/372/6131573). The table below reports GHz. Each three-digit label gives J, Kₐ and K꜀, with the upper state first. The [comparison script](isotopes.py) subtracts pairs of [predicted rotational terms](isotope-rotation.csv) using the assignments and converts cm⁻¹ to GHz by multiplying by 29.9792458. The [results](isotope-lines.csv) retain the sign of each assigned difference. No measured frequencies enter the solver.

| Species | Transition | Measured | Equilibrium rotor | Coupled, Coriolis cross term off | Coupled, all terms |
|---|---|---:|---:|---:|---:|
| HD¹⁶O | 312 ← 221 | 225.897 | 267.921 | 237.637 | 237.431 |
| HD¹⁶O | 211 ← 212 | 241.562 | 232.524 | 241.405 | 242.127 |
| HD¹⁶O | 734 ← 643 | 241.974 | 309.229 | 271.106 | 270.536 |
| HD¹⁶O | 523 ← 432 | 255.050 | 317.287 | 276.272 | 276.074 |
| HD¹⁶O | 753 ← 844 | 258.224 | 215.226 | 223.419 | 224.666 |
| D₂¹⁶O | 422 ← 331 | 227.011 | 274.250 | 244.791 | 244.424 |
| HD¹⁸O | 312 ← 221 | 240.872 | 281.842 | 252.220 | 252.015 |
| HD¹⁸O | 211 ← 212 | 241.680 | 232.665 | 241.501 | 242.217 |
| **Mean absolute error** | | | **40.097** | **15.796** | **15.542** |

Most of the improvement comes from averaging the inverse inertia over the vibrations and allowing centrifugal mixing. Including the Coriolis cross term improves six of these eight lines and worsens both 211 ← 212 lines. The eight transitions come from one instrument and cover a narrow frequency interval. They provide a test of the isotope dependence, with limited evidence for performance on other rotational ladders.

## Vibrational origins

The [first four HDO excitations](hdo-origins.csv) give a check on the isotope transformation with J = 0. The comparison uses the empirical HD¹⁶O term values deduced from observed transitions by [Tennyson et al., Table 5, p. 2173](https://lweb.cfa.harvard.edu/atmosphere/publications/2010-IUPACwaterII-JQSRT-111.pdf#page=14). The labels give O–D stretch, bend and O–H stretch quanta. Both treatments of the J-dependent Coriolis term give the same vibrational origins.

| Vibration | Reference (cm⁻¹) | Calculated (cm⁻¹) | Difference (cm⁻¹) |
|---|---:|---:|---:|
| 010 bend | 1403.484 | 1399.476 | −4.007 |
| 100 O–D stretch | 2723.680 | 2721.172 | −2.507 |
| 020 bend overtone | 2782.011 | 2776.291 | −5.720 |
| 001 O–H stretch | 3707.467 | 3704.156 | −3.311 |

## Method and checks

The [example](main.cpp) reuses the [water MP2 field](mp2.field) and its [CCSD(T) correction](delta.field) at the same minimum. Only the isotope masses change. We used the atomic masses for [¹H and D](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ascii=ascii&ele=H) and [¹⁶O and ¹⁸O](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ascii=ascii&ele=O). The [field transformation](../../HartreeFock/WaterField.cpp) recalculates the mass-weighted modes, inertia, Coriolis coefficients, potential and dipole derivatives for each isotopologue. The electronic surface has no isotope-dependent correction.

The coupled calculation uses the [same VCI settings](coupled-top.md) as ordinary water and retains 40 vibrational states. We request all rotational terms through J = 8, including levels that do not occur in the observed list. The lines here are differences of those terms. The 300 K population setting and spin weights do not affect the positions. Increasing the number of coupled states to 60 changes each predicted frequency by less than 0.008 GHz. This checks only the size of the contraction.

## Reproduce

Build the [water example](README.md#reproduce-from-the-command-line), then run the following from the repository root. The Python script uses only the standard library. Append `60` to the executable command to repeat the convergence test.

```powershell
$exe = './build-cmake/examples/h2o/Release/hartreefock_h2o.exe'
$work = 'obj/rotational-isotopes'
& $exe isotopes HartreeFock/aug-cc-pvtz.1.nw examples/h2o $work
python -B examples/h2o/isotopes.py --predictions $work --dest $work
```
