# Coupled rotation and vibration with the general top solver

The general solver now predicts **14.03% absorption at the measured water maximum**, up from 8.97% with first-order Herman–Wallis intensities. The measured absorption there is 18.81%. The strongest calculated feature moves from 1553 to 1536 cm⁻¹, the same position as in the dedicated water solver. It remains 28 cm⁻¹ above the measured peak.

![The water bend and stretches compared with first-order and coupled calculations from the same electronic surfaces](coupled-top.png)

The [calculation](main.cpp) uses the same [spherical MP2/aug-cc-pVTZ field](mp2.field) and [CCSD(T)−MP2/aug-cc-pVDZ correction](delta.field) in every column. No measured origin, line position, intensity or width enters the calculation.

## What improves

The bend comparison uses the [DLR water cell](measurement.md) at 294.2 K, 3.013 mbar and 14.5677 m. All predictions use calculated [state-dependent self widths](collisions.md) without line mixing, Doppler broadening and Beer–Lambert saturation. An 8 cm⁻¹ Gaussian acts on both transmissions before we calculate the absorbed fraction, 1 − T. The scores cover 801 integer wavenumbers from 1200 through 2000 cm⁻¹.

| Model | RMS error (pp) | Mean absolute error (pp) | Equivalent width (cm⁻¹) | Strongest sample (cm⁻¹) | Absorbed at 1508 cm⁻¹ |
|---|---:|---:|---:|---:|---:|
| Measured | | | 39.638 | 1508 | 18.81% |
| [First-order Herman–Wallis](herman-wallis.md) | 2.906 | 1.922 | 35.614 | 1553 | 8.97% |
| General coupled solver, Coriolis cross term off | 1.705 | 1.155 | 36.055 | 1555 | 14.81% |
| General coupled solver, all terms | 2.221 | 1.529 | 36.320 | 1536 | 14.03% |
| [Dedicated coupled water solver](coupled.md) | 2.214 | 1.528 | 36.380 | 1536 | 13.95% |

The [stretch comparison](top-stretch.csv) uses NIST/EPA absorbance with unknown cell conditions. We compare only the shape, scaling each trace by its own highest sample on the same 175-point grid from 3202 to 3898 cm⁻¹. The predictions assume optically thin gas at 296 K and 8 cm⁻¹ resolution. The RMS error falls from 22.66 to 21.25 percentage points with coupling. The peak moves from 3750 to 3742 cm⁻¹ while the measured peak is at 3750 cm⁻¹. The intensity on the low-wavenumber side remains too weak. The [full scores](top-scores.csv) include both windows and all four models.

## Isolating Coriolis coupling

The first-order model changes a transition dipole at a fixed line frequency. The [coupled solver](../../HartreeFock/CoupledRotation.cpp) diagonalizes a Hamiltonian for each J and uses the mixed states for both frequencies and dipoles. The control with `coriolis=false` removes only the cross term between rotation and vibrational angular momentum. It retains centrifugal mixing, vibrational averaging of the inertia and the same J = 0 energies. No first-order intensity factor is applied to either coupled calculation.

**The Coriolis cross term alone increases pointwise error in these two windows.** Turning it on moves the strongest bend feature closer to the measured maximum and increases the integrated absorption, while making the pointwise bend RMS error worse by 0.52 percentage points. The normalized stretch RMS error also increases, from 20.95 to 21.25 points. These are unshifted comparisons with a bend origin already 4.39 cm⁻¹ too low. A smaller pointwise error can result from cancellation among errors in the vibrational origins, rotational spacings and line strengths. We retain the cross term in the physical model.

Before saturation, the [ground-to-bend line sums](top-checks.csv) at 294.2 K give 32.355 km/mol below the calculated origin and 34.162 above it within the measurement window, plus 0.107 outside. These agree with the [dedicated calculation](branches.csv) to within 0.001 km/mol in each interval. The general solver uses a common rotational and vibrational partition over populated parents. The dedicated solver distributes a fixed vibrational population over the rotational states and couples only transitions from the ground state to the first four excited levels.

## Numerical checks

The vibrational configuration interaction calculation uses ten basis quanta, five final quanta and two populated quanta. The coupled Hamiltonian retains 40 vibrational states and the inverse Eckart inertia expansion through degree eight. The proton spin weights are 1 and 3 for the symmetric and antisymmetric spatial states. The [general calculation](top-bend.csv) treats lower J through 23 at both temperatures, including the upper R branch through J = 24. Bands outside the contraction use equilibrium rotor energies and fixed transition dipoles at both ends.

Increasing the number of coupled states to 60 changes the bend RMS error from 2.2210 to 2.2223 percentage points and the stretch error from 21.2514 to 21.2525. The largest change at any sample of either spectrum is below 0.04 percentage points. This checks the contraction with the same electronic surfaces and vibrational basis. See also [rotational splittings in deuterated water](isotopes.md) and [the diatomic limit in HF](../hydrogen/coupled.md).

## Reproduce

Build the [water example](README.md#reproduce-from-the-command-line) and follow the [measurement extraction](measurement.md#reproduce-the-extraction), including the NIST file. Run from the repository root with NumPy and gnuplot installed.

```powershell
$exe = './build-cmake/examples/h2o/Release/hartreefock_h2o.exe'
$work = 'obj/top-h2o'
& $exe coupled-top HartreeFock/aug-cc-pvtz.1.nw examples/h2o $work
& $exe herman-wallis HartreeFock/aug-cc-pvtz.1.nw examples/h2o $work
& $exe coupled HartreeFock/aug-cc-pvtz.1.nw examples/h2o $work
python -B examples/h2o/coupled_top.py obj/h2o-data --predictions $work --controls $work --dest $work
```

For the convergence check, append `60` to the `coupled-top` command, choose a separate output directory and pass that directory to `--predictions` and `--dest`. The two control calculations stay the same.
