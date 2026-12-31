# Build and test the numerical library

Requires MSVC with MFC installed, CMake 3.24 or newer, and Eigen 5. The
numerical library and its tests use C++20 in both build systems. Native x64
builds use AVX2 and require an AVX2-capable CPU. The CMake target propagates the
same Eigen headers and AVX2 settings to its clients to preserve allocation ABI.

When upgrading an existing build, clean and rebuild the numerical library, tests
and application together. The spectroscopy changes extend public result types.
Combining older object files with the new layouts can crash the application.

## CMake and CTest

The 19 CTest groups build from `HartreeFock/` and run with the bundled
basis files. The [test guide](tests/README.md) covers the optional Windows
dialog tests, Python reference calculations, OpenMolcas inputs and solver
benchmarks. Visual Studio writes the native console executable under
`tests/x64/`. Git ignores those build products.

Run these commands from the repository root. The example uses CMake 4.2.3
and Visual Studio 2026. Use `cmake --help` to see the available generators.
The Eigen directory should contain `Eigen/Core`.

```powershell
cmake -S . -B build-cmake -G "Visual Studio 18 2026" -A x64 -DEIGEN3_INCLUDE_DIR=C:/LIBs/eigen -DBUILD_TESTING=ON
cmake --build build-cmake --config Release
ctest --test-dir build-cmake -C Release --output-on-failure --no-tests=error
```

The library is `build-cmake/HartreeFock/Release/hartreefock_numerics.lib`.
Use `-DBUILD_TESTING=OFF` at configuration time to build only the library, or
build the `hartreefock_numerics` target explicitly. An installed Eigen package
can be selected using `Eigen3_DIR` instead of `EIGEN3_INCLUDE_DIR`.

Other CMake projects can add the `HartreeFock` source subdirectory and link
`HartreeFock::Numerics`. The sibling DMRG project uses this target. The
standalone build has no dependency on the DMRG project.

The structure tests rotate N₂, check a spin instability in stretched H₂
and exercise a warm start for LiH. The CI tests include 6-31G water,
dissociated N₂ and a C₂ bond scan. The response and spectrum tests include
open-shell atoms and energy-only EOM cutoffs.
Use the `phase5` label to rerun eleven of the [structure, relativity and spectroscopy tests](#structure-relativity-and-spectroscopy-tests).
Use an anchored name to run a single group.

```powershell
ctest --test-dir build-cmake -C Release -L phase5 --output-on-failure --no-tests=error
ctest --test-dir build-cmake -C Release -R '^hartreefock_structure$' --output-on-failure --no-tests=error
ctest --test-dir build-cmake -C Release -R '^hartreefock_hydrogen_et$' --output-on-failure --no-tests=error
```

## Native Visual Studio solution

Build `HartreeFock.sln` in Release x64 for the MFC application, numerical
library and console tests. The native projects use the v145 toolset. To build
only the tests and their library dependency, run the following in a Visual
Studio 2026 Developer PowerShell. Rebuild all clients after changing public
types, and keep the [Eigen ABI settings](LIBRARY_ABI.md) consistent.

```powershell
msbuild .\HartreeFock.sln /t:HartreeFockNumericsTests /p:Configuration=Release /p:Platform=x64 /p:EigenIncludeDir=C:\LIBs\eigen
if ($LASTEXITCODE -ne 0) { throw "Numerical build failed" }
$test = "./tests/x64/Release/HartreeFockNumericsTests.exe"
foreach ($group in 'gaussian','spherical','response','polarizability','structure','large-basis','soc','vibrations','anharmonic','emission','properties','phosphorescence') {
    & $test ./HartreeFock/sto3g.txt "--$group"
    if ($LASTEXITCODE -ne 0) { throw "Failed test group $group" }
}
```

The CMake executable `build-cmake/HartreeFock/Release/hartreefock_boundary_tests.exe`
accepts the same switches. Pass the repository's `sto3g.txt` as the first
argument and one switch per invocation. Without a switch the executable runs
the boundary regression. The other existing CTest groups use `--ci`, `--mrpt2`,
`--eom-chplus`, `--noci-water`, `--noci-water --spherical` and `--hydrogen-et`.

## Structure, relativity and spectroscopy tests

| CTest group | Console switch | Main checks |
|---|---|---|
| `hartreefock_spherical` | `--spherical` | Direct and packed RHF for spherical and Cartesian H–F, RHF and MP2 energies against PySCF, pure D–H shells, SP and Cartesian counts, all four ERI indices, rotations, charges, CCSD(T), CIS tracking, derivatives, MP2 dipoles and relativistic operators |
| `hartreefock_gaussian` | `--gaussian` | Gaussian center derivatives through second order, shifted powers, Coulomb centers, ERI permutations and Boys table growth |
| `hartreefock_response` | `--response` | RHF and UHF response, Cartesian gradients, Hessians and permanent dipole Jacobians |
| `hartreefock_polarizability` | `--polarizability` | Static and damped tensors, absolute cross sections, direct TDHF vs full state sum, finite fields, boron zero modes, hydrogen isotropy, resonance handling and CSV |
| `hartreefock_structure` | `--structure` | Cartesian derivatives, relaxed MP2 vs finite fields, CCSD vs FCI dipoles and Jacobians, projected BFGS, trial rollback, corrected totals and two-surface LiH relaxation |
| `hartreefock_large-basis` | `--large-basis` | Tilted CO with Cartesian aug-cc-pVTZ, tight and diffuse integral products and packed vs direct RHF contractions |
| `hartreefock_soc` | `--soc` | Spin–orbit signs, singlet and triplet CIS parent solvers, unstable triplets, multiplet cutoffs, workspace limits, mixed strengths, Na splitting and scalar mass–velocity and Darwin terms |
| `hartreefock_vibrations` | `--vibrations` | Normal modes, IR units, spin weights, [H₂O state-dependent rotation and proton exchange](HartreeFock/WaterRotationTests.cpp), [H₂O collision rates and mixing](HartreeFock/WaterCollisionTests.cpp), [CO₂ collision widths and line mixing](HartreeFock/CO2CollisionTests.cpp), [effective rotor and Coriolis tests](HartreeFock/RotorModelTests.cpp), dense and iterative [DVR fits](HartreeFock/RadialFitTests.cpp), a 16,386-point oscillator, double-well parity, energy rescaling, radial cutoffs and Franck–Condon overlaps |
| `hartreefock_anharmonic` | `--anharmonic` | [VPT2, VCI, resonances, hot bands and centrifugal intensity borrowing](HartreeFock/AnharmonicTests.cpp), [force fields](HartreeFock/AnharmonicFieldTests.cpp) for water, HD⁺ and MP2 HeH⁺ |
| `hartreefock_emission` | `--emission` | CIS phase and root following, excited totals and analytical gradients against numerical and independent references |
| `hartreefock_properties` | `--properties` | Job dispatch, MP2 IR, unit changes, water IR and vibronic bands, hydrogen fluoride cutoffs and fitted line positions, LiH band maxima, mass changes and cancellation |
| `hartreefock_phosphorescence` | `--phosphorescence` | BH₂⁺ triplet optimization, parent matching, zero-coupling control, population and power weights, SiH₂ vibronic origins and cutoff convergence |
| `hartreefock_hydrogen_et` | `--hydrogen-et` | Even-tempered 79-function hydrogen basis, Lyman lines, fixed and finite nuclear mass, isotope and one-electron ion checks |

For examples see [structure and derivatives](STRUCTURE.md), [relativistic
corrections](RELATIVITY.md) and [vibrations and emission](VIBRATIONS.md).

### Optional Windows benchmarks

The [Davidson–Liu benchmarks](tests/dl_benchmark/README.md) compare timings,
memory and energies for dense and iterative solvers. Build the three targets
explicitly in a Windows x64 configuration with `BUILD_TESTING=ON`. Check
the saved tables against the current solver policies with these commands.

```powershell
cmake --build build-cmake --config Release --target hartreefock_dl_benchmark hartreefock_electronic_scale hartreefock_eom_scale
$bin = "build-cmake/HartreeFock/Release"
python -B tests/dl_benchmark/summarize_scale.py --exe "$bin/hartreefock_electronic_scale.exe" --check
python -B tests/dl_benchmark/vibrational_scale.py --exe "$bin/hartreefock_dl_benchmark.exe" --check
```

Append `--verify-solves` to either check for fresh dense and Automatic
calculations. The electronic calibration uses Cartesian functions. For
spherical comparisons, run `run.py --suite electronic --spherical` as
described in the [benchmark guide](tests/dl_benchmark/README.md#reproduce).

### Exercise the Windows dialogs

After building the native x64 Release application, run the [eight dialog
tests](tests/README.md#windows-dialogs) one at a time in an interactive Windows
session. They share a private test profile. Keep Python assertions enabled.

Run `python -B tests/spherical_ir_smoke.py` to check basis-file defaults,
Cartesian and spherical overrides, orbital counts after changing Auto diffuse
and the CO₂ preset. It checks that H–F rejects calculated CO₂ widths before
the calculation starts and that reopening a gas-cell result preserves the
ordinary plot settings. It uses the packaged fields to replot spectra with changes to
temperature, pressure, composition, broadening and line mixing. It also
starts a fresh calculation and checks progress, cancellation and retention
of the previous chart.

The [coupled rotor tests](HartreeFock/WaterRotationTests.cpp) in `--vibrations` compare the general top against the dedicated water solver line by line and exercise six modes of a nonplanar four-atom molecule. The [linear checks](HartreeFock/LinearRovibrationalTests.cpp) cover a radial two-level problem, axial symmetry of distinct ends, Coriolis shifts and amplitudes, spin parity and thermal weights.

Run `python -B tests/molecular_ir_smoke.py` to calculate hydrogen fluoride
alone and in H₂, switch Herman–Wallis intensities on harmonic and VCI replots, change the gas-cell settings and test recalculation of
the partner response. It also checks the coupled and Coriolis switches on Replot.
The [molecular collision checks](MOLECULAR_COLLISIONS.md#checks) in `--vibrations`
rotate H₂CO and NH₃ and check that the collision rates and mixed gas spectra
are unchanged. The [line mixing tests](HartreeFock/InfraredMeasurementTests.cpp)
compare nearly coincident poles with the direct relaxation response.

Run `python -B tests/h2o_smoke.py` to check switching between the CO₂ and
H₂O presets. The [water test](tests/h2o_smoke.py) uses the [packaged
water fields](examples/h2o/README.md) to calculate a gas-cell spectrum
and replot it with the ordinary IR controls. It switches [coupled
rotation](examples/h2o/coupled.md) on and off, checks changes to the
correction and clears the saved fields when the atom list changes.
It also tests general coupled rotation and recalculates the modes for HDO on the saved electronic grid. The fresh grid calculation uses MP2/STO-3G to keep the test small.

Run `python -B tests/scan_smoke.py` to check recovery from a failed scan point, neutral NO with automatic populations, cancellation during a large integral calculation and replotting a saved Structure result afterwards. As with the other Windows smoke tests, you may pass the application path as the first argument.

Run `python -B tests/polarizability_smoke.py` to exercise **Computation > Dipole polarizability**. The test compares water tensors from direct TDHF, a full state sum and a saved absorption spectrum. It checks narrow plots, wavelength coordinates, CSV values and calculation details, saved geometry, EOM warnings, validation, cancellation, reopening, New and the even-tempered hydrogen static limit. Run it separately from the other GUI tests because they share an isolated test profile.

Run `python -B tests/cis_spectrum_smoke.py` after building the x64 Release application to check the solver controls for CIS, CIS(D), UCIS, UCIS(D), TDHF, UTDHF, guided ΔSCF, NOCI and EOM seeds. It checks saved preferences, full-spectrum fallback and replot. The water cases check the signed warnings for both EOM methods and verify that the neighboring bright line remains on the chart. Run the GUI tests one at a time because they share a test profile. The numerical `hartreefock_boundary` and `hartreefock_ci` groups check dense and Davidson results, selection limits, stability, zero modes, cancellation and corrected state ordering. For a larger water calculation, run `./tests/x64/Release/HartreeFockNumericsTests.exe ./HartreeFock/sto3g.txt --diffuse-water`.

The native GUI build copies [hydrogen-et.nw](HartreeFock/hydrogen-et.nw) alongside the executable with the other basis files. Keep this file when distributing the application. To exercise the [hydrogen Lyman preset](README.md#hydrogen-lyman-series), run `python -B tests/hydrogen_spectrum_smoke.py` from the repository root in an interactive Windows session after building the x64 Release application. Pass a different executable path as the first argument if needed.

The hydrogen test sets `HARTREEFOCK_TEST_PROFILE` for its child process to keep the test settings separate from your normal profile. It starts with O and F selected and four extra diffuse layers. It checks the isolated H orbital count, five stick positions, a two-line replot and preservation of the molecule settings.

After building the native x64 Release solution, run `python -B tests/property_dialog_smoke.py` from the repository root in an interactive Windows session. The test launches a separate copy of the application in the GUI test profile with zero extra diffuse layers. It checks derivative sensitivity, radial scan recovery, spin weights, cutoff replots, main charts, export, cancellation and retention of results. It uses Python's standard library. Pass a different executable path as the first argument if needed. Run the property and hydrogen smoke tests sequentially because they share the test profile.

The Windows smoke test exercises the CIS surface and spin–orbit parent solvers, correlated dipole choices, field step, harmonic intensity units, rotor parameters and mode overrides, DVR fit comparison, **Show in main chart**, **Replot main spectrum**, and restoring the previous chart. It switches DVR solvers on saved radial IR and emission curves. It also checks recovery from an oversized anharmonic basis, VPT2 and VCI replots, partial VCI warnings, water hot bands, saved settings and changes that require a new force field. It uses Windows `PrintWindow` to render its own document view off screen and checks for the plotted series in bright, dark and restored views. No desktop screenshot is needed.

### Regenerate the Phase 5 reference values

The C++ tests contain fixed reference values. Only regeneration requires
Python, NumPy and PySCF. Run both scripts from the repository root in a
Linux or WSL environment with PySCF 2.15.1. They print comparison values
and leave the C++ fixtures untouched.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 python tests/derivative_reference.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 python tests/relativity_reference.py
```

The [derivative script](tests/derivative_reference.py) checks H–F at 1.75 bohr
using the bundled aug-cc-pVDZ basis. It reports 32 spherical and 34 Cartesian
functions, the RHF total and the all-electron MP2 correlation energy for each.
The remaining derivative cases use the repository STO-3G coefficients,
Cartesian functions and bohr. It prints HF energies,
gradients and upper-triangular Hessians for H₂, water and its cation, then
first-singlet CIS totals and gradients for LiH and water. Preserve the atom
order in each fixture. The HF and CIS water geometries differ.

The relativity script imports the same
helpers. It checks individual unit Coulomb centers on a model p and s basis,
Na CAS(1,4) using a common UHF alpha orbital frame, and the two scalar terms
for LiH. Compare the Na splitting with the same bare-charge model. This
fixture tests implementation agreement and does not include screening.

## Configuration interaction tests

The default CTest run includes `hartreefock_ci`. It checks FCI, CASCI, CASSCF,
state averaging, overlap tracking and both integral transformation paths. The
ordinary boundary suite checks the RHF and UHF scan and spectrum adapters.

| CI phase | Regression checks |
|---|---|
| CI-0 | Orbital maps, phase conventions, integral order, overflow and workspace rejection |
| CI-1 | H₂ Slater–Condon matrix, every H₄ element against explicit ladder operators, four water roots |
| CI-2 | Spin across projections, occupations, H and Li multiplets, H₂ dark and bright transitions, origin and phase |
| CI-3 | LiH inactive-core Hamiltonian against a restricted full-CI matrix, intrablock rotations and the all-active limit |
| CI-4 | Settings conversion, orbital and spin validation, scan totals and gaps, spectrum truncation, cancellation and parent HF preservation |
| CI-5 | Direct products against dense matrices, absent symmetry sectors in the guesses, forced restarts, near-degeneracies and root selection |
| CI-6 | H₄ diagonal and transition density contractions, the five-angle gradient, all 11 LiH angles at two step sizes and the RHF limit |
| CI-7 | LiH from two starts, H₄, variational ordering, rollback, frozen columns and convergence failures |
| CI-8 | Two weighted gradients, LiH singlet tracking at 3.0 and 3.1 bohr, phase continuity, a model avoided crossing and the Li P subspace |
| CI-9 | Selective integrals and generalized Fock matrices against full transformations, stationary LiH solutions and optional chain benchmarks |

Run the numerical tests and optional larger benchmarks from the repository root.

```powershell
$test = "./build-cmake/HartreeFock/Release/hartreefock_boundary_tests.exe"
& $test ./HartreeFock/sto3g.txt --ci
& $test ./HartreeFock/sto3g.txt --ci-benchmark
& $test ./HartreeFock/sto3g.txt --ci-benchmark-dense
```

The two benchmarks solve one ground state for linear hydrogen chains in STO-3G
at 1.8 bohr spacing. Both check PySCF reference energies and reconstruct the
energy from the one- and two-particle densities. The shorter run checks the H₈
residual with the dense Hamiltonian. The longer run diagonalizes that matrix.
The native `tests/x64/Release/HartreeFockNumericsTests.exe` takes the same arguments.

The following measurements are from one Release x64 run on an Intel Core
i9-13900KS with MSVC, AVX2 and one Eigen thread. Each row has M = K and
equal alpha and beta populations. The times in seconds cover `CalculateFCI`
including the MO transformation, solving and occupations, with HF excluded.
Products include final residual checks. Process peak is the cumulative Windows
working-set high-water mark. The solver's budget estimate is deliberately conservative.

| Chain | Determinants | Products / restarts | Time (s) | Estimate (MiB) | Process peak (MiB) | Residual (hartree) | Energy (hartree) |
|---|---:|---:|---:|---:|---:|---:|---:|
| H₆ | 400 | 49 / 1 | 0.0028 | 0.52 | 10.36 | 3.2e-11 | −3.244517333839 |
| H₈ | 4,900 | 59 / 1 | 0.057 | 4.26 | 12.89 | 7.9e-11 | −4.315602083296 |
| H₁₀ | 63,504 | 68 / 2 | 1.32 | 52.21 | 46.05 | 8.1e-11 | −5.387663172003 |

With the same transformed integrals the dense solve took 0.022 s for H₆
and 86.74 s for H₈. The process peak reached 376.57 MiB during the H₈ solve.
Both dense energies agreed with Davidson to within 4e-13 hartree. The three
Davidson energies agreed with PySCF to within 8e-14 hartree. Timings depend on
the system, convergence, build and machine load.

### Regenerating the independent references

Python is optional. [tests/ci_reference.py](tests/ci_reference.py) uses PySCF
and NumPy to print the small-system references, including oscillator strengths
and occupations, and to check three sets of orbital derivatives by finite
differences. It uses Cartesian functions, bohr and hartree. These commands were
verified with PySCF 2.15.1 in a Linux virtual environment under WSL.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 python tests/ci_reference.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 python tests/ci_reference.py --benchmark
```

The C++ tests use fixed references and run independently of Python. For a
degenerate group, compare the sum of oscillator strengths and the overlap of
the whole subspace. Individual orbital signs and eigenvectors may differ.

## Multireference perturbation theory

The numerical library and the **CI setup** dialog support SC-NEVPT2,
PC-NEVPT2 and single-state CASPT2 after CASCI or CASSCF. Existing profiles
default to **None**. The scan and spectrum settings are independent. In the
dialog use one-based orbital numbers. For LiH in STO-3G at 3 bohr, choose
CASSCF, inactive `1`, active `2, 3`, weight `1`, twice spin `0` and no
excluded cores. The SC-NEVPT2 total is about −7.88196373 hartree and the
unshifted CASPT2 total is about −7.88231131 hartree. Excluding core `1`
in PT prevents holes there. Fixing an orbital in CASSCF controls rotations.

The [C++ interface](HartreeFock/MRPT2.h) uses **zero-based** indices.
Use the same converged HF instance with its original AO integral table.
Rebuild all clients after updating the CI result layout. For example, with
`hf` already converged on the LiH example, the following performs two
independent corrections on a shared orbital frame.

```cpp
#include "CASSCF.h"
#include "MRPT2.h"

using namespace HartreeFock;
CIRequest request;
request.space = {{0}, {1,2}, {3,4,5}, 1, 1};
request.twiceSpin = 0;
CASSCFOptions orbitals;
auto parent = CalculateCASSCF(hf, request, orbitals);
MRPT2Options pt;
auto sc = CalculateMRPT2(hf, parent, ParentMethod::CASSCF, orbitals.weights, pt);
pt.method = MRPT2Method::SingleStateCASPT2;
auto ss = CalculateMRPT2(hf, parent, ParentMethod::CASSCF, orbitals.weights, pt);
```

For a CASCI parent use `ParentMethod::CASCI` and an empty weight vector.
For an averaged parent pass the weights used in the optimization. Set
`pt.parentColumns` to the desired distinct, spin-filtered columns in output
order. Each root gets its own density, Fock matrix and correction. The
calculation checks the parent eigenpair and returns all selected states
together. The correction never replaces the parent objective or dipoles.

- **SC-NEVPT2** sums the spin sectors of each spatial pattern before division.
  The default source screening threshold is 10⁻¹⁴ hartree². The solver assigns
  each pattern to a class from A to H by its [hole and particle counts](HartreeFock/MRPT2Space.cpp).
  Active sectors can have zero electrons. The active space must contain at
  least one orbital.
- **PC-NEVPT2 and CASPT2** discard raw columns with norm squared at or below
  `metricAbsolute`, then normalize and reduce each pattern by SVD. The squared
  singular-value cutoff is the larger of 10⁻¹² and 10⁻¹⁰ times the largest
  squared singular value by default. Excessive loss of the source raises an
  error. PC solves local Dyall blocks. CASPT2 couples all retained blocks.
- **SS-CASPT2** uses zero IPEA. Choose no shift, a positive real shift, or an
  exact spectral imaginary shift in hartree. The total uses the Hylleraas
  correction. The projected estimate and its class decomposition are also
  available. The residual checks the equation actually solved. Inspect the
  reference weight, rank, pole warnings and amplitudes before interpreting a
  result. A state-specific shift does not implement a multistate interaction.
- **Spectra** use corrected gaps and signed parent CAS transition dipoles.
  Overlap tracking follows a matched pair. Energy-order requests sort the
  corrected candidates before applying line and energy limits. For finite
  excited-state requests in sectors larger than eight, the candidate window
  includes two spare roots, all weighted roots and the boundary degeneracy.
  A higher parent can still cross into this window. A zero spectrum count
  requests the whole spin sector. CAS fragment binding plots remain disabled.

### Testing and resource limits

`hartreefock_mrpt2` runs under CTest. Both test executables accept the
following switches. The last two run the same optional H₈ benchmark in
separate processes.

```powershell
$test = "./build-cmake/HartreeFock/Release/hartreefock_boundary_tests.exe"
& $test ./HartreeFock/sto3g.txt --mrpt2
& $test ./HartreeFock/sto3g.txt --mrpt2-reference
& $test ./HartreeFock/sto3g.txt --mrpt2-streamed
```

The [numerical tests](HartreeFock/MRPT2Tests.cpp) include parent rejection,
orbital rotations, the LiH variance and determinant counts, open-shell Li,
two spin projections of triplet H₄, separated fragments, frozen cores, rank loss,
denominator sweeps, cancellation, memory rejection and both backend paths.
The adapter tests cover settings, corrected line order, dark states, scans
and state tracking. To regenerate the independent targets, run
[the PySCF scripts](tests/README.md#independent-references) or the
[OpenMolcas jobs](tests/openmolcas/README.md). CTest uses fixed values.

The explicit reference uses full-basis CI links and transformed integrals.
The streamed calculation generates signed substitutions by charged active
sector and stores only mixed integral pairs. Matrix-free CASPT2 retains local
bases and a determinant index and solves with MINRES, up to 500 iterations
by default. It checks the residual but cannot certify the closest eigenvalue.
The automatic choice streams both NEVPT2 methods and uses reference CASPT2
only for at most 12 MOs when its estimate fits both 32 MiB and the user's
limit. Override with `PTBackend::Reference` or `PTBackend::Streamed`.
`EstimateMRPT2` gives a conservative additional workspace estimate for a
PT solve. The default limit is 2 GiB on x64 or 384 MiB on Win32. Allow
separately for the HF and CAS objects and concurrently running scan workers.
The contracted basis and charged-sector sizes still limit practical systems.

One MSVC Release x64 run on linear H₈ with spacing 1.8 bohr, STO-3G and
CASCI(4,4) gave the following results. The parent was −4.24001223182 hartree.
There were 2,658 candidate determinant rows and 350 retained directions
from 1,060 ordered generators. Times exclude HF and CASCI. Process peak is
the cumulative working-set high-water mark including the parent and runtime.

| Method | Backend | Correction (hartree) | Time (ms) | Estimated MiB | Peak process MiB |
|---|---|---:|---:|---:|---:|
| SC-NEVPT2 | Reference | −0.059559206127 | 2.4 | 0.65 | 12.44 |
| SC-NEVPT2 | Streamed | −0.059559206127 | 5.0 | 0.07 | 12.46 |
| PC-NEVPT2 | Reference | −0.060132458588 | 24.7 | 1.53 | 12.44 |
| PC-NEVPT2 | Streamed | −0.060132458588 | 28.5 | 0.94 | 12.46 |
| SS-CASPT2 | Reference | −0.056290934943 | 38.4 | 35.54 | 12.44 |
| SS-CASPT2 | Streamed | −0.056290934943 | 193.1 | 2.96 | 12.46 |

The streamed CASPT2 solve took 20 iterations with a residual of 1.55 × 10⁻¹⁰.
The estimate precedes rank reduction and can exceed actual allocations.
The OpenMolcas comparison traces the fixed-orbital
CASPT2 differences for triplet H₄, H₆ and H₈ to an extra factor of √2 in the
OpenMolcas 26.10 A–E coupling. Both C++ backends match the corrected build to
all ten printed decimals. Use `--ae projected` to require the corrected result
and `--verify-ae` to reproduce both conventions on the OpenMolcas orbitals
with PySCF. The optimized LiH, H₄ and H₆ CASPT2 corrections agree with
OpenMolcas within 10⁻⁷ hartree.

## Diffuse water regression

After the Release build, the following optional test exercises the 97-function
Cartesian water case with two additional diffuse layers on d-aug-cc-pVDZ. It checks RHF
convergence and the first two bright bands in CIS, TDHF and CIS(D). It also
compares the lowest five triplet CIS energies with a dense solve of all 460
spatial excitations. Allow a few minutes for the two-electron integrals.

```powershell
./build-cmake/HartreeFock/Release/hartreefock_boundary_tests.exe ./HartreeFock/sto3g.txt --diffuse-water
```

The separate [guided ΔSCF](HartreeFock/DeltaSCFTests.h) and
[NOCI](HartreeFock/NOCITests.h) checks use d-aug-cc-pVDZ with no extra layers.
The file specifies 58 spherical functions for water. Both commands retain the
61-function Cartesian default for compatibility. To compare the conventions
explicitly, run the following from the repository root.

```powershell
$test = "./build-cmake/HartreeFock/Release/hartreefock_boundary_tests.exe"
foreach ($mode in '--spherical','--cartesian') {
    foreach ($case in '--delta-cis-water','--noci-water') {
        & $test ./HartreeFock/sto3g.txt $case $mode
        if ($LASTEXITCODE -ne 0) { throw "Failed $case $mode" }
    }
}
```

The native `HartreeFockNumericsTests.exe` accepts the same arguments.
CTest runs both NOCI variants. The longer ΔSCF checks are optional and
compare the original and orthonormalized SCF representations for each
angular convention.
