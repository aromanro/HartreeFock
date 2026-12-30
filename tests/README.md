# Tests and independent references

Run commands from the repository root. Start with the [CMake and CTest instructions](../BUILDING.md#cmake-and-ctest). The 19 numerical test groups live in [HartreeFock](../HartreeFock/) and use the bundled basis files and fixed reference values. The scripts and benchmarks here are optional.

## Spherical and Cartesian functions

Run the angular basis regression after building the Release tests.

```powershell
ctest --test-dir build-cmake -C Release -R '^hartreefock_spherical$' --output-on-failure --no-tests=error
```

[SphericalTests.cpp](../HartreeFock/SphericalTests.cpp) checks shell counts, transformations, energies and derivatives. It compares H–F at 1.75 bohr with [independent PySCF calculations](derivative_reference.py) using the same [aug-cc-pVDZ file](../HartreeFock/aug-cc-pvdz.1.nw). The two d shells on fluorine each contribute five spherical or six Cartesian functions.

| Angular convention | Basis functions | RHF total (hartree) | All-electron MP2 correlation (hartree) |
|---|---:|---:|---:|
| Spherical, as specified by the file | 32 | −100.033005321145 | −0.225087028809 |
| Cartesian override | 34 | −100.033947845654 | −0.231817246040 |

Fixtures with only s and p functions have the same dimensions in either convention. The large-basis integral test exercises Cartesian functions. The electronic timing tables also use Cartesian functions to preserve the original matrix sizes.

## Windows dialogs

Build the native x64 Release application first. The tests use Windows and the Python standard library. Run them sequentially in an interactive session with assertions enabled. They share an isolated test profile selected by `HARTREEFOCK_TEST_PROFILE`. The scripts set the angular basis explicitly in that profile so a legacy preference cannot change the intended calculation.

```powershell
foreach ($test in 'spherical_ir','h2o','molecular_ir','scan','hydrogen_spectrum','cis_spectrum','polarizability','property_dialog') {
    python -B "tests/${test}_smoke.py"
    if ($LASTEXITCODE -ne 0) { throw "Failed dialog test $test" }
}
```

Each script accepts an optional path to the executable and defaults to `x64/Release/HartreeFock.exe`. Keep the basis files, [H₂O fields](../examples/h2o/) and [CO₂ fields](../examples/co2/spherical/) alongside the executable in their build layout.

The [molecular IR test](molecular_ir_smoke.py) runs ordinary harmonic, VCI and radial calculations on hydrogen fluoride. It checks pure gas and an H₂ mixture, changes pressure and composition, exercises Auto, RHF, MP2 and corrected moments, and checks when Replot needs a new calculation. It also checks Auto on the saved CO₂ and water grids, then runs the water grid with a separate small collision basis.

The [water test](h2o_smoke.py) switches between presets, calculates the [water spectrum](../examples/h2o/README.md) from the packaged fields, toggles coupled rotation on Replot, checks state-dependent self widths, line mixing, manual and Doppler profiles, and repeats a small MP2 grid from scratch. The [CO₂ test](spherical_ir_smoke.py) uses the packaged fields for replots, then starts and cancels a fresh calculation. See [dialog coverage](../BUILDING.md#exercise-the-windows-dialogs) for details.

## Independent references

Run these scripts with NumPy, SciPy and PySCF in a Linux or WSL environment. They were checked with PySCF 2.15.1. Keep assertions enabled. The scripts print reference values and leave the C++ fixtures unchanged.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2
python3 -B tests/derivative_reference.py
python3 -B tests/relativity_reference.py
python3 -B tests/ci_reference.py
python3 -B tests/mrpt2_reference.py
python3 -B tests/mrpt2_scan_reference.py
```

The [OpenMolcas guide](openmolcas/README.md) describes the standalone input decks and [reference runner](openmolcas_reference.py) for multireference perturbation theory. The runner uses temporary directories for its jobs.

## Benchmarks and generated files

The [Davidson–Liu guide](dl_benchmark/README.md) covers the optional Windows benchmark targets, paired solver checks and report generation. Use `--suite electronic --spherical` for a spherical run. Store new runs under `obj/` to keep the six reference CSV tables intact.

Git excludes native test build directories, Python caches, generated reports and raw runs in `dl_benchmark/results/`. The HTML template is source code and is tracked. The [spectroscopy examples](../examples/README.md) include H₂O, CO₂, H and HF. They run independently of the original local `spectrum_comparison/` directory.
