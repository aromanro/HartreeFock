# Build the numerical library with CMake

Requires MSVC with MFC installed, CMake 3.24 or newer, and Eigen 5. Native x64
builds use AVX2 and require an AVX2-capable CPU. The CMake target propagates the
same Eigen headers and AVX2 settings to its clients to preserve allocation ABI.

From the HartreeFock repository directory:

```powershell
cmake -S . -B build-cmake -G "Visual Studio 18 2026" -A x64 -DEIGEN3_INCLUDE_DIR=C:/LIBs/eigen
cmake --build build-cmake --config Release
ctest --test-dir build-cmake -C Release --output-on-failure
```

The library is `build-cmake/HartreeFock/Release/hartreefock_numerics.lib`.
Use `-DBUILD_TESTING=OFF` at configuration time to build only the library, or
build the `hartreefock_numerics` target explicitly. An installed Eigen package
can be selected using `Eigen3_DIR` instead of `EIGEN3_INCLUDE_DIR`.

Other CMake projects can add the `HartreeFock` source subdirectory and link
`HartreeFock::Numerics`. The sibling DMRG project does this directly: its CMake
file no longer duplicates the 28-file numerical source list. The standalone
build has no dependency on the DMRG project.

The MFC GUI remains built through `HartreeFock.sln`; this CMake build covers the
numerical library and its allocation/computation boundary regression.

## Configuration interaction tests

The default CTest run includes `hartreefock_ci`. It checks FCI, CASCI, CASSCF,
state averaging, overlap tracking and both integral transformation paths. The
ordinary boundary suite checks the RHF and UHF scan and spectrum adapters.

| Phase in the [CI plan](fci_cas_details.md#12-phased-implementation-plan) | Regression checks |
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

## Diffuse water regression

After the Release build, the following optional test exercises the 97-function
water case with two additional diffuse layers on d-aug-cc-pVDZ. It checks RHF
convergence and the first two bright bands in CIS, TDHF and CIS(D). Allow a
few minutes for the two-electron integrals.

```powershell
./build-cmake/HartreeFock/Release/hartreefock_boundary_tests.exe ./HartreeFock/sto3g.txt --diffuse-water
```

The native `HartreeFockNumericsTests.exe` accepts the same arguments.
