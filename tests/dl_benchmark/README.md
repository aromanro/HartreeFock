# Dense and Davidson–Liu performance

The [larger electronic sweeps](scale.md) and [VCI and radial DVR sweeps](vibrational_scale.md) extend the comparison below and set the current Automatic solver thresholds.

The [summary CSV](results/comparison.csv) records timing ranges, peak memory and energy differences. From the repository root, run `python -B tests/dl_benchmark/report.py` to generate `tests/dl_benchmark/results/index.html` and open it locally. A fresh benchmark run also writes `samples.jsonl` with individual energies and memory counters. The report links to that file when available.

The recorded electronic runs use **Cartesian** functions. The benchmark keeps this convention by default so the matrix dimensions remain comparable. For example, the restricted water CIS case has 130 single excitations with Cartesian functions and 125 with spherical functions. New runs record the convention in the `angular_basis` column. The vibrational cases have no electronic basis selection.

## Choosing a solver on this machine

- **CIS parents and TDHF.** Dense had the shorter median call in every electronic case measured, including five of 374 CO₂ excitations. On that TDHF case dense took 37.6 ms and Davidson–Liu took 63.2 ms. Davidson–Liu reduced the peak working set from 32.6 to 27.5 MiB. For five of 346 unrestricted water-cation excitations the corresponding figures were 105.8 and 180.2 ms, with 39.4 and 34.8 MiB. These cases do not establish where a larger electronic calculation might favor the iterative method.
- **CIS-based initialization.** The dense EOM seed block took 0.88 ms versus 5.29 ms. Preparing the common reference and orbital space took roughly 670 ms. The choice of seed solver has little effect on that total, and the benchmark makes no claim about how quickly EOM converges afterward.
- **VCI.** With ten levels the faster method changed between 120 and 286 product states. At 560 states, Davidson–Liu sped up the call by 10.4× and reduced the peak working set from 20.2 to 9.2 MiB. Requesting 40 levels reduced the advantage to 1.5×.
- **Radial DVR.** With five levels dense was faster at 128 interior points. Davidson–Liu was faster at every larger tested grid, reaching 171× at 2,048 interior points. The 512-point multi-shell IR calculation improved from 328 to 56 ms. This comparison assumes the electronic curve is already available.

The electronic operators [recompute matrix elements](../../HartreeFock/CISRoots.h) during each iteration, and [TDHF](../../HartreeFock/TDHFDavidson.cpp) applies both response blocks. The relatively small dense matrices in these tests can be built once and diagonalized quickly. The [VCI solver](../../HartreeFock/Anharmonic.cpp) reuses sparse operators, and [DVR](../../HartreeFock/RadialDVR.cpp) applies the kinetic energy with fast sine transforms. These differences help explain why a single threshold based on dimension and root count gives uneven results.

## What the measurements mean

Each row uses five pairs of fresh processes. The first pair runs dense first, the second runs Davidson–Liu first, and so on. The runner forces each solver, rejects fallback, checks the output dimensions and compares every reported energy against the first dense run. It fails on differences above 10⁻⁸ hartree. This comparison checks the energies used by the selected calculation. It does not test the orientation of degenerate eigenvectors, line intensities or convergence of downstream methods.

The measurements here used Windows x64, an Intel Core i9-13900KS, MSVC 19.52, Eigen 5.0.0, Release optimization and AVX2. Both solvers ran with a single Eigen thread. The calling thread was pinned to logical processor 4. No GUI rendering, application launch, output printing or file export is timed. Run-to-run variation matters, especially when times differ by only a few percent.

- **Timed call** is median elapsed wall time from the start to the return of the production function. It includes matrix construction and postprocessing performed inside that function. The benchmarks use the same physical inputs and state limits for each pair.
- **Including setup** is the median of each run's preparation plus call times. Electronic preparation includes loading the basis and converging the reference. The AO repository uses the lower-memory cache setting. The vibrational benchmarks use model inputs, so these times exclude electronic scans and force-field differentiation.
- **Peak working set** is the median Windows `PeakWorkingSetSize` through the end of the call. **Peak commit** uses `PeakPagefileUsage`. Both are whole-process high-water marks, in MiB. The CSV includes the earlier working-set peak measured just before the call. When preparation sets the peak, two solvers can have the same measured footprint despite different temporary allocations. Subtracting the earlier peak would underestimate solver workspace.
- The time ratio is median dense time divided by median iterative time. The memory ratio uses the same convention for peak working sets. Values above one favor Davidson–Liu.

## Inputs and timed operations

The primary electronic case is H₂O with O–H distances of 0.95784 Å and angle 104.508°, using 6-31++G**. The unrestricted calculations use doublet H₂O⁺ at that geometry. Additional cases use H₂O⁺ with aug-cc-pVDZ and linear CO₂ with C–O distances of 1.16 Å and 6-31G*. The CSV size codes for those inputs are 1, 2 and 4 respectively. The dimension is the size of one spin-free excitation space for restricted CIS or TDHF and the total spin-conserving singles space for unrestricted methods.

| Rows | Timed operation |
|---|---|
| `geometry`, `track` | [CIS surface evaluation](../../HartreeFock/CISGeometry.cpp) of the fifth root, including the guard root and integral transformation. Tracking also uses a saved state from 0.95484 Å. Preparing the anchor with dense CIS is outside the call for both solvers. |
| `guess`, `uguess` | [CIS and UCIS natural transition orbital pairs](../../HartreeFock/CISInitialGuess.cpp) for the first five roots, shared by guided ΔSCF and NOCI. The later determinant optimizations and NOCI diagonalization are outside this comparison. |
| `eom` | [CIS starting vectors](../../HartreeFock/EOMCCSD.cpp) shared by EOM-CCSD and EOM-CCSD(T)(a)*. Both use a prepared CC orbital space. The EOM Jacobian eigensolver makes its own independent selection. |
| `triplet`, `soc` | Restricted triplet roots on initialized CIS, and a separate [spin–orbit calculation](../../HartreeFock/SpinInteraction.cpp) starting from RHF. SOC requests five parents per spin, includes all projections and diagonalizes the final 21-state interaction matrix densely in both cases. |
| `tdhf`, `utdhf` | Full response spectra for the selected modes. The [iterative implementation](../../HartreeFock/TDHFDavidson.cpp) retains both response blocks and stability checks. |
| `cis`, `ucis`, `cisd`, `ucisd` | Additional reference spectra. The last two include perturbative doubles corrections for the same selected parent states. As in TDHF, the restricted call uses initialized CIS integrals. The unrestricted API builds its MO integral cache inside the call. |
| `vci` | [Anharmonic IR](../../HartreeFock/Anharmonic.cpp) on three coupled modes at 1,250 K with cubic, quartic and Coriolis terms. Total basis quanta of 7, 10 and 13 generate 120, 286 and 560 product states. Roots include the ground state. |
| `dvr` | [Radial levels](../../HartreeFock/Vibronic.cpp) at J = 7 on an asymmetric well from 1 to 7 bohr, reduced mass 1,000 electron masses. N counts only interior points. The end walls add two points to the GUI grid count. |
| `ir` | Radial IR on the same well at 1,250 K with two populated vibrational levels, maximum lower J = 5, diagnostic probes, warm starts and rotational fitting. All 77 returned transition energies are checked. |

## Reproduce

From the repository root, use a Windows x64 CMake configuration with testing enabled. Adjust the Eigen directory as needed. The benchmark is excluded from normal builds and CTest.

```powershell
cmake -S . -B obj/build-ci -A x64 -DBUILD_TESTING=ON -DEIGEN3_INCLUDE_DIR=C:/LIBs/eigen
cmake --build obj/build-ci --config Release --target hartreefock_dl_benchmark
python -B tests/dl_benchmark/run.py --out obj/dl_results
python -B tests/dl_benchmark/report.py obj/dl_results
python -B tests/dl_benchmark/run.py --suite electronic --spherical --out obj/dl_spherical
python -B tests/dl_benchmark/report.py obj/dl_spherical
```

The runner accepts `--suite electronic`, `--suite vibrational` or `--suite scale`, plus `--repeats` and `--exe`. Choose a different output directory for each subset to preserve previous runs. To time a single case, pass its method, size and roots from the CSV followed by `dense` or `dl` to the executable. For example, `dvr 512 5 dl` computes five levels on 512 interior points.

Use `--spherical` with `--suite electronic` or `--suite scale`. For a single electronic case, append the same switch to the native command, for example `hartreefock_dl_benchmark.exe cis 1 5 dl --spherical`. The separate electronic and EOM calibration executables use the original Cartesian convention.
