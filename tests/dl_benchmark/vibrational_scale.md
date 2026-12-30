# VCI and radial DVR solver crossovers

Run `python -B tests/dl_benchmark/vibrational_report.py` from the repository root and open `tests/dl_benchmark/results/vibrational_scale.html` locally to select a calculation, level count and time or peak memory. The [measurement table](results/vibrational_scale.csv) records the trial counts, medians, timing ranges, peak working set and commit, energy differences, and old and new Automatic choices. Its time ratio is dense divided by Davidson–Liu, so a ratio above 1 favors Davidson–Liu.

## What changed

The [selection code](../../HartreeFock/VibrationalSolverPolicy.h) uses the requested levels and the dimension of the vibrational Hamiltonian. For eligible partial spectra, Automatic starts Davidson–Liu at the following dimensions and Dense below them. The rounded switch points approximate ranges observed on one machine.

| Levels including ground | VCI product states | DVR interior points | Radial IR interior points with cutoff probes |
|---:|---:|---:|---:|
| 1 | — | 112 | — |
| 2 | 64 | 144 | 160 |
| 3 | 64 | 168 | 184 |
| 5 | 80 | 208 | 224 |
| 8 | 112 | 304 | 304 |
| 10 | 128 | 352 | 352 |
| 12 | 160 | 400 | 400 |
| 16 | 192 | 448 | 448 |
| 20 | 240 | 576 | 576 |
| 32 | 368 | 736 | 736 |
| 40 | 464 | 832 | 832 |
| 48 | 544 | 928 | 928 |
| 64 | 601 | 1,216 | 1,216 |
| 80 | 601 | 1,408 | 1,408 |
| 96 | 601 | 1,600 | 1,600 |

**VCI.** For k levels, round 16 + 11k up to the next multiple of 16, with a minimum of 64 and a maximum of 601. This fit accounts for the guard level that estimates omitted population. When a degenerate multiplet needs a larger search, Automatic checks the expanded window again. Complete spectra and VPT2 use Dense. The limit for dense VCI is 600 product states. For partial spectra, VCI supports up to 20,000 product states and 600 requested levels, subject to workspace.

**Radial DVR.** The GUI counts both endpoints, so add two to the interior dimensions above. Automatic interpolates between the points in the code and adds 12 interior points per extra level above 96, up to 2,049. A complete solve requires Dense, which supports up to 2,048 interior points. A partial solve supports up to 16,384 interior points and 2,048 levels per surface and J, subject to workspace and physical checks. The two emission surfaces can choose independently.

Radial IR with diagnostics probes two more levels and reuses the previous rotational shell. Its switch points incorporate both effects. At larger counts the policy shares the general DVR curve. Standalone rotational fits also use that curve. A reflection-symmetric potential can need a parity partner. Using a single rule throughout a band keeps the initial solver consistent as the centrifugal potential changes with J.

Automatic can retry a stalled iterative calculation densely within the dense limits. For a fit or IR spectrum the retry recomputes the band so all shells use the reported solver. Explicit choices remain available. Neither the thresholds nor the dimension limits guarantee sufficient workspace.

## Measured performance

The former Automatic rule started Davidson–Liu at 128 states or interior points when the requested levels occupied at most one eighth of the space, including optional IR probes. Both policies use Davidson–Liu for eligible partial calculations beyond the dense limits.

| Workload | Cases | Paired trials | Former rule chose faster | New rule chose faster | New rule within 10% |
|---|---:|---:|---:|---:|---:|
| VCI, 3 to 8 modes | 138 | 552 | 107 | 135 | 138 |
| DVR, rotating asymmetric well | 192 | 736 | 122 | 185 | 189 |
| DVR, symmetric well | 108 | 420 | 54 | 99 | 104 |
| DVR, heavier mass | 53 | 146 | 19 | 51 | 53 |
| Radial IR with probes and fit | 82 | 328 | 45 | 81 | 82 |
| Standalone rotational fits | 36 | 144 | 20 | 33 | 35 |
| **Total** | **609** | **2,326** | **367** | **584** | **601** |

These are scores on the calibration cases, weighted equally per input. The counts measure how often a policy selected the faster median. The elapsed time saved depends on the workload. A separate run of Automatic on all 609 cases verified the predicted solver, output counts and energies against fresh dense calls. The maximum difference was below 9.42 × 10⁻¹⁴ hartree.

| Example | Dimension | Levels | Dense ms | DL ms | Dense peak MiB | DL peak MiB |
|---|---:|---:|---:|---:|---:|---:|
| VCI, 3 modes | 165 | 10 | 2.79 | 1.89 | 9.08 | 8.43 |
| VCI, 3 modes | 165 | 20 | 2.70 | 4.24 | 9.10 | 8.71 |
| VCI, 3 modes | 560 | 10 | 55.04 | 5.48 | 20.21 | 9.16 |
| VCI, 3 modes | 560 | 60 | 58.92 | 79.19 | 20.44 | 13.24 |
| DVR | 2,048 | 5 | 4,027 | 22.72 | 109.91 | 9.95 |
| DVR, heavier mass | 2,048 | 96 | 3,988 | 1,868 | 109.91 | 32.77 |
| Radial IR | 512 | 10 | 327.57 | 115.48 | 15.77 | 9.30 |

In the three-mode VCI calculation, ten levels first favored Davidson–Liu between 120 and 165 states. Twenty levels crossed between 220 and 286. Five levels in the rotating radial well were almost tied at 200 interior points and favored Davidson–Liu by 208. The symmetric well needed a larger grid. The heavier well crossed between 1,152 and 1,216 points for 64 levels and between 1,536 and 1,664 for 96. A fast sine transform pads its convolution to a power of two, so timing can jump just above a power of two. The switch points are monotone estimates across wells.

Additional Automatic runs beyond the dense limits completed for VCI up to 18,564 states (six modes, twelve basis quanta, ten levels) and radial DVR up to 16,384 interior points (five levels). These have no dense comparison and are excluded from the table.

## Measurement and reproduction

The [fixtures](vibrational.h) use prepared force fields or radial curves. The three-mode field includes Coriolis terms. Four-, six- and eight-mode fields use mixed cubic and quartic derivatives. The DVR cases use a rotating asymmetric well, a symmetric well at J = 0, and a heavier mass for higher bound levels. IR includes multiple rotational shells, cutoff diagnostics, transitions and a fit. The standalone fit covers J = 0 through 5. The benchmark excludes electronic scans and force-field construction. VCI includes the dipole projection, populations and IR line generation.

Measurements used an i9-13900KS, Windows x64, MSVC 19.52, Eigen 5.0.0, AVX2 and one Eigen thread pinned to logical processor 4. Each pair used two fresh processes, alternating solver order across two to four pairs. Each requested level count received its own dense and iterative calls. Times cover the numerical call. Memory is the process peak working set through that call, including libraries, inputs and allocations during preparation. Small differences are sensitive to noise, machine and model. The numerical tests separately check degenerate levels, wavefunctions, intensities and physical guard conditions.

Use the [Release build setup](README.md#reproduce) from the repository root. The stored CSV doubles as the list of inputs and repeat counts for the [runner](vibrational_scale.py).

```powershell
cmake --build obj/build-ci --config Release --target hartreefock_dl_benchmark
python -B tests/dl_benchmark/vibrational_scale.py --check --verify-solves
python -B tests/dl_benchmark/vibrational_report.py
python -B tests/dl_benchmark/vibrational_report.py --check
python -B tests/dl_benchmark/vibrational_scale.py --rerun obj/vibrational-scale
python -B tests/dl_benchmark/vibrational_report.py --results obj/vibrational-scale
```

For individual runs, pass the fixture, basis quanta or interior points, level count, and `dense`, `dl` or `auto`. For example, `hartreefock_dl_benchmark.exe vci6 12 10 auto` and `hartreefock_dl_benchmark.exe dvr 16384 5 auto` reproduce the two largest iterative-only checks. Use `--check` without `--verify-solves` to validate the stored policy choices without repeating the solves.
