# Automatic electronic solver selection

Run `summarize_scale.py` as described [below](#how-to-reproduce) to generate `results/crossover.html`. Open the file locally to choose a method and root count. Both calibration executables use Cartesian functions to reproduce the recorded dimensions. The [calibration table](results/crossover.csv) gives the measured median times, their ratio and the solver selected at the start of each search. In the CSV, ratios above 1 favor Davidson–Liu. The [smaller-system report](README.md) also compares memory and the cost of constructing a reference.

## What Automatic does

Let N be the dimension of the electronic excitation block and k the number of roots actually searched. The [selection code](../../HartreeFock/ElectronicSolverPolicy.h) uses the following starting points on x64. These are rounded operating choices fitted to the measurements. The crossover varies with the molecule, CPU, near-degeneracies and convergence of the iterative search.

| Operator | k = 1 | k = 2 | k = 3 | k = 4 | k = 5 | Each additional root |
|---|---:|---:|---:|---:|---:|---:|
| Singlet CIS | 1,024 | 1,984 | 2,688 | 3,456 | 5,120 | +1,024 |
| Triplet CIS | 576 | 768 | 960 | 1,152 | 1,344 | +192 |
| UCIS | 1,152 | 1,408 | 1,664 | 1,728 | 2,176 | +256 |
| TDHF | 2,048 | 2,048 | 2,304 | 2,688 | 4,480 | Already capped |
| UTDHF | 1,728 | 1,728 | 1,728 | 1,728 | 2,432 | +160 |
| Restricted EOM seeds | Dense | Dense | Dense | Dense | Dense | Dense |
| Unrestricted EOM seeds | 112 | 224 | 432 | 576 | 720 | Dense |

Use Davidson–Liu at or above the indicated dimension when k is at most one eighth of N. Larger fractions and full spectra use Dense. For k above five, the CIS and response rows extrapolate up to 8,192 and 4,480 respectively. The caps prioritize memory for partial requests. Four dense arrays for CIS or thirteen for TDHF approach 2 GiB at the respective caps. Their x86 counterparts are 3,584 and 1,920 for roughly 384 MiB. TDHF can reduce its subspace to the size needed for one full block of corrections after restart. These estimates do not guarantee that all other allocations will fit.

The CIS and UCIS rows also apply to CIS(D) and UCIS(D), which change only the subsequent correction. The same parent solver is used for electronic surfaces and guided ΔSCF and NOCI starting orbitals. The number of targets can be smaller than k. Following the fifth state, for example, usually requires a sixth guard root. SOC uses a separate window for each spin, including the guard, and checks its workspace estimate before any larger solve. The final spin–orbit mixing calculation remains dense. The two EOM rows apply only to the CIS starting block shared by EOM-CCSD and EOM-CCSD(T)(a)*.

An energy cutoff starts with up to eight roots. Automatic checks each larger window again when searching for a cutoff, resolving degeneracy or skipping UCIS zero modes. A failed iterative search due to stagnation or the iteration limit can retry densely below the memory cap. Cancellation, instabilities and failed residual checks still propagate. Explicit solver choices retain their existing behavior. As before, a guided orbital guess with an ambiguous degenerate state or tied orbital weights can require the full dense eigenvectors for reproducibility.

## Evidence and limits

For each operator, system and requested count, the table compares the median times of the two forced solvers. Across 806 successful comparisons, the largest difference in corresponding energies was 8.77 × 10⁻¹³ hartree or less. The old rule started Davidson–Liu for N ≥ 128 and k ≤ N/8. The counts below show how often each starting rule chose the faster median on the same 318 cases used for calibration. They give a descriptive comparison on this machine. Independent molecules and processors can have different crossover points.

| Operator | Cases | Old rule chose faster | New rule chose faster | New rule within 10% of faster |
|---|---:|---:|---:|---:|
| Singlet CIS | 46 | 17 | 42 | 45 |
| Triplet CIS | 58 | 33 | 56 | 58 |
| UCIS | 51 | 30 | 49 | 49 |
| TDHF | 42 | 17 | 32 | 36 |
| UTDHF | 41 | 18 | 37 | 38 |
| Restricted EOM seeds | 40 | 18 | 37 | 40 |
| Unrestricted EOM seeds | 40 | 22 | 38 | 40 |
| **Total** | **318** | **155** | **291** | **306** |

- **Singlet CIS.** Five roots in the hydrogen series favored dense at 4,096 (59.1 s versus 76.7 s) and Davidson–Liu at 6,084 (154.2 s versus 198.5 s dense). For one root, iteration already won at 841 in this series, while dense held a small advantage at 1,080 in the hydrogen fluoride series.
- **Triplet CIS.** One root crossed between 484 and 576 in the hydrogen series. Five roots crossed between 1,080 and 1,470 in the hydrogen fluoride series and between 1,024 and 1,600 in the hydrogen series. At 3,025 the five-root times were 31.0 s dense and 16.0 s iterative. For one root on the same input they were 31.0 s and 4.85 s.
- **Intermediate counts.** At 2,809 excitations the ratios for two, three and four singlet CIS roots were 1.72×, 1.06× and 0.64×. Four TDHF modes favored dense at 2,025 and iteration at 2,809. For two to four UTDHF modes, iteration won at 1,740 and 1,984 but lost for three and four modes at 1,860. This variation makes a precise system-independent crossover unlikely.
- **UCIS and UTDHF.** Five roots in the open-shell hydrogen series favored dense at 2,112 and iteration at 2,520. Davidson–Liu was 2.59× faster for UCIS and 3.90× faster for UTDHF at 2,520. UCIS first favored iteration at 2,244. For UTDHF the smaller 684-dimensional case also favored iteration, while the 1,012- and 1,045-dimensional cases favored dense.
- **TDHF.** One root at 3,025 took 54.3 s dense and 36.1 s iterative. Five roots favored dense at 4,096 (137 s versus 178 s) and Davidson–Liu at 6,084 (260 s versus 494 s dense). The 4,480 switch is the memory limit inside that measured range. Its exact timing crossover is uncertain.
- **EOM seeds.** Restricted and unrestricted seed operators have different costs. Among restricted cases through 468 singles, iteration only occasionally won for a single seed, by less than 10%. For one unrestricted seed the speed ratio rose from 0.99× at 76 to 1.45× at 130. At five seeds the ratios were 1.13× at 724 and 0.94× at 927. Four seeds use interpolation. These choices do not affect the non-Hermitian EOM solver.
- **Convergence.** Forced Davidson–Liu reached its iteration limit for UCIS (five roots at 2,964), TDHF (one mode at 1,920) and UTDHF (four modes at 1,606 and one at 2,287). Those four requests are excluded from the time ratios. In [separate Automatic runs](results/auto_check.csv), UCIS at 2,964 and UTDHF at 2,287 recovered by retrying densely. The other two started dense. All four matched the dense reference. Retry timings include the failed iterative attempt.

## How to reproduce

Use the [Release build setup](README.md#reproduce) from the repository root. The following commands build the two opt-in targets and run representative cases.

```powershell
cmake --build obj/build-ci --config Release --target hartreefock_electronic_scale hartreefock_eom_scale
$bin = 'obj/build-ci/HartreeFock/Release'
& "$bin/hartreefock_electronic_scale.exe" h2 32 0 2 r 1 5 10
& "$bin/hartreefock_electronic_scale.exe" hf 5 0 3 r 1 5 10
& "$bin/hartreefock_electronic_scale.exe" h2 35 0 1 u 5 --auto
& "$bin/hartreefock_eom_scale.exe" 5
python -B tests/dl_benchmark/summarize_scale.py --check
python -B tests/dl_benchmark/summarize_scale.py --check --verify-solves
```

The [summary script](summarize_scale.py) reads both raw CSV files and queries the Release executable for the initial choice at each dimension and root count. Run without `--check` to regenerate the table and interactive comparison. With `--check`, the script validates the table and any previously generated HTML file. Use `--results` to select a different directory and `--exe` for a different electronic benchmark build. The EOM executable also accepts a fixture or `all` and a logical processor number after the repeat count.

Add `--verify-solves` to repeat the twelve [Automatic checks](results/auto_check.csv) against fresh dense references. This checks the final solver after any retries and requires energies to agree within 10⁻⁸ hartree. It takes several minutes and leaves the recorded timings unchanged. Use `--cpu` to select a logical processor.

The [electronic sweep](electronic_scale.cpp) takes the series, number of units, logical CPU, repetitions, method and one or more increasing root counts. Use `r` or `u` for all methods with that reference, or select `cis`, `triplet`, `tdhf`, `ucis` or `utdhf`. Append `--auto` to compare Automatic with dense and print the actual solver. The [timings](results/electronic_scale.csv) use the same converged reference for all root counts in a trial. One dense calculation of the largest requested prefix supplies the reference and elapsed time for every smaller prefix. It computes the full eigensystem in every case. The table counts a comparison for each prefix. Do not sum the repeated dense times as independent work.

The series use arrays of H₂ units with one s Gaussian per H, or hydrogen fluoride units with 3-21G. A gradual bond-length variation breaks exact repetition. Adding a terminal hydrogen gives an open-shell doublet. These model systems vary the number of occupied and virtual orbitals together. The timings cover the production root or response call, excluding shared SCF preparation. Restricted CIS integrals are prepared beforehand, while the unrestricted API builds its MO cache inside the call. Common downstream work such as evaluating doubles corrections or SOC mixing is excluded.

The [EOM sweep](eom_scale.cpp) uses eight molecular fixtures, their cations and a prepared CC orbital space. [Raw seed measurements](results/eom_scale.csv) contain five alternating pairs per root count on logical CPU 10. The other sweeps used one to three trials per input with independent processes pinned to different logical processors. Some ran concurrently, so cache and CPU load can affect individual timings. The larger one-trial cases are indicative. The data were collected on an i9-13900KS running Windows x64, with MSVC 19.52, Eigen 5.0.0, AVX2 and one Eigen thread per process.
