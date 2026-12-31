# Hydrogen fluoride infrared lines and the hydrogen Lyman series

The [numerical client](compare.cpp) predicts line positions and strengths without using measured frequencies or empirical adjustments. The [comparison script](check.py) reads observations separately. Signed errors are calculated minus observed, and each line receives equal weight when computing averages.

The original figures use Cartesian orbitals. The new calculations below repeat each comparison with spherical orbitals. **Basis file** follows the bundled file's header. [6-31+G\*\*](../../HartreeFock/6-31+g_st__st_.1.nw) leaves the convention unspecified, so it uses Cartesian orbitals. [d-aug-cc-pVTZ](../../HartreeFock/d-aug-cc-pvtz.0.nw) specifies spherical orbitals. Both choices are available in the application and on the command line.

For the CO₂ gas cell and comparison with measured transmission, see the [CO₂ example](../co2/README.md).

## Hydrogen fluoride gas

The [rotational intensity comparison](rotational.md) separates the effect of line frequency from the Herman–Wallis change in transition dipole. It checks absolute intensities with finite-field CCSD dipoles. The radial solver used for the HF tables below already solves the nuclear motion separately at each J.

The [coupled rotation–vibration comparison](coupled.md) checks the general linear solver against both measured lines and the direct radial calculation. It uses the same spherical CCSD potential and dipoles as the Herman–Wallis comparison.

![Measured and calculated HF fundamental lines with the Cartesian CCSD calculation above the measured wavenumbers.](hf.png)

The Cartesian CCSD calculation places all 21 observed transitions too high. The error falls from +14.41 cm⁻¹ at P(10) to +2.65 cm⁻¹ at R(10). A uniform frequency shift would leave errors in the rotational spacings. Using spherical functions in the same 6-31+G\*\* basis reduces the mean absolute position error from **8.05 to 6.12 cm⁻¹**.

The strongest line is R(2) in the measurements and both calculations. Its measured center is 4075.29 cm⁻¹. Cartesian and spherical CCSD predict 4081.57 and 4079.90 cm⁻¹. After scaling each set of strengths to its own maximum for display, the mean absolute errors across the 14 measured strengths are 2.04 and 2.02 percentage points. R(1) has the largest Cartesian discrepancy, at 87.5% measured and 94.6% calculated.

The upper panel uses the 14 measured integrated strengths and a common Gaussian full width at half maximum of 4 cm⁻¹ to make the positions and relative strengths visible. This width is illustrative. The lower panel includes all 21 line centers matched by branch and lower rotational quantum number J. P denotes ΔJ = −1 and R denotes ΔJ = +1. Blank strengths in the [original line table](hf-lines.csv) indicate missing observations.

- [Herget et al., Tables I and II](https://opg.optica.org/josa/abstract.cfm?uri=josa-52-10-1113) give observed centers and a fitted band origin of 3961.43 cm⁻¹. The latter is a separate reference for the calculated J = 0 vibrational spacing. It is excluded from the line errors.
- [Lovell and Herget, Table I](https://opg.optica.org/josa/abstract.cfm?uri=josa-52-12-1374) give strengths at 100 °C (373.15 K). The index m is −J for P and J + 1 for R. See also [NASA's discussion in section 3.2](https://ntrs.nasa.gov/api/citations/19820014949/downloads/19820014949.pdf?attachment=true#page=14).

### Electronic method and angular convention

Each calculation uses ¹H¹⁹F, 31 equally spaced points from 1 to 2.9 bohr, and 6-31+G\*\* with 24 Cartesian or 23 spherical orbitals. All entries are in cm⁻¹. MAE means mean absolute error across the 21 measured positions.

| Method | Cartesian origin | Cartesian MAE | Spherical origin | Spherical MAE |
|---|---:|---:|---:|---:|
| RHF | 4300.77 | 341.70 | 4301.37 | 341.93 |
| MP2 | 3944.90 | 16.28 | 3942.82 | 18.68 |
| CCSD | 3969.53 | 8.05 | 3967.90 | 6.12 |
| CCSD(T) | 3942.51 | 19.46 | 3941.26 | 21.03 |

The original figure used the combination with the smallest line error **after** comparing [18 Cartesian method and basis combinations](hf-models.csv). With 6-311++G\*\*, Cartesian CCSD gave an MAE of 81.03 cm⁻¹. Error cancellation can affect this ranking. The spherical column repeats the comparison at fixed basis and geometry grid.

The solver uses the electronic potential for radial vibrational and rotational states. The correlated calculations in this table use approximate **parent RHF dipoles** for strengths. Scalar relativistic corrections are off. Increasing the CCSD grid from 31 to 61 points changed each of the 27 lines by less than 0.000002 cm⁻¹ for either angular convention. That checks the spacing of this grid only. The [original Cartesian curve](hf-ccsd-curve.csv) and [spherical curve](hf-ccsd-spherical-curve.csv) store the electronic energy and dipole at each separation.

## Atomic hydrogen

### Nuclear motion in the Lyman series

Allowing the proton to move reduces the mean absolute wavelength error from **56.07 to 2.58 picometres** (0.05607 to 0.00258 nm). All five lines move closer to their measured positions. Lyman α changes from 64.64 pm short to 1.54 pm long.

![Wavelength errors for five hydrogen lines with a fixed nucleus and with the finite proton mass.](lyman.png)

| Transition | Observed (nm) | Fixed nucleus (nm) | Finite mass (nm) | Finite-mass error (pm) | Finite-mass oscillator strength |
|---|---:|---:|---:|---:|---:|
| 1s → 2p | 121.56701 | 121.50237 | 121.56854 | +1.54 | 0.414663 |
| 1s → 3p | 102.57283 | 102.51760 | 102.57343 | +0.60 | 0.080349 |
| 1s → 4p | 97.25167 | 97.20173 | 97.25466 | +3.00 | 0.029443 |
| 1s → 5p | 94.97416 | 94.92217 | 94.97387 | −0.29 | 0.014199 |
| 1s → 6p | 93.78136 | 93.72282 | 93.77386 | −7.49 | 0.008143 |

The [new calculation](lyman.csv) holds the 79-function [even-tempered basis](../../HartreeFock/hydrogen-et.nw) fixed. Both runs start from one alpha electron in unrestricted Hartree–Fock and use unrestricted configuration interaction with single excitations (UCIS). We sum oscillator strengths over the three degenerate p components and compare the first five bound groups in energy order. This one-electron test does not probe electron correlation.

The [finite-mass calculation](../../HartreeFock/PostHF.cpp) allows the nucleus and electron to move about their center of mass. In electron masses, the program estimates the proton mass M from the neutral ¹H isotope mass minus one electron, neglecting the binding contribution to mass. The nonrelativistic Coulomb problem then has reduced mass μ = M/(M + 1). The solver multiplies the calculated electronic gaps by μ. For neutral hydrogen it divides the transition dipoles by μ, so both vacuum wavelengths and absorption oscillator strengths increase by a factor of 1/μ. The mass comes from the isotope table and is independent of the observations.

The [measurements](hydrogen-lines.csv) are the hydrogen σ_obs entries in [Kramida, Table 11](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=842564#page=56). We take the reciprocal of each wavenumber in cm⁻¹ and multiply by 10⁷ to obtain the vacuum wavelength in nm. For the uncertainty bars we convert both endpoints separately. The comparison uses the reported unresolved lines. Neither calculation includes fine structure or radiative corrections.

**Why does Lyman ε still miss by 7.49 pm?** The [comparison script](lyman.py) independently evaluates the [exact nonrelativistic hydrogen levels](https://physics.nist.gov/Pubs/AtSpec/node13.html) for the same reduced mass. The 1s → np gap is μ(1 − 1/n²)/2 hartree. For the first three lines the numerical wavelengths are within 0.10 pm of this limit. At n = 6 the exact model gives 93.78137 nm, so the 79-function basis falls 7.51 pm short. This accounts for nearly all the discrepancy in the last line. The analytical values are diagnostics only.

### Historical fixed-nucleus comparison

![Five observed Lyman wavelengths compared with Cartesian UCIS for d-aug-cc-pVTZ plus four diffuse layers and the even-tempered hydrogen basis.](hydrogen.png)

Both basis sets in this historical figure now ship with the application. **Bundled basis** denotes d-aug-cc-pVTZ with four added diffuse layers in the Cartesian convention. **Custom basis** denotes the even-tempered hydrogen basis. Its uncontracted exponents are 2ᵏ, with k from 14 to −4 for s and 5 to −14 for p. The [basis file](../../HartreeFock/hydrogen-et.nw) contains only s and p functions, so the two angular choices give the same result.

| UCIS basis | Functions | Mean absolute error | Largest absolute error |
|---|---:|---:|---:|
| d-aug-cc-pVTZ + 4 layers, Cartesian | 75 | 0.416 nm | 0.927 nm |
| d-aug-cc-pVTZ + 4 layers, spherical | 68 | 0.413 nm | 0.925 nm |
| Even-tempered 19s, 20p | 79 | 0.056 nm | 0.065 nm |

Equal-height sticks in this figure compare positions only. The [original data](hydrogen-lines.csv) include reported uncertainties and computed oscillator strengths. The [spherical calculation](hydrogen-spherical.csv) includes all bright groups, including the discretized continuum. All five even-tempered wavelengths are slightly short with the nucleus fixed.

## Repeat in the application

Under **Computation → Options**, set the SCF mixing parameter to 0.5 and Guess to 0. Enable DIIS, use 1000 maximum DIIS iterations and zero iterations after DIIS. Disable the orthonormal SCF basis and added asymmetry. Enable field-free atomic symmetry. The client uses 300 maximum iterations for the molecule and 3000 for the atom.

### HF infrared band

1. Turn **Auto diffuse** off under **Options → Molecule**. Open **Computation → Structure and spectroscopy**, load [hf-bohr.xyz](hf-bohr.xyz), select **Bohr**, and set Alpha and Beta to 5 each. Choose **RHF**, **6-31+G\*\*** (one plus sign) and **Basis file** or **Cartesian** for the figure. Select **Spherical** for the second calculation.
2. Choose **Diatomic radial IR**, **CCSD** and **Parent HF dipole (approx.)**. Keep **Scalar MV + Darwin** off, leave isotope masses blank and select **Exact DVR**.
3. Use radial grid `1, 2.9, 31`, **Levels, populated, max J** `2, 1, 13`, spin weights `1, 1` and **T (K)** `373.15`. Leave gas-cell transmission disabled. Choose **IR (relative)** and cm⁻¹. Use sticks to inspect positions or a Gaussian FWHM of 4 cm⁻¹ for the plotted width.
4. Click **Calculate** and **Show in main chart**. The complete result has 27 lines including weak outer lines. Use **Replot** to change the display or temperature and **Calculate** after changing the basis. The original scan carried occupied orbitals between geometries. The current client and dialog use independent starting guesses with adjacent-state overlap checks.

### Hydrogen Lyman series

For the even-tempered series, open **Computation → Absorption spectrum**, choose **H (even-tempered)**, click **Lyman preset** and then **Calculate**. The target uses neutral H with 79 functions regardless of the selected molecule and extra diffuse layers. The [Windows smoke test](../../tests/hydrogen_spectrum_smoke.py) exercises the preset and replot.

The preset selects **CIS / UCIS**, **Include proton motion (reduced mass)**, zero for both calculation limits, and **Sticks** over **93.5–124 nm**. Clear **Include proton motion (reduced mass)** and click **Calculate** again for the historical fixed-nucleus results below. The main chart uses summed oscillator strengths.

![Historical fixed-nucleus chart showing the five computed Lyman lines with their calculated oscillator strengths.](hydrogen-main.png)

| Line | Transition | Fixed-nucleus wavelength (nm) | Oscillator strength |
|---|---|---:|---:|
| Lyman α | 1s → 2p | 121.5024 | 0.41444 |
| Lyman β | 1s → 3p | 102.5176 | 0.08031 |
| Lyman γ | 1s → 4p | 97.2017 | 0.02943 |
| Lyman δ | 1s → 5p | 94.9222 | 0.01419 |
| Lyman ε | 1s → 6p | 93.7228 | 0.00814 |

Use **Replot last** to extend the lower bound to 92 nm and reveal three more lines. For d-aug-cc-pVTZ, select H as Atom 1 and O as Atom 2 under **Computation → Options → Molecule**, choose that basis and **4** auto diffuse layers. Select **Cartesian** for the figure or **Basis file** for spherical orbitals. In **Absorption spectrum**, select **Atom 1**, choose **CIS / UCIS** with both limits set to zero, clear **Include proton motion (reduced mass)**, use sticks over **92–124 nm** and click **Calculate**. This range includes the fifth line at 92.854 nm (Cartesian) or 92.856 nm (spherical).

## Build and run the numerical client

From the repository root in PowerShell, follow the [build requirements](../../BUILDING.md#cmake-and-ctest) for x64 MSVC, MFC and Eigen 5. Adjust the Eigen path for your machine.

```powershell
cmake -S . -B obj/build-ci -A x64 -DEIGEN3_INCLUDE_DIR=C:/LIBs/eigen
cmake --build obj/build-ci --config Release --target hartreefock_hydrogen
$exe = "./obj/build-ci/examples/hydrogen/Release/hartreefock_hydrogen.exe"
$basis = "HartreeFock/6-31+g_st__st_.1.nw"
& $exe HF $basis CCSD 31 373.15 --cartesian --jobs 4 --save-curve obj/ccsd.csv
& $exe HF $basis CCSD 31 373.15 --spherical --jobs 4
& $exe HF $basis saved examples/hydrogen/hf-ccsd-curve.csv 373.15
& $exe HF $basis saved examples/hydrogen/hf-ccsd-spherical-curve.csv 373.15
& $exe H HartreeFock/d-aug-cc-pvtz.0.nw 4 --spherical
& $exe H HartreeFock/d-aug-cc-pvtz.0.nw 4 --cartesian
& $exe H HartreeFock/hydrogen-et.nw 0
& $exe H HartreeFock/hydrogen-et.nw 0 --finite-mass
```

Fresh runs use the basis file unless you pass `--cartesian` or `--spherical`. Each command writes computed lines as CSV on standard output and diagnostics on standard error. Use `RHF`, `MP2`, `CCSD` or `'CCSD(T)'` with 31 or 61 radial points. The optional HF job limit defaults to 1, with 0 for automatic scheduling. The `saved` commands skip the electronic calculation, using the supplied basis to construct H and F for their isotope masses. The saved potential and dipole already fix the angular convention.

The `H` command defaults to a fixed nucleus to reproduce the original results. Add `--finite-mass` for ¹H. To recompute both spectra and check the new Lyman table, run the first command below with Python 3. The second command writes a fresh CSV and plot to a separate directory and requires gnuplot with pngcairo.

```powershell
python -B examples/hydrogen/lyman.py $exe
python -B examples/hydrogen/lyman.py $exe --out obj/lyman
```

The Python 3 check recalculates both CCSD curves with parent RHF dipoles, checks rotational intensities using all saved curves and compares hydrogen wavelengths and oscillator strengths. Add `--verify-field` to also recalculate the [finite-field CCSD dipoles](rotational.md).

```powershell
python -B examples/hydrogen/check.py $exe --jobs 4
```
