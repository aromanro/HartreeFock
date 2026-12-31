# HartreeFock
A program implementing the Hartree–Fock/self-consistent field method (and more, see the README at the end)

[![Codacy Badge](https://api.codacy.com/project/badge/Grade/1c15e477f0f74dbfb479556bba9dd725)](https://app.codacy.com/gh/aromanro/HartreeFock?utm_source=github.com&utm_medium=referral&utm_content=aromanro/HartreeFock&utm_campaign=Badge_Grade_Settings)
[![CodeFactor](https://www.codefactor.io/repository/github/aromanro/hartreefock/badge)](https://www.codefactor.io/repository/github/aromanro/hartreefock)

Description is available here: http://compphys.go.ro/the-hartree-fock-program/

Some Hartree-Fock theory here: http://compphys.go.ro/the-hartree-fock-method/

Some things more general (Schrödinger equation, Born-Oppenheimer approximation, variational principle), here: http://compphys.go.ro/how-to-solve-a-quantum-many-body-problem/

### TOOLS

The project compiles on Windows with Visual Studio 2026 (the code can be compiled with older versions starting with VS 2015, but it's currently maintained with VS 2026 and C++ 17 or higher).

### LIBRARIES

Besides mfc and other typical VC++ runtime libraries, the program uses GDI+ for drawing.
Eigen 5 is also used. It worked with an older version as well, but I recommend using ver 5 because it has some fixed issues. 

### PROGRAM IN ACTION

[![Program video](https://img.youtube.com/vi/tmCRJxOAIH8/0.jpg)](https://youtu.be/tmCRJxOAIH8)

### SCF basis and atomic symmetry

With **Use a lot of memory (faster)!** enabled, restricted Hartree–Fock can reuse a packed matrix for successive Fock builds from 10 basis functions upward. For spherical CO₂/aug-cc-pVDZ (69 functions) the matrix adds about 22 MiB per active calculation. Turn this option off to use direct contraction. Unrestricted calculations and iterations with an active atomic symmetry projection skip this RHF optimization.

**Computation > Options > Hartree-Fock** saves two independent settings for restricted and unrestricted calculations. Start a new calculation to apply them.

* **Use an orthonormal SCF basis** is off by default. Try it for convergence problems with diffuse functions. For each geometry, the solver factors the overlap as S = LLᵀ and uses X = L⁻ᵀ to transform the core and all four indices of the electron repulsion integrals. It iterates the densities, occupation tracking and DIIS in this basis. All basis functions are retained. The solver rejects a numerically dependent basis or a failed metric check. The transformation takes O(N⁵) work and requires a second packed integral table plus temporary storage per worker. For large scans, reduce the thread count if memory is tight.
* **Enforce symmetry during DIIS for field-free atoms** is on by default. It sets Fock couplings between different x, y or z reflection parities to zero for a single atom in zero electric field. Each UHF spin has its own Fock matrix. Molecules and atoms in an applied field skip the projection. The final convergence check always uses the full physical Fock build with DIIS off. Clear the setting to allow solutions that break reflection symmetry.

With atomic symmetry active, CIS-guided ΔSCF resolves a bright, isotropic group of three degenerate P components into x, y and z in root order before forming the initial orbitals. This keeps equivalent directions distinct. The parent CIS spectrum is unchanged. For example, with **aug-cc-pCVTZ**, **Cartesian** functions, two automatic diffuse layers, both options on, **Alpha** 0.3, **Iterations after DIIS** 0 and **IMOM**, try Li roots 1, 5, 14 or Na roots 1, 10, 19. These are the first components of the first three bright groups.

Numerical library callers can set `useOrthonormalBasis` and `enforceAtomicSymmetry` before `Init`. Both default to false in the library. For ΔSCF set `normalIterAfterDIIS = 0` to match the application default. A target shares the reference's transformed integrals. Public orbitals, densities, overlap, core and integral repository remain in the original atomic orbital basis, including after `Step`. Supply occupied columns to `StartFromOccupied` in that same basis.

For molecular scans and spectra, leaving both populations at zero selects the neutral electron count. An odd count selects UHF even when **Restricted** is checked. Explicit populations must fit in the chosen basis.

Molecular calculations call `CalculateStable()`. Even with **Iterations after DIIS** set to zero, the solver checks the physical Fock build and screens for negative curvature in the occupied–virtual orbital rotations. If it finds a downhill direction, it restarts from rotated orbitals and requires a lower converged energy. Each of up to four stability restarts has its own SCF and DIIS iteration limits. Atoms and explicitly tracked occupations skip the screen.

For slow molecular solves, DIIS can use twelve Fock matrices and rescales its residuals. RHF and density restarts switch after 60 iterations. UHF fits both spin channels together during this refinement. On a fresh UHF start the solver waits until the last tenth of the DIIS window to give the spins time to separate. If an RHF calculation started from the Hückel guess still has a large residual at iteration 120, it tries the core Hamiltonian once within the same budget.

If a scan point fails after reusing a density, the solver tries the configured initial guess once with a fresh budget. This retry still has to pass the stability check and improve on any saddle found at that point. Explicitly tracked states retain their own convergence policy.

For RHF diatomics, a failed solve at a stretched bond can trigger one extra Hückel guess. If the interatomic overlap block has a nonzero Frobenius norm below 0.1, the solver scales that block to 0.1 in the guess. The physical overlap and Hamiltonian stay unchanged, and the orbitals remain restricted.

For a neutral RHF diatomic with unlike atoms, the solver can also retry a failed calculation with neutral fragments in a symmetrically orthogonalized basis. If each fragment has an odd electron count, the two singly occupied orbitals form one doubly occupied bonding combination. For three or more atoms, a failed RHF solve with DIIS enabled can restart from its last determinant with a fresh DIIS history if the residual norm is below 0.0001.

For UHF diatomics, the stability screen can extend from 20 to 40 Lanczos vectors if the lowest curvature is uncertain. A failed solve, a shallow saddle found by the extended screen, or two orbital rotations with curvature below 0.001 Eh can trigger extra initial guesses. A slow cold start on unlike atoms also triggers a comparison because the first solution can depend on atom order. The guesses favor opposite local spins on the two atoms. For neutral molecules with unlike atoms the solver also tries the ground-state spin counts of the separate atoms when opposite local spins reproduce the requested electron counts. These choices affect only the starting densities.

If an open-shell UHF calculation with three or more atoms fails with DIIS enabled, the solver can retry once from the density of the core Hamiltonian. This can help with nearly degenerate orbitals on a rounded molecular axis.

Each retry uses the physical Hamiltonian and must pass the usual convergence and stability checks. The solver compares energies against the last determinant and any saddles encountered. Extra solves can increase runtime.

For long diatomic UHF solves in the original AO basis with up to 52 orbitals, the solver can cache up to 32 MiB per worker for the current geometry. It stores nonzero Fock contributions when they fit. Tilting the molecule can make many more integrals nonzero, so the solver can instead store a single table of integrals using pair symmetry. Larger systems use direct evaluation.

The [stability check](HartreeFock/SCFStability.cpp) is local and stays within the selected RHF or UHF model. Strongly stretched bonds can have several locally stable solutions. If nearby geometries show a jump, compare independent initial guesses and scans in both directions. Library callers can use `Calculate()` for a stationary solution without this screen.

### Post-Hartree-Fock bond scans

In **Computation > Options > Post Hartree-Fock**, check **Compute post-Hartree-Fock energies**, select a method and click **OK**. Start a new bond scan. The method and root are saved independently of the absorption spectrum settings. Uncheck the box for a plain HF scan. Older profiles retain MP2 as the default method.

| Method | Quantity plotted against bond length |
| --- | --- |
| MP2, CCSD, CCSD(T) | The molecular total includes the chosen correlation correction. The binding energy uses the same method for the molecule and its separated atoms. The HOMO remains the HF orbital energy. |
| CIS, CIS(D), TDHF, EOM-CCSD, EOM-CCSD(T)(a)* | The vertical excitation energy of the selected root. This plot takes precedence over the total, HOMO and binding chart selection. It uses the chart's energy and length units and sets the vertical range automatically. |
| [FCI, CASCI and CASSCF](#fci-casci-and-casscf) | Choose the lowest total, an excitation gap or an excited total. Excited scans can follow the selected state by overlap. |

All groups support RHF and UHF. For CIS through EOM, RHF selects singlets and UHF includes spin-conserving states. FCI and the CAS methods have a separate spin selection. **Excited-state root** starts at 1 and counts positive energies, including dark states. For CIS(D) choose the parent CIS root. For EOM-CCSD(T)(a)* choose the relaxed EOM root before the final star shift. Only that root receives the final correction. The default selection uses energy order at each geometry, so the electronic character can change at a crossing.

For example, try H₂ with STO-3G and a scan from 0.6 to 0.8 Å. Compare the RHF CCSD ground-state curve with **CIS** root 1. Excitation scans skip the separated atoms. If a corrected total or binding curve falls entirely outside the saved vertical range, the chart fits the data for that plot. A failed geometry leaves a gap. Coupled-cluster methods can be expensive at every point, so start with a small basis, a short scan and few worker threads.

Library clients can call `HartreeFock::PostHFScanEnergy(hf, method, root)` from `PostHF.h` after HF convergence. It returns a total energy or an excitation gap in Hartree as described above. For ground-state CCSD(T), `SpinOrbitalCCSD::solve()` returns the CCSD correlation energy and `triplesCorrection()` returns the additional (T) contribution.

### Molecular structure, IR and relativistic corrections

Open **Computation > Structure and spectroscopy**. This dialog starts from the molecule options, using the specified spectrum bond length or 1 Å when that length is automatic. You can choose a local basis, load one XYZ file or paste coordinates. Choose the units explicitly. Set both electron counts to zero for a neutral molecule with the default spin populations. For ions or other spin states enter both counts. **Auto** uses RHF for equal counts and UHF otherwise. The dialog inherits the SCF and extra diffuse layer settings.

To check the derivatives, select **STO-3G**, **Bohr**, **RHF**, **HF** and **Derivatives at input geometry**. Use this H₂ input with one electron of each spin.

```text
2
H2 at 1.4 bohr
H 0 0 0
H 0 0 1.4
```

Select **Compare both** for the gradient, Hessian and dipole response. Leave **Half step** checked at 0.005 bohr. **Calculate** compares the analytical results with 145 energy evaluations, including the center. The second H has a z gradient near +0.02845406 hartree/bohr and a zz curvature near 0.48199509 hartree/bohr². The report includes both step sizes, signed differences, maximum and RMS errors and the four HF gradient contributions. **Optimize geometry** should give a separation near 1.34591936 bohr for this basis.

**Precondition BFGS** is checked by default for restricted ground-state geometry and IR optimizations. It uses one analytical RHF/STO-3G Hessian at the starting geometry to estimate the stiffness of each direction. All energies and forces used to accept steps and the final vibrational calculation still use your selected method and basis. This can save expensive numerical gradients. For short optimizations the extra Hessian can cost more than it saves. Clear the box to use ordinary BFGS. The report identifies the starting Hessian or explains a fallback. The H₂O and CO₂ grid presets keep their own symmetry-based Newton optimizers. See [geometry optimization](STRUCTURE.md#compare-derivatives-and-find-a-minimum).

For a polar molecule, change the two atom rows to `Li 0 0 0` and `H 0 0 3`, reset the spin counts to 0 and 0, and choose one of the following tasks.

| Task | Example |
|---|---|
| Optimize and compute harmonic IR | Use HF and analytical derivatives. Check the minimum and normal modes. Set **T** to 295 K, enable **Resolve rotation** and **Replot** to see P and R lines. Try isotope masses `7.016, 2.014` in u. |
| Diatomic radial IR | Try the grid `1.5, 6, 101` in bohr and limits `2, 1, 1` for two vibrational levels, one populated level and maximum lower J of 1. Increase the domain, resolution and population limits to check convergence. |
| Relaxation and vibronic emission | Choose CIS root 1. Inspect both minima, the vertical gaps and their difference, the adiabatic gap and the zero-point corrected 0–0 energy. Set **Quanta per mode** for independent oscillators or **Total quanta** for **Duschinsky mixing**. |
| Diatomic radial emission | Use CIS root 1 and the grid `1.5, 6, 81`. Start with 2 lower levels and 1 upper level. The LiH 0–0 origin is near 0.165164 hartree. Increase each count separately for the J = 0 progression. The calculation integrates signed transition dipoles over the bond. |
| Spin-orbit interaction | Choose CIS for closed-shell LiH. **States** counts roots per spin for CIS or parents including the ground state for CI. Zero selects all. Blank effective charges use the unscreened one-electron model. For effective charges provide one per atom and name the source. |
| Single-point energy | Select HF and **Scalar MV + Darwin** to report separate first-order mass–velocity and Darwin terms. Scalar-corrected structures require numerical derivatives. |

For **Spin-orbit interaction > CIS**, the **CIS solver** selects how to compute the singlet and triplet parents. A small **States** value allows Davidson–Liu to compute just the needed roots. The calculation keeps degenerate partners and all spin projections. The report identifies the actual solver for each spin. See the [spin–orbit model](RELATIVITY.md).

For diatomic radial IR and emission, the **DVR** menu under **Replot from saved data** selects the nuclear eigensolver. Change it with **Replot** to compare dense and Davidson–Liu results on the same electronic curves. The [radial solver](VIBRATIONS.md#anharmonic-diatomic-ir) accepts up to 16,386 grid points including the endpoints. A finer grid requires a fresh electronic scan.

For a sodium fine-structure example, enter one Na at the origin, UHF with 6 alpha and 5 beta electrons, STO-3G and **Spin-orbit interaction > CASCI**. In **CI setup** choose inactive orbitals `1,2,3,4,5` and active orbitals `6,7,8,9`. Use four parents. The bare-charge value is a model check. Two-electron screening is absent and can strongly affect the splitting.

**Compare molecular bands.** In either emission task above, choose **Absorption**, **Photon rate** or **Radiated power**. Start with **Gaussian** and a width of 100 cm⁻¹. The report compares both band maxima in cm⁻¹. It pairs absorption with photon counts unless you choose power. The vertical relaxation estimate comes from the two electronic gaps and can differ from the peak-to-peak Stokes shift. Increase the cutoff with **Replot** until the retained probabilities, integrated weights and peaks stabilize. A warning appears below 99% coverage. See [the band comparison guide](VIBRATIONS.md#paired-bands-and-convergence).

**Phosphorescence at relaxed T1.** Choose **Bohr**, **STO-3G**, **RHF**, three alpha and three beta electrons and enter this BH₂⁺ example.

```text
3
BH2+
B 0 0 0
H 0 2 -1.3
H 0 -2 -1.3
```

Select **CASCI**, eight states and **CI setup** with inactive orbital `1` and active orbitals `2,3,4,5,6,7`. Leave effective charges and populations blank. With a 0.005 bohr step and the half-step option off, the calculated T₁ → S₀ photon rate is about 0.1395 s⁻¹. This is a finite-basis check. The program optimizes the spin-free triplet, verifies positive internal frequencies and matches the emitting parent to the all-spin calculation. Inspect the reported overlaps and vary the parent count.

**Vibronic phosphorescence (S0 / T1)** also optimizes the singlet and computes both Hessians. The two minima must have the same number of vibrational modes. Use the [SiH₂ example](RELATIVITY.md#relaxed-phosphorescence) to check Duschinsky overlaps and spin–orbit coupling at the triplet geometry. The BH₂⁺ example above is for vertical emission only. Both phosphorescence tasks support uncorrected CASCI and FCI. Blank populations give equal weights to the three triplet-like levels. For **Spin-orbit interaction** alone, blank populations give the ground group or a thermal distribution. Explicit populations always follow the full mixed-level ordering.

**Correlated IR.** For MP2, CCSD and CCSD(T), choose a permanent dipole next to the electronic method. **Parent HF dipole (approx.)** uses the HF moment with the correlated potential. **Relaxed MP2 dipole** includes orbital response. **Finite-field dipole** differentiates the correlated energy at two field strengths and costs 12 extra calculations per dipole. Start with **Field h (au)** set to `0.001` and inspect the field sensitivity. Changing the model or the field step requires **Calculate**. These options work for RHF and UHF references, including diatomic radial IR. Use numerical Cartesian derivatives for these methods.

**Anharmonic IR.** For a [small-basis water exercise](VIBRATIONS.md#polyatomic-anharmonic-ir), choose **Optimize and compute anharmonic IR**, leave **Active modes** blank in **Anharmonic...** and select **Calculate**. The report includes the harmonic reference, VPT2 fundamentals, overtones, combinations and contributions from mixed states. Set **T** above zero for hot bands. Use **Replot** to switch to vibrational configuration interaction (VCI), change the resonance window or vary the quanta limits. Recalculate after changing isotope masses, the active modes or the displacement settings.

**Molecular collisions.** In **IR options**, enable **Measure a gas spectrum** and **Calculate molecular widths** for a neutral, closed-shell absorber. **Moments → Auto** computes relaxed MP2 dipoles and quadrupoles for both gases, including the optical grid's CCSD(T) correction when available. Choose the [moment method](MOLECULAR_COLLISIONS.md#permanent-moments) and correction basis independently to compare approximations. The electronic response for dispersion remains TDHF. See the [dialog walkthrough](VIBRATIONS.md#molecular-collisions) and comparisons for [CO₂](examples/co2/correlated.md) and [H₂O](examples/h2o/correlated.md).

**Water rovibrational IR.** For ordinary H₂O with equal O–H bonds, select all three modes, VCI and **Resolve rotation**. The [H2O preset](VIBRATIONS.md#water-rovibrational-ir) uses saved electronic fields, proton spin weights and [coupled rotation and vibration](examples/h2o/coupled.md) for the lowest bands. It calculates [state-dependent pressure broadening and line mixing](examples/h2o/collisions.md) for pure water vapor. In **IR options**, clear **Coupled H2O rotation** and choose **Replot** to compare independent asymmetric rotors.

**CO₂ rovibrational IR.** For neutral linear O–C–O with equivalent ¹⁶O ends, select all four modes and VCI. **Resolve rotation** adds rotational branches to fundamentals, hot bands and combinations. See the [dialog instructions](VIBRATIONS.md#carbon-dioxide-rovibrational-ir) and [gas-phase CO₂ benchmark](examples/co2/README.md). The separate benchmark uses a composite electronic surface, a natural isotope mixture and a model of the instrument. Its cached fields let you reproduce the spectra without repeating the electronic calculations.

**IR intensity units.** Choose **IR (km/mol)** and **Replot** to show integrated intensities for each harmonic or anharmonic band or resolved rotational line. The default is **IR (relative)**. The stick floor uses the selected units. Broadened curves show intensity per unit of the horizontal axis. Radial IR retains its own relative weights.

**Rotational fine structure.** Enable **Resolve rotation**, open **Rotor model**, and set the lower and upper rotational constants. Enter a single B for a linear molecule or A, B, C for a top. You can also set centrifugal distortion D, ℓ-type doubling q for linear bends, Coriolis ζ for symmetric tops, a maximum lower J and individual upper-state parameters by mode. Choose **OK** and **Replot**. **Reset to rigid rotor** restores equilibrium constants in both states. See the [effective rotor examples](VIBRATIONS.md#effective-rotor-parameters) for units, sign conventions and limits.

**Rotation-dependent intensities.** The general harmonic and all-mode VCI rotors default to **Herman-Wallis (rotation-dependent dipoles)**. Clear the checkbox and choose **Replot** to compare fixed transition dipoles at the same line positions. The [first-order calculation](VIBRATIONS.md#rotation-dependent-transition-dipoles) uses the molecular geometry, normal modes and calculated dipoles. See the experimental comparisons for [hydrogen fluoride](examples/hydrogen/rotational.md) and [water vapor](examples/h2o/herman-wallis.md). The dedicated radial, H₂O and CO₂ calculations retain their own optical models.

**Coupled rotation and vibration.** In **Anharmonic...** choose **VCI** with all modes and enable **Couple rotation and vibration**. Keep **Include Coriolis coupling** checked. Use **Replot** on a saved field to recalculate both positions and intensities. The [coupled solver](VIBRATIONS.md#coupled-rotation-and-vibration) supports nonlinear molecules with up to eight modes, diatomics and linear triatomics. See the experimental comparisons for [CO₂](examples/co2/coupled.md), [H₂O](examples/h2o/coupled-top.md), [deuterated water](examples/h2o/isotopes.md) and [HF](examples/hydrogen/coupled.md).

**Fit diatomic bands.** Under **Diatomic radial IR**, use **Fit + compare** and **Replot** to extract vibrational origins, B and D from the saved potential. The report compares fitted and exact line positions through the requested maximum lower J. **Fitted positions** moves the plotted lines while retaining DVR weights. **Exact DVR** restores the original result. Set maximum lower J to at least 1 for a fit and at least 2 to test the residuals.

**Check numerical derivatives.** When **Half step** is checked, the report gives the largest and RMS changes from the full step to the half step for each numerical Cartesian derivative. This step is in bohr and is independent of the electric field step. Compare several steps if the changes are significant for the modes of interest.

**Check radial IR convergence.** Change **Levels, populated, max J** and choose **Replot** to recompute the nuclear motion on the saved electronic curve. The three entries give the total vibrational levels, the number used as lower states and the highest lower J. The report checks the next two J shells, one more populated vibrational level and up to two additional final levels. A change above 0.1% triggers a warning. Check larger limits independently, especially for hot bands. If a level lies outside the grid, reduce the limits and replot or extend the grid and choose **Calculate**. The dialog keeps a completed scan even if the first spectrum fails.

**Spin weights (+, -)** apply to the lower rotational states in diatomic radial IR and in harmonic IR with **Resolve rotation** enabled. Enter even and odd J weights for a linear molecule. For an asymmetric top with a single equivalent pair exchanged by a twofold rotation, enter symmetric and antisymmetric weights. The default `1, 1` gives equal weights. For ordinary H₂O in its symmetric electronic and vibrational ground state try `1, 3`. Use `1, 1` for HDO. Check the reported exchange axis after changing masses. The model omits electronic angular momentum and spin splittings. See [rotational structure](VIBRATIONS.md#rotational-structure) for the assumptions.

**Replot** reuses the saved calculation. The optional range accepts lower and upper limits in cm⁻¹ separated by a comma. The merge tolerance and stick floor affect only displayed sticks. **Use final XYZ** copies the final geometry into the dialog. **Export** saves a full report, the geometry in the selected units or CSV plot samples. Cancellation and failed replots retain the previous result. Dense stick charts show the strongest line per display bin. For large continuous profiles the chart keeps the endpoints and both extrema in each bin. CSV exports retain the sampled grid. Long text previews are shortened and the full report retains individual lines.

Reopening the dialog in the same document restores the original XYZ, basis selection, method, derivative choices and CI settings from the last successful calculation. Clearing **Masses** and choosing **Replot** restores the default isotope masses, even if the original calculation used custom values.

An IR plot stays blank when every fundamental or every radial line has relative intensity at or below 10⁻¹⁸. This keeps roundoff in a forbidden band from filling the chart. The report retains the calculated intensities. Library callers can set `PropertyDisplay::irNoiseFloor` to zero to plot all positive intensities.

The [surface guide](STRUCTURE.md) lists supported derivative routes. See [vibrations and emission](VIBRATIONS.md), [relativity](RELATIVITY.md) and [build and test instructions](BUILDING.md) for model limits, reference results and examples. Library clients can also use [PropertyJob.h](HartreeFock/PropertyJob.h) to separate calculation from display.

#### Display and replot a spectrum in the main chart

1. In **Computation > Structure and spectroscopy**, calculate a spectrum. **Show in main chart** becomes available for every spectral result, including IR, rotational bands, diatomic spectra, spin–orbit lines, vibronic absorption and emission, and both phosphorescence tasks.
2. Select **Show in main chart**. The main view and the dialog now use the same plot. Choose **Close** to see it full size or use the application's print preview.
3. Choose **Computation > Replot main spectrum** to reopen the displayed calculation. Change the axis, range, broadening or other applicable settings and press **Replot**. Both views update from the saved data. For example, switch a LiH band from **Photon rate** to **Absorption** without repeating the geometry optimization.
4. Clear **Show in main chart** to restore the previous bond scan or ordinary absorption chart. Completing a new bond scan or ordinary absorption run also switches the main view back to that workflow.

**Calculate** starts a separate preview. It leaves the main chart in place until you choose **Show in main chart** for the new result. **Structure and spectroscopy** opens the most recent successful calculation or replot, while **Replot main spectrum** opens the one currently on the main chart. The latter command is available only while a spectrum from this dialog is displayed. These results belong to the current document.

Cancelled or failed calculations preserve the displayed spectrum. A successful replot with no visible intensity clears the old lines and labels the chart accordingly. Change the populations, range or stick floor and replot to recover visible lines.

### Dipole polarizability and photoabsorption

Open **Computation > Dipole polarizability** to calculate the electronic response at fixed nuclear positions. Choose a molecule, either atom or the even-tempered hydrogen basis. For a molecule, set the bond length in angstroms. Fresh calculations use the geometry, basis, electron counts and HF settings from **Options**.

| Source | Calculation |
|---|---|
| **Direct TDHF / UTDHF** | Solve the driven response for three Cartesian field directions. The static limit gives the coupled HF polarizability. Dense setup is performed once, with a linear-time tridiagonal solve at each frequency. |
| **TDHF / UTDHF - all states** | Calculate all TDHF excitations and sum their transition moments. This provides an independent check of the direct solver for the same HF reference. |
| **Last absorption spectrum - state sum** | Reuse the saved transitions from **Absorption spectrum** with their original method, geometry, and state limits. This option appears when transitions are available. The read-only target and bond length show the saved geometry. Switching back restores the inputs for a fresh calculation. |

Select **Static only** and **Calculate** for the undamped tensor at zero frequency. For a scan, enter increasing bounds and the number of points, up to 100,001. One point requires equal bounds. The grid is uniform in the selected unit, including both endpoints. Wavelength must be positive. If two requested points would give the same photon energy at machine precision, widen the range or reduce the point count. Very narrow plots label the horizontal axis relative to the first point. The sample report and CSV retain absolute coordinates.

Damping is the imaginary energy shift in eV, approximately the half-width of an isolated line. Use positive damping for absorption. At an undamped resonance the solver reports an error if a field drives the resonant mode. A completely dark mode leaves the response from the other modes available.

For example, select **H (even-tempered)**, **Direct TDHF / UTDHF**, 9–13 eV, 801 points and 0.02 eV damping. Choose **Calculate**, then **Cross section (Mb)** to see the Lyman resonances. The static isotropic polarizability in this basis is about 4.4976053 atomic units.

**View** switches between the real or imaginary polarizability and the isotropic photoabsorption cross section. Select the isotropic mean or a tensor component, or enter a sample number and choose **Go** to inspect its tensor. Every scan reports the undamped static result separately. A damped scan at zero photon energy evaluates the response at an imaginary frequency.

**Export CSV** writes the static row followed by all scan points, including photon energy, damping, all nine complex tensor components, the trace divided by three and the cross section in megabarns (1 Mb = 10⁻¹⁸ cm²). The last column identifies the calculation and flags limited state sets and omitted negative EOM strengths. Export always uses the last successful result, even after input changes or cancellation. Closing the dialog retains the result until a new document is started.

The state sum uses both resonance terms in [Toulouse's response theory notes, section 2.5.3](https://www.lct.jussieu.fr/pagesperso/toulouse/enseignement/molecular_properties.pdf#page=17). In atomic units the [cross section](https://nomad-laboratory.de/uploads/publications/th/Gobre_VV_thesis.pdf#page=64) is 4π ω Im(αᵢₛₒ) / c. Changing the horizontal unit leaves this value unchanged at a given photon energy. The separate **Absorption spectrum** window plots oscillator strengths or their density.

**Accuracy.** Both TDHF routes work in a finite orbital basis. The cross section describes broadened discrete lines and does not model an ionization continuum. The saved-state sum is an estimate based on available transitions. A state cutoff, a single ΔSCF excitation or a small active space can omit significant contributions even far below resonance. For EOM the sum uses symmetrized products of the forward and reverse moments and excludes negative strengths with the same warning threshold as the absorption plot.

Library callers can construct [Spectral::DirectTDHF](HartreeFock/DirectTDHF.h) from a converged HF reference or [Spectral::DipoleSum](HartreeFock/DipoleResponse.h) from an electronic spectrum. Both provide `evaluate(energyHartree, dampingHartree)` and accept an optional cancellation flag. Use `Spectral::DipoleScan::calculate(grid, solver)` for the static result and frequency scan. The grid uses the selected axis unit and damping in eV.

### Absorption spectra

Open **Computation > Absorption spectrum** for the chosen molecule, either atom or [isolated hydrogen](#hydrogen-lyman-series). The HF settings and electron counts select a restricted or unrestricted reference. CIS(D) and UCIS(D) use the corrected energies with the corresponding CIS or UCIS transition dipoles.

The parentheses matter. The code names `PostHFMethod::CISD`, `getSingletCISDSpectrum` and `getUCISDSpectrum` all refer to perturbative doubles corrections. Variational CISD and UCISD would diagonalize the reference, singles and doubles in one space. Those methods are currently unavailable.

Under **Calculation limits**, set **Max states** to keep the lowest positive excitation energies, including dark states. **Cutoff (eV)** includes states at or below the given energy, regardless of the display unit. Each field defaults to 0 (unlimited). If both are set, only states meeting both limits are kept.

For CIS(D) and UCIS(D), both limits apply to the original CIS states **before** the doubles correction. This skips expensive or unstable corrections for excluded states. The corrected states can change order or move across the cutoff. For example, with water at 0.95784 angstroms and 104.508 degrees using 6-311++G**, a 16 eV cutoff selects 15 parent CIS states. A three-state limit includes the first two bright transitions and the dark state between them.

The **Solver** menu applies to CIS / UCIS, their perturbative doubles corrections and TDHF / UTDHF. It also controls the CIS targets used to initialize guided ΔSCF and NOCI. The window title reports the solver used. **Replot last** keeps the previous calculation. Choose **Calculate** to use a different solver.

* **Automatic** uses the [measured electronic solver crossovers](HartreeFock/ElectronicSolverPolicy.h). The spectrum dialog shows the dimension at which the initial search switches to Davidson–Liu. The preview updates when you change the reference, method or limits. For example, with 1,024 singlet CIS excitations, Automatic iterates for one root and diagonalizes densely for five. An energy cutoff starts with up to eight roots. The solver checks the choice again when the window grows or a guard root is needed. A search for more than one eighth of the space always uses Dense in Automatic mode.
* **Dense** builds the CIS or TDHF matrices and computes all eigenpairs before selecting transitions. A request for all states without a cutoff always uses this path.
* **Davidson-Liu** computes the lowest roots iteratively. Set a state count or a cutoff. Each matrix-vector product uses the molecular integrals directly. The transformed integrals and any doubles intermediates still require memory. A wide energy window may require several solves.

For guided ΔSCF and NOCI, the preview uses the highest requested CIS or UCIS root plus one guard root. When atomic symmetry is active, it adds three roots instead to accommodate a complete P triplet and a guard. For example, molecular NOCI targets 4, 1 and 2 start with a five-root search. The order of the targets does not affect the threshold.

The [TDHF solver](HartreeFock/TDHFDavidson.cpp) expands a common subspace for X+Y and X−Y. It retains the full response coupling, checks both residuals and tracks the lowest eigenvalues of A+B and A−B for stability. UTDHF excludes only uncoupled, dipole-inactive zero modes. The returned states keep the original excitation indices. O and OH in 6-31G can have a zero mode in A+B that remains coupled in A−B. UTDHF and direct TDHF polarizability reject these references.

Library callers can pass `{5, 0., Spectral::CISAlgorithm::Davidson}` as the excitation limits and inspect `spectrum.cisAlgorithm`. Omitting the third field selects Automatic. Requesting the optional UCIS spin expectation vector requires every eigenvector and uses Dense. Zero modes are skipped when counting positive roots, and transition IDs keep the original parent indices. Within a degenerate multiplet the eigenvectors can rotate between solvers. Compare the total oscillator strength over the complete multiplet.

Under **Horizontal axis unit**, choose photon energy (eV or Hartree), vacuum wavelength (nm), wavenumber (cm^-1) or frequency (THz). Enter increasing limits in that unit, using 0 for either automatic limit. Switching units converts the limits and reverses them for wavelength. The automatic wavelength window stays finite around the calculated lines.

**Sticks** display the discrete oscillator strengths. **Gaussian** and **Lorentzian** display oscillator-strength density per selected axis unit. Broadening uses a fixed energy width (FWHM in eV, default 0.20 eV). The density conversion preserves the area over matching intervals. In wavelength coordinates a broadened line can be asymmetric and its maximum can shift slightly from the stick. A narrower window clips the curve without renormalizing it.

Use **Replot last** to change the axis unit, range, line shape or width while retaining the previously calculated states. Use **Calculate** to apply and save a new target, calculation limits, geometry or method.

#### Hydrogen Lyman series

1. In **Computation > Absorption spectrum**, select **H (even-tempered)**. This target uses one neutral hydrogen atom and the [19s, 20p basis](HartreeFock/hydrogen-et.nw). It leaves your molecule settings intact and skips both **Auto diffuse** and the three extra p shells.
2. Click **Lyman preset**. This selects **CIS / UCIS**, enables **Include proton motion (reduced mass)**, clears both calculation limits to zero and sets **Sticks** over **93.5–124 nm** in vacuum wavelength.
3. Click **Calculate**. The main chart shows five lines, from Lyman α at **121.569 nm** to Lyman ε at **93.774 nm**. Stick heights show the calculated oscillator strengths.

To inspect the four shorter-wavelength lines, change the range to **93.5–104 nm** and click **Replot last**. Replot uses the mass convention of the saved result. To reproduce the fixed-nucleus calculation (121.502 to 93.723 nm), clear **Include proton motion** and click **Calculate**. The [hydrogen example](examples/hydrogen/README.md#nuclear-motion-in-the-lyman-series) compares both calculations with the five measured wavelengths.

The checkbox is also available for **Atom 1** or **Atom 2** when that atom is hydrogen. It applies to field-free one-electron spectra through the post-HF solver. It is unavailable for ΔSCF and NOCI. The original HF reference, bond scans, direct response calculations and molecular spectra keep their original mass conventions. The state-sum response reuses the saved absorption transitions.

#### Vertical ΔSCF

Select **Delta-SCF** to relax one promoted electron at a fixed geometry. The promotion controls replace the state and energy limits. The dialog saves manual and guided settings separately.

* **Manual** (default). Choose **Alpha** or **Beta** and count down from that spin's highest occupied orbital (**HOMO −**) and up from its lowest unoccupied orbital (**LUMO +**). Set both offsets to **0** for the frontier transition. For example, 1 and 2 select HOMO−1 → LUMO+2. The offsets refer to the parent orbitals.
* **CIS-guided**. Check the box and enter a **Root**. Root 1 is the lowest positive excitation in singlet CIS for RHF or spin-conserving UCIS for UHF. Count dark states even if they have no visible peak. The solver includes neighboring roots to identify degeneracies. If a degenerate group cannot be oriented uniquely or the leading natural transition orbitals have tied weights, initialization uses dense eigenvectors for reproducibility.

Guided initialization uses the leading natural transition orbital (NTO) pair of the selected state. The hole and promoted orbital can each be a combination of many parent orbitals. **Auto** chooses the spin with the largest single pair weight, choosing alpha on ties. **Alpha** and **Beta** force that spin and require a non-negligible contribution. The chart shows the actual spin, the initial CIS energy and the NTO weight. For RHF the percentage measures the spatial pair's share of the singlet. For UHF it measures the selected spin pair's share of the entire UCIS state.

**IMOM** (default) tracks overlap with the initial promoted occupied space. **MOM** updates that space after each iteration. Both track each spin separately. The excited determinant uses UHF, including for a restricted parent. The plotted energy is the difference of the two HF total energies, without MP2. By default the oscillator strength uses the transition dipole after projecting out the ground determinant. The chart reports the spin expectation ⟨S²⟩ and absolute determinant overlap. A dark transition has an energy but no visible peak.

**Spin-adapted dipole** works with manual and CIS-guided promotions from RHF and UHF. It defaults to off and the dialog remembers your choice. When enabled, the calculation projects both states onto the lowest spin compatible with the electron counts, **S = |Nα − Nβ| / 2**. This gives a singlet for equal populations and a doublet when the counts differ by one. In guided mode the CIS or UCIS root supplies the initial orbitals. Choosing a different root cannot select a higher spin at fixed populations.

For equal populations the program relaxes both spin-reversed promotions independently, checks that they reached the same projected state and aligns their phases. For unequal populations a spin reversal would change the spin populations, so it uses the spin rotations of the relaxed determinants directly. In both cases an exact finite quadrature over spin rotations removes higher-spin components. The program evaluates the nonorthogonal transition moments using signed Amos–Hall SVD cofactors, removes the projected ground component and normalizes the final state.

The chart shows the projected spin, absolute projected overlap before orthogonalization and spin-adapted oscillator strength. The plotted energy and the energy factor in the oscillator strength still use the relaxed determinant gap. Spin projection is applied after SCF and does not optimize the energy of the projected state.

For a closed-shell RHF parent, **Estimate singlet energy** also optimizes the corresponding high-spin triplet with the same hole and particle. The chart lists the approximate singlet gap 2ΔE(mixed) − ΔE(triplet) separately. This estimate is independent of the dipole option and has no separate peak. The estimate assumes predominantly singlet and triplet character and is rejected if the two ⟨S²⟩ values differ from 1 and 2, respectively, by more than 0.5.

To try it, use H₂, STO-3G, RHF, **0.7408480948 Å**, Alpha, both offsets zero and IMOM. The determinant transition is **20.84840 eV** with **f = 0.44274**. Enabling **Spin-adapted dipole** gives **f = 0.88548** at the same energy. The optional singlet estimate is **25.78068 eV**. These are small-basis regression values.

For CIS-guided ΔSCF, use RHF water with **d-aug-cc-pVDZ**, no extra diffuse layers, **0.95784 Å**, **104.508°**, **Auto**, **IMOM** and the singlet estimate. Choose **Basis file** or **Spherical** for the 58-function calculation. Choose **Cartesian** to reproduce the original 61-function example.

| Angular basis | CIS root | Determinant gap (eV) | Singlet estimate (eV) | Oscillator strength | Spin-adapted strength |
|---|---:|---:|---:|---:|---:|
| Spherical | 1 | 6.18537 | 6.38452 | 0.01556 | 0.03120 |
| Spherical | 2 | 7.92612 | 8.00173 | 0 | 0 |
| Spherical | 3 | 8.70831 | 9.04506 | 0.04893 | 0.09744 |
| Cartesian | 1 | 6.17373 | 6.37359 | 0.01559 | 0.03127 |
| Cartesian | 2 | 7.91622 | 7.99192 | 0 | 0 |
| Cartesian | 3 | 8.69360 | 9.02953 | 0.04891 | 0.09741 |

Root 2 stays dark in both calculations. The [water regression commands](BUILDING.md#diffuse-water-regression) check these results in both the original and orthonormalized SCF representations.

If a target fails to converge, try the other tracking method or adjust SCF mixing. The solver rejects collapse onto the ground state, negative gaps and loss of the requested orbital character. A gap within 10⁻¹⁰ hartree of zero is unresolved at SCF precision. Spin adaptation also rejects inconsistent mirror solutions and collapse after projection. Manual tracking checks the total weight of a degenerate shell. Guided tracking checks the selected NTO directions. A single pair can be a poor description of a strongly mixed state. Nearly degenerate roots can rotate into one another, and different roots can relax to the same determinant.

For the numerical library, include `DeltaSCF.h` and pass a converged HF reference. The target shares its fixed-geometry AO integrals and uses independent occupations, densities and DIIS history. The calculation leaves the parent unchanged.

```cpp
HartreeFock::DeltaSCFOptions target;
target.cisGuided = true;
target.cisRoot = 1; // autoSpin defaults to true
target.estimateSinglet = true; // RHF parent only
target.spinAdaptDipole = true; // RHF or UHF
const auto result = HartreeFock::CalculateDeltaSCF(rhf, target);
const auto& line = result.spectrum.transitions.front();
const double energyEV = line.getEnergyEV();
const double f = line.getOscillatorStrength();
```

For UHF, pass the UHF reference and leave `estimateSinglet` off. Set `autoSpin = false` and `alpha = false` to force a beta promotion. In guided mode `result.hole` and `result.particle` identify the largest parent MO components. To inspect the full pair before relaxation, call `MakeCISInitialGuess(hf, root)` from `CISInitialGuess.h`.

With spin adaptation enabled, `result.spinProjection` contains the selected spin, ground and primary target spin weights, the normalized projected overlap and the signed projected partner overlap when available. `result.determinantDipole`, `result.spinSquared` and `result.overlap` retain the single-determinant values. For already relaxed occupied orbitals, `ComputeSpinProjectedTransitionDipole` in `SpinProjectedTransition.h` accepts a ground state, target and optional second target in a common AO basis.

For direct SCF calculations call `StartFromOccupied` after `Init` with occupied columns orthonormal in the AO overlap metric. RHF takes one matrix and occupies pairs. UHF takes separate alpha and beta matrices, using an AO-by-zero matrix for an empty spin. Calling `Init` again clears tracking.

#### Spin-projected NOCI

Select **Spin-projected NOCI** under **Computation > Absorption spectrum** to mix independently relaxed ΔSCF configurations. The calculation projects the ground determinant and all targets onto **S = |Nα − Nβ| / 2**. This gives singlets for equal populations and doublets for a difference of one electron. Both the energies and the transition dipoles use the projected states.

1. Enter distinct, positive **Roots** separated by commas. Count dark states, starting at 1. The dialog defaults to `1, 2, 3`. Use `1` for RHF H₂/STO-3G. For water, try `3, 5` to mix two strongly coupled configurations or `1, 2, 3, 4, 5` to include nearby states.
2. Start with **Spin** set to **Auto** and **Track** set to **IMOM**. The solver runs one singlet CIS calculation for RHF or one spin-conserving UCIS calculation for UHF. Each root supplies a leading natural transition orbital pair for an independent unrestricted relaxation. **Alpha** or **Beta** selects the promoted electron's spin. The electron counts determine the projected spin.
3. Leave **Mix ground state** checked to diagonalize the entire projected Hamiltonian. Clear it to hold the normalized projected HF state fixed and mix only the components orthogonal to it. A fixed UHF reference can still shift in energy under spin projection.
4. Choose **Calculate**. The chart reports the ground energy shift relative to HF and the rank of the projected basis, including the ground state. For example, **Rank 2/3** means that only one independent excitation remains. The dialog saves NOCI settings separately from single-target ΔSCF.

Input roots select starting orbitals. Output lines are ordered by the final excitation energies and can exchange character and intensity. An independent configuration may be degenerate with the ground state. NOCI retains these configurations in the projected basis and omits final gaps within 10⁻¹⁰ hartree of zero from the spectrum. The chart reports the number of unresolved gaps.

The solver builds overlap, Hamiltonian and dipole matrices for every pair of determinants, removes numerically dependent directions and solves the generalized eigenproblem. Signed dipole amplitudes are combined before computing oscillator strengths. The number of pairs grows quadratically with the number of targets. The integral transformation processes one pair at a time and stores up to fourth-order tensors in the electron count. Start with a few relevant roots. Accuracy depends on which configurations are included and how well they relax.

For the numerical library, include `NOCI.h` and pass a converged RHF or UHF reference.

```cpp
HartreeFock::NOCIOptions options;
options.cisRoots = { 3, 5 };
options.mixGround = true;
const auto result = HartreeFock::CalculateNOCI(hf, options);
const auto& lines = result.spectrum.transitions;
```

Use `CalculateNOCIFromTargets` with a vector of `DeltaSCFOptions` to combine manual and guided promotions or choose spins per target. The result retains the occupied orbitals, projected matrices and total energies. The columns of `coefficients` obey CᵀSC = I. Their squared entries alone cannot be interpreted as probabilities in a nonorthogonal basis. The overlap cutoff defaults to `1e-8` times the larger of 1 and the largest eigenvalue of the normalized, active overlap matrix.

For water at 0.95784 Å and 104.508° with d-aug-cc-pVDZ, the five-root calculation with ground-state mixing gives the following first lines.

| Angular basis | First line (eV) | Oscillator strength | CTest group |
|---|---:|---:|---|
| Spherical | 6.29930 | 0.05191 | `hartreefock_noci_water_spherical` |
| Cartesian | 6.28790 | 0.05195 | `hartreefock_noci_water` |

The tests check both ground-state options. The original Cartesian values use an independent projected CI calculation. The spherical values record the project's own calculation for regression testing. See the [direct commands](BUILDING.md#diffuse-water-regression).

#### Coupled-cluster spectra

Start with **EOM-CCSD**, **Max states = 5** and a small basis. For a quick open-shell example, use Li with STO-3G and request 3 states. The three degenerate components contribute to one stick. Increasing the state count can reveal dark states and higher bands. A count that splits a degenerate multiplet gives only part of its total intensity.

* **EOM-CCSD** solves the ground-state CCSD equations, then the left and right excitation equations and the ground-state Lambda equations. Oscillator strengths use the product of the two transition moments. The restricted calculation selects singlets. The unrestricted calculation keeps the spin-conserving sector, which can include states with different total spin.
* **EOM-CCSD(T)(a)*** adds the [Matthews–Stanton triples correction](https://doi.org/10.1063/1.4962910). Both limits select the relaxed parent roots before the final energy shift. The program sorts the shifted lines by photon energy. **SD dipoles** means the dipoles use the relaxed singles and doubles amplitudes and vectors. The final photon energy enters the oscillator strength. Explicit triples contributions to the transition moments are omitted. For fewer than three electrons or three virtual spin orbitals the two EOM methods coincide.

The solver correlates all electrons. It uses dense diagonalization for small problems and a matrix-free non-Hermitian Davidson solver for selected roots in larger spaces. An energy cutoff alone can require successive searches. Requesting all states is practical only for small systems. The solver rejects requests exceeding 1,024 roots or its workspace limits. Reducing the state count helps the eigensolver. A ground-state workspace error requires a smaller basis.

An energy cutoff includes states on the boundary. Complex roots above the requested window do not invalidate lower lines. Complex roots in the requested window, nonfinite moments and near-singular triples denominators still raise errors.

In a field-free UHF calculation with unequal spin populations, rotating the occupied orbitals of an atom or rotating them around a linear molecule's axis can give another orientation of the same reference. CCSD truncation can shift these partners slightly above or below zero. For chains with rounded coordinates the solver fits an axis to all centers and allows a maximum perpendicular deviation of 0.0002 bohr. It checks the response and curvature of each rotation in the UHF orbital Hessian (A+B). For a tilted linear molecule, keep at least four decimal places in angstrom coordinates. Rounding to two decimals can mimic a real bend, leaving a near-zero partner in the spectrum.

At stretched bonds a rotation of the correlated state can contain substantial double excitations. The solver transforms each verified rotation generator G into the EOM singles and doubles space using exp(-T) G exp(T). For EOM-CCSD(T)(a)* it uses the relaxed amplitudes and checks the parent energy before the final star shift.

Both EOM methods check parent roots within 0.03 hartree of zero. The projection onto the correlated rotations must exceed 80% of the full norm of each left and right vector. Excluded partners consume no state numbers in scans or spectra. Other nonpositive excitation energies still raise errors. This identification is approximate. When several low states mix strongly, inspect how the roots change with bond length.

**Negative oscillator strengths.** In either EOM method, truncating the excitation space can make the product of the two transition moments negative. The calculation keeps the state and its energy, but the line contributes zero absorption and emission. The chart and window title warn when the dipole product is below −10⁻⁹ atomic units. Negative products from −10⁻⁹ up to zero are treated as roundoff. Nonfinite results still fail validation.

Reopen **Computation > Absorption spectrum** and choose **Warnings** to see each affected state, its energy in eV and its signed oscillator strength. For EOM-CCSD(T)(a)* the list also identifies the parent root before the final energy shift. Warnings cover the entire saved calculation, even when you narrow the display range. A failed or canceled replot keeps the original spectrum and its warnings. A new document clears both.

For example, with restricted STO-3G water at 1.1 Å and 104°, state 19 has a negative strength near 33.28245 eV. The neighboring state 20 remains visible near 33.33501 eV. If the remaining sticks are all too weak to display after a negative strength is excluded, the automatic axes span the calculated states and the chart remains empty.

For both EOM methods, **Seeds** selects how to compute the optional CIS starting vectors for the iterative search. Automatic uses Dense for restricted seeds. For unrestricted seeds it considers Davidson–Liu for up to five roots using the [seed benchmarks](HartreeFock/ElectronicSolverPolicy.h). The EOM solver itself still chooses its algorithm independently. The window title identifies the seed solver when those vectors are used. Dense EOM calculations skip the seed step. If the optional guess block exceeds the memory limit, the EOM search starts from its orbital-gap and random vectors.

For code using the numerical library, include `EOMCCSD.h` and keep the converged HF object alive for cancellation.

```cpp
HartreeFock::EOMCCSD eom(hf); // RestrictedHartreeFock or UnrestrictedHartreeFock
auto sd = eom.spectrum({5, 0.});
auto triples = eom.spectrum({5, 0.}, true);
```

In both spectra, `transitions` retains every selected root in final energy order. Use `line.hasNegativeEOMStrength()` to identify warnings and `line.getSignedDipoleStrength()` or `line.getSignedOscillatorStrength()` to inspect the raw result. The ordinary strength and rate getters return zero for negative products. Both transition moments remain available. `upperState` is the displayed state number and `eomParentRoot` is the original one-based EOM root.

The [test guide](tests/README.md) covers CTest, Windows dialog checks, independent references and optional solver benchmarks. The spherical regression checks both angular conventions against PySCF for H–F with aug-cc-pVDZ.

The numerical boundary tests cover H₂⁺, H₂, Li and water. The CTest case `hartreefock_eom_chplus` compares bright and dark CH⁺ transitions against [CCpy's all-electron Olsen-basis reference](https://github.com/piecuch-group/ccpy/blob/1acfa2c97/tests/chplus/test_eomccsdtastar_chplus.py). To run that case directly, pass `sto3g.txt --eom-chplus` to the numerical test executable. The CH⁺ test supplies its own basis.

#### FCI, CASCI and CASSCF

Choose a CI method under **Computation > Absorption spectrum** or **Computation > Options > Post Hartree-Fock** for bond scans. Open **CI setup** to check the orbital and determinant counts for the applied molecular or atomic settings. The scan and spectrum keep separate settings.

| Method | Orbitals | Useful first calculation |
|---|---|---|
| FCI | All spatial orbitals in the chosen basis | H₂ or water in STO-3G |
| CASCI | Fixed HF orbitals with an explicit occupation constraint | LiH with two active electrons in two orbitals |
| CASSCF | The same constraint with optimized orbitals | Compare the lowest LiH singlet with the first two singlets optimized together |

For **LiH in STO-3G** at 3 bohr (about 1.58753 Å), use two alpha and two beta electrons. Enter `1` under inactive and `2, 3` under active. Leave frozen blank. The inactive orbital stays doubly occupied and the three unlisted orbitals stay empty. In CASSCF, frozen columns retain their starting coefficients. An inactive orbital can relax unless you freeze it. The UHF starting frame uses the alpha orbitals as a common spatial basis for both spins.

* **Twice the spin** accepts `auto` for the minimum spin compatible with the populations, `all` for the whole fixed-projection sector, or a nonnegative integer such as `0` for singlets or `2` for triplets. The selection applies before counting positive gaps. Dark states still count toward the root number.
* **CASSCF weights** are relative weights in energy order in that sector. Use `1` for the lowest state or `1, 1` for a two-state average. Extra output states use the optimized orbitals with zero weight. For LiH, the lowest singlet energies are approximately −7.86250448 hartree with CASCI, −7.88121434 with single-state CASSCF and −7.88250433 with FCI. Equal singlet weights give individual energies −7.85516478 and −7.72558847 and oscillator strength 0.07684.
* **CI quantity** selects the lowest total, an excitation gap or an excited total. Root 1 is the first positive gap from the lowest state in the selected sector. By default each geometry uses energy order. For an excited total or gap, enable **Follow state by overlap** to start with that root and follow its character across geometries. The program skips ambiguous assignments. Try smaller steps if a point is lost. CI scans run sequentially. Binding energies require compatible neutral atomic references and are disabled for active spaces and excited quantities.
* **CI workspace** is in MiB. Zero selects 2048 MiB on x64 or 384 MiB on Win32. The estimate covers numerical scratch space and excludes the parent HF calculation, caches and other application data. Use a small positive state limit for spectra. Asking for every state without an energy cutoff can require a dense matrix and all eigenvectors. Smaller active spaces reduce both determinant counts and the cost of orbital optimization.

The [CASSCF optimizer](HartreeFock/CASSCF.cpp) uses preconditioned orbital steps and checks both the gradient and the energy change. Different starting orbitals can converge to different stationary points. For a corrected CAS spectrum, the lowest corrected state in the computed window sets the energy origin and supplies the parent for transition moments. If corrections change the ordering, a larger window can change the result. A calculation that corrects only one parent or explicitly follows a state retains that selection.

For a converged reference `hf`, the numerical library exposes these operations in [CI.h](HartreeFock/CI.h) and [CASSCF.h](HartreeFock/CASSCF.h). C++ orbital and state indices start at zero. This example uses the LiH partition above.

```cpp
using namespace HartreeFock;
CIRequest request;
request.space = {{0}, {1, 2}, {3, 4, 5}, 1, 1};
request.twiceSpin = 0;
request.stateCount = 2;
request.wantTransitionMoments = true;
const auto fci = CalculateFCI(hf, request);  // replaces the partition with all orbitals
const auto cas = CalculateCASCI(hf, request);
CASSCFOptions options;
options.weights = {1., 1.};
const auto sa = CalculateCASSCF(hf, request, options);
const auto density = ComputeCIDensity(sa, 0, 0, true);
```

`stateCount` includes the lowest state and zero requests all states. `totalHartree` contains individual energies including nuclear repulsion. `objective` is the weighted energy for CASSCF. The spectrum retains the parent HF reference and signed transition dipoles. Inspect `spinSquared`, `naturalOccupations`, `residualNorm` and `gradientNorm` to check a solution. Orbital optimization can converge to different stationary points from different starting orbitals.

Use one [CISequence](HartreeFock/PostHF.h) per geometry grid for overlap tracking. Call `Calculate` on each converged reference in order. `Points()` retains both totals, the matched energy index, spin, signed dipole and convergence diagnostics for each accepted point. [CITracking.h](HartreeFock/CITracking.h) also exposes cross-geometry AO overlaps, orbital transport, state assignment and phase alignment. For a degenerate group use the subspace overlap to assess continuity.

See the [CI regression tests and benchmark commands](BUILDING.md#configuration-interaction-tests) and the [multireference perturbation theory examples](BUILDING.md#multireference-perturbation-theory).

### Bond length scans

Set the range in **Computation > Options > Molecule**. The minimum may be zero and the maximum must be greater than the minimum. The chart always starts at zero. Calculations include both endpoints except at zero separation, where the nuclei coincide. For example, 80 intervals from 0 to 2 angstroms give 80 calculated distances from 0.025 to 2 angstroms. A positive minimum includes the starting point and gives 81 distances.

### Using a basis file in C++

Run this example from the repository root with the [numerical library](BUILDING.md#cmake-and-ctest). `Basis::Load` reads the angular preference from the NWChem header. Assign it to each molecule before `Init()`. Set `spherical` to `false` for the historical Cartesian calculation or `true` to force pure shells.

```cpp
#include "Basis.h"
#include "RestrictedHartreeFock.h"
#include <iostream>
#include <stdexcept>

int main() {
    Chemistry::Basis basis;
    basis.Load("HartreeFock/aug-cc-pvdz.1.nw");
    if (!basis.Supports(1, 8))
        throw std::runtime_error("Missing hydrogen or oxygen basis");

    // Water coordinates in bohr, from the Mathematica Journal example.
    Systems::Molecule water;
    water.spherical = basis.spherical;
    const auto h = *basis.FindAtomByZ(1);
    water.atoms = {h, h, *basis.FindAtomByZ(8)};
    water.atoms[0].SetPosition({0.,  1.43233673, -0.96104039});
    water.atoms[1].SetPosition({0., -1.43233673, -0.96104039});
    water.atoms[2].SetPosition({0.,  0.,          0.24026010});
    water.Init();

    HartreeFock::RestrictedHartreeFock hf;
    hf.UseDIIS = true;
    hf.Init(&water);
    hf.CalculateStable();
    if (!hf.converged) throw std::runtime_error("RHF did not converge");
    std::cout << water.CountNumberOfContractedGaussians() << " functions, "
              << hf.GetTotalEnergy() << " hartree\n";
}
```

With the supplied file, water has 41 spherical functions. Setting `water.spherical = false` gives 43 Cartesian functions.

For an isolated atom, replace the water setup with a one-atom molecule. Use `hf.Init(&helium)` and `helium.CountNumberOfContractedGaussians()` in the calculation above.

```cpp
const auto* he = basis.FindAtomByZ(2);
if (!he) throw std::runtime_error("Missing helium basis");
Systems::Molecule helium;
helium.spherical = basis.spherical;
helium.atoms.push_back(*he);
helium.Init();
```

### LATEST ADDITIONS

I added more basis sets, it's not limited to STO-nG. 
While doing that, I found and fixed a bug in the integrals repository that manifested for orbitals having L > 1.
Now it seems to work fine.

Basis sets added:
- Split valence orbitals: 3-21G, 6-21G, 6-31G
- Besides 'split valence', polarization on heavy atoms: 6-31G*
- 'Split valence', polarization on heavy atoms and hydrogen and diffusion functions on heavy atoms: 6-31+G**

Under **Computation > Options > Molecule**, choose the atoms first. Both atom lists include all elements available in the loaded files. **Basis set** shows only sets that cover both selected elements. For example, choose Li and Na to make all four of the augmented sets in the first table available. The preview shows element coverage and the number of functions in the selected angular convention. The tables give **spherical / Cartesian** function counts with **Auto diffuse** off. All eight files below specify spherical functions.

**H even-tempered (19s, 20p)** contains only hydrogen, with 79 functions per atom in either angular convention. It appears on this page when both atoms are H and is also available for hydrogen geometries in **Structure and spectroscopy**. The [isolated hydrogen target](#hydrogen-lyman-series) works with any pair of atoms selected in Options.

Changing an atom keeps the current basis when possible. If a core–valence or doubly augmented set becomes incompatible, the dialog first tries the corresponding aug-cc-pVDZ or aug-cc-pVTZ. Otherwise it prefers STO-6G and then the first compatible set. If none covers the pair, change an atom before applying. **Apply** or **OK** saves the selection for bond scans and new spectrum calculations. **Replot last** keeps the original calculation.

The augmented basis sets come from the [Basis Set Exchange](https://www.basissetexchange.org/). The core–valence sets start at lithium, so they are unavailable for molecules containing hydrogen.

| Basis set | Elements | Li | Na | H₂O |
| --- | --- | ---: | ---: | ---: |
| [aug-cc-pVDZ, version 1](https://www.basissetexchange.org/api/basis/aug-cc-pvdz/format/nwchem/?version=1) | H–Ar, Sc–Kr | 23 / 25 | 27 / 29 | 41 / 43 |
| [aug-cc-pVTZ, version 1](https://www.basissetexchange.org/api/basis/aug-cc-pvtz/format/nwchem/?version=1) | H–Ar, Sc–Kr | 46 / 55 | 50 / 59 | 92 / 105 |
| [aug-cc-pCVDZ, version 0](https://www.basissetexchange.org/api/basis/aug-cc-pcvdz/format/nwchem/?version=0) | Li–Ar | 27 / 29 | 36 / 39 | — |
| [aug-cc-pCVTZ, version 0](https://www.basissetexchange.org/api/basis/aug-cc-pcvtz/format/nwchem/?version=0) | Li–Ar | 59 / 69 | 75 / 89 | — |

The following choices cover H, He and B through Ne.

| Basis set | H or He | B through Ne | H₂O |
| --- | ---: | ---: | ---: |
| [d-aug-cc-pVDZ, version 0](https://www.basissetexchange.org/api/basis/d-aug-cc-pvdz/format/nwchem/?version=0) | 13 / 13 | 32 / 35 | 58 / 61 |
| d-aug-cc-pVDZ + 1 diffuse layer | 17 / 17 | 41 / 45 | 75 / 79 |
| d-aug-cc-pVDZ + 2 diffuse layers | 21 / 21 | 50 / 55 | 92 / 97 |
| [d-aug-cc-pVTZ, version 0](https://www.basissetexchange.org/api/basis/d-aug-cc-pvtz/format/nwchem/?version=0) | 32 / 35 | 62 / 75 | 126 / 145 |

The two extra-layer choices extend d-aug-cc-pVDZ for spatially diffuse excited states. They were generated with the [Basis Set Exchange Python API](https://molssi-bse.github.io/basis_set_exchange/developer_api.html) v0.12 using `get_basis("d-aug-cc-pVDZ", version=0, fmt="nwchem", augment_diffuse=n)` with `n=1` or `2`. Each layer adds one shell per angular momentum already present. The files are included with the application.

**Auto diffuse** in the Molecule page adds one to four layers to the selected file. It defaults to **Off**. Select **d-aug-cc-pVDZ** with **1 layer** or **2 layers** to reproduce the corresponding bundled extension. Selecting an extended file and turning on Auto diffuse adds further layers. The preview shows the added function count per atom and updates the molecular total. For restricted molecular spectra it also estimates the spin-orbital tensor size when it exceeds 1 MiB. Integral caches and other data require additional memory.

For each element and angular momentum, the generator takes the two smallest distinct exponents `a < b`. Both must occur as uncontracted functions. Layer `k` uses `a * (a / b)^k`, with the same seven significant digits as the BSE export. The generator treats S and P in combined SP shells separately and skips ineligible channels. A molecule can have extra functions on just one element. If no shells qualify for the calculation, choose another basis or switch Auto diffuse off.

The setting is saved and applies to new atomic and molecular spectra, bond scans and the isolated atoms used for binding energies. The **H (even-tempered)** target always uses its original 79 functions. **Replot last** reuses the original spectrum. To use the separate three-p-shell preset for `6-311++G**`, turn Auto diffuse off.

**Structure and spectroscopy** uses the current Auto diffuse setting even when it opens on a saved result. If the layer count changed, use **Calculate** to compute the new basis. **Replot** becomes available again when the basis matches the saved calculation. Imported fields keep their original basis. For the CO₂ and H₂O presets, clearing **Use saved fields** alone keeps the preset basis without extra layers. Changing the basis set or angular convention then restores Auto diffuse.

Start with small systems when using d-aug-cc-pVTZ. The integral transformation uses compact storage. The coupled-cluster methods need additional integrals and amplitude arrays that grow rapidly with basis size. A state limit does not reduce those allocations.

For additional orbital bases, choose **NWChem** at the Basis Set Exchange and select the elements you need. `Chemistry::Basis::Load` reads general contractions directly. Each coefficient column in an S through H shell defines a separate contraction over the shared exponents. In an SP shell the two columns describe the S and P functions. Leave **Uncontract General** off.

Choose **Basis file**, **Spherical** or **Cartesian** in the Molecule options or in **Structure and spectroscopy**. New profiles follow the NWChem header. An unspecified header means Cartesian. Existing profiles keep the old Cartesian setting until you change it. Spherical d, f, g and h shells contain 5, 7, 9 and 11 functions, compared with 6, 10, 15 and 21 Cartesian functions. S, P and SP shells retain their full size. The choice applies to the electronic wavefunction, including excited states, correlation, response and derivatives. It leaves nuclear displacement coordinates in Cartesian space.

See the [spectroscopy examples](examples/README.md) for the water, CO₂, hydrogen fluoride and atomic hydrogen comparisons.

**Water example.** Choose **Computation → Structure and spectroscopy → H2O preset**. In **IR options**, check that **Use saved fields** is selected before pressing **Calculate** to reproduce the bending band without repeating the electronic calculations. The [water example](examples/h2o/README.md) combines spherical MP2/aug-cc-pVTZ with a CCSD(T)−MP2/aug-cc-pVDZ correction. VCI uses the sixth-degree potential and cubic dipole surface. Use **Replot** to change the gas-cell settings or inspect the stretching bands.

**CO₂ example.** Use **Computation → Structure and spectroscopy → CO2 preset → Calculate** for [spherical MP2/aug-cc-pVTZ with a CCSD(T)−MP2/aug-cc-pVDZ correction](examples/co2/spherical.md). **IR options** selects gas conditions, instrument response, isotope mixture, correction and saved fields. Enable **J-dependent widths** and optionally **Line mixing** to reproduce the [CO₂ collision comparison](examples/co2/collisions.md). **Replot** reuses the calculated field. **Jobs** defaults to **Auto** for independent work. The [progress and infrared guide](VIBRATIONS.md#progress-and-parallel-calculations) covers the time display, worker limits and broadening controls.

**Numerical API.** Set `molecule.spherical = basis.spherical` after reading a geometry to follow the file, or set the boolean explicitly before solver initialization. Library-created molecules default to Cartesian for compatibility. `CountNumberOfContractedGaussians()` counts working AOs. Shell components, their IDs and `CartesianCount()` refer to the Cartesian recurrence basis. `CartesianTransform()` returns the rectangular matrix T with working functions χ = χ_cart T. It is the identity for Cartesian calculations. Matrix elements in the working basis use Tᵀ A T. The real harmonics use m from −L to +L for L ≥ 2, negative m for sine, positive m for cosine. For d the order is xy, yz, z², xz, x²−y², with z² denoting the traceless polynomial. Reinitialize solvers and regenerate any orbital coefficients after a basis change.

Choose all-electron data without effective core potentials. To add a set, place its `.nw` file in `HartreeFock/` and append an entry to `HartreeFock/BasisSets.h`. Keep the existing order to preserve saved selections. The Visual Studio build copies the basis data next to the executable.

### Tutorials from Crawford Group

Most of those are already implemented:

https://github.com/CrawfordGroup/ProgrammingProjects

Projects for MP2, DIIS, CCSD(T), CIS and TDHF/RPA are implemented.
DIIS, MP2, CIS and TDHF are implemented for both the restricted and unrestricted methods.
The absorption spectrum supports CIS, TDHF, CIS(D), EOM-CCSD, EOM-CCSD(T)(a)*, ΔSCF, spin-projected NOCI, FCI, CASCI and CASSCF for both references.

Projects 1 and 2 are not implemented here, maybe I'll add a python workbook for those in the python repository, 3 was already implemented obviously before finding this.
Project 7 is also not implemented, also 9 and 13.

