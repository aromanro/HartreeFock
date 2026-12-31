# Molecular pressure broadening and line mixing

Use **Computation → Structure and spectroscopy → IR options**. Enable **Measure a gas spectrum** and **Calculate molecular widths**. The [dialog walkthrough](VIBRATIONS.md#molecular-collisions) covers pure gas and two-component mixtures. The dedicated [H₂O](examples/h2o/collisions.md) and [CO₂](examples/co2/collisions.md) calculations remain available separately and retain their original numerical models.

The general calculation uses each molecule's geometry, basis, isotope masses and electronic response. It has no table of measured linewidths or molecule-specific collision parameters. No experimental frequency shifts, line strengths or spectra enter the calculation. The results are **approximate predictions**. Checks against limiting cases test the implementation and do not establish experimental accuracy.

## Comparisons with measured spectra

The [coupled CO₂](examples/co2/coupled.md) and [coupled H₂O](examples/h2o/coupled-top.md) studies change the optical calculation with collision settings held fixed. The [coupled rotor](VIBRATIONS.md#coupled-rotation-and-vibration) supplies new line positions, strengths and relative signs. The collision model still uses parent rotational states to calculate rates. For the earlier controls below, keep **Couple rotation and vibration** in **Anharmonic...** clear.

The [CO₂](examples/co2/correlated.md) and [water](examples/h2o/correlated.md) comparisons hold the optical lines fixed and recompute both permanent moments. They include the specialized model and three general calculations with RHF, relaxed MP2 and MP2 plus a CCSD(T) correction. All use the same saturation and detector treatment within each experiment. No measured shifts, widths, strength scales or line lists enter the predictions.

To reproduce those water controls, clear **Coupled H2O rotation** in **IR options**. The [optical comparison](examples/h2o/coupled.md) tests that setting separately at fixed collision parameters.

The CO₂ combination area is 83.62 cm⁻¹ measured, 87.70 with RHF moments, 83.75 with MP2 and 84.38 with the correction. The change in the bend in nitrogen is much smaller. For water, the earlier near-perfect area with RHF moments resulted from cancellation. Corrected moments move the area farther from experiment, with very little change in the pointwise error. The original [CO₂](examples/co2/generalized.md) and [water](examples/h2o/generalized.md) comparisons include separate sensitivity checks.

## Example with hydrogen fluoride

Use restricted HF, spherical aug-cc-pVDZ, no additional diffuse layers, ordinary harmonic IR and 296 K. For the absorber start with H and F 0.92 Å apart. For H₂ we separately optimized a starting separation of 0.74 Å at the same level. The calculated bond lengths were 0.90018334 Å and 0.74813394 Å respectively. To reproduce the mixture, enter the following as the buffer geometry and set the absorber fraction to 0.2.

~~~text
2
Hydrogen at its calculated RHF minimum
H 0 0 0
H 0 0 0.74813394
~~~

Select **RHF** under **Moments** to reproduce this original example, then select **State-dependent widths**. The report lists the strongest rotational components with their Lorentz half-widths before mixing. R(0) denotes J = 0 → 1 and R(3) denotes J = 3 → 4. All widths below are in cm⁻¹ per atmosphere of **total** pressure. The capture contribution is included in each line width.

| Gas | H₂ even/odd weights | Capture | R(0) | R(3) |
| --- | --- | ---: | ---: | ---: |
| Pure HF | — | 0.08085 | 0.68627 | 0.61465 |
| 20% HF in H₂ | 1, 1 | 0.08970 | 0.21974 | 0.19917 |
| 20% HF in H₂ | 1, 3 | 0.08970 | 0.22151 | 0.19891 |

The calculated dispersion coefficients were 14.06916 for HF–HF and 12.02338 for HF–H₂ in hartree bohr⁶. The calculated H₂ quadrupole allows rotational transfer even though its permanent dipole vanishes. Replacing most of the polar perturbers with H₂ reduces the transfer contribution substantially. The width of a measured feature also depends on Doppler broadening, overlap, optical depth, mixing and the instrument.

Nuclear statistical weights are inputs independent of the electronic calculation. The two mixture rows show how changing only those weights affects the result. For a meaningful calculation specify the weights appropriate to the isotopes and exchange symmetry. The code does not infer a nuclear spin or a nonequilibrium spin-isomer abundance from the electronic wave function.

## Electronic calculation

[CalculateCollisionParameters](HartreeFock/CollisionParameters.cpp) works with neutral, field-free, restricted closed shells. The absorber geometry is the optimized minimum or, for radial DVR, the lowest-energy interior sample of the electronic scan. The buffer gas is a fixed XYZ geometry in angstrom. The app copies the selected basis, spherical or Cartesian choice and Auto diffuse settings to that species. A closed-shell atom can serve as the partner if the basis describes its dipole response.

### Permanent moments

The app's **Auto** setting uses relaxed MP2 and adds a CCSD(T) correction when the optical grid has one. Choose a method explicitly to compare electronic approximations or to request the correction independently of the optical calculation. Both species use the same choice. With saved fields the program still computes the collision response. CO₂ uses the original MP2 grid center, water the minimum of the assembled optical field. The rotational constants for the collision calculation refer to the equilibrium structure of the final field.

The charge dipole and traceless tensor $\Theta_{ij}=\sum_a q_a(3r_{ai}r_{aj}-r_a^2\delta_{ij})/2$ are evaluated about the isotope center of mass. Dipoles use $ea_0$ and quadrupoles $ea_0^2$. The scalar quadrupole magnitude is $\sqrt{2\Theta:\Theta/3}$. An isotope-only replot translates this tensor to the new origin.

- **RHF** contracts the spin-summed density with the one-electron moment matrices and adds the nuclear terms.
- **MP2** uses the [relaxed density](HartreeFock/MP2Dipole.cpp) from the analytical dipole calculation. One adjoint orbital-response solve supplies the density correction for all components. Cartesian Gaussian recurrences supply the six second-moment matrices. Spherical calculations transform each operator into the working basis.
- **MP2 + [CCSD(T) − MP2]** adds the derivative of the correlation energy difference in the chosen correction basis, at the same geometry, origin and angular convention. At each signed field both methods use the same newly converged RHF orbitals. The nuclear and reference terms cancel. The central steps are 0.0002 atomic units for dipoles and 0.00001 for quadrupoles. Reflection symmetry removes forbidden components. The trace fixes the last diagonal, and for a molecule on a coordinate axis only the axial quadrupole is needed. A fully asymmetric geometry requires up to 16 signed calculations. Independent jobs use the configured job and memory limits.

The correction is a basis-set approximation. The program checks both species for basis coverage, available virtual orbitals and workspace before running. A missing basis or failed solve gives an error. The code does not substitute a lower electronic method.

Direct numerical clients can pass a **CollisionMomentOptions** argument to [CalculateCollisionParameters](HartreeFock/CollisionParameters.h). The low-level default remains RHF for reproducibility. The property job resolves Auto before calling this routine. A composite result includes the underlying MP2 moments for comparison.

### Polarizability and dispersion

- Isotropic polarizability at imaginary frequency is $\alpha(iu)=\sum_n f_n/(\omega_n^2+u^2)$ in atomic units. The full singlet TDHF spectrum supplies excitation energies and oscillator strengths. The response method remains RHF/TDHF even when the chosen vibrational surface uses a correlated method.
- Integrating the product of the two responses analytically gives the dispersion coefficient

$$
C_{6,\mathrm{disp}}^{AB}
=\frac{3}{2}\sum_{n,m}
\frac{f_n^A f_m^B}{\omega_n^A\omega_m^B(\omega_n^A+\omega_m^B)}.
$$

The solve needs dipole-active virtual orbitals and a stable singlet response. It does not check stability to unrestricted spin breaking. Convergence of the energy alone gives little information about convergence of the polarizability. For example, minimal STO-3G in the smoke test gives HF–HF dispersion near 0.84, far below the augmented calculation. Large systems are limited by the dense TDHF solve and the memory guard.

## From molecular properties to a width

[MolecularCollisions](HartreeFock/MolecularCollisions.cpp) uses the dispersion, isotropic induction and dipole orientation free energy in the effective attractive potential $-C_6/R^6$.

$$
C_6=C_{6,\mathrm{disp}}+\alpha_B(0)|\mu_A|^2+\alpha_A(0)|\mu_B|^2
       +\frac{|\mu_A|^2|\mu_B|^2}{3k_BT}.
$$

With reduced mass $m_r$, the thermal speed is $v_0=\sqrt{2k_BT/m_r}$ and the classical critical area parameter is $b_0^2=3[C_6/(4k_BT)]^{1/3}$. A captured trajectory is assumed to destroy the optical phase. Maxwell averaging gives a capture rate coefficient $\pi b_0^2v_0\Gamma(5/3)/\Gamma(3/2)$. Multiplication by the number density and conversion of angular frequency to inverse centimeters gives the common HWHM. This approximation neglects detailed short-range interactions.

### State-dependent transfer

For glancing collisions the model includes dipole–dipole, dipole–quadrupole, quadrupole–dipole and quadrupole–quadrupole interactions. [MultipoleLadder](HartreeFock/Vibrations.cpp) projects the actual tensors into the same principal-axis rotor states as the optical transitions. It uses rank-one and rank-two angular momentum matrix elements. The bath average includes magnetic degeneracies, Boltzmann populations and the selected spin weights. Opposite signed energy gaps can exchange energy resonantly.

For ranks $a,b$ and $L=a+b$, use a straight trajectory with speed $v$ and impact parameter $s$. Define $x=|\Delta E_A+\Delta E_B|s/v$ in atomic units. The squared Fourier factor, excluding the two molecular matrix elements, is

$$
\frac{g_{ab}}{v^2 s^{2L}}
\sum_{m=-L}^{L} \frac{4x^{2L} K_{|m|}(x)^2}{(L-m)!(L+m)!}.
$$

The orientation averages $g_{11},g_{12},g_{21},g_{22}$ are $2/3,1,1,14/5$. All channels of a pair share the probability $1-\exp(-\sum P)$, distributed in proportion to their Born powers. This prevents counting several independent unit probabilities for the same trajectory. The excess direction of each jump is reduced to enforce detailed balance. An absorber level's loss is the sum of rates to other levels. A line adds half the loss from each end to the capture term. With neither permanent rank active on one species, the pair contributes capture only.

[Encounter integration](HartreeFock/CollisionImpact.h) uses Gauss–Legendre panels in log encounter time and log squared speed outside the capture radius. Two guard shells supply reverse transitions. The bath sum truncates at $J=\lceil\sqrt{32 k_BT/C}\rceil$ with the smallest positive rotational constant $C$ in matching units. Dense spectra conserve total weight and first moment when grouped on a fine scaled-frequency mesh. Large tops also use FFT convolution with a full kernel margin and direct tail sums. Independent level calculations run in parallel.

### Line mixing and measurement

Nearly coincident rotor levels need stable labels because the two members can have very different transfer rates. The optical and collision calculations use the same four Wang symmetry sectors, resolving both K parity and reflection between +K and −K. Within each J the label is J + Kₐ − K꜀ even when roundoff obscures the energy ordering. For symmetric tops the transverse axes follow the nuclei. The [coupled solver](HartreeFock/CoupledRotation.cpp) resolves numerical degeneracies against the same molecular frame before assigning collision parents.

The off-diagonal rate couples two lines of the same band and P, Q or R branch when a common multipole rank connects both lower states and both upper states. For each channel it uses the fourth root of the product of forward and backward rates on the two legs, the signed angular recoupling and the phase of the closed product of the four matrix elements. [Chain selection](HartreeFock/CollisionChains.h) keeps at most one incoming and one outgoing near-resonant link. All computed losses still contribute to the diagonal. [InfraredPoles](HartreeFock/InfraredPoles.cpp) checks positivity and integrated intensity when solving these blocks.

For nonlinear rotors a component carrying at most 10⁻¹⁴ of its band's input strength retains its absorption and width but cannot compete for a mixing link. Otherwise the phase of a numerical zero could displace an allowed connection. For connected lines the pole calculation uses a pivoted solve for the expansion of the dipole in the eigenvectors. This retains weak transfers even when two poles coincide to numerical precision.

For absorber mole fraction $x_A$, both widths and transfer coefficients are weighted by $x_A$ and $1-x_A$ and multiplied by total pressure in atmospheres. The absorber column uses its partial pressure only. [SampleInfrared](HartreeFock/InfraredMeasurement.cpp) includes Doppler broadening and evaluates Beer–Lambert transmission before applying the selected instrument response.

## Scope and limits

- State widths support 100–1000 K. The optical-state limits are J = 2048 for linear molecules and 97 for tops, including upper states. The thermal bath must fit within 2048 or 99 respectively. A relaxation block is limited to 1024 lines. Large or heavy rotors can exceed these bounds. Common capture is available without a resolved rotor.
- For ordinary all-mode VCI the equilibrium rotor splits each band using its signed transition dipole. The [Herman–Wallis option](VIBRATIONS.md#rotation-dependent-transition-dipoles) adds first-order centrifugal mixing to the optical amplitudes. Positions still neglect vibration-dependent rotational constants and Coriolis effects. Linear bands use a lower $|l|=0$ and upper $|l|=0$ or 1. Hot bands with excited bending angular momentum or altered vibrational exchange symmetry are approximate. Radial optical positions come from the chosen radial model. The collision rotor stays rigid.
- Equal spin weights are the default. Unequal weights are supported for linear J parity and an identified C₂ exchange pair. General permutation symmetry and spin-isomer kinetics are outside this model.
- The model omits higher multipoles, anisotropic dispersion, vibration-specific interaction surfaces, short-range scattering, pressure shifts, speed-dependent line profiles and interbranch mixing. A tetrahedral absorber with zero dipole and quadrupole can still have physical rotational relaxation through omitted interactions. The report calls out the capture-only limit.
- Replot uses cached electronic data. Changing temperature, pressure, composition, spin weights or mixing can recompute rotational and collision rates. Changing the method, either basis, the partner geometry or enabling a new response requires **Calculate**.

## Checks

The correlated tests rotate and translate a water molecule, then compare the MP2 and composite moments with independent finite differences of **total** energies. Both bases are identical in this test, so the composite derivative must recover the full CCSD(T) result. The mixed xy operator is evaluated independently with overlap integrals. The tests also cover cancellation, unavailable bases, unchanged TDHF dispersion and symmetry reduction. The example runs compare the MP2 CO₂ and N₂ quadrupoles with prior finite-field results and the composite H₂O dipole with the saved dipole field.

The [electronic tests](HartreeFock/CollisionParameterTests.cpp) compare to an independent response calculation and test rotation, translation, isotope changes and a spherical atomic basis. The [rotor tests](HartreeFock/MultipoleRotorTests.cpp) check normalization, phases, angular recoupling and symmetry. The [collision tests](HartreeFock/MolecularCollisionTests.cpp) compare the dipole-only water limit and the common quadrupole-only CO₂ ladder, test dense and direct bath sums, and check detailed balance, mixture scaling, forbidden channels, area conservation and cancellation. They also rotate synthetic H₂CO and NH₃ systems and compare individual losses and gas transmission, including coupled NH₃. The [measurement tests](HartreeFock/InfraredMeasurementTests.cpp) compare nearly coincident poles with a direct calculation of the relaxation response. The [Windows test](tests/molecular_ir_smoke.py) exercises harmonic, VCI and radial IR. See [building and testing](BUILDING.md).
