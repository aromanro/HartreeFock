# Relativistic corrections

[Relativity.h](HartreeFock/Relativity.h) exposes two independent, fixed-geometry calculations. Both use a converged all-electron reference and leave the real SCF Hamiltonian unchanged. Use bohr, hartree and atomic-unit dipoles. Keep the initialized molecule and solver alive throughout. A CI result must belong to that same reference.

## Spin–orbit coupling

For Na with the bundled STO-3G basis, use a converged UHF reference with six alpha and five beta electrons. This example assumes the five lowest spatial orbitals are core and the next four span 3s and all three 3p components. Verify orbital character when changing the basis.

```cpp
using namespace HartreeFock;
CISettings cas;
cas.inactive = {0, 1, 2, 3, 4};
cas.active = {5, 6, 7, 8};
auto result = CalculateSpinOrbit(uhf, PostHFMethod::CASCI, cas, 4);
double intervalCm = (result.excitationEnergy(4) - result.excitationEnergy(2))
                    * Spectral::wavenumberPerHartree;
```

- The parent count includes the ground state. Zero requests all states. This adapter uses all spins at the minimum absolute spin projection, retaining dark states and extending the requested window across degeneracies. FCI, CASCI and common-orbital CASSCF are supported. Select CASSCF weights for the resulting energy order. The overload accepting a raw `CIResult` uses exactly the supplied roots, so include complete orbital multiplets.
- `CalculateCISSpinOrbit(rhf, options)` includes the RHF reference and all projections of each selected singlet and triplet. Set `cisRootsPerSpin` to limit the two series separately. Zero retains both full series. The reference must have positive CIS gaps.
  - `options.cisAlgorithm` selects Automatic, Dense or Davidson–Liu for the spin-free parents. Automatic checks the [singlet and triplet thresholds](HartreeFock/ElectronicSolverPolicy.h) separately, counting a guard root. Each spin window grows independently until the last cluster is complete. Solver selection and memory estimates are updated on every expansion. A full window uses dense diagonalization.
  - Inspect `singletAlgorithm` and `tripletAlgorithm` on the result. The final spin–orbit interaction matrix is still diagonalized in full within the retained manifold. Check convergence by increasing the state count.
  - For a stability check, `tripletRoots` on an initialized restricted CIS object retains signed eigenvalues. Spin–orbit calculations reject unstable parents.
  - The parent cutoff includes consecutive gaps up to `clusterHartree` with a numerical allowance for roundoff. Even a zero cutoff keeps numerically degenerate partners together. The workspace estimate accounts for the shared spatial integral block and is checked again when either spin window grows.
  - In **Structure and spectroscopy**, changing the CIS solver, parent count, effective charges or their source requires a new calculation. Use **Replot** to change populations or temperature. If the first plot fails because the population list has the wrong length, correct the list and replot the saved states.
- `CalculateSpinOrbitIntegrals` evaluates three real antisymmetric matrices K with a positive unit Coulomb potential. For example, Kz uses the xy and yx bra–ket gradient integrals with opposite signs. The one-electron Breit–Pauli operator is −i α² K·σ / 4. Set `SpinOrbitOptions::charge` to `SpinOrbitCharge::Effective`, supply `effectiveZ` for every element and specify `source` to model screening. The default uses bare nuclear charges. Both leave the actual nuclear charges intact. [Operator conventions](https://www.faccts.de/docs/orca/6.1/manual/contents/spectroscopyproperties/spinorbit.html)
- `InteractSpinStates` diagonalizes a complete orthonormal manifold. Use either integer or half-integer spins throughout a calculation. The electric dipole must conserve spin and its projection in the spin-free basis. The result retains the parent operators, complex mixing coefficients, parent weights, transformed dipoles and all resolved positive-gap lines. Each strength sums the three absolute squares.
- `excitationEnergy(i)` returns a ground-relative energy in hartree. The eigensolver computes these gaps before restoring the common electronic energy. A synthetic result containing only `totalHartree` uses differences of those totals.
- Consecutive sublevels separated by at most `degeneracyHartree` form one unresolved group. The raw levels remain available. Transitions within a group are omitted and the default population divides unity equally among the ground sublevels. Set `populations` per mixed sublevel or call `setBoltzmannPopulations(kelvin)` to use each group's lowest energy for its sublevels. Use `getAbsorptionWeight`, `getPhotonRate` or `getEmittedPowerHartreePerSecond` without any extra multiplicity factor.
- `SpinOrbitOptions::workspaceBytes` limits the estimated SOC workspace. The parent CI solve has its own `CISettings::workspaceMiB` limit, which also caps the subsequent SOC step. Both default to the finite CI workspace limit. The calculation checks the minimum manifold before solving and checks again after finding the multiplicities and extending the window.

The model omits two-electron spin–orbit terms and mean-field screening. It does not accept corrected CAS energies, unrestricted CIS, TDHF, EOM or nonorthogonal parent sets. The bare-charge STO-3G calculation gives **447.294 cm⁻¹** for Na, whereas the [NIST Na I levels](https://physics.nist.gov/PhysRefData/Handbook/Tables/sodiumtable5.htm) give **17.196 cm⁻¹**. This large discrepancy limits the model's predictive use. Check basis, screening and state-window convergence separately.

## Relaxed phosphorescence

The [property API](HartreeFock/PropertyJob.h) offers `PropertyTask::Phosphorescence` and `PropertyTask::VibronicPhosphorescence`. Both require uncorrected molecular CASCI or FCI with equal alpha and beta electron counts. The property job uses numerical derivatives and starts displaced SCF calculations from the retained reference. The geometry returned by **Use final XYZ** is the emitting triplet minimum.

1. Optimize the lowest spin-pure triplet in the Mₛ = 0 sector. Verify positive internal frequencies. Resolve the lowest singlet at this geometry.
2. Rebuild the all-spin parents in the triplet orbital frame and active space. Match S₀ and T₁ by spin, energy and absolute determinant overlap. The overlap threshold is 1 − 10⁻⁶ at this common geometry. The parent count includes S₀. Zero requests all. The solver completes energy clusters at the boundary and rejects a missing or ambiguous match. Increase the window to include bright states and check how the rate changes.
3. Apply the one-electron spin–orbit interaction at the triplet geometry. Require an isolated, predominantly S₀ ground level and exactly three predominantly T₁ levels. The assignment uses average parent weight over each unresolved group, with a majority threshold and an ambiguity check near 50%.
4. Leave populations blank to share one excited molecule equally over these three levels. Alternatively enter one nonnegative weight per mixed level in report order. The code normalizes the entire vector and averages within unresolved groups. Only the T₁ → S₀ channel contributes. A ground-only population gives zero. Fixed-geometry **Spin-orbit interaction** retains its own population defaults.

**Vertical emission** uses each mixed gap and the corresponding Einstein A at the triplet minimum. The [BH₂⁺ walkthrough](README.md#molecular-structure-ir-and-relativistic-corrections) yields about 0.139476 photons/s with eight parents and bare charges, and zero when both elements have zero effective charge. This is a calculation within the stated model. The number changes with the parent window.

**Vibronic emission** also optimizes the spin-free S₀ surface and computes its Hessian. The minima must have the same number of resolved internal modes. For each mixed emitter i, the 0–0 origin in hartree is

```text
E(T1, R_T) − E(S0, R_S) + ZPE(T1) − ZPE(S0)
    + [mixed gap(i → 0, R_T) − spin-free gap(T1 → S0, R_T)]
```

The mixed transition dipole stays fixed at R_T. Starting in v′ = 0, subtract each lower vibrational excitation energy and retain positive photon energies. The photon rate uses the mixed dipole strength, Duschinsky overlap probability, emitter population and the cube of that line's energy. Power includes one extra energy factor. The vertical Einstein A is reported separately. Both calculations neglect spin–orbit forces and geometry dependence of the mixing.

Use `PresentProperties` to change `populations`, `observable`, `massesU` or the total `maxQuanta` on a saved result. For direct access, [PhosphorescenceLines](HartreeFock/Phosphorescence.h) returns the normalized populations, individual lines, total and retained probability before the energy check. See [the band convergence guide](VIBRATIONS.md#paired-bands-and-convergence).

**SiH₂ check.** Select **Vibronic phosphorescence (S0 / T1)**, STO-3G, RHF, eight alpha and eight beta electrons, CASCI with inactive orbitals `1,2,3,4,5,6` and active orbitals `7,8,9,10,11` in the dialog. Use eight parents, a 0.005 bohr step, no half-step extrapolation, bare charges, default masses and blank populations. Enter the geometry in bohr.

```text
3
SiH2
Si 0 0 0
H 0 2.45 -1.42
H 0 -2.45 -1.42
```

The [regression](HartreeFock/PhosphorescenceTests.cpp) finds three positive modes at each minimum and a spin-free 0–0 energy of about 0.04538555 hartree. Increasing the total cutoff from 6 to 12 raises the retained probability from 89.66% to 99.92%. At both 12 and 24 quanta the rate is about 19.1669 photons/s.

## Scalar shifts

`CalculateScalarCorrection(hf)` uses the RHF or UHF density. `CalculateScalarCorrection(hf, ci, root)` uses the zero-based CI root and includes inactive pairs. The result gives `parentHartree`, `massVelocity`, `darwin`, `correction()` and `totalHartree()`. Supply every same-spin partner connected by consecutive gaps of at most 10⁻⁸ hartree. The scalar operator is diagonalized in this group and root selects the energy-ordered branch. Inactive pairs add a common shift after diagonalization.

These are first-order one-electron terms. Mass–velocity uses −α²/8 times the overlap of the two AO Laplacians. Darwin uses the contact density at each nucleus times πα² Z/2. Neither term relaxes the orbitals, includes two-electron scalar corrections or adds spin–orbit splitting. Tight core functions can strongly affect both terms.

## Regression checks

Run `ctest --test-dir obj/build-ci -C Release -R "hartreefock_(soc|response|emission|phosphorescence)" --output-on-failure`. The relativity fixtures use PySCF 2.15.1 and Cartesian functions. Run [relativity_reference.py](tests/relativity_reference.py) with PySCF and NumPy to regenerate them. The shared helpers in [derivative_reference.py](tests/derivative_reference.py) also support a separate H–F energy check in both angular conventions. The C++ tests use saved numbers and run independently of Python.

| Independent check | Reference or measured maximum absolute difference |
| --- | --- |
| Normalized p shell, unit exponent and unit charge | Kz(px,py) = +2.127692162141 |
| Na STO-3G CAS(1,4) using UHF alpha orbitals | PySCF bare-charge interval 447.293997989 cm⁻¹ |
| LiH STO-3G RHF at 3 bohr | Mass–velocity −0.002442780000 and Darwin +0.002062057859 hartree |
| H₂ STO-3G RHF at 1.4 bohr | Radial gradient +0.028454058434 and curvature +0.481995088708 in atomic units |
| Distorted H₂O RHF and H₂O⁺ UHF | Gradient differences below 1.3 × 10⁻¹⁰ and Hessian differences below 2.2 × 10⁻¹⁰ in atomic units |
| LiH and distorted H₂O first singlet CIS | Total gradient differences below 5.2 × 10⁻¹⁰ hartree/bohr against RHF/TDA |
