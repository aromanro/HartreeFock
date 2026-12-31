# Molecular geometry and derivatives

The [surface API](HartreeFock/EnergySurface.h) operates on arbitrary atom lists at zero external field. Link `HartreeFock::Numerics` with the [same Eigen settings](LIBRARY_ABI.md) as the library. All coordinates and displacement steps are in bohr. Energies are in hartree and dipoles in elementary charge times bohr. Cartesian arrays use atom order with x, y and z adjacent. The force is the negative energy gradient.

The molecular SCF screen tests real, spin-conserving orbital rotations with up to 20 Lanczos vectors. UHF diatomics can use up to 40 when the lowest curvature is uncertain. RHF stays restricted. Choose UHF to test for spin symmetry breaking. A passed screen does not exclude other minima. CASSCF also optimizes locally and can reach different stationary points from different starting orbitals. Check the active orbital characters as well as the final energy and orbital gradient.

For an open shell with a degenerate orbital orientation, the analytical response must satisfy the original equations. The dipole derivative must also be independent of that orientation. If it is ambiguous, as can happen for CH, try numerical derivatives and check step and orientation dependence. See the [vibration guide](VIBRATIONS.md).

## Compare derivatives and find a minimum

Run this example from the repository root. `ReadXYZ` reads one geometry with an explicit length unit. Use `GeometryUnit::Angstrom` for standard XYZ files. The last two arguments specify the alpha and beta electron counts. Omitting both uses the molecule's default populations.

```cpp
#include "EnergySurface.h"
#include "Vibrations.h"
#include <iostream>
#include <sstream>

int main()
{
    using namespace HartreeFock;
    Chemistry::Basis basis;
    basis.Load("HartreeFock/sto3g.txt");
    std::istringstream input("2\nH2\nH 0 0 0\nH 0 0 1.4\n");
    SurfaceSpec s;
    s.molecule = ReadXYZ(input, basis, GeometryUnit::Bohr, 1, 1);

    DerivativeRequest check;
    check.gradient = check.hessian = check.dipoleJacobian = DerivativeMethod::Compare;
    check.extrapolate = true;
    auto d = Differentiate(s, CoordinatesBohr(s.molecule), check);
    std::cout << d.center.totalHartree << " " << d.gradient[5] << "\n";
    std::cout << d.gradientComparison->maximum << " " << d.hessianComparison->rms << "\n";

    OptimizationOptions options;
    options.gradient = DerivativeMethod::Analytical;
    auto fit = OptimizeGeometry(s, options);
    if (!fit.converged) {
        std::cerr << fit.diagnostic << "\n";
        return 1;
    }

    DerivativeRequest response;
    response.hessian = response.dipoleJacobian = DerivativeMethod::Analytical;
    auto equilibrium = Differentiate(s, fit.point, response);
    auto mol = MoleculeAt(s, fit.point);
    auto modes = AnalyzeVibrations(mol, equilibrium.hessian, equilibrium.dipoleJacobian);
    std::cout << modes.frequenciesCm.transpose() << "\n";
}
```

For H₂/STO-3G at 1.4 bohr, expect about −1.116714325 hartree and a second-atom z gradient of +0.028454058 hartree/bohr. The optimized distance is about 1.34591936 bohr. With protium masses the single stretch is near 5481 cm⁻¹ and has zero electric dipole intensity. These are finite-basis checks.

The optimizer uses projected Cartesian BFGS with bounded steps and backtracking. By default the maximum internal gradient must fall below 10⁻⁵ hartree/bohr. After any motion, the last accepted displacement must also be at most 10⁻⁵ bohr per atom or the absolute energy change at most 10⁻¹⁰ hartree. `fit.history` records accepted steps. A failed line search leaves `fit.point` at the last accepted geometry. Reject a minimum assignment when `modes.imaginary` is nonzero and investigate marginal modes. A stationary point can be a saddle.

For **preconditioned BFGS**, supply a small basis before calling `OptimizeGeometry`. The library borrows it for the call. A null pointer (the library default) keeps ordinary BFGS. The desktop dialog supplies STO-3G when **Precondition BFGS** is checked. An asynchronous `PropertyJob` owns its copy via `job.preconditionerBasis = auxiliary;`.

```cpp
Chemistry::Basis auxiliary;
auxiliary.Load("HartreeFock/sto3g.txt");
options.preconditionerBasis = &auxiliary;
auto preconditioned = OptimizeGeometry(s, options);
```

For a restricted ground state that needs a step, the [optimizer](HartreeFock/GeometryOptimizer.cpp) computes an independent analytical RHF Hessian at the input geometry with the same nuclear positions, electron counts and angular convention. It projects out translation and rotation, floors curvatures at 0.05 hartree/bohr² before inversion and projects again. This bounds the initial step along soft or unstable directions. The floor applies only to the initial inverse Hessian. BFGS updates, line searches and convergence checks use the requested surface. The final Hessian and frequencies are computed independently.

`fit.preconditioned` indicates that the optimizer used the extra Hessian. `fit.evaluations` counts only target-surface evaluations. If the reference is ineligible, the basis lacks an element or the auxiliary calculation fails, `fit.preconditionerDiagnostic` explains why optimization continued with ordinary BFGS. An already stationary input skips the extra calculation.

On an open-shell HF surface, a fresh SCF guess can jump to a different electronic state. If the line search rejects the first trial, it can retry the same geometry from the last accepted occupied orbitals before shortening the step. Subsequent trials in that line search use the same starting orbitals. The trial budget, overlap requirement and energy checks still apply.

## Choose a derivative method

Set each requested quantity independently. The default computes only an analytical gradient.

| Method | Calculation |
| --- | --- |
| `None` | Omit this quantity |
| `Numerical` | Central differences of total energies or signed permanent dipoles |
| `Analytical` | Analytical integrals and orbital response where required |
| `GradientDifference` | Semi-analytical Hessian from central differences of analytical gradients |
| `Compare` | Return the analytical value and a report against independent numerical differences |

With `d = 3N`, a numerical Hessian takes `1 + 2d²` energies including the center. A gradient or dipole Jacobian uses `2d` displaced points. The gradient-difference Hessian takes `2d` displaced gradients. Axial points are shared. `extrapolate` uses steps h and h/2 and combines the results as (4 fine − coarse)/3. Start with h = 0.005 bohr. Check a third step for convergence before relying on extrapolation. SCF errors can dominate at small h.

The comparison reports store analytical and numerical tensors, signed differences, RMS and maximum absolute error, and zero-based row and column of the maximum. With extrapolation they also include both raw numerical estimates. Inspect `evaluations`, `maxResidual` and `hessianAsymmetry`. The latter measures the largest entry of H − Hᵀ before symmetrization. A failed displacement throws with the affected atom, axis and offset.

With **Half step** (`extrapolate = true`), each numerical derivative also reports the maximum absolute and RMS entries of D(h/2) − D(h). Read `gradientSensitivity`, `hessianSensitivity` and `dipoleSensitivity` in the derivative result. These optional values use the raw Cartesian tensors before extrapolation and symmetrization. They are available for numerical-only methods, including MP2, and for Hessians obtained by differencing analytical gradients. They measure step dependence. Check a third step to distinguish truncation from electronic noise.

## Choose a surface

For analytical HF gradients, `d.gradientParts` holds the signed core, electron-repulsion, Pulay and nuclear terms. Their sum gives the gradient. `d.minimumStateOverlap` measures the worst overlap across the evaluated geometries. The [HF response API](HartreeFock/HFDerivatives.h) also exposes the restricted singlet response matrix for direct comparison with A+B.

| `SurfaceSpec` setting | Supported derivatives and properties |
| --- | --- |
| No `method` | RHF by default. Set `restricted = false` for UHF. Both support analytical gradients, Hessians and permanent dipole Jacobians. |
| `MP2`, `CCSD`, `CCSD_T` | Numerical Cartesian derivatives of the correlated ground-state total. Choose a correlated permanent dipole or opt into the HF approximation. |
| `FCI`, `CASCI`, `CASSCF` | Numerical derivatives of the selected root, including supported CAS perturbative corrections. Uncorrected states have CI permanent dipoles. Corrected surfaces require explicit opt-in for parent dipoles. |
| `CIS` | Tracked RHF singlet total and transition dipole. Analytical and numerical gradients, numerical and gradient-difference Hessians. No permanent dipole Jacobian. |
| `scalarCorrection = true` | Numerical derivatives of HF or uncorrected CI totals with first-order mass–velocity and Darwin terms. Reference dipoles require opt-in. |

### Correlated permanent dipoles

For MP2 and coupled cluster, `SurfaceSpec::dipoleMethod` defaults to `DipoleMethod::Default`. The dipole is unavailable unless `allowReferenceDipole` is set, in which case the reported source is `ReferenceHF`. Explicit correlated methods take precedence and never fall back to HF. Both RHF and UHF references are supported. This example assumes that `s.molecule` has already been initialized.

```cpp
s.method = PostHFMethod::MP2;
s.dipoleMethod = DipoleMethod::RelaxedMP2;
DerivativeRequest r;
r.gradient = r.hessian = r.dipoleJacobian = DerivativeMethod::Numerical;
const auto data = Differentiate(s, CoordinatesBohr(s.molecule), r);
```

`RelaxedMP2` forms the MP2 density correction and solves the adjoint coupled-perturbed HF equations for orbital relaxation. [AnalyticalMP2Dipole](HartreeFock/MP2Dipole.h) also accepts a converged zero-field solver directly. It returns the signed total moment and updates the MP2 correlation energy. The Cartesian dipole Jacobian still uses differences between geometries.

`DipoleMethod::FiniteField` works with MP2, CCSD and CCSD(T). Each Cartesian component uses −∂E/∂F with the nuclear field energy included once. The probes start independently from the zero-field occupied space. Central differences at ±F and ±F/2 are combined by Richardson extrapolation. Set `fieldStep` between 10⁻⁶ and 0.05 au, starting at 0.001 au. The field step is independent of `DerivativeRequest::step` in bohr. The optimization search and mixed Hessian displacements require no field probes.

Inspect `field` on a point, derivative result or diatomic curve. It records the additional solve count, minimum occupied overlap, maximum SCF residual and largest component change between the two field steps before extrapolation. The report flags changes above 10⁻⁵ au. Check another field step and inspect the Cartesian step sensitivity separately when computing IR intensities.

After changing the dipole model or field step, `Differentiate` can use a retained point as the initial electronic state and recompute its moment. The overload of `MoleculeAt` that verifies a retained point rejects a mismatched model, field step or insufficient field overlap. This protects the equilibrium moment used in anharmonic finite differences. In the dialog choose **Calculate** after changing the dipole settings.

### Selecting and following a state

Use the `PostHFMethod` enumeration for `method`. For excited CI set `quantity = CIScanQuantity::ExcitedTotal`. Positive `root` values start at 1 and count dark states. CI orbital lists in `ci` start at 0. State-averaged CASSCF optimizes orbitals with the supplied weights and returns the selected root energy. Excitation gaps alone are invalid surfaces. Unsupported analytical combinations throw.

`EvaluateSurface(s, x, &accepted)` follows the state without changing the anchor. For derivatives at a new geometry use `DifferentiateTrial(s, x, accepted, request)`. This follows the state into the new center and uses that center for both signs of every displacement. Retain its `center` only after accepting the step. `seedFromAnchor = true` projects occupied orbitals for the initial SCF density. Both cold and seeded calculations check occupied-space continuity. Ambiguous or nonisolated roots halt differentiation. Pass a pointer to a live `std::atomic_bool` cancellation flag to interrupt work.

## Two-surface emission

With a LiH molecule near 3 bohr, set `s.method = PostHFMethod::CIS` and call `auto result = CalculateRelaxation(s);` from [Relaxation.h](HartreeFock/Relaxation.h). For tracked CI excited totals select numerical optimization. The default selects the initial excited root at the ground minimum. Supply an existing excited `SurfacePoint` as the fifth argument to follow it through accepted ground-state geometries first.

The result contains both optimized geometries, the two electronic energies at each geometry, normal modes, vertical and adiabatic gaps, zero-point corrected 0–0 energy, and emission lines. The default uses independent displaced harmonic oscillators. Set the last argument `mixModes` to true for aligned Duschinsky mode mixing. See [vibrations and spectra](VIBRATIONS.md) for isotope substitutions and line models.

To substitute deuterium at the second atom of LiH, reuse the original surface and result.

```cpp
Eigen::VectorXd masses = result.groundModes.massesU;
masses[1] = 2.01410177812;
auto lid = ReweightRelaxation(s, result, masses);
```

Supply one positive mass in u per atom in the original order. The calculation reuses the Cartesian Hessians at both minima (`groundHessian` and `excitedHessian`, hartree/bohr²) and the upper-state gradient at the lower minimum (`verticalGradient`, hartree/bohr). It recomputes both sets of modes, zero-point energies, vibrational factors and lines while preserving the original geometries, electronic energies and line model. In the property workflow, set `PropertyDisplay::massesU` and call `PresentProperties` on the saved result. Neither route runs SCF or geometry optimization.

`SurfacePoint::root` records the matched root at each geometry. The CI fields `lowerSpinSquared` and `upperSpinSquared` give the two spin expectations. The report lists the requested root and the matches at both minima. Root order can change during relaxation. A failed overlap or isolation check stops the calculation.

For [paired absorption and emission bands](VIBRATIONS.md#paired-bands-and-convergence), change `PropertyDisplay::maxQuanta` to replot a new cutoff from the saved modes. To connect two spin sectors, use [relaxed phosphorescence](RELATIVITY.md#relaxed-phosphorescence). A positive excitation number in a triplet-only CI calculation selects a transition within that sector.

Run the structure regressions with `ctest --test-dir obj/build-ci -C Release -R hartreefock_structure --output-on-failure` after building the numerical tests.
