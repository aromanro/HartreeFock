# Vibrations, rotation and vibronic emission

The [numerical API](HartreeFock/Vibrations.h) accepts Cartesian derivatives or a sampled diatomic potential. Harmonic IR uses a **permanent** dipole derivative on one surface. Electronic emission uses a **transition** dipole and vibrational states on two surfaces. Both produce weighted lines that the [spectrum sampler](HartreeFock/ElectronicSpectrum.h) can plot.

## Harmonic IR for LiH

Link `HartreeFock::Numerics` and run from the repository root. See [Structural calculations](STRUCTURE.md) for geometry input, convergence and derivative comparisons.

```cpp
#include "EnergySurface.h"
#include "Vibrations.h"
#include <sstream>

using namespace HartreeFock;

SurfaceSpec lithiumHydride()
{
    Chemistry::Basis basis;
    basis.Load("HartreeFock/sto3g.txt");
    std::istringstream xyz("2\nLiH\nLi 0 0 0\nH 0 0 3\n");
    SurfaceSpec s;
    s.molecule = ReadXYZ(xyz, basis, GeometryUnit::Bohr);
    return s;
}

void harmonicIR()
{
    const auto s = lithiumHydride();
    const auto minimum = OptimizeGeometry(s);
    if (!minimum.converged) throw std::runtime_error(minimum.diagnostic);
    const auto geometry = MoleculeAt(s, minimum.point.coordinates);
    DerivativeRequest request;
    request.hessian = request.dipoleJacobian = DerivativeMethod::Analytical;
    const auto d = Differentiate(s, minimum.point, request);
    const auto m = AnalyzeVibrations(geometry, d.hessian, d.dipoleJacobian);
    if (m.imaginary || m.marginal || m.borderlineLinear)
        throw std::runtime_error("Inspect the stationary point and mode projection.");

    const auto sticks = InfraredLines(m);
    const auto bands = InfraredLines(m, 298.15);
    const auto plot = Spectral::SampleLines(bands, Spectral::SpectrumUnit::InverseCentimeter,
        Spectral::ElectronicSpectrum::LineShape::Gaussian, 2. / Spectral::wavenumberPerHartree);

    auto masses = m.massesU;
    masses[1] = 2.01410177812;
    const auto liD = AnalyzeVibrations(geometry, d.hessian, d.dipoleJacobian, masses);
}
```

Changing isotope masses reuses the geometry, Hessian and dipole Jacobian. `IsotopeMasses` selects the most abundant neutral isotope from H through La, with ⁹⁸Tc as a convention for technetium. Supply one positive value in u per atom to override the defaults. The internal conversion is 1822.88848628 electron masses per u. [NIST isotopic compositions](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ascii=html&ele=&isotype=some), [CODATA constants](https://physics.nist.gov/cuu/Constants/Table/allascii.txt)

The Hessian has shape `3N × 3N` in hartree/bohr². The optional Jacobian has shape `3 × 3N` in atomic units. Both use atom-major xyz order and the same fixed frame. Omitting the Jacobian leaves intensities unavailable. `AnalyzeVibrations` can also inspect a nonstationary point, so check the gradient before interpreting a spectrum.

An open-shell UHF reference can have equivalent orbital orientations, as in OH. The analytical response chooses the minimum-norm solution when a zero mode is present and checks the full response equations. It rejects the dipole Jacobian if changing the free orientation changes the dipole. Numerical displacements start from the central occupied orbitals for unequal spin populations and retain the overlap check. For a symmetry-broken state, compare multiple orientations and displacement sizes before interpreting intensities.

- `rigidRank` is 3 for one atom, 5 for a linear molecule and 6 for a nonlinear molecule. The SVD uses normalized translations and rotations scaled together by the square root of the largest moment of inertia. The relative rank threshold defaults to 2 × 10⁻⁴ to accommodate coordinates rounded to four decimal places. `borderlineLinear` flags a singular value within a factor of two of that threshold. For a very slight bend, use full-precision coordinates and check the sensitivity to `linearityTolerance`.
- Symmetric and spherical tops use the mean of equivalent principal moments. The relative tolerance for their spread is 2 × 10⁻⁴. Supply measured rotational constants for a more precise line model.
- `modes` contains the lifted mass-weighted eigenvectors as columns. `cartesianModes` includes the inverse square roots of the masses. `dipoleDerivatives` retains the three signed components per mode. `intensities` contains their squared norms in relative units. Compare the sum over a degenerate group because its eigenvectors can rotate.
- `intensitiesKmPerMol` contains the integrated harmonic intensities in km/mol. The normal coordinates use electron masses, so multiply the relative weights by π Nₐ rₑ / 3000 with the [classical electron radius](https://physics.nist.gov/cuu/Constants/Table/allascii.txt) in metres. A derivative of 1 D/Å per √u gives about 42.2561 km/mol. Both intensity arrays are empty if the dipole Jacobian is absent.
- Pass `IRIntensityUnit::KmPerMol` before the optional rotor model in `InfraredLines` or `RotationalBands`, or set `PropertyDisplay::absoluteIR` on replot. Rotational splitting distributes the integrated fundamental intensity over lines. Broadening converts line weights to density per unit of the plotted axis. The dark-band noise floor always uses the original relative weights.
- For MP2, CCSD or CCSD(T), select a [permanent dipole model](STRUCTURE.md#correlated-permanent-dipoles) before calculating the Jacobian or radial curve. The parent HF approximation remains available.
- `frequenciesCm` stores negative values for imaginary modes. Magnitudes up to 1 cm⁻¹ are marginal by default. `zpeHartree` sums half the positive frequencies in atomic units. An appreciable imaginary mode disqualifies a minimum. Recheck marginal modes with tighter convergence and smaller derivative steps.

## Rotational structure

`InfraredLines(m)` returns harmonic fundamentals. Supplying a temperature in kelvin requests rotational bands. `RotationalBands(m, T)` also reports the mode, lower and upper J, sublevel indices, wavenumber and integrated weight for each transition. Indices start at zero. The default rigid model uses the same equilibrium inertia in both vibrational states. All models omit electronic spin splittings.

For general harmonic and VCI bands the calculation multiplies each angular strength by the lower rotational population and **ν [1 − exp(−hcν/kT)]**, using the individual positive line wavenumber ν. At zero temperature the bracket is one. The code normalizes the fixed-dipole components to the supplied integrated intensity of each retained band. The VCI input area already includes the vibrational populations and net absorption. The same normalization is used with rotation-dependent moments, so a change in those moments can change the total intensity.

The [hydrogen fluoride comparison](examples/hydrogen/rotational.md) isolates the effect on measured P and R lines. The default `RotationalWeight::Absorption` includes the line factors. Pass `RotationalWeight::Angular` as the last argument to `RotationalBands` to get only angular strengths times populations, for example when caching water rotor components before evaluating their actual frequencies. The dedicated linear, water and diatomic radial solvers already include their own frequency factors.

For a linear rotor, `rotationalCm` stores (0, B, B). A parallel singlet Σ band has P and R branches. With lower J, the offsets in cm⁻¹ are −2BJ and +2B(J+1). The central gap is 4B. Perpendicular components use upper |ℓ| = 1 with term values B[J′(J′+1)−1] and permit a Q branch. A transition from J = 0 to J′ = 0 is excluded. Displacement symmetry suppresses spurious perpendicular lines from numerical dipole noise in a stretch. A diatomic has only the parallel stretch.

For nonlinear rotors the calculation diagonalizes each J block in a symmetric-top basis and transforms the three body-axis transition moments between the lower and upper eigenbases. The principal axes are assumed to coincide. [Asymmetric-rotor line strengths](https://ora.ox.ac.uk/objects/uuid%3A81958380-6230-454d-bb44-bfb57d887749/files/mb794656ff389b6e3851ddf12dc10777b#page=68)

Populations include 2J+1 once per lower sublevel. For harmonic and diatomic radial IR, supply **Spin weights (+, -)** in the dialog or set `evenSpinWeight` and `oddSpinWeight` on `PropertyDisplay`. The two values default to unity. They also follow the cancellation argument of `RotationalBands` and `RadialInfrared`. Supply statistical weights appropriate to the electronic and vibrational state. The specialized H₂O and CO₂ VCI rotors apply their own exchange rules.

- Linear rotors and diatomic DVR use even and odd lower J. For an odd-only species, include at least J = 1.
- For an asymmetric top the program looks for a unique principal-axis half-turn that swaps exactly one pair of nuclei with equal Z and masses while leaving the others fixed. `NormalModes::exchangeAxis` is 0, 1 or 2 for a, b or c. The rotor Hamiltonian is solved separately in even and odd K about that axis. Use the symmetric weight first and the antisymmetric weight second. For H₂O in its symmetric electronic and vibrational ground state use `1, 3`. Replacing one H by D breaks this exchange. Use equal weights for HDO.
- Other tops require equal weights. An exchange axis of −1 means no supported exchange was identified. `RotationalLine::exchangeParity` records +1, −1 or 0 for an unassigned lower state. No spin factor is applied again to the upper state.

Either weight may be zero. At zero temperature only the lowest allowed sublevel contributes. The automatic thermal cutoff targets an omitted population below 10⁻¹⁰. An explicit maximum lower J normalizes populations within the selected range. Check convergence by increasing it. The limits are 100000 for linear molecules and 96 for tops. For open-shell systems check whether electronic orbital angular momentum or spin splittings are important before using the line assignments.

For nonlinear rotors at positive temperature, automatic resolution skips fundamentals whose combined intensity is at most 10⁻¹⁸ of the strongest band. Trimming individual components omits less than 4 × 10⁻¹² of each retained band's angular weight before frequency factors. An explicit maximum lower J disables both weight cutoffs. The harmonic table keeps all fundamental intensities.

### Rotation-dependent transition dipoles

In **Structure and spectroscopy**, enable **Resolve rotation** for harmonic IR or all-mode VCI. **Herman-Wallis (rotation-dependent dipoles)** is checked by default for the general rotor. Toggle it and choose **Replot** to compare line strengths on the saved electronic surface. The transition frequencies stay fixed. A missing permanent dipole makes the program report that the correction is unavailable. The dedicated diatomic radial calculation solves for the wavefunctions at each J directly. Neither it nor the specialized water and CO₂ rotors gets the general correction a second time.

The [centrifugal response](HartreeFock/HermanWallis.cpp) comes from differentiating the inverse inertia tensor in the equilibrium principal frame. In atomic units, B = I⁻¹/2 and **Gₖ = ∂B/∂Qₖ = −I⁻¹(∂I/∂Qₖ)I⁻¹/2**, where Qₖ is a mass-weighted normal coordinate. For a linear molecule only the two transverse axes rotate. For a top the calculation keeps all six independent tensor elements. The rotational perturbation is Vₖ(J) = J·Gₖ·J.

For a harmonic fundamental k, write T(d) for the signed angular matrix of a dipole vector d. In the units of the dipole derivative the new amplitude is

**T(∂μ/∂Qₖ) + [Vₖ(J′) T(μ₀) − T(μ₀) Vₖ(J)] / νₖ**.

V and ν use the same energy units. The permanent dipole μ₀ is measured about the center of mass. With a single bond the added term is proportional to J′(J′+1) − J(J+1), giving opposite signs for P and R. The solver transforms the sum to rotor eigenstates and squares its magnitude. Signed amplitudes also supply the phases for line mixing. The leading harmonic term vanishes for zero permanent dipole.

The [VCI calculation](HartreeFock/Anharmonic.cpp) includes the cubic dipole surface, the permanent moment and intermediate vibrational levels, including unpopulated ones. For a transition i → f it adds the upper-state response through level n with denominator E_f − E_n and the lower-state response with denominator E_i − E_n. The rotational coupling uses the matrix elements of the linear expansion of B between those VCI states. The two legs can therefore respond differently. Both use the same thermal prefactor as the original signed dipole.

This is first order in the centrifugal perturbation to the **amplitude**. The square includes interference and the square of the first-order term. The model omits higher derivatives of B, off-diagonal Coriolis mixing and changes in rotational energies due to that mixing. It acts on the supplied vibrational bands. It can activate individual rotational components of a bright band. Completely dark bands absent from the vibrational line list remain absent. A partial VCI solve also truncates the intermediate-state sum. Repeat with more levels to check convergence. As a precaution the VCI response omits pairs within one largest equilibrium rotational constant of each other. This approximate separation rule can miss near-resonant intensity transfer. Strong coupling and large J call for a coupled calculation.

For the C++ API, assign `m.hermanWallis = HarmonicHermanWallis(m, coordinatesBohr, dipoleAboutCOM)` before calling `RotationalBands`. For VCI use `VCIRotorBands(m, field, spectrum, coordinatesBohr, dipoleAboutCOM)` and pass the result to `RotationalBands` with `LinearPolarization::TransitionDipole`. An empty `hermanWallis` vector restores fixed dipoles. The raw `Angular` option requires that vector to be empty.

The optional axial ζ model retains its original |ΔK| ≤ 1 restriction. Linear bands retain their original parallel or perpendicular assignment. These restrictions exclude some possible borrowed lines. The [HF comparison](examples/hydrogen/rotational.md) tests first-order response from a radial curve against a separate solution at every J. The [water comparison](examples/h2o/herman-wallis.md) tests the general VCI treatment at fixed equilibrium constants with the same gas cell before and after the correction.

### Effective rotor parameters

Use **Resolve rotation → Rotor model** or pass a `RotorModel` after the intensity unit to `RotationalBands` or `InfraredLines`. In a property replot set `PropertyDisplay::rotor`. Parameters describe the spectrum for the selected isotope masses. Explicit values remain fixed on isotope changes. A blank lower constant uses the calculated equilibrium value. A blank upper constant uses the lower value. Blank D, q and ζ each mean zero.

For example, these illustrative linear-rotor parameters predict a separation of 25.9988 cm⁻¹ between R(0) and P(1) of mode 1.

```cpp
RotorModel rotor;
rotor.lower = {Eigen::Vector3d(0., 7., 7.), 0.0001};
rotor.band.upper = {Eigen::Vector3d(0., 6.5, 6.5), 0.0004};
rotor.bands[0].upper = {Eigen::Vector3d(0., 6., 6.), 0.0002};
rotor.maxLowerJ = 3;
auto lines = RotationalBands(m, 295., nullptr, 1., 1., IRIntensityUnit::Relative, rotor);
```

In the dialog, enter `7` and `6.5` for the two B values and supply the corresponding D values. Enter `1 | 6 | 0.0002 | 0 | 0` in the overrides box. Each row replaces the entire upper state of one mode. The fields are mode number (starting at 1), constants, D, q and ζ. The C++ map uses zero-based mode indices. Give both components of a degenerate bend the same parameters.

- For linear bands set X = J(J+1) − ℓ². Each rotational term is BX − DX² in cm⁻¹. The lower state has ℓ = 0. For a perpendicular bend with |ℓ′| = 1, the signed convention is F(f) − F(e) = q J′(J′+1). The shift from the center is half that splitting, negative for e and positive for f. From the e lower state P and R reach e, Q reaches f. Each allowed branch appears once. [Linear bending-state term values](https://cuvillier.de/get/ebook/151/9783954040124.pdf#page=105)
- For tops enter A ≥ B ≥ C > 0 in cm⁻¹. The isotropic quartic term is −D[J(J+1)]². The harmonic rotor checks for turnover through the highest contributing lower J and its R branch. At 0 K only the lowest allowed lower state is needed. A spin exclusion can also reduce the highest contributing J of a linear rotor. Restrict J if the low-order expansion ceases to be valid. K-dependent distortion and higher orders are omitted.
- A nonzero dimensionless ζ selects first-order axial Coriolis coupling for prolate (B = C) or oblate (A = B) symmetric tops. For a perpendicular fundamental, ℓ′ = K′ − K = ±1 and the shift is −2 Bₐₓᵢₛ′ ζ K′ℓ′. The axial constant is A′ for a prolate top and C′ for an oblate top. Parallel components have ΔK = 0. The report gives signed K projections. The model omits off-diagonal coupling between bands. [Symmetric-top selection rules](https://www.nist.gov/publications/determination-c0-or-a0-d0k-h0k-and-some-dark-states-symmetric-top-molecules-infrared) [NH₃D⁺ effective Hamiltonian, Eq. 1](https://www.osti.gov/servlets/purl/1610628#page=4)

## Polyatomic anharmonic IR

In **Structure and spectroscopy**, choose **Optimize and compute anharmonic IR**, HF, STO-3G with no extra diffuse functions, analytical derivatives and bohr. Use neutral water with the default isotope masses.

```text
3
Water
O 0 0 0
H 1.4 1.1 0
H -1.4 1.1 0
```

1. Open **Anharmonic...** and leave **Active modes** blank to include all three modes. Start with a dimensionless step of 0.1 and the default VPT2 window of 100 cm⁻¹. Choose **OK**, set **T** to 0 K and choose **Calculate**.
2. Compare the harmonic reference with the assigned lines and the level table. In this small basis the bend shifts from about 2170.05 to 2123.67 cm⁻¹. Check the quanta and component weights for a mixed level. Assignments use the largest component, so two lines can share a label.
3. Switch **Model** to **VCI** and **Replot**. At the default basis cutoff of four quanta the bend is about 2120.44 cm⁻¹. Increase **Basis** to check convergence, especially for overtones. These numbers are regression checks for the stated model.
4. Try 1500 K, **Final** 3 and **Populated** 2 to see hot bands. Increase the populated cutoff to assess the thermal tail. The reported omitted fraction covers only the states in the current basis.

The [force field](HartreeFock/AnharmonicField.cpp) uses fixed equilibrium mass-weighted modes and dimensionless displacements qᵢ = √ωᵢ Qᵢ in atomic units. Every mode must be stable at the optimized minimum. The dialog takes one-based harmonic mode numbers, for example `1, 3`. The [C++ interface](HartreeFock/Anharmonic.h) takes zero-based indices. A subset freezes the other coordinates and drops all couplings to them. Keep coupled modes and degenerate partners together. The reported anharmonic zero-point energy refers to the active model.

The general field includes all cubic and quartic potential derivatives and all three Cartesian dipole components through third order. The report lists each symmetric tensor entry once, before the factorials of the Taylor expansion. By default RHF and UHF use central differences of projected analytical Hessians and dipole Jacobians at 2n² displaced geometries for n active modes. **Use energy and dipole differences** selects direct finite differences. This route runs automatically for correlated and scalar-corrected energies. It can require many more points, especially for finite-field dipoles. **Also use half step** in the force-field settings uses Richardson extrapolation and reports the largest changes. Check several steps for numerical noise and truncation error. This step is separate from the Cartesian step in bohr and the electric field step.

The [two solvers](HartreeFock/Anharmonic.cpp) share the harmonic product basis and cubic dipole expansion. Both use the potential through fourth degree. VCI also includes fifth- and sixth-degree terms when the field supplies them.

- **VPT2** uses second-order vibrational perturbation theory. A contact transformation includes the cubic potential through second order and the quartic potential through first order. The same transformation acts on the dipole before squaring the transition moments. The solver retains near-degenerate couplings within the harmonic energy window in the matrix it diagonalizes. These include Fermi and Darling–Dennison resonances. Exact degeneracies remain protected at a zero window. Check large coupling-to-detuning ratios by varying the window and comparing with VCI. Increase the basis if a resonant partner falls outside it. See the [GVPT2 benchmark](https://www.frontiersin.org/journals/astronomy-and-space-sciences/articles/10.3389/fspas.2021.665232/full) and [resonance treatment](https://pubs.acs.org/doi/10.1021/acs.jpca.2c06460) for background.
- **VCI** diagonalizes the local model directly in the truncated basis. It can describe stronger mixing, provided the expansion remains valid over the sampled amplitudes. Check the weight of the last shell and repeat at larger cutoffs. A local polynomial can become unphysical far from the minimum. Neither solver models large-amplitude internal rotation, dissociation or tunnelling between separate minima.

Both use vibrational energies at J = 0 with the equilibrium rotational constants multiplying the squared vibrational angular momenta. Nonlinear molecules include the constant Watson shift −(A+B+C)/4. Linear molecules use the two finite perpendicular constants. The default output lists unresolved band positions. All-mode VCI can resolve rotation with the [general solver](#rotation-dependent-transition-dipoles) or the dedicated [water](#water-rovibrational-ir) and [carbon dioxide](#carbon-dioxide-rovibrational-ir) models. The general solver is also available outside a gas cell. It uses the same user-supplied spin weights for each lower vibration, so take care with hot bands of different exchange symmetry.

The VPT2 basis warning follows chains of resonant partners from every requested state. For example, a fundamental can mix with a two-quantum state that also couples to a four-quantum state. Increasing **Final** changes the states to report. Increase **Basis** to include the missing partners. When supplying derivative tensors directly to the C++ solver, fill all permutations of the indices with matching values. For `AnharmonicField::higherPotential`, supply each fifth- or sixth-degree monomial once, with sorted mode indices and its Taylor factorials already included in the coefficient in cm⁻¹.

All three cutoffs refer to total harmonic quanta. Use `0 ≤ Populated < Final ≤ Basis ≤ 16` and up to eight active modes. The default cutoffs are 1, 2 and 4 respectively. The solver applies the lower and upper cutoffs to the dominant components after mixing. For gap ΔE and transition dipole μ in atomic units, a line has relative weight 2 ΔE |μ|² pᵢ [1 − exp(−ΔE/kT)]. The probabilities pᵢ are normalized over retained lower states. At 0 K only the ground state contributes and the stimulated-emission factor is one. The harmonic km/mol conversion applies to these integrated weights as well.

### Coupled rotation and vibration

1. Choose **Optimize and compute anharmonic IR**, or load the H₂O or CO₂ preset. In **Anharmonic...** select **VCI**, leave the active modes blank and check **Couple rotation and vibration**. This turns on **Resolve rotation**. Leave **Include Coriolis coupling** checked for the physical calculation.
2. Leave **Coupled levels** at zero for automatic selection and **Max lower J** blank for thermal coverage. Choose **Calculate** for a new field or **Replot** to reuse the current field. Select a positive temperature for populated rotational branches. Both the ordinary IR plot and gas-cell measurement use the new lines.
3. Clear **Include Coriolis coupling** to isolate the rotational Coriolis cross term while keeping the same J = 0 calculation and centrifugal coupling. Clear **Couple rotation and vibration** to restore the usual rotor, including the dedicated setting in **IR options** for water. The coupled model takes precedence over that setting and the first-order Herman–Wallis checkbox. It includes the change in dipole through its wavefunctions.

The [nonlinear solver](HartreeFock/CoupledRotation.h) uses all three rotation axes, all six independent inverse inertia elements and all three dipole components. It accepts asymmetric, symmetric and spherical tops. All internal modes are required. The current eight-mode field limit admits nonlinear molecules with three or four atoms. Spin weights apply to total spatial symmetry when a single equivalent pair is exchanged by a detected C₂ rotation. The program infers the vibrational exchange sign from the mode displacements and VCI coefficients. Other permutation groups require additional symmetry labels and currently use equal weights.

The [linear solver](HartreeFock/CoupledLinear.h) handles diatomics and linear triatomics. The axial projection K equals the vibrational angular momentum ℓ. The calculation resolves the bending doublets, parity and the two transverse Coriolis operators. For an ordinary linear triatomic, the program averages the force and dipole tensors over rotations and reflections about the molecular axis before solving VCI. This removes small numerical violations of bending symmetry and keeps polar stretches. The general path treats the ends as distinguishable. Symmetric CO₂ additionally enforces spin-zero oxygen exchange, including in the natural-isotope mixture when the end masses match. A diatomic has no Coriolis cross term.

**Hamiltonian and intensities.** For each J, diagonalize the following operator in products of retained VCI states and rotational functions, with repeated principal axes summed.

> H(J) = H(0) + Jₐ Bₐᵦ(q) Jᵦ − Jₐ {Bₐᵦ(q), πᵦ}

Here {A, B} = AB + BA and π is vibrational angular momentum from the mass-weighted displacements. The [projection](HartreeFock/Anharmonic.cpp) expands the inverse Eckart inertia through degree eight, applying the powers in an enlarged oscillator space before contraction. The existing J = 0 VCI energies already include the leading vibrational angular momentum term and, for nonlinear molecules, the constant Watson shift. Those terms enter once. The coupled calculation is variational within this finite space and retains that original approximation for H(0). For background on inertia truncation see [Tschöpe and Rauhut, 2022](https://doi.org/10.1063/5.0129828).

Both upper and lower eigenvectors enter the signed transition amplitude, including the equilibrium dipole about the center of mass and the cubic dipole surface. The solver uses the mixed energies in the frequency, Boltzmann and stimulated-emission factors. It normalizes a common partition over allowed rotational states of populated parents, retaining the VCI population share of the contracted space. Intensity can move between bands. The calculation preserves the input list of VCI parent transitions, so an entirely absent dark band is still missing. Individual components within a band can gain intensity. Collision widths and transfer rates still use the corresponding parent rotational ladders. Optical phases track the mixed states relative to these parents. Parent assignments by overlap can be ambiguous near crossings.

**Convergence.** The VCI basis quanta and **Max levels** control the J = 0 calculation. **Coupled levels** chooses how many of those levels mix at finite J, including the ground state and any degenerate partners at the boundary. Automatic selection keeps 40 levels for tops and all returned levels for linear molecules. Increase these cutoffs independently. In the [CO₂ comparison](examples/co2/coupled.md), 120 and 495 coupled levels differ by 4.06 percentage points RMS in the combination bands even though both use the same vibrational calculation. The difference falls to 0.0066 points with 320 levels. For [water](examples/h2o/coupled-top.md), changing from 40 to 60 changes each detector sample by less than 0.04 percentage points.

Bands outside the coupled space use equilibrium rotors for tops or the perturbative model for compatible linear triatomics. For other linear systems include every requested band in the contraction. Both ends of a transition use the same model. Automatic top calculations omit components below 10⁻¹⁴ of the input VCI area. The automatic lower J estimate for tops is the ceiling of √(24 kT/C) with kT and the smallest rotational constant C in cm⁻¹. An explicit J cutoff also includes the next upper J for the R branch. A small cutoff can miss significant thermal population. Check it by increasing J. Top solves are dense within each connected block and limited to J ≤ 96, 5,000 product functions per shell and a separate workspace bound. For heavy tops the calculation may require fewer coupled levels, a lower temperature or a smaller explicit J cutoff. The report identifies the contraction and any independent bands.

**Water isotopes.** The water grid also supports isotope masses in O, H, H order. For HDO, disable the specialized water widths or turn off the gas measurement, select the general coupled solver, enter `15.99491461957, 1.00782503223, 2.01410177812` in **Masses**, and choose **Calculate**. Saved electronic fields can be reused. The new masses change the modes and all normal-coordinate derivatives. Use equal spin weights for HDO and 2, 1 for the symmetric and antisymmetric spatial states of D₂O. See the [microwave comparison](examples/h2o/isotopes.md). The specialized water optical and collision models remain specific to ordinary H₂¹⁶O.

### Water rovibrational IR

1. In **Computation → Structure and spectroscopy**, choose **H2O preset**. This selects neutral ¹⁶O–¹H–¹H in bohr, spherical MP2/aug-cc-pVTZ, a CCSD(T)−MP2/aug-cc-pVDZ correction and all three vibrational modes. It sets **VCI**, **Basis** 10, **Final** 5, **Populated** 2 and **Resolve rotation**.
2. In **IR options**, verify that **Use saved fields** is checked and that both `mp2.field` and `delta.field` from [the water example](examples/h2o/README.md) are selected. Choose **Calculate** for the bending region. Removing the correction requires **Calculate** again. The saved MP2 field can still be reused.
3. Use **Replot** to change the [gas-cell conditions or collision model](#gas-cell-spectra) or the spectral window. To inspect the stretches as an ordinary IR spectrum, clear **Measure a gas spectrum**, set **T** and change the window to `3200, 3900` cm⁻¹. To compare VPT2 with VCI, leave the gas measurement off, turn off **Resolve rotation** and replot each solver's band origins.

For a fresh calculation clear **Use saved fields**. The [water grid](HartreeFock/WaterField.cpp) requires bent O, H, H in that order with equal O–H lengths, spherical functions and closed-shell MP2 without a scalar correction or external field. Leave **Masses** blank for the ordinary water preset. Choose a correction basis supporting H and O or select **MP2 only**. Large bases can require several GB per job. Set **Jobs** to 1 to run serially.

The grid optimizes the two independent geometry parameters at MP2. It samples energies and relaxed MP2 dipoles, optionally adds the CCSD(T)−MP2 energy and finite-field dipole corrections, and recenters the combined potential at its minimum. The Richardson extrapolation uses displacements of 0.015 and 0.030 bohr through fourth degree and 0.030 and 0.060 bohr for fifth and sixth degree. VCI uses the sixth-degree potential with the cubic dipole surface. VPT2 uses the potential through fourth degree.

The [water rotor](HartreeFock/WaterRotation.h) also works with the general three-mode VCI calculation above. It separates the two proton exchange symmetries and applies spin weights of 1 and 3 to symmetric and antisymmetric rovibrational states. For an odd number of antisymmetric stretch quanta the weights on the rotational states reverse. The harmonic rotor overrides do not apply.

On the symmetric H₂O grid, **IR options → Coupled H2O rotation** changes optical line positions and strengths. The **H2O preset** enables it. Use **Replot** to switch, with or without the gas cell. The [coupled calculation](examples/h2o/coupled.md) mixes up to 40 of the lowest available VCI states for transitions from the ground state to the first four excited levels. Coriolis and centrifugal mixing let the permanent dipole redistribute strength between branches. The zero-rotation vibrational strengths in the report can therefore differ from sums of rotational lines. The collision rates still use independent rotor labels.

The [coupled lower-J limit](examples/h2o/coupled.md#hot-water-and-the-rotational-cutoff) grows with temperature. At the corrected water geometry it is 20 at 294.2 K and 35 at 1000 K. All branches from a given lower J use one model for both ends of the transition. The report shows the limit used. Above it the two levels use independent rotors with diagonal inertia averages at the selected expansion order.

With that option off, or for bands outside the lowest four, the calculation averages the inverse Eckart inertia through second order in normal coordinates over each VCI state. Different lower and upper rotational constants shift the P, Q and R components. Weak bands totaling at most 10⁻⁸ of the VCI area use the equilibrium constants. Independent rotors retain each band's VCI intensity. For a rigid comparison in C++, omit both the equilibrium coordinates and the coupling option from `WaterRovibrationalBands`.

### Carbon dioxide rovibrational IR

1. In **Computation → Structure and spectroscopy**, load [co2.xyz](examples/co2/co2.xyz) in ångströms. Choose neutral RHF, 11 alpha and 11 beta electrons. For a quick functionality check use STO-3G and analytical derivatives. This minimal basis gives poor frequencies.
2. Select **Optimize and compute anharmonic IR**. In **Anharmonic...** choose **VCI**, leave active modes blank, set **Basis** to 8, **Final** to 6, **Populated** to 3 and **Max levels** to 0. For a faster preview try 4, 3 and 1 for the quanta.
3. Check **Resolve rotation**, set **T** to 296 K and choose **IR (km/mol)**. Choose sticks to inspect individual lines or an 8 cm⁻¹ Gaussian to see envelopes. **Replot** can change the rotational resolution, temperature, VCI limits or broadening on a saved field. The report lists up to 1,000 strongest rotational lines. All computed components feed the plot.

The dialog supports a linear, centered O–C–O geometry, ¹²C or ¹³C and two ¹⁶O atoms in zero field. It computes the rotor parameters and exchange symmetry from the selected molecule. The harmonic rotor overrides do not apply. This path uses the dialog's current electronic method, basis, Cartesian derivatives and masses. The specialized grid, composite correction and gas-cell model below are available in the dialog and the [standalone calculation](examples/co2/spherical.md).

The [linear rotor](HartreeFock/LinearRovibrational.h) resolves the bending angular momentum in degenerate subspaces and distributes the existing VCI area over P, Q and R branches. It uses first-order vibration–rotation constants from the modes, cubic potential and Coriolis coefficients, harmonic centrifugal distortion and leading |ℓ| = 1 doubling. See [Clabo, equations 24, 25 and 122](https://escholarship.org/uc/item/7dk248wz). The linear model assumes equal equilibrium bond lengths and two bends followed by symmetric-like and asymmetric-like stretches. For equivalent spin-zero ends it enforces exchange symmetry in the lower and upper levels. Other supported ends are distinguishable. Rotation is normalized separately for each vibrational transition. Off-diagonal rovibrational resonances, J-dependent dipoles and higher-order distortion are omitted.

For a neutral linear triatomic, [ReweightLinearTriatomic](HartreeFock/IsotopicField.h) reuses the electronic potential and dipole under an isotope change. The transformation reconstructs the Cartesian Hessian, rediagonalizes it with the new masses and accounts for changes of the molecule-fixed frame through the retained polynomial orders. Supply the equilibrium dipole for a polar molecule. **SymmetrizeLinearTriatomic** projects numerical imperfections out of an equivalent-end reference before rotation or isotope substitution. It requires a symmetric geometry and all four modes in order.

### Progress and parallel calculations

The **Jobs** selector in **Structure and spectroscopy** and **Polarizability** defaults to **Auto**. It limits work by available logical processors, independent tasks and an estimate of memory per task. The [dispatcher](HartreeFock/SurfaceJobs.cpp) budgets up to 75% of available memory for concurrent tasks. A manual number is an upper bound. Choose **1** to run serially. Large-basis electronic calculations may still require several GB per job. Lower the cap if other applications need more memory.

The progress bar shows the current stage, its completed tasks when known and elapsed time. It restarts at a new stage. A calculation with an unknown task count shows activity until a count is available. The chart and report stay on the last completed result until the new one succeeds. Cancel asks the workers to stop and preserves the previous result. A long individual solver step can delay cancellation.

Concurrent work includes independent H₂O and CO₂ grid points, finite differences, electric-field dipoles, anharmonic displacements, independent radial geometries, isotope spectra, relaxation blocks, detector samples and polarizability frequencies. Optimizer iterations and state tracking that needs the preceding geometry stay in order. The library takes a stage callback on `CalculateProperties` and `PresentProperties`. Set `PropertyJob::jobs` for electronic work or `PropertyDisplay::jobs` for spectra. The callback receives the stage name and completed and total counts. A zero total means the count is unknown.

### Gas-cell spectra

In **Computation → Structure and spectroscopy**, select harmonic, anharmonic or radial IR and open **IR options**. Enable **Measure a gas spectrum**. Enter temperature in kelvin, total pressure in bar, absorber mole fraction greater than zero and at most one, optical path in mm and sample spacing in cm⁻¹. Choose transmitted fraction, absorbed fraction or decadic absorbance. **Replot** updates the spectrum from the stored calculation. The gas temperature sets thermal populations, rotational populations when resolved, and Doppler widths. The sample spacing controls output points independently of the integration mesh.

Independent lines have Voigt profiles. Give a Lorentz half-width in cm⁻¹/atm at the chosen temperature for the whole mixture. Zero selects Doppler broadening alone. For pure CO₂, the optional calculated width uses spherical TDHF/aug-cc-pVTZ dispersion and an isotropic capture approximation, 0.05615463 cm⁻¹/atm at 296.75 K times (296.75 K / T)^(5/6). This baseline estimate is common to all lines. The ideal gas column in mol/cm² is x p L / (R T) / 10⁴ with pressure in Pa and path in m. [SampleInfrared](HartreeFock/InfraredMeasurement.h) converts the summed optical depth to transmission before Gaussian (FWHM) or sinc² (first zero) instrument convolution. Resolution zero disables the instrument. The low-level zero-column API instead returns linear intensity density.

The gas cell has its own temperature and spectral profile. To return to the ordinary plot, clear **Measure a gas spectrum** and choose **Replot**. Your ordinary axis, intensity units, profile, width, stick settings and temperature are preserved when you reopen the result.

### Molecular collisions

For a calculation using the selected molecule and basis, choose harmonic IR, diatomic radial IR or anharmonic IR. Open **IR options**, enable **Measure a gas spectrum** and check **Calculate molecular widths**. This switches off the specialized widths. You can keep a symmetric CO₂ or H₂O grid, including its saved fields and rotation-resolved optical lines.

Choose **Moments** for both the absorber and the optional buffer gas.

| Selection | Permanent dipole and quadrupole |
|---|---|
| **Auto** | Relaxed MP2. If the optical grid includes a CCSD(T) correction, add the CCSD(T) − MP2 difference in that correction basis. |
| **RHF** | Original Hartree–Fock moments. |
| **MP2** | Relaxed MP2 without the additional correction, even on a corrected grid. |
| **MP2 + [CCSD(T) - MP2]** | Add the correction using **CC basis**, independently of the optical method. |

With **Use saved fields**, the main basis and angular selectors control the new collision calculation. Auto reads the correction basis from the saved header. If that basis is unavailable, choose an explicit method and, for the composite calculation, an available correction basis. Optical coefficients alone cannot supply the full collision tensors. Each change of moment method or electronic basis requires **Calculate**.

To reproduce the new pure-gas comparisons, load **CO2 preset** or **H2O preset**, keep the saved fields, choose **Calculate molecular widths**, **Auto**, **State-dependent widths** and **Line mixing**. Keep spherical aug-cc-pVTZ without extra diffuse layers. The supplied correction selects aug-cc-pVDZ. **Calculate** runs the electronic response and signed correction fields even with saved optical data. The report lists the method, basis, dipoles and quadrupoles. See [CO₂](examples/co2/correlated.md) and [water](examples/h2o/correlated.md).

1. For a pure absorber, enter mole fraction `1` and leave **Buffer gas XYZ** blank. For a mixture, enter the absorber's mole fraction, the **total** pressure and one neutral partner in XYZ format. The partner coordinates are always in angstrom, independent of the absorber's unit selector. To calculate hydrogen fluoride diluted in H₂, use hydrogen fluoride as the main molecule and enter the following in **Buffer gas XYZ**.

   ```text
   2
   Hydrogen
   H 0 0 0
   H 0 0 0.74
   ```

2. Leave **State-dependent widths** clear for a common capture width. Select it for rotational-state widths at 100–1000 K. Harmonic and anharmonic IR require **Resolve rotation** for state widths. For ordinary VCI select all modes and use the calculated equilibrium rotor without custom constants. The symmetric grids retain their own vibration-dependent optical rotation and spin weights. Radial IR includes rotation and uses the lowest-energy sampled geometry for collision properties.
3. Optionally select **Line mixing** with state-dependent widths. The main **Spin weights** apply to the absorber, including self collisions. The pair below **Buffer gas XYZ** applies to the partner. These are relative statistical weights for even and odd J of a linear rotor, or symmetric and antisymmetric states for a detected C₂ exchange. The default is equal weights. If the relevant permanent dipole and quadrupole moments vanish, only capture contributes.
4. Choose **Calculate** to compute the electronic response and spectrum. Check the report for the TDHF results, dispersion coefficient C₆ and any partner data. With those data saved, change temperature, pressure, absorber fraction, state widths or mixing and choose **Replot**. Adding a partner or editing either geometry requires **Calculate**.

Both species must be neutral and closed shell, with no external field. The fixed partner geometry uses the absorber's basis, angular convention and diffuse settings. The response calculation requires a converged restricted HF solution, a stable singlet TDHF response and dipole-active virtual orbitals. This checks the singlet response only. See [the molecular collision model](MOLECULAR_COLLISIONS.md) for approximations and checks.

### Water and carbon dioxide cell presets

**H2O cell preset** loads the [water vapor comparison](examples/h2o/README.md) conditions. The [collision study](examples/h2o/collisions.md) compares calculated widths and spectra with experiment. With the symmetric H₂O grid selected, the preset enables **Calculated H2O widths**, **State-dependent widths** and **Line mixing**. State-dependent widths use the equilibrium dipole of the selected grid and require pure water vapor (mole fraction 1), 100–1000 K, all three modes, **VCI** and **Resolve rotation**. Saved fields and fresh grids both work. To compare the models, change **IR options** and choose **Replot** after each change.

1. Clear **Line mixing** to keep individual rotational line widths while treating the lines independently.
2. Clear **State-dependent widths** to use a single temperature-dependent capture width for pure water. This calculation uses the example's composite dipole, even when you choose a different electronic basis. It also works without the symmetric grid.
3. Clear **Calculated H2O widths** to enter a manual Lorentz half-width for the gas mixture. Enter zero for Doppler broadening alone.

For rotation-resolved CO₂ anharmonic VCI, check **Calculated CO2 widths** and **J-dependent widths**. This adds rotational transfer from the calculated quadrupole interaction. The collision model accepts temperatures up to 5000 K. Also check **Line mixing** to couple lines in the same isotope, vibrational transition, parity and branch through J changes of two. Both additions are off by default. **Replot** applies them without a new electronic solve. The [collision model and results](examples/co2/collisions.md) describe the approximation, numerical checks and remaining discrepancies.

For [CO₂ in nitrogen](examples/co2/bend-cell.md), enable **N2 balance gas** under J-dependent widths, set the CO₂ mole fraction between zero and one and use total pressure. The program combines the CO₂ and N₂ contributions to widths and mixing using their partial pressures. The absorber column uses the CO₂ partial pressure alone. Pressure shifts are omitted. For another bath gas you can enter a manual effective width on the grid, or switch to the [general calculation](#molecular-collisions) with a new electronic solve.

**CO2 preset** fills the form with ¹⁶O–¹²C–¹⁶O, spherical MP2/aug-cc-pVTZ, the aug-cc-pVDZ CCSD(T) minus MP2 correction, VCI and rotational structure. It uses saved fields when installed. Check the status before pressing **Calculate**. The gas preset assumes 296.75 K, 1.02 bar, pure CO₂, 30.28 mm and a 1 cm⁻¹ sinc² first zero. Set a window around 560–740 cm⁻¹ to inspect the bend outside the published gas-cell range.

**Natural CO2** reweights the four most abundant isotopologues and needs all four modes with VCI rotation. Leave **Masses** blank for the reference ¹⁶O–¹²C–¹⁶O masses. The natural mixture and symmetric electronic grid require more precision than a three-decimal mass entry. The ¹⁶O–¹³C–¹⁶O component retains oxygen exchange symmetry, so its ground-state absorption lines start from even rotational quantum numbers J.

To run the electronic calculation, clear **Use saved fields** in **IR options**. The symmetric grid requires neutral, linear O–C–O with equal bonds, MP2 on RHF, no scalar correction and the reference masses. Choose the correction basis separately or omit it. Both methods inherit the selected spherical or Cartesian convention. The [shared grid](HartreeFock/CO2Field.h) optimizes the bond, differentiates energies and relaxed MP2 dipoles, and evaluates the correction on matching displacements with signed fields. It recenters both polynomials at the combined minimum. Allow several GB of RAM per simultaneous calculation and potentially hours for a fresh run. Use one job when in doubt. For immediate comparisons select a saved base and optional correction with matching conventions, then press **Calculate** to solve the vibrational problem. The saved field names in the report identify the electronic inputs.

### Selecting VCI levels

**Max levels** counts eigenstates in energy order, including the ground state. The default of 0 returns every level. VPT2 and all complete or dense VCI calculations support up to 600 product states. To try a larger basis, select VCI, choose **Automatic** or **Davidson-Liu** and enter 2 to 600 levels. For example, six modes and six basis quanta give 924 product states. Start with 20 levels and raise the limit to check convergence. The basis limit for a partial iterative calculation is 20,000 states, subject to available workspace.

Automatic uses the [VCI benchmarks](HartreeFock/VibrationalSolverPolicy.h) to choose a solver from the product basis size and the level limit. For ten levels it switches to Davidson–Liu at 128 basis states. For twenty levels the switch is at 240 states. Above 600 states a partial spectrum requires Davidson–Liu. The dialog previews the switch and, when you specify the active modes, the initial solver.

The [iterative VCI solver](HartreeFock/Anharmonic.cpp) stores sparse polynomial and angular momentum operators, applies the Hamiltonian to trial vectors and projects the dipole into the retained space. The report lists the actual solver and the number of returned levels. Degenerate levels at the cutoff are kept together. Automatic checks its choice again when a multiplet enlarges the search.

**Partial VCI spectra can omit bands even at 0 K.** Check the first excluded energy against the desired upper levels. At finite temperature the report estimates an upper bound on the omitted population within the basis by assigning every unsolved state the energy of the first excluded level. Increase both **Max levels** and **Populated** when checking hot bands.

`CalculateProperties` stores the field in `PropertyResult::forceField`. `PresentProperties` and **Replot** reuse it for different methods of solving the vibrational problem, cutoffs, temperatures and plot settings. A failed first spectrum leaves the field available for another attempt. Use **Calculate** after changing the electronic model, isotope masses, active modes or displacement settings.

## Anharmonic diatomic IR

This example uses the same `lithiumHydride()` helper. Its small J range illustrates the API. Increase the vibrational and rotational limits for a converged population distribution.

```cpp
void radialIR()
{
    const auto r = Eigen::VectorXd::LinSpaced(101, 1.5, 6.);
    const auto curve = ScanDiatomic(lithiumHydride(), r);
    const auto levels = SolveRadial(r, curve.lowerHartree, curve.reducedMass, 2);
    const double fundamentalCm = (levels.energiesHartree[1] - levels.energiesHartree[0])
        * Spectral::wavenumberPerHartree;
    const auto band = RadialInfrared(curve, curve.reducedMass, 2, 1, 1, 100.);
    std::vector<Spectral::WeightedLine> lines;
    for (const auto& t : band) lines.push_back({t.energyHartree, t.weight});
    const auto plot = Spectral::SampleLines(lines, Spectral::SpectrumUnit::InverseCentimeter);
}
```

The bundled RHF/STO-3G LiH calculation gives a J = 0 spacing of about **1840.32 cm⁻¹** on both 51 and 101 points over this interval. This is a finite-basis regression value. The rotationally resolved lines are shifted from that origin.

`ScanDiatomic` follows a continuous sequence of converged points in bohr and hartree. It holds the center of mass and axis fixed. A ground scan saves the signed permanent dipole about the center of mass along atom 0 → atom 1. For an ion, changing isotope masses also changes the dipole origin. Pass the new masses to the scan or use the isotope replot in the property workflow, which corrects the saved dipole for the origin shift. An excited scan saves both potentials and the phase-aligned three-component electronic transition moment. Review `stateOverlap` and `approximateDipole` when comparing methods. A failed state match stops the scan.

`SolveRadial` uses a sine discrete variable representation (DVR) with zero wavefunctions at the endpoints. Pass 5 to 16,386 equally spaced positive radii, including the two endpoints. The reduced mass is in electron masses. The centrifugal term is J(J+1)/(2μR²). Each column of `wavefunctions` has unit squared norm under the grid quadrature. `RadialOverlaps` requires normalized states and the same mass and grid on both surfaces. The solver rejects energies above either end of the effective potential and edge probabilities above 10⁻⁶ by default. If a state has more than 10⁻⁵ probability in the highest tenth of the sine basis, the grid is too coarse. Check convergence twice by refining the spacing and extending the interval independently.

The **DVR** menu controls the nuclear solver independently of the electronic method. **Replot** reuses the saved curves for a different solver, isotope, level count or line model. In C++ set `PropertyDisplay::radialAlgorithm` or pass the final solver argument to `SolveRadial`, `RadialInfrared` or `FitRadialConstants`. Request at most 2,048 levels per surface and J, subject to workspace and the two resolution checks.

- **Dense** supports up to 2,048 interior points. A complete eigensystem always uses this path.
- **Automatic** uses the [radial DVR benchmarks](HartreeFock/VibrationalSolverPolicy.h) to choose a solver from the interior grid size and the level count. For five levels, the switch to Davidson–Liu is at 208 interior points for a single surface and 224 for radial IR with cutoff probes. The preview shows the corresponding grid counts of 210 and 226 including both endpoints. Emission can use different solvers on the lower and upper surfaces. Above 2,048 interior points a partial calculation requires Davidson–Liu.
- **Davidson-Liu** applies the [sine kinetic energy](HartreeFock/RadialDVR.cpp) by fast sine transforms. A tridiagonal finite-difference approximation preconditions the search. The final energies and residuals use the full sine DVR. Adjacent rotational calculations reuse the previous wavefunctions as starting guesses.

For a reflection-symmetric effective potential, both solvers inspect one extra level when available. They resolve nearly degenerate tunnelling pairs into even and odd wavefunctions so that requesting only the ground state gives the same Franck–Condon overlap as requesting the pair. A tilt or centrifugal term that breaks reflection symmetry disables this step.

For VCI and radial DVR, Automatic can retry densely after iterative stagnation or an iteration limit when the basis fits the dense solver. A radial IR band restarts with a single solver for all rotational shells, including when a cutoff probe stalls. Cancellation, invalid inputs and physical checks still apply.

The preview describes the initial choice. Replot uses the saved force field or radial grid, so its preview can differ from Calculate after an edit. The saved result and report show the actual solvers, including separate lower and upper choices when radial emission uses both methods.

`RadialInfrared` takes the level count, number of populated lower vibrational levels, maximum lower J and temperature. It computes ΔJ = ±1 lines with increasing v, including hot bands and overtones. Weights include lower populations, angular factors and twice the transition energy times the squared radial dipole integral. At positive temperature they also include the stimulated-emission factor 1 − exp(−ΔE/kT) for each line. The desktop app can show relative intensities, absolute intensities in km/mol or a [gas-cell spectrum](#gas-cell-spectra). Pure rotational lines are outside this model.

### Fitting the DVR levels

Choose **Fit + compare** for exact DVR positions with a comparison table, or **Fitted positions** to plot the fitted centers. Both retain the DVR populations, transition moments and integrated weights. Replotting recomputes nuclear motion on the saved electronic curve. The fit includes every J from 0 to the maximum **lower** J plus one for the final R line, independent of temperature and spin exclusions. It includes all requested vibrational levels. The table gives RMS and maximum errors per level and signed line errors in cm⁻¹. A maximum lower J of 1 provides just enough information to determine B and D.

For a standalone fit, call `FitRadialConstants(curve, curve.reducedMass, levels, maxJ)` with the highest **included** J, at least 2. Alternatively pass a `RadialFit*` as the last argument to `RadialInfrared` to reuse its eigenvalues. In the property API, `RadialModel::Compare` and `RadialModel::Fitted` populate `PropertyOutput::radialFit`. For each v, the origin is the exact J = 0 spacing from v = 0. A scaled least-squares fit to the remaining term differences determines Bᵥ and Dᵥ. Use `fit.transitionCm(v, w, J, Jprime)` for allowed P/R lines within range.

On the [HF test curve](HartreeFock/PropertyJobTests.cpp), a fit through J = 14 gives B₀ ≈ 20.23855, B₁ ≈ 19.47222, D₀ ≈ 0.001974 and D₁ ≈ 0.001916 cm⁻¹. The largest error over the 27 fundamental lines through lower J = 13 is about 0.08356 cm⁻¹. These are effective constants for that numerical potential and fit interval. Wider intervals can increase residuals. Use **Exact DVR** when the fit error matters.

### Radial cutoff checks

The population denominator includes only the selected lower states. The report compares three extensions of the current band before plot filters. The property API returns the same data in `PropertyOutput::radialIR`. Direct callers can pass a `RadialDiagnostics*` after the two spin weights.

| Field | Increment being tested |
|---|---|
| `nextJRatio` | Population of the next two J shells at the current lower v limit, divided by the included partition sum. Two shells cover both parities. |
| `nextVRatio` | Population of the first omitted lower v at the current J limit, divided by the same partition sum. |
| `nextLevelWeight` | Added intensity from the next higher final v for the same lower population. Compare with `includedWeight`. |
| `secondLevelWeight` | Intensity from the following final v, when resolved on every contributing branch. An almost dark overtone can precede a bright one. |

The dialog warns if the two population increments together or the combined additional final intensity exceed 0.1% of the respective included totals. Incomplete J checks or an unresolved first omitted level (`jCheckComplete` or `levelCheckComplete` false) also trigger a warning. The second extra level is optional. A failed extra level check leaves the requested band available. The increments are local tests and can miss weight farther out. Increase the limits again and compare integrated weights and individual lines.

At very low positive temperatures the radial solver stops the population sum once an upper bound on all remaining populations rounds to zero. A requested fit still evaluates every J through the specified range.

Edit **Levels, populated, max J** and choose **Replot**. In the API, override `PropertyDisplay::levels`, `populatedLevels` and `maxJ` on a saved result. A new **Calculate** is needed only for changes to the electronic calculation or scan grid. If the first spectrum fails after a successful scan, the dialog keeps the curve so that lower cutoffs can be tried immediately.

## Emission

For a singlet CIS surface the **CIS solver** menu selects Automatic, Dense or Davidson-Liu. The calculation includes a neighboring root to check for degeneracy and expands the search when the overlap with the previous state could be larger outside the computed set. A genuinely ambiguous or degenerate assignment still stops a single-state derivative. The property report identifies the solver used at the reference geometry, emitting minimum or radial scan points.

For a tracked excited diatomic surface, sample both potentials on a grid that covers the tails of both sets of states. The function below uses the v′ = 0 population and preserves the variation of the transition dipole along the bond.

```cpp
std::vector<RadialTransition> emission(const SurfaceSpec& excited,
                                       const Eigen::VectorXd& radiiBohr)
{
    const auto curve = ScanDiatomic(excited, radiiBohr);
    const auto lower = SolveRadial(radiiBohr, curve.lowerHartree, curve.reducedMass, 4);
    const auto upper = SolveRadial(radiiBohr, curve.upperHartree, curve.reducedMass, 1);
    return VibronicEmission(lower, upper, curve.transitionDipole);
}
```

These are radial band origins without rotational resolution. A one-row dipole selects the constant-moment approximation. The squared elements of `RadialOverlaps(lower, upper)` are the corresponding Franck–Condon factors. Supply a vector of nonnegative upper populations to include other emitting levels. The routine normalizes it to unit sum.

For polyatomic emission use [CalculateRelaxation](HartreeFock/Relaxation.h). Its default independent-mode model uses the gradient of the excited total at the ground minimum and the ground normal modes. `DisplacedOscillators` returns the signed shifts, Huang–Rhys factors, Poisson probabilities and probability retained at the specified per-mode cutoff. `HarmonicEmission` combines the modes and prunes products at or below 10⁻¹² by default. It stops above one million retained combinations.

For a small system set the final `mixModes` argument of `CalculateRelaxation` to true. To vary the quantum limits after a calculation, use the retained aligned transform.

```cpp
#include "Relaxation.h"

std::vector<Spectral::WeightedLine> hotBands(const RelaxationResult& result)
{
    const auto fc = FranckCondonFactors(result.transform.value(), 6, 1);
    Eigen::VectorXd upper = Eigen::VectorXd::Zero(fc.excitedEnergies.size());
    upper[0] = .9;
    upper[1] = .1;
    return DuschinskyEmission(fc, result.gaps.zeroZero.value(),
        result.excited.point.transitionDipole.squaredNorm(), false, upper);
}
```

Keep atom identities, ordering and isotope masses identical between minima. `AlignVibrations` checks that the modes are orthogonal to rigid motion in their own Cartesian frames, removes translations and fits a proper mass-weighted rotation of the excited structure. It applies the same rotation to the excited modes and forms Q₁ = J Q₀ + K. The overlap recurrence includes the coordinate Jacobian and unequal frequencies. A singular mode overlap is rejected. Each row of `groundQuanta` or `excitedQuanta` specifies the occupation numbers for one state. Cutoffs here apply to the **total** quanta in a state. Check convergence by increasing them and inspecting column sums of `factors`. The table is limited to 100000 states per surface and one million pairs. [Generating functions for molecular Franck–Condon factors](https://pmc.ncbi.nlm.nih.gov/articles/PMC6728456/)

`EmissionGaps` separates absorption and emission at the two fixed geometries from the adiabatic difference between minima. It reports the 0–0 energy only when both zero-point energies are supplied. The vertical gap difference estimates relaxation. A measured peak-to-peak shift also depends on the band envelopes.

Emission weights default to photons per second per excited molecule. Set `radiantPower` to true for hartree per second. The two observables scale as the third and fourth powers of the positive photon energy, respectively.

## Paired bands and convergence

**Structure and spectroscopy** computes both directions for excited-state relaxation and diatomic radial emission. Choose **Absorption** for oscillator strengths, **Photon rate** for photons/s or **Radiated power** for hartree/s. Both bands start in the vibrational ground state of their respective initial surface. The upper population is one in v′ = 0 for emission. In the harmonic models each direction uses the electronic transition moment at its own initial minimum and the same zero-point-corrected origin.

| Model | Cutoff or level counts | Overlap probability before energy filtering |
| --- | --- | --- |
| Independent displaced oscillators (IMDHO) | Maximum quanta per mode. For m modes and cutoff q there are up to (q + 1)ᵐ combinations. | Product of the truncated Poisson sums. The two directions share this probability. |
| Duschinsky | Maximum total quanta. Each direction has C(m + q, q) states. | Sum the v = 0 row for absorption and the v′ = 0 column for emission. The code evaluates them separately. |
| Diatomic DVR | Separate lower and upper level counts, including the ground level on each surface. J = 0. | Sums of squared radial overlaps. Line strengths also include the signed transition moment integrated over the grid. |

The dialog starts at six quanta. It estimates the number of states before optimization and checks the actual mode count once available. Mixed-mode calculations support at most 256 modes, 512 total quanta, 100,000 states per surface and two million occupation numbers per surface. An 18-mode calculation at six total quanta would require 134,596 states. Reduce the cutoff or choose the independent model if appropriate. After changing the mode model, choose **Calculate** or restore the original model to enable **Replot**. Changing cutoffs, masses or the plotted observable only requires **Replot**.

The report warns below 99% retained probability. The missing tail stays missing. Integrated strengths and rates include only positive photon energies, before applying the plot window, grouping and stick floor. Check both the probabilities and the totals while increasing the cutoff. For the [STO-3G water regression](HartreeFock/PropertyJobTests.cpp), singlet CIS root 5 gives a vertical relaxation estimate of 0.28992935 hartree and a 0–0 energy of 0.60429450 hartree. Six total quanta retain just 6.61% of the emission probability. At 36 and 48 quanta both photon rates are about 3.959 × 10⁹ s⁻¹. This high root is an algorithm check.

**Peak-to-peak Stokes shift.** Choose Gaussian or Lorentzian broadening. Both bands use the selected FWHM on a common wavenumber grid. The comparison subtracts the emission maximum from the absorption maximum. It uses photon rates unless power is selected. Wavelength plots can have different maxima because the density changes under the axis conversion.

The grid spacing is at most FWHM/16 near the lines. The comparison checks the peaks again at twice the spacing and with one fewer quantum or one fewer level on each surface. A dark band, a peak outside the window, competing maxima within 0.1% in height or a grid change above 0.5% of the FWHM prevents a shift assignment. A cutoff change above 5% of the FWHM triggers a warning. A stable adjacent cutoff is a local check. Repeat at higher cutoffs and verify the radial domain and spacing independently.

The [property API](HartreeFock/PropertyJob.h) keeps the expensive data in `PropertyResult`. For a completed relaxation job with mode mixing, the following function checks a larger cutoff without another electronic calculation.

```cpp
#include "PropertyJob.h"

HartreeFock::PropertyOutput compare(const HartreeFock::PropertyResult& saved)
{
    HartreeFock::PropertyDisplay display;
    display.maxQuanta = 12;
    display.profile = Spectral::ElectronicSpectrum::LineShape::Gaussian;
    display.widthCm = 100.;
    display.observable = HartreeFock::Observation::Photons;
    return HartreeFock::PresentProperties(saved, display);
}
```

Inspect `output.bands` for both probabilities, integrated totals, optional maxima and `cutoffChangeCm`. Check `maxima->shiftCm` before using a shift and read `maxima->diagnostic` if unavailable. For radial emission set `display.levels` and `display.upperLevels` instead. A job with `upperLevels = 0` uses the lower level count for both surfaces by default.

For emission between different spin sectors, see [relaxed phosphorescence](RELATIVITY.md#relaxed-phosphorescence).

## Plotting and checks

Use [Show in main chart](README.md#display-and-replot-a-spectrum-in-the-main-chart) to display the current spectrum at full size. **Computation > Replot main spectrum** restores its saved settings. The main chart follows successful replots, including isotope, level count, quantum cutoff and observable changes.

`Spectral::SampleLines` takes photon energies and FWHM in hartree. Its optional window uses eV, following the electronic spectrum API. Use `SpectrumRange::toEV` to convert a window from the chosen display unit. The returned abscissae increase, including in vacuum wavelength. Sticks retain integrated weights. Gaussian and Lorentzian profiles are densities per displayed axis unit, with the appropriate Jacobian and no renormalization on clipping.

The sampler sorts a copy. Optional grouping in hartree and a visibility threshold control stick display. Keep the original line list for diagnostics. Large profiles use interval moments, with direct summation for nearby and unresolved contributions. The [vibration tests](HartreeFock/VibrationTests.cpp) compare sampled values with direct sums, check the H₂ and LiH dipole selection rules, exercise linear and nonlinear rotors and verify DVR and harmonic overlap limits.

```powershell
ctest --test-dir obj/build-ci -C Release -R "hartreefock_(vibrations|emission|response)" --output-on-failure
```
