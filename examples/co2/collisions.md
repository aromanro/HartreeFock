# CO₂ self broadening, line mixing and the bend

**Rotationally dependent widths recover most of the missing combination-band absorption.** The measured equivalent width is 83.62 cm⁻¹. A uniform collision width gives 69.80, individual widths give 84.02, and coupling the lines gives 83.76. The last result is 0.17% high for the integral over both bands. The strongest calculated peak with mixing is 7.47 cm⁻¹ below the measured peak, and the RMS transmission error is slightly higher than with individual widths alone.

![Measured and computed combination bands and asymmetric stretch with three collision models, plus the predicted bend and calculated half-widths](collisions/comparison.png)

## What changed

For a direct comparison with the general molecular solver, see [both models on the same line lists](generalized.md) and [the effect of correlated collision moments](correlated.md). This page describes the specialized CO₂ model.

The three runs use the same [spherical MP2/aug-cc-pVTZ force and dipole field](spherical/mp2.field) and [CCSD(T) minus MP2/aug-cc-pVDZ correction](spherical/delta.field). These are the project's own all-electron calculations at the [previously optimized geometry](spherical.md). This comparison reuses those electronic fields, calculates a new quadrupole, and regenerates the vibrational, rotational and gas-cell spectra. No measured frequencies, line strengths, pressure widths or empirical line lists enter the predictions. No search over parameters or experimental alignment was performed.

The gas is pure CO₂ with the same four isotopologues at 296.75 K, 1.02 bar and a **30.28 mm** path. Each run uses VCI with eight total basis quanta, lower and final cutoffs of three and six, thermal rotational populations, Doppler broadening, Beer–Lambert saturation and a sinc² detector response with first zero at 1 cm⁻¹. The reference is [Dammann et al. (2024), condition 1](https://backend.orbit.dtu.dk/ws/portalfiles/portal/383911439/1-s2.0-S0022407324002280-main.pdf#page=4). The path follows the [DTU instrument description](https://backend.orbit.dtu.dk/ws/portalfiles/portal/269336342/1_s2.0_S0022407322000267_main_1_.pdf#page=3).

RMS transmission errors are in percentage points of incident light. The last two columns separate the effect of rotationally dependent widths from that of the off-diagonal collision terms.

| Wavenumber window (cm⁻¹) | Uniform width | J-dependent widths | J-dependent widths + mixing |
|---|---:|---:|---:|
| Combination bands, 3500–3850 | 10.91 | **8.99** | 9.06 |
| Asymmetric stretch, 2240–2480 | 11.07 | **10.67** | 11.44 |
| Weak bands, 4600–5400 | 0.789 | **0.766** | 0.769 |
| All 19,498 samples, 1900–6600 | 3.93 | **3.49** | 3.62 |

**Line mixing improves the integrated areas of the combination pair and the asymmetric stretch, but increases RMS error in every window relative to J-dependent widths alone.** The stretch area changes from 117.39 to 124.97 to 121.43 cm⁻¹, against 120.22 measured. Mixing reduces excessive absorption in the high-frequency wing. The sharp edge remains too far to the left. The cold stretch origin is 5.32 cm⁻¹ low. The model includes no adjustable shifts. For the weak bands, mixing slightly increases the absolute area error from 0.53 to 0.55 cm⁻¹. Overall mean absolute error falls from 0.909 to 0.875 to 0.817 percentage points. See [all metrics](collisions/scores.csv) and [predicted transmissions on the reference grid](collisions/transmission.csv).

The equivalent width is the integral of 1 − T over wavenumber. It can change even though the transition dipoles and total integrated line strengths stay fixed. A saturated line center already absorbs almost everything. Redistributing some of that opacity to the less saturated regions between lines increases the total absorbed flux.

### Combination peaks at the same wavenumbers

Each row gives the percentage of incident light absorbed, 100 × (1 − T), at one sample on the experimental grid. Bold values mark each column's maximum in 3500–3850 cm⁻¹. The wavenumbers are rounded for display. The [comparison script](collision_comparison.py) prints these rows with the scores.

| Wavenumber (cm⁻¹) | Measured | Uniform width | J-dependent widths | J-dependent widths + mixing |
|---:|---:|---:|---:|---:|
| 3722.17 | 70.26% | 73.57% | **85.07%** | **85.32%** |
| 3727.47 | 81.15% | **74.68%** | 84.66% | 84.84% |
| 3729.64 | **85.54%** | 63.33% | 76.16% | 76.42% |

At the measured maximum the mixed calculation underestimates absorption by 9.12 percentage points. At its own maximum it overestimates absorption by 15.05 points. These differences use the unrounded samples. The similar maximum heights conceal the displacement.

## Why the bend has wings

For an absolute comparison with measured bend spectra at known gas columns, see [CO₂ in nitrogen](bend-cell.md). In the shape plot below, the maximum sampled **within this band** is at 670 cm⁻¹ for both traces. Each measured absorbance is divided by 0.23151954. Each calculated intensity density, including each branch, is divided by the total peak of 3.09248575 (km/mol)/(cm⁻¹). For example, at 654 cm⁻¹ the two fractions are 0.0981015 / 0.23151954 = 42.4% and 0.51777046 / 3.09248575 = 16.7%. Those percentages describe the height relative to the center. They cannot tell us the percentage of incoming light absorbed.

![Bending band and individual P, Q and R branches. The lower plot magnifies the wings.](collisions/branches.png)

Rotation is present in all three models. The [branch decomposition](collisions/bend-components.csv) uses the same **optically thin** 296 K, 8 cm⁻¹ Gaussian convention as the [earlier NIST/EPA shape comparison](spherical.md). The [NIST/EPA spectrum](https://webbook.nist.gov/cgi/cbook.cgi?ID=C124389&Index=0&Type=IR-SPEC) lacks a gas column for this comparison. Both traces are independently peak-normalized. The branch curves share one common calculated normalization.

* At 670 cm⁻¹ the Q branch (ΔJ = 0) supplies 92.6% of the computed peak. Across 560–740 cm⁻¹ its [integrated share](collisions/bend-areas.csv) is only 49.8%. The P and R branches (ΔJ = −1 and +1) spread the remaining 21.6% and 28.7% across many lines. The bend fundamental alone supplies about 89% of the calculated absorption at 654 cm⁻¹ and 91% at 682 cm⁻¹.
* The symmetric stretch does contribute farther away. About 7.13% of the main isotopologue is in the first excited bend at 296 K. From there it can reach two levels where the symmetric stretch and the bending overtone mix by Fermi resonance. The [calculated hot-band origins](collisions/bend-dyad.csv) are 616.74 and 723.33 cm⁻¹. The upper states have 55.2% and 42.2% symmetric-stretch character. Ground-state intensities to them vanish to numerical precision. Together the hot bands supply 3.16% of the area and most of the calculated absorption near 618 and 722 cm⁻¹. This vibrational mixing is distinct from collision-induced line mixing.
* The normalized wings are weaker than in the NIST trace. The DTU measurement starts at 1900 cm⁻¹. The [separate gas-cell prediction for the bend](collisions/bend-cell.csv) extends the same 30.28 mm conditions to 560–740 cm⁻¹. The mixed calculation absorbs 91.6% at 650 cm⁻¹ and 99.2% at 668.96 cm⁻¹. Saturation can make the shoulders much more prominent. Those numbers do not establish the NIST conditions.

## Collision calculation

This is an approximate, parameter-free semiclassical self-collision model. Its numerical inputs come from project calculations and physical constants. The model assumptions are significant, especially for transfer of optical coherence.

1. **Capture.** The [spherical TDHF calculation](spherical/dispersion.csv) gives an isotropic C₆ of 142.5328222 atomic units. For relative kinetic energy E, trajectories inside the classical capture area 3π(C₆/4E)^(1/3) lose phase completely. Maxwell averaging gives the original 0.05615463 cm⁻¹/atm half-width at 296.75 K.
2. **Quadrupole.** The [new calculation](Quadrupole.h) evaluates q = z² − (x²+y²)/2 from Gaussian overlaps with raised Cartesian powers, then transforms to spherical orbitals. It perturbs the electronic Hamiltonian by −λq and adds the nuclear contribution. Four independent MP2 calculations at λ = ±10⁻⁵ and ±2×10⁻⁵ give [Θ = −3.07435746 ea₀²](collisions/quadrupole.csv). The inner two-point result differs by 6.7×10⁻⁸ ea₀².
3. **Rotational transfer.** [The collision solver](../../HartreeFock/CO2Collisions.cpp) integrates noncaptured, straight trajectories of speed v and impact parameter b. It uses the orientation-averaged quadrupole–quadrupole interaction with squared scale (14/5)Θ⁴/R¹⁰. The time-dependent rank-four field supplies the Fourier power at x = |ΔE|b/(ℏv), including both rotors' rotational energy changes. The rank-two angular weights resolve J and |ℓ|. The partner population uses even J with ΔJ = 0, ±2. Each isotope uses its computed ground rotational constant for both partners, with the same mean CO₂ reduced mass and interaction constants. Each optical state can transfer to J ± 2. At each trajectory a total Born probability s is replaced by 1 − exp(−s), apportioned by channel. Excess transfer in one direction is reduced as needed to enforce thermal detailed balance. This closure limits strong encounters without experimental calibration. A [calculated R-branch half-width](collisions/widths.csv) is 0.1193 cm⁻¹/atm at J = 0, 0.1099 at J = 20 and 0.0648 at J = 60.
4. **Coupled line shape.** Each diagonal width is the capture contribution plus half the sum of the upper and lower rotational loss rates. Within each isotope, vibrational pair, parity and P, Q or R branch we couple neighboring J → J+2 lines. We assume fully correlated allowed jumps, using the negative fourth root of the product of the upper and lower forward and reverse rates in the symmetric relaxation matrix W. This is a maximal-coherence approximation. It preserves positive damping. [The solver](../../HartreeFock/InfraredPoles.cpp) diagonalizes diag(ν) − i p W within all 28,574 connected blocks. For eigenvector matrix $V$ and vector $d$ of square roots of input strengths, the residues are the products of corresponding entries of $d^T V$ and $V^{-1}d$. A pivoted solve computes $V^{-1}d$ even when nearly coincident poles spoil numerical orthogonality. The residues sum to the original strength of each block. [The detector model](../../HartreeFock/InfraredMeasurement.cpp) includes the dispersive part of each complex Voigt profile, uses each pole's frequency for Doppler broadening, sums all opacities, applies saturation, then convolves the transmitted signal.

The [relaxation-matrix literature](https://pubmed.ncbi.nlm.nih.gov/26429017/) treats more angular couplings. This implementation omits exchange repulsion, anisotropic dispersion, trajectory deflection outside capture, transfer between branches and bands, vibrational dependence of the pair interaction, pressure shifts and velocity-changing collisions. A full two-molecule scattering calculation could test the assumed transfer of coherence. The present agreement in integrated area is insufficient to validate those approximations.

## Desktop workflow and checks

In **Computation → Structure and spectroscopy**, choose **CO2 preset**. In **IR options** leave **Calculated CO2 widths** on and **N2 balance gas** off. Enable **J-dependent widths** and optionally **Line mixing**, then **OK → Calculate**. Both additional controls default to off for comparison with the previous spectrum. Change either setting and use **Replot** to keep the electronic fields. Use **Range** values of `3500, 3850`, `2240, 2480` or `560, 740`. Uncheck **Use saved fields** to redo the expensive electronic calculation.

**Jobs → Auto** limits concurrency by the available CPUs, work count and estimated free memory. Choose 1 to run serially. The dialog reports elapsed time and completion of the current stage. A visible earlier chart is marked as a previous result. Each bond-optimization iteration has five energies. Coincident displacements are evaluated once, leaving 23 distinct MP2 samples, 23 correction energies and 36 signed-field correction energies after optimization. Cancellation keeps the last completed result. See the [progress guide](../../VIBRATIONS.md#progress-and-parallel-calculations).

The [collision tests](../../HartreeFock/CO2CollisionTests.cpp) check detailed balance, positive relaxation matrices, intensity conservation, branch isolation, zero pressure and comparison to a direct two-line inverse. Doubling both collision quadrature orders from 32 to 64 changes the tabulated R widths by at most 2.51×10⁻⁷ cm⁻¹/atm. Halving the transmission step to 0.01 cm⁻¹ changes the detector transmission by less than 2×10⁻⁷. The desktop mixed prediction and independent Fourier convolution of the CLI opacity agree to 2.5×10⁻¹⁰.

Follow the [build instructions](README.md#reproduce-from-the-saved-calculations) and [experimental download instructions](triple-zeta.md#numerical-checks-and-reproduction). From the repository root with NumPy and gnuplot installed, use the commands below. The quadrupole command independently regenerates the value compiled into the collision solver for this basis and geometry. Use the [electronic reproduction steps](spherical.md#checks-and-reproducibility) to regenerate the MP2 and correction fields.

```powershell
cmake --build obj/co2-build --config Release --target hartreefock_co2 hartreefock_boundary_tests
ctest --test-dir obj/co2-build -C Release --output-on-failure
$exe = './obj/co2-build/examples/co2/Release/hartreefock_co2.exe'
& $exe quadrupole HartreeFock/aug-cc-pvtz.1.nw examples/co2/spherical/optimization.csv.minimum obj/quadrupole.csv --spherical
python -B examples/co2/collision_comparison.py $exe obj/jqsrt-co2.zip obj/co2-collisions --dest obj/co2-collisions/results --jcamp obj/co2-nist.jdx
```
