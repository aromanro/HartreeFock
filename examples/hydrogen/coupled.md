# Hydrogen fluoride with coupled rotation and vibration

The coupled calculation reduces the mean absolute position error from **6.44 to 6.12 cm⁻¹** over 21 measured lines. The mean absolute strength error increases slightly, from **1.15 to 1.21 cm⁻² atm⁻¹** over 14 lines. The [first-order model](rotational.md) already captured most of the effect of rotation on the HF transition dipole.

![HF line position and integrated strength errors for the first-order and coupled calculations](coupled.png)

The two ends of the band respond differently. At R(10), the position error falls from +9.79 to +0.20 cm⁻¹. At P(10), it rises from +3.53 to +11.98 cm⁻¹. The computed J = 0 spacing remains 3967.905 cm⁻¹ for both models. Resolving centrifugal distortion cannot correct an error in the underlying potential.

Both calculations use our [spherical CCSD/6-31+G\*\* energy and finite-field dipole curves](hf-ccsd-dipole-curve.csv) on the same 31-point grid. We populated the ground vibration of ¹H¹⁹F at 373.15 K, with unit spin weights and lower J through 13. After predicting all 27 lines, we matched the [measurements](README.md#hydrogen-fluoride-gas) by branch and lower J and used the [same ideal-gas conversion](rotational.md). The [comparison table](coupled.csv) lists strengths in cm⁻² atm⁻¹, with missing measurements left blank. No positions or strengths were adjusted to observations.

## A check against the radial solver

HF has a single stretch, so the Coriolis term vanishes. This tests centrifugal coupling and transition moments. The [water comparison](../h2o/coupled-top.md) separately tests the Coriolis term.

The [example](FluorideRotor.h) projects the exact centrifugal coefficient 1/(2μR²) and signed dipole μₑ(R) into the J = 0 radial eigenbasis. Here μ is the reduced mass and R is the internuclear distance. The [linear solver](../../HartreeFock/CoupledLinear.cpp) diagonalizes the sum of the vibrational energies and the projected coefficient multiplied by J(J+1) for each J. Both lower and upper eigenvectors enter the transition moment. The first-order control retains only diagonal rotational constants for the energies and applies the first-order response to the dipole.

The [direct radial solver](../../HartreeFock/Vibronic.cpp) instead solves the problem on the coordinate grid separately at every J. With all 29 interior basis functions, the two solvers represent the same finite Hamiltonian in different bases. We checked positions and strengths against each other on **all 27 lines**, including those without measurements. The [maximum absolute differences](coupled-convergence.csv) show why extra vibrational states matter even for the fundamental.

| Retained J = 0 states | Position (cm⁻¹) | Strength (cm⁻² atm⁻¹) |
|---:|---:|---:|
| 2 | 172.37 | 0.297 |
| 3 | 0.857 | 0.00724 |
| 5 | 0.00632 | 0.0000426 |
| 10 | 7.80 × 10⁻⁷ | 1.13 × 10⁻⁸ |
| 29 | 3.43 × 10⁻⁹ | 2.90 × 10⁻¹⁰ |

This tests contraction on a fixed grid. The high-lying box states are intermediate basis functions. Agreement with the radial calculation does not establish convergence of the electronic structure, spatial grid or a Taylor expansion of the potential.

## Reproduce

Follow the [build instructions](README.md#build-and-run-the-numerical-client) to set `$exe` and `$basis`. The first command prints the 27 predictions. The second runs the checks and creates both tables and the plot with Python 3 and gnuplot. Omit `--out` and its path to check the archived tables without plotting.

```powershell
& $exe HF $basis saved examples/hydrogen/hf-ccsd-dipole-curve.csv 373.15 --coupled 29
python -B examples/hydrogen/coupled.py $exe --out obj/hf-coupled
```
