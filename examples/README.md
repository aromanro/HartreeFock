# Spectroscopy examples

The examples use the project's numerical library. The reference spectra and line lists enter the comparison after the electronic and spectroscopic calculations.

| Example | What to compare | CMake target |
|---|---|---|
| [Water vapor infrared spectrum](h2o/README.md) | [Coupled bend and stretches](h2o/coupled-top.md), [deuterated water](h2o/isotopes.md), [pressure broadening and line mixing](h2o/collisions.md) | `hartreefock_h2o` |
| [CO₂ infrared spectrum](co2/README.md) | Spherical and Cartesian band positions, [coupled rotation and vibration](co2/coupled.md), pressure broadening and line mixing | `hartreefock_co2` |
| [CO₂ in nitrogen](co2/bend-cell.md) | Absolute transmission through three gas mixtures and the bending-band shoulders | `hartreefock_co2` and `hartreefock_co2_n2` |
| Correlated collision moments | [CO₂ and N₂](co2/correlated.md) and [water vapor](h2o/correlated.md) with RHF, MP2 and CCSD(T)-corrected moments on the same optical lines | `hartreefock_co2_response`, `hartreefock_co2` and `hartreefock_h2o` |
| [Hydrogen fluoride and atomic hydrogen](hydrogen/README.md) | [HF coupled lines](hydrogen/coupled.md), [absolute intensities](hydrogen/rotational.md) and five Lyman groups with a fixed or moving proton | `hartreefock_hydrogen` |
| [Early Cartesian CO₂ study](co2/cartesian/README.md) | RHF and MP2, symmetry-reduced and general force fields, rigid-rotor contours | `hartreefock_co2_baseline` |

## Build and check

From the repository root, use a Windows x64 developer shell with the [numerical library prerequisites](../BUILDING.md#cmake-and-ctest). Adjust the Eigen directory as needed. The example targets are opt-in.

```powershell
cmake -S . -B obj/co2-build -A x64 -DEIGEN3_INCLUDE_DIR=C:/LIBs/eigen
cmake --build obj/co2-build --config Release --target hartreefock_h2o hartreefock_co2 hartreefock_co2_n2 hartreefock_hydrogen hartreefock_co2_baseline
python -B examples/h2o/check.py obj/co2-build/examples/h2o/Release/hartreefock_h2o.exe
python -B examples/co2/test_angular.py obj/co2-build/examples/co2/Release/hartreefock_co2.exe
python -B examples/hydrogen/check.py obj/co2-build/examples/hydrogen/Release/hartreefock_hydrogen.exe --jobs 4
```

These checks use the built executables and the Python standard library without downloads. The water command verifies geometry, band origins, rotational constants, independent and coupled spectra and bend strength sums, and tests rejection of invalid files. Both H₂O and CO₂ reuse saved electronic fields. The H and HF check recalculates both angular conventions. The individual guides describe how to regenerate the spectra and where to obtain the experimental data for each figure.

For fresh calculations with the main CO₂ and H/HF clients, use `--spherical` or `--cartesian` to make the convention explicit. The main CO₂ client retains its historical Cartesian default. The H and HF client follows the basis file. The water and nitrogen partner calculations always use spherical functions. Each saved force field or potential curve already fixes the electronic calculation.
