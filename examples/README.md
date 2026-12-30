# Spectroscopy examples

The examples use the project's numerical library. The reference spectra and line lists enter the comparison after the electronic and spectroscopic calculations.

| Example | What to compare | CMake target |
|---|---|---|
| [CO₂ infrared spectrum](co2/README.md) | Spherical and Cartesian band positions, rotational structure, pressure broadening and line mixing | `hartreefock_co2` |
| [CO₂ in nitrogen](co2/bend-cell.md) | Absolute transmission through three gas mixtures and the bending-band shoulders | `hartreefock_co2` and `hartreefock_co2_n2` |
| [Hydrogen fluoride and atomic hydrogen](hydrogen/README.md) | Rotationally resolved infrared absorption and five Lyman groups in both conventions | `hartreefock_hydrogen` |
| [Early Cartesian CO₂ study](co2/cartesian/README.md) | RHF and MP2, symmetry-reduced and general force fields, rigid-rotor contours | `hartreefock_co2_baseline` |

## Build and check

From the repository root, use a Windows x64 developer shell with the [numerical library prerequisites](../BUILDING.md#cmake-and-ctest). Adjust the Eigen directory as needed. The example targets are opt-in.

```powershell
cmake -S . -B obj/co2-build -A x64 -DEIGEN3_INCLUDE_DIR=C:/LIBs/eigen
cmake --build obj/co2-build --config Release --target hartreefock_co2 hartreefock_co2_n2 hartreefock_hydrogen hartreefock_co2_baseline
python -B examples/co2/test_angular.py obj/co2-build/examples/co2/Release/hartreefock_co2.exe
python -B examples/hydrogen/check.py obj/co2-build/examples/hydrogen/Release/hartreefock_hydrogen.exe --jobs 4
```

These checks need the Python standard library and no downloads. The CO₂ check reuses saved electronic fields. The H and HF check recalculates both angular conventions. The individual guides describe how to regenerate the spectra and where to obtain the experimental data for each figure.

For fresh calculations, use `--spherical` or `--cartesian` to make the convention explicit. The main CO₂ client retains its historical Cartesian default. The H and HF client follows the basis file. The nitrogen partner uses spherical functions. Each saved force field or potential curve already fixes the electronic calculation.
