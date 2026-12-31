# Water with the general rotational intensity correction

**The correction slightly reduces pointwise error in both windows, while the bend absorbs too little overall.** It redistributes intensity toward lower wavenumbers and changes which peak is strongest. At the measured maximum of 1508 cm⁻¹, the prediction rises from 7.88% to 8.97% absorbed. The measurement gives 18.81%.

![Measured water bend and stretches beside paired predictions using fixed and rotation-dependent transition dipoles](hw-comparison.png)

| Bend, 1200–2000 cm⁻¹ | Fixed dipoles | Herman–Wallis | Measured |
|---|---:|---:|---:|
| RMS error (percentage points) | 3.018 | 2.906 | |
| Mean absolute error (percentage points) | 1.969 | 1.922 | |
| Equivalent width (cm⁻¹) | 37.676 | 35.614 | 39.638 |
| Strongest sample (cm⁻¹) | 1627 | 1553 | 1508 |
| Absorption centroid (cm⁻¹) | 1624.22 | 1590.73 | 1606.80 |

The centroid moves past the measured value. Before saturation, the ground-to-bend line strength below the calculated origin rises from 24.48 to 31.31 km/mol. Above the origin it falls from 46.43 to 33.23 km/mol. The total drops from 70.91 to 64.53 km/mol. This helps explain why the equivalent width decreases even though the lower side gains intensity.

The peak-normalized stretch RMS error changes from 22.77 to 22.66 percentage points. Both models reproduce the highest sample at 3750 cm⁻¹, but the low-frequency side stays too weak. The [coupled water preset](coupled.md) gives smaller RMS errors for both windows, 2.21 points in the bend with the same state widths and 21.25 in the stretches.

## What changes

The [calculation](main.cpp) uses the **general** asymmetric-top rotor twice with the same equilibrium rotational constants. In the first run the transition dipoles stay fixed. In the second, the Herman–Wallis correction accounts for how rotation mixes vibrational states and changes the dipole amplitude of each rotational line. The line frequencies stay fixed. Both runs include each line’s photon energy and stimulated emission. They share the normalization calculated for the fixed dipoles, so the correction can change the total intensity of a band. A change in the position of a maximum can come entirely from changes in the relative strengths of nearby lines.

Both use the [archived MP2/aug-cc-pVTZ field](mp2.field) and the [CCSD(T)−MP2/aug-cc-pVDZ correction](delta.field), with spherical functions. The VCI calculation includes ten total quanta in the basis, five in the final states and two in the populated lower states. The permanent dipole comes from the same corrected field. For each lower vibrational state, the calculation sums the VCI probabilities of product states with an odd number of asymmetric-stretch quanta. Symmetric lower vibrations give the rotational states spin weights 1 and 3. Antisymmetric lower vibrations reverse those weights.

The [equilibrium rotational constants](geometry.csv) are 27.1894, 14.5699 and 9.4865 cm⁻¹. The [first-order response](../../HartreeFock/Anharmonic.cpp) omits mixing between vibrational levels separated by at most the largest of these constants. Near degeneracies require a coupled calculation. This comparison therefore tests the general intensity model on the water fields, even though the water preset has a separate [coupled solver](coupled.md).

The [intensity audit](hw-checks.csv) reports the omitted vibrational population, the input strength of any bands with no resolved lines, and the total strength of the resolved lines before and after removing components below 10⁻¹⁰ km/mol. All VCI bands enter the general rotor with its [automatic thermal cutoff](../../VIBRATIONS.md#rotational-structure). The program checks the area of each retained band in the fixed-dipole calculation. The final line cutoff removes less than 2.11 × 10⁻⁶ km/mol in each spectrum. The last two columns split all retained ground-to-bend lines below and above the calculated origin, before broadening.

### Vibrational basis check

The comparison above keeps the same ten-quanta basis as the other water examples. We repeated the general rotor calculation with smaller and larger complete VCI spaces. All three kept the same five-quanta final and two-quanta population cutoffs. The largest sample of the corrected bend stayed at 1553 cm⁻¹.

| Basis quanta | VCI levels | Corrected bend RMS (pp) | Bend equivalent width (cm⁻¹) | Corrected stretch RMS (pp, relative) |
|---:|---:|---:|---:|---:|
| 8 | 165 | 2.9042 | 35.6194 | 22.6400 |
| 10 | 286 | 2.9056 | 35.6144 | 22.6593 |
| 12 | 455 | 2.9068 | 35.6081 | 22.6620 |

Going from 10 to 12 changes the strength on each side of the ground-to-bend origin by less than 0.00003 km/mol. This checks the size of the vibrational space. It leaves the equilibrium rotational energies and the first-order approximation unchanged.

## Measurements

* **[Bend](hw-bend.csv)** uses the [DLR water cell](measurement.md) at 294.2 K and 3.013 mbar over 14.5677 m. Both H₂¹⁶O predictions share the same [water self widths](collisions.md), based on the ground-state rotational constants. They include Doppler broadening and saturation, with line mixing off. An 8 cm⁻¹ Gaussian acts on both predicted and measured transmission. The score uses 1 − T on the 801 integer wavenumbers from 1200 through 2000 cm⁻¹.
* **[Stretches](hw-stretch.csv)** use the [NIST/EPA spectrum](measurement.md#stretching-bands-nistepa), whose temperature, pressure and column are unknown. Both optically thin predictions assume 296 K and an 8 cm⁻¹ Gaussian. Each curve is divided by its own highest sample on the 175-point grid from 3202 through 3898 cm⁻¹. Only the shape can be compared.

No measured frequency, intensity or width enters the predictions. The [scores](hw-scores.csv) use the measured grid directly without alignment. The centroid is the first moment of the plotted curve divided by its area over that grid.

## Reproduce

Build the [water example](README.md#reproduce-from-the-command-line) and follow the [measurement extraction](measurement.md#reproduce-the-extraction) including the NIST file. Run the following in PowerShell from the repository root with NumPy and gnuplot installed.

```powershell
$exe = './build-cmake/examples/h2o/Release/hartreefock_h2o.exe'
$work = 'obj/h2o-herman-wallis'
& $exe herman-wallis HartreeFock/aug-cc-pvtz.1.nw examples/h2o $work
python -B examples/h2o/herman_wallis.py obj/h2o-data --predictions $work --dest $work
```

For the basis check, append `8` or `12` to the executable command and choose a separate output directory for each run. Run the same Python command on each directory.
