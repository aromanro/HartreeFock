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

### Absorption spectra

Open **Computation > Absorption spectrum** for the chosen molecule or either atom. The HF settings and electron counts select a restricted or unrestricted reference for all five methods. CIS(D) and UCIS(D) use the corrected energies with the corresponding CIS or UCIS transition dipoles.

Under **Calculation limits**, set **Max states** to keep the lowest positive excitation energies, including dark states. **Cutoff (eV)** includes states at or below the given energy, regardless of the display unit. Each field defaults to 0 (unlimited). If both are set, only states meeting both limits are kept.

For CIS(D), both limits apply to the original CIS states **before** the doubles correction. This skips expensive or unstable corrections for excluded states. The corrected states can change order or move across the cutoff. The solver still diagonalizes the full CIS or TDHF matrix. For example, with water at 0.95784 angstroms and 104.508 degrees using 6-311++G**, a 16 eV cutoff selects 15 parent CIS states. A three-state limit includes the first two bright transitions and the dark state between them.

Under **Horizontal axis unit**, choose photon energy (eV or Hartree), vacuum wavelength (nm), wavenumber (cm^-1) or frequency (THz). Enter increasing limits in that unit, using 0 for either automatic limit. Switching units converts the limits and reverses them for wavelength. The automatic wavelength window stays finite around the calculated lines.

**Sticks** display the discrete oscillator strengths. **Gaussian** and **Lorentzian** display oscillator-strength density per selected axis unit. Broadening uses a fixed energy width (FWHM in eV, default 0.20 eV). The density conversion preserves the area over matching intervals. In wavelength coordinates a broadened line can be asymmetric and its maximum can shift slightly from the stick. A narrower window clips the curve without renormalizing it.

Use **Replot last** to change the axis unit, range, line shape or width while retaining the previously calculated states. Use **Calculate** to apply and save new calculation limits, geometry or method.

#### Coupled-cluster spectra

Start with **EOM-CCSD**, **Max states = 5** and a small basis. For a quick open-shell example, use Li with STO-3G and request 3 states. The three degenerate components contribute to one stick. Increasing the state count can reveal dark states and higher bands. A count that splits a degenerate multiplet gives only part of its total intensity.

* **EOM-CCSD** solves the ground-state CCSD equations, then the left and right excitation equations and the ground-state Lambda equations. Oscillator strengths use the product of the two transition moments. The restricted calculation selects singlets. The unrestricted calculation keeps the spin-conserving sector, which can include states with different total spin.
* **EOM-CCSD(T)(a)*** adds the [Matthews–Stanton triples correction](https://doi.org/10.1063/1.4962910). Both limits select the relaxed parent roots before the final energy shift. The program sorts the shifted lines by photon energy. **SD dipoles** means the dipoles use the relaxed singles and doubles amplitudes and vectors. The final photon energy enters the oscillator strength. Explicit triples contributions to the transition moments are omitted. For fewer than three electrons or three virtual spin orbitals the two EOM methods coincide.

The solver correlates all electrons. It uses dense diagonalization for small problems and a matrix-free non-Hermitian Davidson solver for selected roots in larger spaces. An energy cutoff alone can require successive searches. Requesting all states is practical only for small systems. The solver rejects requests exceeding 1,024 roots or its workspace limits. Reducing the state count helps the eigensolver. A ground-state workspace error requires a smaller basis. Complex roots, nonpositive excitation energies, appreciably negative dipole strengths and near-singular triples denominators produce error messages.

For code using the numerical library, include `EOMCCSD.h` and keep the converged HF object alive for cancellation.

```cpp
HartreeFock::EOMCCSD eom(hf); // RestrictedHartreeFock or UnrestrictedHartreeFock
auto sd = eom.spectrum({5, 0.});
auto triples = eom.spectrum({5, 0.}, true);
```

The numerical boundary tests cover H₂⁺, H₂, Li and water. The CTest case `hartreefock_eom_chplus` compares bright and dark CH⁺ transitions against [CCpy's all-electron Olsen-basis reference](https://github.com/piecuch-group/ccpy/blob/1acfa2c97/tests/chplus/test_eomccsdtastar_chplus.py). To run that case directly, pass `sto3g.txt --eom-chplus` to the numerical test executable. The CH⁺ test supplies its own basis.

### Bond length scans

Set the range in **Computation > Options > Molecule**. The minimum may be zero and the maximum must be greater than the minimum. The chart always starts at zero. Calculations include both endpoints except at zero separation, where the nuclei coincide. For example, 80 intervals from 0 to 2 angstroms give 80 calculated distances from 0.025 to 2 angstroms. A positive minimum includes the starting point and gives 81 distances.

### HOW TO COMPUTE

Here are some things about usage:

Using the classes should be easy. Here is how to grab some atoms from the 'basis':

```c++
	Systems::AtomWithShells H1, H2, O, N, C, He, Li, Ne, Ar;

	for (auto &atom : basis.atoms)
	{
		if (atom.Z == 1) H1 = H2 = atom;
		else if (atom.Z == 2) He = atom;
		else if (atom.Z == 3) Li = atom;
		else if (atom.Z == 8) O = atom;
		else if (atom.Z == 6) C = atom;
		else if (atom.Z == 7) N = atom;
		else if (atom.Z == 10) Ne = atom;
		else if (atom.Z == 18) Ar = atom;
	}
```

Here is how to set the H2O molecule with the coordinates from the 'Mathematica Journal' (referenced in the code):

```c++
	H1.position.X = H2.position.X = O.position.X = 0;

	H1.position.Y = 1.43233673;
	H1.position.Z = -0.96104039;
	H2.position.Y = -1.43233673;
	H2.position.Z = -0.96104039;

	O.position.Y = 0;
	O.position.Z = 0.24026010;

	Systems::Molecule H2O;

	H2O.atoms.push_back(H1);
	H2O.atoms.push_back(H2);
	H2O.atoms.push_back(O);

	H2O.Init();
  ```
  
  And here is how you calculate:
  
  ```c++
  
  HartreeFock::RestrictedHartreeFock HartreeFockAlgorithm;
  HartreeFockAlgorithm.alpha = 0.5;
  HartreeFockAlgorithm.initGuess = 0;
  
  HartreeFockAlgorithm.Init(&H2O);
  double result = HartreeFockAlgorithm.Calculate();
  ```
  
You can do computation for a single atom, too, for now by putting it into a dummy molecule with a single atom in it. For example for He:

```c++
  Systems::Molecule Heatom;
  Heatom.atoms.push_back(He);
  Heatom.Init();
```

### LATEST ADDITIONS

I added more basis sets, it's not limited to STO-nG. 
While doing that, I found and fixed a bug in the integrals repository that manifested for orbitals having L > 1.
Now it seems to work fine.

Basis sets added:
- Split valence orbitals: 3-21G, 6-21G, 6-31G
- Besides 'split valence', polarization on heavy atoms: 6-31G*
- 'Split valence', polarization on heavy atoms and hydrogen and diffusion functions on heavy atoms: 6-31+G**

Under **Computation > Options > Molecule**, choose the atoms first. Both atom lists include all elements available in the loaded files. **Basis set** shows only sets that cover both selected elements, even for an isolated-atom spectrum. For example, choose Li and Na to make all three of the newer augmented sets available. The preview shows the selected basis's element coverage and Cartesian function count.

Changing an atom keeps the current basis when possible. If a core–valence or doubly augmented set becomes incompatible, the dialog first tries the corresponding aug-cc-pVDZ or aug-cc-pVTZ. Otherwise it prefers STO-6G and then the first compatible set. If none covers the pair, change an atom before applying. **Apply** or **OK** saves the selection for bond scans and new spectrum calculations. **Replot last** keeps the original calculation.

The augmented basis sets come from the [Basis Set Exchange](https://www.basissetexchange.org/). The core–valence sets start at lithium, so they are unavailable for molecules containing hydrogen.

| Basis set | Elements | Cartesian functions per Li | Per Na | H2O total |
| --- | --- | ---: | ---: | ---: |
| [aug-cc-pVDZ, version 1](https://www.basissetexchange.org/api/basis/aug-cc-pvdz/format/nwchem/?version=1) | H–Ar, Sc–Kr | 25 | 29 | 43 |
| [aug-cc-pVTZ, version 1](https://www.basissetexchange.org/api/basis/aug-cc-pvtz/format/nwchem/?version=1) | H–Ar, Sc–Kr | 55 | 59 | 105 |
| [aug-cc-pCVDZ, version 0](https://www.basissetexchange.org/api/basis/aug-cc-pcvdz/format/nwchem/?version=0) | Li–Ar | 29 | 39 | — |
| [aug-cc-pCVTZ, version 0](https://www.basissetexchange.org/api/basis/aug-cc-pcvtz/format/nwchem/?version=0) | Li–Ar | 69 | 89 | — |

The following choices cover H, He and B through Ne.

| Basis set | Cartesian functions per H or He | Per B through Ne | H2O total |
| --- | ---: | ---: | ---: |
| [d-aug-cc-pVDZ, version 0](https://www.basissetexchange.org/api/basis/d-aug-cc-pvdz/format/nwchem/?version=0) | 13 | 35 | 61 |
| d-aug-cc-pVDZ + 1 diffuse layer | 17 | 45 | 79 |
| d-aug-cc-pVDZ + 2 diffuse layers | 21 | 55 | 97 |
| [d-aug-cc-pVTZ, version 0](https://www.basissetexchange.org/api/basis/d-aug-cc-pvtz/format/nwchem/?version=0) | 35 | 75 | 145 |

The two extra-layer choices extend d-aug-cc-pVDZ for spatially diffuse excited states. They were generated with the [Basis Set Exchange Python API](https://molssi-bse.github.io/basis_set_exchange/developer_api.html) v0.12 using `get_basis("d-aug-cc-pVDZ", version=0, fmt="nwchem", augment_diffuse=n)` with `n=1` or `2`. Each layer adds one shell per angular momentum already present. The files are included with the application.

**Auto diffuse** in the Molecule page adds one to four layers to the selected file. It defaults to **Off**. Select **d-aug-cc-pVDZ** with **1 layer** or **2 layers** to reproduce the corresponding bundled extension. Selecting an extended file and turning on Auto diffuse adds further layers. The preview shows the added function count per atom and updates the molecular total. For restricted molecular spectra it also estimates the spin-orbital tensor size when it exceeds 1 MiB. Integral caches and other data require additional memory.

For each element and angular momentum, the generator takes the two smallest distinct exponents `a < b`. Both must occur as uncontracted functions. Layer `k` uses `a * (a / b)^k`, with the same seven significant digits as the BSE export. The generator treats S and P in combined SP shells separately and skips ineligible channels. A molecule can have extra functions on just one element. If no shells qualify for the calculation, choose another basis or switch Auto diffuse off.

The setting is saved and applies to new atomic and molecular spectra, bond scans and the isolated atoms used for binding energies. **Replot last** reuses the original spectrum. To use the separate 6-311++G** isolated hydrogen preset, turn Auto diffuse off.

Start with small systems when using d-aug-cc-pVTZ. The integral transformation uses compact storage. The coupled-cluster methods need additional integrals and amplitude arrays that grow rapidly with basis size. A state limit does not reduce those allocations.

For additional orbital bases, choose **NWChem** at the Basis Set Exchange and select the elements you need. `Chemistry::Basis::Load` reads general contractions directly. Each coefficient column in an S through H shell defines a separate contraction over the shared exponents. In an SP shell the two columns describe the S and P functions. Leave **Uncontract General** off.

The program uses Cartesian functions even when the file specifies `SPHERICAL`. For example, it creates six Cartesian d functions. Choose all-electron data without effective core potentials. To add a set, place its `.nw` file in `HartreeFock/` and append an entry to `HartreeFock/BasisSets.h`. Keep the existing order to preserve saved selections. The Visual Studio build copies the basis data next to the executable.

### Tutorials from Crawford Group

Most of those are already implemented:

https://github.com/CrawfordGroup/ProgrammingProjects

Projects for MP2, DIIS, CCSD(T), CIS and TDHF/RPA are implemented.
DIIS, MP2, CIS and TDHF are implemented for both the restricted and unrestricted methods.
The absorption spectrum supports CIS, TDHF, CIS(D), EOM-CCSD and EOM-CCSD(T)(a)* for both references.

Projects 1 and 2 are not implemented here, maybe I'll add a python workbook for those in the python repository, 3 was already implemented obviously before finding this.
Project 7 is also not implemented, also 9 and 13.

