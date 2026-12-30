# CO₂ transmission through the DTU gas cell

This study uses Cartesian aug-cc-pVDZ for the MP2 field and the TDHF collision estimate. [The spherical comparison](spherical.md) repeats the measurement with spherical aug-cc-pVTZ and a larger correction basis.

**With an assumed 30.28 mm gas path, MP2 reproduces the integrated absorption of the asymmetric stretch to within 3%.** The two combination bands absorb too little overall and appear at lower frequencies than observed. The small-basis CCSD(T) corrections increase the transmission errors in both regions.

![Measured fraction of light absorbed in pure carbon dioxide and two calculations on the same absolute scale](cell-comparison.png)

## What was measured

[Dammann et al. (2024), section 2.1, Table 1, condition 1 and Fig. 3](https://doi.org/10.1016/j.jqsrt.2024.109121) measured gas transmission at DTU. The [supplementary data](https://ars.els-cdn.com/content/image/1-s2.0-S0022407324002280-mmc1.zip) contain the measured trace in `Dammann2024_DTU_CHEC_HTPGC_transmissivity_spectrum_1.txt`. The paper's separate HITEMP calculations play no part in this comparison.

**The sources disagree about the optical path.** Dammann et al. give 30.28 cm and identify the DTU cell by reference 20. The [original cell design, Christiansen et al. (2016), section 2 and Fig. 1](https://backend.orbit.dtu.dk/ws/portalfiles/portal/125120884/605209_DTU_PhD_Thomine_samlet_enkeltsider_PhD_thesis_fra_trykkeri.pdf#page=95) shows 30.28 **mm** between the sapphire windows and reports a gas path of 30.3 ± 0.1 mm. Another DTU study gives the same effective absorption path of 30.28 mm. [Westlye et al. (2022), section 2.1](https://backend.orbit.dtu.dk/ws/portalfiles/portal/269336342/1_s2.0_S0022407322000267_main_1_.pdf#page=3)

We assume the 2024 experiment used the documented cell dimensions. That inference gives one tenth the column used in the earlier calculation. It leaves the pressure, collision width and molecular line strengths unchanged. The path comes from the hardware description and was never optimized against the transmission.

The **optical path** is the distance light travels through gas, here the gap between the inner window faces. Pressure and temperature give the ideal-gas number density \(n = P/(k_B T)\), about 2.490 × 10²⁵ molecules/m³. The same gas can occupy a cell of any length. To infer the length independently one would need, for example, a separate measurement of column density \(N\) and then use \(L = N/n\).

The **molecular mean free path** is a different distance. To estimate it, divide the mean molecular speed by the frequency of encounters per molecule. [CSU East Bay, Molecular collisions and mean free path](https://chemistry.csueastbay.edu/~pfleming/chem/351/chap02/mean_free_path.htm) The collision model below gives 377.84 m/s and 1.062 × 10¹⁰ captures per second, or about **36 nm between captures**. This depends on the assumed cross section. A transport mean free path can differ. This value never enters the optical column.

| Quantity | Value used |
|---|---|
| Gas | Nominally 100% CO₂, 99.998% purity, natural isotopic mix assumed |
| Temperature | 296.75 K |
| Total pressure | 1.02 bar, or 1.00666 atm |
| Assumed optical path | 30.28 mm (3.028 cm) |
| CO₂ column, ideal gas | 0.0001251789 mol/cm², or 7.53845 × 10¹⁹ molecules/cm² |
| Instrument | Agilent Cary 660 FTIR, 1 cm⁻¹ resolution, triangular apodization |
| Published range | 1900–6600 cm⁻¹, sample spacing about 0.24106 cm⁻¹ |

Use the **recorded** pressure and temperature. The nominal targets were 1 bar and 296.15 K. The measurement misses the 667 cm⁻¹ bend, which is assessed independently below. The file has 19,500 samples including one just outside each end. The full-range statistics use the 19,498 inside the stated interval.

## Absolute errors and saturation

The plots show 100 × (1 − transmission). The RMS errors are percentage points of incident light. All samples in the two [previous comparison windows](basis-study.md) count, including small excursions above unit transmission. No baseline subtraction, peak normalization, frequency adjustment, intensity calibration or optimization against the trace was applied. The earlier NIST scores used a different experiment and a different normalization.

| Gas model | Stretch, 2240–2480 cm⁻¹ | Combinations, 3500–3850 cm⁻¹ |
|---|---:|---:|
| MP2 with Doppler broadening alone | 59.84 | 34.61 |
| MP2 with collisions | 6.92 | 27.51 |
| MP2 + ΔCCSD(T) / 6-31G\* with collisions | 46.33 | 37.30 |
| MP2 + ΔCCSD(T) / 6-31+G\* with collisions | 44.09 | 37.38 |

All three electronic models start with MP2/aug-cc-pVDZ. Both Δ terms mean CCSD(T) minus MP2 evaluated in the indicated correction basis. Each model retains its own calculated energies and dipoles throughout.

![Effect of adding collisions at fixed column, temperature and electronic structure](cell-pressure.png)

At this column, individual lines can absorb nearly all light at their centers. Broadening then moves opacity into the gaps between lines, where more light can still be absorbed. In the stretch window, the maximum MP2 absorption after the instrument response rises from **23.9% to 99.8%** when collisions are included. The measured maximum is essentially 100%. A flat top hides errors in the position and strength of the band.

The equivalent width is the integral of the absorbed fraction over wavenumber. In the stretch window it is **120.22 cm⁻¹ measured** and **116.64 cm⁻¹ for MP2**. In the combination window the corresponding values are **83.62 and 61.51 cm⁻¹**. Each integral runs between the first and last samples in the window. An integral alone misses errors in position. For instance, the diffuse correction brings the combination equivalent width closer to the measurement at 68.59 cm⁻¹, yet increases the RMS error as both bands move farther from their observed frequencies.

MP2 underestimates absorption on the low-frequency side of the stretch and overestimates it in the high-frequency wing. The untruncated Voigt profiles extend the impact approximation far from each line center. The authors also identified strong wing sensitivity in their comparison of line shapes in [section 3.1](https://www.sciencedirect.com/science/article/pii/S0022407324002280). Our model omits line mixing, pressure shifts, speed dependence, finite collision duration and state-specific widths. Errors in the electronic potential and dipole can also affect the apparent absorption.

## Why the bend is low

The [NIST CCCBDB](https://cccbdb.nist.gov/exp2x.asp?casno=124389&charge=0) gives a rounded spectroscopic harmonic bend of 672 cm⁻¹. The [NIST gas-phase fundamental](https://webbook.nist.gov/cgi/cbook.cgi?ID=B4000020&Mask=800) is 667.38 cm⁻¹. These numbers serve as independent checks only. The harmonic frequency measures the local curvature of the potential in mass-weighted coordinates. The fundamental also includes the anharmonic motion and coupling to other modes.

| Model for ¹²C¹⁶O₂ | Harmonic bend | Anharmonic change | Fundamental | Error |
|---|---:|---:|---:|---:|
| MP2 | 664.80 | −5.77 | 659.04 | −8.34 |
| Δ 6-31G\* | 667.70 | −6.46 | 661.24 | −6.14 |
| Δ 6-31+G\* | 665.88 | −5.33 | 660.56 | −6.82 |

All entries are in cm⁻¹. With the diffuse correction, about 6 cm⁻¹ of the 6.82 cm⁻¹ error is already present in the harmonic result. The corresponding mass-weighted curvature is about **1.8% low**, since curvature scales as frequency squared. The residual is small compared with the harmonic error. The reference harmonic value is rounded, so a precise partition would be misleading.

Geometry is a plausible contributor. For fixed masses and an angular bending force constant, the harmonic bend varies inversely with the bond length. The diffuse model gives 1.1730 Å and MP2 gives 1.1763 Å, compared with about 1.16 Å in the NIST structure. The roughly 1% length discrepancy is on the scale of the frequency discrepancy. Geometry and angular stiffness both follow from the electronic potential. This comparison alone cannot isolate their individual errors, and a spectroscopic effective length can differ from an equilibrium distance.

### How the bend enters the combination bands

Twice the bending frequency lies near the symmetric stretch. Their anharmonic coupling mixes the two motions and splits them into a pair of levels, a Fermi resonance. Adding one asymmetric stretch quantum gives another mixed pair. [NIST assignments](https://webbook.nist.gov/cgi/cbook.cgi?ID=B4000020&Mask=800) and [the tabulated ¹²C¹⁶O₂ levels, Table 1, rows 15b and 20a](https://www.mdpi.com/1420-3049/29/21/5103) give independent checks on the two pairs.

I changed only the quadratic bending coefficient by ±0.1% around each model's own equilibrium and repeated the eight-quanta VCI calculation on both sides. Both perpendicular bends changed together. Masses, geometry, higher derivatives in physical coordinates and the remaining quadratic terms stayed fixed. None of the perturbed predictions enter the plots.

| Local shift per +1 cm⁻¹ harmonic bend | MP2 | Δ 6-31+G\* |
|---|---:|---:|
| Bend fundamental | +1.007 | +1.005 |
| Asymmetric stretch | +0.021 | +0.022 |
| Lower combination | +0.983 | +0.984 |
| Upper combination | +1.113 | +1.111 |

Both bands inherit a substantial bend error. Their **separation** changes much less, by about 0.13 cm⁻¹ per 1 cm⁻¹ of harmonic bend. This local derivative tests sensitivity without adjusting any frequency to its measured value.

| Quantity in cm⁻¹ | Spectroscopic reference | MP2 | Δ 6-31+G\* |
|---|---:|---:|---:|
| Lower combination | 3612.84 | 3598.33 | 3556.51 |
| Upper combination | 3714.78 | 3682.48 | 3640.40 |
| Lower combination minus asymmetric stretch | 1263.70 | 1247.98 | 1250.17 |
| Upper combination minus asymmetric stretch | 1365.64 | 1332.14 | 1334.06 |
| Separation | 101.94 | 84.15 | 83.89 |

The term-value table uses 2349.14 cm⁻¹ for the asymmetric stretch, 0.02 cm⁻¹ below the NIST value used in the earlier report. The diffuse model's stretch is about 43 cm⁻¹ low. Even after subtracting that common contribution, the combination spacings above the stretch remain 13.53 and 31.58 cm⁻¹ low. The calculated symmetric harmonic stretch is also low, 1323.33 versus about 1351 cm⁻¹. The size of the splitting points to remaining errors in the relative level energies and their coupling. Correcting the bend alone would leave most of this discrepancy.

## Calculation and checks

1. The [CO₂ executable](main.cpp) uses the [saved electronic fields](cartesian-mp2.md#what-the-simulation-computes), thermal VCI transitions, rotational branches, four isotopologues and isotope-specific Doppler widths. The gas column is the mole fraction times pressure times path length divided by RT, converted from mol/m² to mol/cm².
2. The collision estimate uses our own TDHF polarizability at the MP2 geometry. Integrating the squared isotropic polarizability at imaginary frequencies by the [Casimir–Polder formula](https://arxiv.org/abs/cond-mat/9805352) gives C₆ = 141.497 Eₕ a₀⁶. Independent summation over all 704 singlet excitations agrees to better than one part in 10¹⁰. The oscillator strengths sum to 16.91 for 22 electrons, indicating remaining basis incompleteness.
3. This is a **simplified self-broadening model**. For a −C₆/r⁶ attraction we take the classical capture cross section at relative kinetic energy E to be 3π(C₆/4E)¹ᐟ³. See [classical capture theory, Table I](https://www.acmm.nl/molsim/han/2008/coldchemistry.pdf#page=7). We assume independent encounters and complete phase loss per capture. The half-width in cm⁻¹ is the number density times the thermal average of relative speed times cross section, divided by 2πc with c in cm/s. This gives **0.05602 cm⁻¹/atm** or **0.05639 cm⁻¹ in the cell**, shared by all lines. A ground-state dispersion coefficient alone cannot determine a state-resolved spectroscopic width. Orientation, quadrupole interactions and short-range dynamics are omitted.
4. Predefined checks at half and twice the estimated width give MP2 stretch errors of 10.32 and 6.72 percentage points, respectively, and combination errors of 27.46 and 28.92. The combination equivalent width changes substantially, from 48.96 to 75.04 cm⁻¹. The primary prediction always uses the unmodified estimate. The checks are sensitivity tests, with no width selected by its agreement with experiment.
5. The program sums Voigt optical depths before exponentiating. For an intensity density in (km/mol)/(cm⁻¹), multiply by 10⁵ cm/km and the molar column to get optical depth. [cell.py](cell.py) applies the instrument to transmission following the paper's equations 12–13. The unit-area sinc² response has its first zero 1 cm⁻¹ from the center. A zero-padded FFT convolves the absorbed fraction, taking the transmission outside the mesh as unity. The smoothed prediction is evaluated at the experimental coordinates. No experimental data are resampled or clipped.
6. Calculations span 1400–7100 cm⁻¹ in steps of 0.01 cm⁻¹. The Doppler-only control resolves line cores at 0.00025 cm⁻¹ around both bands before rebinning the absorbed flux. Halving the step changes transmission by less than 2 × 10⁻⁷ for all three main models and 7 × 10⁻⁶ across all controls. These tests check mesh spacing only. The integrated optical depth agrees with the thermal line strengths within 0.01%. No shifts in the unperturbed vibrational origins were detected.

## Reproduce

Use the [build instructions](README.md#reproduce-from-the-saved-calculations), Python 3 with NumPy and gnuplot with pngcairo. From the repository root in PowerShell, run the following. The work directory holds several hundred MB of intermediate spectra. The default is one calculation at a time.

```powershell
cmake --build obj/co2-build --config Release --target hartreefock_co2
$exe = './obj/co2-build/examples/co2/Release/hartreefock_co2.exe'
Invoke-WebRequest -Uri 'https://ars.els-cdn.com/content/image/1-s2.0-S0022407324002280-mmc1.zip' -OutFile obj/jqsrt-co2.zip
python -B examples/co2/test_cell.py
python -B examples/co2/cell.py $exe obj/jqsrt-co2.zip obj/cell-mm --jobs 2
```

The project includes [predicted transmissions in the two windows](cell-predictions.csv), [absolute scores and equivalent widths](cell-scores.csv), [bend sensitivities](cell-bend.csv) and [dispersion checks](cell-dispersion.csv). The measured samples stay in the publisher's archive. The script verifies its checksum. The `T_` columns are transmitted fractions. The `mp2_smoothed_tau` column is the linear optical depth after convolution, which can greatly exceed one and must not be interpreted as a fraction of light absorbed.
