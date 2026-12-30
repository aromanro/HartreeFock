# Experimental water-vapor spectra

The bend has a measured gas column, so we can compare **absolute transmission**. The stretching bands come from a different experiment that supports a **relative shape** comparison only.

## Bend, 1200–2000 cm⁻¹

Christian Röske, Manfred Birk and Georg Wagner (DLR, 2024) published [*Database for water self-continuum measurements in the infrared atmospheric window and ν₂ region*, v1](https://doi.org/10.5281/zenodo.14756766) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We use the measured transmission from the ZIP file, separate from the fitted line parameters and continuum coefficients. The processing below smooths and resamples the authors' data.

Measurement 4 has the smallest water column in the 294.2 K series. Its conditions come from `4_FTS_H2O_trans_294.2_3.013_14.5677_info.dat` in the [measurement archive](https://zenodo.org/records/14756766/files/H2O_measurements_700-2000cm-1.zip?download=1).

| Quantity | Value |
|---|---:|
| Gas | H₂O, self-broadened |
| Temperature | 294.2 K |
| H₂O partial pressure and total pressure | 3.013 mbar (301.3 Pa) |
| Absorption path | 14.5677 m |
| Ideal-gas column, pL/(RT) | 1.79437524 × 10⁻⁴ mol/cm² |
| Bruker 125HR nominal resolution | 0.003 cm⁻¹ |

The authors' README describes corrections for the wavenumber scale, detector nonlinearity and thermal emission. It also notes possible CO₂ contamination below 0.1% by volume in some measurements. It does not specify which spectra contain traces.

The original `.asc` file contains 1,433,676 pairs of wavenumber in cm⁻¹ and fractional transmission. [The extraction script](measurement.py) integrates these samples against a Gaussian with a full width at half maximum of **8 cm⁻¹**. This additional smoothing lets us compare the envelope despite small shifts of very narrow lines. For a prediction at the same resolution, apply the Gaussian to the transmitted light **after** Beer–Lambert attenuation.

For each integer wavenumber from 1200 to 2000 cm⁻¹, the script integrates over ±24 cm⁻¹ using trapezoidal weights on the original grid and divides by the integrated Gaussian weight. The file extends to 2024.999 cm⁻¹, providing the upper margin. There is no baseline adjustment, clipping, frequency shift or peak scaling. Noise can give transmission slightly above unity.

As a check, the largest smoothed absorbed fraction, 100 × (1 − T), is **18.812% at 1508 cm⁻¹**. The trapezoidal integral of 1 − T over the 801 output samples is **39.6382 cm⁻¹**.

## Stretching bands, NIST/EPA

The [NIST Chemistry WebBook gas-phase water spectrum](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7732185&Index=0&Type=IR-SPEC) was recorded by Sadtler Research Labs for the US EPA. The [NIST/EPA database description](https://www.nist.gov/srd/nist-standard-reference-database-35) gives an 8 cm⁻¹ resolution for the processed collection and warns of possible artifacts above 3900 cm⁻¹. The water record lacks the temperature, pressure and column needed to predict absolute absorbance for that experiment.

The optional extraction retains all 192 samples from 3202 to 3966 cm⁻¹ at the original 4 cm⁻¹ spacing. It applies the JCAMP scale factor and leaves the absorbance unsmoothed. For a shape comparison, restrict the window to 3200–3900 cm⁻¹. The largest absorbance there is 0.578566 at 3750 cm⁻¹. The right edge of the archive cuts through the band.

## Reproduce the extraction

From the repository root with Python 3 and NumPy installed, run the following command.

```powershell
python -B examples/h2o/measurement.py obj/h2o-data
```

The script downloads and caches only the two ZIP entries for measurement 4 (10.6 MB). It checks SHA-256 digests of the spectrum and condition file. If the server does not support partial downloads, download the [full ZIP](https://zenodo.org/records/14756766/files/H2O_measurements_700-2000cm-1.zip?download=1) and add `--archive path/to/H2O_measurements_700-2000cm-1.zip`.

To include the separate NIST/EPA reference, use the following commands.

```powershell
curl.exe -fsSL 'https://webbook.nist.gov/cgi/cbook.cgi?Index=0&JCAMP=C7732185&Type=IR' -o obj/h2o-data/h2o-nist.jdx
python -B examples/h2o/measurement.py obj/h2o-data --nist obj/h2o-data/h2o-nist.jdx
```

The outputs in `obj/h2o-data` are `bend.csv` (`cm_inv,T`) and, with `--nist`, `stretch.csv` (`cm_inv,absorbance`). The source spectra stay in the local working directory.

## Score and plot the saved predictions

With both references extracted and gnuplot on the search path, run

```powershell
python -B examples/h2o/compare.py obj/h2o-data
```

[The comparison script](compare.py) reads the predictions in `examples/h2o` and writes `scores.csv` and `comparison.png` there. Use `--predictions DIR` and `--dest DIR` to change those directories. Each panel compares the original sample positions, without aligning peaks or interpolating. The bend uses rotational-state-dependent water self widths and line mixing for each electronic model. [Separate plots](collisions.md) isolate both effects. The corrected calculation adds the difference between CCSD(T) and MP2 in aug-cc-pVDZ to the MP2/aug-cc-pVTZ calculation. Both basis sets use spherical functions.

For the bend, each trace is the fraction of light absorbed, 1 − T. For the stretches, the measured absorbance and each computed optically thin intensity are divided by their own maximum over the same 175 points from 3202 to 3898 cm⁻¹. The RMS and mean absolute errors use percentage points of these scales. The area columns give the trapezoidal integrals of the fractions over wavenumber. Only the bend area is an absolute equivalent width. The last column evaluates the prediction at the **measured** maximum, which can differ from the prediction's own maximum.
