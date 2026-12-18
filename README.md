# Flagella analysis pipeline

MATLAB and Fiji (ImageJ) scripts associated with 'Axonemal dynein contributions to flagellar beat types and waveforms' by S. Fochler, M. H. Doran, T. Beneke, J. Smith, C. Fort, B. J. Walker, A. Brown, E. Gluenz, R. J. Wheeler.

The pipeline takes high-speed videos of single swimming cells, traces the flagellum in every frame (Fiji), and measures its beat (MATLAB): frequency, waveform amplitude, curvature, wavelength, wave speed and more, each with a plain-language description and units.

> **Version used in the manuscript.** The results in the manuscript were produced with release [v1.0.0](https://github.com/Mar5bar/flagella-analysis-pipeline/releases/tag/v1.0.0) of this repository. To reproduce them, use that release, not the current version.

The MATLAB analysis was revised in 2026 for accuracy and robustness. See [CHANGELOG.md](CHANGELOG.md) for what changed and how much the numbers moved. The changes in measurements reported there come from synthetic test recordings and a small set of other recordings. They were **not** computed on the data used in the manuscript, so they say nothing directly about how the manuscript's results would change.

## Quick start

1. **Trace.** In Fiji, run `ImageJ_scripts/Flagellum_Phase_TraceRawCoords.ijm` and choose the folder of `.tif` videos (one cell per video). This creates a `<video>.tif_analysis` folder for each video containing `rawcoordinates.txt`.
2. **Set up.** Open `runAnalysis.m` in MATLAB and check the two settings at the top: the **frame rate** (frames per second) and the **spatial scale** (micrometres per pixel).
3. **Run.** Press Run and choose the same folder. Every video is analysed (in parallel if Parallel Computing Toolbox is installed).
4. **Check, then read.** For each video, look at the diagnostic plots (below) before trusting its numbers. Results for all videos are in `aggregate.csv` in the chosen folder, one row per video.

Outputs, per video (in its `.tif_analysis` folder):

| File | Contents |
| --- | --- |
| `summary.txt` | Every scalar result, one per line, with units |
| `*.png` | Diagnostic plots |
| `output.mat` | `results` (all results), `data` (intermediate arrays: angles, curvatures, shapes, spectra), `config` (settings used) |

And in the chosen folder: `aggregate.csv` (all videos; open in Excel). Every column is described, with units, in `MATLAB_scripts/outputRegistry.m`, which is the single list of outputs. In MATLAB, `T = aggregateData(folder)` returns the same table with units and descriptions attached (`T.Properties.VariableDescriptions`). `aggregateData(folder, LegacyNames=true)` uses the column names of the original pipeline, and older `output.mat` files can be aggregated alongside new ones.

## Settings

All settings, with explanations, are in `MATLAB_scripts/defaultConfig.m`. The ones that most often need attention are in `runAnalysis.m`. To change others, add them to `settings` there (any field of `defaultConfig` may be given; a misspelt name is an error, not silently ignored). The settings used are saved in each `output.mat`.

| Setting | Default | When to change it |
| --- | --- | --- |
| `frameRate` | 200 Hz | Always check. |
| `spatialScale` | 0.065 µm/px | Always check (camera pixel size / magnification). |
| `minLengthFraction` | 0.9 | Lower if the tip is often lost in tracing (more of the flagellum is excluded, fewer frames rejected). |
| `positionNoisePx` | 1 px | Expected tracing error. Raise if curvature kymographs look speckled; lower for very clean, well-resolved data. |
| `minBeatFrequencyHz` | 2 Hz | Raise if the beat frequency is reported as an implausibly slow value. |
| `numBeatsLong` | 5 | Number of beats in the "multiple beats" measures. |

## How the analysis works

For each video:

1. **Isolate the flagellum.** The Fiji trace runs from the cell's posterior, through the body, to the flagellum tip, with a width at each point. The flagellum is the part of consistent (narrow) width at the anterior end ([Walker, Ishimoto & Wheeler 2019](https://doi.org/10.1038/s41598-019-41459-9)). Its shape is smoothed by a spline that allows for `positionNoisePx` of tracing error, then translated so the flagellum base is at the origin and rotated so the body axis points along +x.
2. **Reject bad frames.** Frames where tracing failed, or where the flagellum or whole trace is much shorter than usual (below `minLengthFraction` of the typical length), are marked bad. The longest run of frames with only short gaps (up to `gapBridgeFrames`) is analysed, and the gaps are filled by interpolation in time.
3. **Describe the shape by angles.** Each frame is truncated to the same length (`minLengthFraction` × flagellum length), resampled at 200 evenly spaced points, and described by its tangent angle ψ(s, t) relative to the body axis, at arclength s from the base and time t. Curvature is ∂ψ/∂s.
4. **Find the beat frequency.** The Fourier spectrum of ψ over time, combined over the whole flagellum, is searched for its strongest peak above `minBeatFrequencyHz`. The frequency is then refined between Fourier bins by least squares. Independently, the period is found by autocorrelation of ψ in time.
5. **Measure the travelling wave.** At the beat frequency, the amplitude and phase of ψ at each point along the flagellum give the wave's amplitude and, from the slope of phase against arclength, its wavenumber, wavelength and wave speed.
6. **Measure single beats.** For every complete beat (and a representative first one), the largest bends in each direction (principal and reverse curvature, κ_P and κ_R) and the rate of change of angle at those bends (shear velocity, V_P and V_R) are recorded. The median and interquartile range over all beats without filled-in frames are reported.

## How to read the results

Angles are in radians; lengths in µm; times in s; frequencies in Hz. Key results:

| Result | Meaning |
| --- | --- |
| `isBadFile` | Too few usable frames (`minAnalysedFrames`) or too much filled in (`maxFilledFraction`). Exclude these videos. |
| `isShortFile` | Fewer than `numBeatsLong` beats recorded; "multiple beats" measures are unavailable. |
| `dominantFrequency` | Beat frequency (Hz), the main result for frequency. |
| `frequencyAutocorr`, `frequenciesAgree` | Beat frequency from autocorrelation, an independent check. `frequenciesAgree` is false if it differs from `dominantFrequency` by more than 10%: the beat is irregular or ambiguous, and the frequency-based results for that video should not be used without checking the plots. |
| `dominance` | Fraction (0–1) of the beat's variation that is at the beat frequency. Near 1: a regular beat. Below about 0.5: an irregular beat, a changing beat, or tracking problems, and frequency-based results are less meaningful. |
| `reconstructionErrorAngle` | How far the beat is from a single-frequency beat (0 = perfect). Compare `beatVsReconstructedFromDomFreqBeat.png`. |
| `dominantAmplitudeMean` | Amplitude of the beat in tangent angle (rad), averaged along the flagellum. Preferred amplitude measure: insensitive to noise. |
| `angularAmplitudeAllData` (and `...SingleBeat`, `...MultiBeat`) | Half the range of tangent angle, maximised along the flagellum. Simple, but biased upwards by noise and by occasional unusual beats (by about 10% on clean synthetic data). |
| `spatialAmplitude...` | Half the sideways range of the flagellum (µm), maximised along it. |
| `meanAngleFromBodyAxis` | Average angle of the flagellum from the body axis (rad): the asymmetry of the waveform. |
| `wavelength`, `waveSpeed` | Wavelength (µm) and wave speed (µm/s) of the travelling wave. Positive wave speed: waves travel base to tip (the usual flagellar beat); negative: tip to base (e.g. the ciliary/reverse beat of trypanosomatids). Meaningful only when `phaseLinearityRsq` is close to 1. |
| `numWavelengths` | Wavelengths along the analysed flagellum. |
| `principalCurvatureMedian`, `reverseCurvatureMedian` | Typical largest bend in each direction in one beat (rad/µm), median over beats. 1/curvature is the radius of the bend. `...IQR` gives the beat-to-beat spread. |
| `principalShearVelocityMedian`, `reverseShearVelocityMedian` | Rate of change of tangent angle at those bends (rad/s), median over beats: a proxy for the sliding rate driving each bend. |
| `principalCurvature`, `reverseCurvature`, ... (no suffix) | The same, from the first complete beat only (as in the original pipeline). |
| `flagellumLength` | Median length of the flagellum (µm). |

### Diagnostic plots

| Plot | Look for |
| --- | --- |
| `flagLengthOverTime.png`, `wholeTraceLengthOverTime.png` | A steady length. Dips are bad frames (shown) and should be few. |
| `beat.png`, `singlePeriodBeat.png` | Smooth shapes, beginning at the origin and pointing along +x, that look like the cell. |
| `curvatureKymograph.png` | Regular diagonal stripes (travelling waves), not speckle. |
| `fourierAmplitudeSpectrum.png`, `summedAmplitudeSpectrum.png` | One clear peak at the beat frequency (harmonics at 2×, 3× are normal). |
| `fourierPhaseAlongArclength.png` | A straight line for a travelling wave. |
| `beatVsReconstructedFromDomFreqBeat*.png` | Reconstructed (single-frequency) shapes close to the data. |

## Assumptions

* One cell per video, viewed so that the flagellum beats approximately in the focal plane. Out-of-plane motion appears as shortening (frames may be rejected) and as distorted shapes.
* The traced skeleton runs from the posterior, through the body, to the flagellum tip, and the flagellum is narrower than the body. If the flagellum lies alongside the body the split point can be misplaced (a warning is printed).
* The flagellum length is constant. Each frame is truncated to the same length, so the tip (by default the last 10%) is not analysed.
* The cell body is the reference frame. Angles are measured from the body axis (the direction from the posterior to the flagellum base), estimated in each frame. Rotation of the whole cell does not affect the angles, but wobble in the body axis estimate adds to them.
* The beat is periodic, with a frequency that is steady over the analysed frames. Frequency-based results (amplitude at the beat frequency, wavelength, wave speed, reconstruction) describe the average beat. Per-beat results (curvature, shear velocity, their IQR) capture beat-to-beat variation.
* The video is fast enough to resolve the beat: at least about 6 frames per beat is recommended. With fewer than 3 frames per beat, single-beat measures are not computed.

## Sources of error and accuracy

The analysis is tested on synthetic videos: travelling waves of known frequency, wavelength and amplitude, rasterised to 1-pixel skeletons and passed through the same pipeline, with dropped and truncated frames, positional noise, cell rotation and short recordings (`tests/`). Typical errors at the default settings, for a 20 µm flagellum at 0.065 µm/px and 200 frames/s:

| Quantity | Typical error | Worst case in tests |
| --- | --- | --- |
| Beat frequency (Fourier and autocorrelation) | < 0.1% | 0.4% (100 frames) |
| Flagellum length | < 1% | 0.8% |
| Mean angle from body axis | < 0.01 rad | 0.016 rad (100 frames) |
| Amplitude at beat frequency (`dominantAmplitudeMean`) | 1–5% low | 7% low (15 µm wavelength) |
| Half-range angular amplitude | 9–13% high | 13% high |
| Wavelength, wave speed | 0–5% high | 7% high (30 µm wavelength, 100 frames) |
| Principal curvature (median) | < 5% | 5% |
| Principal shear velocity (median) | 5% low | 11% low |

The main sources of error, roughly in order of importance:

* **Tracing.** Errors in the Fiji skeleton (one pixel is 65 nm at the default scale) feed directly into the shape. Their effect is controlled by `positionNoisePx`. Smoothing more (higher value) suppresses noise but flattens tight bends, lowering curvature and amplitude and lengthening wavelength. Smoothing less lets noise into curvature. Curvature and shear velocity are the most sensitive results, because they are derivatives of the shape.
* **The ends of the flagellum.** The tangent angle is least accurate near the base, where the body–flagellum split is detected, and at the truncated tip. Wavelength, wave speed and maximum angular amplitudes therefore exclude 10% at each end (`endMargin`).
* **Body axis.** The angle reference is estimated from the trace in each frame. Jitter in it adds to every angle and amplitude. `bodyAxisSmoothingFrames` can smooth it if the cell body is stable.
* **Recording length.** The frequency resolution of the raw spectrum is 1/(recording duration). The refined frequency is far more precise, but frequency-band measures (amplitude, dominance, reconstruction error) are less clean for recordings of only a few beats.
* **Filled-in frames.** Gaps of up to `gapBridgeFrames` are interpolated. Their fraction is reported (`badFrameFractionAnalysed`), and they are excluded from the per-beat statistics.
* **Frame rate.** Shear velocity (a time derivative) and the single-beat measures are least accurate with few frames per beat.

## System requirements

MATLAB R2022a or later with Curve Fitting Toolbox and Signal Processing Toolbox. Parallel Computing Toolbox is optional (videos are then analysed in parallel). Tested on MATLAB R2025b on macOS.

Fiji (v2.0.0 or later). Tested on Fiji 2.16.0 on macOS 15.6.1.

## Tests

In MATLAB, from the repository folder:

```matlab
addpath tests; results = runTests()
```

This runs unit tests of the individual steps and the synthetic-video tests described above (about two minutes).

## Repository layout

| Path | Contents |
| --- | --- |
| `runAnalysis.m` | Entry point: settings, then analysis and aggregation of a folder |
| `batchProcess.m` | Analyse every `.tif_analysis` folder below a folder |
| `aggregateData.m` | Collect results from every `output.mat` into one table (`aggregate.csv`) |
| `makeScatterPlot.m` | Example plot comparing groups of videos |
| `MATLAB_scripts/processFile.m` | Analysis of one video (the steps above, in order) |
| `MATLAB_scripts/defaultConfig.m` | Every setting, with explanations |
| `MATLAB_scripts/outputRegistry.m` | Every output: name, original name, units, description |
| `MATLAB_scripts/` | Individual steps, one per file |
| `ImageJ_scripts/` | Fiji tracing |
| `tests/` | Unit and synthetic tests |

## Demo

1. Run `ImageJ_scripts/Flagellum_Phase_TraceRawCoords.ijm` on the `example_data` folder in Fiji. This takes a few seconds.
1. Run `runAnalysis.m` and choose `example_data`. This takes a few seconds (longer the first time, while the parallel pool starts).
1. Plots and `summary.txt` appear in `example_data/example.tif_analysis`. `example_summary.txt` was produced by the original version of the pipeline, so its values differ from the new results.

## Tracing in Fiji: `Flagellum_Phase_TraceRawCoords.ijm`

1. **Initialisation**: set default filtering and thresholding parameters, or read them from `threshold.txt` in the folder if present. An example is in `example_data`. Experiment with these before analysing a new dataset in bulk.
2. **File iteration**: loop through all `.tif` files in the folder.
3. **Setup**: create an output folder per file (skipped if `rawcoordinates.txt` already exists). Load metadata defining the flagellum base and crop region.
4. **Frame processing**: Gaussian blur, unsharp mask and background subtraction. Then auto-threshold, remove bright artefacts and keep the largest particle (the cell).
5. **Skeletonisation and tracing**: skeletonise and prune short branches. Starting at the terminus nearest the base point, trace the skeleton pixel by pixel to a branch or end.
6. **Measurement**: width at every traced point, from a Euclidean distance map.
7. **Output**: traced coordinates and widths in `rawcoordinates.txt` (one line per frame of `x,y,width` triples, in pixels), and a plot of the number of traced points per frame.
