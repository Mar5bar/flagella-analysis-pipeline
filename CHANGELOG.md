# Changes to the MATLAB analysis (2026 revision)

The analysis was restructured, then corrected. The restructured code was first checked to reproduce the original pipeline exactly (82 quantities on 13 recordings, all identical to within 1e-9 relative), so every change in the numbers below comes from a deliberate fix, listed here.

> **Version used in the manuscript.** The results in 'Axonemal dynein contributions to flagellar beat types and waveforms' were produced with release [v1.0.0](https://github.com/Mar5bar/flagella-analysis-pipeline/releases/tag/v1.0.0). To reproduce them, use that release.
>
> **Data behind the numbers below.** The changes in measurements reported below were computed on synthetic test recordings and on 8 other real recordings. They were **not** computed on the data used in the manuscript. They show the size and direction of each fix, not how the manuscript's results would change.

The code immediately before this revision, release [v1.0.0](https://github.com/Mar5bar/flagella-analysis-pipeline/releases/tag/v1.0.0), is commit `00ef0a0` in the git history. Results of the original and revised pipelines can be compared side by side with `tests/compareWithLegacy.m`.

## How much the numbers changed

Synthetic recordings (known truth; see `tests/syntheticCases.m`). Original → revised (truth):

| Case | Frequency (Hz) | Autocorrelation period (s) | Flagellum length (µm) | κ_P, first beat (rad/µm) | V_P, first beat (rad/s) | Half-range amplitude (rad) |
| --- | --- | --- | --- | --- | --- | --- |
| synthClean (300 frames) | 11.33 → 11.30 (11.3) | 0.088 → 0.088 (0.088) | 18.7 → 20.0 (20) | 0.159 → 0.203 (0.201) | 66.4 → 51.9 (56.8) | 0.85 → 0.90 (0.8) |
| synthShortOdd (101 frames) | 11.76 → 12.70 (12.7) | 0.078 → 0.078 (0.079) | 19.0 → 20.0 (20) | 0.139 → 0.160 (0.168) | 80.7 → 59.8 (63.8) | 0.92 → 0.89 (0.8) |
| synthGaps (dropped frames, noise, rotation) | 14.14 → 14.20 (14.2) | **1.085** → 0.070 (0.070) | 18.6 → 20.0 (20) | 0.147 → 0.233 (0.228) | 72.4 → 66.6 (71.4) | 0.93 → 0.86 (0.8) |
| synthLateStart (many early bad frames) | 15.94 → 16.10 (16.1) | **0.687** → 0.062 (0.062) | 18.3 → 19.9 (20) | 0.215 → 0.264 (0.279) | 48.2 → 77.7 (80.9) | 0.75 → 0.88 (0.8) |
| synthLong (short wavelength) | 18.32 → 18.40 (18.4) | 0.054 → 0.054 (0.054) | 18.5 → 19.9 (20) | **0.096** → 0.257 (0.251) | **12.6** → 84.7 (69.4) | **0.41** → 0.66 (0.6) |

The original synthetic inputs were 4-connected skeletons; the revised tests use 8-connected skeletons, as Fiji produces. This makes a small difference to the inputs.

Real recordings (8 files, not from the manuscript dataset), original → revised. Ranges are over the files where the result was available:

* **Beat frequency:** within 1% on most files. On one file (2bis-18) it changed from 1.05 Hz, a slow drift, to 18.7 Hz, the beat, which agrees with autocorrelation.
* **Autocorrelation period:** unchanged where it was correct. On three files with early bad frames, nonsense values (0.85–3.96 s) became 0.023–0.025 s.
* **Flagellum length:** 5–20% longer, because there is less smoothing.
* **κ_P (first beat):** 1.1–4× larger. The original smoothing flattened tight bends. Curvature kymographs of the revised output are smooth and regular, which rules out noise as the cause.
* **Dominance:** 0.26–0.37 → 0.38–0.96, because of the bug fixes listed under accuracy fixes.
* **New flag:** one recording (2bis-6, about 40 usable frames, irregular beat with two competing peaks) is now flagged `frequenciesAgree = false`.

## Accuracy fixes

1. **Over-smoothing of the traced shape.** The original spline tolerance (0.2 µm² × length) let the smoothed shape depart from the trace by about 7 pixels RMS. This lowered curvature (up to 2.6× too low) and amplitude, lengthened the wavelength, and shortened the flagellum (by about 7%). The tolerance is now `positionNoisePx` (default 1 px), the expected tracing error. A quintic rather than cubic spline is used (`positionSplineOrder`), which removes the forced zero curvature at the base and tip. Because the old tolerance was set in µm², not pixels, how much it smoothed depended on the spatial scale entered: the same trace gave different shapes at different scales. On the example video (`example_data`), κ_P was 0.068 rad/px at a scale of 1 µm/px (as in `example_summary.txt`), half that at 0.2, and zero at 0.065, where the flagellum was smoothed into a straight line. The new results do not depend on the scale entered.
2. **Autocorrelation period.** The lag of the autocorrelation peak was converted to seconds as an absolute time (the timestamp at that lag) rather than lag × frame interval. When the analysed range did not start at the first frame, this gave periods more than 100× the true value. The autocorrelation is now also mean-subtracted and refined between frames.
3. **Dominant frequency.** This was the FFT bin with the most amplitude in a ±1 Hz band summed in amplitude rather than power. It had three problems:
   * It was limited to the bin spacing: 1/duration, which is 2 Hz for 100 frames at 200 Hz.
   * It favoured broad low-frequency drift over the beat (2bis-18: 1.05 Hz).
   * For odd frame counts it was computed on zero-padded data.

   Now the band is combined in power, frequencies below `minBeatFrequencyHz` (2 Hz) are excluded, and the peak is refined between bins by a least-squares fit, giving an error below 0.1% on synthetic data.
4. **Amplitude and dominance at the beat frequency** use the power in the band, so the amplitude is not underestimated when the beat falls between bins.
5. **Angle unwrapping.** Tangent angles were unwrapped along each frame independently, so a frame could be offset from its neighbours by 2π. Angles are now also made continuous in time, and gaps are filled by interpolating angles rather than coordinates.
6. **Rotation fit.** The optimal rotation for the reconstruction error used a numerical optimiser from one starting guess, sometimes finding a local optimum. It now uses the exact closed-form solution.
7. **Beat start.** The single beat analysed was located with a convolution that could include filled-in (interpolated) frames, and it could be skipped in short recordings. It now uses only complete, unfilled beats.
8. **Bad-frame detection:** NaN lengths are handled, and the moving-window size is at least one frame.
9. **Frame numbering:** first and last frames of the single beat are reported in the file's frame numbering.

## New results

* **Wave properties:** `wavenumber`, `wavelength`, `waveSpeed` (signed: positive for base-to-tip waves), `numWavelengths`, from the phase along the flagellum, excluding 10% at each end (`endMargin`).
* **Per-beat statistics:** every complete beat is analysed. Median and interquartile range of κ_P, κ_R, V_P, V_R and angular and spatial amplitude are reported (`...Median`, `...IQR`, `numBeatsAnalysed`), as well as the first-beat values.
* **Other new results:**
  * `dominantAmplitudeMean`: noise-insensitive amplitude.
  * `dominantFrequencyBin`: the unrefined value.
  * `frequenciesAgree` and warnings in `messages`.
  * `singleBeatAnalysed`, `firstAnalysedFrame` and `lastAnalysedFrame`.
* Maximum angular amplitudes exclude 10% at each end of the flagellum.

## Usability and code

* **`runAnalysis.m`:** one entry point, with the key settings at the top.
* **`defaultConfig.m`:**
  * holds every setting, explained;
  * settings can be passed to `processFile` and `batchProcess`;
  * a misspelt setting name is an error;
  * the settings used are saved in `output.mat`.
* **`outputRegistry.m`:** the single list of outputs, giving each output's name, original name, units and a plain-language description. It drives `summary.txt` and `aggregateData`, so these can no longer fall out of step. This fixes `aggregateData`, which had stopped working because of outdated field names.
* **`aggregateData`:**
  * attaches units and descriptions;
  * reads old and new `output.mat` files;
  * gives original column names with `LegacyNames=true`.
* **Clearer names.** For example, `domFreq` → `dominantFrequency` and `principalCurv` → `principalCurvature`; the full mapping is in `outputRegistry.m`. Long functions are split into one step per file.
* **Speed:** much faster. Smoothing splines use `csaps` instead of `fit` (identical results; this was about 50 s for a 100-frame file), and the numerical rotation optimisation is removed. Optimization Toolbox is no longer needed.
* **Tests (`tests/`):** unit tests of each step, plus synthetic recordings with known answers.
* **Removed** (superseded): `interpInTime.m`, `toRemove.m` and `assignDescriptionsAndUnitsToTable.m`.
