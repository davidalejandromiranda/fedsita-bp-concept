# In Vivo Measurement of Backscattered Optical Signal Variability Across Systolic and Diastolic Cardiac Phases

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22075179.svg)](https://doi.org/10.5281/zenodo.22075179)

Maria Fernanda Carvajal Guerrero ⁺, Leidy Johana Rojas ⁺, and David A. Miranda ⁺

⁺ Universidad Industrial de Santander, Bucaramanga 680002, Colombia

Corresponding author: David A. Miranda (e-mail: [dalemir@uis.edu.co](mailto:dalemir@uis.edu.co)).

This repository contains the compact experimental and derived data, metadata, and Python code required to reproduce the data-driven figures presented in the accompanying article. It provides the original figure-reproduction workflow and a compact extension that evaluates fixed and overlapping between-cycle-dispersion windows on three processed waveform examples. It does not contain the complete research pipeline or the complete participant-level dataset.

All participant-related information included in this public repository is anonymized. Public release of these compact figure-reproduction data was covered by the institutional ethics approval granted by the Research Ethics Committee of the *Universidad Industrial de Santander* (*Comité de Ética en Investigación Científica*, CEINCI).

The notebook provides released-data views associated with Figures 2–6 and a numerically validated 58-cycle reference reconstruction. Its raw acquisition overview and 5-s detail are distinct from the processed 6-s manuscript panel. Figure 1 is a schematic and photograph of the experimental system and is therefore not generated from the data in this repository.

## Contents

* `data_visualization.ipynb`: notebook for reproducing Figures 2–6.
* `data/filter_response.csv`: frequency response of the standalone filter and FEDSita with and without the opaque cover.
* `data/p27l_raw_signal.npz`: representative 60 s raw acquisition.
* `data/p27l_filtered_window.npz`: representative processed segment used for autocorrelation.
* `data/p27l_filtered_signal.npz`: representative processed acquisition used for cardiac-cycle ensemble averaging.
* `data/pressure_variability.csv`: 32 pressure-phase observations used to reproduce the fixed-effects model visualization.
* `data/metadata.json`: sampling parameters, heart-rate information, and filter model parameters.
* `scr/visualization_methods.py`: original figure-reproduction functions.
* `scr/cycle_variability.py`: trigger-aligned dispersion, temporal-window diagnostics and analytical quantization references.
* `scr/notebook_display.py`: uniform scientific figures and compact display tables; no changes to source signals or statistics.
* `data/example_02_processed_signal.npz`, `data/example_03_processed_signal.npz`: two additional processed 60 s voltage examples.
* `data/waveform_implementation_summary.csv`: aggregate technical check of the original waveform routine on all 56 available processed files, retaining weak and negative results without redefining the cohort.
* `data/window_sensitivity_summary.csv`: stored aggregate width/coverage results for 15 participants, with one wrist per participant.
* `requirements.txt`: Python dependencies.

## Figure Reproduction

* Figure 2: frequency-response data.
* Figure 3: representative raw optical signal.
* Figure 4: representative processed signal and autocorrelation.
* Figure 5: 58-window aligned ensemble cardiac cycle from a representative processed acquisition.
* Figure 6: pressure-variability observations and fixed-effects visualization.

Run `data_visualization.ipynb` from the repository root. The notebook reads files from `data/` and imports reusable plotting and analysis functions from `scr/visualization_methods.py`. It displays figures and tables inline and does not write output files by default. Paired frequency/raw-data panels and four-panel waveform comparisons use consistent fonts, SI units and legends.

## Additional waveform evaluation

Each example combines physical-unit (mV) and normalized 5-s/60-s views in one four-panel figure. Fixed and overlapping profiles use blue solid and orange dashed lines; pointwise SD is gray and the mean is black. Gray bands mark points outside common scoring support. Boundary ticks and footer counts identify off-scale normalized samples, which remain in the data. Tables report correlation together with coverage and initial-feature inclusion. The full-precision arrays and complete aggregate CSVs remain available.

The final notebook sections retain the original representative recording and add two processed voltage examples selected for a clear pulsatile waveform and autocorrelation. This is a curated illustration, not a random or representative sample and not evidence that every recording follows the mean waveform. The article retains its original representative waveform figure; the extra comparison plots are repository resources.

For each example, the notebook compares a 5 s excerpt with the full 60 s acquisition. The original sequential FFT alignment is retained. A separate 0.3–8 Hz channel locates a 50% rising pulse trigger; a common phase rotation aligns the origin for all variants. No extra filter is applied to the ensemble mean or to the samples used for dispersion. The FFT alignment uses circular shifts, and all ensemble calculations are retrospective.

At each aligned time, sample SD is calculated across cycles with divisor M−1. A fixed temporal support summarizes its variance as `sqrt(mean(s_cyc**2))`; overlapping supports use the same statistic and advance 1 ms. This is **not** temporal SD of the ensemble mean and does not validate the manuscript's short-window endpoint `sigma(tau)`. Window centers describe retrospective phase; right-edge registration requires the complete support and is not full-system online latency. The first support starts at the trigger and is never padded or shortened.

Normalized displays use a 5-ms median-filtered copy only to estimate each curve’s minimum and maximum. The original samples remain in every plotted curve and calculation; out-of-scale excursions are flagged, not removed. No alignment correction or extra filtering of the mean or dispersion is introduced.

The stored cohort table reports signed correlations, coverage and missing initial maxima for 15 participants. It includes negative results. That table was generated from the private cohort; the three public examples cannot regenerate its aggregate statistics. The complete-cohort source recordings, wrist-selection mapping and clinical linkage are not distributed. The notebook recomputes the comparisons for the three released examples directly from their processed traces.

The additional data are compressed float32 voltage arrays at the original 10 kS/s rate. They contain no new participant codes, wrist labels, acquisition dates or clinical measurements. Full participant-level processing, the private quality audit, and endpoint quantization propagation remain outside this compact workflow.

## Temporal algorithms and analytical quantization

The final notebook sections document the original sequential adaptive temporal scan and both equal-width variants, including trigger origin, 10-ms initial support, 5-ms expansion, normality threshold, 1-s cap, failure advancement, population SD, optional local detrending and terminal-support flags. Executable examples use only the three released traces. This temporal SD is distinct from the between-cycle statistic used in the morphology comparison and does not reconstruct all historical pressure pairs.

The notebook also derives residual quantization propagation to temporal SD, its paired difference and the descriptive slope, with an executable independent-error reference table. The model retains covariance terms and states the limitations of few-code excitation, processing and changing adaptive supports. It does not provide a measured full uncertainty budget or establish negligible endpoint error.

The historical 16 recording pairs remain descriptive; the new waveform analysis uses one wrist per each of 15 participants. Nominal pressure-significance and historical bootstrap claims are not used to establish pressure sensitivity in the current manuscript.

## Version scope

The v1.0.0 Zenodo archive and its DOI remain unchanged and cover the original release. The added examples and sensitivity resources belong to the current GitHub revision supporting manuscript v3.3; no new Zenodo version, software release or DOI is claimed.

## Data Availability and Privacy

The study protocol was reviewed and approved by the Research Ethics Committee of the *Universidad Industrial de Santander* (*Comité de Ética en Investigación Científica*, CEINCI-UIS). All participants provided written informed consent before inclusion. Participant records and clinical data were anonymized and stored securely. The complete participant-level clinical dataset is not publicly available because of participant-consent and institutional-ethics restrictions. De-identified data may be shared with qualified researchers upon reasonable request, subject to institutional review and an appropriate data-sharing agreement.

## Methodological Authorship

The study design, original signal-processing methods, and scientific algorithms were developed by the article authors. This repository packages the original figure-reproduction materials and the compact additional waveform comparisons approved by the authors.

## Citation

The archived Version 1.0.0 of this repository is available in Zenodo:

> Carvajal Guerrero, M. F., Rojas, L. J., & Miranda, D. A. (2026). *FEDSita: Data and Code Supporting In Vivo Measurement of Backscattered Optical Signal Variability Associated With Arterial Pressure* (Version 1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.22075179

### BibTeX

```bibtex
@software{CarvajalGuerrero_FEDSita_2026,
  author    = {Carvajal Guerrero, Maria Fernanda and
               Rojas, Leidy Johana and
               Miranda, David A.},
  title     = {{FEDSita: Data and Code Supporting In Vivo Measurement
                of Backscattered Optical Signal Variability Associated
                With Arterial Pressure}},
  year      = {2026},
  publisher = {Zenodo},
  version   = {1.0.0},
  doi       = {10.5281/zenodo.22075179},
  url       = {https://doi.org/10.5281/zenodo.22075179}
}
```

Source repository: https://github.com/davidalejandromiranda/fedsita-bp-concept