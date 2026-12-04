# Data files

- `filter_response.csv`: frequency, amplitude and delay for the standalone
  filter and the unshielded/shielded FEDSita configurations.
- `p27l_raw_signal.npz`: complete 60 s representative raw acquisition.
- `p27l_filtered_window.npz`: representative 6 s processed segment used for
  autocorrelation.
- `p27l_filtered_signal.npz`: complete processed acquisition used for
  cardiac-cycle averaging.
- `pressure_variability.csv`: 32 pressure-phase observations used in the
  fixed-effects model.
- `metadata.json`: sampling, heart-rate, window and filter-model parameters.

Signal arrays are stored as compressed `float32` voltage vectors. Time is
reconstructed from `sampling_frequency_hz` and `start_time_s` stored in each
NPZ file.


## Additional processed examples and aggregate sensitivity

- `example_02_processed_signal.npz` and `example_03_processed_signal.npz`: two additional 60 s processed detector-voltage acquisitions at 10 kS/s, selected for visible pulse morphology and periodicity. The archive keys match the original signals: `voltage_v`, `sampling_frequency_hz`, and `start_time_s`. The start is elapsed time zero, not an acquisition date. No new source participant code, wrist, clinical label, or linkage key is included.
- `metadata.json` lists each additional example's 5 s excerpt start sample and its selection/privacy scope. These are illustrative quality-selected examples, not a representative subset.
- `window_sensitivity_summary.csv`: stored aggregate descriptive results from a separate new one-wrist-per-participant analysis (15 participants), evaluated in 5 s excerpts and complete acquisitions. The other source recordings remain private. This table cannot be regenerated from only the three released examples.

The aggregate columns identify duration, temporal registration, comparison mask, width, method family, median signed correlation, median valid coverage, participant count, initial-maximum coverage, and negative-correlation count. `matched_width` uses identical support for all methods at that width; `common_all_widths` fixes support across widths and can omit the early maximum. Coverage flags must be read alongside correlations. Overlapping outputs are dependent.

The new calculations summarize sample variance **between cycles**, averaged over temporal supports. They do not represent the short-window temporal `sigma(tau)` endpoint, calibrated pressure, or a new participant cohort. Both mean and dispersion axes may be inverted for display, matching the original figure convention; no sign is chosen to improve correlation.

Normalized plots estimate display limits from a 5-ms median-filtered copy only (51 samples at 10 kS/s). Original samples and correlations are unchanged; excursions outside the displayed normalized range are counted and marked. The aggregate CSV contains correlations and coverage, not a normalized-error metric.

`waveform_implementation_summary.csv` contains only aggregate recording counts and signed correlations for the earlier 16-record subset, the other 40 available files, and all 56. It evaluates the original pointwise between-cycle-SD routine, not temporal SD or the later one-wrist window comparison; it does not add participants to the paper cohort. Individual source traces and linkage remain private.

Display conventions: voltages are stored in V and plotted in mV; time is in s and window width in ms. Notebook tables round values only for display. Four-panel example figures retain all native curve samples and show separate physical/normalized views; shading identifies unscored support. The 5-ms median copy only determines normalization extrema, and off-scale original samples remain counted and marked.
