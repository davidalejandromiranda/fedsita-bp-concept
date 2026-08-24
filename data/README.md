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
