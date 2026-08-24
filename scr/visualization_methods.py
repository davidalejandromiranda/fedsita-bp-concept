"""Reusable calculations for the figures accompanying the FEDSita paper."""

from __future__ import annotations

from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd
from scipy import signal
from scipy.fft import fft, fftshift, ifft
from scipy.interpolate import interp1d

def format_frequency_axis(ax) -> None:
    """Apply the common logarithmic frequency-axis style used in Figure 2."""
    ax.set_xscale("log")
    ax.set_xlim(14, 20000)
    ax.set_xlabel("Frequency [Hz]")
    ax.grid(False)


def load_signal(path: str | Path) -> tuple[np.ndarray, np.ndarray, float]:
    """Load a compact signal and reconstruct its time vector."""
    with np.load(path) as data:
        voltage = data["voltage_v"].astype(float)
        sampling_frequency = float(data["sampling_frequency_hz"])
        start_time = float(data["start_time_s"])
    time = start_time + np.arange(voltage.size) / sampling_frequency
    return time, voltage, sampling_frequency


def sallen_key_response(
    frequency_hz: np.ndarray,
    cutoff_hz: float = 944.0,
    quality_factor: float = 0.5,
) -> tuple[np.ndarray, np.ndarray]:
    """Return magnitude and phase of the article's second-order model."""
    ratio = np.asarray(frequency_hz, dtype=float) / cutoff_hz
    response = 1.0 / (1.0 - ratio**2 + 1j * ratio / quality_factor)
    magnitude = np.abs(response)
    phase_deg = np.unwrap(np.angle(response)) * 180.0 / np.pi
    return magnitude, phase_deg


def experimental_bode(data: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    """Normalize amplitude at 16--128 Hz and convert delay to phase."""
    plateau = data.loc[data["frequency_hz"] <= 128, "amplitude_mv"].mean()
    magnitude = data["amplitude_mv"].to_numpy() / plateau
    phase_deg = -360.0 * data["frequency_hz"] * data["delay_s"]
    return magnitude, phase_deg.to_numpy()


def normalized_voltage_autocorrelation(
    voltage: np.ndarray,
    sampling_frequency_hz: float,
    max_lag_s: float = 2.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute the normalized autocorrelation of a voltage signal.

    The input is interpreted as detector voltage. A least-squares linear trend
    is removed before computing the autocorrelation with an FFT-based method.
    For each nonnegative lag, the correlation sum is divided by the number of
    overlapping sample pairs and then normalized by the zero-lag value. The
    result is the normalized voltage autocorrelation of the detrended detector
    voltage, and it may take negative values.
    """
    centered = signal.detrend(np.asarray(voltage, dtype=float), type="linear")
    correlation = signal.correlate(centered, centered, mode="full", method="fft")
    correlation = correlation[centered.size - 1 :]
    overlap = np.arange(centered.size, 0, -1)
    correlation = correlation / overlap
    correlation = correlation / correlation[0]
    count = min(correlation.size, int(round(max_lag_s * sampling_frequency_hz)) + 1)
    lag = np.arange(count) / sampling_frequency_hz
    return lag, correlation[:count]


def normalized_autocorrelation(
    voltage: np.ndarray,
    sampling_frequency_hz: float,
    max_lag_s: float = 2.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Backward-compatible alias for normalized_voltage_autocorrelation."""
    return normalized_voltage_autocorrelation(
        voltage, sampling_frequency_hz, max_lag_s=max_lag_s
    )


def estimate_cardiac_period(
    lag_s: np.ndarray,
    autocorrelation: np.ndarray,
    minimum_s: float = 0.6,
    maximum_s: float = 1.4,
) -> float:
    """Select the strongest secondary autocorrelation peak in a cardiac range."""
    mask = (lag_s >= minimum_s) & (lag_s <= maximum_s)
    candidate_lags = lag_s[mask]
    candidate_values = autocorrelation[mask]
    peaks, _ = signal.find_peaks(candidate_values, prominence=0.05)
    if peaks.size == 0:
        return float(candidate_lags[np.argmax(candidate_values)])
    strongest = peaks[np.argmax(candidate_values[peaks])]
    return float(candidate_lags[strongest])


def split_complete_windows(
    voltage: np.ndarray,
    sampling_frequency_hz: float,
    period_s: float,
    window_count: int = 58,
) -> tuple[np.ndarray, np.ndarray]:
    """Split the voltage trace into complete, fixed-length cardiac windows."""
    samples_per_window = int(round(period_s * sampling_frequency_hz))
    required_samples = window_count * samples_per_window
    if np.asarray(voltage).size < required_samples:
        raise ValueError(
            f"{window_count} windows require {required_samples} samples, "
            f"but only {np.asarray(voltage).size} are available"
        )
    windows = np.asarray(voltage, dtype=float)[:required_samples].reshape(
        window_count, samples_per_window
    )
    time_s = np.arange(samples_per_window) / sampling_frequency_hz
    return time_s, windows


def mafe_v2_sequential_alignment(
    windows: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Align cardiac windows with the sequential accumulated-sum method.

    The first window is the initial reference. Each following window is aligned
    by FFT correlation against the current accumulated sum, circularly shifted
    with ``np.roll``, and then added to the accumulated reference.
    """
    windows = np.asarray(windows, dtype=float)
    if windows.ndim != 2 or windows.shape[0] < 2:
        raise ValueError("At least two windows are required for alignment")

    reference_sum = windows[0].copy()
    aligned = np.empty_like(windows)
    aligned[0] = windows[0]
    shifts = np.zeros(windows.shape[0], dtype=int)
    lags = np.arange(-windows.shape[1] // 2, windows.shape[1] // 2)

    for index in range(1, windows.shape[0]):
        correlation = fftshift(
            ifft(np.conjugate(fft(reference_sum)) * fft(windows[index])).real
        )
        shift = int(lags[np.argmax(correlation)])
        aligned[index] = np.roll(windows[index], -shift)
        reference_sum = reference_sum + aligned[index]
        shifts[index] = shift

    return aligned, shifts


def _pearson_correlation_by_window(windows: np.ndarray, reference: np.ndarray) -> np.ndarray:
    reference_centered = reference - reference.mean()
    reference_norm = np.linalg.norm(reference_centered)
    correlations = []
    for window in windows:
        centered = window - window.mean()
        denominator = np.linalg.norm(centered) * reference_norm
        correlations.append(np.nan if denominator == 0 else np.dot(centered, reference_centered) / denominator)
    return np.asarray(correlations, dtype=float)


def _rmse_by_window(windows: np.ndarray, reference: np.ndarray) -> np.ndarray:
    return np.sqrt(np.mean((windows - reference) ** 2, axis=1))


def alignment_quality_metrics(
    windows: np.ndarray,
    aligned_windows: np.ndarray,
) -> dict[str, float]:
    """Return compact alignment diagnostics for the Figure 5 reconstruction."""
    before_mean = windows.mean(axis=0)
    after_mean = aligned_windows.mean(axis=0)
    before_corr = _pearson_correlation_by_window(windows, windows[0])
    after_corr = _pearson_correlation_by_window(aligned_windows, windows[0])
    before_rmse = _rmse_by_window(windows, before_mean)
    after_rmse = _rmse_by_window(aligned_windows, after_mean)
    return {
        "median_correlation_before": float(np.nanmedian(before_corr)),
        "median_correlation_after": float(np.nanmedian(after_corr)),
        "median_rmse_before_v": float(np.nanmedian(before_rmse)),
        "median_rmse_after_v": float(np.nanmedian(after_rmse)),
    }


def interpolate_cycle_statistics(
    time_s: np.ndarray,
    mean_voltage: np.ndarray,
    cycle_to_cycle_std: np.ndarray,
    points: int = 500,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Cubic interpolation used to display and locate Figure 5 landmarks."""
    interpolated_time = np.linspace(float(time_s[0]), float(time_s[-1]), points)
    mean_interpolator = interp1d(time_s, mean_voltage, kind="cubic")
    std_interpolator = interp1d(time_s, cycle_to_cycle_std, kind="cubic")
    return (
        interpolated_time,
        mean_interpolator(interpolated_time),
        std_interpolator(interpolated_time),
    )


def interpolated_figure5_landmarks(
    interpolated_time_s: np.ndarray,
    interpolated_mean_voltage: np.ndarray,
) -> dict[str, float]:
    """Locate Figure 5 landmarks on the 500-point interpolated mean waveform."""
    systolic = int(np.argmax(interpolated_mean_voltage))
    notch_start = min(systolic + 5, interpolated_mean_voltage.size - 1)
    notch_stop = min(systolic + 150, interpolated_mean_voltage.size)
    notch = notch_start + int(
        np.argmin(interpolated_mean_voltage[notch_start:notch_stop])
    )
    diastolic_start = min(notch + 20, interpolated_mean_voltage.size - 1)
    diastolic_stop = min(diastolic_start + 200, interpolated_mean_voltage.size)
    diastolic = diastolic_start + int(
        np.argmax(interpolated_mean_voltage[diastolic_start:diastolic_stop])
    )
    return {
        "systolic_peak_s": float(interpolated_time_s[systolic]),
        "dicrotic_notch_s": float(interpolated_time_s[notch]),
        "diastolic_peak_s": float(interpolated_time_s[diastolic]),
    }


def figure5_58window_cycle_statistics(
    voltage: np.ndarray,
    sampling_frequency_hz: float,
    window_count: int = 58,
) -> dict[str, object]:
    """Compute the public Figure 5 waveform from 58 complete windows."""
    lag_s, autocorrelation = normalized_voltage_autocorrelation(
        voltage, sampling_frequency_hz, max_lag_s=2.0
    )
    period_s = estimate_cardiac_period(lag_s, autocorrelation)
    time_s, windows = split_complete_windows(
        voltage, sampling_frequency_hz, period_s, window_count=window_count
    )
    aligned_windows, shifts = mafe_v2_sequential_alignment(windows)

    mean_voltage = aligned_windows.mean(axis=0)
    cycle_to_cycle_std = aligned_windows.std(axis=0, ddof=1)
    interpolated_time_s, interpolated_mean_voltage, interpolated_cycle_to_cycle_std = (
        interpolate_cycle_statistics(time_s, mean_voltage, cycle_to_cycle_std)
    )
    landmarks = interpolated_figure5_landmarks(
        interpolated_time_s, interpolated_mean_voltage
    )

    metrics = alignment_quality_metrics(windows, aligned_windows)

    return {
        "period_s": period_s,
        "time_s": time_s,
        "windows": windows,
        "aligned_windows": aligned_windows,
        "shifts_samples": shifts,
        "mean_voltage": mean_voltage,
        "cycle_to_cycle_std": cycle_to_cycle_std,
        "interpolated_time_s": interpolated_time_s,
        "interpolated_mean_voltage": interpolated_mean_voltage,
        "interpolated_cycle_to_cycle_std": interpolated_cycle_to_cycle_std,
        "landmarks_s": landmarks,
        "a_s_v": float(cycle_to_cycle_std.max() - cycle_to_cycle_std.min()),
        "metrics": metrics,
    }


def reconstruct_figure5_58window(
    voltage: np.ndarray,
    sampling_frequency_hz: float,
    window_count: int = 58,
) -> dict[str, object]:
    """Run the compact public Figure 5 reconstruction with timings."""
    timings: dict[str, float] = {}
    total_start = perf_counter()

    section_start = perf_counter()
    lag_s, autocorrelation = normalized_voltage_autocorrelation(
        voltage, sampling_frequency_hz, max_lag_s=2.0
    )
    period_s = estimate_cardiac_period(lag_s, autocorrelation)
    timings["autocorrelation_period_s"] = perf_counter() - section_start

    section_start = perf_counter()
    time_s, windows = split_complete_windows(
        voltage, sampling_frequency_hz, period_s, window_count=window_count
    )
    timings["segmentation_s"] = perf_counter() - section_start

    section_start = perf_counter()
    aligned_windows, shifts_samples = mafe_v2_sequential_alignment(windows)
    timings["alignment_s"] = perf_counter() - section_start

    section_start = perf_counter()
    mean_voltage = aligned_windows.mean(axis=0)
    cycle_to_cycle_std = aligned_windows.std(axis=0, ddof=1)
    metrics = alignment_quality_metrics(windows, aligned_windows)
    a_s_mv = float((cycle_to_cycle_std.max() - cycle_to_cycle_std.min()) * 1000.0)
    timings["mean_std_metrics_s"] = perf_counter() - section_start

    section_start = perf_counter()
    (
        interpolated_time_s,
        interpolated_mean_voltage,
        interpolated_cycle_to_cycle_std,
    ) = interpolate_cycle_statistics(time_s, mean_voltage, cycle_to_cycle_std)
    landmarks_s = interpolated_figure5_landmarks(
        interpolated_time_s, interpolated_mean_voltage
    )
    systolic_time_s = landmarks_s["systolic_peak_s"]
    relative_time_s = interpolated_time_s - systolic_time_s
    relative_landmarks_s = {
        name: value - systolic_time_s for name, value in landmarks_s.items()
    }
    timings["interpolation_landmarks_s"] = perf_counter() - section_start
    timings["figure5_total_s"] = perf_counter() - total_start

    return {
        "sampling_frequency_hz": float(sampling_frequency_hz),
        "period_s": period_s,
        "time_s": time_s,
        "windows": windows,
        "aligned_windows": aligned_windows,
        "shifts_samples": shifts_samples,
        "mean_voltage": mean_voltage,
        "cycle_to_cycle_std": cycle_to_cycle_std,
        "interpolated_time_s": interpolated_time_s,
        "interpolated_mean_voltage": interpolated_mean_voltage,
        "interpolated_cycle_to_cycle_std": interpolated_cycle_to_cycle_std,
        "relative_time_s": relative_time_s,
        "landmarks_s": landmarks_s,
        "relative_landmarks_s": relative_landmarks_s,
        "a_s_mv": a_s_mv,
        "metrics": metrics,
        "timings_s": timings,
    }


def reconstruct_figure5_58window_from_file(
    path: str | Path,
    window_count: int = 58,
) -> dict[str, object]:
    """Load the representative processed signal and reconstruct Figure 5."""
    section_start = perf_counter()
    _, voltage, sampling_frequency_hz = load_signal(path)
    load_s = perf_counter() - section_start

    result = reconstruct_figure5_58window(
        voltage, sampling_frequency_hz, window_count=window_count
    )
    timings = {"load_s": load_s, **result["timings_s"]}
    timings["figure5_total_s"] = timings["figure5_total_s"] + load_s
    result["timings_s"] = timings
    return result


def validate_figure5_58window_reconstruction(result: dict[str, object]) -> None:
    """Assert the reference values expected for the public Figure 5 result."""
    windows = np.asarray(result["windows"])
    cycle_to_cycle_std = np.asarray(result["cycle_to_cycle_std"])
    metrics = result["metrics"]
    relative_landmarks_s = result["relative_landmarks_s"]

    assert windows.shape[0] == 58
    assert np.isclose(result["sampling_frequency_hz"], 10_000.0)
    assert np.isclose(result["period_s"], 1.0229, atol=5e-4)
    assert np.isclose(metrics["median_correlation_after"], 0.8502, atol=5e-4)
    assert np.isclose(metrics["median_rmse_after_v"] * 1000.0, 9.583, atol=0.02)
    assert np.isclose(result["a_s_mv"], 5.859098, atol=1e-5)
    assert np.isclose(relative_landmarks_s["systolic_peak_s"], 0.0, atol=1e-12)
    assert (
        result["landmarks_s"]["dicrotic_notch_s"]
        > result["landmarks_s"]["systolic_peak_s"]
    )
    assert (
        result["landmarks_s"]["diastolic_peak_s"]
        > result["landmarks_s"]["dicrotic_notch_s"]
    )
    assert np.isclose(
        result["a_s_mv"],
        (cycle_to_cycle_std.max() - cycle_to_cycle_std.min()) * 1000.0,
        atol=0.0,
    )


def plot_figure5_58window_reconstruction(
    result: dict[str, object],
    figsize: tuple[float, float] = (4, 4),
    dpi: int = 300):
    """Create the public Figure 5 panel without saving it."""
    import matplotlib.pyplot as plt

    fig, ax_mean = plt.subplots(figsize=figsize, constrained_layout=True, dpi=dpi)
    ax_std = ax_mean.twinx()
    ax_mean.plot(
        result["relative_time_s"],
        np.asarray(result["interpolated_mean_voltage"]) * 1000.0,
        color="black",
        linewidth=1.4,
    )
    ax_std.plot(
        result["relative_time_s"],
        np.asarray(result["interpolated_cycle_to_cycle_std"]) * 1000.0,
        color="black",
        linestyle=":",
        linewidth=1.2,
    )
    for landmark_time in result["relative_landmarks_s"].values():
        ax_mean.axvline(
            landmark_time,
            color="black",
            linestyle="--",
            linewidth=1.0,
        )
    ax_mean.set_xlabel("Time relative to systolic peak [s]")
    ax_mean.set_ylabel("Mean voltage [mV]")
    ax_std.set_ylabel("Cycle-to-cycle standard deviation [mV]")
    ax_mean.set_xlim(float(result["relative_time_s"][0]), float(result["relative_time_s"][-1]))
    ax_mean.invert_yaxis()
    ax_std.invert_yaxis()
    ax_mean.grid(False)
    ax_std.grid(False)
    fig.patch.set_facecolor("white")
    ax_mean.set_facecolor("white")
    return fig, ax_mean, ax_std


def figure5_58window_summary_lines(result: dict[str, object]) -> list[str]:
    """Format a compact textual summary for the public notebook output."""
    metrics = result["metrics"]
    return [
        f"Complete aligned windows used: M = {result['windows'].shape[0]}",
        f"Estimated cardiac period: {result['period_s']:.4f} s",
        f"Samples per window: {result['windows'].shape[1]}",
        (
            "Median post-alignment correlation: "
            f"{metrics['median_correlation_after']:.4f}"
        ),
        (
            "Median post-alignment RMSE: "
            f"{metrics['median_rmse_after_v'] * 1000.0:.3f} mV"
        ),
        f"A_s: {result['a_s_mv']:.6f} mV",
        f"Landmarks, original time [s]: {result['landmarks_s']}",
        f"Landmarks, relative time [s]: {result['relative_landmarks_s']}",
        (
            "Timing [s]: "
            f"{ {key: round(value, 4) for key, value in result['timings_s'].items()} }"
        ),
    ]


def ensemble_average_cycle(
    voltage: np.ndarray,
    sampling_frequency_hz: float,
    period_s: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Segment, cross-correlate, align and average complete cardiac cycles."""
    centered = signal.detrend(np.asarray(voltage, dtype=float), type="linear")
    samples_per_cycle = int(round(period_s * sampling_frequency_hz))
    cycle_count = centered.size // samples_per_cycle
    if cycle_count < 3:
        raise ValueError("At least three complete cardiac cycles are required")

    cycles = centered[: cycle_count * samples_per_cycle].reshape(
        cycle_count, samples_per_cycle
    )
    reference = cycles[0]
    maximum_shift = int(round(0.15 * sampling_frequency_hz))
    aligned = []
    for cycle in cycles:
        correlation = signal.correlate(cycle, reference, mode="full", method="fft")
        shifts = signal.correlation_lags(cycle.size, reference.size, mode="full")
        allowed = np.abs(shifts) <= maximum_shift
        shift = int(shifts[allowed][np.argmax(correlation[allowed])])
        aligned.append(np.roll(cycle, -shift))
    aligned = np.asarray(aligned)

    average = aligned.mean(axis=0)
    deviation = aligned.std(axis=0, ddof=1)
    peak = int(np.argmax(average))
    desired_peak = int(round(0.22 * samples_per_cycle))
    rotation = desired_peak - peak
    average = np.roll(average, rotation)
    deviation = np.roll(deviation, rotation)
    time = np.arange(samples_per_cycle) / sampling_frequency_hz
    return time, average, deviation


def morphology_landmarks(
    time_s: np.ndarray, average_voltage: np.ndarray
) -> dict[str, int]:
    """Locate systolic peak, dicrotic notch and diastolic peak in one cycle."""
    sample_count = average_voltage.size
    window = min(501, sample_count - (1 - sample_count % 2))
    window = max(window, 5)
    smooth = signal.savgol_filter(average_voltage, window, 3)

    systolic_region = slice(int(0.12 * sample_count), int(0.35 * sample_count))
    systolic = systolic_region.start + int(np.argmax(smooth[systolic_region]))

    notch_region = slice(systolic + int(0.04 * sample_count), int(0.43 * sample_count))
    notch = notch_region.start + int(np.argmin(smooth[notch_region]))

    diastolic_region = slice(notch + int(0.04 * sample_count), int(0.65 * sample_count))
    diastolic = diastolic_region.start + int(np.argmax(smooth[diastolic_region]))
    return {"systolic": systolic, "notch": notch, "diastolic": diastolic}


def fixed_effects_fit(
    observations: pd.DataFrame,
) -> tuple[float, dict[str, float]]:
    """Fit a shared within-group slope and group-specific intercepts."""
    frame = observations.copy()
    frame["std_mv"] = frame["std_v"] * 1000.0
    group_pressure = frame.groupby("signal_id")["pressure_mmhg"].transform("mean")
    group_std = frame.groupby("signal_id")["std_mv"].transform("mean")
    centered_pressure = frame["pressure_mmhg"] - group_pressure
    centered_std = frame["std_mv"] - group_std
    slope = float((centered_pressure * centered_std).sum() / (centered_pressure**2).sum())
    intercepts = (
        frame.assign(adjusted=frame["std_mv"] - slope * frame["pressure_mmhg"])
        .groupby("signal_id")["adjusted"]
        .mean()
        .to_dict()
    )
    return slope, intercepts

