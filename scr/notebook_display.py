"""Scientific notebook presentation; calculations remain in the analysis modules."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from .cycle_variability import (
    compare_processed_example,
    plot_example_window_comparison,
    plot_normalized_example_comparison,
    temporal_window_comparison,
)
from .visualization_methods import (
    experimental_bode,
    format_frequency_axis,
    sallen_key_response,
    fixed_effects_fit,
)


def scientific_style():
    """One font, unit convention and line hierarchy for all notebook figures."""
    plt.rcParams.update({
        "figure.dpi": 150, "savefig.dpi": 180,
        "font.family": "DejaVu Sans", "font.size": 9,
        "mathtext.fontset": "dejavusans", "axes.labelsize": 9,
        "axes.titlesize": 9, "axes.titleweight": "normal",
        "xtick.labelsize": 8, "ytick.labelsize": 8,
        "legend.fontsize": 8, "legend.frameon": False,
        "axes.linewidth": .8, "lines.linewidth": 1.1,
        "figure.facecolor": "white", "axes.facecolor": "white",
    })


def frequency_response_figure(response, model):
    frequency = np.logspace(np.log10(14), np.log10(20000), 800)
    magnitude, phase = sallen_key_response(frequency, model["cutoff_hz"], model["quality_factor"])
    fig, axes = plt.subplots(1, 2, figsize=(8.5, 3.4), layout="constrained", sharex=True)
    for ax, y in zip(axes, [magnitude, phase]):
        ax.plot(frequency, y, color="black", lw=1.4, label="Sallen–Key model")
    series = [("standalone_filter", "Standalone filter", "^", "none"),
              ("fedsita_unshielded", "LED, unshielded", "o", "black"),
              ("fedsita_opaque_housing", "LED, opaque housing", "v", "none")]
    for key, label, marker, face in series:
        frame = response[response.configuration == key]
        y1, y2 = experimental_bode(frame)
        for ax, y in zip(axes, [y1, y2]):
            ax.plot(frame.frequency_hz, y, ls="none", marker=marker, ms=5,
                    markerfacecolor=face, markeredgecolor="black", label=label)
    for ax in axes:
        format_frequency_axis(ax)
        ax.set_xlabel("Frequency (Hz)")
    axes[0].set(ylabel=r"Normalized magnitude $|H(f)|$", ylim=(-.02, 1.05), title="(a) Magnitude")
    axes[1].set(ylabel="Phase (degrees)", ylim=(-195, 5), title="(b) Phase")
    axes[0].legend(loc="lower left")
    return fig


def acquisition_figure(time, voltage, zoom_start=13.9, zoom_end=18.9):
    fig, axes = plt.subplots(1, 2, figsize=(8.5, 3.2), layout="constrained")
    axes[0].plot(time[::10], voltage[::10] * 1000, color="black", lw=.6)
    mask = (time >= zoom_start) & (time < zoom_end)
    axes[1].plot(time[mask], voltage[mask] * 1000, color="black", lw=.8)
    for ax in axes:
        ax.set(xlabel="Time (s)", ylabel="Detector voltage (mV)")
        ax.ticklabel_format(axis="y", style="plain", useOffset=False)
    axes[0].set_title("(a) Complete raw acquisition")
    axes[1].set_title(f"(b) Raw detail: {zoom_start}–{zoom_end} s")
    return fig


def autocorrelation_figure(lag, correlation, cardiac_period_s):
    fig, ax = plt.subplots(figsize=(5.6, 3.3), layout="constrained")
    ax.plot(lag, correlation, color="black")
    for index, value in enumerate(np.arange(cardiac_period_s, lag[-1] + 1e-12, cardiac_period_s)):
        ax.axvline(value, color="0.4", ls="--", lw=.8, label="Reference-period multiples" if index == 0 else None)
    ax.set(xlabel=r"Time lag $\tau$ (s)", ylabel=r"$\rho_{\widetilde V}(\tau)$", xlim=(0, lag[-1]), ylim=(-.65, 1.05))
    ax.set_xticks(np.arange(0, 6, 1))
    ax.legend(loc="upper right")
    return fig


def phase_table_figure(observations):
    slope, intercepts = fixed_effects_fit(observations)
    fig, ax = plt.subplots(figsize=(5.3, 3.5), layout="constrained")
    for key, group in observations.groupby("signal_id"):
        pressure = group.pressure_mmhg.to_numpy()
        sd = group.std_v.to_numpy() * 1000
        order = np.argsort(pressure)
        ax.plot(pressure[order], intercepts[key] + slope * pressure[order], color=".65", lw=.8)
        ax.scatter(pressure, sd, color="black", s=18, zorder=3)
    ax.set(xlabel="Assigned cuff pressure (mmHg)", ylabel=r"Temporal SD $\sigma(\tau)$ (mV)")
    ax.text(.03, .96, rf"$\beta={slope:.4f}$ mV/mmHg", transform=ax.transAxes, va="top")
    return fig


def evaluate_examples(specifications):
    """Evaluate each released trace once; retain full-precision results."""
    examples = {}
    tables = []
    for label, path, start in specifications:
        ensembles, results = compare_processed_example(path, short_excerpt_start_sample=start)
        examples[label] = ensembles
        tables.append(results.assign(example=label))
    return examples, pd.concat(tables, ignore_index=True)


def example_comparison_figure(ensembles, label, width_ms=20, advance_ms=1):
    """Physical and normalized views of identical curves in a four-panel figure."""
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 7.1))
    fig.set_layout_engine("constrained", rect=(0, .065, 1, .84))
    plot_example_window_comparison(ensembles, label, width_ms, advance_ms, axes=axes[0])
    plot_normalized_example_comparison(ensembles, label, width_ms, advance_ms, axes=axes[1])
    for letter, ax in zip("abcd", axes.flat):
        title = ax.get_title()
        ax.set_title("")
        ax.set_title(f"({letter}) {title}", loc="left")
    handles = [Line2D([], [], color="black", lw=1, label="Mean voltage"),
               Line2D([], [], color=".55", lw=.8, label="Pointwise between-cycle SD"),
               Line2D([], [], color="#0072B2", lw=1.65, label=f"Fixed, {width_ms} ms advance"),
               Line2D([], [], color="#D55E00", ls="--", lw=1.35, label=f"Overlapping, {advance_ms} ms advance"),
               Patch(facecolor=".91", label="Outside common scoring support")]
    fig.suptitle(f"{label}: {width_ms} ms window width", y=.99, fontsize=11)
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.5, .955), ncol=3, columnspacing=1.6)
    counts = fig._fedsita_off_scale_counts
    text = "; ".join(f"{duration}: {'/'.join(map(str, values))}" for duration, values in counts.items())
    fig.text(.5, .015, "Off-scale samples (mean / SD / fixed / overlapping): " + text,
             ha="center", fontsize=8)
    return fig


def example_results_table(results, width_ms=20):
    selected = results[(results.width_ms == width_ms) & (results.registration == "center")]
    rows = []
    for (example, duration), group in selected.groupby(["example", "duration"], sort=False):
        g = group.set_index("family")
        rows.append({"Example": example, "Duration (s)": int(duration.split()[0]),
                     "Cycles": int(g.iloc[0].cycle_count),
                     "r (pointwise)": g.loc["pointwise", "pulse_r"],
                     "r (fixed)": g.loc["fixed", "pulse_r"],
                     "r (overlap)": g.loc["overlap1", "pulse_r"],
                     "Coverage (%)": 100 * g.loc["fixed", "coverage_fraction"],
                     "Initial feature covered": "Yes" if bool(g.loc["fixed", "initial_mean_peak_covered"]) else "No"})
    return pd.DataFrame(rows).round(3)


def cohort_results_table(frame, duration):
    selected = frame[(frame.duration == duration) & (frame.registration == "center") &
                     (frame.comparison_set == "matched_width")]
    fixed = selected[selected.family == "fixed"].set_index("width_ms")
    overlap = selected[selected.family == "overlap1"].set_index("width_ms")
    return pd.DataFrame({"Width (ms)": fixed.index,
                         "Median r (fixed)": fixed.median_pulse_r.to_numpy(),
                         "Median r (overlap)": overlap.median_pulse_r.reindex(fixed.index).to_numpy(),
                         "Median coverage (%)": 100 * fixed.median_coverage_fraction.to_numpy(),
                         "Initial feature in scoring support / 15": fixed.peak_in_scoring_mask_count.to_numpy(),
                         "Negative r (fixed / overlap)": [f"{int(a)} / {int(b)}" for a, b in zip(fixed.negative_r_count, overlap.negative_r_count.reindex(fixed.index))],
                         }).round(3)


def temporal_results_table(examples):
    rows = []
    for label, ensembles in examples.items():
        original = temporal_window_comparison(ensembles["60 s"], 20, 1, detrend=False)
        detrended = temporal_window_comparison(ensembles["60 s"], 20, 1, detrend=True)
        for family, group in original.groupby("family", sort=False):
            residual = detrended[detrended.family == family]
            rows.append({"Example": label, "Window": family,
                         "Supports": len(group), "First start (ms)": 1000 * group.start_s.min(),
                         "Median width (ms)": group.nominal_duration_ms.median(),
                         "Median SD (mV)": 1000 * group.temporal_sd_v.median(),
                         "After detrending (mV)": 1000 * residual.temporal_sd_v.median(),
                         "Truncated tails": int(group.truncated.sum())})
    return pd.DataFrame(rows).round(3)
