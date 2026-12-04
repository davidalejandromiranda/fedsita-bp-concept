"""Additional waveform examples: fixed and overlapping between-cycle variance.

The original Figure-5 implementation is imported unchanged. The trigger uses a
separate detection channel; no extra filter is applied to the ensemble mean or
to the source samples used for dispersion. All calculations are retrospective.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import signal
import matplotlib.pyplot as plt
from .visualization_methods import (
    load_signal, normalized_voltage_autocorrelation, estimate_cardiac_period,
    mafe_v2_sequential_alignment,
)

TRIGGER_CONFIG = {'trigger': {'polarity': 'negative_voltage', 'bandpass_hz': [0.3, 8.0], 'filter_order': 3, 'search_sampling_hz': 200, 'period_estimation_block_s': 5.0, 'period_acf_min_height': 0.1, 'period_acf_min_prominence': 0.01, 'period_acf_weak_below': 0.25, 'level_fraction': 0.5, 'rearm_fraction': 0.2, 'peak_distance_period_fraction': 0.55, 'peak_prominence_robust_span_fraction': 0.15, 'prominence_span_estimator': 'median of per-block 5%-95% spans'}, 'period_search_s': [0.4, 1.5]}

def detect_triggers(time, voltage, cfg):
    """50%-amplitude upward crossings of band-limited -V, once per pulse.

    One preceding peak and the intervening trough are required. This supplies a
    rearm event and excludes an unbounded first edge without a fixed-time gate.
    Full-resolution crossing times are rounded once to a real source sample.
    """
    fs=round(float(1/np.median(np.diff(time))),6)
    assert np.allclose(np.diff(time),1/fs,rtol=0,atol=1e-10)
    tc=cfg['trigger']
    sos=signal.butter(tc['filter_order'],tc['bandpass_hz'],btype='bandpass',fs=fs,output='sos')
    pulse=-signal.sosfiltfilt(sos,voltage)
    step=max(1,int(round(fs/tc['search_sampling_hz'])))
    down=pulse[::step];fd=fs/step
    lo,hi=[int(round(x*fd)) for x in cfg['period_search_s']]
    # Equal-weight normalized blocks prevent a high-amplitude movement interval
    # from defining the period of the entire acquisition.
    block=int(round(tc['period_estimation_block_s']*fd));correlations=[];block_spans=[]
    for a in range(0,len(down)-block+1,block):
        centered=signal.detrend(down[a:a+block])
        corr=signal.correlate(centered,centered,mode='full',method='fft')[block-1:]
        if corr[0]<=np.finfo(float).tiny:continue
        correlations.append((corr/corr[0])[:hi+1])
        block_spans.append(float(np.quantile(down[a:a+block],.95)-np.quantile(down[a:a+block],.05)))
    if not correlations:raise ValueError('No finite period-estimation block')
    ac=np.median(correlations,axis=0)
    candidates,_=signal.find_peaks(ac[lo:hi+1],height=tc['period_acf_min_height'],
                                  prominence=tc['period_acf_min_prominence'])
    if not len(candidates):raise ValueError('No cardiac-period autocorrelation candidate')
    lag=lo+int(candidates[np.argmax(ac[lo+candidates])])
    period=lag/fd
    span=float(np.median(block_spans))
    prominence=tc['peak_prominence_robust_span_fraction']*span
    peaks,props=signal.find_peaks(down,
       distance=int(round(tc['peak_distance_period_fraction']*period*fd)),prominence=prominence)
    if len(peaks)<4:raise ValueError('Fewer than four pulse-peak candidates')
    native_peaks=[]
    for p in peaks:
        a=max(0,int(p*step-step));b=min(len(pulse),int(p*step+step+1))
        native_peaks.append(a+int(np.argmax(pulse[a:b])))
    rows=[]
    for j,peak in enumerate(native_peaks):
        row={'peak_index':peak,'peak_time_s':float(time[peak]),
             'prominence_v':float(props['prominences'][j]),'detected':False,
             'reason':'no_preceding_peak_for_rearm','used_in_ensemble':False}
        if j==0:rows.append(row);continue
        previous=native_peaks[j-1]
        trough=previous+int(np.argmin(pulse[previous:peak+1]))
        amplitude=float(pulse[peak]-pulse[trough])
        level=float(pulse[trough]+tc['level_fraction']*amplitude)
        rearm=float(pulse[trough]+tc['rearm_fraction']*amplitude)
        segment=pulse[trough:peak+1]
        crossings=np.flatnonzero((segment[:-1]<level)&(segment[1:]>=level))
        if not len(crossings) or amplitude<=0:
            row['reason']='no_rising_level_crossing';rows.append(row);continue
        # Last rising crossing after the trough prevents an earlier fluctuation
        # from assigning the trigger to a different lobe of the same pulse.
        left=trough+int(crossings[-1]);right=left+1
        fraction=float((level-pulse[left])/(pulse[right]-pulse[left]))
        crossing_index=left+fraction
        index=int(round(crossing_index))
        rearmed=bool(np.any(pulse[trough:left+1]<=rearm))
        row.update({'detected':rearmed,'reason':'detected' if rearmed else 'no_rearm',
            'trough_index':trough,'trough_time_s':float(time[trough]),
            'trigger_index':index,'trigger_time_s':float(time[index]),
            'crossing_time_s':float(time[0]+crossing_index/fs),
            'threshold_v':level,'local_amplitude_v':amplitude,
            'rising_slope_v_s':float((pulse[right]-pulse[left])*fs),
            'level_fraction':tc['level_fraction'],'rearmed':rearmed})
        rows.append(row)
    table=pd.DataFrame(rows)
    good=table[table.detected].sort_values('trigger_index')
    if len(good)<3:raise ValueError('Fewer than three trigger crossings')
    # A global period estimate controls only interval screening, never a fixed
    # initial time. The median of detected intervals is logged independently.
    return pulse,table,{'fs_hz':fs,'acf_period_s':period,'acf_peak':float(ac[lag]),
       'period_estimation_blocks':len(correlations),
       'period_quality':'weak' if ac[lag]<tc['period_acf_weak_below'] else 'adequate',
       'trigger_interval_median_s':float(np.median(np.diff(good.trigger_index)/fs)),
       'threshold_prominence_v':prominence,'period_source':'median normalized autocorrelation over full-record 5-s blocks; trigger-only channel'}


def phase_locked_statistics(voltage, sampling_frequency_hz, trigger_indices, start_sample=0, stop_sample=None):
    """Original FFT alignment, with one common trigger-derived phase origin.

    The common rotation preserves all pointwise means and variances up to phase.
    Original circular shifts are retained; support phase is not online latency.
    """
    fs=float(sampling_frequency_hz);stop=len(voltage) if stop_sample is None else int(stop_sample)
    segment=np.asarray(voltage,dtype=float)[int(start_sample):stop]
    lag,acf=normalized_voltage_autocorrelation(segment,fs,max_lag_s=2.)
    period=estimate_cardiac_period(lag,acf);size=int(round(period*fs));count=len(segment)//size
    if count<2:raise ValueError("At least two complete cycles are required")
    windows=segment[:count*size].reshape(count,size)
    aligned,shifts=mafe_v2_sequential_alignment(windows)
    triggers=np.asarray(trigger_indices,dtype=int)
    triggers=triggers[(triggers>=start_sample)&(triggers<start_sample+count*size)]
    if not len(triggers):raise ValueError("No trigger within the complete-cycle support")
    relative=triggers-start_sample;phase=(relative%size-shifts[relative//size])%size
    z=np.mean(np.exp(2j*np.pi*phase/size))
    if abs(z)<1e-10:raise ValueError("Undefined common trigger phase")
    anchor=int(round((np.angle(z)%(2*np.pi))*size/(2*np.pi)))%size
    aligned=np.roll(aligned,-anchor,axis=1)
    return dict(time_s=np.arange(size)/fs,mean_voltage_v=aligned.mean(axis=0),
                cycle_to_cycle_sd_v=aligned.std(axis=0,ddof=1),cycle_count=count,
                period_s=period,sampling_frequency_hz=fs,trigger_phase_concentration=float(abs(z)),
                common_anchor_sample=anchor,source_start_sample=int(start_sample),
                used_stop_sample_exclusive=int(start_sample+count*size))


def windowed_dispersion(sd, sampling_frequency_hz, width_ms, advance_ms):
    """RMS of sample SD across cycles, over full native temporal supports.

    This is sqrt(mean(s_cyc**2)); it is not temporal SD of the ensemble mean.
    """
    fs=float(sampling_frequency_hz);size=int(round(width_ms*fs/1000));hop=int(round(advance_ms*fs/1000))
    if size<1 or hop<1 or size>len(sd):raise ValueError("Invalid width or advance")
    starts=np.arange(0,len(sd)-size+1,hop,dtype=int);acc=np.r_[0,np.cumsum(np.asarray(sd)**2)]
    value=np.sqrt(np.maximum(0,(acc[starts+size]-acc[starts])/size))
    return dict(start_sample=starts,stop_sample_exclusive=starts+size,
                center_s=(starts+(size-1)/2)/fs,full_support_s=(starts+size)/fs,s_window_v=value)


def registered_profile(window, time_s, registration="center"):
    """Center interpolation or right-edge hold, without premature first output."""
    if registration=="center":
        return np.interp(time_s,window["center_s"],window["s_window_v"],left=np.nan,right=np.nan)
    if registration!="right_edge":raise ValueError("registration must be center or right_edge")
    index=np.searchsorted(window["full_support_s"],time_s,side="right")-1
    result=np.full(len(time_s),np.nan);valid=index>=0
    result[valid]=window["s_window_v"][index[valid]];return result


def compare_processed_example(path, short_excerpt_start_sample=None, widths_ms=(5,10,15,20,30,40,50,75,100,150)):
    """Evaluate 5-s and full-record ensembles from a released processed trace."""
    time,voltage,fs=load_signal(path)
    _,triggers,_=detect_triggers(time,voltage,TRIGGER_CONFIG)
    indices=triggers[triggers.detected].trigger_index.to_numpy(int)
    start=int(indices[0]) if short_excerpt_start_sample is None else int(short_excerpt_start_sample)
    if not np.any(indices==start):raise ValueError("The 5-s excerpt must begin at a detected trigger")
    if start+int(round(5*fs))>len(voltage):raise ValueError("5-s excerpt exceeds recording")
    ensembles={"5 s":phase_locked_statistics(voltage,fs,indices,start,start+int(round(5*fs))),
               "60 s":phase_locked_statistics(voltage,fs,indices)}
    rows=[]
    for duration,e in ensembles.items():
        t=e["time_s"];mu=e["mean_voltage_v"];sd=e["cycle_to_cycle_sd_v"]
        peak=int(np.argmin(mu[t<=.4*t[-1]]))
        for width in widths_ms:
            fixed=windowed_dispersion(sd,fs,width,width);rolling=windowed_dispersion(sd,fs,width,1)
            for registration in ["center","right_edge"]:
                profiles={"fixed":registered_profile(fixed,t,registration),"overlap1":registered_profile(rolling,t,registration)}
                mask=np.isfinite(profiles["fixed"])&np.isfinite(profiles["overlap1"])
                for family,y in {"pointwise":sd,**profiles}.items():
                    a=y[mask];b=mu[mask]
                    r=float(np.corrcoef(a,b)[0,1]) if np.std(a)>0 and np.std(b)>0 else np.nan
                    rows.append(dict(duration=duration,cycle_count=e["cycle_count"],width_ms=width,
                        family=family,registration=registration,pulse_r=r,coverage_fraction=float(mask.mean()),
                        initial_mean_peak_covered=bool(np.isfinite(y[peak]))))
    return ensembles,pd.DataFrame(rows)


def plot_example_window_comparison(ensembles, label, width_ms=20, advance_ms=1, axes=None):
    """Physical-unit profiles; one SD scale per panel, no signal filtering."""
    standalone = axes is None
    if standalone:
        fig, axes = plt.subplots(1, 2, figsize=(10.8, 3.6), layout="constrained")
    else:
        fig = axes[0].figure
    for ax, (duration, ensemble) in zip(axes, ensembles.items()):
        time = ensemble["time_s"]
        curves, mask = _comparison_profiles(ensemble, width_ms, advance_ms)
        right = ax.twinx()
        ax.plot(time, ensemble["mean_voltage_v"] * 1000, color="black", lw=1.0, label="Mean voltage")
        for name, values, color, style, width, alpha in curves:
            right.plot(time, values * 1000, color=color, ls=style, lw=width, alpha=alpha, label=name)
        ax.fill_between(time, 0, 1, where=~mask, transform=ax.get_xaxis_transform(), color="0.91", zorder=0)
        ax.invert_yaxis()
        right.invert_yaxis()
        ax.set(xlabel="Time from common trigger (s)", ylabel="Mean voltage (mV)", xlim=(0, time[-1]))
        right.set_ylabel("Between-cycle dispersion (mV)")
        ax.set_title(f"{duration}; {ensemble['cycle_count']} cycles")
        ax.ticklabel_format(axis="y", style="plain", useOffset=False)
        right.ticklabel_format(axis="y", style="plain", useOffset=False)
        ax.grid(False)
        right.grid(False)
        if standalone:
            right.legend(fontsize=8, frameon=False, loc="lower left")
    if standalone:
        fig.suptitle(f"{label}: {width_ms} ms supports, {advance_ms} ms overlapping advance")
    return fig


def normalize_from_median_limits(values, sampling_frequency_hz, median_width_ms=5.):
    """Scale ORIGINAL values using min/max of a median-filtered copy only.

    NaN gaps delimit independent supports. No clipping, cycle wrapping, phase
    shift or filtering of the returned waveform is performed. At 10 kS/s the
    centered kernel has 51 samples (approximately 5 ms). Excursions may remain
    outside [0, 1]; their counts are reported rather than deleting them.
    """
    from scipy.ndimage import median_filter
    x=np.asarray(values,dtype=float);finite=np.isfinite(x)
    if not finite.any():raise ValueError("No finite normalization support")
    kernel=2*int(round(median_width_ms*float(sampling_frequency_hz)/2000))+1
    if kernel<1:raise ValueError("Invalid median width")
    filtered=np.full(x.shape,np.nan)
    edges=np.diff(np.r_[False,finite,False].astype(int));starts=np.flatnonzero(edges==1);stops=np.flatnonzero(edges==-1)
    for a,b in zip(starts,stops):
        size=min(kernel,2*((b-a-1)//2)+1)
        filtered[a:b]=median_filter(x[a:b],size=size,mode="nearest")
    low=float(np.nanmin(filtered));high=float(np.nanmax(filtered));span=high-low
    if not span>0:raise ValueError("Zero normalization range after median-limit estimation")
    normalized=(x-low)/span
    return normalized,dict(low=low,high=high,kernel_samples=kernel,median_width_ms=float(median_width_ms),
                           samples_outside_unit_range=int(np.sum(finite&((normalized<0)|(normalized>1)))))


def plot_normalized_example_comparison(ensembles, label, width_ms=20, advance_ms=1, axes=None):
    """Scale original curves using median-copy extrema; retain excursions."""
    standalone = axes is None
    if standalone:
        fig, axes = plt.subplots(1, 2, figsize=(10.8, 3.6), layout="constrained")
    else:
        fig = axes[0].figure
    counts = {}
    for ax, (duration, ensemble) in zip(axes, ensembles.items()):
        time = ensemble["time_s"]
        curves, mask = _comparison_profiles(ensemble, width_ms, advance_ms)
        curves = [("Mean voltage", ensemble["mean_voltage_v"], "black", "-", 1.0, 1.0), *curves]
        counts[duration] = []
        for name, values, color, style, width, alpha in curves:
            scaled, _ = normalize_from_median_limits(values, ensemble["sampling_frequency_hz"])
            displayed = 1 - scaled
            outside = np.isfinite(displayed) & ((displayed < -.15) | (displayed > 1.15))
            counts[duration].append(int(outside.sum()))
            ax.plot(time, displayed, color=color, ls=style, lw=width, alpha=alpha, label=name)
            if outside.any():
                ax.scatter(time[outside], np.clip(displayed[outside], -.14, 1.14), s=4, color=color, marker="|", zorder=6)
        ax.fill_between(time, 0, 1, where=~mask, transform=ax.get_xaxis_transform(), color="0.91", zorder=0)
        ax.set(xlabel="Time from common trigger (s)", ylabel="Normalized amplitude", xlim=(0, time[-1]), ylim=(-.15, 1.15))
        ax.set_yticks([0, .5, 1])
        ax.set_title(f"{duration}; normalized original samples")
        ax.grid(False)
        if standalone:
            ax.legend(fontsize=8, frameon=False, loc="lower left")
    fig._fedsita_off_scale_counts = counts
    if standalone:
        fig.suptitle(f"{label}: median copy sets extrema only; boundary ticks mark off-scale samples")
    return fig


# Author-developed sequential adaptive implementation, preserved verbatim.
def detectar_ventanas_normales(df, dur_min=0.05, paso=0.01, p_threshold=0.05, dur_max=1.0):
    """
    Detecta ventanas adaptables que cumplan con normalidad.

    Args:
        df (DataFrame): debe tener 'time [s]' y 'x [V]'.
        dur_min (float): duración mínima de ventana (s).
        paso (float): incremento para duración de ventana (s).
        p_threshold (float): umbral para aceptar normalidad.
        dur_max (float): duración máxima para evitar bucles eternos.

    Returns:
        DataFrame con t_inicio, t_fin, duración, p_valor, normalidad, media y std.
    """
    from scipy.stats import normaltest
    import numpy as np
    resultados = []

    t = df['time [s]'].min()
    t_fin_total = df['time [s]'].max()

    while t < t_fin_total:
        dur = dur_min
        while dur <= dur_max:
            sub = df[(df['time [s]'] >= t) & (df['time [s]'] < t + dur)]
            datos = sub['x [V]'].values
            if len(datos) >= 8:
                stat, p = normaltest(datos)
                if p > p_threshold:
                    resultados.append({
                        't_inicio': t,
                        't_fin': t + dur,
                        'duración': dur,
                        'p_valor': p,
                        'Normal': 'Sí',
                        'Media': np.mean(datos),
                        'Desviación estándar': np.std(datos)
                    })
                    t += dur
                    break  # Termina búsqueda para esta ventana
            dur += paso
        else:
            # No se encontró ventana normal, avanzar un poco
            t += paso

    return pd.DataFrame(resultados)

def temporal_window_comparison(ensemble, width_ms=20., advance_ms=1., detrend=False):
    """Temporal SD of the original ensemble MEAN, distinct from s_cyc/s_W.

    The mean begins at the common trigger phase. Adaptive parameters used in
    the study are explicit, overriding the historical function defaults. Its
    terminal nominal support can exceed the data; such supports are flagged.
    Fixed/overlapping supports always require complete original samples.
    Detrending changes only an explicitly separate diagnostic, never the source.
    """
    t=np.asarray(ensemble['time_s']);v=np.asarray(ensemble['mean_voltage_v'])
    fs=float(ensemble['sampling_frequency_hz']);df=pd.DataFrame({'time [s]':t,'x [V]':v})
    adaptive=detectar_ventanas_normales(df,dur_min=.010,paso=.005,p_threshold=.05,dur_max=1.)
    rows=[]
    def append(family,start,stop,normality_p=np.nan):
        mask=(t>=start)&(t<stop);x=v[mask];count=int(mask.sum())
        if count<2:return
        measured=signal.detrend(x,type='linear') if detrend else x
        rows.append(dict(family=family,start_s=float(start),nominal_stop_s=float(stop),
            effective_stop_s=float(t[np.flatnonzero(mask)[-1]]+1/fs),sample_count=count,
            nominal_duration_ms=float((stop-start)*1000),temporal_sd_v=float(np.std(measured,ddof=0)),
            normality_p=float(normality_p),truncated=bool(stop>len(t)/fs+1e-10),local_detrend=bool(detrend)))
    for _,row in adaptive.iterrows():append('adaptive',row.t_inicio,row.t_fin,row.p_valor)
    size=int(round(width_ms*fs/1000));hop=int(round(advance_ms*fs/1000))
    if min(size,hop)<1:raise ValueError('Invalid temporal width/advance')
    for family,step in [('fixed',size),('overlap',hop)]:
        for a in range(0,len(v)-size+1,step):append(family,a/fs,(a+size)/fs)
    return pd.DataFrame(rows)


def independent_quantization_reference(cycle_counts, code_width_v=20/2**13, temporal_samples=100):
    """Conditional IID error reference, not a measured instrumental budget.

    Fixed alignment/windows, residual covariance u_mean**2 I, population
    variance d=n; nonoverlapping phase-error independence for u(delta_sigma).
    The linearized u(sigma)=u_mean/sqrt(n) is distinct from expected variance bias.
    """
    m=np.asarray(cycle_counts,dtype=int);n=int(temporal_samples)
    if np.any(m<1) or n<2 or code_width_v<=0:raise ValueError('Invalid model parameters')
    u=code_width_v/np.sqrt(12*m)
    return pd.DataFrame({'cycles':m,'temporal_samples':n,'code_width_mv':code_width_v*1000,
                         'u_mean_mv':u*1000,'u_sigma_first_order_mv':u/np.sqrt(n)*1000,
                         'u_difference_independent_mv':np.sqrt(2)*u/np.sqrt(n)*1000,
                         'expected_temporal_variance_bias_mv2':(n-1)/n*(u*1000)**2})


def _comparison_profiles(ensemble, width_ms, advance_ms):
    """Unmodified sample profiles and their common scoring support."""
    fs = ensemble["sampling_frequency_hz"]
    time = ensemble["time_s"]
    sd = ensemble["cycle_to_cycle_sd_v"]
    fixed = registered_profile(windowed_dispersion(sd, fs, width_ms, width_ms), time)
    overlap = registered_profile(windowed_dispersion(sd, fs, width_ms, advance_ms), time)
    curves = [("Pointwise SD", sd, "0.55", "-", .45, .55),
              ("Fixed", fixed, "#0072B2", "-", 1.65, 1.),
              ("Overlapping", overlap, "#D55E00", "--", 1.35, 1.)]
    return curves, np.isfinite(fixed) & np.isfinite(overlap)
