"""Chromatographic and spectral operators shared by targeted and reverse scans."""
from bisect import bisect_left, bisect_right
from collections import defaultdict
from heapq import merge
import math
from statistics import median
from typing import NotRequired, TypedDict

import numpy as np
from scipy.ndimage import maximum_filter1d, minimum_filter1d, median_filter
from scipy.stats import pearsonr
from scipy.signal import find_peaks, peak_prominences, peak_widths, savgol_filter


def bounds(xs,mz,ppm):
    delta=mz*ppm*1e-6
    return bisect_left(xs,mz-delta),bisect_right(xs,mz+delta)


def intensity_at(spectrum,mz,ppm):
    xs,ys=spectrum
    lo,hi=bounds(xs,mz,ppm)
    return sum(ys[lo:hi])


def pearson(a,b,*,min_points=3):
    if len(a)<min_points or len(a)!=len(b):
        return None
    ca=sum(a)/len(a);cb=sum(b)/len(b)
    x=[v-ca for v in a];y=[v-cb for v in b]
    norm=math.sqrt(sum(v*v for v in x)*sum(v*v for v in y))
    return sum(v*w for v,w in zip(x,y))/norm if norm else None


def xic_shape(a, b):
    rt1, y1 = a["_trace"]
    rt2, y2 = b["_trace"]
    lo, hi = max(a["rt_start"], b["rt_start"]), min(a["rt_end"], b["rt_end"])
    grid = np.union1d(rt1[bisect_left(rt1, lo):bisect_right(rt1, hi)],
                      rt2[bisect_left(rt2, lo):bisect_right(rt2, hi)])
    if grid.size < 3:
        return 0.
    left, right = np.interp(grid, rt1, y1), np.interp(grid, rt2, y2)
    return float(pearsonr(left, right).statistic) if np.ptp(left) and np.ptp(right) else 0.


def at_time(rt,values,t):
    i=bisect_left(rt,t)
    if i<len(rt) and rt[i]==t:
        return float(values[i])
    if i==0 or i==len(rt):
        return 0.0
    w=(t-rt[i-1])/(rt[i]-rt[i-1])
    return float(values[i-1])*(1-w)+float(values[i])*w


class ChromatographicPeak(TypedDict):
    rt_start: float
    rt_apex: float
    rt_end: float
    fwhm_min: float
    rt_left_valley: float
    rt_right_valley: float
    height: float
    apex_index: int
    left_index: int
    right_index: int
    left_valley_index: int
    right_valley_index: int
    area_left_index: int
    area_right_index: int
    scale_support: int
    ms2_rt_start: NotRequired[float]
    ms2_rt_end: NotRequired[float]
    ms2_rt_buffer_min: NotRequired[float]


def _adjacent_valleys(y, peaks, left_bases, right_bases):
    # SciPy's prominence base for the taller peak can extend beyond its neighbor.
    # Intersect both peaks' limits at the shared minimum in each apex-to-apex segment.
    if peaks.size == 1:
        return left_bases, right_bases
    starts = peaks[:-1]
    minima = np.minimum.reduceat(y, peaks)[:-1]
    segments = np.repeat(np.arange(starts.size), np.diff(peaks))
    indices = np.arange(peaks[0], peaks[-1])
    minima_indices = np.where(y[indices] == minima[segments], indices, len(y))
    shared = np.minimum.reduceat(minima_indices, starts - starts[0])
    bases = np.stack((right_bases[:-1], left_bases[1:]))
    valid = (bases > starts) & (bases < peaks[1:]) & (y[bases] == minima)
    shared = np.maximum(shared, np.where(valid, bases, -1).max(axis=0))
    return np.r_[left_bases[0], shared], np.r_[shared, right_bases[-1]]


def _merge_shallow_splits(signal, peaks, rt, left, right, prominence, protected_rt):
    if peaks.size < 2:
        return peaks
    samples = np.arange(len(rt))
    _, _, lo, hi = peak_widths(signal, peaks, rel_height=.5, prominence_data=prominence)
    width = np.interp(hi, samples, rt) - np.interp(lo, samples, rt)
    heights = signal[peaks]
    mergeable = ((np.diff(np.asarray(rt)[peaks]) < .5 * (width[:-1] + width[1:]))
                 & (signal[right[:-1]] > .65 * np.minimum(heights[:-1], heights[1:])))
    if len(protected_rt):
        # Independent DDA evidence must survive to FCG, even at shallow valleys.
        times = np.sort(protected_rt)
        split = np.interp(right[:-1], samples, rt)
        boundaries = np.r_[np.interp(left[0], samples, rt), split, np.interp(right[-1], samples, rt)]
        owned = np.diff(np.searchsorted(times, boundaries)) > 0
        mergeable &= ~(owned[:-1] & owned[1:])
    partitions = np.split(peaks, np.flatnonzero(~mergeable) + 1)
    return np.array([group[np.argmax(signal[group])] for group in partitions])


def detect_features(rt, y, *, min_height=0.0, protected_rt=()) -> list[ChromatographicPeak]:
    """Locate peaks on the RT axis and measure contours on the original RT grid."""
    if len(y) < 5:
        return []
    rt, y = np.asarray(rt), np.asarray(y, dtype=float)
    cadence = np.median(np.diff(rt))
    window = min(len(y) - (len(y)+1)%2, max(3, 2*int(.0125/cadence)+1))
    smooth = np.maximum(savgol_filter(y, window, 2), 0.) if window >= 5 else y
    if window >= 5:
        margin = window//2
        smooth[:margin],smooth[-margin:] = y[:margin],y[-margin:]
    roi = min(len(y) - (len(y)+1)%2, max(5, 2*int(.25/cadence)+1))
    differences = np.abs(np.diff(y, prepend=y[0]))
    noise = median_filter(differences, size=roi, mode="nearest")
    peaks, _ = find_peaks(smooth, height=min_height)
    if not peaks.size:
        return []
    local, *_ = peak_prominences(smooth, peaks, wlen=roi)
    local_span = maximum_filter1d(y,roi)-minimum_filter1d(y,roi)
    keep = (y[peaks] > 0) & (local > np.maximum(2.2*noise[peaks], .001*local_span[peaks]))
    peaks = peaks[keep]
    if not peaks.size:
        return []
    data = peak_prominences(smooth, peaks)
    left, right = _adjacent_valleys(smooth, peaks, *data[1:])
    peaks = _merge_shallow_splits(smooth, peaks, rt, left, right, data, protected_rt)
    return _measure_features(rt, y, smooth, peaks)


def _measure_features(rt, y, smooth, peaks):
    data = peak_prominences(smooth, peaks)
    left, right = _adjacent_valleys(smooth, peaks, *data[1:])
    samples = np.arange(len(rt))
    _, _, lo, hi = peak_widths(smooth, peaks, rel_height=.92, prominence_data=data)
    _, _, half_lo, half_hi = peak_widths(smooth, peaks, rel_height=.5, prominence_data=data)
    _, _, area_lo, area_hi = peak_widths(smooth, peaks, rel_height=.985, prominence_data=data)
    lower, upper = np.interp(np.maximum(lo,left),samples,rt), np.interp(np.minimum(hi,right),samples,rt)
    fwhm = np.interp(np.minimum(half_hi,right),samples,rt)-np.interp(np.maximum(half_lo,left),samples,rt)
    # Outer acquisition boundaries must reach the low flank before a peak is reportable.
    floor = float(smooth.min())
    below = (smooth[peaks]-floor)*.12+floor
    complete = ((left > 0) | (smooth[0] <= below)) & ((right < len(y)-1) | (smooth[-1] <= below))
    return [dict(rt_start=float(lower[j]),rt_end=float(upper[j]),rt_apex=float(rt[i]),
                 fwhm_min=float(fwhm[j]),height=float(y[i]),apex_index=int(i),
                 rt_left_valley=float(rt[left[j]]),rt_right_valley=float(rt[right[j]]),
                 left_valley_index=int(left[j]),right_valley_index=int(right[j]),
                 left_index=max(int(left[j]),int(lo[j])),right_index=min(int(right[j]),math.ceil(hi[j])),
                 area_left_index=max(int(left[j]),math.floor(area_lo[j])),
                 area_right_index=min(int(right[j]),math.ceil(area_hi[j])),scale_support=1)
            for j in np.flatnonzero(complete & (upper-lower >= .02)) if (i:=peaks[j]) > 0]

def _positive_peaks(mz_arr, int_arr):
    return [(mz, intensity) for mz, intensity in zip(mz_arr, int_arr)
            if math.isfinite(mz) and mz > 0 and math.isfinite(intensity) and intensity > 0]


def ingest_raw_ms2_scan(mz_arr, int_arr, instrument_type="QTOF", *, intensity_unit=None, with_floor=False):
    """Return sorted centroid arrays after absolute intake; optionally return the effective floor."""
    peaks = _positive_peaks(mz_arr, int_arr)
    floor = 100.0 if "orbitrap" in (instrument_type or "").casefold() else 5.0
    non_count_unit = intensity_unit in {"MS:1000132", "MS:1000814", "MS:1000905"}
    if peaks and (non_count_unit or max(i for _, i in peaks) <= floor):
        # A low-scale or normalized scan can sit entirely below the nominal count floor.
        intensities = sorted(i for _, i in peaks)
        index = .05 * (len(intensities) - 1)
        lo, hi = math.floor(index), math.ceil(index)
        floor = min(floor, intensities[lo] + (index - lo) * (intensities[hi] - intensities[lo]))
    kept = sorted((mz, i) for mz, i in peaks if i >= floor)
    mz, intensities = zip(*kept) if kept else ((), ())
    return (mz, intensities, floor) if with_floor else (mz, intensities)


def _fragment_clusters(scans, ppm):
    """Merge the sorted centroid scans without duplicating the full peak pool."""
    def scan_points(index, scan):
        peaks=scan["peaks"]
        if any(peaks[i] > peaks[i+1] for i in range(len(peaks)-1)):
            peaks=sorted(peaks)
        return ((mz,index,intensity) for mz,intensity in peaks if intensity>0)

    left = right = upper = None
    total = weighted = 0.0
    strengths = defaultdict(float)
    for mz,index,intensity in merge(*(scan_points(i,s) for i,s in enumerate(scans))):
        if left is None or mz > upper:
            if strengths:
                yield left,right,total,weighted,strengths
            left = mz
            upper = left + left*ppm*1e-6
            total = weighted = 0.0
            strengths = defaultdict(float)
        right = mz
        total += intensity
        weighted += mz*intensity
        strengths[index] += intensity
    if strengths:
        yield left,right,total,weighted,strengths


def _consensus(scans, ppm):
    for lo, hi, total, weighted, strengths in _fragment_clusters(scans, ppm):
        yield dict(mz=weighted/total, intensity=total, min_mz=lo, max_mz=hi,
                   scan_count=len(strengths),
                   source_scan_ids=[scans[i].get("id", str(i)) for i in strengths]), strengths


def _coelution_reference(scans, ms1_xic_ref):
    rt, bins, replicates = np.unique([scan["rt"] for scan in scans], return_inverse=True, return_counts=True)
    ref_rt, ref_y = ms1_xic_ref
    if len(rt) < 3 or len(ref_rt) < 2 or max(ref_y, default=0) <= 0:
        return None
    grid = (rt >= ref_rt[0]) & (rt <= ref_rt[-1])
    reference = np.interp(rt[grid], ref_rt, ref_y)
    return rt, bins, replicates, grid, reference, ref_rt[np.argmax(ref_y)]


def _coelution(strengths, reference):
    if reference is None or len(strengths) < 2:
        return None, 0, None, False
    rt, bins, replicates, grid, signal, apex = reference
    indices = np.fromiter(strengths, dtype=int)
    trace = np.bincount(bins[indices], weights=list(strengths.values()), minlength=len(rt)) / replicates
    maxima = np.flatnonzero(trace == trace.max())
    shift = float(np.min(np.abs(rt[maxima]-apex)))
    r = pearson(trace[grid], signal)
    limit = max(.02, float(np.median(np.diff(rt))))
    return r, int(grid.sum()), shift, r is not None and r < .70 and shift > limit + 1e-10


def build_consensus_and_deconvolve(ms2_scans, ms1_xic_ref, ppm_tol=20.0, mode="EAD"):
    scans = sorted((scan for scan in ms2_scans if any(i > 0 for _,i in scan["peaks"])),
                   key=lambda scan:scan["rt"])
    scans = [dict(scan, id=scan.get("id", str(i))) for i,scan in enumerate(scans)]
    clean = [scan for scan in scans if scan.get("isolation_purity", 1.) >= .50]
    reference = _coelution_reference(clean, ms1_xic_ref)
    raw = [peak for peak,_ in _consensus(scans, ppm_tol)]
    purified, rejected = [], []
    clean_ids = {scan["id"] for scan in clean}
    for peak in raw:
        if not clean_ids.intersection(peak["source_scan_ids"]):
            rejected.append(dict(peak, reason="low_isolation_purity", tracks=["deconvoluted_consensus"]))
    for peak, strengths in _consensus(clean, ppm_tol):
        r, count, shift, reject = _coelution(strengths, reference)
        peak.update(coelution_r=r, coelution_rt_points=count, apex_shift_min=shift)
        if reject:
            rejected.append(dict(peak, reason="low_coelution_corr", tracks=["deconvoluted_consensus"]))
        else:
            purified.append(peak)
    considered = sum(peak["coelution_r"] is not None for peak in purified) + sum(
        peak["reason"] == "low_coelution_corr" for peak in rejected)
    return dict(raw_consensus=raw,deconvoluted_consensus=purified,filtered_out_peaks=rejected,
                detail=dict(status="correlation_filtered" if considered else "insufficient_scans",
                            mode=mode,scans=len(ms2_scans),informative_scan_count=len(scans),
                            empty_scan_count=len(ms2_scans)-len(scans),clean_scan_count=len(clean),
                            ppm_tol=ppm_tol,min_r=.70,considered=considered,kept=len(purified)))

def apply_mode_threshold_filter(spectrum, mode="EAD", abs_noise_floor=5.0):
    """Return kept and rejected peak records with mode-specific global and local cutoffs."""
    peaks = sorted(spectrum, key=lambda peak: peak["mz"])
    masses = [peak["mz"] for peak in peaks]
    base = max((peak["intensity"] for peak in peaks), default=0)
    ead = mode == "EAD"
    relative, top_k, local_floor = (.0002, 8, 1.5) if ead else (.0015, 6, 2.0)
    kept, rejected = [], []
    for index, peak in enumerate(peaks):
        intensity = peak["intensity"]
        r = peak.get("coelution_r")
        if intensity >= abs_noise_floor and (intensity >= relative * base or (ead and r is not None and r >= .75 and peak.get("coelution_rt_points", 0) >= 4)):
            kept.append(peak)
            continue
        if intensity >= local_floor * abs_noise_floor:
            lo = bisect_left(masses, peak["mz"] - 25)
            hi = bisect_right(masses, peak["mz"] + 25)
            stronger = 0
            for i in range(lo, hi):
                other = peaks[i]["intensity"]
                if other > intensity or (other == intensity and i < index):
                    stronger += 1
                    if stronger == top_k:
                        break
            if stronger < top_k:
                kept.append(peak)
                continue
        rejected.append(dict(peak, reason="below_mode_and_window_topk"))
    return kept, rejected
