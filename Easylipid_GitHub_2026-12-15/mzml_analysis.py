"""Stateless, single-file mzML extraction and quantification for Easylipid."""
from __future__ import annotations

from bisect import bisect_left,bisect_right
from collections import defaultdict, deque
from contextlib import ExitStack, contextmanager
from functools import partial
from dataclasses import asdict, dataclass, replace
import math
from pathlib import Path
import shutil
import tempfile
from typing import Literal, TypedDict

import numpy as np
from scipy.integrate import trapezoid

from ead import parse_chain
from ecn_rt import OUTLIER, apply_retention_filter
from primary_peaks import ADDUCT_RT_TOL, ADDUCT_SHAPE_MIN, rank_primary_peaks, rescue_ms1
from lipid_isotopes import isotope_envelope
from lipid_ms import _assemble,_parse,_acyl,_combine,_mass,_ion,_formula,_RULES
from identification_fcg import candidates as fcg_candidates, finalize as finalize_fcg, identify, settings as fcg_settings
from mzml_output import IDENTIFIED_FIELDS
from rplc_quant import (QUANT_FIELDS, chain_response_features, inferred_chain_response, integrate_rplc_peaks,
                        prepare_quantification, quantify_groups, type_ii_candidate)
from mzml_reader import RT_TO_MIN
from mzml_signal import (ChromatographicPeak, apply_mode_threshold_filter, at_time, bounds, build_consensus_and_deconvolve,
                         detect_features, ingest_raw_ms2_scan, intensity_at, pearson, xic_shape)

ROUTES={"CID","HCD","EAD"}
XIC_MEMORY_BYTES=64*1024**2



def _ppm(observed,mz):
    return abs(observed-mz)/mz*1e6


def _normalize_times(scans):
    known = [(i, s.rt) for i, s in enumerate(scans) if s.level == 1 and s.rt is not None]
    if len(known) < 2:
        return scans
    indices, times = np.asarray(known).T
    steps = np.diff(times)
    positive = steps[steps > 0]
    if not positive.size:
        return scans
    typical = float(np.median(positive))
    result = list(scans)
    for i, scan in enumerate(scans):
        if scan.unresolved_rt is None:
            continue
        right = int(np.searchsorted(indices, i))
        if right == 0 or right == len(times):
            continue
        lo, hi = times[right-1:right+1]
        if not 0 < hi-lo <= 4*typical:
            continue
        candidates = [(scan.unresolved_rt * scale, unit) for unit, scale in RT_TO_MIN.items()
                      if lo <= scan.unresolved_rt * scale <= hi]
        if len(candidates) == 1:
            rt, unit = candidates[0]
            result[i] = replace(scan, rt=rt, rt_unit_source=f"inferred_{unit}")
    return result


def _calibrate_precursor(spectrum, pre, anchor, charge):
    center = pre["center"] or anchor
    low = pre["low"] if pre["low"] is not None else .5
    high = pre["high"] if pre["high"] is not None else .5
    xs, ys = spectrum
    first, last = bisect_left(xs, center-low), bisect_right(xs, center+high)
    masses, strengths = np.asarray(xs[first:last]), np.asarray(ys[first:last])
    base = strengths.max(initial=0)
    detected = np.flatnonzero((strengths > 0) & (strengths >= .05*base))
    if not detected.size:
        return None
    # A selected isotope can be traced to a visible monoisotope inside the isolation window.
    spacing = 1.00335484 / abs(charge)
    mono = {}
    for i in detected:
        j = int(np.searchsorted(masses, masses[i] - spacing - masses[i]*8e-6))
        mono[i] = mono.get(j, j) if j < i and j in mono and abs(masses[i]-masses[j]-spacing) <= masses[i]*8e-6 else i
    eligible = [i for i in detected if abs(masses[i]-anchor) <= max(.02, anchor*40e-6)]
    if not eligible:
        return None
    selected = min(eligible, key=lambda i: (abs(masses[i]-anchor), -strengths[i]))
    index = mono[selected]
    own = sum(strengths[i] for i in detected if mono[i] == index)
    return float(masses[index]), float(own/strengths.sum()), len(set(mono.values())) > 1


class ScanTopology:
    def __init__(self, scans, fallback_mode=None, reader=None):
        self.survey, self.links = defaultdict(list), {}
        self.by_parent, self.precursors = defaultdict(list), defaultdict(list)
        lookup = {scan.id:scan for scan in scans}
        previous = {}
        spectra = {}
        for scan in scans:
            if scan.level == 1:
                if scan.rt is not None:
                    self.survey[scan.polarity].append(scan)
                    previous[scan.polarity] = scan
                    if len(spectra) > 4:
                        spectra.clear()
            if scan.level == 2:
                self._link(scan, lookup, previous, spectra, fallback_mode, reader)
        for survey in self.survey.values():
            survey.sort(key=lambda scan:scan.rt)

    def _link(self, scan, lookup, previous, spectra, fallback_mode, reader):
        for index, entry in enumerate(scan.precursors):
            pre = dict(entry)
            if pre["mode"] == "unknown" and fallback_mode:
                pre["mode"] = fallback_mode
            parent = lookup.get(pre["ref"])
            if parent is None or parent.level != 1 or parent.offset >= scan.offset or (
                    scan.polarity and parent.polarity and scan.polarity != parent.polarity):
                parent = previous.get(scan.polarity)
            sign = scan.polarity or (parent.polarity if parent else 0)
            self.links[scan.id,index] = (scan, pre, parent, sign)
            if parent:
                self.by_parent[parent.id].append((scan.id,index))
            if reader is None or parent is None or not sign or scan.rt is None:
                continue
            if parent.id not in spectra:
                spectra[parent.id] = reader.peaks(parent)
            self._index(scan, index, pre, spectra[parent.id])

    def _index(self, scan, index, pre, spectrum):
        choices = [(s["mz"], s["charge"] or 1) for s in pre["selected"] if s["mz"]]
        if not choices and pre["center"]:
            choices = [(pre["center"], 1)]
        if len(choices) != 1 or abs(choices[0][1]) != 1:
            return
        anchor, charge = choices[0]
        correction = _calibrate_precursor(spectrum, pre, anchor, charge)
        if correction is None:
            return
        mz, purity, ambiguous = correction
        pre.update(refined_mz=mz, isolation_purity=purity, precursor_ambiguous=ambiguous,
                   selected_ion_mz=anchor if pre["selected"] else None, isolation_center_mz=pre["center"],
                   isolation_width=pre["low"]+pre["high"] if None not in (pre["low"], pre["high"]) else None,
                   charge=charge if pre["selected"] and pre["selected"][0]["charge"] else None)
        self.precursors[math.floor(mz)].append((mz,scan.id,index))

    def compatible(self, mz, polarity, ppm):
        delta = mz * ppm * 1e-6
        individual = {}
        for bucket in range(math.floor(mz-delta), math.floor(mz+delta)+1):
            for observed, sid, index in self.precursors.get(bucket, ()):
                error = abs(observed - mz)
                link = self.links[sid,index]
                if error <= delta and link[3] == polarity and (sid not in individual or error < individual[sid][0]):
                    individual[sid] = error, link
        return sorted((item[1] for item in individual.values()), key=lambda row: (row[0].rt, row[0].id))

    def data(self, *, lazy=False):
        records=(dict(ms2=key[0],precursor_index=key[1],ms1=p.id if p else None, polarity=sign,
                      mode=pre["mode"],energy=pre["energy"],isolation=pre,rt_unit_source=scan.rt_unit_source)
                 for key,(scan,pre,p,sign) in self.links.items())
        return dict(spectrum_to_ms1=records if lazy else list(records), ms1_to_ms2=dict(self.by_parent))

def _isotopes(spectrum,mz,formula,ppm):
    xs,ys=spectrum
    m0=intensity_at(spectrum,mz,ppm)
    positive = np.asarray(ys)[np.asarray(ys)>0]
    noise = float(np.quantile(positive,.1)) if len(positive) >= 8 else 0.
    _, distributions = isotope_envelope(formula) if formula else (None, ((), ()))
    out={}
    for order,distribution in enumerate(distributions,1):
        significant=[(d,r) for d,r in distribution if r>=.0001]
        positions=set()
        for shift,_ in significant:
            lo,hi=bounds(xs,mz+shift,ppm)
            positions.update(range(lo,hi))
        expected=sum(r for _,r in distribution)
        observed = sum(ys[i] for i in positions)
        measurable = bool(m0 and (observed or (noise and m0*expected >= 3*noise)))
        measured = observed/m0 if measurable else None
        out[f"M{order}"]={"expected_ratio":expected if formula else None,"observed_ratio":measured if formula else None,
                          "status":("unavailable" if not formula or not measurable or expected<=0 else
                                    "missing" if not measured else "consistent" if .5*expected<=measured<=2*expected else "mismatch")}
    half=intensity_at(spectrum,mz+.50167742,ppm)
    isotope_only = _likely_type_ii(spectrum,mz,formula,ppm,m0)
    return dict(M0_intensity=m0,**out,half_spacing_intensity=half,
                possible_multicharge=bool(m0 and half>=.1*m0),likely_type_ii_isotope=isotope_only)


def _likely_type_ii(spectrum, mz, formula, ppm, m0):
    if not formula or not m0:
        return False
    atoms = _parse(formula)
    if atoms["H"] < 2:
        return False
    donor = _combine(atoms,loss={"H":2})
    donor_mz = mz - float(_mass(_parse("H2")))
    donor_intensity = intensity_at(spectrum,donor_mz,ppm)
    if donor_intensity <= m0:
        return False
    _,(_,envelope) = isotope_envelope(_formula(donor))
    tol = mz*ppm*1e-6
    ratio = sum(r for shift,r in envelope if abs(donor_mz+shift-mz)<=tol)
    # Require the donor's own M+1 to support the isotope-envelope interpretation.
    donor_m1 = intensity_at(spectrum,donor_mz+1.00335484,ppm)
    return bool(donor_intensity*ratio >= .90*m0 and donor_m1 >= .15*donor_intensity)




def _trap_cutoff(metadata,scan,mode,mz):
    if mode!="CID":
        return None
    configs=metadata.get("instrument_configs",{})
    ins=configs.get(scan.instrument or "",{})
    filter_string=scan.filter_string.upper()
    if "ITMS" in filter_string or (ins.get("linear_trap") and not ins.get("orbitrap") and "FTMS" not in filter_string):
        return .28*mz
    return None


def _normalize_target(spec,index):
    if "mz" in spec and spec.get("mz") not in (None,""):
        mz=float(spec["mz"])
        if not math.isfinite(mz) or not 1<=mz<=100000:
            raise ValueError("目标 m/z 应在 1 到 100000 之间")
        polarity=int(spec.get("polarity",1))
        if polarity not in (-1,1):
            raise ValueError("极性须为 +1 或 -1")
        return dict(id=f"target{index}",name=f"m/z {mz:g}",head=None,chains=[],ordered=False,parsed=[],
                    ions={"target":{"mz":mz,"formula":None,"z":polarity,"label":"给定 m/z"}})
    head=str(spec.get("head","")).strip()
    inputs=spec.get("chains")
    if isinstance(inputs,str):
        inputs=inputs.split()
    if not isinstance(inputs,list) or not 1<=len(inputs)<=2 or any(not isinstance(s,str) for s in inputs):
        raise ValueError("每个脂质目标需要 1–2 条链")
    sph=head.lower() in ("sm","sph","cer","hexcer","laccer")
    ordered=bool(spec.get("ordered",False))
    parsed=[parse_chain(s,("NAcyl" if i else "LCB") if sph else "GP") for i,s in enumerate(inputs)]
    if head.upper()=="DG":
        if len(parsed)!=2 or any(p["linkage"]!="acyl" for p in parsed):
            raise ValueError("DG 源内脱水参考需要两条酯链")
        neutral=_combine(_parse("C3H8O3"),*(_acyl(p["C"],p["D"])["ketene"] for p in parsed))
        precursors={}
        for key,rule in _RULES["adducts"].items():
            if not rule.get("choline"):
                ion=_combine(neutral,_parse(rule["delta"]))
                precursors[key]={"label":rule["label"],**_ion(ion,rule["z"])}
        d=dict(head="DG",name="DG "+("/" if ordered else "_").join(p["label"] for p in parsed),
               precursors=precursors)
    else:
        d=_assemble(head,[p["label"] for p in parsed],ordered=ordered)
    if d["head"] in ("DG","Cer"):
        protonated=_parse(d["precursors"]["H"]["formula"])
        d["precursors"]["H-H2O"]={"label":"[M+H-H2O]+",**_ion(_combine(protonated,loss=_parse("H2O")),1)}
    names=spec.get("adducts",list(d["precursors"]))
    if isinstance(names,str):
        names=names.split()
    if not names or not set(names).issubset(d["precursors"]):
        raise ValueError(f'{d["name"]} 的加合离子选择无效')
    if "sn_position" in spec and spec["sn_position"] not in (None,1,2):
        raise ValueError("sn_position 须为 1 或 2")
    return dict(id=f"target{index}",name=d["name"],head=d["name"].split()[0],base=d["head"],chains=inputs,parsed=parsed,
                ions={k:d["precursors"][k] for k in dict.fromkeys(names)})


def _ingested_ms2(reader, scan):
    config = reader.metadata.get("instrument_configs", {}).get(scan.instrument or "", {})
    filter_string = scan.filter_string.upper()
    if "FTMS" in filter_string or ("ITMS" not in filter_string and config.get("orbitrap")):
        instrument = "Orbitrap"
    elif not config and "ITMS" not in filter_string and reader.metadata.get("instrument") == "Orbitrap":
        instrument = "Orbitrap"
    else:
        instrument = "QTOF"
    masses, intensities, floor = ingest_raw_ms2_scan(*reader.peaks(scan), instrument,
                                                      intensity_unit=scan.intensity_unit, with_floor=True)
    return list(zip(masses, intensities)), floor


def _finalize_ms2(entries, reference, ppm, mode):
    products = build_consensus_and_deconvolve(entries, reference, ppm, mode)
    floor = min(scan["abs_noise_floor"] for scan in entries)
    products["detail"]["abs_noise_floor"] = floor
    filtered_out = products["filtered_out_peaks"]
    threshold_rejections = {}
    kept = {}
    for track in ("raw_consensus", "deconvoluted_consensus"):
        kept[track], rejected = apply_mode_threshold_filter(products[track], mode, floor)
        if track == "deconvoluted_consensus":
            clean = [s for s in entries if s["purity"] >= .50]
            if clean:
                rt, intensity = reference
                apex_rt = rt[np.argmax(intensity)] if len(rt) else clean[0]["rt"]
                apex = min(clean,key=lambda scan:abs(scan["rt"]-apex_rt))["id"]
                rescued = [p for p in rejected if p["source_scan_ids"] == [apex]]
                kept[track] = sorted(kept[track]+rescued,key=lambda p:p["mz"])
                rejected = [p for p in rejected if p["source_scan_ids"] != [apex]]
        for peak in rejected:
            record = threshold_rejections.setdefault(peak["min_mz"], dict(peak, tracks=[]))
            record["tracks"].append(track)
    filtered_out.extend(threshold_rejections.values())
    return products, kept


def _apex_ms2(scan, products, kept):
    rejected = {p["min_mz"]: p for p in products["filtered_out_peaks"]
                if "deconvoluted_consensus" in p["tracks"]}
    clusters = sorted(kept, key=lambda p: p["min_mz"])
    left_edges = [p["min_mz"] for p in clusters]
    exclusions = sorted(rejected)
    marked = []
    for mz, intensity in scan["peaks"]:
        index = bisect_right(left_edges, mz) - 1
        retained = index >= 0 and mz <= clusters[index]["max_mz"] and scan["id"] in clusters[index]["source_scan_ids"]
        match = bisect_right(exclusions,mz)-1
        rejection = rejected[exclusions[match]] if match >= 0 else None
        reason = rejection["reason"] if rejection and mz <= rejection["max_mz"] else None
        if scan["purity"] < .50:
            reason = "low_isolation_purity"
        marked.append(dict(mz=mz, intensity=intensity, retained_in_consensus=retained,
                           filter_reason=None if retained else reason or "below_mode_and_window_topk"))
    return dict(scan_id=scan["id"], rt=scan["rt"], original_profile=scan["original_profile"],
                abs_noise_floor=scan["abs_noise_floor"], spectrum=scan["peaks"], peaks=marked)


def _ms2_for_feature(reader,ion,feature,rt,trace,links,ms2_ppm):
    if not links:
        return [], {}
    mz = float(ion.get("exact_mz", ion["mz"]))
    left, right = bisect_left(rt, feature["ms2_rt_start"]), bisect_right(rt, feature["ms2_rt_end"])
    reference = rt[left:right], trace[left:right]
    runs = defaultdict(list)
    records = []
    for scan, pre, parent, _ in links:
        purity = pre["isolation_purity"]
        flag = "Clean_MS2" if purity >= .50 else "Chimeric_MS2"
        window = "metadata" if pre["isolation_width"] is not None else "estimated_window"
        mode = pre["mode"]
        peaks, floor = _ingested_ms2(reader, scan)
        record = dict(id=scan.id,rt=scan.rt,parent_id=parent.id if parent else None,
                      purity=purity,purity_flag=flag,purity_window=window,mode=mode,energy=pre["energy"],
                       isolation_purity=purity,refined_mz=pre["refined_mz"],rt_unit_source=scan.rt_unit_source,
                       selected_ion_mz=pre["selected_ion_mz"],isolation_width=pre["isolation_width"],
                       precursor_ambiguous=pre["precursor_ambiguous"],charge=pre["charge"],polarity=scan.polarity or parent.polarity,
                      isolation_center=pre["center"],isolation_lower=pre["low"],isolation_upper=pre["high"],
                      abs_noise_floor=floor)
        records.append(record)
        cutoff = _trap_cutoff(reader.metadata, scan, mode, mz)
        runs[mode].append(dict(record, peaks=peaks, original_profile=scan.profile, low_mass_cutoff=cutoff))
    tracks = {}
    for mode, entries in runs.items():
        products, kept = _finalize_ms2(entries, reference, ms2_ppm, mode)
        consensus = [(p["mz"], p["intensity"]) for p in kept["deconvoluted_consensus"]]
        raw_consensus = [(p["mz"], p["intensity"]) for p in kept["raw_consensus"]]
        apex_scan = min(entries, key=lambda scan: (abs(scan["rt"] - feature["rt_apex"]),
                                                   -sum(i for _, i in scan["peaks"])))
        apex = _apex_ms2(apex_scan, products, kept["deconvoluted_consensus"])
        cutoffs = [scan["low_mass_cutoff"] for scan in entries if scan["purity"] >= .50]
        cutoff = min(cutoffs) if cutoffs and all(c is not None for c in cutoffs) else None
        tracks[mode] = dict(apex_single_scan=apex, raw_consensus=raw_consensus,
                            deconvoluted_consensus=consensus, filtered_out_peaks=products["filtered_out_peaks"],
                            fragment_sources={p["mz"]:p["source_scan_ids"] for p in kept["deconvoluted_consensus"]},
                            deconvolution={"feature": products["detail"]}, low_mass_cutoff=cutoff, scans=len(entries))
        if mode=="EAD":
            tracks[mode]["ead_fit_scan"] = _ead_apex_fit(entries,feature)

    return records, tracks


def _ead_apex_fit(entries, peak):
    clean = [s for s in entries if s["purity"]>=.50 and s["peaks"]
             and peak["rt_start"]<=s["rt"]<=peak["rt_end"]]
    if not clean:
        return None
    scan = min(clean,key=lambda s:(abs(s["rt"]-peak["rt_apex"]),-s["purity"],s["id"]))
    return dict(scan_id=scan["id"],spectrum=scan["peaks"],abs_noise_floor=scan["abs_noise_floor"],
                isolation_purity=scan["purity"],energy=scan["energy"])


def _coeluting_adducts(a, b):
    delta = abs(a["rt_apex"] - b["rt_apex"])
    linked = a.get("rescue_parent_feature_id") == b["id"] or b.get("rescue_parent_feature_id") == a["id"]
    if a["polarity"] != b["polarity"]:
        # Mixed-polarity clusters are useful for targeted quantification, not DDA RT rescue.
        return delta <= .03 and xic_shape(a,b) > .85
    return delta <= ADDUCT_RT_TOL + 1e-10 and (linked or xic_shape(a,b) >= ADDUCT_SHAPE_MIN)


def _adduct_clusters(features,targets):
    groups=[]
    by_target=defaultdict(list)
    for feature in features:
        by_target[feature["target_id"]].append(feature)
    for target in targets:
        feats=sorted(by_target[target["id"]],key=lambda f:f["rt_apex"])
        active=deque()
        for f in feats:
            while active and f["rt_apex"]-active[0][0]["rt_apex"]>ADDUCT_RT_TOL + 1e-10:
                active.popleft()
            compatible=[]
            for g in active:
                if (any(a["adduct"]==f["adduct"] for a in g)
                        or g[0].get("quant_target_id")!=f.get("quant_target_id")):
                    continue
                if all(_coeluting_adducts(a, f) for a in g):
                    compatible.append(g)
            if compatible:
                min(compatible,key=lambda g:abs(g[0]["rt_apex"]-f["rt_apex"])).append(f)
            else:
                group=[f]
                groups.append(group)
                active.append(group)
    return groups


def _isf_path(child, parent, child_target, parent_target, ppm):
    if child_target.get("head") == "LPC" and parent_target.get("head") == "PC" and child_target["parsed"]:
        child_chain = child_target["parsed"][0]["label"].partition("(")[0]
        if any(c["label"].partition("(")[0] == child_chain for c in parent_target["parsed"]):
            return "PC → LPC"
    if parent_target.get("base") in ("Cer", "DG") and child["polarity"] == 1 and parent["adduct"] == "H":
        if _ppm(child["mz"], parent["mz"] - float(_mass(_parse("H2O")))) <= ppm:
            return "源内脱水"
    return None


def _isf(features, targets, ms1_ppm, ms2_ppm):
    ordered = sorted(features, key=lambda f: f["rt_apex"])
    times = [f["rt_apex"] for f in ordered]
    identities = {f["id"]: f.get("_isf_target") or targets[f["target_id"]] for f in features}
    for child in features:
        apex = child["rt_apex"]
        nearby = ordered[bisect_right(times,apex-.02):bisect_left(times,apex+.02)]
        candidates = [parent for parent in nearby if parent["height"] > child["height"]
                      and parent["polarity"] == child["polarity"] and parent["adduct"] == child["adduct"]]
        evidence = next((parent for parent in candidates
                         if _isf_path(child,parent,identities[child["id"]],identities[parent["id"]],ms1_ppm)
                         and xic_shape(parent,child) > .85
                         and _parent_product(parent,child["mz"],ms2_ppm)), None)
        if evidence is None:
            continue
        # A DDA product does not distinguish authentic LPC from chemically identical source-generated LPC.
        child.update(isf_status="isf_suspected",isf_parent_feature_id=evidence["id"])
        expected_class = identities[child["id"]]["head"]
        for row in (child.get("_fcg") or {}).get("assignments", ()):
            if row["lipid_class"] == expected_class:
                row["isf_status"] = "isf_suspected"


def _parent_product(parent, product_mz, ppm):
    if "_isf_products" in parent:
        return any(_ppm(mz,product_mz) <= ppm for mz in parent["_isf_products"])
    return any(_ppm(mz,product_mz) <= ppm for track in parent["tracks"].values()
               for mz,_ in track["deconvoluted_consensus"])


def _collapse_equal_times(scans, trace):
    """A rounded timestamp can label several MS1 scans. Keep the largest target sample."""
    if not scans:
        return [], []
    kept_scans=[scans[0]]
    kept_intensity=[trace[0]]
    for scan,intensity in zip(scans[1:],trace[1:]):
        if abs(scan.rt-kept_scans[-1].rt)<=1e-10:
            if intensity>kept_intensity[-1]:
                kept_scans[-1]=scan
                kept_intensity[-1]=intensity
        else:
            kept_scans.append(scan)
            kept_intensity.append(intensity)
    return kept_scans,kept_intensity


def _window_intensities(spectrum, lower, upper):
    mz, intensities = spectrum
    starts = mz.searchsorted(lower, side="left")
    stops = mz.searchsorted(upper, side="right")
    values = np.zeros(len(lower))
    widths = stops-starts
    single = widths == 1
    values[single] = intensities[starts[single]]
    for i in np.flatnonzero(widths > 1):
        center = (lower[i]+upper[i])*.5
        peaks = slice(starts[i],stops[i])
        values[i] = intensities[peaks][np.argmin(np.abs(mz[peaks]-center))]
    return values


def _modeled_isotope_window(spectrum, center, tolerance, components, mono):
    # Preserve explicit Type-II channels only where their theoretical isotope m/z is in the M0 window.
    masses, values = spectrum
    lo, hi = np.searchsorted(masses,[center-tolerance,center+tolerance])
    if hi-lo <= 1:
        return mono
    local = masses[lo:hi]
    index = int(np.argmin(np.abs(local-center)))
    modeled = (np.min(np.abs(local[:,None]-components),axis=1) <= center*1e-6)
    modeled[index] = True
    return float(values[lo:hi][modeled].sum())


def _trace_center(mz, links):
    clean = [pre["refined_mz"] for _,pre,_,_ in links if pre["isolation_purity"] >= .50]
    return float(np.median(clean)) if clean else mz


def _extract_xics(reader, signatures, topology, ppm, resources, isotope_windows=None):
    survey = topology.survey
    windows = {sign: sorted({mz for mz, polarity in signatures if sign == polarity})
               for sign in survey}
    required = sum(len(survey[sign])*len(masses)*8 for sign, masses in windows.items())
    root = None
    if required > XIC_MEMORY_BYTES:
        root = Path(resources.enter_context(tempfile.TemporaryDirectory(prefix="easylipid-xic-")))
        if required > shutil.disk_usage(root).free:
            raise ValueError("临时磁盘空间不足，无法保存完整 XIC")
    xics = {}
    peak_arrays = getattr(reader, "peak_arrays", None)
    for sign, masses in windows.items():
        if not masses:
            continue
        scans = survey[sign]
        shape = (len(scans), len(masses))
        if root is None:
            matrix = np.empty(shape)
        else:
            matrix = np.memmap(root/f"xic-{sign}.bin", mode="w+", dtype=np.float64, shape=shape)
            resources.callback(matrix._mmap.close)
        centers = np.array([_trace_center(mz,topology.compatible(mz,sign,ppm)) for mz in masses])
        delta = np.asarray(masses)*ppm*1e-6
        lower, upper = centers-delta, centers+delta
        modeled = [(i,np.asarray(isotope_windows[mz,sign])) for i,mz in enumerate(masses)
                   if isotope_windows and (mz,sign) in isotope_windows]
        for index, scan in enumerate(scans):
            if peak_arrays is None:
                spectrum = tuple(np.asarray(a) for a in reader.peaks(scan))
            else:
                spectrum = peak_arrays(scan)
            values = _window_intensities(spectrum,lower,upper)
            for i, components in modeled:
                values[i] = _modeled_isotope_window(spectrum, centers[i], delta[i], components, values[i])
            matrix[index] = values
        xics[sign] = dict(zip(masses, matrix.T))
    return xics


PeakPickingMode = Literal["ms2_triggered", "ms1_all"]


@dataclass(frozen=True)
class DdaPeakPicking:
    peak_picking_mode: PeakPickingMode = "ms2_triggered"
    ms2_rt_tol_min: float = .03
    ms2_rt_tol_max: float = .10

    def __post_init__(self):
        if self.peak_picking_mode not in ("ms2_triggered", "ms1_all"):
            raise ValueError("peak_picking_mode 必须为 ms2_triggered 或 ms1_all")
        if not (0 <= self.ms2_rt_tol_min <= self.ms2_rt_tol_max < math.inf):
            raise ValueError("MS2 RT 容差须满足 0 ≤ ms2_rt_tol_min ≤ ms2_rt_tol_max，单位为分钟")


class FeatureSpot(TypedDict):
    has_ms2: bool
    extraction_source: Literal["ms2_triggered", "is_whitelist", "ms1_all"]
    fwhm_min: float


def _nearest_peak_indices(apexes, start, end, times):
    # Valley clamping makes adjacent windows disjoint except at the shared valley.
    insertion = np.searchsorted(apexes, times)
    left = np.clip(insertion - 1, 0, apexes.size - 1)
    right = np.clip(insertion, 0, apexes.size - 1)
    # mzML RT conversion can differ by a few ulps between survey and tandem scans.
    tolerance = 1e-10
    distance_left = np.where((times >= start[left] - tolerance) & (times <= end[left] + tolerance),
                             np.abs(apexes[left] - times), np.inf)
    distance_right = np.where((times >= start[right] - tolerance) & (times <= end[right] + tolerance),
                              np.abs(apexes[right] - times), np.inf)
    nearest = np.where(distance_left <= distance_right, left, right)
    return np.where(np.isfinite(np.minimum(distance_left, distance_right)), nearest, -1)


def _dda_peak_windows(peaks, rt, links, config):
    if not peaks:
        return {}
    cadence = np.median(np.diff(rt))
    fields = ("rt_apex", "rt_start", "rt_end", "fwhm_min", "rt_left_valley", "rt_right_valley")
    apexes, start, end, fwhm, left, right = np.array([[p[field] for field in fields] for p in peaks]).T
    tol = np.clip(np.maximum(1.5 * cadence, .20 * fwhm), config.ms2_rt_tol_min, config.ms2_rt_tol_max)
    start = np.maximum(start - tol, left)
    end = np.minimum(end + tol, right)
    times = np.fromiter((row[0].rt for row in links), dtype=float, count=len(links))
    owners = _nearest_peak_indices(apexes, start, end, times)
    by_peak = defaultdict(list)
    for owner, row in zip(owners, links):
        if owner >= 0:
            by_peak[peaks[owner]["apex_index"]].append(row)
    for peak, (lower, upper, buffer) in zip(peaks, zip(start, end, tol)):
        peak.update(ms2_rt_start=float(lower), ms2_rt_end=float(upper), ms2_rt_buffer_min=float(buffer))
    return by_peak


@dataclass
class _DdaTrace:
    target: dict
    adduct: str
    ion: dict
    mz: float
    scans: list
    rt: list[float]
    intensity: list[float] | np.ndarray
    peaks: list[ChromatographicPeak]
    assigned: dict

    @property
    def standard(self):
        return self.target.get("is_internal_standard", False)


def _collect_dda_traces(targets, target_trace, topology, config, ppm, min_height, compact):
    traces = []
    for target in targets:
        ions = [(adduct, ion, float(ion.get("exact_mz", ion["mz"]))) for adduct, ion in target["ions"].items()]
        links_by_adduct = {adduct: topology.compatible(mz, ion["z"], ppm) for adduct, ion, mz in ions}
        admitted = (config.peak_picking_mode == "ms1_all" or target.get("is_internal_standard")
                    or any(links_by_adduct.values()))
        for adduct, ion, mz in ions:
            polarity = ion["z"]
            scans, rt, intensity = target_trace(mz, polarity)
            if not scans:
                continue
            if not compact:
                intensity = list(map(float, intensity))
            links = links_by_adduct[adduct]
            standard = target.get("is_internal_standard", False)
            peaks = detect_features(rt, intensity, min_height=min_height,
                                    protected_rt=[link[0].rt for link in links]) if admitted else []
            assigned = _dda_peak_windows(peaks, rt, links, config)
            if standard:
                lo, hi = target["rt_min"], target["rt_max"]
                peaks = [p for p in peaks if (lo is None or p["rt_apex"] >= lo)
                         and (hi is None or p["rt_apex"] <= hi)]
            traces.append(_DdaTrace(target, adduct, ion, mz, scans, rt, intensity, peaks, assigned))
    return traces


def _exclusive_dda_ownership(traces):
    # Only ppm-eligible, time-clamped owners enter this competition. Duplicate
    # targets for the same ion and physical apex may still use the same evidence.
    offers, priorities = [], []
    for track in traces:
        for peak in track.peaks:
            apex, time = peak["apex_index"], peak["rt_apex"]
            identity = (track.mz, track.ion["z"], time)
            for link in track.assigned.get(apex, ()):
                scan, pre, _, _ = link
                error = abs(pre["refined_mz"] - track.mz)
                offers.append((scan.id, identity, track, apex, link))
                priorities.append((time, track.mz, track.ion["z"], error / track.mz,
                                   abs(scan.rt - time), scan.offset))
        track.assigned.clear()
    if not offers:
        return
    priorities = np.array(priorities).T
    winners = {}
    for i in np.lexsort(priorities):
        scan_id, identity, track, apex, link = offers[i]
        if winners.setdefault(scan_id, identity) == identity:
            track.assigned.setdefault(apex, []).append(link)
    for track in traces:
        for links in track.assigned.values():
            links.sort(key=lambda row: (row[0].rt, row[0].id))


def _feature_spot(peak, rt, trace, links, source, **fields):
    left, right = peak["area_left_index"], peak["area_right_index"] + 1
    meta: FeatureSpot = dict(has_ms2=bool(links), extraction_source=source, fwhm_min=peak["fwhm_min"])
    feature = {key: value for key, value in peak.items() if not key.endswith("_index")}
    feature.update(meta, area=float(trapezoid(trace[left:right], rt[left:right])), **fields)
    if not links and source != "is_whitelist":
        feature.update(Deconvolution_Status="MS1_Only_Unidentified", fcg_assignments=[])
    return feature


@contextmanager
def analyze_compact(reader,target_specs,**options):
    """Keep XIC traces as arrays until a caller has finished exporting the result."""
    with ExitStack() as resources:
        yield _analyze(reader,target_specs,resources,compact_xics=True,**options)


def analyze(reader,target_specs,**options):
    with ExitStack() as resources:
        return _analyze(reader,target_specs,resources,compact_xics=False,**options)


@dataclass(frozen=True)
class _FeatureContext:
    reader: object
    sample_id: str | None
    ms1_ppm: float
    ms2_ppm: float
    source: PeakPickingMode
    fcg: dict | None
    quantification: bool
    ms2_sink: object


def _prepare_targets(target_specs, quantification, polarity):
    targets=[_normalize_target(s,i) for i,s in enumerate(target_specs,1)]
    if not targets:
        raise ValueError("至少提供一个靶向目标")
    standards, quant_settings = [], None
    if quantification is not None:
        standards, quant_settings = prepare_quantification(quantification)
        for target in targets:
            target["double_bonds"] = sum(chain["D"] for chain in target["parsed"])
            target["chain_features"] = chain_response_features(target["parsed"], target["double_bonds"]) if (
                target["parsed"]) else None
    all_targets = targets + standards
    if polarity is not None:
        for target in all_targets:
            target["ions"]={k:v for k,v in target["ions"].items() if v["z"]==polarity}
    return targets,standards,quant_settings


def _prepare_catalog(reader, quantification):
    catalog = _normalize_times(reader.scans)
    if not any(s.level == 1 and s.rt is not None for s in catalog):
        raise ValueError("文件中没有带有效保留时间单位的 MS1 扫描")
    missing_rt = sum(s.level in (1,2) and s.rt is None for s in catalog)
    warnings = [f"{missing_rt} 帧 MS1/MS2 扫描缺少可验证的 RT，已跳过。"] if missing_rt else []
    if quantification is not None and any(s.level == 1 and s.rt is None for s in catalog):
        raise ValueError("部分 MS1 扫描缺少可验证的保留时间，无法安全定量。")
    return catalog,warnings


def _trace_signatures(all_targets, fcg, quant_settings, ms1_ppm):
    signatures = {(float(ion.get("exact_mz", ion["mz"])), ion["z"])
                  for target in all_targets for ion in target["ions"].values()}
    isotope_windows, candidate_specs = {}, {}
    if quant_settings is not None:
        for target in all_targets:
            for key, ion in target["ions"].items():
                possibilities = {(key, ion["formula"]):ion}
                if key=="target" and fcg is not None:
                    for _,_,_,adduct,formula,_,_ in fcg_candidates(ion["mz"],ion["z"],None,None,
                                                                    fcg["precursor_ppm"]+ms1_ppm):
                        if (adduct,formula) not in possibilities:
                            possibilities[adduct,formula] = _ion(_parse(formula),ion["z"])
                for (adduct,formula), hypothesis in possibilities.items():
                    candidate = type_ii_candidate(hypothesis, ms1_ppm) if adduct != "H-H2O" else None
                    if candidate:
                        mass, components = candidate
                        isotope_windows.setdefault((float(ion.get("exact_mz",ion["mz"])),ion["z"]),set()).update(
                            mass+shift for shift,_ in components)
                        if quant_settings["type_ii"]:
                            signature = (mass, ion["z"])
                            signatures.add(signature)
                            candidate_specs[target["id"],adduct,formula] = (signature, components)
    return signatures,candidate_specs,{key:sorted(value) for key,value in isotope_windows.items()}


def _make_feature(candidate, peak, integration, feature_id, context, inferred_quant_targets):
    reader,sample_id,ms1_ppm,ms2_ppm = context.reader,context.sample_id,context.ms1_ppm,context.ms2_ppm
    fcg,quantification,ms2_sink = context.fcg,context.quantification,context.ms2_sink
    t,key,ion,mz = candidate.target,candidate.adduct,candidate.ion,candidate.mz
    scans,rt,trace = candidate.scans,candidate.rt,candidate.intensity
    standard,polarity = candidate.standard,ion["z"]
    source = "is_whitelist" if standard else context.source
    index = peak["apex_index"]
    owned_links = candidate.assigned.get(index,())
    records,tracks = ([],{}) if standard else _ms2_for_feature(reader,ion,peak,rt,trace,owned_links,ms2_ppm)
    survey_spectrum=reader.peaks(scans[index])
    anchor = _trace_center(mz,owned_links)
    isotope = _isotopes(survey_spectrum,anchor,ion["formula"],ms1_ppm)
    masses, _ = survey_spectrum
    lo,hi = bounds(masses,anchor,ms1_ppm)
    centroid_index = min(range(lo,hi), key=lambda i:abs(masses[i]-anchor)) if lo < hi else None
    signal_id = f"{scans[index].id}:{centroid_index}" if centroid_index is not None else None
    feature = _feature_spot(peak,rt,trace,owned_links,source,id=feature_id,target_id=t["id"],target_name=t["name"],sample_id=sample_id,
        raw_rt=peak["rt_apex"],adduct=key,polarity=polarity,mz=mz,formula=ion["formula"],
        isotope=isotope,ms2_scans=records,tracks=tracks,flags=[],signal_id=signal_id,_trace=(rt,trace),
        trace_has_ms2=bool(candidate.assigned))
    clean = [r for r in records if r["mode"] in ROUTES and r["isolation_purity"] >= .50]
    feature["targeted_quantification"] = quantification and t["head"] is not None and (
        fcg is None or bool(owned_links) or context.source == "ms1_all")
    feature["ms2_purity"] = max((r["isolation_purity"] for r in clean), default=0.)
    if fcg is not None and tracks and clean:
        _identify_feature(feature,survey_spectrum,anchor,context,inferred_quant_targets,t.get("head"))
    if "EAD" in tracks:
        fit_scan = tracks["EAD"].pop("ead_fit_scan")
        tracks["EAD"]["fit_scan_id"] = fit_scan["scan_id"] if fit_scan else None
    if tracks and ms2_sink is not None:
        products = [m for track in tracks.values() for m,_ in track["deconvoluted_consensus"]
                    if 300 <= m < mz]
        feature["_isf_products"] = products
        ms2_sink(feature_id,records,tracks)
        feature["ms2_count"]=len(records)
        feature.pop("ms2_scans")
        feature.pop("tracks")
    if integration is not None:
        feature["_quant_signal"] = integration
    return feature


def _identify_feature(feature, survey_spectrum, observed_mz, context, inferred_quant_targets, head_filter):
    fcg,ms1_ppm,ms2_ppm=context.fcg,context.ms1_ppm,context.ms2_ppm
    key,polarity,feature_id=feature["adduct"],feature["polarity"],feature["id"]
    feature["observed_mz"]=observed_mz
    feature["_fcg"]=identify(feature,observed_mz,
        lambda formula, center: _isotopes(survey_spectrum,center,formula,ms1_ppm),
        fcg,ms2_ppm,head_filter)
    assignments=feature["_fcg"]["assignments"]
    if assignments and (key=="target" or (assignments[0]["ion_formula"] != feature["formula"]
                                          and context.quantification)):
        hypothesis=assignments[0]
        formula=hypothesis["ion_formula"]
        head=hypothesis["lipid_class"]
        feature.update(adduct=hypothesis["inferred_adduct"],formula=formula,
                       isotope=_isotopes(survey_spectrum,observed_mz,formula,ms1_ppm))
        common_chains={tuple(sorted(row["chain_labels"])) for row in assignments}
        chains=next(iter(common_chains)) if len(common_chains)==1 else ()
        feature["_isf_target"]=dict(head=head,base=head,
                                    parsed=[{"label":label} for label in chains])
        if context.quantification:
            feature.update(quant_target_id=feature_id,quant_exact_mz=float(_mass(_parse(formula),polarity)))
            inferred_quant_targets[feature_id] = dict(head=head, double_bonds=hypothesis["double_bonds"],
                                                      chain_features=inferred_chain_response(assignments))


def _feature_groups(traces, context):
    features,standards,chromatograms,inferred = [],[],[],{}
    for track in traces:
        target,adduct,mz = track.target,track.adduct,track.mz
        rt,trace,peaks = track.rt,track.intensity,track.peaks
        chromatograms.append(dict(target_id=target["id"],name=target["name"],adduct=adduct,mz=mz,rt=rt,intensity=trace))
        integrations = integrate_rplc_peaks(rt,trace,peaks) if context.quantification else [None]*len(peaks)
        group,prefix = (standards,"ISF") if track.standard else (features,"F")
        for peak,integration in zip(peaks,integrations):
            group.append(_make_feature(track,peak,integration,f"{prefix}{len(group)+1}",context,inferred))
    return features,standards,chromatograms,inferred


def _cluster_report(analyte_groups, all_by_id, sample_id, quantification, warnings):
    clusters=[]
    counted_signals=set()
    for i,group in enumerate(analyte_groups,1):
        target=all_by_id[group[0]["target_id"]]
        clean=[f for f in group if (f["is_primary_peak"] or (f["targeted_quantification"] and f["duplicate_status"] == "not_ranked"))
               and not f["flags"] and f["adduct"]!="H-H2O"]
        rep=max(clean or group,key=lambda f:f["area"])
        cluster_id=f"A{i}"
        if not clean and (rep["flags"] or rep["adduct"] == "H-H2O"):
            flags = {row["flag"] for row in rep["flags"]}
            message = "超出 ECN 保留时间容差" if OUTLIER in flags else "不符合定量条件"
            warnings.append(f'{target["name"]} 在 {rep["rt_apex"]:.3f} min {message}。')
        qualified=bool(clean)
        if quantification is None and qualified and rep["signal_id"]:
            if rep["signal_id"] in counted_signals:
                qualified=False
                rep["flags"].append({"flag":"Shared_Analyte_Signal"})
            counted_signals.add(rep["signal_id"])
        for f in group:
            f.update(adduct_cluster_id=cluster_id, quantifier=f is rep and qualified)
        clusters.append(dict(sample_id=sample_id,adduct_cluster_id=cluster_id,raw_rt=rep["raw_rt"],
                             target_name=target["name"],feature_ids=[f["id"] for f in group],
                             adducts=[f["adduct"] for f in group],quantifier_id=rep["id"] if qualified else None,area=rep["area"] if qualified else None))
    return clusters


def _quantify(features, standard_features, standard_groups, analyte_groups, all_by_id, quant_settings, ms1_ppm,
              candidate_specs, target_trace, clusters, warnings):
    donor_monitors = {}
    candidate_peaks = {}
    for feature in features + standard_features:
        spec_key = (feature["target_id"],feature["adduct"],feature["formula"])
        key = (feature.get("quant_target_id",feature["target_id"]),feature["adduct"])
        if spec_key not in candidate_specs or key in donor_monitors or feature["flags"]:
            continue
        signature, components = candidate_specs[spec_key]
        if signature not in candidate_peaks:
            _, rt, trace = target_trace(*signature)
            peaks = detect_features(rt, trace)
            integrations = integrate_rplc_peaks(rt, trace, peaks, fit_tail=False)
            candidate_peaks[signature] = [(peak["rt_apex"], integral["trace"])
                                          for peak, integral in zip(peaks, integrations)]
        donor_monitors[key] = (signature[0], components, candidate_peaks[signature])
    quant_report = quantify_groups(analyte_groups + standard_groups, all_by_id, quant_settings, ms1_ppm,
                                   donor_monitors=donor_monitors)
    for cluster, group in zip(clusters, analyte_groups):
        original = next((f for f in group if f["id"] == cluster["quantifier_id"]), group[0])
        representative = next((f for f in group if f["quantifier"]), original)
        cluster.update(quantifier_id=representative["id"] if representative["quantifier"] else None,
                       raw_rt=representative["raw_rt"],
                       area=representative["area"] if representative["quantifier"] else None)
        cluster.update({key: representative[key] for key in QUANT_FIELDS})
    for rejected in quant_report["rejected_standard_peaks"]:
        warnings.append(f'内标 {rejected["is_name"]} 的峰 {rejected["feature_id"]} 未进入校准：'
                        + " | ".join(rejected["flags"]))
    for warning in quant_report["qc_warnings"]:
        warnings.append(f'IS_QC_Warning · {warning["is_name"]}（{warning["lipid_class"]}）已从匹配响应曲线剔除。')
    return quant_report


def _publish_result(output, features, catalog, topology, reader, fcg, include_catalog, ms2_sink):
    for feature in features:
        feature.pop("_trace")
        feature.pop("_quant_signal", None)
        feature.pop("_quant_chain_features", None)
        feature.pop("_isf_target",None)
        feature.pop("_isf_products",None)
        feature.pop("quant_target_id",None)
        feature.pop("quant_exact_mz",None)
    warnings = output["warnings"]
    count=defaultdict(int)
    for scan in catalog:
        count[f"MS{scan.level}"]+=1
    if any(p[1]["mode"] not in ROUTES for p in topology.links.values()):
        warnings.append("部分二级谱的碎裂方式未知或属于其他类型，已单独保留。")
    if topology.survey.get(0):
        warnings.append("部分 MS1 缺少极性标签，已排除于正负离子 XIC。")
    output.update(scan_counts=dict(count),
                  decoded_scans=reader.decoded_scans,features=features)
    if fcg is not None:
        output["identified_lipids"]=finalize_fcg(features,fcg)
        output["identified_fields"]=IDENTIFIED_FIELDS
        output["deconvolution_mode"]=fcg["deconvolution_mode"]
    if include_catalog:
        entries=map(asdict,catalog)
        output.update(catalog=entries if ms2_sink is not None else list(entries),topology=topology.data(lazy=ms2_sink is not None))
    return output


def _target_trace(survey, xic_cache, mz, polarity):
    scans = survey[polarity]
    trace = xic_cache[polarity][mz] if scans else ()
    if any(b.rt-a.rt <= 1e-10 for a,b in zip(scans,scans[1:])):
        scans, trace = _collapse_equal_times(scans, trace)
    return scans, [scan.rt for scan in scans], trace



def _validate_analysis(ms1_ppm, ms2_ppm, min_height, polarity, fallback_mode):
    if not (0<ms1_ppm<=500 and 0<ms2_ppm<=500 and math.isfinite(min_height) and min_height>=0):
        raise ValueError("质量容差须大于 0 且不超过 500 ppm，峰高须有效")
    if fallback_mode not in ROUTES|{None}:
        raise ValueError("碎裂方式无效")
    if polarity not in (None,1,-1):
        raise ValueError("检索极性必须为正、负或两者")


def _analyze(reader,target_specs,resources,*,compact_xics,sample_id=None,ms1_ppm=None,ms2_ppm=None,min_height=0.0,
            fallback_mode=None,include_catalog=False,polarity=None,
            quantification=None,ms2_sink=None,identification=True,deconvolution_mode=None,
            peak_picking_mode: PeakPickingMode = "ms2_triggered", ms2_rt_tol_min=.03, ms2_rt_tol_max=.10):
    """Extract, identify, and quantify target features from one DDA run."""
    picking = DdaPeakPicking(peak_picking_mode,float(ms2_rt_tol_min),float(ms2_rt_tol_max))
    metadata = dict(reader.metadata)
    ms1_ppm = float(ms1_ppm if ms1_ppm is not None else metadata["suggested_ms1_ppm"])
    ms2_ppm = float(ms2_ppm if ms2_ppm is not None else metadata["suggested_ms2_ppm"])
    _validate_analysis(ms1_ppm,ms2_ppm,min_height,polarity,fallback_mode)
    fcg = fcg_settings(identification,ms1_ppm,deconvolution_mode)
    targets,standards,quant_settings = _prepare_targets(target_specs,quantification,polarity)
    all_targets = targets+standards
    catalog,warnings = _prepare_catalog(reader,quantification)
    topology = ScanTopology(catalog,fallback_mode,reader)
    signatures,candidate_specs,isotope_windows = _trace_signatures(all_targets,fcg,quant_settings,ms1_ppm)
    xic_cache = _extract_xics(reader,signatures,topology,ms1_ppm,resources,isotope_windows)
    target_trace = partial(_target_trace,topology.survey,xic_cache)
    traces = _collect_dda_traces(all_targets,target_trace,topology,picking,ms1_ppm,min_height,compact_xics)
    if len(traces) > 1:
        _exclusive_dda_ownership(traces)
    context = _FeatureContext(reader,sample_id,ms1_ppm,ms2_ppm,peak_picking_mode,fcg,quant_settings is not None,ms2_sink)
    features,standard_features,xics,inferred = _feature_groups(traces,context)
    by_id = {t["id"]:t for t in all_targets} | inferred
    _isf(features,by_id,ms1_ppm,ms2_ppm)
    apply_retention_filter(features,standard_features,by_id)
    if fcg is not None:
        rescue_ms1(features,by_id)
    rank_primary_peaks(features)
    analyte_groups = _adduct_clusters(features,targets)
    clusters = _cluster_report(analyte_groups,by_id,sample_id,quantification,warnings)
    output = dict(sample_id=sample_id,metadata=metadata,ms1_ppm=ms1_ppm,ms2_ppm=ms2_ppm,
                  **asdict(picking),clusters=clusters,xics=xics,warnings=warnings)
    if quant_settings is not None:
        for feature in features:
            rows = [r for r in (feature.get("_fcg") or {}).get("assignments",()) if r["is_primary_peak"]]
            if rows:
                feature["_quant_chain_features"] = inferred_chain_response(rows)
        output["quantification"] = _quantify(features,standard_features,_adduct_clusters(standard_features,standards),
                                             analyte_groups,by_id,quant_settings,ms1_ppm,candidate_specs,target_trace,
                                             clusters,warnings)
    return _publish_result(output,features,catalog,topology,reader,fcg,include_catalog,ms2_sink)
