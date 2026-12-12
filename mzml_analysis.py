"""Stateless, single-file mzML extraction and evidence reporting for LipidMS."""
from __future__ import annotations

from bisect import bisect_left,bisect_right
from collections import defaultdict
from dataclasses import asdict
from functools import lru_cache
import math

from ead import generate_ead,match_spectrum,parse_chain
from lipid_ms import calculate,_parse,_acyl,_combine,_mass,_ion,_RULES
from mzml_signal import (at_time,bounds,clean_spectrum,detect_features,intensity_at,
                         localize_chimeric,merge_spectra,pearson,score_fragments)

EVIDENCE={"MS1_Only":0,"Unresolved_MS2":0,"Species":1,"Molecular Species":2,"sn-position":3,
          "Double-bond position":4,"Double-bond geometry":5}
ROUTES={"CID","HCD","EAD"}
ISOTOPE={
    "C":[(1,1.00335484,.0107/.9893)],"H":[(1,1.00627675,.000115/.999885)],
    "N":[(1,.99703489,.00364/.99636)],"O":[(1,1.004217,.00038/.99757),(2,2.004245,.00205/.99757)],
    "S":[(1,.999388,.0075/.9499),(2,1.995796,.0425/.9499)],
    "K":[(2,1.998119,.0673/.9326)],"Cl":[(2,1.99705,.2424/.7576)]
}


def _ppm(observed,mz):
    return abs(observed-mz)/mz*1e6


def _cohort(scan,pre):
    return (pre["mode"],scan.polarity,round(pre["center"] or 0,2),pre["low"],pre["high"])


class ScanTopology:
    def __init__(self, scans, dia_width=3., fallback_mode=None):
        self.scans=scans
        self.survey=defaultdict(list)
        self.links={}
        self.by_parent=defaultdict(list)
        self.precursors=defaultdict(list)
        self.wide=[]
        self.cohorts=defaultdict(list)
        lookup={s.id:s for s in scans}
        previous={}
        for s in scans:
            if s.level==1 and s.rt is not None:
                self.survey[s.polarity].append(s)
        for survey in self.survey.values():
            survey.sort(key=lambda scan:scan.rt)
        survey_times={sign:[s.rt for s in survey] for sign,survey in self.survey.items()}
        for s in scans:
            if s.level==1:
                previous[s.polarity]=s
            elif s.level==2:
                for index,p0 in enumerate(s.precursors):
                    p=dict(p0)
                    if p["mode"]=="unknown" and fallback_mode:
                        p["mode"]=fallback_mode
                    parent=lookup.get(p["ref"])
                    if parent and (parent.level!=1 or (s.polarity and parent.polarity and s.polarity!=parent.polarity)):
                        parent=None
                    if parent is None and s.rt is not None:
                        candidates=[]
                        for sign in dict.fromkeys((s.polarity,0)):
                            times=survey_times.get(sign,[])
                            at=bisect_right(times,s.rt)-1
                            while at>=0 and self.survey[sign][at].offset>=s.offset:
                                at-=1
                            if at>=0:
                                candidates.append(self.survey[sign][at])
                        parent=max(candidates,key=lambda scan:(scan.rt,scan.offset),default=None)
                    elif parent is None:
                        parent=previous.get(s.polarity) or previous.get(0)
                    p["wide"]=p["low"] is not None and p["high"] is not None and p["low"]+p["high"]>=dia_width
                    polarity=s.polarity or (parent.polarity if parent else 0)
                    self.links[(s.id,index)]=(s,p,parent,polarity)
                    if parent:
                        self.by_parent[parent.id].append((s.id,index))
                    if p["wide"] and p["center"] is not None:
                        self.wide.append((s.id,index))
                        self.cohorts[_cohort(s,p)].append((s.id,index))
                    else:
                        masses=[e["mz"] for e in p["selected"] if e["mz"] and abs(e["charge"] or 1)==1]
                        if not p["selected"] and p["center"] is not None:
                            masses=[p["center"]]
                        for mz in masses:
                            self.precursors[math.floor(mz)].append((mz,s.id,index))
        for scans in self.survey.values():
            scans.sort(key=lambda s:s.rt)

    def compatible(self,mz,polarity,ppm):
        delta=mz*ppm*1e-6
        keys=set()
        for bucket in range(math.floor(mz-delta),math.floor(mz+delta)+1):
            keys.update((sid,j) for m,sid,j in self.precursors.get(bucket,[]) if abs(m-mz)<=delta)
        for key in self.wide:
            _,p,_,_=self.links[key]
            if p["center"]-p["low"]<=mz<=p["center"]+p["high"]:
                keys.add(key)
        individual={}
        for key in keys:
            scan,pre,parent,sign=self.links[key]
            if sign in (0,polarity) and scan.rt is not None:
                # If a file lists multiple precursors for a scan, include its peak array once.
                rank=(pre["wide"],abs((pre["center"] or mz)-mz),key[1])
                if scan.id not in individual or individual[scan.id][0]>rank:
                    individual[scan.id]=(rank, (scan,pre,parent,sign))
        return sorted((group[1] for group in individual.values()),key=lambda item:(item[0].rt,item[0].id))

    def data(self):
        return dict(spectrum_to_ms1=[dict(ms2=key[0],precursor_index=key[1],ms1=p.id if p else None,
                                        mode=pre["mode"],energy=pre["energy"],isolation=pre)
                                    for key,(_,pre,p,_) in self.links.items()],
                    ms1_to_ms2=dict(self.by_parent))


def _isotopes(spectrum,mz,formula,ppm):
    atoms=_parse(formula) if formula else {}
    xs,ys=spectrum
    m0=intensity_at(spectrum,mz,ppm)
    candidates=[{0.:1.},{},{}]
    for element,terms in ISOTOPE.items():
        for _ in range(atoms.get(element,0)):
            for order in (2,1):
                for step,shift,ratio in terms:
                    if step<=order:
                        for other,weight in tuple(candidates[order-step].items()):
                            key=round(shift+other,7)
                            candidates[order][key]=candidates[order].get(key,0)+ratio*weight
    out={}
    for order,distribution in enumerate(candidates[1:],1):
        significant=[(d,r) for d,r in distribution.items() if r>=.0001]
        positions=set()
        for shift,_ in significant:
            lo,hi=bounds(xs,mz+shift,ppm)
            positions.update(range(lo,hi))
        expected=sum(distribution.values())
        measured=sum(ys[i] for i in positions)/m0 if m0 else None
        out[f"M{order}"]={"expected_ratio":expected if formula else None,"observed_ratio":measured if formula else None,
                          "status":("unavailable" if not formula or not m0 or expected<=0 else
                                    "missing" if not measured else "consistent" if .5*expected<=measured<=2*expected else "mismatch")}
    half=intensity_at(spectrum,mz+.50167742,ppm)
    return {"M0_intensity":m0,**out,"half_spacing_intensity":half,"possible_multicharge":bool(m0 and half>=.1*m0)}


def _purity(reader,parent,pre,mz,ppm):
    if parent is None:
        return None,"Purity_Unavailable","no_parent"
    center=pre["center"]
    if center is None:
        center=next((s["mz"] for s in pre["selected"] if s["mz"]),mz)
    low,high=pre["low"],pre["high"]
    actual=low is not None and high is not None
    low,high=low if low is not None else .5, high if high is not None else .5
    xs,ys=reader.peaks(parent)
    lo,hi=bisect_left(xs,center-low),bisect_right(xs,center+high)
    target0,target1=bounds(xs,mz,ppm)
    total=sum(ys[lo:hi])
    value=sum(ys[max(lo,target0):min(hi,target1)])/total if total else None
    flag="Purity_Unavailable" if value is None else "Clean_MS2" if value>=.70 else "Chimeric_MS2"
    return value,flag,"metadata" if actual else "estimated_window"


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
                    ions={"target":{"mz":mz,"formula":None,"z":polarity,"label":"给定 m/z"}},neutral_mass=None)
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
               precursors=precursors,ms2_by_precursor={},neutral_mass=str(_mass(neutral)))
    else:
        d=calculate(head,[p["label"] for p in parsed],ordered=ordered)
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
                ordered=ordered,sn_position=spec.get("sn_position"),ions={k:d["precursors"][k] for k in dict.fromkeys(names)},
                cid=d["ms2_by_precursor"],family="SP" if sph else "GP",neutral_mass=d["neutral_mass"])


def _ead_reference(target,adduct):
    if target["head"] and target.get("base")!="DG" and adduct in ("H","Na"):
        return generate_ead(target["head"],target["chains"],adduct=adduct,
                            ordered=target["ordered"],sn_position=target.get("sn_position"))
    return None


def _theory(target,key,mode,cut,ead_reference=None):
    if mode not in ROUTES or not target["head"]:
        return []
    if mode=="EAD":
        return ead_reference["fragments"] if ead_reference else []
    cid=target["cid"].get(key,[])
    return [f for f in cid if f.get("kind")!="intermediate"
            and not (target["base"]=="PC" and f["mz"] in {"224.1046","224.0682","226.0839"})
            and (cut is None or float(f["exact_mz"])>=cut)]


def _ms2_for_feature(reader,topology,target,key,ion,feature,scans,trace,links,ms1_ppm,ms2_ppm,ead_ref):
    mz=float(ion.get("exact_mz",ion["mz"]))
    rt=[s.rt for s in scans]
    runs=defaultdict(list)
    records=[]
    for scan,pre,parent,_ in links:
        if not feature["rt_start"]<=scan.rt<=feature["rt_end"]:
            continue
        purity,flag,window=_purity(reader,parent,pre,mz,ms1_ppm)
        raw=reader.peaks(scan)
        mode=pre["mode"]
        record=dict(id=scan.id,rt=scan.rt,parent_id=parent.id if parent else None,
                    purity=purity,purity_flag=flag,purity_window=window,dia=pre["wide"],mode=mode,energy=pre["energy"],
                    isolation_center=pre["center"],isolation_lower=pre["low"],isolation_upper=pre["high"])
        records.append(record)
        runs[mode].append((record,clean_spectrum(raw,mode),scan,raw))
    tracks={}
    for mode,entries in runs.items():
        mixed=[entry for entry in entries if entry[0]["dia"] or entry[0]["purity_flag"]=="Chimeric_MS2"]
        clean=[entry for entry in entries if entry not in mixed]
        deconv={}
        clean_products=[entry[1] for entry in clean]
        if mixed:
            # Deconvolve within comparable acquisition windows; changing DIA tiles give invalid traces.
            cohorts=defaultdict(list)
            for entry in mixed:
                r=entry[0]
                cohorts[(round(r["isolation_center"],2) if r["isolation_center"] is not None else None,r["isolation_lower"],r["isolation_upper"])].append(entry)
            for i,group in enumerate(cohorts.values()):
                times=[entry[0]["rt"] for entry in group]
                filt,detail=localize_chimeric([entry[1] for entry in group],times,[at_time(rt,trace,t) for t in times],ms2_ppm)
                deconv[f"window{i+1}"]=detail
                if filt is not None:
                    clean_products.extend(filt)
        consensus=merge_spectra(clean_products,ms2_ppm)
        unfiltered=merge_spectra([r[1] for r in entries],ms2_ppm)
        apex=min(entries,key=lambda r: (abs(r[0]["rt"]-feature["rt_apex"]),-sum(y for _,y in r[1])))
        cutoffs=[_trap_cutoff(reader.metadata,e[2],mode,mz) for e in entries]
        cutoff=min(cutoffs) if cutoffs and all(c is not None for c in cutoffs) else None
        theory=_theory(target,key,mode,cutoff,ead_ref)
        score=score_fragments(theory,consensus,ms2_ppm)
        geometry=[]
        if mode=="EAD" and ead_ref:
            # Compare intensities only within one KE. Mixed or unknown energies remain in consensus for localization.
            per_energy=defaultdict(list)
            for r,peaks,_,_ in clean:
                ke={v for e in r["energy"] if e["kind"]=="KE" for v in e["values"]}
                if len(ke)==1:
                    per_energy[next(iter(ke))].append(peaks)
            for ke,sets in sorted(per_energy.items()):
                to_match=[dict(mz=x,intensity=y) for x,y in merge_spectra(sets,ms2_ppm)]
                geo=match_spectrum(ead_ref,to_match,tolerance=ms2_ppm,energy=ke)["geometry"]
                geometry.extend(dict(g,energy=ke) for g in geo)
        tracks[mode]=dict(consensus=consensus,unfiltered_consensus=unfiltered,
                          apex_spectrum={"scan_id":apex[0]["id"],"rt":apex[0]["rt"],"original_profile":apex[2].profile,
                                         "spectrum":list(zip(*apex[3]))},
                          deconvolution=deconv,low_mass_cutoff=cutoff,scans=len(entries),score=score,geometry=geometry)
    return records,tracks


def _track_evidence(target,features,ead_refs):
    if not target["head"]:
        return target["name"],"MS1_Only"
    parsed=target["parsed"]
    composition=target["head"]+" "
    carbon=sum(c["C"] for c in parsed)
    db=sum(c["D"] for c in parsed)
    sph=target["family"]=="SP"
    if sph:
        hydroxyl={"m":1,"d":2,"t":3}[parsed[0]["hydroxyl_type"]]+int(len(parsed)==2 and parsed[1]["is_alpha_oh"])
        composition+=f"{carbon}:{db};O{hydroxyl}"
    else:
        prefix={"alkyl_O":"O-","alkenyl_P":"P-"}.get(parsed[0]["linkage"],"")
        composition+=f"{prefix}{carbon}:{db}"
    hits=[]
    has_ms2=False
    for f in features:
        has_ms2|=bool(f["ms2_scans"])
        for mode,track in f["tracks"].items():
            hits.extend((f["adduct"],mode,hit) for hit in track["score"]["hits"])
    class_confirmed=any(
        r.get("layer")=="headgroup" or r.get("kind") in ("head","metal_head","choline")
        or (r.get("kind")=="loss" and not r.get("chain") and any(word in r["name"] for word in ("磷酸","头基")))
        or (sph and target["base"]!="SM" and r.get("layer")=="lcb")
        for _,_,hit in hits for r in hit["fragments"])
    chains=set()
    regio={}
    ladder=defaultdict(set)
    ladder_candidates=[]
    calls=defaultdict(set)
    for adduct,mode,hit in hits:
        fs=hit["fragments"]
        candidates={r.get("chain") for r in fs if r.get("kind") in ("rcoo","acylium","amide","vinyl_amide","amide_anion","lcb")}
        if len(candidates)==1:
            chains.update(candidates-{None})
        regions={r.get("hypothesis") for r in fs if r.get("layer")=="regio"}
        if len(regions)==1:
            h=next(iter(regions))
            ref=ead_refs.get(adduct)
            if ref and h:
                hypo=next((v for v in ref["hypotheses"] if v["id"]==h),None)
                if hypo:
                    seq=tuple(c["label"] for c in hypo["chains"])
                    regio[(seq,tuple(c["sn_position"] for c in hypo["chains"]))]=hypo
        if sph:
            for r in fs:
                if r.get("layer")=="lcb" and r.get("chain") and r.get("source_chain")=="LCB":
                    chains.add(r["chain"])
        paths={(r.get("source_chain"),r.get("bond"),r.get("chain"),r.get("hypothesis")) for r in fs if r.get("role")=="allylic_diagnostic_pair" and r["layer"]=="ladder"}
        if paths:
            ladder_candidates.append(paths)
    unique_labels={c["label"] for c in parsed}
    chain_confirmed=unique_labels.issubset(chains)
    if sph and len(parsed)==2 and parsed[0]["label"] in chains:
        # LCB diagnostic evidence plus the targeted precursor formula constrains the remaining N-acyl composition.
        if any(r.get("layer")=="lcb" and r.get("source_chain")=="LCB"
               for _,_,hit in hits for r in hit["fragments"]):
            chain_confirmed=True
    if not sph and len(parsed)>1 and len(unique_labels)==1 and not regio:
        chain_confirmed=False
    if not class_confirmed:
        return composition,"Unresolved_MS2" if has_ms2 else "MS1_Only"
    if not regio and not chain_confirmed:
        return composition,"Species"
    if not sph and len(regio)==1:
        hypothesis=next(iter(regio.values()))
        cs=hypothesis["chains"]
        level="sn-position"
    elif sph and chain_confirmed:
        cs=parsed
        hypothesis={"id":"SP"}
        level="Molecular Species"
    else:
        return target["head"]+" "+("_".join(c["label"] for c in parsed)),"Molecular Species"
    for paths in ladder_candidates:
        compatible={p for p in paths if p[3]==hypothesis["id"]}
        if len(compatible)==1:
            source,bond,label,h=next(iter(compatible))
            ladder[(source,label,h)].add(bond)
    for feat in features:
        track=feat["tracks"].get("EAD",{})
        for g in track.get("geometry",[]):
            if g["hypothesis"]!=hypothesis["id"] or g["classification"] not in ("E","Z"):
                continue
            for site in g["db_positions"]:
                calls[(g["source_chain"],g["chain"],site)].add(g["classification"])
    positional=False
    stereochemical=True
    labels=[]
    for i,c in enumerate(cs):
        source=("LCB" if i==0 else "NAcyl") if sph else f'sn{c["sn_position"]}'
        detected=ladder[(source,c["label"],hypothesis["id"])]
        parts=[]
        for site in c["db_positions"] or []:
            if site-1 not in detected or site+1 not in detected:
                continue
            configs=calls[(source,c["label"],site)]
            geometry=next(iter(configs)) if len(configs)==1 else ""
            positional=True
            stereochemical &= bool(geometry)
            parts.append(str(site)+geometry)
        label=c["label"]
        if parts:
            label+=("("+",".join(parts)+")")
        if len(parts)!=c["D"]:
            stereochemical=False
        labels.append(label)
    if positional:
        level="Double-bond geometry" if stereochemical else "Double-bond position"
    if not sph and len(labels)==1 and cs[0]["sn_position"]==2:
        labels.insert(0,"0:0")
    return target["head"]+" "+"/".join(labels),level


def _adduct_clusters(features,targets):
    groups=[]
    for target in targets:
        feats=sorted([f for f in features if f["target_id"]==target["id"]],key=lambda f:f["rt_apex"])
        for f in feats:
            compatible=[]
            for g in groups:
                if g[0]["target_id"]!=target["id"] or any(a["adduct"]==f["adduct"] for a in g):
                    continue
                if all(abs(a["rt_apex"]-f["rt_apex"])<=.03 and (_pair_shape(a,f) or -1)>.85 for a in g):
                    compatible.append(g)
            if compatible:
                min(compatible,key=lambda g:abs(g[0]["rt_apex"]-f["rt_apex"])).append(f)
            else:
                groups.append([f])
    return groups


def _pair_shape(a,b):
    rt1,y1=a["_trace"]
    rt2,y2=b["_trace"]
    lo=max(a["rt_start"],b["rt_start"])
    hi=min(a["rt_end"],b["rt_end"])
    if lo>=hi:
        return None
    grid=sorted({t for t in rt1+rt2 if lo<=t<=hi})
    return pearson([at_time(rt1,y1,t) for t in grid],[at_time(rt2,y2,t) for t in grid])


def _isf(features,target_by_id,reader,topology,ms1_ppm,ms2_ppm):
    water=float(_mass(_parse("H2O")))
    potential=[]
    for child in features:
        ct=target_by_id[child["target_id"]]
        for parent in features:
            if parent is child or parent["height"]<=child["height"] or abs(parent["rt_apex"]-child["rt_apex"])>=.02:
                continue
            pt=target_by_id[parent["target_id"]]
            if child["polarity"]!=parent["polarity"]:
                continue
            kind=None
            if ct.get("head")=="LPC" and pt.get("head")=="PC" and any(c["label"]==ct["parsed"][0]["label"] for c in pt["parsed"]):
                kind="PC → LPC"
            if pt.get("base") in ("Cer","DG") and child["polarity"]==1 and parent["adduct"]=="H" and _ppm(child["mz"],parent["mz"]-water)<=ms1_ppm:
                kind="源内脱水"
            if kind and (_pair_shape(parent,child) or -1)>.85:
                potential.append((child,parent,kind))
    for child,parent,kind in potential:
        child["flags"].append({"flag":"Suspected_ISF_Artifact","parent_feature_id":parent["id"],"path":kind})
    # Infer a PC parent even when the target list includes only LPC, using
    # coelution, an acyl increment and a class diagnostic in a parent MS2 scan.
    for child in features:
        ct=target_by_id[child["target_id"]]
        if child["flags"] or ct.get("head")!="LPC" or child["adduct"] not in ("H","Na"):
            continue
        rt,trace=child["_trace"]
        scans=topology.survey.get(child["polarity"],[])
        times=[s.rt for s in scans]
        lo=bisect_left(times,child["rt_start"])
        hi=bisect_right(times,child["rt_end"])
        scan_slice=scans[lo:hi]
        if len(scan_slice)<4:
            continue
        peak_survey=min(scan_slice,key=lambda s:abs(s.rt-child["rt_apex"]))
        masses,signal=reader.peaks(peak_survey)
        potential_mz=[]
        for mz,intensity in zip(masses,signal):
            if intensity>child["height"] and 26<mz-child["mz"]<550:
                potential_mz.append(mz)
        increments=sorted((float(_mass({"C":c,"H":2*c-2*d-2,"O":1})),c,d)
                          for c in range(8,37) for d in range(min(10,c//2-1)+1))
        inc_masses=[r[0] for r in increments]
        for mz in potential_mz:
            delta=mz-child["mz"]
            tol=mz*ms1_ppm*1e-6
            a,b=bisect_left(inc_masses,delta-tol),bisect_right(inc_masses,delta+tol)
            if a==b:
                continue
            candidates=topology.compatible(mz,child["polarity"],ms1_ppm)
            parent_hit=False
            for p,pre,parent,_ in candidates:
                if pre["wide"] or pre["mode"] not in ROUTES or abs(p.rt-child["rt_apex"])>.055:
                    continue
                spec=reader.peaks(p)
                if _purity(reader,parent,pre,mz,ms1_ppm)[1]!="Chimeric_MS2" and intensity_at(spec,184.07332135,ms2_ppm)>0:
                    parent_hit=True;break
            if not parent_hit:
                continue
            parent_trace=[intensity_at(reader.peaks(s),mz,ms1_ppm) for s in scan_slice]
            parent_apex=scan_slice[max(range(len(parent_trace)),key=parent_trace.__getitem__)].rt
            shape=pearson(parent_trace,[at_time(rt,trace,s.rt) for s in scan_slice])
            if abs(parent_apex-child["rt_apex"])<.02 and shape is not None and shape>.85:
                child["flags"].append({"flag":"Suspected_ISF_Artifact","parent_feature_id":None,
                                       "parent_mz":mz,"path":"候选 PC → LPC","shape_r":shape})
                break


def analyze(reader,target_specs,*,sample_id=None,ms1_ppm=None,ms2_ppm=None,min_height=0.0,
            dia_width=3.,fallback_mode=None,search="targeted",include_catalog=False,reverse_min_hits=2):
    """Run one file independently. Reverse search seeds local XICs using a supplied lipid library."""
    metadata=dict(reader.metadata)
    ms1_ppm=float(ms1_ppm if ms1_ppm is not None else metadata["suggested_ms1_ppm"])
    ms2_ppm=float(ms2_ppm if ms2_ppm is not None else metadata["suggested_ms2_ppm"])
    if not (0<ms1_ppm<=500 and 0<ms2_ppm<=500 and math.isfinite(min_height) and min_height>=0 and math.isfinite(dia_width) and dia_width>0):
        raise ValueError("质量容差须大于 0 且不超过 500 ppm，峰高和 DIA 窗口参数须有效")
    if fallback_mode not in ROUTES|{None} or search not in {"targeted","reverse"}:
        raise ValueError("搜索方式或碎裂方式无效")
    targets=[_normalize_target(s,i) for i,s in enumerate(target_specs,1)]
    if not targets:
        raise ValueError("至少提供一个靶向目标")
    if search=="reverse" and not any(t["head"] for t in targets):
        raise ValueError("逆向检索须提供至少一个带结构的脂质目标")
    topology=ScanTopology(reader.scans,dia_width,fallback_mode)
    features=[]
    chromatograms=[]
    xic_cache=defaultdict(list)
    if search=="targeted":
        for sign,scans_of_sign in topology.survey.items():
            ions=[(t["id"],key,float(ion["mz"]),ion["z"]) for t in targets for key,ion in t["ions"].items()
                  if sign in (0,ion["z"])]
            if not ions:
                continue
            for scan in scans_of_sign:
                spectrum=reader.peaks(scan)
                for target_id,key,mz,polarity in ions:
                    xic_cache[(target_id,key,sign)].append(intensity_at(spectrum,mz,ms1_ppm))
    ead_by_target={}
    warnings=[]
    for t in targets:
        ead_refs={key:_ead_reference(t,key) for key in t["ions"]}
        ead_by_target[t["id"]]=ead_refs
        for key,ion in t["ions"].items():
            mz,polarity=float(ion.get("exact_mz",ion["mz"])),ion["z"]
            links=topology.compatible(mz,polarity,ms1_ppm)
            if search=="reverse":
                seeds=[]
                for scan,pre,parent,_ in links:
                    mode=pre["mode"]
                    theory=_theory(t,key,mode,_trap_cutoff(metadata,scan,mode,mz),ead_refs[key])
                    if theory:
                        score=score_fragments(theory,clean_spectrum(reader.peaks(scan),mode),ms2_ppm)
                        if score["matched_count"]>=reverse_min_hits:
                            seeds.append(scan.rt)
                if not seeds:
                    continue
                seeds.sort()
            scans=sorted(topology.survey.get(polarity,[])+topology.survey.get(0,[]),key=lambda s:s.rt)
            if search=="reverse":
                def near(s):
                    i=bisect_left(seeds,s.rt)
                    return any(abs(s.rt-seeds[j])<=.65 for j in (i-1,i) if 0<=j<len(seeds))
                scans=[s for s in scans if near(s)]
            if not scans:
                continue
            rt=[s.rt for s in scans]
            if search=="targeted":
                pos=defaultdict(int)
                trace=[]
                for scan in scans:
                    sign=scan.polarity
                    trace.append(xic_cache[(t["id"],key,sign)][pos[sign]])
                    pos[sign]+=1
            else:
                trace=[intensity_at(reader.peaks(s),mz,ms1_ppm) for s in scans]
            peaks=detect_features(rt,trace,min_height=min_height)
            if search=="reverse":
                peaks=[p for p in peaks if bisect_left(seeds,p["rt_start"])<bisect_right(seeds,p["rt_end"])]
            chromatograms.append(dict(target_id=t["id"],name=t["name"],adduct=key,mz=mz,rt=rt,intensity=trace))
            for peak in peaks:
                index=peak.pop("apex_index")
                peak.pop("left_index");peak.pop("right_index")
                records,tracks=_ms2_for_feature(reader,topology,t,key,ion,peak,scans,trace,links,ms1_ppm,ms2_ppm,ead_refs[key])
                isotope=_isotopes(reader.peaks(scans[index]),mz,ion["formula"],ms1_ppm)
                features.append(dict(peak,id=f"F{len(features)+1}",target_id=t["id"],target_name=t["name"],sample_id=sample_id,
                    raw_rt=peak["rt_apex"],aligned_rt=None,adduct=key,polarity=polarity,mz=mz,formula=ion["formula"],
                    isotope=isotope,ms2_scans=records,tracks=tracks,flags=[],_trace=(rt,trace)))
    _isf(features,{t["id"]:t for t in targets},reader,topology,ms1_ppm,ms2_ppm)
    clusters=[]
    for i,group in enumerate(_adduct_clusters(features,targets),1):
        target=next(t for t in targets if t["id"]==group[0]["target_id"])
        clean=[f for f in group if not f["flags"] and f["adduct"]!="H-H2O"]
        rep=max(clean or group,key=lambda f:f["area"])
        name,level=_track_evidence(target,clean or group,ead_by_target[target["id"]])
        cluster_id=f"A{i}"
        if not clean:
            message="为疑似源内裂解" if rep["flags"] else "仅见脱水离子"
            warnings.append(f'{target["name"]} 在 {rep["rt_apex"]:.3f} min {message}。')
        for f in group:
            f.update(adduct_cluster_id=cluster_id,lipid_name=name,evidence_level=level,quantifier=f is rep and bool(clean))
            f.pop("_trace")
        clusters.append(dict(sample_id=sample_id,adduct_cluster_id=cluster_id,raw_rt=rep["raw_rt"],aligned_rt=None,
                             target_name=target["name"],lipid_name=name,evidence_level=level,feature_ids=[f["id"] for f in group],
                             adducts=[f["adduct"] for f in group],quantifier_id=rep["id"] if clean else None,area=rep["area"] if clean else None))
    count=defaultdict(int)
    for scan in reader.scans:
        count[f"MS{scan.level}"]+=1
    if any(p[1]["mode"] not in ROUTES for p in topology.links.values()):
        warnings.append("部分二级谱的碎裂方式未知或属于其他类型，已保留谱图，未用于三轨定性评分。")
    if topology.survey.get(0):
        warnings.append("部分 MS1 缺少极性标签，已纳入两种极性候选。")
    output=dict(sample_id=sample_id,metadata=metadata,search=search,ms1_ppm=ms1_ppm,ms2_ppm=ms2_ppm,scan_counts=dict(count),
                decoded_scans=reader.decoded_scans,features=features,clusters=clusters,xics=chromatograms,warnings=warnings,
                score_model="unique theoretical masses, weighted matches and Jensen–Shannon similarity")
    if include_catalog:
        output.update(catalog=[asdict(s) for s in reader.scans],topology=topology.data())
    return output
