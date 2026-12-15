"""Exact-mass fragmentation graphs and evidence-limited isomer allocation."""
from bisect import bisect_left, bisect_right
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import isfinite
import re
from dataclasses import dataclass
from typing import Literal, get_args

import networkx as nx
import numpy as np
from scipy.optimize import lsq_linear

from ead import generate_ead, parse_chain
from ecn_rt import RT_FIELDS
from lipid_isotopes import isotope_conflict, isotope_cosine
from primary_peaks import PRIMARY_FIELDS, RT_LINK_FIELDS, species_name
from ead_basis import DEFAULT_BRANCHING_RATIOS, build_ead_diagnostic_basis, validate_branching_ratios
from lipid_ms import _assemble, _mass, _ms2, _parse

FCG_FIELDS = ("Identified_Lipid", "LSI_Confidence_Level", "Isomer_Fraction",
              "FCG_Causal_Score", "Deconvolution_Status", "FCG_Margin", "FCG_Null_ZScore")
ADDUCTS = {"H": 1, "Na": 1, "NH4": 1, "K": 1, "-H": -1, "HCOO": -1, "CH3COO": -1}
HEADS = ("PC", "PE", "LPC", "LPE", "SM", "Cer")
MODE_WEIGHTS = {"EAD": .70, "HCD": .30, "CID": .30}
MODES = tuple(MODE_WEIGHTS)
OBSERVABILITY = {"neutral_loss": .75, "intermediate": .75, "ead_ladder": .35, "allylic_triplet": .35}
MIN_FCG_MARGIN = .05
NULL_MASS_OFFSETS = 7.0513 * np.r_[np.arange(-8, 0), np.arange(1, 9)]
CHAIN_ROLES = {"acyl_anion", "acyl", "lcb"}
GEOMETRY_ENERGY_TOLERANCE = 0.1


DeconvolutionMode = Literal["top1_only","equal_response","calibrated_no_provenance","full_scan_traceable"]
DECONVOLUTION_MODES = get_args(DeconvolutionMode)
DEFAULT_DECONVOLUTION = "full_scan_traceable"
MAX_CONDITION = 25.
MAX_RELATIVE_RESIDUAL = .30


@dataclass(frozen=True, slots=True)
class EADCalibrationProfile:
    branching_ratios: dict[str,float]
    fragment_responses: dict
    measured_branching: bool
    closed_panel: bool


def _fragment_profiles(value):
    response = {}
    for row in value.get("fragment_responses", ()):
        mode, adduct = row["mode"], row["adduct"]
        peaks = [(float(m), float(y)) for m, y in row["peaks"]]
        if mode not in MODES or adduct not in ADDUCTS or not peaks or any(
                not isfinite(m) or m <= 0 or not isfinite(y) or y <= 0 for m, y in peaks):
            raise ValueError("Invalid FCG fragment response profile")
        key = mode, adduct, row["lipid"]
        if key in response:
            raise ValueError("Duplicate FCG fragment response profile")
        response[key] = tuple(sorted(peaks))
    return response


def _geometry_profiles(value):
    geometry = {}
    for row in value.get("geometry", ()):
        head, adduct, chain, site = row["head"], row["adduct"], row["chain"], int(row["position"])
        energy, cutoff_z, cutoff_e = map(float, (row["energy_ev"], row["z_max"], row["e_min"]))
        if head not in HEADS or adduct not in ("H", "Na") or not (
                isfinite(energy) and energy > 0 and -1 <= cutoff_z < cutoff_e <= 1):
            raise ValueError("Invalid FCG geometry calibration")
        geometry[head, adduct, chain, site] = energy, cutoff_z, cutoff_e
    return geometry


def settings(value, ms1_ppm, deconvolution_mode=None):
    if value is False:
        return None
    if value is True:
        value = {}
    if not isinstance(value, dict):
        raise ValueError("FCG identification must be a boolean or an object")
    ppm = float(value.get("precursor_ppm",ms1_ppm))
    if not 0 < ppm <= 500:
        raise ValueError("FCG precursor_ppm must be between 0 and 500")
    mode = deconvolution_mode if deconvolution_mode is not None else value.get("deconvolution_mode",DEFAULT_DECONVOLUTION)
    if mode not in DECONVOLUTION_MODES:
        raise ValueError("Invalid EAD deconvolution mode")
    equal = value.get("assume_equal_response",False)
    if type(equal) is not bool:
        raise ValueError("FCG assume_equal_response must be a boolean")
    floor = float(value.get("minimum_diagnostic_counts",0.))
    if not isfinite(floor) or floor < 0:
        raise ValueError("FCG diagnostic count threshold must be finite and nonnegative")
    response = _fragment_profiles(value)
    branching = value.get("branching_ratios")
    ratios = validate_branching_ratios(branching)
    closed_panel = value.get("ead_closed_calibration_panel",False)
    if type(closed_panel) is not bool:
        raise ValueError("ead_closed_calibration_panel must be a boolean")
    calibration = EADCalibrationProfile(ratios,response,branching is not None and
                                        branching.keys()==DEFAULT_BRANCHING_RATIOS.keys(),closed_panel)
    return dict(precursor_ppm=ppm,assume_equal_response=equal,fragment_responses=response,
                geometry=_geometry_profiles(value),calibration=calibration,
                deconvolution_mode=mode,minimum_diagnostic_counts=floor)


def _chain_options(total_c, total_d, prefix, sph, lyso, acyl_prefix):
    if lyso:
        if 4 <= total_c <= 36 and 0 <= total_d <= min(8, total_c//2-1):
            yield (f"{prefix}{total_c}:{total_d}",), None if prefix else 1
            if not prefix:
                yield (f"{total_c}:{total_d}",), 2
        return
    first_min, first_max = (12, 26) if sph else (4, 36)
    for c1 in range(max(first_min, total_c-36), min(first_max, total_c-4)+1):
        c2 = total_c-c1
        for d1 in range(min(total_d, 8, c1//2-1)+1):
            d2 = total_d-d1
            if d2 <= min(8, c2//2-1):
                yield (f"{prefix}{c1}:{d1}", f"{acyl_prefix}{c2}:{d2}"), None


@lru_cache(maxsize=256)
def candidates(mz, polarity, adduct, head_filter, ppm):
    """Invert homologous-series mass, then confirm every candidate with the formula engine."""
    ch2 = float(_mass(_parse("CH2")))
    h2 = float(_mass(_parse("H2")))
    tolerance = mz*ppm*1e-6
    rows = []
    if head_filter is not None and head_filter not in HEADS:
        return ()
    for head in (head_filter,) if head_filter else HEADS:
        sph = head in ("SM", "Cer")
        lyso = head in ("LPC", "LPE")
        prefixes = ("m", "d", "t") if sph else ("", "O-", "P-")
        ref_c = 16 if lyso else 32
        for prefix, acyl_prefix in product(prefixes, ("","h") if sph else ("",)):
            ref_chains = (f"{prefix}16:0",) if lyso else (f"{prefix}16:0", f"{acyl_prefix}16:0")
            ref = _assemble(head, ref_chains)["precursors"]
            for key, sign in ADDUCTS.items():
                if sign != polarity or (adduct and key != adduct) or key not in ref:
                    continue
                mass = float(ref[key]["exact_mz"])
                for total_d in range(9 if lyso else 17):
                    estimate = ref_c+(mz-mass+h2*total_d)/ch2
                    spread = tolerance/ch2
                    for total_c in range(max(4, int(np.ceil(estimate-spread-1e-8))),
                                         min(72, int(np.floor(estimate+spread+1e-8)))+1):
                        for chains, sn in _chain_options(total_c,total_d,prefix,sph,lyso,acyl_prefix):
                            ion = _assemble(head,chains)["precursors"][key]
                            if abs(float(ion["exact_mz"])-mz) <= tolerance:
                                rows.append((head, chains, sn, key, ion["formula"], total_c, total_d))
    return tuple(rows)


def _edge(graph, parent, child, reaction):
    if parent == child:
        return
    a, b = graph.nodes[parent], graph.nodes[child]
    before, after = _parse(a["formula"]), _parse(b["formula"])
    delta = before.copy()
    delta.subtract(after)
    if a["z"] == b["z"] and all(n >= 0 for n in delta.values()) and any(delta.values()):
        graph.add_edge(parent, child, reaction=reaction, loss_mass=float(_mass(delta)))


@lru_cache(maxsize=768)
def build_graph(head, chains, adduct, mode, sn=None):
    sph = head in ("SM", "Cer")
    labels = tuple(parse_chain(c, ("LCB" if i==0 else "NAcyl") if sph else "GP")["label"]
                   for i,c in enumerate(chains))
    assembled = _assemble(head, labels, ordered=not sph)
    parent = assembled["precursors"][adduct]
    graph = nx.DiGraph()
    graph.add_node("root", mz=float(parent["exact_mz"]), formula=parent["formula"], z=parent["z"],
                   ion_role="precursor", base_weight=0.)
    if mode=="EAD":
        if adduct not in ("H","Na"):
            return graph
        rows = generate_ead(head, chains, adduct=adduct, ordered=not sph, sn_position=sn)["fragments"]
    else:
        rows = _ms2(assembled, adduct)
    intermediates = {}
    named = []
    for row in rows:
        layer, kind = row.get("layer"), row.get("kind")
        if layer=="headgroup" or kind in ("head","metal_head") or "丢失磷酸乙醇胺" in row["name"]:
            role = "headgroup"
        elif layer=="regio" and row["name"] in ("甘油 C1–C2 断裂","游离 C1 羟甲基丢失","sn-1 酯链丢失"):
            role = "sn2_cleavage"
        elif layer=="ladder":
            role = "ead_ladder"
        elif layer=="triplet":
            role = "allylic_triplet"
        elif kind=="rcoo":
            role = "acyl_anion"
        elif kind in ("acylium","amide","amide_anion","vinyl_amide","ether","vinyl_ether"):
            role = "acyl"
        elif layer=="lcb" or kind=="lcb" or (sph and row.get("position")=="LCB"):
            role = "lcb"
        elif kind=="intermediate":
            role = "intermediate"
        else:
            role = "neutral_loss"
        node = row.get("id", f"f{len(graph)}")
        mass = float(row["exact_mz"])
        weight = {"headgroup":.5, "sn2_cleavage":3., "ead_ladder":.4, "allylic_triplet":.5,
                  "acyl_anion":2., "acyl":2., "lcb":2., "intermediate":1.}.get(role,.75)
        graph.add_node(node, mz=mass, formula=row["formula"], z=row["z"], ion_role=role, base_weight=weight,
                       chain=row.get("chain"), bond=row.get("bond"), source_chain=row.get("source_chain"),
                       name=row["name"])
        if kind in ("intermediate","lcb","rcoo"):
            intermediates[row["exact_mz"]] = node
        named.append((node,row))
    demethyl = next((n for n,r in named if r["name"]=="生成去甲基化离子"),"root")
    for node,row in named:
        source = intermediates.get(row.get("exact_start_mz"),"root")
        if graph.nodes[node]["ion_role"]=="acyl_anion":
            source = demethyl
        _edge(graph,source,node,"neutral_loss" if row.get("loss_formula") else "cleavage")
    ladders = {(a["source_chain"],a["bond"]):n for n,a in graph.nodes(data=True) if a["ion_role"]=="ead_ladder"}
    if mode=="EAD":
        for (source,bond), node in ladders.items():
            other = ladders.get((source,bond-2))
            if other and abs(graph.nodes[node]["mz"]-graph.nodes[other]["mz"]-float(_mass(_parse("C2H2")))) <= .0001:
                _edge(graph,node,other,"ladder_cooccurrence")
    return graph


class Spectrum:
    def __init__(self, peaks, ppm, *, noise_floor=0., low_mass_cutoff=None, precursor_mz=None, sources=None):
        self.low_mass_cutoff = low_mass_cutoff or 0.
        delta = precursor_mz * ppm * 1e-6 if precursor_mz is not None else 0.
        peaks = sorted((float(m), float(i)) for m, i in peaks
                       if m >= self.low_mass_cutoff and i > 0 and i >= noise_floor
                       and (precursor_mz is None or abs(m - precursor_mz) > delta))
        self.masses = tuple(m for m,_ in peaks)
        self.intensities = tuple(i for _,i in peaks)
        self.sources = [frozenset(sources.get(m,())) if sources is not None else frozenset({"single"})
                        for m in self.masses]
        self.base_peak = max(self.intensities,default=1.)
        self.ppm = ppm

    def match(self, mz):
        delta = mz*self.ppm*1e-6
        a,b = bisect_left(self.masses,mz-delta),bisect_right(self.masses,mz+delta)
        return min(range(a,b),key=lambda i: (abs(self.masses[i]-mz),-self.intensities[i]),default=None)


def _fragment_support(graph, matched, node, sources):
    ion = graph.nodes[node]
    role = ion["ion_role"]
    support = sorted(nx.ancestors(graph, node).intersection(matched))
    if role in ("acyl_anion", "neutral_loss") and ion["chain"]:
        support.extend(other for other in matched if graph.nodes[other]["chain"] == ion["chain"]
                       and {role, graph.nodes[other]["ion_role"]} == {"acyl_anion", "neutral_loss"}
                       and matched[other] != matched[node])
    support.extend(other for other in graph.predecessors(node) if other in matched
                   and graph[other][node]["reaction"] == "ladder_cooccurrence")
    support.extend(other for other in graph.successors(node) if other in matched
                   and graph[node][other]["reaction"] == "ladder_cooccurrence")
    index = matched[node]
    return [other for other in dict.fromkeys(support)
            if matched[other] != index and sources[index] & sources[matched[other]]]


def _expected_weights(graph, cutoff):
    # Coincident theoretical ions describe one observable peak, including in the denominator.
    expected, weights = {}, {}
    for node, ion in graph.nodes(data=True):
        if node == "root" or ion["mz"] < cutoff:
            continue
        weight = ion["base_weight"] * OBSERVABILITY.get(ion["ion_role"], 1.)
        weights[node] = weight
        mass = ion["mz"]
        expected[mass] = max(expected.get(mass, 0.), 1.35 * weight)
    return weights, sum(expected.values())


def _layered_intensity(graph, spectrum, matched):
    intensity = np.asarray(spectrum.intensities)
    heads = {i for node, i in matched.items() if graph.nodes[node]["ion_role"] == "headgroup"}
    diagnostic = list(set(matched.values()) - heads)
    diag_base = max(intensity[diagnostic].max(initial=0.), .05 * spectrum.base_peak)
    normalizer = np.full(intensity.shape, diag_base)
    normalizer[list(heads)] = spectrum.base_peak
    return np.sqrt(np.minimum(intensity / normalizer, 1.)), bool(heads)


def score_graph(graph, spectrum, *, mass_offset=0., include_evidence=True):
    """Return bounded fragment coverage and explained-intensity score, with peak evidence."""
    weights, total_expected = _expected_weights(graph, spectrum.low_mass_cutoff)
    matched = {node: index for node in weights
               if (index := spectrum.match(graph.nodes[node]["mz"] + mass_offset)) is not None}
    if not matched:
        return 0., []
    intensity, has_head = _layered_intensity(graph, spectrum, matched)
    indices = np.fromiter(matched.values(), dtype=int, count=len(matched))
    predicted = np.fromiter((graph.nodes[node]["mz"] + mass_offset for node in matched), dtype=float)
    observed = np.asarray(spectrum.masses)[indices]
    ppm_error = (observed - predicted) * 1e6 / predicted
    fidelity = np.exp(-.5 * np.square(ppm_error / (spectrum.ppm / 2.5)))
    contributions = np.zeros(len(intensity))
    explained = np.zeros(len(intensity))
    np.maximum.at(explained, indices, intensity[indices] * fidelity)
    evidence = []
    for row, (node, index) in enumerate(matched.items()):
        ion = graph.nodes[node]
        support = _fragment_support(graph, matched, node, spectrum.sources)
        gain = 1.35 if support else 1. if has_head else .65
        value = weights[node] * intensity[index] * gain * fidelity[row]
        contributions[index] = max(contributions[index], value)
        if include_evidence:
            evidence.append(dict(mz=ion["mz"], observed_mz=observed[row], ion_role=ion["ion_role"],
                                 chain=ion["chain"], source_chain=ion["source_chain"], name=ion["name"],
                                 bond=ion["bond"], cooperative=bool(support), source_scan_ids=sorted(spectrum.sources[index]),
                                 support_mz=[graph.nodes[k]["mz"] for k in support],
                                 mass_error_ppm=float(ppm_error[row]), mass_fidelity=float(fidelity[row])))
    coverage = contributions.sum() / total_expected
    purity = explained.sum() / intensity.sum()
    return float(np.clip(np.sqrt(coverage * purity), 0., 1.)), evidence


def _fuse_scores(scores):
    weights = [MODE_WEIGHTS[mode] for mode in scores]
    return float(np.clip(np.average(tuple(scores.values()), weights=weights), 0., 1.))


def _null_zscore(score, graphs, spectra):
    # Fixed-translation controls measure accidental matches, not identification error rates.
    controls = [_fuse_scores({mode: score_graph(graph, spectra[mode], mass_offset=offset,
                                               include_evidence=False)[0]
                              for mode, graph in graphs.items()})
                for offset in NULL_MASS_OFFSETS]
    if np.ptp(controls) == 0.:
        return None
    return float((score - np.mean(controls)) / np.std(controls, ddof=1))


def _positions(chain, parent, spectrum):
    """Use both radical rungs to constrain position enumeration before building graphs."""
    d, carbon = chain["D"], chain["C"]
    hydroxyl = chain["hydroxyl_positions"]
    if not d or hydroxyl is None:
        return ()
    minimum = 3
    # The same authoritative EAD ladder formula is used for the two bounding cleavages.
    from ead import ladder_loss_atoms
    from lipid_ms import _combine
    def walk(maximum, distal):
        if distal==d:
            yield ()
            return
        for pos in range(maximum,minimum-1,-1):
            if pos in hydroxyl or pos+1 in hydroxyl:
                continue
            far, near = pos+1,pos-1
            losses = [ladder_loss_atoms(carbon,k,n,hydroxyl) for k,n in ((far,distal),(near,distal+1))]
            masses = [float(_mass(_combine(parent,loss=loss),1)) for loss in losses]
            if abs(masses[0]-masses[1]-float(_mass(_parse("C2H2"))))>.0001:
                continue
            a,b = (spectrum.match(m) for m in masses)
            if a is not None and b is not None and a != b and spectrum.sources[a] & spectrum.sources[b]:
                for rest in walk(pos-2,distal+1):
                    yield rest+(pos,)
    from itertools import islice
    return tuple(islice(walk(carbon-2,0),33))


def _energy(records):
    scans = [r for r in records if r["mode"]=="EAD" and r.get("isolation_purity",1.) >= .50]
    values = [tuple(y for e in r["energy"] if e["kind"]=="KE" for y in e["values"]) for r in scans]
    if values and len(set(values))==1 and len(values[0])==1:
        return values[0][0]
    return None


def _geometry(head, adduct, chain, site, graph, source, spectrum, options, energy):
    profile = options["geometry"].get((head,adduct,chain,site))
    if profile is None or energy is None or abs(energy-profile[0])>GEOMETRY_ENERGY_TOLERANCE:
        return None
    ions = [(a["ion_role"],a["name"],spectrum.match(a["mz"])) for _,a in graph.nodes(data=True)
            if a.get("source_chain")==source and a.get("bond")==site+1]
    radical = next((i for role,_,i in ions if role=="ead_ladder"),None)
    loss = next((i for role,name,i in ions if role=="allylic_triplet" and "失氢" in name),None)
    if radical is None or loss is None or radical==loss or not spectrum.sources[radical] & spectrum.sources[loss]:
        return None
    r,h = spectrum.intensities[radical],spectrum.intensities[loss]
    difference = (h-r)/(h+r)
    label = "Z" if difference<=profile[1] else "E" if difference>=profile[2] else ""
    return dict(position=site, geometry=label, D_bar=difference, energy_ev=energy)


def _molecular_name(row, ordered=False):
    head, chains, sn, _, _, _, _ = row
    if len(chains)==1:
        return head+" "+(("0:0/"+chains[0] if sn==2 else chains[0]+"/0:0") if ordered else chains[0])
    if ordered or head in ("SM","Cer"):
        return head+" "+"/".join(chains)
    return head+" "+"_".join(chains if chains[0].startswith(("O-","P-")) else sorted(chains))


def _resolved_positions(row, spectrum, options, energy):
    head, chains, sn, adduct, formula, _, _ = row
    sph = head in ("SM","Cer")
    parsed = [parse_chain(c, ("LCB" if i==0 else "NAcyl") if sph else "GP") for i,c in enumerate(chains)]
    possible = [_positions(c,_parse(formula),spectrum) if c["D"] else ((),) for c in parsed]
    if not all(possible) or any(len(p)>32 for p in possible) or not any(c["D"] for c in parsed):
        return []
    resolved = []
    for positions in product(*possible):
        variants = tuple(c+("("+",".join(map(str,p))+")" if p else "") for c,p in zip(chains,positions))
        fine = build_graph(head,variants,adduct,"EAD",sn)
        score,evidence = score_graph(fine,spectrum)
        geometry, annotated, seen_pairs = [], [], set()
        for i,(chain,sites) in enumerate(zip(chains,positions)):
            source = ("LCB","NAcyl")[i] if sph else f"sn{sn or i+1}"
            tagged = []
            for site in sites:
                rungs = [a["mz"] for _,a in fine.nodes(data=True) if a["ion_role"]=="ead_ladder" and
                         a["source_chain"]==source and a["bond"] in (site-1,site+1)]
                pair = tuple(sorted(rungs))
                if len(pair)!=2 or pair in seen_pairs:
                    break
                seen_pairs.add(pair)
                result = _geometry(head,adduct,chain,site,fine,source,spectrum,options,energy)
                if result:
                    geometry.append(dict(result,source_chain=source))
                tagged.append(str(site)+(result["geometry"] if result else ""))
            if len(tagged)!=len(sites):
                break
            annotated.append(chain+("("+",".join(tagged)+")" if tagged else ""))
        if len(annotated)!=len(chains):
            continue
        complete = len(geometry)==sum(map(len,positions)) and all(g["geometry"] for g in geometry)
        label = _molecular_name((head,tuple(annotated),*row[2:]),True)
        resolved.append(dict(label=label, complete=complete, evidence=evidence, score=score, geometry=geometry,
                             positions=positions, chains=variants, graph=fine))
        if len(resolved)>32:
            return []
    return resolved

def _independent(left, right):
    return left["observed_mz"] != right["observed_mz"] and bool(
        set(left["source_scan_ids"]).intersection(right["source_scan_ids"]))


def _structure_level(head, chains, evidence):
    roles = {"headgroup", "lcb"} if head == "Cer" else {"headgroup"}
    heads = [hit for hit in evidence if hit["ion_role"] in roles]
    if not heads:
        return None
    regio = [hit for hit in evidence if hit["ion_role"] == "sn2_cleavage"]
    diagnostics = [hit for hit in evidence if hit["ion_role"] in CHAIN_ROLES | {"neutral_loss"} and hit["chain"]]
    if any(_independent(sn, other) for sn in regio for other in heads+diagnostics):
        return 2
    supported = [hit for hit in diagnostics if any(_independent(hit, h) for h in heads)]
    if len(chains) == 1 and any(hit["chain"] == chains[0] for hit in supported):
        return 3
    if len(chains) == 2 and any(_independent(a,b) for a in supported for b in supported
                                if a["chain"] == chains[0] and b["chain"] == chains[1]):
        return 3
    return None if head == "Cer" else 4


def _assess(row, spectra, options, energy):
    head, chains, sn, adduct, _, _, _ = row
    by_mode, mode_scores, graphs = {}, {}, {}
    for mode, spectrum in spectra.items():
        graph = build_graph(head, chains, adduct, mode, sn)
        if len(graph) > 1:
            graphs[mode] = graph
            mode_scores[mode], by_mode[mode] = score_graph(graph, spectrum)
    levels = [level for evidence in by_mode.values()
              if (level := _structure_level(head, chains, evidence)) is not None]
    if not levels:
        return []
    level = min(levels)
    item = dict(row=row, level=level, label=species_name(row) if level==4 else _molecular_name(row,level==2),
                score=_fuse_scores(mode_scores), mode_scores=mode_scores, graphs=graphs,
                evidence=by_mode, geometry=[], position_label=None)
    if (level==2 or head in ("Cer","SM") and level==3) and "EAD" in spectra:
        item["db_variants"] = _resolved_positions(row,spectra["EAD"],options,energy)
    return [item]

def solve_allocation(matrix, signal, *, gamma=25., penalty=.02, minimum_fraction=.03):
    """Fit nonnegative area fractions, then remove trace allocations and conserve total area."""
    from scipy.optimize import minimize

    matrix = np.asarray(matrix,dtype=float)
    signal = np.asarray(signal,dtype=float)
    count = matrix.shape[1]
    if not len(signal) or not np.any(matrix):
        return None
    augmented = np.vstack((matrix,np.ones(count)))
    if np.linalg.matrix_rank(augmented)<count or np.linalg.cond(augmented)>1e4:
        return None
    def objective(c):
        residual = matrix@c-signal
        closure = c.sum()-1.
        return (float(residual@residual+gamma*closure**2+penalty*c.sum()),
                2*matrix.T@residual + 2*gamma*closure + penalty)
    fit = minimize(objective,np.full(count,1./count),jac=True,bounds=[(0,None)]*count,
                   method="L-BFGS-B",options={"ftol":1e-13,"gtol":1e-9})
    if not fit.success or fit.x.sum()<=0:
        return None
    active = fit.x/fit.x.sum() >= minimum_fraction
    if not np.any(active):
        return None
    # Refit on the retained support to remove L1 shrinkage before exact closure.
    if np.count_nonzero(active)==1:
        fractions=active.astype(float)
    else:
        design=matrix[:,active]
        start=fit.x[active]/fit.x[active].sum()
        def restricted(c):
            residual=design@c-signal
            return float(residual@residual), 2*design.T@residual
        refit=minimize(restricted,start,jac=True,bounds=[(0,1)]*len(start),method="SLSQP",
                       constraints={"type":"eq","fun":lambda c:c.sum()-1.,
                                    "jac":lambda c:np.ones(len(c))},options={"ftol":1e-12})
        if not refit.success:
            return None
        fractions=np.zeros(count)
        fractions[active]=refit.x/refit.x.sum()
    if np.linalg.norm(matrix@fractions-signal) > .25*max(float(np.linalg.norm(signal)),.1):
        return None
    return fractions


def _distinct_evidence(items, mode):
    rows = defaultdict(dict)
    for j,item in enumerate(items):
        for hit in item["evidence"].get(mode,()):
            role = hit["ion_role"]
            if role in {"sn2_cleavage","acyl_anion","acyl","lcb"} or (
                    role in {"ead_ladder","allylic_triplet"} and hit["cooperative"]):
                rows[hit["observed_mz"]][j] = hit["mz"]
    return [(mass,row) for mass,row in sorted(rows.items()) if len(row)<len(items)]


def _calibrated_design(distinct, observation, profiles, ppm):
    score = np.array([
        [next((value for m,value in profile if abs(m-mass)<=m*ppm*1e-6),0.) if j in matches else 0.
         for j,profile in enumerate(profiles)] for mass,matches in distinct])
    if not np.all(np.any(score,axis=0)) or not np.all(np.any(score,axis=1)):
        return None
    # Project out one unknown instrument gain per fragmentation mode.
    direction = observation/np.linalg.norm(observation)
    return (score-np.outer(direction,direction@score))/np.linalg.norm(score,axis=0).mean()


def _design_block(items, spectrum, mode, options):
    distinct = _distinct_evidence(items,mode)
    observation = _diagnostic_signal([m for m,_ in distinct],spectrum)
    distinct = [pair for pair,y in zip(distinct,observation) if y>0]
    observation = observation[observation>0]
    if len(observation)<2:
        return None
    adduct = items[0]["row"][3]
    table = options["fragment_responses"]
    profiles = [next((table[mode,adduct,label]
                     for label in (it["label"],it["position_label"],_molecular_name(it["row"],True))
                     if (mode,adduct,label) in table),None) for it in items]
    if options["deconvolution_mode"]!="equal_response" and any(profiles):
        if not all(profiles):
            return None
        matrix = _calibrated_design(distinct,observation,profiles,spectrum.ppm)
        return (matrix,np.zeros(len(distinct)),True) if matrix is not None else None
    strongest = [max((k for k,(_,matches) in enumerate(distinct) if len(matches)==1 and j in matches),
                     key=lambda k:observation[k],default=None) for j in range(len(items))]
    if None in strongest or len(set(strongest))!=len(items):
        return None
    values = observation[strongest]
    return np.eye(len(items)),values/values.sum(),False


def _design(items, spectra, options):
    blocks = [block for mode,spectrum in spectra.items()
              if (block:=_design_block(items,spectrum,mode,options)) is not None]
    if not blocks:
        return None
    preferred = [b for b in blocks if b[2]]
    matrices,signals,_ = zip(*(preferred or blocks))
    return np.vstack(matrices),np.concatenate(signals),bool(preferred)


def _db_candidate(item, variant):
    scores = item["mode_scores"] | {"EAD": variant["score"]}
    return dict(item, position_label=variant["label"], geometry=variant["geometry"],
                score=_fuse_scores(scores), mode_scores=scores, graphs=item["graphs"] | {"EAD": variant["graph"]},
                evidence=item["evidence"] | {"EAD": variant["evidence"]})


def _diagnostic_signal(masses, spectrum):
    # Adjacent ppm windows may overlap. Count a measured peak at most once.
    claimed = {}
    for row,mass in enumerate(masses):
        index = spectrum.match(mass)
        if index is not None:
            error = abs(spectrum.masses[index]-mass)
            if index not in claimed or error<claimed[index][0]:
                claimed[index]=error,row
    signal=np.zeros(len(masses))
    for index,(_,row) in claimed.items():
        signal[row]=spectrum.intensities[index]
    return signal


def _fit_db(matrix, signal):
    """Fit nonnegative amplitudes, testing conditioning on column-normalized responses."""
    n = matrix.shape[1]
    if matrix.shape[0] < n or np.linalg.matrix_rank(matrix) < n:
        return None, "high_collinearity", None, None
    condition = float(np.linalg.cond(matrix))
    if condition > MAX_CONDITION:
        return None, "high_collinearity", condition, None
    norm = np.linalg.norm(signal)
    if norm <= 0:
        return None, "low_diagnostic_snr", condition, None
    fit = lsq_linear(matrix,signal/norm,bounds=(0,np.inf))
    if not fit.success or not fit.x.sum():
        return None, "fit_failed", condition, None
    residual = float(np.linalg.norm(fit.fun))
    if residual > MAX_RELATIVE_RESIDUAL:
        return None, "high_relative_residual", condition, residual
    return fit.x/fit.x.sum(), None, condition, residual


def _build_db_basis(item, variants, spectrum, options):
    head,chains,sn,adduct,_,_,_ = item["row"]
    hypotheses = [dict(head=head,chains=v["chains"],sn_position=sn,
                       label=_molecular_name((head,v["chains"],*item["row"][2:]),True)) for v in variants]
    mode = options["deconvolution_mode"]
    calibration = options["calibration"]
    use_measured = mode in ("calibrated_no_provenance","full_scan_traceable")
    ratios = calibration.branching_ratios if use_measured else DEFAULT_BRANCHING_RATIOS
    precursor = build_graph(head,chains,adduct,"EAD",sn).nodes["root"]["mz"]
    basis = build_ead_diagnostic_basis(hypotheses,precursor,adduct,ratios,ppm_tol=spectrum.ppm)
    basis["response_source"] = "calibrated" if use_measured and calibration.measured_branching else "default"
    basis["calibration_kind"] = "branching_ratios" if basis["response_source"]=="calibrated" else "theoretical"
    if mode == "equal_response":
        basis["yields"] = np.ones(len(variants))
    if not use_measured:
        return basis
    profiles = [_ead_profile(calibration,adduct,hypothesis["label"],variant["label"])
                for hypothesis,variant in zip(hypotheses,variants)]
    if profiles and all(profiles):
        _apply_db_profiles(basis,profiles,spectrum.ppm)
    elif any(profiles):
        basis["calibration_kind"] = "incomplete_candidate_calibration"
    return basis


def _ead_profile(calibration, adduct, position_label, resolved_label):
    profiles = calibration.fragment_responses
    for label in (resolved_label,position_label):
        if ("EAD",adduct,label) in profiles:
            return profiles["EAD",adduct,label]
    bare = re.sub(r"(?<=\d)[ZE](?=[,)])","",position_label)
    matches = [profile for (mode,key,label),profile in profiles.items() if mode=="EAD" and key==adduct
               and re.sub(r"(?<=\d)[ZE](?=[,)])","",label)==bare]
    # A position-only hypothesis cannot choose between different geometrical calibration profiles.
    return matches[0] if len(matches)==1 else None


def _apply_db_profiles(basis, profiles, ppm):
    response = [Spectrum(profile,ppm) for profile in profiles]
    def weight(profile, mass):
        index = profile.match(mass)
        return profile.intensities[index] if index is not None else 0.
    raw = np.array([[weight(profile,m) for profile in response] for m in basis["mz"]]).reshape(-1,len(profiles))
    # Observability is already encoded by the chemically allowed row-to-column support.
    raw *= basis["matrix"] > 0
    yields = raw.sum(axis=0)
    basis.update(matrix=raw/np.where(yields>0,yields,1.),yields=yields,response_source="calibrated",
                 calibration_kind="isomer_profiles")
    for fragments,profile in zip(basis["fragments"],response):
        for row in fragments:
            if row["mz"] is not None:
                row["weight"] = weight(profile,row["mz"])


def _db_fallback(item, reason, diagnostics=None):
    status = "unresolvable"
    row = _assignment(item,None,status)
    row["deconvolution_reason"] = reason
    if diagnostics:
        row.update({key:diagnostics.get(key) for key in ("response_source","diagnostic_scan_id")})
    details = dict(diagnostics or {},reason=reason)
    return dict(status=status,assignments=[row],db_diagnostics=details)


def _db_panel(item, calibration):
    variants = item["db_variants"]
    if not calibration.closed_panel:
        return variants,False
    adduct = item["row"][3]
    supported = [v for v in variants if _ead_profile(calibration,adduct,v["label"],v["label"])]
    return (supported,True) if supported else (variants,False)


def _db_result(item, spectrum, options, energy, noise_floor, scan_id=None):
    mode = options["deconvolution_mode"]
    variants, panel = _db_panel(item,options["calibration"])
    item = dict(item,db_variants=variants)
    diagnostics = dict(deconvolution_mode=mode,diagnostic_scan_id=scan_id,
                       candidate_scope="closed_calibration_panel" if panel else "open")
    if spectrum is None:
        return _db_fallback(item,"no_high_purity_apex_scan",diagnostics)
    basis = _build_db_basis(item,variants,spectrum,options)
    diagnostics.update(response_source=basis["response_source"],calibration_kind=basis["calibration_kind"])
    threshold = max(3*noise_floor,options["minimum_diagnostic_counts"])
    if len(variants)==1:
        return _single_db_result(item,variants[0],basis,spectrum,options,energy,noise_floor,threshold,diagnostics)
    if mode=="top1_only":
        winner = max(range(len(variants)),key=lambda i:variants[i]["score"])
        return _resolved_db(item,basis,[winner],[1.],spectrum,options,energy,noise_floor,diagnostics)
    matrix,signal = basis["matrix"],_diagnostic_signal(basis["mz"],spectrum)
    diagnostics.update(matched_windows=int(np.count_nonzero(signal)), minimum_diagnostic_counts=threshold)
    if np.count_nonzero(signal)<2 or signal.max(initial=0.)<threshold:
        return _db_fallback(item,"low_diagnostic_snr",diagnostics)
    fractions,reason,condition,residual = _fit_db(matrix,signal)
    diagnostics.update(condition_number=condition,relative_residual=residual)
    if reason:
        return _db_fallback(item,reason,diagnostics)
    retained = np.flatnonzero(fractions>0)
    relative = fractions[retained]/basis["yields"][retained]
    relative /= relative.sum()
    keep = relative >= .03
    retained,relative = retained[keep],relative[keep]
    if not len(retained):
        return _db_fallback(item,"low_diagnostic_snr",diagnostics)
    relative /= relative.sum()
    if not _db_anchors(matrix,signal,retained,threshold):
        return _db_fallback(item,"low_diagnostic_snr",diagnostics)
    return _resolved_db(item,basis,retained,relative,spectrum,options,energy,noise_floor,diagnostics)


def _single_db_result(item, variant, basis, spectrum, options, energy, noise_floor, threshold, diagnostics):
    rungs = [hit["mz"] for hit in variant["evidence"] if hit["ion_role"]=="ead_ladder" and hit["cooperative"]]
    signal = _diagnostic_signal(rungs,spectrum)
    if np.count_nonzero(signal)<2 or signal.max(initial=0.)<threshold:
        return _db_fallback(item,"low_diagnostic_snr",diagnostics)
    return _resolved_db(item,basis,[0],[1.],spectrum,options,energy,noise_floor,diagnostics)


def _db_anchors(matrix, signal, retained, threshold):
    for i in retained:
        others = [j for j in retained if j!=i]
        specific = matrix[:,i] > matrix[:,others].max(axis=1) if others else matrix[:,i]>0
        if not np.any(specific & (signal>=threshold)):
            return False
    return True


def _resolved_db(item, basis, retained, relative, spectrum, options, energy, noise_floor, diagnostics):
    variants = item["db_variants"]
    calibrated = basis["response_source"]=="calibrated"
    status = ("top1_only" if options["deconvolution_mode"]=="top1_only" else
              "resolved" if len(retained)>1 else "Single_Supported_Candidate")
    rows = []
    for i,fraction in zip(retained,relative):
        variant = variants[i]
        candidate = _db_candidate(item,variant)
        label,geometry = _db_geometry(item,variant,i,basis,retained,relative,spectrum,options,energy,noise_floor,
                                      distal_only=len(variants)==1)
        if variant["complete"] and not geometry:
            label,geometry = variant["label"],variant["geometry"]
        if item["level"]==2 and geometry and all(g["geometry"] for g in geometry):
            candidate["level"] = 1
        candidate.update(label=label,position_label=label,geometry=geometry,fragment_response_calibrated=calibrated)
        row = _assignment(candidate,float(fraction),status)
        row.update(response_source=basis["response_source"],diagnostic_scan_id=diagnostics["diagnostic_scan_id"])
        rows.append(row)
    if len(rows)==1 and len(variants)>1 and rows[0]["LSI_Confidence_Level"]==item["level"] and (
            options["deconvolution_mode"]!="top1_only"):
        margin = _score_margin(v["score"] for v in variants)
        if margin is not None and margin<MIN_FCG_MARGIN:
            return _db_fallback(item,"ambiguous_fcg_margin",diagnostics)
    return dict(status=status,assignments=rows,db_diagnostics=diagnostics)


def _db_geometry(item,variant,index,basis,retained,relative,spectrum,options,energy,noise_floor,*,distal_only=False):
    head,chains,sn,adduct,_,_,_=item["row"]
    sph=head in ("SM","Cer")
    annotations,records=[],[]
    for j,(chain,sites) in enumerate(zip(chains,variant["positions"])):
        source=("LCB","NAcyl")[j] if sph else f"sn{sn or j+1}"
        labels=[]
        for site in sites:
            configured=options["geometry"].get((head,adduct,chain,site))
            cutoffs=configured[1:] if configured else (-.10,.05)
            bonds=(site+2,) if distal_only and not configured else (site+1,site+2)
            matching=[r for r in basis["fragments"][index] if r["source_chain"]==source
                      and site in r["geometry_sites"] and r["bond"] in bonds]
            result=dict(position=site,geometry="",source_chain=source,energy_ev=energy)
            energy_matches=energy is not None and (
                abs(energy-configured[0])<=GEOMETRY_ENERGY_TOLERANCE if configured else 6<=energy<=16)
            if energy_matches:
                for row in sorted(matching,key=lambda r:r["bond"]):
                    triplet=row["triplet"]
                    radical,loss=(spectrum.match(triplet[key]) for key in ("radical","h_loss"))
                    if radical is None or loss is None or radical==loss or not spectrum.sources[radical] & spectrum.sources[loss]:
                        continue
                    if min(spectrum.intensities[radical],spectrum.intensities[loss])<noise_floor:
                        continue
                    # A competing geometric ion at the same mass makes the H-loss
                    # ratio ambiguous. Ordinary radical overlap can be apportioned.
                    aliases=[(col,amount,fragment) for col,amount in zip(retained,relative)
                             for fragment in basis["fragments"][col] if fragment["mz"] is not None
                             and spectrum.match(fragment["mz"])==radical]
                    shared_h=any(col!=index and f["triplet"] and spectrum.match(f["triplet"]["h_loss"])==loss
                                 for col,_,f in aliases)
                    if shared_h:
                        continue
                    combined=sum(amount*f["weight"] for _,amount,f in aliases)
                    owned=sum(amount*f["weight"] for col,amount,f in aliases if col==index and f is row)
                    if not combined or not owned:
                        continue
                    r=spectrum.intensities[radical]*owned/combined
                    h=spectrum.intensities[loss]
                    difference=(h-r)/(h+r)
                    geometry="Z" if difference<cutoffs[0] else "E" if difference>cutoffs[1] else ""
                    result.update(geometry=geometry,D_bar=difference,bond=row["bond"],
                                  radical_mz=triplet["radical"],h_loss_mz=triplet["h_loss"],
                                  calibrated=configured is not None)
                    if geometry:
                        break
            records.append(result)
            labels.append(str(site)+result["geometry"])
        annotations.append(chain+("("+",".join(labels)+")" if labels else ""))
    return _molecular_name((head,tuple(annotations),*item["row"][2:]),True),records

def _score_margin(scores):
    scores = sorted(scores, reverse=True)
    return scores[0] - scores[1] if len(scores) > 1 else None


def _noise_floor(track):
    detail = track.get("deconvolution", {}).get("feature", {})
    return float(detail.get("abs_noise_floor", track.get("abs_noise_floor", 0.)))


def _unresolved_candidates(items, best, margin):
    coarse = items[0].copy()
    molecular = {_molecular_name(item["row"]) for item in items}
    species = {species_name(item["row"]) for item in items}
    if len(species) != 1:
        return dict(status="Ambiguous_Species", assignments=[], alternatives=sorted(species))
    has_molecular_evidence = best < 4 and len(molecular) == 1
    coarse.update(level=3 if has_molecular_evidence else 4, geometry=[], position_label=None,
                  label=next(iter(molecular if has_molecular_evidence else species)))
    coarse["evidence"] = {mode: [hit for hit in hits if hit["ion_role"] in CHAIN_ROLES | {"headgroup"}]
                          for mode, hits in coarse["evidence"].items()}
    status = "Ambiguous_FCG_Margin" if margin is not None and margin < MIN_FCG_MARGIN else "Unresolved_Mixture"
    return dict(status=status, assignments=[_assignment(coarse, None, status)],
                alternatives=[item["label"] for item in items if item["level"] == best])


def _db_spectrum(track, search_spectrum, mode):
    floor = _noise_floor(track)
    if mode=="calibrated_no_provenance":
        raw = track.get("raw_consensus",track["deconvoluted_consensus"])
        return Spectrum(raw,search_spectrum.ppm,noise_floor=floor),floor,None
    if mode=="top1_only":
        return search_spectrum,floor,None
    if "ead_fit_scan" not in track:
        # A programmatic single spectrum may supply only the observed centroid arrays.
        return search_spectrum,floor,None
    scan = track["ead_fit_scan"]
    if scan is None:
        return None,floor,None
    return Spectrum(scan["spectrum"],search_spectrum.ppm,noise_floor=scan["abs_noise_floor"]),scan["abs_noise_floor"],scan["scan_id"]


def _fitting_spectra(tracks, spectra, mode):
    if "EAD" not in spectra:
        return spectra
    spectrum, _, _ = _db_spectrum(tracks["EAD"],spectra["EAD"],mode)
    result = {key:value for key,value in spectra.items() if key!="EAD"}
    if spectrum is not None:
        result["EAD"] = spectrum
    return result


def _select_candidates(matches, tracks, spectra, options, energy, best, margin):
    families = {key[:3] for key, item in matches.items() if item["level"] == best}
    if len(families) != 1:
        return dict(status="Ambiguous_Class_or_Adduct", assignments=[])
    family = next(iter(families))
    items = sorted((item for key, item in matches.items() if key[:3] == family and item["level"] <= max(best, 2)),
                   key=lambda item: (item["level"], -item["score"], item["label"]))
    if len(items) == 1 and items[0].get("db_variants"):
        spectrum, floor, scan_id = _db_spectrum(tracks["EAD"], spectra["EAD"], options["deconvolution_mode"])
        fit_scan = tracks["EAD"].get("ead_fit_scan") if scan_id else None
        if fit_scan:
            energy = _energy([dict(fit_scan,mode="EAD")])
        result = _db_result(items[0],spectrum,options,energy,floor,scan_id)
        if fit_scan and "db_diagnostics" in result:
            result["db_diagnostics"]["diagnostic_scan_purity"] = fit_scan["isolation_purity"]
        return result
    if len(items)>1 and options["deconvolution_mode"]=="top1_only":
        return dict(status="top1_only",assignments=[_assignment(items[0],1.,"top1_only")])
    if len(items) == 1:
        only = items[0]
        if best==2 and "EAD" in spectra and only["row"][-1] and options["deconvolution_mode"]!="top1_only":
            return _db_fallback(only,"low_diagnostic_snr",{"deconvolution_mode":options["deconvolution_mode"]})
        status = "Single_Supported_Candidate" if best <= 2 else "Aggregate_Annotation"
        return dict(status=status, assignments=[_assignment(items[0], 1. if best <= 2 else None, status)])
    fitting = _fitting_spectra(tracks,spectra,options["deconvolution_mode"])
    design = _design(items,fitting,options) if best <= 3 else None
    if design is not None and best == 3 and not design[2]:
        design = None
    fractions = solve_allocation(*design[:2]) if design is not None else None
    if fractions is None or (np.count_nonzero(fractions) == 1 and margin is not None and margin < MIN_FCG_MARGIN):
        return _unresolved_candidates(items, best, margin)
    status = "Calibrated_Fragment_Response" if design[2] else "Equal_Fragment_Response_Assumed"
    return dict(status=status, assignments=[_assignment(item, float(fraction), status)
                                            for item, fraction in zip(items, fractions) if fraction > 0])


def _score_diagnostics(result, margin, spectra):
    assignments = result["assignments"]
    margin = result.get("FCG_Margin", margin)
    if margin is None and assignments:
        best = min(row["LSI_Confidence_Level"] for row in assignments)
        margin = _score_margin(row["FCG_Causal_Score"] for row in assignments if row["LSI_Confidence_Level"] == best)
    result["FCG_Margin"] = margin
    for row in assignments:
        row["FCG_Margin"] = margin
        row["FCG_Null_ZScore"] = _null_zscore(row["FCG_Causal_Score"], row.pop("_graphs"), spectra)
    return result


def identify(feature, observed_mz, isotope_measure, options, ms2_ppm, head_filter=None):
    tracks = feature["tracks"]
    spectra = {mode: Spectrum(track["deconvoluted_consensus"], ms2_ppm, noise_floor=_noise_floor(track),
                              low_mass_cutoff=track.get("low_mass_cutoff"), precursor_mz=observed_mz,
                               sources=track.get("fragment_sources"))
               for mode, track in tracks.items() if mode in MODES and track["deconvoluted_consensus"]}
    spectra = {mode: spectrum for mode, spectrum in spectra.items() if spectrum.masses}
    if not spectra:
        return dict(status="No_MS2", assignments=[])
    adduct = feature["adduct"]
    rows = candidates(observed_mz, feature["polarity"], None if adduct == "target" else adduct, head_filter,
                      options["precursor_ppm"])
    isotope_scores, matches = {}, {}
    energy = _energy(feature["ms2_scans"])
    for row in rows:
        head, _, _, key, formula, _, _ = row
        if formula not in isotope_scores:
            abundance = isotope_measure(formula, observed_mz)
            isotope_scores[formula] = isotope_cosine(abundance), isotope_conflict(abundance) or abundance.get("likely_type_ii_isotope",False)
        cosine, conflict = isotope_scores[formula]
        if conflict or (cosine is not None and cosine < .95):
            continue
        for item in _assess(row, spectra, options, energy):
            item["isotope_cosine"] = cosine
            identity = (head, key, formula, item["label"])
            if identity not in matches or (item["level"], -item["score"]) < (
                    matches[identity]["level"], -matches[identity]["score"]):
                matches[identity] = item
    if not matches:
        return dict(status="No_Supported_Candidate", assignments=[])
    best = min(item["level"] for item in matches.values())
    margin = _score_margin(item["score"] for item in matches.values() if item["level"] == best)
    result = _select_candidates(matches, tracks, spectra, options, energy, best, margin)
    for row in result["assignments"]:
        row["deconvolution_mode"] = options["deconvolution_mode"]
    return _score_diagnostics(result, margin, spectra)


def _assignment(item, fraction, status):
    head, _, _, adduct, formula, _, _ = item["row"]
    return dict(Identified_Lipid=item["label"], LSI_Confidence_Level=item["level"],
                Isomer_Fraction=fraction, FCG_Causal_Score=item["score"], Deconvolution_Status=status,
                lipid_class=head, ion_formula=formula, inferred_adduct=adduct,
                total_carbons=item["row"][-2], double_bonds=item["row"][-1],
                chain_labels=item["row"][1] if item["level"]<=3 or head.startswith("L") else (),
                isotope_cosine=item["isotope_cosine"], evidence=item["evidence"], geometry=item["geometry"],
                _graphs=item["graphs"],
                position_label=item["position_label"], Calculated_Concentration=None,
                fragment_response_calibrated=item.get("fragment_response_calibrated"),
                annotation_flag="Requires_EAD_or_Negative_MS2" if item["level"]==4 else None)


def _publish_assignments(feature):
    result = feature.pop("_fcg", None)
    if result is None:
        return []
    assignments = result["assignments"]
    feature.update(fcg_assignments=assignments, Deconvolution_Status=result["status"],
                   FCG_Margin=result.get("FCG_Margin"), FCG_Null_ZScore=None)
    if "db_diagnostics" in result:
        feature["ead_db_diagnostics"] = result["db_diagnostics"]
        for key in ("deconvolution_reason","response_source","diagnostic_scan_id"):
            feature[key] = assignments[0].get(key) if assignments else None
    if "alternatives" in result:
        feature["fcg_alternatives"] = result["alternatives"]
    if not assignments:
        return []
    primary = [row for row in assignments if row["is_primary_peak"]]
    visible = primary or assignments
    feature.update({field: visible[0][field] for field in FCG_FIELDS if field != "Deconvolution_Status"})
    if len(visible) > 1:
        feature["Identified_Lipid"] = " | ".join(row["Identified_Lipid"] for row in visible)
        feature["Isomer_Fraction"] = None
    return primary


def _is_blocked_quantification(feature):
    from rplc_quant import _blocking_peak_qc

    q = feature.get("quant_integration", {})
    sampling = {"Acquisition_Truncated", "FWHM_Undersampled", "Low_Sampling_Density"}
    flags = set((feature.get("Quant_Flag") or "").split(" | "))
    return bool(_blocking_peak_qc(q) or flags & (sampling | {"Truncated_Peak", "Severely_Undersampled"})
                or set(q.get("qc_flags", ())) & sampling)


def _export_assignment(feature, row, options, blocked, area):
    fraction = row["Isomer_Fraction"]
    aggregate = row["Deconvolution_Status"] in ("Aggregate_Annotation","unresolvable")
    allocation = 1. if aggregate else fraction
    fitted_total = feature.get("quant_area_total")
    if not blocked and allocation is not None and area is not None:
        row["Allocated_Corrected_Area"] = area * allocation
    row["Quant_Flag"] = feature.get("Quant_Flag")
    response = feature.get("Effective_IS_Response")
    conditional = row["Deconvolution_Status"] in ("Equal_Fragment_Response_Assumed","resolved","top1_only")
    shares_allowed = not conditional or row["fragment_response_calibrated"] or (
        options["assume_equal_response"] and row["Deconvolution_Status"]=="Equal_Fragment_Response_Assumed")
    if (not blocked and feature["quantifier"] and allocation is not None and shares_allowed
            and row["ion_formula"] == feature["formula"] and row["inferred_adduct"] == feature["adduct"]
            and len(feature.get("quant_adducts", ())) == 1 and fitted_total is not None and response and response > 0):
        row["Calculated_Concentration"] = fitted_total * allocation / response
    return dict(lipid_name=row["Identified_Lipid"], lipid_class=row["lipid_class"], adduct=row["inferred_adduct"],
                sample_id=feature["sample_id"], rt_apex=feature["rt_apex"],
                peak_area=(area if area is not None else feature["area"]) * allocation
                if not blocked and allocation is not None else None,
                concentration=row["Calculated_Concentration"], concentration_unit="µM",
                 mz=feature.get("observed_mz",feature["mz"]), target_name=feature["target_name"],
                 area=feature["area"], ms2_count=feature.get("ms2_count",len(feature.get("ms2_scans",()))),
                 quantifier=feature["quantifier"], isf_status=row.get("isf_status", "not_detected"),
                 FCG_Causal_Score=row["FCG_Causal_Score"],
                 Quant_Flag=feature.get("Quant_Flag"),Quant_Model_Used=feature.get("Quant_Model_Used"),
                 Effective_IS_Response=feature.get("Effective_IS_Response"),
                 Isotopic_Correction_Factor=feature.get("Isotopic_Correction_Factor"),
                feature_id=feature["id"], LSI_Confidence_Level=row["LSI_Confidence_Level"],
                Deconvolution_Status=row["Deconvolution_Status"], FCG_Margin=row["FCG_Margin"],
                FCG_Null_ZScore=row["FCG_Null_ZScore"],
                **{field:row.get(field) for field in RT_FIELDS+PRIMARY_FIELDS+RT_LINK_FIELDS+(
                    "deconvolution_mode","deconvolution_reason","response_source","diagnostic_scan_id")})


def finalize(features, options):
    """Attach quantitative fields and publish only primary lipid assignments."""
    exports = []
    for feature in features:
        primary = _publish_assignments(feature)
        if not primary:
            continue
        blocked = _is_blocked_quantification(feature)
        area = feature.get("quant_area_total")
        if area is None:
            area = feature.get("quant_integration", {}).get("corrected_total_area")
        rows = [_export_assignment(feature, row, options, blocked, area) for row in primary]
        exports.extend(rows)
        if len(primary) != len(feature["fcg_assignments"]) and "Calculated_Concentration" in feature:
            concentrations = [row["concentration"] for row in rows if row["concentration"] is not None]
            feature["Calculated_Concentration"] = sum(concentrations) if concentrations else None
    export_groups = defaultdict(list)
    for entry in exports:
        export_groups[entry["sample_id"], entry["lipid_name"]].append(entry)
    for rows in export_groups.values():
        winner = min(rows, key=lambda r:(r["concentration"] is None, not r["quantifier"],
                                         r["primary_tier"], -(r["Primary_Peak_Score"] or 0.), r["adduct"]))
        for row in rows:
            row["pathway_selected"] = row is winner
    return exports
