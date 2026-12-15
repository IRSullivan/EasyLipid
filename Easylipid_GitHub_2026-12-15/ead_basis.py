"""Chemically matched EAD ladder responses for double-bond isomer mixtures."""
import re
from math import isfinite

import numpy as np

from ead import generate_ead
from lipid_ms import _combine, _mass, _parse

DEFAULT_BRANCHING_RATIOS = {"allylic": 2.3, "saturated": 1., "vinylic": .15, "double_bond": 0.}


def validate_branching_ratios(overrides):
    if overrides is None:
        return DEFAULT_BRANCHING_RATIOS.copy()
    if not isinstance(overrides, dict) or overrides.keys() - DEFAULT_BRANCHING_RATIOS.keys():
        raise ValueError("Invalid EAD branching ratio categories")
    ratios = DEFAULT_BRANCHING_RATIOS | {key: float(value) for key, value in overrides.items()}
    if any(not isfinite(value) or value < 0 for value in ratios.values()) or ratios["double_bond"] != 0:
        raise ValueError("Branching ratios must be nonnegative and the double-bond weight must be zero")
    return ratios


def _candidate(specification):
    if isinstance(specification, str):
        head, separation, text = specification.strip().partition(" ")
        if not separation:
            raise ValueError("EAD candidate must include a lipid class and chains")
        chains = tuple(re.split(r"[/_]", text.strip()))
        label = specification.strip()
        sn = 2 if chains[0]=="0:0" else 1 if chains[-1]=="0:0" else None
        chains = tuple(chain for chain in chains if chain!="0:0")
    else:
        head = specification["head"]
        chains = tuple(specification["chains"])
        label = specification.get("label", f"{head} "+"/".join(chains))
        sn = specification.get("sn_position")
    return head, chains, sn, label


def _chain_fragments(result, chains, head, ratios):
    sphingolipid = head.upper() in ("SM", "CER", "SPH", "HEXCER", "LACCER")
    hypothesis, = result["hypotheses"]
    parsed = {("LCB","NAcyl")[index] if sphingolipid else "sn"+str(chain["sn_position"]):chain
              for index,chain in enumerate(hypothesis["chains"])}
    if any(chain["D"] and chain["db_positions"] is None for chain in parsed.values()):
        raise ValueError(f"EAD candidate {head} {'/'.join(chains)} must specify all double-bond positions")

    rows = []
    hydrogen = _parse("H")
    for fragment in result["fragments"]:
        if fragment["layer"]!="ladder":
            continue
        source, bond = fragment["source_chain"], fragment["bond"]
        chain = parsed[source]
        positions = chain["positions"]
        if bond-1 in positions and bond+1 in positions:
            kind = "vinylic"
        elif any(abs(site-bond)==1 for site in positions):
            kind = "allylic"
        else:
            kind = "saturated"
        sites = [site for site in chain["db_positions"] if bond in (site-1,site+1,site+2)]
        masses = None
        if sites:
            atoms = _parse(fragment["formula"])
            masses = {"radical":float(fragment["exact_mz"]),
                      "h_loss":float(_mass(_combine(atoms,loss=hydrogen),1)),
                      "h_gain":float(_mass(_combine(atoms,hydrogen),1))}
        rows.append(dict(mz=float(fragment["exact_mz"]),bond=bond,source_chain=source,
                         bond_type=kind,weight=ratios[kind],terminal=bond==chain["C"]-1,
                         geometry_sites=sites,triplet=masses))
    rows.extend(dict(mz=None,bond=f["bond"],source_chain=f["source_chain"],bond_type="double_bond",weight=0.,
                     terminal=False,geometry_sites=[],triplet=None) for f in result["forbidden"])
    return rows


def build_ead_diagnostic_basis(candidate_isomers, precursor_mz, adduct="[M+H]+",
                               branching_ratios=None, ppm_tol=20.0):
    """Return a column-normalized radical basis and exact ladder/triplet metadata.

    Candidates are ordered shorthand strings or objects with head, chains and
    optional sn_position. Candidate ions must agree with the observed precursor.
    Condition numbers are infinite for rank-deficient systems.
    """
    precursor_mz, ppm_tol = float(precursor_mz), float(ppm_tol)
    if not (isfinite(precursor_mz) and precursor_mz>0 and isfinite(ppm_tol) and 0<ppm_tol<=500):
        raise ValueError("Invalid precursor m/z or EAD ppm tolerance")
    ratios = validate_branching_ratios(branching_ratios)
    fragments, labels, entries = [], [], []
    exclusions = []
    for index,specification in enumerate(candidate_isomers):
        head,chains,sn,label = _candidate(specification)
        sphingolipid = head.upper() in ("SM","CER","SPH","HEXCER","LACCER")
        if len(chains)==1 and not sphingolipid and sn is None:
            sn=1
        result = generate_ead(head,chains,adduct=adduct,ordered=not sphingolipid,sn_position=sn)
        exact = float(result["precursor"]["exact_mz"])
        if abs(exact-precursor_mz) > exact*ppm_tol*1e-6:
            raise ValueError(f"EAD candidate {label} is outside the precursor mass window")
        rows = _chain_fragments(result,chains,head,ratios)
        labels.append(label)
        fragments.append(rows)
        entries.extend((r["mz"],index,r) for r in rows if r["mz"] is not None and not r["terminal"])
        exclusions.extend(float(r["exact_mz"]) for r in result["fragments"] if r["layer"] in ("headgroup","regio"))
        exclusions.extend(r["mz"] for r in rows if r["terminal"])
    if not labels or len(labels)!=len(set(labels)):
        raise ValueError("EAD basis requires uniquely named candidates")
    entries.sort(key=lambda entry:entry[0])
    clusters = []
    for entry in entries:
        if not clusters or entry[0]-clusters[-1][0][0]>clusters[-1][0][0]*ppm_tol*1e-6:
            clusters.append([])
        clusters[-1].append(entry)
    mass, design, ions = [], [], []
    for cluster in clusters:
        center = sum(entry[0] for entry in cluster)/len(cluster)
        if any(abs(center-excluded)<=center*ppm_tol*1e-6 for excluded in exclusions):
            continue
        intensities = np.zeros(len(labels))
        for _,index,ion in cluster:
            intensities[index] += ion["weight"]
        if intensities.max()==0 or (len(labels)>1 and np.ptp(intensities)<1e-12):
            continue
        mass.append(center)
        design.append(intensities)
        ions.append(cluster)
    matrix = np.array(design,dtype=float).reshape(-1,len(labels))
    # Standardize by maximum column response before measuring discrimination.
    if len(matrix) and len(labels)>1:
        maxima=matrix.max(axis=0)
        scale=np.where(maxima>0,maxima,1.)
        keep=np.std(matrix/scale,axis=1)>=.02
        matrix=matrix[keep]
        mass=[m for m,k in zip(mass,keep) if k]
        ions=[ion for ion,k in zip(ions,keep) if k]
    yields=matrix.sum(axis=0)
    matrix=matrix/np.where(yields>0,yields,1.)
    condition = float(np.linalg.cond(matrix)) if len(mass)>=len(labels) and (
        np.linalg.matrix_rank(matrix)==len(labels)) else float("inf")
    return dict(matrix=matrix,mz=np.asarray(mass),condition_number=condition,labels=labels,
                fragments=fragments,window_ions=ions,yields=yields)
