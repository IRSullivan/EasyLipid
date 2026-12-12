"""EIEIO fragment formulas and centroid spectrum matching."""
from decimal import Decimal
from bisect import bisect_left
from math import isfinite
import re

from lipid_ms import _RULES, _assemble, _read_chain, _acyl, _parse, _formula, _mass, _values

_CONFIG = _RULES["ead"]
_ELECTRONS = dict(C=6, H=1, N=7, O=8, P=15, S=16, Na=11, K=19, Li=3, Cl=17)


def parse_chain(value, kind):
    """Return chain composition, stereochemistry and hydroxyl metadata."""
    pattern = (r"(h)?" if kind == "NAcyl" else r"([mdt]|[OP]-)?") + r"([0-9]+:[0-9]+)((?:\([^()]*\))*)"
    match = re.fullmatch(pattern, str(value).strip(), re.I)
    if not match:
        raise ValueError("链格式无效，例如 18:2(9Z,12Z)、d18:1(4E) 或 24:0(2OH)")
    prefix = (match[1] or "").lower()
    c, d = _read_chain(match[2])
    groups = re.findall(r"\(([^()]*)\)", match[3])
    hydro = [x for x in groups if x.strip().upper() == "2OH"]
    coordinates = [x for x in groups if x.strip().upper() != "2OH"]
    alpha = kind == "NAcyl" and (prefix == "h" or bool(hydro))
    if len(coordinates) > 1 or len(hydro) > 1 or (prefix == "h" and hydro) or (hydro and not alpha):
        raise ValueError("位置或 2OH 标记重复或不适用")
    if c > 256:
        raise ValueError("EAD 逐键计算支持每条链最多 256 个碳")
    if kind == "LCB":
        if prefix not in ("m", "d", "t") or c < (4 if prefix == "t" else 3):
            raise ValueError("长链碱基需要 m、d 或 t 前缀和足够碳数")
        linkage = "lcb"
    elif kind == "NAcyl":
        linkage, prefix = "amide", "h" if alpha else ""
    else:
        if prefix not in ("", "o-", "p-"):
            raise ValueError("GP 链前缀仅支持 O- 和 P-")
        linkage = {"": "acyl", "o-": "alkyl_O", "p-": "alkenyl_P"}[prefix]
        prefix = prefix.upper()
    sites, geometries = [] if not d else None, []
    if coordinates:
        pairs = []
        for token in re.split("[,，]", coordinates[0]):
            item = re.fullmatch(r"(?:(n|ω|w|Δ)\s*-?\s*)?([0-9]+)\s*([EZ])?", token.strip(), re.I)
            if not item:
                raise ValueError("请用 Δ9Z 或 n-9Z 输入双键")
            pos = int(item[2])
            if (item[1] or "").lower() in ("n", "ω", "w"):
                pos = c - pos
            minimum = 1 if kind == "LCB" or linkage == "alkyl_O" else 3 if linkage == "alkenyl_P" else 2
            if not minimum <= pos < c:
                raise ValueError("双键位置超出该链的可用范围")
            if pos == c-1 and item[3]:
                raise ValueError("末端双键没有 E/Z 标记")
            pairs.append((pos, item[3].upper() if item[3] else None))
        pairs.sort(key=lambda p: p[0])
        sites = [p[0] for p in pairs]
        geometries = [p[1] for p in pairs]
        if len(sites) != d or len(set(sites)) != d or any(y-x == 1 for x,y in zip(sites,sites[1:])):
            raise ValueError("双键位点数量应与 D 一致且须为独立或共轭双键")
    hydroxyls = {"m": None, "d": [1,3], "t": [1,3,4]}[prefix] if kind == "LCB" else [2] if alpha else []
    return dict(label=f"{prefix}{c}:{d}", C=c, D=d, db_positions=sites,
                db_omega=[c-k for k in sites] if sites is not None else None, db_geometries=geometries,
                positions=([1] if linkage == "alkenyl_P" else []) + (sites or []), linkage=linkage,
                hydroxyl_type=prefix if kind == "LCB" else None, hydroxyl_positions=hydroxyls,
                is_alpha_oh=alpha, sn_position=None)


def _vector(a, b, sign=1):
    out = dict(a)
    for k, n in b.items():
        out[k] = out.get(k, 0) + sign*n
    return out


def generate_ead(head, chains, *, adduct="H", ordered=False, sn_position=None):
    """Generate singly charged EIEIO candidates, keeping regioisomer hypotheses distinct."""
    from decimal import localcontext
    with localcontext() as ctx:
        ctx.prec = 40
        return _generate(head, chains, adduct, ordered, sn_position)


def _generate(head, chains, adduct, ordered, sn):
    is_sp = isinstance(head, str) and head.strip().upper() in ("SPH", "CER", "SM", "HEXCER", "LACCER")
    adduct = {"[M+H]+":"H", "[M+Na]+":"Na"}.get(adduct, adduct)
    if adduct not in ("H", "Na"):
        raise ValueError("EAD 支持 [M+H]+ 和 [M+Na]+")
    if not isinstance(chains, (list,tuple)) or len(chains) not in (1,2):
        raise ValueError("请输入一条或两条链")
    if sn is not None and (is_sp or len(chains)!=1 or type(sn) is not int or sn not in (1,2)):
        raise ValueError("仅单链 GP 支持指定 sn 位点")
    parsed = [parse_chain(c, ("NAcyl" if i else "LCB") if is_sp else "GP") for i,c in enumerate(chains)]
    d = _assemble(head, [c["label"] for c in parsed], ordered=ordered)
    p = {**d["precursors"][adduct], "electron_delta":-1}
    parent = _parse(p["formula"])
    fragments, forbidden, triplets, notices = [], [], [], []
    ether = not is_sp and parsed[0]["linkage"] != "acyl"
    if ether and sn==2:
        raise ValueError("当前模型中醚链位于 sn-1")
    if is_sp:
        hypotheses = [{"id":"SP", "chains":parsed}]
    elif len(parsed)==1:
        positions = [1] if ether else [sn] if sn else [1,2]
        hypotheses = [{"id":f"sn{i}", "chains":[{**parsed[0], "sn_position":i}]} for i in positions]
    else:
        options = [parsed] if ordered or ether or parsed[0]==parsed[1] else [parsed,parsed[::-1]]
        hypotheses = [{"id":f"GP{i+1}", "chains":[{**c,"sn_position":j+1} for j,c in enumerate(cs)]}
                      for i,cs in enumerate(options)]
    if len(hypotheses)>1:
        notices.append("位点未知，分别列出两种 sn 假设。")

    def ion(name, v, layer, meta=None, lost=None):
        if not any(v.values()) or any(n<0 or n>parent[k] for k,n in v.items()):
            return None
        radical = (sum(_ELECTRONS[k]*n for k,n in v.items())-1)%2 != 0
        row = dict(id=f"f{len(fragments)+1}",name=name,layer=layer,formula=_formula(v),z=1,
                   electron_delta=-1,radical=radical,loss_formula=_formula(lost) if lost is not None else None)
        row.update(_values("mz",_mass(v,1)))
        row.update(_values("loss_mass",_mass(lost)) if lost is not None else dict(loss_mass=None,exact_loss_mass=None))
        row.update(meta or {})
        fragments.append(row)
        return row

    def loss(name, v, layer, meta=None):
        if any(n<0 for n in v.values()):
            return None
        return ion(name,_vector(parent,v,-1),layer,meta,v)

    def ladder(c, source, hypothesis):
        sites, hydroxyl = c["db_positions"], c["hydroxyl_positions"]
        if sites is None or hydroxyl is None:
            notices.append(f'{c["label"]} · {source} 缺少双键或羟基位置，未生成碳链阶梯。')
            return
        if not c["D"] and c["linkage"] not in ("alkyl_O", "alkenyl_P"):
            return
        meta = dict(source_chain=source,hypothesis=hypothesis,chain=c["label"])
        n, bonds = c["C"], c["positions"]
        for k in range(n-1,1,-1):
            omega = n-k
            if k in bonds:
                forbidden.append(dict(meta,bond=k,omega=omega,forbidden_peak=True))
                continue
            v = dict(C=omega,H=2*omega+1-2*sum(j>k for j in bonds),O=sum(j>k for j in hydroxyl))
            adjacent = [j for j in sites if abs(j-k)==1]
            site = dict(meta,bond=k,omega=omega,role="allylic_diagnostic_pair" if adjacent else "methylene_step",
                        weight=3 if adjacent else 1)
            radical=loss(f"C{k}–C{k+1} 断裂",v,"ladder",site)
            if not adjacent or not radical:
                continue
            h_loss=loss("烯丙位失氢",_vector(v,{"H":1}),"triplet",site)
            h_gain=loss("烯丙位得氢",_vector(v,{"H":1},-1),"triplet",site)
            if h_loss and h_gain:
                triplets.append(dict(meta,bond=k,omega=omega,db_positions=adjacent,methyl_side=any(k==j+1 for j in adjacent),
                                     radical_id=radical["id"],h_loss_id=h_loss["id"],h_gain_id=h_gain["id"]))

    for name, formula in _CONFIG["head"].get(d["head"], []):
        ion(name,_parse(formula),"headgroup")
    salt = _CONFIG["sodium"].get(d["head"])
    if adduct=="Na" and salt:
        for name, formula in salt["ions"]:
            ion(name,_parse(formula),"headgroup")
        for name, formula in salt["losses"]:
            loss(name,_parse(formula),"headgroup")
    for h in hypotheses:
        cs=h["chains"]
        if is_sp:
            b=cs[0]
            a=cs[1] if len(cs)==2 else None
            typ=b["hydroxyl_type"]
            if typ!="m":
                base=_parse(d["lcb"]["formula"])
                for name,k,keep,hh in _CONFIG["lcb"][typ]:
                    if b["C"]<=k or k in b["positions"]:
                        continue
                    retained=_vector(_parse(keep),{"H":2*sum(j<k for j in b["positions"])},-1)
                    lost=_vector(_vector(base,retained,-1),_parse(hh))
                    loss(name,lost,"lcb",dict(hypothesis=h["id"],source_chain="LCB",chain=b["label"]))
            else:
                notices.append(f'{b["label"]} 的羟基位点未指定，跳过羟基邻位断裂。')
            if a and a["is_alpha_oh"] and 1 not in a["positions"]:
                nacyl=_parse(d["n_acyl"]["ketene_formula"])
                loss("N-酰基 α-羟基邻位断裂",_vector(nacyl,_parse("CHO"),-1),"lcb",
                     dict(hypothesis=h["id"],source_chain="NAcyl",chain=a["label"]))
            ladder(b,"LCB",h["id"])
            if a:
                ladder(a,"NAcyl",h["id"])
        else:
            first=next((c for c in cs if c["sn_position"]==1),None)
            if first:
                ester=first["linkage"]=="acyl"
                v=_acyl(first["C"],first["D"])["fa"] if ester else _parse(d["ether"]["alcohol"])
                meta=dict(hypothesis=h["id"],source_chain="sn1",chain=first["label"])
                if len(cs)==1 and ester:
                    loss("sn-1 酯链丢失",v,"regio",meta)
                else:
                    loss("甘油 C1–C2 断裂",_vector(v,_parse("CH")),"regio",meta)
                if adduct=="Na" and len(cs)==2:
                    loss("甘油 C1–O 断裂" if ester else "C1–O 断裂 · 链醇丢失",v,"regio",meta)
                    if ester:
                        loss("O–(C=O) 断裂",_vector(v,_parse("H2O"),-1),"regio",meta)
                if first["linkage"]=="alkenyl_P" and first["C"]>2 and first["db_positions"] is not None and 2 not in first["positions"]:
                    loss("烯基醚远端断裂 · 保留乙烯氧基",_vector(v,_parse("C2H2O"),-1),"regio",dict(meta,weight=3))
            else:
                loss("游离 C1 羟甲基丢失",_parse("CH3O"),"regio",dict(hypothesis=h["id"],source_chain="sn1"))
            for c in cs:
                ladder(c,"sn"+str(c["sn_position"]),h["id"])
    refs = _CONFIG["reference"].get(parsed[0]["label"],[]) if is_sp else []
    return dict(name=d["name"],formula=d["formula"],adduct=adduct,precursor=p,hypotheses=hypotheses,fragments=fragments,
                forbidden=forbidden,triplets=triplets,reference_mz=refs,notices=list(dict.fromkeys(notices)))


def parse_spectrum(text):
    """Read an m/z and intensity peak list from CSV, TSV or space-separated text."""
    peaks=[]
    for i,line in enumerate(text.lstrip("\ufeff").splitlines(),1):
        if not line.strip() or re.match(r'^\s*(#|["\x27]?m[\s/]?z["\x27]?\s*[,;\t ])',line,re.I):
            continue
        try:
            mz,intensity=(float(s.strip('"')) for s in re.split(r'[,;\t ]+',line.strip()))
            if not isfinite(mz) or mz<=0 or not isfinite(intensity) or intensity<0:
                raise ValueError()
            peaks.append(dict(mz=mz,intensity=intensity))
        except ValueError as error:
            raise ValueError(f"第 {i} 行需要正 m/z 和非负强度两列") from error
    if not peaks:
        raise ValueError("谱图中没有峰列表")
    return peaks


def match_spectrum(result, peaks, *, tolerance=10, unit="ppm", energy=None, min_intensity=0):
    if (unit not in ("ppm","Da") or not isfinite(tolerance) or tolerance<=0 or not isfinite(min_intensity)
        or min_intensity<0 or (energy is not None and (not isfinite(energy) or energy<=0))):
        raise ValueError("匹配容差、能量或强度门槛无效")
    peaks=sorted(peaks,key=lambda p:p["mz"])
    mzs=[p["mz"] for p in peaks]
    matches={}
    for f in result["fragments"]:
        value=float(f["exact_mz"])
        delta=value*tolerance*1e-6 if unit=="ppm" else tolerance
        first=bisect_left(mzs,value-delta)
        best=None
        for i in range(first,len(peaks)):
            if mzs[i]>value+delta:
                break
            peak=peaks[i]
            if peak["intensity"]<=0 or peak["intensity"]<min_intensity:
                continue
            if best is None or (abs(peak["mz"]-value),-peak["intensity"])<(abs(best["mz"]-value),-best["intensity"]):
                best=dict(peak,index=i,error_ppm=(peak["mz"]-value)/value*1e6)
        if best:
            matches[f["id"]]=best
    geometry=[]
    for t in result["triplets"]:
        if not t["methyl_side"]:
            continue
        a,b=matches.get(t["h_loss_id"]),matches.get(t["radical_id"])
        value,classification=None,"missing"
        if a and b and a["index"]!=b["index"]:
            scale=max(a["intensity"],b["intensity"])
            i,j=a["intensity"]/scale,b["intensity"]/scale
            value=(i-j)/(i+j)
            classification=("energy_outside_range" if energy is None or not 6<=energy<=16 else
                            "E" if value>0.05+1e-14 else "Z" if value< -0.10-1e-14 else "indeterminate")
        geometry.append(dict(t,D=value,classification=classification,h_loss=a,radical=b))
    return dict(tolerance=tolerance,unit=unit,energy=energy,min_intensity=min_intensity,matches=matches,geometry=geometry)
