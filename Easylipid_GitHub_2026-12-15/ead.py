"""EIEIO fragment formulas for theoretical calculations."""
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


def ladder_loss_atoms(carbon, bond, distal_double_bonds, hydroxyl_positions):
    omega = carbon - bond
    return dict(C=omega, H=2*omega+1-2*distal_double_bonds, O=sum(j>bond for j in hydroxyl_positions))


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
            v = ladder_loss_atoms(n,k,sum(j>k for j in bonds),hydroxyl)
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
            cer_t=d["head"]=="Cer" and typ=="t"
            meta=dict(hypothesis=h["id"],source_chain="LCB",chain=b["label"])
            if typ!="m":
                base=_parse(d["lcb"]["formula"])
                for name,k,keep,hh in _CONFIG["lcb"]["cer_t" if cer_t else typ]:
                    if b["C"]<=k or k in b["positions"]:
                        continue
                    retained=_vector(_parse(keep),{"H":2*sum(j<k for j in b["positions"])},-1)
                    lost=_vector(_vector(base,retained,-1),_parse(hh))
                    loss(name,lost,"lcb",meta)
            else:
                notices.append(f'{b["label"]} 的羟基位点未指定，跳过羟基邻位断裂。')
            if a and typ=="d" and (adduct=="H" or d["head"]=="Cer"):
                # This product is protonated, even when a sodium-bearing Cer precursor supplies it.
                lcb_ion=_vector(_vector(base,_parse("H")),_parse("H4O2"),-1)
                ion("长链碱基双脱水",lcb_ion,"lcb",meta)
            if cer_t:
                ion("[LCB - 2H2O - H]+",_vector(base,_parse("H5O2"),-1),"lcb",meta)
                if adduct=="Na":
                    dehydrated=_vector(_vector(base,_parse("H2O"),-1),_parse("Na"))
                    ion("[LCB - H2O + Na]+",dehydrated,"lcb",meta)
                    amide=_parse(d["n_acyl"]["amide_formula"])
                    acyl_tail=_formula(_vector(amide,_parse("CH2NO"),-1))
                    acyl_ion=_vector(_vector(amide,_parse("H"),-1),_parse("Na"))
                    ion(f"[{acyl_tail}CONH· + Na]+",acyl_ion,"lcb",
                        dict(hypothesis=h["id"],source_chain="NAcyl",chain=a["label"]))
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
                    # C2–C3 homolysis detaches an alkyl radical and leaves the vinyl bond intact.
                    loss("烯基醚远端断裂 · 保留乙烯氧基",_vector(v,_parse("C2H3O"),-1),"regio",dict(meta,weight=3))
            else:
                loss("游离 C1 羟甲基丢失",_parse("CH3O"),"regio",dict(hypothesis=h["id"],source_chain="sn1"))
            for c in cs:
                ladder(c,"sn"+str(c["sn_position"]),h["id"])
    refs = _CONFIG["reference"].get(parsed[0]["label"],[]) if is_sp and d["head"]!="Cer" else []
    return dict(name=d["name"],formula=d["formula"],adduct=adduct,precursor=p,hypotheses=hypotheses,fragments=fragments,
                forbidden=forbidden,triplets=triplets,reference_mz=refs,notices=list(dict.fromkeys(notices)))
