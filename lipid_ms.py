"""甘油磷脂与鞘脂单同位素质量与 ESI 碎片计算。需要同目录的 rules.json。

>>> calculate("PC", ["16:0", "18:1"])["acyl_fragments"][0]["nl_fa_mz"]
'488.3146'
>>> calculate("PE", [(18, 1)])["name"]
'LPE 18:1'
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from collections import Counter
from decimal import Decimal, ROUND_HALF_UP, localcontext
from functools import lru_cache
from pathlib import Path
from typing import Sequence, Union

_RULES = json.loads(Path(__file__).with_name("rules.json").read_text(encoding="utf-8-sig"))
_MASS = {k: Decimal(v) for k, v in _RULES["masses"].items()}
_ELECTRON = _MASS.pop("e")
_QUANTUM = Decimal("0.0001")
_UNIT = re.compile(r"([A-Z][a-z]?)([0-9]*)")
_CHAIN = re.compile(r"([0-9]+):([0-9]+)")
_LABELS = {"direct": "[M-H]-", "demethylated": "[M-CH3]-", "serine": "[M-H-C3H5NO2]-"}
Chain = Union[str, tuple[int, int], list[int]]


def _format(value: Decimal) -> str:
    return str(value.quantize(_QUANTUM, rounding=ROUND_HALF_UP))


@lru_cache(maxsize=None)
def _parse(text: str) -> Counter:
    """配置中的分子式可带负号，表示去除相应原子。"""
    sign = -1 if text.startswith("-") else 1
    i = int(sign < 0)
    counts = Counter()
    while i < len(text):
        match = _UNIT.match(text, i)
        if not match or match[1] not in _MASS:
            raise ValueError(f"配置中存在无效分子式 {text!r}")
        counts[match[1]] += sign * int(match[2] or 1)
        i = match.end()
    return counts


def _combine(*parts: dict, loss: dict | None = None) -> Counter:
    # 使用 update/subtract 是为了能检测负值。Counter 的 +/- 会静默删除负值。
    counts = Counter()
    for part in parts:
        counts.update(part)
    if loss is not None:
        counts.subtract(loss)
    if any(n < 0 for n in counts.values()):
        raise ValueError("反应后元素计数为负，请检查分子式和中性丢失规则")
    return counts


def _formula(atoms: dict) -> str:
    return "".join(
        el + (str(atoms[el]) if atoms[el] > 1 else "")
        for el in ("C", "H", "N", "O", "P", "Na", "K", "Li", "Cl", "S") if atoms.get(el)
    )


def _mass(atoms: dict, z: int = 0) -> Decimal:
    neutral = sum(_MASS[el] * n for el, n in atoms.items())
    return (neutral - z * _ELECTRON) / abs(z) if z else neutral


def _values(key: str, value: Decimal) -> dict:
    return {key: _format(value), "exact_" + key: format(value, ".8f")}


def _ion(atoms: dict, z: int) -> dict:
    return {"formula": _formula(atoms), "z": z, **_values("mz", _mass(atoms, z))}


def _read_chain(chain: Chain) -> tuple[int, int]:
    if isinstance(chain, str) and (match := _CHAIN.fullmatch(chain.strip())):
        c, d = int(match[1]), int(match[2])
    elif isinstance(chain, (list, tuple)) and len(chain) == 2 and all(type(n) is int for n in chain):
        c, d = chain
    else:
        raise ValueError("酰基链应写为 C:D（如 18:1）或两个整数 (C, D)")
    if 4 * c + 100 > 2**53 - 1:  # 与离线前端的整数安全范围一致
        raise ValueError("输入的碳数过大")
    if c < 2 or not 0 <= d <= c // 2 - 1:
        raise ValueError(f"无效酰基链 {c}:{d}，需 C ≥ 2 且 0 ≤ D ≤ ⌊C/2⌋ − 1")
    return c, d


def _acyl(c: int, d: int) -> dict:
    fa = {"C": c, "H": 2 * (c - d), "O": 2}
    return {
        "label": f"{c}:{d}",
        "fa": fa,
        "ketene": _combine(fa, loss=_parse("H2O")),
        "rcoo": _combine(fa, loss=_parse("H")),
        "pufa": c >= 20 and d >= 4,
    }


def _effective_ions(route: str, neutral: dict, precursors: dict) -> dict:
    deprotonated = precursors["-H"]
    if route == "direct":
        return {"direct": deprotonated}
    loss = _parse(_RULES["route_losses"][route])
    if route == "demethylated":
        return {route: _combine(neutral, loss=loss)}
    if route == "serine":
        return {route: _combine(deprotonated, loss=loss), "direct": deprotonated}
    raise ValueError(f"未知碎裂路径 {route!r}")


def _route(key: str, atoms: dict, precursors: dict) -> dict:
    sources = {
        "direct": (),
        "demethylated": (("HCOO", "甲酸甲酯"), ("CH3COO", "乙酸甲酯"), ("Cl", "氯甲烷")),
        "serine": (("-H", "丝氨酸残基"),),
    }
    via = []
    for precursor, name in sources[key]:
        loss = _combine(precursors[precursor], loss=atoms)
        via.append({
            "precursor": precursor, "name": name, "formula": _formula(loss),
            **_values("loss_mass", _mass(loss)),
        })
    return {"id": key, "label": _LABELS[key], **_ion(atoms, -1), "via": via}


def _chain_fragments(chain: dict, effective: dict, lyso: bool) -> dict:
    rcoo = chain["rcoo"]
    secondary = _combine(rcoo, loss=_parse("CO2")) if chain["pufa"] else None
    losses = []
    for route, atoms in effective.items():
        products = {"route": route}
        for kind in ("fa", "ketene"):
            fragment = _combine(atoms, loss=chain[kind])
            products[f"nl_{kind}_formula"] = _formula(fragment)
            products.update(_values(f"nl_{kind}_mz", _mass(fragment, -1)))
        losses.append(products)
    return {
        "acyl_label": chain["label"],
        "rcoo_formula": _formula(rcoo),
        **_values("rcoo_mz", _mass(rcoo, -1)),
        "fa_formula": _formula(chain["fa"]),
        **_values("fa_mass", _mass(chain["fa"])),
        "ketene_formula": _formula(chain["ketene"]),
        **_values("ketene_mass", _mass(chain["ketene"])),
        "nl_fa_mz": losses[0]["nl_fa_mz"],
        "nl_ketene_mz": losses[0]["nl_ketene_mz"],
        "losses": losses,
        "co2_loss_formula": _formula(secondary) if secondary else None,
        **(_values("co2_loss_mz", _mass(secondary, -1)) if secondary
           else {"co2_loss_mz": None, "exact_co2_loss_mz": None}),
        "ketene_note": "可能为弱信号，仅供理论参考" if lyso else None,
    }


def _head_fragments(head: dict, precursors: dict) -> list[dict]:
    fragments = []
    for rule in head["diagnostics"]:
        fragments.append({
            "name": rule["name"], **_ion(_parse(rule["formula"]), rule["z"]),
            "formula": rule["formula"], "precursor": rule.get("precursor"),
            "loss_formula": None, "loss_mass": None,
        })
    for rule in head["losses"]:
        precursor = rule["precursor"]
        loss = _parse(rule["formula"])
        product = _combine(precursors[precursor], loss=loss)
        fragments.append({
            "name": rule["name"], **_ion(product, _RULES["adducts"][precursor]["z"]),
            "precursor": precursor, "loss_formula": rule["formula"], **_values("loss_mass", _mass(loss)),
        })
    return fragments


def _sn_note(base: str, acyls: list[dict]) -> str:
    if acyls[0]["label"] == acyls[1]["label"]:
        return "两条链组成相同，对应碎片重合，无法用这些峰区分 sn 位次。"
    hint = {
        "PS": "PS 先脱丝氨酸的路径中，sn-1 羧酸根可能更强。",
        "PA": "PA 的 sn-2 中性丢失常较强，sn-1 羧酸根也可能更强。",
        "PI": "PI 的 sn-2 中性丢失常较强，羧酸根相对强度随碰撞条件变化。",
    }.get(base, "在部分低能 CID 条件下，sn-2 的羧酸根和中性丢失峰常较强。")
    return hint + "丰度受仪器和碰撞能量影响，不能单凭峰强确定位次。"


_SP = _RULES["sphingolipids"]


def _adducts(neutral: dict, rule: dict) -> dict:
    return {key: _combine(neutral, _parse(info["delta"])) for key, info in _RULES["adducts"].items()
            if not info.get("choline") or rule["route"] == "demethylated"}


def _common_ions(rule, neutral, precursors, effective):
    adducts = _RULES["adducts"]
    return {
        "precursors": {
            key: {
                "label": adducts[key]["label"], **_ion(atoms, adducts[key]["z"]),
                **_values("offset", _mass(atoms, adducts[key]["z"]) - _mass(neutral)),
            }
            for key, atoms in precursors.items()
        },
        "routes": [_route(key, atoms, precursors) for key, atoms in effective.items()],
        "head_fragments": _head_fragments(rule, precursors),
    }


def _product(name, atoms, z, loss=None, precursor=None):
    return {
        "name": name, **_ion(atoms, z), "precursor": precursor,
        "loss_formula": _formula(loss) if loss else None,
        **(_values("loss_mass", _mass(loss)) if loss else {"loss_mass": None, "exact_loss_mass": None}),
    }


def _sphingolipid(head, chains, ordered):
    if ordered:
        raise ValueError("鞘脂不使用 sn 位次")
    if len(chains) != (1 if head == "SPH" else 2):
        raise ValueError("SPH 仅需长链碱基，Cer 和 SM 还需要一条 N-酰基")
    match = re.fullmatch(r"([mdt])([0-9]+:[0-9]+)", str(chains[0]).strip().lower())
    if not match:
        raise ValueError("长链碱基应写为 m、d 或 t 加 C:D，例如 d18:1")
    c, d = _read_chain(match[2])
    if c < 3:
        raise ValueError("长链碱基至少需要 3 个碳")
    k = _SP["prefixes"][match[1]]
    label = f"{match[1]}{c}:{d}"
    base = {"C": c, "H": 2*c+3-2*d, "N": 1, "O": k}
    rule = _SP["classes"][head]
    n_acyl, parts = None, {}
    if head != "SPH":
        acyl, hydroxy = chains[1], False
        if isinstance(acyl, str):
            m = re.fullmatch(r"(h)?([0-9]+:[0-9]+)(\(2oh\))?", acyl.strip().lower())
            if not m or (m[1] and m[3]):
                raise ValueError("请输入 16:0、h16:0 或 16:0(2OH)")
            acyl, hydroxy = m[2], bool(m[1] or m[3])
        chain = _acyl(*_read_chain(acyl))
        ketene = _combine(chain["ketene"], {"O": int(hydroxy)})
        parts = {"ketene": ketene, "amide": _combine(ketene, _parse("NH3"))}
        n_acyl = {"label": ("h" if hydroxy else "") + chain["label"], "hydroxy": hydroxy}
        for key, atoms in parts.items():
            n_acyl[key + "_formula"] = _formula(atoms)
            n_acyl[key + "_mass"] = _format(_mass(atoms))
    neutral = _combine(base, parts.get("ketene", {}), _parse(rule["delta"]))
    precursors = _adducts(neutral, rule)
    effective = _effective_ions(rule["route"], neutral, precursors) if rule["route"] else {}
    protonated = _combine(base, {"H": 1})
    lcb_products, acyl_products, source = [], [], []
    for name, formula in _SP["lcb"]:
        loss = _parse(formula)
        if loss["O"] <= k:
            lcb_products.append(_product(name, _combine(protonated, loss=loss), 1, loss, "LCB+H" if loss else None))
    if head != "SM":
        water = _parse("H2O")
        source.append({**_product("源内脱水", _combine(precursors["H"], loss=water), 1, water, "H"),
                       "label": "[M+H-H2O]+"})
    if n_acyl:
        amidate = _combine(parts["amide"], loss=_parse("H"))
        for series, name, delta in _SP["series"]:
            acyl_products.append({**_product(name, _combine(amidate, _parse(delta)), -1), "series": series})
        if n_acyl["hydroxy"] and head == "Cer":
            carboxylate = _combine(parts["ketene"], _parse("HO"))
            acyl_products.append({**_product("α-羟基脂肪酸羧酸根", carboxylate, -1), "weak": True})
        for name, key, water in _SP["losses"]:
            if water and head != "Cer":
                continue
            loss = _combine(parts[key], _parse("H2O" if water else ""))
            route = rule["route"]
            acyl_products.append(_product(name, _combine(effective[route], loss=loss), -1, loss, route))
    return {
        "family": "SP", "head": head, "name": f"{head} {label}" + ("/" + n_acyl["label"] if n_acyl else ""),
        "formula": _formula(neutral), **_values("neutral_mass", _mass(neutral)),
        "lcb": {"label": label, "hydroxyls": k, "formula": _formula(base), **_values("neutral_mass", _mass(base))},
        "n_acyl": n_acyl, "source_ions": source, "ionization_note": rule["note"],
        "lcb_fragments": lcb_products, "acyl_fragments": acyl_products,
        **_common_ions(rule, neutral, precursors, effective),
    }


def _ms2(d, key):
    """按所选母离子分流。连续丢失保留每一步的实际起始离子。"""
    cfg = _RULES["ms2"]
    p, head = d["precursors"][key], d["head"]
    z, sp, chol = p["z"], d.get("family") == "SP", head in ("PC", "SM")
    hg, rows = cfg["headgroups"].get(head), []
    links = []
    if not sp:
        for i, a in enumerate(d["acyl_fragments"]):
            pos = "sn-" + str(i + 1 + int(bool(d["ether"]))) if d["ordered"] else "链 " + "AB"[i]
            links.append(((a["acyl_label"], pos), a))
    n = (d["n_acyl"]["label"], "N-酰基") if d.get("n_acyl") else None
    b = (d["lcb"]["label"], "LCB") if sp else None
    ether = (d["ether"]["label"], "sn-1") if d.get("ether") else None

    def emit(name, v, kind, link=None, loss=None, start=p):
        atoms = _parse(v) if isinstance(v, str) else v
        parent = _parse(p["formula"])
        if not any(atoms.values()) or any(x < 0 or x > parent[k] for k, x in atoms.items()):
            return
        chain, position = link or (None, None)
        rows.append({
            **_product(name, atoms, z, loss, key), "kind": kind, "chain": chain, "position": position,
            "start_label": start["label"], "start_mz": start["mz"], "exact_start_mz": start["exact_mz"],
        })

    def nl(name, items, link=None, start=p, kind="loss"):
        loss = _combine(*(_parse(x) if isinstance(x, str) else x for x in items))
        v = _parse(start["formula"]).copy()
        v.subtract(loss)
        emit(name, v, kind, link, loss, start)

    if z == 1:
        if key in cfg["metals"]:
            if hg:
                emit("金属加合头基", _combine(_parse(hg), _parse(key)), "metal_head")
                salt = _combine(_parse(hg), _parse(key), loss=_parse("H"))
                nl("丢失头基金属盐", [salt])
                for link, a in links:
                    nl("丢失头基金属盐与脂肪酸", [salt, a["fa_formula"]], link)
                    nl("丢失头基金属盐与烯酮", [salt, a["ketene_formula"]], link)
                if chol:
                    nl("丢失三甲胺", ["C3H9N"])
                    nl("丢失磷酸胆碱", [hg])
                if head == "SM" and key == "Na":
                    nl("丢失磷酸胆碱与甲醛", [hg, "CH2O"])
            if head == "Cer" and key == "Na":
                nl("丢失甲醛", ["CH2O"])
            for f in d["head_fragments"]:
                if f["z"] == 1 and not f["loss_mass"] and f["precursor"] == key:
                    emit(f["name"], f["formula"], "head")
        else:
            if key == "NH4":
                nl("脱氨生成质子化离子", ["NH3"], kind="intermediate")
            h = d["precursors"]["H"]
            for f in d["head_fragments"]:
                if f["z"] != 1:
                    continue
                if f["loss_mass"] and f["precursor"] == "H":
                    nl(f["name"], [f["loss_formula"]], start=h)
                if not f["loss_mass"] and not f["precursor"]:
                    emit(f["name"], f["formula"], "head")
            if sp:
                if n:
                    amide = _combine(_parse(d["n_acyl"]["amide_formula"]), _parse("H"))
                    emit("质子化脂肪酰胺", amide, "amide", n)
                    emit("质子化乙烯基酰胺", _combine(amide, _parse("C2H2")), "vinyl_amide", n)
                base = {**d["lcb_fragments"][0], "label": "[LCB+H]+"}
                for f in d["lcb_fragments"]:
                    if f["loss_mass"]:
                        nl(f["name"], [f["loss_formula"]], b, base)
                    elif head != "SPH":
                        emit(f["name"], f["formula"], "lcb", b)
            else:
                for link, a in links:
                    emit("酰基正离子 [RCO]⁺", _combine(_parse(a["ketene_formula"]), _parse("H")), "acylium", link)
        if ether:
            start = d["precursors"]["H"] if key == "NH4" else p
            if d["bond"] == "ether":
                emit("醚键断裂 R₁⁺", _combine(_parse(d["ether"]["delta"]), _parse("H")), "ether", ether)
            elif head == "PA":
                nl("丢失 sn-1 脂肪醇", [d["ether"]["alcohol"]], ether, start, "vinyl_ether")
            else:
                nl("丢失头基醇与 sn-1 脂肪醇", [_RULES["heads"][head]["delta"], "H2O", d["ether"]["alcohol"]],
                   ether, start, "vinyl_ether")
        return rows

    if head == "SPH":
        return rows
    core = d["precursors"]["-CH3" if chol and key != "-H" else "-H"]
    if core["label"] != p["label"]:
        delta = _combine(_parse(p["formula"]), loss=_parse(core["formula"]))
        nl("生成去甲基化离子" if chol else "生成去质子化离子", [delta], kind="intermediate")
    for f in d["head_fragments"]:
        if f["z"] != -1:
            continue
        if f["loss_mass"]:
            nl(f["name"], [f["loss_formula"]], start=core, kind="intermediate")
        else:
            emit(f["name"], f["formula"], "head")
    if chol:
        for formula in cfg["choline_losses"]:
            nl("胆碱断裂 −" + formula, [formula], None, core, "choline")
            for link, a in links:
                nl("丢失 " + formula + " 与脂肪酸", [formula, a["fa_formula"]], link, core, "choline_fa")
            if n:
                nl("丢失 " + formula + " 与脂肪酸", [formula, d["n_acyl"]["ketene_formula"], "H2O"], n, core, "choline_fa")
        if key == "-H":
            return rows
    if sp:
        for f in d["acyl_fragments"]:
            if f["loss_mass"]:
                nl(f["name"], [f["loss_formula"]], n, core)
            else:
                emit((f["series"] + " · " if "series" in f else "") + f["name"], f["formula"], "amide_anion", n)
    else:
        for link, a in links:
            emit("羧酸根离子", a["rcoo_formula"], "rcoo", link)
            if a["co2_loss_mz"]:
                nl("羧酸根脱 CO₂", ["CO2"], link, {**_ion(_parse(a["rcoo_formula"]), -1), "label": "[RCOO]-"})
            for r in d["routes"]:
                suffix = ("（主路径）" if r["id"] == "serine" else "（次路径）") if len(d["routes"]) > 1 else ""
                nl("丢失脂肪酸" + suffix, [a["fa_formula"]], link, r)
                nl("丢失烯酮" + suffix, [a["ketene_formula"]], link, r)
    return rows


def calculate(head: str, chains: Sequence[Chain], *, ordered=False, bond=None, precursor=None) -> dict:
    """GP 首链可写 O-18:0 或 P-18:0。precursor 接受加合物编号或完整离子式，只筛选 ms2_by_precursor。"""
    with localcontext() as ctx:
        ctx.prec = 40
        d = _assemble(head, chains, ordered=ordered, bond=bond)
        keys = [k for k, p in d["precursors"].items() if precursor in (None, k, p["label"])]
        if not keys:
            raise ValueError("所选母离子不适用于该脂质")
        d["ms2_by_precursor"] = {k: _ms2(d, k) for k in keys}
        return d


def _assemble(head: str, chains: Sequence[Chain], *, ordered=False, bond=None) -> dict:
    """计算 GP、Lyso-GP 或 SPH、Cer、SM。鞘脂先输入 LCB，再按需输入 N-酰基。质量以四位小数字符串返回，exact_ 字段保留八位。

    一条酰基自动使用 Lyso 命名。指定 ordered=True 时，双链按 sn-1、sn-2
    顺序命名并给出经验提示。acyl_fragments 各项的 nl_fa_mz、nl_ketene_mz
    对应主路径，losses 数组包含全部路径。中性丢失质量单位为 Da。
    """
    if not isinstance(head, str):
        raise ValueError("请提供脂质类别")
    if not isinstance(chains, (list, tuple)) or len(chains) not in (1, 2):
        raise ValueError("请提供一条或两条酰基链")
    if not isinstance(ordered, bool):
        raise ValueError("ordered 应为布尔值")
    head = head.strip().upper()
    sph_head = next((k for k in _SP["classes"] if k.upper() == head), None)
    if sph_head:
        if bond is not None:
            raise ValueError("鞘脂不使用 sn-1 键型")
        with localcontext() as ctx:
            ctx.prec = 40
            return _sphingolipid(sph_head, chains, ordered)
    if head.removeprefix("L") not in _RULES["heads"]:
        raise ValueError("不支持的脂质类别")
    lyso = len(chains) == 1
    if head.startswith("L") and not lyso:
        raise ValueError("Lyso 只能包含一条酰基链")
    base = head.removeprefix("L")
    rule = _RULES["heads"][base]
    first = chains[0]
    match = re.fullmatch(r"([OP])-([0-9]+:[0-9]+)", str(first).strip().upper())
    if match:
        inferred = "ether" if match[1] == "O" else "vinyl-ether"
        if bond is not None and bond != inferred:
            raise ValueError("首链前缀与指定的键型不一致")
        bond, first = inferred, match[2]
    if bond is None:
        bond = "acyl"
    if bond not in _RULES["ms2"]["bonds"]:
        raise ValueError("不支持的 sn-1 键型")
    ether, delta = None, {}
    if bond != "acyl":
        c, d = _read_chain(first)
        delta = {"C": c, "H": 2*c-2*d-(2 if bond=="vinyl-ether" else 0)}
        ether = {"label": _RULES["ms2"]["bonds"][bond] + f"{c}:{d}", "delta": _formula(delta),
                 "alcohol": _formula(_combine(delta, _parse("H2O")))}
        ordered = not lyso
    acyls = [_acyl(*_read_chain(chain)) for chain in (chains[1:] if ether else chains)]
    neutral = _combine(_parse(_RULES["core"]), _parse(rule["delta"]), delta, *(a["ketene"] for a in acyls))
    precursors = _adducts(neutral, rule)
    effective = _effective_ions(rule["route"], neutral, precursors)
    name = ("L" if lyso else "") + base + " " + ("/" if ordered else "_").join(([ether["label"]] if ether else []) + [a["label"] for a in acyls])
    # 即使调用方使用低精度 Decimal 上下文，仍保留所有原子质量有效位。
    with localcontext() as context:
        context.prec = max(28, len(str(neutral["H"])) + 16)
        return {
            "name": name, "head": base, "lyso": lyso, "ordered": ordered and not lyso, "ether": ether, "bond": bond,
            "formula": _formula(neutral), **_values("neutral_mass", _mass(neutral)),
            **_values("co2_mass", _mass(_parse("CO2"))),
            **_common_ions(rule, neutral, precursors, effective),
            "acyl_fragments": [_chain_fragments(a, effective, lyso) for a in acyls],
            "sn_note": _sn_note(base, acyls) if ordered and not lyso and not ether else None,
        }


def calculate_ead(head, chains, **options):
    """Compute EAD candidates using the same elemental assembly as CID."""
    from ead import generate_ead
    return generate_ead(head, chains, **options)


def main() -> None:
    parser = argparse.ArgumentParser(description="计算甘油磷脂与鞘脂精确质量和 ESI 碎片，以 JSON 输出")
    parser.add_argument("head", help="类别，如 PC、LPE、SPH、Cer、SM")
    parser.add_argument("chains", nargs="+", metavar="C:D", help="输入 GP 的酰基链或鞘脂的 LCB 和可选 N-酰基，如 d18:1 16:0")
    parser.add_argument("--ordered", action="store_true", help="双链按 sn-1、sn-2 输入")
    parser.add_argument("--bond", choices=["acyl", "ether", "vinyl-ether"], help="GP 首链键型")
    parser.add_argument("--precursor", help="MS² 母离子，如 Na、[M+Li]+ 或 [M-CH3]-")
    parser.add_argument("--ead", action="store_true", help="计算 EAD 碎片")
    parser.add_argument("--sn-position", type=int, choices=[1,2], help="EAD 单链 GP 的占据位点")
    parser.add_argument("--spectrum", type=Path, help="EAD 实测峰列表")
    parser.add_argument("--tolerance", type=float, default=10)
    parser.add_argument("--unit", choices=["ppm","Da"], default="ppm")
    parser.add_argument("--energy", type=float)
    parser.add_argument("--min-intensity", type=float, default=0)
    args = parser.parse_args()
    try:
        if args.ead:
            if args.bond is not None:
                parser.error("EAD 请在链上写 O- 或 P- 前缀")
            result = calculate_ead(args.head, args.chains, ordered=args.ordered,
                                   adduct=args.precursor or "H", sn_position=args.sn_position)
            if args.spectrum:
                from ead import match_spectrum, parse_spectrum
                result["observed"] = match_spectrum(result, parse_spectrum(args.spectrum.read_text(encoding="utf-8")),
                    tolerance=args.tolerance, unit=args.unit, energy=args.energy, min_intensity=args.min_intensity)
        else:
            result = calculate(args.head, args.chains, ordered=args.ordered, bond=args.bond, precursor=args.precursor)
    except (ValueError, OSError) as error:
        parser.error(str(error))
    if not sys.stdout.isatty():
        sys.stdout.reconfigure(encoding="utf-8")
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
