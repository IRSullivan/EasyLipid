"""Lazy PSI mzML reader. Catalog construction never decodes peak arrays."""
from __future__ import annotations

import base64
from bisect import bisect_left, bisect_right
from collections import Counter
from dataclasses import asdict, dataclass, field
from functools import lru_cache
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import struct
import tempfile
from xml.parsers import expat
from xml.etree.ElementTree import Element
import zlib

CACHE_VERSION = 1


def _local(name):
    return name.rsplit(":", 1)[-1]


def _parse_xml(source, start, end, characters=None):
    parser = expat.ParserCreate()
    parser.StartElementHandler = lambda n, a: start(_local(n), a, parser.CurrentByteIndex)
    parser.EndElementHandler = lambda n: end(_local(n), parser.CurrentByteIndex)
    if characters:
        parser.CharacterDataHandler = characters

    def reject_dtd(*args):
        raise ValueError("mzML 不接受 DTD 或外部实体")

    parser.StartDoctypeDeclHandler = reject_dtd
    try:
        if isinstance(source, bytes):
            parser.Parse(source, True)
        else:
            while block := source.read(1024 * 1024):
                parser.Parse(block, False)
            parser.Parse(b"", True)
    except expat.ExpatError as exc:
        raise ValueError(f"mzML XML 无效（第 {exc.lineno} 行）") from exc


def _offset_index(path):
    with path.open("rb") as f:
        f.seek(max(0, path.stat().st_size - 65536))
        tail = f.read()
        marker = re.search(rb"<(?:[\w.-]+:)?indexListOffset>\s*(\d+)\s*</", tail)
        if not marker:
            return {}
        offset = int(marker[1])
        if offset >= path.stat().st_size:
            return {}
        f.seek(offset)
        raw = f.read()
    out = {}
    in_spectra, ref = False, None
    value = []
    end = re.search(rb"</(?:[\w.-]+:)?indexList\s*>", raw)
    if not end:
        return {}

    def start(name, attrs, _):
        nonlocal in_spectra, ref
        if name == "index":
            in_spectra = attrs.get("name") == "spectrum"
        if name == "offset" and in_spectra:
            ref = attrs.get("idRef")
            value.clear()

    def close(name, _):
        nonlocal ref
        if name == "offset" and ref is not None:
            out[ref] = int("".join(value))
            ref = None

    try:
        _parse_xml(raw[:end.end()], start, close, lambda s: value.append(s) if ref is not None else None)
    except ValueError:
        return {}
    return out


def _cv(node, groups, deep=False):
    if node is None:
        return []
    nodes = node.iter() if deep else iter(node)
    params = []
    for item in nodes:
        if item.tag in ("cvParam","userParam"):
            params.append(item.attrib)
        elif item.tag == "referenceableParamGroupRef":
            params.extend(groups.get(item.get("ref"), []))
    return params


def _param(params, accession, default=None):
    return next((p for p in params if p.get("accession")==accession), default)


def _number(param):
    if not param:
        return None
    try:
        val = float(param.get("value", ""))
        return val if math.isfinite(val) else None
    except ValueError:
        return None


def _activation(params):
    modes, energies = set(), []
    for p in params:
        accession = p.get("accession","")
        name = p.get("name","").lower()
        if accession=="MS:1003294" or re.search(r"\bead\b|\beieio\b|electron.activat|electron impact excitation",name):
            modes.add("EAD")
        elif accession in ("MS:1000422","MS:1002481") or re.search(r"\bhcd\b|beam.type",name):
            modes.add("HCD")
        elif accession in ("MS:1000133","MS:1000433","MS:1002472") or "collision-induced dissociation" in name or name=="cid":
            modes.add("CID")
        elif accession in ("MS:1000598","MS:1000250","MS:1002631","MS:1000262","MS:1003246") or re.search(r"electron.transfer|electron.capture|\betd\b|\becd\b|photodissociation",name):
            modes.add("other")
        kind = None
        if accession=="MS:1000138" or "normalized collision energy" in name or re.search(r"\bnce\b",name):
            kind="NCE"
        elif "electron" in name and ("energy" in name or "kinetic" in name) or re.search(r"\bke\b",name):
            kind="KE"
        elif accession=="MS:1000045" or "collision energy" in name or "collision voltage" in name:
            kind="CE"
        if kind:
            value=p.get("value","") or p.get("name","")
            nums=[float(x) for x in re.findall(r"\d+(?:\.\d+)?",value)]
            energies.append({"kind":kind,"values":nums,"unit":p.get("unitName",""),"raw":value})
    mode = ("unknown" if not modes else "other" if "other" in modes or ("EAD" in modes and len(modes)>1)
            else "EAD" if "EAD" in modes else "HCD" if "HCD" in modes else "CID")
    if mode=="EAD":
        for e in energies:
            if e["kind"]=="CE" and (e["unit"].lower() in ("ev","electronvolt","electronvolts") or not e["unit"]):
                e["kind"]="KE"
    return mode, energies


@dataclass
class Scan:
    id: str
    level: int
    rt: float | None
    polarity: int
    profile: bool
    instrument: str | None
    offset: int
    end: int
    array_length: int | None
    precursors: list = field(default_factory=list)
    filter_string: str = ""


class MzML:
    """Plain, indexed or gzip mzML. Gzip is spooled once for seekable access."""

    def __init__(self, filename):
        self.original=Path(filename)
        self.path=self.original
        self._temp=None
        self.groups, self.instruments, self.file_content = {}, {}, []
        if self.original.suffix.lower()==".gz":
            self._temp=tempfile.TemporaryDirectory(prefix="lipidms-")
            self.path=Path(self._temp.name)/"input.mzML"
            try:
                with gzip.open(self.original,"rb") as src,self.path.open("wb") as dst:
                    shutil.copyfileobj(src,dst,1024*1024)
            except BaseException:
                self.close()
                raise
        try:
            self._read_catalog()
        except BaseException:
            self.close()
            raise

    def __enter__(self):
        return self

    def __exit__(self,*args):
        self.close()

    def close(self):
        self._load.cache_clear()
        if self._temp:
            self._temp.cleanup()
            self._temp=None

    def _read_catalog(self):
        index=_offset_index(self.path)
        capture, stack, scans = None, [], []
        offset=0
        default_instrument=None
        saw_mzml=False

        def start(tag,attrs,position):
            nonlocal capture, offset, default_instrument, saw_mzml
            if tag=="mzML":
                saw_mzml=True
            if tag=="run":
                default_instrument=attrs.get("defaultInstrumentConfigurationRef")
            if stack:
                node=Element(tag,attrs)
                stack[-1].append(node)
                stack.append(node)
            elif tag in ("spectrum","referenceableParamGroup","instrumentConfiguration","fileContent"):
                capture=tag
                offset=position
                stack.append(Element(tag,attrs))

        def end(tag,position):
            nonlocal capture
            if not stack:
                return
            node=stack.pop()
            if stack:
                return
            if capture=="referenceableParamGroup":
                self.groups[node.get("id")]=_cv(node,self.groups)
            elif capture=="instrumentConfiguration":
                names=_cv(node,self.groups,True)
                self.instruments[node.get("id")]={"names":[p.get("name","") for p in names],
                    "accessions":[p.get("accession","") for p in names]}
            elif capture=="fileContent":
                self.file_content=[p.get("name","") for p in _cv(node,self.groups)]
            else:
                params=_cv(node,self.groups)
                scan=node.find("./scanList/scan")
                rt_param=_param(_cv(scan,self.groups),"MS:1000016")
                rt=_number(rt_param)
                if rt is not None:
                    unit=rt_param.get("unitAccession")
                    name=rt_param.get("unitName","").lower()
                    if unit=="UO:0000010" or name in ("second","seconds","s"):
                        rt/=60
                    elif unit=="UO:0000032" or name in ("hour","hours","h"):
                        rt*=60
                    elif unit=="UO:0000028" or name in ("millisecond","milliseconds","ms"):
                        rt/=60000
                polarity=1 if _param(params,"MS:1000130") else -1 if _param(params,"MS:1000129") else 0
                level=int(_number(_param(params,"MS:1000511")) or 0)
                record=Scan(node.get("id",f"index={len(scans)}"),level,rt,polarity,bool(_param(params,"MS:1000128")),
                            scan.get("instrumentConfigurationRef",default_instrument) if scan is not None else default_instrument,
                            offset,position,int(node.get("defaultArrayLength")) if node.get("defaultArrayLength") is not None else None)
                filters=_param(_cv(scan,self.groups),"MS:1000512")
                record.filter_string=filters.get("value","") if filters else ""
                for pre in node.findall("./precursorList/precursor"):
                    iso=_cv(pre.find("isolationWindow"),self.groups)
                    mode,energy=_activation(_cv(pre.find("activation"),self.groups))
                    center=_number(_param(iso,"MS:1000827"))
                    low=_number(_param(iso,"MS:1000828"))
                    high=_number(_param(iso,"MS:1000829"))
                    selected=[]
                    for entry in pre.findall("./selectedIonList/selectedIon"):
                        selected.append({"mz":_number(_param(_cv(entry,self.groups),"MS:1000744")),
                                         "charge":_number(_param(_cv(entry,self.groups),"MS:1000041"))})
                    record.precursors.append(dict(ref=pre.get("spectrumRef"),center=center,low=low,high=high,
                                                  selected=selected,mode=mode,energy=energy))
                scans.append(record)
            capture=None

        with self.path.open("rb") as f:
            _parse_xml(f,start,end)
        if not saw_mzml or not scans:
            raise ValueError("未找到 mzML 光谱")
        use_index=bool(index) and all(index.get(s.id)==s.offset for s in scans)
        if use_index:
            for s in scans:
                s.offset=index[s.id]
        self.index_source="indexedmzML" if use_index else "XML offsets"
        self.scans=scans
        self.metadata=_metadata(self.instruments, self.file_content, self.index_source)
        self.decoded_scans=0

    def peaks(self,scan):
        return self._load(scan.offset,scan.end,scan.array_length,scan.profile)

    @lru_cache(maxsize=24)
    def _load(self,offset,end,array_length,profile):
        with self.path.open("rb") as f:
            f.seek(offset)
            raw=f.read(end-offset)
            close=re.match(rb"</(?:[\w.-]+:)?spectrum\s*>",f.read(256))
            if close:
                raw+=close[0]
        arrays={}
        array, binary = None, None

        def begin(tag, attrs, _):
            nonlocal array,binary
            if tag=="binaryDataArray":
                array=Element(tag,attrs)
            elif array is not None and tag in ("cvParam","userParam","referenceableParamGroupRef"):
                array.append(Element(tag,attrs))
            elif array is not None and tag=="binary":
                binary=[]

        def finish(tag,_):
            nonlocal array,binary
            if tag=="binaryDataArray" and array is not None:
                params=_cv(array,self.groups)
                for key,acc in (("mz","MS:1000514"),("intensity","MS:1000515")):
                    if _param(params,acc):
                        arrays[key]=_decode("".join(binary or []),params,array_length)
                array,binary=None,None

        _parse_xml(raw,begin,finish,lambda s:binary.append(s) if binary is not None else None)
        self.decoded_scans+=1
        if array_length==0 and not arrays:
            return (),()
        if set(arrays)!={"mz","intensity"} or len(arrays["mz"])!=len(arrays["intensity"]):
            raise ValueError("m/z 与强度数组缺失或长度不一致")
        mz,intensity=arrays["mz"],arrays["intensity"]
        if not all(math.isfinite(m) and m>0 and math.isfinite(i) and i>=0 for m,i in zip(mz,intensity)):
            raise ValueError("谱图含无效 m/z 或强度")
        if any(a>b for a,b in zip(mz,mz[1:])):
            points=sorted(zip(mz,intensity))
            mz,intensity=zip(*points)
        return centroid(mz,intensity) if profile else (mz,intensity)


def _decode(text,params,expected):
    ids={p.get("accession") for p in params}
    payload=base64.b64decode("".join(text.split()),validate=True)
    if "MS:1000574" in ids or ids.intersection({"MS:1002746","MS:1002747","MS:1002748"}):
        payload=zlib.decompress(payload)
    terms=[("decode_linear",{"MS:1002312","MS:1002746"}),
           ("decode_pic",{"MS:1002313","MS:1002747"}),
           ("decode_slof",{"MS:1002314","MS:1002748"})]
    for method,terms_ids in terms:
        if ids & terms_ids:
            try:
                import numpy as np
                import pynumpress
            except ImportError as error:
                raise ValueError("此文件使用 MS-Numpress。请安装 pynumpress 和 numpy，或转出 zlib/无压缩 mzML") from error
            values=tuple(getattr(pynumpress,method)(np.frombuffer(payload,dtype=np.uint8)))
            break
    else:
        if any(re.search(r"compression|encoding",p.get("name",""),re.I) and p.get("accession") not in ("MS:1000574","MS:1000576")
               for p in params if p.get("accession") not in {"MS:1000521","MS:1000523","MS:1000519","MS:1000522"}):
            raise ValueError("不支持此 mzML 峰数组压缩格式")
        fmt=next((code for acc,code in [("MS:1000523","d"),("MS:1000521","f"),("MS:1000519","i"),("MS:1000522","q")] if acc in ids),None)
        if fmt is None:
            raise ValueError("峰数组缺少 32/64 位数值类型")
        if len(payload)%struct.calcsize(fmt):
            raise ValueError("峰数组字节长度异常")
        endian=">" if any("big endian" in p.get("name","").lower() for p in params) else "<"
        values=tuple(item[0] for item in struct.iter_unpack(endian+fmt,payload))
    if expected is not None and len(values)!=expected:
        raise ValueError("峰数组长度与 mzML defaultArrayLength 不一致")
    return values


def centroid(mz,intensity):
    """Three-point quadratic vertex on the original m/z grid."""
    xs,ys=[],[]
    for i in range(1,len(mz)-1):
        a,b,c=intensity[i-1:i+2]
        if not (a < b >= c and b > 0):
            continue
        l,r=mz[i-1]-mz[i],mz[i+1]-mz[i]
        if l<0<r:
            curvature=((c-b)/r-(a-b)/l)/(r-l)
            slope=(a-b)/l-curvature*l
            delta=max(l,min(r,-slope/(2*curvature))) if curvature<0 else 0.0
            xs.append(mz[i]+delta)
            ys.append(b+slope*delta+curvature*delta*delta)
        else:
            xs.append(mz[i]);ys.append(b)
    return tuple(xs),tuple(ys)


def _metadata(instruments, file_content, index_source):
    for ins in instruments.values():
        names=" ".join(ins["names"]).lower()
        ids=set(ins["accessions"])
        ins["orbitrap"]="orbitrap" in names or "MS:1000484" in ids
        ins["qtof"]=bool(re.search(r"q.tof|zenotof|654[56]|tripletof|synapt|tims.?tof|xevo.*tof",names) or "MS:1000084" in ids)
        ins["linear_trap"]=bool(re.search(r"linear (?:quadrupole )?ion trap|linear trap",names) or "MS:1000291" in ids)
    orbitrap=any(i["orbitrap"] for i in instruments.values())
    qtof=any(i["qtof"] for i in instruments.values())
    instrument="Orbitrap + TOF" if orbitrap and qtof else "Orbitrap" if orbitrap else "Q-TOF" if qtof else "未识别"
    return dict(index_source=index_source,instrument=instrument,instrument_configs=instruments,file_content=file_content,
                has_low_mass_cutoff=any(i["linear_trap"] for i in instruments.values()),
                suggested_ms1_ppm=10 if orbitrap and not qtof else 20,suggested_ms2_ppm=20 if orbitrap and not qtof else 40)


def _source_fingerprint(path):
    path=Path(path)
    digest=hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda:stream.read(1024*1024),b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_cache(reader, filename):
    """Write centroid arrays and metadata in batches, preserving raw intensities."""
    import os
    import pyarrow as pa
    import pyarrow.parquet as pq

    filename=Path(filename)
    if filename.resolve()==reader.original.resolve():
        raise ValueError("Parquet 缓存路径必须与输入文件不同")
    if filename.suffix.lower()!=".parquet":
        raise ValueError("缓存文件须使用 .parquet 扩展名")
    metadata={"version":CACHE_VERSION,"metadata":reader.metadata,"source_sha256":_source_fingerprint(reader.original)}
    schema=pa.schema([("scan",pa.string()),("mz",pa.list_(pa.float64())),("intensity",pa.list_(pa.float64()))],
                     metadata={b"lipidms":json.dumps(metadata,ensure_ascii=False).encode()})
    fd,path=tempfile.mkstemp(prefix="lipidms-cache-",suffix=".parquet",dir=filename.parent)
    os.close(fd)
    batch=[]
    try:
        with pq.ParquetWriter(path,schema,compression="zstd") as writer:
            for scan in reader.scans:
                mz,y=reader.peaks(scan) if scan.level in (1,2) else ((),())
                batch.append({"scan":json.dumps(asdict(scan)),"mz":mz,"intensity":y})
                if len(batch)>=32:
                    writer.write_table(pa.Table.from_pylist(batch,schema=schema));batch.clear()
            if batch:
                writer.write_table(pa.Table.from_pylist(batch,schema=schema))
        os.replace(path,filename)
    finally:
        Path(path).unlink(missing_ok=True)


class ParquetReader:
    def __init__(self,filename,source=None):
        import pyarrow.parquet as pq
        self._file=pq.ParquetFile(filename,memory_map=False)
        try:
            meta=json.loads((self._file.schema_arrow.metadata or {})[b"lipidms"])
            if meta.get("version")!=CACHE_VERSION:
                raise ValueError("LipidMS 缓存版本不兼容")
            if source and meta.get("source_sha256")!=_source_fingerprint(source):
                raise ValueError("缓存对应不同的 mzML 源文件")
            self.metadata={**meta["metadata"],"index_source":"Parquet"}
            self.scans=[]
            self._lookup={}
            self.decoded_scans=0
            for row in range(self._file.num_row_groups):
                scans=self._file.read_row_group(row,columns=["scan"])[0].to_pylist()
                for col,raw in enumerate(scans):
                    scan=Scan(**json.loads(raw))
                    self._lookup[scan.id]=(row,col)
                    self.scans.append(scan)
        except BaseException:
            self.close()
            raise

    @lru_cache(maxsize=4)
    def _batch(self,index):
        self.decoded_scans+=1
        return self._file.read_row_group(index,columns=["mz","intensity"])

    def peaks(self,scan):
        row,col=self._lookup[scan.id]
        batch=self._batch(row)
        return tuple(batch[0][col].as_py()),tuple(batch[1][col].as_py())

    def __enter__(self):
        return self

    def close(self):
        self._batch.cache_clear()
        self._file.close()

    def __exit__(self,*args):
        self.close()
