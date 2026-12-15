"""Lazy PSI mzML reader. Catalog construction never decodes peak arrays."""
from __future__ import annotations

import base64
import binascii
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

import numpy as np

CACHE_VERSION = 2
MAX_PEAK_ARRAY_BYTES = 64 * 1024**2
RT_TO_MIN = {"second": 1 / 60, "minute": 1., "hour": 60., "millisecond": 1 / 60000}
_RT_ACCESSIONS = {"UO:0000010": "second", "UO:0000031": "minute",
                  "UO:0000032": "hour", "UO:0000028": "millisecond"}
_RT_UNIT_NAMES = {"s": "second", "min": "minute", "h": "hour", "ms": "millisecond",
                  **{name: name for name in RT_TO_MIN},
                  **{name + "s": name for name in RT_TO_MIN}}


def _local(name):
    return name.rsplit(":", 1)[-1]


def _absolute_byte_index(raw, bytes_fed):
    # Windows Expat can use signed 32-bit XML_Index, even in a 64-bit process.
    # Place the low word at the latest matching offset in the fed input.
    if raw < 0 or (bytes_fed >= (1 << 32) and raw < (1 << 32)):
        low = raw & 0xffffffff
        return low + ((bytes_fed - low) // (1 << 32)) * (1 << 32)
    return raw


def _parse_xml(source, start, end, characters=None, *, byte_count=None):
    parser = expat.ParserCreate()
    bytes_fed = 0

    def parse(block, final=False):
        nonlocal bytes_fed
        bytes_fed += len(block)
        parser.Parse(block, final)

    parser.StartElementHandler = lambda n, a: start(_local(n), a, _absolute_byte_index(parser.CurrentByteIndex, bytes_fed))
    parser.EndElementHandler = lambda n: end(_local(n), _absolute_byte_index(parser.CurrentByteIndex, bytes_fed))
    if characters:
        parser.CharacterDataHandler = characters

    def reject_dtd(*args):
        raise ValueError("mzML 不接受 DTD 或外部实体")

    parser.StartDoctypeDeclHandler = reject_dtd
    try:
        if isinstance(source, bytes):
            parse(source, True)
        else:
            if byte_count is None:
                for block in iter(lambda: source.read(1024 * 1024), b""):
                    parse(block)
            else:
                while byte_count:
                    block = source.read(min(byte_count, 1024 * 1024))
                    if not block:
                        raise ValueError("mzML 谱图数据不完整")
                    parse(block)
                    byte_count -= len(block)
            parse(b"", True)
    except expat.ExpatError as exc:
        raise ValueError(f"mzML XML 无效（第 {exc.lineno} 行）") from exc


def _offset_index(path):
    class IndexComplete(Exception):
        pass

    out = {}
    in_spectra, ref = False, None
    value = []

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
        if name == "indexList":
            raise IndexComplete

    size = path.stat().st_size
    with path.open("rb") as stream:
        stream.seek(max(0, size - 65536))
        tail = stream.read()
        marker = re.search(rb"<(?:[\w.-]+:)?indexListOffset>\s*(\d+)\s*</", tail)
        if not marker or int(marker[1]) >= size:
            return {}
        stream.seek(int(marker[1]))
        try:
            _parse_xml(stream, start, close, lambda text: value.append(text) if ref is not None else None)
        except IndexComplete:
            return out
        except ValueError:
            pass
    return {}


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
    mode = ("EAD" if "EAD" in modes else "unknown" if not modes else "other" if "other" in modes
            else "HCD" if "HCD" in modes else "CID")
    if mode=="EAD":
        for e in energies:
            if e["kind"]=="CE" and (e["unit"].lower() in ("ev","electronvolt","electronvolts") or not e["unit"]):
                e["kind"]="KE"
    return mode, energies


@dataclass(slots=True)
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
    intensity_unit: str | None = None
    unresolved_rt: float | None = None
    rt_unit_source: str | None = None


class MzML:
    """Plain, indexed or gzip mzML. Gzip is spooled once for seekable access."""

    def __init__(self, filename):
        self.original=Path(filename)
        self.path=self.original
        self._temp=None
        self._stream=None
        self.groups, self.instruments, self.file_content = {}, {}, []
        if self.original.suffix.lower()==".gz":
            self._temp=tempfile.TemporaryDirectory(prefix="lipidms-")
            self.path=Path(self._temp.name)/"input.mzML"
            try:
                with gzip.open(self.original,"rb") as src,self.path.open("wb") as dst:
                    space=shutil.disk_usage(self.path.parent).free
                    for block in iter(lambda: src.read(1024*1024), b""):
                        if space < len(block):
                            raise ValueError("临时磁盘空间不足，无法解压 mzML.gz")
                        dst.write(block)
                        space-=len(block)
            except BaseException:
                self.close()
                raise
        try:
            self._read_catalog()
            self._stream=self.path.open("rb")
        except BaseException:
            self.close()
            raise

    def __enter__(self):
        return self

    def __exit__(self,*args):
        self.close()

    def close(self):
        self._load.cache_clear()
        if self._stream is not None:
            self._stream.close()
            self._stream=None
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
                raw_rt=_number(rt_param)
                rt=unresolved_rt=None
                if raw_rt is not None and raw_rt >= 0:
                    accession=rt_param.get("unitAccession")
                    name=_RT_UNIT_NAMES.get(rt_param.get("unitName","").strip().lower())
                    unit=_RT_ACCESSIONS.get(accession) if accession else name
                    if unit and (name is None or name == unit):
                        normalized=raw_rt*RT_TO_MIN[unit]
                        rt=normalized if math.isfinite(normalized) else None
                    else:
                        unresolved_rt=raw_rt
                polarity=1 if _param(params,"MS:1000130") else -1 if _param(params,"MS:1000129") else 0
                level=int(_number(_param(params,"MS:1000511")) or 0)
                record=Scan(node.get("id",f"index={len(scans)}"),level,rt,polarity,bool(_param(params,"MS:1000128")),
                            scan.get("instrumentConfigurationRef",default_instrument) if scan is not None else default_instrument,
                            offset,position,int(node.get("defaultArrayLength")) if node.get("defaultArrayLength") is not None else None)
                record.unresolved_rt=unresolved_rt
                record.rt_unit_source=unit if rt is not None else None
                filters=_param(_cv(scan,self.groups),"MS:1000512")
                record.filter_string=filters.get("value","") if filters else ""
                if level == 2:
                    for array in node.findall("./binaryDataArrayList/binaryDataArray"):
                        intensity = _param(_cv(array, self.groups), "MS:1000515")
                        if intensity is not None:
                            record.intensity_unit = intensity.get("unitAccession")
                            break
                    if record.intensity_unit is None:
                        base_peak = _param(params, "MS:1000505") or {}
                        record.intensity_unit = base_peak.get("unitAccession")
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
        self.index_source="indexedmzML" if use_index else "XML offsets"
        self.scans=scans
        self.metadata=_metadata(self.instruments, self.file_content, self.index_source)
        self.decoded_scans=0

    def peak_arrays(self,scan):
        """Read peak values as typed arrays so extraction need not box every point."""
        size=scan.end-scan.offset
        load=self._load if size <= 2*1024**2 else self._read_peaks
        return load(scan.offset,scan.end,scan.array_length,scan.profile)

    def peaks(self,scan):
        mz, intensity = self.peak_arrays(scan)
        return tuple(mz.tolist()), tuple(intensity.tolist())

    @lru_cache(maxsize=24)
    def _load(self,offset,end,array_length,profile):
        return self._read_peaks(offset,end,array_length,profile)

    def _read_peaks(self,offset,end,array_length,profile):
        arrays={}
        array, binary = None, None
        encoded_bytes = 0
        # Reserve room for zlib framing and incompressible data, plus base64 padding.
        max_encoded = 4 * ((MAX_PEAK_ARRAY_BYTES + (MAX_PEAK_ARRAY_BYTES >> 6) + 65) // 3)
        whitespace = str.maketrans("", "", " \t\r\n")

        def begin(tag, attrs, _):
            nonlocal array,binary,encoded_bytes
            if tag=="binaryDataArray":
                array=Element(tag,attrs)
            elif array is not None and tag in ("cvParam","userParam","referenceableParamGroupRef"):
                array.append(Element(tag,attrs))
            elif array is not None and tag=="binary":
                binary=[]
                encoded_bytes=0

        def characters(text):
            nonlocal encoded_bytes
            if binary is not None:
                if " " in text or "\n" in text or "\t" in text or "\r" in text:
                    text=text.translate(whitespace)
                encoded_bytes+=len(text)
                if encoded_bytes>max_encoded:
                    raise ValueError("单条峰数组编码超过允许大小")
                binary.append(text)

        def finish(tag,_):
            nonlocal array,binary
            if tag=="binaryDataArray" and array is not None:
                params=_cv(array,self.groups)
                for key,acc in (("mz","MS:1000514"),("intensity","MS:1000515")):
                    if _param(params,acc):
                        arrays[key]=_decode("".join(binary or []),params,array_length,as_array=True)
                array,binary=None,None

        stream = self._stream
        if stream is None:
            raise ValueError("mzML 文件已关闭")
        stream.seek(offset)
        size = end - offset
        if size <= 2*1024**2:
            raw = stream.read(size)
            close = re.match(rb"</(?:[\w.-]+:)?spectrum\s*>", stream.read(256))
            _parse_xml(raw + (close[0] if close else b""), begin, finish, characters)
        else:
            stream.seek(end)
            close = re.match(rb"</(?:[\w.-]+:)?spectrum\s*>", stream.read(256))
            stream.seek(offset)
            _parse_xml(stream, begin, finish, characters, byte_count=size + (len(close[0]) if close else 0))
        self.decoded_scans+=1
        if array_length==0 and not arrays:
            return np.empty(0), np.empty(0)
        if set(arrays)!={"mz","intensity"} or len(arrays["mz"])!=len(arrays["intensity"]):
            raise ValueError("m/z 与强度数组缺失或长度不一致")
        mz,intensity=arrays["mz"],arrays["intensity"]
        if not (np.isfinite(mz).all() and np.isfinite(intensity).all() and (mz > 0).all() and (intensity >= 0).all()):
            raise ValueError("谱图含无效 m/z 或强度")
        if np.any(mz[:-1] > mz[1:]):
            # The previous tuple sort ordered equal masses by intensity too.
            order=np.lexsort((intensity,mz))
            mz,intensity=mz[order],intensity[order]
        return _centroid_arrays(mz,intensity) if profile else (mz,intensity)


def _decode(text,params,expected,*,as_array=False):
    ids={p.get("accession") for p in params}
    terms=[("decode_linear",{"MS:1002312","MS:1002746"}),
           ("decode_pic",{"MS:1002313","MS:1002747"}),
           ("decode_slof",{"MS:1002314","MS:1002748"})]
    method=next((name for name, accessions in terms if ids & accessions),None)
    fmt=next((code for acc,code in [("MS:1000523","d"),("MS:1000521","f"),("MS:1000519","i"),("MS:1000522","q")] if acc in ids),None)
    width=struct.calcsize(fmt) if fmt else None
    limit=MAX_PEAK_ARRAY_BYTES
    if expected is not None:
        if expected < 0:
            raise ValueError("峰数组声明长度无效")
        if method:
            limit=min(limit,expected*5+16)
        elif width:
            if expected*width > limit:
                raise ValueError("单条峰数组解码超过 64 MiB")
            limit=expected*width
    try:
        payload=base64.b64decode(text,validate=True)
    except binascii.Error:
        payload=base64.b64decode("".join(text.split()),validate=True)
    if "MS:1000574" in ids or ids.intersection({"MS:1002746","MS:1002747","MS:1002748"}):
        decoder=zlib.decompressobj()
        payload=decoder.decompress(payload,limit+1)
        if len(payload)>limit:
            raise ValueError("峰数组解码超过声明长度或 64 MiB")
        if not decoder.eof or decoder.unused_data:
            raise ValueError("峰数组的 zlib 数据不完整或有多余字节")
    elif len(payload)>limit:
        raise ValueError("峰数组超过声明长度或 64 MiB")
    if method:
        try:
            import pynumpress
        except ImportError as error:
            raise ValueError("此文件使用 MS-Numpress。请安装 pynumpress 和 numpy，或转出 zlib/无压缩 mzML") from error
        values=getattr(pynumpress,method)(np.frombuffer(payload,dtype=np.uint8))
    else:
        if any(re.search(r"compression|encoding",p.get("name",""),re.I) and p.get("accession") not in ("MS:1000574","MS:1000576")
               for p in params if p.get("accession") not in {"MS:1000521","MS:1000523","MS:1000519","MS:1000522"}):
            raise ValueError("不支持此 mzML 峰数组压缩格式")
        if fmt is None:
            raise ValueError("峰数组缺少 32/64 位数值类型")
        if len(payload)%width:
            raise ValueError("峰数组字节长度异常")
        endian=">" if any("big endian" in p.get("name","").lower() for p in params) else "<"
        values=np.frombuffer(payload,dtype=endian+fmt)
    if expected is not None and len(values)!=expected:
        raise ValueError("峰数组长度与 mzML defaultArrayLength 不一致")
    return np.asarray(values,dtype=np.float64) if as_array else tuple(values.tolist())


def _centroid_arrays(mz, intensity):
    left, middle, right = intensity[:-2], intensity[1:-1], intensity[2:]
    peaks = np.flatnonzero((left < middle) & (middle >= right) & (middle > 0)) + 1
    masses = mz[peaks].copy()
    heights = intensity[peaks].copy()
    l, r = mz[peaks - 1] - masses, mz[peaks + 1] - masses
    good = (l < 0) & (r > 0)
    indices = peaks[good]
    l, r, b = l[good], r[good], heights[good]
    left_slope = (intensity[indices - 1] - b) / l
    curvature = ((intensity[indices + 1] - b) / r - left_slope) / (r - l)
    slope = left_slope - curvature*l
    delta = np.zeros(len(indices))
    concave = curvature < 0
    delta[concave] = np.clip(-slope[concave]/(2*curvature[concave]), l[concave], r[concave])
    masses[good] += delta
    heights[good] = b + slope*delta + curvature*delta*delta
    return masses, heights


def centroid(mz,intensity):
    """Three-point quadratic vertex on the original m/z grid."""
    masses, heights = _centroid_arrays(np.asarray(mz,dtype=float), np.asarray(intensity,dtype=float))
    return tuple(masses.tolist()), tuple(heights.tolist())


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
    size=0
    try:
        with pq.ParquetWriter(path,schema,compression="zstd") as writer:
            for scan in reader.scans:
                mz,y=reader.peak_arrays(scan) if scan.level in (1,2) else (np.empty(0),np.empty(0))
                row_size=mz.nbytes+y.nbytes
                if batch and (len(batch)>=32 or size+row_size>16*1024**2):
                    writer.write_table(pa.Table.from_pylist(batch,schema=schema))
                    batch.clear()
                    size=0
                batch.append({"scan":json.dumps(asdict(scan)),"mz":mz,"intensity":y})
                size+=row_size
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
                raise ValueError("Easylipid 缓存版本不兼容，请使用原始 mzML 生成新缓存")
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

    def peak_arrays(self,scan):
        row,col=self._lookup[scan.id]
        batch=self._batch(row)
        return tuple(column[col].values.to_numpy(zero_copy_only=False) for column in batch.columns)

    def peaks(self,scan):
        mz, intensity = self.peak_arrays(scan)
        return tuple(mz.tolist()), tuple(intensity.tolist())

    def __enter__(self):
        return self

    def close(self):
        self._batch.cache_clear()
        self._file.close()

    def __exit__(self,*args):
        self.close()
