"""Disk-backed spectral details and bounded previews for large local analyses."""
from __future__ import annotations

from contextlib import contextmanager
import json
from pathlib import Path
import secrets
from threading import Lock

import numpy as np

PREVIEW_POINTS = 150_000
PREVIEW_FILE_BYTES = 256 * 1024**2
COPY_BYTES = 1024**2


IDENTIFIED_FIELDS = (
    "sample_id","feature_id","lipid_name","adduct","mz","rt_apex","peak_area","concentration",
    "concentration_unit","LSI_Confidence_Level","FCG_Causal_Score","FCG_Margin","FCG_Null_ZScore",
    "Deconvolution_Status","predicted_rt_min","rt_residual_min","rt_filter_status","isf_status",
    "rt_selection_status","primary_tier","Primary_Peak_Score","Quant_Flag","deconvolution_mode",
    "deconvolution_reason","response_source","diagnostic_scan_id","rt_sync_source","rt_anchor_min",
    "rt_anchor_feature_id","adduct_coelution_score","adduct_group_status","undetected_sibling_adducts",
)


def encode(value):
    def arrays(obj):
        if isinstance(obj, (np.ndarray, np.generic)):
            return obj.tolist()
        raise TypeError(f"{type(obj).__name__} is not JSON serializable")

    return json.dumps(value,ensure_ascii=False,allow_nan=False,separators=(",",":"),default=arrays).encode("utf-8")


def copy_bytes(source, destination, length):
    while length:
        block=source.read(min(COPY_BYTES,length))
        if not block:
            raise OSError("分析结果文件读取不完整")
        destination.write(block)
        length-=len(block)


def _write_record(output, record, *, feature_spool=None):
    output.write(b"{")
    first=True
    for key, value in record.items():
        if not first:
            output.write(b",")
        first=False
        output.write(encode(key)+b":")
        if key in ("features","xics","catalog","spectrum_to_ms1"):
            output.write(b"[")
            for index, row in enumerate(value):
                if index:
                    output.write(b",")
                if key=="features" and feature_spool and row["id"] in feature_spool.offsets:
                    start, length=feature_spool.offsets[row["id"]]
                    row={k:v for k,v in row.items() if k!="ms2_count"}
                    output.write(encode(row)[:-1]+b",")
                    feature_spool.stream.seek(start+1)
                    copy_bytes(feature_spool.stream,output,length-2)
                    output.write(b"}")
                else:
                    output.write(encode(row))
            output.write(b"]")
        elif key in ("topology","ms1_to_ms2"):
            _write_record(output,value)
        else:
            output.write(encode(value))
    output.write(b"}")


def write_result(result, destination, *, feature_spool=None):
    """Encode the report a row at a time without building a second full JSON copy."""
    with Path(destination).open("wb") as output:
        _write_record(output,result,feature_spool=feature_spool)


class FeatureSpool:
    """Store complete MS2 arrays on disk while analysis processes later features."""

    def __init__(self, root):
        self.path=Path(root)/"spectra.jsons"
        self.stream=self.path.open("w+b")
        self.offsets={}

    def add(self, feature_id, records, tracks):
        start=self.stream.tell()
        self.stream.write(encode(dict(ms2_scans=records,tracks=tracks)))
        self.offsets[feature_id]=(start,self.stream.tell()-start)

    def close(self):
        self.stream.close()


def _envelope(rt, intensity, limit):
    if len(rt)<=limit:
        return rt, intensity
    values=np.asarray(intensity)
    edges=np.linspace(1,len(rt)-1,(limit-2)//2+1,dtype=int)
    indices=[0]
    for start,end in zip(edges[:-1],edges[1:]):
        section=values[start:end]
        indices.extend(sorted({start+int(np.argmin(section)),start+int(np.argmax(section))}))
    indices.append(len(rt)-1)
    return [rt[i] for i in indices], values[indices]


def make_preview(result, resource_id):
    limit=max(16,min(2000,PREVIEW_POINTS//max(1,len(result["xics"]))))
    xics=[]
    for row in result["xics"]:
        rt, intensity = _envelope(row["rt"],row["intensity"],limit)
        xics.append(dict(row,rt=rt,intensity=intensity,full_points=len(row["rt"])))
    return {key:value for key,value in result.items() if key not in ("catalog","topology","xics")} | dict(
        xics=xics, download_id=resource_id, catalog_in_download="catalog" in result)


class ResultDownloads:
    """Keep the current report and keep retired reports open only for active downloads."""

    def __init__(self):
        self._lock=Lock()
        self._current=None

    def publish(self, directory, offsets):
        with self._lock:
            if self._current:
                self._retire(self._current)
            resource=dict(id=secrets.token_urlsafe(18),directory=directory,offsets=offsets,active=0,retired=False)
            self._current=resource
            return resource["id"]

    @staticmethod
    def _retire(resource):
        resource["retired"]=True
        if not resource["active"]:
            resource["directory"].cleanup()

    @contextmanager
    def open(self, resource_id, feature_id=None):
        with self._lock:
            resource=self._current
            valid=resource is not None and resource["id"]==resource_id
            if valid and feature_id is not None:
                valid=feature_id in resource["offsets"]
            if valid:
                path=Path(resource["directory"].name)
                if feature_id is None:
                    stream=(path/"result.json").open("rb")
                    length=(path/"result.json").stat().st_size
                else:
                    start,length=resource["offsets"][feature_id]
                    stream=(path/"spectra.jsons").open("rb")
                    stream.seek(start)
                resource["active"]+=1
        if not valid:
            yield None
            return
        try:
            with stream:
                yield stream,length
        finally:
            with self._lock:
                resource["active"]-=1
                if resource["retired"] and not resource["active"]:
                    resource["directory"].cleanup()

    def close(self):
        with self._lock:
            if self._current:
                self._retire(self._current)
                self._current=None
