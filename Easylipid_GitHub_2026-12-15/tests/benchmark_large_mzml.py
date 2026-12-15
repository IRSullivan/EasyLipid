"""Generate a reproducible large synthetic run, or measure extraction in a fresh process."""
from __future__ import annotations

import argparse
import base64
import ctypes
import hashlib
import json
import math
from pathlib import Path
import sys
import time

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

PRIMARY_MASS = 400.
SURVEY_STEP = .006
SECONDARY_MASS = 200.
TARGETS = [{"mz": PRIMARY_MASS + i * .25, "polarity": 1} for i in range(128)]


def _binary(accession, values):
    data = base64.b64encode(np.asarray(values, dtype="<f8").tobytes())
    return (f'<binaryDataArray encodedLength="{len(data)}"><cvParam accession="MS:{accession}"/>'
            '<cvParam accession="MS:1000523"/><cvParam accession="MS:1000576"/><binary>').encode() + data + b"</binary></binaryDataArray>"


def generate(path, surveys):
    """Five scans per survey with F64 arrays and one compatible HCD isolation window."""
    if surveys < 150:
        raise ValueError("At least 150 survey scans are required")
    mz = 100. + np.arange(4096) * .25
    ms1_mz = _binary("1000514", mz)
    ms1_templates = []
    for step in range(65):
        intensity = 50. + np.arange(mz.size) % 7
        intensity[1200] += step * 10000.
        ms1_templates.append(ms1_mz + _binary("1000515", intensity))
    ms2_mz = _binary("1000514", mz[:2000])
    ms2_templates = []
    for step in range(65):
        intensity = np.full(2000, 3.)
        intensity[400], intensity[480] = 100. + step*1000., 30. + step*30.
        ms2_templates.append(ms2_mz + _binary("1000515", intensity))
    tail = b"</binaryDataArrayList></spectrum>\n"
    with path.open("xb") as stream:
        stream.write(f'<mzML xmlns="http://psi.hupo.org/ms/mzml"><run><spectrumList count="{surveys*5}">\n'.encode())
        for scan in range(surveys):
            rt = scan * SURVEY_STEP
            peak = scan - surveys//2
            step = round(64 * math.exp(-.5 * (peak/13.)**2))
            for channel, center in enumerate((None, 400., 550., 700., 850.)):
                level = 1 if channel == 0 else 2
                size = 4096 if level == 1 else 2000
                sid = f"scan={scan*5+channel+1}"
                precursor = ("" if level == 1 else
                    f'<precursorList count="1"><precursor spectrumRef="scan={scan*5+1}"><isolationWindow>'
                    f'<cvParam accession="MS:1000827" value="{center}"/><cvParam accession="MS:1000828" value="0.4"/>'
                    '<cvParam accession="MS:1000829" value="0.4"/></isolationWindow>'
                    '<activation><cvParam accession="MS:1000422"/></activation></precursor></precursorList>')
                stream.write((f'<spectrum id="{sid}" defaultArrayLength="{size}"><cvParam accession="MS:1000511" value="{level}"/>'
                    f'<cvParam accession="MS:1000130"/><scanList><scan><cvParam accession="MS:1000016" '
                    f'unitAccession="UO:0000031" value="{rt+channel*.0006:.7f}"/></scan></scanList>'
                    f'{precursor}<binaryDataArrayList count="2">').encode())
                stream.write(ms1_templates[step] if level == 1 else ms2_templates[step])
                stream.write(tail)
        stream.write(b"</spectrumList></run></mzML>")


def peak_memory_bytes():
    if sys.platform != "win32":
        import resource
        kib = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return kib if sys.platform == "darwin" else kib * 1024
    from ctypes import wintypes

    class Counters(ctypes.Structure):
        _fields_ = [("size", wintypes.DWORD), ("faults", wintypes.DWORD)] + [
            (name, ctypes.c_size_t) for name in ("peak_working_set", "working_set", "peak_paged",
                                                "paged", "peak_nonpaged", "nonpaged", "pagefile", "peak_pagefile")]
    counters = Counters(size=ctypes.sizeof(Counters))
    process = ctypes.windll.kernel32.GetCurrentProcess
    process.restype = wintypes.HANDLE
    ok = ctypes.windll.psapi.GetProcessMemoryInfo
    ok.argtypes = [wintypes.HANDLE, ctypes.POINTER(Counters), wintypes.DWORD]
    if not ok(process(), ctypes.byref(counters), counters.size):
        raise ctypes.WinError()
    return counters.peak_working_set


def measure(path):
    from mzml_local import analyze_file

    start = time.perf_counter()
    out = analyze_file(path, TARGETS, ms1_ppm=10, ms2_ppm=20)
    elapsed = time.perf_counter() - start
    assert len(out["features"]) == 1 and len(out["xics"]) == len(TARGETS)
    feature, = out["features"]
    surveys = out["scan_counts"]["MS1"]
    assert abs(feature["rt_apex"] - surveys//2 * SURVEY_STEP) <= 2 * SURVEY_STEP
    assert feature["tracks"]["HCD"]["deconvoluted_consensus"][0][0] == SECONDARY_MASS
    regression = [feature, out["xics"][0]]
    digest = hashlib.sha256(json.dumps(regression, sort_keys=True).encode()).hexdigest()
    print(json.dumps(dict(file_bytes=path.stat().st_size, elapsed_seconds=round(elapsed, 3),
                          peak_memory_bytes=peak_memory_bytes(), scans=out["scan_counts"],
                          decoded_scans=out["decoded_scans"], features=len(out["features"]),
                          target_digest=digest, peak_area=feature["area"])))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    parser.add_argument("--generate", type=int, metavar="MS1_SCANS")
    args = parser.parse_args()
    if args.generate:
        generate(args.file, args.generate)
    else:
        measure(args.file)
