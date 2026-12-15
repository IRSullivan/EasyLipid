"""Synthetic, reproducible regression fixture for indexed, gzip and cached mzML."""
from __future__ import annotations

import base64
import gzip
import importlib.util
import json
import math
from pathlib import Path
import struct
import sys
import tempfile
import unittest
import zlib
from xml.sax.saxutils import escape,quoteattr

import pytest

import mzml_reader

from ead import generate_ead
from lipid_ms import calculate
from mzml_analysis import ScanTopology,analyze,_normalize_target
from mzml_reader import MzML,ParquetReader,centroid,write_cache
from mzml_signal import detect_features

TARGETS=[
    {"head":"PC","chains":["16:0","18:2(9Z,12Z)"],"ordered":True,"adducts":["H","Na"]},
    {"head":"LPC","chains":["16:0"],"adducts":["H"]},
    {"head":"PE","chains":["16:0","18:1"],"adducts":["H"]},
]


def cv(accession,name,value="",extra=""):
    return f'<cvParam cvRef="MS" accession="MS:{accession}" name={quoteattr(name)} value={quoteattr(str(value))} {extra}/>'


def array(values,acc,compressed=False,reference=False,precision=64,unit=""):
    payload=struct.pack("<"+("d" if precision==64 else "f")*len(values),*values)
    if compressed:
        payload=zlib.compress(payload)
    encoded=base64.b64encode(payload).decode()
    role='<referenceableParamGroupRef ref="mz"/>' if reference else cv(acc,"m/z array" if acc==1000514 else "intensity array",extra=unit)
    comp=cv(1000574,"zlib compression") if compressed else cv(1000576,"no compression")
    return f'<binaryDataArray encodedLength="{len(encoded)}">{role}{comp}'+cv(1000523 if precision==64 else 1000521,str(precision)+"-bit float")+f'<binary>{encoded}</binary></binaryDataArray>'


def spectrum(sid,index,rt,points,pre=None,inst="IC1",seconds=False,profile=False,sign=1,intensity_unit=""):
    points=sorted(points)
    level=2 if pre else 1
    header=cv(1000511,"ms level",level)+cv(1000130 if sign==1 else 1000129,"positive scan" if sign==1 else "negative scan")
    header+=cv(1000128 if profile else 1000127,"profile spectrum" if profile else "centroid spectrum")
    unit='unitCvRef="UO" unitAccession="UO:0000010" unitName="second"' if seconds else 'unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"'
    header+=f'<scanList count="1"><scan instrumentConfigurationRef="{inst}">'+cv(1000016,"scan start time",rt*60 if seconds else rt,unit)+"</scan></scanList>"
    header+=pre or ""
    return (f'<spectrum id={quoteattr(sid)} index="{index}" defaultArrayLength="{len(points)}">'+header+
            '<binaryDataArrayList count="2">'+array([p[0] for p in points],1000514,True,True)+
            array([p[1] for p in points],1000515,precision=32,unit=intensity_unit)+"</binaryDataArrayList></spectrum>\n")


def precursor(parent,center,mode,wide=False):
    method={"HCD":cv(1000422,"beam-type collision-induced dissociation")+
            cv(1000138,"normalized collision energy","20-30-40%",'unitName="percent"'),
            "CID":cv(1000133,"collision-induced dissociation")+cv(1000045,"collision energy","30",'unitName="electronvolt"'),
            "EAD":cv(1003294,"electron activated dissociation")+
            '<userParam name="electron kinetic energy" value="10" unitName="electronvolt"/>',
            "ETD":cv(1000598,"electron transfer dissociation")}[mode]
    window=(cv(1000827,"isolation window target m/z",center)+cv(1000828,"isolation window lower offset",4 if wide else .5)
            +cv(1000829,"isolation window upper offset",4 if wide else .5))
    chosen="" if wide else '<selectedIonList count="1"><selectedIon>'+cv(1000744,"selected ion m/z",center)+cv(1000041,"charge state",1)+'</selectedIon></selectedIonList>'
    return ('<precursorList count="1"><precursor'+(f' spectrumRef={quoteattr(parent)}' if parent else '')+
            '><isolationWindow>'+window+'</isolationWindow>'+chosen+'<activation>'+method+'</activation></precursor></precursorList>')


def fixture(path, indexed=True):
    prec=calculate("PC",["16:0","18:2"])["precursors"]
    h=float(prec["H"]["exact_mz"]);na=float(prec["Na"]["exact_mz"])
    lpc=float(calculate("LPC",["16:0"])["precursors"]["H"]["exact_mz"])
    pe=float(calculate("PE",["16:0","18:1"])["precursors"]["H"]["exact_mz"])
    theory=generate_ead("PC",["16:0","18:2(9Z,12Z)"],adduct="Na",ordered=True)
    # Include both edges of each double bond and supply geometries through a separate weak peak pair.
    ead=[]
    for f in theory["fragments"]:
        if f["layer"] in ("headgroup","regio"):
            ead.append((float(f["exact_mz"]),900.))
        elif f["layer"]=="ladder" and f.get("role")=="allylic_diagnostic_pair":
            ead.append((float(f["exact_mz"]),1.))
        elif f["name"]=="烯丙位失氢":
            ead.append((float(f["exact_mz"]),.6))
    scans=[]
    for k in range(45):
        rt=k*.022
        p=math.exp(-.5*((rt-.396)/.06)**2)
        q=math.exp(-.5*((rt-.726)/.024)**2)
        parent=f"scan={len(scans)+1}"
        points=[(h,18000*p),(h+1.00335484,8200*p),(h+2.00670968,1850*p),
                (h+.38,300*p),(na,8000*p),(na+1.00335484,4000*p),(lpc,600*p),(pe,2000*q)]
        if k==2:
            points.append((100,1))
        scans.append((parent,spectrum(parent,len(scans),rt,points,seconds=bool(k%2))))
        if 12<=k<=25:
            for mode,mass,peaks,inst in [
                ("HCD",h,[(184.07332135,10000*p),(239.23694197,4500*p),(263.23694197,3800*p),(226.0839,500*p)],"IC1"),
                ("EAD",na,[(m,1000*v*p) for m,v in ead],"IC1"),  # Orbitrap counts; preserve intensity ratios
                ("CID",h,[(184.07332135,500*p),(239.23694197,750*p),(318.2345,300*math.exp(-.5*((rt-.3)/.018)**2))],"IT"),
            ]:
                if mode == "EAD" and k == 18:
                    peaks.append((735.1234, 160.0))  # An apex-only spike above the absolute floor.
                sid=f"scan={len(scans)+1}"
                pre=precursor(None if mode=="EAD" else parent,mass,mode)
                scans.append((sid,spectrum(sid,len(scans),rt+.001,peaks,pre,inst)))
        if k==16:
            sid=f"scan={len(scans)+1}"
            relative_unit = 'unitCvRef="MS" unitAccession="MS:1000132" unitName="percent of base peak"'
            relative_peaks = [(184.0733,100), (474,.2), (475,.01), (476,.4)]
            scans.append((sid,spectrum(sid,len(scans),rt+.002,relative_peaks,precursor(parent,h,"ETD"),
                                       intensity_unit=relative_unit)))
    head=('<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0"><fileDescription>'
          '<fileContent>'+cv(1000579,"MS1 spectrum")+'</fileContent></fileDescription>'
          '<referenceableParamGroupList count="1"><referenceableParamGroup id="mz">'+cv(1000514,"m/z array")
          +'</referenceableParamGroup></referenceableParamGroupList><instrumentConfigurationList count="2">'
          '<instrumentConfiguration id="IC1"><componentList count="1"><analyzer order="1">'+cv(1000484,"orbitrap")
          +'</analyzer></componentList></instrumentConfiguration>'
          '<instrumentConfiguration id="IT"><componentList count="1"><analyzer order="1">'+cv(1000291,"linear ion trap")
          +f'</analyzer></componentList></instrumentConfiguration></instrumentConfigurationList><run id="run" defaultInstrumentConfigurationRef="IC1"><spectrumList count="{len(scans)}">')
    with Path(path).open("wb") as file:
        file.write(("<?xml version='1.0' encoding='UTF-8'?>\n"+("<indexedmzML>\n" if indexed else "")+head).encode())
        marks=[]
        for sid,raw in scans:
            marks.append((sid,file.tell()))
            file.write(raw.encode())
        file.write(b"</spectrumList></run></mzML>\n")
        if indexed:
            offset=file.tell()
            indexes=''.join(f'<offset idRef={quoteattr(sid)}>{pos}</offset>' for sid,pos in marks)
            file.write((f'<indexList count="1"><index name="spectrum">{indexes}</index></indexList>'
                        f'<indexListOffset>{offset}</indexListOffset></indexedmzML>').encode())


class MzmlTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.path=Path(self.temp.name)/"test.mzML"
        fixture(self.path)

    def test_catalog_and_gzip(self):
        with MzML(self.path) as run:
            self.assertEqual(run.index_source,"indexedmzML")
            self.assertEqual(run.metadata["suggested_ms1_ppm"],10)
            self.assertEqual(run.decoded_scans,0)
            self.assertAlmostEqual(run.scans[1].rt,.022)
            topo=ScanTopology(run.scans)
            fallback=next(v for v in topo.links.values() if v[1]["mode"]=="EAD")
            self.assertIsNotNone(fallback[2])
            self.assertIn("other",{v[1]["mode"] for v in topo.links.values()})
            self.assertEqual(run.decoded_scans,0)
            m,i=run.peaks(run.scans[1])
            self.assertEqual(len(m),len(i))
            self.assertTrue(all(b>=a for a,b in zip(m,m[1:])))
        gz=self.path.with_suffix(".mzML.gz")
        gz.write_bytes(gzip.compress(self.path.read_bytes()))
        with MzML(gz) as run:
            self.assertEqual(run.decoded_scans,0)
            self.assertEqual(run.peaks(run.scans[1]),(m,i))
        plain=self.path.parent/"plain.mzML"
        fixture(plain,indexed=False)
        with MzML(plain) as run:
            self.assertEqual(run.index_source,"XML offsets")

    def test_analysis(self):
        with MzML(self.path) as run:
            out=analyze(run,TARGETS,include_catalog=True,sample_id="synthetic",peak_picking_mode="ms1_all")
        pc=[f for f in out["features"] if f["target_name"].startswith("PC ")]
        self.assertEqual({f["adduct"] for f in pc},{"H","Na"})
        h=next(f for f in pc if f["adduct"]=="H")
        n=next(f for f in pc if f["adduct"]=="Na")
        self.assertAlmostEqual(h["rt_apex"],.396)
        self.assertEqual(h["adduct_cluster_id"],n["adduct_cluster_id"])
        self.assertGreater(h["area"],1000)
        self.assertEqual(set(h["tracks"]),{"HCD","CID","other"})
        self.assertEqual(h["isotope"]["M1"]["status"],"consistent")
        self.assertTrue(any(s["purity_flag"]=="Clean_MS2" for s in h["ms2_scans"]))
        self.assertTrue(any(x["status"]=="correlation_filtered" for x in h["tracks"]["CID"]["deconvolution"].values()))
        ead = n["tracks"]["EAD"]
        spike = next(p for p in ead["apex_single_scan"]["peaks"] if p["mz"] == 735.1234)
        self.assertTrue(spike["retained_in_consensus"])
        self.assertIsNone(spike["filter_reason"])
        self.assertIn(735.1234, dict(ead["deconvoluted_consensus"]))
        relative = h["tracks"]["other"]["apex_single_scan"]
        self.assertIn(474, dict(relative["spectrum"]))
        self.assertNotIn(475, dict(relative["spectrum"]))
        self.assertAlmostEqual(relative["abs_noise_floor"], .0385, places=7)
        self.assertEqual(next(s["intensity_unit"] for s in out["catalog"] if s["id"] == relative["scan_id"]),
                         "MS:1000132")
        self.assertGreater(h["tracks"]["CID"]["low_mass_cutoff"],184.0733)
        self.assertIn(226.0839,{round(m,4) for m,_ in h["tracks"]["HCD"]["deconvoluted_consensus"]})
        lpc=next(f for f in out["features"] if f["target_name"].startswith("LPC"))
        self.assertIsNone(lpc.get("isf_status"))
        self.assertFalse(lpc["quantifier"])
        self.assertEqual(n["target_name"],"PC 16:0/18:2")
        self.assertFalse({"lipid_name","evidence_level","interpretation_note"} & n.keys())
        self.assertFalse({"score","geometry","mirror"} & ead.keys())
        with MzML(self.path) as run:
            lpc_only=analyze(run,[TARGETS[1]],peak_picking_mode="ms1_all")
        self.assertIsNone(lpc_only["features"][0].get("isf_status"))

    def test_parquet_cache(self):
        if importlib.util.find_spec("pyarrow"):
            cache=self.path.with_suffix(".parquet")
            with MzML(self.path) as run:
                direct=analyze(run,TARGETS)
                write_cache(run,cache)
            with ParquetReader(cache,source=self.path) as run:
                saved=analyze(run,TARGETS)
            self.assertEqual(direct["features"],saved["features"])
            self.assertEqual(saved["metadata"]["index_source"],"Parquet")

    def test_dehydrated_reference_mass(self):
        from decimal import Decimal
        for head,chains in [("DG",["16:0","18:1"]),("Cer",["d18:1","16:0"])]:
            target=_normalize_target({"head":head,"chains":chains},1)
            values=target["ions"]
            self.assertEqual(Decimal(values["H"]["exact_mz"])-Decimal(values["H-H2O"]["exact_mz"]),Decimal("18.01056468"))

    def test_profile_and_separate_widths(self):
        m,i=centroid((99.9,100,100.1),(7,10,8))
        self.assertEqual(len(m),1)
        self.assertGreater(m[0],100)
        rt=[i*.015 for i in range(100)]
        signal=[500*math.exp(-((r-.26)/.028)**2)+1200*math.exp(-((r-.92)/.125)**2) for r in rt]
        discovered=detect_features(rt,signal)
        self.assertEqual(len(discovered),2)
        self.assertGreater(discovered[1]["rt_end"]-discovered[1]["rt_start"],2*(discovered[0]["rt_end"]-discovered[0]["rt_start"]))


if __name__=="__main__":
    if len(sys.argv)==3 and sys.argv[1]=="--fixture":
        path=Path(sys.argv[2]);fixture(path)
        path.with_name("targets.json").write_text(json.dumps(TARGETS,ensure_ascii=False,indent=2),encoding="utf-8")
    else:
        unittest.main()


def test_peak_arrays_require_complete_zlib_stream_and_declared_size():
    params = [{"accession": "MS:1000574"}, {"accession": "MS:1000523"}]
    payload = zlib.compress(struct.pack("<2d", 400., 404.))
    encode = lambda x: base64.b64encode(x).decode("ascii")
    assert mzml_reader._decode(encode(payload), params, 2) == (400., 404.)
    with pytest.raises(ValueError, match="声明长度"):
        mzml_reader._decode(encode(payload), params, 1)
    with pytest.raises(ValueError, match="不完整"):
        mzml_reader._decode(encode(payload[:-1]), params, 2)


def test_gzip_spool_reports_insufficient_disk_space(tmp_path, monkeypatch):
    from types import SimpleNamespace
    path = tmp_path / "run.mzML.gz"
    path.write_bytes(gzip.compress(b"<mzML/>"))
    monkeypatch.setattr(mzml_reader.shutil, "disk_usage", lambda _: SimpleNamespace(free=1))
    with pytest.raises(ValueError, match="临时磁盘空间不足"):
        MzML(path)


@pytest.mark.parametrize(("raw", "fed", "expected"),[
    (100,1024,100),
    (-(1<<31)+12,(1<<31)+4096,(1<<31)+12),
    (-14,(1<<32)+4096,(1<<32)-14),
    (12,(1<<32)+4096,(1<<32)+12),
    (-(1<<31)+12,(1<<32)+(1<<31)+4096,(1<<32)+(1<<31)+12),
    ((1<<32)+13,(1<<32)+4096,(1<<32)+13),
])
def test_mzml_byte_index_wrap(raw,fed,expected):
    assert mzml_reader._absolute_byte_index(raw,fed) == expected


def test_large_binary_text_is_bounded_before_array_decode(tmp_path,monkeypatch):
    path=tmp_path/"encoded-array.mzML"
    data=spectrum("survey",0,1.0,[(100.+i*.1,10.+i) for i in range(128)])
    path.write_text('<mzML><run><spectrumList>'+data+'</spectrumList></run></mzML>',encoding="utf-8")
    monkeypatch.setattr(mzml_reader,"MAX_PEAK_ARRAY_BYTES",8)
    with MzML(path) as reader, pytest.raises(ValueError,match="峰数组编码超过"):
        reader.peaks(reader.scans[0])
