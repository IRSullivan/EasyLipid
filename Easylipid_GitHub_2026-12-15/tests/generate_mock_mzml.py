"""Run the supplied generator unchanged and write a separate extended PSI fixture."""
from __future__ import annotations
import argparse
import hashlib
import math
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from supplied_generator import build_spectrum_xml, generate_benchmark_mzml

HERE = Path(__file__).resolve().parent


def _normalize_xml(raw):
    raw=re.sub(r"\[(https?://[^\]]+)\]\(https?://[^)]+\)",r"\1",raw)
    # The supplied XML declares a processing software reference but omits the software list.
    raw=raw.replace("    <instrumentConfigurationList",'''    <softwareList count="1">
      <software id="AppBenchmark" version="1"><cvParam cvRef="MS" accession="MS:1000799" name="custom unreleased software tool" value=""/></software>
    </softwareList>
    <instrumentConfigurationList''')
    raw=raw.replace('accession="MS:1003123" name="ZenoTOF 7600"', 'accession="MS:1000031" name="instrument model"').replace(
        '<cvParam cvRef="MS" accession="MS:1000031" name="instrument model" value=""/>',
        '<userParam name="ZenoTOF 7600" value=""/>')
    return raw


def _write_indexed(header, entries, suffix, output):
    header=re.sub(r'<spectrumList count="\d+"',f'<spectrumList count="{len(entries)}"',header)
    chunks=[header]
    offset=len(header.encode())
    indexes=[]
    for i,(sid,xml) in enumerate(entries,1):
        xml=re.sub(r'<spectrum index="\d+"',f'<spectrum index="{i-1}"',xml, count=1)
        indexes.append(f'      <offset idRef="{sid}">{offset+len(xml[:xml.index("<spectrum")].encode())}</offset>\n')
        chunks.append(xml)
        offset+=len(xml.encode())
    chunks.append(suffix.rstrip()+"\n")
    offset+=len(chunks[-1].encode())
    chunks.extend(['<indexList count="1"><index name="spectrum">\n',*indexes,
                   f'</index></indexList><indexListOffset>{offset}</indexListOffset><fileChecksum>'])
    prefix="".join(chunks).encode()
    output.write_bytes(prefix+hashlib.sha1(prefix).hexdigest().encode()+b"</fileChecksum></indexedmzML>\n")


def build(output,extended=None):
    with TemporaryDirectory() as tmp:
        supplied=Path(tmp)/"supplied.mzML"
        generate_benchmark_mzml(str(supplied))
        raw=_normalize_xml(supplied.read_text(encoding="utf-8"))
    header,remainder=raw.split("      <spectrum index=",1)
    all_spectra,suffix=("      <spectrum index="+remainder).split("    </spectrumList>",1)
    spans=list(re.finditer(r"<spectrum index=.*?</spectrum>\n?",all_spectra,re.S))
    original=[]
    for span in spans:
        xml=span[0]
        sid=re.search(r' id="([^"]+)"',xml)[1]
        original.append((sid,xml))
    tail="    </spectrumList>"+suffix.split("<indexList",1)[0]
    _write_indexed(header,original,tail,output)
    if extended is None:
        return

    complete=[]
    for sid,xml in original:
        time=float(re.search(r'name="scan start time" value="([^"]+)"',xml)[1])
        if 'name="ms level" value="1"' in xml and 641<=time<=667:
            # Replace the blank acquisition segment with one alternating-polarity sequence.
            continue
        # Augment the source in a separate fixture. Known numbers remain literals.
        if 'name="electron activated dissociation"' in xml and (abs(time-510)<=2 or abs(time-546)<=2):
            first=abs(time-510)<=2
            parent=re.search(r'spectrumRef="([^"]+)"',xml)[1]
            masses=[184.0733,224.1046,226.0839,489.3214 if first else 465.3214,
                    607.4208,621.4364,646.4442,647.4521,661.4677,686.4756,687.4834,688.4912,
                    701.4990,715.5147,729.5303,743.5460,758.5694]
            counts=[100000.,8500.,9200.,200.,180.,360.,100.,350.,390.,120.,400.,210.,220.,200.,190.,250.,45000.]
            xml=build_spectrum_xml(0,sid,2,time,masses,counts,758.5694,parent,"EAD",15.)
        complete.append((time,sid,xml))
    for tick in range(461):
        time=480+tick*0.6
        if not 641<=time<=667:
            continue
        shape=math.exp(-0.5*((time-654)/3.5)**2)
        for polarity,prec in [(1,758.5694),(-1,802.5604)]:
            sign="p" if polarity>0 else "n"
            sid=f"controllerType=0 controllerNumber=2 scan={tick*4+(1 if polarity>0 else 3)}"
            base=build_spectrum_xml(0,sid,1,time,[prec,prec+1.00335484,prec+2.00670967],[500000*shape,220000*shape,60000*shape])
            if polarity==-1:
                base=base.replace('MS:1000130" name="positive scan','MS:1000129" name="negative scan')
            complete.append((time,sid,base))
            if abs(time-654)<1.9:
                ms2=sid.replace(f"scan={tick*4+(1 if polarity>0 else 3)}",f"scan={tick*4+(2 if polarity>0 else 4)}")
                mzs=[184.0733,224.1046,226.0839,489.3214] if polarity>0 else [742.5392,168.0431,255.2330,279.2330]
                spec=build_spectrum_xml(0,ms2,2,time+.08,mzs,[100000,3000,2500,2000],prec,sid,"HCD",30.)
                if polarity==-1:
                    spec=spec.replace('MS:1000130" name="positive scan','MS:1000129" name="negative scan')
                complete.append((time+.08,ms2,spec))
    _write_indexed(header,[(sid,xml) for _,sid,xml in sorted(complete)],tail,extended)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=HERE/"benchmark_ead_hcd.mzML")
    parser.add_argument("--extended",type=Path,default=HERE/"benchmark_audit_extended.mzML")
    args=parser.parse_args()
    build(args.output,args.extended)
