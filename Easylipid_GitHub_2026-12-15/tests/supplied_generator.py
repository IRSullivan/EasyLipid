import base64
import hashlib
import math
import zlib
import numpy as np


def encode_binary_array(arr: np.ndarray) -> str:
    raw_bytes = np.asarray(arr, dtype="<f8").tobytes()
    compressed = zlib.compress(raw_bytes)
    return base64.b64encode(compressed).decode("ascii")


def gaussian(rt: float, apex: float, sigma: float, height: float) -> float:
    return height * math.exp(-0.5 * ((rt - apex) / sigma) ** 2)


def build_spectrum_xml(
    index: int,
    scan_id: str,
    ms_level: int,
    rt_seconds: float,
    mzs: list[float],
    ints: list[float],
    precursor_mz: float | None = None,
    parent_scan_ref: str | None = None,
    activation_mode: str = "EAD",
    energy_val: float = 15.0,
) -> str:
    order = np.argsort(mzs)
    mz_arr = np.array(mzs, dtype="<f8")[order]
    int_arr = np.array(ints, dtype="<f8")[order]

    mz_b64 = encode_binary_array(mz_arr)
    int_b64 = encode_binary_array(int_arr)
    tic = float(np.sum(int_arr))
    bpi = float(np.max(int_arr)) if len(int_arr) > 0 else 0.0
    bpmz = float(mz_arr[np.argmax(int_arr)]) if len(int_arr) > 0 else 0.0

    precursor_block = ""
    if ms_level == 2 and precursor_mz is not None:
        if activation_mode == "EAD":
            act_cv = (
                '<cvParam cvRef="MS" accession="MS:1003294" '
                'name="electron activated dissociation" value=""/>'
                f'<cvParam cvRef="MS" accession="MS:1000045" '
                f'name="collision energy" value="{energy_val}" '
                f'unitCvRef="UO" unitAccession="UO:0000266" unitName="electronvolt"/>'
            )
        else:
            act_cv = (
                '<cvParam cvRef="MS" accession="MS:1000422" '
                'name="beam-type collision-induced dissociation" value=""/>'
                f'<cvParam cvRef="MS" accession="MS:1000045" '
                f'name="collision energy" value="{energy_val}" '
                f'unitCvRef="UO" unitAccession="UO:0000266" unitName="electronvolt"/>'
            )

        ref_attr = f' spectrumRef="{parent_scan_ref}"' if parent_scan_ref else ""
        precursor_block = f"""
        <precursorList count="1">
          <precursor{ref_attr}>
            <isolationWindow>
              <cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="{precursor_mz:.4f}" unitCvRef="MS" unitAccession="MS:1000040" unitName="m/z"/>
              <cvParam cvRef="MS" accession="MS:1000828" name="isolation window lower offset" value="0.5" unitCvRef="MS" unitAccession="MS:1000040" unitName="m/z"/>
              <cvParam cvRef="MS" accession="MS:1000829" name="isolation window upper offset" value="0.5" unitCvRef="MS" unitAccession="MS:1000040" unitName="m/z"/>
            </isolationWindow>
            <selectedIonList count="1">
              <selectedIon>
                <cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{precursor_mz:.4f}" unitCvRef="MS" unitAccession="MS:1000040" unitName="m/z"/>
                <cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="1"/>
              </selectedIon>
            </selectedIonList>
            <activation>
              {act_cv}
            </activation>
          </precursor>
        </precursorList>"""

    return f"""      <spectrum index="{index}" id="{scan_id}" defaultArrayLength="{len(mz_arr)}">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="{ms_level}"/>
        <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>
        <cvParam cvRef="MS" accession="MS:1000130" name="positive scan" value=""/>
        <cvParam cvRef="MS" accession="MS:1000285" name="total ion current" value="{tic:.2f}"/>
        <cvParam cvRef="MS" accession="MS:1000504" name="base peak m/z" value="{bpmz:.4f}" unitCvRef="MS" unitAccession="MS:1000040" unitName="m/z"/>
        <cvParam cvRef="MS" accession="MS:1000505" name="base peak intensity" value="{bpi:.2f}"/>
        <scanList count="1">
          <cvParam cvRef="MS" accession="MS:1000795" name="no combination" value=""/>
          <scan>
            <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{rt_seconds:.2f}" unitCvRef="UO" unitAccession="UO:0000010" unitName="second"/>
          </scan>
        </scanList>{precursor_block}
        <binaryDataArrayList count="2">
          <binaryDataArray encodedLength="{len(mz_b64)}">
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" value=""/>
            <cvParam cvRef="MS" accession="MS:1000574" name="zlib compression" value=""/>
            <cvParam cvRef="MS" accession="MS:1000514" name="m/z array" value="" unitCvRef="MS" unitAccession="MS:1000040" unitName="m/z"/>
            <binary>{mz_b64}</binary>
          </binaryDataArray>
          <binaryDataArray encodedLength="{len(int_b64)}">
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" value=""/>
            <cvParam cvRef="MS" accession="MS:1000574" name="zlib compression" value=""/>
            <cvParam cvRef="MS" accession="MS:1000515" name="intensity array" value=""/>
            <binary>{int_b64}</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>\n"""


def generate_benchmark_mzml(output_path: str = "tests/benchmark_ead_hcd.mzML"):
    spectra_xml_list = []
    scan_idx = 0
    last_ms1_id = ""

    for rt_s in np.arange(480.0, 720.1, 1.5):
        mzs = [300.1234, 520.3401]
        ints = [1500.0, 2200.0]

        # 1. 色谱峰 1 (510s = 8.50 min): PC 16:0/18:2(9Z,12Z) + 碳同位素簇 + ISF 伪影 LPC 16:0
        h_pc1 = gaussian(rt_s, apex=510.0, sigma=4.5, height=1_000_000.0)
        if h_pc1 > 500:
            mzs.extend([758.5694, 759.5728, 760.5761])
            ints.extend([h_pc1, h_pc1 * 0.47, h_pc1 * 0.12])
            mzs.append(496.3398)
            ints.append(h_pc1 * 0.045)

        # 2. 色谱峰 2 (546s = 9.10 min): 区域异构体 PC 18:2(9Z,12Z)/16:0
        h_pc2 = gaussian(rt_s, apex=546.0, sigma=4.5, height=650_000.0)
        if h_pc2 > 500:
            mzs.extend([758.5694, 759.5728, 760.5761])
            ints.extend([h_pc2, h_pc2 * 0.47, h_pc2 * 0.12])

        # 3. 色谱峰 3 (612s = 10.20 min): SM d18:1/16:0
        h_sm = gaussian(rt_s, apex=612.0, sigma=5.0, height=800_000.0)
        if h_sm > 500:
            mzs.extend([703.5749, 704.5783, 705.5816])
            ints.extend([h_sm, h_sm * 0.44, h_sm * 0.11])

        # 4. 色谱峰 4 (690s = 11.50 min): PC O-16:0/18:1(9Z) (HCD 模式)
        h_ether = gaussian(rt_s, apex=690.0, sigma=4.5, height=500_000.0)
        if h_ether > 500:
            mzs.extend([746.6058, 747.6092, 748.6125])
            ints.extend([h_ether, h_ether * 0.47, h_ether * 0.12])

        ms1_id = f"scan={scan_idx + 1}"
        last_ms1_id = ms1_id
        spectra_xml_list.append(
            (ms1_id, build_spectrum_xml(scan_idx, ms1_id, 1, rt_s, mzs, ints))
        )
        scan_idx += 1

        if abs(rt_s - 510.0) <= 2.0:
            ms2_id = f"scan={scan_idx + 1}"
            ead_pc1_mzs = [
                184.0733, 224.1046, 226.0839,
                489.3214,
                607.4208, 621.4364,
                647.4521, 661.4677,
                686.4756, 687.4834, 688.4912,
                701.4990, 715.5147, 729.5303, 743.5460,
                758.5694
            ]
            ead_pc1_ints = [
                100000.0, 8500.0, 9200.0,
                3800.0,
                180.0, 360.0,
                350.0, 390.0,
                120.0, 400.0, 210.0,
                220.0, 200.0, 190.0, 250.0,
                45000.0
            ]
            spectra_xml_list.append(
                (ms2_id, build_spectrum_xml(scan_idx, ms2_id, 2, rt_s + 0.2, ead_pc1_mzs, ead_pc1_ints, 758.5694, last_ms1_id, "EAD", 15.0))
            )
            scan_idx += 1

        if abs(rt_s - 546.0) <= 2.0:
            ms2_id = f"scan={scan_idx + 1}"
            ead_pc2_mzs = [
                184.0733, 224.1046, 226.0839,
                465.3214,
                621.4364, 647.4521, 661.4677, 687.4834, 701.4990, 715.5147, 729.5303, 743.5460,
                758.5694
            ]
            ead_pc2_ints = [
                100000.0, 8000.0, 8800.0,
                4200.0,
                310.0, 300.0, 330.0, 350.0, 200.0, 180.0, 170.0, 220.0,
                40000.0
            ]
            spectra_xml_list.append(
                (ms2_id, build_spectrum_xml(scan_idx, ms2_id, 2, rt_s + 0.2, ead_pc2_mzs, ead_pc2_ints, 758.5694, last_ms1_id, "EAD", 15.0))
            )
            scan_idx += 1

        if abs(rt_s - 612.0) <= 2.0:
            ms2_id = f"scan={scan_idx + 1}"
            ead_sm_mzs = [184.0733, 225.0999, 264.2686, 464.3374, 703.5749]
            ead_sm_ints = [100000.0, 6500.0, 12000.0, 5000.0, 35000.0]
            spectra_xml_list.append(
                (ms2_id, build_spectrum_xml(scan_idx, ms2_id, 2, rt_s + 0.2, ead_sm_mzs, ead_sm_ints, 703.5749, last_ms1_id, "EAD", 15.0))
            )
            scan_idx += 1

        if abs(rt_s - 690.0) <= 2.0:
            ms2_id = f"scan={scan_idx + 1}"
            hcd_ether_mzs = [184.0733, 563.5398, 746.6058]
            hcd_ether_ints = [100000.0, 2100.0, 15000.0]
            spectra_xml_list.append(
                (ms2_id, build_spectrum_xml(scan_idx, ms2_id, 2, rt_s + 0.2, hcd_ether_mzs, hcd_ether_ints, 746.6058, last_ms1_id, "HCD", 30.0))
            )
            scan_idx += 1

    header = """<?xml version="1.0" encoding="utf-8"?>
<indexedmzML xmlns="[http://psi.hupo.org/ms/mzml](http://psi.hupo.org/ms/mzml)" xmlns:xsi="[http://www.w3.org/2001/XMLSchema-instance](http://www.w3.org/2001/XMLSchema-instance)" xsi:schemaLocation="[http://psi.hupo.org/ms/mzml](http://psi.hupo.org/ms/mzml) [http://psidev.info/files/ms/mzML/xsd/mzML1.1.2_idx.xsd](http://psidev.info/files/ms/mzML/xsd/mzML1.1.2_idx.xsd)">
  <mzML xmlns="[http://psi.hupo.org/ms/mzml](http://psi.hupo.org/ms/mzml)" version="1.1.0" id="benchmark_ead_hcd">
    <cvList count="2">
      <cv id="MS" fullName="Proteomics Standards Initiative Mass Spectrometry Ontology" version="4.1.0" URI="[https://raw.githubusercontent.com/HUPO-PSI/psi-ms-CV/master/psi-ms.obo](https://raw.githubusercontent.com/HUPO-PSI/psi-ms-CV/master/psi-ms.obo)"/>
      <cv id="UO" fullName="Unit Ontology" version="09:04:2014" URI="[http://obo.cvs.sourceforge.net/viewvc/obo/obo/ontology/OBO_REL/unit.obo](http://obo.cvs.sourceforge.net/viewvc/obo/obo/ontology/OBO_REL/unit.obo)"/>
    </cvList>
    <fileDescription>
      <fileContent>
        <cvParam cvRef="MS" accession="MS:1000579" name="MS1 spectrum" value=""/>
        <cvParam cvRef="MS" accession="MS:1000580" name="MSn spectrum" value=""/>
      </fileContent>
    </fileDescription>
    <instrumentConfigurationList count="1">
      <instrumentConfiguration id="IC1">
        <cvParam cvRef="MS" accession="MS:1003123" name="ZenoTOF 7600" value=""/>
      </instrumentConfiguration>
    </instrumentConfigurationList>
    <dataProcessingList count="1">
      <dataProcessing id="DP1">
        <processingMethod order="1" softwareRef="AppBenchmark">
          <cvParam cvRef="MS" accession="MS:1000544" name="Conversion to mzML" value=""/>
        </processingMethod>
      </dataProcessing>
    </dataProcessingList>
    <run id="run1" defaultInstrumentConfigurationRef="IC1">
      <spectrumList count="{count}" defaultDataProcessingRef="DP1">
""".format(count=len(spectra_xml_list))

    body_parts = [header]
    current_offset = len(header.encode("utf-8"))
    offsets = []

    for scan_id, spec_xml in spectra_xml_list:
        leading_spaces = len(spec_xml) - len(spec_xml.lstrip(" "))
        offsets.append((scan_id, current_offset + leading_spaces))
        body_parts.append(spec_xml)
        current_offset += len(spec_xml.encode("utf-8"))

    footer_before_index = """      </spectrumList>
    </run>
  </mzML>
"""
    body_parts.append(footer_before_index)
    index_list_offset = current_offset + len(footer_before_index.encode("utf-8"))

    index_items = "\n".join(
        f'      <offset idRef="{sid}">{off}</offset>' for sid, off in offsets
    )
    index_block = f"""  <indexList count="1">
    <index name="spectrum">
{index_items}
    </index>
  </indexList>
  <indexListOffset>{index_list_offset}</indexListOffset>
  <fileChecksum>"""

    full_prefix = "".join(body_parts) + index_block
    sha1_hex = hashlib.sha1(full_prefix.encode("utf-8")).hexdigest()
    final_xml = f"{full_prefix}{sha1_hex}</fileChecksum>\n</indexedmzML>\n"

    with open(output_path, "wb") as f:
        f.write(final_xml.encode("utf-8"))
    print(f"Generated: {output_path} ({len(spectra_xml_list)} scans)")


if __name__ == "__main__":
    generate_benchmark_mzml()
