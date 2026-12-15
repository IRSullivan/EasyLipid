"""RPLC calibration with independently constructed MS1 masses and peak shapes."""
import csv
from functools import partial
from itertools import combinations_with_replacement
import io
import json
import math
from pathlib import Path
import sys

import numpy as np
import pytest

from lipid_isotopes import isotope_envelope
from mzml_local import analyze_file, write_features
from quant_audit import quant_audit_csv
from rplc_quant import ResponseCurve, _correct_isotopes, prepare_quantification
from test_mzml import cv, spectrum

analyze_ms1 = partial(analyze_file, peak_picking_mode="ms1_all")


TARGETS = [{"head": "PC", "chains": [f"{c}:0", f"{c}:0"], "adducts": ["H", "Na"]} for c in (6, 8, 17, 22)]
ADDUCT_MASS = {"H": 1.00727645, "Na": 22.98922070}
D_SHIFT = 2.01410177812 - 1.00782503


def _pc(c, db, d=0):
    carbon = c + 8
    hydrogen = 2*c + 16 - 2*db
    neutral = (12*carbon + 1.00782503*hydrogen + 14.003074 + 15.99491462*8 + 30.973762)
    return neutral + d*D_SHIFT, carbon, hydrogen-d


def _m0(c, db, d, adduct):
    _, carbons, hydrogens = _pc(c, db, d)
    return .9893**carbons * .999885**(hydrogens + (adduct == "H")) * .99636 * .99757**8


def _response(rt):
    x = min(max(rt - 2.05, 0), 5.95)
    return 120000 * math.exp(-.044*x - .0045*x*x)


def _profile(t, loc, sigma, tau=0):
    x = t - loc
    if tau:
        return .5/tau * math.exp((sigma/tau)**2/2 - x/tau) * math.erfc((sigma/tau - x/sigma)/math.sqrt(2))
    return math.exp(-.5*(x/sigma)**2) / (sigma * math.sqrt(2*math.pi))


def fixture(path, outlier=False):
    standards = []
    signals = []
    times = [i * .01 for i in range(1051)]
    anchor_chains = [(13, 2.05), (16, 4.00), (19, 6.00), (22, 8.00)]
    if outlier:
        anchor_chains.insert(2, (18, 5.00))
    for c, rt in anchor_chains:
        standards.append(dict(is_name=f"PC {c}:0/{c}:0-d7", lipid_class="PC",
                              concentration=2500, unit="nM", adducts=["H", "Na"]))
        signals.append((c, 7, rt, .040, .025, 2.5 * (5 if outlier and c == 18 else 1)))
    signals += [(6, 0, .90, .035, 0, 10), (8, 0, 1.60, .026, 0, 10),
                (17, 0, 4.55, .044, .030, 10), (22, 0, 7.48, .055, .20, 10)]
    sources = []
    for c, label, rt, sigma, tau, concentration in signals:
        shape = [_profile(t, rt, sigma, tau) for t in times]
        mode = times[int(np.argmax(shape))]
        neutral, _, _ = _pc(2*c, 0, label)
        for adduct, sensitivity in (("H", 1.), ("Na", .4)):
            area = concentration * _response(mode) * sensitivity * _m0(2*c, 0, label, adduct)
            sources.append((neutral + ADDUCT_MASS[adduct], [p * area for p in shape]))
    _write_run(path, times, sources)
    return standards


def _write_run(path, times, sources):
    header = ('<?xml version="1.0" encoding="UTF-8"?>\n<mzML xmlns="http://psi.hupo.org/ms/mzml">'
              '<referenceableParamGroupList count="1"><referenceableParamGroup id="mz">'
              + cv(1000514, "m/z array") + '</referenceableParamGroup></referenceableParamGroupList>'
              '<run id="rplc"><spectrumList count="' + str(len(times)) + '">\n')
    with Path(path).open("w", encoding="utf-8") as file:
        file.write(header)
        for i, t in enumerate(times):
            points = [(m, 12 + signal[i]) for m, signal in sources]
            file.write(spectrum(f"scan={i+1}",i,t,points,seconds=bool(i%2)))
        file.write("</spectrumList></run></mzML>")


@pytest.fixture(scope="module")
def calibration_files(tmp_path_factory):
    root = tmp_path_factory.mktemp("rplc")
    files = []
    for suffix, outlier in [("normal", False), ("interference", True)]:
        path = root / f"{suffix}.mzML"
        files.append((path, fixture(path, outlier=outlier)))
    return files


def _feature(result, carbon):
    return next(f for f in result["features"] if f["target_name"] == f"PC {carbon}:0_{carbon}:0" and f["quantifier"])


def test_equal_molar_short_and_tailed_long_chain_mzml(calibration_files, tmp_path):
    path, standards = calibration_files[0]
    result = analyze_ms1(path, TARGETS, ms1_ppm=6, quantification={"standards": standards})
    short, late = _feature(result, 8), _feature(result, 22)
    assert short["area"] / late["area"] == pytest.approx(2, rel=.15)
    for feature in [short, late, _feature(result, 17)]:
        assert feature["Calculated_Concentration"] == pytest.approx(10., abs=.5)
        assert feature["Concentration_Unit"] == "µM"
        assert feature["Quant_Model_Used"] == "Multi-IS Ridge Curve"
    assert late["quant_integration"]["method"] == "EMG Raw Trapezoid"
    assert late["quant_integration"]["rt_end"] > late["rt_end"]
    assert late["Isotopic_Correction_Factor"] == pytest.approx(1/_m0(44, 0, 0, "H"))
    early = _feature(result, 6)
    assert early["Quant_Flag"] == "Extrapolated_Clamped"
    assert early["Effective_IS_Response"] == short["Effective_IS_Response"]
    assert early["Calculated_Concentration"] == pytest.approx(10., abs=.5)
    assert len(result["quantification"]["calibrations"][0]["anchors"]) == 4
    assert len({x["target_id"] for x in result["xics"] if x["target_id"].startswith("IS")}) == 4
    audit = quant_audit_csv(result)
    assert audit.startswith("\ufeff")
    audit_rows = list(csv.DictReader(io.StringIO(audit.removeprefix("\ufeff"))))
    late_row = next(row for row in audit_rows if row["Record_Type"] == "Analyte" and row["Feature_ID"] == late["id"])
    cal = next(row for row in audit_rows if row["Record_Type"] == "Calibration" and row["Calibration_ID"] == late_row["Calibration_ID"])
    assert cal["Anchor_Count"] == cal["Unique_RT_Count"] == "4"
    assert cal["DB_Min"] == cal["DB_Max"] == "0"
    assert cal["Calibration_QC"] == "No_DB_Variation"
    anchors = [row for row in audit_rows if row["Record_Type"] == "Calibration_Anchor" and row["Calibration_ID"] == cal["Calibration_ID"]]
    assert len(anchors) == 4 and all(math.isfinite(float(a["LOO_Relative_Error"])) for a in anchors)
    assert float(late_row["Raw_XIC_Area"]) != float(late_row["Integrated_M0_Area"])
    assert float(late_row["Quant_Area_Total"]) / float(late_row["Effective_IS_Response"]) == late["Calculated_Concentration"]
    assert late_row["Right_Boundary_Limited"] in ("true", "false")
    path = tmp_path / "quant.csv"
    write_features(result, path, raw=True)
    rows = list(csv.DictReader(path.open(encoding="utf-8-sig")))
    exported = next(row for row in rows if row["id"] == late["id"])
    assert float(exported["Calculated_Concentration"]) == late["Calculated_Concentration"]
    assert exported["Quant_Model_Used"] == late["Quant_Model_Used"]


def test_single_internal_standard_fallback_and_matched_adduct_sum(calibration_files):
    path, standards = calibration_files[0]
    single = analyze_ms1(path, TARGETS[1:2], ms1_ppm=6, quantification={"standards": standards[:1]})
    short = _feature(single, 8)
    assert short["Quant_Model_Used"] == "Single-IS Fallback"
    assert short["Calculated_Concentration"] == pytest.approx(10., abs=.5)
    summed = analyze_ms1(path, TARGETS[1:2], ms1_ppm=6,
                          quantification={"standards": standards[:1], "sum_adducts": True, "type_i": False})
    merged = _feature(summed, 8)
    assert merged["quant_adducts"] == ["H", "Na"]
    assert merged["Isotopic_Correction_Factor"] == 1
    assert merged["quant_area_total"] == pytest.approx(short["quant_area_total"] * 1.4 * _m0(16,0,0,"H"), rel=.002)
    assert summed["quantification"]["calibrations"][0]["adducts"] == ("H", "Na")


def test_leave_one_out_excludes_fivefold_interference_mzml(calibration_files):
    path, standards = calibration_files[1]
    result = analyze_ms1(path, TARGETS, ms1_ppm=6, quantification={"standards": standards})
    warnings = result["quantification"]["qc_warnings"]
    assert [(x["flag"], x["is_name"]) for x in warnings] == [("IS_QC_Warning", "PC 18:0/18:0-d7")]
    assert "IS_Outlier_Excluded" in _feature(result, 22)["Quant_Flag"]
    assert _feature(result, 17)["Calculated_Concentration"] == pytest.approx(10., abs=.5)
    assert _feature(result, 22)["Calculated_Concentration"] == pytest.approx(10., abs=.5)


def test_calibration_fallback_piecewise_and_endpoint_db():
    rows = [dict(rt=rt, double_bonds=db, response=response) for rt,db,response in [(2,1,100),(4,3,80),(8,2,50)]]
    assert ResponseCurve(rows[:2]).name == "Piecewise Linear IS"
    assert ResponseCurve(rows).predict(3, 0) == (90, False)
    assert ResponseCurve(rows).predict(15, 30) == (50, True)
    rows.append(dict(rt=10,double_bonds=4,response=40))
    curve = ResponseCurve(rows)
    assert curve.predict(50, 0)[0] == pytest.approx(curve.predict(10, 0)[0])
    assert curve.predict(10.00001, 8)[0] == pytest.approx(curve.predict(10., 8)[0])


def test_standard_csv_json_and_deuterium():
    text = "is_name,lipid_class,concentration,unit,adducts\nPC 15:0/18:1-d7,PC,1000,nM,H"
    standards, _ = prepare_quantification({"standards_text": "\ufeff"+text})
    row = standards[0]
    assert row["formula"] == "C41H73D7NO8P"
    assert row["double_bonds"] == 1 and row["concentration"] == 1
    neutral, _, _ = _pc(33, 1, 7)
    assert float(row["ions"]["H"]["exact_mz"]) == pytest.approx(neutral+ADDUCT_MASS["H"], abs=1e-7)
    formula_only, _ = prepare_quantification({"standards_text": json.dumps({"standards": [{
        "is_name":"PC d7 stock", "lipid_class":"PC", "formula":row["formula"], "concentration":1, "unit":"µM"
    }]})})
    assert formula_only[0]["double_bonds"] == 1
    assert formula_only[0]["ions"]["H"]["exact_mz"] == row["ions"]["H"]["exact_mz"]
    for d in (5, 7, 9):
        entry, _ = prepare_quantification({"standards": [dict(is_name=f"PC 15:0/18:1-d{d}",
                    lipid_class="PC", concentration=1, unit="uM", adducts=["H"])]})
        neutral, _, _ = _pc(33, 1, d)
        assert float(entry[0]["ions"]["H"]["exact_mz"]) == pytest.approx(neutral+ADDUCT_MASS["H"], abs=1e-7)
    with pytest.raises(ValueError, match="摩尔单位"):
        prepare_quantification({"standards_text":text.replace("nM","unknown")})


def test_type_ii_recursive_and_resolved_mass_window():
    tx = np.array([3.99,4.,4.01,4.02,4.03])
    shape = np.array([0., 30., 100., 30., 0.])
    # At 12 ppm the 13C pair and a few smaller fine-structure components enter the XIC.
    # Generate their independent relative intensities from published atom abundance ratios.
    def leak(nh):
        c, d, o = .0107/.9893, .000115/.999885, .00038/.99757
        return (math.comb(42,2)*c*c + 42*nh*c*d + math.comb(nh,2)*d*d
                + 42*8*c*o + nh*8*d*o + math.comb(8,2)*o*o)

    def sequence():
        features = []
        for db, raw in ((3, 1), (2, .5 + leak(79)), (1, .25 + .5*leak(81))):
            neutral, _, h = _pc(34, db)
            feature = dict(id=f"F{db}", target_id=str(db), formula=f"C42H{h+1}NO8P", flags=[],
                           mz=neutral+ADDUCT_MASS["H"], polarity=1, adduct="H", rt_apex=4.01)
            feature["_quant_signal"] = dict(trace=(tx, raw*shape), area_m0=raw*1.6)
            features.append(feature)
        return features

    targets = {str(db): {"head":"PC", "double_bonds":db} for db in (1,2,3)}
    low = sequence()
    _correct_isotopes(low, targets, 12, {"type_i":True, "type_ii":True})
    for f, expected in zip(low, (1.6,.8,.4)):
        assert f["quant_integration"]["corrected_m0_area"] == pytest.approx(expected, abs=.001)
    assert [f["quant_integration"]["type_ii_donors"][0]["feature_id"] for f in low[1:]] == ["F3", "F2"]
    high = sequence()
    _correct_isotopes(high, targets, .5, {"type_i":True, "type_ii":True})
    assert all(f["quant_integration"]["type_ii_removed"] == pytest.approx(0., abs=1e-10) for f in high)
    disabled = sequence()
    _correct_isotopes(disabled, targets, 12, {"type_i":False, "type_ii":False})
    assert all(f["quant_integration"]["correction_factor"] == 1 for f in disabled)
    assert all(f["quant_integration"]["type_ii_removed"] == pytest.approx(0., abs=1e-10) for f in disabled)
    assert isotope_envelope("C42H79NO8P")[0] == pytest.approx(.9893**42*.999885**79*.99636*.99757**8)


def test_type_ii_correction_on_coeluting_mzml(tmp_path):
    path = tmp_path / "type-ii.mzML"
    times = [3.5 + .005*i for i in range(201)]
    shape = [_profile(t, 4., .034) for t in times]
    adduct = ADDUCT_MASS["H"]
    nominal = _response(4.0)
    unsaturated, _, _ = _pc(34, 3)
    saturated, _, _ = _pc(34, 2)
    standard, _, _ = _pc(26, 0, 7)
    samples = [(unsaturated, 20*nominal*_m0(34,3,0,"H")),
               (saturated, 10*nominal*_m0(34,2,0,"H")),
               (standard, 2.5*nominal*_m0(26,0,7,"H"))]
    # Construct the complete M+2 fine structure independently of the app's envelope.
    first_order = [(42, 1.00335484, .0107/.9893), (79, 1.00627675, .000115/.999885),
                   (1, .99703489, .00364/.99636), (8, 1.004217, .00038/.99757)]
    second_order = [(2.004245, 8*.00205/.99757)]
    for a, b in combinations_with_replacement(first_order, 2):
        count = math.comb(a[0], 2) if a == b else a[0]*b[0]
        second_order.append((a[1]+b[1], count*a[2]*b[2]))
    donor_area = samples[0][1]
    receiver_area = samples[1][1]
    samples.extend((unsaturated+shift, donor_area*relative) for shift, relative in second_order if relative)
    window = (saturated+adduct)*20e-6
    overlapping_ratio = sum(rel for shift, rel in second_order if abs(unsaturated+shift-saturated) <= window)
    uncorrected = 10. * (1 + donor_area*overlapping_ratio/receiver_area)
    _write_run(path, times, [(m+adduct, [a*v for v in shape]) for m, a in samples])
    std = [dict(is_name="PC 13:0/13:0-d7", lipid_class="PC", concentration=2.5, unit="uM", adducts=["H"])]
    targets = [dict(head="PC", chains=["16:0", f"18:{db}"], adducts=["H"]) for db in (3,2)]
    for ppm, enabled, expected in [(20, True, 10.), (20, False, uncorrected), (1, True, 10.)]:
        out = analyze_ms1(path, targets, ms1_ppm=ppm, quantification={"standards":std,"type_ii":enabled})
        received = next(f for f in out["features"] if f["target_name"] == "PC 16:0_18:2")
        assert received["Calculated_Concentration"] == pytest.approx(expected, abs=.10)
        assert bool(received["quant_integration"]["type_ii_donors"]) == (ppm == 20 and enabled)
        assert received["quant_integration"]["type_ii_potential_donors"] == []

    wide = analyze_ms1(path, targets[1:], ms1_ppm=20, quantification={"standards": std})
    feature = wide["features"][0]
    assert feature["Calculated_Concentration"] is None
    assert feature["Quant_Flag"] == "Potential_Unconfigured_TypeII_Donor"
    potential, = feature["quant_integration"]["type_ii_potential_donors"]
    assert potential["mz"] == pytest.approx(unsaturated + adduct, abs=1e-6)
    assert potential["estimated_area"] == pytest.approx(donor_area * overlapping_ratio, rel=.01)
    assert feature["quant_integration"]["type_ii_removed"] == pytest.approx(0., abs=1e-10)
    rows = csv.DictReader(io.StringIO(quant_audit_csv(wide).removeprefix("\ufeff")))
    row = next(row for row in rows if row["Record_Type"] == "Potential_Donor")
    assert row["Feature_ID"] == feature["id"]
    assert float(row["Donor_Estimated_Area"]) == potential["estimated_area"]

    narrow = analyze_ms1(path, targets[1:], ms1_ppm=1, quantification={"standards": std})
    assert narrow["features"][0]["Calculated_Concentration"] == pytest.approx(10., abs=.10)
    assert narrow["features"][0]["quant_integration"]["type_ii_potential_donors"] == []



def _audit_run(path, times, signals):
    sources = []
    for n, label, center, sigma, amount in signals:
        neutral, _, _ = _pc(2*n, 0, label)
        area = 100000 * amount * _m0(2*n, 0, label, "H")
        sources.append((neutral+ADDUCT_MASS["H"], [area*_profile(t, center, sigma) for t in times]))
    _write_run(path, times, sources)


def _audit_standard(n, d=7, concentration=1):
    return dict(is_name=f"PC {n}:0/{n}:0" + (f"-d{d}" if d else ""),
                lipid_class="PC", concentration=concentration, unit="uM", adducts=["H"])


def _audit_target(n):
    return dict(head="PC", chains=[f"{n}:0", f"{n}:0"], adducts=["H"])


def test_acquisition_boundary_disqualifies_truncated_internal_standard_and_analyte(tmp_path):
    path = tmp_path / "truncated.mzML"
    times = [i / 200 for i in range(507)]
    signals = [(13,7,1.5,.04,1), (16,7,2.05,.04,1), (19,7,2.58,.04,1),
               (17,0,1.9,.04,10), (18,0,2.5,.04,10)]
    _audit_run(path, times, signals)
    out = analyze_ms1(path, [_audit_target(17), _audit_target(18)], ms1_ppm=6,
                       quantification={"standards":[_audit_standard(n) for n in (13,16,19)]})
    complete, = out["features"]
    assert complete["Calculated_Concentration"] == pytest.approx(10, abs=.02)
    assert all(len(x["anchors"]) == 2 for x in out["quantification"]["calibrations"])



def test_undersampled_analyte_is_not_quantified(tmp_path):
    path = tmp_path / "under.mzML"
    _audit_run(path, [i / 200 for i in range(501)], [(13,7,.8,.04,1),(17,0,1.5,.0005,10)])
    out = analyze_ms1(path, [_audit_target(17)], ms1_ppm=6, quantification={"standards":[_audit_standard(13)]})
    assert not out["features"]

    # A wider base can pass the detection gate while the apex is still undersampled.
    from mzml_signal import detect_features
    from rplc_quant import integrate_rplc_peaks
    rt = np.arange(15) / 200
    signal = [0, 0, 0, 0, 30, 40, 45, 100, 45, 40, 30, 0, 0, 0, 0]
    integration, = integrate_rplc_peaks(rt, signal, detect_features(rt, signal))
    assert integration["points_above_half_height"] == 1
    assert "Severely_Undersampled" in integration["qc_flags"]


def test_emg_accepts_dense_local_window_with_sparse_global_cadence():
    from rplc_quant import _fit_emg
    from scipy.stats import exponnorm
    x = np.arange(13) * .002
    y = exponnorm.pdf(x, 2, loc=.006, scale=.0018)
    prediction = _fit_emg(x, y, .1, .1)
    assert prediction is not None
    assert np.allclose(prediction(x), y, rtol=.01, atol=.05)


def test_type_ii_partial_overlap_continues_beyond_previous_gate():
    tx = np.linspace(3.5, 4.5, 501)
    donor_shape = np.array([_profile(t, 4.06, .06) for t in tx])
    receiver_shape = np.array([_profile(t, 4.0, .04) for t in tx])
    donor_mz = _pc(34,3)[0] + ADDUCT_MASS["H"]
    receiver_mz = _pc(34,2)[0] + ADDUCT_MASS["H"]
    envelope = isotope_envelope("C42H79NO8P")[1][1]
    ratio = sum(r for shift,r in envelope if abs(donor_mz+shift-receiver_mz)<=receiver_mz*12e-6)
    features = []
    for db,mz,h,t,y in [(3,donor_mz,79,4.06,donor_shape*100),
                        (2,receiver_mz,81,4.,receiver_shape*10+donor_shape*100*ratio)]:
        features.append(dict(id=str(db),target_id=str(db),adduct="H",flags=[],polarity=1,
                             formula=f"C42H{h}NO8P",mz=mz,rt_apex=t,
                             _quant_signal=dict(trace=(tx,y),area_m0=float(np.sum(np.diff(tx)*(y[1:]+y[:-1])/2)))))
    targets = {str(db):dict(head="PC",double_bonds=db) for db in (2,3)}
    _correct_isotopes(features,targets,12,{"type_i":False,"type_ii":True})
    q = features[1]["quant_integration"]
    assert q["corrected_m0_area"] == pytest.approx(10, abs=.001)
    assert q["type_ii_removed"] > 10


def test_same_measured_signal_cannot_calibrate_itself(tmp_path):
    path = tmp_path / "shared.mzML"
    _audit_run(path, [i / 200 for i in range(501)], [(17,0,1.5,.04,10)])
    out = analyze_ms1(path, [_audit_target(17)], ms1_ppm=6,
                       quantification={"standards":[_audit_standard(17,0,2.5)]})
    peak = out["features"][0]
    assert not peak["quantifier"]
    assert peak["Quant_Flag"] == "Shared_Analyte_IS_Signal"
    assert peak["Calculated_Concentration"] is None
    assert out["quantification"]["standards"][0]["status"] == "Ineligible"


def test_alias_targets_share_one_reportable_concentration(tmp_path):
    path = tmp_path / "aliases.mzML"
    _audit_run(path, [i / 200 for i in range(501)], [(13,7,.8,.04,1),(17,0,1.5,.04,10)])
    targets = [_audit_target(17), dict(head="PC", chains=["16:0","18:0"], adducts=["H"])]
    result = analyze_ms1(path, targets, ms1_ppm=6, quantification={"standards":[_audit_standard(13)]})
    a,b = result["features"]
    assert a["signal_id"] == b["signal_id"]
    assert a["Calculated_Concentration"] == pytest.approx(10,abs=.02)
    assert b["Quant_Flag"] == "Shared_Analyte_Signal"
    assert b["Calculated_Concentration"] is None


def test_conflicting_deuterium_and_overlapping_standard_windows():
    a = _audit_standard(17)
    b = dict(a,is_name="Alias",structure=a["is_name"],rt_max=2.)
    with pytest.raises(ValueError,match="重叠的 RT 窗口"):
        prepare_quantification({"standards":[a,b]})
    with pytest.raises(ValueError,match="氘代数不一致"):
        prepare_quantification({"standards":[dict(a,structure=a["is_name"].replace("-d7","-d5"))]})
    standards, _ = prepare_quantification({"standards":[dict(a,rt_min=2.1),b]})
    assert len(standards) == 2


def test_missing_rt_unit_requires_bracketing_metadata(tmp_path):
    import re
    path = tmp_path / "units.mzML"
    _audit_run(path, [i / 200 for i in range(401)], [(17,0,1.5,.04,10)])
    xml = path.read_text(encoding="utf-8")
    xml = re.sub(r'(name="scan start time" value="[^"]*")\s+unitCvRef="UO" unitAccession="UO:0000010" unitName="second"',
                 r"\1", xml)
    path.write_text(xml, encoding="utf-8")
    recovered = analyze_ms1(path, [_audit_target(17)])
    assert recovered["features"][0]["rt_apex"] == pytest.approx(1.5)
    xml = re.sub(r'(name="scan start time" value="[^"]*")\s+unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"',
                 r"\1", xml)
    path.write_text(xml, encoding="utf-8")
    with pytest.raises(ValueError,match="有效保留时间单位"):
        analyze_ms1(path, [_audit_target(17)])



def test_quantified_positive_adduct_wins_over_uncalibrated_negative_peak(tmp_path):
    path = tmp_path / "polarity.mzML"
    analyte, _, _ = _pc(34, 0)
    standard, _, _ = _pc(26, 0, 7)
    scans = []
    for i in range(151):
        t = i / 100
        y = _profile(t, .8, .05) * 1e5
        scans.append(spectrum(f"p{i}", 2*i, t, [(analyte+ADDUCT_MASS["H"], y*10),
                                               (standard+ADDUCT_MASS["H"], y)], sign=1))
        scans.append(spectrum(f"n{i}", 2*i+1, t, [(analyte+44.99820284, y*20)], sign=-1))
    path.write_text('<mzML><referenceableParamGroupList count="1">'
                    '<referenceableParamGroup id="mz">'+cv(1000514, "m/z array")+
                    '</referenceableParamGroup></referenceableParamGroupList>'
                    '<run><spectrumList count="302">'+"".join(scans)+
                    '</spectrumList></run></mzML>', encoding="utf-8")
    target = dict(head="PC",chains=["17:0","17:0"],adducts=["H","HCOO"])
    out = analyze_ms1(path,[target],ms1_ppm=6,
                       quantification={"standards":[_audit_standard(13)],"type_i":False})
    h, negative = out["features"]
    assert negative["area"] > h["area"] and not negative["quantifier"]
    assert h["quantifier"] and h["Calculated_Concentration"] == pytest.approx(10, abs=.01)
    assert out["clusters"][0]["quantifier_id"] == h["id"]


if __name__ == "__main__" and len(sys.argv) == 3 and sys.argv[1] == "--fixture":
    path = Path(sys.argv[2])
    rows = fixture(path)
    path.with_suffix(".json").write_text(json.dumps(rows), encoding="utf-8")
