"""Tabular RPLC provenance for reviewing a single analysis in a spreadsheet."""
from __future__ import annotations

import csv
import io

from rplc_quant import QUANT_FIELDS

INTEGRATION_FIELDS = {
    "rt_start": "Integration_RT_Start_min",
    "rt_end": "Integration_RT_End_min",
    "method": "Integration_Method",
    "integration_method": "Integration_Path",
    "emg_r_squared": "Coupled_EMG_R_Squared",
    "cluster_peak_count": "Integration_Cluster_Peak_Count",
    "baseline": "Baseline",
    "area_m0": "Integrated_M0_Area",
    "corrected_m0_area": "Corrected_M0_Area",
    "corrected_total_area": "Corrected_Total_Area",
    "monoisotopic_fraction": "Monoisotopic_Fraction",
    "type_ii_removed": "TypeII_Removed_Area",
    "type_ii_overcorrected_area": "TypeII_Overcorrected_Area",
    "acquisition_left_truncated": "Acquisition_Left_Truncated",
    "acquisition_right_truncated": "Acquisition_Right_Truncated",
    "left_boundary_limited": "Left_Boundary_Limited",
    "right_boundary_limited": "Right_Boundary_Limited",
    "points_above_half_height": "Points_Above_Half_Height",
    "fwhm_min": "FWHM_min",
    "local_scan_interval_min": "Local_Scan_Interval_min",
    "qc_flags": "Integration_QC",
}
FIELDS = (
    "Record_Type", "Sample", "Name", "Lipid_Class", "Formula", "Polarity", "Adduct",
    "Feature_ID", "Signal_ID", "Calibration_ID", "Related_Feature_IDs", "m.z", "RT_Apex_min",
    "Is_Quantifier", "Raw_XIC_Area", *INTEGRATION_FIELDS.values(),
    "Quant_Area_Total", "Nearest_Anchor_RT_Distance_min", *QUANT_FIELDS,
    "IS_Concentration_uM", "IS_Status", "Anchor_Count", "Unique_RT_Count", "RT_Min", "RT_Max",
    "DB_Min", "DB_Max", "Max_Anchor_Gap_min", "Calibration_QC", "Calibration_Used",
    "Double_Bonds", "IS_Response", "LOO_Relative_Error", "LOO_Log_Residual",
    "Donor_Feature_ID", "Donor_m.z", "Donor_RT_Apex_min", "M2_Shifts_Da", "Donor_Estimated_Area",
    "Chain_Response_Enabled", "Chain_Response_Factor", "Chain_Phi_DB", "Chain_Phi_Asym",
    "MS1_ppm", "TypeI_Enabled", "TypeII_Enabled", "Sum_Adducts", "TypeII_QC_Fraction",
)


def _cell(value):
    if isinstance(value, bool):
        return str(value).lower()
    if isinstance(value, (tuple, list)):
        value = " | ".join(str(part) for part in value)
    if isinstance(value, str) and value.lstrip().startswith(("=", "+", "-", "@")):
        return "'" + value
    return value


def _peak_rows(feature, record_type, **extra):
    integration = feature.get("quant_integration", {})
    row = dict(Record_Type=record_type, Feature_ID=feature["id"], Signal_ID=feature.get("signal_id"),
               Adduct=feature["adduct"], Polarity=feature["polarity"], Raw_XIC_Area=feature["area"],
               RT_Apex_min=feature["rt_apex"], Name=feature.get("target_name"), Formula=feature.get("formula"),
               Calibration_ID=feature.get("quant_calibration_id"),
               Related_Feature_IDs=feature.get("quant_feature_ids"),
               Is_Quantifier=feature.get("quantifier"), Quant_Area_Total=feature.get("quant_area_total"),
               Nearest_Anchor_RT_Distance_min=feature.get("quant_is_rt_distance_min"),
               **{"m.z": feature["mz"], **{key: feature.get(key) for key in QUANT_FIELDS}})
    row.update({column: integration.get(key) for key, column in INTEGRATION_FIELDS.items()})
    if "quant_chain_features" in feature:
        row["Chain_Phi_DB"], row["Chain_Phi_Asym"] = feature["quant_chain_features"]
        row["Chain_Response_Factor"] = feature["quant_chain_response_factor"]
    row.update(extra)
    yield row
    for key, kind in (("type_ii_donors", "Applied_Donor"), ("type_ii_potential_donors", "Potential_Donor")):
        for donor in integration.get(key, ()):
            yield {
                "Record_Type": kind, "Name": row["Name"], "Feature_ID": feature["id"], "Adduct": feature["adduct"],
                "Donor_Feature_ID": donor.get("feature_id"), "Donor_m.z": donor.get("mz"),
                "Donor_RT_Apex_min": donor.get("rt_apex"), "M2_Shifts_Da": donor["shifts_da"],
                "Donor_Estimated_Area": donor["estimated_area"],
            }


def _audit_rows(result):
    quant = result["quantification"]
    yield dict(Record_Type="Run", MS1_ppm=result["ms1_ppm"],
               TypeI_Enabled=quant["settings"]["type_i"], TypeII_Enabled=quant["settings"]["type_ii"],
               Sum_Adducts=quant["settings"]["sum_adducts"], TypeII_QC_Fraction=quant["type_ii_qc_fraction"])
    for feature in result["features"]:
        yield from _peak_rows(feature, "Analyte")
    for standard in quant["standards"]:
        common = dict(Name=standard["is_name"], Lipid_Class=standard["lipid_class"], Formula=standard["formula"],
                      IS_Concentration_uM=standard["concentration"], IS_Status=standard["status"])
        if not standard["features"]:
            yield dict(Record_Type="Internal_Standard", **common)
        for feature in standard["features"]:
            yield from _peak_rows(feature, "Internal_Standard", **common)
    for cal in quant["calibrations"]:
        common = dict(Calibration_ID=cal["id"], Lipid_Class=cal["lipid_class"], Polarity=cal["polarity"],
                      Adduct=cal["adducts"], Quant_Model_Used=cal["model"], Calibration_Used=cal["used"])
        yield dict(Record_Type="Calibration", Anchor_Count=cal["anchor_count"], Unique_RT_Count=cal["unique_rt_count"],
                   RT_Min=cal.get("rt_min"), RT_Max=cal.get("rt_max"), DB_Min=cal.get("db_min"),
                   DB_Max=cal.get("db_max"), Max_Anchor_Gap_min=cal.get("max_anchor_gap_min"),
                   Calibration_QC=cal["qc_flags"], Chain_Response_Enabled=cal["chain_response_enabled"], **common)
        for kind, anchors in (("Calibration_Anchor", cal["anchors"]), ("Excluded_Anchor", cal["excluded"])):
            for index, anchor in enumerate(anchors):
                loo = cal.get("loo_observed_over_predicted") if kind == "Calibration_Anchor" else None
                phi_db, phi_asym = anchor["chain_features"] or (None, None)
                yield dict(Record_Type=kind, Name=anchor["is_name"], RT_Apex_min=anchor["rt"],
                           Chain_Phi_DB=phi_db, Chain_Phi_Asym=phi_asym,
                           Double_Bonds=anchor["double_bonds"], IS_Response=anchor["response"],
                           Corrected_Total_Area=anchor["area_total"], Related_Feature_IDs=anchor["feature_ids"],
                           LOO_Relative_Error=loo[index] if loo is not None else None,
                           LOO_Log_Residual=anchor.get("log_residual"), Integration_QC=anchor.get("flag"), **common)


def quant_audit_csv(result):
    """Serialize raw and modeled quantities separately, with stable join IDs."""
    with io.StringIO(newline="") as file:
        writer = csv.DictWriter(file, fieldnames=FIELDS)
        writer.writeheader()
        for row in _audit_rows(result):
            writer.writerow({key: _cell(value) for key, value in row.items()} | {"Sample": _cell(result["sample_id"])})
        return "\ufeff" + file.getvalue()
