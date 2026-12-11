"""Read the v018 source workbook without editing it; prepare SI targets.

Usage: bundled-python prepare_ansys_v018_targets.py SOURCE.xlsx [OUTPUT_DIR]
Output: identical source snapshot, typed cell JSON, six-row SI CSV, audit
JSON. Missing values remain null/blank; saved
fields and continuation monitors are never mixed into one completed case.
This prepares calibration evidence; it does not fit or update model physics.
"""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import math
import shutil
import sys

import openpyxl

ROOT = Path(__file__).resolve().parents[1]
F = 96485.33212
M_H2 = 0.002016  # kg/mol, diagnostic convention, not a claimed Fluent setting
M_O2 = 0.032
M_H2_PROJECT = 0.002  # wet_inlet_composition.m / legacy flow convention


def prepare(source: Path, out: Path):
    raw = source.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    out.mkdir(parents=True, exist_ok=True)
    snapshot = out / "source" / source.name
    snapshot.parent.mkdir(exist_ok=True)
    if snapshot.exists() and snapshot.read_bytes() != raw:
        raise ValueError("Source snapshot already differs; select a new output directory.")
    if source.resolve() != snapshot.resolve():
        shutil.copy2(source, snapshot)
    formulas = openpyxl.load_workbook(source, data_only=False)
    values = openpyxl.load_workbook(source, data_only=True)
    s = values["极化工况"]
    sf = formulas[s.title]
    assert s["D3"].value == "活性面积 349.25 cm²"
    area_cm2 = 349.25
    cells = []
    for row in sf:
        for cell in row:
            if cell.value is not None:
                cells.append(dict(cell=cell.coordinate, type=cell.data_type,
                                  value=cell.value, cached_value=s[cell.coordinate].value,
                                  number_format=cell.number_format,
                                  comment=cell.comment.text if cell.comment else None))

    def number(col, row):
        value = s.cell(row, col).value
        if value is None or value == "—":
            return None
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
            raise ValueError(f"Expected numeric cell {s.cell(row, col).coordinate}: {value!r}")
        return float(value)

    # field: (source row, multiplier, offset). Fractions are already fractions
    # in the workbook, with percentage formatting; never divide them by 100.
    fields = {
        "voltage_V": (5, 1, 0), "T_in_a_K": (7, 1, 273.15), "T_in_c_K": (8, 1, 273.15),
        "m_in_a_kg_s": (9, 1e-6, 0), "m_in_c_kg_s": (10, 1e-6, 0),
        "y_H2_in": (11, 1, 0), "y_O2_in": (12, 1, 0),
        "m_H2_in_kg_s": (13, 1e-6, 0), "m_O2_in_kg_s": (14, 1e-6, 0),
        "y_water_in": (15, 1, 0), "y_N2_in": (16, 1, 0),
        "T_cool_in_K": (17, 1, 273.15), "m_cool_per_side_kg_s": (18, 1e-3, 0),
        "P_gas_out_abs_Pa": (19, 1000, 0), "P_cool_out_abs_Pa": (20, 1000, 0),
        "iterations_at_voltage": (23, 1, 0), "current_A": (24, 1, 0),
        "j_saved_A_m2": (25, 1e4, 0), "power_density_W_m2": (26, 1e4, 0),
        "P_in_a_abs_Pa": (27, 1000, 0), "P_in_c_abs_Pa": (28, 1000, 0),
        "dp_a_Pa": (29, 1000, 0), "dp_c_Pa": (30, 1000, 0),
        "P_cool_in_abs_Pa": (31, 1000, 0), "dp_cool_per_side_Pa": (32, 1000, 0),
        "T_out_a_K": (33, 1, 273.15), "T_out_c_K": (34, 1, 273.15),
        "T_cool_out_a_K": (35, 1, 273.15), "T_cool_out_c_K": (36, 1, 273.15),
        "T_mem_mean_K": (37, 1, 273.15), "T_mem_min_K": (38, 1, 273.15),
        "T_mem_max_K": (39, 1, 273.15), "lambda_mem_mean": (40, 1, 0),
        "lambda_mem_min": (41, 1, 0), "lambda_mem_max": (42, 1, 0),
        "RH_in_a": (43, 1, 0), "RH_out_a": (44, 1, 0),
        "RH_in_c": (45, 1, 0), "RH_out_c": (46, 1, 0),
        "y_H2_out": (47, 1, 0), "y_O2_out": (48, 1, 0),
        "m_H2_out_kg_s": (49, 1e-6, 0), "m_O2_out_kg_s": (50, 1e-6, 0),
        "j_continuation_A_m2": (51, 1e4, 0),
    }
    records, audit = [], []
    for col in range(4, 10):
        letter = openpyxl.utils.get_column_letter(col)
        record = dict(source_column=letter, source_status=s.cell(22, col).value,
                      area_m2=area_cm2 * 1e-4)
        for name, (row, factor, offset) in fields.items():
            v = number(col, row)
            record[name] = None if v is None else v * factor + offset
        record["review_role"] = "anchor_candidate" if record["source_status"] == "已取点" else "provisional"
        current = record["current_A"]
        record["j_from_current_A_m2"] = current / record["area_m2"]
        record["stoich_a_M2p016"] = record["m_H2_in_kg_s"] / M_H2 * 2 * F / current
        record["stoich_a_project_M2"] = record["m_H2_in_kg_s"] / M_H2_PROJECT * 2 * F / current
        record["stoich_c_M32"] = record["m_O2_in_kg_s"] / M_O2 * 4 * F / current
        assert abs(record["y_H2_in"] + record["y_water_in"] - 1) < 1e-12
        assert abs(record["y_O2_in"] + record["y_N2_in"] + record["y_water_in"] - 1) < 1e-12
        check = dict(source_column=letter, voltage_V=record["voltage_V"],
                     current_density_rounding_A_m2=record["j_saved_A_m2"] - record["j_from_current_A_m2"],
                     power_formula_error_W_m2=record["power_density_W_m2"] - record["voltage_V"] * record["j_saved_A_m2"])
        if record["j_continuation_A_m2"] is not None:
            check["monitor_minus_saved_relative"] = record["j_continuation_A_m2"] / record["j_saved_A_m2"] - 1
        for side in ("a", "c"):
            if record[f"dp_{side}_Pa"] is not None:
                check[f"dp_{side}_minus_pin_pout_Pa"] = record[f"dp_{side}_Pa"] - (record[f"P_in_{side}_abs_Pa"] - record["P_gas_out_abs_Pa"])
        for species, molar_mass, electrons in (("H2", M_H2, 2), ("O2", M_O2, 4)):
            if record[f"m_{species}_out_kg_s"] is not None:
                consumption = record[f"m_{species}_in_kg_s"] - record[f"m_{species}_out_kg_s"]
                faraday = current * molar_mass / (electrons * F)
                check[f"{species}_in_minus_out_kg_s"] = consumption
                check[f"{species}_faraday_kg_s"] = faraday
                check[f"{species}_balance_minus_faraday_kg_s"] = consumption - faraday
                check[f"{species}_balance_minus_faraday_relative"] = consumption / faraday - 1
        records.append(record)
        audit.append(check)
    with (out / "targets_si.csv").open("w", encoding="utf-8-sig", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=list(records[0])); writer.writeheader(); writer.writerows(records)
    provenance = dict(source_original=str(source.resolve()), source_snapshot=str(snapshot.resolve()),
                      sha256=digest, sheet=s.title, extracted_cells=cells,
                      field_mapping={name:dict(row=row, scale=factor, offset=offset) for name,(row,factor,offset) in fields.items()},
                      area_source="D3", status_source="D22:I22",
                      diagnostics_constants=dict(F_C_mol=F,M_H2_kg_mol=M_H2,M_O2_kg_mol=M_O2,M_H2_project_kg_mol=M_H2_PROJECT),
                      qualification="CFD numerical calibration targets, not independent experimental validation. No convergence certification inferred from iteration counts.",
                      cases=records)
    (out / "targets_with_provenance.json").write_text(json.dumps(provenance, ensure_ascii=False, indent=2), encoding="utf-8")
    (out / "source_audit.json").write_text(json.dumps(audit, ensure_ascii=False, indent=2), encoding="utf-8")
    formulas.close(); values.close()
    assert hashlib.sha256(source.read_bytes()).hexdigest() == digest
    assert hashlib.sha256(snapshot.read_bytes()).hexdigest() == digest
    with (out / "targets_si.csv").open(encoding="utf-8-sig", newline="") as fp:
        saved = list(csv.DictReader(fp))
    assert len(saved) == 6
    assert math.isclose(sum(float(v["current_A"]) for v in saved), sum(v["current_A"] for v in records), rel_tol=1e-14)
    assert saved[0]["T_mem_mean_K"] == "" and saved[0]["dp_c_Pa"] == ""
    print(json.dumps(dict(output=str(out), sha256=digest, cases=len(records), current_sum_A=sum(v["current_A"] for v in records),audit=audit),ensure_ascii=False,indent=2))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path)
    parser.add_argument("output",nargs="?",type=Path,default=ROOT/"calibration_data"/"ansys_v018_20261210")
    args=parser.parse_args(); prepare(args.source,args.output)
