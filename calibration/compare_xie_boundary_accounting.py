"""Inspect the saved 333.15 K boundary under a proposed equilibrium split.

No arguments. Reads the existing independent MATLAB diagnostic, preserves
non-water moles and total water, and writes mol/mol-dry-gas comparisons.
This is an isothermal, constant-pressure boundary calculation, not a
reproduction of Xie's Fluent model or a nonlinear MEA simulation.
Production source files are read for hashes and are never changed.
"""

import csv
import hashlib
import json
from pathlib import Path

from scipy.io import loadmat


def main():
    root = Path(__file__).resolve().parents[1]
    source = root / "calibration_results/water_boundary_isolation_20261211_014048_028/isolation.mat"
    report = loadmat(source, simplify_cells=True)["report"]
    boundary, material = report["boundary"], report["material"]
    temperature = float(boundary["T_K"])
    temperature_c = temperature - 273.15
    saturation_pressure = float(material["P_ref_Pa"]) * 10 ** (
        1.4454e-7 * temperature_c**3
        - 9.1837e-5 * temperature_c**2
        + 0.02953 * temperature_c
        - 2.1794
    )
    rows = []
    for side in ("c", "a"):
        pressure = float(boundary[f"P_{side}_Pa"])
        concentration = float(boundary[f"C_in_{side}_mol_m3"])
        water_pressure = concentration * float(material["R_J_mol_K"]) * temperature
        assert 0 < saturation_pressure < water_pressure < pressure
        water_in = water_pressure / (pressure - water_pressure)
        vapor_eq = saturation_pressure / (pressure - saturation_pressure)
        liquid_eq = water_in - vapor_eq
        vapor_pressure_eq = pressure * vapor_eq / (1 + vapor_eq)
        water_balance = vapor_eq + liquid_eq - water_in
        assert abs(water_balance) < 1e-15
        assert abs(vapor_pressure_eq / saturation_pressure - 1) < 1e-14
        rows.append({
            "side": side,
            "T_K": temperature,
            "P_Pa": pressure,
            "p_water_given_Pa": water_pressure,
            "p_sat_Pa": saturation_pressure,
            "RH_given": water_pressure / saturation_pressure,
            "water_in_mol_per_mol_dry": water_in,
            "vapor_eq_mol_per_mol_dry": vapor_eq,
            "liquid_eq_mol_per_mol_dry": liquid_eq,
            "fraction_of_water_condensed": liquid_eq / water_in,
            "equilibrium_Cv_mol_m3": saturation_pressure / (float(material["R_J_mol_K"]) * temperature),
            "equilibrium_RH": vapor_pressure_eq / saturation_pressure,
            "water_balance_mol_per_mol_dry": water_balance,
        })
    out = root / "calibration_results/xie_boundary_comparison_20261211"
    out.mkdir(exist_ok=True)
    with (out / "equilibrium_boundary.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    files = [
        "pemfc_water_diffusivity.m", "pemfc_water_sorption.m",
        "pemfc_water_flux_residual.m", "pemfc_water_steady.m",
        "Output_V.m", "Post_Output_V.m", "wet_performance_port.m",
        "calibration/compare_xie_boundary_accounting.py",
    ]
    hashes = {name: hashlib.sha256((root / name).read_bytes()).hexdigest() for name in files}
    result = {
        "scope": "candidate equilibrium boundary arithmetic; no Xie/UDF or MEA solve",
        "assumptions": ["fixed total pressure", "fixed temperature", "fixed non-water molar throughput", "equilibrium phase split"],
        "input_mat": str(source), "rows": rows, "source_sha256": hashes,
    }
    (out / "calculation.json").write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    (out / Path(__file__).name).write_bytes(Path(__file__).read_bytes())
    print(json.dumps({"output_dir": str(out), "rows": rows}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
