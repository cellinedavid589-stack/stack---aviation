"""Summarize a stopped/completed combined-flight run without re-solving physics.

Usage: python calibration/summarize_combined_flight_validation.py RUN_DIRECTORY
Reads summary.json, history.csv and the accepted step file inventory; writes
review_metrics.json and review_curves.png inside that experiment directory.
Scientific figures use the saved numerical results, including failed-run
endpoints. No arbitrary physical acceptance threshold is introduced.
"""
from pathlib import Path
import argparse
import csv
import json
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import h5py
from scipy.io import loadmat


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_directory", type=Path)
    args = parser.parse_args()
    run = args.run_directory.resolve()
    status = json.loads((run / "summary.json").read_text(encoding="utf-8-sig"))
    with (run / "history.csv").open(encoding="utf-8-sig", newline="") as f:
        records = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
    assert records, "No accepted states to review."
    data = {k: np.array([r[k] for r in records]) for k in records[0]}
    t = data["t_s"]
    assert np.array_equal(t, np.arange(int(t[-1]) + 1)), "Accepted time grid has gaps."
    for key, values in data.items():
        if key != "heat_applied_W":
            assert np.isfinite(values).all(), f"Nonfinite accepted {key}."
    assert np.isfinite(data["heat_applied_W"][1:]).all()
    files = sorted((run / "steps").glob("step_*.mat"))
    assert [int(p.stem.split("_")[1]) for p in files] == list(t.astype(int))
    assert status["last_accepted_t_s"] == t[-1], "Summary/history endpoint mismatch."
    if status["completed"]:
        assert t[-1] == status["t_end_s"] and not status["failed"]
        assert status["source_unchanged"], "Source changed during run."
    selected = {0, 180, 198, 199, 201, 202, 210, 240, 960, 1200, int(t[-1])}
    key_rows = [{k: (v if math.isfinite(v) else None) for k, v in r.items()}
                for r in records if r["t_s"] in selected]
    metrics = {
        "run_directory": str(run), "completed": status["completed"],
        "failed": status["failed"], "failure_identifier": status["identifier"],
        "last_accepted_t_s": float(t[-1]), "accepted_states": len(t),
        "accepted_grid_and_file_inventory_checked": True,
        "max_water_residual_inf": float(max(data["max_water_residual_inf"])),
        "max_water_balance_mol_m2_s": float(max(data["max_water_balance_mol_m2_s"])),
        "T_mean_min_C": float(min(data["T_mean_K"]) - 273.15),
        "T_mean_max_C": float(max(data["T_mean_K"]) - 273.15),
        "T_cell_max_C": float(max(data["T_max_K"]) - 273.15),
        "gross_power_max_kW": float(max(data["gross_power_W"]) / 1000),
        "heat_from_performance_max_kW": float(max(data["heat_from_performance_W"]) / 1000),
        "lambda_a_min": float(min(data["lambda_a_min"])),
        "lambda_m_min": float(min(data["lambda_m_min"])),
        "solver_wall_sum_s": float(sum(data["solver_step_s"])),
        "total_wall_s": status["elapsed_s"], "key_rows": key_rows,
        "scope": "Numerical run evidence; not experimental physical validation.",
    }
    initial_file = run / "steps" / "step_0000.mat"
    if h5py.is_hdf5(initial_file):
        with h5py.File(initial_file, "r") as f:
            coolant = f["sample/flow/coolant"]
            rho = float(coolant["properties/rho_kg_m3"][0, 0])
            flow = np.array(coolant["m_dot_branch_kg_s"]).ravel() / rho * 60000
            pressure_drop = float(coolant["delta_p_Pa"][0, 0])
    else:
        coolant = loadmat(initial_file, variable_names=["sample"], simplify_cells=True)["sample"]["flow"]["coolant"]
        rho = float(coolant["properties"]["rho_kg_m3"])
        flow = np.asarray(coolant["m_dot_branch_kg_s"]).ravel() / rho * 60000
        pressure_drop = float(coolant["delta_p_Pa"])
    metrics["initial_coolant"] = {
        "branch_count": len(flow), "total_L_min": float(sum(flow)),
        "branch_min_L_min": float(min(flow)), "branch_max_L_min": float(max(flow)),
        "max_min_ratio": float(max(flow) / min(flow)),
        "delta_p_kPa": pressure_drop / 1000,
    }
    (run / "review_metrics.json").write_text(
        json.dumps(metrics, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(4, 1, figsize=(10, 11), sharex=True, layout="constrained")
    axes[0].plot(t, data["gross_power_W"] / 1000, label="Gross electrical power")
    axes[0].plot(t, data["heat_from_performance_W"] / 1000, label="Model heat source")
    axes[0].set_ylabel("Power (kW)")
    axes[1].plot(t, data["T_mean_K"] - 273.15, label="Stack mean")
    axes[1].plot(t, data["T_max_K"] - 273.15, label="Hottest cell")
    axes[1].fill_between(t, data["T_min_K"] - 273.15, data["T_max_K"] - 273.15,
                         alpha=.15, label="Cell range")
    target = 90 if status["condition"]["temperature_level"] == "high" else 80
    axes[1].axhline(target, color="black", linestyle="--", label=f"Mean target {target} C")
    axes[1].set_ylabel("Temperature (C)")
    current_line, = axes[2].plot(t, data["j_A_m2"] / 1e4, label="Current density")
    axes[2].set_ylabel("Current density (A/cm2)")
    air_axis = axes[2].twinx()
    air_line, = air_axis.plot(t, data["air_stoich_min"], color="C1", label="Minimum cell air stoichiometry")
    air_axis.set_ylabel("Air stoichiometry (-)")
    air_axis.spines["right"].set_visible(True)
    axes[3].plot(t, data["lambda_a_min"], label="Minimum anode lambda")
    axes[3].plot(t, data["lambda_m_min"], label="Minimum membrane lambda")
    axes[3].set_ylabel("Water content lambda")
    axes[3].set_xlabel("Flight time (s)")
    for ax in axes:
        for milestone in (180, 210, 240, 960):
            if milestone <= t[-1]:
                ax.axvline(milestone, color="grey", linewidth=.7, linestyle=":")
        ax.grid(alpha=.2)
        ax.legend(loc="best", fontsize=9)
    axes[2].legend(handles=[current_line, air_line], loc="best", fontsize=9)
    label = "completed" if status["completed"] else "incomplete"
    fig.suptitle(f"{status['case_id']} | accepted 0-{int(t[-1])} s | {label}\n"
                 f"Coolant {status['condition']['Q_coolant_L_min']:g} L/min, "
                 f"inlet {status['condition']['T_coolant_in_K']-273.15:g} C, "
                 f"air stoichiometry {status['condition']['stoich_air']:g}")
    fig.savefig(run / "review_curves.png", dpi=170)
    plt.close(fig)
    print(json.dumps({k: v for k, v in metrics.items() if k != "key_rows"}, indent=2))


if __name__ == "__main__":
    main()
