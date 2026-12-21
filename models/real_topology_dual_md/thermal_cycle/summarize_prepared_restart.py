#!/usr/bin/env python3
"""Recover an equilibrium report from already written NVT / NVE restarts."""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import numpy as np

from runtime_common import CASES, DT_PS, atom_arrays, lammps_common_commands, load_lammps, new_lammps, sha256, write_json


def read_state(lammps_cls, case, restart, log):
    lmp = new_lammps(lammps_cls, log)
    lammps_common_commands(lmp, "read_restart", restart)
    lmp.command("thermo 1")
    lmp.command("compute Tmobile mobile_Ag temp")
    lmp.command("thermo_style custom step c_Tmobile pe ke etotal")
    lmp.command("thermo_modify temp Tmobile lost error flush yes")
    lmp.command("run 0 pre no post no")
    result = {
        "step": int(lmp.get_thermo("step")),
        "temperature_K": float(lmp.get_thermo("temp")),
        "total_energy_eV": float(lmp.get_thermo("etotal")),
        "atom_count": int(lmp.get_natoms()),
    }
    ids, types, xyz, _, _, _ = atom_arrays(lmp)
    result["layer_counts"] = {
        "fixed_bottom_Ag": int(np.count_nonzero((types == 4) & (xyz[:, 2] < 20.0))),
        "sink_Ag": int(np.count_nonzero((types == 4) & (xyz[:, 2] >= 20.0) & (xyz[:, 2] < 40.0))),
        "TTM_newton_Ag": int(np.count_nonzero((types == 4) & (xyz[:, 2] >= 40.0) & (xyz[:, 2] <= 200.0))),
        "mobile_Ag": int(np.count_nonzero((types == 4) & (xyz[:, 2] >= 20.0))),
        "fixed_Ti_Si_C": int(np.count_nonzero(types != 4)),
    }
    layer_ids = {
        "base_Ag_ids": ids[(types == 4) & (xyz[:, 2] < 20.0)].copy(),
        "sink_Ag_ids": ids[(types == 4) & (xyz[:, 2] >= 20.0) & (xyz[:, 2] < 40.0)].copy(),
        "newton_Ag_ids": ids[(types == 4) & (xyz[:, 2] >= 40.0) & (xyz[:, 2] <= 200.0)].copy(),
        "mobile_Ag_ids": ids[(types == 4) & (xyz[:, 2] >= 20.0)].copy(),
    }
    lmp.close()
    return result, layer_ids


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--case", choices=["B", "M3star"], required=True)
    p.add_argument("--outdir", type=Path, required=True)
    p.add_argument("--nvt-ps", type=float, default=5.0)
    p.add_argument("--nve-ps", type=float, default=0.5)
    p.add_argument("--nve-drift-tolerance", type=float, default=1e-3)
    args = p.parse_args()
    case_dir = args.outdir / args.case
    eq_path = case_dir / "eq_300K.restart"
    nve_path = case_dir / "nve_stability_end.restart"
    MPI, lammps_cls = load_lammps()
    try:
        eq, layer_ids = read_state(lammps_cls, args.case, eq_path, case_dir / "summary_eq.lammps.log")
        nve, _ = read_state(lammps_cls, args.case, nve_path, case_dir / "summary_nve.lammps.log")
        delta = nve["total_energy_eV"] - eq["total_energy_eV"]
        per_mobile = delta / max(1, eq["layer_counts"]["mobile_Ag"])
        model_report = json.loads(CASES[args.case]["report"].read_text(encoding="utf-8"))
        with (case_dir / "layer_atom_ids.npz").open("wb") as stream:
            np.savez_compressed(stream, **layer_ids)
        minimization = None
        log_file = case_dir / "equilibration.lammps.log"
        if log_file.exists():
            log = log_file.read_text(encoding="utf-8", errors="replace")
            found = re.search(r"Energy initial, next-to-last, final =\s+([-+0-9.eE]+)\s+([-+0-9.eE]+)\s+([-+0-9.eE]+)", log)
            if found:
                minimization = {"initial_energy_eV": float(found.group(1)), "final_energy_eV": float(found.group(3)), "iterations": 1000, "stopping_criterion": "max iterations"}
        passed = bool(np.isfinite(per_mobile) and abs(per_mobile) <= args.nve_drift_tolerance)
        result = {
            "case": args.case,
            "status": "PASS" if passed else "FAIL_NVE_ENERGY_DRIFT",
            "source_data": str(CASES[args.case]["data"]),
            "source_data_sha256": sha256(CASES[args.case]["data"]),
            "source_geometry_report_sha256": sha256(CASES[args.case]["report"]),
            "source_atom_count": int(model_report["atomic_model"]["Ag_atoms"] + model_report["atomic_model"]["ceramic_atoms"]),
            "equilibrium_restart": str(eq_path),
            "equilibrium_restart_sha256": sha256(eq_path),
            "equilibrium_dump": str(case_dir / "eq_300K.dump.gz"),
            "layer_atom_ids": str(case_dir / "layer_atom_ids.npz"),
            "layer_counts": eq["layer_counts"],
            "minimization": minimization,
            "NVT": {"duration_ps": args.nvt_ps, "mobile_Ag_temperature_K": eq["temperature_K"]},
            "NVE_stability": {
                "duration_ps": args.nve_ps,
                "initial_temperature_K": eq["temperature_K"],
                "final_temperature_K": nve["temperature_K"],
                "initial_total_energy_eV": eq["total_energy_eV"],
                "final_total_energy_eV": nve["total_energy_eV"],
                "energy_drift_eV": delta,
                "energy_drift_eV_per_mobile_Ag": per_mobile,
                "acceptance_limit_abs_eV_per_mobile_Ag": args.nve_drift_tolerance,
                "restart": str(nve_path),
            },
            "model_box_A": [200.0, 200.0, 300.0],
            "material_region_z_A": [0.0, 200.0],
            "limits": ["Ti/Si/C remains a rigid fixed skeleton; ceramic lattice temperature is undefined.", "Ag-skeleton interaction remains the released WCA repulsion."]
        }
        write_json(case_dir / "equilibrium_summary.json", result)
        print(json.dumps(result, indent=2, ensure_ascii=False))
        if not passed:
            raise RuntimeError(f"NVE drift exceeds tolerance: {per_mobile:.8g} eV/mobile Ag")
    finally:
        if not MPI.Is_finalized():
            MPI.Finalize()


if __name__ == "__main__":
    main()
