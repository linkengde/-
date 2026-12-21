#!/usr/bin/env python3
"""Minimize and independently prepare new 300 K states for B and M3*."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from runtime_common import (
    CASES,
    DT_PS,
    MODEL_DIR,
    atom_arrays,
    lammps_common_commands,
    load_lammps,
    new_lammps,
    sha256,
    write_json,
)


def prepare_case(case: str, root_out: Path, nvt_ps: float, nve_ps: float, drift_tol: float, MPI, lammps_cls):
    out = root_out / case
    out.mkdir(parents=True, exist_ok=False)
    data_path = CASES[case]["data"]
    report_path = CASES[case]["report"]
    log_path = out / "equilibration.lammps.log"
    lmp = new_lammps(lammps_cls, log_path)
    lammps_common_commands(lmp, "read_data", data_path)
    for command in [
        "thermo 1000",
        "compute Tmobile mobile_Ag temp",
        "thermo_style custom step c_Tmobile pe ke etotal",
        "thermo_modify temp Tmobile lost error flush yes",
        "min_style fire",
        "minimize 1.0e-8 1.0e-8 1000 10000",
        f"velocity mobile_Ag create 300.0 {CASES[case]['seed']} mom yes rot no dist gaussian",
        "fix equilibrate mobile_Ag nvt temp 300.0 300.0 0.1",
    ]:
        lmp.command(command)
    nvt_steps = int(round(nvt_ps / DT_PS))
    if nvt_steps <= 0:
        raise ValueError("NVT duration must be positive")
    lmp.command(f"run {nvt_steps}")
    lmp.command("unfix equilibrate")
    lmp.command("reset_timestep 0")
    lmp.command("run 0 pre no post no")
    t300 = float(lmp.get_thermo("temp"))
    eq_energy = float(lmp.get_thermo("etotal"))
    eq_restart = out / "eq_300K.restart"
    lmp.command(f"write_restart {eq_restart}")
    eq_dump = out / "eq_300K.dump.gz"
    lmp.command(
        f"write_dump all custom/gz {eq_dump} id type x y z vx vy vz modify sort id"
    )
    ids, types, xyz, velocities, _, _ = atom_arrays(lmp)
    base_ids = ids[(types == 4) & (xyz[:, 2] < 20.0)]
    sink_ids = ids[(types == 4) & (xyz[:, 2] >= 20.0) & (xyz[:, 2] < 40.0)]
    newton_ids = ids[(types == 4) & (xyz[:, 2] >= 40.0) & (xyz[:, 2] <= 200.0)]
    mobile_ids = ids[(types == 4) & (xyz[:, 2] >= 20.0)]
    fixed_ceramic_count = int(np.count_nonzero(types != 4))
    lmp.close()

    nve_steps = int(round(nve_ps / DT_PS))
    if nve_steps <= 0:
        raise ValueError("NVE duration must be positive")
    check_log = out / "nve_stability.lammps.log"
    check = new_lammps(lammps_cls, check_log)
    lammps_common_commands(check, "read_restart", eq_restart)
    check.command("thermo 100")
    check.command("compute Tmobile mobile_Ag temp")
    check.command("thermo_style custom step c_Tmobile pe ke etotal")
    check.command("thermo_modify temp Tmobile lost error flush yes")
    check.command("fix nve_stability mobile_Ag nve")
    check.command("run 0 pre no post no")
    nve_e0 = float(check.get_thermo("etotal"))
    nve_t0 = float(check.get_thermo("temp"))
    check.command(f"run {nve_steps}")
    check.command("run 0 pre no post no")
    nve_e1 = float(check.get_thermo("etotal"))
    nve_t1 = float(check.get_thermo("temp"))
    nmobile = int(len(mobile_ids))
    delta = nve_e1 - nve_e0
    drift_per_atom = delta / max(nmobile, 1)
    nve_restart = out / "nve_stability_end.restart"
    check.command(f"write_restart {nve_restart}")
    check.close()

    layers_path = out / "layer_atom_ids.npz"
    with layers_path.open("wb") as stream:
        np.savez_compressed(
            stream,
            base_Ag_ids=base_ids,
            sink_Ag_ids=sink_ids,
            newton_Ag_ids=newton_ids,
            mobile_Ag_ids=mobile_ids,
        )

    nve_pass = bool(math.isfinite(drift_per_atom) and abs(drift_per_atom) <= drift_tol)
    report = json.loads(report_path.read_text(encoding="utf-8"))
    result = {
        "case": case,
        "status": "PASS" if nve_pass else "FAIL_NVE_ENERGY_DRIFT",
        "source_model": str(data_path.relative_to(MODEL_DIR.parents[0])) if data_path.is_relative_to(MODEL_DIR.parents[0]) else str(data_path),
        "source_data_sha256": sha256(data_path),
        "source_geometry_report_sha256": sha256(report_path),
        "source_atom_count": int(report["atomic_model"]["Ag_atoms"] + report["atomic_model"]["ceramic_atoms"]),
        "new_restart": str(eq_restart),
        "new_restart_sha256": sha256(eq_restart),
        "new_equilibrium_dump": str(eq_dump),
        "layer_atom_ids": str(layers_path),
        "layer_counts": {
            "fixed_bottom_Ag": int(len(base_ids)),
            "langevin_sink_Ag": int(len(sink_ids)),
            "TTM_newton_Ag": int(len(newton_ids)),
            "mobile_Ag": int(len(mobile_ids)),
            "fixed_Ti_Si_C": fixed_ceramic_count,
        },
        "minimized_nvt": {
            "minimized_energy_eV": eq_energy,
            "nvt_duration_ps": nvt_steps * DT_PS,
            "mobile_Ag_temperature_at_end_K": t300,
            "temperature_target_K": 300.0,
            "nvt_thermostat_damping_ps": 0.1,
        },
        "nve_stability": {
            "duration_ps": nve_steps * DT_PS,
            "initial_mobile_Ag_temperature_K": nve_t0,
            "final_mobile_Ag_temperature_K": nve_t1,
            "initial_total_energy_eV": nve_e0,
            "final_total_energy_eV": nve_e1,
            "energy_drift_eV": delta,
            "energy_drift_eV_per_mobile_Ag": drift_per_atom,
            "acceptance_limit_abs_eV_per_mobile_Ag": drift_tol,
            "restart_after_validation": str(nve_restart),
        },
        "model_box_A": [200.0, 200.0, 300.0],
        "material_region_z_A": [0.0, 200.0],
        "potential_include": str(MODEL_DIR / "potential_validation/geometry_constraint_B/potential.geometry_wca_fixed_skeleton.inc"),
        "limitations": [
            "Ti/Si/C skeleton remains fully fixed; its lattice temperature is not a dynamical observable in this potential setup.",
            "Ag-skeleton interaction remains the released WCA geometric repulsion; no flexible ceramic or chemical interface potential was added.",
        ],
    }
    write_json(out / "equilibrium_summary.json", result)
    print(json.dumps(result, indent=2, ensure_ascii=False), flush=True)
    if not nve_pass:
        raise RuntimeError(f"{case} failed the NVE energy-drift check: {drift_per_atom:.6g} eV/mobile Ag")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--case", choices=["B", "M3star", "all"], default="all")
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--nvt-ps", type=float, default=5.0)
    parser.add_argument("--nve-ps", type=float, default=0.5)
    parser.add_argument("--nve-drift-tolerance", type=float, default=1.0e-3, help="absolute eV per mobile Ag atom")
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    MPI, lammps_cls = load_lammps()
    cases = list(CASES) if args.case == "all" else [args.case]
    try:
        for case in cases:
            prepare_case(case, args.outdir, args.nvt_ps, args.nve_ps, args.nve_drift_tolerance, MPI, lammps_cls)
    finally:
        if not MPI.Is_finalized():
            MPI.Finalize()


if __name__ == "__main__":
    main()
