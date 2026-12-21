"""Shared paths and LAMMPS setup for the B/M3* thermal-cycle runs."""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
from typing import Iterable

import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[3]
DUAL_MD_DIR = REPO_ROOT / "models" / "real_topology_dual_md"
MODEL_DIR = REPO_ROOT / "models" / "ag_ti3sic2_qsgs_1to1_finer"
POTENTIAL_INCLUDE = (
    MODEL_DIR
    / "potential_validation"
    / "geometry_constraint_B"
    / "potential.geometry_wca_fixed_skeleton.inc"
)
TTM_PARAMETERS = MODEL_DIR / "ttm_data" / "Ag_TTM_hybrid_figure_fit_300_20000K.csv"
DT_PS = 0.0005
MATERIAL_Z_HI_A = 200.0
LAYER_FIXED_Z_HI_A = 20.0
LAYER_SINK_Z_HI_A = 40.0

CASES = {
    "B": {
        "data": DUAL_MD_DIR / "xrt_inspired_candidates" / "finer_review" / "B" / "atoms.data",
        "report": DUAL_MD_DIR / "xrt_inspired_candidates" / "finer_review" / "B" / "geometry_report.json",
        "seed": 190427,
    },
    "M3star": {
        "data": DUAL_MD_DIR / "equal_heat_input_100ps" / "matched_composition" / "M3_star" / "atoms.data",
        "report": DUAL_MD_DIR / "equal_heat_input_100ps" / "matched_composition" / "M3_star" / "geometry_report.json",
        "seed": 190429,
    },
}


def sha256(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_lammps():
    """Import the installed Python LAMMPS and MPI modules after env setup."""
    import sys

    sys.path.insert(0, str(MODEL_DIR))
    from mpi4py import MPI
    from lammps import lammps

    if MPI.COMM_WORLD.Get_size() != 1:
        raise RuntimeError(
            "The Python TTM reference is serial; launch one MPI rank and use OpenMP threads."
        )
    return MPI, lammps


def new_lammps(lammps_cls, log_path: str | Path):
    os.chdir(MODEL_DIR)
    from mpi4py import MPI

    args = ["-screen", "none", "-log", str(log_path), "-sf", "omp"]
    return lammps_cls(cmdargs=args, comm=MPI.COMM_WORLD)


def lammps_common_commands(lmp, source: str, path: str | Path) -> None:
    source_path = Path(path).resolve()
    commands = [
        "units metal",
        "atom_style atomic",
        "boundary p p f",
        "atom_modify sort 0 0",
        f"{source} {source_path}",
        f"include {POTENTIAL_INCLUDE}",
        "neighbor 2.0 bin",
        "neigh_modify delay 0 every 1 check yes",
        "region r_fixed block INF INF INF INF 0.0 20.0 units box",
        "region r_sink block INF INF INF INF 20.0 40.0 units box",
        "region r_newton block INF INF INF INF 40.0 200.0 units box",
        "group Ag type 4",
        "group skeleton type 1 2 3",
        "group fixed_z region r_fixed",
        "group base_Ag intersect Ag fixed_z",
        "group sink_z region r_sink",
        "group sink_Ag intersect Ag sink_z",
        "group newton_z region r_newton",
        "group newton_Ag intersect Ag newton_z",
        "group mobile_Ag subtract Ag base_Ag",
        "fix freeze_skeleton skeleton setforce 0.0 0.0 0.0",
        "fix freeze_base base_Ag setforce 0.0 0.0 0.0",
        "mass 4 107.8682",
        f"timestep {DT_PS:.9f}",
    ]
    for command in commands:
        lmp.command(command)


def atom_arrays(lmp):
    nlocal = int(lmp.extract_setting("nlocal"))
    ids = np.asarray(lmp.numpy.extract_atom("id")[:nlocal], dtype=np.int64)
    types = np.asarray(lmp.numpy.extract_atom("type")[:nlocal], dtype=np.int32)
    x = lmp.numpy.extract_atom("x")[:nlocal]
    v = lmp.numpy.extract_atom("v")[:nlocal]
    f = lmp.numpy.extract_atom("f")[:nlocal]
    id_to_idx = {int(atom_id): index for index, atom_id in enumerate(ids)}
    return ids, types, x, v, f, id_to_idx


def groups_from_arrays(ids, types, xyz):
    is_ag = types == 4
    base = ids[is_ag & (xyz[:, 2] < LAYER_FIXED_Z_HI_A)]
    sink = ids[is_ag & (xyz[:, 2] >= LAYER_FIXED_Z_HI_A) & (xyz[:, 2] < LAYER_SINK_Z_HI_A)]
    newton = ids[is_ag & (xyz[:, 2] >= LAYER_SINK_Z_HI_A) & (xyz[:, 2] <= MATERIAL_Z_HI_A)]
    mobile = ids[is_ag & (xyz[:, 2] >= LAYER_FIXED_Z_HI_A)]
    return base, sink, newton, mobile


def write_json(path: str | Path, value) -> None:
    Path(path).write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def write_lammps_group_by_ids(lmp, name: str, atom_ids: Iterable[int], chunk_size: int = 2000) -> None:
    """Create an exact group by issuing bounded ID-list commands."""
    values = [int(value) for value in atom_ids]
    if not values:
        lmp.command(f"group {name} empty")
        return
    first = True
    chunk_names = []
    for index in range(0, len(values), chunk_size):
        group = f"{name}_part_{index // chunk_size}"
        ids = " ".join(str(value) for value in values[index : index + chunk_size])
        lmp.command(f"group {group} id {ids}")
        chunk_names.append(group)
        first = False
    if len(chunk_names) == 1:
        lmp.command(f"group {name} union {chunk_names[0]}")
    else:
        lmp.command(f"group {name} union " + " ".join(chunk_names))


def configure_restart_groups(lmp, base_ids, sink_ids):
    """Recreate frozen-base and Langevin-sink memberships after read_restart."""
    write_lammps_group_by_ids(lmp, "base_Ag", base_ids)
    write_lammps_group_by_ids(lmp, "sink_Ag", sink_ids)
    for command in [
        "group mobile_Ag subtract Ag base_Ag",
        "fix freeze_skeleton skeleton setforce 0.0 0.0 0.0",
        "fix freeze_base base_Ag setforce 0.0 0.0 0.0",
        f"timestep {DT_PS:.9f}",
    ]:
        lmp.command(command)
