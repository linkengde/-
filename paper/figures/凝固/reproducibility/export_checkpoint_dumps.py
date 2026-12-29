#!/usr/bin/env python3
"""Export exact atom snapshots from already-saved LAMMPS checkpoints."""
import os
from pathlib import Path
import sys

REPO_ROOT = Path(__file__).resolve().parents[4]
RUN_ROOT = Path(os.environ.get('B_RESTART_RUN', REPO_ROOT.parent / 'B' / 'restart_run')).expanduser().resolve()
THERMAL = REPO_ROOT / 'models/real_topology_dual_md/thermal_cycle'
sys.path.insert(0, str(THERMAL))
from runtime_common import load_lammps, new_lammps  # noqa: E402


ROOT = RUN_ROOT
OUT = ROOT / 'final_analysis' / 'trajectory'
INCLUDE = REPO_ROOT / 'models/ag_ti3sic2_qsgs_1to1_finer/potential_validation/geometry_constraint_B/potential.geometry_wca_fixed_skeleton.inc'
CHECKPOINTS = [
    ('heating_off_16.861ps', ROOT / 'enhanced/checkpoints/step_000034721'),
    ('target_330K_441.345ps', ROOT / 'enhanced_cooling_dynamic_vacuum4000_autoresume_004/checkpoints/step_000883690'),
]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    _, cls = load_lammps()
    for name, checkpoint in CHECKPOINTS:
        import json
        meta = json.loads((checkpoint / 'CHECKPOINT.json').read_text())
        step = int(meta['completed_step'])
        time_ps = float(meta['time_ps'])
        dump = OUT / f'frame_{time_ps:09.3f}ps_step{step:09d}_{name}.dump.gz'
        log = ROOT / 'final_analysis' / f'export_{name}.lammps.log'
        lmp = new_lammps(cls, log)
        try:
            for command in [
                'units metal', 'atom_style atomic', 'boundary p p f', 'atom_modify sort 0 0',
                f'read_restart {(checkpoint / "lammps.restart").resolve()}',
                f'include {INCLUDE}',
                'neighbor 2.0 bin', 'neigh_modify delay 0 every 1 check yes',
                f'write_dump all custom/gz {dump} id type x y z vx vy vz modify sort id',
            ]:
                lmp.command(command)
        finally:
            lmp.close()
        print(f'{time_ps:.3f} ps step {step}: {dump}')


if __name__ == '__main__':
    main()
