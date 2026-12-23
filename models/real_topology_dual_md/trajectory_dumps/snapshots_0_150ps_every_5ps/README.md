# Selected LAMMPS dump snapshots (0–150 ps, every 5 ps)

This folder contains unchanged gzip-compressed LAMMPS dumps for both models at 5, 10, ..., 150 ps. The later snapshots cover the subsequent surface-ejection/sputter period.

There is no separate 0 ps dump in the source trajectory. The initial 0 ps structures are already stored in the repository at the `atoms.data` paths listed in `manifest.csv`.

Each dump header was checked against the checkpoint step offset plus 2000 LAMMPS steps per ps. `manifest.csv` records model, time, repository path, timestep, atom count, byte size, and SHA-256. The `.dump.gz` contents are copied without editing.
