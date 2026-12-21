# B / M3* heating and cooling workflow

This directory adds equilibration and an exploratory heat / cool driver on the released static B and M3* `atoms.data` files. It does not rewrite the canonical structures or use the historical heat checkpoints.

## Layers and retained model

- Ti / Si / C types 1–3 remain fully fixed.
- Ag below z = 20 Å remains fixed.
- Ag from z = 20–40 Å is the new 300 K Langevin sink layer (`damping = 1 ps`).
- Ag from z = 40–200 Å is the existing Newton / Python TTM layer.
- One LAMMPS NVE fix integrates mobile Ag. Langevin applies forces only to its sink group; TTM updates Newton-layer velocities by the existing conservative energy handoff.
- The released Ag EAM plus Ag–skeleton WCA include and the 0.5 fs time step are retained. The Gaussian source remains 5 eV/(ps Å²), R = 30 Å and skin depth = 20 Å.

The preparation script uses a 1,000-iteration FIRE minimization cap. Check each LAMMPS log's `Stopping criterion` line: the current B and M3* runs reached that cap before the requested force tolerance, then completed the 300 K NVT and NVE checks. Their NVE stability results describe the equilibrated states, not fully converged static minima.

The ceramic atoms are fixed, so their local lattice temperature is undefined. The included potential is the released rigid-scaffold exploratory setup: it does not describe flexible Ti₃SiC₂ phonon conduction or a chemical Ag / ceramic interface. The TTM solver is the repository's Python Ag-only reference implementation, with a static initial atom-to-grid map.

## Prepare new 300 K states

Run from the repository root with Python 3.12, NumPy, SciPy, the LAMMPS Python wheel and an MPI runtime compatible with that wheel. The reference TTM driver is serial at the MPI level; use one MPI rank with OpenMP threads.

```bash
python models/real_topology_dual_md/thermal_cycle/prepare_300k.py \
  --case all --outdir /workspace/ag_b_m3_thermal_cycle_run \
  --nvt-ps 5 --nve-ps 0.5
```

Each case writes `eq_300K.restart`, an OVITO-readable `eq_300K.dump.gz`, layer ID lists, a short NVE restart and `equilibrium_summary.json`. A case fails if absolute NVE energy drift exceeds 1e-3 eV per mobile Ag atom.

## Validate the B heat / sink switch

```bash
python models/real_topology_dual_md/thermal_cycle/run_ttm_cycle.py \
  --case B --equilibrium-restart /workspace/ag_b_m3_thermal_cycle_run/B/eq_300K.restart \
  --mode cold-test --test-ps 0.1 --output-ps 0.05 \
  --outdir /workspace/ag_b_m3_thermal_cycle_run/B/no_source_test

python models/real_topology_dual_md/thermal_cycle/run_ttm_cycle.py \
  --case B --equilibrium-restart /workspace/ag_b_m3_thermal_cycle_run/B/eq_300K.restart \
  --mode switch-test --switch-on-ps 0.1 --switch-cool-ps 0.1 --output-ps 0.05 \
  --outdir /workspace/ag_b_m3_thermal_cycle_run/B/source_switch_test
```

The switch test turns the Gaussian source off early by schedule; it does not wait for 1600 K. The `target` mode uses a 1 ps moving average of source-weighted Ag lattice temperature and then keeps the sink / TTM coupling active for 350 ps. `scheduled` applies a heat-on duration discovered with B to M3*.

Every TTM run writes a 1 ps metrics CSV by default, compressed OVITO dump frames, energy ledger fields, and paired LAMMPS / complete TTM checkpoints. `time_ps` is measured from the equilibrium restart, so minimization iteration numbers do not count as physical time. `--output-ps` and `--checkpoint-ps` can be shortened for tests. Checkpoint restore uses `--resume-checkpoint <checkpoint-directory>` and the same model case / mode.

The LAMMPS `fix langevin tally yes` scalar is retained as a raw column. A 100-step NVE + Langevin control on the B restart gave a raw tally about twice the measured total-energy change; the ledger therefore counts half of that raw tally as energy removed by the sink. The energy-balance residual is `Δ(E_MD + E_e) − E_source + E_sink_removed`.

LAMMPS does not preserve the Langevin random-number stream in this checkpoint path. On resume, the driver derives a fresh Langevin seed from the saved MD step. Atomic state, TTM fields, atom-grid mapping, moving-average window and cumulative energy accounts are restored from the paired checkpoint files.

## Structural estimates

After a trajectory run, compute the Ag baseline-relative non-FCC estimate with OVITO PTM:

```bash
python models/real_topology_dual_md/thermal_cycle/postprocess_ovito_ptm.py \
  --equilibrium-dump /workspace/ag_b_m3_thermal_cycle_run/B/eq_300K.dump.gz \
  --trajectory-dir /workspace/ag_b_m3_thermal_cycle_run/B/source_switch_test/trajectory \
  --metrics /workspace/ag_b_m3_thermal_cycle_run/B/source_switch_test/metrics.csv \
  --output /workspace/ag_b_m3_thermal_cycle_run/B/source_switch_test/ptm_summary.csv
```

`Ag_melt_fraction_est` is a structural disorder proxy relative to the 300 K PTM baseline, not a direct thermodynamic phase fraction. The spray count uses the explicit screen z > 210 Å, upward velocity, and nearest Ag distance > 8 Å.
