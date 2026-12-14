# Current B / M3* atomic model release

This release preserves the two selected Ag–Ti₃SiC₂ topology models used for the equal-composition B versus M3* comparison. The `atoms.data`, `phase_field.npz`, and `geometry_report.json` files listed below are the canonical model artifacts. Heating trajectories, restart states, and TTM state files are not part of this model release.

## Canonical model files

### Nanostructure B

- Atomic coordinates: [`xrt_inspired_candidates/finer_review/B/atoms.data`](xrt_inspired_candidates/finer_review/B/atoms.data)
- QSGS phase field: [`xrt_inspired_candidates/finer_review/B/phase_field.npz`](xrt_inspired_candidates/finer_review/B/phase_field.npz)
- Geometry and composition record: [`xrt_inspired_candidates/finer_review/B/geometry_report.json`](xrt_inspired_candidates/finer_review/B/geometry_report.json)

### Microstructure M3*

- Atomic coordinates: [`equal_heat_input_100ps/matched_composition/M3_star/atoms.data`](equal_heat_input_100ps/matched_composition/M3_star/atoms.data)
- QSGS phase field: [`equal_heat_input_100ps/matched_composition/M3_star/phase_field.npz`](equal_heat_input_100ps/matched_composition/M3_star/phase_field.npz)
- Geometry and composition record: [`equal_heat_input_100ps/matched_composition/M3_star/geometry_report.json`](equal_heat_input_100ps/matched_composition/M3_star/geometry_report.json)

The unadjusted M3 candidate used to document the composition-matching step is recorded in [`xrt_inspired_candidates/micro_review/M3/geometry_report.json`](xrt_inspired_candidates/micro_review/M3/geometry_report.json). M3* retains the M3 coarse-topology growth setting and seed, while its ceramic voxel fraction was adjusted until the atomized Ag/Ti₃SiC₂ mass ratio matched B within 0.5%.

The candidate sweeps and the six-step M3* mass-ratio search history are preserved in [`xrt_inspired_candidates/finer_review/catalogue.json`](xrt_inspired_candidates/finer_review/catalogue.json), [`xrt_inspired_candidates/micro_review/catalogue.json`](xrt_inspired_candidates/micro_review/catalogue.json), and `equal_heat_input_100ps/matched_composition/M3_star_attempt_1..6/geometry_report.json`.

## Reproduce the selected pair in another workspace

From a fresh clone of this branch, run the following from the repository root (Python 3.12):

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r models/real_topology_dual_md/requirements-model-repro.txt
python models/real_topology_dual_md/reproduce_selected_models.py --output /tmp/ag-b-m3star-reproduced
```

The script deterministically grows the selected 64³ QSGS phase fields, atomizes Ti₃SiC₂ from the tracked CIF and Ag on an FCC lattice, and writes `atoms.data`, `phase_field.npz`, and `geometry_report.json` for each model. It checks two-phase spanning connectivity, matches M3*'s Ag/Ti₃SiC₂ mass ratio to B within 0.5%, and compares the regenerated coordinates and phase arrays with the canonical files in this repository. The output path must not already exist. The script does not run MD, heat the models, or modify the released models or historical simulations.

To start from the uploaded GitHub branch:

```bash
git clone --branch codex/b-m3-equal-heat-input-100ps https://github.com/linkengde/- b-m3-reproduction
cd b-m3-reproduction
```

Then run the environment setup and reproduction commands above. Tested package versions are pinned in [`requirements-model-repro.txt`](requirements-model-repro.txt).

## Model parameters and checks

| Property | B | M3* |
|---|---:|---:|
| Material region | 200 × 200 × 200 Å | 200 × 200 × 200 Å |
| Atom-coordinate box | 200 × 200 × 300 Å | 200 × 200 × 300 Å |
| QSGS grid | 64 × 64 × 64 | 64 × 64 × 64 |
| Ceramic seed probability | 0.012 | 0.0025 |
| Random seed | 20261203 | 20261203 |
| Ceramic voxel fraction | 52.9068% | 56.8134% |
| Interface area density | 0.2590 Å⁻¹ | 0.1713 Å⁻¹ |
| Ag atoms | 138,762 | 148,780 |
| Ti₃SiC₂ atoms | 355,668 | 381,450 |
| Ag/Ti₃SiC₂ mass ratio | 1.290214 | 1.289861 |
| Estimated unoccupied volume | 17.47% | 11.50% |
| Ag and ceramic voxel phases | Both span x/y/z; largest component fraction 1.0 | Both span x/y/z; largest component fraction 1.0 |

The target is a matched-composition topology comparison. The pair does not have identical Ag counts or identical unoccupied-volume estimates; those values are reported above and must remain part of interpretation. The 20 nm material window is a scaled topology representative, not a literal micrometer-sized MD domain or a direct reconstruction of the measured XRT volume.

## Modeling method and source

The method description is [`XRT_QSGS_MODEL_METHOD.md`](XRT_QSGS_MODEL_METHOD.md). The corresponding implementation files are:

- [`build.py`](build.py): shared crystal placement, phase-distance, connectivity, and atomization helpers.
- [`build_xrt_candidates.py`](build_xrt_candidates.py): QSGS growth, phase metrics, Ag/Ti₃SiC₂ atomic filling, clearance and connectivity checks.
- [`build_finer_review_variants.py`](build_finer_review_variants.py): fine/ultrafine and micro candidate sweeps and selection records.
- [`equal_heat_input_100ps/build_matched_composition.py`](equal_heat_input_100ps/build_matched_composition.py): M3* composition adjustment to match B's atomized mass ratio.
- [`topology_regions.py`](topology_regions.py): optional centerline, branch-node, transition-zone, and channel-region labels.

The atomization uses the repository's Ti₃SiC₂ CIF and FCC Ag lattice (a = 4.09 Å), a 2.25 Å Ag-to-ceramic clearance, and phase-specific connectivity filters. The geometric phase field has x/y periodicity and open z surfaces. The released model is a fixed Ti/Si/C skeleton with the existing Ag–skeleton WCA interaction for the MD studies; it does not model ceramic lattice heat conduction or chemical wetting at the interface.

The candidate-generation scripts rely on the shared source in `models/ag_ti3sic2_qsgs_1to1_finer/build_model.py` and its Ti₃SiC₂ CIF input. Preserve those files when reproducing the generation pipeline.

## Integrity

`MODEL_RELEASE_SHA256SUMS.txt` lists SHA-256 checksums for the six canonical model files. The reports and checksums allow the uploaded coordinate and phase-field artifacts to be checked independently.
