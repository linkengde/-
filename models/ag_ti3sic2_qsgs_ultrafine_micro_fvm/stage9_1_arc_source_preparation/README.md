# Stage 9.1 — real arc-source input preparation

This package prepares the measured electrical waveform and metadata intake for
the macro-to-RVE source workflow. It does not create or substitute a waveform.

## Files

- `STAGE9_1_INPUT_READINESS_CN.md`: repository inventory and missing-input decision.
- `inputs/arc_waveform_template.csv`: column header for measured, synchronized data.
- `inputs/metadata_template.json`: provenance, sensor, uncertainty, and source metadata.
- `validate_arc_waveform.py`: checks time-series quality and integrates the
  separately measured arc and contact electrical energies.

The validator never interprets `terminal_voltage_V` as arc voltage. It reports
arc electrical energy only when `arc_voltage_V` is separately populated, and
computes absorbed arc energy only when an evidence-backed `heat_partition_eta`
is supplied in the metadata. It retains signed power and does not take absolute
values or silently resample the signal.

After copying the measured file and its completed metadata into this package,
run:

```bash
python models/ag_ti3sic2_qsgs_ultrafine_micro_fvm/stage9_1_arc_source_preparation/validate_arc_waveform.py \
  --waveform path/to/measured_waveform.csv \
  --metadata path/to/experiment_metadata.json \
  --output stage9_1_waveform_audit.json
```

Passing the waveform audit alone does not calibrate a spatial arc footprint or
make the macroscopic model a validated experiment. Those inputs and their
uncertainties must be supplied and reviewed before a real-source run.
