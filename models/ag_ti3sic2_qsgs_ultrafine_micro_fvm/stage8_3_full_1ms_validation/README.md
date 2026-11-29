# Stage 8.3: full 1 ms micro-RVE validation

This additive package validates the 100³, 200 μm micro-RVE over the complete
1 ms matched-boundary history using the Stage 8.2 D settings:

- Newton nonlinear relative tolerance: `1e-8`.
- EW-safe PCG; first Newton PCG request floor: `1e-6`.
- 1 μs macro time step, 1000 accepted macro steps.
- Same Stage 8.1 geometry, material database, matched six-face temperatures,
  and energy residual normalization.

The runner uses the instrumented Stage 8.2 solver copy at runtime. It does not
edit the shared Stage 5–8 solver files. Results are isolated under `results/`.
The Stage 8 checkpoint cadence is ten steps. The full run is deliberately split
at 500 μs; the second segment must restore that checkpoint and verify the
temperature-derived stored enthalpy, cumulative source and boundary energy,
time, and cumulative residual against the flushed step ledger.

From the repository root:

```bash
python models/ag_ti3sic2_qsgs_ultrafine_micro_fvm/stage8_3_full_1ms_validation/run_full_1ms_validation.py
python models/ag_ti3sic2_qsgs_ultrafine_micro_fvm/stage8_3_full_1ms_validation/analyze_full_1ms_validation.py
```

The runner resumes from its own checkpoint if interrupted. The final report
uses only `PASS`, `FAIL`, or `INCOMPLETE`; short diagnostic runs cannot pass.
The calculation remains a numerical solid-state/enthalpy validation under the
archived synthetic matched boundary, not an experimental arc or welding
prediction.

The results include a per-step energy ledger, temperature history, Newton/PCG
diagnostics, the 500 μs restore audit, final NPZ field, common-time comparison,
Chinese report, machine-readable verdict, and SHA256 manifest.
