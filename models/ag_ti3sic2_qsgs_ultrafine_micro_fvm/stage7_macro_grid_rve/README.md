# Stage 7 — Macro peak-temperature convergence and macro-to-RVE mapping

This package is additive. It does not edit the Stage 5/6 solvers, checkpoints, reports, or material tables.

## Scope

The macro model is a nonuniform, axisymmetric (r-z) enthalpy FVM on the same 3 mm radius by 6 mm height test domain. A 10 W truncated Gaussian surface heat flux is used only as a numerical load. It is not a measured arc input. The existing three-seed, 70/30 `ultrafine_10um` effective-conductivity table closes the macro model.

The mesh is refined around the 0.6 mm source radius and the top 0.5 mm, then graded to a shared 0.15 mm far-field spacing. No whole-domain 384×768 grid is used. The three grids contain approximately 3.9k, 9.8k, and 29.0k axisymmetric cells.

The macro field is sampled at the same physical center ((r,z)=(0.30,5.80)) mm. Temperature and inward normal heat flux are area-averaged over all six faces of 10 µm and 200 µm cubic RVEs. The controlled scale comparison applies the *same six 10 µm face-temperature histories* to both geometries. The mapped heat flux and the 200 µm native face averages remain diagnostics; they are not applied at the same time as temperature.

## Commands

Run from `/workspace/-/models/ag_ti3sic2_qsgs_ultrafine_micro_fvm`:

```bash
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MPLCONFIGDIR=/tmp/stage7-mplconfig XDG_CACHE_HOME=/tmp/stage7-cache
mkdir -p "$MPLCONFIGDIR" "$XDG_CACHE_HOME/fontconfig"
python -m unittest stage7_macro_grid_rve.test_stage7 -v
python stage7_macro_grid_rve/run_stage7_macro.py
PYTHONPATH=/tmp/solver-opt-deps NUMBA_NUM_THREADS=4 \
  python stage7_macro_grid_rve/run_stage7_homogeneous_mapping.py
PYTHONPATH=/tmp/solver-opt-deps NUMBA_NUM_THREADS=4 \
  python stage7_macro_grid_rve/check_stage7_rve_time_resolution.py
PYTHONPATH=/tmp/solver-opt-deps NUMBA_NUM_THREADS=4 \
  python stage7_macro_grid_rve/run_stage7_rve_pair.py
python stage7_macro_grid_rve/plot_stage7_results.py
```

The macro driver writes atomic checkpoints every 100 steps; the paired-RVE driver writes every 10 local steps. Both resume when rerun with unchanged inputs. `--max-steps N` is available for short workflow checks; those outputs are labeled incomplete and must not be treated as full-pulse results.

The macro history is saved at 1 µs intervals. Local 100³ RVE simulations use the default 10 µs interval (`--macro-stride-us 10`) after a 100³ two-phase startup check found a maximum difference below (3.6\times10^{-5}) K between one 10 µs step and ten 1 µs steps. That sensitivity check covered only the first smooth 10 µs of the macro history; it does not establish full-history temporal convergence. Use `--macro-stride-us 1` for the 1 µs local replay when the additional CPU time is acceptable.

## Validation gates

- The nonuniform macro solver must reproduce a manufactured linear (T(z)) field and integrate the truncated Gaussian source to its requested power.
- The 1 ms macro run reports (T_\max), volume-weighted (T_{99}), (T_{99.9}), and mean temperature in a fixed physical hotspot. The required peak gate compares the final two grids: 
  
  [
  |T_{\max,fine}-T_{\max,mid}|/(T_{\max,fine}-300\,K)<3\%.
  ]

  Percentiles and hotspot mean are auxiliary diagnostics, never replacements for the (T_\max) gate.
- First run the uniform 70/30 homogeneous-RVE mapping check. Then run the two QGS geometries with the same mapped Dirichlet history, recording temperature statistics, Ag liquid fraction, six-connected liquid pool size, interface-flux proxy, and cumulative energy balance.
- Local comparisons use conservative 150³→100³ geometry remapping and retain the 70% Ag volume fraction. The local thermal model uses the Stage 5 Pankratz v2 candidate enthalpy model and the Stage 4 Numba/EW-safe solver. It does not include melt flow.
- Interface flux is an ideal-contact harmonic-conductivity estimate across neighboring cells whose remapped Ag fraction crosses 0.5. It is not a measured interfacial constitutive law.

## Current result

See `STAGE7_REPORT.md` and `results/macro_local_refinement/stage7_macro_summary.json`, `homogeneous_mapping/homogeneous_mapping_summary.json`, `rve_time_resolution_check.json`, and `matched_rve_pair/matched_rve_pair_summary.json` for the completed run. The macro (T_\max) gate passed for the numerical 10 W input. No statement about real arc melting, melt-pool flow, or welding propensity follows from this benchmark.

Three-dimensional views are in `results/figures/`: macro temperature cut plane and top surface, the two QGS skeletons, and matched local RVE temperature slices.
