# Stage 7 results — local macro refinement and RVE thermal handoff

## Scope

All results below use an arbitrary 10 W truncated-Gaussian surface heat input on the existing numerical test cylinder (3 mm radius × 6 mm height). No arc current, voltage, radius, efficiency, pressure, or contact experiment was used. The macro closure is the existing 70/30 Ag/Ti₃SiC₂ `ultrafine_10um` effective-conductivity table with ideal interface resistance. The calculation includes conduction and enthalpy storage only.

Stage 5/6 solver source, material tables, checkpoints, and reports were left unchanged. New code and results are isolated in `stage7_macro_grid_rve/`.

## Macro peak-temperature grid check

The local patch is refined around the source and top 0.5 mm, with graded transitions and a shared 0.15 mm far-field mesh. The Gaussian source radius is an exact radial face on all three grids.

| Grid | Cells | Wall time | Peak RSS | Final Tmax | T99 | T99.9 | Fixed hotspot mean |
|---|---:|---:|---:|---:|---:|---:|---:|
| Coarse, 30 × 12.5 µm local steps | 3,854 | 40.5 s | 55.6 MiB | 332.429 K | 300.329 K | 305.081 K | 308.912 K |
| Mid, 15 × 6.25 µm | 9,796 | 75.7 s | 69.9 MiB | 333.174 K | 300.328 K | 305.093 K | 308.912 K |
| Fine, 7.5 × 3.125 µm | 29,046 | 217.0 s | 114.2 MiB | 333.523 K | 300.328 K | 305.101 K | 308.912 K |

The source integrates to 10 W on every grid. Maximum normalized energy residuals are (5.70\times10^{-11}), (1.35\times10^{-10}), and (4.85\times10^{-10}), respectively.

The required fine-vs-mid peak difference is 0.350 K, or **1.043% of the fine-grid temperature rise above 300 K**. This passes the 3% criterion. T99 differs by (6.69\times10^{-5}) K, T99.9 by 0.00835 K, and fixed-hotspot mean by (1.42\times10^{-5}) K. These are auxiliary indicators; Tmax was the acceptance gate.

## Macro-to-RVE handoff

At the same physical center (r=0.30) mm, (z=5.80) mm, the fine macro solution was area-averaged onto the six faces of both RVE sizes. Temperature was applied as the active Dirichlet boundary; inward heat flux was retained separately as a diagnostic. The native 200 µm face temperatures were archived but not applied to the micro-scale case.

The mapping first passed a homogeneous 32³ 70/30 check over 1 ms. Final Tmax/Tmin were 307.087/306.814 K, and the final cumulative normalized energy residual was (1.99\times10^{-8}). The maximum intermediate normalized residual was 0.336% while the accumulated energy was still extremely small; the final cumulative balance is the stated gate.

A 100³ temporal sensitivity check compared the first 10 µs as ten 1 µs steps versus one linearly interpolated 10 µs step:

| RVE | Maximum temperature difference | Final normalized energy residual, 1 µs | Final normalized energy residual, 10 µs |
|---|---:|---:|---:|
| 10 µm | (1.32\times10^{-6}) K | (1.97\times10^{-6}) | (3.04\times10^{-8}) |
| 200 µm | (3.52\times10^{-5}) K | (1.73\times10^{-6}) | (5.07\times10^{-8}) |

The full paired runs therefore used a 10 µs local interval, linearly interpolating the macro history saved at 1 µs. **This sensitivity result covers only the initial smooth 10 µs, not a full-history time-step convergence study.**

The two 150³ seed-1105 geometries were conservatively remapped to 100³; the Ag fraction remained 70%. Both received identical six-face temperatures from the 10 µm macro face history and were advanced through 1 ms.

| Local RVE | Final Tmax | T99 | T99.9 | Ag-weighted liquid fraction | Final cumulative energy error | Wall time |
|---|---:|---:|---:|---:|---:|---:|
| 10 µm | 307.090855 K | 307.086762 K | 307.090146 K | 0 | (1.53\times10^{-9}) | 469.2 s |
| 200 µm | 307.090401 K | 307.083942 K | 307.089157 K | 0 | (3.91\times10^{-9}) | 212.9 s |

The connected molten-Ag pool volume is zero in both. An ideal-contact harmonic-conductivity interface-flux proxy was also computed: mean values were (3.36\times10^6) W/m² and (1.80\times10^5) W/m² for the 10 µm and 200 µm RVEs. This proxy depends on physical cell spacing and the 0.5 phase-label threshold; it is not a calibrated interface law or a melt-pool result.

## Stage 7 disposition

- **Macro Tmax grid criterion: PASS** for this 10 W numerical boundary case.
- **Homogeneous macro-to-RVE temperature handoff: PASS** on the final cumulative energy balance.
- **Matched 10 µm / 200 µm solid-state conduction comparison: COMPLETE** with final cumulative normalized energy error below (10^{-4}) in both cases.
- **RVE full-history temporal convergence: NOT ESTABLISHED.** Only the first 10 µs was compared at 1 µs and 10 µs resolution.
- **Melting, flow, and real arc welding: NOT TESTED.** The numerical 10 W case never approaches the Ag melting range, and there is no experimental arc calibration.

Primary machine-readable records are `results/macro_local_refinement/stage7_macro_summary.json`, `homogeneous_mapping/homogeneous_mapping_summary.json`, `rve_time_resolution_check.json`, and `matched_rve_pair/matched_rve_pair_summary.json`.
