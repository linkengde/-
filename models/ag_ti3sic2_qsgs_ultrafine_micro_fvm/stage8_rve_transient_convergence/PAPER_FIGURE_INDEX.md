# Stage 8论文图件目录

图件统一输出为PNG，标注模型真实物理边长、物理单位或计算时间。它们展示的是固态温度与热流结果，没有熔池或液体流动结果。颜色范围需结合图内色标读取。

| 图号 | 文件 | 内容 |
|---:|---|---|
| 1 | `results/paper_figures/fig01_three_dimensional_two_phase_geometries.png` | 超细10 μm与微米200 μm两相三维RVE点云；Ag 70 vol%、Ti₃SiC₂ 30 vol%；150³源保守映射至100³，点云为显示抽样。 |
| 2 | `results/paper_figures/fig02_native_1ms_temperature_snapshots.png` | 各自原生六面温度边界下，0、0.25、0.5、0.75、1 ms中平面温度快照。 |
| 3 | `results/paper_figures/fig03_ag_ti3sic2_mean_temperature.png` | 原生边界下Ag、Ti₃SiC₂体积加权均温与固定物理区域平均温度。 |
| 4 | `results/paper_figures/fig04_tmax_t99_t999_evolution.png` | 原生边界下Tmax、T99和T99.9历史。 |
| 5 | `results/paper_figures/fig05_final_three_dimensional_temperature_slices.png` | 1 ms三正交切片构成的三维温度场视图。 |
| 6 | `results/paper_figures/fig06_three_dimensional_heat_flow_paths.png` | 从q=−k∇T得到的三维热流方向线，仅作固态热传导可视诊断，不代表流体轨迹。 |
| 7 | `results/paper_figures/fig07_local_temperature_gradient.png` | 原生边界下1 ms中平面局部温度梯度幅值。 |
| 8 | `results/paper_figures/fig08_interface_flux_and_resistance_sensitivity.png` | R=0界面通量统计和冻结温度场热阻敏感性。 |
| 9 | `results/paper_figures/fig09_matched_vs_native_boundary_scale_comparison.png` | 共同边界与各自原生边界的宏观六面温度及RVE Tmax响应对照。 |
| 10 | `results/paper_figures/fig10_full_history_timestep_convergence.png` | 完整1 ms历史10、5、2.5 μs双尺度对比；1 μs曲线用于微米模型。 |
| 11 | `results/paper_figures/fig11_150_to_100_geometry_remap.png` | 150³源与100³目标的几何重映射统计对照。 |
| 12 | `results/paper_figures/fig12_ag_local_temperature.png` | 1 ms原生边界下Ag相局部温度中平面；Ag显示阈值为体积分数≥0.5。 |

图12补充显示Ag相内部局部温度，避免只从全域或相平均温度推断局部响应。图件可直接用于审阅；论文定稿仍需按期刊要求统一字体、分辨率、色标和统计口径。
