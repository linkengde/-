# Ag–Ti3SiC2 纳米与微米模型汇报

两套模型的材料区均为 20 × 20 × 20 nm。微米模型是基于微米形貌特征的假设拓扑。固定骨架在模拟中约束 Ag 的运动。

[:octocat: 0–40 ps 总图](heating_snapshots/heating_0_40ps_nano_micro_rows_clear.png) · [:octocat: 0–15 ps 细节图](heating_snapshots/heating_0_40ps_detail_0_15ps.png) · [:octocat: 20–40 ps 细节图](heating_snapshots/heating_0_40ps_detail_20_40ps.png)

| 汇报页 | 图和数据 | 讲解要点 |
| --- | --- | --- |
| 1. 初始结构 | [纳米骨架](../../nano_model/topology_network.png) · [微米骨架](../../micro_topology_model/topology_network.png) · [纳米 0 ps](heating_ospray_z400/nano_0ps.png) · [微米 0 ps](heating_ospray_z400/micro_0ps.png) | 纳米模型界面面积密度约为微米模型的 1.79 倍。 |
| 2. 升温与熔化迹象 | [新版升温总图](heating_ospray_z400/heating_comparison.png) · [RDF 对照](../rdf_cold_12p5_15p5ps.png) · [原汇报 Q₆、FCC、MSD](图4_Ag有序度与迁移多面板对照.png) · [当前数据 Q₆、FCC、MSD（0–40 ps）](q6_ptm_msd_0_40ps/) · [总图 PDF](heating_snapshots/heating_0_40ps_nano_micro_rows_clear.pdf) · [两页放大 PDF](heating_snapshots/heating_0_40ps_detail_zoomable.pdf) | 16 ps 可动 Ag 平均温度约为纳米 1574 K、微米 1525 K。图中纳米、微米按行对照；5 ps 微米格中的低 Q₆ Ag 显示为灰色。 |
| 3. 高温重排 | [16–40 ps 整体演化](图2_熔化后至脱离与喷溅候选.png) · [八张 OVITO 单图](late_evolution_ospray_z500/) | 观察表面凸起、远离主体的 Ag 和独立团簇候选。图中深蓝灰为固定骨架，灰色 Ag 未按温度着色。显示盒高 500 Å。 |
| 4. 脱离及高度 | [脱离与喷溅候选统计](图5_脱离与喷溅候选对照.png) · [纳米 40 ps 统计](../../spatter_analysis/nano_model_40.0005ps.json) · [微米 40 ps 统计](../../spatter_analysis/micro_topology_model_40.0005ps.json) | 微米首次动态脱耦为 28.3705 ps，纳米为 28.9105 ps。40 ps 的最高 Ag 坐标约为纳米 43.9 nm、微米 39.4 nm。首次动态脱耦与独立团簇分开统计。 |
| 5. 表面凹陷 | [凹陷报告](../MELT_PIT_ASSESSMENT.md) · [纳米 40 ps 表面图](../nano_melt_pit_40p0ps/melt_pit_surface_map.png) · [微米 40 ps 表面图](../micro_melt_pit_40p0ps/melt_pit_surface_map.png) | 40 ps 加热期间，两套模型均有局部凹陷候选。中心相对环带的额外退缩分别约为 57.8 Å 和 44.9 Å。 |

备份页可放 [TTM 温度、力与能量账本](图3_TTM温度力与能量账本.png)。
