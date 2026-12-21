# Ag 熔化与迁移结构证据（0–40 ps）

本目录包含纳米 B 与微米 M3* 的 Q6 局部有序度、PTM-FCC 识别比例和 Ag 均方位移（MSD）对照图，以及绘图使用的数据表。

## 文件

- `structure_evidence_q6_ptm_msd_0_40ps.png`：高分辨率预览图
- `structure_evidence_q6_ptm_msd_0_40ps.pdf`：矢量版图
- `metrics_0_40ps.csv`：图中数值，采样时间为 0、5、10、15、20、25、30、35、40 ps

## 指标口径

- Q6：仅统计 Ag，Steinhardt 参数 `l=6`，邻居截断距离 3.5 Å；Q6 是局部有序度指标。
- PTM-FCC：OVITO Polyhedral Template Matching 识别为 FCC 的 Ag 原子比例；采用 RMSD cutoff 0.1。
- MSD：Ag 相对 0 ps 的均方位移，单位 Å²；XY 使用最小镜像，Z 方向非周期，并按相邻帧连续展开位移。
- 图中折线连接这些离散采样点，未对点间数据插值；每个相邻采样点间隔均为 5 ps。

图中数值取自当前运行轨迹的 OVITO 分析结果。曲线按纳米 B（蓝）和微米 M3*（红）区分。
