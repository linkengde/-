# 当前 B 与 M3* 模型的 Q6、PTM-FCC、MSD 三联图数据

- 使用当前等外部热源加热任务已经写入的模型检查点；未运行 MD、未修改检查点。
- 两模型使用共同时间点：0、5、10、15、20、25、30、35、40 ps（步数分别为时间×2000）。
- Q6：只统计 Ag；Ag-Ag 邻居截断 3.6 Å；采用 Steinhardt l=6 局部 Q6，不做时间平滑。
- PTM：只统计 Ag；OVITO 默认 PTM 模板，RMSD cutoff=0.1；图中为 FCC Ag / 全部 Ag × 100%。未识别不等于液态。
- MSD：全部 Ag；以各自 0 ps 为参考；使用 LAMMPS unwrapped 坐标；扣除 Ag 整体位移后计算三维均方位移。
- 周期条件：Q6 邻居计算使用 x/y 周期最短距离，z 非周期；MSD 使用展开坐标避免 x/y 跨边界跳变。
- 两模型当前 Ag 数分别为 B=138762、M3*=148780；组成并非完全相同，差异不应单独归因于骨架拓扑。
- 完整逐时刻数据见 Q6_PTM_MSD_current_model.csv；帧步数及来源见 KEYFRAME_METADATA.csv。

## 数据覆盖说明
本图只覆盖两套运行在本次提取时均已落盘的共同检查点 0–40 ps。更晚时间的数据不混入本图，也没有从 CSV 监控量伪造结构指标。

## 复现

从已保存的 B/M3* 检查点重新提取数据（该脚本仅读取 restart 并写临时坐标帧，不执行 MD 步进）：

```bash
LD_LIBRARY_PATH=/path/to/mpich OMP_NUM_THREADS=1 python analyze_current_q6_ptm_msd.py \
  --run-dir /path/to/ag_b_m3star_reheat_0_200ps \
  --output-dir current_q6_ptm_msd_0_40ps
```

从已生成的 CSV 重绘三联图：

```bash
python plot_current_q6_ptm_msd.py \
  --data current_q6_ptm_msd_0_40ps/Q6_PTM_MSD_current_model.csv \
  --output-dir current_q6_ptm_msd_0_40ps
```

重新提取需要对应的模型运行目录及检查点；仅重绘图表只需要本目录的 CSV。
