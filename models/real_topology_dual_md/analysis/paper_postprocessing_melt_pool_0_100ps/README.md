# 0–100 ps 熔池与喷溅后处理

本目录保存基于仓库已有 LAMMPS 快照生成的论文图、CSV、方法说明和后处理脚本。脚本只读取 0–100 ps、每 5 ps 保存的快照，不重新运行模拟，也不修改轨迹。

## 复现

需要 Python、NumPy、SciPy、Matplotlib 和 OVITO Python 模块；中文图使用系统中的 Noto CJK 字体。进入仓库根目录后运行：

```bash
python models/real_topology_dual_md/analysis/paper_postprocessing_melt_pool_0_100ps/run_postprocess.py
python models/real_topology_dual_md/analysis/paper_postprocessing_melt_pool_0_100ps/rerender_layout.py
```

第二条命令从已生成的分类缓存和统计 CSV 重新排版图1，并更新图6的团簇尺寸热图。它不重跑全轨迹分析。无显示环境下可设置 `QT_QPA_PLATFORM=offscreen`；如果 Matplotlib 找不到 OVITO 或中文字体，请先安装对应依赖或调整系统字体配置。

## 文件

- `figures/`：六组论文图的 PNG、PDF 和 TIFF；图1另有无边框与带比例尺版本，图3另有连通熔池三维投影和俯视图。
- `run_postprocess.py`：全流程数据后处理与出图。
- `rerender_layout.py`：快速更新图1版式及图6热图。
- CSV：逐帧指标、几何网格敏感性、连通阈值敏感性、截面厚度敏感性、RDF第一谷值、速度场、表面暴露及喷溅团簇统计。
- `中文方法与结果说明.md`：分类定义、统计口径、结果摘要和推论边界。
- `run_metadata.json`：轨迹范围、模型规模和统一连通阈值等运行信息。

红色 Ag 类别是由位移、PTM、表面位置和配位联合规则得到的液态/高活动候选，不能单独视为严格热力学液相。仓库没有匹配的 TTM 脱耦原子检查点，因此喷溅统计标为几何与速度判据下的喷溅候选。
