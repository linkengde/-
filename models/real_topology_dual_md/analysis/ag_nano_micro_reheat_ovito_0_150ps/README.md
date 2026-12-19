# 纳米 / 微米 Ag 喷溅分析（0–150 ps）

这组文件是从当前重加热模型保存的检查点导入 OVITO 后导出的结果。没有在导出阶段重新运行 MD、插值坐标或平滑曲线。数据覆盖至 150 ps。

## 图表预览

![纳米与微米模型 Ag 喷溅统计六联图](sputtering_metrics_6panel_0_150ps.png)

- [打开高清 PNG](sputtering_metrics_6panel_0_150ps.png)
- [打开 PDF](sputtering_metrics_6panel_0_150ps.pdf)
- [下载 CSV 数据](sputtering_metrics_ovito_0_150ps.csv)
- [查看 OVITO 数据导出报告](OVITO_EXPORT_REPORT.md)
- [下载完整 ZIP（含图、数据和脚本）](ovito_sputtering_metrics_0_150ps.zip)

## 复现

`plot_ovito_sputtering_metrics.py` 根据 CSV 重绘图。`export_ovito_sputtering_metrics.py` 记录了从 LAMMPS 重启检查点转换临时轨迹并由 OVITO 分析的步骤；重新导出需要对应模型检查点文件和 LAMMPS/OVITO Python 环境。模型检查点本身未包含在本结果包中。

模型名称及完整性核查、采样时刻、六项指标定义和统计详情见 `OVITO_EXPORT_REPORT.md`。
