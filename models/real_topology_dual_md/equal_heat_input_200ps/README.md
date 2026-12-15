# B 与 M3* 等电子热源 0–200 ps 对照计算

本目录保存当前已发布模型 B 与 M3* 的独立加热方法和 OVITO 导图程序。模型坐标直接读取同级目录中的 canonical 发布文件，不复制或覆盖原模型：

- B：`../xrt_inspired_candidates/finer_review/B/atoms.data`
- M3*：`../equal_heat_input_100ps/matched_composition/M3_star/atoms.data`

程序启动时会检查这两个文件的 SHA-256，确保没有误用旧 M3 或其他模型。

## 方法和输入

- 外部向电子系统注入恒定总功率：两模型逐步均为 **3200 eV/ps**；在 200 ps 时累计输入目标为 **640 keV**。
- 两模型使用同一高斯空间热源中心、半径、作用范围、时间历程、TTM 参数和网格。每个模型的原始网格热源按该步有效网格归一化，使网格功率和等于 3200 eV/ps。
- MD 时间步长为 0.5 fs；TTM 网格为 20×20×20、每格 10 Å；源区 Ag 初始位于 z=40–200 Å。
- Ag–Ag 使用 EAM；Ti/Si/C 骨架固定，Ag–骨架使用几何约束 WCA。材料区以上留有 5000 Å 模拟盒高度，Ag 原子超过表面并脱离主体后不再参加电子—晶格耦合，但继续做 MD。
- 力保护线为 500 eV/Å。每 5 ps 写检查点，每 0.05 ps 写能量和温度账本；到达 0、20、52、55、66、70、90、100、150、200 ps 时写真实坐标帧。
- 骨架固定、WCA 排斥界面及仓库内的 Python TTM 参考实现用于探索性几何对照；它不包含真实陶瓷晶格导热或化学润湿，也不是经过独立验证的生产级 TTM fix。因此温度、熔化和喷溅结论需要按这一限制解释。

模型报告中的组成：B 含 138,762 个 Ag 原子、355,668 个 Ti₃SiC₂ 原子；M3* 含 148,780 个 Ag 原子、381,450 个 Ti₃SiC₂ 原子。两者质量比约为 1.290，Ag 原子数和孔隙估计值仍有差异，不能把这轮结果解释成只改变拓扑的完美单变量实验。

## 安装

需要 Linux、Python 3.12 和可用磁盘空间。默认把环境、检查点和输出放在 `/tmp`，不会污染 Git 工作区。

```bash
python3.12 -m venv /tmp/ag-bm3star-equal-source-venv
/tmp/ag-bm3star-equal-source-venv/bin/python -m pip install --upgrade pip
/tmp/ag-bm3star-equal-source-venv/bin/python -m pip install -r models/real_topology_dual_md/equal_heat_input_200ps/requirements.txt
```

LAMMPS Python wheel 需要 MPICH 运行库 `libmpi.so.12`。Debian/Ubuntu 可安装 `libmpich12`；若运行环境已提供兼容的 MPICH，确认 `ldconfig -p` 或 `LD_LIBRARY_PATH` 能找到 `libmpi.so.12`。如果虚拟环境路径不同，设置 `AG_BM3_VENV=/your/venv`。

## 从另一窗口复现

先检出此分支并完成环境安装。若并行计算，请在两个终端分别运行下面两条命令；也可以先后运行：

```bash
git clone --branch codex/b-m3star-equal-source-200ps https://github.com/linkengde/- b-m3star-run
cd b-m3star-run
python3.12 -m venv /tmp/ag-bm3star-equal-source-venv
/tmp/ag-bm3star-equal-source-venv/bin/python -m pip install -r models/real_topology_dual_md/equal_heat_input_200ps/requirements.txt
models/real_topology_dual_md/equal_heat_input_200ps/run_model.sh B 200 /tmp/ag_b_m3star_equal_source_200ps
models/real_topology_dual_md/equal_heat_input_200ps/run_model.sh M3_star 200 /tmp/ag_b_m3star_equal_source_200ps
```

要从最近的完整检查点续算，在命令末尾加 `--resume`。输出目录中每个模型各自有 `checkpoints/`、`step_metrics.csv`、运行摘要和关键帧 `.dump`。不要把同一个模型同时启动两次。

## 从 OVITO 导出三维图

完整 200 ps 轨迹完成后，使用安装了 OVITO 与 Pillow 的 Python 环境运行：

```bash
python models/real_topology_dual_md/equal_heat_input_200ps/render_ovito_keyframes.py \
  --run-dir /tmp/ag_b_m3star_equal_source_200ps \
  --output models/real_topology_dual_md/equal_heat_input_200ps/ovito_keyframes_3d
```

每个关键时刻输出全域视图和材料区细节视图；两模型使用同一相机规则和比例。图片直接从真实 MD dump 帧渲染，不插值原子坐标。红色为 Ag，灰蓝色为 Ti₃SiC₂ 骨架。
