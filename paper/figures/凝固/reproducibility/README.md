# B 纳米细骨架后处理复现方法

本目录保存生成「凝固」分支四张重点图片所用的后处理方法，以及扩展分析脚本。脚本保留本次分析的 PTM、Q6、位移、骨架距离和表面包络口径，并把运行数据路径改为可配置形式。

## 重点图片与脚本

- 01 加热与冷却温度图：make_core_figures.py
- 07 Ag 晶体结构三维演化图：analyze_stages.py
- 11 表面形貌九宫格：analyze_stages.py 生成阶段数据，make_supplementary_figures.py 输出最终版本
- 15 骨架距离分组对比图：analyze_stages.py 生成分组数据，make_supplementary_figures.py 绘图

目录还包含 88 帧 PTM 统计、类液态候选筛选及分段 TTM 指标合并脚本。

## 输入数据位置

原始轨迹与检查点没有复制进仓库。复现时，先准备一份 B 模型的运行目录，并设置环境变量 B_RESTART_RUN 指向 restart_run 目录。未设置时，脚本默认查找仓库同级的 B/restart_run。

运行目录至少需要包含：

- 六段模拟各自的 metrics.csv：enhanced、enhanced_cooling_dynamic_batched、enhanced_cooling_dynamic_vacuum4000、enhanced_cooling_dynamic_vacuum4000_resumed、enhanced_cooling_dynamic_vacuum4000_resumed2、enhanced_cooling_dynamic_vacuum4000_autoresume_004
- equilibrated/B/eq_300K.dump.gz
- final_analysis/trajectory/ 下每 5 ps 保存的标准 LAMMPS dump；文件名格式为 frame_时间ps_step步数.dump.gz
- 两个联合检查点的 CHECKPOINT.json 和 lammps.restart，仅在要重新导出停热与 330 K 精确帧时需要
- 六段运行的 temperature_fields/step_*.npz，用于核心分析中的温度场图片

依赖分析程序引用仓库内 models/ag_ti3sic2_qsgs_1to1_finer/ag_ttm_reference.py。重新导出检查点帧时还会使用仓库内 models/real_topology_dual_md/thermal_cycle/runtime_common.py 和固定骨架势文件。

## 安装与运行顺序

建议在 Python 3.12 环境安装 requirements-analysis.txt。中文图中文字使用 Noto Serif CJK SC；没有该系统字体时 Matplotlib 会采用回退字体。

从仓库根目录运行，先设置数据目录：

    python -m pip install -r paper/figures/凝固/reproducibility/requirements-analysis.txt
    export B_RESTART_RUN=/你的路径/B/restart_run
    python paper/figures/凝固/reproducibility/merge_ttm_metrics.py
    python paper/figures/凝固/reproducibility/ptm_metrics.py
    python paper/figures/凝固/reproducibility/analyze_stages.py
    python paper/figures/凝固/reproducibility/liquid_candidate.py
    python paper/figures/凝固/reproducibility/make_core_figures.py
    python paper/figures/凝固/reproducibility/make_supplementary_figures.py

如果精确停热帧或 441.345 ps 目标帧尚未出现在 final_analysis/trajectory/，先运行 python paper/figures/凝固/reproducibility/export_checkpoint_dumps.py。该脚本需要当前 LAMMPS Python/MPI 环境。所有生成的分析 CSV 和图片写入 B_RESTART_RUN/final_analysis/。

## 方法口径

- PTM 由 OVITO PolyhedralTemplateMatchingModifier 计算，Ag 原子类型为 4，FCC 结构类型为 1。基线为原始 300 K 平衡态；PTM 非 FCC 增量定义为 max(0, 当前非 FCC 比例 − 初态非 FCC 比例)，只作结构变化估计，不能单独当作液相比例。
- Q6 使用 freud 平均 Steinhardt 阶数，l=6、邻居半径 r_max=3.5 Å。5 ps 液态候选口径为 PTM 非 FCC、平均 Q6<0.30、位移>1.0 Å；严格/宽松口径另存于候选 CSV。位移在 x/y 方向按周期边界取最小像。
- 代表组织阶段为 0、16.861、25、45、110、441.345 ps；阶段温度取模拟记录，330 K 停止点为 Newton 层 Ag 的 1 ps 移动平均判据。
- 骨架分组按最近 Ti/Si/C 原子中心距离，不是连续几何表面间隙；在受热半径 30 Å、z=160–200 Å 匹配区域内比较 0–5、5–10、>10 Å 组。少于 20 个样本的均值不绘制。
- 表面形貌使用 Ag 顶部包络、4 Å 网格和 z=130–240 Å 范围。凹陷体积是几何代理量；计算没有删除原子，不能解释为实际材料损失体积。
- 图片导出为 600 dpi PNG、TIFF 与 PDF。当前分支只保存四张重点 PNG。

## 局限

复现需要相同版本模型、原子类型映射、时间步长、运行段日志/指标和轨迹快照。TTM 静态网格映射在 Ag 迁移后是近似；330 K Newton 层均温目标不代表全系统均匀，也不证明所有 Ag 已完全凝固。
