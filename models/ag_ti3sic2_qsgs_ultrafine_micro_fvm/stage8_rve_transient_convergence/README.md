# Stage 8运行包

Stage 8代码、数据、图件和报告彼此隔离，位于独立分支`codex/stage8-rve-transient-convergence`。分支基础提交为Stage 7的`338f291bee531bb130ef955891ac9d370ff52845`。不得把Stage 8输出覆盖回Stage 5/6/7。

## 目录

- Python脚本：本目录根下`*.py`。
- 完整时间历史、检查点和场快照：`results/transient/`。
- 几何审计：`results/geometry_remap/`。
- 时间收敛、原生映射和界面热流机器可读报告：`results/`对应子目录。
- PNG论文图件：`results/paper_figures/`。
- 中文总报告：`STAGE8_REPORT_CN.md`。
- 文件完整性：`SHA256SUMS.txt`。

## 复核命令

从本目录执行：

```bash
python -m py_compile *.py
python -m unittest test_stage8 -v
python analyze_temporal_convergence.py
python native_boundary_audit.py
python geometry_remap_audit.py
python heat_flux_audit.py
python paper_figures.py
```

重新进行完整传热需要数十分钟。示例命令可以先查看`python run_stage8_cases.py --help`。正式数据使用已保留的运行目录和检查点；复算时应设新的`--output-label`，避免覆盖已核验结果。

环境变量`MPLCONFIGDIR`可指向可写缓存目录，以减少只读home目录造成的Matplotlib字体缓存提示。

## 物理解读

本包验证数值固态传热与边界映射。两种边界方案必须区分：matched用于受控几何对照，native用于各自物理范围的宏观边界映射。所有RVE的Ag液相率均为0；因此这里没有熔化、流动或凝固结论。热阻敏感性不是实测数据，也没有耦合重算温度场。
