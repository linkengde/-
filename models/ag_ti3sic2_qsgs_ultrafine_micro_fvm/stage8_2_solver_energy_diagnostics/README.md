# Stage 8.2：求解器能量残差诊断

本阶段按A–D四组参数，只推进微米RVE（200 μm、100³）在匹配边界条件下的前10个1 μs步。每组从相同初态开始，使用独立检查点；不覆盖Stage 5–8或Stage 8.1结果，也不运行完整1 ms。

## 运行

从仓库根目录运行四组：

```bash
python models/ag_ti3sic2_qsgs_ultrafine_micro_fvm/stage8_2_solver_energy_diagnostics/run_solver_energy_diagnostics.py
```

可用 `--case A`、`--case B`、`--case C` 或 `--case D` 单独重跑；`--steps`限制在1到10个1 μs步。

完成后生成中文报告：

```bash
python models/ag_ti3sic2_qsgs_ultrafine_micro_fvm/stage8_2_solver_energy_diagnostics/analyze_solver_energy_diagnostics.py
```

## 诊断量

- `macro_energy_diagnostics.csv`：逐步能量账本、R_FVM带符号积分、与账本差值、归一化残差及温度指标。
- `fvm_substep_diagnostics.csv`：局部残差最大值和全场绝对残差积分。
- `newton_pcg_diagnostics.csv`：每次Newton迭代请求的PCG rtol、PCG真实残差和迭代数。
- `SHA256SUMS.txt`：Stage 8.2代码、报告和结果文件的校验清单。

Stage 8.2在本目录保留了独立的 `profiled_advance_stage8_2.py` 诊断副本，用于配置EW-safe首次容差；共享Stage 5–8求解器源码保持原样。副本默认值仍为Stage 8的 `5e-3`，D组仅将其设为 `1e-6` 作对照。四组都是诊断配置，不代表生产参数已经批准。

测试范围仅到10 μs，不能据此宣布1 ms逐步能量门槛通过，也不能代表Ag已经熔化。
