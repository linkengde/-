# Stage 8.1：逐步能量账本复核

本目录记录 Stage 8 微米 RVE 的能量残差专项审查。审查对象是 200 μm、100³ 微米骨架 RVE，在共同超细边界历程下的 1 μs 与 2.5 μs 时间步完整 1 ms 计算。

## 结果

- 中文结论：[`results/STAGE8_1_ENERGY_AUDIT_CN.md`](results/STAGE8_1_ENERGY_AUDIT_CN.md)
- 机器可读审计：[`results/energy_ledger_audit.json`](results/energy_ledger_audit.json)
- 共同物理时刻对比：[`results/energy_ledger_comparison.csv`](results/energy_ledger_comparison.csv)
- 逐步账本分别保存在 `results/transient/matched/` 下对应时间步目录的 `micro_200um/energy_ledger.csv`。

1 μs 计算的最大归一化残差位于 3 μs，数值为 0.191223%，因此严格的逐步 0.1% 门槛仍未通过。2.5 μs 结果作为对照保留。求解器、能量残差公式和归一化分母均未修改；Stage 5–8 归档也未覆盖。

## 重现分析与检查

从仓库根目录运行：

```bash
python models/ag_ti3sic2_qsgs_ultrafine_micro_fvm/stage8_1_energy_audit/analyze_energy_ledger.py
python -m unittest models/ag_ti3sic2_qsgs_ultrafine_micro_fvm.stage8_1_energy_audit.test_energy_ledger -v
```

若要重跑算例，审计驱动为 `run_energy_ledger_audit.py`。它提供账本记录与检查点续算支持；默认物理算例是完整 1 ms，不能用短步试跑替代完整验证。复跑会写入本目录的 Stage 8.1 独立结果路径。
