# Stage 8.3：微米RVE完整 1 ms 能量守恒验收

**结论：PASS**

- 完成步数：1000/1000；末态物理时间：0.001 s。
- 最大逐步归一化能量残差：3.15027312e-06 （0.000315027%）。
- 最大累计归一化能量残差：3.15027312e-06 （0.000315027%）。
- FVM直接积分与能量账本的最大相对差：6.52589249e-06 （0.000652589%）；FVM积分与单元项重构的相对差：4.92670678e-16。
- Newton / PCG总迭代数：2317 / 110787。
- 最长单步耗时：7.61818 s；进程峰值RSS：478.156 MiB。
- 1 μs与Stage 8.1的2.5 μs末态温升差：5.5298e-06%；温度梯度P99差：0.00134124%。

## 验收门槛

- 通过：all_1000_steps_completed
- 通过：ledger_has_one_row_per_accepted_step
- 通过：all_step_energy_residuals_below_0p1_percent
- 通过：all_cumulative_energy_residuals_below_0p1_percent
- 通过：maximum_FVM_direct_integral_vs_ledger_relative_difference_below_0p1_percent
- 通过：maximum_FVM_integrated_terms_vs_ledger_relative_difference_below_0p1_percent
- 通过：maximum_direct_FVM_vs_integrated_terms_identity_error_below_1e-12
- 通过：checkpoint_resume_continuity_verified_at_500
- 通过：Tmax_temperature_rise_diff_vs_stage8_1_below_3_percent
- 通过：temperature_gradient_P99_diff_vs_stage8_1_below_3_percent
- 通过：temperature_and_gradient_finite
- 通过：temperature_above_solver_lower_bound_100_K
- 通过：liquid_fraction_in_physical_range

## 温度场与液相率

- 末态 Tmax：307.090403 K；T99：307.083952 K。
- Ag最大液相率：0；Ag体积加权液相率：0。
- Stage 8.1在1 ms保存了完整场，因此该共同时间点温度场最大绝对差为：6.95953862e-05 K，RMS差为2.96144978e-05 K。
- Stage 8.1未保存中间时刻完整温度场；中间共同时间点仅比较归档标量历史（约每5 μs）。

## 解释范围

该算例检查微米RVE在Stage 8.1相同合成匹配边界下的固态/焓法数值闭合，不等于真实电弧热源校准，也没有验证液态Ag流动或触头熔焊预测。

## 文件

- `macro_energy_ledger.csv`：逐宏观时间步能量、归一化残差和运行耗时。
- `fvm_substep_diagnostics.csv`、`newton_pcg_diagnostics.csv`：离散残差及PCG/Newton实际诊断。
- `temperature_common_time_comparison.csv`：与Stage 8.1共同时间点标量历史对比。
- `resume_validation.json`：检查点恢复时的源能、边界能、焓与累计残差连续性核对。
- `transient/.../micro_200um/final_field.npz`：末态温度、Ag相分数及液相率。
