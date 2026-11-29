# Stage 9.1：真实电弧热源输入就绪审查

## 结论

**当前状态：BLOCKED_INPUTS_REQUIRED。** 仓库中存在宏观轴对称焓法、独立电弧/接触发热接口和宏观—RVE边界映射代码；本次工作区未找到可用于正式标定的实测电流—电压波形、实测弧斑历程或真实触头尺寸。因此没有生成或运行真实电弧热源。

## 已核实的模型基础

- `macroscopic_contact/axisymmetric_enthalpy.py` 已实现逐时刻功率接口 `P_arc=η I U_arc`，以及独立的闭合接触焦耳热 `P_contact=I²R_contact`。
- 目前电弧函数接收单个标量时刻的电流、电压和η；`run_macro_validation.py` 仍使用固定10 W数值脉冲，尚未把实测波形驱动接入宏观时间步。
- `macroscopic_contact/run_macro_validation.py` 的现有10 W、1 ms截断高斯热源是空间积分与求解器验证输入；几何是任意3 mm半径、6 mm高度的数值圆柱，不是实测触头。
- `macroscopic_contact/macro_boundary_extraction.py` 和 Stage 7/8 流程已支持把宏观温度或单一法向热流历程映射到局部RVE。温度和热流不能在同一个RVE面同时强加。
- `macroscopic_contact/EXPERIMENT_INPUT_REQUIREMENTS.md` 已列出电流、电压、弧斑、η、触头几何、接触电阻、热边界和验证观测量等输入要求。

## 数据盘点结果

本次在Ag/Ti₃SiC₂宏观模型目录中找到的相关CSV是等效热导率、数值网格收敛和RVE映射结果；没有 `I(t)` 或 `U_arc(t)` 实测列。

工作区另有 `/workspace/fvm-onboarding/caseB_10A.csv`，但它是单温焓法短程计算的温度/能量输出（列含 `time_ps`、温度、液相率和注入能量）。相邻JSON把 `10A` 标为网格间距标签 `spacing_label`，并记录数值输入功率约 `8.639×10⁻⁴ W`。它不含电流或电压测量，不能作为10 A实验波形。

## Stage 9.1 仍需的实测数据

| 输入 | 最低要求 | 用途 |
|---|---|---|
| 电流波形 | `time_s, current_A`，注明传感器位置、量程、校准和不确定度 | 计算电功率与接触焦耳热 |
| 独立弧压波形 | `arc_voltage_V`；若只有触头总端电压，提供弧压/接触压降分离方法 | 计算 `I(t)U_arc(t)`，防止重复计能 |
| 同步信息 | I/U采样率、时钟同步、触发零点、极性和功率符号 | 对齐乘积和时间积分 |
| 热分配系数 | η及文献、校准或反演依据/不确定度 | 将电弧电能转为触头吸收热量 |
| 热源空间分布 | 弧斑半径或时变轮廓及测量/标定依据 | 定义宏观表面热流分布 |
| 真实几何/热边界 | 触头直径、厚度、接触面、夹持/散热和初温 | 建立宏观计算域及边界 |
| 接触发热 | 接触压降或 `R_contact(t)`，并与弧压分开 | 单独计算 `I²R_contact` |
| 校准观测量 | 熔痕尺寸/温度历程/熔化体积/熔焊力或复合电阻 | 检查热源与宏观模型 |

## 数据模板和审查工具

- `inputs/arc_waveform_template.csv` 给出统一列名：`time_s,current_A,arc_voltage_V,contact_voltage_V,contact_resistance_ohm,terminal_voltage_V`。
- `inputs/metadata_template.json` 记录采集、测量点、同步、误差、η、弧斑、几何和验证数据来源。
- `validate_arc_waveform.py` 检查时间戳单调性、采样间隔、缺采样、波形分列和元数据，并对已明确分离的电压波形做梯形积分。只给 `terminal_voltage_V` 时不会把它当作弧压；没有η依据时不会报告吸收热量。

## 后续执行边界

收到实测曲线和元数据后，先完成波形质量审计、I×U 能量积分及不确定度账本，再确定弧斑空间分布和宏观边界。宏观模型使用真实触头尺寸后，才向相同物理位置的10 μm/200 μm RVE提取温度或内向热流历程。当前不启动熔化、熔池或凝固计算，因为现有10 W验证脉冲和Stage 8合成边界不构成实验热源。
