# 20–40 ps 受限熔池与早期喷溅

此目录用 20、25、30、40 ps 保存的真实轨迹帧制作纳米 B 和微米 M3* 对照。没有插值帧或修改坐标。图像由 OVITO Tachyon CPU 视口渲染，纳米在上排、微米在下排；8 幅图使用相同相机、视场和 1.2 Å 原子半径。

## 分类规则

- 黑色：Ti3SiC2 骨架。
- 浅蓝：底部或残余晶核中同时满足 PTM-FCC、Ag 配位数至少 9、逐原子位移不超过 1 Å，且 Q6 不低于初始 PTM-FCC Ag 的第 10 百分位的 Ag。顶面带内不允许浅蓝。
- 灰色：尚未达到蓝色或红色联合条件的失序/过渡 Ag。
- 红色半透明：逐原子位移至少 2.5 Å，且处于非 FCC 区、顶部表面带或低配位区（Ag 配位数不超过 8）；匹配时刻 TTM checkpoint 标记已脱耦的 Ag 也为红色。红色不受 Q6 偏高或短程有序否决。
- 固定底层 Ag 不归为红色；其位置来自运行程序的 z < 20 Å 固定区。
- 红色 Ag 另按 4 Å 连通聚类，标记熔池核心、表面以上喷溅羽流和其他局部小簇。

逐原子位移从 0 ps 起，累积每 1 ps 实际轨迹帧间的 x/y 周期最小镜像位移，z 方向非周期。红色位移阈值沿用 2.5 Å；Q6 仅以每模型初始 PTM-FCC Ag 的第 10 百分位作为蓝色有序参考，不能把移动液态 Ag 因 Q6 偏高改成蓝色。

## 审计结果

| 模型 | ps | PTM-FCC | Ag MSD (Å²) | 浅蓝 | 灰色 | 红色 |
|---|---:|---:|---:|---:|---:|---:|
| B | 20 | 4.14% | 31.77 | 3.05% | 30.41% | 66.54% |
| M3* | 20 | 9.37% | 24.89 | 5.03% | 41.66% | 53.30% |
| B | 25 | 3.86% | 69.53 | 3.05% | 22.17% | 74.79% |
| M3* | 25 | 8.00% | 67.79 | 5.03% | 25.25% | 69.72% |
| B | 30 | 3.62% | 135.80 | 3.05% | 18.43% | 78.52% |
| M3* | 30 | 7.27% | 155.43 | 5.03% | 18.95% | 76.02% |
| B | 40 | 3.36% | 441.41 | 3.05% | 14.44% | 82.51% |
| M3* | 40 | 6.19% | 601.10 | 5.03% | 13.59% | 81.37% |

Q6、PTM-FCC 和 MSD 与现有逐帧曲线核对一致；所有 8 帧顶面浅蓝计数为 0，固定底层红色计数为 0。审计通过。完整表格见 `audit_report.md` 与 `audit_20_40ps.csv`。

## 文件

- `melt_spatter_20_40ps_nano_micro_rows.png`：高清总图。
- `teacher_20_40ps_montage.png`：可直接下载的单张合成图，纳米上排、微米下排，20/25/30/40 ps 四列，6671×3133 像素。
- `melt_spatter_20_40ps_nano_micro_rows.pdf`：总图 PDF。
- `melt_spatter_20_40ps_teacher_clear.pdf`：8 页逐帧单视图版，放大查看 20、25、30、40 ps 的纳米和微米图。
- `melt_spatter_20_40ps_paired_pages.pdf`、`teacher_pair_20ps.png` 至 `teacher_pair_40ps.png`：每个时间点纳米/微米并排对照，便于单独查看和比较。
- `B_20ps.png` 等 8 张：单帧高清 OVITO 视图。
- `audit_report.md`、`audit_20_40ps.csv`：逐帧统计和曲线一致性审计。
- `cluster_components_20_40ps.csv`：4 Å 连通红色 Ag 簇及角色。
- `per_atom_classification/*.npz`：逐原子 Q6、PTM、配位数、位移、类别和聚类 ID。
- `audit_20_40ps.py`、`render_20_40ps.py`、`compose_montage.py`、`../compose_clear_range_pages.py`：可复现审计、OVITO 渲染和分页导图脚本。

## 软件 Vulkan

已下载并解包 Debian Mesa `mesa-vulkan-drivers`（llvmpipe 软件 Vulkan）到 `/workspace/.local-vulkan`。`vulkaninfo --summary` 已确认设备为 `llvmpipe (LLVM 19.1.7, 256 bits)`，OVITO 3.18 验证帧渲染成功。完整图像采用已可稳定渲染的 OVITO Tachyon CPU 后端。
