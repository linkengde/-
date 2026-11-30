#!/usr/bin/env python3
"""Plot separate exploratory indicators for local disorder and Ag ejection."""

import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager


HERE = Path(__file__).resolve().parent
ANALYSIS = HERE / "analysis"
SUMMARY = json.loads((ANALYSIS / "melt_vs_spray_summary.json").read_text())
MODELS = {
    "nano": {"label": "纳米模型（细骨架）", "color": "#1769AA"},
    "micro": {"label": "微米模型（粗骨架）", "color": "#C43C39"},
}

font_path = "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc"
font_manager.fontManager.addfont(font_path)
plt.rcParams.update({
    "font.family": font_manager.FontProperties(fname=font_path).get_name(),
    "axes.unicode_minus": False,
    "font.size": 11,
    "axes.labelsize": 11,
    "axes.titlesize": 12,
    "legend.fontsize": 9,
    "figure.dpi": 160,
    "savefig.dpi": 300,
})

with (ANALYSIS / "melt_indicators_timeseries.csv").open(newline="") as stream:
    melt_rows = list(csv.DictReader(stream))
with (ANALYSIS / "detached_cluster_timeseries.csv").open(newline="") as stream:
    spray_rows = list(csv.DictReader(stream))

fig, axes = plt.subplots(4, 1, figsize=(12.5, 13), sharex=True)
for model, meta in MODELS.items():
    with (HERE / model / "step_metrics.csv").open(newline="") as stream:
        thermal_rows = list(csv.DictReader(stream))
    thermal_time = np.array([float(row["time_ps"]) for row in thermal_rows])
    source_temperature = np.array([float(row["Tl_source_weighted_K"]) for row in thermal_rows])
    axes[0].plot(thermal_time, source_temperature, color=meta["color"], lw=1.8, label=meta["label"])

    mrows = sorted((row for row in melt_rows if row["model"] == model), key=lambda row: float(row["time_ps"]))
    times = np.array([float(row["time_ps"]) for row in mrows])
    fcc = np.array([float(row["PTM_FCC_fraction"]) for row in mrows])
    largest_liquid = np.array([
        float(row["largest_connected_liquid_flag_cluster_atoms"] or 0)
        for row in mrows
    ])
    axes[1].plot(times, fcc, color=meta["color"], lw=1.8, label=meta["label"])
    axes[2].plot(times, largest_liquid, color=meta["color"], lw=1.8, label=meta["label"])

    srows = sorted((row for row in spray_rows if row["model"] == model), key=lambda row: float(row["time_ps"]))
    st = np.array([float(row["time_ps"]) for row in srows])
    largest_spray = np.array([int(row["largest_detached_cluster_atoms"]) for row in srows])
    axes[3].step(st, largest_spray, where="post", color=meta["color"], lw=1.8, label=meta["label"])

    onset = SUMMARY["models"][model]["persistent_liquid_cluster_onset"]
    if onset:
        axes[1].axvline(onset["first_candidate_time_ps"], color=meta["color"], ls=":", lw=1.3, alpha=0.85)
        axes[2].scatter([onset["first_candidate_time_ps"]], [largest_liquid[np.argmin(np.abs(times - onset["first_candidate_time_ps"]))]],
                        color=meta["color"], edgecolor="white", linewidth=0.6, zorder=4, s=42)

reference_t_m = float(SUMMARY.get("Ag_bulk_melting_temperature_reference_K", 1234.93))
axes[0].axhline(reference_t_m, color="#555555", ls="--", lw=1.0,
                 label=f"Ag 体熔点参考 {reference_t_m:.1f} K")
for model, result in SUMMARY.get("temperature_plus_mobile_disorder_candidate", {}).items():
    if result:
        meta = MODELS[model]
        time = float(result["time_ps"])
        temp = float(result["source_weighted_lattice_temperature_K"])
        axes[0].axvline(time, color=meta["color"], ls=":", lw=1.0, alpha=0.8)
        axes[0].scatter([time], [temp], color=meta["color"], edgecolor="white", linewidth=0.7, zorder=5, s=44)
axes[0].set_ylabel("热源权重平均晶格温度 (K)")
axes[0].set_title("温度参考与局部结构/迁移联合筛查")
axes[0].legend(loc="best", ncol=3)
axes[0].grid(True, alpha=0.23)

axes[1].set_ylabel("Ag 核心区 PTM-FCC 比例")
axes[1].set_ylim(-0.03, 1.03)
axes[1].set_title("局部有序度（结构变化线索）")
axes[1].legend(loc="best", ncol=2)
axes[1].grid(True, alpha=0.23)

axes[2].set_ylabel("最大移动无序 Ag 团簇（原子数）")
axes[2].axhline(50, color="#555555", ls="--", lw=1.0, label="候选阈值：50 原子")
axes[2].grid(True, alpha=0.23)
axes[2].legend(loc="upper left", ncol=3)

axes[3].set_ylabel("完全越过表面的最大 Ag 团簇")
axes[3].axhline(10, color="#555555", ls="--", lw=1.0, label="较大团簇参考线：10 原子")
axes[3].set_xlabel("模拟时间 (ps)")
axes[3].grid(True, alpha=0.23)
axes[3].legend(loc="upper left", ncol=3)

common_end = float(SUMMARY["common_comparison_window_end_ps"])
for ax in axes:
    ax.axvline(common_end, color="#444444", ls="--", lw=1.0, alpha=0.8)
axes[3].annotate(f"共同采样终点 {common_end:.1f} ps\n两模型轨迹均到此",
                 xy=(common_end, 0.18), xycoords=("data", "axes fraction"),
                 xytext=(-8, 0), textcoords="offset points", ha="right", va="center",
                 fontsize=8, color="#333333")

spray_summary = SUMMARY.get("spray_summary", {})
for model, x_text, y_text in (("nano", 7.7, 560), ("micro", 13.2, 1020)):
    result = spray_summary.get(model, {})
    pair_time = result.get("first_multiatom_detached_cluster_ps")
    if pair_time is not None and (model == "micro" or pair_time != result.get("first_detached_component_ge_10_atoms_ps")):
        axes[3].axvline(float(pair_time), color=MODELS[model]["color"], ls=":", lw=1.0, alpha=0.7)
        axes[3].annotate(f"{float(pair_time):.2f} ps：首个多原子脱离团簇",
                         xy=(float(pair_time), 2), xytext=(float(pair_time) + 0.15, 75 if model == "nano" else 37),
                         textcoords="data", fontsize=7.5, color=MODELS[model]["color"],
                         arrowprops={"arrowstyle": "->", "color": MODELS[model]["color"], "lw": 0.7})
    substantial_time = result.get("first_detached_component_ge_10_atoms_ps")
    if substantial_time is not None:
        model_spray_rows = [row for row in spray_rows if row["model"] == model]
        onset_row = min(model_spray_rows, key=lambda row: abs(float(row["time_ps"]) - float(substantial_time)))
        persistent = result.get("persistent_detached_component_ge_10_atoms")
        label = f"{float(substantial_time):.2f} ps：首个 ≥10 原子脱离团簇"
        if persistent:
            label += f"\n{float(persistent['confirmed_time_ps']):.2f} ps：ID 持续性确认"
        axes[3].axvline(float(substantial_time), color=MODELS[model]["color"], ls="--", lw=1.0, alpha=0.7)
        axes[3].annotate(label,
                         xy=(float(substantial_time), int(onset_row["largest_detached_cluster_atoms"])),
                         xytext=(x_text, y_text), textcoords="data", ha="left",
                         fontsize=7.8, color=MODELS[model]["color"],
                         arrowprops={"arrowstyle": "->", "color": MODELS[model]["color"], "lw": 0.8})

for model, result in SUMMARY.get("box_expansions", {}).items():
    if result:
        expansion_time = float(result["time_ps"])
        axes[3].axvline(expansion_time, color="#6A4C93", ls="-.", lw=1.0, alpha=0.7,
                        label=f"{MODELS[model]['label']}盒高扩至 500 Å")
        axes[3].annotate(f"{expansion_time:.2f} ps：{model} z 上限扩至 500 Å",
                         xy=(expansion_time, 12),
                         xytext=(expansion_time + 0.2, 240 if model == "nano" else 360),
                         textcoords="data", fontsize=7.4, color="#6A4C93",
                         arrowprops={"arrowstyle": "->", "color": "#6A4C93", "lw": 0.7})
axes[3].legend(loc="upper left", ncol=2)

fig.suptitle("熔化线索与喷溅判据分开评估（探索性轨迹）", fontsize=15, y=0.995)
fig.text(0.5, 0.034,
         "温度+结构联合操作指标：纳米 5.84 ps，微米 6.37 ps（纳米早 0.53 ps）；实际熔化起点仍未证实。",
         ha="center", fontsize=9.5)
spray_models = SUMMARY.get("spray_summary", {})
nano_spray = spray_models.get("nano", {})
micro_spray = spray_models.get("micro", {})
nano_time = nano_spray.get("first_detached_component_ge_10_atoms_ps")
micro_time = micro_spray.get("first_detached_component_ge_10_atoms_ps")
if nano_time is not None and micro_time is not None:
    nano_confirmed = nano_spray.get("persistent_detached_component_ge_10_atoms", {}).get("confirmed_time_ps")
    micro_confirmed = micro_spray.get("persistent_detached_component_ge_10_atoms", {}).get("confirmed_time_ps")
    nano_confirmed_text = f"（持续确认 {nano_confirmed:.2f} ps）" if nano_confirmed is not None else ""
    micro_confirmed_text = f"（持续确认 {micro_confirmed:.2f} ps）" if micro_confirmed is not None else ""
    spray_note = (
        f"≥10 原子脱离团簇：纳米 {nano_time:.2f} ps{nano_confirmed_text}；"
        f"微米 {micro_time:.2f} ps{micro_confirmed_text}；纳米早 {abs(nano_time - micro_time):.2f} ps。"
    )
else:
    spray_note = SUMMARY.get("event_order_interpretation", {}).get("spray_order_note", "")
fig.text(0.5, 0.014,
         "喷溅几何代理：" + spray_note + "物理预测尚未验证。",
         ha="center", fontsize=8.0, color="#333333")
fig.tight_layout(rect=(0, 0.065, 1, 0.975))

png = ANALYSIS / "melt_vs_spray_event_order_diagnostic.png"
tif = ANALYSIS / "melt_vs_spray_event_order_diagnostic.tif"
fig.savefig(png, bbox_inches="tight")
fig.savefig(tif, bbox_inches="tight", dpi=300, pil_kwargs={"compression": "tiff_lzw"})
plt.close(fig)
print(png)
print(tif)
