#!/usr/bin/env python3
"""从当前 OVITO 逐帧统计重绘 B/M3* 0–200 ps 脱离统计六面板图。"""
from __future__ import annotations

import os
from pathlib import Path

# 将 Matplotlib 缓存放到可写临时目录，适用于只读的云端 HOME。
os.environ.setdefault("MPLCONFIGDIR", "/tmp/ag_md_matplotlib_cache")
os.environ.setdefault("XDG_CACHE_HOME", "/tmp/ag_md_xdg_cache")
Path(os.environ["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)
Path(os.environ["XDG_CACHE_HOME"]).mkdir(parents=True, exist_ok=True)

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


HERE = Path(__file__).resolve().parent
DATA = HERE / "表面脱离团簇统计_0到200ps_采样.csv"
CURRENT_MAX_Z_DATA = HERE / "ag_sputtering_metrics_0-200ps.csv"
PNG = HERE / "图7_脱离与喷溅候选统计_标题简化版.png"
PDF = HERE / "图7_脱离与喷溅候选统计_标题简化版.pdf"
TIFF = HERE / "图7_脱离与喷溅候选统计_标题简化版_600dpi.tif"
COLORS = {"纳米 B": "#2468a2", "微米 M3*": "#d84b37"}
DISPLAY_NAMES = {"纳米 B": "纳米", "微米 M3*": "微米"}
MODEL_IDS = {"B": "纳米 B", "M3_star": "微米 M3*"}


def set_chinese_font() -> None:
    """优先加载系统 Noto CJK 字体，保证中文标签正常显示。"""
    from matplotlib import font_manager

    for font_path in (
        "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
        "/usr/share/fonts/truetype/noto/NotoSansCJK-Regular.ttc",
    ):
        if Path(font_path).exists():
            font_manager.fontManager.addfont(font_path)
            matplotlib.rcParams["font.family"] = font_manager.FontProperties(
                fname=font_path
            ).get_name()
            break
    matplotlib.rcParams["axes.unicode_minus"] = False
    # 提高标题、坐标和图例字号，便于投影展示及论文缩放阅读。
    matplotlib.rcParams.update({
        "font.size": 12,
        "axes.titlesize": 15,
        "axes.labelsize": 13,
        "xtick.labelsize": 11,
        "ytick.labelsize": 11,
        "legend.fontsize": 11,
        "lines.linewidth": 1.9,
    })


def main() -> None:
    """只读现有统计 CSV；不读取或修改 MD 轨迹。"""
    set_chinese_font()
    # 保留原六联图其余五个面板，只将 (d) 替换成最新 OVITO 逐帧 Ag zmax。
    legacy = pd.read_csv(DATA, encoding="utf-8-sig")
    max_z = pd.read_csv(CURRENT_MAX_Z_DATA, encoding="utf-8-sig")
    max_z["模型"] = max_z["model"].map(MODEL_IDS)
    max_z["时间_ps"] = max_z["time_ps"]
    panels = [
        ("表面以上4Å连通团簇数", "组件数", "(a) 表面以上 4 Å 连通团簇数"),
        ("团簇中Ag原子总数", "Ag 原子数", "(b) 完全高于初始表面的组分 Ag 总数"),
        ("瞬时动态脱耦判据候选原子数", "瞬时判据筛出原子数", "(c) 原动态判据筛出的 TTM 脱耦原子数"),
        ("ag_max_z_A", "最高 z（Å）", "(d) Ag 最高位置"),
        ("多原子团簇Ag数", "Ag 原子数", "(e) 多原子脱离团簇内 Ag 数"),
        ("最大脱离团簇Ag数", "Ag 原子数", "(f) 最大脱离团簇尺寸"),
    ]

    fig, axes = plt.subplots(3, 2, figsize=(15, 15), constrained_layout=True)
    axes = axes.ravel()
    # 两套模型使用一致颜色；只有 (d) 读取当前权威数据，其余面板原样沿用旧图数据。
    for index, (ax, (column, _ylabel, _title)) in enumerate(zip(axes, panels)):
        source = max_z if index == 3 else legacy
        time_column = "时间_ps"
        model_column = "模型"
        for model in ("纳米 B", "微米 M3*"):
            rows = source[source[model_column] == model].sort_values(time_column)
            ax.plot(
                rows[time_column], rows[column], "-", lw=1.9,
                color=COLORS[model], label=DISPLAY_NAMES[model],
            )

    for ax, (_column, ylabel, title) in zip(axes, panels):
        ax.set(title=title, xlabel="时间（ps）", ylabel=ylabel, xlim=(0, 200))
        ax.grid(alpha=0.25)
        ax.legend(loc="upper left")

    # 竖虚线标出日志中的首次实际 TTM 脱耦时刻。
    axes[2].axvline(30.19, color=COLORS["纳米 B"], ls="--", lw=1.4, alpha=0.85)
    axes[2].axvline(40.56, color=COLORS["微米 M3*"], ls="--", lw=1.4, alpha=0.85)
    axes[2].text(
        0.98, 0.97,
        "首次实际 TTM 脱耦：纳米 30.19 ps；微米 40.56 ps（纳米先发生，早 10.37 ps）",
        transform=axes[2].transAxes, ha="right", va="top", fontsize=10,
        bbox={"facecolor": "white", "alpha": 0.9, "edgecolor": "none"},
    )

    # 在最高位置面板直接注明 100 ps 对照值，突出本次纠正的比较结果。
    at_100 = max_z[max_z["时间_ps"] == 100].set_index("模型")
    b_z = float(at_100.loc["纳米 B", "ag_max_z_A"])
    m3_z = float(at_100.loc["微米 M3*", "ag_max_z_A"])
    axes[3].text(
        0.98, 0.97,
        f"100 ps：纳米 {b_z:.2f} Å；微米 {m3_z:.2f} Å；纳米高 {b_z-m3_z:.2f} Å",
        transform=axes[3].transAxes, ha="right", va="top", fontsize=9.5,
        bbox={"facecolor": "white", "alpha": 0.92, "edgecolor": "none"},
    )

    fig.suptitle("Ag 表面脱离与喷溅候选统计（0–200 ps）", fontsize=15)
    fig.savefig(PNG, dpi=600, bbox_inches="tight")
    fig.savefig(PDF, bbox_inches="tight")
    fig.savefig(TIFF, dpi=600, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    print(f"已输出：{PNG}\n已输出：{PDF}\n已输出：{TIFF}")
    print(f"100 ps Ag zmax: 纳米 B={b_z:.6f} Å, 微米 M3*={m3_z:.6f} Å, delta={b_z-m3_z:.6f} Å")


if __name__ == "__main__":
    main()
