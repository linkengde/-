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
DATA = HERE / "ag_sputtering_metrics_0-200ps.csv"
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
    # 当前权威文件是一 ps 间隔的 OVITO 逐帧统计；保留这份文件的指标，
    # 避免误用早期稀疏采样 CSV 导致 100 ps 的最高位置结论相反。
    data = pd.read_csv(DATA, encoding="utf-8-sig")
    data["模型"] = data["model"].map(MODEL_IDS)
    data["时间_ps"] = data["time_ps"]
    panels = [
        ("surface_above_z0_plus4_cluster_count", "组件数", "(a) 表面以上 4 Å 连通团簇数"),
        ("fully_above_z0_ag_count", "Ag 原子数", "(b) 完全高于初始表面的组分 Ag 总数"),
        ("ttm_detached_ag_count_checkpointed", "累计脱耦 Ag 原子数", "(c) TTM 判据累计脱耦 Ag 原子数"),
        ("ag_max_z_A", "最高 z（Å）", "(d) Ag 最高位置"),
        ("multiatom_detached_cluster_ag_count", "Ag 原子数", "(e) 多原子脱离团簇内 Ag 数"),
        ("largest_fully_detached_cluster_ag_count", "Ag 原子数", "(f) 最大脱离团簇尺寸"),
    ]

    fig, axes = plt.subplots(3, 2, figsize=(15, 15), constrained_layout=True)
    axes = axes.ravel()
    # 两套模型在每个子图使用一致颜色。
    for model in ("纳米 B", "微米 M3*"):
        rows = data[data["模型"] == model].sort_values("时间_ps")
        for ax, (column, _ylabel, _title) in zip(axes, panels):
            ax.plot(
                rows["时间_ps"], rows[column], "-", lw=1.9,
                color=COLORS[model], label=DISPLAY_NAMES[model],
            )

    for ax, (_column, ylabel, title) in zip(axes, panels):
        ax.set(title=title, xlabel="时间（ps）", ylabel=ylabel, xlim=(0, 200))
        # 模拟在 150 ps 关闭外部热源并转入冷却。
        ax.axvline(150, color="#666666", lw=1.0, alpha=0.85)
        ax.grid(alpha=0.25)
        ax.legend(loc="upper left")

    # 竖虚线标出日志中的首次实际 TTM 脱耦时刻。
    axes[2].axvline(30.01, color=COLORS["纳米 B"], ls="--", lw=1.4, alpha=0.85)
    axes[2].axvline(35.62, color=COLORS["微米 M3*"], ls="--", lw=1.4, alpha=0.85)
    axes[2].text(
        0.98, 0.97,
        "首次实际 TTM 脱耦：纳米 30.01 ps；微米 35.62 ps（纳米早 5.61 ps）",
        transform=axes[2].transAxes, ha="right", va="top", fontsize=10,
        bbox={"facecolor": "white", "alpha": 0.9, "edgecolor": "none"},
    )

    # 在最高位置面板直接注明 100 ps 对照值，突出本次纠正的比较结果。
    at_100 = data[data["时间_ps"] == 100].set_index("模型")
    b_z = float(at_100.loc["纳米 B", "ag_max_z_A"])
    m3_z = float(at_100.loc["微米 M3*", "ag_max_z_A"])
    axes[3].axvline(100, color="#777777", lw=0.9, ls=":", alpha=0.8)
    axes[3].text(
        0.98, 0.97,
        f"100 ps：纳米 {b_z:.2f} Å；微米 {m3_z:.2f} Å；纳米高 {b_z-m3_z:.2f} Å",
        transform=axes[3].transAxes, ha="right", va="top", fontsize=9.5,
        bbox={"facecolor": "white", "alpha": 0.92, "edgecolor": "none"},
    )

    fig.suptitle("Ag 表面脱离与喷溅候选统计（0–200 ps；0–150 ps 加热，150–200 ps 冷却）", fontsize=15)
    fig.savefig(PNG, dpi=600, bbox_inches="tight")
    fig.savefig(PDF, bbox_inches="tight")
    fig.savefig(TIFF, dpi=600, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    print(f"已输出：{PNG}\n已输出：{PDF}\n已输出：{TIFF}")
    print(f"100 ps Ag zmax: 纳米 B={b_z:.6f} Å, 微米 M3*={m3_z:.6f} Å, delta={b_z-m3_z:.6f} Å")


if __name__ == "__main__":
    main()
