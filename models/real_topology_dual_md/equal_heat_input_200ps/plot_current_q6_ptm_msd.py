#!/usr/bin/env python3
"""将当前 B/M3* 模型的 Q6、PTM-FCC、MSD CSV 排成一张三联图。"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager


def set_chinese_font() -> None:
    """优先使用仓库运行环境常见的 Noto 中文字体。"""
    candidates = (
        "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
        "/usr/share/fonts/truetype/noto/NotoSansCJK-Regular.ttc",
        "/usr/share/fonts/truetype/wqy/wqy-microhei.ttc",
    )
    for path in candidates:
        if Path(path).is_file():
            font_manager.fontManager.addfont(path)
            plt.rcParams["font.family"] = font_manager.FontProperties(fname=path).get_name()
            return
    plt.rcParams["font.sans-serif"] = ["Noto Sans CJK SC", "SimHei", "DejaVu Sans"]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "current_q6_ptm_msd_0_40ps" / "Q6_PTM_MSD_current_model.csv")
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent / "current_q6_ptm_msd_0_40ps")
    args = parser.parse_args()
    with args.data.open("r", encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    time = [float(row["时间(ps)"]) for row in rows]
    columns = (
        ("纳米B_Q6", "微米M3*_Q6", "Ag平均 Q6", "(a) Ag局部取向有序度"),
        ("纳米B_PTM_FCC(%)", "微米M3*_PTM_FCC(%)", "PTM-FCC占比（%）", "(b) PTM晶体结构识别"),
        ("纳米B_MSD(Å²)", "微米M3*_MSD(Å²)", "Ag MSD（Å²）", "(c) Ag迁移程度"),
    )
    blue, red = "#2878B5", "#E64B35"
    set_chinese_font()
    plt.rcParams.update({"axes.unicode_minus": False, "font.size": 10})
    fig, axes = plt.subplots(1, 3, figsize=(12.8, 4.0), constrained_layout=True)
    for ax, (b_col, m_col, ylabel, title) in zip(axes, columns):
        ax.plot(time, [float(r[b_col]) for r in rows], color=blue, marker="o",
                markersize=4, linewidth=1.8, linestyle="-", label="纳米 B")
        ax.plot(time, [float(r[m_col]) for r in rows], color=red, marker="o",
                markersize=4, linewidth=1.8, linestyle="-", label="微米 M3*")
        ax.set_title(title, fontsize=11, pad=8)
        ax.set_xlabel("时间（ps）")
        ax.set_ylabel(ylabel)
        ax.set_xlim(0, 40)
        ax.set_xticks(range(0, 41, 5))
        ax.grid(True, color="#B8B8B8", alpha=0.35, linewidth=0.7)
        ax.legend(loc="upper left", frameon=True, framealpha=0.9, fontsize=9)
    fig.suptitle("Ag熔化与迁移的结构证据", fontsize=14)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output_dir / "Q6_PTM_MSD_current_model_0_40ps.png", dpi=320, bbox_inches="tight")
    fig.savefig(args.output_dir / "Q6_PTM_MSD_current_model_0_40ps.pdf", bbox_inches="tight")
    plt.close(fig)
    print(args.output_dir / "Q6_PTM_MSD_current_model_0_40ps.png")
    print(args.output_dir / "Q6_PTM_MSD_current_model_0_40ps.pdf")


if __name__ == "__main__":
    main()
