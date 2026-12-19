#!/usr/bin/env python3
"""Render the six-panel sputtering comparison from the OVITO-exported CSV."""
from __future__ import annotations

import argparse
import csv
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DEFAULT_OUTPUT = ROOT / "ovito_sputtering_metrics_0_150ps"


def configure_font(matplotlib) -> None:
    from matplotlib import font_manager

    for font_path in (
        Path("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc"),
        Path("/usr/share/fonts/truetype/noto/NotoSansCJK-Regular.ttc"),
    ):
        if font_path.exists():
            font_manager.fontManager.addfont(str(font_path))
            matplotlib.rcParams["font.family"] = font_manager.FontProperties(
                fname=str(font_path)
            ).get_name()
            break
    matplotlib.rcParams["axes.unicode_minus"] = False
    matplotlib.rcParams.update({
        "font.size": 11,
        "axes.titlesize": 13,
        "axes.labelsize": 11,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "legend.fontsize": 9,
        "lines.linewidth": 1.8,
    })


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--target-ps", type=float, default=150.0)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()

    os.environ.setdefault("MPLCONFIGDIR", "/tmp/ag_md_matplotlib_cache")
    os.environ.setdefault("XDG_CACHE_HOME", "/tmp/ag_md_xdg_cache")
    Path(os.environ["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)
    Path(os.environ["XDG_CACHE_HOME"]).mkdir(parents=True, exist_ok=True)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    configure_font(matplotlib)

    output_dir = args.output.resolve()
    csv_path = output_dir / "sputtering_metrics_ovito_0_150ps.csv"
    with csv_path.open(newline="", encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream))

    panels = [
        ("表面以上4Å连通团簇数", "团簇数", "(a) 表面以上 4 Å 连通团簇数"),
        ("团簇中Ag原子总数", "Ag 原子数", "(b) 完全高于初始表面的组分 Ag 总数"),
        ("瞬时动态脱耦判据候选原子数", "瞬时判据筛出原子数", "(c) 原动态判据筛出的 TTM 脱耦原子数"),
        ("Ag最高z_A", "最高 z（Å）", "(d) Ag 最高位置"),
        ("多原子团簇Ag数", "Ag 原子数", "(e) 多原子脱离团簇内 Ag 数"),
        ("最大脱离团簇Ag数", "Ag 原子数", "(f) 最大脱离团簇尺寸"),
    ]
    names = {"nano_model": "纳米", "micro_topology_model": "微米"}
    colors = {"nano_model": "#2468a2", "micro_topology_model": "#ed4b36"}
    fig, axes = plt.subplots(3, 2, figsize=(15.5, 13.0), constrained_layout=True)
    axes = axes.ravel()

    for model in ("nano_model", "micro_topology_model"):
        model_rows = sorted(
            (row for row in rows if row["模型ID"] == model),
            key=lambda row: float(row["时间_ps"]),
        )
        if not model_rows:
            raise RuntimeError(f"CSV 中缺少模型数据：{model}")
        x = [float(row["时间_ps"]) for row in model_rows]
        for ax, (column, ylabel, title) in zip(axes, panels):
            y = [float(row[column]) for row in model_rows]
            ax.plot(x, y, "-", color=colors[model], label=names[model])

    for ax, (_column, ylabel, title) in zip(axes, panels):
        ax.set(title=title, xlabel="时间（ps）", ylabel=ylabel, xlim=(0, args.target_ps))
        ax.set_xticks(np.arange(0, args.target_ps + 0.01, 25.0))
        if args.target_ps == 150:
            ax.axvline(100, color="#777777", linewidth=1.0, linestyle="-")
        ax.grid(alpha=0.24)
        ax.legend(loc="upper left")

    fig.suptitle(f"Ag 表面脱离与喷溅统计（0–{args.target_ps:g} ps）", fontsize=16)
    png = output_dir / f"sputtering_metrics_6panel_0_{args.target_ps:g}ps.png"
    pdf = output_dir / f"sputtering_metrics_6panel_0_{args.target_ps:g}ps.pdf"
    fig.savefig(png, dpi=400, bbox_inches="tight")
    fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)
    print(f"PNG: {png}\nPDF: {pdf}")


if __name__ == "__main__":
    main()
