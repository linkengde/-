#!/usr/bin/env python3
"""Plot Q6, PTM-FCC and Ag MSD from metrics_0_40ps.csv."""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parent
CSV_PATH = ROOT / "metrics_0_40ps.csv"
PNG_PATH = ROOT / "structure_evidence_q6_ptm_msd_0_40ps.png"
PDF_PATH = ROOT / "structure_evidence_q6_ptm_msd_0_40ps.pdf"

COLORS = {"B": "#2a80b9", "M3_star": "#f34c3b"}
LABELS = {"B": "纳米", "M3_star": "微米"}


def load_rows() -> dict[str, list[dict[str, float]]]:
    rows: dict[str, list[dict[str, float]]] = {"B": [], "M3_star": []}
    with CSV_PATH.open(encoding="utf-8-sig", newline="") as source:
        for row in csv.DictReader(source):
            model = row["model"]
            rows[model].append(
                {
                    "time": float(row["time_ps"]),
                    "q6": float(row["mean_q6"]),
                    "ptm": float(row["ptm_fcc_percent"]),
                    "msd": float(row["ag_msd_A2"]),
                }
            )
    return rows


def main() -> None:
    matplotlib.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Noto Sans CJK JP", "DejaVu Sans"],
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )

    data = load_rows()
    fig, axes = plt.subplots(1, 3, figsize=(16.49, 5.393), dpi=450)
    fig.suptitle("Ag熔化与迁移的结构证据（0–40 ps）", fontsize=19, y=0.985)

    panels = [
        ("q6", "Ag局部取向有序度", "平均 $Q_6$", (0.45, 0.62)),
        ("ptm", "PTM晶体结构识别", "PTM-FCC 占比（%）", (0, 45)),
        ("msd", "Ag迁移程度", "Ag MSD（Å²）", (0, 650)),
    ]
    for ax, (key, title, ylabel, ylim) in zip(axes, panels):
        for model in ("B", "M3_star"):
            series = data[model]
            ax.plot(
                [row["time"] for row in series],
                [row[key] for row in series],
                color=COLORS[model],
                marker="o",
                markersize=6.0,
                linewidth=2.8,
                label=LABELS[model],
            )
        ax.set_title(title, fontsize=16, pad=11)
        ax.set_xlabel("时间（ps）", fontsize=13)
        ax.set_ylabel(ylabel, fontsize=13)
        ax.set_xlim(0, 40)
        ax.set_ylim(*ylim)
        ax.set_xticks(range(0, 41, 5))
        ax.grid(True, color="#b8b8b8", alpha=0.28, linewidth=0.9)
        ax.tick_params(labelsize=11, width=1.1, length=5)
        ax.legend(loc="upper right", fontsize=11.5, frameon=True, markerscale=1.0)
        for spine in ax.spines.values():
            spine.set_linewidth(1.1)

    fig.tight_layout(rect=(0, 0, 1, 0.95), w_pad=1.6)
    fig.savefig(PNG_PATH, dpi=450, facecolor="white")
    fig.savefig(PDF_PATH, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
