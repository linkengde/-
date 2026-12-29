#!/usr/bin/env python3
"""Publication-style thermal and energy figures for the completed B run."""
from __future__ import annotations

import csv
import os
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[4]
RUN_ROOT = Path(os.environ.get('B_RESTART_RUN', REPO_ROOT.parent / 'B' / 'restart_run')).expanduser().resolve()
ROOT = RUN_ROOT / 'final_analysis'
FIG = ROOT / 'figures'
FIG.mkdir(exist_ok=True)
METRICS = ROOT / 'metrics_with_ptm.csv'
LIQUID = ROOT / 'liquid_like_candidates.csv'

plt.rcParams.update({
    'font.family': 'serif', 'font.serif': ['Noto Serif CJK SC', 'Noto Serif CJK JP', 'DejaVu Serif'],
    'font.size': 9, 'axes.labelsize': 10, 'axes.titlesize': 10,
    'legend.fontsize': 8, 'xtick.labelsize': 8, 'ytick.labelsize': 8,
    'axes.linewidth': 0.8, 'figure.facecolor': 'white', 'axes.facecolor': 'white',
    'savefig.facecolor': 'white', 'savefig.edgecolor': 'white',
})


def read_csv(path):
    with path.open(newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f))


def values(rows, key):
    x, y = [], []
    for r in rows:
        try:
            val = float(r[key])
        except (ValueError, TypeError, KeyError):
            continue
        if np.isfinite(val):
            x.append(float(r['time_ps']))
            y.append(val)
    return np.asarray(x), np.asarray(y)


def save(fig, name):
    fig.savefig(FIG / f'{name}.png', dpi=600, bbox_inches='tight')
    fig.savefig(FIG / f'{name}.tiff', dpi=600, bbox_inches='tight', pil_kwargs={'compression': 'tiff_lzw'})
    fig.savefig(FIG / f'{name}.pdf', bbox_inches='tight')
    plt.close(fig)


def selected_fields():
    root = RUN_ROOT
    segments = [
        ('enhanced', lambda t: t <= 17),
        ('enhanced_cooling_dynamic_batched', lambda t: t <= 230),
        ('enhanced_cooling_dynamic_vacuum4000', lambda t: 231 <= t <= 290),
        ('enhanced_cooling_dynamic_vacuum4000_resumed', lambda t: 291 <= t <= 310),
        ('enhanced_cooling_dynamic_vacuum4000_resumed2', lambda t: 311 <= t <= 320),
        ('enhanced_cooling_dynamic_vacuum4000_autoresume_004', lambda t: t >= 321),
    ]
    by_step = {}
    for name, accept in segments:
        for p in (root / name / 'temperature_fields').glob('step_*.npz'):
            with np.load(p) as z:
                step = int(z['step'])
                t = float(z['time_ps'])
            if accept(t):
                by_step[step] = (t, p)
    return sorted(by_step.values())


def main():
    rows = read_csv(METRICS)

    # Heating, source shutoff, and reinforced cooling.
    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(7.2, 5.5), sharex=True,
                                  gridspec_kw={'height_ratios': [2.1, 1]})
    t, y = values(rows, 'Ag_T_newton_mean_K')
    ax.plot(t, y, color='#1768ac', lw=1.35, label='牛顿层映射 Ag')
    t, y = values(rows, 'Ag_T_source_weighted_K')
    ax.plot(t, y, color='#d1495b', lw=1.0, alpha=0.85, label='高斯热源核心加权 Ag')
    t, y = values(rows, 'Te_mean_K')
    ax.plot(t, y, color='#6c757d', lw=1.0, label='电子平均温度')
    ax.axvspan(0, 16.861, color='#f4a261', alpha=0.12, label='激光加热阶段')
    ax.axvline(16.861, color='#9b2226', ls='--', lw=0.9)
    ax.axhline(300, color='black', ls=':', lw=0.8)
    ax.axhline(330, color='#2a9d8f', ls='--', lw=0.9)
    ax.set_ylabel('温度（K）')
    ax.set_ylim(250, None)
    ax.legend(ncol=2, frameon=False, loc='upper right')
    ax.text(18, ax.get_ylim()[1] * 0.93, '16.861 ps 关闭热源', color='#9b2226', fontsize=8)
    t, y = values(rows, 'Ag_T_newton_1ps_mean_K')
    ax2.plot(t, y, color='#1768ac', lw=1.25, label='1 ps 移动平均')
    ax2.axhline(330, color='#2a9d8f', ls='--', lw=0.9, label='330 K 目标')
    ax2.axvline(441.345, color='#9b2226', ls=':', lw=0.9)
    ax2.set(xlabel='自加热开始时间（ps）', ylabel='Ag 温度（K）')
    ax2.legend(frameon=False, loc='upper right')
    save(fig, '01_temperature_heating_cooling')

    # Cooling rate from a 5 ps smoothed moving-average lattice temperature.
    t, y = values(rows, 'Ag_T_newton_1ps_mean_K')
    keep = (t >= 16.861)
    t, y = t[keep], y[keep]
    kernel = np.ones(5) / 5
    smooth = np.convolve(np.pad(y, (2, 2), mode='edge'), kernel, mode='valid')
    rate = -np.gradient(smooth, t)
    with (ROOT / 'cooling_rate_data.csv').open('w', newline='', encoding='utf-8') as f:
        w = csv.writer(f); w.writerow(['time_ps', 'Ag_1ps_mean_K', 'Ag_1ps_mean_smoothed_5ps_K', 'cooling_rate_K_per_ps'])
        w.writerows(zip(t, y, smooth, rate))
    fig, ax = plt.subplots(figsize=(7.2, 3.4))
    ax.plot(t, rate, color='#6a4c93', lw=1.1)
    ax.axhline(0, color='black', lw=0.7)
    ax.axvline(441.345, color='#9b2226', ls=':', lw=0.9)
    ax.set(xlabel='自加热开始时间（ps）', ylabel='冷却速率（K/ps）',
           title='Ag 牛顿层冷却速率（5 ps 平滑导数）')
    save(fig, '02_cooling_rate')

    # Accumulated heat source and the two sink channels; final exact values are in run_summary.json.
    t, boundary = values(rows, 'electronic_boundary_heat_out_eV')
    _, bath = values(rows, 'sink_langevin_total_eV')
    _, source = values(rows, 'source_input_total_eV')
    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(7.2, 5.0), sharex=True,
                                  gridspec_kw={'height_ratios': [2, 1]})
    ax.plot(t, source, color='#e76f51', lw=1.15, label='累计激光输入能量')
    ax.plot(t, boundary, color='#277da1', lw=1.15, label='电子基底边界散热')
    ax.plot(t, bath, color='#43aa8b', lw=1.15, label='Langevin 晶格热浴散热')
    ax.set_ylabel('累计能量（eV）')
    ax.legend(frameon=False, ncol=1)
    _, residual = values(rows, 'system_energy_balance_residual_eV')
    ax2.plot(t, residual, color='#6c757d', lw=1.0)
    ax2.axhline(0, color='black', lw=0.7)
    ax2.axvline(441.345, color='#9b2226', ls=':', lw=0.9)
    ax2.set(xlabel='自加热开始时间（ps）', ylabel='能量平衡残差（eV）')
    save(fig, '03_energy_balance')

    # Temperature profiles at distinct depths using the saved TTM field summaries.
    fields = selected_fields()
    requested_z = [55, 105, 155, 195]
    depth_rows = []
    for t, p in fields:
        with np.load(p) as z:
            zc = np.asarray(z['z_center_A'], float)
            tl = np.asarray(z['lattice_z_mean_K'], float)
            te = np.asarray(z['electron_z_mean_K'], float)
        row = {'time_ps': t}
        for depth in requested_z:
            i = int(np.argmin(np.abs(zc - depth)))
            row[f'lattice_z{depth}_K'] = float(tl[i])
            row[f'electron_z{depth}_K'] = float(te[i])
        depth_rows.append(row)
    depth_path = ROOT / 'temperature_by_depth.csv'
    with depth_path.open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(depth_rows[0])); w.writeheader(); w.writerows(depth_rows)
    fig, ax = plt.subplots(figsize=(7.2, 3.7))
    colors = ['#277da1', '#43aa8b', '#f9c74f', '#f94144']
    for depth, color in zip(requested_z, colors):
        ax.plot([r['time_ps'] for r in depth_rows], [r[f'lattice_z{depth}_K'] for r in depth_rows],
                marker='.', ms=2.8, lw=0.9, color=color, label=f'z = {depth} Å')
    ax.axhline(330, color='black', ls='--', lw=0.8)
    ax.set(xlabel='自加热开始时间（ps）', ylabel='映射 Ag 晶格温度（K）',
           title='不同深度的晶格温度')
    ax.legend(ncol=2, frameon=False)
    save(fig, '04_temperature_by_depth')

    # 3D lattice-temperature cloud at representative saved stages.
    targets = [17, 25, 45, 110, 200, 300, 380, 441]
    chosen = []
    for target in targets:
        if not fields: continue
        chosen.append(min(fields, key=lambda q: abs(q[0] - target)))
    fig = plt.figure(figsize=(11.0, 6.6))
    norm = Normalize(vmin=300, vmax=1600)
    cmap = plt.get_cmap('inferno')
    for j, (t, p) in enumerate(chosen, 1):
        with np.load(p) as z:
            lattice = np.asarray(z['lattice_temperature_K'], float)
            frac = np.asarray(z['ag_fraction'], float)
        ix, iy, iz = np.indices(lattice.shape)
        mask = frac > 0.015
        ax = fig.add_subplot(2, 4, j, projection='3d')
        ax.scatter((ix[mask] + .5) * 10, (iy[mask] + .5) * 10, (iz[mask] + .5) * 10,
                   c=lattice[mask], cmap=cmap, norm=norm, s=5, alpha=.75, depthshade=False,
                   linewidths=0)
        ax.set(xlim=(0, 200), ylim=(0, 200), zlim=(0, 200), title=f'{t:.0f} ps')
        ax.set_xlabel('x 坐标（Å）', labelpad=-2); ax.set_ylabel('y 坐标（Å）', labelpad=-2); ax.set_zlabel('z 坐标（Å）', labelpad=-2)
        ax.view_init(elev=25, azim=-55)
        ax.set_box_aspect((1, 1, 1))
        ax.tick_params(labelsize=6, pad=-2)
    sm = matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap)
    cb = fig.colorbar(sm, ax=fig.axes, fraction=.025, pad=.02)
    cb.set_label('晶格温度（K）')
    fig.suptitle('Ag 晶格三维温度场（初始 TTM 网格）', y=.99)
    save(fig, '05_temperature_cloud_3d')

    # PTM disorder and the combined liquid-like candidate screen are shown separately.
    t, disorder = values(rows, 'Ag_melt_fraction_baseline_relative')
    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(7.2, 5.4), sharex=False)
    ax.plot(t, disorder, color='#8338ec', marker='.', ms=2.5, lw=0.8)
    ax.set(xlabel='自加热开始时间（ps）', ylabel='相对基线的非 FCC 比例',
           title='PTM 结构无序度估计（不等同于液相比例）')
    liquid_rows = read_csv(LIQUID)
    lt, lf = values(liquid_rows, 'liquid_candidate_fraction_Q6_lt_0p30_disp_gt_1A')
    ax2.plot(lt, lf, marker='o', ms=3.2, lw=1, color='#d1495b', label='非 FCC + 平均 Q6 < 0.30 + 5 ps 位移 > 1 Å')
    ax2.fill_between(lt, values(liquid_rows, 'strict_candidate_fraction_Q6_lt_0p25_disp_gt_1p5A')[1],
                     values(liquid_rows, 'relaxed_candidate_fraction_Q6_lt_0p35_disp_gt_0p75A')[1],
                     color='#d1495b', alpha=.14, label='阈值敏感性范围')
    ax2.set(xlabel='自加热开始时间（ps）', ylabel='类液态候选比例',
            title='PTM、Q6 与位移联合筛选')
    ax2.legend(frameon=False, fontsize=7)
    save(fig, '06_disorder_and_liquid_candidate')

    print(f'Figures saved under {FIG}')
    print(f'PTM points: {len(t)} liquid candidate sample points: {len(liquid_rows)}')


if __name__ == '__main__':
    main()
