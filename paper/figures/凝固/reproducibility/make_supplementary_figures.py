#!/usr/bin/env python3
"""Create supplementary figures and a compact quantitative summary."""
from __future__ import annotations

import csv
import json
import os
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch

REPO_ROOT = Path(__file__).resolve().parents[4]
RUN_ROOT = Path(os.environ.get('B_RESTART_RUN', REPO_ROOT.parent / 'B' / 'restart_run')).expanduser().resolve()
ROOT = RUN_ROOT / 'final_analysis'
FIG = ROOT / 'figures'
FIG.mkdir(exist_ok=True)

plt.rcParams.update({
    'font.family': 'serif', 'font.serif': ['Noto Serif CJK SC', 'Noto Serif CJK JP', 'DejaVu Serif'],
    'font.size': 8, 'axes.labelsize': 9, 'axes.titlesize': 9,
    'legend.fontsize': 7, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
    'axes.linewidth': .8, 'figure.facecolor': 'white', 'axes.facecolor': 'white',
    'savefig.facecolor': 'white', 'savefig.edgecolor': 'white',
})


def read_csv(path):
    with path.open(newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f))


def save(fig, name):
    fig.savefig(FIG / f'{name}.png', dpi=600, bbox_inches='tight')
    fig.savefig(FIG / f'{name}.tiff', dpi=600, bbox_inches='tight', pil_kwargs={'compression': 'tiff_lzw'})
    fig.savefig(FIG / f'{name}.pdf', bbox_inches='tight')
    plt.close(fig)


def f(row, key):
    try:
        return float(row[key])
    except (ValueError, TypeError, KeyError):
        return np.nan


def stage_short(s):
    return {
        '初始平衡 300 K': '初始 300 K',
        '停热时核心约 1600 K': '停热 1600 K',
        '冷却至约 1400 K': '冷却 1400 K',
        '冷却至约 1200 K': '冷却 1200 K',
        '冷却至约 800 K': '冷却 800 K',
        '达到 330 K 目标': '最终 330 K',
    }.get(s, s)


def main():
    # MSD from 300 K and after the laser is shut off.
    motion = read_csv(ROOT / 'atom_motion_timeseries.csv')
    t = np.array([f(r, 'time_ps') for r in motion])
    m0 = np.array([f(r, 'MSD_from_300K_A2') for r in motion])
    moff = np.array([f(r, 'MSD_from_heating_stop_A2') for r in motion])
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    ax.plot(t, m0, color='#277da1', lw=1.15, label='相对初始 300 K 状态')
    good = np.isfinite(moff)
    ax.plot(t[good], moff[good], color='#d1495b', lw=1.1, label='相对停热状态')
    ax.axvline(16.861, color='#555555', ls='--', lw=.8)
    ax.set(xlabel='自加热开始时间（ps）', ylabel='Ag 牛顿层均方位移（Å²）',
           title='Ag 原子迁移（x/y 周期展开并扣除骨架整体漂移）')
    ax.legend(frameon=False)
    ax.grid(alpha=.15)
    save(fig, '14_Ag_MSD')

    # Bone-to-Ag proximity comparisons within a matched heated cylinder and depth band.
    prox = read_csv(ROOT / 'skeleton_proximity_groups.csv')
    groups = ['0-5 A', '5-10 A', '>10 A']
    group_labels = {'0-5 A': '0–5 Å', '5-10 A': '5–10 Å', '>10 A': '>10 Å'}
    colors = {'0-5 A': '#277da1', '5-10 A': '#f4a261', '>10 A': '#43aa8b'}
    metrics = [
        ('kinetic_temperature_K', '动能温度（K）', '（一）不同距离组 Ag 动能温度'),
        ('MSD_5ps_A2', '5 ps 均方位移（Å²）', '（二）不同距离组 Ag 均方位移'),
        ('liquid_like_candidate_fraction', '类液态候选比例', '（三）类液态候选比例'),
        ('FCC_fraction', 'FCC 结构比例', '（四）FCC 结构恢复比例'),
    ]
    fig, axs = plt.subplots(2, 2, figsize=(9.3, 6.1))
    for ax, (key, ylabel, title) in zip(axs.flat, metrics):
        for group in groups:
            rows = [r for r in prox if r['nearest_skeleton_atom_center_distance'] == group]
            rows.sort(key=lambda r: f(r, 'time_ps'))
            # A single atom cannot support a regional mean; preserve its N in CSV, omit it here.
            rows = [r for r in rows if int(float(r['N_Ag'])) >= 20]
            if not rows:
                continue
            ax.plot([f(r, 'time_ps') for r in rows], [f(r, key) for r in rows],
                    marker='o', ms=3, lw=1.0, color=colors[group], label=group_labels[group])
            if key == 'kinetic_temperature_K':
                for r in rows:
                    n = int(float(r['N_Ag']))
                    ax.annotate(f'n={n}', (f(r, 'time_ps'), f(r, key)), xytext=(2, 3),
                                textcoords='offset points', fontsize=5, color=colors[group])
        ax.set(xlabel='自加热开始时间（ps）', ylabel=ylabel, title=title)
        ax.grid(alpha=.14)
        if key == 'liquid_like_candidate_fraction' or key == 'FCC_fraction': ax.set_ylim(-.04, 1.04)
    axs[0, 0].legend(frameon=False, fontsize=6.5, loc='best')
    fig.suptitle('匹配受热区域中 Ag 随 Ti3SiC2 骨架距离的变化（径向 ≤30 Å，z=160–200 Å）', y=.995)
    fig.text(.5, .005, '距离按最近骨架原子中心计算；样本数 N<20 的组不绘制均值。',
             ha='center', fontsize=7)
    save(fig, '15_skeleton_proximity_comparison')

    # Stage-wise candidate fraction and estimated largest candidate pool geometry.
    pool = read_csv(ROOT / 'liquid_pool_metrics.csv')
    pool.sort(key=lambda r: f(r, 'time_ps'))
    x = np.array([f(r, 'time_ps') for r in pool])
    labels = [stage_short(r['stage']) for r in pool]
    frac = np.array([f(r, 'liquid_like_candidate_fraction') for r in pool])
    vol = np.array([f(r, 'largest_candidate_volume_A3_est') for r in pool])
    fig, axs = plt.subplots(2, 2, figsize=(9.3, 6.1))
    axs[0, 0].plot(x, frac, color='#d1495b', marker='o', ms=3.5, lw=1.1)
    axs[0, 0].set(xlabel='时间（ps）', ylabel='类液态候选比例', title='（一）多指标联合筛选')
    axs[0, 0].set_ylim(-.03, 1.03)
    axs[0, 1].plot(x, vol, color='#6a4c93', marker='o', ms=3.5, lw=1.1)
    axs[0, 1].set(xlabel='时间（ps）', ylabel='最大候选团簇体积估计（Å³）', title='（二）最大连通候选团簇')
    for key, label, color in [
        ('largest_candidate_width_x_A', 'x 向宽度', '#277da1'),
        ('largest_candidate_width_y_A', 'y 向宽度', '#43aa8b'),
        ('largest_candidate_depth_z_A', 'z 向深度', '#f4a261'),
    ]:
        axs[1, 0].plot(x, [f(r, key) for r in pool], marker='o', ms=3, lw=1.0, label=label, color=color)
    axs[1, 0].set(xlabel='时间（ps）', ylabel='最大候选团簇尺寸（Å）', title='（三）候选团簇范围')
    axs[1, 0].legend(frameon=False)
    axs[1, 1].axis('off')
    table_data = [[lab, f"{100*v:.1f}%", f"{float(r['liquid_like_candidate_Ag']):.0f}",
                   f"{float(r['largest_candidate_cluster_atoms']):.0f}"]
                  for lab, v, r in zip(labels, frac, pool)]
    table = axs[1, 1].table(cellText=table_data, colLabels=['阶段', '候选比例', '候选原子数', '最大团簇原子数'],
                            loc='center', cellLoc='center', colLoc='center')
    table.auto_set_font_size(False); table.set_fontsize(6.5); table.scale(1.0, 1.35)
    axs[1, 1].set_title('（四）阶段汇总；筛选候选值', pad=12)
    fig.suptitle('类液态候选与连通团簇演化（不等同于真实液相比例）', y=.995)
    for ax in axs.flat[:3]: ax.grid(alpha=.14)
    save(fig, '16_liquid_candidate_pool_evolution')

    # Actual saved PTM/Q6/motion fields for a six-state spatial view; visual points are sampled.
    stage_files = sorted(ROOT.glob('stage_*_structure.npz'))
    pool = read_csv(ROOT / 'liquid_pool_metrics.csv')
    pool.sort(key=lambda r: f(r, 'time_ps'))
    sk = None
    fig = plt.figure(figsize=(10.8, 6.5))
    color = '#d1495b'
    for i, (path, record) in enumerate(zip(stage_files, pool), 1):
        with np.load(path) as z:
            p = np.asarray(z['Ag_position_A'])
            st = np.asarray(z['Ag_structure_type'])
            q6 = np.asarray(z['Ag_averaged_Q6'])
            disp = np.asarray(z['Ag_displacement_from_previous_5ps_A'])
            skel = np.asarray(z['skeleton_position_A'])
        dt = f(record, 'actual_displacement_interval_ps')
        cand = (st != 1) & (q6 < .30) & (disp > np.sqrt(max(dt, 0)/5.0)) & (p[:, 2] >= 40) & (p[:, 2] <= 200)
        idx = np.flatnonzero(cand)
        rng = np.random.default_rng(700 + i)
        if len(idx) > 4500: idx = rng.choice(idx, 4500, replace=False)
        skidx = rng.choice(len(skel), min(6000, len(skel)), replace=False) if len(skel) else []
        ax = fig.add_subplot(2, 3, i, projection='3d')
        if len(skidx): ax.scatter(skel[skidx, 0], skel[skidx, 1], skel[skidx, 2], s=.3, c='#888888', alpha=.12, depthshade=False)
        if len(idx): ax.scatter(p[idx, 0], p[idx, 1], p[idx, 2], s=1.1, c=color, alpha=.6, depthshade=False)
        ax.set(xlim=(0,200), ylim=(0,200), zlim=(0,220), xlabel='x 坐标（Å）', ylabel='y 坐标（Å）', zlabel='z 坐标（Å）',
               title=f'{stage_short(record["stage"])}\n候选原子数={int(float(record["liquid_like_candidate_Ag"])):,}，图示={len(idx):,}')
        ax.view_init(24, -58); ax.set_box_aspect((1,1,1.1)); ax.tick_params(labelsize=5, pad=-2)
    fig.legend(handles=[Patch(facecolor=color, label='类液态候选筛选结果'),
                        Patch(facecolor='#888888', alpha=.35, label='Ti3SiC2 骨架（抽样显示）')],
               loc='lower center', ncol=2, frameon=False)
    fig.suptitle('保存阶段的空间候选团簇（PTM、Q6、位移联合判定；图中抽样显示）', y=.99)
    save(fig, '17_liquid_candidate_3D_stages')

    # Electron-lattice temperature difference along z from actual TTM-grid summaries.
    depth = read_csv(ROOT / 'temperature_by_depth.csv')
    fig, ax = plt.subplots(figsize=(7.2, 3.8))
    for z in [55, 105, 155, 195]:
        times = np.array([f(r, 'time_ps') for r in depth])
        delta = np.array([f(r, f'electron_z{z}_K') - f(r, f'lattice_z{z}_K') for r in depth])
        ax.plot(times, delta, lw=1.0, label=f'z = {z} Å')
    ax.axhline(0, color='black', lw=.7)
    ax.axvline(16.861, color='#555555', ls='--', lw=.8)
    ax.set(xlabel='自加热开始时间（ps）', ylabel='电子温度 − 晶格温度（K）',
           title='不同深度的电子—晶格温差')
    ax.legend(ncol=2, frameon=False); ax.grid(alpha=.14)
    save(fig, '18_electron_lattice_temperature_difference')

    # Surface geometry proxies and material above the initial free surface.
    surface = read_csv(ROOT / 'surface_metrics.csv')
    sx = np.arange(len(surface)); sl = [stage_short(r['stage']) for r in surface]

    # Clear, aligned 3×3 panel: same camera, crop, and height scale in every row.
    stage_archives = sorted(ROOT.glob('stage_*_structure.npz'))
    fig = plt.figure(figsize=(11.4, 8.7), layout='constrained')
    gs = fig.add_gridspec(3, 3, width_ratios=(1.0, 1.15, 1.0), height_ratios=(1, 1, 1))
    surface_cmap = plt.get_cmap('viridis')
    top_image = None
    for i, (archive, row) in enumerate(zip(stage_archives, surface)):
        with np.load(archive) as z:
            p = np.asarray(z['Ag_position_A'])
            skeleton = np.asarray(z['skeleton_position_A'])
        n = 50
        h = np.full((n, n), -np.inf)
        valid = (p[:, 2] >= 130.0) & (p[:, 2] <= 240.0)
        q = p[valid]
        ix = np.clip((q[:, 0] / 4.0).astype(int), 0, n - 1)
        iy = np.clip((q[:, 1] / 4.0).astype(int), 0, n - 1)
        np.maximum.at(h, (ix, iy), q[:, 2])
        h[~np.isfinite(h)] = np.nan
        ax0 = fig.add_subplot(gs[i, 0])
        top_image = ax0.imshow(h.T, origin='lower', extent=(0, 200, 0, 200), cmap=surface_cmap,
                               vmin=130, vmax=240, interpolation='nearest', aspect='equal')
        ax0.set(xlim=(0, 200), ylim=(0, 200), xlabel='x 坐标（Å）', ylabel='y 坐标（Å）', title=sl[i])
        ax0.tick_params(labelsize=6)

        ax1 = fig.add_subplot(gs[i, 1])
        slab = np.abs(p[:, 1] - 100.0) <= 5.0
        skslab = np.abs(skeleton[:, 1] - 100.0) <= 5.0
        skidx = np.flatnonzero(skslab)
        if len(skidx) > 18000: skidx = np.random.default_rng(801+i).choice(skidx, 18000, replace=False)
        aidx = np.flatnonzero(slab & (p[:, 2] <= 260.0))
        if len(aidx) > 18000: aidx = np.random.default_rng(901+i).choice(aidx, 18000, replace=False)
        ax1.scatter(skeleton[skidx, 0], skeleton[skidx, 2], s=.35, c='#888888', alpha=.22, linewidths=0)
        ax1.scatter(p[aidx, 0], p[aidx, 2], s=.7, c='#1768ac', alpha=.55, linewidths=0)
        ax1.axhline(200, color='black', ls=':', lw=.65)
        ax1.set(xlim=(0, 200), ylim=(0, 260), xlabel='x 坐标（Å）', ylabel='z 坐标（Å）')
        ax1.tick_params(labelsize=6)

        ax2 = fig.add_subplot(gs[i, 2], projection='3d')
        xx, yy = np.meshgrid(np.arange(n) * 4 + 2, np.arange(n) * 4 + 2, indexing='ij')
        ax2.plot_surface(xx, yy, h, cmap=surface_cmap, vmin=130, vmax=240,
                         linewidth=0, antialiased=False, rcount=50, ccount=50)
        ax2.set(xlim=(0, 200), ylim=(0, 200), zlim=(130, 240))
        ax2.view_init(26, -58); ax2.set_box_aspect((1, 1, .65))
        ax2.set_xlabel('x 坐标（Å）', labelpad=-5, fontsize=6); ax2.set_ylabel('y 坐标（Å）', labelpad=-5, fontsize=6)
        ax2.set_zlabel('z 坐标（Å）', labelpad=-2, fontsize=6); ax2.tick_params(labelsize=5, pad=-2)
        if i == 0:
            ax0.set_title('俯视：Ag 顶部包络', fontsize=8)
            ax1.set_title('中心截面：y = 100 ± 5 Å', fontsize=8)
            ax2.set_title('三维表面高度', fontsize=8)
    if top_image is not None:
        cb = fig.colorbar(top_image, ax=[fig.axes[j] for j in (0, 3, 6)], fraction=.04, pad=.02)
        cb.set_label('Ag 顶部 z 坐标（Å）', fontsize=7); cb.ax.tick_params(labelsize=6)
    fig.suptitle('初始、停热和目标状态下的 Ag 表面形貌', fontsize=11)
    save(fig, '11_surface_morphology_9panel')

    fig, axs = plt.subplots(1, 3, figsize=(9.6, 3.4))
    axs[0].plot(sx, [f(r, 'Ra_A') for r in surface], marker='o', label='Ra')
    axs[0].plot(sx, [f(r, 'Rq_A') for r in surface], marker='s', label='Rq')
    axs[0].set(ylabel='表面包络粗糙度（Å）', title='（一）表面包络粗糙度')
    axs[0].legend(frameon=False)
    axs[1].bar(sx-.16, [f(r, 'max_pit_depth_vs_initial_A_overlap_only') for r in surface], width=.32, label='最大凹陷')
    axs[1].bar(sx+.16, [f(r, 'max_protrusion_vs_initial_A_overlap_only') for r in surface], width=.32, label='最大凸起')
    axs[1].set(ylabel='相对初始高度变化（Å）', title='（二）共同覆盖网格的高度变化')
    axs[1].legend(frameon=False, fontsize=6)
    axs[2].bar(sx-.18, [f(r, 'Ag_atoms_above_z205A') for r in surface], width=.36, label='z>205 Å 的原子')
    axs[2].bar(sx+.18, [f(r, 'detached_cluster_atoms_proxy') for r in surface], width=.36, label='分离团簇候选原子')
    axs[2].set(ylabel='Ag 原子数', title='（三）原始表面以上的 Ag')
    axs[2].legend(frameon=False, fontsize=6)
    for ax in axs:
        ax.set_xticks(sx, sl, rotation=20, ha='right'); ax.grid(axis='y', alpha=.14)
    fig.suptitle('表面形貌与表面以上 Ag 指标（封闭模拟盒；未删除原子）', y=1.02)
    save(fig, '19_surface_and_detachment_metrics')

    # One long-form numeric table to keep all key rows machine-readable.
    summary_rows = []
    for r in pool:
        summary_rows.append({'stage': r['stage'], 'time_ps': r['time_ps'], 'category': 'liquid_like_candidate',
                             'metric': 'candidate_fraction', 'value': r['liquid_like_candidate_fraction'],
                             'unit': 'fraction', 'sample_N': r['eligible_Newton_Ag'], 'method_note': 'PTM!=FCC, averaged Q6<0.30, displacement threshold scaled to actual saved interval'})
        for key, unit in [('largest_candidate_cluster_atoms','atoms'),('largest_candidate_volume_A3_est','A^3'),
                          ('largest_candidate_width_x_A','A'),('largest_candidate_width_y_A','A'),('largest_candidate_depth_z_A','A')]:
            summary_rows.append({'stage': r['stage'], 'time_ps': r['time_ps'], 'category': 'liquid_like_candidate',
                                 'metric': key, 'value': r[key], 'unit': unit,
                                 'sample_N': r['eligible_Newton_Ag'], 'method_note': 'largest connected candidate component; approximate atomic volume'})
    for r in surface:
        for key, unit in [('Ra_A','A'),('Rq_A','A'),('max_pit_depth_vs_initial_A_overlap_only','A'),
                          ('max_protrusion_vs_initial_A_overlap_only','A'),('surface_depression_volume_proxy_A3_overlap_only','A^3'),
                          ('Ag_atoms_above_z205A','atoms'),('detached_cluster_atoms_proxy','atoms'),
                          ('largest_detached_cluster_atoms_proxy','atoms')]:
            summary_rows.append({'stage': r['stage'], 'time_ps': r['time_ps'], 'category': 'surface_proxy',
                                 'metric': key, 'value': r[key], 'unit': unit, 'sample_N': 138762,
                                 'method_note': 'geometric upper-envelope or connectivity proxy; no atom deletion'})
    for r in prox:
        for key, unit in [('kinetic_temperature_K','K'),('MSD_5ps_A2','A^2'),('FCC_fraction','fraction'),
                          ('liquid_like_candidate_fraction','fraction')]:
            summary_rows.append({'stage': r['stage'], 'time_ps': r['time_ps'], 'category': r['nearest_skeleton_atom_center_distance'],
                                 'metric': key, 'value': r[key], 'unit': unit, 'sample_N': r['N_Ag'],
                                 'method_note': r['matched_region']+'; distance is to nearest skeleton atom center'})
    with (ROOT / 'quantitative_summary.csv').open('w', newline='', encoding='utf-8') as fobj:
        w = csv.DictWriter(fobj, fieldnames=list(summary_rows[0])); w.writeheader(); w.writerows(summary_rows)

    print(f'Wrote supplementary figures and quantitative_summary.csv under {ROOT}')


if __name__ == '__main__':
    main()
