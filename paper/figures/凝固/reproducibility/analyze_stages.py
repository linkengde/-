#!/usr/bin/env python3
"""Stage snapshots, Ag motion, RDF, scaffold-distance groups and surface proxies."""
from __future__ import annotations

import csv
import gzip
import os
import re
import sys
from pathlib import Path

import freud
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from ovito.io import import_file
from ovito.modifiers import PolyhedralTemplateMatchingModifier
from scipy.spatial import cKDTree

REPO_ROOT = Path(__file__).resolve().parents[4]
RUN_ROOT = Path(os.environ.get('B_RESTART_RUN', REPO_ROOT.parent / 'B' / 'restart_run')).expanduser().resolve()
ROOT = RUN_ROOT
AN = ROOT / 'final_analysis'
FIG = AN / 'figures'
FIG.mkdir(exist_ok=True)
EQ = ROOT / 'equilibrated/B/eq_300K.dump.gz'
MOTION = AN / 'atom_motion_timeseries.csv'
RDF_CSV = AN / 'rdf_data.csv'
PROX_CSV = AN / 'skeleton_proximity_groups.csv'
SURFACE_CSV = AN / 'surface_metrics.csv'
POOL_CSV = AN / 'liquid_pool_metrics.csv'

sys.path.insert(0, str(REPO_ROOT / 'models/ag_ti3sic2_qsgs_1to1_finer'))
from ag_ttm_reference import KB_EV_K, M_VV2E_METAL  # noqa: E402

plt.rcParams.update({
    'font.family': 'serif', 'font.serif': ['Noto Serif CJK SC', 'Noto Serif CJK JP', 'DejaVu Serif'],
    'font.size': 8, 'axes.labelsize': 9, 'axes.titlesize': 9,
    'legend.fontsize': 7, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
    'axes.linewidth': .8, 'figure.facecolor': 'white', 'axes.facecolor': 'white',
    'savefig.facecolor': 'white', 'savefig.edgecolor': 'white',
})

STAGES = [
    ('初始平衡 300 K', EQ, 0.0, 300.0, None),
    ('停热时核心约 1600 K', AN / 'trajectory/frame_00016.861ps_step000034721_heating_off_16.861ps.dump.gz', 16.861, 1600.0226, 10.0),
    ('冷却至约 1400 K', AN / 'trajectory/frame_00025.000ps_step000051000.dump.gz', 25.0, 1403.1599, 20.0),
    ('冷却至约 1200 K', AN / 'trajectory/frame_00045.000ps_step000091000.dump.gz', 45.0, 1197.0841, 40.0),
    ('冷却至约 800 K', AN / 'trajectory/frame_00110.000ps_step000221000.dump.gz', 110.0, None, 105.0),
    ('达到 330 K 目标', AN / 'trajectory/frame_00441.345ps_step000883690_target_330K_441.345ps.dump.gz', 441.345, 329.9912, 435.0),
]

COLORS = {1: '#32a852', 2: '#d1495b', 3: '#277da1', 4: '#8e5ea2', 0: '#f7f7f7'}
LABELS = {1: 'FCC 面心立方', 2: 'HCP 密排六方', 3: 'BCC 体心立方', 4: 'ICO 二十面体', 0: '其他结构'}


def read_dump(path: Path):
    with gzip.open(path, 'rt', encoding='utf-8', errors='replace') as stream:
        n = None
        while True:
            line = stream.readline()
            if not line:
                raise RuntimeError(f'Missing ATOMS section in {path}')
            if line.startswith('ITEM: NUMBER OF ATOMS'):
                n = int(stream.readline())
            if line.startswith('ITEM: BOX BOUNDS'):
                bounds = [list(map(float, stream.readline().split())) for _ in range(3)]
            if line.startswith('ITEM: ATOMS'):
                names = line.split()[2:]
                break
        a = np.loadtxt(stream, max_rows=n)
    ix = {name: i for i, name in enumerate(names)}
    ids = a[:, ix['id']].astype(np.int64)
    types = a[:, ix['type']].astype(np.int32)
    pos = a[:, [ix['x'], ix['y'], ix['z']]].astype(np.float32)
    vel = a[:, [ix['vx'], ix['vy'], ix['vz']]].astype(np.float32)
    order = np.argsort(ids)
    return ids[order], types[order], pos[order], vel[order], bounds


def load_ptm(path: Path):
    pipeline = import_file(str(path))
    pipeline.modifiers.append(PolyhedralTemplateMatchingModifier())
    data = pipeline.compute()
    ids = np.asarray(data.particles['Particle Identifier'], dtype=np.int64)
    types = np.asarray(data.particles['Particle Type'], dtype=np.int32)
    pos = np.asarray(data.particles['Position'], dtype=np.float32)
    vel = np.asarray(data.particles['Velocity'], dtype=np.float32)
    structure = np.asarray(data.particles['Structure Type'], dtype=np.int32)
    lx, ly, lz = float(data.cell.matrix[0, 0]), float(data.cell.matrix[1, 1]), float(data.cell.matrix[2, 2])
    return ids, types, pos, vel, structure, lx, ly, lz


def calc_q6(agpos, lx, ly, lz):
    centered = agpos.copy()
    centered -= np.array([lx / 2, ly / 2, lz / 2], dtype=np.float32)
    box = freud.box.Box(lx, ly, lz)
    box.periodic_z = False
    return np.asarray(freud.order.Steinhardt(l=6, average=True).compute(
        (box, centered), neighbors={'r_max': 3.5}).particle_order)


def savefig(fig, name):
    fig.savefig(FIG / f'{name}.png', dpi=600, bbox_inches='tight')
    fig.savefig(FIG / f'{name}.tiff', dpi=600, bbox_inches='tight', pil_kwargs={'compression': 'tiff_lzw'})
    fig.savefig(FIG / f'{name}.pdf', bbox_inches='tight')
    plt.close(fig)


def map_ids(source_ids, target_ids):
    indices = np.searchsorted(source_ids, target_ids)
    if len(indices) and (indices.max() >= len(source_ids) or not np.array_equal(source_ids[indices], target_ids)):
        raise RuntimeError('Particle IDs differ between saved snapshots')
    return indices


def motion_analysis(newton_ids):
    base_ids, base_types, base_pos, _, _ = read_dump(EQ)
    nidx = map_ids(base_ids, newton_ids)
    newton_initial = base_pos[nidx].copy()
    initial_hot = ((newton_initial[:, 0] - 100) ** 2 + (newton_initial[:, 1] - 100) ** 2 <= 30 ** 2) & (newton_initial[:, 2] >= 160)
    rng = np.random.default_rng(11)
    trace_idx = np.sort(rng.choice(np.flatnonzero(initial_hot), size=min(10, initial_hot.sum()), replace=False))
    trace_ids = newton_ids[trace_idx]
    paths = []
    timeline = []
    frames = []
    for p in (AN / 'trajectory').glob('frame_*.dump.gz'):
        m = re.search(r'frame_([0-9.]+)ps_step(\d+)', p.name)
        if m:
            frames.append((float(m.group(1)), int(m.group(2)), p))
    frames.sort(key=lambda q: (q[0], q[1]))
    prev_pos = base_pos.copy()
    unwrapped = base_pos.astype(np.float64).copy()
    off_ref = None
    final_motion = None
    stop_motion = None
    ever_above_surface = np.zeros(len(newton_ids), dtype=bool)
    for t, step, path in frames:
        ids, types, pos, _, _ = read_dump(path)
        idx = map_ids(ids, base_ids)
        pos = pos[idx]
        delta = pos.astype(np.float64) - prev_pos.astype(np.float64)
        delta[:, 0] -= 200.0 * np.rint(delta[:, 0] / 200.0)
        delta[:, 1] -= 200.0 * np.rint(delta[:, 1] / 200.0)
        skeleton = base_types != 4
        drift = np.mean(delta[skeleton], axis=0)
        delta -= drift
        unwrapped += delta
        prev_pos = pos.copy()
        nu = unwrapped[nidx]
        current = pos[nidx]
        d0 = nu - newton_initial
        ever_above_surface |= current[:, 2] > 205.0
        if abs(t - 16.861) < 0.001:
            off_ref = nu.copy()
            stop_motion = (current.copy(), d0.copy())
        doff = nu - off_ref if off_ref is not None else np.full_like(nu, np.nan)
        live = current[:, 2] <= 200.0
        timeline.append({
            'time_ps': t, 'step': step, 'N_newton_Ag': len(newton_ids),
            'N_in_0_200A': int(live.sum()), 'N_above_200A': int((current[:, 2] > 200.0).sum()),
            'N_above_500A': int((current[:, 2] > 500.0).sum()),
            'ever_above_z205A': int(ever_above_surface.sum()),
            'returned_below_z205A_after_excursion': int((ever_above_surface & (current[:, 2] <= 205.0)).sum()),
            'MSD_from_300K_A2': float(np.mean(np.sum(d0 * d0, axis=1))),
            'RMS_from_300K_A': float(np.sqrt(np.mean(np.sum(d0 * d0, axis=1)))),
            'MSD_from_heating_stop_A2': float(np.nanmean(np.sum(doff * doff, axis=1))) if off_ref is not None else '',
            'RMS_from_heating_stop_A': float(np.sqrt(np.nanmean(np.sum(doff * doff, axis=1)))) if off_ref is not None else '',
            'mean_dx_A': float(np.mean(d0[:, 0])), 'mean_dy_A': float(np.mean(d0[:, 1])),
            'mean_dz_A': float(np.mean(d0[:, 2])), 'skeleton_drift_removed_A': float(np.linalg.norm(drift)),
        })
        paths.append(nu[trace_idx].astype(np.float32))
        if abs(t - 441.345) < 0.001:
            final_motion = (current.copy(), d0.copy(), doff.copy())
    with MOTION.open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(timeline[0])); w.writeheader(); w.writerows(timeline)
    if final_motion is None:
        raise RuntimeError('Exact final target snapshot was not found in the saved trajectory')
    return timeline, trace_ids, np.asarray(paths), final_motion, stop_motion, newton_initial


def connected_candidate(candidate_pos, lx=200.0, ly=200.0):
    n = len(candidate_pos)
    if not n:
        return 0, 0.0, 0.0, 0.0, 0.0
    box = np.array([lx, ly, 8000.0])
    pos = candidate_pos.astype(float).copy()
    pos[:, 0] %= lx; pos[:, 1] %= ly
    pos[:, 2] = np.clip(pos[:, 2], 1e-5, 7999.999)
    pairs = cKDTree(pos, boxsize=box).query_pairs(3.6, output_type='ndarray')
    parent = np.arange(n)
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]; a = parent[a]
        return a
    for a, b in pairs:
        ra, rb = find(int(a)), find(int(b))
        if ra != rb: parent[rb] = ra
    roots = np.array([find(i) for i in range(n)])
    vals, counts = np.unique(roots, return_counts=True)
    ids = np.flatnonzero(roots == vals[np.argmax(counts)])
    c = pos[ids]
    def periodic_width(x, L):
        ang = 2 * np.pi * x / L
        center = (np.arctan2(np.mean(np.sin(ang)), np.mean(np.cos(ang))) * L / (2 * np.pi)) % L
        unwrapped = (x - center + L / 2) % L - L / 2
        return float(np.ptp(unwrapped))
    return int(counts.max()), float(counts.max() * (4.09 ** 3 / 4.0)), periodic_width(c[:, 0], lx), periodic_width(c[:, 1], ly), float(np.ptp(c[:, 2]))


def topography(agpos, step=4.0):
    n = int(round(200 / step))
    h = np.full((n, n), -np.inf)
    valid = (agpos[:, 2] >= 130.0) & (agpos[:, 2] <= 240.0)
    p = agpos[valid]
    ix = np.clip((p[:, 0] / step).astype(int), 0, n - 1)
    iy = np.clip((p[:, 1] / step).astype(int), 0, n - 1)
    np.maximum.at(h, (ix, iy), p[:, 2])
    h[~np.isfinite(h)] = np.nan
    return h


def detached_clusters(agpos):
    above = agpos[:, 2] > 205.0
    p = agpos[above].astype(float)
    if len(p) == 0:
        return 0, 0, 0, 0.0
    p[:, 0] %= 200.0; p[:, 1] %= 200.0
    p[:, 2] = np.clip(p[:, 2], 1e-5, 7999.999)
    support = agpos[~above].astype(float)
    support[:, 0] %= 200.0; support[:, 1] %= 200.0
    support[:, 2] = np.clip(support[:, 2], 1e-5, 7999.999)
    d = cKDTree(support, boxsize=[200, 200, 8000]).query(p, k=1)[0] if len(support) else np.full(len(p), np.inf)
    attached = d <= 3.6
    pairs = cKDTree(p, boxsize=[200, 200, 8000]).query_pairs(3.6, output_type='ndarray')
    parent = np.arange(len(p))
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]; a = parent[a]
        return a
    for a, b in pairs:
        ra, rb = find(int(a)), find(int(b))
        if ra != rb: parent[rb] = ra
    roots = np.array([find(i) for i in range(len(p))])
    vals, counts = np.unique(roots, return_counts=True)
    detached_sizes = []
    for root, count in zip(vals, counts):
        members = roots == root
        if not np.any(attached[members]): detached_sizes.append(int(count))
    return int(len(p)), int(attached.sum()), int(sum(detached_sizes)), int(max(detached_sizes, default=0))


def main():
    # Stable IDs from the actual TTM handoff at laser shutoff.
    with np.load(ROOT / 'enhanced/checkpoints/step_000034721/ttm_state.npz') as z:
        newton_ids = np.asarray(z['newton_ids'], dtype=np.int64)
    timeline, trace_ids, path_xyz, final_motion, stop_motion, newton_initial = motion_analysis(newton_ids)

    # Load and classify six physically selected stages.
    stage_states = []
    proximity_rows, pool_rows, rdf_rows, surface_rows = [], [], [], []
    rdf_curves = {}
    for label, path, t, target_T, prev_t in STAGES:
        if target_T is None:
            # Use the actual saved 110 ps state; value is taken from the matching metric row.
            target_T = 0.0
        ids, types, pos, vel, structure, lx, ly, lz = load_ptm(path)
        ag = types == 4
        ag_ids, agpos, agvel, agstruct = ids[ag], pos[ag], vel[ag], structure[ag]
        q6 = calc_q6(agpos, lx, ly, lz)
        # Five-ps minimum-image displacement for the multi-criterion liquid screen.
        if prev_t is None:
            disp = np.zeros(len(agpos), dtype=float)
            dt = 0.0
        else:
            prev_path = min((x for x in (AN / 'trajectory').glob('frame_*.dump.gz')
                             if abs(float(re.search(r'frame_([0-9.]+)ps', x.name).group(1)) - prev_t) < 0.001),
                            default=None)
            if prev_path is None:
                raise RuntimeError(f'Missing previous frame at {prev_t} ps for {label}')
            pids, _, ppos, _, _ = read_dump(prev_path)
            pidx = map_ids(pids, ag_ids)
            delta = agpos.astype(float) - ppos[pidx].astype(float)
            delta[:, 0] -= lx * np.rint(delta[:, 0] / lx)
            delta[:, 1] -= ly * np.rint(delta[:, 1] / ly)
            disp = np.linalg.norm(delta, axis=1)
            dt = t - prev_t
        newton = np.isin(ag_ids, newton_ids) & (agpos[:, 2] >= 40) & (agpos[:, 2] <= 200)
        liquid = newton & (agstruct != 1) & (q6 < .30) & (disp > (1.0 * np.sqrt(max(dt, 0.0) / 5.0)))
        ncomp, vol, wx, wy, wz = connected_candidate(agpos[liquid], lx, ly)
        pool_rows.append({
            'stage': label, 'time_ps': t, 'measured_Ag_lattice_K': target_T,
            'eligible_Newton_Ag': int(newton.sum()), 'liquid_like_candidate_Ag': int(liquid.sum()),
            'liquid_like_candidate_fraction': float(liquid.sum() / max(1, newton.sum())),
            'largest_candidate_cluster_atoms': ncomp, 'largest_candidate_volume_A3_est': vol,
            'largest_candidate_width_x_A': wx, 'largest_candidate_width_y_A': wy,
            'largest_candidate_depth_z_A': wz, 'cluster_cutoff_A': 3.6,
            'Q6_cutoff': .30, 'displacement_cutoff_A_over_5ps': 1.0,
            'actual_displacement_interval_ps': dt,
        })

        # Skeleton-proximity comparisons inside the same laser-heated volume.
        skeleton_pos = pos[(types != 4) & (pos[:, 2] <= 210)]
        if len(skeleton_pos):
            sktree_pos = skeleton_pos.astype(float).copy()
            sktree_pos[:, 0] %= 200.0; sktree_pos[:, 1] %= 200.0
            sktree_pos[:, 2] = np.clip(sktree_pos[:, 2], 1e-5, 7999.999)
            query_pos = agpos.astype(float).copy()
            query_pos[:, 0] %= 200.0; query_pos[:, 1] %= 200.0
            query_pos[:, 2] = np.clip(query_pos[:, 2], 1e-5, 7999.999)
            tree = cKDTree(sktree_pos, boxsize=[200, 200, 8000])
            dist = tree.query(query_pos, k=1)[0]
        else:
            dist = np.full(len(agpos), np.nan)
        rxy = np.sqrt((agpos[:, 0] - 100) ** 2 + (agpos[:, 1] - 100) ** 2)
        same_heat_zone = newton & (rxy <= 30) & (agpos[:, 2] >= 160) & (agpos[:, 2] <= 200)
        groups = [('0-5 A', dist <= 5), ('5-10 A', (dist > 5) & (dist <= 10)), ('>10 A', dist > 10)]
        for group_name, condition in groups:
            mask = same_heat_zone & condition
            n = int(mask.sum())
            if n:
                v = agvel[mask].astype(float)
                v -= np.mean(v, axis=0)
                temp = M_VV2E_METAL * 107.8682 * np.sum(v * v) / (3.0 * KB_EV_K * max(1, n - 1))
                prox_cand = mask & (agstruct != 1) & (q6 < .30) & (disp > (1.0 * np.sqrt(max(dt, 0.0) / 5.0)))
                proximity_rows.append({
                    'stage': label, 'time_ps': t, 'measured_Ag_lattice_K': target_T,
                    'matched_region': 'r_xy<=30 A, z=160-200 A', 'nearest_skeleton_atom_center_distance': group_name,
                    'N_Ag': n, 'kinetic_temperature_K': float(temp), 'FCC_fraction': float(np.mean(agstruct[mask] == 1)),
                    'mean_averaged_Q6': float(np.mean(q6[mask])),
                    'MSD_5ps_A2': float(np.mean(disp[mask] ** 2)),
                    'liquid_like_candidate_fraction': float(prox_cand.sum() / n),
                })

        # Partial RDFs: all mobile Newton Ag and beam-core query atoms, same neighbor pool.
        mobile_pos = agpos[newton].astype(np.float32) - np.array([100, 100, 100], dtype=np.float32)
        mobile_z = agpos[newton, 2]
        whole_query = mobile_pos[(mobile_z >= 50) & (mobile_z <= 190)]
        core_mask = (np.sqrt((agpos[newton, 0] - 100) ** 2 + (agpos[newton, 1] - 100) ** 2) <= 20) & (mobile_z >= 165) & (mobile_z <= 185)
        core_query = mobile_pos[core_mask]
        box = freud.box.Box(200, 200, 200); box.periodic_z = False
        for region, query in [('whole_Newton_Ag', whole_query), ('hot_core_query', core_query)]:
            rdf = freud.density.RDF(bins=90, r_min=1.0, r_max=10.0)
            rdf.compute((box, mobile_pos), query_points=query, neighbors={'r_max': 10.0})
            rdf_curves[(label, region)] = (np.asarray(rdf.bin_centers), np.asarray(rdf.rdf))
            for radius, value in zip(rdf.bin_centers, rdf.rdf):
                rdf_rows.append({'stage': label, 'time_ps': t, 'region': region, 'r_A': float(radius), 'g_r': float(value)})

        # Save per-atom properties needed to replot the structural panels.
        stage_states.append({
            'label': label, 'time': t, 'T': target_T, 'ids': ag_ids, 'pos': agpos,
            'types': agstruct, 'q6': q6, 'disp': disp,
            'skeleton': skeleton_pos,
        })
        np.savez_compressed(AN / f'stage_{t:09.3f}ps_structure.npz',
                            Ag_ids=ag_ids, Ag_position_A=agpos, Ag_structure_type=agstruct,
                            Ag_averaged_Q6=q6, Ag_displacement_from_previous_5ps_A=disp,
                            skeleton_position_A=skeleton_pos)

        # Surface envelope and above-surface cluster screen.
        h = topography(agpos)
        surface_heights = h[np.isfinite(h)]
        mean_h = float(np.mean(surface_heights)) if len(surface_heights) else float('nan')
        ra = float(np.mean(np.abs(surface_heights - mean_h))) if len(surface_heights) else float('nan')
        rq = float(np.sqrt(np.mean((surface_heights - mean_h) ** 2))) if len(surface_heights) else float('nan')
        n_above, n_touching, n_detached, largest_detached = detached_clusters(agpos)
        surface_rows.append({
            'stage': label, 'time_ps': t, 'Ag_total': int(len(agpos)),
            'surface_bin_coverage_fraction_z130_240A': float(np.isfinite(h).mean()),
            'Ra_top_envelope_A': ra, 'Rq_top_envelope_A': rq,
            'Ag_above_z205_A': n_above, 'above_atoms_touching_main_body_within_3p6A': n_touching,
            'detached_above_surface_Ag_atoms_proxy': n_detached,
            'largest_detached_cluster_atoms_proxy': largest_detached,
        })

    # Use the actually measured temperature at 110 ps for the stage label.
    metric_rows = list(csv.DictReader((AN / 'metrics_merged.csv').open()))
    temp110 = min((r for r in metric_rows if r['Ag_T_newton_mean_K']), key=lambda r: abs(float(r['time_ps']) - 110.0))
    for row in pool_rows:
        if abs(row['time_ps'] - 110.0) < 1e-6:
            row['measured_Ag_lattice_K'] = float(temp110['Ag_T_newton_mean_K'])
    for row in proximity_rows:
        if abs(row['time_ps'] - 110.0) < 1e-6:
            row['measured_Ag_lattice_K'] = float(temp110['Ag_T_newton_mean_K'])
    for state in stage_states:
        if abs(state['time'] - 110.0) < 1e-6:
            state['T'] = float(temp110['Ag_T_newton_mean_K'])

    for path, data in [(POOL_CSV, pool_rows), (PROX_CSV, proximity_rows), (SURFACE_CSV, surface_rows), (RDF_CSV, rdf_rows)]:
        with path.open('w', newline='', encoding='utf-8') as f:
            w = csv.DictWriter(f, fieldnames=list(data[0])); w.writeheader(); w.writerows(data)

    # Exact stage map and center-slice microstructure figures.
    legend = [Patch(facecolor=COLORS[k], edgecolor='#555555' if k == 0 else 'none', label=LABELS[k]) for k in [1, 2, 3, 4, 0]]
    fig = plt.figure(figsize=(11.4, 7.0))
    rng = np.random.default_rng(123)
    for j, s in enumerate(stage_states, 1):
        pos = s['pos']; st = s['types']; mat = pos[:, 2] <= 220
        ix = np.flatnonzero(mat)
        if len(ix) > 24000: ix = rng.choice(ix, 24000, replace=False)
        sk = s['skeleton']
        skix = np.arange(len(sk))
        if len(skix) > 18000: skix = rng.choice(skix, 18000, replace=False)
        ax = fig.add_subplot(2, 3, j, projection='3d')
        ax.scatter(sk[skix, 0], sk[skix, 1], sk[skix, 2], s=.55, c='#888888', alpha=.18, depthshade=False, linewidths=0)
        for code in [1, 2, 3, 4, 0]:
            sub = ix[st[ix] == code]
            if len(sub):
                ax.scatter(pos[sub, 0], pos[sub, 1], pos[sub, 2], s=1.1, c=COLORS[code], alpha=.72,
                           edgecolors='#777777' if code == 0 else 'none', linewidths=.08, depthshade=False)
        ax.set(xlim=(0, 200), ylim=(0, 200), zlim=(0, 220), title=f"{s['label']}\n{ s['T']:.0f} K")
        ax.set_xlabel('x 坐标（Å）', labelpad=-3); ax.set_ylabel('y 坐标（Å）', labelpad=-3); ax.set_zlabel('z 坐标（Å）', labelpad=-3)
        ax.view_init(elev=24, azim=-58); ax.set_box_aspect((1, 1, 1.1)); ax.tick_params(labelsize=6, pad=-2)
    fig.legend(handles=legend, loc='lower center', ncol=5, frameon=False, bbox_to_anchor=(.5, .015))
    fig.suptitle('Ag 的 PTM 晶体结构演化与刚性 Ti3SiC2 骨架（三维）', y=.99)
    savefig(fig, '07_microstructure_PTM_3D')

    fig, axs = plt.subplots(2, 3, figsize=(11.4, 6.4), sharex=True, sharey=True)
    rng = np.random.default_rng(456)
    for ax, s in zip(axs.flat, stage_states):
        pos, st = s['pos'], s['types']
        slab = (np.abs(pos[:, 1] - 100.0) <= 5.0) & (pos[:, 2] <= 220)
        sk = s['skeleton']; skslab = np.abs(sk[:, 1] - 100.0) <= 5.0
        if skslab.sum() > 30000: skslab_idx = rng.choice(np.flatnonzero(skslab), 30000, replace=False)
        else: skslab_idx = np.flatnonzero(skslab)
        ax.scatter(sk[skslab_idx, 0], sk[skslab_idx, 2], s=.55, c='#888888', alpha=.2, linewidths=0)
        for code in [1, 2, 3, 4, 0]:
            sub = np.flatnonzero(slab & (st == code))
            if len(sub) > 18000: sub = rng.choice(sub, 18000, replace=False)
            if len(sub): ax.scatter(pos[sub, 0], pos[sub, 2], s=2.0, c=COLORS[code], alpha=.75,
                                    edgecolors='#777777' if code == 0 else 'none', linewidths=.1)
        ax.axhline(200, color='black', ls=':', lw=.6)
        ax.set(title=f"{s['label']} ({s['T']:.0f} K)", xlim=(0, 200), ylim=(0, 220))
        ax.set_xlabel('x 坐标（Å）'); ax.set_ylabel('z 坐标（Å）')
        ax.set_aspect('equal', adjustable='box')
        ax.plot([10, 30], [10, 10], color='black', lw=2); ax.text(10, 14, '20 Å', fontsize=7)
    fig.legend(handles=legend, loc='lower center', ncol=5, frameon=False, bbox_to_anchor=(.5, -.01))
    fig.suptitle('Ag 的 PTM 晶体结构演化，y=100 Å 中心截面（厚 10 Å）', y=.99)
    savefig(fig, '08_microstructure_center_slice')

    # RDF comparisons at the same six measured stages.
    fig, axs = plt.subplots(1, 2, figsize=(8.8, 3.5), sharey=True)
    cmap = plt.get_cmap('viridis')
    for j, (label, _, _, _, _) in enumerate(STAGES):
        color = cmap(j / max(1, len(STAGES) - 1))
        for ax, region in zip(axs, ['whole_Newton_Ag', 'hot_core_query']):
            r, g = rdf_curves[(label, region)]
            ax.plot(r, g, color=color, lw=1.05, label=label)
    axs[0].set(title='整个牛顿层 Ag', xlabel='径向距离 r（Å）', ylabel='Ag–Ag 径向分布函数 g(r)')
    axs[1].set(title='热源核心查询，牛顿层 Ag 邻居', xlabel='径向距离 r（Å）')
    for ax in axs: ax.set_xlim(1, 10); ax.grid(alpha=.18)
    axs[1].legend(frameon=False, fontsize=6.5, loc='upper right')
    savefig(fig, '09_Ag_Ag_RDF')

    # Ag net displacement cloud and directional distributions.
    final_pos, final_d0, final_off = final_motion
    stop_pos, stop_d0 = stop_motion
    base_ids, base_types, base_pos, _, _ = read_dump(EQ)
    fids, ftypes, fpos, _, _ = read_dump(STAGES[-1][1])
    fidx = map_ids(fids, newton_ids)
    sample = np.arange(len(newton_ids))
    if len(sample) > 22000: sample = np.random.default_rng(5).choice(sample, 22000, replace=False)
    fig = plt.figure(figsize=(6.8, 5.0))
    ax = fig.add_subplot(111, projection='3d')
    sk = fpos[ftypes != 4]
    if len(sk) > 22000: sk = sk[np.random.default_rng(8).choice(len(sk), 22000, replace=False)]
    sc = ax.scatter(fpos[fidx[sample], 0], fpos[fidx[sample], 1], fpos[fidx[sample], 2],
                    c=np.linalg.norm(final_d0[sample], axis=1), s=2, cmap='magma', vmin=0,
                    vmax=np.percentile(np.linalg.norm(final_d0, axis=1), 98), depthshade=False)
    ax.scatter(sk[:, 0], sk[:, 1], sk[:, 2], s=.35, c='#999999', alpha=.12, depthshade=False)
    z_extent = float(np.ceil(np.max(final_pos[:, 2]) / 100.0) * 100.0)
    ax.set(xlim=(0, 200), ylim=(0, 200), zlim=(0, z_extent), xlabel='x 坐标（Å）', ylabel='y 坐标（Å）', zlabel='z 坐标（Å）',
           title='最终 Ag 位置，按净位移着色')
    ax.view_init(25, -58); ax.set_box_aspect((1, 1, 1.8))
    cb = fig.colorbar(sc, ax=ax, fraction=.045, pad=.04, shrink=.72)
    cb.set_label('净位移（Å）', fontsize=8)
    savefig(fig, '10_Ag_displacement_cloud_and_xyz')

    fig, axs = plt.subplots(1, 3, figsize=(10.0, 3.4), sharey=True)
    for axh, (name, color) in zip(axs, [('x', '#277da1'), ('y', '#43aa8b'), ('z', '#d1495b')]):
        j = 'xyz'.index(name)
        lo = min(float(np.min(stop_d0[:, j])), float(np.min(final_d0[:, j])))
        hi = max(float(np.max(stop_d0[:, j])), float(np.max(final_d0[:, j])))
        pad = max(1.0, .02 * (hi - lo))
        bins = np.linspace(lo - pad, hi + pad, 140)
        axh.hist(stop_d0[:, j], bins=bins, histtype='step', density=True, lw=1.0,
                 color=color, ls='--', label='停热时')
        axh.hist(final_d0[:, j], bins=bins, histtype='step', density=True, lw=1.2,
                 color=color, label='330 K 目标时')
        axh.set(xlabel=f'净位移 Δ{name}（Å）', title=f'{name.upper()} 方向位移（完整范围）')
        axh.legend(frameon=False, fontsize=6, loc='upper right')
        axh.grid(alpha=.15)
    axs[0].set_ylabel('概率密度')
    savefig(fig, '20_Ag_xyz_displacement_distributions')

    # Spatial-density change from the initial state through peak heating to the target.
    density_stages = [stage_states[0], stage_states[1], stage_states[-1]]
    density_zmax = float(np.ceil(max(np.max(s['pos'][:, 2]) for s in density_stages) / 100.0) * 100.0)
    fig, axs = plt.subplots(1, 3, figsize=(10.0, 3.5), sharex=True, sharey=True)
    for ax, s in zip(axs, density_stages):
        p = s['pos']
        h, xe, ze = np.histogram2d(p[:, 0], p[:, 2], bins=[50, int(density_zmax / 10)], range=[[0, 200], [0, density_zmax]])
        im = ax.imshow(np.log1p(h.T), origin='lower', extent=(0, 200, 0, density_zmax), aspect='auto', cmap='magma')
        ax.axhline(200, color='cyan', ls='--', lw=.8)
        ax.set(title=f"{s['label']}（{s['T']:.0f} K）", xlabel='x 坐标（Å）', ylabel='z 坐标（Å）')
    fig.colorbar(im, ax=axs, fraction=.025, pad=.02, label='每个网格 Ag 原子数的 log(1+N)')
    fig.suptitle('Ag 空间密度重分布（包含原始表面以上的原子）', y=.99)
    savefig(fig, '13_Ag_spatial_density_change')

    # Publish the selected migration paths as machine-readable coordinates.
    with (AN / 'migration_paths.csv').open('w', newline='', encoding='utf-8') as f:
        w = csv.writer(f); w.writerow(['time_ps', 'atom_id', 'x_unwrapped_A', 'y_unwrapped_A', 'z_A'])
        for i, (t, _, _) in enumerate(sorted([(float(re.search(r'frame_([0-9.]+)ps', p.name).group(1)), 0, p)
                                               for p in (AN / 'trajectory').glob('frame_*.dump.gz')], key=lambda x: x[0])):
            if i >= len(path_xyz): break
            for j, atom_id in enumerate(trace_ids):
                w.writerow([t, int(atom_id), *[float(q) for q in path_xyz[i, j]]])

    # Surface topography: use an upper-envelope proxy; no atoms are deleted in this closed MD box.
    surface_stages = [stage_states[0], stage_states[1], stage_states[-1]]
    h0 = topography(surface_stages[0]['pos'])
    surface_rows = []
    fig = plt.figure(figsize=(10.4, 8.8))
    for row_i, s in enumerate(surface_stages):
        h = topography(s['pos'])
        for col in range(3):
            idx = row_i * 3 + col + 1
            if col == 0:
                ax = fig.add_subplot(3, 3, idx)
                im = ax.imshow(h.T, origin='lower', extent=(0, 200, 0, 200), cmap='viridis', vmin=130, vmax=240,
                               interpolation='nearest', aspect='equal')
                ax.set(title=f"{s['label']}\nAg 顶部包络俯视图", xlabel='x 坐标（Å）', ylabel='y 坐标（Å）')
                if row_i == 0: fig.colorbar(im, ax=ax, fraction=.046, label='Ag 顶部 z 坐标（Å）')
            elif col == 1:
                ax = fig.add_subplot(3, 3, idx)
                pos = s['pos']; slab = np.abs(pos[:, 1] - 100) <= 5
                sk = s['skeleton']; skslab = np.abs(sk[:, 1] - 100) <= 5
                ax.scatter(sk[skslab, 0], sk[skslab, 2], s=.35, c='#888888', alpha=.16, linewidths=0)
                q = np.flatnonzero(slab & (pos[:, 2] <= 500))
                if len(q) > 25000: q = np.random.default_rng(row_i + 20).choice(q, 25000, replace=False)
                ax.scatter(pos[q, 0], pos[q, 2], s=1.0, c='#1768ac', alpha=.42, linewidths=0)
                ax.set(title='中心 x-z 截面，y=100±5 Å', xlabel='x 坐标（Å）', ylabel='z 坐标（Å）', xlim=(0, 200), ylim=(0, 900))
            else:
                ax = fig.add_subplot(3, 3, idx, projection='3d')
                xx, yy = np.meshgrid(np.arange(h.shape[0]) * 4 + 2, np.arange(h.shape[1]) * 4 + 2, indexing='ij')
                ax.plot_surface(xx, yy, h, cmap='viridis', vmin=130, vmax=240, linewidth=0, antialiased=False)
                ax.set(xlim=(0, 200), ylim=(0, 200), zlim=(130, 240), title='顶部包络表面', xlabel='x 坐标（Å）', ylabel='y 坐标（Å）', zlabel='z 坐标（Å）')
                ax.view_init(30, -58); ax.set_box_aspect((1, 1, .55)); ax.tick_params(labelsize=6)
        valid = np.isfinite(h)
        vals = h[valid]
        mean = float(np.mean(vals)) if len(vals) else np.nan
        ra = float(np.mean(np.abs(vals - mean))) if len(vals) else np.nan
        rq = float(np.sqrt(np.mean((vals - mean) ** 2))) if len(vals) else np.nan
        overlap = np.isfinite(h0) & np.isfinite(h)
        diff = h0[overlap] - h[overlap]
        above_n, touching_n, detached_n, detached_max = detached_clusters(s['pos'])
        surface_rows.append({
            'stage': s['label'], 'time_ps': s['time'], 'Ra_A': ra, 'Rq_A': rq,
            'top_envelope_coverage_fraction': float(valid.mean()),
            'max_pit_depth_vs_initial_A_overlap_only': float(max(0.0, np.max(diff))) if len(diff) else np.nan,
            'max_protrusion_vs_initial_A_overlap_only': float(max(0.0, -np.min(diff))) if len(diff) else np.nan,
            'surface_depression_volume_proxy_A3_overlap_only': float(np.sum(np.maximum(diff, 0.0)) * 16.0),
            'Ag_atoms_above_z205A': above_n,
            'above_surface_atoms_touching_body_within_3p6A': touching_n,
            'detached_cluster_atoms_proxy': detached_n,
            'largest_detached_cluster_atoms_proxy': detached_max,
            'actual_atom_deletion': 0,
        })
    fig.suptitle('Ag 表面形貌：高度图、中心截面与表面包络', y=.99)
    savefig(fig, '11_surface_morphology_9panel')
    with SURFACE_CSV.open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(surface_rows[0])); w.writeheader(); w.writerows(surface_rows)

    # Representative unwrapped migration tracks, with the scaffold shown faintly.
    fig = plt.figure(figsize=(7.2, 5.6)); ax = fig.add_subplot(111, projection='3d')
    sk = stage_states[-1]['skeleton']
    sk = sk[np.random.default_rng(77).choice(len(sk), min(18000, len(sk)), replace=False)]
    ax.scatter(sk[:, 0], sk[:, 1], sk[:, 2], s=.35, c='#888888', alpha=.12, depthshade=False)
    cmap = plt.get_cmap('tab10')
    for j, atom_id in enumerate(trace_ids):
        track = path_xyz[:, j, :]
        ax.plot(track[:, 0], track[:, 1], track[:, 2], lw=.9, color=cmap(j % 10), label=f'Ag 原子 {int(atom_id)}')
    ax.set(xlabel='展开后的 x 坐标（Å）', ylabel='展开后的 y 坐标（Å）', zlabel='z 坐标（Å）', title='代表性 Ag 原子迁移轨迹')
    ax.view_init(24, -55); ax.set_box_aspect((1, 1, 1.5)); ax.legend(frameon=False, fontsize=6, ncol=2)
    savefig(fig, '12_Ag_migration_trajectories')

    print(f'Wrote stage, motion, RDF, proximity and surface data to {AN}')
    print('No atom deletion occurred; material-loss volume is reported only as an upper-envelope depression proxy.')


if __name__ == '__main__':
    main()
