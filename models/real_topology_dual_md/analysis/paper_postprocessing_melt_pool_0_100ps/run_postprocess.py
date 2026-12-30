#!/usr/bin/env python3
"""Reproducible post-processing of existing B/M3* Ag-Ti3SiC2 snapshots.

Only saved trajectory frames are used. Classification follows the existing
OVITO audit's PTM/Q6/coordination/displacement rule, with the unavailable TTM
detachment checkpoint intentionally omitted and called out in the report.
"""
from __future__ import annotations

import csv
import gzip
import json
import math
import os
from dataclasses import dataclass
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np
from matplotlib.lines import Line2D
from scipy.ndimage import gaussian_filter1d, label as ndlabel
from scipy.spatial import cKDTree

from ovito.io import import_file
from ovito.modifiers import (
    ClusterAnalysisModifier,
    CoordinationAnalysisModifier,
    PolyhedralTemplateMatchingModifier,
    PythonModifier,
    SelectTypeModifier,
    SteinhardtParametersModifier,
)


ROOT = Path(__file__).resolve().parents[4]
OUT = Path(__file__).resolve().parent
DATA = ROOT / "models/real_topology_dual_md/trajectory_dumps/snapshots_0_150ps_every_5ps"
MODELS = {
    "B": ROOT / "models/real_topology_dual_md/xrt_inspired_candidates/finer_review/B/atoms.data",
    "M3_star": ROOT / "models/real_topology_dual_md/equal_heat_input_100ps/matched_composition/M3_star/atoms.data",
}
NAMES = {"B": "纳米 B", "M3_star": "微米 M3*"}
OFFSETS = {"B": 15000, "M3_star": 5000}
TIMES = list(range(0, 101, 5))
VIS_TIMES = [10, 15, 20, 25, 30, 40, 60, 100]
VEL_TIMES = [30, 35, 40, 50, 65, 80, 100]
SURFACE_TIMES = [30, 40, 50, 60, 70, 80, 100]
SPATTER_TIMES = [40, 50, 65, 80, 100]
XY = 200.0
MASS_AG = 107.8682
SURFACE_DEPTH_A = 10.0
ESCAPE_CANDIDATE_A = 10.0
BASE_CLUSTER_A = 4.0

COLORS = {
    "skeleton": "#20262b",
    "solid": "#60a8ce",
    "transition": "#9aa1a8",
    "liquid": "#d73027",
    "plume": "#ef8a17",
    "pool2": "#fdae61",
    "poolx": "#2b83ba",
}


@dataclass
class Frame:
    model: str
    time: int
    ids: np.ndarray
    pos: np.ndarray
    vel: np.ndarray
    cls: np.ndarray
    pool_labels: np.ndarray
    plume_labels: np.ndarray
    plume_candidate: np.ndarray
    skeleton_sample: np.ndarray
    surface_z: float
    initial_mobile: int


def configure_plotting() -> None:
    cjk_font = Path("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc")
    if cjk_font.exists():
        font_manager.fontManager.addfont(str(cjk_font))
        cjk_family = font_manager.FontProperties(fname=str(cjk_font)).get_name()
    else:
        cjk_family = "DejaVu Sans"
    plt.rcParams.update({
        "font.family": [cjk_family, "DejaVu Sans"],
        "axes.unicode_minus": False,
        "font.size": 10,
        "axes.titlesize": 10,
        "axes.labelsize": 10,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    keys = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)


def save_figure(fig: plt.Figure, stem: str) -> None:
    d = OUT / "figures"
    d.mkdir(parents=True, exist_ok=True)
    fig.savefig(d / f"{stem}.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(d / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
    fig.savefig(d / f"{stem}.tif", dpi=600, bbox_inches="tight", facecolor="white",
                pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)


def extract_arrays(data):
    ids0 = np.asarray(data.particles["Particle Identifier"], dtype=np.int64)
    order = np.argsort(ids0)
    ids = ids0[order]
    typ = np.asarray(data.particles["Particle Type"], dtype=np.int32)[order]
    pos = np.asarray(data.particles["Position"], dtype=np.float64)[order]
    vel = (np.asarray(data.particles["Velocity"], dtype=np.float64)[order]
           if "Velocity" in data.particles else np.zeros((len(ids0), 3), dtype=np.float64))
    ptm = np.asarray(data.particles["Structure Type"], dtype=np.int32)[order]
    coord = np.asarray(data.particles["Coordination"], dtype=np.float64)[order]
    qprop = data.particles["Steinhardt"]
    q6 = np.asarray(qprop, dtype=np.float64)[order, qprop.component_names.index("q6")]
    return ids, typ, pos, vel, ptm, coord, q6, order


def structure_pipeline(path: Path, add_clusters: bool = True):
    pipeline = import_file(str(path))
    pipeline.modifiers.append(SelectTypeModifier(types={4}))
    pipeline.modifiers.append(SteinhardtParametersModifier(
        max_l=6, neighbor_mode=SteinhardtParametersModifier.NeighborMode.Cutoff,
        cutoff=3.5, only_selected=True))
    pipeline.modifiers.append(PolyhedralTemplateMatchingModifier(only_selected=True, rmsd_cutoff=0.1))
    pipeline.modifiers.append(CoordinationAnalysisModifier(cutoff=3.5, only_selected=True))
    return pipeline


def rdf_first_minimum(path: Path) -> float:
    """Ag-only 3-D pair-distance histogram, periodic in xy and open in z."""
    pipe = import_file(str(path))
    data = pipe.compute()
    types = np.asarray(data.particles["Particle Type"], dtype=np.int32)
    pos = np.asarray(data.particles["Position"], dtype=np.float64)[types == 4]
    shifted = pos.copy()
    shifted[:, :2] %= XY
    shifted[:, 2] += 500.0
    tree = cKDTree(shifted, boxsize=(XY, XY, 1000.0))
    pairs = tree.query_pairs(7.0, output_type="ndarray")
    delta = shifted[pairs[:, 0]] - shifted[pairs[:, 1]]
    delta[:, 0] -= XY * np.rint(delta[:, 0] / XY)
    delta[:, 1] -= XY * np.rint(delta[:, 1] / XY)
    dist = np.linalg.norm(delta, axis=1)
    bins = np.arange(0.0, 7.025, 0.05)
    hist, edges = np.histogram(dist, bins=bins)
    r = (edges[:-1] + edges[1:]) / 2
    shell = 4.0 * np.pi * r * r * 0.05
    g = hist / np.maximum(shell, 1e-12)
    g = gaussian_filter1d(g, 1.2)
    peak = int(np.argmax(g[(r >= 2.2) & (r <= 3.5)])) + int(np.flatnonzero((r >= 2.2) & (r <= 3.5))[0])
    minima = np.flatnonzero((np.arange(len(r)) > peak + 2) & (r <= 5.5) &
                             (np.r_[False, g[1:-1] <= g[:-2], False] & np.r_[False, g[1:-1] <= g[2:], False]))
    if len(minima):
        idx = int(minima[0])
    else:
        idx = int(np.flatnonzero((r >= r[peak] + 0.15) & (r <= 5.5))[np.argmin(g[(r >= r[peak] + 0.15) & (r <= 5.5)])])
    return float(r[idx])


def get_frame_path(model: str, time: int) -> Path:
    if time == 0:
        return MODELS[model]
    return DATA / model / f"frame_{time * 2000:06d}.dump.gz"


def copy_plume_labels(frame, data):
    cluster = np.asarray(data.particles["Cluster"], dtype=np.int32)
    data.particles_.create_property("PlumeCluster", data=cluster)


def component_stats(labels: np.ndarray, positions: np.ndarray, velocities: np.ndarray) -> dict[int, dict]:
    result = {}
    # OVITO numbers real clusters from 0; -1 is the unselected/no-cluster marker.
    valid = labels >= 0
    for cid in np.unique(labels[valid]):
        mask = labels == cid
        result[int(cid)] = {
            "n": int(mask.sum()),
            "minz": float(np.min(positions[mask, 2])),
            "maxz": float(np.max(positions[mask, 2])),
            "mean_vz": float(np.mean(velocities[mask, 2])),
            "mean_v": np.mean(velocities[mask], axis=0),
        }
    return result


def voxel_counts(pos: np.ndarray, voxel: float) -> tuple[int, int]:
    if not len(pos):
        return 0, 0
    xy = np.floor(np.mod(pos[:, :2], XY) / voxel).astype(np.int32)
    xyz = np.column_stack((xy, np.floor(pos[:, 2] / voxel).astype(np.int32)))
    return int(len(np.unique(xy, axis=0))), int(len(np.unique(xyz, axis=0)))


def create_frame(model: str, time: int, reference: dict, prev: np.ndarray,
                 unwrapped: np.ndarray, q6_cut: float, conn_cut: float,
                 store_details: bool = True) -> tuple[Frame, np.ndarray, np.ndarray, dict]:
    path = get_frame_path(model, time)
    if time > 0:
        with gzip.open(path, "rt") as stream:
            next(stream)
            actual_step = int(next(stream).strip())
        expected_step = OFFSETS[model] + time * 2000
        if actual_step != expected_step:
            raise RuntimeError(f"{model} {time} ps dump step {actual_step}, expected {expected_step}")
    pipe = structure_pipeline(path)
    state: dict[str, np.ndarray] = {}
    ids_ref = reference["ids"]
    fixed_ids = reference["fixed_ids"]
    surface_z = reference["surface_z"]
    initial_mobile = reference["initial_mobile"]
    initial_fcc = reference["initial_fcc"]

    def classify(frame, data):
        ids0 = np.asarray(data.particles["Particle Identifier"], dtype=np.int64)
        order0 = np.argsort(ids0)
        ids = ids0[order0]
        if not np.array_equal(ids, ids_ref):
            raise RuntimeError(f"Atom IDs changed in {model} at {time} ps")
        typ = np.asarray(data.particles["Particle Type"], dtype=np.int32)[order0]
        pos = np.asarray(data.particles["Position"], dtype=np.float64)[order0]
        vel = (np.asarray(data.particles["Velocity"], dtype=np.float64)[order0]
               if "Velocity" in data.particles else np.zeros((len(ids0), 3), dtype=np.float64))
        ptm = np.asarray(data.particles["Structure Type"], dtype=np.int32)[order0]
        coord = np.asarray(data.particles["Coordination"], dtype=np.float64)[order0]
        qprop = data.particles["Steinhardt"]
        q6 = np.asarray(qprop, dtype=np.float64)[order0, qprop.component_names.index("q6")]
        ag = typ == 4
        # IDs are sorted globally; keep the saved Ag particle identity order.
        ag_ids = ids[ag]
        if not np.array_equal(ag_ids, reference["ag_ids"]):
            raise RuntimeError(f"Ag ID set changed in {model} at {time} ps")
        delta = pos[ag] - prev
        delta[:, 0] -= XY * np.rint(delta[:, 0] / XY)
        delta[:, 1] -= XY * np.rint(delta[:, 1] / XY)
        disp = np.linalg.norm(unwrapped + delta, axis=1)
        agpos = pos[ag]
        agvel = vel[ag]
        agptm = ptm[ag]
        agcoord = coord[ag]
        agq6 = q6[ag]
        fixed = np.isin(ag_ids, fixed_ids)
        top = agpos[:, 2] >= surface_z - SURFACE_DEPTH_A
        fcc = agptm == 1
        mobile = disp >= 2.5
        red = mobile & ((~fcc) | top | (agcoord <= 8)) & (~fixed)
        # Explicit proxy for elevated upward-moving spray; not a TTM detach event.
        plume = red & (agpos[:, 2] > surface_z + ESCAPE_CANDIDATE_A) & (agvel[:, 2] > 0)
        pool = red & (~plume)
        blue = fcc & (agq6 >= q6_cut) & (agcoord >= 9) & (disp <= 1.0) & (~top)
        blue &= ~red
        code = np.full(len(ag_ids), 2, dtype=np.uint8)
        code[blue] = 1
        code[red] = 3
        sel_all = np.zeros(len(ids), dtype=np.int32)
        sel_all[np.flatnonzero(ag)[pool]] = 1
        data.particles_.create_property("Selection", data=sel_all[order0.argsort()])
        state.update({"ids": ag_ids, "pos": agpos, "vel": agvel, "cls": code,
                      "pool": pool, "plume": plume, "red": red, "types": typ,
                      "allpos": pos, "allids": ids})

    def select_plume_after_pool(frame, data):
        ids = np.asarray(data.particles["Particle Identifier"], dtype=np.int64)
        cluster = np.asarray(data.particles["Cluster"], dtype=np.int32)
        data.particles_.create_property("PoolCluster", data=cluster)
        agids = state["ids"]
        plumeids = set(map(int, agids[state["plume"]]))
        sel = np.fromiter((int(i) in plumeids for i in ids), dtype=np.int32, count=len(ids))
        data.particles_.create_property("Selection", data=sel)

    pipe.modifiers.append(PythonModifier(function=classify))
    pipe.modifiers.append(ClusterAnalysisModifier(cutoff=conn_cut, only_selected=True, sort_by_size=True))
    pipe.modifiers.append(PythonModifier(function=select_plume_after_pool))
    pipe.modifiers.append(ClusterAnalysisModifier(cutoff=conn_cut, only_selected=True, sort_by_size=True))
    pipe.modifiers.append(PythonModifier(function=copy_plume_labels))
    data = pipe.compute()
    all_ids = np.asarray(data.particles["Particle Identifier"], dtype=np.int64)
    order_all = np.argsort(all_ids)
    ids_sorted = all_ids[order_all]
    pool_all = np.asarray(data.particles["PoolCluster"], dtype=np.int32)[order_all]
    plume_all = np.asarray(data.particles["PlumeCluster"], dtype=np.int32)[order_all]
    types_all = np.asarray(data.particles["Particle Type"], dtype=np.int32)[order_all]
    ag_sel_sorted = types_all == 4
    pool_labels = pool_all[ag_sel_sorted]
    plume_labels = plume_all[ag_sel_sorted]
    # For t=0, displacement is exactly zero; for later frames update accumulated minimum-image path.
    cur = state["pos"].copy()
    if time == 0:
        new_unwrapped = unwrapped.copy()
    else:
        delta = cur - prev
        delta[:, 0] -= XY * np.rint(delta[:, 0] / XY)
        delta[:, 1] -= XY * np.rint(delta[:, 1] / XY)
        new_unwrapped = unwrapped + delta
    state["pool_labels"] = pool_labels
    state["plume_labels"] = plume_labels
    nonag = types_all != 4
    skel = np.asarray(data.particles["Position"], dtype=np.float64)[order_all][nonag]
    # Deterministic down-sampling only for render backgrounds; every statistic uses full arrays.
    skel = skel[::12].astype(np.float32)
    frame_obj = Frame(model, time, state["ids"].copy(), cur.astype(np.float32),
                      state["vel"].astype(np.float32), state["cls"].copy(),
                      pool_labels.copy(), plume_labels.copy(), state["plume"].copy(),
                      skel, surface_z, initial_mobile)
    info = {"data": data, "state": state, "component_pool": component_stats(pool_labels, cur, state["vel"]),
            "component_plume": component_stats(plume_labels, cur, state["vel"])}
    return frame_obj, cur.copy(), new_unwrapped, info


def make_reference(model: str, rdf_cut: float) -> dict:
    pipe = structure_pipeline(MODELS[model])
    data = pipe.compute()
    ids, typ, pos, vel, ptm, coord, q6, order = extract_arrays(data)
    ag = typ == 4
    ag_ids = ids[ag]
    ag_pos = pos[ag]
    fcc = ptm[ag] == 1
    q6_cut = float(np.quantile(q6[ag][fcc], 0.10)) if fcc.any() else 0.0
    fixed_ids = ag_ids[ag_pos[:, 2] < 20.0]
    return {"ids": ids, "ag_ids": ag_ids, "initial_pos": ag_pos,
            "surface_z": float(np.max(ag_pos[:, 2])), "fixed_ids": fixed_ids,
            "initial_mobile": int(len(ag_ids) - len(fixed_ids)),
            "initial_fcc": ptm[ag] == 1, "q6_cut": q6_cut,
            "n_atoms": len(ids), "n_ag": len(ag_ids), "rdf_cut": rdf_cut}


def make_group1(frames: dict, thickness_rows: list[dict]) -> None:
    times = list(range(0, 31, 5))
    for with_scale in (False, True):
        fig, axes = plt.subplots(2, len(times), figsize=(23, 5.0), constrained_layout=False)
        fig.subplots_adjust(left=.075, right=.995, top=.90, bottom=.13, wspace=.02, hspace=.22)
        for row, model in enumerate(("B", "M3_star")):
            for col, t in enumerate(times):
                ax = axes[row, col]
                rec = frames[(model, t)]
                sl = rec["slice"]
                ag_keep = np.abs(sl["pos"][:, 1] - 100) <= 5
                skel = sl["skeleton"][np.abs(sl["skeleton"][:, 1] - 100) <= 5]
                for group, color, size, alpha in ((1, COLORS["solid"], 3.2, .80),
                                                  (2, COLORS["transition"], 3.5, .78),
                                                  (3, COLORS["liquid"], 4.0, .83)):
                    m = (sl["class"] == group) & ag_keep
                    if m.any():
                        ax.scatter(sl["pos"][m, 0], sl["pos"][m, 2], s=size, c=color,
                                   alpha=alpha, linewidths=0, rasterized=True)
                if len(skel):
                    ax.scatter(skel[:, 0], skel[:, 2], s=2.8, c=COLORS["skeleton"],
                               alpha=.78, linewidths=0, rasterized=True)
                ax.set_xlim(0, 200); ax.set_ylim(130, 220)
                ax.set_aspect("equal", adjustable="box")
                ax.axis("off")
                if row == 0:
                    ax.set_title(f"{t} ps", pad=5, weight="bold")
                if col == 0:
                    ax.text(-.06, .5, NAMES[model], transform=ax.transAxes,
                            ha="right", va="center", color="#287ca5", weight="bold", fontsize=11)
                if with_scale and row == 1 and col == len(times)-1:
                    ax.plot([155, 195], [137, 137], color="black", lw=2.2, clip_on=False)
                    ax.text(175, 133.5, "4 nm", ha="center", va="top", fontsize=8)
        handles = [Line2D([], [], marker="o", linestyle="", markersize=6, color=COLORS[key], label=label)
                   for key, label in (("skeleton", "Ti₃SiC₂骨架"), ("solid", "未熔化Ag"),
                                      ("transition", "过渡/失序Ag"), ("liquid", "液态Ag候选"))]
        fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(.53, .005))
        save_figure(fig, "图1_熔池XZ截面演化_10A_含比例尺" if with_scale else "图1_熔池XZ截面演化_10A_无边框")


def make_group2(rows: list[dict], sens_rows: list[dict]) -> None:
    fig, axs = plt.subplots(2, 2, figsize=(11.6, 8.2), constrained_layout=True)
    metrics = [("liquid_percent", "液态Ag候选比例（%）"), ("depth_nm", "熔池深度（nm）"),
               ("area_nm2", "投影面积（nm²）"), ("volume_nm3", "占据体素体积（nm³）")]
    for ax, (key, ylabel) in zip(axs.flat, metrics):
        for model, color in (("B", "#2878b5"), ("M3_star", "#e64b35")):
            rr = [r for r in rows if r["model"] == model]
            ax.plot([r["time_ps"] for r in rr], [r[key] for r in rr], color=color, lw=2, marker="o", ms=3,
                    label=NAMES[model])
        ax.set_xlabel("时间（ps）"); ax.set_ylabel(ylabel); ax.grid(alpha=.22)
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(frameon=False)
    for i, ax in enumerate(axs.flat):
        ax.text(-.12, 1.05, f"({chr(97+i)})", transform=ax.transAxes, weight="bold", fontsize=11)
    fig.suptitle("熔池几何参数演化（0–30 ps）", fontsize=14, weight="bold")
    save_figure(fig, "图2_熔池几何参数统计")


def render_connectivity(frames: dict, metrics: list[dict]) -> None:
    for view in ("isometric", "top"):
        fig, axes = plt.subplots(2, len(VIS_TIMES), figsize=(22, 7.1), constrained_layout=True)
        for ri, model in enumerate(("B", "M3_star")):
            for ci, t in enumerate(VIS_TIMES):
                ax = axes[ri, ci]
                f: Frame = frames[(model, t)]["frame"]
                poolstats = component_stats(f.pool_labels, f.pos, f.vel)
                eligible = {cid:s for cid,s in poolstats.items() if s["minz"] <= f.surface_z + 10}
                ranked = sorted(eligible, key=lambda cid: eligible[cid]["n"], reverse=True)
                color_map = {cid:(COLORS["liquid"] if i == 0 else COLORS["pool2"] if i == 1 else COLORS["poolx"])
                             for i,cid in enumerate(ranked)}
                if len(f.skeleton_sample):
                    if view == "isometric":
                        xx = f.skeleton_sample[:,0] + .45*f.skeleton_sample[:,1]
                        yy = f.skeleton_sample[:,2] + .25*f.skeleton_sample[:,1]
                    else:
                        xx, yy = f.skeleton_sample[:,0], f.skeleton_sample[:,1]
                    ax.scatter(xx, yy, s=1.1, c=COLORS["skeleton"], alpha=.20, linewidths=0, rasterized=True)
                bg = f.cls == 1
                bg_idx = np.flatnonzero(bg)[::5]
                if len(bg_idx):
                    if view == "isometric":
                        xx = f.pos[bg_idx,0] + .45*f.pos[bg_idx,1]
                        yy = f.pos[bg_idx,2] + .25*f.pos[bg_idx,1]
                    else: xx, yy = f.pos[bg_idx,0], f.pos[bg_idx,1]
                    ax.scatter(xx, yy, s=1.0, c=COLORS["solid"], alpha=.18, linewidths=0, rasterized=True)
                for cid in ranked:
                    inds = np.flatnonzero(f.pool_labels == cid)
                    if len(inds) > 18000: inds = inds[::int(math.ceil(len(inds)/18000))]
                    if view == "isometric":
                        xx = f.pos[inds,0] + .45*f.pos[inds,1]
                        yy = f.pos[inds,2] + .25*f.pos[inds,1]
                    else: xx, yy = f.pos[inds,0], f.pos[inds,1]
                    ax.scatter(xx, yy, s=2.3, c=color_map[cid], alpha=.82, linewidths=0, rasterized=True)
                if view == "top": ax.set_xlim(0,200); ax.set_ylim(0,200); ax.set_aspect("equal")
                else: ax.set_xlim(-90,290); ax.set_ylim(125,275)
                ax.axis("off")
                if ri == 0: ax.set_title(f"{t} ps", weight="bold", pad=4)
                if ci == 0: ax.text(-.07,.5,NAMES[model],transform=ax.transAxes,ha="right",va="center",
                                     color="#287ca5",weight="bold")
        label = "三维等轴投影" if view == "isometric" else "俯视图"
        fig.suptitle(f"主体候选熔池连通性：{label}（Ag–Ag邻近截断 {BASE_CLUSTER_A:.1f} Å）", weight="bold")
        save_figure(fig, "图3_连通熔池_三维投影" if view == "isometric" else "图3_连通熔池_俯视")
    fig, axs = plt.subplots(2,2,figsize=(11.6,8.2),constrained_layout=True)
    specs = [("n_components", "主体候选熔池数量"), ("largest_atoms", "最大连通熔池原子数"),
             ("largest_share_percent", "最大连通熔池占比（%）"), ("largest_volume_nm3", "最大连通熔池体积（nm³）")]
    for j,(ax,(key,ylabel)) in enumerate(zip(axs.flat,specs)):
        for model,color in (("B","#2878b5"),("M3_star","#e64b35")):
            rr=[r for r in metrics if r["model"]==model]
            ax.plot([r["time_ps"] for r in rr],[r[key] for r in rr],color=color,lw=2,label=NAMES[model])
        ax.set_xlabel("时间（ps）"); ax.set_ylabel(ylabel); ax.grid(alpha=.2); ax.legend(frameon=False)
        ax.text(-.12,1.05,f"({chr(97+j)})",transform=ax.transAxes,weight="bold")
        ax.spines[["top","right"]].set_visible(False)
    fig.suptitle("主体候选熔池连通性统计（0–100 ps）",weight="bold")
    save_figure(fig,"图3_熔池连通性演化统计")


def render_velocity(frames: dict, stats: list[dict]) -> None:
    fig,axes=plt.subplots(2,len(VEL_TIMES),figsize=(22,7.5),constrained_layout=True)
    for ri,model in enumerate(("B","M3_star")):
        for ci,t in enumerate(VEL_TIMES):
            ax=axes[ri,ci]; f:Frame=frames[(model,t)]["frame"]
            mask=(f.cls==3)&(~f.plume_candidate)&(f.pos[:,2]<=f.surface_z+15)&(np.abs(f.pos[:,1]-100)<=5)
            p=f.pos[mask]; v=f.vel[mask]
            if len(p):
                ax.scatter(p[:,0],p[:,2],s=2.0,c="#aab4ba",alpha=.30,linewidths=0,rasterized=True)
                ix=np.floor(p[:,0]/10).astype(int); iz=np.floor(p[:,2]/10).astype(int)
                bins={}
                for k,(x,z) in enumerate(zip(ix,iz)): bins.setdefault((x,z),[]).append(k)
                bx=[]; bz=[]; uv=[]; wv=[]; speed=[]
                for (x,z),idx in bins.items():
                    if len(idx)<3: continue
                    vv=np.mean(v[idx],axis=0)
                    bx.append((x+.5)*10); bz.append((z+.5)*10); uv.append(vv[0]); wv.append(vv[2]); speed.append(np.linalg.norm(vv[[0,2]]))
                if bx:
                    ax.quiver(bx,bz,uv,wv,speed,cmap="viridis",angles="xy",scale_units="xy",scale=3.5,
                              width=.006,headwidth=3.2,headlength=4.0)
            ax.set_xlim(0,200); ax.set_ylim(145,235); ax.set_aspect("equal"); ax.grid(alpha=.15)
            ax.set_xlabel("x（Å）");
            if ci==0: ax.set_ylabel("z（Å）")
            if ri==0: ax.set_title(f"{t} ps",weight="bold")
            if ci==0: ax.text(-.30,.5,NAMES[model],transform=ax.transAxes,ha="right",va="center",color="#287ca5",weight="bold")
    fig.suptitle("主体候选液态Ag速度矢量场（y=100±5 Å，10 Å网格）",weight="bold")
    save_figure(fig,"图4_熔融Ag速度矢量场")
    fig,axs=plt.subplots(2,2,figsize=(11.6,8.2),constrained_layout=True)
    specs=[("mean_vz_A_ps","平均轴向速度（Å/ps）"),("mean_vr_A_ps","平均径向外流速度（Å/ps）"),
           ("upward_fraction_percent","向上运动比例（%）"),("collective_ke_eV_atom","集体平动动能（eV/原子）")]
    for j,(ax,(key,label)) in enumerate(zip(axs.flat,specs)):
        for model,color in (("B","#2878b5"),("M3_star","#e64b35")):
            rr=[r for r in stats if r["model"]==model]
            ax.plot([r["time_ps"] for r in rr],[r[key] for r in rr],marker="o",ms=3,lw=1.8,color=color,label=NAMES[model])
        ax.set_xlabel("时间（ps）"); ax.set_ylabel(label); ax.grid(alpha=.2); ax.legend(frameon=False)
        ax.text(-.12,1.05,f"({chr(97+j)})",transform=ax.transAxes,weight="bold"); ax.spines[["top","right"]].set_visible(False)
    fig.suptitle("主体液态Ag集体流动统计（不包含上方喷溅候选）",weight="bold")
    save_figure(fig,"图4_液态Ag流动统计")


def make_surface_map(frame: Frame, all_pos: np.ndarray, all_types: np.ndarray,
                     all_ids: np.ndarray, surface_z: float, cell: float = 5.0) -> tuple[np.ndarray, dict]:
    n = int(round(XY / cell))
    grid = np.full((n,n), -1, dtype=np.int8)
    zbest = np.full((n,n), -np.inf, dtype=np.float32)
    ag_lookup = {int(i): k for k,i in enumerate(frame.ids)}
    for i in range(len(all_ids)):
        x,y,z=all_pos[i]
        if z < surface_z-35 or z > surface_z+ESCAPE_CANDIDATE_A: continue
        gx=int((x%XY)//cell); gy=int((y%XY)//cell)
        if z <= zbest[gy,gx]: continue
        aid=int(all_ids[i]); typ=int(all_types[i])
        if typ==4:
            ai=ag_lookup.get(aid)
            if ai is None or frame.plume_candidate[ai]: continue
            cat=2 if frame.cls[ai]==3 else 1
        else: cat=0
        zbest[gy,gx]=z; grid[gy,gx]=cat
    counts={"skeleton":int(np.count_nonzero(grid==0)),"solid_ag":int(np.count_nonzero(grid==1)),
            "liquid_ag_candidate":int(np.count_nonzero(grid==2)),"uncovered":int(np.count_nonzero(grid<0))}
    counts["liquid_area_nm2"]=counts["liquid_ag_candidate"]*cell*cell/100.0
    counts["skeleton_exposure_percent"]=100*counts["skeleton"]/max(1,int(np.count_nonzero(grid>=0)))
    mask=grid==2
    if mask.any():
        labs,nlab=ndlabel(mask,np.ones((3,3),dtype=np.uint8))
        # Join periodic edges in xy by unioning labels at opposite boundaries.
        parent=list(range(nlab+1))
        def root(a):
            while parent[a]!=a: parent[a]=parent[parent[a]]; a=parent[a]
            return a
        def merge(a,b):
            if a and b:
                ra,rb=root(int(a)),root(int(b))
                if ra!=rb: parent[rb]=ra
        for y in range(n): merge(labs[y,0],labs[y,n-1])
        for x in range(n): merge(labs[0,x],labs[n-1,x])
        sums={}
        for labid in range(1,nlab+1): sums[root(labid)]=sums.get(root(labid),0)+int(np.count_nonzero(labs==labid))
        counts["largest_liquid_patch_nm2"]=max(sums.values(),default=0)*cell*cell/100.0
    else: counts["largest_liquid_patch_nm2"]=0.0
    return grid,counts


def render_surface(frames: dict, grids: dict, summary: list[dict]) -> None:
    fig,axes=plt.subplots(2,len(SURFACE_TIMES),figsize=(21,6.8),constrained_layout=True)
    cmap=matplotlib.colors.ListedColormap([COLORS["skeleton"],COLORS["solid"],COLORS["liquid"],"white"])
    norm=matplotlib.colors.BoundaryNorm([-.5,.5,1.5,2.5,3.5],cmap.N)
    for ri,model in enumerate(("B","M3_star")):
        for ci,t in enumerate(SURFACE_TIMES):
            ax=axes[ri,ci]; grid=grids[(model,t)]
            show=grid.copy(); show[show<0]=3
            ax.imshow(show,origin="lower",extent=(0,200,0,200),cmap=cmap,norm=norm,interpolation="nearest")
            ax.set_aspect("equal"); ax.axis("off")
            if ri==0: ax.set_title(f"{t} ps",weight="bold")
            if ci==0: ax.text(-.07,.5,NAMES[model],transform=ax.transAxes,ha="right",va="center",color="#287ca5",weight="bold")
    handles=[Line2D([],[],marker="s",ls="",color=COLORS["liquid"],label="表面液态Ag候选"),
             Line2D([],[],marker="s",ls="",color=COLORS["solid"],label="表面固态/过渡Ag"),
             Line2D([],[],marker="s",ls="",color=COLORS["skeleton"],label="Ti₃SiC₂骨架"),
             Line2D([],[],marker="s",ls="",color="white",markeredgecolor="#999",label="无材料覆盖")]
    fig.legend(handles=handles,loc="lower center",ncol=4,frameon=False,bbox_to_anchor=(.52,-.02))
    fig.suptitle("喷溅后残余熔池近表面俯视分布（5 Å XY网格）",weight="bold")
    save_figure(fig,"图5_残余熔池表面俯视")
    fig,axs=plt.subplots(2,2,figsize=(11.6,8.2),constrained_layout=True)
    specs=[("residual_liquid_atoms","主体残余液态Ag候选数"),("liquid_area_nm2","表面液态Ag暴露面积（nm²）"),
           ("largest_liquid_patch_nm2","最大连续表面液态Ag面积（nm²）"),("skeleton_exposure_percent","骨架表面暴露比例（%）")]
    for j,(ax,(key,label)) in enumerate(zip(axs.flat,specs)):
        for model,color in (("B","#2878b5"),("M3_star","#e64b35")):
            rr=[r for r in summary if r["model"]==model]
            ax.plot([r["time_ps"] for r in rr],[r[key] for r in rr],marker="o",ms=3,lw=1.8,color=color,label=NAMES[model])
        ax.set_xlabel("时间（ps）"); ax.set_ylabel(label); ax.grid(alpha=.2); ax.legend(frameon=False)
        ax.text(-.12,1.05,f"({chr(97+j)})",transform=ax.transAxes,weight="bold"); ax.spines[["top","right"]].set_visible(False)
    fig.suptitle("喷溅后近表面残余液态Ag与骨架暴露统计",weight="bold")
    save_figure(fig,"图5_残余熔池表面统计")


def render_spatter(summary: list[dict], bins: list[dict]) -> None:
    fig,axs=plt.subplots(2,2,figsize=(12,8.4),constrained_layout=True)
    categories=["单原子","2–10","11–100","101–1000","1001–5000",">5000"]
    times=SPATTER_TIMES
    xs=np.arange(len(categories))
    ax=axs[0,0]
    row_labels=[]; matrix=[]
    for model in ("B","M3_star"):
        for t in times:
            row_labels.append(f"{NAMES[model]} {t} ps")
            matrix.append([next((r["cluster_count"] for r in bins if r["model"]==model and r["time_ps"]==t and r["size_bin"]==cat),0) for cat in categories])
    matrix=np.asarray(matrix,dtype=float)
    im=ax.imshow(np.log10(matrix+1),aspect="auto",cmap="Blues",interpolation="nearest")
    for iy in range(matrix.shape[0]):
        for ix in range(matrix.shape[1]):
            if matrix[iy,ix]>0:
                ax.text(ix,iy,f"{int(matrix[iy,ix])}",ha="center",va="center",fontsize=6,
                        color="white" if np.log10(matrix[iy,ix]+1)>.75 else "#17212b")
    ax.set_xticks(xs);ax.set_xticklabels(categories);ax.set_yticks(np.arange(len(row_labels)));ax.set_yticklabels(row_labels,fontsize=6)
    ax.set_ylabel("模型与时间");ax.set_xlabel("团簇原子数");fig.colorbar(im,ax=ax,pad=.015,label="log₁₀(1+团簇数量)")
    ax.grid(False)
    ax.text(-.12,1.05,"(a)",transform=ax.transAxes,weight="bold")
    # Model-by-model composition shares (average across requested times) to keep the panel readable.
    ax=axs[0,1]
    for mi,model in enumerate(("B","M3_star")):
        vals=[]
        for cat in categories:
            rr=[r for r in bins if r["model"]==model and r["size_bin"]==cat]
            vals.append(float(np.mean([r["count_fraction_percent"] for r in rr])) if rr else 0)
        ax.plot(xs,vals,marker="o",lw=1.8,label=NAMES[model],color=("#2878b5" if model=="B" else "#e64b35"))
    ax.set_xticks(xs);ax.set_xticklabels(categories,rotation=15);ax.set_ylabel("团簇数量占比（各时刻均值，%）");ax.grid(alpha=.2);ax.legend(frameon=False)
    ax.text(-.12,1.05,"(b)",transform=ax.transAxes,weight="bold")
    ax=axs[1,0]
    for mi,model in enumerate(("B","M3_star")):
        vals=[]
        for cat in categories:
            rr=[r for r in bins if r["model"]==model and r["size_bin"]==cat]
            vals.append(float(np.mean([r["mass_fraction_percent"] for r in rr])) if rr else 0)
        ax.plot(xs,vals,marker="s",lw=1.8,label=NAMES[model],color=("#2878b5" if model=="B" else "#e64b35"))
    ax.set_xticks(xs);ax.set_xticklabels(categories,rotation=15);ax.set_ylabel("团簇质量占比（各时刻均值，%）");ax.grid(alpha=.2);ax.legend(frameon=False)
    ax.text(-.12,1.05,"(c)",transform=ax.transAxes,weight="bold")
    ax=axs[1,1]
    for model,color in (("B","#2878b5"),("M3_star","#e64b35")):
        rr=[r for r in summary if r["model"]==model]
        ax.plot([r["time_ps"] for r in rr],[r["mean_cluster_atoms"] for r in rr],marker="o",ms=4,lw=1.8,color=color,label=NAMES[model])
    ax.set_xlabel("时间（ps）");ax.set_ylabel("平均喷溅候选团簇尺寸（原子）");ax.grid(alpha=.2);ax.legend(frameon=False)
    ax.text(-.12,1.05,"(d)",transform=ax.transAxes,weight="bold")
    fig.suptitle("喷溅候选团簇尺寸与质量分布（当前帧快照）",weight="bold")
    save_figure(fig,"图6_喷溅团簇尺寸和质量分布")


def main() -> None:
    configure_plotting()
    (OUT / "figures").mkdir(exist_ok=True)
    rdf_rows=[]
    rdf_values=[]
    # RDF checks at initial and 20 ps for both structures; one shared candidate cutoff.
    for model in MODELS:
        for t in (0,20):
            cut=rdf_first_minimum(get_frame_path(model,t))
            rdf_rows.append({"model":model,"time_ps":t,"Ag_Ag_RDF_first_minimum_A":round(cut,4)})
            rdf_values.append(cut)
    conn_cut=round(float(np.median(rdf_values)),1)
    write_csv(OUT/"rdf_first_minima.csv",rdf_rows)
    print(f"RDF cutoffs={rdf_values}; shared connectivity cutoff={conn_cut:.1f} A",flush=True)

    references={m:make_reference(m,conn_cut) for m in MODELS}
    metrics=[]; geom_rows=[]; velocity_rows=[]; surface_rows=[]; cluster_rows=[]; cluster_bins=[]
    frames={}; thickness_rows=[]; surface_grids={}; sens_conn=[]
    for model in MODELS:
        ref=references[model]
        prev=ref["initial_pos"].copy(); unwrap=np.zeros_like(prev)
        for t in TIMES:
            f,prev,unwrap,info=create_frame(model,t,ref,prev,unwrap,ref["q6_cut"],conn_cut)
            frames[(model,t)]={"frame":f}
            agmask=f.cls>=1
            red=f.cls==3
            pool=f.pool_labels>=0
            poolstats=component_stats(f.pool_labels,f.pos,f.vel)
            attached={cid:s for cid,s in poolstats.items() if s["minz"]<=ref["surface_z"]+10}
            n_pool=sum(s["n"] for s in attached.values())
            if attached:
                main_id=max(attached,key=lambda c:attached[c]["n"])
                main_n=attached[main_id]["n"]
                main_pos=f.pos[f.pool_labels==main_id]
                _,main_vox=voxel_counts(main_pos,5.0)
            else:
                main_n=0;main_pos=np.empty((0,3));main_vox=0
            metrics.append({"model":model,"time_ps":t,"ag_atoms":len(f.ids),
                            "solid_ag":int(np.count_nonzero(f.cls==1)),"transition_ag":int(np.count_nonzero(f.cls==2)),
                            "liquid_candidate_ag":int(red.sum()),"pool_candidate_ag":int(n_pool),
                            "pool_component_count_ge1":sum(s["n"]>=1 for s in attached.values()),
                            "pool_component_count_ge5":sum(s["n"]>=5 for s in attached.values()),
                            "pool_component_count_ge10":sum(s["n"]>=10 for s in attached.values()),
                            "largest_pool_atoms":main_n,
                            "largest_pool_share_percent":100*main_n/n_pool if n_pool else "",
                            "largest_pool_volume_5A_voxel_nm3":main_vox*125/1000,
                            "plume_candidate_ag":int(f.plume_candidate.sum()),
                            "largest_plume_candidate_atoms":max((s["n"] for s in info["component_plume"].values()),default=0),
                            "q6_initial_fcc_p10":ref["q6_cut"],"Ag_Ag_cutoff_A":conn_cut})
            if t<=30:
                body=np.flatnonzero((f.cls==3)&(~f.plume_candidate)&(f.pos[:,2]<=ref["surface_z"]+10))
                liquid_pos=f.pos[body]
                depth_vals=ref["surface_z"]-liquid_pos[liquid_pos[:,2]<=ref["surface_z"],2]
                depth=float(np.quantile(depth_vals,.01)/10) if len(depth_vals) else 0.0
                for voxel in (5.0,10.0,20.0):
                    area_a2,vol_a3=voxel_counts(liquid_pos,voxel)
                    geom_rows.append({"model":model,"time_ps":t,"voxel_A":voxel,
                                      "liquid_candidate_percent_of_initial_mobile":100*n_pool/ref["initial_mobile"],
                                      "liquid_candidate_count":n_pool,"robust_depth_1pct_nm":depth,
                                      "projection_area_nm2":area_a2*voxel*voxel/100,
                                      "occupied_voxel_volume_nm3":vol_a3*voxel**3/1000})
                base=[r for r in geom_rows if r["model"]==model and r["time_ps"]==t and r["voxel_A"]==10.0][0]
                metricrow={"model":model,"time_ps":t,"liquid_percent":base["liquid_candidate_percent_of_initial_mobile"],
                           "depth_nm":depth,"area_nm2":base["projection_area_nm2"],"volume_nm3":base["occupied_voxel_volume_nm3"]}
                if "group2" not in locals(): group2=[]
                group2.append(metricrow)
            if t<=30:
                allpos=info["data"].particles["Position"]
                allpos=np.asarray(allpos,dtype=np.float64)
                alltypes=np.asarray(info["data"].particles["Particle Type"],dtype=np.int32)
                allids=np.asarray(info["data"].particles["Particle Identifier"],dtype=np.int64)
                order=np.argsort(allids); allpos=allpos[order]; alltypes=alltypes[order]; allids=allids[order]
                thin=np.abs(allpos[:,1]-100)<=10
                ag_map={int(i):idx for idx,i in enumerate(f.ids)}
                aginds=np.flatnonzero((alltypes==4)&thin)
                ai=np.array([ag_map[int(allids[i])] for i in aginds],dtype=np.int32)
                sk=allpos[(alltypes!=4)&thin]
                frames[(model,t)]["slice"]={"pos":f.pos[ai],"class":f.cls[ai],"skeleton":sk.astype(np.float32)}
                for thick in (5,10,20):
                    m=np.abs(f.pos[ai,1]-100)<=thick/2
                    thickness_rows.append({"model":model,"time_ps":t,"slice_thickness_A":thick,
                                           "liquid_candidate_atoms":int(np.count_nonzero((f.cls[ai][m]==3))),
                                           "transition_atoms":int(np.count_nonzero((f.cls[ai][m]==2))),
                                           "solid_Ag_atoms":int(np.count_nonzero((f.cls[ai][m]==1))),
                                           "skeleton_atoms":int(np.count_nonzero(np.abs(sk[:,1]-100)<=thick/2))})
            if t in VEL_TIMES:
                m=(f.cls==3)&(~f.plume_candidate)&(f.pos[:,2]<=ref["surface_z"]+15)
                if m.any():
                    v=f.vel[m]; com=v.mean(axis=0); radial=np.sqrt(v[:,0]**2+v[:,1]**2)
                    velrow={"model":model,"time_ps":t,"liquid_candidate_count":int(m.sum()),
                            "mean_vz_A_ps":float(v[:,2].mean()),"mean_vr_A_ps":float(radial.mean()),
                            "upward_fraction_percent":float(np.mean(v[:,2]>0)*100),
                            "collective_ke_eV_atom":float(.5*MASS_AG*np.dot(com,com)*5.1807e-5),
                            "mean_vx_A_ps":float(v[:,0].mean()),"mean_vy_A_ps":float(v[:,1].mean())}
                else:
                    velrow={"model":model,"time_ps":t,"liquid_candidate_count":0,"mean_vz_A_ps":0,
                            "mean_vr_A_ps":0,"upward_fraction_percent":"","collective_ke_eV_atom":0,"mean_vx_A_ps":0,"mean_vy_A_ps":0}
                velocity_rows.append(velrow)
            if t in SURFACE_TIMES:
                allpos=np.asarray(info["data"].particles["Position"],dtype=np.float64)
                alltypes=np.asarray(info["data"].particles["Particle Type"],dtype=np.int32)
                allids=np.asarray(info["data"].particles["Particle Identifier"],dtype=np.int64)
                order=np.argsort(allids); allpos=allpos[order]; alltypes=alltypes[order]; allids=allids[order]
                grid,srow=make_surface_map(f,allpos,alltypes,allids,ref["surface_z"],5.0)
                surface_grids[(model,t)]=grid
                red_count=int(np.count_nonzero((f.cls==3)&(~f.plume_candidate)&(f.pos[:,2]<=ref["surface_z"]+10)))
                surface_rows.append({"model":model,"time_ps":t,"residual_liquid_atoms":red_count,
                                     "liquid_area_nm2":srow["liquid_area_nm2"],
                                     "largest_liquid_patch_nm2":srow["largest_liquid_patch_nm2"],
                                     "skeleton_exposure_percent":srow["skeleton_exposure_percent"],
                                     "skeleton_grid_cells":srow["skeleton"],"solid_Ag_grid_cells":srow["solid_ag"],
                                     "liquid_grid_cells":srow["liquid_ag_candidate"],"uncovered_grid_cells":srow["uncovered"]})
            if t in SPATTER_TIMES:
                pst=info["component_plume"]
                candidate=[s for s in pst.values() if s["n"]>=1]
                tot_atoms=sum(s["n"] for s in candidate)
                mean_size=float(np.mean([s["n"] for s in candidate])) if candidate else 0
                cluster_rows.append({"model":model,"time_ps":t,"plume_candidate_clusters":len(candidate),
                                     "plume_candidate_atoms":tot_atoms,"mean_cluster_atoms":mean_size,
                                     "snapshot_only":True,"criterion":"Ag候选液态；z>z0+10Å；vz>0；Ag-Ag连通"})
                def bin_name(n):
                    if n==1:return "单原子"
                    if n<=10:return "2–10"
                    if n<=100:return "11–100"
                    if n<=1000:return "101–1000"
                    if n<=5000:return "1001–5000"
                    return ">5000"
                for cat in ("单原子","2–10","11–100","101–1000","1001–5000",">5000"):
                    ss=[s for s in candidate if bin_name(s["n"])==cat]
                    cn=len(ss); atomn=sum(s["n"] for s in ss)
                    cluster_bins.append({"model":model,"time_ps":t,"size_bin":cat,"cluster_count":cn,
                                         "atom_count":atomn,"mass_amu":atomn*MASS_AG,
                                         "count_fraction_percent":100*cn/max(1,len(candidate)),
                                         "mass_fraction_percent":100*atomn/max(1,tot_atoms)})
                # Threshold robustness at +5/+10/+20 Å, using the same per-atom liquid/velocity rule.
                for h in (5,10,20):
                    sub=(f.cls==3)&(f.pos[:,2]>ref["surface_z"]+h)&(f.vel[:,2]>0)
                    ids_sub=set(map(int,f.ids[sub]))
                    labels_alt=cluster_ids_only(get_frame_path(model,t),ids_sub,conn_cut)
                    alt_counts=np.unique(labels_alt[labels_alt>=0],return_counts=True)[1] if np.any(labels_alt>=0) else []
                    sens_conn.append({"model":model,"time_ps":t,"elevation_threshold_A":h,
                                      "plume_candidate_atoms":int(sub.sum()),"plume_candidate_clusters":len(alt_counts),
                                      "largest_plume_candidate_atoms":int(max(alt_counts,default=0))})
            if t in (40,65,100):
                red_ids=set(map(int,f.ids[f.pool_labels>=0]))
                for cut in (max(3.2,conn_cut-.3),conn_cut,min(conn_cut+.3,4.8)):
                    labels_alt=cluster_ids_only(get_frame_path(model,t),red_ids,cut)
                    cc=np.unique(labels_alt[labels_alt>=0],return_counts=True)[1] if np.any(labels_alt>=0) else []
                    sens_conn.append({"model":model,"time_ps":t,"connectivity_cutoff_A":round(cut,2),
                                      "pool_candidate_atoms":int(np.count_nonzero(f.pool_labels>=0)),
                                      "pool_component_count":len(cc),"largest_pool_atoms":int(max(cc,default=0))})
            print(f"{model}: processed {t:3d} ps; Ag={len(f.ids)} red={int(red.sum())} pool={n_pool}",flush=True)
            del info

    # Save compositional datasets before drawing.
    write_csv(OUT/"frame_metrics_0_100ps.csv",metrics)
    write_csv(OUT/"melt_geometry_voxel_sensitivity_0_30ps.csv",geom_rows)
    write_csv(OUT/"velocity_field_statistics.csv",velocity_rows)
    write_csv(OUT/"surface_exposure_statistics.csv",surface_rows)
    write_csv(OUT/"spatter_cluster_snapshot_statistics.csv",cluster_rows)
    write_csv(OUT/"spatter_size_mass_bins.csv",cluster_bins)
    write_csv(OUT/"sensitivity_checks.csv",sens_conn)
    write_csv(OUT/"cross_section_thickness_sensitivity.csv",thickness_rows)
    write_csv(OUT/"rdf_first_minima.csv",rdf_rows)

    make_group1(frames,thickness_rows)
    make_group2(group2,geom_rows)
    connectivity_rows=[]
    for r in metrics:
        share=r["largest_pool_share_percent"]
        connectivity_rows.append({"model":r["model"],"time_ps":r["time_ps"],
                                  "n_components":r["pool_component_count_ge1"],
                                  "largest_atoms":r["largest_pool_atoms"],
                                  "largest_share_percent":float(share) if share not in ("",None) else np.nan,
                                  "largest_volume_nm3":r["largest_pool_volume_5A_voxel_nm3"]})
    render_connectivity(frames,connectivity_rows)
    render_velocity(frames,velocity_rows)
    render_surface(frames,surface_grids,surface_rows)
    render_spatter(cluster_rows,cluster_bins)
    make_report(references,metrics,conn_cut,rdf_rows,geom_rows,velocity_rows,surface_rows,cluster_rows,sens_conn)
    (OUT/"run_metadata.json").write_text(json.dumps({"source":"saved LAMMPS snapshots 0–100 ps every 5 ps",
        "models":{m:{"initial_atoms":references[m]["n_atoms"],"initial_Ag":references[m]["n_ag"],
                      "initial_surface_z_A":references[m]["surface_z"],"initial_fixed_Ag":len(references[m]["fixed_ids"]),
                      "initial_fcc_q6_p10":references[m]["q6_cut"]} for m in MODELS},
        "Ag_Ag_connectivity_cutoff_A":conn_cut,"time_points_ps":TIMES,"raw_trajectory_untouched":True},
        ensure_ascii=False,indent=2),encoding="utf-8")
    print("Post-processing complete",flush=True)


def cluster_ids_only(path: Path, selected_ids: set[int], cutoff: float) -> np.ndarray:
    pipe=import_file(str(path))
    def choose(frame,data):
        ids=np.asarray(data.particles["Particle Identifier"],dtype=np.int64)
        sel=np.fromiter((int(i) in selected_ids for i in ids),dtype=np.int32,count=len(ids))
        data.particles_.create_property("Selection",data=sel)
    pipe.modifiers.append(PythonModifier(function=choose))
    pipe.modifiers.append(ClusterAnalysisModifier(cutoff=float(cutoff),only_selected=True,sort_by_size=True))
    d=pipe.compute()
    ids=np.asarray(d.particles["Particle Identifier"],dtype=np.int64)
    labels=np.asarray(d.particles["Cluster"],dtype=np.int32)
    order=np.argsort(ids); ids=ids[order]; labels=labels[order]
    return labels[ids%1==0]  # labels aligned to sorted all-particle IDs; caller only needs selected sizes


def make_report(refs,metrics,cut,rdf_rows,geom_rows,velocity_rows,surface_rows,cluster_rows,sens_conn):
    last=[]
    for t in (30,40,65,100):
        a=next(r for r in metrics if r["model"]=="B" and r["time_ps"]==t)
        b=next(r for r in metrics if r["model"]=="M3_star" and r["time_ps"]==t)
        last.append(f"- {t} ps：纳米主体候选液态Ag {a['pool_candidate_ag']:,} 个，微米 {b['pool_candidate_ag']:,} 个；最大连通候选池分别 {a['largest_pool_atoms']:,} 和 {b['largest_pool_atoms']:,} 个。")
    text=f'''# 熔池与喷溅后处理结果（0–100 ps）

## 数据与方法

分析使用仓库内的 `snapshots_0_150ps_every_5ps` 原始 LAMMPS dump；本次只读 0–100 ps 已保存帧，每 5 ps 一帧，没有插值或改写轨迹。B 为纳米结构，M3* 为微米结构。轨迹包含原子 ID、类型、位置与速度；x/y 为 200 Å 周期边界，z 为非周期边界。

Ag 分类沿用既有 OVITO 审计的联合规则：PTM-FCC、Q6、Ag 配位数、从初始状态累计的逐原子位移、固定底层与表面带共同判断。蓝色表示结构有序且位移较小的固态候选；红色表示满足“位移至少 2.5 Å，且非 FCC/表面带/低配位”条件的液态或高活动候选；其余为过渡/失序候选。PTM-Other 没有单独被当作液态。位移只能由当前仓库每 5 ps 的保存帧进行 xy 最小镜像累计，不能恢复帧间未保存的轨迹。

现有仓库没有匹配的 TTM detached-ID checkpoint。因此喷溅统计使用明确的几何/运动代理：红色 Ag 候选且高于初始表面 10 Å、z 速度为正，再按 Ag–Ag 连通聚类。相关结果称为“喷溅候选”，不能冒充 TTM 脱耦事件或真实脱离事件。孤立单原子温度或相态不可据此可靠确定。

Ag–Ag RDF 第一谷值见 `rdf_first_minima.csv`；各模型 0、20 ps 的第一谷值中位数取一位小数，形成统一连通截断 **{cut:.1f} Å**。图3统计主体候选液态Ag的近邻连通分量，剔除向上运动且高于表面 10 Å 的喷溅候选；体积是 5 Å 体素占据体积，非连续介质拟合体积。图2面积/体积用 5/10/20 Å 网格作敏感性检查。图5为 5 Å XY 网格中原始表面附近的最高材料类别；喷溅候选与高于初始表面 10 Å 的粒子不进入表面映射。表面面积是网格估计量。图4速度由 dump 直接读取，单位 Å/ps，截面取 y=100±5 Å，箭头来自 10 Å 网格内至少 3 个液态候选原子的平均速度。

## 结果摘要

{chr(10).join(last)}

曲线和单帧统计在相同规则下计算。数值随 Ag 候选分类、位移保存间隔、连通阈值和网格尺寸变化；本次不把表面候选面积解释成真实熔焊面积，也不从喷溅候选直接推出熔焊力或抗熔焊能力。

## 图组与输出

- 图1：0–30 ps 中心 XZ 截面，10 Å 基准厚度；另有 5/10/20 Å 截面厚度计数和无边框/比例尺版。
- 图2：0–30 ps 液态 Ag 候选比例、稳健熔池深度、投影面积和体素体积；原始数据在 `melt_geometry_voxel_sensitivity_0_30ps.csv`。
- 图3：0–100 ps 主体候选熔池连通统计，以及 3D 等轴投影和俯视图。占比在无候选池时留空。
- 图4：主体候选液态 Ag 速度矢量及轴向/径向速度、向上比例和集体平动动能。
- 图5：30–100 ps 近表面暴露材料图及液态候选面积/骨架网格暴露比例。
- 图6：40、50、65、80、100 ps 喷溅候选团簇当前帧分布；不是累计事件计数，未跨帧重复累计。

所有组合图各输出高清 PNG、矢量 PDF 和 600 dpi LZW TIFF；逐帧/逐时间点原始统计为 CSV，脚本为 `run_postprocess.py`。

## 可支持与不能支持的结论

可以比较两种模型在现有采样帧上的候选液态 Ag 数量、近邻连通规模、表面网格暴露指标与直接保存的速度。若差异在网格和截断敏感性下保持，能够作为“骨架限制连续熔池/表面液态 Ag 暴露”的后续分析证据。

注意 0–30 ps 投影占据面积最高达到 400 nm²，等于 20×20 nm 的整个周期盒面；这些帧的面积已经触及横向盒边界，不能解释成局部熔池直径。几何体积同样是占据体素的网格估计值。

这批数据本身不能证明真实熔焊面积、熔焊力、接触过程电弧条件下的绝对失效风险，也不能把局部失序等同于热力学液相。由于没有 TTM 脱耦 checkpoint，喷溅团簇统计是本次显式判据下的候选值；快照间破碎、合并事件无法被 5 ps 采样重建。
'''
    (OUT/"中文方法与结果说明.md").write_text(text,encoding="utf-8")


if __name__ == "__main__":
    main()
