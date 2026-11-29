#!/usr/bin/env python3
"""Graded local mesh generation and volume-aware temperature diagnostics."""
from __future__ import annotations

import numpy as np


def _graded_faces(total, patch_end, local_step, transition_end, far_step,
                  growth=1.35, exact_anchors=()):
    if not (0.0 < patch_end < transition_end < total):
        raise ValueError("mesh patch/transition breaks must be ordered inside the domain")
    n_local = int(round(patch_end/local_step))
    local = np.linspace(0.0, patch_end, n_local+1)
    if not np.isclose(local_step, local[1]-local[0], rtol=0.0, atol=1e-14):
        raise ValueError("local step must divide its patch exactly")
    pieces = [local]
    x, step = patch_end, local_step
    transition = [x]
    while x < transition_end-1e-14:
        step = min(step*growth, far_step, transition_end-x)
        x += step
        transition.append(x)
    pieces.append(np.asarray(transition[1:]))
    n_far = int(round((total-transition_end)/far_step))
    far = np.linspace(transition_end, total, n_far+1)
    if not np.isclose(far_step, far[1]-far[0], rtol=0.0, atol=1e-12):
        raise ValueError("far step must divide the remaining domain exactly")
    pieces.append(far[1:])
    faces = np.concatenate(pieces)
    for anchor in exact_anchors:
        if faces.min()-1e-14 <= anchor <= faces.max()+1e-14 and not np.any(np.isclose(faces,anchor,atol=1e-13,rtol=0)):
            raise ValueError(f"required mesh anchor {anchor:g} m is not a face")
    return faces


def build_local_refined_faces(radius_m, height_m, source_radius_m,
                              radial_fine_step_m, axial_fine_step_m):
    """Keep the far-field mesh fixed and refine the top source/penetration patch.

    The source radius is an exact radial face.  A geometric transition limits
    cell growth before the shared coarse far-field grid.
    """
    r_faces = _graded_faces(radius_m, 0.9e-3, radial_fine_step_m,
                            1.5e-3, 0.15e-3,
                            exact_anchors=(source_radius_m,))
    depth_faces = _graded_faces(height_m, 0.5e-3, axial_fine_step_m,
                                1.05e-3, 0.15e-3)
    z_faces = height_m-depth_faces[::-1]
    return r_faces, z_faces


def volume_weighted_quantile(values, weights, percentile):
    v, w = np.asarray(values, float).ravel(), np.asarray(weights, float).ravel()
    if v.shape != w.shape or np.any(w < 0.0) or not 0.0 <= percentile <= 100.0:
        raise ValueError("invalid weighted-quantile inputs")
    order = np.argsort(v, kind="mergesort")
    cumulative = np.cumsum(w[order])
    if cumulative[-1] <= 0.0:
        raise ValueError("quantile weights must have a positive total")
    target = (percentile/100.0)*cumulative[-1]
    index = min(int(np.searchsorted(cumulative, target, side="left")), v.size-1)
    return float(v[order[index]])


def temperature_metrics(model, temperature_K=None, source_radius_m=0.6e-3,
                        hotspot_depth_m=0.1e-3):
    t = model.temperature_K if temperature_K is None else np.asarray(temperature_K, float)
    w = model.volumes_m3
    hotspot = ((model.r_centers[:, None] <= source_radius_m)
               & (model.z_centers[None, :] >= model.height_m-hotspot_depth_m))
    hotspot_weight = w*hotspot
    if np.sum(hotspot_weight) <= 0.0:
        raise ValueError("hotspot diagnostic region contains no control volume")
    return {
        "Tmax_K": float(np.max(t)),
        "T99_K": volume_weighted_quantile(t,w,99.0),
        "T99_9_K": volume_weighted_quantile(t,w,99.9),
        "volume_mean_temperature_K": float(np.sum(t*w)/np.sum(w)),
        "fixed_hotspot_mean_temperature_K": float(np.sum(t*hotspot_weight)/np.sum(hotspot_weight)),
        "fixed_hotspot_volume_m3": float(np.sum(hotspot_weight)),
    }
